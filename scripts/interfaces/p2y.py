#!/usr/bin/env python3
"""
Standalone single-file Quantum ESPRESSO to Yambo ``SAVE/`` converter.

Reads Quantum ESPRESSO ``.save`` directories (QEXSD ``data-file-schema.xml``
with Fortran ``.dat`` or HDF5 ``.hdf5`` wavefunctions/charge-density and
norm-conserving UPF v1/v2 pseudopotentials) and writes Yambo-compatible
NetCDF-4 ``SAVE/`` databases directly via ``h5netcdf`` (no ``libnetcdf``
dependency).

Dependencies: ``numpy``, ``scipy``, ``h5py``, ``h5netcdf`` (optional: ``tqdm``).

Note
----
The embedded UPF v1/v2 parsers (``_make_upf1_parser`` and
``_make_upf2_parser``) retain their original BSD-2-Clause copyright notices
(Anton Kozhevnikov, Thomas Schulthess).

Usage::

    python p2y.py           # inside *.save or parent dir -> creates ./SAVE
    python p2y.py double    # double-precision SAVE databases
"""

import argparse
import io
import logging
import re
import sys
import xml.etree.ElementTree as ET
from abc import ABC, abstractmethod
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Dict, Iterator, List, Optional, Tuple

import h5py
import h5netcdf.legacyapi as nc
import numpy as np
from scipy.integrate import simpson
from scipy.interpolate import CubicSpline
from scipy.io import FortranFile
from scipy.special import spherical_jn

_TQDM_BAR_FMT = "  {desc:<12}: {percentage:3.0f}%|{bar:24}| {n_fmt}/{total_fmt} [{elapsed}<{remaining}]"

try:
    from tqdm import tqdm
except ImportError:
    class tqdm:  # type: ignore[no-redef]
        """Minimal no-op fallback when ``tqdm`` is not installed."""

        def __init__(self, iterable=None, **kwargs):
            self.iterable = iterable

        def __iter__(self):
            return iter(self.iterable) if self.iterable is not None else iter(())

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

        def update(self, n=1):
            pass

        def set_postfix_str(self, s="", refresh=True):
            pass



# ============================================================================
# Periodic Table & Unit Conversion Constants
# ============================================================================

PERIODIC_TABLE = {
    'H': 1, 'He': 2, 'Li': 3, 'Be': 4, 'B': 5, 'C': 6, 'N': 7, 'O': 8, 'F': 9, 'Ne': 10,
    'Na': 11, 'Mg': 12, 'Al': 13, 'Si': 14, 'P': 15, 'S': 16, 'Cl': 17, 'Ar': 18,
    'K': 19, 'Ca': 20, 'Sc': 21, 'Ti': 22, 'V': 23, 'Cr': 24, 'Mn': 25, 'Fe': 26, 'Co': 27, 'Ni': 28, 'Cu': 29, 'Zn': 30,
    'Ga': 31, 'Ge': 32, 'As': 33, 'Se': 34, 'Br': 35, 'Kr': 36,
    'Rb': 37, 'Sr': 38, 'Y': 39, 'Zr': 40, 'Nb': 41, 'Mo': 42, 'Tc': 43, 'Ru': 44, 'Rh': 45, 'Pd': 46, 'Ag': 47, 'Cd': 48,
    'In': 49, 'Sn': 50, 'Sb': 51, 'Te': 52, 'I': 53, 'Xe': 54,
    'Cs': 55, 'Ba': 56, 'La': 57, 'Ce': 58, 'Pr': 59, 'Nd': 60, 'Pm': 61, 'Sm': 62, 'Eu': 63, 'Gd': 64, 'Tb': 65, 'Dy': 66, 'Ho': 67, 'Er': 68, 'Tm': 69, 'Yb': 70, 'Lu': 71,
    'Hf': 72, 'Ta': 73, 'W': 74, 'Re': 75, 'Os': 76, 'Ir': 77, 'Pt': 78, 'Au': 79, 'Hg': 80,
    'Tl': 81, 'Pb': 82, 'Bi': 83, 'Po': 84, 'At': 85, 'Rn': 86,
    'Fr': 87, 'Ra': 88, 'Ac': 89, 'Th': 90, 'Pa': 91, 'U': 92, 'Np': 93, 'Pu': 94, 'Am': 95, 'Cm': 96,
    'Bk': 97, 'Cf': 98, 'Es': 99, 'Fm': 100, 'Md': 101, 'No': 102, 'Lr': 103,
    'Rf': 104, 'Db': 105, 'Sg': 106, 'Bh': 107, 'Hs': 108, 'Mt': 109, 'Ds': 110, 'Rg': 111,
    'Cn': 112, 'Nh': 113, 'Fl': 114, 'Mc': 115, 'Lv': 116, 'Ts': 117, 'Og': 118,
}

ATOMIC_NUMBER_TO_SYMBOL = {z: sym for sym, z in PERIODIC_TABLE.items()}

# Atomic-unit conversion constants (Dalton->m_e, Ha->eV, Ha->K, eV->Ha, Ang->Bohr)
DA_TO_AU = 1822.888486209
HA_TO_EV = 27.2113834
HA_TO_KEL = 11604.5077 * HA_TO_EV
EV_TO_HA = 1.0 / HA_TO_EV
ANG_TO_BOHR = 1.0 / 0.529177210903


def symbol_to_z(species_name: str, strict: bool = False) -> int:
    """Extract elemental symbol from a species label (e.g. 'Fe1', 'Si_r') and return Z.

    When ``strict=True``, reject unrecognized multi-letter alphabetic prefixes
    (e.g. ``'PBE'`` or ``'Xa'``) instead of falling back to the first letter.
    """
    letters = []
    for ch in species_name.strip():
        if ch.isalpha():
            letters.append(ch)
        else:
            break
    if not letters:
        raise ValueError(f"Cannot infer atomic number from species label '{species_name}'")
    sym = ''.join(letters)
    sym_norm = sym[0].upper() + sym[1:].lower()
    if sym_norm in PERIODIC_TABLE:
        return PERIODIC_TABLE[sym_norm]
    if not strict and len(sym_norm) > 1:
        if sym_norm[:2] in PERIODIC_TABLE:
            return PERIODIC_TABLE[sym_norm[:2]]
        if sym_norm[0] in PERIODIC_TABLE:
            return PERIODIC_TABLE[sym_norm[0]]
    raise ValueError(f"Unknown chemical symbol '{sym}' from species label '{species_name}'")


# ============================================================================
# Exchange-Correlation Functional Mapping (QE labels -> LibXC IDs)
# ============================================================================

XC_FACTOR = 1000
NOXC = 0

# LibXC integer IDs (https://libxc.gitlab.io/functionals/)
XC_LDA_X = 1
XC_LDA_C_WIGNER = 2
XC_LDA_C_HL = 4
XC_LDA_C_GL = 5
XC_LDA_C_XALPHA = 6
XC_LDA_C_VWN = 7
XC_LDA_C_PZ = 9
XC_LDA_C_OB_PZ = 11
XC_LDA_C_PW = 12
XC_LDA_C_OB_PW = 14
XC_LDA_XC_TETER93 = 20
XC_LDA_C_PW_RPA = 25
XC_GGA_X_PBE = 101
XC_GGA_X_PBE_R = 102
XC_GGA_X_B88 = 106
XC_GGA_X_PW91 = 109
XC_GGA_X_OPTX = 110
XC_GGA_X_PBE_SOL = 116
XC_GGA_X_RPBE = 117
XC_GGA_X_WC = 118
XC_GGA_C_PBE = 130
XC_GGA_C_LYP = 131
XC_GGA_C_P86 = 132
XC_GGA_C_PBE_SOL = 133
XC_GGA_C_PW91 = 134
XC_GGA_XC_HCTH_93 = 161
XC_GGA_XC_HCTH_120 = 162
XC_GGA_XC_HCTH_147 = 163
XC_GGA_XC_HCTH_407 = 164
XC_MGGA_X_TPSS = 202
XC_MGGA_C_TPSS = 231
XC_HYB_GGA_XC_B3LYP = 402
XC_HYB_GGA_XC_PBEH = 406
XC_HYB_GGA_XC_HSE06 = 428
XC_HYB_GGA_XC_GAUPBE = 999

# Exact token lookup tables (no order-sensitive substring matching).
# Combined/hybrid functionals map directly to (id1, id2).
_COMBINED_XC_TOKENS = {
    "PBE0":    (XC_HYB_GGA_XC_PBEH, NOXC),
    "PB0X":    (XC_HYB_GGA_XC_PBEH, NOXC),
    "B3LYP":   (XC_HYB_GGA_XC_B3LYP, NOXC),
    "B3LP":    (XC_HYB_GGA_XC_B3LYP, NOXC),
    "HSE":     (XC_HYB_GGA_XC_HSE06, NOXC),
    "HSE06":   (XC_HYB_GGA_XC_HSE06, NOXC),
    "GAUPBE":  (XC_HYB_GGA_XC_GAUPBE, NOXC),
    "GAUP":    (XC_HYB_GGA_XC_GAUPBE, NOXC),
    "HCTH":    (XC_GGA_XC_HCTH_93, NOXC),
    "HCTH93":  (XC_GGA_XC_HCTH_93, NOXC),
    "HCTH120": (XC_GGA_XC_HCTH_120, NOXC),
    "HCTH147": (XC_GGA_XC_HCTH_147, NOXC),
    "HCTH407": (XC_GGA_XC_HCTH_407, NOXC),
    "SL1":     (XC_LDA_X, XC_LDA_C_XALPHA),
}

_GGA_X_TOKENS = {
    "PBX":    XC_GGA_X_PBE,
    "PBE":    XC_GGA_X_PBE,
    "RPB":    XC_GGA_X_PBE_R,
    "REVPBE": XC_GGA_X_PBE_R,
    "RPBE":   XC_GGA_X_RPBE,
    "PSX":    XC_GGA_X_PBE_SOL,
    "PBESOL": XC_GGA_X_PBE_SOL,
    "B88":    XC_GGA_X_B88,
    "BLYP":   XC_GGA_X_B88,
    "GGX":    XC_GGA_X_PW91,
    "PW91":   XC_GGA_X_PW91,
    "OPTX":   XC_GGA_X_OPTX,
    "WCX":    XC_GGA_X_WC,
    "WC":     XC_GGA_X_WC,
    "META":   XC_MGGA_X_TPSS,
    "TPSS":   XC_MGGA_X_TPSS,
}

_GGA_C_TOKENS = {
    "PBC":    XC_GGA_C_PBE,
    "PBE":    XC_GGA_C_PBE,
    "REVPBE": XC_GGA_C_PBE,
    "RPBE":   XC_GGA_C_PBE,
    "WC":     XC_GGA_C_PBE,
    "PSC":    XC_GGA_C_PBE_SOL,
    "PBESOL": XC_GGA_C_PBE_SOL,
    "LYP":    XC_GGA_C_LYP,
    "BLYP":   XC_GGA_C_LYP,
    "GGC":    XC_GGA_C_PW91,
    "PW91":   XC_GGA_C_PW91,
    "P86":    XC_GGA_C_P86,
    "META":   XC_MGGA_C_TPSS,
    "TPSS":   XC_MGGA_C_TPSS,
}

_LDA_X_TOKENS = {
    "SLA": XC_LDA_X,
    "LDA": XC_LDA_X,
    "PZ":  XC_LDA_X,
    "PW":  XC_LDA_X,
}

_LDA_C_TOKENS = {
    "PZ":  XC_LDA_C_PZ,
    "LDA": XC_LDA_C_PZ,
    "PW":  XC_LDA_C_PW,
    "VWN": XC_LDA_C_VWN,
    "WIG": XC_LDA_C_WIGNER,
    "HL":  XC_LDA_C_HL,
    "OBZ": XC_LDA_C_OB_PZ,
    "OBW": XC_LDA_C_OB_PW,
    "GL":  XC_LDA_C_GL,
}

_XC_EXCHANGE_IDS = {
    XC_LDA_X, XC_GGA_X_PBE, XC_GGA_X_PBE_R, XC_GGA_X_B88, XC_GGA_X_PW91,
    XC_GGA_X_OPTX, XC_GGA_X_PBE_SOL, XC_GGA_X_RPBE, XC_GGA_X_WC, XC_MGGA_X_TPSS,
}
_XC_CORRELATION_IDS = {
    XC_LDA_C_WIGNER, XC_LDA_C_HL, XC_LDA_C_GL, XC_LDA_C_XALPHA, XC_LDA_C_VWN,
    XC_LDA_C_PZ, XC_LDA_C_OB_PZ, XC_LDA_C_PW, XC_LDA_C_OB_PW, XC_LDA_C_PW_RPA,
    XC_GGA_C_PBE, XC_GGA_C_LYP, XC_GGA_C_P86, XC_GGA_C_PBE_SOL, XC_GGA_C_PW91,
    XC_MGGA_C_TPSS,
}


def xc_kind_from_yambo_id(yambo_id: int) -> int:
    """Compute the Yambo/LibXC XC kind code (1=exchange, 2=correlation, 3=both/XC)."""
    if yambo_id <= 0:
        return 0
    f1 = yambo_id // XC_FACTOR
    f2 = yambo_id % XC_FACTOR
    kind = 0
    for fid in (f1, f2):
        if fid == NOXC:
            continue
        if fid in _XC_EXCHANGE_IDS:
            kind += 1
        elif fid in _XC_CORRELATION_IDS:
            kind += 2
        else:
            kind += 3
    return min(kind, 3)


def qe_xc_to_yambo(dft_name: str):
    """Map a Quantum ESPRESSO ``<dft><functional>`` string to ``(xc_kind, xc_id)``.

    Uses exact whitespace/delimiter token matching against LibXC component IDs
    (``xc_id = 1000 * id_x + id_c``), avoiding order-sensitive substring matches.
    Defaults to PBE (``101130``) if ``dft_name`` is empty or unrecognized.
    """
    pbe_id = XC_GGA_X_PBE * XC_FACTOR + XC_GGA_C_PBE
    if not dft_name:
        return xc_kind_from_yambo_id(pbe_id), pbe_id

    known_single = (
        set(_COMBINED_XC_TOKENS)
        | set(_GGA_X_TOKENS)
        | set(_GGA_C_TOKENS)
        | set(_LDA_X_TOKENS)
        | set(_LDA_C_TOKENS)
        | {"NOX", "NOC", "NOGX", "NOGC", "HF"}
    )
    tokens = []
    for raw_tok in re.split(r"[\s/,]+", dft_name.upper().strip()):
        if not raw_tok:
            continue
        collapsed = raw_tok.replace("-", "").replace("_", "")
        if collapsed in known_single:
            tokens.append(collapsed)
        else:
            tokens.extend(t for t in re.split(r"[-_]+", raw_tok) if t)

    # Combined / hybrid functionals take precedence unconditionally.
    for tok in tokens:
        if tok in _COMBINED_XC_TOKENS:
            f1, f2 = _COMBINED_XC_TOKENS[tok]
            yambo_id = f1 * XC_FACTOR + f2
            return xc_kind_from_yambo_id(yambo_id), yambo_id

    gga_x = 0
    gga_c = 0
    lda_x = 0
    lda_c = 0
    disable_lda_x = False
    disable_lda_c = False
    disable_gga_x = False
    disable_gga_c = False
    matched = False

    for tok in tokens:
        if tok in ("NOX", "HF"):
            disable_lda_x = True
            matched = True
        if tok == "NOC":
            disable_lda_c = True
            matched = True
        if tok == "NOGX":
            disable_gga_x = True
            gga_x = 0
            matched = True
        if tok == "NOGC":
            disable_gga_c = True
            gga_c = 0
            matched = True
        if tok in _GGA_X_TOKENS and not disable_gga_x:
            gga_x = _GGA_X_TOKENS[tok]
            matched = True
        if tok in _GGA_C_TOKENS and not disable_gga_c:
            gga_c = _GGA_C_TOKENS[tok]
            matched = True
        if tok in _LDA_X_TOKENS and not lda_x:
            lda_x = _LDA_X_TOKENS[tok]
            matched = True
        if tok in _LDA_C_TOKENS:
            lda_c = _LDA_C_TOKENS[tok]
            matched = True

    if not matched:
        return xc_kind_from_yambo_id(pbe_id), pbe_id

    if gga_x or gga_c:
        x_id = gga_x
        c_id = gga_c
    else:
        x_id = 0 if disable_lda_x else lda_x
        c_id = 0 if disable_lda_c else lda_c

    yambo_id = x_id * XC_FACTOR + c_id
    return xc_kind_from_yambo_id(yambo_id), yambo_id


# ============================================================================
# Norm-Conserving Pseudopotential Representation & KB Projectors
# ============================================================================

def _quadrature_weights(r: np.ndarray) -> np.ndarray:
    """Compute exact composite Simpson weights for a (possibly non-uniform) radial grid."""
    n = len(r)
    if n < 2:
        return np.zeros_like(r, dtype=float)
    if n == 2:
        h = 0.5 * (r[1] - r[0])
        return np.array([h, h], dtype=float)
    w = np.zeros(n, dtype=float)
    # Vectorized composite non-uniform Simpson rule on pairs (2k, 2k+1, 2k+2)
    last_pair_end = n - 1 if n % 2 == 1 else n - 2
    h0 = r[1:last_pair_end:2] - r[0:last_pair_end - 1:2]
    h1 = r[2:last_pair_end + 1:2] - r[1:last_pair_end:2]
    hs = h0 + h1
    valid = (h0 > 0.0) & (h1 > 0.0)
    safe_h0 = np.where(valid, h0, 1.0)
    safe_h1 = np.where(valid, h1, 1.0)
    w0 = np.where(valid, (hs / 6.0) * (2.0 - safe_h1 / safe_h0), 0.5 * h0)
    w1 = np.where(valid, (hs / 6.0) * (hs * hs / (safe_h0 * safe_h1)), 0.5 * hs)
    w2 = np.where(valid, (hs / 6.0) * (2.0 - safe_h0 / safe_h1), 0.5 * h1)
    w[0:last_pair_end - 1:2] += w0
    w[1:last_pair_end:2] += w1
    w[2:last_pair_end + 1:2] += w2
    if n % 2 == 0:
        # Match SciPy's simpson() final interval using last 3 points (n-3, n-2, n-1)
        h0_end = r[-2] - r[-3]
        h1_end = r[-1] - r[-2]
        hs_end = h0_end + h1_end
        if h0_end > 0.0 and h1_end > 0.0:
            w[-1] += (2.0 * h1_end * h1_end + 3.0 * h0_end * h1_end) / (6.0 * hs_end)
            w[-2] += (h1_end * h1_end + 3.0 * h0_end * h1_end) / (6.0 * h0_end)
            w[-3] -= (h1_end * h1_end * h1_end) / (6.0 * h0_end * hs_end)
        else:
            w[-2] += 0.5 * h1_end
            w[-1] += 0.5 * h1_end
    return w


class Pseudopotential:
    """
    Code-agnostic representation of a **norm-conserving** pseudopotential,
    strictly following Yambo's ``p2y`` / UPF internal conventions:

    - ``r``: radial mesh in **Bohr**, shape ``(nmesh,)``, monotonically increasing with ``r[0] >= 0``.
    - ``wmesh``: optional radial integration weights (e.g. UPF ``PP_RAB``). When supplied,
      integrals use composite Simpson 1/3 weights with unit index step on ``f * wmesh``.
      Otherwise composite Simpson integration over ``x=r`` is used (accurate on non-uniform grids).
    - ``beta[i]``: radial projector **u_i(r) = r * beta_i(r)** normalized as
      ``integral u_i(r)^2 dr = 1`` (identical to UPF ``PP_BETA`` and PSP8 projector columns).
    - ``d[i]``: Kleinman-Bylander energy **D_i in Rydberg** (identical to UPF ``PP_DIJ``).
    - ``lbeta[i]``: orbital angular momentum ``l`` (int).
    - ``jbeta[i]``: total angular momentum ``j = l ± 1/2`` (float) when ``has_so=True``, else ``None``.
    - ``has_so``: True iff projectors are fully relativistic ``|l, j>`` projectors.
    - ``rho_nlcc``: core charge density **rho_core(r)** (NOT multiplied by ``4*pi`` or ``r^2``;
      identical to UPF ``PP_NLCC``).
    """

    def __init__(
        self,
        z_valence,
        number_of_proj,
        is_ultrasoft,
        r,
        rho_nlcc,
        beta,
        lbeta,
        d_matrix,
        jbeta=None,
        has_so=False,
        beta_so=None,
        lbeta_so=None,
        d_matrix_so=None,
        wmesh=None,
        is_paw=False,
    ):
        if is_ultrasoft or is_paw:
            raise ValueError(
                "Only norm-conserving (NC) pseudopotentials are supported; "
                f"got is_ultrasoft={is_ultrasoft}, is_paw={is_paw}."
            )

        self.z_valence = float(z_valence)
        self.is_ultrasoft = False
        self.is_paw = False

        # Mesh
        self.r = np.asarray(r, dtype=np.float64)
        self.nmesh = len(self.r)
        self.wmesh = np.asarray(wmesh, dtype=np.float64) if wmesh is not None else None
        if self.wmesh is not None and len(self.wmesh) != self.nmesh:
            raise ValueError(
                f"wmesh length ({len(self.wmesh)}) does not match radial grid length ({self.nmesh})."
            )

        # NLCC (stored as rho_core(r), matching UPF PP_NLCC)
        if rho_nlcc is not None:
            nlcc_arr = np.asarray(rho_nlcc, dtype=np.float64)
            if len(nlcc_arr) < self.nmesh:
                nlcc_arr = np.pad(nlcc_arr, (0, self.nmesh - len(nlcc_arr)), 'constant')
            elif len(nlcc_arr) > self.nmesh:
                nlcc_arr = nlcc_arr[:self.nmesh]
            self.rho_nlcc = nlcc_arr
            self.has_nlcc = bool(np.any(np.abs(nlcc_arr) > 0.0))
        else:
            self.rho_nlcc = None
            self.has_nlcc = False

        # Ensure scalar projectors are float64 arrays padded to nmesh
        sc_beta = [self._pad_to_mesh(b) for b in beta]
        sc_lbeta = [int(round(l)) for l in lbeta]
        sc_d = np.asarray(d_matrix, dtype=np.float64)

        # Spin-orbit combination from (SR, SO) -> canonical orthonormal |l, j>
        if beta_so is not None and len(beta_so) > 0:
            so_beta = [self._pad_to_mesh(b) for b in beta_so]
            so_lbeta = [int(round(l)) for l in lbeta_so]
            so_d = np.asarray(d_matrix_so, dtype=np.float64)
            self.has_so = True
            self._combine_spin_orbit(sc_beta, sc_lbeta, sc_d, so_beta, so_lbeta, so_d)
        else:
            self.has_so = bool(has_so)
            self.beta = sc_beta
            self.lbeta = sc_lbeta
            if self.has_so:
                if jbeta is None or len(jbeta) != len(sc_beta):
                    raise ValueError(
                        "jbeta with one entry per projector is required when has_so=True."
                    )
                self.jbeta = [float(j) for j in jbeta]
            else:
                self.jbeta = [float(j) for j in jbeta] if jbeta is not None else None
            self.d = sc_d

        self.number_of_proj = len(self.beta)

    def _pad_to_mesh(self, arr) -> np.ndarray:
        a = np.asarray(arr, dtype=np.float64)
        if len(a) < self.nmesh:
            a = np.pad(a, (0, self.nmesh - len(a)), 'constant')
        elif len(a) > self.nmesh:
            a = a[:self.nmesh]
        return a

    def _integrate(self, y: np.ndarray, axis: int = -1) -> np.ndarray:
        """Integrate along ``axis`` using Simpson 1/3 with quadratic closing panel on even grids."""
        if self.wmesh is not None:
            # Broadcast wmesh along `axis`
            shape = [1] * y.ndim
            shape[axis] = self.nmesh
            fw = y * self.wmesh.reshape(shape)
            n = fw.shape[axis]
            if n < 3:
                axis_norm = axis if axis >= 0 else fw.ndim + axis
                out_shape = fw.shape[:axis_norm] + fw.shape[axis_norm + 1:]
                return np.zeros(out_shape, dtype=fw.dtype)
            sl = [slice(None)] * fw.ndim
            sl[axis] = 0
            total = fw[tuple(sl)].copy()
            sl[axis] = slice(1, n - 1, 2)
            total = total + 4.0 * np.sum(fw[tuple(sl)], axis=axis)
            sl[axis] = slice(2, n - 1, 2)
            total = total + 2.0 * np.sum(fw[tuple(sl)], axis=axis)
            if n % 2 != 0:
                sl[axis] = n - 1
                total = total + fw[tuple(sl)]
            else:
                sl[axis] = n - 3
                total = total - 0.25 * fw[tuple(sl)]
                sl[axis] = n - 2
                total = total + fw[tuple(sl)]
                sl[axis] = n - 1
                total = total + 1.25 * fw[tuple(sl)]
            return total / 3.0
        return simpson(y, x=self.r, axis=axis)

    def _integration_weights(self) -> np.ndarray:
        """Return 1D quadrature weights matching ``self._integrate``."""
        if self.wmesh is not None:
            n = self.nmesh
            if n < 3:
                return np.zeros(n, dtype=np.float64)
            sw = np.zeros(n, dtype=np.float64)
            sw[0] = 1.0
            sw[1:n - 1:2] = 4.0
            sw[2:n - 1:2] = 2.0
            if n % 2 != 0:
                sw[n - 1] = 1.0
            else:
                sw[n - 3] -= 0.25
                sw[n - 2] += 1.0
                sw[n - 1] += 1.25
            return (sw / 3.0) * self.wmesh
        return _quadrature_weights(self.r)

    def _diagonalize_lj_channel(self, u_list, e_list, tol_rel: float = 1e-10):
        """
        Reduce an arbitrary (possibly non-orthogonal / overcomplete) separable radial
        operator ``V = sum_p e_p |u_p><u_p|`` into a minimal orthonormal ``|u'_k>`` basis
        satisfying ``integral u'_k(r) u'_k'(r) dr = delta_{k,k'}`` and
        ``V = sum_k e'_k |u'_k><u'_k|``.
        """
        if not u_list:
            return [], []

        U = np.column_stack(u_list)  # (nmesh, m)
        E = np.asarray(e_list, dtype=np.float64)
        w = self._integration_weights()

        # Weighted inner-product Gram matrix G_{pq} = int U_p(r) U_q(r) dr
        G = U.T @ (U * w[:, np.newaxis])
        G = 0.5 * (G + G.T)
        g_evals, g_evecs = np.linalg.eigh(G)

        g_max = np.max(g_evals) if len(g_evals) > 0 else 0.0
        if g_max <= 0.0:
            return [], []
        keep_g = g_evals > 1e-12 * g_max
        Q = g_evecs[:, keep_g]
        lam = g_evals[keep_g]
        sqrt_lam = np.sqrt(lam)

        # Orthonormal basis P = U @ Q @ diag(lam^(-1/2)) and projection W = Q @ diag(lam^(1/2))
        P = (U @ Q) / sqrt_lam[np.newaxis, :]
        W = Q * sqrt_lam[np.newaxis, :]

        # Operator matrix H = W^T diag(E) W in the orthonormal basis P
        H = (W.T * E[np.newaxis, :]) @ W
        H = 0.5 * (H + H.T)
        h_evals, h_evecs = np.linalg.eigh(H)

        h_max = np.max(np.abs(h_evals)) if len(h_evals) > 0 else 0.0
        if h_max == 0.0:
            return [], []
        keep_h = np.abs(h_evals) > tol_rel * max(1.0, h_max)
        if not np.any(keep_h):
            return [], []

        U_canon = P @ h_evecs[:, keep_h]
        E_canon = h_evals[keep_h]

        # Re-normalize strictly under self._integrate and ensure deterministic sign
        out_u = []
        out_e = []
        for k in range(len(E_canon)):
            uk = U_canon[:, k].copy()
            norm2 = float(self._integrate(uk * uk))
            if norm2 > 0.0:
                uk /= np.sqrt(norm2)
            # Deterministic sign: largest-magnitude entry positive
            idx_max = int(np.argmax(np.abs(uk)))
            if uk[idx_max] < 0.0:
                uk = -uk
            out_u.append(uk)
            out_e.append(float(E_canon[k]))
        return out_u, out_e

    def _combine_spin_orbit(self, sc_beta, sc_lbeta, sc_d, so_beta, so_lbeta, so_d):
        """
        Convert ONCVPSP/PSML/PSP8 scalar-relativistic (``V_SR``) and spin-orbit (``V_SO``)
        projectors defined by::

            V_l = V_SR,l + (L . S) V_SO,l
            V_{l, j=l+1/2} = V_SR,l + (l / 2) V_SO,l
            V_{l, j=l-1/2} = V_SR,l - ((l + 1) / 2) V_SO,l

        into the exact canonical orthonormal ``|l, j>`` basis expected by Yambo's ``p2y``
        (``ns.kb_pp_pwscf`` with ``PP_TABLE(2, is, ib) = 2*j``).

        Note: both ``sc_beta`` and ``so_beta`` must already be in the ``u(r) = r * beta(r)``
        convention, and ``sc_d`` / ``so_d`` must be in Rydberg.
        """
        self.beta = []
        self.lbeta = []
        self.jbeta = []
        d_diag = []

        all_l = sorted(set(sc_lbeta) | set(so_lbeta))
        for l in all_l:
            sc_idx = [i for i, x in enumerate(sc_lbeta) if x == l]
            sc_b = [sc_beta[i] for i in sc_idx]
            sc_e = [float(sc_d[i]) for i in sc_idx]

            so_idx = [i for i, x in enumerate(so_lbeta) if x == l]
            so_b = [so_beta[i] for i in so_idx]
            so_e = [float(so_d[i]) for i in so_idx]

            if l == 0:
                u_out, e_out = self._diagonalize_lj_channel(sc_b, sc_e)
                for b, e in zip(u_out, e_out):
                    self.beta.append(b)
                    self.lbeta.append(0)
                    self.jbeta.append(0.5)
                    d_diag.append(e)
            else:
                # j = l - 1/2 : L.S eigenvalue = -(l + 1) / 2
                c_minus = -(l + 1.0) / 2.0
                u_m, e_m = self._diagonalize_lj_channel(
                    sc_b + so_b, sc_e + [c_minus * e for e in so_e]
                )
                for b, e in zip(u_m, e_m):
                    self.beta.append(b)
                    self.lbeta.append(l)
                    self.jbeta.append(l - 0.5)
                    d_diag.append(e)

                # j = l + 1/2 : L.S eigenvalue = +l / 2
                c_plus = l / 2.0
                u_p, e_p = self._diagonalize_lj_channel(
                    sc_b + so_b, sc_e + [c_plus * e for e in so_e]
                )
                for b, e in zip(u_p, e_p):
                    self.beta.append(b)
                    self.lbeta.append(l)
                    self.jbeta.append(l + 0.5)
                    d_diag.append(e)

        self.d = np.asarray(d_diag, dtype=np.float64)

    def _build_splines(self, q_max: float):
        """
        Build dense 1D CubicSpline interpolation tables for the spherical Bessel transforms::

            f_l(q) = 4 * pi * int_0^inf u_beta(r) * r * j_l(q * r) dr

        and their exact analytical derivatives ``df_l / dq``.
        Uses chunking along ``q`` to keep peak memory small even for large cutoffs.
        """
        dq = 0.005
        q_grid_max = float(q_max) + 2.0
        q_grid = np.arange(0.0, q_grid_max + 0.5 * dq, dq)
        nq = len(q_grid)
        nbeta = self.number_of_proj
        r_grid = self.r

        fl_table = np.zeros((nq, nbeta), dtype=np.float64)
        df_table = np.zeros((nq, nbeta), dtype=np.float64)
        w = self._integration_weights()

        # Group projectors by angular momentum l so spherical_jn is evaluated once per l
        by_l = {}
        for ibeta, l in enumerate(self.lbeta):
            by_l.setdefault(l, []).append(ibeta)

        chunk = 256
        for l, idx_l in by_l.items():
            B_l = np.column_stack([self.beta[ib] * r_grid * w for ib in idx_l])
            B_lr = B_l * r_grid[:, np.newaxis]

            for i0 in range(0, nq, chunk):
                i1 = min(nq, i0 + chunk)
                q_c = q_grid[i0:i1]
                qr = q_c[:, np.newaxis] * r_grid[np.newaxis, :]
                jl = spherical_jn(l, qr)
                jl_der = spherical_jn(l, qr, derivative=True)

                fl_table[i0:i1, idx_l] = (4.0 * np.pi) * (jl @ B_l)
                df_table[i0:i1, idx_l] = (4.0 * np.pi) * (jl_der @ B_lr)

        self._q_spline_fl = CubicSpline(q_grid, fl_table, axis=0)
        self._q_spline_df = CubicSpline(q_grid, df_table, axis=0)
        self._spline_qmax = q_grid_max - 1.0

    def _build_nlcc_spline(self, q_max: float):
        """Build dense 1D CubicSpline table for the NLCC radial Fourier transform."""
        dq = 0.005
        q_grid_max = float(q_max) + 2.0
        q_grid = np.arange(0.0, q_grid_max + 0.5 * dq, dq)
        nq = len(q_grid)
        r_grid = self.r
        rho_r2w = self.rho_nlcc * (r_grid ** 2) * self._integration_weights()

        nlcc_table = np.zeros(nq, dtype=np.float64)
        chunk = 256
        for i0 in range(0, nq, chunk):
            i1 = min(nq, i0 + chunk)
            qr = q_grid[i0:i1, np.newaxis] * r_grid[np.newaxis, :]
            j0 = spherical_jn(0, qr)
            nlcc_table[i0:i1] = (4.0 * np.pi) * (j0 @ rho_r2w)

        self._nlcc_spline = CubicSpline(q_grid, nlcc_table)
        self._nlcc_spline_qmax = q_grid_max - 1.0

    def compute_kb_projectors(self, gvectors_norm, omega):
        """
        Compute Kleinman-Bylander projectors ``pp_kb(q)`` and derivatives ``pp_kbd(q)``::

            kb_E = D_i / (2 * Omega)    (Ry -> Ha, divided by cell volume)
            pp_kb(q)  = sqrt(|kb_E|) * f_l(q)
            pp_kbd(q) = sqrt(|kb_E|) * df_l(q) / dq   (zeroed for q < 1e-5 where q_hat is undefined)

        Returns
        -------
        pp_kb : np.ndarray, shape ``(ng, number_of_proj)``
        pp_kbd : np.ndarray, shape ``(ng, number_of_proj)``
        kb_E : np.ndarray, shape ``(number_of_proj,)``
        """
        gvectors_norm = np.asarray(gvectors_norm, dtype=np.float64)
        ng = len(gvectors_norm)
        nbeta = self.number_of_proj
        kb_E = self.d / float(omega) * 0.5  # Ry -> Ha

        if ng == 0 or nbeta == 0:
            return (
                np.zeros((ng, nbeta), dtype=np.float64),
                np.zeros((ng, nbeta), dtype=np.float64),
                kb_E,
            )

        q_max = float(np.max(gvectors_norm))
        if not hasattr(self, '_spline_qmax') or q_max > self._spline_qmax:
            self._build_splines(q_max)

        fl_all = self._q_spline_fl(gvectors_norm)   # (ng, nbeta)
        dfl_all = self._q_spline_df(gvectors_norm)  # (ng, nbeta)
        q_is_zero = gvectors_norm < 1e-5
        if np.any(q_is_zero):
            l_pos = np.asarray(self.lbeta, dtype=np.int32) > 0
            if np.any(l_pos):
                fl_all[np.ix_(q_is_zero, l_pos)] = 0.0
            dfl_all[q_is_zero, :] = 0.0

        pref = np.sqrt(np.abs(kb_E))[np.newaxis, :]
        pp_kb = fl_all * pref
        pp_kbd = dfl_all * pref
        return pp_kb, pp_kbd, kb_E

    def compute_nlcc(self, gvectors_norm):
        """
        Compute the Non-Linear Core Correction transform on ``q = |G|``::

            rho_nlcc(q) = 4 * pi * int_0^inf rho_core(r) * r^2 * j_0(q * r) dr

        Returns ``None`` if ``has_nlcc`` is False.
        """
        if not self.has_nlcc:
            return None

        gvectors_norm = np.asarray(gvectors_norm, dtype=np.float64)
        if len(gvectors_norm) == 0:
            return np.zeros(0, dtype=np.float64)

        q_max = float(np.max(gvectors_norm))
        if not hasattr(self, '_nlcc_spline_qmax') or q_max > self._nlcc_spline_qmax:
            self._build_nlcc_spline(q_max)

        return self._nlcc_spline(gvectors_norm)


# ============================================================================
# Core Intermediate Data Model (input schema for YamboWriter)
# ============================================================================

@dataclass
class Geometry:
    """
    Core geometry data independent of the DFT code.

    Unified conventions (matching Yambo / p2y):
    - ``lattice_vectors``: shape ``(3, 3)`` in **Bohr**, rows are a1, a2, a3.
    - ``alat``: characteristic lattice constant in **Bohr** (``max(|a_i|)`` used as fallback).
    - ``atomic_positions``: shape ``(nat, 3)`` in **Cartesian Bohr**.
    - ``atomic_species``: unique species tags of length ``ntype``.
    - ``atomic_numbers``: actual nuclear charge Z for each atom, length ``nat``.
    - ``species_indices``: 1-based species index (``1..ntype``) for each atom, length ``nat``.
    - ``species_z``: actual nuclear charge Z for each species, length ``ntype``.
    - ``atomic_masses``: atomic mass per species in atomic units (electron masses), length ``ntype``.
    """
    alat: float
    lattice_vectors: np.ndarray
    atomic_positions: np.ndarray
    atomic_species: List[str]
    atomic_numbers: List[int]
    atomic_masses: Optional[List[float]] = None
    species_indices: Optional[List[int]] = None
    species_z: Optional[List[int]] = None

    def get_species_indices(self) -> List[int]:
        if self.species_indices is not None:
            return self.species_indices
        # Fallback if a caller left species_indices unset and stored 1..ntype in atomic_numbers
        ntype = len(self.atomic_species)
        if all(1 <= z <= ntype for z in self.atomic_numbers):
            return list(self.atomic_numbers)
        if self.species_z is not None:
            z_to_idx = {z: i + 1 for i, z in enumerate(self.species_z)}
            return [z_to_idx[z] for z in self.atomic_numbers]
        raise ValueError("Geometry.species_indices is required to map atoms to species.")

    def get_species_z(self) -> List[int]:
        if self.species_z is not None:
            return list(self.species_z)
        return [symbol_to_z(sp) for sp in self.atomic_species]


@dataclass
class Symmetry:
    """
    Symmetry operations of the crystal lattice.

    Attributes
    ----------
    nsym : int
        Number of spatial (or magnetic) symmetry operations before TR doubling.
    rotations : np.ndarray
        Shape ``(nsym, 3, 3)``. Integer rotation matrices in crystal lattice basis
        such that ``S_cart = a.T @ S_cryst @ inv(a.T)`` with rows of ``a`` equal to
        ``a1, a2, a3``.
    translations : np.ndarray
        Shape ``(nsym, 3)``. Fractional translations associated with the operations.
    time_reversal : bool
        Whether time-reversal symmetry is allowed for the system.
    t_rev : np.ndarray, optional
        Shape ``(nsym,)``. Magnetic time-reversal flag (0 or 1) per operation.
    """
    nsym: int
    rotations: np.ndarray
    translations: np.ndarray
    time_reversal: bool
    t_rev: Optional[np.ndarray] = None


@dataclass
class Electrons:
    """
    Electronic structure metadata.

    Attributes
    ----------
    nelec : float
        Total number of electrons in the cell.
    nspin : int
        Number of collinear spin polarizations (``n_sp_pol`` in Yambo: 1 for unpolarized or noncollinear/SOC, 2 for LSDA).
    nspinor : int
        Number of spinor components (``n_spinor`` in Yambo: 1 for scalar, 2 for noncollinear/SOC).
    nbnd : int
        Number of Kohn-Sham bands per spin polarization.
    fermi_energy : float
        Fermi energy in Hartree.
    temperature : float
        Electronic smearing temperature in Hartree (matches Yambo's ``input_GS_Tel``).
    xc_kind : int
        Yambo/LibXC XC kind (e.g. 3 for exchange+correlation).
    xc_functional : int
        Yambo/LibXC functional code (e.g. 101130 for PBE).
    exx_fraction : float
        Exact exchange fraction for hybrid functionals.
    exx_screening : float
        Range-separation screening parameter for hybrid functionals.
    """
    nelec: float
    nspin: int
    nspinor: int
    nbnd: int
    fermi_energy: float
    temperature: float = 0.0
    xc_kind: int = 3
    xc_functional: int = 101130
    exx_fraction: float = 0.0
    exx_screening: float = 0.0


@dataclass
class Kpoints:
    """
    K-point grid information in reciprocal space.

    Unified convention:
    - ``kpts``: shape ``(nk, 3)`` in **reduced (fractional / crystal) reciprocal lattice coordinates (RLU)**,
      so that ``k_cart (Bohr^-1) = kpts @ b`` where rows of ``b`` are ``b1, b2, b3``.
    """
    nk: int
    kpts: np.ndarray
    weights: np.ndarray


@dataclass
class KpointWavefunction:
    """
    Data payload for a batch of bands at a single ``(k_index, ispin)``.

    Unified conventions:
    - ``k_index``: 0-based ``0 .. nk-1``.
    - ``ispin``: 0-based ``0 .. nspin-1``.
    - ``ibnd_start``, ``ibnd_end``: 0-based half-open band slice ``[ibnd_start, ibnd_end)``.
    - ``gvectors``: shape ``(ng_k, 3)``, int32 Miller indices ``(h, k, l)``.
    - ``eigenvalues``: shape ``(n_batch,)`` in **Hartree**.
    - ``occupations``: shape ``(n_batch,)``.
    - ``coefficients``: shape ``(n_batch, nspinor, ng_k)`` complex, or ``None`` when ``load_coefs=False``.
    """
    k_index: int
    ispin: int
    ibnd_start: int
    ibnd_end: int
    gvectors: np.ndarray
    eigenvalues: np.ndarray
    occupations: np.ndarray
    coefficients: Optional[np.ndarray]


@dataclass
class CoreData:
    """
    Top-level container for intermediate parsed DFT data consumed by ``YamboWriter``.
    """
    geometry: Geometry
    symmetry: Symmetry
    electrons: Electrons
    kpoints: Kpoints
    get_wavefunctions: Callable[[bool], Iterator[KpointWavefunction]]
    pseudopotentials: Optional[Dict[str, Pseudopotential]] = None
    rho_gvectors: Optional[np.ndarray] = None
    ecutwfc: Optional[float] = None


# ============================================================================
# Abstract Parser Interface
# ============================================================================

class BaseParser(ABC):
    """
    Abstract base class for DFT parsers producing :class:`CoreData`.

    Subclasses implement :meth:`parse` to read code-specific output files and
    expose wavefunctions lazily via ``CoreData.get_wavefunctions``.
    """

    def __init__(self, input_dir: str, precision_types: Dict[str, Any]):
        """
        Initialize the parser.

        Parameters
        ----------
        input_dir : str
            Path to the directory containing input calculation files.
        precision_types : dict
            Mapping with keys ``'float'``, ``'complex'``, and ``'name'``
            (``'single'`` or ``'double'``).
        """
        self.input_dir = Path(input_dir)
        self.precision_types = precision_types

    @abstractmethod
    def parse(self) -> CoreData:
        """
        Parse metadata and return a populated :class:`CoreData` instance.

        Wavefunctions should not be loaded eagerly into memory; instead,
        populate ``CoreData.get_wavefunctions`` with a factory returning an
        iterator over :class:`KpointWavefunction` batches.

        Returns
        -------
        CoreData
            Intermediate dataset ready to pass to :class:`YamboWriter`.
        """
        pass


# ============================================================================
# UPF v1 Parser (BSD-2-Clause: Anton Kozhevnikov, Thomas Schulthess)
# ============================================================================

def _make_upf1_parser():
    # Copyright (c) 2013 Anton Kozhevnikov, Thomas Schulthess
    # All rights reserved.
    #
    # Redistribution and use in source and binary forms, with or without modification, are permitted provided that
    # the following conditions are met:
    #
    # 1. Redistributions of source code must retain the above copyright notice, this list of conditions and the
    #    following disclaimer.
    # 2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions
    #    and the following disclaimer in the documentation and/or other materials provided with the distribution.
    #
    # THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED
    # WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
    # PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR
    # ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
    # PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
    # CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR
    # OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.



    def warning(*args, **kwargs):
        print(*args, file=sys.stderr, **kwargs)


    def read_until(fin, tag):
        while True:
            line = fin.readline()
            if not line:
                raise ValueError(f"Unexpected end of file while searching for '{tag}'")
            if tag in line:
                return


    def read_mesh_data(in_file, npoints):
        out_data = []
        while len(out_data) < npoints:
            line = in_file.readline()
            if not line:
                raise EOFError(
                    f"Unexpected end of file after reading {len(out_data)}/{npoints} mesh points"
                )
            out_data.extend(float(tok) for tok in line.split())
        return out_data[:npoints]


    def parse_header(upf_dict, upf_str):
        upf_dict["header"] = {}
        upf = io.StringIO(upf_str)
        read_until(upf, "<PP_HEADER>")

        s = upf.readline().split()
        # upf_dict["header"]["version"] = int(s[0]);

        s = upf.readline().split()
        upf_dict["header"]["element"] = s[0].strip()

        s = upf.readline().split()
        upf_dict["header"]["pseudo_type"] = s[0]

        s = upf.readline().split()
        upf_dict["header"]["core_correction"] = (s[0][0] == "T" or s[0][0] == "t") or 0

        s = upf.readline()
        # upf_dict["header"]["dft"] = s[:20]

        s = upf.readline().split()
        upf_dict["header"]["z_valence"] = float(s[0])

        s = upf.readline().split()
        # upf_dict["header"]["etotps"] = float(s[0])

        s = upf.readline().split()
        # upf_dict["header"]["ecutwfc"] = float(s[0])
        # upf_dict["header"]["ecutrho"] = float(s[1])

        s = upf.readline().split()
        upf_dict["header"]["l_max"] = int(s[0])

        s = upf.readline().split()
        upf_dict["header"]["mesh_size"] = int(s[0])

        s = upf.readline().split()
        upf_dict["header"]["number_of_wfc"] = int(s[0])
        upf_dict["header"]["number_of_proj"] = int(s[1])

        upf.readline()

        # upf_dict["header"]["wavefunctions"] = []
        # for i in range(upf_dict["header"]["nwfc"]):
        #    upf_dict["header"]["wavefunctions"].append({})
        #    s = upf.readline().split()
        #    upf_dict["header"]["wavefunctions"][i]["els"] = s[0]
        #    upf_dict["header"]["wavefunctions"][i]["lchi"] = int(s[1])
        #    upf_dict["header"]["wavefunctions"][i]["oc"] = float(s[2])

        upf.close()


    def parse_mesh(upf_dict, upf_str):
        """Parse radial grid ``<PP_R>`` and integration weights ``<PP_RAB>``."""
        upf = io.StringIO(upf_str)
        read_until(upf, "<PP_R>")
        upf_dict["radial_grid"] = read_mesh_data(upf, upf_dict["header"]["mesh_size"])

        read_until(upf, "<PP_RAB>")
        upf_dict["radial_grid_weights"] = read_mesh_data(upf, upf_dict["header"]["mesh_size"])

        upf.close()


    def parse_nlcc(upf_dict, upf_str):
        """Parse non-linear core correction charge density ``<PP_NLCC>``."""
        upf = io.StringIO(upf_str)
        read_until(upf, "<PP_NLCC>")
        upf_dict["core_charge_density"] = read_mesh_data(
            upf, upf_dict["header"]["mesh_size"]
        )

        upf.close()


    def parse_local(upf_dict, upf_str):
        """Parse local pseudopotential ``<PP_LOCAL>`` and convert Ry to Ha."""
        upf_dict["local_potential"] = []
        upf = io.StringIO(upf_str)

        read_until(upf, "<PP_LOCAL>")
        vloc = read_mesh_data(upf, upf_dict["header"]["mesh_size"])
        upf_dict["local_potential"] = [v / 2 for v in vloc]

        upf.close()


    def parse_non_local(upf_dict, upf_str):
        """Parse nonlocal beta projectors, ``<PP_DIJ>``, and (for US) ``<PP_QIJ>``."""
        upf_dict["beta_projectors"] = []
        upf_dict["D_ion"] = []

        nb = upf_dict["header"]["number_of_proj"]
        if nb == 0:
            return

        upf = io.StringIO(upf_str)
        read_until(upf, "<PP_NONLOCAL>")
        for i in range(upf_dict["header"]["number_of_proj"]):
            read_until(upf, "<PP_BETA>")
            upf_dict["beta_projectors"].append({})
            upf_dict["beta_projectors"][i]["label"] = ""
            s = upf.readline().split()
            upf_dict["beta_projectors"][i]["angular_momentum"] = int(s[1])
            s = upf.readline()
            # upf_dict['beta_projectors'][i]['cutoff_radius_index'] = int(s.split()[0])
            nr = int(s.split()[0])
            beta = read_mesh_data(upf, nr)

            upf_dict["beta_projectors"][i][
                "radial_function"
            ] = beta  # read_mesh_data(upf, upf_dict['beta_projectors'][i]['cutoff_radius_index'])

            upf_dict["beta_projectors"][i]["cutoff_radius"] = 0.0
            upf_dict["beta_projectors"][i]["ultrasoft_cutoff_radius"] = 0.0

            # line = upf.readline()
            # if not "</PP_BETA>" in line:
            # s = line.split()
            # upf_dict['beta_projectors'][i]['cutoff_radius'] = float(s[0])
            # upf_dict['beta_projectors'][i]['ultrasoft_cutoff_radius'] = float(s[1])
            # s = upf.readline().split()
            # if not "</PP_BETA>" in line: upf_dict['beta_projectors'][i]['els_beta'] = float(s[0])

        nb = upf_dict["header"]["number_of_proj"]
        dij = [0 for i in range(nb * nb)]
        read_until(upf, "<PP_DIJ>")
        s = upf.readline().split()
        nd = int(s[0])
        for k in range(nd):
            s = upf.readline().split()
            i = int(s[0]) - 1
            j = int(s[1]) - 1
            dij[i * nb + j] = float(s[2]) / 2  # convert to Hartree
            dij[j * nb + i] = float(s[2]) / 2  # convert to Hartree

        upf_dict["D_ion"] = dij

        if upf_dict["header"]["pseudo_type"] != "US":
            return

        upf_dict["augmentation"] = []

        read_until(upf, "<PP_QIJ>")
        s = upf.readline().split()
        num_q_coef = int(s[0])

        if num_q_coef != 0:
            R_inner = []
            read_until(upf, "<PP_RINNER>")
            for i in range(2 * upf_dict["header"]["l_max"] + 1):
                s = upf.readline().split()
                R_inner.append(float(s[1]))
            read_until(upf, "</PP_RINNER>")

        nb = upf_dict["header"]["number_of_proj"]
        l_max = upf_dict["header"]["l_max"]

        for i in range(nb):
            li = upf_dict["beta_projectors"][i]["angular_momentum"]
            for j in range(i, nb):
                lj = upf_dict["beta_projectors"][j]["angular_momentum"]

                s = upf.readline().split()
                if int(s[2]) != lj:
                    raise ValueError(f"Inconsistent angular momentum in UPF1 Q_ij: {s[2]} != {lj}")

                if int(s[0]) != i + 1 or int(s[1]) != j + 1:
                    raise ValueError(f"Inconsistent ij indices in UPF1 Q_ij: ({s[0]}, {s[1]}) != ({i + 1}, {j + 1})")

                s = upf.readline().split()

                qij = read_mesh_data(upf, upf_dict["header"]["mesh_size"])

                if num_q_coef > 0:
                    read_until(upf, "<PP_QFCOEF>")

                    q_coefs = read_mesh_data(upf, num_q_coef * (2 * l_max + 1))

                    read_until(upf, "</PP_QFCOEF>")

                if num_q_coef > 0:
                    # constuct Qij(r) for each l
                    for l in range(abs(li - lj), li + lj + 1):
                        if (li + lj + l) % 2 == 0:
                            qij_fixed = [
                                qij[k] for k in range(upf_dict["header"]["mesh_size"])
                            ]

                            for ir in range(upf_dict["header"]["mesh_size"]):
                                x = upf_dict["radial_grid"][ir]
                                x2 = x * x
                                if x < R_inner[l]:
                                    qij_fixed[ir] = q_coefs[0 + l * num_q_coef]
                                    for n in range(1, num_q_coef):
                                        qij_fixed[ir] += (
                                            q_coefs[n + l * num_q_coef] * x2**n
                                        )
                                    qij_fixed[ir] *= x ** (l + 2)

                            qij_dict = {}
                            qij_dict["radial_function"] = qij_fixed
                            qij_dict["i"] = i
                            qij_dict["j"] = j
                            qij_dict["angular_momentum"] = l
                            upf_dict["augmentation"].append(qij_dict)

        upf.close()


    def parse_pswfc(upf_dict, upf_str):
        """Parse pseudo-atomic wavefunctions ``<PP_PSWFC>``."""
        upf_dict["atomic_wave_functions"] = []

        upf = io.StringIO(upf_str)
        read_until(upf, "<PP_PSWFC>")
        for i in range(upf_dict["header"]["number_of_wfc"]):
            wf = {}
            s = upf.readline().split()
            wf["label"] = s[0]
            wf["angular_momentum"] = int(s[1])
            wf["occupation"] = float(s[2])

            wf["radial_function"] = read_mesh_data(upf, upf_dict["header"]["mesh_size"])
            upf_dict["atomic_wave_functions"].append(wf)
        upf.close()


    def parse_rhoatom(upf_dict, upf_str):
        """Parse atomic total charge density ``<PP_RHOATOM>``."""
        upf = io.StringIO(upf_str)
        read_until(upf, "<PP_RHOATOM>")
        upf_dict["total_charge_density"] = read_mesh_data(
            upf, upf_dict["header"]["mesh_size"]
        )

        upf.close()


    def parse_addinfo(upf_dict, upf_str):
        """Parse UPF v1 ``<PP_ADDINFO>`` section for relativistic ``j`` values."""
        upf = io.StringIO(upf_str)
        try:
            read_until(upf, "<PP_ADDINFO>")
            nwfc = upf_dict["header"]["number_of_wfc"]
            nbeta = upf_dict["header"]["number_of_proj"]

            wfc_j = []
            for _ in range(nwfc):
                parts = upf.readline().split()
                if len(parts) < 4:
                    return False
                l_val = int(round(float(parts[2])))
                j_val = float(parts[3])
                if abs(j_val - (l_val + 0.5)) > 1e-6 and abs(j_val - (l_val - 0.5)) > 1e-6:
                    return False
                wfc_j.append(j_val)

            beta_j = []
            for _ in range(nbeta):
                parts = upf.readline().split()
                if len(parts) < 2:
                    return False
                l_val = int(round(float(parts[0])))
                j_val = float(parts[1])
                if abs(j_val - (l_val + 0.5)) > 1e-6 and abs(j_val - (l_val - 0.5)) > 1e-6:
                    return False
                beta_j.append(j_val)

            for i, j_val in enumerate(wfc_j):
                if i < len(upf_dict.get("atomic_wave_functions", [])):
                    upf_dict["atomic_wave_functions"][i]["total_angular_momentum"] = j_val
            for i, j_val in enumerate(beta_j):
                if i < len(upf_dict.get("beta_projectors", [])):
                    upf_dict["beta_projectors"][i]["total_angular_momentum"] = j_val
            return True
        finally:
            upf.close()


    def parse_upf1_from_string(upf1_str):
        upf_dict = {}

        parse_header(upf_dict, upf1_str)
        parse_mesh(upf_dict, upf1_str)
        if upf_dict["header"]["core_correction"] == 1:
            parse_nlcc(upf_dict, upf1_str)
        parse_local(upf_dict, upf1_str)
        parse_non_local(upf_dict, upf1_str)
        parse_pswfc(upf_dict, upf1_str)
        parse_rhoatom(upf_dict, upf1_str)
        upf_dict["header"]["is_ultrasoft"] = upf_dict["header"]["pseudo_type"].strip().upper() in ("US", "USPP")
        upf_dict["header"]["is_paw"] = upf_dict["header"]["pseudo_type"].strip().upper() == "PAW"
        upf_dict["header"]["spin_orbit"] = (
            ("<PP_ADDINFO>" in upf1_str) and parse_addinfo(upf_dict, upf1_str)
        )

        pp_dict = {}
        pp_dict["pseudo_potential"] = upf_dict

        return pp_dict
    return parse_upf1_from_string


parse_upf1_from_string = _make_upf1_parser()


# ============================================================================
# UPF v2 Parser (BSD-2-Clause: Anton Kozhevnikov, Thomas Schulthess)
# ============================================================================

def _make_upf2_parser():
    # Copyright (c) 2016 Anton Kozhevnikov, Thomas Schulthess
    # All rights reserved.
    #
    # Redistribution and use in source and binary forms, with or without modification, are permitted provided that
    # the following conditions are met:
    #
    # 1. Redistributions of source code must retain the above copyright notice, this list of conditions and the
    #    following disclaimer.
    # 2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions
    #    and the following disclaimer in the documentation and/or other materials provided with the distribution.
    #
    # THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED
    # WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
    # PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR
    # ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
    # PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
    # CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR
    # OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.



    def warning(*args, **kwargs):
        print(*args, file=sys.stderr, **kwargs)


    def str2bool(v):
        return v.lower() in ("yes", "true", "t", "1")


    def parse_header(upf_dict, root):
        # header
        node = root.findall("./PP_HEADER")[0]
        upf_dict["header"] = {}
        upf_dict["header"]["number_of_proj"] = int(node.attrib["number_of_proj"])
        upf_dict["header"]["core_correction"] = str2bool(node.attrib["core_correction"])
        upf_dict["header"]["element"] = node.attrib["element"].strip()
        upf_dict["header"]["pseudo_type"] = node.attrib["pseudo_type"]
        upf_dict["header"]["z_valence"] = float(node.attrib["z_valence"])
        upf_dict["header"]["mesh_size"] = int(node.attrib["mesh_size"])
        upf_dict["header"]["is_ultrasoft"] = str2bool(node.attrib.get("is_ultrasoft", "F"))
        upf_dict["header"]["is_paw"] = str2bool(node.attrib.get("is_paw", "F"))
        upf_dict["header"]["number_of_wfc"] = int(node.attrib["number_of_wfc"])
        upf_dict["header"]["spin_orbit"] = str2bool(node.attrib.get("has_so", "F"))


    def parse_radial_grid(upf_dict, root):
        # radial grid
        node = root.findall("./PP_MESH/PP_R")[0]
        rg = [float(e) for e in str.split(node.text)]
        try:
            np = int(node.attrib["size"])
            if np != len(rg):
                warning("Wrong number of radial points")
        except KeyError:
            warning("Warning: missing size field in attributes " + str(node))
        upf_dict["radial_grid"] = rg

        rab_nodes = root.findall("./PP_MESH/PP_RAB")
        if rab_nodes:
            upf_dict["radial_grid_weights"] = [float(e) for e in str.split(rab_nodes[0].text)]


    ##########################################################################
    #### Read non-local part: basis PS and AE (for PAW) functions,
    #### beta(or p for PAW)-projectors, Qij augmentation coefs, Dij
    ##########################################################################
    def parse_non_local(upf_dict, root):
        # ----------------------------------------------------
        # ------ Read beta (or p for PAW) - projectors  ------
        # ----------------------------------------------------
        upf_dict["beta_projectors"] = []

        proj_num = upf_dict["header"]["number_of_proj"]
        if proj_num == 0:
            upf_dict["D_ion"] = []
            return

        for i in range(proj_num):
            node = root.findall("./PP_NONLOCAL/PP_BETA.%i" % (i + 1))[0]
            beta = [float(e) for e in str.split(node.text)]

            try:
                # cutoff_radius_index is optional
                nr = int(node.attrib["cutoff_radius_index"])
            except KeyError:
                # Keep through the last nonzero entry (including negative values!)
                nr = len(beta)
                while nr > 1 and abs(beta[nr - 1]) <= 1e-80:
                    nr -= 1

            upf_dict["beta_projectors"].append({})
            upf_dict["beta_projectors"][i]["radial_function"] = beta[0:nr]
            if "label" in node.attrib:
                upf_dict["beta_projectors"][i]["label"] = node.attrib["label"]
            upf_dict["beta_projectors"][i]["angular_momentum"] = int(
                node.attrib["angular_momentum"]
            )
            # upf_dict['beta_projectors'][i]['cutoff_radius_index'] = int(node.attrib['cutoff_radius_index'])
            # upf_dict['beta_projectors'][i]['cutoff_radius'] = float(node.attrib['cutoff_radius'])
            # if upf_dict['header']['is_ultrasoft']:
            #  upf_dict['beta_projectors'][i]['ultrasoft_cutoff_radius'] = float(node.attrib['ultrasoft_cutoff_radius'])
            if upf_dict["header"]["spin_orbit"]:
                node1 = root.findall("./PP_SPIN_ORB/PP_RELBETA.%i" % (i + 1))[0]
                upf_dict["beta_projectors"][i]["total_angular_momentum"] = float(
                    node1.attrib["jjj"]
                )

        # --------------------------
        # ------- Dij matrix -------
        # --------------------------
        node = root.findall("./PP_NONLOCAL/PP_DIJ")[0]
        # dij = [float(e) for e in str.split(node.text)]
        upf_dict["D_ion"] = [
            float(e) / 2 for e in str.split(node.text)
        ]  # convert to hartree

        # if upf_dict['header']['pseudo_type'] == 'NC': return

        if not upf_dict["header"]["is_ultrasoft"]:
            return

        # ------------------------------------
        # ------- augmentation part: Qij  ----
        # ------------------------------------
        node = root.findall("./PP_NONLOCAL/PP_AUGMENTATION")[0]

        if not node.attrib["q_with_l"].lower() in ["t", "true"]:
            raise ValueError("Unsupported UPF2 augmentation: 'q_with_l != T'")

        upf_dict["augmentation"] = []

        nb = upf_dict["header"]["number_of_proj"]

        # -----------------------------
        # --------- read Qij ----------
        # -----------------------------
        for i in range(nb):
            li = upf_dict["beta_projectors"][i]["angular_momentum"]
            for j in range(i, nb):
                lj = upf_dict["beta_projectors"][j]["angular_momentum"]
                for l in range(abs(li - lj), li + lj + 1):
                    if (li + lj + l) % 2 == 0:
                        node = root.findall(
                            "./PP_NONLOCAL/PP_AUGMENTATION/PP_QIJL.%i.%i.%i"
                            % (i + 1, j + 1, l)
                        )[0]
                        qij = {}
                        qij["radial_function"] = [float(e) for e in str.split(node.text)]
                        qij["i"] = i
                        qij["j"] = j
                        qij["angular_momentum"] = int(node.attrib["angular_momentum"])
                        if l != qij["angular_momentum"]:
                            raise ValueError(
                                f"Wrong angular momentum for Qij: expected {l}, got {qij['angular_momentum']}"
                            )
                        upf_dict["augmentation"].append(qij)


    ####################################################
    ############# Read PAW data ########################
    ####################################################
    def parse_PAW(upf_dict, root):
        if upf_dict["header"]["pseudo_type"] != "PAW":
            return

        node = root.findall("./PP_NONLOCAL/PP_AUGMENTATION")[0]
        upf_dict["header"]["cutoff_radius_index"] = int(node.attrib["cutoff_r_index"])

        upf_dict["paw_data"] = {}

        # -------------------------------------
        # ---- Read PP_Q and PP_MULTIPOLES ----
        # -------------------------------------
        node = root.findall("./PP_NONLOCAL/PP_AUGMENTATION/PP_Q")[0]
        upf_dict["paw_data"]["aug_integrals"] = [float(e) for e in str.split(node.text)]

        node = root.findall("./PP_NONLOCAL/PP_AUGMENTATION/PP_MULTIPOLES")[0]
        upf_dict["paw_data"]["aug_multipoles"] = [float(e) for e in str.split(node.text)]

        # ----------------------------------------
        # ---- Read AE and PS basis wave functions
        # ----------------------------------------
        nb = upf_dict["header"]["number_of_proj"]

        # ----- Read AE wfc -----
        upf_dict["paw_data"]["ae_wfc"] = []

        for i in range(nb):
            wfc = {}
            node = root.findall("./PP_FULL_WFC/PP_AEWFC.%i" % (i + 1))[0]
            wfc["radial_function"] = [float(e) for e in str.split(node.text)]
            wfc["angular_momentum"] = int(node.attrib["l"])
            if "label" in node.attrib:
                wfc["label"] = node.attrib["label"]
            # wfc['index'] =  int(node.attrib['index']) - 1
            upf_dict["paw_data"]["ae_wfc"].append(wfc)

        # ----- Read PS wfc -----
        upf_dict["paw_data"]["ps_wfc"] = []

        for i in range(nb):
            wfc = {}
            node = root.findall("./PP_FULL_WFC/PP_PSWFC.%i" % (i + 1))[0]
            wfc["radial_function"] = [float(e) for e in str.split(node.text)]
            wfc["angular_momentum"] = int(node.attrib["l"])
            if "label" in node.attrib:
                wfc["label"] = node.attrib["label"]
            # wfc['index'] =  int(node.attrib['index']) - 1
            upf_dict["paw_data"]["ps_wfc"].append(wfc)

        # ------ Read PP_PAW section: occupation, AE_NLCC, AE_VLOC
        node = root.findall("./PP_PAW")[0]
        try:
            upf_dict["header"]["paw_core_energy"] = (
                float(node.attrib["core_energy"]) / 2
            )  # convert to Ha
        except KeyError:
            warning("WARNING: PP_PAW has no core_energy set!")

        # ---- occupation
        node = root.findall("./PP_PAW/PP_OCCUPATIONS")[0]
        upf_dict["paw_data"]["occupations"] = [float(e) for e in str.split(node.text)]
        try:
            size = int(node.attrib["size"])
        except KeyError:
            size = len(upf_dict["paw_data"]["occupations"])
            warning("WARNING: the size attribute in PP_PAW/PP_OCCUPATIONS is missing")
        assert len(upf_dict["paw_data"]["occupations"]) == size

        # ---- Read AE core correction (density of core charge)
        node = root.findall("./PP_PAW/PP_AE_NLCC")[0]
        upf_dict["paw_data"]["ae_core_charge_density"] = [
            float(e) for e in str.split(node.text)
        ]
        try:
            size = int(node.attrib["size"])
        except KeyError:
            size = len(upf_dict["paw_data"]["ae_core_charge_density"])
            warning("WARNING: the size attribute in PP_PAW/PP_AE_NLCC is missing")
        assert len(upf_dict["paw_data"]["ae_core_charge_density"]) == size

        # ---- Read AE local potential
        node = root.findall("./PP_PAW/PP_AE_VLOC")[0]

        upf_dict["paw_data"]["ae_local_potential"] = [
            float(e) / 2 for e in str.split(node.text)
        ]  # convert to Ha
        try:
            size = int(node.attrib["size"])
        except KeyError:
            size = len(upf_dict["paw_data"]["ae_local_potential"])
            warning("WARNING: the size attribute in PP_PAW/PP_AE_VLOC is missing")
        assert len(upf_dict["paw_data"]["ae_local_potential"]) == size


    ####################################################
    ############# Read starting wave functions #########
    ####################################################
    def parse_pswfc(upf_dict, root):
        # if upf_dict['header']['pseudo_type'] != 'NC': return

        upf_dict["atomic_wave_functions"] = []

        for i in range(upf_dict["header"]["number_of_wfc"]):
            wfc = {}
            node = root.findall("./PP_PSWFC/PP_CHI.%i" % (i + 1))[0]
            wfc["radial_function"] = [float(e) for e in str.split(node.text)]
            wfc["angular_momentum"] = int(node.attrib["l"])
            if "label" in node.attrib:
                wfc["label"] = node.attrib["label"]
            wfc["occupation"] = float(node.attrib["occupation"])
            if upf_dict["header"]["spin_orbit"]:
                node = root.findall("./PP_SPIN_ORB/PP_RELWFC.%i" % (i + 1))[0]
                wfc["total_angular_momentum"] = float(node.attrib["jchi"])
            upf_dict["atomic_wave_functions"].append(wfc)


    ####################################################
    ############# Spin orbit coupling #################
    ####################################################
    def parse_SpinOrbit(upf_dict, root):
        if not upf_dict["header"]["spin_orbit"]:
            return

        # Spin orbit informations for the projectors

        proj_num = upf_dict["header"]["number_of_proj"]
        for i in range(proj_num):
            node = root.findall("./PP_SPIN_ORB/PP_RELBETA.%i" % (i + 1))[0]
            upf_dict["beta_projectors"][i]["angular_momentum"] = int(round(float(node.attrib["lll"])))
            upf_dict["beta_projectors"][i]["total_angular_momentum"] = float(
                node.attrib["jjj"]
            )

        # spin orbit information for the AEWFC


    #    wfc_num = upf_dict['header']['number_of_wfc']
    #    for i in range(wfc_num):
    #      node = root.findall("./PP_SPIN_ORB/PP_RELWFC.%i"%(i+1))[0]
    #      upf_dict['paw_data']['ae_wfc']['ae_wfc_rel'] = float(node)
    #      upf_dict['paw_data']['ae_wfc']['total_angular_momentum'] = float(node('jchi'))
    #      upf_dict['paw_data']['ps_wfc']['total_angular_momentum'] = float(node('jchi'))


    def parse_upf2_from_string(upf2_str):
        # Strip bare ampersands that sometimes appear in UPF PP_INFO text without breaking XML entities
        upf2_str = re.sub(r"&(?!amp;|lt;|gt;|quot;|apos;|#)", "", upf2_str)

        root = ET.fromstring(upf2_str)

        upf_dict = {}

        parse_header(upf_dict, root)
        parse_radial_grid(upf_dict, root)

        # non linear core correction
        if upf_dict["header"]["core_correction"]:
            node = root.findall("./PP_NLCC")[0]
            rc = [float(e) for e in str.split(node.text)]
            try:
                np = int(node.attrib["size"])
                if np != len(rc):
                    warning("Wrong number of points")
            except KeyError:
                warning("Warning: missing size field in attributes " + str(node))
            upf_dict["core_charge_density"] = rc

        # local part of potential
        node = root.findall("./PP_LOCAL")[0]
        vloc = [float(e) / 2 for e in str.split(node.text)]  # convert to Ha
        try:
            np = int(node.attrib["size"])
            if np != len(vloc):
                warning("Wrong number of points")
        except KeyError:
            warning("Warning: missing size field in attributes " + str(node))
        upf_dict["local_potential"] = vloc

        # non-local part of potential
        parse_non_local(upf_dict, root)

        # parse PAW data
        parse_PAW(upf_dict, root)

        # parse pseudo wavefunctions
        parse_pswfc(upf_dict, root)

        # parse data for spin orbit coupling
        parse_SpinOrbit(upf_dict, root)

        # rho
        node = root.findall("./PP_RHOATOM")[0]
        rho = [float(e) for e in str.split(node.text)]
        try:
            np = int(node.attrib["size"])
            if np != len(rho):
                warning("Wrong number of points")
        except KeyError:
            warning("Warning: missing size field in attributes " + str(node))
        upf_dict["total_charge_density"] = rho

        pp_dict = {}
        pp_dict["pseudo_potential"] = upf_dict

        return pp_dict
    return parse_upf2_from_string


parse_upf2_from_string = _make_upf2_parser()


# ============================================================================
# UPF Version Detection & Dispatch
# ============================================================================

def get_upf_version(upf):
    header = "\n".join(upf.splitlines()[:10])
    if "<UPF" in header or "UPF version" in header:
        return 2
    if "<PP_INFO>" in header or "<PP_HEADER>" in header:
        return 1
    return 0


def upf_to_dict(upf_str, fname):
    """Convert UPF to python dictionary.
    :param upf_str: upf as string
    :param fname: filename of the original .UPF file
    """
    version = get_upf_version(upf_str)
    if version == 1:
        pp_dict = parse_upf1_from_string(upf_str)
    elif version == 2:
        pp_dict = parse_upf2_from_string(upf_str)
    else:
        raise ValueError(f"Unknown UPF version in file '{fname}'")

    pp_dict["pseudo_potential"]["header"]["original_upf_file"] = fname
    return pp_dict


# ============================================================================
# UPF-to-Pseudopotential Adapter (Norm-Conserving Only)
# ============================================================================

class UPFParser:
    """
    Parse UPF (v1 and v2) norm-conserving pseudopotential files into a
    :class:`Pseudopotential` instance.
    """

    def __init__(self, upf_path: str):
        self.path = Path(upf_path)
        with open(self.path, 'r', encoding='utf-8', errors='replace') as f:
            self.pp_dict = upf_to_dict(f.read(), self.path.name)['pseudo_potential']

    def parse(self) -> Pseudopotential:
        header = self.pp_dict['header']
        pseudo_type = header.get('pseudo_type', '').strip().upper()
        is_ultrasoft = bool(header.get('is_ultrasoft', False)) or pseudo_type in ('US', 'USPP')
        is_paw = bool(header.get('is_paw', False)) or pseudo_type == 'PAW'
        if is_ultrasoft or is_paw or pseudo_type not in ('NC', 'NCPP', 'SL', 'NL', ''):
            raise ValueError(
                f"Unsupported pseudopotential '{self.path}': only norm-conserving (NC) is supported "
                f"(pseudo_type={pseudo_type!r}, is_ultrasoft={is_ultrasoft}, is_paw={is_paw})."
            )

        z_valence = float(header['z_valence'])
        number_of_proj = int(header['number_of_proj'])
        has_so = bool(header.get('spin_orbit', False) or header.get('has_so', False))

        # Radial mesh and integration weights (PP_RAB)
        r = np.asarray(self.pp_dict['radial_grid'], dtype=np.float64)
        nmesh = len(r)
        wmesh = self.pp_dict.get('radial_grid_weights')
        if wmesh is not None:
            wmesh = np.asarray(wmesh, dtype=np.float64)
            if len(wmesh) != nmesh:
                wmesh = None

        # NLCC (UPF stores rho_core(r) directly, matching Yambo's convention)
        rho_nlcc = self.pp_dict.get('core_charge_density')
        if rho_nlcc is not None:
            rho_nlcc = np.asarray(rho_nlcc, dtype=np.float64)

        # Non-local projectors (UPF stores u(r) = r * beta(r), int u^2 dr = 1)
        beta = []
        lbeta = []
        jbeta = []
        for proj in self.pp_dict.get('beta_projectors', []):
            beta_r = np.asarray(proj['radial_function'], dtype=np.float64)
            if len(beta_r) < nmesh:
                beta_r = np.pad(beta_r, (0, nmesh - len(beta_r)), 'constant')
            elif len(beta_r) > nmesh:
                beta_r = beta_r[:nmesh]
            beta.append(beta_r)
            lbeta.append(int(round(float(proj['angular_momentum']))))
            if 'total_angular_momentum' in proj:
                jbeta.append(float(proj['total_angular_momentum']))

        if has_so and len(jbeta) != len(beta):
            raise ValueError(
                f"UPF file '{self.path}' reports has_so=True, but missing PP_RELBETA j values."
            )

        # DIJ matrix: upf2_to_json/upf1_to_json divide Ry by 2 to store Hartree; convert back to Ry.
        if number_of_proj > 0 and 'D_ion' in self.pp_dict and len(self.pp_dict['D_ion']) > 0:
            dij_ry = np.asarray(self.pp_dict['D_ion'], dtype=np.float64) * 2.0
            dim = int(round(np.sqrt(len(dij_ry))))
            if dim * dim != len(dij_ry) or dim != number_of_proj:
                raise ValueError(
                    f"Malformed PP_DIJ in '{self.path}': got {len(dij_ry)} entries for {number_of_proj} projectors."
                )
            dij = dij_ry.reshape(dim, dim)
            dij = 0.5 * (dij + dij.T)

            offdiag = dij - np.diag(np.diag(dij))
            if dim > 1 and np.any(np.abs(offdiag) > 1e-12):
                # Block-diagonalize within each (l, j) channel so degenerate eigenvalues never mix l or j
                beta_mat = np.asarray(beta, dtype=np.float64)
                new_beta = [None] * dim
                new_d = np.zeros(dim, dtype=np.float64)
                if has_so:
                    keys = [(lbeta[i], round(2.0 * jbeta[i])) for i in range(dim)]
                else:
                    keys = [(lbeta[i], 0) for i in range(dim)]
                for key in dict.fromkeys(keys):
                    idx = [i for i, k in enumerate(keys) if k == key]
                    if len(idx) == 1:
                        new_d[idx[0]] = dij[idx[0], idx[0]]
                        new_beta[idx[0]] = beta_mat[idx[0]]
                    else:
                        sub = dij[np.ix_(idx, idx)]
                        evals, evecs = np.linalg.eigh(sub)
                        rot = evecs.T @ beta_mat[idx]
                        for loc_i, glob_i in enumerate(idx):
                            new_d[glob_i] = evals[loc_i]
                            new_beta[glob_i] = rot[loc_i]
                beta = new_beta
                d = new_d
            else:
                d = np.diag(dij).copy()
        else:
            d = np.zeros(len(beta), dtype=np.float64)

        return Pseudopotential(
            z_valence=z_valence,
            number_of_proj=len(beta),
            is_ultrasoft=False,
            is_paw=False,
            r=r,
            wmesh=wmesh,
            rho_nlcc=rho_nlcc,
            beta=beta,
            lbeta=lbeta,
            jbeta=jbeta if has_so else None,
            has_so=has_so,
            d_matrix=d,
        )


# ============================================================================
# Quantum ESPRESSO (.save / QEXSD) Parser
# ============================================================================

def _str_to_array(s: str) -> np.ndarray:
    return np.array([float(x) for x in s.split()], dtype=np.float64)


def _xml_bool(node: Optional[ET.Element], default: bool = False) -> bool:
    if node is None or node.text is None:
        return default
    return node.text.strip().lower() in ('true', 't', '.true.', '1', 'yes')


def _detect_dat_format(path: Path, kind: str) -> Tuple[str, int, int, int]:
    """Auto-detect ``(endian, marker_bytes, int_bytes, logical_bytes)`` for QE ``.dat`` files.

    Parameters
    ----------
    path : Path
        Path to a QE ``wfc*.dat`` or ``charge-density.dat`` file.
    kind : {'wfc', 'rho'}
        Record layout selector.
    """
    with open(path, 'rb') as fp:
        head = fp.read(256)
    if len(head) < 20:
        raise ValueError(f"Fortran .dat file '{path}' is too short to detect record format.")

    for endian in ('<', '>'):
        for marker_w in (4, 8):
            m_dt = np.dtype(f'{endian}u{marker_w}')
            if len(head) < 2 * marker_w:
                continue
            r1_len = int(np.frombuffer(head, dtype=m_dt, count=1, offset=0)[0])
            off1_end = marker_w + r1_len
            if off1_end + marker_w > len(head):
                continue
            r1_tail = int(np.frombuffer(head, dtype=m_dt, count=1, offset=off1_end)[0])
            if r1_tail != r1_len:
                continue

            off2 = off1_end + marker_w
            if off2 + marker_w > len(head):
                continue
            r2_len = int(np.frombuffer(head, dtype=m_dt, count=1, offset=off2)[0])
            off2_end = off2 + marker_w + r2_len
            if off2_end + marker_w > len(head):
                continue
            r2_tail = int(np.frombuffer(head, dtype=m_dt, count=1, offset=off2_end)[0])
            if r2_tail != r2_len:
                continue

            if kind == 'wfc':
                # Record 2: (ngw, igwx, npol, nbnd) -> 4 * int_w
                if r2_len not in (16, 32):
                    continue
                int_w = r2_len // 4
                # Record 1: (ik, xk(3), ispin, gamma_only, scalef) -> 2*int_w + log_w + 32
                log_w = r1_len - 32 - 2 * int_w
                if log_w in (4, 8):
                    return endian, marker_w, int_w, log_w
            else:
                # Record 2: (b1, b2, b3) -> 9 * 8 = 72 bytes
                if r2_len != 72:
                    continue
                # Record 1: (gamma_only, ngm_g, nspin) -> log_w + 2 * int_w
                if r1_len == 12:
                    return endian, marker_w, 4, 4
                if r1_len == 24:
                    return endian, marker_w, 8, 8
                if r1_len in (16, 20):
                    # Disambiguate mixed int_w/log_w using Record 3 length = 3 * ngm_g * int_w
                    off3 = off2_end + marker_w
                    with open(path, 'rb') as fp2:
                        fp2.seek(off3)
                        m3 = fp2.read(marker_w)
                    if len(m3) != marker_w:
                        continue
                    r3_len = int(np.frombuffer(m3, dtype=m_dt, count=1)[0])
                    for int_w, log_w in ((4, 8), (8, 4)):
                        if log_w + 2 * int_w != r1_len:
                            continue
                        ngm_g = int(np.frombuffer(
                            head, dtype=np.dtype(f'{endian}i{int_w}'),
                            count=1, offset=marker_w + log_w,
                        )[0])
                        if ngm_g >= 0 and r3_len == 3 * ngm_g * int_w:
                            return endian, marker_w, int_w, log_w

    raise ValueError(f"Could not detect Fortran record-marker/integer/logical widths in '{path}'.")


def _double_gamma_gvecs(gvecs: np.ndarray) -> np.ndarray:
    """Double QE gamma-only half-sphere G-vectors into full (0, +G1, -G1, +G2, -G2, ...)."""
    g = np.asarray(gvecs, dtype=np.int32)
    if len(g) <= 1:
        return g
    out = np.empty((2 * (len(g) - 1) + 1, 3), dtype=np.int32)
    out[0] = g[0]
    out[1::2] = g[1:]
    out[2::2] = -g[1:]
    return out


class QEParser(BaseParser):
    """
    Parser for Quantum ESPRESSO ``.save`` directories (QEXSD ``data-file-schema.xml``,
    both Fortran binary ``.dat`` and HDF5 ``.hdf5`` wavefunctions/charge-density).

    Produces unified ``CoreData`` matching Yambo's ``p2y``.
    """

    def __init__(self, input_dir: str, precision_types: Dict[str, Any], prefix: Optional[str] = None):
        super().__init__(input_dir, precision_types)
        self.prefix = prefix
        self.save_dir = self._find_save_dir()
        if not self.save_dir:
            if self.prefix:
                raise FileNotFoundError(
                    f"Could not find '{self.prefix}.save' directory in {self.input_dir}"
                )
            raise FileNotFoundError(f"Could not find a .save directory in {self.input_dir}")
        self.xml_path = self.save_dir / 'data-file-schema.xml'
        if not self.xml_path.exists():
            raise FileNotFoundError(f"Missing {self.xml_path} (only QE >= 6.2 QEXSD schema is supported)")

    def _find_save_dir(self) -> Optional[Path]:
        if self.prefix:
            candidate = self.input_dir / f"{self.prefix}.save"
            if candidate.is_dir():
                return candidate
            if self.input_dir.resolve().name == f"{self.prefix}.save" and (self.input_dir / 'data-file-schema.xml').exists():
                return self.input_dir
            return None
        if (self.input_dir / 'data-file-schema.xml').exists():
            return self.input_dir
        save_dirs = sorted(p for p in self.input_dir.glob('*.save') if p.is_dir())
        return save_dirs[0] if save_dirs else None

    def _parse_xml(self) -> ET.Element:
        logging.info(f"Parsing XML: {self.xml_path}")
        return ET.parse(self.xml_path).getroot()

    def _parse_geometry(self, root: ET.Element):
        logging.info("Parsing Geometry...")
        output = root.find('output')

        species_node = output.find('atomic_species')
        species_map = {}
        atomic_species_list: List[str] = []
        species_z_list: List[int] = []
        atomic_masses_list: List[float] = []
        pseudo_files: Dict[str, str] = {}

        for idx, sp in enumerate(species_node.findall('species')):
            name = sp.attrib['name'].strip()
            species_map[name] = idx + 1
            atomic_species_list.append(name)
            species_z_list.append(symbol_to_z(name))

            mass_node = sp.find('mass')
            if mass_node is not None and mass_node.text:
                mass = float(mass_node.text)
            else:
                mass = float(sp.attrib.get('mass', 1.0))
            atomic_masses_list.append(mass * DA_TO_AU)

            pf_node = sp.find('pseudo_file')
            if pf_node is not None and pf_node.text:
                pseudo_files[name] = pf_node.text.strip()

        struct_node = output.find('atomic_structure')
        nat = int(struct_node.attrib.get('nat', 0))
        alat = float(struct_node.attrib.get('alat', 1.0))

        cell_node = struct_node.find('cell')
        a1 = _str_to_array(cell_node.find('a1').text)
        a2 = _str_to_array(cell_node.find('a2').text)
        a3 = _str_to_array(cell_node.find('a3').text)
        lattice_vectors = np.vstack([a1, a2, a3])

        pos_node = struct_node.find('atomic_positions')
        atomic_positions = np.zeros((nat, 3), dtype=np.float64)
        species_indices: List[int] = []
        atomic_numbers: List[int] = []
        for i, atom in enumerate(pos_node.findall('atom')):
            name = atom.attrib['name'].strip()
            atomic_positions[i] = _str_to_array(atom.text)
            sp_idx = species_map[name]
            species_indices.append(sp_idx)
            atomic_numbers.append(species_z_list[sp_idx - 1])

        geom = Geometry(
            alat=alat,
            lattice_vectors=lattice_vectors,
            atomic_positions=atomic_positions,
            atomic_species=atomic_species_list,
            atomic_numbers=atomic_numbers,
            atomic_masses=atomic_masses_list,
            species_indices=species_indices,
            species_z=species_z_list,
        )
        return geom, pseudo_files

    def _parse_symmetry(self, root: ET.Element) -> Symmetry:
        logging.info("Parsing Symmetries...")
        sym_flags = root.find('input/symmetry_flags')
        noinv = _xml_bool(sym_flags.find('noinv') if sym_flags is not None else None, default=False)
        nosym = _xml_bool(sym_flags.find('nosym') if sym_flags is not None else None, default=False)

        mag_node = root.find('output/magnetization')
        noncolin = _xml_bool(mag_node.find('noncolin') if mag_node is not None else None, default=False)
        domag = _xml_bool(mag_node.find('do_magnetization') if mag_node is not None else None, default=False)

        # Disable time reversal when noncollinear magnetism or noinv is active.
        trevsym = (not (noncolin and domag)) and (not noinv)

        if nosym:
            return Symmetry(
                nsym=1,
                rotations=np.eye(3, dtype=np.int32)[np.newaxis, :, :],
                translations=np.zeros((1, 3), dtype=np.float64),
                time_reversal=trevsym,
                t_rev=np.zeros(1, dtype=np.int32),
            )

        sym_node = root.find('output/symmetries')
        if sym_node is None:
            return Symmetry(
                nsym=1,
                rotations=np.eye(3, dtype=np.int32)[np.newaxis, :, :],
                translations=np.zeros((1, 3), dtype=np.float64),
                time_reversal=trevsym,
                t_rev=np.zeros(1, dtype=np.int32),
            )

        rot_list = []
        trans_list = []
        trev_list = []

        # Keep only crystal_symmetry operations. QE XML serializes Fortran 3x3
        # matrices column-major, so reshape(3, 3) yields the transpose directly
        # in the basis expected by YamboWriter / CoreData.Symmetry.
        for sym in sym_node.findall('symmetry'):
            info_node = sym.find('info')
            if info_node is None:
                continue
            info_text = (info_node.text or '').strip()
            if info_text and info_text != 'crystal_symmetry':
                continue
            info_attr = info_node.attrib
            t_rev_str = info_attr.get('time_reversal', 'false').strip().lower()
            t_rev_val = 1 if t_rev_str in ('true', 't', '1') else 0

            rot = np.rint(_str_to_array(sym.find('rotation').text).reshape(3, 3)).astype(np.int32)
            frac_node = sym.find('fractional_translation')
            frac = _str_to_array(frac_node.text) if (frac_node is not None and frac_node.text) else np.zeros(3)

            rot_list.append(rot)
            trans_list.append(frac)
            trev_list.append(t_rev_val)

        if not rot_list:
            rot_list = [np.eye(3, dtype=np.int32)]
            trans_list = [np.zeros(3, dtype=np.float64)]
            trev_list = [0]

        rotations = np.asarray(rot_list, dtype=np.int32)
        translations = np.asarray(trans_list, dtype=np.float64)
        t_rev = np.asarray(trev_list, dtype=np.int32)

        if np.any(np.abs(translations) > 1e-6):
            logging.warning(
                "Non-symmorphic symmetries (fractional translations) detected! "
                "Yambo does not support them; consider re-running QE with force_symmorphic=.true."
            )

        return Symmetry(
            nsym=len(rotations),
            rotations=rotations,
            translations=translations,
            time_reversal=trevsym,
            t_rev=t_rev,
        )

    def _parse_electrons(self, root: ET.Element) -> Electrons:
        band_node = root.find('output/band_structure')
        nelec = float(band_node.find('nelec').text)
        lsda = _xml_bool(band_node.find('lsda'))
        noncolin = _xml_bool(band_node.find('noncolin'))

        if noncolin:
            nspin = 1
            nspinor = 2
        elif lsda:
            nspin = 2
            nspinor = 1
        else:
            nspin = 1
            nspinor = 1

        # In collinear spin-polarized QEXSD XML, <nbnd> holds the combined spin count.
        nbnd_node = band_node.find('nbnd')
        if nbnd_node is not None and nbnd_node.text:
            nbnd = int(nbnd_node.text)
            if nspin == 2:
                nbnd = nbnd // 2
        else:
            nbnd_up = int(band_node.find('nbnd_up').text)
            nbnd_dw = int(band_node.find('nbnd_dw').text)
            if nbnd_up != nbnd_dw:
                raise ValueError(f"Different number of spin-up ({nbnd_up}) and spin-down ({nbnd_dw}) bands.")
            nbnd = nbnd_up

        fermi_node = band_node.find('fermi_energy')
        fermi_energy = float(fermi_node.text) if (fermi_node is not None and fermi_node.text) else 0.0

        # Record 300 K electronic temperature when smearing is enabled, else 0 K.
        smearing_node = band_node.find('smearing')
        temperature = (300.0 / HA_TO_KEL) if smearing_node is not None else 0.0

        dft_node = root.find('output/dft')
        func_node = dft_node.find('functional') if dft_node is not None else None
        dft_name = func_node.text.strip() if (func_node is not None and func_node.text) else ''
        xc_kind, xc_functional = qe_xc_to_yambo(dft_name)

        exx_fraction = 0.0
        exx_screening = 0.0
        hybrid_node = dft_node.find('hybrid') if dft_node is not None else None
        if hybrid_node is not None:
            ef = hybrid_node.find('exx_fraction')
            sp = hybrid_node.find('screening_parameter')
            if ef is not None and ef.text:
                exx_fraction = float(ef.text)
            if sp is not None and sp.text:
                exx_screening = float(sp.text)

        return Electrons(
            nelec=nelec,
            nspin=nspin,
            nspinor=nspinor,
            nbnd=nbnd,
            fermi_energy=fermi_energy,
            temperature=temperature,
            xc_kind=xc_kind,
            xc_functional=xc_functional,
            exx_fraction=exx_fraction,
            exx_screening=exx_screening,
        )

    def _parse_kpoints(self, root: ET.Element, geom: Geometry) -> Kpoints:
        logging.info("Parsing K-points...")
        band_node = root.find('output/band_structure')
        ks_nodes = band_node.findall('ks_energies')
        nk = int(band_node.find('nks').text)
        if len(ks_nodes) != nk:
            nk = len(ks_nodes)

        # QE XML stores k_point in Cartesian units of 2*pi / alat.
        # Convert to unified reduced (fractional) reciprocal lattice coordinates (RLU):
        #   k_cart (a.u.) = k_xml * (2*pi / alat)
        #   k_rlu = (k_cart @ a.T) / (2*pi) = (k_xml / alat) @ a.T
        kpts_rlu = np.zeros((nk, 3), dtype=np.float64)
        weights = np.zeros(nk, dtype=np.float64)

        for i, ks in enumerate(ks_nodes[:nk]):
            kp_node = ks.find('k_point')
            k_tpiba = _str_to_array(kp_node.text)
            kpts_rlu[i] = (k_tpiba / geom.alat) @ geom.lattice_vectors.T
            weights[i] = float(kp_node.attrib.get('weight', 0.0))

        return Kpoints(nk=nk, kpts=kpts_rlu, weights=weights)

    def _find_wfc_file(self, ik: int, ispin: int, nspin: int):
        """Locate QEXSD wavefunction file, preferring ``.hdf5`` over ``.dat``."""
        k1 = ik + 1
        k_dir = self.save_dir / f"K{k1:05d}"

        if nspin == 2:
            tag = 'up' if ispin == 0 else 'dw'
            h5_candidates = [
                self.save_dir / f"wfc{tag}{k1}.hdf5",
                k_dir / f"evc{tag}.hdf5",
            ]
            dat_candidates = [
                self.save_dir / f"wfc{tag}{k1}.dat",
                k_dir / f"evc{tag}.dat",
            ]
        else:
            h5_candidates = [
                self.save_dir / f"wfc{k1}.hdf5",
                k_dir / "evc.hdf5",
                k_dir / "wfc.hdf5",
            ]
            dat_candidates = [
                self.save_dir / f"wfc{k1}.dat",
                k_dir / "evc.dat",
                k_dir / "evc1.dat",
            ]

        for p in h5_candidates:
            if p.exists():
                return p, 'hdf5'
        for p in dat_candidates:
            if p.exists():
                return p, 'dat'
        raise FileNotFoundError(
            f"Could not find QE wavefunction file for k-point {k1}, spin {ispin+1} in {self.save_dir}."
        )

    def _read_rho_gvectors(self, gamma_only: bool) -> Optional[np.ndarray]:
        rho_h5 = self.save_dir / 'charge-density.hdf5'
        rho_dat = self.save_dir / 'charge-density.dat'

        gvecs = None
        if rho_h5.exists():
            with h5py.File(rho_h5, 'r') as f:
                if 'MillerIndices' in f:
                    gvecs = np.asarray(f['MillerIndices'][:], dtype=np.int32)
                    if gvecs.ndim == 2 and gvecs.shape[0] == 3 and gvecs.shape[1] != 3:
                        gvecs = gvecs.T
        elif rho_dat.exists():
            try:
                endian, marker_w, int_w, log_w = _detect_dat_format(rho_dat, 'rho')
                logging.info(
                    f"Detected Fortran .dat format ({rho_dat.name}): "
                    f"endian='{endian}', marker={marker_w} bytes, "
                    f"integer={int_w} bytes, logical={log_w} bytes"
                )
                with FortranFile(rho_dat, 'r', header_dtype=np.dtype(f'{endian}u{marker_w}')) as f:
                    f.read_record(np.byte)          # gamma_only, ngm_g, nspin
                    f.read_record(f'{endian}f8')    # b1, b2, b3
                    raw_g = f.read_record(f'{endian}i{int_w}')
                if raw_g.size == 0 or raw_g.size % 3 != 0:
                    logging.warning(
                        f"Unexpected G-vector record size ({raw_g.size}) in {rho_dat}; ignoring rho_gvectors."
                    )
                else:
                    gvecs = raw_g.reshape(-1, 3).astype(np.int32)
            except (OSError, ValueError, EOFError) as e:
                logging.warning(f"Could not read rho G-vectors from {rho_dat} ({e}); falling back to G-sphere.")

        if gvecs is not None and gamma_only:
            gvecs = _double_gamma_gvecs(gvecs)
        return gvecs

    def _read_wfc_header_dat(self, f: FortranFile, endian: str, int_w: int, log_w: int):
        rec1_dtype = np.dtype([
            ('ik', f'{endian}i{int_w}'), ('xk', f'{endian}f8', 3),
            ('ispin', f'{endian}i{int_w}'), ('gamma', f'{endian}i{log_w}'),
            ('scalef', f'{endian}f8'),
        ])
        f.read_record(rec1_dtype)
        ngw, igwx, npol, nbnd_f = [int(x) for x in f.read_ints(f'{endian}i{int_w}')]
        f.read_record(f'{endian}f8')  # b1, b2, b3
        gvecs_raw = f.read_record(f'{endian}i{int_w}').reshape(igwx, 3)
        return ngw, igwx, npol, nbnd_f, gvecs_raw.astype(np.int32)

    def _parse_hdf5_evc_slice(self, ds, ibnd_start: int, ibnd_end: int, npol: int, ng_raw: int) -> np.ndarray:
        """
        Read QEXSD HDF5 ``evc`` slice into complex array of shape ``(n_batch, npol, ng_raw)``.
        QE stores HDF5 ``evc`` as float64 of shape ``(nbnd, 2 * npol * igwx)`` with interleaved (Re, Im).
        """
        raw = np.asarray(ds[ibnd_start:ibnd_end])
        n_batch = ibnd_end - ibnd_start
        if np.iscomplexobj(raw):
            c = raw.reshape(n_batch, npol, ng_raw)
        elif raw.ndim == 2 and raw.shape[1] == 2 * npol * ng_raw:
            c = raw.reshape(n_batch, npol, ng_raw, 2)
            c = c[..., 0] + 1j * c[..., 1]
        elif raw.ndim == 3 and raw.shape[-1] == 2:
            c = (raw[..., 0] + 1j * raw[..., 1]).reshape(n_batch, npol, ng_raw)
        else:
            raise ValueError(f"Unexpected HDF5 evc dataset shape {raw.shape} (dtype={raw.dtype})")
        return c

    def _expand_gamma_wfc(self, coefs: np.ndarray) -> np.ndarray:
        """Expand half-sphere gamma-only wavefunction coefficients to (0, +G, -G, ...)."""
        n_batch, npol, ng_raw = coefs.shape
        if ng_raw <= 1:
            return coefs
        out = np.empty((n_batch, npol, 2 * (ng_raw - 1) + 1), dtype=coefs.dtype)
        out[:, :, 0] = coefs[:, :, 0]
        out[:, :, 1::2] = coefs[:, :, 1:]
        out[:, :, 2::2] = np.conj(coefs[:, :, 1:])
        return out

    def _wavefunctions_generator(
        self,
        root: ET.Element,
        elec: Electrons,
        nk: int,
        gamma_only: bool,
        load_coefficients: bool = True,
    ) -> Iterator[KpointWavefunction]:
        logging.info(f"Initializing QE wavefunction generator (load_coefficients={load_coefficients})...")
        band_node = root.find('output/band_structure')
        ks_nodes = band_node.findall('ks_energies')
        nspin = elec.nspin
        nspinor = elec.nspinor
        nbnd = elec.nbnd

        last_dat_fmt = None

        for ispin in range(nspin):
            for ik in range(nk):
                ks = ks_nodes[ik]
                all_eigs = _str_to_array(ks.find('eigenvalues').text)
                all_occs = _str_to_array(ks.find('occupations').text)
                if len(all_eigs) != nspin * nbnd:
                    raise ValueError(
                        f"QE XML k-point {ik + 1}: expected {nspin * nbnd} eigenvalues "
                        f"(nspin={nspin}, nbnd={nbnd}), got {len(all_eigs)}."
                    )
                if len(all_occs) != nspin * nbnd:
                    raise ValueError(
                        f"QE XML k-point {ik + 1}: expected {nspin * nbnd} occupations "
                        f"(nspin={nspin}, nbnd={nbnd}), got {len(all_occs)}."
                    )
                if nspin == 2:
                    eigs = all_eigs[ispin * nbnd:(ispin + 1) * nbnd]
                    occs = all_occs[ispin * nbnd:(ispin + 1) * nbnd]
                else:
                    eigs = all_eigs[:nbnd]
                    occs = all_occs[:nbnd]

                wfc_path, fmt = self._find_wfc_file(ik, ispin, nspin)

                if fmt == 'hdf5':
                    with h5py.File(wfc_path, 'r') as f:
                        g_raw = np.asarray(f['MillerIndices'][:], dtype=np.int32)
                        if g_raw.ndim == 2 and g_raw.shape[0] == 3 and g_raw.shape[1] != 3:
                            g_raw = g_raw.T
                        ng_raw = len(g_raw)
                        npol_f = int(np.asarray(f.attrs.get('npol', nspinor)).item())
                        gvectors = _double_gamma_gvecs(g_raw) if gamma_only else g_raw
                        ng = len(gvectors)
                        bytes_per_band = max(1, nspinor * ng * 16)
                        max_bands = max(1, int((512 * 1024**2) / bytes_per_band))

                        for ibnd_start in range(0, nbnd, max_bands):
                            ibnd_end = min(nbnd, ibnd_start + max_bands)
                            batch_eigs = eigs[ibnd_start:ibnd_end].astype(self.precision_types['float'])
                            batch_occs = occs[ibnd_start:ibnd_end].astype(self.precision_types['float'])

                            if not load_coefficients:
                                yield KpointWavefunction(
                                    k_index=ik,
                                    ispin=ispin,
                                    ibnd_start=ibnd_start,
                                    ibnd_end=ibnd_end,
                                    gvectors=gvectors,
                                    eigenvalues=batch_eigs,
                                    occupations=batch_occs,
                                    coefficients=None,
                                )
                                continue

                            c_raw = self._parse_hdf5_evc_slice(
                                f['evc'], ibnd_start, ibnd_end, npol_f, ng_raw
                            )
                            if gamma_only:
                                c_raw = self._expand_gamma_wfc(c_raw)

                            yield KpointWavefunction(
                                k_index=ik,
                                ispin=ispin,
                                ibnd_start=ibnd_start,
                                ibnd_end=ibnd_end,
                                gvectors=gvectors,
                                eigenvalues=batch_eigs,
                                occupations=batch_occs,
                                coefficients=c_raw.astype(self.precision_types['complex']),
                            )
                else:
                    dat_fmt = _detect_dat_format(wfc_path, 'wfc')
                    endian, marker_w, int_w, log_w = dat_fmt
                    if dat_fmt != last_dat_fmt:
                        logging.info(
                            f"Detected Fortran .dat format ({wfc_path.name}): "
                            f"endian='{endian}', marker={marker_w} bytes, "
                            f"integer={int_w} bytes, logical={log_w} bytes"
                        )
                        last_dat_fmt = dat_fmt
                    with FortranFile(wfc_path, 'r', header_dtype=np.dtype(f'{endian}u{marker_w}')) as f:
                        _, ng_raw, npol_f, _, g_raw = self._read_wfc_header_dat(
                            f, endian, int_w, log_w
                        )
                        gvectors = _double_gamma_gvecs(g_raw) if gamma_only else g_raw
                        ng = len(gvectors)
                        bytes_per_band = max(1, nspinor * ng * 16)
                        max_bands = max(1, int((512 * 1024**2) / bytes_per_band))

                        for ibnd_start in range(0, nbnd, max_bands):
                            ibnd_end = min(nbnd, ibnd_start + max_bands)
                            n_batch = ibnd_end - ibnd_start
                            batch_eigs = eigs[ibnd_start:ibnd_end].astype(self.precision_types['float'])
                            batch_occs = occs[ibnd_start:ibnd_end].astype(self.precision_types['float'])

                            if not load_coefficients:
                                yield KpointWavefunction(
                                    k_index=ik,
                                    ispin=ispin,
                                    ibnd_start=ibnd_start,
                                    ibnd_end=ibnd_end,
                                    gvectors=gvectors,
                                    eigenvalues=batch_eigs,
                                    occupations=batch_occs,
                                    coefficients=None,
                                )
                                continue

                            c_raw = np.empty((n_batch, npol_f, ng_raw), dtype=np.complex128)
                            for i in range(n_batch):
                                c_raw[i] = f.read_record(f'{endian}c16').reshape(npol_f, ng_raw)
                            if gamma_only:
                                c_raw = self._expand_gamma_wfc(c_raw)

                            yield KpointWavefunction(
                                k_index=ik,
                                ispin=ispin,
                                ibnd_start=ibnd_start,
                                ibnd_end=ibnd_end,
                                gvectors=gvectors,
                                eigenvalues=batch_eigs,
                                occupations=batch_occs,
                                coefficients=c_raw.astype(self.precision_types['complex']),
                            )

    def _find_upf_path(self, sp: str, pseudo_files: Dict[str, str], root: ET.Element) -> Optional[Path]:
        search_dirs = [self.save_dir, self.input_dir]
        pdir_node = root.find('input/control_variables/pseudo_dir')
        if pdir_node is not None and pdir_node.text:
            pdir = Path(pdir_node.text.strip())
            if pdir.is_dir():
                search_dirs.append(pdir)

        pf_name = pseudo_files.get(sp)
        candidates = []
        if pf_name:
            for d in search_dirs:
                candidates.append(d / pf_name)
        for d in search_dirs:
            candidates.extend([d / f"{sp}.upf", d / f"{sp}.UPF"])

        for c in candidates:
            if c.exists():
                return c
        return None

    def parse(self) -> CoreData:
        root = self._parse_xml()

        basis_node = root.find('output/basis_set')
        gamma_only = _xml_bool(basis_node.find('gamma_only') if basis_node is not None else None)
        ecut_node = basis_node.find('ecutwfc') if basis_node is not None else None
        ecutwfc = float(ecut_node.text) if (ecut_node is not None and ecut_node.text) else None

        self.rho_gvectors = self._read_rho_gvectors(gamma_only)

        geometry, pseudo_files = self._parse_geometry(root)
        symmetry = self._parse_symmetry(root)
        electrons = self._parse_electrons(root)
        kpoints = self._parse_kpoints(root, geometry)

        pseudopotentials = {}
        for sp in geometry.atomic_species:
            upf_path = self._find_upf_path(sp, pseudo_files, root)
            if upf_path is None:
                raise FileNotFoundError(
                    f"Pseudopotential file for species '{sp}' (expected '{pseudo_files.get(sp, sp + '.upf')}') "
                    f"not found in {self.save_dir} or {self.input_dir}."
                )
            pseudopotentials[sp] = UPFParser(str(upf_path)).parse()

        return CoreData(
            geometry=geometry,
            symmetry=symmetry,
            electrons=electrons,
            kpoints=kpoints,
            get_wavefunctions=lambda load_coefs=True: self._wavefunctions_generator(
                root, electrons, kpoints.nk, gamma_only, load_coefs
            ),
            rho_gvectors=self.rho_gvectors,
            pseudopotentials=pseudopotentials,
            ecutwfc=ecutwfc,
        )


# ============================================================================
# Yambo SAVE Database Writer
# ============================================================================

# Yambo 5.4.0 SAVE database header metadata
YAMBO_VERSION = [5, 4, 0]
YAMBO_REVISION = 24143
YAMBO_GPL_REVISION = 0
DEFAULT_SERIAL_NUMBER = 9212


class YamboWriter:
    """
    Write a :class:`CoreData` object into Yambo NetCDF-4 ``SAVE/`` databases:

    - ``ns.db1`` (geometry, symmetries, k-points, G-vectors, eigenvalues, ``WFC_GRID``)
    - ``ns.wf`` and ``ns.wf_fragments_{ifrag}_1`` (wavefunction coefficients, unfragmented bands)
    - ``ns.kb_pp_pwscf`` and ``ns.kb_pp_pwscf_fragment_{ik}`` (KB projectors and derivatives)
    - ``ns.nlcc_pp_pwscf`` (non-linear core correction when any species has NLCC)
    """

    def __init__(self, output_dir: str, core_data: CoreData, precision_types: Dict[str, Any]):
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.data = core_data
        self.ptypes = precision_types
        self.float_type = 'f4' if self.ptypes['name'] == 'single' else 'f8'
        self.np_float = np.float32 if self.float_type == 'f4' else np.float64
        self.serial_number = DEFAULT_SERIAL_NUMBER

        # Pass 1: Lightly scan wavefunctions to collect per-k G-vectors and eigenvalues
        logging.info("Pass 1: Lightly scanning wavefunctions to build global G-VECTORS map...")
        self.max_igk = 0
        nk = self.data.kpoints.nk
        nspin = self.data.electrons.nspin
        nbnd = self.data.electrons.nbnd

        self.wfc_gvectors = [None] * nk
        self.wfc_eigs = np.zeros((nspin, nk, nbnd), dtype=np.float64)
        self.wfc_ng = [0] * nk

        for wf_data in self.data.get_wavefunctions(load_coefs=False):
            ik = wf_data.k_index
            ispin = wf_data.ispin
            if self.wfc_gvectors[ik] is None:
                gv = np.asarray(wf_data.gvectors, dtype=np.int32)
                self.wfc_gvectors[ik] = gv
                self.wfc_ng[ik] = len(gv)
                self.max_igk = max(self.max_igk, len(gv))
            self.wfc_eigs[ispin, ik, wf_data.ibnd_start:wf_data.ibnd_end] = wf_data.eigenvalues

        non_empty = [g for g in self.wfc_gvectors if g is not None and len(g) > 0]
        if not non_empty:
            raise ValueError("No wavefunction G-vectors found during Pass 1.")
        self.gvectors = np.unique(np.vstack(non_empty), axis=0).astype(np.int32)
        self._gvecs_to_use = None
        self._a = None
        self._inv_a = None
        self._b = None

    def _get_basis(self):
        if self._a is None:
            self._a = np.asarray(self.data.geometry.lattice_vectors, dtype=np.float64)
            self._inv_a = np.linalg.inv(self._a)
            self._b = 2.0 * np.pi * self._inv_a.T
        return self._a, self._inv_a, self._b

    @staticmethod
    def _map_gvectors_1based(g_all: np.ndarray, g_query: np.ndarray) -> np.ndarray:
        """Map integer Miller triples in ``g_query`` to 1-based indices in ``g_all``."""
        if len(g_query) == 0:
            return np.empty(0, dtype=np.int32)
        lo = np.minimum(np.min(g_all, axis=0), np.min(g_query, axis=0))
        hi = np.maximum(np.max(g_all, axis=0), np.max(g_query, axis=0))
        span = hi.astype(np.int64) - lo.astype(np.int64) + 1
        if int(span[0]) * int(span[1]) * int(span[2]) < (1 << 62):
            stride_y = int(span[2])
            stride_x = int(span[1]) * stride_y
            d_all = g_all.astype(np.int64) - lo.astype(np.int64)
            keys_all = d_all[:, 0] * stride_x + d_all[:, 1] * stride_y + d_all[:, 2]
            order = np.argsort(keys_all)
            keys_sorted = keys_all[order]

            d_q = g_query.astype(np.int64) - lo.astype(np.int64)
            keys_q = d_q[:, 0] * stride_x + d_q[:, 1] * stride_y + d_q[:, 2]
            pos = np.searchsorted(keys_sorted, keys_q)
            if np.any(pos >= len(keys_sorted)):
                raise KeyError("One or more wavefunction G-vectors are missing from global G-VECTORS.")
            if not np.array_equal(keys_sorted[pos], keys_q):
                raise KeyError("One or more wavefunction G-vectors are missing from global G-VECTORS.")
            return (order[pos] + 1).astype(np.int32)

        gmap = {tuple(g): i + 1 for i, g in enumerate(g_all)}
        return np.asarray([gmap[tuple(g)] for g in g_query], dtype=np.int32)

    def _create_dimension(self, root: nc.Dataset, length: int) -> str:
        """Yambo uses a specific naming convention for dimensions: D_000000000X"""
        dim_name = f"D_{length:010d}"
        if dim_name not in root.dimensions:
            root.createDimension(dim_name, length)
        return dim_name

    def _write_common_header(self, root: nc.Dataset, fragmented: bool = False):
        d_3 = self._create_dimension(root, 3)
        d_1 = self._create_dimension(root, 1)
        d_2 = self._create_dimension(root, 2)

        v_ver = root.createVariable("HEAD_VERSION", self.float_type, (d_3,))
        v_ver[:] = np.asarray(YAMBO_VERSION, dtype=self.np_float)

        v_rev = root.createVariable("HEAD_REVISION", self.float_type, (d_1,))
        v_rev[:] = [YAMBO_REVISION]

        v_ser = root.createVariable("SERIAL_NUMBER", self.float_type, (d_1,))
        v_ser[:] = [self.serial_number]

        v_spin = root.createVariable("SPIN_VARS", self.float_type, (d_2,))
        v_spin[:] = [self.data.electrons.nspin, self.data.electrons.nspinor]

        if fragmented:
            v_frag = root.createVariable("FRAGMENTED", self.float_type, (d_1,))
            v_frag[:] = [1]

    def _check_spatial_inversion(self) -> bool:
        """Return True if every atom maps to an equivalent atom of the same species under ``-r``."""
        a, inv_a, _ = self._get_basis()
        pos = self.data.geometry.atomic_positions
        sp_idx = np.asarray(self.data.geometry.get_species_indices(), dtype=np.int32)
        frac = pos @ inv_a  # rows are fractional coords in [a1, a2, a3]

        for sp in np.unique(sp_idx):
            f_sp = frac[sp_idx == sp]
            inv_f = -f_sp
            for row in inv_f:
                diff = row[np.newaxis, :] - f_sp
                diff -= np.rint(diff)
                dists = np.max(np.abs(diff @ a), axis=1)
                if not np.any(dists < 1e-3):
                    return False
        return True

    def _prepare_symmetries(self) -> Tuple[np.ndarray, int, bool]:
        """
        Validate symmetries, apply spatial/magnetic time-reversal conventions, and
        transform integer crystal rotations into Cartesian matrices for ``SYMMETRY``.

        Returns
        -------
        s_cart : np.ndarray, shape ``(nsym_out, 3, 3)``
            Cartesian rotation matrices (spatial operations first, TR-doubled or
            magnetic ``t_rev == 1`` operations second and negated).
        i_time_rev : int
            Time-reversal flag (``0`` or ``1``) stored in ``DIMENSIONS[9]``.
        mag_syms : bool
            True when any operation carries ``t_rev == 1``.
        """
        sym = self.data.symmetry
        s_cryst = np.rint(np.asarray(sym.rotations, dtype=np.float64)).astype(np.int32).copy()
        nsym_in = len(s_cryst)
        if sym.t_rev is not None:
            t_rev = np.asarray(sym.t_rev, dtype=np.int32).copy()
        else:
            t_rev = np.zeros(nsym_in, dtype=np.int32)

        mag_syms = bool(np.any(t_rev == 1))
        i_time_rev = 1 if (bool(sym.time_reversal) or mag_syms) else 0
        double_symmetries = not mag_syms

        i_space_inv = self._check_spatial_inversion()
        eye = np.eye(3, dtype=np.int32)
        l_identity = any(np.array_equal(s_cryst[i], eye) for i in range(nsym_in))
        l_inversion = any(np.array_equal(s_cryst[i], -eye) for i in range(nsym_in))

        if l_identity and l_inversion:
            if i_space_inv and not mag_syms:
                i_time_rev = 0
            elif not i_space_inv:
                logging.warning(
                    "Inversion (-I) is in symmetry list without exact spatial inversion on atomic positions."
                )

        if (not l_identity) and l_inversion:
            s_cryst = -s_cryst

        if i_time_rev == 0:
            double_symmetries = False

        nsym_out = (2 * nsym_in) if double_symmetries else nsym_in

        a, inv_a, _ = self._get_basis()
        inv_a_T = inv_a.T

        s_cart = np.zeros((nsym_out, 3, 3), dtype=np.float64)
        if mag_syms:
            # Spatial operations (t_rev == 0) first, magnetic TR operations (t_rev == 1) second and negated
            spatial_idx = [i for i in range(nsym_in) if t_rev[i] == 0]
            trev_idx = [i for i in range(nsym_in) if t_rev[i] == 1]
            for pos_idx, src_idx in enumerate(spatial_idx):
                s_cart[pos_idx] = a.T @ s_cryst[src_idx] @ inv_a_T
            offset = len(spatial_idx)
            for pos_idx, src_idx in enumerate(trev_idx):
                s_cart[offset + pos_idx] = -(a.T @ s_cryst[src_idx] @ inv_a_T)
        else:
            for i in range(nsym_in):
                mat = a.T @ s_cryst[i] @ inv_a_T
                s_cart[i] = mat
                if double_symmetries:
                    s_cart[i + nsym_in] = -mat

        return s_cart, i_time_rev, mag_syms

    def _build_global_gvectors(self, b: np.ndarray, lat_norms: np.ndarray) -> np.ndarray:
        """
        Use exact DFT charge-density G-vectors when available, otherwise construct an
        inversion-closed G-sphere up to ``4 * ecutwfc`` containing every wavefunction
        G-vector, sorted by ``(|G|, G_z, G_y, G_x)``.
        """
        if self.data.rho_gvectors is not None and len(self.data.rho_gvectors) > 0:
            gvecs = np.asarray(self.data.rho_gvectors, dtype=np.int32)
            # Ensure every wavefunction G-vector exists in gvecs
            lo = np.minimum(np.min(gvecs, axis=0), np.min(self.gvectors, axis=0))
            hi = np.maximum(np.max(gvecs, axis=0), np.max(self.gvectors, axis=0))
            span = hi.astype(np.int64) - lo.astype(np.int64) + 1
            if int(span[0]) * int(span[1]) * int(span[2]) < (1 << 62):
                stride_y = int(span[2])
                stride_x = int(span[1]) * stride_y
                d_r = gvecs.astype(np.int64) - lo.astype(np.int64)
                keys_r = np.sort(d_r[:, 0] * stride_x + d_r[:, 1] * stride_y + d_r[:, 2])
                d_w = self.gvectors.astype(np.int64) - lo.astype(np.int64)
                keys_w = d_w[:, 0] * stride_x + d_w[:, 1] * stride_y + d_w[:, 2]
                pos = np.searchsorted(keys_r, keys_w)
                in_r = (pos < len(keys_r)) & (keys_r[np.minimum(pos, len(keys_r) - 1)] == keys_w)
                missing = self.gvectors[~in_r]
            else:
                existing = set(map(tuple, gvecs))
                missing_list = [g for g in self.gvectors if tuple(g) not in existing]
                missing = np.asarray(missing_list, dtype=np.int32) if missing_list else np.empty((0, 3), dtype=np.int32)
            if len(missing) > 0:
                logging.warning(
                    f"Appending {len(missing)} wavefunction G-vectors absent from rho_gvectors."
                )
                gvecs = np.vstack([gvecs, missing])
            return gvecs

        parts = [self.gvectors, -self.gvectors]

        # Expand to 4 * ecutwfc sphere if ecutwfc is known (capped to stay fast/bounded)
        if self.data.ecutwfc is not None and self.data.ecutwfc > 0.0:
            ecut_rho = 4.0 * float(self.data.ecutwfc)
            g_max_norm = np.sqrt(2.0 * ecut_rho)
            a, _, _ = self._get_basis()
            # Tight integer bounds: |g_i| <= g_max_norm * |a_i| / (2*pi)
            bounds = np.ceil(g_max_norm * np.linalg.norm(a, axis=1) / (2.0 * np.pi)).astype(int) + 1
            est_points = int((2 * bounds[0] + 1) * (2 * bounds[1] + 1) * (2 * bounds[2] + 1))
            if est_points <= 2_000_000:
                i1 = np.arange(-bounds[0], bounds[0] + 1, dtype=np.int32)
                i2 = np.arange(-bounds[1], bounds[1] + 1, dtype=np.int32)
                i3 = np.arange(-bounds[2], bounds[2] + 1, dtype=np.int32)
                grid = np.stack(np.meshgrid(i1, i2, i3, indexing='ij'), axis=-1).reshape(-1, 3)
                g_cart = grid @ b
                e_ha = 0.5 * np.sum(g_cart ** 2, axis=-1)
                parts.append(grid[e_ha <= ecut_rho])

        gvecs = np.unique(np.vstack(parts), axis=0).astype(np.int32)
        g_cart = gvecs @ b
        g_yambo = g_cart * lat_norms / (2.0 * np.pi)
        norms = np.linalg.norm(g_cart, axis=1)
        order = np.lexsort((g_yambo[:, 0], g_yambo[:, 1], g_yambo[:, 2], np.round(norms, 6)))
        return gvecs[order]

    def _get_gvecs_and_basis(self):
        a, _, b = self._get_basis()
        lat_norms = np.max(np.abs(a), axis=1)
        if self._gvecs_to_use is None:
            self._gvecs_to_use = self._build_global_gvectors(b, lat_norms)
        return a, b, lat_norms, self._gvecs_to_use

    def _sort_pseudo_for_yambo(self, pseudo):
        """Sort projectors ascending by D_i (matching p2y's DIAGO output order)."""
        if not hasattr(pseudo, '_yambo_sorted'):
            order = np.argsort(pseudo.d, kind='mergesort')
            if not np.array_equal(order, np.arange(len(order))):
                pseudo.beta = [pseudo.beta[i] for i in order]
                pseudo.lbeta = [pseudo.lbeta[i] for i in order]
                if pseudo.jbeta is not None:
                    pseudo.jbeta = [pseudo.jbeta[i] for i in order]
                pseudo.d = pseudo.d[order]
                for attr in ('_spline_qmax', '_q_spline_fl', '_q_spline_df'):
                    if hasattr(pseudo, attr):
                        delattr(pseudo, attr)
            pseudo._yambo_sorted = True

    def write_db1(self):
        db1_path = self.output_dir / "ns.db1"
        logging.info(f"Writing {db1_path}...")

        a, b, lat_norms, gvecs_to_use = self._get_gvecs_and_basis()
        species_list = self.data.geometry.atomic_species
        ntype = len(species_list)
        sp_indices = self.data.geometry.get_species_indices()
        species_z = self.data.geometry.get_species_z()

        atom_counts = [sp_indices.count(i + 1) for i in range(ntype)]
        max_atoms = max(atom_counts) if atom_counts else 0

        s_cart, i_time_rev, mag_syms = self._prepare_symmetries()
        nsym_yambo = len(s_cart)

        g_yambo = (gvecs_to_use @ b) * lat_norms / (2.0 * np.pi)
        k_yambo = (np.asarray(self.data.kpoints.kpts, dtype=np.float64) @ b) * lat_norms / (2.0 * np.pi)

        nk = self.data.kpoints.nk
        nbnd = self.data.electrons.nbnd
        nspin = self.data.electrons.nspin

        wfc_grid_data = np.full((nk, self.max_igk), -1, dtype=np.int32)
        non_empty_q = [g for g in self.wfc_gvectors if g is not None and len(g) > 0]
        if non_empty_q:
            all_mapped = self._map_gvectors_1based(gvecs_to_use, np.vstack(non_empty_q))
            offset = 0
            for ik, ng_k in enumerate(self.wfc_ng):
                if ng_k > 0:
                    wfc_grid_data[ik, :ng_k] = all_mapped[offset:offset + ng_k]
                    offset += ng_k
        wf_ng = int(np.max(wfc_grid_data))

        with nc.Dataset(db1_path, 'w', format='NETCDF4') as root:
            d3 = self._create_dimension(root, 3)
            d1 = self._create_dimension(root, 1)
            d18 = self._create_dimension(root, 18)
            d_ntype = self._create_dimension(root, ntype)
            d_max_atoms = self._create_dimension(root, max_atoms)
            d_nsym = self._create_dimension(root, nsym_yambo)
            d_ng_vec = self._create_dimension(root, len(g_yambo))
            d_nk = self._create_dimension(root, nk)
            d_nbnd = self._create_dimension(root, nbnd)
            d_nspin = self._create_dimension(root, nspin)
            d_wf_ncx = self._create_dimension(root, self.max_igk)

            # DIMENSIONS vector layout (18 entries):
            # [0] serial, [1:4] version (maj,min,pat), [4] revision, [5] nbnd, [6] nk,
            # [7] ng_vec, [8] max_igk, [9] i_time_rev, [10] nsym, [11] nspinor,
            # [12] nspin, [13] temperature (Ha), [14] nelec, [15] xc_kind,
            # [16] xc_functional, [17] reserved (0).
            v_dim = root.createVariable("DIMENSIONS", self.float_type, (d18,))
            dims_array = np.zeros(18, dtype=self.np_float)
            dims_array[0] = self.serial_number
            dims_array[1] = YAMBO_VERSION[0]
            dims_array[2] = YAMBO_VERSION[1]
            dims_array[3] = YAMBO_VERSION[2]
            dims_array[4] = YAMBO_REVISION
            dims_array[5] = nbnd
            dims_array[6] = nk
            dims_array[7] = len(gvecs_to_use)
            dims_array[8] = self.max_igk
            dims_array[9] = i_time_rev
            dims_array[10] = nsym_yambo
            dims_array[11] = self.data.electrons.nspinor
            dims_array[12] = nspin
            dims_array[13] = self.data.electrons.temperature
            dims_array[14] = self.data.electrons.nelec
            dims_array[15] = self.data.electrons.xc_kind
            dims_array[16] = self.data.electrons.xc_functional
            dims_array[17] = 0
            v_dim[:] = dims_array

            root.createVariable("WF_G_COMPONENTS", self.float_type, (d1,))[:] = [wf_ng]
            root.createVariable("MAX_ATOMS", self.float_type, (d1,))[:] = [max_atoms]
            root.createVariable("number_of_atom_species", self.float_type, (d1,))[:] = [ntype]
            root.createVariable("EXX_FRACTION", self.float_type, (d1,))[:] = [self.data.electrons.exx_fraction]
            root.createVariable("EXX_SCREENING", self.float_type, (d1,))[:] = [self.data.electrons.exx_screening]
            root.createVariable("mag_syms", self.float_type, (d1,))[:] = [1 if mag_syms else 0]
            root.createVariable("GPL_REVISION", self.float_type, (d1,))[:] = [YAMBO_GPL_REVISION]

            # Geometry (Fortran a(ivec, xyz) -> C a.T)
            root.createVariable("LATTICE_PARAMETER", self.float_type, (d3,))[:] = lat_norms
            root.createVariable("LATTICE_VECTORS", self.float_type, (d3, d3))[:] = a.T

            # Atoms
            root.createVariable("N_ATOMS", self.float_type, (d_ntype,))[:] = atom_counts

            pos_data = np.zeros((ntype, max_atoms, 3), dtype=np.float64)
            atom_map = np.zeros((ntype, max_atoms), dtype=np.float64)
            for isp in range(ntype):
                atom_indices = [i for i, si in enumerate(sp_indices) if si == isp + 1]
                for loc_i, glob_i in enumerate(atom_indices):
                    pos_data[isp, loc_i, :] = self.data.geometry.atomic_positions[glob_i]
                    atom_map[isp, loc_i] = glob_i + 1

            root.createVariable("ATOM_POS", self.float_type, (d_ntype, d_max_atoms, d3))[:] = pos_data
            root.createVariable("atomic_numbers", self.float_type, (d_ntype,))[:] = species_z
            masses = self.data.geometry.atomic_masses if self.data.geometry.atomic_masses else [1.0] * ntype
            root.createVariable("ATOM_MASS", self.float_type, (d_ntype,))[:] = masses
            root.createVariable("ATOM_MAP", self.float_type, (d_ntype, d_max_atoms))[:] = atom_map

            # Symmetries (Fortran dl_sop(3, 3, nsym) -> C (nsym, 3, 3) transposed per matrix)
            sym_var = root.createVariable("SYMMETRY", self.float_type, (d_nsym, d3, d3))
            sym_var[:] = np.transpose(s_cart, (0, 2, 1))

            # Reciprocal lattice & k-points
            root.createVariable("G-VECTORS", self.float_type, (d3, d_ng_vec))[:] = g_yambo.T
            root.createVariable("K-POINTS", self.float_type, (d3, d_nk))[:] = k_yambo.T
            root.createVariable("EIGENVALUES", self.float_type, (d_nspin, d_nk, d_nbnd))[:] = self.wfc_eigs
            root.createVariable("WFC_NG", self.float_type, (d_nk,))[:] = self.wfc_ng
            root.createVariable("WFC_GRID", self.float_type, (d_nk, d_wf_ncx))[:] = wfc_grid_data

        logging.info(f"Done writing {db1_path}")

    def write_wf_master(self):
        wf_path = self.output_dir / "ns.wf"
        logging.info(f"Writing {wf_path}...")
        with nc.Dataset(wf_path, 'w', format='NETCDF4') as root:
            self._write_common_header(root, fragmented=True)
            d_2 = self._create_dimension(root, 2)
            band_groups = root.createVariable("BAND_GROUPS", self.float_type, (d_2,))
            band_groups[:] = [self.data.electrons.nbnd, 1]

    def write_wf(self):
        nspinor = self.data.electrons.nspinor
        nbnd_total = self.data.electrons.nbnd
        nk = self.data.kpoints.nk
        nspin = self.data.electrons.nspin

        current_ifrag = None
        root = None
        wf_var = None
        created_frags = set()

        try:
            wf_iter = iter(self.data.get_wavefunctions(load_coefs=True))
            wf_data = next(wf_iter, None)
            if wf_data is None:
                return
            with tqdm(
                total=nspin * nk,
                desc="ns.wf_frag",
                bar_format=_TQDM_BAR_FMT,
            ) as pbar:
                while wf_data is not None:
                    ik = wf_data.k_index + 1
                    ispin = wf_data.ispin + 1
                    ifrag = ik if ispin == 1 else ik + nk

                    if current_ifrag != ifrag:
                        if root is not None:
                            root.close()
                        current_ifrag = ifrag
                        wf_var = None
                        wf_path = self.output_dir / f"ns.wf_fragments_{ifrag}_1"
                        mode = 'a' if ifrag in created_frags else 'w'
                        if mode == 'w':
                            pbar.update(1)
                        root = nc.Dataset(wf_path, mode, format='NETCDF4')
                        created_frags.add(ifrag)

                        d_igwx = self._create_dimension(root, self.max_igk)
                        d_nspinor = self._create_dimension(root, nspinor)
                        d_nbnd = self._create_dimension(root, nbnd_total)
                        d_cmplx = self._create_dimension(root, 2)

                        var_name = f"WF_COMPONENTS_@_SP_POL{ispin}_K{ik}_BAND_GRP_1"
                        if var_name in root.variables:
                            wf_var = root.variables[var_name]
                        else:
                            wf_var = root.createVariable(
                                var_name, self.float_type, (d_nbnd, d_nspinor, d_igwx, d_cmplx)
                            )

                    ng = len(wf_data.gvectors)
                    n_batch = wf_data.ibnd_end - wf_data.ibnd_start
                    wf_comps = np.zeros((n_batch, nspinor, self.max_igk, 2), dtype=self.np_float)

                    coefs = wf_data.coefficients
                    if coefs.ndim == 2:
                        coefs = coefs[:, np.newaxis, :]
                    wf_comps[:, :, :ng, 0] = coefs.real
                    wf_comps[:, :, :ng, 1] = coefs.imag

                    wf_var[wf_data.ibnd_start:wf_data.ibnd_end, :, :, :] = wf_comps
                    wf_data = next(wf_iter, None)
        finally:
            if root is not None:
                root.close()

    def write_kb_pp_master(self):
        if not self.data.pseudopotentials:
            return

        species_list = self.data.geometry.atomic_species
        n_species = len(species_list)
        max_nbeta = max(
            (self.data.pseudopotentials[sp].number_of_proj for sp in species_list if sp in self.data.pseudopotentials),
            default=0,
        )
        if max_nbeta == 0:
            logging.info("All pseudopotentials have zero nonlocal projectors; skipping ns.kb_pp_pwscf.")
            return

        master_path = self.output_dir / "ns.kb_pp_pwscf"

        sp_indices = self.data.geometry.get_species_indices()
        atom_counts = np.array([sp_indices.count(i + 1) for i in range(n_species)], dtype=self.np_float)
        max_atoms_sp = int(np.max(atom_counts)) if len(atom_counts) > 0 else 0

        atom_l_comp = np.zeros(n_species, dtype=self.np_float)
        atom_pos = np.zeros((n_species, max_atoms_sp, 3), dtype=self.np_float)
        pp_table = np.zeros((max_nbeta, n_species, 3), dtype=self.np_float)
        pp_kbs = np.zeros((max_nbeta, n_species), dtype=self.np_float)
        pp_table[:, :, 2] = 1.0

        for isp, sp in enumerate(species_list):
            idx = [i for i, si in enumerate(sp_indices) if si == isp + 1]
            for loc_i, glob_i in enumerate(idx):
                atom_pos[isp, loc_i, :] = self.data.geometry.atomic_positions[glob_i]

            pseudo = self.data.pseudopotentials.get(sp)
            if not pseudo:
                continue
            self._sort_pseudo_for_yambo(pseudo)
            if len(pseudo.lbeta) > 0:
                atom_l_comp[isp] = max(pseudo.lbeta)

            for ib in range(pseudo.number_of_proj):
                pp_table[ib, isp, 0] = pseudo.lbeta[ib] + 1
                pp_table[ib, isp, 1] = (
                    round(2.0 * pseudo.jbeta[ib]) if (pseudo.has_so and pseudo.jbeta is not None) else 0
                )
                ekb = float(pseudo.d[ib])
                pp_kbs[ib, isp] = 1.0 if ekb > 0.0 else (-1.0 if ekb < 0.0 else 0.0)

        with nc.Dataset(master_path, 'w', format='NETCDF4') as root:
            self._write_common_header(root, fragmented=True)
            d_3 = self._create_dimension(root, 3)
            d_4 = self._create_dimension(root, 4)
            d_maxbeta = self._create_dimension(root, max_nbeta)
            d_nspecies = self._create_dimension(root, n_species)
            d_max_atoms_sp = self._create_dimension(root, max_atoms_sp)

            pp_n_l_max = int(np.max(atom_l_comp)) + 1 if len(atom_l_comp) > 0 else 0
            root.createVariable("PARS", self.float_type, (d_4,))[:] = [
                max_atoms_sp, n_species, max_nbeta, pp_n_l_max
            ]
            root.createVariable("N_ATOMS", self.float_type, (d_nspecies,))[:] = atom_counts
            root.createVariable("ATOM_L_COMP", self.float_type, (d_nspecies,))[:] = atom_l_comp
            root.createVariable("PP_TABLE", self.float_type, (d_maxbeta, d_nspecies, d_3))[:] = pp_table
            root.createVariable("ATOM_POS", self.float_type, (d_nspecies, d_max_atoms_sp, d_3))[:] = atom_pos
            root.createVariable("PP_KBS", self.float_type, (d_maxbeta, d_nspecies))[:] = pp_kbs

    def write_kb_pp(self):
        if not self.data.pseudopotentials:
            return

        species_list = self.data.geometry.atomic_species
        n_species = len(species_list)
        max_nbeta = max(
            (self.data.pseudopotentials[sp].number_of_proj for sp in species_list if sp in self.data.pseudopotentials),
            default=0,
        )

        a, b, _, gvecs_to_use = self._get_gvecs_and_basis()
        omega = float(np.abs(np.linalg.det(a)))
        nk = self.data.kpoints.nk

        if max_nbeta > 0:
            kb_species = []
            for sp in species_list:
                pseudo = self.data.pseudopotentials.get(sp)
                if pseudo:
                    self._sort_pseudo_for_yambo(pseudo)
                    if pseudo.number_of_proj > 0:
                        kb_species.append((sp, pseudo))

            # Precompute per-species KB radial splines with progress feedback
            global_kpg_max = 0.0
            kpg_norms = []
            for ik in range(nk):
                local_gvectors = self.wfc_gvectors[ik]
                k_c = np.asarray(self.data.kpoints.kpts[ik], dtype=np.float64) @ b
                g_cart = local_gvectors @ b
                kn = np.linalg.norm(k_c[np.newaxis, :] + g_cart, axis=1)
                kpg_norms.append(kn)
                if len(kn) > 0:
                    global_kpg_max = max(global_kpg_max, float(np.max(kn)))

            if global_kpg_max > 0.0:
                with tqdm(
                    kb_species,
                    desc="KB splines",
                    bar_format=_TQDM_BAR_FMT,
                ) as pbar:
                    for _, pseudo in pbar:
                        if not hasattr(pseudo, '_spline_qmax') or global_kpg_max > pseudo._spline_qmax:
                            pseudo._build_splines(global_kpg_max)

            with tqdm(
                range(nk),
                desc="ns.kb_pp",
                bar_format=_TQDM_BAR_FMT,
            ) as pbar:
                for ik in pbar:
                    frag_path = self.output_dir / f"ns.kb_pp_pwscf_fragment_{ik + 1}"
                    ng_k = len(self.wfc_gvectors[ik])
                    kpg_norm = kpg_norms[ik]

                    kb_comps = np.zeros((max_nbeta, n_species, self.max_igk), dtype=self.np_float)
                    kbd_comps = np.zeros((max_nbeta, n_species, self.max_igk), dtype=self.np_float)

                    for isp, sp in enumerate(species_list):
                        pseudo = self.data.pseudopotentials.get(sp)
                        if not pseudo or pseudo.number_of_proj == 0:
                            continue
                        pp_kb, pp_kbd, _ = pseudo.compute_kb_projectors(kpg_norm, omega)
                        nbeta = pseudo.number_of_proj
                        kb_comps[:nbeta, isp, :ng_k] = pp_kb.T
                        kbd_comps[:nbeta, isp, :ng_k] = pp_kbd.T

                    with nc.Dataset(frag_path, 'w', format='NETCDF4') as root:
                        d_ng = self._create_dimension(root, self.max_igk)
                        d_maxbeta = self._create_dimension(root, max_nbeta)
                        d_nspecies = self._create_dimension(root, n_species)
                        root.createVariable(f"PP_KB_K{ik + 1}", self.float_type, (d_maxbeta, d_nspecies, d_ng))[:] = kb_comps
                        root.createVariable(f"PP_KBD_K{ik + 1}", self.float_type, (d_maxbeta, d_nspecies, d_ng))[:] = kbd_comps

        # Write NLCC if ANY species has NLCC
        nlcc_species = [
            (isp, sp, self.data.pseudopotentials.get(sp))
            for isp, sp in enumerate(species_list)
            if self.data.pseudopotentials.get(sp) is not None and self.data.pseudopotentials[sp].has_nlcc
        ]
        if nlcc_species:
            nlcc_path = self.output_dir / "ns.nlcc_pp_pwscf"
            sp_indices = self.data.geometry.get_species_indices()
            q_cart = gvecs_to_use @ b
            q_norm = np.linalg.norm(q_cart, axis=1)
            ng = len(gvecs_to_use)
            nlcc_total = np.zeros(ng, dtype=np.complex128)
            has_nlcc_flags = np.zeros(n_species, dtype=self.np_float)

            with tqdm(
                nlcc_species,
                desc="ns.nlcc_pp",
                bar_format=_TQDM_BAR_FMT,
            ) as pbar:
                for isp, _, sp_pseudo in pbar:
                    has_nlcc_flags[isp] = 1.0
                    nlcc_atom = sp_pseudo.compute_nlcc(q_norm) / omega
                    idx = [i for i, si in enumerate(sp_indices) if si == isp + 1]
                    if idx:
                        pos = self.data.geometry.atomic_positions[idx]
                        # Chunk over G-vectors to bound (chunk, n_atoms_sp) structure-factor RAM
                        chunk_g = 65536
                        sf = np.empty(ng, dtype=np.complex128)
                        for g0 in range(0, ng, chunk_g):
                            g1 = min(ng, g0 + chunk_g)
                            # NLCC structure factor: sum_a exp(-i G . R_a)
                            phase = q_cart[g0:g1] @ pos.T
                            sf[g0:g1] = np.sum(np.exp(-1j * phase), axis=1)
                        nlcc_total += sf * nlcc_atom

            with nc.Dataset(nlcc_path, 'w', format='NETCDF4') as root:
                self._write_common_header(root, fragmented=False)
                d_1 = self._create_dimension(root, 1)
                d_ng = self._create_dimension(root, ng)
                d_cmplx = self._create_dimension(root, 2)
                d_sp = self._create_dimension(root, n_species)

                root.createVariable("NUM_ATOMIC_SPECIES", self.float_type, (d_1,))[:] = [n_species]
                root.createVariable("NUM_RL_RHO_NLCC", self.float_type, (d_1,))[:] = [ng]
                root.createVariable("PP_HAS_NLCC_ATOM", self.float_type, (d_sp,))[:] = has_nlcc_flags

                nlcc_comps = np.zeros((ng, 2), dtype=self.np_float)
                nlcc_comps[:, 0] = nlcc_total.real
                nlcc_comps[:, 1] = nlcc_total.imag
                root.createVariable("PP_RHOG_NLCC", self.float_type, (d_ng, d_cmplx))[:] = nlcc_comps

    def write_all(self):
        self.write_db1()
        self.write_wf_master()
        self.write_wf()
        self.write_kb_pp_master()
        self.write_kb_pp()


# ============================================================================
# CLI entry point
# ============================================================================

def setup_logging():
    logging.basicConfig(
        level=logging.INFO,
        format='%(asctime)s - %(levelname)s - %(message)s',
        datefmt='%Y-%m-%d %H:%M:%S',
    )


def main():
    setup_logging()

    parser = argparse.ArgumentParser(
        description="Standalone p2y.py: Quantum ESPRESSO to Yambo SAVE converter"
    )
    parser.add_argument(
        'precision',
        nargs='?',
        choices=['double'],
        default=None,
        help="Pass 'double' for double-precision Yambo databases (default: single)"
    )

    args = parser.parse_args()
    precision = args.precision or 'single'

    logging.info("Starting standalone p2y.py (QE -> Yambo SAVE)")
    logging.info(f"Precision: {precision}")

    if precision == 'single':
        float_type = np.float32
        complex_type = np.complex64
    else:
        float_type = np.float64
        complex_type = np.complex128

    precision_types = {
        'float': float_type,
        'complex': complex_type,
        'name': precision,
    }

    parser_obj = QEParser('.', precision_types)
    logging.info("Parsing DFT data...")
    core_data = parser_obj.parse()

    writer = YamboWriter('SAVE', core_data, precision_types)

    logging.info("Writing Yambo databases...")
    writer.write_all()

    logging.info("p2y.py conversion completed successfully!")


if __name__ == '__main__':
    main()
