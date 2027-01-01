## This file contains functions that check the data produced by LetzElPhC

import os
import re
import numpy as np
from netCDF4 import Dataset
try:
    from scipy.spatial import cKDTree
except ImportError:
    from scipy.spatial import KDTree as cKDTree


rtol_elph = 1e-04  # relative tolerance used in allclose for elph
atol_elph = 1e-06  # absolute tolerance used in allclose for elph
rtol_interp = 1e-04  # relative tolerance used in allclose for interpolation
atol_interp = 1e-05  # absolute tolerance used in allclose for interpolation
atol_dvscf = 1e-05   # absolute tolerance for dvscf (single-precision + float32 .npy refs)


def set_tolerence(rtol=1e-05, atol=1e-08, rtol_i=None, atol_i=None):
    global rtol_elph, atol_elph, rtol_interp, atol_interp
    rtol_elph = rtol
    atol_elph = atol
    if rtol_i is not None:
        rtol_interp = rtol_i
    if atol_i is not None:
        atol_interp = atol_i


def _log_fail(log_fn, msg):
    if log_fn is not None:
        log_fn(msg)


def quick_check_numeric_db(nc_db_test, nc_db_ref, var_name, rtol=None, atol=None, log_fn=None):
    if rtol is None:
        rtol = rtol_elph
    if atol is None:
        atol = atol_elph
    try:
        test_data = nc_db_test[var_name][...].data
        ref_data = nc_db_ref[var_name][...].data
    except Exception as exc:
        _log_fail(log_fn, f"  [FAIL] Missing variable '{var_name}': {exc}")
        return False
    if test_data.shape != ref_data.shape:
        _log_fail(log_fn, f"  [FAIL] Shape mismatch for '{var_name}': {test_data.shape} vs {ref_data.shape}")
        return False
    ok = np.allclose(test_data, ref_data, rtol=rtol, atol=atol)
    if not ok:
        diff = np.abs(test_data - ref_data).max() if test_data.size else 0.0
        _log_fail(log_fn, f"  [FAIL] Numeric mismatch for '{var_name}': max |diff| = {diff:.3e}")
    return ok


def make_kpositive(klist, tol=1e-6):
    # brings all kpoints in [0, 1)
    kpos = klist - np.floor(klist)
    return (kpos + tol) % 1


def find_kpt(kpt_search, tree, tol=1e-5):
    kpt_search = make_kpositive(kpt_search)
    dist, idx = tree.query(kpt_search)
    if np.any(dist > tol):
        raise ValueError(f"k-point match not found within tol={tol} (max dist={np.max(dist):.3e})")
    return idx


def build_ktree(kpts):
    tree = make_kpositive(kpts)
    return cKDTree(tree, boxsize=[1, 1, 1])


def convert_yambo_to_std(eph_mat, kpts, qpts):
    ktree = build_ktree(kpts)
    # nq, nk, nmodes, nspin, initial_band, final_band_PH_abs
    nq, nk, nmodes = eph_mat.shape[:3]
    for iq in range(nq):
        idx_q = find_kpt(qpts[iq][None, :] + kpts, ktree)
        for imode in range(nmodes):
            elph_tmp_iq = eph_mat[iq, idx_q, imode, ...].copy()
            eph_mat[iq, :, imode, ...] = elph_tmp_iq[...]


def get_nc_strings(char_in):
    # Converts netcdf array of chars to python string.
    if isinstance(char_in, np.ndarray):
        if char_in.dtype.kind == 'S':
            return b''.join(char_in).decode('utf-8').strip('\x00 ').strip()
        return ''.join(str(x) for x in char_in).strip('\x00 ').strip()
    elif isinstance(char_in, bytes):
        return char_in.decode('utf-8').strip('\x00 ').strip()
    return str(char_in).strip('\x00 ').strip()


def quick_check_char_db(nc_db_test, nc_db_ref, var_name, log_fn=None):
    try:
        test_data = nc_db_test[var_name][...].data
        ref_data = nc_db_ref[var_name][...].data
    except Exception as exc:
        _log_fail(log_fn, f"  [FAIL] Missing char variable '{var_name}': {exc}")
        return False
    t_str = get_nc_strings(test_data)
    r_str = get_nc_strings(ref_data)
    if t_str != r_str:
        _log_fail(log_fn, f"  [FAIL] String mismatch for '{var_name}': '{t_str}' vs '{r_str}'")
        return False
    return True


def check_pol_vecs(nc_db_test, nc_db_ref, rtol=None, atol=None, log_fn=None):
    # We cannot directly compare the polarization vectors as they contain
    # arbitrary phases; instead, construct the dynamical matrix and compare.
    if rtol is None:
        rtol = rtol_elph
    if atol is None:
        atol = atol_elph
    try:
        test_data = nc_db_test['POLARIZATION_VECTORS'][...].data
        ref_data = nc_db_ref['POLARIZATION_VECTORS'][...].data
        test_phfreq = nc_db_test['FREQ'][...].data
        ref_phfreq = nc_db_ref['FREQ'][...].data
    except Exception as exc:
        _log_fail(log_fn, f"  [FAIL] Missing polarization/freq data: {exc}")
        return False

    test_data = test_data[..., 0] + 1j * test_data[..., 1]
    ref_data = ref_data[..., 0] + 1j * ref_data[..., 1]

    test_ph2 = np.where(test_phfreq < 0, -test_phfreq**2, test_phfreq**2)
    ref_ph2 = np.where(ref_phfreq < 0, -ref_phfreq**2, ref_phfreq**2)

    if test_data.shape != ref_data.shape:
        _log_fail(log_fn, f"  [FAIL] Polarization vector shape mismatch: {test_data.shape} vs {ref_data.shape}")
        return False

    nq, nmodes, _, _ = ref_data.shape
    test_data = test_data.reshape(nq, nmodes, -1)
    ref_data = ref_data.reshape(nq, nmodes, -1)
    dyn_mat_ref = np.einsum('qv,qiv,qvj->qij', ref_ph2, np.linalg.inv(ref_data), ref_data, optimize=True)
    dyn_mat_test = np.einsum('qv,qiv,qvj->qij', test_ph2, np.linalg.inv(test_data), test_data, optimize=True)
    ok = np.allclose(dyn_mat_ref, dyn_mat_test, rtol=rtol, atol=atol)
    if not ok:
        _log_fail(log_fn, f"  [FAIL] Dynamical matrix mismatch: max |diff| = {np.abs(dyn_mat_test - dyn_mat_ref).max():.3e}")
    return ok


def check_elph_me(nc_db_test, nc_db_ref, log_fn=None):
    # Multiply by the overlap matrix between the two phonon eigenvector bases
    # to eliminate arbitrary phase/gauge rotations.
    try:
        test_qpts = nc_db_test['qpoints'][...].data
        ref_qpts = nc_db_ref['qpoints'][...].data
        test_kpts = nc_db_test['kpoints'][...].data
        ref_kpts = nc_db_ref['kpoints'][...].data
        test_polvec = nc_db_test['POLARIZATION_VECTORS'][...].data
        ref_polvec = nc_db_ref['POLARIZATION_VECTORS'][...].data
        test_data = nc_db_test['elph_mat'][...].data
        ref_data = nc_db_ref['elph_mat'][...].data
        ref_elph_convention = nc_db_ref['convention'][...].data
        test_elph_convention = nc_db_test['convention'][...].data
    except Exception as exc:
        _log_fail(log_fn, f"  [FAIL] Missing elph_mat data: {exc}")
        return False

    ref_elph_convention = get_nc_strings(ref_elph_convention)
    test_elph_convention = get_nc_strings(test_elph_convention)

    test_data = test_data[..., 0] + 1j * test_data[..., 1]
    ref_data = ref_data[..., 0] + 1j * ref_data[..., 1]
    test_polvec = test_polvec[..., 0] + 1j * test_polvec[..., 1]
    ref_polvec = ref_polvec[..., 0] + 1j * ref_polvec[..., 1]
    if test_polvec.shape != ref_polvec.shape or test_data.shape != ref_data.shape:
        _log_fail(log_fn, "  [FAIL] Shape mismatch in elph_mat or POLARIZATION_VECTORS")
        return False
    nq, nmodes, _, _ = ref_polvec.shape

    if ref_elph_convention != test_elph_convention:
        try:
            if ref_elph_convention != 'standard':
                convert_yambo_to_std(ref_data, ref_kpts, ref_qpts)
            if test_elph_convention != 'standard':
                convert_yambo_to_std(test_data, test_kpts, test_qpts)
        except ValueError as exc:
            _log_fail(log_fn, f"  [FAIL] Convention conversion failed: {exc}")
            return False

    # basic gauge invariance check
    test_data2 = np.sum(np.abs(test_data)**2, axis=(2, 3, 4, 5))
    ref_data2 = np.sum(np.abs(ref_data)**2, axis=(2, 3, 4, 5))

    if not np.allclose(test_data2, ref_data2, rtol=rtol_elph, atol=atol_elph):
        _log_fail(log_fn, f"  [FAIL] Gauge-invariant |g|^2 mismatch: max |diff| = {np.abs(test_data2 - ref_data2).max():.3e}")
        return False

    test_polvec = np.linalg.inv(test_polvec.reshape(nq, nmodes, -1))
    overlap_polvec = np.matmul(ref_polvec.reshape(nq, nmodes, -1), test_polvec)

    test_data = np.einsum('qxv,qkvsij->qkxsij', overlap_polvec, test_data, optimize=True)
    ref_data_sum = np.sum(ref_data)
    test_data_sum = np.sum(test_data)

    test_pass1 = np.allclose(
        np.sum(test_data, axis=(3, 4, 5)),
        np.sum(ref_data, axis=(3, 4, 5)),
        rtol=rtol_elph,
        atol=atol_elph,
    )
    if abs(ref_data_sum) > atol_elph:
        test_pass2 = test_pass1 and (abs(test_data_sum - ref_data_sum) / abs(ref_data_sum) < rtol_elph)
    else:
        test_pass2 = test_pass1 and (abs(test_data_sum - ref_data_sum) < atol_elph)

    ok = test_pass2 and np.allclose(test_data, ref_data, rtol=rtol_elph, atol=atol_elph)
    if not ok:
        _log_fail(log_fn, f"  [FAIL] elph_mat mismatch: max |diff| = {np.abs(test_data - ref_data).max():.3e}")
    return ok


def check_elph_files(test_file, ref_file, log_fn=None):
    test_pass = True
    try:
        elph_db_test = Dataset(test_file, 'r')
        elph_db_ref = Dataset(ref_file, 'r')
    except Exception as exc:
        _log_fail(log_fn, f"  [FAIL] Cannot open elph NetCDF files ({test_file}, {ref_file}): {exc}")
        return False

    try:
        numeric_vars = [
            'FREQ', 'kpoints', 'qpoints', 'qpoints_iBZ', 'qmap', 'kmap',
            'bands', 'number_of_phonon_symmetries', 'time_reversal_phonon',
            'symmetry_matrices', 'fractional_translation',
            'epsilon', 'Born_charges', 'Quadrupole_tensor',
        ]
        # Run all checks without short-circuiting so every failure is logged.
        for var in numeric_vars:
            test_pass = quick_check_numeric_db(elph_db_test, elph_db_ref, var, log_fn=log_fn) and test_pass

        test_pass = quick_check_char_db(elph_db_test, elph_db_ref, 'kernel', log_fn=log_fn) and test_pass
        test_pass = check_pol_vecs(elph_db_test, elph_db_ref, log_fn=log_fn) and test_pass
        test_pass = check_elph_me(elph_db_test, elph_db_ref, log_fn=log_fn) and test_pass
    finally:
        elph_db_test.close()
        elph_db_ref.close()
    return test_pass


def check_dmat_files(test_file, ref_file, tol=5e-4, log_fn=None):
    try:
        with Dataset(test_file, 'r') as dmat_db_test, Dataset(ref_file, 'r') as dmat_db_ref:
            test_data = dmat_db_test['Dmats'][...].data
            ref_data = dmat_db_ref['Dmats'][...].data
    except Exception as exc:
        _log_fail(log_fn, f"  [FAIL] Cannot read Dmats files ({test_file}, {ref_file}): {exc}")
        return False

    if test_data.shape != ref_data.shape:
        _log_fail(log_fn, f"  [FAIL] Dmats shape mismatch: {test_data.shape} vs {ref_data.shape}")
        return False

    test_data = test_data[..., 0] + 1j * test_data[..., 1]
    ref_data = ref_data[..., 0] + 1j * ref_data[..., 1]

    diff_max = np.abs(test_data - ref_data).max()
    if diff_max >= tol:
        _log_fail(log_fn, f"  [FAIL] Dmats max |diff| = {diff_max:.3e} >= {tol:.3e}")
        return False
    return True


# ---------------------------------------------------------------------------
# Interpolation checks
# ---------------------------------------------------------------------------

def _parse_floats(line):
    return list(map(float, re.findall(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?", line)))


def parse_dyn_qe(filepath):
    """Parse a LetzElPhC/QE text dynamical matrix file (single q-point).

    Returns (qpt, atomic_masses, dyn_mat) where dyn_mat has shape
    (3*natom, 3*natom) and includes the 1/sqrt(M_a M_b) factor removed
    (i.e. raw Cartesian force-constant blocks as stored in the dyn file).
    """
    with open(filepath, 'r') as fh:
        lines = fh.readlines()

    idx = 2  # skip two comment lines
    hdr = _parse_floats(lines[idx])
    if len(hdr) < 3:
        raise ValueError(f"Malformed header in {filepath}")
    ntype = int(round(hdr[0]))
    natom = int(round(hdr[1]))
    ibrav = int(round(hdr[2]))
    idx += 1

    if ibrav == 0:
        idx += 4  # skip Basis vectors header + 3 lattice vector lines

    masses_by_type = np.zeros(ntype, dtype=np.float64)
    for it in range(ntype):
        match = re.search(r"'[^']+'\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)", lines[idx])
        if not match:
            raise ValueError(f"Cannot parse atomic mass line in {filepath}: {lines[idx]!r}")
        masses_by_type[it] = float(match.group(1))
        idx += 1

    atomic_masses = np.zeros(natom, dtype=np.float64)
    for ia in range(natom):
        vals = _parse_floats(lines[idx])
        itype = int(round(vals[1]))
        atomic_masses[ia] = masses_by_type[itype - 1]
        idx += 1

    while idx < len(lines) and not lines[idx].strip().startswith("Dynamical"):
        idx += 1
    if idx >= len(lines):
        raise ValueError(f"No dynamical matrix block found in {filepath}")

    idx += 2  # skip "Dynamical  Matrix ..." and blank line
    qpt = np.array(_parse_floats(lines[idx]), dtype=np.float64)
    if qpt.shape != (3,):
        raise ValueError(f"Malformed q-point line in {filepath}: {lines[idx]!r}")
    idx += 2  # skip q-point and blank line

    nmodes = 3 * natom
    dyn_mat = np.zeros((nmodes, nmodes), dtype=np.complex128)
    for ia in range(natom):
        for ib in range(natom):
            pair = lines[idx].split()
            if int(pair[0]) != ia + 1 or int(pair[1]) != ib + 1:
                raise ValueError(f"Unexpected atom pair {pair[:2]} in {filepath}")
            idx += 1
            for ix in range(3):
                vals = _parse_floats(lines[idx])
                if len(vals) != 6:
                    raise ValueError(f"Malformed dyn matrix row in {filepath}: {lines[idx]!r}")
                for iy in range(3):
                    dyn_mat[3 * ia + ix, 3 * ib + iy] = vals[2 * iy] + 1j * vals[2 * iy + 1]
                idx += 1

    return qpt, atomic_masses, dyn_mat


def check_dyn_files(test_file, ref_file, rtol=None, atol=None, log_fn=None):
    if rtol is None:
        rtol = rtol_interp
    if atol is None:
        atol = atol_interp
    try:
        q_t, m_t, d_t = parse_dyn_qe(test_file)
        q_r, m_r, d_r = parse_dyn_qe(ref_file)
    except Exception as exc:
        _log_fail(log_fn, f"  [FAIL] Cannot parse dyn files ({test_file}, {ref_file}): {exc}")
        return False

    if d_t.shape != d_r.shape or m_t.shape != m_r.shape:
        _log_fail(log_fn, f"  [FAIL] dyn shape mismatch ({test_file})")
        return False
    if not np.allclose(q_t, q_r, rtol=rtol, atol=atol):
        _log_fail(log_fn, f"  [FAIL] dyn q-point mismatch ({test_file}): {q_t} vs {q_r}")
        return False
    if not np.allclose(m_t, m_r, rtol=rtol, atol=atol):
        _log_fail(log_fn, f"  [FAIL] dyn mass mismatch ({test_file})")
        return False
    if not np.allclose(d_t, d_r, rtol=rtol, atol=atol):
        _log_fail(log_fn, f"  [FAIL] dyn matrix mismatch ({test_file}): max |diff| = {np.abs(d_t - d_r).max():.3e}")
        return False
    return True


def check_dyn0_files(test_file, ref_file, rtol=None, atol=None, log_fn=None):
    if rtol is None:
        rtol = rtol_interp
    if atol is None:
        atol = atol_interp
    try:
        with open(test_file, 'r') as ft, open(ref_file, 'r') as fr:
            lt = [ln.strip() for ln in ft if ln.strip()]
            lr = [ln.strip() for ln in fr if ln.strip()]
        grid_t = list(map(int, lt[0].split()))
        grid_r = list(map(int, lr[0].split()))
        nq_t = int(lt[1].split()[0])
        nq_r = int(lr[1].split()[0])
        qpts_t = np.array([list(map(float, ln.split())) for ln in lt[2:2 + nq_t]], dtype=np.float64)
        qpts_r = np.array([list(map(float, ln.split())) for ln in lr[2:2 + nq_r]], dtype=np.float64)
    except Exception as exc:
        _log_fail(log_fn, f"  [FAIL] Cannot parse dyn0 files ({test_file}, {ref_file}): {exc}")
        return False

    if grid_t != grid_r or nq_t != nq_r:
        _log_fail(log_fn, f"  [FAIL] dyn0 grid/nq mismatch: ({grid_t}, {nq_t}) vs ({grid_r}, {nq_r})")
        return False
    if qpts_t.shape != qpts_r.shape or not np.allclose(qpts_t, qpts_r, rtol=rtol, atol=atol):
        _log_fail(log_fn, f"  [FAIL] dyn0 q-points mismatch: max |diff| = {np.abs(qpts_t - qpts_r).max():.3e}")
        return False
    return True


def check_dvscf_files(test_file, ref_file, rtol=None, atol=None, log_fn=None):
    if rtol is None:
        rtol = rtol_interp
    if atol is None:
        atol = atol_interp
    try:
        test_data = np.fromfile(test_file, dtype=np.complex128)
        if ref_file.endswith('.npy'):
            ref_raw = np.load(ref_file)
            if np.iscomplexobj(ref_raw):
                ref_data = ref_raw.astype(np.complex128).ravel()
            else:
                ref_data = ref_raw.astype(np.float64).view(np.complex128).ravel()
        else:
            ref_data = np.fromfile(ref_file, dtype=np.complex128)
    except Exception as exc:
        _log_fail(log_fn, f"  [FAIL] Cannot read dvscf files ({test_file}, {ref_file}): {exc}")
        return False

    if test_data.shape != ref_data.shape:
        _log_fail(log_fn, f"  [FAIL] dvscf size mismatch ({test_file}): {test_data.shape} vs {ref_data.shape}")
        return False
    if not np.allclose(test_data, ref_data, rtol=rtol, atol=atol):
        diff = np.abs(test_data - ref_data).max() if test_data.size else 0.0
        _log_fail(log_fn, f"  [FAIL] dvscf mismatch ({test_file}): max |diff| = {diff:.3e}")
        return False
    return True


def check_ph_save_interp_dirs(test_dir, ref_dir, rtol=None, atol=None, log_fn=None):
    """Compare an interpolated ph_save directory against a reference directory.

    Checks dyn0, dyn<N>, dvscf<N> / dvscf_paw<N> (supporting portable
    npy_dvscf*.npy in ref_dir), and patterns.<N>.xml files.
    """
    if rtol is None:
        rtol = rtol_interp
    if atol is None:
        atol = atol_interp
    if not os.path.isdir(test_dir) or not os.path.isdir(ref_dir):
        _log_fail(log_fn, f"  [FAIL] Missing interpolation directory: test='{test_dir}', ref='{ref_dir}'")
        return False

    ref_files = sorted(os.listdir(ref_dir))
    test_files = set(os.listdir(test_dir))

    dyn_re = re.compile(r'^dyn([1-9]\d*)$')
    dvscf_re = re.compile(r'^dvscf(?:_paw)?(\d+)$')
    npy_dvscf_re = re.compile(r'^npy_(dvscf(?:_paw)?\d+)\.npy$')
    pat_re = re.compile(r'^patterns\.(\d+)\.xml$')

    checked = 0
    ok = True
    ref_dyn_names = set()
    ref_dvscf_names = set()

    for name in ref_files:
        ref_path = os.path.join(ref_dir, name)
        if name == 'dyn0':
            checked += 1
            if name not in test_files:
                _log_fail(log_fn, f"  [FAIL] Missing '{name}' in '{test_dir}'")
                ok = False
            else:
                ok = check_dyn0_files(os.path.join(test_dir, name), ref_path, rtol=rtol, atol=atol, log_fn=log_fn) and ok
        elif dyn_re.match(name):
            checked += 1
            ref_dyn_names.add(name)
            if name not in test_files:
                _log_fail(log_fn, f"  [FAIL] Missing '{name}' in '{test_dir}'")
                ok = False
            else:
                ok = check_dyn_files(os.path.join(test_dir, name), ref_path, rtol=rtol, atol=atol, log_fn=log_fn) and ok
        elif dvscf_re.match(name):
            checked += 1
            ref_dvscf_names.add(name)
            if name not in test_files:
                _log_fail(log_fn, f"  [FAIL] Missing '{name}' in '{test_dir}'")
                ok = False
            else:
                ok = check_dvscf_files(os.path.join(test_dir, name), ref_path, rtol=rtol, atol=atol_dvscf, log_fn=log_fn) and ok
        elif npy_dvscf_re.match(name):
            bin_name = npy_dvscf_re.match(name).group(1)
            if bin_name in ref_dvscf_names:
                continue  # raw binary already compared
            checked += 1
            ref_dvscf_names.add(bin_name)
            if bin_name not in test_files:
                _log_fail(log_fn, f"  [FAIL] Missing '{bin_name}' in '{test_dir}'")
                ok = False
            else:
                ok = check_dvscf_files(os.path.join(test_dir, bin_name), ref_path, rtol=rtol, atol=atol_dvscf, log_fn=log_fn) and ok
        elif pat_re.match(name):
            checked += 1
            if name not in test_files:
                _log_fail(log_fn, f"  [FAIL] Missing '{name}' in '{test_dir}'")
                ok = False
            else:
                with open(os.path.join(test_dir, name), 'r') as ft, open(ref_path, 'r') as fr:
                    if ft.read().strip() != fr.read().strip():
                        _log_fail(log_fn, f"  [FAIL] Pattern XML mismatch for '{name}'")
                        ok = False

    if checked == 0:
        _log_fail(log_fn, f"  [FAIL] Reference directory '{ref_dir}' contains no dyn/dvscf/patterns files")
        return False

    # Check for unexpected extra dyn/dvscf files
    test_dyn_names = {f for f in test_files if dyn_re.match(f)}
    test_dvscf_names = {f for f in test_files if dvscf_re.match(f)}
    if ref_dyn_names and test_dyn_names != ref_dyn_names:
        _log_fail(log_fn, f"  [FAIL] dyn file set mismatch: {sorted(test_dyn_names)} vs {sorted(ref_dyn_names)}")
        ok = False
    if ref_dvscf_names and test_dvscf_names != ref_dvscf_names:
        _log_fail(log_fn, f"  [FAIL] dvscf file set mismatch: {sorted(test_dvscf_names)} vs {sorted(ref_dvscf_names)}")
        ok = False

    return ok


def check_dvbare_files(test_file, ref_file, rtol=None, atol=None, log_fn=None):
    """Compare ndb.dVbare NetCDF outputs (gauge-invariant in phonon eigenvectors)."""
    if rtol is None:
        rtol = rtol_interp
    if atol is None:
        atol = atol_interp
    try:
        db_test = Dataset(test_file, 'r')
        db_ref = Dataset(ref_file, 'r')
    except Exception as exc:
        _log_fail(log_fn, f"  [FAIL] Cannot open dVbare NetCDF files ({test_file}, {ref_file}): {exc}")
        return False

    try:
        ok = True
        ok = quick_check_numeric_db(db_test, db_ref, 'qpoints', rtol=rtol, atol=atol, log_fn=log_fn) and ok
        ok = quick_check_numeric_db(db_test, db_ref, 'FREQ', rtol=rtol, atol=atol, log_fn=log_fn) and ok
        ok = check_pol_vecs(db_test, db_ref, rtol=rtol, atol=atol, log_fn=log_fn) and ok

        test_dv = db_test['dVbare_local'][...].data
        ref_dv = db_ref['dVbare_local'][...].data
        test_pol = db_test['POLARIZATION_VECTORS'][...].data
        ref_pol = db_ref['POLARIZATION_VECTORS'][...].data

        if test_dv.shape != ref_dv.shape or test_pol.shape != ref_pol.shape:
            _log_fail(log_fn, "  [FAIL] dVbare_local or POLARIZATION_VECTORS shape mismatch")
            return False

        test_dv = test_dv[..., 0] + 1j * test_dv[..., 1]
        ref_dv = ref_dv[..., 0] + 1j * ref_dv[..., 1]
        test_pol = test_pol[..., 0] + 1j * test_pol[..., 1]
        ref_pol = ref_pol[..., 0] + 1j * ref_pol[..., 1]

        # Gauge-invariant norm check
        test_norm = np.sum(np.abs(test_dv)**2, axis=(1, 2, 3, 4))
        ref_norm = np.sum(np.abs(ref_dv)**2, axis=(1, 2, 3, 4))
        if not np.allclose(test_norm, ref_norm, rtol=rtol, atol=atol):
            _log_fail(log_fn, "  [FAIL] Gauge-invariant |dVbare_local|^2 mismatch")
            return False

        # Rotate test_dv into reference polarization-vector gauge
        nq, nmodes, _, _ = ref_pol.shape
        inv_test_pol = np.linalg.inv(test_pol.reshape(nq, nmodes, -1))
        overlap_polvec = np.matmul(ref_pol.reshape(nq, nmodes, -1), inv_test_pol)
        test_dv_rot = np.einsum('qxv,qvijk->qxijk', overlap_polvec, test_dv, optimize=True)

        if not np.allclose(test_dv_rot, ref_dv, rtol=rtol, atol=atol):
            _log_fail(log_fn, f"  [FAIL] dVbare_local mismatch: max |diff| = {np.abs(test_dv_rot - ref_dv).max():.3e}")
            return False
    except Exception as exc:
        _log_fail(log_fn, f"  [FAIL] Error checking dVbare_local: {exc}")
        return False
    finally:
        db_test.close()
        db_ref.close()

    return ok
