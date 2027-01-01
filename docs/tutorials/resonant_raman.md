# One-Phonon Resonant Raman Scattering

In **one-phonon Raman scattering**, an incoming laser photon excites a crystal, a single $\Gamma$-point ($\mathbf{q} = \mathbf{0}$) phonon is created (Stokes) or annihilated, and a scattered photon is emitted with energy shifted by $\hbar\omega_\lambda$. When the incoming or outgoing photon energy matches a real electronic or excitonic transition, the Raman intensity surges—a phenomenon known as **resonant Raman scattering**.

In this tutorial, you will compute the **one-phonon** resonant Raman profile of **monolayer $\text{WSe}_2$** (with spin–orbit coupling) at two levels of theory so you can see the impact of excitons firsthand:

1. **Independent-particle (IP) Raman:** Electrons and holes do not interact; fast, requiring only DFT energies, optical dipoles, and `ndb.elph`.
2. **Excitonic (BSE) Raman:** Electron–hole attraction forms bound excitons that dramatically reshape and enhance the resonant peaks<sup><a href="#ref-1">1</a>–<a href="#ref-3">3</a></sup>.

!!! abstract "What you will learn"
    * How to compute $\Gamma$-point electron–phonon matrix elements and $\mathbf{Q} = \mathbf{0}$ BSE excitons for monolayer $\text{WSe}_2$.
    * How to evaluate both IP and excitonic one-phonon Stokes Raman spectra with a single `yambopy` script.
    * How to use `yambopy exc-irrep` and $C_3$ angular momentum to explain why $A_1'$ dominates $E'$ at the $A_{1s}$ resonance.

Every spectrum shown below comes directly from running the exact commands on this page (with `4` MPI ranks and `OMP_NUM_THREADS=1`). If this is your first time running `pw.x`, `ph.x`, `p2y`, or `lelphc`, skim [Getting Started: Electron–Phonon Coupling](electron_phonon.md) first.

!!! note "One-phonon scope"
    We focus purely on one-phonon scattering here. Because momentum conservation fixes $\mathbf{q} = \mathbf{0}$, a single $\Gamma$-point DFPT run is all you need—no Fourier interpolation is required.

---

## Prerequisites & Setup

Make sure you have the following tools and pseudopotentials ready:

* **Quantum ESPRESSO** (`pw.x`, `ph.x`), **Yambo** (`p2y`, `yambo`, v5.2+), and **LetzElPhC** (`lelphc`).
* Relativistic norm-conserving pseudopotentials (`Se_PBE_FR.SG15v1.2.UPF`, `W_PBE_nof_FR.SG15v1.2.UPF`, available in `tests/dft_qe/pseudos_dojo/`).
* **[`yambopy`](https://github.com/yambo-code/yambopy)**, used to read `SAVE/`, `ndb.dipoles`, `ndb.elph`, and `ndb.BS_diago_Q1` and to compute the exciton–phonon couplings:

```bash
pip install yambopy
```

Set up a clean working directory organized by step:

```text
wse2_raman/
├── Se_PBE_FR.SG15v1.2.UPF
├── W_PBE_nof_FR.SG15v1.2.UPF
├── scf/        # Step 1.1: ground-state density (12x12x1)
├── nscf/       # Step 1.2: 6x6x1 NSCF -> wse2.save/SAVE/
├── ph/         # Step 1.3: Gamma-point DFPT -> ph_save/
├── elph/       # Step 2: ndb.elph, ndb.Dmats
├── gw_bse/     # Step 3: static screening (em1s), dipoles, and Q=0 BSE
└── raman/      # Step 4-5: IP & excitonic Raman spectra, symmetry analysis
```

!!! note "Tutorial parameters are intentionally underconverged"
    To finish in just a few minutes on a laptop or workstation, this tutorial uses a coarse $6\times6\times1$ $\mathbf{k}$-grid, `nbnd = 60`, `BSSNEig = 100`, and fast static screening (`em1s`, `40` bands, `2 Ry`) with a rigid scissor shift instead of a full $G_0W_0$ calculation. See the convergence note at the end of the tutorial for production settings.

---

## Step 1: DFT, Yambo `SAVE` & $\Gamma$-Point DFPT

We start with the electronic ground state and then compute the $\Gamma$-point phonons, following the same order as [Getting Started: Electron–Phonon Coupling](electron_phonon.md).

### 1.1 SCF Calculation

Move into `scf/`, save `scf.in`, and run Quantum ESPRESSO to obtain the ground-state charge density:

```fortran title="scf.in"
&control
  calculation = 'scf', prefix = 'wse2', verbosity = 'high',
  pseudo_dir = '../', wf_collect = .true.
/
&system
  ecutwfc = 120, celldm(1) = 1.0,
  noncolin = .true., lspinorb = .true.,
  ibrav = 0, nat = 3, ntyp = 2, assume_isolated = '2D'
/
&electrons
  conv_thr = 1e-15
/
ATOMIC_SPECIES
  Se   78.96   Se_PBE_FR.SG15v1.2.UPF
  W   183.84   W_PBE_nof_FR.SG15v1.2.UPF
CELL_PARAMETERS (alat)
   6.277054307   0.000000000   0.000000000
  -3.138527154   5.436088491   0.000000000
   0.000000000   0.000000000  32.125300000
ATOMIC_POSITIONS (crystal)
  W   0.3333333333  0.6666666667   0.0000000000
  Se  0.6666666667  0.3333333333   0.0988395541
  Se  0.6666666667  0.3333333333  -0.0988395541
K_POINTS {automatic}
  12 12 1 0 0 0
```

```bash
cd scf
mpirun -n 4 pw.x < scf.in > scf.out
cd ..
```

### 1.2 NSCF & Yambo `SAVE`

Next, compute the unoccupied bands needed by Yambo and initialize `SAVE/`. Move into `nscf/`, copy `wse2.save` and `wse2.xml` from `scf/`, and reuse `scf.in` as `nscf.in` with these changes:

```fortran
&control
  calculation = 'nscf'
/
&system
  nbnd = 60,
  force_symmorphic = .true.
/
&electrons
  diago_full_acc = .true.,
  conv_thr = 1e-12
/
K_POINTS {automatic}
  6 6 1 0 0 0
```

Run `pw.x` and initialize `SAVE/`:

```bash
cd nscf
cp -r ../scf/wse2.save ../scf/wse2.xml .
mpirun -n 4 pw.x < nscf.in > nscf.out
cd wse2.save
p2y
yambo
cd ../..
```

Inspecting `r_setup` confirms:

* `26` electrons (`26` filled bands, empty bands `27–60`),
* `36` BZ $\mathbf{k}$-points reduced to `7` IBZ $\mathbf{k}$-points (`24` symmetries including time reversal),
* Direct = indirect DFT band gap: `1.260700 eV` at $\mathbf{k}$-point `7` ($K$).

### 1.3 $\Gamma$-Point DFPT & `lelphc -pp`

Now compute the $\Gamma$-point phonons and perturbed Kohn–Sham potential. Move into `ph/`, copy the SCF output, run `ph.x` at $\Gamma$ only, and consolidate everything into `ph_save/` with `lelphc -pp`:

```fortran title="ph.in"
phonons on a grid
&inputph
  nq1 = 1, nq2 = 1, nq3 = 1,
  fildyn = 'wse2.dyn', tr2_ph = 1e-17, prefix = 'wse2',
  trans = .true., electron_phonon = 'dvscf', fildvscf = 'dvscf',
  ldisp = .true., reduce_io = .true., recover = .true.
/
```

```bash
cd ph
cp -r ../scf/wse2.save ../scf/wse2.xml .
mpirun -n 4 ph.x < ph.in > ph.out
lelphc -pp --code=qe -F ph.in
cd ..
```

Checking `ph.out` shows the symmetry and frequencies of all nine $\Gamma$-point modes:

```text
     Mode symmetry, D_3h (-62m) point group:

     freq (   1-   2) =          8.3  [cm-1]   --> E'              I+R
     freq (   3-   3) =          9.0  [cm-1]   --> A''2            I  
     freq (   4-   5) =        167.1  [cm-1]   --> E''             R  
     freq (   6-   7) =        237.5  [cm-1]   --> E'              I+R
     freq (   8-   8) =        240.4  [cm-1]   --> A'_1            R  
     freq (   9-   9) =        297.6  [cm-1]   --> A''2            I  
```

Modes `1–3` are the acoustic branches (carrying small $8.3\text{–}9.0\text{ cm}^{-1}$ residuals without the acoustic sum rule), while modes `4–9` are the optical modes—most notably the in-plane $E'$ doublet at $237.5\text{ cm}^{-1}$ and the out-of-plane $A_1'$ breathing mode at $240.4\text{ cm}^{-1}$.

---

## Step 2: Electron–Phonon Matrix Elements

With both `SAVE/` and `ph_save/` ready, we can compute the $\Gamma$-point electron–phonon matrix elements. Make sure `start_bnd`..`end_bnd` spans at least the optical bands (`25–30`). Move into `elph/`, save `elph.in`, and run `lelphc` (see [ELPH Input Variables](../inputs_outputs/elph_inputs.md) for all options):

```ini title="elph.in"
nkpool      = 2
nqpool      = 1
start_bnd   = 23
end_bnd     = 30
save_dir    = ../nscf/wse2.save/SAVE
ph_save_dir = ../ph/ph_save
kernel      = dfpt
convention  = standard
```

```bash
cd elph
export OMP_NUM_THREADS=1
mpirun -n 4 lelphc -F elph.in > elph.out
cd ..
```

On `4` CPU cores, this finishes in about `47 s` and writes `ndb.elph` and `ndb.Dmats`.

---

## Step 3: Static Screening (`em1s`), Dipoles & $\mathbf{Q}=\mathbf{0}$ BSE

Next, we compute the optical dipoles and $\mathbf{Q} = \mathbf{0}$ excitons with Yambo (new to GW/BSE in Yambo? See the [Yambo GW & BSE tutorials](https://wiki.yambo-code.eu/wiki/index.php?title=Rome_2023#Tutorials)). To keep the tutorial fast, we skip a full $G_0W_0$ run and instead combine static RPA screening (`em1s`, `40` bands, `2 Ry`), optical dipoles, and the $\mathbf{Q} = \mathbf{0}$ BSE with a rigid scissor shift (`KfnQP_E`):

```text
% KfnQP_E
  2.66 | 1.0 | 1.0 |
%
```

!!! info "Why use `2.66 eV` for the scissor shift?"
    In a converged 2D calculation with dense $\mathbf{k}$-sampling, the quasiparticle scissor is $\sim 0.86\text{ eV}$ and the $A_{1s}$ binding energy is $\sim 0.4\text{ eV}$. On a coarse $6\times6\times1$ mesh with `2 Ry` static screening (`NGsBlkXs`), the bare Coulomb interaction is underscreened and the binding energy is overestimated to $\sim 2.3\text{ eV}$. Adding an extra $1.8\text{ eV}$ rigid shift ($0.86 + 1.80 = 2.66\text{ eV}$) places the $A_{1s}$ exciton right at its physical energy ($1.67\text{ eV}$), aligning the Raman scan with the real laser window without paying for a dense grid.

Move into `gw_bse/`, symlink `SAVE/`, save `bse.in`, and run Yambo:

```text title="bse.in"
optics
dipoles
em1s
bse
bsk
bss
PAR_def_mode = "balanced"
NLogCPUs  = 1
rim_cut
CUTGeo    = "slab z"
RandQpts  = 1000000
RandGvec  = 100 RL
Chimod    = "HARTREE"
% BndsRnXs
  1 | 40 |
%
NGsBlkXs  = 2 Ry
% LongDrXs
  1.0 | 1.0 | 0.0 |
%
BSEmod    = "resonant"
BSKmod    = "SEX"
BSSmod    = "d"
BSENGexx  = 30 Ry
BSENGBlk  = 2 Ry
BSSNEig   = 100
WRbsWF
% KfnQP_E
  2.66 | 1.0 | 1.0 |
%
% BSEBands
  25 | 30 |
%
% BSEQptR
  1 | 1 |
%
% BDmRange
  0.02 | 0.02 | eV
%
% BEnRange
  0.0 | 4.5 | eV
%
BEnSteps  = 1000
% BLongDir
  1.0 | 1.0 | 0.0 |
%
```

```bash
cd gw_bse
ln -s ../nscf/wse2.save/SAVE .
mpirun -n 4 yambo -F bse.in -J GW_BSE > bse.out
cd ..
```

This finishes in a few minutes and writes `GW_BSE/ndb.dipoles`, `GW_BSE/ndb.BS_diago_Q1`, and the absorption spectrum `o-GW_BSE.alpha_q1_diago_bse`. Plotting the absorption spectrum shows how electron–hole attraction pulls spectral weight far below the scissor-shifted IP onset ($3.96\text{ eV}$), creating the bright $A_{1s}$ exciton at $1.674\text{ eV}$ along with higher discrete peaks at $2.10$, $2.58$, and $3.05\text{ eV}$:

<figure class="letz-figure letz-figure--transparent letz-figure--medium letz-figure--centered">
  <img class="letz-img-light" src="../assets/figures/tutorials/wse2_bse_abs_light.png" alt="Monolayer WSe2 BSE vs IP optical absorption on a 6x6x1 grid">
  <img class="letz-img-dark" src="../assets/figures/tutorials/wse2_bse_abs_dark.png" alt="Monolayer WSe2 BSE vs IP optical absorption on a 6x6x1 grid">
  <figcaption>Monolayer WSe<sub>2</sub> optical absorption from <code>o-GW_BSE.alpha_q1_diago_bse</code> (6&times;6&times;1 grid, static <code>em1s</code> screening, constant scissor shift of 2.66 eV). The bright <em>A</em><sub>1<em>s</em></sub> exciton sits at 1.67 eV, well below the scissor-shifted IP onset at 3.96 eV.</figcaption>
</figure>

!!! tip "Keep the absorption spectrum handy"
    When analyzing resonant Raman, always compare against the absorption spectrum: the Raman peaks appear at the exciton energies $E_S$ (incoming resonance) and $E_S + \hbar\omega_\lambda$ (outgoing resonance).

---

## Step 4: One-Phonon Resonant Raman with a Single `yambopy` Script

Now we can compute **both** the independent-particle (IP) baseline and the excitonic (BSE) resonant Raman spectra in a single script. Save the code below as `raman/raman_1ph_yambopy.py`:

```python title="raman_1ph_yambopy.py"
import math
import numpy as np
from yambopy import (
    YamboLatticeDB,
    YamboElectronsDB,
    YamboExcitonDB,
    YamboDipolesDB,
    LetzElphElectronPhononDB,
)
from yambopy.bse.exciton_matrix_elements import exciton_X_matelem
from yambopy.units import ha2ev

# ============ USER INPUTS ============
SAVE_dir     = "../nscf/wse2.save/SAVE"
BSE_dir      = "../gw_bse/GW_BSE"
elph_file    = "../elph/ndb.elph"
nstates      = 100            # number of Q=0 BSE eigenstates (converge this in production!)
ome_ip_range = (0.8, 3.0, 1200)
ome_ex_range = (1.4, 2.8, 2800)
broad_fwhm   = 0.02           # FWHM broadening in eV
npol         = 2              # 2 for in-plane (x, y) 2D materials, 3 for 3D bulk
ph_thresh_cm = 8.0            # skip near-zero acoustic modes below this frequency (cm^-1)
# =====================================

RY_TO_HA = 0.5
HA_TO_CM = 219474.63


def load_velocity_dipoles(lat, bse_dir, bs_bands):
    """Read and expand velocity dipoles <c k|v|v k> over the full BZ (shape: [nk, 3, nc, nv])."""
    ydip = YamboDipolesDB.from_db_file(
        lat,
        filename=f"{bse_dir}/ndb.dipoles",
        dip_type="v",
        bands_range=bs_bands,
        project=False,
        expand=False,
    )
    dip = ydip.dipoles  # (nk_ibz, 3, nc, nv) for emission
    rot = lat.sym_car[lat.kmap[:, 1]]
    dip_bz = np.einsum("kij,kjcv->kicv", rot, dip[lat.kmap[:, 0]], optimize=True)
    trev = lat.kmap[:, 1] >= len(lat.sym_car) / (1 + int(np.rint(lat.time_rev)))
    dip_bz[trev] = dip_bz[trev].conj()
    return dip_bz


def raman_1ph_ip(ome_grid_eV, ph_ha, eig_ha, dip_kpcv, g_mkmn, vol, broad_eV, npol, ph_th_cm):
    """Independent-particle one-phonon Stokes Raman tensor [N_ome, nmodes, npol, npol]."""
    nk, _, nc, nv = dip_kpcv.shape
    nmodes = g_mkmn.shape[0]
    gamma = broad_eV / ha2ev / 2.0
    ph_th = ph_th_cm / HA_TO_CM
    fac = 1.0 / nk / math.sqrt(vol)

    dip_abs = dip_kpcv[:, :npol].transpose(1, 0, 2, 3).conj()
    dE = eig_ha[:, nv:, None] - eig_ha[:, None, :nv] - 1j * gamma
    gcc = g_mkmn[:, :, nv:, nv:]
    gvv = g_mkmn[:, :, :nv, :nv]

    ten = np.zeros((len(ome_grid_eV), nmodes, npol, npol), dtype=np.complex128)
    for iw, w_eV in enumerate(ome_grid_eV):
        w = w_eV / ha2ev
        dS_res = (dip_abs / (w - dE)[None]).reshape(npol, -1)
        dS_ares = (dip_abs.conj() / (w + dE)[None]).reshape(npol, -1)
        for im in range(nmodes):
            if abs(ph_ha[im]) <= ph_th:
                continue
            dSp_res = dip_abs.conj() / (w - dE - ph_ha[im])[None]
            dSp_ares = dip_abs / (w + dE - ph_ha[im])[None]
            t_res = gcc[im].conj()[None] @ dSp_res - dSp_res @ gvv[im].conj()[None]
            t_ares = gcc[im][None] @ dSp_ares - dSp_ares @ gvv[im][None]
            R = dS_res @ t_res.reshape(npol, -1).T + dS_ares @ t_ares.reshape(npol, -1).T
            ten[iw, im] = R * math.sqrt(abs(w - ph_ha[im]) / w) * fac
    return ten


def raman_1ph_exc(ome_grid_eV, ph_ha, exc_ha, exc_dip, G_mfi, nk, vol, broad_eV, npol, ph_th_cm):
    """Excitonic (BSE) one-phonon Stokes Raman tensor [N_ome, nmodes, npol, npol]."""
    nmodes = G_mfi.shape[0]
    gamma = broad_eV / ha2ev / 2.0
    ph_th = ph_th_cm / HA_TO_CM
    fac = 1.0 / nk / math.sqrt(vol)

    d_abs = exc_dip[:npol].conj()
    d_em = exc_dip[:npol]
    E = exc_ha - 1j * gamma
    G_em = G_mfi.conj()  # emission <i|dV|f> from absorption <f|dV|i>

    ten = np.zeros((len(ome_grid_eV), nmodes, npol, npol), dtype=np.complex128)
    for iw, w_eV in enumerate(ome_grid_eV):
        w = w_eV / ha2ev
        in_res = d_em / (w - E)[None]
        in_ares = d_abs / (w + E)[None]
        for im in range(nmodes):
            if abs(ph_ha[im]) <= ph_th:
                continue
            out_res = d_abs / (w - E - ph_ha[im])[None]
            out_ares = d_em / (w + E - ph_ha[im])[None]
            R = out_res @ G_em[im] @ in_res.T + out_ares @ G_mfi[im] @ in_ares.T
            ten[iw, im] = R * math.sqrt(abs(w - ph_ha[im]) / w) * fac
    return ten


lat = YamboLatticeDB.from_db_file(filename=f"{SAVE_dir}/ns.db1")
exc = YamboExcitonDB.from_db_file(
    lat, filename="ndb.BS_diago_Q1", folder=BSE_dir, Load_WF=True, neigs=nstates
)
bs_bands = [int(exc.bs_bands[0]), int(exc.bs_bands[1])]
bands_py = [int(np.min(exc.unique_vbands)), int(np.max(exc.unique_cbands)) + 1]

elph = LetzElphElectronPhononDB(elph_file, read_all=False)
ph_ha = elph.ph_energies[0] / ha2ev
_, elph_q0 = elph.read_iq(0, bands_range=bands_py, convention="standard")
g_q0 = RY_TO_HA * elph_q0.transpose(1, 0, 2, 4, 3)

dip_bz = load_velocity_dipoles(lat, BSE_dir, bs_bands)
nk = lat.nkpoints
vol = abs(np.linalg.det(lat.lat))

# 1. Independent-particle Raman (DFT eigenvalues)
yel = YamboElectronsDB.from_db_file(folder=SAVE_dir, Expand=False)
eig_ibz = yel.eigenvalues_ibz[0] if yel.eigenvalues_ibz.ndim == 3 else yel.eigenvalues_ibz
eig_ha = eig_ibz[lat.kmap[:, 0], bands_py[0]:bands_py[1]] / ha2ev
e_ip = np.linspace(*ome_ip_range)
R_ip = raman_1ph_ip(e_ip, ph_ha, eig_ha, dip_bz, g_q0[:, :, 0], vol, broad_fwhm, npol, ph_thresh_cm)
np.savetxt("Raman_ip_intensities.dat", np.c_[e_ip, np.sum(np.abs(R_ip) ** 2, axis=(2, 3))])
np.savez("Raman_tensors_ip.npz", light_omega_eV=e_ip, ph_freq_cm1=ph_ha * HA_TO_CM, Raman_tensor=R_ip)

# 2. Excitonic (BSE) Raman
Ak = exc.get_Akcv()
G_q0 = exciton_X_matelem(
    np.zeros(3), np.zeros(3), Ak, Ak, g_q0, elph.kpoints,
    contribution="b", diagonal_only=False,
)
exc_dip = np.einsum("nkcv,kicv->in", np.squeeze(Ak, axis=(1, 2)), dip_bz, optimize=True)
e_ex = np.linspace(*ome_ex_range)
R_ex = raman_1ph_exc(e_ex, ph_ha, exc.eigenvalues.real / ha2ev, exc_dip, G_q0, nk, vol, broad_fwhm, npol, ph_thresh_cm)
np.savetxt("Raman_intensities.dat", np.c_[e_ex, np.sum(np.abs(R_ex) ** 2, axis=(2, 3))])
np.save("Raman_tensor.npy", R_ex)
np.save("Ex-ph_gamma.npy", G_q0.transpose(0, 2, 1))
```

Run the script:

```bash
cd raman
python3 raman_1ph_yambopy.py
cd ..
```

### Key User Inputs

* **`SAVE_dir`:** Path to the Yambo `SAVE/` directory from Step 1.2 (used for the lattice, symmetries, and bare DFT eigenvalues in the IP spectrum).
* **`BSE_dir`:** Path to the folder containing `ndb.dipoles` and `ndb.BS_diago_Q1` from Step 3.
* **`elph_file`:** Path to `ndb.elph` from Step 2.
* **`nstates`:** Number of $\mathbf{Q} = \mathbf{0}$ BSE exciton eigenstates included in the resonant Raman sum (must be $\le$ `BSSNEig`; converge this in production).
* **`ome_ip_range` / `ome_ex_range`:** Laser energy grid `(emin, emax, npts)` in eV for the IP and excitonic spectra, respectively.
* **`broad_fwhm`:** Full-width at half-maximum (FWHM) broadening of the intermediate electronic or excitonic states, in eV.
* **`npol`:** Number of Cartesian polarization directions (`2` for in-plane $x, y$ in 2D materials, `3` for 3D bulk).
* **`ph_thresh_cm`:** Frequency threshold in $\mathrm{cm}^{-1}$ below which acoustic modes near $\Gamma$ are skipped.

The script outputs `Raman_ip_intensities.dat`, `Raman_tensors_ip.npz`, `Raman_intensities.dat` (column `0`: photon energy in eV; columns `1..9`: mode-resolved intensities $\sum_{\mu\nu}|R^\lambda_{\mu\nu}|^2$), `Raman_tensor.npy`, and `Ex-ph_gamma.npy`.

### 4.1 Independent-Particle (IP) One-Phonon Raman

In the IP picture, the incoming photon promotes an electron from a valence band to a conduction band, the phonon scatters that electron (or hole), and the pair recombines. Because `ns.db1` holds bare DFT Kohn–Sham eigenvalues, the IP resonances begin right at the DFT direct gap ($1.261\text{ eV}$) and display double-peaked incoming/outgoing pairs separated by the phonon energy across the discrete $6\times6\times1$ interband transitions (with $A_1'$ peaking at $2.46\text{ eV}$, over an order of magnitude stronger than $E'$ at $2.21\text{ eV}$):

<figure class="letz-figure letz-figure--transparent letz-figure--medium letz-figure--centered">
  <img class="letz-img-light" src="../assets/figures/tutorials/wse2_raman_ip_light.png" alt="Independent-particle one-phonon resonant Raman spectrum of monolayer WSe2">
  <img class="letz-img-dark" src="../assets/figures/tutorials/wse2_raman_ip_dark.png" alt="Independent-particle one-phonon resonant Raman spectrum of monolayer WSe2">
  <figcaption>Independent-particle (IP) one-phonon Raman intensities of <em>A</em><sub>1</sub>′ (blue) and <em>E</em>′ (orange, &times;10) in monolayer WSe<sub>2</sub> (6&times;6&times;1 grid, bare DFT energies with <em>E</em><sub><em>g</em></sub><sup>DFT</sup> = 1.26 eV).</figcaption>
</figure>

### 4.2 Excitonic (BSE) One-Phonon Raman

With electron–hole attraction switched on, the laser couples to bound excitons $|S, \mathbf{0}\rangle$, which scatter via $\mathscr{G}^\lambda_{S'S}(\mathbf{0}, \mathbf{0})$ into intermediate excitons $|S', \mathbf{0}\rangle$ before emitting the scattered photon. Inspecting the peak intensity of each mode confirms the $D_{3h}$ selection rules down to numerical zero:

* **$E''$ (modes `4, 5`, $167.13\text{ cm}^{-1}$):** $3.1 \times 10^{-11}$ (forbidden in in-plane $x, y$ scattering).
* **$A_2''$ (mode `9`, $297.58\text{ cm}^{-1}$):** $3.6 \times 10^{-12}$ (IR-active, Raman-forbidden).
* **$A_1'$ (mode `8`, $240.43\text{ cm}^{-1}$) vs. $E'$ (modes `6, 7`, $237.51\text{ cm}^{-1}$) across the $A_{1s}$ window ($1.55\text{–}1.80\text{ eV}$):** $A_1'$ peaks at $1.700\text{ eV}$, while $E'$ peaks at $1.707\text{ eV}$, suppressed by **$2.0 \times 10^{5}\times$**.
* At the higher exciton peak near $2.58\text{ eV}$, both $A_1'$ and $E'$ are strongly active.

<figure class="letz-figure letz-figure--transparent letz-figure--centered">
  <img class="letz-img-light" src="../assets/figures/tutorials/wse2_raman_exc_light.png" alt="Excitonic one-phonon resonant Raman spectrum of monolayer WSe2">
  <img class="letz-img-dark" src="../assets/figures/tutorials/wse2_raman_exc_dark.png" alt="Excitonic one-phonon resonant Raman spectrum of monolayer WSe2">
  <figcaption>Excitonic (BSE) one-phonon Raman intensities on the 6&times;6&times;1 tutorial grid. Left: full energy window showing strong <em>A</em><sub>1</sub>′ and <em>E</em>′ resonances at the 2.58 eV exciton peak. Right: zoom around <em>A</em><sub>1<em>s</em></sub> (overlaid with BSE absorption, gray) resolving the incoming (<em>E</em><sub><em>A</em><sub>1<em>s</em></sub></sub> = 1.674 eV) and outgoing (<em>E</em><sub><em>A</em><sub>1<em>s</em></sub></sub> + <em>&hbar;&omega;</em><sub><em>A</em><sub>1</sub>′</sub> = 1.704 eV) double resonance of <em>A</em><sub>1</sub>′, while <em>E</em>′ (dashed, &times;10<sup>4</sup>) is suppressed by five orders of magnitude.</figcaption>
</figure>

---

## Step 5: Symmetry Analysis & Converged Reference

### Why $A_1'$ Dominates $E'$ at the $A_{1s}$ Resonance

To understand the selection rules directly from the BSE eigenvectors, run `yambopy exc-irrep` inside `gw_bse/`:

```bash
cd gw_bse
yambopy exc-irrep -J GW_BSE --iqpt 1 --nstates 8
```

This prints the exact $D_{3h}$ little-group decomposition (`--nstates 8` covers the four lowest doublets):

```text
Little group :  D3h
====== Exciton representations ======
Energy (eV),  degeneracy  : representation
----------------------------------------
1.6158                2  :  A1'' + A2''
1.6738                2  :  E'
2.0987                2  :  E'
2.1125                2  :  E''
```

!!! warning "Convergence: number of exciton states (`BSSNEig` / `nstates`)"
    The one-phonon Raman tensor is a coherent sum over **all** pairs of intermediate exciton states $(S, S')$. In this fast tutorial we keep only `BSSNEig = 100` (`nstates = 100`), which already captures the sharp $A_{1s}$ resonance, while higher-energy peaks and destructive interference between excitons can still shift as more states are added. In production runs, always converge `nstates` (and `BSSNEig`, e.g., `500–1000+` depending on the energy window and band range), along with the $\mathbf{k}$-grid, `BSEBands`, and screening cutoff.

You can also diagonalize the $C_3$ rotation operator inside a degenerate exciton doublet to extract its total crystal angular momentum $j_z$<sup><a href="#ref-4">4</a></sup> (noting the exact keyword names `symm_mat_cat` and `frac_vec_cart` in `yambopy`):

```python
import numpy as np
from yambopy.dbs.latticedb import YamboLatticeDB
from yambopy.dbs.excitondb import YamboExcitonDB
from yambopy.dbs.wfdb import YamboWFDB

lat = YamboLatticeDB.from_db_file('../nscf/wse2.save/SAVE/ns.db1')
exc = YamboExcitonDB.from_db_file(lat, filename='ndb.BS_diago_Q1',
                                  folder='GW_BSE', Load_WF=True, neigs=10)
wf = YamboWFDB(path='../nscf/wse2.save', latdb=lat, bands_range=[24, 30])

# Index 2 (1-based 3) is the C3 rotation in lat.sym_car
symm_c3 = lat.sym_car[2]
jvals_dark, _ = exc.total_crys_angular_momentum(
    wf, iexe=0, symm_mat_cat=symm_c3, frac_vec_cart=np.zeros(3), degen_tol=1e-2
)
jvals_a1s, _ = exc.total_crys_angular_momentum(
    wf, iexe=2, symm_mat_cat=symm_c3, frac_vec_cart=np.zeros(3), degen_tol=1e-2
)
print("Dark doublet (1.6158 eV) j_z:", np.round(jvals_dark, 4))  # [ 0.  0.]
print("A1s doublet  (1.6738 eV) j_z:", np.round(jvals_a1s, 4))   # [-1.  1.]
```

Under $C_3$ symmetry at $\Gamma$, the out-of-plane $A_1'$ mode ($j_z = 0$) drives spin-conserving **intravalley** scattering between the bright $A_{1s}$ states ($j_z = \pm 1$), producing the clean double resonance at $E_{A_{1s}}$ and $E_{A_{1s}} + \hbar\omega_{A_1'}$. By contrast, the in-plane $E'$ mode ($j_z = \pm 1$) couples opposite $K/K'$ valleys and is strongly suppressed by spin selection rules and negligible valley overlap. For finite-$\mathbf{q}$ scattering maps and $\Gamma$-point Huang–Rhys factors confirming exact $C_3$ symmetry preservation, see [Exciton–Phonon Coupling & Huang–Rhys Factors](exciton_phonon.md).

### Converged Reference Result

Even with our underconverged tutorial parameters, we already recover the characteristic two-pole (double-resonance) structure of the $A_1'$ mode. A converged calculation on a $48\times48\times1$ grid alongside $4\text{ K}$ experimental data<sup><a href="#ref-5">5</a></sup> is shown below<sup><a href="#ref-4">4</a></sup>:

<figure class="letz-figure letz-figure--transparent letz-figure--medium letz-figure--centered">
  <img class="letz-img-light" src="../assets/figures/carousel/carousel_raman_light.png" alt="Converged resonant Raman scattering profile in monolayer WSe2">
  <img class="letz-img-dark" src="../assets/figures/carousel/carousel_raman_dark.png" alt="Converged resonant Raman scattering profile in monolayer WSe2">
  <figcaption>Converged resonant Raman intensities of <em>A</em><sub>1</sub>′ (blue) and <em>E</em>′ (orange, &times;100) across the <em>A</em><sub>1<em>s</em></sub> exciton resonance of monolayer WSe<sub>2</sub>, overlaid with the GW–BSE absorption spectrum (gray) and 4 K experimental <em>A</em><sub>1</sub>′ data<sup><a href="#ref-5">5</a></sup>.</figcaption>
</figure>

---

## References

1. <a id="ref-1"></a>[S. Reichardt and L. Wirtz, *Phys. Rev. B* **99**, 174312 (2019)](https://doi.org/10.1103/PhysRevB.99.174312)
2. <a id="ref-2"></a>[S. Reichardt and L. Wirtz, *Sci. Adv.* **6**, eabb5915 (2020)](https://doi.org/10.1126/sciadv.abb5915)
3. <a id="ref-3"></a>[M. Nalabothula, L. Wirtz, and S. Reichardt, *Nano Lett.* **25**, 6160–6167 (2025)](https://doi.org/10.1021/acs.nanolett.5c00355)
4. <a id="ref-4"></a>[M. Nalabothula, D. Sangalli, F. Paleari, S. Reichardt, and L. Wirtz, *Phys. Rev. B* **113**, 205130 (2026)](https://doi.org/10.1103/7h2w-ys9h)
5. <a id="ref-5"></a>[L. P. McDonnell, J. J. S. Viner, P. Rivera, X. Xu, and D. C. Smith, *2D Mater.* **7**, 045008 (2020)](https://doi.org/10.1088/2053-1583/ab98f0)