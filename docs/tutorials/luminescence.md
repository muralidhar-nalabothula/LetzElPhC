# Phonon-Assisted Luminescence

In an indirect-gap semiconductor, the lowest-energy exciton carries a finite crystal momentum $\mathbf{Q} \neq \mathbf{0}$. Because photons carry negligible momentum, this exciton cannot recombine directly without violating momentum conservation. Instead, it emits a photon by simultaneously emitting (or absorbing) a phonon of momentum $\mathbf{q} = -\mathbf{Q}$, creating characteristic **phonon-assisted replica peaks** shifted below the indirect exciton energy by the assisting phonon energies $\hbar\omega_{\mathbf{q}\lambda}$.

In this tutorial, you will compute the **phonon-assisted luminescence** spectrum of indirect-gap rock-salt **AgBr**<sup><a href="#ref-1">1</a>,<a href="#ref-2">2</a></sup> using **LetzElPhC** (with Fourier interpolation!), **Yambo**, and **[`yambopy`](https://github.com/yambo-code/yambopy)**. Every plot and output below comes directly from running the exact commands on this page.

!!! abstract "What you will learn"
    * How to combine coarse DFPT phonons with LetzElPhC Fourier interpolation ($2\times2\times2 \to 4\times4\times4$).
    * How to compute finite-$\mathbf{Q}$ BSE excitons across the irreducible Brillouin zone in Yambo.
    * How to calculate phonon-assisted luminescence in just two `yambopy` function calls.
    * How to use `yambopy exc-irrep` to explain why only specific phonon replicas appear in the spectrum.

!!! note "Tutorial parameters are intentionally underconverged"
    To finish quickly on a laptop or workstation while demonstrating Fourier interpolation in action, this tutorial uses a $6\times6\times6$ SCF grid, a coarse $2\times2\times2$ DFPT run interpolated onto $4\times4\times4$, `nbnd = 60`, `BSSNEig = 100`, `nexc_in = 100`, `nexc_out = 10`, and fast static screening (`em1s`, `23` bands, `4 Ry`) with a rigid scissor shift ($1.36\text{ eV}$).

New to `pw.x`, `ph.x`, `p2y`, or `lelphc`? Skim [Getting Started: Electron–Phonon Coupling](electron_phonon.md) first. For the symmetry-unfolding formalism behind exciton–phonon coupling, see [Exciton–Phonon Coupling & Huang–Rhys Factors](exciton_phonon.md).

---

## Prerequisites & Setup

Make sure you have the following tools and files ready:

* **Quantum ESPRESSO** (`pw.x`, `ph.x`), **Yambo** (`p2y`, `yambo`, v5.2+), and **LetzElPhC** (`lelphc`).
* Norm-conserving pseudopotentials (`Ag.upf`, `Br.upf`, available in `tests/dft_qe/pseudos_dojo/`).
* **[`yambopy`](https://github.com/yambo-code/yambopy)**, which handles exciton–phonon coupling and luminescence postprocessing directly (with automatic BSE band detection and no extra scripts to clone):

```bash
pip install yambopy
```

Create a clean working directory organized by step so every database stays easy to track:

```text
agbr_luminescence/
├── Ag.upf
├── Br.upf
├── scf/              # Step 1.1: 6x6x6 ground-state density
├── nscf/             # Step 1.2: 4x4x4 NSCF -> AgBr.save/SAVE/
├── ph/               # Step 1.3: coarse 2x2x2 DFPT -> ph_save/
├── ph_interp/        # Step 2.1: 2x2x2 -> 4x4x4 Fourier interpolation
├── elph/             # Step 2.2: ndb.elph, ndb.Dmats
├── gw_bse/           # Step 3: static screening (em1s) and finite-Q BSE
└── lumin/            # Step 4-5: yambopy luminescence spectrum and symmetry analysis
```

---

## Step 1: DFT, Yambo Setup & Coarse DFPT

We start by building the electronic `SAVE/` database on our target $4\times4\times4$ grid and running DFPT on a much cheaper coarse $2\times2\times2$ grid.

### 1.1 SCF Calculation ($6\times6\times6$)

Move into `scf/`, save `scf.in`, and run Quantum ESPRESSO to obtain the ground-state charge density:

```fortran title="scf.in"
&CONTROL
  calculation = 'scf', prefix = 'AgBr', pseudo_dir = '../', outdir = '.', verbosity = 'high'
/
&SYSTEM
  ibrav = 0, celldm(1) = 10.91222351, nat = 2, ntyp = 2, ecutwfc = 120
/
&ELECTRONS
  conv_thr = 1.0d-17
/
ATOMIC_SPECIES
  Ag  107.8682  Ag.upf
  Br   79.9040  Br.upf
CELL_PARAMETERS (alat)
  -0.483439523   0.000000000   0.483439523
   0.000000000   0.483439523   0.483439523
  -0.483439523   0.483439523   0.000000000
ATOMIC_POSITIONS (crystal)
  Ag  0.0  0.0  0.0
  Br  0.5  0.5  0.5
K_POINTS (automatic)
  6 6 6 0 0 0
```

```bash
cd scf
mpirun -n 4 pw.x < scf.in > scf.out
cd ..
```

This yields a total energy of `-341.57376565 Ry` (within `0.2 mRy` of the $12\times12\times12$ SCF value `-341.57395678 Ry`).

### 1.2 NSCF & Yambo `SAVE` ($4\times4\times4$)

Next, compute the electronic bands on the target $4\times4\times4$ grid (commensurate with our **interpolated fine** $\mathbf{q}$-grid) and initialize Yambo's `SAVE/` database. Move into `nscf/`, copy `AgBr.save` and `AgBr.xml` from `scf/`, and reuse `scf.in` as `nscf.in` with these modifications:

```fortran
&CONTROL
  calculation = 'nscf'
/
&SYSTEM
  nbnd = 60,
  force_symmorphic = .true.
/
&ELECTRONS
  diago_full_acc = .true.,
  conv_thr = 1.0d-10,
  diagonalization = 'cg'
/
K_POINTS (automatic)
  4 4 4 0 0 0
```

Run `pw.x` and initialize `SAVE/`:

```bash
cd nscf
cp -r ../scf/AgBr.save ../scf/AgBr.xml .
mpirun -n 4 pw.x < nscf.in > nscf.out
cd AgBr.save
p2y
yambo
cd ../..
```

Inspecting `r_setup` confirms:

* `26` electrons (`13` filled bands, empty bands `14–60`),
* `64` BZ $\mathbf{k}$-points reduced to `8` IBZ $\mathbf{k}$-points (`48` spatial symmetries, no time-reversal flag needed),
* **Direct DFT gap:** `2.621740 eV` at $\mathbf{k}$-point `1` ($\Gamma$),
* **Indirect DFT gap:** `0.379131 eV` between $\mathbf{k}$-point `3` ($L$) and $\mathbf{k}$-point `1` ($\Gamma$).

### 1.3 Coarse DFPT ($2\times2\times2$) & `lelphc -pp`

Now compute the coarse $2\times2\times2$ phonons (`3` irreducible $\mathbf{q}$-points) and consolidate them with `lelphc -pp`. Because AgBr is polar, `ph.in` enables `epsil = .true.` so Quantum ESPRESSO computes the Born effective charges and dielectric tensor; LetzElPhC will read them automatically during Fourier interpolation.

```fortran title="ph.in"
phonons on a 2x2x2 coarse grid
&inputph
  reduce_io = .true.,
  nq1 = 2, nq2 = 2, nq3 = 2,
  fildyn = 'AgBr.dyn',
  tr2_ph = 1e-16,
  prefix = 'AgBr',
  trans = .true.,
  epsil = .true.,
  fildvscf = 'dvscf',
  ldisp = .true.
/
```

```bash
cd ph
cp -r ../scf/AgBr.save ../scf/AgBr.xml .
mpirun -n 4 ph.x < ph.in > ph.out
lelphc -pp --code=qe -F ph.in
cd ..
```

!!! info "What about dynamical quadrupoles?"
    LetzElPhC handles Born effective charges and the dielectric tensor automatically. The only extra file you ever need is `quadrupole.fmt` when dynamical quadrupoles are nonzero. In rock-salt AgBr ($Fm\bar{3}m$), both Ag and Br sit on inversion centers ($O_h$ site symmetry), so the rank-3 dynamical quadrupole tensor vanishes identically ($Q_{\kappa\alpha\beta\gamma} = 0$) and no `quadrupole.fmt` is needed. For non-centrosymmetric polar materials (or non-polar diamond semiconductors like Si), generate `quadrupole.fmt` using [Dynamical Quadrupoles](quadrupoles.md) and place it inside `ph_save/` before Step 2.1.

---

## Step 2: Fourier Interpolation ($2\times2\times2 \to 4\times4\times4$) & Electron–Phonon Coupling

Instead of running a much heavier DFPT calculation directly on $4\times4\times4$ (`8` irreducible $\mathbf{q}$-points)—or $12\times12\times12$ in production—we now interpolate the dynamical matrices and perturbed potentials onto our target $4\times4\times4$ mesh matching the NSCF $\mathbf{k}$-grid.

### 2.1 Interpolate with `lelphc -i`

Move into `ph_interp/`, save `interpolate.in`, and run `lelphc -i` (see [Interpolation Input Variables](../inputs_outputs/interpolation_inputs.md) for all options):

```ini title="interpolate.in"
ph_save_dir               = ../ph/ph_save
ph_save_interpolation_dir = ph_save_interpolation
interpolate_dvscf         = true
nosym                     = false
asr                       = "all_huang"
zasr                      = "crystal"
loto                      = false
nq1 = 4
nq2 = 4
nq3 = 4
```

```bash
cd ph_interp
mpirun -n 4 lelphc -i --code=qe -F interpolate.in > interp.out
cd ..
```

LetzElPhC automatically treats the long-range dipole interaction during interpolation. At the interpolated midpoint $\tfrac{1}{2}L = (0, 0, 0.25)$, the interpolated LO frequency is $137.7\text{ cm}^{-1}$, within $0.8\text{ cm}^{-1}$ of the converged $12\times12\times12$ value ($138.5\text{ cm}^{-1}$).

### 2.2 Compute `ndb.elph` and `ndb.Dmats`

Next, move into `elph/`, point `ph_save_dir` to `../ph_interp/ph_save_interpolation`, and run `lelphc` (see [ELPH Input Variables](../inputs_outputs/elph_inputs.md)):

```ini title="elph.in"
nkpool      = 2
nqpool      = 2
start_bnd   = 6
end_bnd     = 15
save_dir    = ../nscf/AgBr.save/SAVE
ph_save_dir = ../ph_interp/ph_save_interpolation
kernel      = dfpt
convention  = standard
```

```bash
cd elph
export OMP_NUM_THREADS=1
mpirun -n 4 lelphc -F elph.in > elph.out
cd ..
```

This produces `ndb.elph` (`19 MB`) and `ndb.Dmats` (`2.4 MB`). Notice that `start_bnd`..`end_bnd` (`6–15`) comfortably spans `BSEBands` (`11–14`).

!!! note "Units & momentum conventions"
    `FREQ` in `ndb.elph` is stored in Rydberg atomic units, and `yambopy`'s `LetzElphElectronPhononDB` automatically converts phonon frequencies to eV and handles either `standard` or `yambo` momentum conventions.

---

## Step 3: Static Screening (`em1s`) & Finite-$\mathbf{Q}$ BSE

To capture indirect luminescence, we need both the bright direct excitons at $\mathbf{Q} = \mathbf{0}$ (which couple to light) and the finite-momentum excitons across all `8` irreducible $\mathbf{Q}$-points (especially at $L$, where excitons accumulate at low temperature).

To keep the tutorial fast, we replace full $G_0W_0$ with a single Yambo static-screening run (`em1s`, `23` bands = `13` valence + `10` empty, `4 Ry` cutoff) and apply the paper's indirect GW **constant scissor shift**:

```text
% KfnQP_E
  1.36 | 1.0 | 1.0 |
%
```

New to GW or BSE in Yambo? See the [Yambo GW & BSE tutorials](https://wiki.yambo-code.eu/wiki/index.php?title=Rome_2023#Tutorials). Move into `gw_bse/`, symlink `SAVE/`, save `bse.in`, and run Yambo:

```text title="bse.in"
optics
dipoles
em1s
bse
bsk
bss
PAR_def_mode = "balanced"
NLogCPUs  = 1
Chimod    = "HARTREE"
RandQpts  = 1000000
RandGvec  = 100
% BndsRnXs
  1 | 23 |
%
NGsBlkXs  = 4 Ry
% LongDrXs
  1.0 | 1.0 | 1.0 |
%
BSEmod    = "resonant"
BSKmod    = "SEX"
BSSmod    = "d"
BSENGexx  = 30 Ry
BSENGBlk  = 4 Ry
BSSNEig   = 100
WRbsWF
DBsIOoff  = "BS"
% KfnQP_E
  1.36 | 1.0 | 1.0 |
%
% BSEBands
  11 | 14 |
%
% BSEQptR
  1 | 8 |
%
% BDmRange
  0.02 | 0.02 | eV
%
% BEnRange
  0.0 | 4.5 | eV
%
BEnSteps  = 1000
% BLongDir
  1.0 | 1.0 | 1.0 |
%
```

```bash
cd gw_bse
ln -s ../nscf/AgBr.save/SAVE .
mpirun -n 4 yambo -F bse.in -J GW_BSE > bse.out
cd ..
```

This writes `GW_BSE/ndb.dipoles` and `GW_BSE/ndb.BS_diago_Q1`..`Q8`. Checking the lowest exciton eigenvalues confirms the indirect gap:

* **`Q = 1` ($\Gamma$):** Triply degenerate bright direct exciton at **`3.6806 eV`**.
* **`Q = 3` ($L$):** Doubly degenerate lowest indirect exciton at **`1.4342 eV`** ($2.25\text{ eV}$ below $\Gamma$).

---

## Step 4: Compute Phonon-Assisted Luminescence with `yambopy`

All three ingredients (`SAVE/`, `elph/ndb.elph`, and `gw_bse/GW_BSE/`) are now ready. `yambopy` handles the entire postprocessing in just two calls (`exc_ph_get_inputs` + `exc_ph_luminescence`), **automatically detecting the BSE band range** from `ndb.BS_diago_Q1`. Save the script below as `lumin/luminescence_yambopy.py`:

```python title="luminescence_yambopy.py"
import numpy as np
from yambopy.exciton_phonon.excph_input_data import exc_ph_get_inputs
from yambopy.exciton_phonon.excph_luminescence import exc_ph_luminescence

# ============ USER INPUTS ============
save_path   = "../nscf/AgBr.save/SAVE"
elph_dir    = "../elph"             # contains ndb.elph
bse_dir     = "../gw_bse/GW_BSE"    # contains ndb.BS_diago_Q* and ndb.dipoles

nexc_in     = 100                   # Gamma (Q=0) intermediate excitons (must be converged!)
nexc_out    = 10                    # finite-Q emitting excitons (few needed at low T)
T_ph, T_exc = 10.0, 10.0            # lattice and effective exciton temperature (K)
emin, emax  = 1.40, 1.45            # photon energy window (eV)
estep       = 0.00002               # energy grid step (eV)
broad       = 0.002                 # Lorentzian broadening (eV)
# =====================================

# 1. Load databases (auto-detecting BSE bands), compute Dmats, Ex-ph, and dipoles
ph_energies, exc_energies, exc_energies_in, G, exc_dipoles = exc_ph_get_inputs(
    save_path, elph_dir, bse_dir,
    mode="PL",
    bse_path2=bse_dir,              # needed when nexc_out < nexc_in so Q=0 loads nexc_in states
    dipoles_path=bse_dir,
    nexc_in=nexc_in, nexc_out=nexc_out,
    phonons_range=[],               # empty = all phonon modes
    dmat_file="Dmats.npy", exph_file="Ex-ph.npy", dip_file="exc_dipoles.npy",
)

# 2. Compute phonon-assisted luminescence spectrum
w, PL = exc_ph_luminescence(
    T_ph, ph_energies, exc_energies, exc_dipoles, G,
    exc_energies_in=exc_energies_in, exc_temp=T_exc,
    ph_channels="b",                # 'e' emission, 'a' absorption, 'b' both
    nexc_out=nexc_out, nexc_in=nexc_in,
    emin=emin, emax=emax, estep=estep, broad=broad,
)
np.savetxt("luminescence.dat", np.c_[w, PL])
```

Run the script:

```bash
cd lumin
python3 luminescence_yambopy.py
cd ..
```

Under the hood, `exc_ph_get_inputs` unfolds both BSE eigenvectors and electron–phonon matrix elements using the exact same symmetry representation matrices $\mathcal{D}_{\mathbf{k}}(g)$ (saving `Dmats.npy`, `Ex-ph.npy`, and `exc_dipoles.npy`). Then `exc_ph_luminescence` evaluates the phonon-assisted emission spectrum weighted by the Bose–Einstein phonon occupation and Boltzmann exciton population.

!!! warning "Convergence tip: converge `nexc_in` ($\Gamma$), not many `nexc_out` (finite-$\mathbf{Q}$)"
    In `yambopy`, **`nexc_out`** counts the **finite-$\mathbf{Q}$** emitting excitons $|S', \mathbf{Q}\rangle$, while **`nexc_in`** counts the **$\Gamma$ ($\mathbf{Q} = \mathbf{0}$)** intermediate optical excitons $|S, \mathbf{0}\rangle$:

    * **Few finite-$\mathbf{Q}$ states (`nexc_out`) are needed:** They are weighted by the Boltzmann factor $\exp[-(E_{S'\mathbf{Q}} - E_{\min}) / k_B T]$, which exponentially suppresses higher-energy states at low temperature. Here at $T = 10\text{ K}$, the next $L$-point manifold sits $0.72\text{ eV}$ above the lowest exciton, so `nexc_out = 10` reproduces `nexc_out = 100` to machine precision (keep `bse_path2=bse_dir` when `nexc_out < nexc_in` so `exc_ph_get_inputs` still loads all `nexc_in` states at $\mathbf{Q} = \mathbf{0}$).
    * **More $\Gamma$ states (`nexc_in`) are needed and must be converged:** $\mathbf{Q} = \mathbf{0}$ states carry no Boltzmann factor and enter the coherent virtual-state sum directly. On $4\times4\times4$, reducing `nexc_in` from `100` to `20` changes the peak spectrum by `4.1%` (and to `50` by `1.2%`), so always converge `nexc_in` (and `BSSNEig` at $\Gamma$) together with the $\mathbf{k}$/$\mathbf{q}$-grid, `BSEBands`, and screening cutoff.

---

## Step 5: Symmetry Analysis, Tutorial Spectrum & Converged Reference

### Why Only Two Phonon Replicas Appear (`yambopy` Irrep Analysis)

Plotting `luminescence.dat` reveals a striking result: only **two** sharp phonon sidebands appear, at **`1.42517 eV` (`-9.03 meV`)** and **`1.42135 eV` (`-12.85 meV`)** relative to the indirect exciton at `1.4342 eV`, while the TA and LO sidebands are completely absent:

<figure class="letz-figure letz-figure--transparent letz-figure--medium letz-figure--centered">
  <img class="letz-img-light" src="../assets/figures/tutorials/agbr_luminescence_light.png" alt="AgBr phonon-assisted luminescence spectrum computed with yambopy on a 4x4x4 grid">
  <img class="letz-img-dark" src="../assets/figures/tutorials/agbr_luminescence_dark.png" alt="AgBr phonon-assisted luminescence spectrum computed with yambopy on a 4x4x4 grid">
  <figcaption>Phonon-assisted luminescence spectrum of cubic AgBr on the <code>4&times;4&times;4</code> tutorial grid at <em>T</em> = 10 K, computed with <code>yambopy</code> (<code>luminescence.dat</code>). Red line: lowest indirect exciton at <em>L</em> (1.4342 eV). Green dashed lines: expected <em>L</em>-point phonon replica positions. Only the parity-allowed <strong>TO</strong> (&minus;9.05 meV) and <strong>LA</strong> (&minus;12.93 meV) sidebands appear.</figcaption>
</figure>

To see why TA and LO are forbidden, run `yambopy exc-irrep` inside `gw_bse/` at both $\Gamma$ (`Q = 1`, point group $O_h$) and $L$ (`Q = 3`, little group $D_{3d}$)<sup><a href="#ref-3">3</a></sup>:

```bash
cd gw_bse
yambopy exc-irrep -J GW_BSE --iqpt 1 --nstates 6
yambopy exc-irrep -J GW_BSE --iqpt 3 --nstates 6
```

This prints:

```text
# Q = 1 (Gamma): Little group Oh
Energy (eV),  degeneracy  : representation
----------------------------------------
3.6806                3  :  T1u
4.2868                3  :  T1u

# Q = 3 (L): Little group D3d
Energy (eV),  degeneracy  : representation
----------------------------------------
1.4342                2  :  Eg
2.1589                2  :  Eg
2.2311                4  :  A1g + A2g + Eg
```

At low temperature ($T = 10\text{ K}$), only the lowest indirect excitons at $L$ ($E_g$, **even** under inversion) are thermally populated, while optical emission proceeds through virtual bright excitons at $\Gamma$ ($T_{1u}$, **odd** under inversion). For $\mathscr{G}^\lambda_{S'S}(\mathbf{0}, L)$ to be nonzero, inversion parity conservation requires the assisting phonon at $L$ to be **odd** under inversion<sup><a href="#ref-3">3</a>,<a href="#ref-4">4</a></sup>.

Checking `ph.out` at the $L$ point gives the phonon mode symmetries:

```text
     Mode symmetry, D_3d (-3m)  point group:

     freq (   1-   2) =         38.4  [cm-1]   --> E_g  L_3
     freq (   3-   4) =         73.0  [cm-1]   --> E_u  L_3'
     freq (   5-   5) =        104.3  [cm-1]   --> A_2u L_2'
     freq (   6-   6) =        142.8  [cm-1]   --> A_1g L_1
```

Inspecting `Ex-ph.npy` at $\mathbf{q} = L$ confirms this selection rule across all six modes:

```text
# q = L: coupling norm ||G|| between Gamma (T1u) and L (Eg)
mode 1 (TA, E_g ):   38.40 cm-1  ( -4.76 meV)  ||G|| =  0.0334 meV
mode 2 (TA, E_g ):   38.40 cm-1  ( -4.76 meV)  ||G|| =  0.0322 meV
mode 3 (TO, E_u ):   72.97 cm-1  ( -9.05 meV)  ||G|| = 73.3199 meV
mode 4 (TO, E_u ):   72.97 cm-1  ( -9.05 meV)  ||G|| = 73.3198 meV
mode 5 (LA, A_2u):  104.29 cm-1  (-12.93 meV)  ||G|| = 13.2103 meV
mode 6 (LO, A_1g):  142.78 cm-1  (-17.70 meV)  ||G|| =  0.0030 meV
```

Only the odd-parity **TO** ($E_u$, at `1.4252 eV`) and **LA** ($A_{2u}$, at `1.4214 eV`) modes carry significant coupling, whereas the even-parity **TA** ($E_g$) and **LO** ($A_{1g}$) replicas are symmetry-forbidden.

### Converged Reference Result

Even with our underconverged tutorial grid, we already recover the exact parity-allowed TO (`-9.03 meV`) and LA (`-12.85 meV`) sidebands with TA and LO forbidden. For comparison, a converged calculation on a $12\times12\times12$ grid alongside $2\text{ K}$ experimental data<sup><a href="#ref-2">2</a></sup> is shown below<sup><a href="#ref-3">3</a></sup>:

<figure class="letz-figure letz-figure--transparent letz-figure--centered">
  <img class="letz-img-light" src="../assets/figures/tutorials/agbr_paper_disp_light.png" alt="Converged 12x12x12 AgBr phonon and exciton dispersions">
  <img class="letz-img-dark" src="../assets/figures/tutorials/agbr_paper_disp_dark.png" alt="Converged 12x12x12 AgBr phonon and exciton dispersions">
  <figcaption>Converged phonon dispersion (left) and interpolated GW–BSE exciton dispersion (right) of cubic AgBr along <em>K</em> &rarr; &Gamma; &rarr; <em>L</em> &rarr; <em>W</em> &rarr; <em>X</em>.</figcaption>
</figure>

<figure class="letz-figure letz-figure--transparent letz-figure--medium letz-figure--centered">
  <img class="letz-img-light" src="../assets/figures/carousel/carousel_pl_light.png" alt="Converged 12x12x12 AgBr phonon-assisted luminescence vs 2 K experiment">
  <img class="letz-img-dark" src="../assets/figures/carousel/carousel_pl_dark.png" alt="Converged 12x12x12 AgBr phonon-assisted luminescence vs 2 K experiment">
  <figcaption>Converged phonon-assisted luminescence of AgBr vs. 2 K experiment<sup><a href="#ref-2">2</a></sup>. Red line: lowest indirect exciton at <em>L</em>; green lines: <em>L</em>-point phonon sidebands showing only the parity-allowed TO and LA peaks.</figcaption>
</figure>

---

## References

1. <a id="ref-1"></a>[M. Zanfrognini *et al.*, *Phys. Rev. Lett.* **131**, 206902 (2023)](https://doi.org/10.1103/PhysRevLett.131.206902)
2. <a id="ref-2"></a>[H. Kanzaki and S. Sakuragi, *J. Phys. Soc. Jpn.* **29**, 924–935 (1970)](https://doi.org/10.1143/JPSJ.29.924)
3. <a id="ref-3"></a>[M. Nalabothula, D. Sangalli, F. Paleari, S. Reichardt, and L. Wirtz, *Phys. Rev. B* **113**, 205130 (2026)](https://doi.org/10.1103/7h2w-ys9h)
4. <a id="ref-4"></a>[A. A. Maradudin and S. H. Vosko, *Rev. Mod. Phys.* **40**, 1–37 (1968)](https://doi.org/10.1103/RevModPhys.40.1)