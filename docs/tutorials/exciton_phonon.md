# Exciton–Phonon Coupling & Huang–Rhys Factors

Electron–phonon matrix elements are the foundation, but in semiconductors—especially large-bandgap and 2D materials—light absorption and emission are dominated by **excitons** (bound electron–hole pairs). To compute real optical observables such as exciton–phonon scattering rates<sup><a href="#ref-1">1</a>–<a href="#ref-3">3</a></sup>, phonon-assisted luminescence<sup><a href="#ref-4">4</a>–<a href="#ref-6">6</a></sup>, polaronic shifts<sup><a href="#ref-7">7</a>,<a href="#ref-8">8</a></sup>, Huang–Rhys factors<sup><a href="#ref-9">9</a></sup>, or resonant Raman scattering<sup><a href="#ref-10">10</a>,<a href="#ref-11">11</a></sup>, we combine electron–phonon coupling from **LetzElPhC** with excitons from **Yambo**, using **[`yambopy`](https://github.com/yambo-code/yambopy)** for postprocessing.

!!! abstract "What you will learn"
    * The physical intuition and equations behind exciton–phonon coupling.
    * How to combine LetzElPhC (`ndb.elph`) and Yambo finite-$\mathbf{Q}$ BSE excitons on monolayer $\text{WSe}_2$.
    * How to plot gauge-invariant exciton–phonon coupling maps across the Brillouin zone.
    * How to compute mode-resolved $\Gamma$-point exciton Huang–Rhys factors in seconds.

---

## Prerequisites

Install [`yambopy`](https://github.com/yambo-code/yambopy) if you don't already have it:

```bash
pip install yambopy
```

If this is your first time running LetzElPhC, skim [Getting Started: Electron–Phonon Coupling](electron_phonon.md) first to familiarize yourself with the basic DFT/DFPT/`lelphc` workflow.

---

## Part 1: Exciton–Phonon Coupling

### A Quick Conceptual Tour

Before running any calculations, let's look at what we are actually computing. In the Bethe–Salpeter equation (BSE)<sup><a href="#ref-12">12</a></sup>, an exciton with total crystal momentum $\mathbf{Q}$ and state index $S$ is written as a coherent superposition of electron–hole pairs:

$$
|S, \mathbf{Q}\rangle = \sum_{c,v,\mathbf{k}} X_{\mathbf{k}cv}^{S;(\mathbf{Q})}\, \hat{a}_{c\mathbf{k}}^\dagger \hat{a}_{v\mathbf{k}-\mathbf{Q}} |0\rangle. \tag{1}\label{eq:bse-exciton}
$$

Here is what each symbol represents:

* $|0\rangle$ is the electronic ground state (all valence bands filled, all conduction bands empty).
* $\hat{a}_{c\mathbf{k}}^\dagger$ creates an electron in conduction band $c$ at wavevector $\mathbf{k}$, while $\hat{a}_{v\mathbf{k}-\mathbf{Q}}$ removes an electron from valence band $v$ at $\mathbf{k}-\mathbf{Q}$ (leaving a hole behind). Together, $\hat{a}_{c\mathbf{k}}^\dagger \hat{a}_{v\mathbf{k}-\mathbf{Q}} |0\rangle$ forms a single electron–hole pair with total crystal momentum $\mathbf{k} - (\mathbf{k} - \mathbf{Q}) = \mathbf{Q}$.
* $X_{\mathbf{k}cv}^{S;(\mathbf{Q})}$ is the BSE exciton eigenvector (envelope function), giving the complex weight of each $(c, v, \mathbf{k})$ pair in exciton $|S, \mathbf{Q}\rangle$.
* The sum runs over all conduction bands $c$, valence bands $v$, and wavevectors $\mathbf{k}$ in the Brillouin zone (using Yambo's backward convention, where the electron is at $\mathbf{k}$ and the hole is at $\mathbf{k}-\mathbf{Q}$).

When this exciton absorbs a phonon of momentum $\mathbf{q}$ and mode $\lambda$, it scatters into a new exciton state $|S', \mathbf{Q}+\mathbf{q}\rangle$. Physically, this happens because the phonon scatters **either** the electron **or** the hole. The corresponding exciton–phonon coupling matrix element is<sup><a href="#ref-1">1</a>,<a href="#ref-3">3</a>,<a href="#ref-5">5</a>,<a href="#ref-13">13</a></sup>:

$$
\begin{aligned}
\mathscr{G}^{\lambda}_{S'S}(\mathbf{Q},\mathbf{q}) =\;
&\sum_{\mathbf{k},c,c',v}
  \bigl(X^{S';(\mathbf{Q}+\mathbf{q})}_{\mathbf{k}+\mathbf{q}c'v}\bigr)^*
  X^{S;(\mathbf{Q})}_{\mathbf{k}cv}\,
  \mathfrak{g}^{\lambda}_{c'c}(\mathbf{k},\mathbf{q}) \\
-\;&\sum_{\mathbf{k},c,v,v'}
  \bigl(X^{S';(\mathbf{Q}+\mathbf{q})}_{\mathbf{k}cv'}\bigr)^*
  X^{S;(\mathbf{Q})}_{\mathbf{k}cv}\,
  \mathfrak{g}^{\lambda}_{vv'}(\mathbf{k}-\mathbf{Q}-\mathbf{q},\mathbf{q}).
\end{aligned} \tag{2}\label{eq:excph-def}
$$

In Eq. $\eqref{eq:excph-def}$:

* $\mathscr{G}^{\lambda}_{S'S}(\mathbf{Q},\mathbf{q})$ is the coupling matrix element for scattering $|S, \mathbf{Q}\rangle \to |S', \mathbf{Q}+\mathbf{q}\rangle$ by absorbing phonon $(\mathbf{q}, \lambda)$.
* $X^{S;(\mathbf{Q})}_{\mathbf{k}cv}$ and $\bigl(X^{S';(\mathbf{Q}+\mathbf{q})}_{\cdots}\bigr)^*$ are the initial and (complex-conjugated) final BSE exciton eigenvectors from Eq. $\eqref{eq:bse-exciton}$.
* **First term (electron scattering):** $\mathfrak{g}^{\lambda}_{c'c}(\mathbf{k},\mathbf{q}) = \langle c', \mathbf{k}+\mathbf{q} \mid \partial_{\mathbf{q}\lambda} V_{\mathrm{scf}} \mid c, \mathbf{k} \rangle$ scatters the electron from $(c, \mathbf{k})$ to $(c', \mathbf{k}+\mathbf{q})$ while the hole $(v, \mathbf{k}-\mathbf{Q})$ stays fixed.
* **Second term (hole scattering):** $\mathfrak{g}^{\lambda}_{vv'}(\mathbf{k}-\mathbf{Q}-\mathbf{q},\mathbf{q})$ scatters a valence electron from $(v', \mathbf{k}-\mathbf{Q}-\mathbf{q})$ to $(v, \mathbf{k}-\mathbf{Q})$—equivalently scattering the hole from $v$ to $v'$—while the electron $(c, \mathbf{k})$ stays fixed.

!!! note "Momentum convention"
    Depending on the momentum-transfer convention, Eq. $\eqref{eq:excph-def}$ can look slightly different in the literature. Here we follow the forward convention for $\mathfrak{g}^{\lambda}(\mathbf{k}, \mathbf{q})$ together with Yambo's backward convention for exciton states, matching Eq. (D8) of Nalabothula *et al.*<sup><a href="#ref-14">14</a></sup>.

### Setting Up Monolayer $\text{WSe}_2$

Let's put Eq. $\eqref{eq:excph-def}$ into action on **monolayer $\text{WSe}_2$**. We will generate three ingredients—(1) the electronic `SAVE/` database and phonons, (2) the electron–phonon matrix elements, and (3) the finite-$\mathbf{Q}$ BSE excitons—and then combine them with `yambopy`.

Create a clean working directory containing the relativistic norm-conserving pseudopotentials (`Se_PBE_FR.SG15v1.2.UPF` and `W_PBE_nof_FR.SG15v1.2.UPF`, available in `tests/dft_qe/pseudos_dojo/`):

```text
wse2_excph/
├── Se_PBE_FR.SG15v1.2.UPF
├── W_PBE_nof_FR.SG15v1.2.UPF
├── scf/        # Step 1.1: scf.in (12x12x1 ground-state density)
├── nscf/       # Step 1.2: nscf.in (6x6x1) -> wse2.save/SAVE/
├── ph/         # Step 1.3: ph.in (6x6x1 DFPT) -> ph_save/
├── elph/       # Step 2: elph.in -> ndb.elph, ndb.Dmats
├── gw_bse/     # Step 3: bse.in (em1s + constant scissor, finite-Q BSE)
└── excph/      # Step 4-5: yambopy exciton-phonon maps & Huang-Rhys factors
```

!!! note "Tutorial parameters are intentionally underconverged"
    To finish quickly on a laptop or workstation, this tutorial uses a coarse $6\times6\times1$ $\mathbf{k}$/$\mathbf{q}$-grid, `nbnd = 60`, `BSSNEig = 100`, and fast static screening (`em1s`, `40` bands, `2 Ry`) with a rigid scissor shift instead of a full $G_0W_0$ calculation. Always converge the $\mathbf{k}$/$\mathbf{q}$-grid, `nbnd`, `BSEBands`, `BSSNEig`, and screening settings for production runs.

### 1. DFT, Yambo `SAVE` & DFPT

If you are already comfortable with these steps from [Getting Started: Electron–Phonon Coupling](electron_phonon.md), feel free to skim ahead to Step 2 or Step 3.

#### 1.1 SCF Calculation (`scf.in`)

Move into `scf/`, save `scf.in`, and run Quantum ESPRESSO to compute the ground-state charge density:

```fortran title="scf.in"
&control
  calculation = 'scf', prefix = 'wse2', verbosity = 'high',
  pseudo_dir = '../', outdir = '.', wf_collect = .true.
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

#### 1.2 NSCF Calculation (`nscf.in`) & Yambo `SAVE`

Next, move into `nscf/`, copy the converged SCF files (`wse2.save` and `wse2.xml`), save `nscf.in` (using a $6\times6\times1$ $\mathbf{k}$-grid and `60` bands for speed), run `pw.x`, and initialize Yambo's `SAVE/` directory:

```fortran title="nscf.in"
&control
  calculation = 'nscf', prefix = 'wse2', verbosity = 'high',
  pseudo_dir = '../', outdir = '.', wf_collect = .true.
/
&system
  ecutwfc = 120, celldm(1) = 1.0,
  noncolin = .true., lspinorb = .true.,
  ibrav = 0, nat = 3, ntyp = 2, assume_isolated = '2D',
  force_symmorphic = .true., nbnd = 60
/
&electrons
  conv_thr = 1e-12, diago_full_acc = .true.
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
  6 6 1 0 0 0
```

```bash
cd nscf
cp -r ../scf/wse2.save ../scf/wse2.xml .
mpirun -n 4 pw.x < nscf.in > nscf.out
cd wse2.save
p2y
yambo
cd ../..
```

Inspecting `r_setup` confirms `26` filled bands (`27–60` empty), `36` BZ $\mathbf{k}$-points reduced to `7` irreducible points, and a DFT band gap of `1.260700 eV` at $K$.

#### 1.3 DFPT Phonons (`ph.in`) & `lelphc -pp`

Move into `ph/`, copy the SCF output, run `ph.x` on a $6\times6\times1$ $\mathbf{q}$-grid matching the NSCF $\mathbf{k}$-grid, and consolidate the outputs into `ph_save/` with `lelphc -pp`:

```fortran title="ph.in"
phonons on a grid
&inputph
  nq1 = 6, nq2 = 6, nq3 = 1,
  fildyn = 'wse2.dyn', tr2_ph = 1e-17, prefix = 'wse2',
  trans = .true., electron_phonon = 'dvscf', fildvscf = 'dvscf',
  ldisp = .true., reduce_io = .true., recover = .true.
/
```

!!! tip "Only interested in $\Gamma$-point Huang–Rhys factors?"
    If you only want to run [Part 2](#part-2-gamma-point-coupling-exciton-huangrhys-factors), replace the $\mathbf{q}$-grid line in `ph.in` with the following to make this step much faster:
    ```fortran
      nq1 = 1, nq2 = 1, nq3 = 1,
    ```

```bash
cd ph
cp -r ../scf/wse2.save ../scf/wse2.xml .
mpirun -n 4 ph.x < ph.in > ph.out
lelphc -pp --code=qe -F ph.in
cd ..
```

### 2. Electron–Phonon Matrix Elements (`elph.in`)

With `SAVE/` and `ph_save/` ready, move into `elph/`, save `elph.in`, and run `lelphc` (see [ELPH Input Variables](../inputs_outputs/elph_inputs.md) for all options):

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

This writes `ndb.elph` and `ndb.Dmats` inside `elph/`.

### 3. Static Screening & Finite-$\mathbf{Q}$ BSE (`bse.in`)

Next, we compute the excitons with Yambo (if you are new to GW or BSE in Yambo, see the [Yambo GW & BSE tutorials](https://wiki.yambo-code.eu/wiki/index.php?title=Rome_2023#Tutorials)). To keep this tutorial fast, we skip a full $G_0W_0$ run and instead combine static RPA screening (`em1s`, `40` bands, `2 Ry`), optical dipoles, and the BSE with a **constant scissor shift**:

```text
% KfnQP_E
  2.66 | 1.0 | 1.0 |
%
```

On the coarse $6\times6\times1$ mesh with `2 Ry` screening, the binding energy is overestimated to $\sim 2.3\text{ eV}$; adding an extra $1.8\text{ eV}$ rigid shift on top of the physical $0.86\text{ eV}$ scissor ($2.66\text{ eV}$ total) places the bright $A_{1s}$ exciton at its physical energy ($1.67\text{ eV}$).

Notice that `BSEQptR` below computes excitons for all `7` irreducible $\mathbf{Q}$-points needed for full-BZ coupling maps (`ndb.BS_diago_Q1` through `ndb.BS_diago_Q7`):

```text
% BSEQptR
  1 | 7 |
%
```

!!! info "Why only the irreducible Brillouin zone (IBZ)?"
    Nowhere in this workflow do we disable crystal symmetries: DFT, DFPT phonons, and BSE are all computed strictly inside the IBZ, dramatically reducing computational cost. Combining **LetzElPhC** with `yambopy` keeps every step in the IBZ and rigorously unfolds all quantities to the full Brillouin zone using crystal symmetries and the electronic representation matrices $\mathcal{D}_{\mathbf{k}}(g)$ (computed consistently from `SAVE/`), following Nalabothula *et al.*<sup><a href="#ref-14">14</a></sup>. You only need BSE excitons at the `7` irreducible $\mathbf{Q}$-points (`1–7` on the $6\times6\times1$ grid), and `yambopy` reconstructs the full-BZ exciton wavefunctions internally.

If you only want the $\Gamma$-point Huang–Rhys factors in Part 2, change `BSEQptR` to:

```text
% BSEQptR
  1 | 1 |
%
```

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
  1 | 7 |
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

!!! warning "Writing exciton eigenvectors"
    `WRbsWF` is essential—without it, Yambo will not write the exciton eigenvectors (`ndb.BS_diago_Q*`) to disk inside `GW_BSE/`.

### 4. Computing Exciton–Phonon Matrix Elements with `yambopy`

Now move into `excph/` and save the script below as `calculate_excph.py` to compute $\mathscr{G}^{\lambda}_{S'S}(\mathbf{0}, \mathbf{q})$:

```python title="calculate_excph.py"
import numpy as np
from yambopy import (
    YamboLatticeDB,
    YamboExcitonDB,
    YamboWFDB,
    LetzElphElectronPhononDB,
)
from yambopy.exciton_phonon.excph_matrix_elements import exciton_phonon_matelem

# ============ USER INPUTS ============
savepath = "../nscf/wse2.save/SAVE"  # Yambo SAVE directory
bsepath  = "../gw_bse/GW_BSE"        # contains ndb.BS_diago_Q1..Q_N
ndb_elph = "../elph/ndb.elph"        # LetzElPhC database (any convention)
nexc     = 12                        # number of exciton states (increase for convergence)
# =====================================

# 1. Load lattice and automatically detect the BSE band window
lat = YamboLatticeDB.from_db_file(filename=f"{savepath}/ns.db1")
exc0 = YamboExcitonDB.from_db_file(
    lat, filename="ndb.BS_diago_Q1", folder=bsepath, Load_WF=True, neigs=1
)
bands_range = [int(np.min(exc0.unique_vbands)), int(np.max(exc0.unique_cbands)) + 1]

# 2. Load el-ph metadata and Bloch wavefunctions for those bands only
elph = LetzElphElectronPhononDB(ndb_elph, read_all=False)
wfcs = YamboWFDB(filename="ns.wf", save=savepath, latdb=lat, bands_range=bands_range)

# 3. Compute G[nq, nmodes, nexc_in, nexc_out] in Hartree (saves Dmats.npy & Ex-ph.npy)
exph = exciton_phonon_matelem(
    lat, elph, wfcs,
    Qrange=[0, 1],           # Q = Gamma (index 0 in full BZ)
    BSE_dir=bsepath,
    nexc_in=nexc,
    nexc_out=nexc,
    dmat_mode="save",        # switch to "load" on subsequent runs
    exph_file="Ex-ph.npy",
)
```

Here is what each user input controls:

* **`savepath`:** Path to the Yambo `SAVE/` directory from Step 1.2 (must match the one used for both Yambo BSE and `lelphc`).
* **`bsepath`:** Path to the folder containing `ndb.BS_diago_Q1` through `ndb.BS_diago_Q7` from Step 3.
* **`ndb_elph`:** Path to the `ndb.elph` database from Step 2.
* **`nexc`:** Number of exciton states to include for both initial ($S$) and final ($S'$) states (must be $\le$ `BSSNEig`; increase this when converging observables).

Run the script:

```bash
cd excph
python3 calculate_excph.py
```

!!! note "Output format & reusing `Dmats.npy`"
    `exciton_phonon_matelem` saves `Ex-ph.npy` with shape `[nq, nmodes, nexc_in, nexc_out]` in Hartree atomic units. On subsequent runs, set `dmat_mode="load"` to reuse `Dmats.npy` and save time.

### Plotting Gauge-Invariant Coupling Maps

Before computing any physical observable, it is good practice to visualize your matrix elements and verify that crystal symmetry is preserved. A clean way to do this is to plot a **gauge-invariant coupling norm** summed over degenerate exciton manifolds and phonon modes:

$$
F_{\mathcal{M}}(\mathbf{q}) = \sqrt{ \sum_{S \in \mathcal{M},\, S',\, \lambda} \bigl|\mathscr{G}^{\lambda}_{S'S}(\mathbf{0}, \mathbf{q})\bigr|^2 }, \tag{3}\label{eq:fm-norm}
$$

where $\mathcal{M}$ is a degenerate manifold of initial excitons at $\mathbf{Q} = \mathbf{0}$ (such as the doubly degenerate bright $A_{1s}$ doublet in monolayer $\text{WSe}_2$), $S'$ runs over the selected final exciton states at momentum $\mathbf{q}$, $\lambda$ runs over all phonon modes, and $\mathscr{G}^{\lambda}_{S'S}(\mathbf{0}, \mathbf{q})$ is given by Eq. $\eqref{eq:excph-def}$. Because degenerate states and modes are traced over completely, arbitrary basis rotations cancel out and the map must visibly respect the full point-group symmetry of the crystal.

Using `yambopy.plot.plotting` (following `yambopy/tutorial/exciton-phonon/analyse_excph.py`):

```python title="analyse_excph.py"
import numpy as np
import matplotlib.pyplot as plt
from yambopy import YamboLatticeDB
from yambopy.plot.plotting import shifted_grids_2D, BZ_hexagon
from yambopy.units import ha2ev, bohr2ang

# ============ USER INPUTS ============
save_db  = "../nscf/wse2.save/SAVE/ns.db1"
exph_npy = "Ex-ph.npy"                       # [nq, nmodes, nexc_in, nexc_out]
exc_in   = [2, 3]                            # degenerate bright A1s doublet (0-based)
exc_out  = [0, 1, 2, 3]                      # lowest 4 finite-q excitons
out_png  = "excph_map_2d.png"
# =====================================

ylat = YamboLatticeDB.from_db_file(filename=save_db)
indx2D = (ylat.car_kpoints[:, 2] == 0.0).nonzero()[0]

G_sq = np.abs(np.load(exph_npy)) ** 2
F_q = np.sqrt(G_sq[:, :, exc_in, :][:, :, :, exc_out].sum(axis=(1, 2, 3))) * ha2ev
F_q = F_q[indx2D]

fig, ax = plt.subplots(figsize=(4.4, 4.0))
ax.add_patch(BZ_hexagon(ylat.rlat, color="black"))
for q_s in shifted_grids_2D(ylat.car_kpoints[indx2D], ylat.rlat):
    sc = ax.scatter(q_s[:, 0], q_s[:, 1], c=F_q, marker="H", s=60, cmap="magma")
lim = 0.85 * np.linalg.norm(ylat.rlat[0])
ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal")
fig.colorbar(sc, ax=ax, label=r"$F_A(\mathbf{q})$ (eV)")
fig.tight_layout()
fig.savefig(out_png, dpi=200)
```

!!! note "Plotting helpers"
    `shifted_grids_2D` tiles the hexagonal BZ periodically, and `2 * np.pi / bohr2ang` converts `ylat.car_kpoints` (and `ylat.rlat`) if you prefer tick labels in $\text{\AA}^{-1}$.

Running `analyse_excph.py` on our $6\times6\times1$ monolayer $\text{WSe}_2$ `Ex-ph.npy` produces the map below. Even on this coarse grid, exact threefold/sixfold crystal symmetry is preserved across every star of the Brillouin zone (maximum spread $< 1.3 \times 10^{-4}\text{ eV}$ among symmetry-equivalent $\mathbf{q}$-points), with strong scattering toward $M$ ($0.172\text{ eV}$), an intermediate value at $\Gamma$ ($0.063\text{ eV}$), and a deep minimum at $K$ ($0.014\text{ eV}$):

<figure class="letz-figure letz-figure--transparent letz-figure--narrow letz-figure--centered">
  <img class="letz-img-light" src="../assets/figures/tutorials/wse2_excph_map_light.png" alt="6x6x1 exciton-phonon coupling map of monolayer WSe2">
  <img class="letz-img-dark" src="../assets/figures/tutorials/wse2_excph_map_dark.png" alt="6x6x1 exciton-phonon coupling map of monolayer WSe2">
  <figcaption>Real tutorial output (<code>6&times;6&times;1</code> grid, <code>yambopy</code>): gauge-invariant exciton–phonon coupling strength <em>F</em><sub><em>A</em></sub>(<strong>q</strong>) in monolayer WSe<sub>2</sub> from the degenerate bright <em>A</em><sub>1<em>s</em></sub> doublet (<em>S</em> = 3, 4) at <strong>Q</strong> = <strong>0</strong> to the lowest four finite-momentum exciton states (<em>S</em>′ = 1–4), summed over all phonon modes.</figcaption>
</figure>

Converging the exact same workflow on a dense $48\times48\times1$ grid yields the smooth reference map below<sup><a href="#ref-14">14</a></sup>, confirming the same symmetry pattern across the Brillouin zone:

<figure class="letz-figure letz-figure--transparent letz-figure--narrow letz-figure--centered">
  <img class="letz-img-light" src="../assets/figures/carousel/carousel_exph_light.png" alt="Gauge-invariant exciton-phonon coupling strength in monolayer WSe2">
  <img class="letz-img-dark" src="../assets/figures/carousel/carousel_exph_dark.png" alt="Gauge-invariant exciton-phonon coupling strength in monolayer WSe2">
  <figcaption>Converged reference result (<code>48&times;48&times;1</code> grid): gauge-invariant exciton–phonon coupling strength in monolayer WSe<sub>2</sub> from the degenerate bright <em>A</em><sub>1<em>s</em></sub> excitons (<em>S</em> = 3, 4) at <strong>Q</strong> = <strong>0</strong> to the 10 lowest finite-momentum exciton states (<em>S</em>′ = 1–10), summed over all phonon modes.</figcaption>
</figure>

---

## Part 2: $\Gamma$-Point Coupling & Exciton Huang–Rhys Factors

Now let's zoom in on $\mathbf{q} = \mathbf{0}$ and compute a concrete physical observable: how strongly a bright exciton couples to **$\Gamma$-point optical phonons**. This coupling governs the **Franck–Condon progression** of phonon sidebands, the polaronic self-energy shift, and the **Huang–Rhys factor**<sup><a href="#ref-1">1</a>,<a href="#ref-9">9</a></sup>.

For an exciton state $S$ (or a degenerate manifold $\mathcal{M}$ of dimension $d_{\mathcal{M}}$) coupling to an optical phonon mode $\lambda$ at $\mathbf{q} = \mathbf{0}$ with energy $\hbar\omega_{\mathbf{0}\lambda}$, the **mode-resolved exciton Huang–Rhys factor** is:

$$
S_{\mathcal{M}\lambda} = \frac{1}{d_{\mathcal{M}}} \sum_{n, n' \in \mathcal{M}} \frac{\bigl|\mathscr{G}^{\lambda}_{n'n}(\mathbf{0}, \mathbf{0})\bigr|^2}{(\hbar\omega_{\mathbf{0}\lambda})^2},
\qquad
S_{\mathcal{M}} = \sum_{\lambda > 3} S_{\mathcal{M}\lambda}, \tag{4}\label{eq:huang-rhys}
$$

where:

* $\mathcal{M}$ is a degenerate exciton manifold at $\Gamma$ ($\mathbf{Q} = \mathbf{0}$) with degeneracy $d_{\mathcal{M}}$ (for example, $d_{\mathcal{M}} = 2$ for the bright $A_{1s}$ doublet), and $n, n' \in \mathcal{M}$ run over the states within that manifold,
* $\mathscr{G}^{\lambda}_{n'n}(\mathbf{0}, \mathbf{0})$ is the $\Gamma$-point exciton–phonon coupling matrix element from Eq. $\eqref{eq:excph-def}$ for mode $\lambda$,
* $\hbar\omega_{\mathbf{0}\lambda}$ is the energy of phonon mode $\lambda$ at $\mathbf{q} = \mathbf{0}$ (in the same energy units as $\mathscr{G}^{\lambda}_{n'n}$, making $S_{\mathcal{M}\lambda}$ dimensionless),
* $S_{\mathcal{M}\lambda}$ is the mode-resolved Huang–Rhys factor and $S_{\mathcal{M}}$ is the total Huang–Rhys factor summed over all optical modes ($\lambda > 3$, skipping the three acoustic modes $\lambda = 1, 2, 3$ at $\Gamma$).

At $\mathbf{Q} = \mathbf{q} = \mathbf{0}$, you do **not** need `ndb.BS_diago_Q2..Q_N` or `Dmats.npy` at all. Calling `yambopy`'s `exciton_X_matelem` directly runs in a fraction of a second using only `ndb.BS_diago_Q1` and `ndb.elph`:

```python title="huang_rhys_gamma.py"
import numpy as np
from yambopy import YamboLatticeDB, YamboExcitonDB, LetzElphElectronPhononDB
from yambopy.bse.exciton_matrix_elements import exciton_X_matelem
from yambopy.units import ha2ev

# ============ USER INPUTS ============
save_dir  = "../nscf/wse2.save/SAVE"
bse_dir   = "../gw_bse/GW_BSE"
elph_file = "../elph/ndb.elph"
nexc      = 100

manifolds = [[0], [1], [2, 3], [4, 5]]  # 0-based exciton index groups (keep degenerate states together)
# =====================================

lat = YamboLatticeDB.from_db_file(filename=f"{save_dir}/ns.db1")
exc = YamboExcitonDB.from_db_file(
    lat, filename="ndb.BS_diago_Q1", folder=bse_dir, Load_WF=True, neigs=nexc
)

# Automatically read BSE band indices (0-based half-open slice)
bands_py = [int(np.min(exc.unique_vbands)), int(np.max(exc.unique_cbands)) + 1]

# Read Gamma-point (iq = 0) phonons and el-ph matrix elements via yambopy
elph = LetzElphElectronPhononDB(elph_file, read_all=False)
_, elph_q0 = elph.read_iq(0, bands_range=bands_py, convention="standard")
elph_q0 = elph_q0.transpose(1, 0, 2, 4, 3)  # (nmodes, nk, nspin, final, init) in Ry

Ak = exc.get_Akcv()
G_q0 = 0.5 * exciton_X_matelem(
    np.zeros(3), np.zeros(3), Ak, Ak, elph_q0, elph.kpoints,
    contribution="b", diagonal_only=False,
).transpose(0, 2, 1)  # (nmodes, nexc_in, nexc_out) in Ha

# Mode-resolved Huang-Rhys factors (skip acoustic modes 0, 1, 2 at Gamma)
w_eV = elph.ph_energies[0]
for idxs in manifolds:
    d = len(idxs)
    e_eV = exc.eigenvalues[idxs[0]].real
    G_sub = G_q0[3:, idxs, :][:, :, idxs] * ha2ev
    S_m = np.sum(np.abs(G_sub) ** 2, axis=(1, 2)) / (d * w_eV[3:] ** 2)
    print(f"\nStates {idxs} ({e_eV:.3f} eV)  |  Total S = {S_m.sum():.4f}")
    for m, val in enumerate(S_m, start=4):
        g_rms = np.sqrt(np.sum(np.abs(G_sub[m - 4]) ** 2) / d) * 1000.0
        print(f"  mode {m:2d} ({w_eV[m - 1] * 1000:5.2f} meV): |G|_rms = {g_rms:6.3f} meV, S_m = {val:.5f}")
```

### Real Result: Monolayer $\text{WSe}_2$ ($6\times6\times1$ Tutorial Grid)

Run `huang_rhys_gamma.py` inside `excph/`:

```bash
cd excph
python3 huang_rhys_gamma.py
```

You should see the following terminal output:

```text
States [0] (1.612 eV)  |  Total S = 1.4659
  mode  4 (20.72 meV): |G|_rms =  0.000 meV, S_m = 0.00000
  mode  5 (20.72 meV): |G|_rms =  0.000 meV, S_m = 0.00000
  mode  6 (29.45 meV): |G|_rms =  0.000 meV, S_m = 0.00000
  mode  7 (29.45 meV): |G|_rms =  0.000 meV, S_m = 0.00000
  mode  8 (29.81 meV): |G|_rms = 36.091 meV, S_m = 1.46588
  mode  9 (36.89 meV): |G|_rms =  0.000 meV, S_m = 0.00000

States [1] (1.620 eV)  |  Total S = 1.5708
  mode  4 (20.72 meV): |G|_rms =  0.000 meV, S_m = 0.00000
  mode  5 (20.72 meV): |G|_rms =  0.000 meV, S_m = 0.00000
  mode  6 (29.45 meV): |G|_rms =  0.000 meV, S_m = 0.00000
  mode  7 (29.45 meV): |G|_rms =  0.000 meV, S_m = 0.00000
  mode  8 (29.81 meV): |G|_rms = 37.361 meV, S_m = 1.57084
  mode  9 (36.89 meV): |G|_rms =  0.000 meV, S_m = 0.00000

States [2, 3] (1.674 eV)  |  Total S = 2.0213
  mode  4 (20.72 meV): |G|_rms =  0.000 meV, S_m = 0.00000
  mode  5 (20.72 meV): |G|_rms =  0.000 meV, S_m = 0.00000
  mode  6 (29.45 meV): |G|_rms =  0.013 meV, S_m = 0.00000
  mode  7 (29.45 meV): |G|_rms =  0.014 meV, S_m = 0.00000
  mode  8 (29.81 meV): |G|_rms = 42.380 meV, S_m = 2.02127
  mode  9 (36.89 meV): |G|_rms =  0.000 meV, S_m = 0.00000

States [4, 5] (2.099 eV)  |  Total S = 1.0780
  mode  4 (20.72 meV): |G|_rms =  0.000 meV, S_m = 0.00000
  mode  5 (20.72 meV): |G|_rms =  0.000 meV, S_m = 0.00000
  mode  6 (29.45 meV): |G|_rms =  0.052 meV, S_m = 0.00000
  mode  7 (29.45 meV): |G|_rms =  0.052 meV, S_m = 0.00000
  mode  8 (29.81 meV): |G|_rms = 30.950 meV, S_m = 1.07804
  mode  9 (36.89 meV): |G|_rms =  0.000 meV, S_m = 0.00000
```

Notice how clean the selection rules are: **only mode 8** ($29.81\text{ meV}$, $240.4\text{ cm}^{-1}$, the totally symmetric out-of-plane $A_1'$ breathing mode) couples strongly within every exciton manifold! Inside the bright $A_{1s}$ doublet (`States [2, 3]`), its coupling matrix is purely diagonal (`[[42.378, 0.001], [0.001, 42.382]] meV`), while every other $\Gamma$-point optical mode ($E''$, $E'$, $A_2''$) vanishes to numerical precision.

<figure class="letz-figure letz-figure--transparent letz-figure--centered">
  <img class="letz-img-light" src="../assets/figures/tutorials/wse2_huang_rhys_light.png" alt="Mode-resolved and total Huang-Rhys factors for monolayer WSe2 at Gamma">
  <img class="letz-img-dark" src="../assets/figures/tutorials/wse2_huang_rhys_dark.png" alt="Mode-resolved and total Huang-Rhys factors for monolayer WSe2 at Gamma">
  <figcaption>Mode-resolved (left) and total (right) exciton Huang–Rhys factors at &Gamma; for monolayer WSe<sub>2</sub> (<code>6&times;6&times;1</code> grid), computed with <code>yambopy</code> only. Only the out-of-plane <em>A</em><sub>1</sub>′ mode (240.4 cm<sup>&minus;1</sup>) couples diagonally within each exciton manifold.</figcaption>
</figure>

!!! warning "Convergence note on $6\times6\times1$ Huang–Rhys factors"
    On a coarse $6\times6\times1$ grid with static `2 Ry` screening, the $A_{1s}$ exciton is artificially compressed in real space, which strongly **overestimates** the diagonal coupling $|\mathscr{G}^{A_1'}|$ and therefore the Huang–Rhys factor $S_{\mathcal{M}}$. Use this tutorial run to verify symmetry selection rules and workflow correctness; for quantitative Huang–Rhys factors and polaronic shifts, converge the $\mathbf{k}$-grid so the exciton Bohr radius is well sampled.

---

## References

1. <a id="ref-1"></a>[H.-Y. Chen, D. Sangalli, and M. Bernardi, *Phys. Rev. Lett.* **125**, 107401 (2020)](https://doi.org/10.1103/PhysRevLett.125.107401)
2. <a id="ref-2"></a>[H.-Y. Chen, D. Sangalli, and M. Bernardi, *Phys. Rev. Res.* **4**, 043203 (2022)](https://doi.org/10.1103/PhysRevResearch.4.043203)
3. <a id="ref-3"></a>[Y.-h. Chan, J. B. Haber, M. H. Naik, J. B. Neaton, D. Y. Qiu, F. H. da Jornada, and S. G. Louie, *Nano Lett.* **23**, 3971–3977 (2023)](https://doi.org/10.1021/acs.nanolett.3c00732)
4. <a id="ref-4"></a>[E. Cannuccia, B. Monserrat, and C. Attaccalite, *Phys. Rev. B* **99**, 081109(R) (2019)](https://doi.org/10.1103/PhysRevB.99.081109)
5. <a id="ref-5"></a>[F. Paleari, H. P. C. Miranda, A. Molina-Sánchez, and L. Wirtz, *Phys. Rev. Lett.* **122**, 187401 (2019)](https://doi.org/10.1103/PhysRevLett.122.187401)
6. <a id="ref-6"></a>[M. Zanfrognini *et al.*, *Phys. Rev. Lett.* **131**, 206902 (2023)](https://doi.org/10.1103/PhysRevLett.131.206902)
7. <a id="ref-7"></a>[Z. Dai, C. Lian, J. Lafuente-Bartolome, and F. Giustino, *Phys. Rev. Lett.* **132**, 036902 (2024)](https://doi.org/10.1103/PhysRevLett.132.036902)
8. <a id="ref-8"></a>[Y. Bai, Y. Wang, and S. Meng, *Phys. Rev. Lett.* **133**, 046903 (2024)](https://doi.org/10.1103/PhysRevLett.133.046903)
9. <a id="ref-9"></a>[K. Huang and A. Rhys, *Proc. R. Soc. A* **204**, 406–423 (1950)](https://doi.org/10.1098/rspa.1950.0184)
10. <a id="ref-10"></a>[S. Reichardt and L. Wirtz, *Sci. Adv.* **6**, eabb5915 (2020)](https://doi.org/10.1126/sciadv.abb5915)
11. <a id="ref-11"></a>[M. Nalabothula, L. Wirtz, and S. Reichardt, *Nano Lett.* **25**, 6160–6167 (2025)](https://doi.org/10.1021/acs.nanolett.5c00355)
12. <a id="ref-12"></a>[W. Hanke and L. J. Sham, *Phys. Rev. B* **21**, 4656–4673 (1980)](https://doi.org/10.1103/PhysRevB.21.4656)
13. <a id="ref-13"></a>[G. Antonius and S. G. Louie, *Phys. Rev. B* **105**, 085111 (2022)](https://doi.org/10.1103/PhysRevB.105.085111)
14. <a id="ref-14"></a>[M. Nalabothula, D. Sangalli, F. Paleari, S. Reichardt, and L. Wirtz, *Phys. Rev. B* **113**, 205130 (2026)](https://doi.org/10.1103/7h2w-ys9h)