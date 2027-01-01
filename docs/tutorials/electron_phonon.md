# Getting Started: Electron–Phonon Coupling

Welcome to your first **LetzElPhC** tutorial! In this walkthrough, you will compute electron–phonon coupling matrix elements in bulk silicon using the bundled example in `examples/qe/silicon/`. Along the way, you will also learn how to use Fourier interpolation to reach dense phonon grids without the high cost of fine-grid DFPT.

!!! abstract "What you will learn"
    * How to prepare electronic wavefunctions (Quantum ESPRESSO + Yambo) and phonon data (DFPT) for LetzElPhC.
    * How to consolidate raw `ph.x` outputs using preprocessor mode (`lelphc -pp`).
    * How to compute electron–phonon matrix elements (`ndb.elph`) and symmetry matrices (`ndb.Dmats`).
    * How to interpolate phonon quantities onto a finer $\mathbf{q}$-grid (`lelphc -i`) and convert results to Yambo format.

### How LetzElPhC Works

**LetzElPhC** (executed via `lelphc`) bridges **Quantum ESPRESSO** and **Yambo**: it reads phonon perturbations from Quantum ESPRESSO DFPT outputs and electronic wavefunctions from Yambo's `SAVE` database. It operates in three main modes:

1. **Preprocessor mode (`-pp`):** Consolidates raw `ph.x` outputs into a clean, portable `ph_save/` directory.
2. **Electron–phonon mode (default):** Evaluates the electron–phonon matrix elements $\mathfrak{g}_{nm}^{\nu}(\mathbf{k}, \mathbf{q})$ (`ndb.elph`) and electronic symmetry representation matrices $\mathcal{D}_{\mathbf{k}}(g)$ (`ndb.Dmats`).
3. **Fourier interpolation mode (`-i` or `--interpolate`):** Interpolates dynamical matrices and perturbed potentials $\partial_{\mathbf{q}\nu} V_{\mathrm{scf}}(\mathbf{r})$ from a coarse DFPT grid onto a dense fine grid or custom $\mathbf{q}$-path.

We will walk through each of these modes step by step. First, let's check the prerequisites and directory layout.

---

## Prerequisites

* **Quantum ESPRESSO** (`pw.x`, `ph.x`) with norm-conserving pseudopotentials
* **Yambo** (`p2y`, `yambo`, v5.2 or later)
* **LetzElPhC** (`lelphc`): see [Installation](../install_usage/install.md)

### Example Directory Layout (`examples/qe/silicon/`)

```text
examples/qe/silicon/
├── Si.upf          # Pseudopotential
├── run.sh          # Runs SCF, DFPT, NSCF, p2y/yambo, lelphc -pp, and lelphc
├── scf/            # Step 1.1: scf.in
├── nscf/           # Step 1.2: nscf.in -> si.save/SAVE/
├── ph/             # Step 1.3 & Step 2: ph.in -> ph_save/
└── elph/           # Step 3 & Step 4: elph.in, interpolate.in -> ndb.elph, ndb.Dmats
```

!!! tip "Automated run"
    You can run the entire direct (non-interpolated) workflow automatically with `./run.sh`, or follow each step manually below to understand how every piece fits together.

---

## 1. DFT & DFPT (Quantum ESPRESSO)

To compute electron–phonon coupling, we first need three foundational ingredients: the ground-state charge density (SCF), the electronic wavefunctions on a uniform grid (NSCF + Yambo `SAVE`), and the phonon perturbations (DFPT).

* Already have a Yambo `SAVE` database? Skip ahead to [Section 1.3 (DFPT Calculation)](#13-dfpt-calculation-phonons).
* Already have both `SAVE` and phonon outputs? Jump straight to [Section 2 (Preprocessing)](#2-preprocessing-lelphc-pp).

### 1.1 SCF Calculation

Start by running a self-consistent field (SCF) calculation with `pw.x` to obtain the converged ground-state charge density.

```fortran title="scf.in"
&CONTROL
  prefix      = 'si'
  pseudo_dir  = '../'
  calculation = 'scf'
  outdir      = '.'
  verbosity   = 'high'
/
&SYSTEM
  ibrav       = 0
  nat         = 2
  ntyp        = 1
  ecutwfc     = 40.0
  celldm(1)   = 10.3346008116
  occupations = 'fixed'
/
&ELECTRONS
  conv_thr = 1.0d-12
/
ATOMIC_SPECIES
  Si  28.085  Si.upf
CELL_PARAMETERS (alat)
  -0.5  0.0  0.5
   0.0  0.5  0.5
  -0.5  0.5  0.0
ATOMIC_POSITIONS (crystal)
  Si   0.00   0.00   0.00
  Si  -0.25  -0.25  -0.25
K_POINTS automatic
  4  4  4  0  0  0
```

Move into the `scf` directory and run `pw.x`:

```bash
cd scf
pw.x < scf.in > scf.out
cd ..
```

### 1.2 NSCF Calculation & Yambo `SAVE`

Next, compute the electronic wavefunctions on a uniform, **unshifted** $\mathbf{k}$-grid using a non-self-consistent field (NSCF) calculation.

```fortran title="nscf.in"
&CONTROL
  prefix      = 'si'
  pseudo_dir  = '..'
  calculation = 'nscf'
  outdir      = '.'
  verbosity   = 'high'
/
&SYSTEM
  ibrav            = 0
  nat              = 2
  ntyp             = 1
  ecutwfc          = 40.0
  celldm(1)        = 10.3346008116
  occupations      = 'fixed'
  nbnd             = 10
  force_symmorphic = .true.   ! Crucial for Yambo compatibility
/
&ELECTRONS
  conv_thr = 1.0d-12
/
ATOMIC_SPECIES
  Si  28.085  Si.upf
CELL_PARAMETERS (alat)
  -0.5  0.0  0.5
   0.0  0.5  0.5
  -0.5  0.5  0.0
ATOMIC_POSITIONS (crystal)
  Si   0.00   0.00   0.00
  Si  -0.25  -0.25  -0.25
K_POINTS automatic
  4  4  4  0  0  0
```

!!! warning "Shifted grids & Yambo compatibility"
    Always use **unshifted** $\mathbf{k}$-grids (`0 0 0`) and set `force_symmorphic = .true.` in `&SYSTEM` when interfacing with Yambo.

Copy the converged SCF files into `nscf/` and run `pw.x`:

```bash
cd nscf
cp -r ../scf/si.* .
pw.x < nscf.in > nscf.out
```

Now convert the Quantum ESPRESSO wavefunctions into Yambo's `SAVE` database. This database can be used both for subsequent Yambo calculations and directly by LetzElPhC:

```bash
cd si.save
p2y
yambo
cd ../..
```

### 1.3 DFPT Calculation (Phonons)

Next, run `ph.x` to compute the dynamical matrices and perturbed Kohn–Sham potentials ($\partial_{\mathbf{q}\nu} V_{\mathrm{scf}}$) on a uniform $\Gamma$-centered $\mathbf{q}$-grid.

```fortran title="ph.in"
phonons on a grid
&inputph
  nq1       = 2, nq2 = 2, nq3 = 2,
  fildyn    = 'si.dyn',
  tr2_ph    = 1e-12,
  prefix    = 'si',
  trans     = .true.,
  fildvscf  = 'dvscf',   ! Essential: saves potential variations
  ldisp     = .true.,
  reduce_io = .true.
/
```

!!! warning "Required DFPT settings & commensurate grids"
    * Always set `fildvscf = 'dvscf'` so Quantum ESPRESSO saves the Hartree and exchange-correlation potential variations needed by LetzElPhC.
    * The phonon $\mathbf{q}$-grid must be **commensurate** with the NSCF $\mathbf{k}$-grid (here $2\times2\times2$ with $4\times4\times4$). If you use Fourier interpolation, the **interpolated fine** $\mathbf{q}$-grid must be commensurate with the NSCF $\mathbf{k}$-grid.

!!! info "Using interpolation for fine $\mathbf{q}$-grids"
    Running DFPT directly on a dense $\mathbf{q}$-grid is often prohibitively expensive. In practice, you can run `ph.x` on a coarse grid and interpolate onto a fine grid. In that case, **the coarse $\mathbf{q}$-grid does not need to be commensurate with the NSCF $\mathbf{k}$-grid**—only the final interpolated $\mathbf{q}$-grid does. See [Section 4: Fourier Interpolation](#4-fourier-interpolation-lelphc-i) for details.

Copy the SCF output into `ph/` and run `ph.x`:

```bash
cd ph
cp -r ../scf/si.* .
ph.x < ph.in > ph.out
cd ..
```

!!! note "Parallelization in `ph.x`"
    You can run `ph.x` with any parallelization supported by Quantum ESPRESSO (such as pools `-nk` or image parallelization `-ni`). `lelphc -pp` handles those outputs directly.

---

## 2. Preprocessing (`lelphc -pp`)

Before computing the matrix elements, we need to gather all the raw `ph.x` files into a single, standardized directory (`ph_save/`). Move into `ph/` and run the preprocessor:

```bash
cd ph
lelphc -pp --code=qe -F ph.in
cd ..
```

By default, the consolidated directory is named `ph_save`. If you prefer a custom name, set the `ELPH_PH_SAVE_DIR` environment variable beforehand (e.g., `export ELPH_PH_SAVE_DIR=my_ph_save`).

!!! tip "Manual parallel `ph.x` calculations"
    Quantum ESPRESSO's built-in image parallelization (`ph.x -ni`) is supported out of the box by `lelphc -pp`. If you instead ran separate `ph.x` jobs manually—with **each irreducible $\mathbf{q}$-point in its own numbered folder** (e.g., `q1/`, `q2/`, ...)—collect them into one directory using [`tests/scripts/ph_collect.sh`](https://github.com/yambo-code/LetzElPhC/blob/main/tests/scripts/ph_collect.sh) before running `lelphc -pp`:
    ```bash
    sh ph_collect.sh <folder_prefix>   # e.g., q for folders q1/, q2/, ...
    ```

---

## 3. Electron–Phonon Calculation (`lelphc`)

With both `SAVE/` and `ph_save/` ready, we can evaluate the electron–phonon matrix elements:

$$
\mathfrak{g}_{nm}^{\nu}(\mathbf{k}, \mathbf{q})
= \langle n, \mathbf{k}+\mathbf{q} \mid \partial_{\mathbf{q}\nu} V_{\mathrm{scf}} \mid m, \mathbf{k} \rangle, \tag{1}\label{eq:elph-mat}
$$

where:

* $\mathbf{k}$ is the crystal momentum of the initial electronic state and $\mathbf{q}$ is the phonon wavevector,
* $|m, \mathbf{k}\rangle$ is the initial Kohn–Sham Bloch state (band $m$, wavevector $\mathbf{k}$) and $\langle n, \mathbf{k}+\mathbf{q}|$ is the final Kohn–Sham Bloch state (band $n$, wavevector $\mathbf{k}+\mathbf{q}$),
* $\nu$ labels the phonon mode (branch),
* $\partial_{\mathbf{q}\nu} V_{\mathrm{scf}}$ is the first-order variation of the self-consistent Kohn–Sham potential (plus the non-local pseudopotential variation for `dfpt` and `bare` kernels) induced by the atomic displacement pattern of phonon $(\mathbf{q}, \nu)$.

Note that LetzElPhC writes Eq. $\eqref{eq:elph-mat}$ in **unnormalized** form (without the $\frac{1}{\sqrt{2\omega_{\mathbf{q}\nu}}}$ factor; see [ELPH Output File Formats](../inputs_outputs/output_elph.md) for units and the `yambo` backward convention).

Move into the `elph` directory and create `elph.in`:

```ini title="elph.in"
nkpool      = 1
nqpool      = 1
start_bnd   = 2
end_bnd     = 6
save_dir    = ../nscf/si.save/SAVE
ph_save_dir = ../ph/ph_save          # or ../ph/ph_save_interpolation
kernel      = dfpt
convention  = standard
```

!!! note "Input syntax"
    All input variable names are **case-sensitive**, and comments begin with `#` or `;`.

### Key Input Variables

For the complete list of options, see [ELPH Input Variables](../inputs_outputs/elph_inputs.md). Here is what each variable above controls:

* **`start_bnd`, `end_bnd`:** The 1-based, inclusive range of electronic bands for which matrix elements are computed. Both the initial state $|m\rangle$ and the final state $|n\rangle$ run over this range (here bands `2` through `6`, which must lie within the `nbnd` computed in your NSCF run).
* **`save_dir`:** Path to the Yambo `SAVE` directory created in Step 1.2, providing the Kohn–Sham wavefunctions and electronic symmetries.
* **`ph_save_dir`:** Path to the phonon data directory. Use `../ph/ph_save` (from Step 2) for a direct DFPT run, or `../ph/ph_save_interpolation` after running Fourier interpolation in Step 4.
* **`kernel`:** Selects which parts of the perturbed potential are included. Use `dfpt` (default) for full DFPT screening (Hartree, exchange-correlation, and local + non-local pseudopotential terms); the remaining options (`dfpt_local`, `bare`, `bare_local`) are mainly for diagnostics.
* **`convention`:** Sets the momentum-transfer convention for indexing `elph_mat`. Keep `standard` to store Eq. $\eqref{eq:elph-mat}$ ($\langle n, \mathbf{k}+\mathbf{q} \mid \partial_{\mathbf{q}\nu} V_{\mathrm{scf}} \mid m, \mathbf{k} \rangle$). Choose `yambo` to store $\langle n, \mathbf{k} \mid \partial_{\mathbf{q}\nu} V_{\mathrm{scf}} \mid m, \mathbf{k}-\mathbf{q} \rangle$, which is required if you plan to convert `ndb.elph` into Yambo format in Step 5.
* **`nkpool`, `nqpool`:** Number of MPI pools used to distribute $\mathbf{k}$-points and irreducible $\mathbf{q}$-points across CPUs. Leave both at `1` for small tests; for larger runs, see [Parallelization](#parallelization) below.

### Parallelization

LetzElPhC distributes MPI processes hierarchically across **q-pools**, **k-pools**, and **plane-wave** groups (with optional OpenMP threading within each rank), and writes outputs using parallel NetCDF-4/HDF5 I/O.

!!! danger "MPI divisibility requirement"
    In `elph` mode, the total number of MPI ranks **must** be divisible by `nkpool * nqpool`.

For example, when running on **12 CPUs** with `nkpool = 3` and `nqpool = 2`:

1. **Level 1 (q-pools):** The 12 CPUs are split into `nqpool = 2` groups ($12 / 2 = 6$ CPUs per q-pool), each handling a subset of $\mathbf{q}$-points.
2. **Level 2 (k-pools):** Each q-pool is split into `nkpool = 3` sub-groups ($6 / 3 = 2$ CPUs per k-pool), each handling a subset of $\mathbf{k}$-points.
3. **Level 3 (Plane Waves):** The 2 CPUs within each k-pool distribute the plane-wave components.

```mermaid
graph TD
    Total["Total CPUs: 12"] --> QPool1["Q-Pool 1<br>(CPUs 1-6)<br>Subset of q-points"]
    Total --> QPool2["Q-Pool 2<br>(CPUs 7-12)<br>Subset of q-points"]

    QPool1 --> KPool1_1["K-Pool 1<br>(CPUs 1-2)"]
    QPool1 --> KPool1_2["K-Pool 2<br>(CPUs 3-4)"]
    QPool1 --> KPool1_3["K-Pool 3<br>(CPUs 5-6)"]

    QPool2 --> KPool2_1["K-Pool 1<br>(CPUs 7-8)"]
    QPool2 --> KPool2_2["K-Pool 2<br>(CPUs 9-10)"]
    QPool2 --> KPool2_3["K-Pool 3<br>(CPUs 11-12)"]

    KPool1_1 --> PW1["Plane Wave Dist."]
    KPool1_2 --> PW2["Plane Wave Dist."]
    KPool1_3 --> PW3["Plane Wave Dist."]
    KPool2_1 --> PW4["Plane Wave Dist."]
    KPool2_2 --> PW5["Plane Wave Dist."]
    KPool2_3 --> PW6["Plane Wave Dist."]
```

### Run & Outputs

Run `lelphc` from inside `elph/`:

```bash
cd elph
export OMP_NUM_THREADS=1
mpirun -n 4 lelphc -F elph.in
```

When the calculation finishes, you will find two NetCDF-4 files in the working directory (see [ELPH Output Format](../inputs_outputs/output_elph.md) for the exact schema):

* **`ndb.elph`:** Unnormalized electron–phonon matrix elements (Eq. $\eqref{eq:elph-mat}$), phonon frequencies, polarization vectors, symmetries, and response tensors.
* **`ndb.Dmats`:** Electronic symmetry representation matrices $\mathcal{D}_{\mathbf{k}}(g)$ for every phonon space-group operation $g = \{R \mid \boldsymbol{\tau}\}$:

$$
\mathcal{D}_{\mathbf{k},m'm}(g)
= \sum_{\sigma,\sigma'} \int d^3\mathbf{r}\,
  \left(\phi^*_{R\mathbf{k},m'}\right)_{\sigma'}(\mathbf{r})\,
  S_{\sigma'\sigma}(R)\,
  \left(\phi_{\mathbf{k},m}\right)_{\sigma}\!\left(R^{-1}(\mathbf{r}-\boldsymbol{\tau})\right), \tag{2}\label{eq:dmat-bloch}
$$

where:

* $\mathcal{D}_{\mathbf{k},m'm}(g)$ maps electronic band $m$ at crystal momentum $\mathbf{k}$ into band $m'$ at the rotated momentum $R\mathbf{k}$,
* $\phi_{\mathbf{k},m}(\mathbf{r})$ and $\phi_{R\mathbf{k},m'}(\mathbf{r})$ are the Kohn–Sham Bloch wavefunctions read from Yambo's `SAVE/` database (two-component spinors with spin indices $\sigma, \sigma' \in \{\uparrow, \downarrow\}$ in spin–orbit-coupled calculations),
* $S_{\sigma'\sigma}(R)$ is the $\mathrm{SU}(2)$ spin-rotation matrix associated with the Cartesian rotation $R$ (reducing to $\delta_{\sigma'\sigma}$ in spinless calculations),
* $R^{-1}(\mathbf{r}-\boldsymbol{\tau})$ is the inverse spatial action of $g = \{R \mid \boldsymbol{\tau}\}$ on the position vector $\mathbf{r}$.

Because `ndb.Dmats` is computed directly from the same `SAVE/` wavefunctions, it guarantees exact Bloch-phase consistency when unfolding electron–phonon matrix elements and Yambo quantities (such as BSE excitons) from the irreducible Brillouin zone to the full Brillouin zone.

---

## 4. Fourier Interpolation (`lelphc -i`)

In the silicon example above, running DFPT directly on a $2\times2\times2$ grid was cheap and already commensurate with our $4\times4\times4$ NSCF $\mathbf{k}$-grid. For production runs on dense grids, however, direct DFPT is far too expensive.

Instead, you can run `ph.x` on a coarse $\mathbf{q}$-grid, run `lelphc -pp`, and use `lelphc -i` to Fourier-interpolate both the dynamical matrices and $\partial_{\mathbf{q}\nu} V_{\mathrm{scf}}(\mathbf{r})$ onto a dense fine grid `(nq1, nq2, nq3)` (or a custom path via `qlist_file`). This produces a drop-in `ph_save_interpolation/` directory ready for Step 3.

Let's try this on silicon by interpolating from $2\times2\times2$ onto $4\times4\times4$. Inside `elph/`, create `interpolate.in`:

```ini title="interpolate.in"
ph_save_dir               = ../ph/ph_save
ph_save_interpolation_dir = ../ph/ph_save_interpolation
interpolate_dvscf         = true
nosym                     = false
asr                       = "all_huang"
zasr                      = "crystal"
loto                      = false
loto_dir                  = 0.1 0.1 0
nq1                       = 4
nq2                       = 4
nq3                       = 4
write_dVbare              = false
eta_induced               = 1.0
eta_ph                    = 1.0
# qlist_file              = "qpts.txt"
```

!!! note "Input syntax & parallelization"
    All input variable names are case-sensitive, and comments start with `#` or `;`. Interpolation uses plane-wave MPI parallelization only (`nkpool` and `nqpool` are not valid keys in `interpolate.in`).

### Key Input Variables

For the full reference, see [Interpolation Input Variables](../inputs_outputs/interpolation_inputs.md):

* **`ph_save_dir`:** Path to the coarse-grid phonon data from `lelphc -pp`.
* **`ph_save_interpolation_dir`:** Output directory for the fine $\mathbf{q}$-grid phonons (containing the interpolated `dyn*`, `dvscf*`, `patterns.*.xml`, and copied metadata). Pass this path as `ph_save_dir` in `elph.in`.
* **`interpolate_dvscf`:** Set `true` to interpolate $\partial_{\mathbf{q}\nu} V_{\mathrm{scf}}(\mathbf{r})$ alongside the dynamical matrices. Set `false` if you only need phonon dispersions or dynamical matrices (much faster and avoids writing large `dvscf*` files).
* **`nosym`:** When `false` (default), crystal symmetries reduce the fine $\mathbf{q}$-grid to its irreducible wedge, saving time and disk space. Set `true` only if you need files for every point in the full Brillouin zone.
* **`asr` / `zasr`:** Acoustic sum rules for interatomic force constants (`asr`) and Born effective charges (`zasr`). `"all_huang"` enforces translational, rotational, and Huang equilibrium-stress invariances (strongly recommended, especially for 2D materials); `"crystal"` enforces charge neutrality via orthogonal projection.
* **`loto`, `loto_dir`:** Controls non-analytic LO–TO splitting right at $\Gamma$ along the Cartesian direction `loto_dir`. Disabling `loto` does **not** turn off long-range dipole or quadrupole interpolation away from $\Gamma$; it only disables the shift at $\Gamma$ itself. (Ignored when `qlist_file` is set.)
* **`nq1`, `nq2`, `nq3`:** Dimensions of the target uniform fine $\mathbf{q}$-grid (here $4\times4\times4$, matching our NSCF $\mathbf{k}$-grid).
* **`write_dVbare`:** When `true`, also writes the periodic local bare potential change to `ndb.dVbare` (typically left `false`; enabling `write_dVbare` while `interpolate_dvscf` is `false` skips writing `dyn*` files).
* **`eta_induced`, `eta_ph`:** Ewald range-separation parameters splitting the long-range and short-range parts of the induced potential (`eta_induced`) and dynamical matrix (`eta_ph`). The default `1.0` works well in most cases.
* **`qlist_file`:** Optional path to a text file listing custom $\mathbf{q}$-points (in crystal coordinates) instead of a uniform grid—handy for plotting along high-symmetry paths.

Run the interpolation (`--interpolate` is equivalent to `-i`):

```bash
cd elph
mpirun -n 4 lelphc -i --code=qe -F interpolate.in
cd ..
```

Once finished, simply re-run Step 3 with `ph_save_dir = ../ph/ph_save_interpolation` in `elph.in` (making sure your NSCF $\mathbf{k}$-grid is commensurate with the fine $\mathbf{q}$-grid). For all options and output files, see [Interpolation Input Variables](../inputs_outputs/interpolation_inputs.md) and [Interpolation Output Format](../inputs_outputs/output_interpolation.md).

### Optional: Dynamical Quadrupoles (`quadrupole.fmt`)

In semiconductors, long-range electrostatic fields arise from both Born effective charges and dynamical quadrupoles. LetzElPhC automatically reads the Born effective charges and dielectric tensor from Quantum ESPRESSO's `tensors.xml` file and handles the dipole long-range/short-range separation for you.

For even higher accuracy—especially for electron–phonon coupling—you should also include **dynamical quadrupoles**. Generate `quadrupole.fmt` from a small set of linear-response calculations near $\mathbf{q} \to \mathbf{0}$ (see the [Dynamical Quadrupoles](quadrupoles.md) tutorial) and place it inside your coarse-grid `ph_save/` directory; LetzElPhC will detect and apply it automatically.

---

## 5. Converting `ndb.elph` to Yambo Format with [yambopy](https://github.com/yambo-code/yambopy)

If you want to use the electron–phonon matrix elements directly inside Yambo, you can convert `ndb.elph` into Yambo-compatible databases inside `SAVE/` using `yambopy`:

!!! warning "Required convention"
    Make sure you set `convention = yambo` in `elph.in` when generating `ndb.elph` for conversion to Yambo format.

```python
from yambopy import LetzElphElectronPhononDB
from yambopy.letzelphc_interface.lelph2y import ConvertElectronPhononDB

print(":: Load el-ph database ::")
lelph_obj = LetzElphElectronPhononDB('ndb.elph', div_by_energies=False)

print(":: Convert el-ph data to yambo format ::")
l2y = ConvertElectronPhononDB(lelph_obj, 'lelphc', 'SAVE', 'SAVE')
```