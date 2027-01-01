# Extracting Dynamical Quadrupoles for Electron–Phonon Interpolation

When interpolating dynamical matrices and perturbed potentials in **LetzElPhC**, Born effective charges ($Z^*$) capture the leading long-range dipole interaction, and standard `ph.x` calculations already save them in `tensors.xml`. However, in polar, piezoelectric, and 2D materials<sup><a href="#ref-1">1</a>,<a href="#ref-2">2</a></sup>—and even in non-polar diamond-structure semiconductors like bulk silicon—the next term in the multipole expansion (the **dynamical quadrupole tensor**) governs the long-wavelength behavior of $\partial_{\mathbf{q}\nu} V_{\mathrm{scf}}$.

In this tutorial, you will generate `quadrupole.fmt` using **Quantum ESPRESSO ($\ge 7.5$)** and the [`multipole.py`](https://gitlab.com/QEF/q-e/-/blob/develop/test-suite/ph_multipole/multipole.py) script<sup><a href="#ref-3">3</a>,<a href="#ref-4">4</a></sup>, ready to drop into `ph_save/` before running [Fourier interpolation](electron_phonon.md#4-fourier-interpolation-lelphc-i).

!!! abstract "What you will learn"
    * When dynamical quadrupoles are required (and when they vanish by symmetry).
    * How to generate a small cloud of $\mathbf{q}$-points near $\Gamma$ using `multipole.py`.
    * How to run lightweight `ph.x` multipole perturbations and fit the quadrupole tensor.
    * How to verify the fit quality before copying `quadrupole.fmt` into `ph_save/`.

!!! note "When are quadrupoles zero by symmetry?"
    If **every** atom sits on a site with inversion symmetry (for example, rock-salt **AgBr** in $Fm\bar{3}m$), the rank-3 quadrupole tensor vanishes identically ($Q_{\kappa\alpha\beta\gamma} = 0$). Only Born effective charges and $\boldsymbol{\epsilon}^\infty$ in `tensors.xml` contribute to the long-range part, though you can still run `multipole.py` to confirm zero free components.

---

## Prerequisites

Prepare a clean working directory containing:

* **Quantum ESPRESSO $\ge 7.5$** (with `lmultipole` support).
* Python packages: `numpy`, `scipy`, `spglib` (and `ase<=3.22.1` **only** if your `scf.in` uses `ibrav != 0`).
* A converged SCF calculation with its `.save` folder and its input file named **`scf.in`** inside the working directory.
* [`multipole.py`](https://gitlab.com/QEF/q-e/-/raw/develop/test-suite/ph_multipole/multipole.py) downloaded into the working directory (or a scripts folder).

!!! warning "Parser quirks in upstream `multipole.py`"
    When **ASE is not installed**, `multipole.py`'s built-in `scf.in` reader has strict formatting rules:

    * Only `ibrav` set to `0` is supported (and `--alat` is ignored; `alat` is taken from `scf.in`):

        ```fortran
        ibrav = 0
        ```

    * Put **spaces around `=`**:

        ```fortran
        celldm(1) = 10.26   ! good
        celldm(1)=10.26     ! fails in built-in reader
        ```
    * Use **lowercase** units (`bohr` or `angstrom`) on `CELL_PARAMETERS` and `ATOMIC_POSITIONS`, and place `CELL_PARAMETERS` **before** `ATOMIC_POSITIONS`.
    * When `ASE` *is* installed, always pass `--alat <val>B` (Bohr) or `--alat <val>A` (Ångström) so $\mathbf{q}$-point units match `scf.in`.

!!! tip "Cost savings"
    Spin–orbit coupling can usually be disabled when extracting quadrupoles, and each `ph.in.XX` run below computes only a single scalar perturbation—far cheaper than a full $3N_{\mathrm{atom}}$ phonon calculation.

---

## 1. Prepare the `ph.in` Template

In the same directory as `scf.in` and your `.save` folder, save the template below as `ph.in`. Leave `{}` verbatim—`multipole.py` automatically replaces it with zero-padded indices (`01`, `02`, ...) when generating each input file.

```fortran title="ph.in"
multipole perturbation calculation
&inputph
  reduce_io  = .true.,
  outdir     = '.',
  prefix     = 'your_prefix',   ! must match scf.in prefix
  tr2_ph     = 1e-20,           ! tight threshold is critical for clean fits
  search_sym = .false.,         ! symmetry must be off for random q-point clouds
  lmultipole = .true.,          ! writes charge-density response for multipole fit
  fildrho    = 'drho.dat.{}',
  fildvscf   = 'drhodv.dat.{}'
/
```

!!! warning "Keep `lmacro` consistent with `--screened`"
    By default in QE, the macroscopic electric field is already removed from `drho.dat.XX`, so you should **not** pass `--screened` to `multipole.py`:

    ```fortran
    lmacro = .true.    ! default: do NOT pass --screened
    ```

    Only pass `--screened` if you explicitly disable it in `ph.in`:

    ```fortran
    lmacro = .false.   ! pass --screened to multipole.py
    ```

---

## 2. Generate the DFPT Input Files

With `scf.in` and `ph.in` ready, run `multipole.py` in preparation mode (`-p`) to sample a small random shell of $\mathbf{q}$-points around $\Gamma$ and build the symmetry null-space matrices. Choose the tab matching your material type:

=== "Polar 3D (e.g., wurtzite GaN)"

    ```bash
    python3 multipole.py -e --order 3 --epsil_order 4 -p \
      --alat 6.0831B --q_min 0.001 --q_max 0.020 --nq 15 --seed 42
    ```

=== "Non-polar 3D (e.g., bulk Si)"

    ```bash
    python3 multipole.py -e --order 3 --non_polar -p \
      --alat 10.2600B --q_min 0.030 --q_max 0.060 --nq 25 --seed 42
    ```

=== "2D Material (bulk-like SCF without `assume_isolated`)"

    ```bash
    python3 multipole.py -e --order 3 -p \
      --alat <alat_bohr>B --q_min 0.005 --q_max 0.020 --nq 25 --seed 42
    ```

This generates:

* `qpoints.dat`: the sampled $\mathbf{q}$-points (in units of $2\pi/a$).
* `ph.in.01`, `ph.in.02`, ..., `ph.in.NN`: zero-padded `ph.x` input files.
* `smq1_prime.npz` (and `smq2_prime.npz` if `--epsil_order` is given): sensing matrices.
* `ns_mp*.npz` (and `ns_epsil*.npz` if `--epsil_order` is given): symmetry null-space matrices.

Check the symmetry summary printed to your terminal (shown here for a 3-atom unit cell):

```text
Summary of multipole tensors:
- Born effective charges
  Size: 27  | Free: 4
  Index 0   | Mo  | Free: 2
  Index 1   | Te  | Free: 2
- Quadrupoles
  Size: 81  | Free: 12
  Index 0   | Mo  | Free: 4
  Index 1   | Te  | Free: 4
- Total number of free components: 16
```

(Only symmetry-inequivalent representative atoms are listed; `Size` counts `9 × n_representative` or `27 × n_representative`, and charge neutrality further constrains the free count.)

!!! warning "Choosing `--nq`"
    `--nq` must exceed the **Total number of free components**. Aim for at least **$1.5\times$** that number so the linear fit is safely overdetermined. You will verify the matrix rank and $R^2$ score in Step 5.

!!! note "2D materials"
    For 2D monolayers (such as InSe or $\text{WSe}_2$), run the quadrupole `scf.in` and `multipole.py` calculation **without** setting the 2D isolation flag:

    ```fortran
    assume_isolated = '2D'   ! omit this line for quadrupole extraction
    ```

    LetzElPhC automatically converts the resulting 3D quadrupole tensor into the effective 2D form when reading `ph_save/` for a 2D system.

### Flag Reference

| Flag | Purpose |
| :--- | :--- |
| `-e` / `--mpe` | Computes multipole symmetry null spaces and performs the multipole expansion (required in Step 2 so `ns_mp*.npz` are created). **Not** an alias for `--epsil_order`. |
| `-p` / `--sensing` | Preparation mode: writes `qpoints.dat`, `ph.in.01..NN`, and sensing matrices. |
| `-f` | Fitting mode: solves the least-squares problem and writes `born_charge.fmt`, `quadrupole.fmt` (and `epsilon.fmt` if `--epsil_order` is set). |
| `--order 3` | Fits multipoles up to quadrupole order ($\mathcal{O}(q^3)$: Born charges + quadrupoles). |
| `--epsil_order 4` | *(Optional, 3D bulk)* Also fits the macroscopic inverse dielectric function expansion up to 4th order (must be an even integer; reads `drhodv.dat.XX` and writes `epsilon.fmt`). |
| `--non_polar` | Sets Born effective charges to zero (use for non-polar solids such as bulk Si). **Must be passed in both Step 2 and Step 4.** |
| `--alat <val>B` | Lattice constant (`B` = Bohr, `A` = Ångström) from `lattice parameter (alat)` in `scf.out`. Required when ASE is installed. |
| `--q_min` / `--q_max` | Radial shell of random $\mathbf{q}$-points in units of $2\pi/a$ (`|q| = q_red * 2π / alat`). Good starting ranges: `0.001`–`0.020` for polar 3D (GaN used `alat = 6.0831B`, $q \in [0.001, 0.020]$) and `0.030`–`0.060` for non-polar Si (`alat = 10.26B`). |
| `--nq <N>` | Number of random $\mathbf{q}$-points generated in the shell. |
| `--seed <int>` | Fixes the random number generator seed for reproducibility. |
| `--screened` | Set **only** if `lmacro` was disabled (`.false.`) in `ph.in` (divides `drho` by $\epsilon(\mathbf{q})$). |

---

## 3. Run the DFPT Calculations

Run `ph.x` on each generated **zero-padded** input file `ph.in.01` … `ph.in.NN` (either sequentially in a loop or as separate cluster jobs):

```bash
for f in ph.in.[0-9][0-9]; do
    idx="${f##*.}"
    mpirun -n 4 ph.x -nk 2 < "$f" > "ph.${idx}.out"
done
```

Once finished, verify that `drho.dat.01` … `drho.dat.NN` (and `drhodv.dat.01` … `drhodv.dat.NN` if you used `--epsil_order`) are present in the directory where you will run the fit.

---

## 4. Fit the Quadrupole Tensors

Run `multipole.py` in fitting mode (`-f`) using the **exact same physics flags** you passed in Step 2 (`--order`, `--epsil_order`, `--non_polar`, `--alat`, `--nq`, and `--screened` if used):

=== "Polar 3D (GaN example)"

    ```bash
    python3 multipole.py -f --order 3 --epsil_order 4 \
      --alat 6.0831B --nq 15
    ```

=== "Non-polar 3D (Si example)"

    ```bash
    python3 multipole.py -f --order 3 --non_polar \
      --alat 10.2600B --nq 25
    ```

=== "2D Material"

    ```bash
    python3 multipole.py -f --order 3 \
      --alat <alat_bohr>B --nq 25
    ```

(`-e` is optional here because `ns_mp*.npz` from Step 2 are reloaded automatically; pass `-e` if you moved directories and want them recomputed. **Do not forget `--non_polar`** if you used it in Step 2, otherwise `multipole.py` attempts to fit Born effective charges and fails with a shape mismatch.)

This writes `quadrupole.fmt` (along with `born_charge.fmt` and optionally `epsilon.fmt`).

---

## 5. Check the Fit Diagnostics

Before using `quadrupole.fmt`, inspect the summary block printed by `multipole.py`:

```text
Summary of multipole tensors fitting:
- Free multipole components: 10
- Rank of coefficient matrix: 10
- RMSE: 8.57e-04 |e| / bohr^3
- Mean relative error: 7.20e+07
- Relative norm error: 0.0626
- r2 score: 0.9961
```

| Metric | Target | Meaning & Remedy |
| :--- | :--- | :--- |
| **Rank of coefficient matrix** | `== Free multipole components` | If smaller, the $\mathbf{q}$-point cloud is underdetermined: increase `--nq` and sample more directions. |
| **$R^2$ score** | $> 0.99$ | $< 0.90$: tighten `tr2_ph` or tune `--q_min`/`--q_max` (too small gives numerical noise; too large introduces higher-order multipoles). $< 0.0$: check `lmacro`, `--screened`, and `--non_polar`. |
| **Relative norm error** | $< 0.10$ | Euclidean residual norm divided by data norm (`0.06` $\approx 6\%$ deviation). |
| **RMSE** | $10^{-3}$ to $10^{-5}\ |e|/\mathrm{bohr}^3$ | Absolute fit residual. |
| **Mean relative error** | *Ignore* | Blows up whenever symmetry forces tensor components to exact zero (dividing by $\sim 10^{-15}$ noise). |

Once the fit looks clean, copy `quadrupole.fmt` into your `ph_save/` directory and proceed with [Fourier interpolation](electron_phonon.md#4-fourier-interpolation-lelphc-i):

```bash
cp quadrupole.fmt /path/to/ph_save/
```

---

## References

1. <a id="ref-1"></a>[M. Royo and M. Stengel, *Phys. Rev. X* **9**, 021050 (2019)](https://doi.org/10.1103/PhysRevX.9.021050)
2. <a id="ref-2"></a>[M. Royo and M. Stengel, *Phys. Rev. X* **11**, 041027 (2021)](https://doi.org/10.1103/PhysRevX.11.041027)
3. <a id="ref-3"></a>[F. Macheda, P. Barone, and F. Mauri, *Phys. Rev. B* **110**, 094306 (2024)](https://doi.org/10.1103/PhysRevB.110.094306)
4. <a id="ref-4"></a>[C. Lin, S. Poncé, F. Macheda, F. Mauri, and N. Marzari, *PRX Energy* **5**, 013012 (2026)](https://doi.org/10.1103/hc53-g1p3)