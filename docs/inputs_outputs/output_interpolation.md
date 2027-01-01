# Interpolation Output Formats

Interpolation mode (`lelphc -i --code=qe -F interpolate.in`) produces:

1. The interpolated phonon directory specified by `ph_save_interpolation_dir` (default `ph_save_interpolation/`).
2. Optionally, the NetCDF-4 file `ndb.dVbare` when `write_dVbare = true`.

---

## 1. Interpolated Phonon Directory (`ph_save_interpolation/`)

The directory mirrors the layout of `ph_save/` so it can be passed directly as `ph_save_dir` in a subsequent `elph` calculation:

| File(s) | Written When | Description |
| :--- | :--- | :--- |
| `dyn0` | Uniform grid (`qlist_file` empty) and `interpolate_dvscf = true` or `write_dVbare = false` | Fine q-grid dimensions, number of q-points, and q-point coordinates. |
| `dyn1`, ..., `dynN` | `interpolate_dvscf = true` or `write_dVbare = false` | Interpolated dynamical matrices in Cartesian axes (one file per q-point, in LetzElPhC/QE text format). |
| `dvscf1`, ..., `dvscfN` | `interpolate_dvscf = true` | Interpolated periodic deformation potentials in double-precision complex binary format (Cartesian displacement basis, layout `[nmodes, nmag, Nz, Ny, Nx]`). |
| `patterns.1.xml`, ..., `patterns.N.xml` | `interpolate_dvscf = true` | Placeholder XML files (`<DVSCF_IS_IN_CARTESIAN_BASIS></DVSCF_IS_IN_CARTESIAN_BASIS>`) signaling that `dvscf*` are stored in the Cartesian basis. |
| `data-file-schema.xml`, pseudopotential files, `tensors.xml`, `quadrupole.fmt` | Always (copied if present in `ph_save_dir`; pseudopotential filenames are read from `data-file-schema.xml`) | Metadata and tensor files needed for downstream `elph` calculations. |

---

## 2. `ndb.dVbare`

Generated when `write_dVbare = true`. Contains the interpolated local part of the bare ionic potential change together with the interpolated phonon frequencies, polarization vectors, and q-points.

### Dimensions

| Dimension Name | Description |
| :--- | :--- |
| `nq` | Number of interpolated q-points. |
| `nmodes` | Number of phonon modes. |
| `Nx`, `Ny`, `Nz` | Real-space FFT grid dimensions along the three lattice vectors. |
| `re_im` | Complex number components (2: Real, Imaginary). |
| `atom` | Number of atoms in the unit cell. |
| `pol` | Polarization direction (3 for x, y, z). |

### Variables

#### Local Bare Potential

| Variable Name | Type | Dimensions | Description |
| :--- | :--- | :--- | :--- |
| `dVbare_local` | float | `[nq, nmodes, Nx, Ny, Nz, re_im]` | Periodic part of the local bare potential change $e^{-i\mathbf{q}\cdot \mathbf{r}}\partial_{\mathbf{q}\nu} V_{\mathrm{loc}}(\mathbf{r})$ on the real-space FFT grid for each mode $\nu$ and q-point (in units of $\mathrm{Ry}^{3/2}$, unnormalized by $1/\sqrt{2\omega_{\mathbf{q}}^\nu}$). |

#### Phonon Data (Interpolated)

| Variable Name | Type | Dimensions | Description |
| :--- | :--- | :--- | :--- |
| `FREQ` | float | `[nq, nmodes]` | Interpolated phonon frequencies on the fine grid (in Ry). Imaginary frequencies are stored as negative values. |
| `POLARIZATION_VECTORS` | float | `[nq, nmodes, atom, pol, re_im]` | Mass-normalized interpolated phonon displacement vectors $u_{\kappa \alpha}^{\nu} = \frac{1}{\sqrt{M_{\kappa}}} e_{\kappa \alpha}^{\nu}$. |

#### Grid Info

| Variable Name | Type | Dimensions | Description |
| :--- | :--- | :--- | :--- |
| `qpoints` | float | `[nq, pol]` | List of interpolated q-points (in reduced/crystal coordinates). |
