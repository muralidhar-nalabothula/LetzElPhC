# Testing

## How to Run the Test Suite

The test suite is written in Python 3 and supports both **electron–phonon (`elph`)** and **Fourier interpolation (`interpolation`)** modes.

### Requirements

1. `numpy`
2. `scipy`
3. `netCDF4`

### Download Test Data

```bash
cd tests
python3 run_tests.py --download
```

This downloads (or updates) the reference datasets inside `tests/dft_qe/` from [`Lelphc-Test-Data`](https://github.com/muralidhar-nalabothula/Lelphc-Test-Data).

### Run Tests

```bash
# Run all tests (elph + interpolation)
python3 run_tests.py --ncpus=1 --mpirun=mpirun --lelphc=../src/lelphc

# Run only one mode
python3 run_tests.py --mode=elph --ncpus=4 --mpirun=mpirun --lelphc=../src/lelphc
python3 run_tests.py --mode=interpolation --ncpus=1 --mpirun=mpirun --lelphc=../src/lelphc

# Show all CLI flags
python3 run_tests.py --help
```

Failure diagnostics and `lelphc` stdout/stderr are written to `tests/TEST_RUN_OUTPUT`. The script exits with status `0` when no tests fail (`1` otherwise). Tests whose reference files are missing are reported as `SKIPPED`.

---

## Included Test Systems

All 10 test systems in `tests/dft_qe/` provide both `test.ini` (`mode = elph`) and `test_interp.ini` (`mode = interpolation`):

| System | Physics Covered |
| :--- | :--- |
| `Si_bulk` | 3D non-polar semiconductor (also includes `nosym = true` interpolation section) |
| `Si_bulk_spin` | 3D collinear spin-polarized (`nspin = 2`) |
| `hBN_bulk` | 3D polar layered insulator (includes LO–TO splitting interpolation test) |
| `Fe` | 3D collinear magnetic metal (`nspin = 2`, no `tensors.xml`) |
| `BP` | Anisotropic 3D polar semiconductor (with LO–TO splitting) |
| `NiO_SOC_mag` | Non-collinear magnetic + spin–orbit coupling |
| `MoS2_SOC_2D` | 2D polar monolayer with SOC |
| `MoS2_SOC_2D_no_soc1/2/3` | 2D monolayer SOC/pseudopotential variants |

---

## Adding New Tests

Append `[test_folder, test_ini_file]` to `tests` in `tests/test_list.py`.

### `.ini` File Structure

- Each section defines a test: `[testname code]` (where `code` defaults to `qe`).
- Set `mode = elph` (default if omitted) or `mode = interpolation` (alias `interp`).
- Use **separate `.ini` files** (e.g., `test.ini` and `test_interp.ini`) when putting both modes in one folder so `[DEFAULT]` options do not leak across modes.
- **Any option ending in `_ref` (case-insensitive)** is ignored when generating `test_input.in` and automatically treated as a reference path to compare against:
    - **`elph` mode:** `elph_db_ref` (`ndb.elph`) and `dmat_db_ref` (`ndb.Dmats`).
    - **`interpolation` mode:** `ph_save_interpolation_ref` (alias `ph_save_interp_ref`, checks `dyn0`, `dyn*`, `dvscf*` or portable `npy_dvscf*.npy`, and `patterns.*.xml`) and `dvbare_db_ref` (`ndb.dVbare`).
- Key case is preserved (required for `write_dVbare`).

```dosini
[DEFAULT]
mode                      = interpolation
ph_save_dir               = ph_save
ph_save_interpolation_dir = ph_save_interpolation
interpolate_dvscf         = true
asr                       = all_huang
zasr                      = crystal
loto                      = false
eta_induced               = 1.0
eta_ph                    = 1.0
write_dVbare              = true

[interp_grid qe]
nosym                     = false
nq1                       = 6
nq2                       = 6
nq3                       = 6
ph_save_interpolation_ref = ph_save_interpolation_ref
dvbare_db_ref             = ndb.dVbare_ref_test
```

To convert binary `dvscf*` reference files to portable `.npy` files:

```bash
python3 convert_data.py --to_npy=ph_save_interpolation_ref
```
