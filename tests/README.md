## How to run the test suite?

The test suite is written in `python3`. To run the test suite, the following modules are required:

1. `numpy`
2. `scipy`
3. `netCDF4`

Download the required data to run the test suite:

```bash
python3 run_tests.py --download
```

To run the full test suite (both `elph` and `interpolation` modes):

```bash
python3 run_tests.py --ncpus=1 --mpirun=mpirun --lelphc=./lelphc
```

To run only a single mode (`elph` or `interpolation`):

```bash
python3 run_tests.py --mode=elph --ncpus=4 --mpirun=mpirun --lelphc=./lelphc
python3 run_tests.py --mode=interpolation --ncpus=1 --mpirun=mpirun --lelphc=./lelphc
```

For more information about the available options:

```bash
python3 run_tests.py --help
```

Failure diagnostics and `lelphc` stdout/stderr are recorded in `TEST_RUN_OUTPUT`. The command exits with status `0` if no tests failed (and `1` if at least one test failed).

---

## Adding new tests to the test suite

Append a two-element list `[test_folder, test_ini_file]` to the `tests` list in `test_list.py`, where `test_folder` is the relative path to the test directory and `test_ini_file` is the `.ini` file inside that directory.

### How `.ini` files work

- Each section defines a test. Section names follow `[testname code]` (where `code` defaults to `qe` if omitted).
- `[DEFAULT]` holds options inherited by all sections in that `.ini` file. Because `elph` and `interpolation` accept different input variables, place them in **separate** `.ini` files (e.g., `test.ini` and `test_interp.ini`) whenever using `[DEFAULT]`.
- Set `mode = elph` (default if omitted) or `mode = interpolation` (alias `interp`) to choose the `lelphc` run mode. The `mode` key is stripped before generating `test_input.in`.
- **Any option whose name ends with `_ref` (case-insensitive)** is automatically ignored when generating `test_input.in` and treated as a reference path to compare against after the run:
    - In `elph` mode:
        - `elph_db_ref` — reference for `ndb.elph` (also supplies `nkpool_max` / `nqpool_max` for MPI pool tests)
        - `dmat_db_ref` — reference for `ndb.Dmats`
    - In `interpolation` mode:
        - `ph_save_interpolation_ref` (alias `ph_save_interp_ref`) — reference directory containing `dyn0`, `dyn1..dynN`, `dvscf1..dvscfN` (or portable `npy_dvscf*.npy`), and `patterns.*.xml`
        - `dvbare_db_ref` — reference for `ndb.dVbare` (checked when `write_dVbare = true`)
- Option key capitalization is preserved (required for case-sensitive keys such as `write_dVbare`).
- If any configured `*_ref` file or directory is not present yet, that test section is clearly reported as **SKIPPED** in the summary rather than failing silently.

### Example: Electron-phonon test (`test.ini`)

```dosini
[DEFAULT]
mode            = elph
start_bnd       = 1
end_bnd         = 10
save_dir        = SAVE
ph_save_dir     = ph_save
kernel          = dfpt
elph_db_ref     = ndb.elph_ref_test
dmat_db_ref     = ndb.Dmats_ref_test

[test1 qe]
convention      = yambo

[test2]
convention      = standard
```

### Example: Interpolation test (`test_interp.ini`)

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

To convert binary `dvscf*` files in a reference directory into portable NumPy arrays, use `convert_data.py`:

```bash
python3 convert_data.py --to_npy=ph_save_interpolation_ref
```
