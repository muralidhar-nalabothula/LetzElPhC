## Runs LetzElPhC test jobs (elph, interpolation, and any future registered modes)
try:
    from configparser import ConfigParser
except ImportError:
    from ConfigParser import ConfigParser

from functools import reduce
import os
import shutil
import subprocess
import xml.etree.ElementTree as ET
import numpy as np
from netCDF4 import Dataset

from check_data import (
    check_dmat_files,
    check_dvbare_files,
    check_elph_files,
    check_ph_save_interp_dirs,
)
from convert_data import convert_save_dbs, generate_binary_ph_save

SUITE_DIR = os.path.dirname(os.path.abspath(__file__))
stdout_err_file = 'TEST_RUN_OUTPUT'


def _clean_val(val):
    """Strip surrounding whitespace and optional quotes from INI values."""
    return val.strip().strip('"\'')


def is_ref_key(key):
    """Any INI option ending with '_ref' (case-insensitive) is treated as a reference."""
    return key.lower().strip().endswith('_ref')


def find_factors(n):
    # https://stackoverflow.com/a/6800214
    return list(set(reduce(list.__add__, ([i, n // i] for i in range(1, int(n**0.5) + 1) if n % i == 0))))


def get_triplet(n, nq_max, nk_max):
    """Return valid [nqpool, nkpool] pairs whose product divides n."""
    n_factors = find_factors(n)
    triplet = []
    for ifac in n_factors:
        ifac_factors = find_factors(ifac)
        for jfac in ifac_factors:
            kfac = ifac // jfac
            if jfac <= nq_max and kfac <= nk_max:
                triplet.append([jfac, kfac])
    return triplet


def get_ph_save_nfftz(ph_save_dir):
    """Best-effort lookup of FFT z-dimension from data-file-schema.xml."""
    xml_path = os.path.join(ph_save_dir, 'data-file-schema.xml')
    if not os.path.isfile(xml_path):
        return None
    try:
        root = ET.parse(xml_path).getroot()
        fft_elem = root.find('.//fft_grid')
        if fft_elem is not None and 'nr3' in fft_elem.attrib:
            return int(fft_elem.attrib['nr3'])
    except Exception:
        return None
    return None


# ---------------------------------------------------------------------------
# Mode handlers and registry
# To add a new mode:
#   1) Add its checker function(s) in check_data.py.
#   2) Register a new entry in MODES below.
#   3) Add [folder, ini_file] entries in test_list.py.
# run_tests.py picks up --mode choices from MODES automatically.
# ---------------------------------------------------------------------------

def _elph_outputs(sec_lower):
    return {'elph_db': 'ndb.elph', 'dmat_db': 'ndb.Dmats'}


def _elph_prepare(sec_lower, ref_items, dtype_in, dtype_out):
    elph_ref_path = ref_items.get('elph_db_ref')
    if elph_ref_path is None:
        raise RuntimeError("elph mode requires elph_db_ref to infer MPI pool limits.")
    with Dataset(elph_ref_path, 'r') as elph_ref_db:
        nkpool_max = elph_ref_db['kpoints'][...].data.shape[0]
        nqpool_max = elph_ref_db['qpoints_iBZ'][...].data.shape[0]

    ph_save_dir = _clean_val(sec_lower.get('ph_save_dir', 'ph_save'))
    save_dir = _clean_val(sec_lower.get('save_dir', 'SAVE'))
    # Convert portable npy_dvscf* -> binary dvscf* and match SAVE precision to lelphc
    generate_binary_ph_save(ph_save_dir)
    convert_save_dbs(save_dir, dtype_in, dtype_out)
    return {'nqpool_max': nqpool_max, 'nkpool_max': nkpool_max}


def _elph_run_matrix(ncpus_set, ctx):
    runs = []
    for icpu in ncpus_set:
        for qpools, kpools in get_triplet(icpu, ctx['nqpool_max'], ctx['nkpool_max']):
            runs.append({'ncpus': icpu, 'qpools': qpools, 'kpools': kpools})
    return runs


def _elph_extra_inputs(run_cfg):
    return {'nkpool': int(run_cfg['kpools']), 'nqpool': int(run_cfg['qpools'])}


def _interp_outputs(sec_lower):
    interp_dir = _clean_val(sec_lower.get('ph_save_interpolation_dir', 'ph_save_interpolation'))
    return {'interp_dir': interp_dir, 'dvbare_db': 'ndb.dVbare'}


def _interp_prepare(sec_lower, ref_items, dtype_in, dtype_out):
    ph_save_dir = _clean_val(sec_lower.get('ph_save_dir', 'ph_save'))
    # Convert portable npy_dvscf* -> binary dvscf*
    generate_binary_ph_save(ph_save_dir)
    return {'nfftz': get_ph_save_nfftz(ph_save_dir)}


def _interp_run_matrix(ncpus_set, ctx):
    # Interpolation parallelizes along z-planes, so cap ranks at nfftz
    nfftz = ctx.get('nfftz')
    cpus = [c for c in ncpus_set if (nfftz is None or c <= nfftz)]
    if not cpus:
        cpus = [1]
    return [{'ncpus': icpu} for icpu in cpus]


MODES = {
    'elph': {
        'aliases': ('elph',),
        'cli_flags': '',
        # Backward compatibility with legacy defaults
        'default_refs': {
            'elph_db_ref': 'ndb.elph_ref',
            'dmat_db_ref': 'ndb.Dmats_ref',
        },
        'strip_keys': ('nkpool', 'nqpool'),
        'outputs': _elph_outputs,
        'prepare': _elph_prepare,
        'run_matrix': _elph_run_matrix,
        'extra_inputs': _elph_extra_inputs,
        'checkers': {
            'elph_db_ref': ('elph_db', check_elph_files),
            'dmat_db_ref': ('dmat_db', check_dmat_files),
        },
    },
    'interpolation': {
        'aliases': ('interpolation', 'interp'),
        'cli_flags': '-i',
        'default_refs': {},
        'strip_keys': ('nkpool', 'nqpool'),
        'outputs': _interp_outputs,
        'prepare': _interp_prepare,
        'run_matrix': _interp_run_matrix,
        'extra_inputs': lambda run_cfg: {},
        'checkers': {
            'ph_save_interpolation_ref': ('interp_dir', check_ph_save_interp_dirs),
            'ph_save_interp_ref': ('interp_dir', check_ph_save_interp_dirs),
            'dvbare_db_ref': ('dvbare_db', check_dvbare_files),
        },
    },
}


def normalize_mode(raw_mode):
    """Normalize run mode name from INI input."""
    cleaned = _clean_val(raw_mode).lower()
    for mode_name, spec in MODES.items():
        if cleaned == mode_name or cleaned in spec.get('aliases', ()):
            return mode_name
    supported = ', '.join(f"'{m}'" for m in MODES)
    raise ValueError(f"Unsupported test mode '{raw_mode}'. Supported: {supported}.")


def make_inp_file(dict_list, extra_inputs=None, strip_keys=()):
    """Create a LetzElPhC input file from an INI section.

    Automatically strips 'mode', any '*_ref' reference keys, and any keys in
    strip_keys. Writes mode-supplied extra_inputs (e.g. nkpool/nqpool) first.
    """
    extra = extra_inputs or {}
    skip = {k.lower() for k in strip_keys} | {k.lower() for k in extra}
    with open("test_input.in", "w") as f:
        f.write("## Input generated by LetzElPhC testsuite.\n")
        for key, val in extra.items():
            f.write("%s = %s \n" % (key, val))
        for key, val in dict_list.items():
            key_low = key.lower().strip()
            if key_low == 'mode' or is_ref_key(key_low) or key_low in skip:
                continue
            f.write("%s = %s \n" % (key.strip(), val.strip()))


def is_letzelphc_double_precision(lelphc_cmd='./lelphc', mpirun_cmd="mpirun"):
    """Query lelphc --version to determine whether the binary is double precision."""
    run_cmd_tmp = f"{mpirun_cmd} -n 1 {lelphc_cmd} --version"
    proc = subprocess.run(
        run_cmd_tmp,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        shell=True,
    )
    lelphc_version_out = proc.stdout.decode('utf-8', errors='replace')
    if proc.returncode != 0:
        raise RuntimeError(
            f"Failed to query lelphc version via '{run_cmd_tmp}' (exit {proc.returncode}): {lelphc_version_out.strip()}"
        )
    return "Double" in lelphc_version_out


def _append_log(out_file, message):
    if not out_file or out_file == '/dev/null':
        return
    with open(out_file, 'a') as fh:
        fh.write(message.rstrip() + '\n')


def _safe_remove_file(path):
    if path and os.path.isfile(path):
        os.remove(path)


def _safe_remove_dir(path, protected_paths):
    if not path:
        return
    abs_path = os.path.abspath(path)
    if abs_path in protected_paths or abs_path == os.path.abspath('.'):
        return
    if os.path.isdir(abs_path):
        shutil.rmtree(abs_path)


def _cleanup_outputs(outputs, protected_paths):
    _safe_remove_file('test_input.in')
    for path in outputs.values():
        if os.path.isdir(path):
            _safe_remove_dir(path, protected_paths)
        else:
            _safe_remove_file(path)


def _compare_refs(mode_spec, ref_items, outputs, log_fn=None):
    """Compare every configured *_ref key against the generated outputs."""
    if not ref_items:
        if log_fn:
            log_fn("  [FAIL] No *_ref entries configured for comparison.")
        return False

    checkers = mode_spec['checkers']
    all_ok = True
    for key, ref_path in ref_items.items():
        if key not in checkers:
            if log_fn:
                log_fn(f"  [FAIL] Unknown reference key '{key}' ({ref_path})")
            all_ok = False
            continue
        out_key, check_fn = checkers[key]
        ok = check_fn(outputs[out_key], ref_path, log_fn=log_fn)
        all_ok = ok and all_ok
    return all_ok


def _run_cmd(cmd, out_file):
    _append_log(out_file, f"$ {cmd}")
    if out_file and out_file != '/dev/null':
        with open(out_file, 'a') as fh:
            proc = subprocess.run(cmd, shell=True, stdout=fh, stderr=subprocess.STDOUT)
    else:
        proc = subprocess.run(cmd, shell=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    if proc.returncode != 0:
        _append_log(out_file, f"  [FAIL] Command exited with status {proc.returncode}")
    return proc.returncode == 0


def run_test(ini_file, lelphc_cmd='lelphc', mpirun_cmd="mpirun", ncpus=1, test_name='',
             dtype_in=[np.double, np.single], dtype_out=np.single, out_file='/dev/null',
             mode_filter='all'):
    """Run all test sections defined in ini_file.

    Returns [ntotal, npassed, nfailed, nskipped].
    """
    config = ConfigParser()
    config.optionxform = str  # preserve case (e.g. write_dVbare)
    read_ok = config.read(ini_file)
    if not read_ok:
        print(f"[Warning] Cannot read ini file '{ini_file}' in '{test_name}': skipping.")
        return [0, 0, 0, 1]

    ntotal_tests = 0
    npassed_tests = 0
    nfailed_tests = 0
    nskipped_tests = 0

    ncpus_set = [1]  # always do a serial run
    if ncpus > 1:
        ncpus_set.append(ncpus)

    log_fn = lambda m: _append_log(out_file, m)

    for sec_name in config.sections():
        sec_clean = sec_name.strip()
        sec = config[sec_name]
        # Build case-insensitive lookup while keeping original keys for input generation
        sec_lower = {k.lower().strip(): v.strip() for k, v in sec.items()}

        raw_mode = sec_lower.get('mode', 'elph')
        try:
            mode = normalize_mode(raw_mode)
        except ValueError as exc:
            print(f"[Warning] {test_name} | {sec_clean}: {exc} Skipping.")
            nskipped_tests += 1
            continue

        if mode_filter != 'all' and mode != mode_filter:
            continue

        mode_spec = MODES[mode]
        split_key = sec_clean.split()
        code = split_key[-1].strip() if len(split_key) > 1 else 'qe'

        # Collect all *_ref entries automatically
        ref_items = {k: _clean_val(v) for k, v in sec_lower.items() if is_ref_key(k)}
        if not ref_items:
            ref_items = dict(mode_spec.get('default_refs', {}))

        if not ref_items:
            print(f"[Warning] {test_name} | {sec_clean}: no *_ref reference entries found; skipping.")
            nskipped_tests += 1
            continue

        missing_refs = [f"{k}={p}" for k, p in ref_items.items() if not os.path.exists(p)]
        if missing_refs:
            print(f"=> {test_name:25s}  |  {mode:13s}  |  {sec_clean:14s} : [SKIPPED - missing {', '.join(missing_refs)}]")
            nskipped_tests += 1
            continue

        ph_save_dir = _clean_val(sec_lower.get('ph_save_dir', 'ph_save'))
        save_dir = _clean_val(sec_lower.get('save_dir', 'SAVE'))
        protected_paths = {os.path.abspath(ph_save_dir), os.path.abspath(save_dir)}
        protected_paths.update(os.path.abspath(p) for p in ref_items.values())

        outputs = mode_spec['outputs'](sec_lower)
        try:
            ctx = mode_spec['prepare'](sec_lower, ref_items, dtype_in, dtype_out)
        except Exception as exc:
            print(f"[Warning] {test_name} | {sec_clean}: preparation failed ({exc}). Skipping.")
            nskipped_tests += 1
            continue

        cli_flags = mode_spec.get('cli_flags', '').strip()
        flags_str = f" {cli_flags}" if cli_flags else ''
        strip_keys = mode_spec.get('strip_keys', ())

        in_total = 0
        in_passed = 0
        in_failed = 0

        for run_cfg in mode_spec['run_matrix'](ncpus_set, ctx):
            icpu = run_cfg['ncpus']
            cfg_desc = ' '.join(f"{k}={v}" for k, v in run_cfg.items())
            _cleanup_outputs(outputs, protected_paths)
            try:
                extra_inputs = mode_spec['extra_inputs'](run_cfg)
                make_inp_file(sec, extra_inputs=extra_inputs, strip_keys=strip_keys)
                _append_log(out_file, f"\n=== {test_name} | {sec_clean} | {mode} | {cfg_desc} ===")
                cmd = f"{mpirun_cmd} -n {icpu} {lelphc_cmd}{flags_str} --code={code} -F test_input.in"
                run_ok = _run_cmd(cmd, out_file)
                test_pass = run_ok and _compare_refs(mode_spec, ref_items, outputs, log_fn=log_fn)
            finally:
                _cleanup_outputs(outputs, protected_paths)

            in_total += 1
            if test_pass:
                in_passed += 1
            else:
                in_failed += 1

        print(f"=> {test_name:25s}  |  {mode:13s}  |  {sec_clean:14s} : [{in_passed:5d}/{in_total:5d}]")
        ntotal_tests += in_total
        npassed_tests += in_passed
        nfailed_tests += in_failed

    return [ntotal_tests, npassed_tests, nfailed_tests, nskipped_tests]


def test_driver(folders, lelphc_cmd='./lelphc', mpirun_cmd="mpirun", ncpus=4, mode_filter='all'):
    """Main driver for the LetzElPhC test suite.

    Returns True if at least one test ran and no tests failed, False otherwise.
    """
    cwd = os.getcwd()
    test_results = []
    print('*' * 62)
    print('*' * 20 + ' LetzElPhC Test Suite ' + '*' * 20)
    print('=' * 62)
    print('Starting tests ...')
    print(f'NCPUS     : {ncpus}')
    print(f'MPIRUN    : {mpirun_cmd}')
    print(f'LELPHC    : {lelphc_cmd}')
    print(f'MODE      : {mode_filter}')

    stdout_err_file_tmp = os.path.join(cwd, stdout_err_file)
    _safe_remove_file(stdout_err_file_tmp)
    with open(stdout_err_file_tmp, 'w'):
        pass

    try:
        is_double_precision = is_letzelphc_double_precision(lelphc_cmd, mpirun_cmd)
    except RuntimeError as exc:
        print(f'[Error] {exc}')
        print('=' * 62)
        return False

    dtype_out = np.double if is_double_precision else np.single
    print(f"Precision : {'Double' if is_double_precision else 'Single'}")
    print('=' * 62)

    for folder_name, test_file_name in folders:
        folder_clean = folder_name.strip()
        test_path = os.path.join(cwd, folder_clean)
        if not os.path.isdir(test_path):
            # Fallback to suite directory if invoked from outside the test suite folder
            alt_path = os.path.join(SUITE_DIR, folder_clean)
            if os.path.isdir(alt_path):
                test_path = alt_path
        if not os.path.isdir(test_path):
            print(f"[Warning] Test folder '{folder_name}' not found: skipping.")
            test_results.append([0, 0, 0, 1])
            continue
        os.chdir(test_path)
        try:
            res = run_test(
                test_file_name,
                lelphc_cmd=lelphc_cmd,
                mpirun_cmd=mpirun_cmd,
                ncpus=ncpus,
                test_name=folder_name,
                dtype_out=dtype_out,
                out_file=stdout_err_file_tmp,
                mode_filter=mode_filter,
            )
            test_results.append(res)
        finally:
            os.chdir(cwd)

    print('=' * 62)
    print('*' * 26 + ' Summary ' + '*' * 27)
    if test_results:
        sum_tests = np.sum(np.array(test_results), axis=0)
    else:
        sum_tests = np.array([0, 0, 0, 0])
    print(
        '## [Total : %5d], [Passed : %5d], [Failed : %5d], [Skipped : %5d]'
        % (sum_tests[0], sum_tests[1], sum_tests[2], sum_tests[3])
    )
    if int(sum_tests[0]) == 0:
        print('[Error] No tests were executed.')
    print('*' * 23 + " Testing Ended " + '*' * 24)
    return int(sum_tests[0]) > 0 and int(sum_tests[2]) == 0
