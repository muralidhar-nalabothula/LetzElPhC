#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA_DIR="${SCRIPT_DIR}/dft_qe"
LELPHC="${SCRIPT_DIR}/../src/lelphc"
MPIRUN="mpirun"
NCPUS=1
PYTHON="python3"
ONLY=""

usage() {
    cat <<'EOF'
Usage: ./generate_interp_refs.sh [options]

Options:
  --data-dir DIR   Root directory containing Si_bulk/, hBN_bulk/, etc. (default: dft_qe)
  --lelphc PATH    Path or command for lelphc executable (default: ../src/lelphc)
  --mpirun CMD     MPI launcher command (default: mpirun)
  --ncpus N        Number of MPI ranks (default: 1)
  --python CMD     Python 3 interpreter with numpy/scipy/netCDF4 (default: python3)
  --only SYSTEM    Only generate references for one folder (e.g. Si_bulk)
  -h, --help       Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --data-dir) DATA_DIR="$2"; shift 2 ;;
        --lelphc)   LELPHC="$2"; shift 2 ;;
        --mpirun)   MPIRUN="$2"; shift 2 ;;
        --ncpus)    NCPUS="$2"; shift 2 ;;
        --python)   PYTHON="$2"; shift 2 ;;
        --only)     ONLY="$2"; shift 2 ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            echo "Unknown option: $1" >&2
            exit 1
            ;;
    esac
done

DATA_DIR="$(cd "$DATA_DIR" && pwd)"
if [[ "$LELPHC" == */* || -e "$LELPHC" ]]; then
    LELPHC="$(cd "$(dirname "$LELPHC")" && pwd)/$(basename "$LELPHC")"
else
    LELPHC="$(command -v "$LELPHC" || true)"
fi

if [[ -z "$LELPHC" || ! -x "$LELPHC" ]]; then
    echo "Error: lelphc executable not found or not executable: $LELPHC" >&2
    exit 1
fi

echo "=============================================================="
echo "Generating LetzElPhC interpolation reference fixtures"
echo "  DATA_DIR : $DATA_DIR"
echo "  LELPHC   : $LELPHC"
echo "  MPIRUN   : $MPIRUN -n $NCPUS"
echo "  PYTHON   : $PYTHON"
if [[ -n "$ONLY" ]]; then
    echo "  ONLY     : $ONLY"
fi
echo "=============================================================="

"$PYTHON" - "$SCRIPT_DIR" "$DATA_DIR" "$LELPHC" "$MPIRUN" "$NCPUS" "$ONLY" <<'PY'
import configparser
import os
import re
import shlex
import shutil
import subprocess
import sys

script_dir, data_dir, lelphc, mpirun, ncpus, only = sys.argv[1:7]
ncpus = int(ncpus)
mpirun_parts = shlex.split(mpirun)
sys.path.insert(0, script_dir)
from convert_data import generate_binary_ph_save, generate_portable_ph_save
from test_list import tests

if only:
    systems = [only]
else:
    systems = []
    for folder, ini_name in tests:
        if ini_name == "test_interp.ini":
            sys_name = os.path.basename(folder.rstrip("/"))
            if sys_name not in systems:
                systems.append(sys_name)

default_qlists = {
    "Si_bulk": (
        "3\n"
        "# Custom q-points in crystal coordinates (near-Gamma, X, generic interior point)\n"
        "0.0001  0.0000  0.0000\n"
        "0.5000  0.0000  0.5000\n"
        "0.2500  0.1250  0.3750\n"
    ),
    "hBN_bulk": (
        "3\n"
        "# Custom q-points in crystal coordinates (near-Gamma LO-TO, M, A)\n"
        "0.0001  0.0000  0.0000\n"
        "0.5000  0.0000  0.0000\n"
        "0.0000  0.0000  0.5000\n"
    ),
}

keep_re = re.compile(r"^(dyn0|dyn[1-9]\d*|npy_dvscf(?:_paw)?\d+\.npy|patterns\.\d+\.xml)$")


def dir_size(path):
    total = 0
    if os.path.isfile(path):
        total = os.path.getsize(path)
    elif os.path.isdir(path):
        for root, _, files in os.walk(path):
            for fn in files:
                total += os.path.getsize(os.path.join(root, fn))
    for unit in ("B", "K", "M", "G"):
        if total < 1024 or unit == "G":
            return f"{total:.1f}{unit}" if unit != "B" else f"{int(total)}B"
        total /= 1024.0


def is_ref_key(key):
    return key.lower().strip().endswith("_ref")


def make_input(sec, out_path="test_input.in"):
    with open(out_path, "w") as fh:
        for key, val in sec.items():
            kl = key.lower().strip()
            if kl in ("mode", "nkpool", "nqpool") or is_ref_key(kl):
                continue
            fh.write(f"{key.strip()} = {val.strip()}\n")


total_runs = 0
for sys_name in systems:
    sys_dir = os.path.join(data_dir, sys_name)
    ini_path = os.path.join(sys_dir, "test_interp.ini")
    if not os.path.isfile(ini_path):
        fallback_ini = os.path.join(script_dir, "dft_qe", sys_name, "test_interp.ini")
        if os.path.isfile(fallback_ini):
            ini_path = fallback_ini
        else:
            print(f"[SKIP] {sys_name}: missing {ini_path}")
            continue

    cfg = configparser.ConfigParser()
    cfg.optionxform = str
    cfg.read(ini_path)

    cwd = os.getcwd()
    os.chdir(sys_dir)
    try:
        ph_save_dirs = set()
        for sec_name in cfg.sections():
            sec_low = {k.lower().strip(): v.strip() for k, v in cfg[sec_name].items()}
            ph_save_dirs.add(sec_low.get("ph_save_dir", "ph_save").strip("\"'"))
        for psd in sorted(ph_save_dirs):
            if not os.path.isdir(psd):
                raise FileNotFoundError(f"Missing coarse ph_save directory: {os.path.join(sys_dir, psd)}")
            generate_binary_ph_save(psd, remove=False)

        for sec_name in cfg.sections():
            sec = cfg[sec_name]
            sec_low = {k.lower().strip(): v.strip() for k, v in sec.items()}
            raw_mode = sec_low.get("mode", "elph").strip().lower().strip("\"'")
            if raw_mode not in ("interpolation", "interp"):
                continue

            parts = sec_name.strip().split()
            code = parts[-1].strip() if len(parts) > 1 else "qe"
            interp_dir = sec_low.get("ph_save_interpolation_dir", "ph_save_interpolation").strip("\"'")
            interp_ref = sec_low.get("ph_save_interpolation_ref", sec_low.get("ph_save_interp_ref", "")).strip("\"'")
            dvbare_ref = sec_low.get("dvbare_db_ref", "").strip("\"'")
            qlist_file = sec_low.get("qlist_file", "").strip("\"'")

            if qlist_file and not os.path.isfile(qlist_file):
                if sys_name in default_qlists:
                    with open(qlist_file, "w") as qf:
                        qf.write(default_qlists[sys_name])
                    print(f"  Created {sys_name}/{qlist_file}")
                else:
                    raise FileNotFoundError(f"Missing qlist_file '{qlist_file}' in {sys_dir}")

            for tmp_f in ("test_input.in", "ndb.dVbare"):
                if os.path.isfile(tmp_f):
                    os.remove(tmp_f)
            if os.path.isdir(interp_dir):
                shutil.rmtree(interp_dir)

            try:
                make_input(sec, "test_input.in")
                cmd = mpirun_parts + ["-n", str(ncpus), lelphc, "-i", f"--code={code}", "-F", "test_input.in"]
                print(f"\n==> {sys_name} | {sec_name}")
                print(f"    $ {' '.join(cmd)}")
                proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
                if proc.returncode != 0:
                    print(proc.stdout.decode("utf-8", errors="replace"))
                    raise RuntimeError(f"lelphc failed for {sys_name} | {sec_name} (exit {proc.returncode})")

                if interp_ref:
                    if not os.path.isdir(interp_dir):
                        raise RuntimeError(f"Expected output directory '{interp_dir}' not found.")
                    if os.path.isdir(interp_ref):
                        shutil.rmtree(interp_ref)
                    shutil.move(interp_dir, interp_ref)
                    generate_portable_ph_save(interp_ref, remove=True)
                    for fn in list(os.listdir(interp_ref)):
                        if not keep_re.match(fn):
                            fp = os.path.join(interp_ref, fn)
                            if os.path.isdir(fp):
                                shutil.rmtree(fp)
                            else:
                                os.remove(fp)
                    print(f"    -> {interp_ref}/  ({dir_size(interp_ref)})")

                if dvbare_ref:
                    if not os.path.isfile("ndb.dVbare"):
                        raise RuntimeError("Expected output file 'ndb.dVbare' not found.")
                    if os.path.isfile(dvbare_ref):
                        os.remove(dvbare_ref)
                    shutil.move("ndb.dVbare", dvbare_ref)
                    print(f"    -> {dvbare_ref}  ({dir_size(dvbare_ref)})")
            finally:
                for tmp_f in ("test_input.in", "ndb.dVbare"):
                    if os.path.isfile(tmp_f):
                        os.remove(tmp_f)
                if os.path.isdir(interp_dir):
                    shutil.rmtree(interp_dir)

            total_runs += 1
    finally:
        os.chdir(cwd)

print(f"\nDone: generated references for {total_runs} interpolation test section(s).")
PY
