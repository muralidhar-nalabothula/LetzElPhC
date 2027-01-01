#!/usr/bin/env python3
from driver import test_driver
from test_list import tests
import argparse
import os
import subprocess
import sys


def download_test_data():
    """Download/update the test dataset into dft_qe/."""
    cwd = os.getcwd()
    dft_dir = os.path.join(cwd, 'dft_qe')
    os.makedirs(dft_dir, exist_ok=True)
    os.chdir(dft_dir)
    try:
        if not os.path.isdir('.git'):
            subprocess.run(['git', 'init'], check=True)
            subprocess.run(
                ['git', 'remote', 'add', 'origin', 'https://github.com/muralidhar-nalabothula/Lelphc-Test-Data'],
                check=True,
            )
        subprocess.run(['git', 'fetch', 'origin', 'main'], check=True)
        subprocess.run(['git', 'checkout', '-B', 'main', 'origin/main', '-f'], check=True)
    finally:
        os.chdir(cwd)


# Test suite runs from here
parser = argparse.ArgumentParser(description='LetzElPhC testsuite driver.')
parser.add_argument('-l', '--lelphc', help='path to lelphc executable. Default is ./lelphc', required=False, metavar='', default='./lelphc')
parser.add_argument('-m', '--mpirun', help='mpirun command. Default is mpirun', required=False, metavar='', default='mpirun')
parser.add_argument('-n', '--ncpus', help='number of CPUs to use. Default is 1', required=False, metavar='', default=1, type=int)
parser.add_argument('--mode', help='Run only tests of this mode (all, elph, interpolation). Default is all',
                    choices=['all', 'elph', 'interpolation'], default='all')
parser.add_argument('-d', '--download', help='Download test data.', action='store_true')
args = vars(parser.parse_args())


if args['download']:
    download_test_data()
else:
    lelphc_cmd = args['lelphc']
    if os.path.sep in lelphc_cmd or os.path.exists(lelphc_cmd):
        lelphc_cmd = os.path.abspath(lelphc_cmd)
    ok = test_driver(
        tests,
        lelphc_cmd=lelphc_cmd,
        mpirun_cmd=args['mpirun'],
        ncpus=args['ncpus'],
        mode_filter=args['mode'],
    )
    sys.exit(0 if ok else 1)
