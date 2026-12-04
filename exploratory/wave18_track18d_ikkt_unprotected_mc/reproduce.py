"""Rebuild every derived output of Track 18D from the stored runs.

  python reproduce.py            # Lean checks, results.json, figures, handoff (minutes)
  python reproduce.py --rerun    # first re-run any missing manifest run (hours; local CPU only)

The Monte Carlo runs themselves are in runs/ (seeds and settings in runs/manifest.json); re-running
one with the same seed reproduces its chain on the same machine and library stack.
"""
from __future__ import annotations

import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ENV = dict(os.environ, OMP_NUM_THREADS='2', OPENBLAS_NUM_THREADS='2', MKL_NUM_THREADS='2', TORCH_NUM_THREADS='4',
           ELAN_OFFLINE='1', PYTHONDONTWRITEBYTECODE='1')


def step(*args):
    print('==', ' '.join(args), flush=True)
    subprocess.run([sys.executable, *args], cwd=HERE, env=ENV, check=True)


def main(argv):
    if '--rerun' in argv:
        step('run_manifest.py')
    step('lean_checks.py')
    step('analyze.py')
    step('make_figures.py')
    step('build_handoff.py')


if __name__ == '__main__':
    main(sys.argv[1:])
