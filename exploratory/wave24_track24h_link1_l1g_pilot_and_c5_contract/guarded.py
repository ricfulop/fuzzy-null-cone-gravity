"""Run one local job after the in-process load check and enforce the job cap."""

import os
from pathlib import Path
import signal
import subprocess
import sys
import time


def run(command):
    root = Path(__file__).resolve().parent
    initial = os.getloadavg()[0]
    load = initial
    if load > 16:
        print(f'Waiting for one-minute load <= 16 (initial {load:.2f})', flush=True)
    while load > 16:
        time.sleep(15)
        load = os.getloadavg()[0]
    env = dict(os.environ, OMP_NUM_THREADS='2', OPENBLAS_NUM_THREADS='2', MKL_NUM_THREADS='2',
               TORCH_NUM_THREADS='4', ELAN_OFFLINE='1', PYTHONDONTWRITEBYTECODE='1',
               MPLCONFIGDIR=str(root / '.mpl-cache'), PYTEST_DISABLE_PLUGIN_AUTOLOAD='1')
    print(f'Launch load {load:.2f}: {" ".join(command)}', flush=True)
    start = time.monotonic()
    child = subprocess.Popen(command, cwd=root, env=env, start_new_session=True)
    try:
        code = child.wait(timeout=900)
    except (subprocess.TimeoutExpired, KeyboardInterrupt):
        os.killpg(child.pid, signal.SIGKILL)
        child.wait()
        raise
    print(f'Job elapsed {time.monotonic()-start:.3f} s; exit {code}', flush=True)
    return code


if __name__ == '__main__':
    sys.exit(run(sys.argv[1:]))
