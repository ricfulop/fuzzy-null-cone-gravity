"""Execute the runs in runs/manifest.json one at a time (decision D21), skipping completed outputs.

Before each launch: wait while the 1-minute load average exceeds 24, and stop launching once the
CPU time already spent (pilots, validation, production, diagnostics) reaches the 48 core-hour cap
minus a 2 core-hour margin. Log: logs/production_log.txt.
"""
from __future__ import annotations

import glob
import json
import os
import subprocess
import sys
import time

import npzclean

HERE = os.path.dirname(os.path.abspath(__file__))
CAP_CORE_S = 48 * 3600.0
MARGIN_S = 2 * 3600.0
ENV = dict(os.environ, OMP_NUM_THREADS='2', OPENBLAS_NUM_THREADS='2', MKL_NUM_THREADS='2',
           TORCH_NUM_THREADS='4', PYTHONDONTWRITEBYTECODE='1')


def meta_of(path):
    import numpy as np
    with np.load(path, allow_pickle=False) as d:
        return json.loads(str(d['meta']))


def complete(r):
    p = os.path.join(HERE, r['file'])
    if not os.path.exists(p):
        return False
    m = meta_of(p)
    return m['nmeas_done'] == m['nmeas_target'] == r['nmeas']


def cpu_spent():
    tot = 0.0
    for p in glob.glob(os.path.join(HERE, 'pilots', '*.npz')) + glob.glob(os.path.join(HERE, 'runs', '*.npz')):
        if p.endswith('.tmp.npz'):
            continue
        tot += meta_of(p)['cpu_s']
    return tot


def command(r):
    if r['sampler'] == 'A':
        return [sys.executable, 'run_a.py', f"{r['Omega']:g}", r['start'], str(r['ntherm']), str(r['nmeas']),
                f"{r['eps']:g}", f"{r['traj_len']:g}", str(r['seed']), r['file'], str(r['save_every']), str(r['N'])]
    return [sys.executable, 'run_b.py', f"{r['Omega']:g}", r['start'], str(r['ntherm']), str(r['nmeas']),
            f"{r['delta']:g}", str(r['seed']), r['file'], str(r['save_every']), str(r['N']), str(r['meas_every'])]


def next_run():
    """Re-read the manifest (passes may be appended while this runner works) and return the first
    incomplete run, or None."""
    with open(os.path.join(HERE, 'runs', 'manifest.json')) as fh:
        man = json.load(fh)
    for r in man['runs']:
        if not complete(r):
            return r
    return None


def main():
    log = open(os.path.join(HERE, 'logs', 'production_log.txt'), 'a')

    def say(msg):
        log.write(time.strftime('%Y-%m-%d %H:%M:%S ') + msg + '\n')
        log.flush()

    say('start (manifest re-read before each launch)')
    failed = set()
    while True:
        r = next_run()
        if r is None or r['id'] in failed:
            break
        spent = cpu_spent()
        if spent > CAP_CORE_S - MARGIN_S:
            say(f'budget stop before {r["id"]}: {spent / 3600:.2f} core-h spent')
            break
        while os.getloadavg()[0] > 24:
            time.sleep(30)
        cmd = command(r)
        say(f'launch {r["id"]} (load {os.getloadavg()[0]:.1f}, spent {spent / 3600:.2f} core-h): {" ".join(cmd[1:])}')
        p = subprocess.run(cmd, cwd=HERE, env=ENV, capture_output=True, text=True)
        say(f'exit {p.returncode} {r["id"]}: {p.stdout.strip()[-300:]} {p.stderr.strip()[-500:]}')
        if p.returncode != 0:
            failed.add(r['id'])
        else:
            try:
                if npzclean.clean_file(os.path.join(HERE, r['file'])):
                    say(f'npzclean re-encoded {r["file"]} (lossless)')
            except Exception as exc:                      # hygiene step only; the run itself is complete
                say(f'npzclean failed on {r["file"]}: {exc!r}')
    say(f'done; total CPU spent {cpu_spent() / 3600:.3f} core-h')
    log.close()


if __name__ == '__main__':
    main()
