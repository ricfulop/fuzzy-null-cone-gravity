"""Reproduce every output of Wave 18 Track 18E from scratch on local CPU.

Order: paper2_reproduce (T1) -> dissipative_density (T3) -> kerr_port (T4) -> lean_check (Lean)
-> go_nogo (T5, T6, wave19_handoff.json) -> make_figures. Optional: --with-tests runs pytest.

Machine hygiene (wave addendum D): thread caps OMP/OPENBLAS/MKL = 2 and TORCH = 4 are set for
every child; one heavy process at a time (steps run sequentially); before each step the script
waits while the 1-minute load average exceeds 24. No network, GPU or cloud resource is used.
Logs go to logs/<step>.log.

Usage:  python3 reproduce.py [--with-tests]
"""

from __future__ import annotations

import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
STEPS = ["paper2_reproduce.py", "dissipative_density.py", "kerr_port.py", "lean_check.py",
         "go_nogo.py", "make_figures.py"]
LOAD_LIMIT = 24.0
CAPS = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
        "TORCH_NUM_THREADS": "4", "PYTHONDONTWRITEBYTECODE": "1", "ELAN_OFFLINE": "1"}


def child_env() -> dict:
    env = dict(os.environ)
    env.update(CAPS)
    return env


def wait_for_load(limit: float = LOAD_LIMIT, poll_s: float = 30.0) -> float:
    while True:
        load1 = os.getloadavg()[0]
        if load1 <= limit:
            return load1
        print(f"  1-minute load {load1:.1f} > {limit}; backing off {poll_s:.0f} s", flush=True)
        time.sleep(poll_s)


def run_step(script: str) -> float:
    load1 = wait_for_load()
    os.makedirs(os.path.join(HERE, "logs"), exist_ok=True)
    log = os.path.join(HERE, "logs", script.replace(".py", ".log"))
    t0 = time.time()
    with open(log, "w") as fh:
        p = subprocess.run([sys.executable, "-B", os.path.join(HERE, script)], cwd=HERE, env=child_env(),
                           stdout=fh, stderr=subprocess.STDOUT)
    dt = time.time() - t0
    print(f"{script:28s} exit {p.returncode}  {dt:7.1f} s  (load at start {load1:.1f})  log: logs/{os.path.basename(log)}",
          flush=True)
    if p.returncode != 0:
        raise SystemExit(f"step {script} failed; see {log}")
    return dt


def main(argv: list) -> int:
    total = 0.0
    for s in STEPS:
        total += run_step(s)
    print(f"pipeline complete in {total:.1f} s")
    if "--with-tests" in argv:
        wait_for_load()
        p = subprocess.run([sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v",
                            "test_track18e.py"], cwd=HERE, env=child_env())
        return p.returncode
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
