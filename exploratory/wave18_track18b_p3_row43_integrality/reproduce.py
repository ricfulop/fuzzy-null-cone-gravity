"""Regenerate every Track 18B number, table, Lean file and figure, in dependency order.

Usage (from this folder):
    python3 reproduce.py            # full pipeline (about 7 minutes of stage time, plus load waits)
    python3 reproduce.py --light    # stdlib/Lean/figure stages only, from the committed JSON
    python3 reproduce.py --only analysis43 handoff43

Local CPU only.  Thread caps OMP/OPENBLAS/MKL = 2, TORCH = 4; one heavy
process at a time; every stage waits while the 1-minute load average exceeds
24.  Each stage logs to logs/<stage>.log.  Environments are pinned:
    sage  = passagemath-singular 10.8.15 (Groebner bases, Chow rings)
    hodge = numpy 2.1.3 + sympy 1.13.3   (line-bundle cohomology ranks)
    mpl   = matplotlib 3.9.2             (figure)
    py    = this interpreter, standard library only
Lean 4.36.0 (pure Init) is called by gen_lean43.py.
"""
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
UV = ["uv", "run", "--isolated", "--no-project"]
ENVS = {
    "sage": UV + ["--with", "passagemath-singular==10.8.15", "python"],
    "hodge": UV + ["--with", "numpy==2.1.3", "--with", "sympy==1.13.3", "python"],
    "mpl": UV + ["--with", "matplotlib==3.9.2", "python"],
    "py": [sys.executable],
}
MEMBERS = ("gen", "tun", "e1s", "e0y")
PRIMES = (32003, 1000003)
# (stage name, environment, script and arguments, heavy?)
STAGES = (
    [("toric43", "py", ["toric43.py"], False),
     ("members43", "py", ["members43.py"], False)]
    + [(f"smooth_{m}_{p}", "sage", ["smooth43.py", m, str(p)], True) for m in MEMBERS for p in PRIMES]
    + [("hodge43", "hodge", ["hodge43.py"], True),
       ("surfaces43", "sage", ["surfaces43.py"], True),
       ("geometry43", "sage", ["geometry43.py"], True),
       ("rows7", "sage", ["rows7.py"], True),
       ("phases43", "py", ["phases43.py"], False),
       ("phase_geometry43", "sage", ["phase_geometry43.py"], True),
       ("parity43", "sage", ["parity43.py"], True),
       ("analysis43", "py", ["analysis43.py"], False),
       ("nl_escape43", "py", ["nl_escape43.py"], False),
       ("gen_lean43", "py", ["gen_lean43.py", "--mutations"], False),
       ("fig43", "mpl", ["fig43.py"], False),
       ("handoff43", "py", ["handoff43.py"], False)])
LIGHT = {"phases43", "analysis43", "nl_escape43", "gen_lean43", "fig43", "handoff43"}
LOAD_CAP = 24.0


def wait_for_load():
    while os.getloadavg()[0] > LOAD_CAP:
        time.sleep(20)


def run(stage, env_name, argv):
    env = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
               TORCH_NUM_THREADS="4", PYTHONDONTWRITEBYTECODE="1", ELAN_OFFLINE="1")
    wait_for_load()
    (HERE / "logs").mkdir(exist_ok=True)
    log = HERE / "logs" / f"{stage}.log"
    t0 = time.time()
    with log.open("w") as fh:
        rc = subprocess.run(ENVS[env_name] + argv, cwd=HERE, env=env, stdout=fh,
                            stderr=subprocess.STDOUT).returncode
    print(f"{stage:22s} exit {rc}  {time.time() - t0:7.1f} s  load {os.getloadavg()[0]:.1f}", flush=True)
    if rc:
        sys.exit(f"stage {stage} failed; see {log}")


def main(argv):
    light = "--light" in argv
    only = set(argv[argv.index("--only") + 1:]) if "--only" in argv else None
    for stage, env_name, args, _heavy in STAGES:
        if only is not None and stage not in only:
            continue
        if light and stage not in LIGHT:
            continue
        run(stage, env_name, args)


if __name__ == "__main__":
    main(sys.argv[1:])
