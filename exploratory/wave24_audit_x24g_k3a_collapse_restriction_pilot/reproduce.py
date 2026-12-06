"""Reproduce every number in this audit, one light-load job at a time.

Usage: python -I reproduce.py CACHE_DIR G24_CACHE_DIR WORKDIR
  CACHE_DIR      dkmmr/source.tar.gz and mmns/data.p (hashes in sources.tsv);
  G24_CACHE_DIR  the layout Track 24G's reader expects (adds mmns-extra/data.p);
  WORKDIR        scratch space outside the repository.
Steps:
  1. run_audit.py WORKDIR/run          own controls and 15 phase records (resumable);
     contraction_probe.py WORKDIR/run   why zero-deficit candidates with margin >= 0 are NOT_BIG;
  2. replay_24g.py WORKDIR/replay ...  24G's reproduce, pytest, Lean, figure at dc2a493;
  3. build_outputs.py WORKDIR/run      comparison, sample, screens, grades, verdicts, handoff;
  4. lean_audit.py                     Audit.lean and its live mutations;
  5. build_outputs.py WORKDIR/run      again, so the handoff carries the Lean status.
Then run the tests through jobguard:
  python -I jobguard.py compute_ledger.tsv pytest:audit . -- python3 -m pytest -p no:cacheprovider -W error -v
"""

import os
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from jobguard import ENV, job  # noqa: E402


def main(cache, g24_cache, workdir):
    work = Path(workdir)
    (work / "replay").mkdir(parents=True, exist_ok=True)
    ledger = str(HERE / "compute_ledger.tsv")
    os.environ.update(ENV)
    os.environ["X24G_AUDIT_CACHE"] = str(Path(cache).resolve())
    py = sys.executable
    steps = [
        ("runner", [py, "-I", str(HERE / "run_audit.py"), str(work / "run")], False),
        ("probe", [py, "-I", str(HERE / "contraction_probe.py"), str(work / "run"), ledger], False),
        ("replay", [py, "-I", str(HERE / "replay_24g.py"), str(work / "replay"), str(Path(g24_cache).resolve()), ledger], False),
        ("build:1", [py, "-I", str(HERE / "build_outputs.py"), str(work / "run")], True),
        ("lean", [py, "-I", str(HERE / "lean_audit.py"), ledger], False),
        ("build:2", [py, "-I", str(HERE / "build_outputs.py"), str(work / "run")], True),
    ]
    for name, cmd, guarded in steps:
        # runner, probe, replay and lean guard each of their own jobs; the builds are guarded here
        proc = job(ledger, name, cmd, HERE, capture=False) if guarded else (
            subprocess.run(cmd, cwd=HERE), None, None)
        rc = proc[0].returncode
        print(f"step {name}: exit {rc}", flush=True)
        if rc != 0:
            raise SystemExit(rc)


if __name__ == "__main__":
    main(*sys.argv[1:4])
