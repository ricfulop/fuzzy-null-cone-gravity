"""Reproduce all X-B3 audit results, Lean verification, figures, and handoff.

  python3 -B reproduce.py           regenerate results, Lean status, figures, and handoff
  python3 -B reproduce.py --check   regenerate and assert byte-identical JSON determinism
"""

from __future__ import annotations

import argparse
import os
import pathlib
import subprocess
import sys

AUDIT_DIR = pathlib.Path(__file__).resolve().parent


def _run_py(rel: str) -> None:
    env = dict(
        os.environ,
        OMP_NUM_THREADS="2",
        OPENBLAS_NUM_THREADS="2",
        MKL_NUM_THREADS="2",
        ELAN_OFFLINE="1",
        PYTHONDONTWRITEBYTECODE="1",
    )
    res = subprocess.run(
        [sys.executable, "-B", rel],
        cwd=AUDIT_DIR,
        env=env,
        check=False,
    )
    if res.returncode != 0:
        raise SystemExit(f"Step {rel} failed with exit code {res.returncode}")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="Verify deterministic byte-identical JSON regeneration")
    args = parser.parse_args(argv)

    tracked = [
        AUDIT_DIR / "results" / "p1_p3_audit.json",
        AUDIT_DIR / "results" / "addendum_nmat_727a934.json",
        AUDIT_DIR / "results" / "lean_audit.json",
        AUDIT_DIR / "wave25_handoff.json",
    ]
    before = {p: p.read_bytes() for p in tracked if p.exists()} if args.check else {}

    _run_py("audit_b3.py")
    _run_py("audit_b3_addendum.py")
    _run_py("lean/lean_verify.py")
    _run_py("make_figures.py")
    _run_py("build_handoff.py")

    if args.check:
        for p in tracked:
            if p not in before:
                raise SystemExit(f"Missing baseline file before --check: {p}")
            after = p.read_bytes()
            if after != before[p]:
                raise SystemExit(f"Non-deterministic output mismatch on {p}")
        print('{"check": "PASS", "reproduced": "byte_identical"}')
    else:
        print('{"reproduced": "PASS"}')
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
