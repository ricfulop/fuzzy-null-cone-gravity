"""Regenerate the independent audit on local CPU."""
import argparse
import subprocess
import sys
from pathlib import Path

from guard import guarded

HERE = Path(__file__).resolve().parent
UV = ["uv", "run", "--isolated", "--no-project", "--with"]
MATH = [*UV, "sympy==1.13.3", "python"]
SINGULAR = [*UV, "passagemath-singular==10.8.15", "python"]


def step(command, **kwargs):
    guarded(command, cwd=HERE, check=True, **kwargs)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--with-upstream-replay", action="store_true")
    args = parser.parse_args()
    step([*MATH, "intersection.py"])
    with (HERE/"trial33.json").open("w") as fh:
        step([*MATH, "member33.py"], stdout=fh)
    for member, output in (("e1s", "e1s_certificate.json"), ("gen", "gen_certificate.json"),
                           ("trial33.json", "row33_certificate.json")):
        step([*SINGULAR, "charts.py", member, "--output", output,
              *([] if member == "gen" else ["--surfaces"])])
    if args.with_upstream_replay:
        step([sys.executable, "replay_audit.py"])
    step([sys.executable, "handoff.py"])
    step(["pytest", "-p", "no:cacheprovider", "-W", "error", "-v", "test_audit.py"])


if __name__ == "__main__":
    main()
