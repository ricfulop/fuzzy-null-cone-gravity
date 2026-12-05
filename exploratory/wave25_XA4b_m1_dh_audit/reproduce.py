"""Reproduce every X-A4b-M1 stage and compare stdout byte for byte with the committed result files.

Usage: python3 -B reproduce.py [--write] [--skip-p0]
  default : check mode, exit 1 on any mismatch
  --write : overwrite the committed result files instead
  --skip-p0: skip P0 (needs the git object database for git archive 1d3ac89)
Order matters: P5 conventions feed the engine, the engine feeds P1/P3/P4, all results feed the handoff.
"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
STAGES = [
    ("p0_provenance.py", "p0_results.json"),
    ("p5_conventions.py", "p5_conventions_results.json"),
    ("p5_a6_engine.py", "p5_a6_results.json"),
    ("p1_operator_content.py", "p1_results.json"),
    ("p2_pi_prime.py", "p2_results.json"),
    ("p3_term_audit.py", "p3_results.json"),
    ("p4_bds08.py", "p4_results.json"),
    ("final_verdict.py", "handoff.json"),
]


def main(argv):
    write, skip0 = "--write" in argv, "--skip-p0" in argv
    bad = []
    for script, out in STAGES:
        if skip0 and script == "p0_provenance.py":
            continue
        res = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, script)], cwd=HERE,
                             capture_output=True, check=True)
        path = os.path.join(HERE, out)
        if write:
            with open(path, "wb") as fh:
                fh.write(res.stdout)
            continue
        with open(path, "rb") as fh:
            same = fh.read() == res.stdout
        print(f"{'OK ' if same else 'MISMATCH'} {script} -> {out}")
        if not same:
            bad.append(out)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
