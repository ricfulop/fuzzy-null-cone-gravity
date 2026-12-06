"""Re-run every C1 stage and compare with the committed outputs.

Usage: python3 -B reproduce.py --check   (exit 0 iff every stage reproduces byte-for-byte as parsed JSON)
Local CPU, one process; each stage is a subprocess with python3 -B so no .pyc files are written.
"""
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
STAGES = [
    ("p1_curves.py", "p1_results.json"),
    ("p3_screen.py", "p3_results.json"),
    ("p4_global.py", "p4_results.json"),
    ("p4b_yukawa.py", "p4b_results.json"),
    ("p5_fourfold.py", "p5_ring_checks.json"),
    ("p5_euler.py", "p5_euler_results.json"),
    ("p5_flux_lattice.py", "p5_flux_lattice_results.json"),
    ("p5_chirality.py", "p5_chirality_results.json"),
    ("p5_c1_flux.py", "p5_c1_flux_results.json"),
    ("p5_local_charts.py", "p5_local_charts_results.json"),
]


def strict_load(text):
    def bad(x):
        raise ValueError(f"non-RFC-8259 constant {x}")
    return json.loads(text, parse_constant=bad)


def run_stage(script):
    out = subprocess.run([sys.executable, "-B", script], cwd=HERE, capture_output=True, text=True,
                         check=True, env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"})
    return strict_load(out.stdout)


def main():
    ok = True
    for script, ref in STAGES:
        with open(os.path.join(HERE, ref)) as fh:
            want = strict_load(fh.read())
        got = run_stage(script)
        same = got == want
        ok &= same
        print(f"{script}: {'OK' if same else 'MISMATCH'}")
    print("ALL OK" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    if "--check" not in sys.argv:
        print(__doc__)
        sys.exit(2)
    sys.exit(main())
