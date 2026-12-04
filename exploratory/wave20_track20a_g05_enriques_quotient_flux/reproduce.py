"""Regenerate every number of Wave 20 Track 20A from scratch (local CPU only).

    python3 -B reproduce.py            # full pipeline, about 2-4 minutes
    python3 -B reproduce.py --no-lean  # skip the Lean compile

Stages (each writes results/*.json):
  1 involution.py         lifts, group law, I5 component action
  2 geometry.py           fixed points, (4,6,12) points, Higgs nodes, Hodge counts,
                          Singular input systems
  3 euler.py              chi by Chern-class push-forward
  4 resolution_charts.py  blow-up charts of the U(1)-restricted SU(5) model
  5 nonminimal_fibre.py   leading-order model at the (4,6,12) points
  6 smooth_singular.py    Groebner certificates at 32003, 32009 and over QQ
                          (uv, passagemath-singular 10.8.15)
  7 flux.py               descent, weight map, zero-chirality lemma
  8 spectrum.py           bulk zero modes for the outer and inner twists
  9 tau_window.py         tau of the quotient GUT surface
 10 figures.py            the figure
 11 Lean                  lean/G05Fold.lean (Lean 4.36.0, pure Init)
 12 handoff.py            handoff.json and evidence.json
"""
import os
import subprocess
import sys

sys.dont_write_bytecode = True
ROOT = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(ROOT, "src")
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
ENV = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
           TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")


def run(cmd, cwd):
    print(">>", " ".join(cmd), flush=True)
    r = subprocess.run(cmd, cwd=cwd, env=ENV)
    if r.returncode != 0:
        raise SystemExit("stage failed: %s (exit %d)" % (" ".join(cmd), r.returncode))


def main():
    py = [sys.executable, "-B"]
    for script in ("involution.py", "geometry.py", "euler.py", "resolution_charts.py",
                   "nonminimal_fibre.py"):
        run(py + [script], SRC)
    run(["uv", "run", "--isolated", "--no-project", "--with", "passagemath-singular==10.8.15",
         "python", "-I", "-B", "src/smooth_singular.py"], ROOT)
    for script in ("flux.py", "spectrum.py", "tau_window.py", "figures.py"):
        run(py + [script], SRC)
    if "--no-lean" not in sys.argv:
        run([LEAN, "lean/G05Fold.lean"], ROOT)
    run(py + ["handoff.py"], SRC)


if __name__ == "__main__":
    main()
