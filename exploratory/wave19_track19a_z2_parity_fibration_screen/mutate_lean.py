"""Live Lean mutation check for Unification.lean (Wave 19 Track 19A).

Compiles the unmodified file (must succeed with no warnings), then compiles mutated copies in a
temporary directory; each mutation weakens a hypothesis or strengthens a conclusion so that the
statement becomes false, and must therefore break compilation. Writes results/lean_mutations.json.
"""
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SRC = HERE / "Unification.lean"

MUTATIONS = [
    ("class_i_bound: 11/5 -> 12/5",
     "    11/5 ≤ ratio 1 (1/2) (2/3) vK := by\n  unfold ratio; grind",
     "    12/5 ≤ ratio 1 (1/2) (2/3) vK := by\n  unfold ratio; grind"),
    ("class_i_sharp: vertex v9 = 1 -> 9/10 (v(d8) < 0)",
     "(y31Vols (3/2) (5/2) 1)", "(y31Vols (3/2) (5/2) (9/10))"),
    ("no_sm_lambda: add a doublet of charge 1/2",
     "l * 0 = 1/2 ∨ l * 0 = -1/2) : False", "l * 0 = 1/2 ∨ l * (1/2) = -1/2) : False"),
    ("f5_unique: drop hypothesis d2",
     "    (d2 : 0 ≤ 2 - v9 - 1 - 1) (d5 : 0 ≤ 2 - v7)", "    (d5 : 0 ≤ 2 - v7)"),
    ("d3_off_bound: 8/5 -> 17/10",
     "    (d10 : 0 ≤ -vK + v7 + v9 - 1) : 8/5 ≤", "    (d10 : 0 ≤ -vK + v7 + v9 - 1) : 17/10 ≤"),
    ("p3_nonflat: drop the c4 effectivity hypothesis",
     "(hs : 1 ≤ s) (c4 : 0 ≤ 8 - 2*l - 2*s) :", "(hs : 1 ≤ s) :"),
]


def compile_file(path):
    env = dict(os.environ, ELAN_OFFLINE="1")
    p = subprocess.run([LEAN, str(path)], capture_output=True, text=True, env=env, cwd=str(path.parent))
    out = p.stdout + p.stderr
    return p.returncode, out


def main():
    text = SRC.read_text()
    rc, out = compile_file(SRC)
    lines = out.splitlines()
    base = {
        "returncode": rc,
        "warnings": sum(1 for x in lines if "warning" in x),
        "errors": sum(1 for x in lines if "error" in x),
        "sorry": text.count("sorry"),
        "native_decide": text.count("native_decide"),
        "theorems": sum(1 for x in text.splitlines() if x.startswith("theorem ")),
        "axiom_lines": [x for x in lines if "depends on axioms" in x],
    }
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    used = set()
    for x in base["axiom_lines"]:
        inner = x.split("[", 1)[1].rsplit("]", 1)[0]
        used |= {a.strip() for a in inner.split(",") if a.strip()}
    base["axioms_used"] = sorted(used)
    base["axioms_within_allowed"] = used <= allowed
    results = []
    with tempfile.TemporaryDirectory() as td:
        for i, (name, old, new) in enumerate(MUTATIONS):
            assert text.count(old) == 1, name
            mpath = Path(td) / ("Mut%d.lean" % i)
            mpath.write_text(text.replace(old, new))
            mrc, mout = compile_file(mpath)
            results.append({"mutation": name, "returncode": mrc,
                            "broke_compilation": mrc != 0 and "error" in mout})
            mpath.unlink()
    doc = {"baseline": base, "mutations": results,
           "n_live_mutations_breaking": sum(1 for r in results if r["broke_compilation"])}
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results/lean_mutations.json").write_text(json.dumps(doc, indent=2, allow_nan=False) + "\n")
    print(json.dumps(doc, indent=2))
    ok = rc == 0 and base["warnings"] == 0 and base["axioms_within_allowed"] and all(
        r["broke_compilation"] for r in results)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
