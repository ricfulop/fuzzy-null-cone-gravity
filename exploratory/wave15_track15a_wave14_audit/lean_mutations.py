"""Compile the audited Wave 14 Lean files and run live mutation tests in temporary copies.

Usage: python3 lean_mutations.py <gate0 lean> <gate2 lean>
Writes lean_mutation_results.json next to this file.  The audited files are
never modified; each mutant is a separate temporary file that must FAIL to
compile (or, for the control, the unmodified copy must pass with the stated
axioms).
"""

import json
import os
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}


def run(text, tag):
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / f"{tag}.lean"
        p.write_text(text)
        t = time.time()
        proc = subprocess.run([LEAN, str(p)], capture_output=True, text=True,
                              env=dict(os.environ, ELAN_OFFLINE="1"))
        out = proc.stdout + proc.stderr
    axioms = set()
    for m in re.finditer(r"depends on axioms: \[(.*?)\]", out):
        axioms |= {a.strip() for a in m.group(1).split(",") if a.strip()}
    return {"returncode": proc.returncode, "seconds": round(time.time() - t, 2),
            "errors": out.count("error:"), "warnings": out.count("warning:"),
            "sorry": "sorry" in out.lower(), "axioms": sorted(axioms),
            "axioms_allowed": axioms <= ALLOWED, "first_error": next((ln for ln in out.splitlines() if "error" in ln), "")[:200]}


def mutate(text, old, new, count=1):
    assert text.count(old) >= 1, f"mutation anchor not found: {old[:60]}"
    return text.replace(old, new, count)


def gate0(text):
    res = {"control": run(text, "g0_control")}
    y = re.search(r"def y_neg1 : Vec45 := \{ x0 := (-?\d+),", text)
    b = re.search(r"def b_neg2 : Vec45 := \{ x0 := (-?\d+),", text)
    sc = re.search(r"def sc_0 : Vec45 := \{ x0 := (-?\d+),", text)
    muts = {
        # two of the audited file's own controls, re-run here
        "eA_neg1_zero": mutate(text, "def eA_neg1 : Int := 1", "def eA_neg1 : Int := 0"),
        "y_neg1_x0_negated": mutate(text, y.group(0), y.group(0).replace(f"x0 := {y.group(1)},", f"x0 := {-int(y.group(1)) - 10**12},")),
        # new mutations
        "b_neg2_x0_shifted_positive": mutate(text, b.group(0), b.group(0).replace(f"x0 := {b.group(1)},", f"x0 := {int(b.group(1)) + 10**18},")),
        "sc_0_x0_large_negative": mutate(text, sc.group(0), sc.group(0).replace(f"x0 := {sc.group(1)},", f"x0 := {-10**17},")),
        "D_lower_bound_zero": mutate(text, "      1 ≤ D →", "      0 ≤ D →", count=-1),
    }
    for k, v in muts.items():
        res[k] = run(v, "g0_" + k)
    return res


def gate2(text):
    res = {"control": run(text, "g2_control")}
    rhs = re.search(r"def refine4_rhs : Int := (-?\d+)", text)
    chunk = re.search(r"def refine4_chunk_0 : List \(Int × Int\) := \[\((-?\d+),(\d+)\)", text)
    muts = {
        "rhs_too_small": mutate(text, rhs.group(0), "def refine4_rhs : Int := -100000000"),
        "chunk_coefficient_changed": mutate(text, chunk.group(0), chunk.group(0).replace(
            f"[({chunk.group(1)},{chunk.group(2)})", f"[({int(chunk.group(1)) - 10**9},{chunk.group(2)})")),
        "D_lower_bound_zero": mutate(text, "theorem refine4_ball_infeasible (D Q db : Int) (xs ds : List Int)\n    (hD : 1 ≤ D)",
                                     "theorem refine4_ball_infeasible (D Q db : Int) (xs ds : List Int)\n    (hD : 0 ≤ D)"),
        "Q_lower_bound_zero": mutate(text, "theorem refine4_ball_infeasible (D Q db : Int) (xs ds : List Int)\n    (hD : 1 ≤ D) (hQ : 1 ≤ Q)",
                                     "theorem refine4_ball_infeasible (D Q db : Int) (xs ds : List Int)\n    (hD : 1 ≤ D) (hQ : 0 ≤ Q)"),
        "upper_deficit_understated": mutate(text, "def refine4_upperDeficit : Int := ", "def refine4_upperDeficit : Int := -1 + "),
        "eA_zero": mutate(text, "def refine4_eA : Int := 1001", "def refine4_eA : Int := 0"),
    }
    for k, v in muts.items():
        res[k] = run(v, "g2_" + k)
    # count statements
    res["theorem_count"] = len(re.findall(r"^(?:private )?theorem ", text, re.M))
    res["ball_theorems"] = re.findall(r"^theorem (refine\d+_(?:ball|with_exchange)_infeasible)", text, re.M)
    return res


if __name__ == "__main__":
    g0 = Path(sys.argv[1]).read_text()
    g2 = Path(sys.argv[2]).read_text()
    out = {"lean": LEAN, "gate0": gate0(g0), "gate2": gate2(g2)}
    out["gate0"]["theorem_count"] = len(re.findall(r"^(?:private )?theorem ", g0, re.M))
    (HERE / "lean_mutation_results.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    for gate in ("gate0", "gate2"):
        for k, v in out[gate].items():
            if isinstance(v, dict):
                print(gate, k, v["returncode"], v["errors"], v["warnings"], v["axioms"], v["seconds"], v["first_error"][:90])
