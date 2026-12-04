"""Compile lean/Track16E.lean and check that each counterfactual mutation is rejected by Lean."""
from __future__ import annotations

import json
import os
import subprocess
import tempfile

LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "lean", "Track16E.lean")

MUTATIONS = [
    ("drude_modulus_85_to_86", "nrm (9, 2) = 85 := by decide", "nrm (9, 2) = 86 := by decide"),
    ("passivity_hypothesis_flipped", "(hx : 0 ≤ x) :\n    (1 - x) * (1 - x) + y * y ≤ (1 + x)",
     "(hx : x ≤ 0) :\n    (1 - x) * (1 - x) + y * y ≤ (1 + x)"),
    ("echo_series_exponent", "T * X - T * R ^ 3 * X ^ 4", "T * X - T * R ^ 3 * X ^ 5"),
    ("stability_sample_tightened", "(1003 : Int) * 81 < 1000 * 121", "(1003 : Int) * 81 < 1000 * 81"),
    ("kms_ratio_dropped_q", ") : Gl = q * Gg := by", ") : Gl = Gg := by"),
    ("matching_identity_sign", "cmul (p, w + q) (w - q, p) = cmul", "cmul (p, w + q) (w + q, p) = cmul"),
    ("gap_instability_needs_strict_amplification", "(h B : Rat) (hB : 1 < B)", "(h B : Rat) (hB : 1 ≤ B)"),
    ("dissipation_bound_needs_superradiance", "(g h B : Rat) (hB : 1 ≤ B)", "(g h B : Rat) (hB : 0 ≤ B)"),
]


def compile_text(text):
    env = dict(os.environ, ELAN_OFFLINE="1")
    with tempfile.TemporaryDirectory() as td:
        path = os.path.join(td, "Track16E.lean")
        with open(path, "w") as fh:
            fh.write(text)
        p = subprocess.run([LEAN, "-DwarningAsError=true", path], capture_output=True, text=True, env=env, cwd=td)
    return p.returncode, (p.stdout + p.stderr).replace(path, "Track16E.lean")


def main():
    with open(SRC) as fh:
        src = fh.read()
    rc, out = compile_text(src)
    lines = [ln for ln in out.splitlines() if ln.strip()]
    axioms_ok = all(("does not depend on any axioms" in ln) or
                    ("depends on axioms: [propext, Classical.choice, Quot.sound]" in ln) or
                    ("depends on axioms: [propext]" in ln) or ("depends on axioms: [propext, Quot.sound]" in ln)
                    for ln in lines)
    n_thm = src.count("\ntheorem ")
    base = {"returncode": rc, "n_theorems": n_thm, "n_axiom_lines": len(lines), "axioms_within_standard": axioms_ok,
            "warnings": sum("warning" in ln for ln in lines), "sorry": src.count("sorry"),
            "native_decide": src.count("native_decide")}
    muts = []
    for name, old, new in MUTATIONS:
        assert src.count(old) == 1, name
        rc_m, out_m = compile_text(src.replace(old, new))
        muts.append({"name": name, "returncode": rc_m, "rejected": rc_m != 0,
                     "first_error": next((ln for ln in out_m.splitlines() if "error" in ln), "")[:200]})
    res = {"baseline": base, "mutations": muts, "live_mutations": sum(m["rejected"] for m in muts)}
    with open(os.path.join(os.path.dirname(SRC), "..", "data", "lean_status.json"), "w") as fh:
        json.dump(res, fh, indent=1, allow_nan=False)
    return res


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
