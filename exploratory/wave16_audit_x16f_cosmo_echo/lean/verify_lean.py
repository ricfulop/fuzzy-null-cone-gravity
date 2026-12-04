"""Compile EchoCounting.lean, check warnings/axioms/forbidden tactics, and run live mutations.

Each mutation must fail to compile (KILLED). Writes ../lean_results.json.
"""
import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SRC = HERE / "EchoCounting.lean"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
ENV = {**os.environ, "ELAN_OFFLINE": "1"}
MUTATIONS = [
    ("windows_needed: 370 -> 371", "↔ 370 ≤ N := by omega", "↔ 371 ≤ N := by omega"),
    ("windows_needed: 370 -> 369", "↔ 370 ≤ N := by omega", "↔ 369 ≤ N := by omega"),
    ("floor_19 with 399 windows", "27 * (19 + 1) < 10000", "27 * (399 + 1) < 10000"),
    ("rank bracket lower 3173 -> 3174", "3173 * 4097 ≤", "3174 * 4097 ≤"),
    ("Sidak >= Bonferroni", "1 - (1 - p) * (1 - p) ≤ 2 * p", "2 * p ≤ 1 - (1 - p) * (1 - p)"),
    ("Sidak numerator 106353 -> 106354", "= 106353 ∧", "= 106354 ∧"),
]


def compile_text(text):
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / "M.lean"
        p.write_text(text)
        r = subprocess.run([str(LEAN), str(p)], capture_output=True, text=True, env=ENV)
    return r.returncode, r.stdout + r.stderr


def main():
    text = SRC.read_text()
    code, out = compile_text(text)
    axioms = set()
    for m in re.findall(r"depends on axioms: \[(.*?)\]", out):
        axioms |= {a.strip() for a in m.split(",")}
    body = re.sub(r"/-.*?-/", "", text, flags=re.S)
    res = {"file": SRC.name, "exit": code, "warnings": out.count("warning:"), "errors": out.count("error:"),
           "theorems": len(re.findall(r"^theorem ", text, flags=re.M)), "axioms": sorted(axioms),
           "axioms_allowed": axioms <= ALLOWED, "sorry": "sorry" in body,
           "native_decide": "native_decide" in body, "mutations": []}
    for name, before, after in MUTATIONS:
        assert text.count(before) == 1, name
        mcode, mout = compile_text(text.replace(before, after))
        res["mutations"].append({"name": name, "exit": mcode, "killed": mcode != 0})
    res["all_killed"] = all(m["killed"] for m in res["mutations"])
    (HERE.parent / "lean_results.json").write_text(json.dumps(res, indent=1, allow_nan=False) + "\n")
    print(json.dumps(res, indent=1))
    ok = code == 0 and res["warnings"] == 0 and res["axioms_allowed"] and not res["sorry"] and not res["native_decide"]
    raise SystemExit(0 if ok and res["all_killed"] else 1)


if __name__ == "__main__":
    main()
