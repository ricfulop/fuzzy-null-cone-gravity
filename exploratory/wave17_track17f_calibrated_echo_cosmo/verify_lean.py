"""Compile lean/Track17FArithmetic.lean (Lean 4.36.0, pure Init) and run its live mutations.

Checks: exit code 0, no warning or error lines, no sorry, no native_decide, every #print axioms line within
{propext, Classical.choice, Quot.sound}; then each mutation (a one-token change that makes a theorem false)
must fail to compile. Writes lean_verification.json.
"""
import os
import re
import subprocess
import sys

from common import HERE, save, sha256

LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SRC = HERE / "lean" / "Track17FArithmetic.lean"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
MUTATIONS = (
    ("floor_370_to_371", "theorem floor_reaches_iff (N : Nat) : RankP 0 N ↔ 370 ≤ N",
     "theorem floor_reaches_iff (N : Nat) : RankP 0 N ↔ 371 ≤ N"),
    ("GW190519_floor_m1_to_m2", "RankP m 907 ↔ m ≤ 1", "RankP m 907 ↔ m ≤ 2"),
    ("GW190519_vetoed_floor_m1_to_m2", "RankP m 887 ↔ m ≤ 1", "RankP m 887 ↔ m ≤ 2"),
    ("GW150914_floor_m9_to_m10", "RankP m 3740 ↔ m ≤ 9", "RankP m 3740 ↔ m ≤ 10"),
    ("mc_53_to_54", "RankP k 20000 ↔ k ≤ 53", "RankP k 20000 ↔ k ≤ 54"),
    ("mc_3sigma_26_to_27", "RankPle 135 100000 k 20000 ↔ k ≤ 26", "RankPle 135 100000 k 20000 ↔ k ≤ 27"),
    ("mc_200k_3sigma_269_to_270", "RankPle 135 100000 k 200000 ↔ k ≤ 269", "RankPle 135 100000 k 200000 ↔ k ≤ 270"),
    ("bonferroni_23703_to_23702", "BonfP 64 0 N ↔ 23703 ≤ N", "BonfP 64 0 N ↔ 23702 ≤ N"),
    ("sidak_pass_13509_to_13510", "theorem sidak_two_pass : sidak (13509 / 10000000) 2",
     "theorem sidak_two_pass : sidak (13510 / 10000000) 2"),
    ("span_GW190519_off_by_one", "369 * 284 + 292 = 105088", "369 * 284 + 292 = 105087"),
    ("sidak_bonferroni_reversed", "sidak p m ≤ (m : Rat) * p := by", "(m : Rat) * p ≤ sidak p m := by"),
)


def run(source=None):
    env = dict(os.environ, ELAN_OFFLINE="1")
    if source is None:
        p = subprocess.run([LEAN, str(SRC)], capture_output=True, text=True, env=env, cwd=HERE)
    else:
        p = subprocess.run([LEAN, "--stdin"], input=source, capture_output=True, text=True, env=env, cwd=HERE)
    return p.returncode, p.stdout + p.stderr


def main():
    text = SRC.read_text()
    code, out = run()
    axioms = {}
    for line in out.splitlines():
        m = re.match(r"'([^']+)' depends on axioms: \[(.*)\]", line)
        if m:
            axioms[m.group(1)] = [a.strip() for a in m.group(2).split(",")]
        elif re.match(r"'([^']+)' does not depend on any axioms", line):
            axioms[line.split("'")[1]] = []
    res = {"lean": LEAN, "source": "lean/Track17FArithmetic.lean", "source_sha256": sha256(SRC),
           "exit_code": code, "warnings": len(re.findall(r"warning", out)), "errors": len(re.findall(r"error", out)),
           "sorry_in_source": "sorry" in text, "native_decide_in_source": "native_decide" in text,
           "theorems": len(re.findall(r"^theorem ", text, re.M)), "axioms": axioms,
           "axioms_ok": bool(axioms) and all(set(v) <= ALLOWED for v in axioms.values()), "mutations": []}
    for name, old, new in MUTATIONS:
        if text.count(old) != 1:
            raise SystemExit(f"mutation anchor not unique: {name}")
        mcode, mout = run(text.replace(old, new))
        res["mutations"].append({"name": name, "exit_code": mcode, "killed": mcode != 0 and "error" in mout})
    res["mutations_killed"] = sum(m["killed"] for m in res["mutations"])
    res["pass"] = (code == 0 and res["warnings"] == 0 and res["errors"] == 0 and not res["sorry_in_source"]
                   and not res["native_decide_in_source"] and res["axioms_ok"]
                   and res["mutations_killed"] == len(MUTATIONS))
    save("lean_verification.json", res)
    print({k: res[k] for k in ("exit_code", "warnings", "theorems", "axioms_ok", "mutations_killed", "pass")})
    return 0 if res["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
