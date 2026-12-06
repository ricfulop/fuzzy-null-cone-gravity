"""Compare P4 ladder counts with the builder's 3d6501b JSON (count level) and print control witnesses.

Stdlib only. Inputs: the P4 result JSON, and the builder JSONs extracted from commit 3d6501b.
"""
import json
import pathlib
import sys
from fractions import Fraction as F

P4 = pathlib.Path(sys.argv[1])
B_IG1 = pathlib.Path(sys.argv[2])
B_IG2 = pathlib.Path(sys.argv[3])

p4 = json.loads(P4.read_text(encoding="utf-8"))
b1 = json.loads(B_IG1.read_text(encoding="utf-8"))
b2 = json.loads(B_IG2.read_text(encoding="utf-8"))

print("builder ig1 ladder keys:", list(b1["ladder"].keys()))
print("builder ig2 ladder keys:", list(b2["ladder"].keys()))

by_value = {F(k): v for k, v in p4["ladder"].items()}
mismatch = 0
for name, bld, func in (("ig1", b1, "Q1"), ("ig2", b2, "Q2")):
    for bk, bv in bld["ladder"].items():
        pk = by_value.get(F(bk))
        if pk is None:
            print(f"{name}: builder c1={bk} has no P4 ladder entry")
            mismatch += 1
            continue
        recs = [r for r in pk["records"] if r["functional"] == func]
        p4_cert = sum(1 for r in recs if r["verdict"] == "CERTIFIED")
        ok = (p4_cert == bv["n_certified_positive"] == bv["n_spins"]
              and bv["failures"] == [] and bv["first_failure_l"] is None
              and len(recs) == bv["n_spins"])
        print(f"{name} c1={bk:>10}: builder cert={bv['n_certified_positive']}/{bv['n_spins']} "
              f"failures={bv['failures']} first_failure_l={bv['first_failure_l']} | "
              f"P4 cert={p4_cert}/{len(recs)} -> {'AGREE' if ok else 'DISAGREE'}")
        mismatch += 0 if ok else 1
print("count-level disagreements:", mismatch)

print("\n== CONTROL RECORDS (verdict, witness) ==")
for key in ("C2", "C3", "C4"):
    c = p4["controls"][key]
    for fn in ("Q1", "Q2"):
        r = c[fn]
        extra = ""
        for field in ("value_at_witness", "value_at_witness_upper_bound"):
            if field in r:
                val = F(r[field])
                extra = f"{field} sign={'neg' if val < 0 else ('zero' if val == 0 else 'pos')}"
        print(f"{key} {fn} l={r['l']} c1={r['c1']} verdict={r['verdict']} witness={r['witness']} {extra}")
print("C2 value Q1 at 13/512 sign:", "neg" if F(p4['controls']['C2']['value_Q1_at_13_512']) < 0 else "nonneg")
print("C2 value Q2 upper at 13/512 sign:", "neg" if F(p4['controls']['C2']['value_Q2_upper_at_13_512']) < 0 else "nonneg")
print("C5:", p4["controls"]["C5"]["negative_witness"], "witness in (1/2, 1]:",
      F(1, 2) < F(p4["controls"]["C5"]["negative_witness"]) <= 1)
