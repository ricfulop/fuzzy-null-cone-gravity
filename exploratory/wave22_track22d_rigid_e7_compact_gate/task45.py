"""Tasks 4 and 5 driver (exact): Z4 on the compact lift, exotics by Z4 block, triplets, mu window.

Inputs read read-only from the frozen 21C commit f82aad1 with `git show` (never merged):
  tier_a.json  (21C charge-lattice rows, classes)        task4.json (bulk slot multiplicities)
Writes task45.json.

Exotics. Every bulk slot k of an SM representation R carries n_k states R(b_k) and nbar_k
states Rbar(-b_k) (21C task4.json). A mass term R(b_k) Rbar(-b_l) is an SM singlet with total
weight b_k - b_l; its Z4 class is y . a(b_k - b_l) mod 4. With an exact Z4 the mass matrix is
block diagonal in the residue rho(k) = class(b_k - b_ref), so in block rho at least
|sum_k (n_k - nbar_k)| states are massless for every Z4-preserving background (the index of a
block is topological). The 56-curve MSSM chiral fields of the same representation are added
with their indices (21C chi56). A block imbalance beyond the MSSM content is a certified
massless exotic in the sense of rule V003 ('CERTIFIED_MASSLESS').
"""
from __future__ import annotations

import json
import subprocess
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))

import fluxdata as FD  # noqa: E402
import g003  # noqa: E402
import task3  # noqa: E402
import verdict  # noqa: E402
import z4  # noqa: E402

HERE = Path(__file__).resolve().parent
C21 = "f82aad1"
P21 = "exploratory/wave21_track21c_rigid_e7_proton_safety"
H = Fr(1, 2)
# 56-curve MSSM fields: representation key -> (b456, index) per copy (21C flux.py / chi56)
CURVE = {
    "(3,2)_1/6": lambda copy: [(z4.Q_B, 3)],
    "(3b,1)_-2/3": lambda copy: [(z4.UC_B, 3)],
    "(1,1)_1": lambda copy: [(z4.EC_B, 3)],
    "(3b,1)_1/3": lambda copy: [(z4.COPIES[copy], 3)],
    "(1,2)_-1/2": lambda copy: [(z4.COPIES[copy], 3)],
}
SU5_10 = ("(3,2)_1/6", "(3b,1)_-2/3", "(1,1)_1")
SU5_5B = ("(3b,1)_1/3", "(1,2)_-1/2")
# one-loop MSSM beta-function shifts of one chiral multiplet (b1 in GUT normalization)
DB = {"(3,2)_1/6": (Fr(1, 10), Fr(3, 2), Fr(1)), "(3b,1)_-2/3": (Fr(4, 5), 0, Fr(1, 2)),
      "(1,1)_1": (Fr(3, 5), 0, 0), "(3b,1)_1/3": (Fr(1, 5), 0, Fr(1, 2)), "(1,2)_-1/2": (Fr(3, 10), Fr(1, 2), 0)}


def git_json(path):
    out = subprocess.run(["git", "show", f"{C21}:{P21}/{path}"], cwd=HERE, check=True,
                         capture_output=True, text=True).stdout
    return json.loads(out)


def rep_key(p):
    return f"{p['rep']}_{p['Y']}"


def exotics(coset, y, order, slots):
    copy = FD.COSETS[coset]["copy"]
    by_rep = {}
    for p in slots:
        if p["n"] == 0 and p["nbar"] == 0:
            continue
        by_rep.setdefault(rep_key(p), []).append(p)
    out = {}
    for rep, ps in sorted(by_rep.items()):
        ref = ps[0]["b456"]

        def rho(b):
            a = z4.dynkin456(tuple(Fr(x) - Fr(r) for x, r in zip(b, ref)))
            assert a is not None, (rep, b, ref)
            return z4.class_of(y, order, a)

        blocks = {}
        rows = []
        for p in ps:
            r = rho(p["b456"])
            blk = blocks.setdefault(r, {"R": 0, "Rbar": 0, "bulk_index": 0, "curve_index": 0})
            blk["R"] += p["n"]
            blk["Rbar"] += p["nbar"]
            blk["bulk_index"] += p["n"] - p["nbar"]
            rows.append({"b456": p["b456"], "n": p["n"], "nbar": p["nbar"], "excess": p["n"] - p["nbar"], "block": r})
        curve = []
        for b, idx in CURVE.get(rep, lambda c: [])(copy):
            r = rho(b)
            blk = blocks.setdefault(r, {"R": 0, "Rbar": 0, "bulk_index": 0, "curve_index": 0})
            blk["curve_index"] += idx
            curve.append({"b456": [str(Fr(x)) for x in b], "index": idx, "block": r})
        cross = {}
        for p in ps:
            for q in ps:
                if p is not q:
                    a = z4.dynkin456(tuple(Fr(x) - Fr(r) for x, r in zip(p["b456"], q["b456"])))
                    cross[f"{p['b456']}x{q['b456']}"] = z4.class_of(y, order, a)
        total_index = sum(b["bulk_index"] + b["curve_index"] for b in blocks.values())
        protected = sum(abs(b["bulk_index"] + b["curve_index"]) for b in blocks.values())
        out[rep] = {"slots": rows, "curve": curve, "blocks": {str(k): v for k, v in sorted(blocks.items())},
                    "cross_slot_mass_classes": cross, "total_index": total_index,
                    "min_massless_with_exact_Z4": protected,
                    "certified_massless_exotics": protected - abs(total_index),
                    "same_slot_pairs_class": 0,
                    "liftable_by_class0_masses": sum(min(b["R"], b["Rbar"]) for b in blocks.values())}
    extra = {r: v["certified_massless_exotics"] for r, v in out.items()}
    # minimal protected exotic content in SU(5) language and its one-loop beta-function shifts
    db = [Fr(0)] * 3
    for r, k in extra.items():
        for t in range(3):
            db[t] += k * DB[r][t]
    complete = (len({extra.get(r, 0) for r in SU5_10}) == 1 and len({extra.get(r, 0) for r in SU5_5B}) == 1)
    return {"by_rep": out, "certified_massless_exotics_by_rep": extra,
            "certified_massless_exotics_total": sum(extra.values()),
            "protected_content_complete_su5": complete,
            "delta_b_protected": [str(x) for x in db],
            "delta_b1_minus_b2": str(db[0] - db[1]), "delta_b2_minus_b3": str(db[1] - db[2])}


def run(lifts=("L1+",)):
    t21 = git_json("tier_a.json")
    t4 = git_json("task4.json")
    g = g003.run()
    res = {"inputs": {"21C": C21, "files": ["tier_a.json", "task4.json"]}, "G003": g, "cosets": {}}
    for lift in lifts:
        Lf = task3.Lift(lift)
        for coset in ("P0", "B45", "C45"):
            th = z4.theta_all(Lf, coset)
            zz = z4.coset_z4(Lf, coset, th)
            fib = z4.theta_fibral(Lf, coset)
            key = f"{coset}@{lift}"
            entry = {"z4": zz, "fibral": {str(j): [str(x) for x in v] for j, v in fib.items()}}
            # comparison with 21C's lattice generators (sigma, E1, E2, F, sigma_A)
            rows21 = t21[coset]["theta_rows_456"]
            gens21 = [[rows21[i][a] for i in range(3)] for a in range(4)]
            gens21.append([-(4 * gens21[0][i] + 3 * gens21[1][i]) for i in range(3)])
            own = {d: zz["rows456"][d] for d in ("u6", "u4", "u5", "u3", "zA")}
            entry["matches_21C_generators"] = [own["u6"], own["u4"], own["u5"], own["u3"], own["zA"]] == gens21
            entry["smith_matches_21C"] = zz["smith"] == [1, 1, 4] if coset != "P0" else zz["smith"] == [1, 1, 6]
            order, y = zz["order"], zz["character"]
            # E_R (non-toric, over C_R): charge from C_R|Sigma pairings with (sigma, E1, E2, F)
            cr = g003.CURVES["C_R"]
            pair = [g003.dot(cr, nonambient_mark(n)) for n in FD.BASE_A]
            er = z4.theta_on_sigma(coset, pair)
            entry["E_R"] = {"pairings_sigma_E1_E2_F": pair, "theta": [str(x) for x in er],
                            "class": z4.class_of(y, order, [int(x) for x in er[3:6]]) if y else None}
            # fibral M5 charges (not 4d F-theory instantons: Martucci-Weigand 1507.06999 p. 4)
            entry["fibral_classes"] = {j: z4.class_of(y, order, [int(Fr(x)) for x in v[3:6]])
                                       if y and all(Fr(x).denominator == 1 for x in v[3:6]) else None
                                       for j, v in fib.items()}
            entry["z4_verdict"] = verdict.z4_verdict(zz["new_divisor_charges_zero"], g["G003_lift"], [], False)
            if y:
                entry["exotics"] = exotics(coset, y, order, t4["spectrum"][coset]["pairs"])
                if order == 4:
                    # an extra class-2 instanton charge reduces Z4 to Z2 = Z4/<2>: an operator of
                    # class 2 is then neutral, so RPV stays forbidden only if no RPV class is 2
                    entry["class2_charge_would_allow_RPV"] = all(zz["classes"][k] % 2 == 0 and zz["classes"][k] != 0
                                                                for k in z4.FORBIDDEN)
                entry["triplet_classes"] = {k: zz["classes"][k] for k in ("TuTd", "TuTdp", "TupTd", "TupTdp", "TuQQ", "TdQL")}
                entry["dim5_classes"] = {k: zz["classes"][k] for k in ("QQQL", "uude")}
            res["cosets"][key] = entry
    return res


def nonambient_mark(name):
    import nonambient
    return nonambient.MARK[name]


if __name__ == "__main__":
    out = run(tuple(sys.argv[1:]) or ("L1+",))
    (HERE / "task45.json").write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False, default=str) + "\n")
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk in ("z4_verdict", "matches_21C_generators", "smith_matches_21C")}
                      for k, v in out["cosets"].items()}, indent=1))
