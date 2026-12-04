"""Tasks 1-2 for every frozen candidate: topology, c1, equivariance, polystability point, anomaly, index.

Writes results/tasks12.json.  Polystability: all slopes mu(L_a) = kappa(t).k_a must vanish at a
Kahler class strictly inside the cone t > 0.  Frozen rule (DESIGN_GATE.md section 3): PASS needs
an exact rational point.  We also record, as amendment A01 (decisions.tsv), an exact algebraic
point in a real quadratic field whenever no rational point exists.
"""
from __future__ import annotations

import json
import os
import sys
from fractions import Fraction

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import sympy as sp  # noqa: E402

from candidates import AGLP_7862_Z2Z2, BCL_V0  # noqa: E402
from geometry import ch2_vector, cicy_topology, cubic, dijk_full, index_line, slope_vector  # noqa: E402

DIMS = (1, 1, 1, 1)
CONF = [(2, 2, 2, 2)]
ORDER = 4


def topology():
    top = cicy_topology(DIMS, CONF)
    dfull = dijk_full(top["d"], 4)
    # downstairs: h11 = 4 (all J_i invariant); chi/|Gamma|; h21 from chi and from invariant count
    chi_down = top["euler"] // ORDER
    h11_down = 4
    h21_down = h11_down - chi_down // 2
    return top, dfull, {"chi_up": top["euler"], "h11_up": 4, "h21_up": 4 - top["euler"] // 2,
                        "chi_down": chi_down, "h11_down": h11_down, "h21_down": h21_down,
                        "invariant_quartic_space_dim": 21,
                        "h21_down_from_invariant_count": 21 - 1}


def polystability(dfull, ks):
    K = sp.Matrix([list(k) for k in ks])
    null = K.nullspace()
    out = {"rank_K": int(K.rank()), "slope_space_dim": len(null)}
    one = [Fraction(1)] * 4
    kap = slope_vector(dfull, one)
    if all(sum(a * b for a, b in zip(kap, k)) == 0 for k in ks):
        out.update({"status": "PASS", "t_rational": [1, 1, 1, 1], "slopes": [0] * len(ks)})
        return out
    # solve kappa(t) = n for every normalized null direction n (dim 1 case) over QQbar
    t = sp.symbols("t1:5", positive=True)
    kappa = [sum(dfull[i][j][l] * t[j] * t[l] for j in range(4) for l in range(4)) for i in range(4)]
    if len(null) != 1:
        out.update({"status": "OPEN", "note": "slope space dimension != 1 and t=(1,1,1,1) fails"})
        return out
    n = list(null[0])
    sols = []
    for sign in (1, -1):
        lam = sp.symbols("lam", positive=True)
        eqs = [sp.expand(kappa[i] - lam * sign * n[i]) for i in range(4)] + [t[0] - 1]
        try:
            res = sp.solve(eqs, list(t) + [lam], dict=True)
        except NotImplementedError:
            res = []
        for r in res:
            vals = [sp.nsimplify(sp.simplify(r[x])) for x in t]
            if all(v.is_real and v > 0 for v in vals):
                sols.append(vals)
    rational = [v for v in sols if all(x.is_rational for x in v)]
    if rational:
        tv = rational[0]
        out.update({"status": "PASS", "t_rational": [str(x) for x in tv]})
        return out
    if sols:
        tv = sols[0]
        # verify exactly in the algebraic field
        kap_ex = [sp.simplify(sum(dfull[i][j][l] * tv[j] * tv[l] for j in range(4) for l in range(4)))
                  for i in range(4)]
        slopes = [sp.simplify(sum(kap_ex[i] * k[i] for i in range(4))) for k in ks]
        out.update({"status": "OPEN", "frozen_rule_note": "no rational interior point exists",
                    "t_algebraic": [str(x) for x in tv],
                    "algebraic_slopes_exactly_zero": all(s == 0 for s in slopes),
                    "algebraic_point_positive": all(x > 0 for x in tv),
                    "amendment_A01_status": "PASS" if all(s == 0 for s in slopes) else "FAIL"})
        return out
    out.update({"status": "FAIL", "note": "no positive real solution"})
    return out


def bundle_checks(dfull, c2, ks):
    c1 = [sum(k[i] for k in ks) for i in range(4)]
    d4 = all(sum(k) % 2 == 0 for k in ks)
    ch2 = ch2_vector(dfull, ks)
    c2V = [-x for x in ch2]  # c1 = 0
    diff = [Fraction(c2[i]) - c2V[i] for i in range(4)]
    ind = sum(index_line(dfull, c2, k) for k in ks)
    ind_each = [index_line(dfull, c2, k) for k in ks]
    ch3 = sum(Fraction(cubic(dfull, k, k, k), 6) for k in ks)
    return {
        "c1": c1, "c1_zero": all(x == 0 for x in c1),
        "equivariant_D4": d4,
        "c2V": [str(x) for x in c2V],
        "c2TX_minus_c2V": [str(x) for x in diff],
        "anomaly_status": "PASS" if all(x >= 0 for x in diff) else "FAIL",
        "index": str(ind), "index_each": [str(x) for x in ind_each],
        "index_status": "PASS" if ind == -3 * ORDER else "FAIL",
        "ch3": str(ch3),
    }


def main():
    top, dfull, hodge = topology()
    models = dict(AGLP_7862_Z2Z2)
    models["bcl_v0"] = BCL_V0
    res = {"topology": {"d_ijk_distinct": dfull[0][1][2], "d_iij": dfull[0][0][1], "d_iii": dfull[0][0][0],
                        "c2TX": top["c2"], "c1_zero": bool(top["c1_zero"]), **hodge},
           "models": {}}
    for name, ks in models.items():
        r = bundle_checks(dfull, top["c2"], ks)
        r["polystability"] = polystability(dfull, ks)
        res["models"][name] = r
    path = os.path.join(HERE, "results", "tasks12.json")
    with open(path, "w") as fh:
        json.dump(res, fh, indent=1, sort_keys=True, allow_nan=False)
    print(json.dumps(res["topology"], sort_keys=True))
    for name, r in res["models"].items():
        print(name, r["c1_zero"], r["equivariant_D4"], r["anomaly_status"], r["c2V"], r["index_status"],
              r["polystability"]["status"], r["polystability"].get("t_rational") or r["polystability"].get("t_algebraic"))


if __name__ == "__main__":
    main()
