"""X-A4b-M1 P3: term-by-term audit of the spin-curvature cross terms and the xi_H-independence of beta_W.

The target (1d3ac89, m1_w_and_dh_derivation.py) prints an itemised closed-form decomposition of the 360 a6
O(e^2) rows for the Dirac and W vector operators. Here every Vassilevich (4.29) term is evaluated separately
from the P5 field data (own conventions, which differ from the target's by a transposition that leaves each
trace invariant) on random algebraic curvatures and fitted on (RF2, RicFF, RiemFF_std); the derivative bucket
(4 dim - 30 c_E) 2K is fitted the same way. The fitted items are compared with the target's printed items.
beta = coefficient of C F F = coefficient of RiemFF_std (R F F = C F F + 2 RicFF - R F^2/3 leaves it unchanged).
xi_H: the only xi-dependent quantity is the Goldstone E = -xi_H R, which reaches O(e^2 F^2) only through
30 tr(E Omega^2) = 30 xi_H e^2 R F^2, so beta_W, RicFF and divF2 are xi_H-independent; checked by fit.
"""
import json
import os
import random

import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import p5_a6_engine as eng  # noqa: E402
N = eng.N
KEYS = ("RF2", "RicFF", "RiemFF_std")

TARGET_ITEMS = {
    "vector": {"Om3": (0, 0, 0), "E3": (0, -720, 0), "EOm2": (30, 0, 120), "RE2": (120, 0, 0),
               "curvOm2": (-20, 16, -24), "deriv": (0, 208, -104)},
    "dirac": {"Om3": (0, 0, 0), "E3": (-90, 0, 0), "EOm2": (30, 0, 60), "RE2": (60, 0, 0),
              "curvOm2": (-20, 16, -24), "deriv": (0, 88, -44)},
}
TARGET_DIVF2 = {"vector": -216, "dirac": -96}


def items(name, R, F, s, c_sp, e, xi):
    ric, Rs, inv = eng.invariants(R, F)
    dim, E, Om, EF = eng.field_data(name, R, F, ric, Rs, s, c_sp, e, xi)
    tr = lambda M: M.trace()
    rng4 = range(N)
    Om2 = sum((Om[i][j] * Om[i][j] for i in rng4 for j in rng4), sp.zeros(dim))
    t = {
        "Om3": -12 * sum((tr(Om[i][j] * Om[j][k] * Om[k][i]) for i in rng4 for j in rng4 for k in rng4), 0),
        "E3": 60 * tr(E * E * E),
        "EOm2": 30 * tr(E * Om2),
        "RE2": 30 * Rs * tr(E * E),
        "curvOm2": (-6 * sum((R[i][j][k][n] * tr(Om[i][j] * Om[k][n]) for i in rng4 for j in rng4 for k in rng4
                              for n in rng4 if R[i][j][k][n] != 0), 0)
                    - 4 * sum((ric[j][k] * tr(Om[j][n] * Om[k][n]) for j in rng4 for k in rng4 for n in rng4), 0)
                    + 5 * Rs * tr(Om2)),
    }
    t = {k: sp.expand(sp.expand(v).coeff(e, 2)) for k, v in t.items()}
    FF = sum(F[i, j] ** 2 for i in rng4 for j in rng4)
    cE = sp.nsimplify(sp.expand(tr(EF * EF)).coeff(e, 2) / FF)
    K = sum(F[i, j] * (s * R[j][a][k][i] * F[a, k] + s * R[k][a][k][i] * F[j, a])
            for i in rng4 for j in rng4 for k in rng4 for a in rng4)
    t["deriv"] = sp.expand((4 * dim - 30 * cE) * 2 * K)
    return inv, t, (4 * dim - 30 * cE) * 2 - 2 * dim


def fit_items(name, samples, s, c_sp, e, xi):
    A, B, C = sp.symbols("A B C")
    per = {}
    data = [items(name, R, F, s, c_sp, e, xi) for R, F in samples]
    for key in data[0][1]:
        eqs = [sp.expand(t[key] - (A * inv["RF2"] + B * inv["RicFF"] + C * inv["RiemFF_std"])) for inv, t, _ in data]
        sol = sp.solve(eqs[:3], [A, B, C], dict=True)[0]
        assert all(sp.expand(q.subs(sol)) == 0 for q in eqs), (name, key)
        per[key] = tuple(sp.expand(sol[x]) for x in (A, B, C))
    ys = {y for _, _, y in data}
    assert len(ys) == 1
    return per, ys.pop()


def run(seed=4242, nsamp=5, target_items=None):
    target_items = target_items or TARGET_ITEMS
    s, c_sp = eng.conventions()
    rng = random.Random(seed)
    samples = [eng.sample(rng) for _ in range(nsamp)]
    e, xi = sp.symbols("e xi")
    out = {"items": {}, "items_match_target": {}, "divF2": {}}
    totals = {}
    for name in ("vector", "dirac", "scalar", "ghost"):
        per, yc = fit_items(name, samples, s, c_sp, e, xi)
        out["items"][name] = {k: [str(x) for x in v] for k, v in per.items()}
        totals[name] = [sp.expand(sum(v[i] for v in per.values())) for i in range(3)] + [yc]
        out["divF2"][name] = str(yc)
        if name in target_items:
            out["items_match_target"][name] = {k: tuple(sp.Integer(x) for x in target_items[name][k]) == per[k]
                                               for k in target_items[name]}
            out["items_match_target"][name]["divF2"] = yc == TARGET_DIVF2[name]
    xiH = sp.Symbol("xi_H")
    w = [sp.expand((totals["vector"][i] + totals["scalar"][i] - 2 * totals["ghost"][i]).subs(xi, xiH))
         for i in range(4)]
    out["w_raw_360a6_RF2_RicFF_RiemFF_divF2"] = [str(x) for x in w]
    out["xi_enters_scalar_only_via_EOm2"] = all(
        sp.diff(sp.sympify(c), xi) == 0 for k, v in out["items"]["scalar"].items() if k != "EOm2" for c in v)
    out["scalar_EOm2_xi_part"] = str(sp.diff(sp.sympify(out["items"]["scalar"]["EOm2"][0]), xi))
    beta = {"complex_scalar": sp.Rational(-1, 1440) * totals["scalar"][2].subs(xi, 0),
            "dirac": sp.Rational(1, 2880) * totals["dirac"][2],
            "w_boson": sp.Rational(-1, 1440) * w[2]}
    out["beta_weyl_L_E_alpha_over_pi_m2"] = {k: str(v) for k, v in beta.items()}
    out["beta_W_xi_H_independent"] = sp.diff(w[2], xiH) == 0 and all(sp.diff(w[i], xiH) == 0 for i in (1, 3))
    out["spin_rule_(-1)^2s(2s+1)/720"] = (beta["complex_scalar"] == sp.Rational(1, 720)
                                          and beta["dirac"] == sp.Rational(-2, 720)
                                          and beta["w_boson"] == sp.Rational(3, 720))
    out["vector_spin_curvature_cross_terms"] = {
        "E3_3x(-Ric)(E_F)^2": out["items"]["vector"]["E3"],
        "EOm2_(RF2 from -Ric Om_F^2; RiemFF_std from E_F Om_F Om_grav)": out["items"]["vector"]["EOm2"],
        "deriv_minus30cE_part": [str(sp.Rational(-30 * 4 * 2, (4 * 4 - 30 * 4) * 2) * sp.sympify(x))
                                 for x in out["items"]["vector"]["deriv"]]}
    ok = (all(all(v.values()) for v in out["items_match_target"].values()) and out["xi_enters_scalar_only_via_EOm2"]
          and out["scalar_EOm2_xi_part"] == "30" and out["beta_W_xi_H_independent"]
          and out["spin_rule_(-1)^2s(2s+1)/720"]
          and w == [30 * xiH + 135, -492, -6, -222])
    out["grade"] = "VERIFIED_PASS" if ok else "MAJOR_DEFECT"
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
