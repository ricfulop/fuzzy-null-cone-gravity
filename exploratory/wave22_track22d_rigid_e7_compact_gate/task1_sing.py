"""Task 1, Groebner part (run under passagemath-singular 10.8.15; see reproduce.py).

Lemma (fibre-linear hypersurface). X is the P1-bundle over A with fibre coordinates (zA, wA)
and B = {zA P + wA Q = 0}. Over a point a of A with (P(a), Q(a)) != (0, 0) the fibre of B is a
single point at which dB/dzA = P(a) or dB/dwA = Q(a) is non-zero, so B is smooth there. Over a
point with P(a) = Q(a) = 0 the whole fibre lies in B and (a, [z : w]) is singular iff
z dP(a) + w dQ(a) = 0 in T*_a A. With P = u6^3 u4^2 R:
  * if {Q = 0} = Sigma is smooth (dQ != 0 on it), then over a in {u6 = 0} or {u4 = 0}
    (where dP(a) = 0) the singular point is exactly w = 0, giving Gamma3 and Gamma2 in
    {wA = 0};
  * if C_R = {R = Q = 0} is a smooth curve, then over a in C_R with u6 u4 (a) != 0 the
    covectors dP(a) = u6^3 u4^2 dR(a) and dQ(a) are independent, so there is no singular point.
Hence Sing(B) = Gamma3 u Gamma2 set-theoretically, both inside {wA = 0}, which is disjoint
from {zA = 0} in X. Route T1a checks the two hypotheses and the special points exactly over Q
on the ten charts of A. Route T1b recomputes Sing(B) on all twenty charts of X over
GF(32003) as corroboration (its emptiness statements, such as Sing(B) n {zA = 0} = empty, are
rigorous for the integer member because the singular scheme is proper over Z_(p)).
The conic and the four points of Sigma -> dP2 are checked over Q on the five dP2 charts.
Writes task1_sing.json.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from sage.all__sagemath_singular import GF, QQ, PolynomialRing, ideal, matrix  # noqa: E402

import base  # noqa: E402
import members  # noqa: E402
import task1_lin  # noqa: E402

SEED = 22041
PRIME = 32003


def chart_poly(R, terms, names, chart):
    gens = dict(zip(chart, R.gens()))
    out = R(0)
    for c, e in terms:
        mon = R(c)
        for n, k in zip(names, e):
            if k and n in gens:
                mon *= gens[n] ** k
        out += mon
    return out


def residual_terms(Pt):
    a_names = members.A_NAMES
    i4, i6 = a_names.index("u4"), a_names.index("u6")
    Rt = []
    for c, e in Pt:
        e = list(e)
        e[i4] -= 2
        e[i6] -= 3
        assert min(e) >= 0
        Rt.append((c, tuple(e)))
    return Rt


def empty(I):
    return I.dimension() < 0


def is_reduced_0dim(I):
    """For a zero-dimensional ideal: I equals its radical (all points have multiplicity 1)."""
    if I.dimension() < 0:
        return True, 0
    assert I.dimension() == 0
    return bool(I == I.radical()), int(I.vector_space_dimension())


def route_a(mem, K):
    """Exact checks on the ten charts of A (three variables each)."""
    fx = base.fan_x()
    Pt, Qt = members.split_B(mem["B"], fx)
    Rt = residual_terms(Pt)
    a_names = members.A_NAMES
    fa = task1_lin.fan_a()
    charts = []
    for cone in fa.cones:
        chart = [fa.names[i] for i in sorted(cone)]
        R = PolynomialRing(K, chart, order="degrevlex")
        g = dict(zip(chart, R.gens()))
        one = R(1)
        Q = chart_poly(R, Qt, a_names, chart)
        Rr = chart_poly(R, Rt, a_names, chart)
        P = chart_poly(R, Pt, a_names, chart)
        u6, u4 = g.get("u6", one), g.get("u4", one)
        assert P == u6 ** 3 * u4 ** 2 * Rr
        v = R.gens()

        def jac_minors(*fs):
            return matrix(R, [[f.derivative(x) for x in v] for f in fs]).minors(len(fs))

        sigma_smooth = empty(ideal([Q] + jac_minors(Q)))
        cr_smooth = empty(ideal([Rr, Q] + jac_minors(Rr, Q)))
        g3_smooth = empty(ideal([u6, Q] + jac_minors(u6, Q)))
        g2_smooth = empty(ideal([u4, Q] + jac_minors(u4, Q)))
        pts = {}
        for key, gens in (("Gamma3_n_Gamma2", [u6, u4, Q]), ("Gamma3_n_CR", [u6, Rr, Q]),
                          ("Gamma2_n_CR", [u4, Rr, Q])):
            red, n = is_reduced_0dim(ideal(gens))
            pts[key] = {"reduced": red, "length_in_chart": n}
        charts.append({"chart": chart, "Sigma_smooth": bool(sigma_smooth), "C_R_smooth": bool(cr_smooth),
                       "Gamma3_smooth": bool(g3_smooth), "Gamma2_smooth": bool(g2_smooth), "points": pts})
    return charts


def route_b(mem, K):
    """Sing(B) on every chart of X: equal to Gamma3 u Gamma2 (saturation test) and empty on
    {zA = 0}; the exact identity B = zA u6^3 u4^2 R + wA Q is asserted on every chart."""
    fx = base.fan_x()
    names = fx.names
    Pt, Qt = members.split_B(mem["B"], fx)
    Rt = residual_terms(Pt)
    a_names = members.A_NAMES
    out = []
    for cone in fx.cones:
        chart = [names[i] for i in sorted(cone)]
        R = PolynomialRing(K, chart, order="degrevlex")
        g = dict(zip(chart, R.gens()))
        one = R(1)
        B = chart_poly(R, mem["B"], names, chart)
        Q = chart_poly(R, Qt, a_names, chart)
        Rr = chart_poly(R, Rt, a_names, chart)
        wA, u6, u4, zA = (g.get(n, one) for n in ("wA", "u6", "u4", "zA"))
        assert B == zA * u6 ** 3 * u4 ** 2 * Rr + wA * Q
        sing = ideal([B] + [B.derivative(x) for x in R.gens()])
        gam3, gam2 = ideal([wA, u6, Q]), ideal([wA, u4, Q])
        in_g = empty(sing.saturation(gam3 * gam2)[0])
        g_in = all(f.reduce(gam3.groebner_basis()) == 0 and f.reduce(gam2.groebner_basis()) == 0
                   for f in sing.gens())
        avoid_z = empty(sing + ideal([zA])) if "zA" in chart else True
        out.append({"chart": chart, "sing_dim": int(sing.dimension()),
                    "sing_equals_Gamma3_u_Gamma2": bool(in_g and g_in), "sing_avoids_zA": bool(avoid_z)})
    return out


def dp2_checks(mem, K):
    fx = base.fan_x()
    _, Qt = members.split_B(mem["B"], fx)
    a_names = members.A_NAMES
    i6, i7 = a_names.index("u6"), a_names.index("u7")
    beta_t = [(c, e[:5]) for c, e in Qt if e[i6] == 0]
    alpha_t = [(c, e[:5]) for c, e in Qt if e[i6] == 1]
    assert all(e[i7] == 1 for c, e in Qt if e[i6] == 0)
    assert len(beta_t) + len(alpha_t) == len(Qt)
    fd = task1_lin.fan_dp2()
    out = []
    for cone in fd.cones:
        chart = [fd.names[i] for i in sorted(cone)]
        R = PolynomialRing(K, chart, order="degrevlex")
        g = dict(zip(chart, R.gens()))
        al = chart_poly(R, alpha_t, fd.names, chart)
        be = chart_poly(R, beta_t, fd.names, chart)
        I = ideal([al, be])
        conic_smooth = empty(ideal([be] + [be.derivative(x) for x in R.gens()]))
        red, n = is_reduced_0dim(I)
        off_e = all(empty(I + ideal([g[k]])) for k in ("u4", "u5") if k in g)
        out.append({"chart": chart, "conic_smooth": bool(conic_smooth), "alpha_beta_reduced": bool(red),
                    "n_points_in_chart": n, "avoid_e1_e2": bool(off_e)})
    return out


def main(seed=SEED):
    t0 = time.process_time()
    fx = base.fan_x()
    mem = members.random_member(seed, fx)
    a = route_a(mem, QQ)
    ta = time.process_time() - t0
    d = dp2_checks(mem, QQ)
    b = route_b(mem, GF(PRIME))
    res = {
        "seed": seed, "route_T1a_field": "QQ", "route_T1b_field": f"GF({PRIME})",
        "A_charts": a, "X_charts": b, "dP2_charts": d,
        "Sigma_smooth": all(c["Sigma_smooth"] for c in a),
        "C_R_smooth": all(c["C_R_smooth"] for c in a),
        "Gamma3_Gamma2_smooth_curves": all(c["Gamma3_smooth"] and c["Gamma2_smooth"] for c in a),
        "special_points_reduced": all(p["reduced"] for c in a for p in c["points"].values()),
        "max_points_in_one_A_chart": {k: max(c["points"][k]["length_in_chart"] for c in a)
                                      for k in a[0]["points"]},
        "lemma_hypotheses_hold": all(c["Sigma_smooth"] and c["C_R_smooth"] for c in a),
        "T1b_all_charts_sing_equals_Gammas": all(c["sing_equals_Gamma3_u_Gamma2"] for c in b),
        "T1b_sing_avoids_zA": all(c["sing_avoids_zA"] for c in b),
        "conic_smooth": all(c["conic_smooth"] for c in d),
        "four_points_reduced_off_e1_e2": all(c["alpha_beta_reduced"] and c["avoid_e1_e2"] for c in d),
        "max_points_in_one_dP2_chart": max(c["n_points_in_chart"] for c in d),
        "cpu_seconds_T1a": round(ta, 1),
        "cpu_seconds_total": round(time.process_time() - t0, 1),
    }
    return res


if __name__ == "__main__":
    seeds = [int(s) for s in sys.argv[1:]] or [SEED]
    allres = {str(s): main(s) for s in seeds}
    (HERE / "task1_sing.json").write_text(json.dumps(allres, indent=1, sort_keys=True, allow_nan=False) + "\n")
    for s, r in allres.items():
        print(s, json.dumps({k: v for k, v in r.items() if not k.endswith("charts")}, indent=1))
