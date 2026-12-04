"""Task 1, Groebner part (run under passagemath-singular 10.8.15; see reproduce.py).

For the seeded integer member, over Q on every affine chart of X:
  * Sing(B) equals Gamma3 u Gamma2 set-theoretically (radical comparison), with
    Gamma3 = {wA = u6 = Q = 0}, Gamma2 = {wA = u4 = Q = 0};
  * Gamma3 and Gamma2 are smooth curves, R does not vanish identically on them;
  * the singular locus avoids zA = 0 (hence Sigma and the seven Appendix B centres);
  * Sigma ~ {Q = 0} in A: the conic beta = 0 is smooth, alpha = beta = 0 is four reduced points
    away from e1 = {u4 = 0} and e2 = {u5 = 0}.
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

from sage.all__sagemath_singular import PolynomialRing, QQ, GF, ideal, matrix  # noqa: E402

import base  # noqa: E402
import members  # noqa: E402
import task1_lin  # noqa: E402

SEED = 22041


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


def sing_in_gammas(sing, gam3, gam2, R):
    """V(sing) subset V(gam3) u V(gam2) iff the saturation sing : (gam3*gam2)^infinity is (1)."""
    sat = sing.saturation(gam3 * gam2)[0]
    return sat.dimension() < 0


def gammas_in_sing(sing, gam3, gam2):
    """V(gam_i) subset V(sing): every generator of sing lies in gam_i (prime-free test by
    reduction; gam_i contains sing as ideals)."""
    return all(f.reduce(gam3.groebner_basis()) == 0 and f.reduce(gam2.groebner_basis()) == 0
               for f in sing.gens())


def main(seed=SEED, field="QQ"):
    t0 = time.time()
    fx = base.fan_x()
    mem = members.random_member(seed, fx)
    names = fx.names
    K = QQ if field == "QQ" else GF(32003)
    Pt, Qt = members.split_B(mem["B"], fx)
    a_names = members.A_NAMES
    i4, i6 = a_names.index("u4"), a_names.index("u6")
    Rt = []
    for c, e in Pt:
        e = list(e)
        e[i4] -= 2
        e[i6] -= 3
        assert min(e) >= 0
        Rt.append((c, tuple(e)))
    charts = []
    for cone in fx.cones:
        chart = [names[i] for i in sorted(cone)]
        R = PolynomialRing(K, chart, order="degrevlex")
        B = chart_poly(R, mem["B"], names, chart)
        Q = chart_poly(R, Qt, a_names, chart)
        Rr = chart_poly(R, Rt, a_names, chart)
        P = chart_poly(R, Pt, a_names, chart)
        g = dict(zip(chart, R.gens()))
        one = R(1)
        wA, u6, u4, zA = (g.get(n, one) for n in ("wA", "u6", "u4", "zA"))
        # exact identity B = zA * u6^3 u4^2 R + wA * Q
        assert B == zA * u6 ** 3 * u4 ** 2 * Rr + wA * Q
        assert P == u6 ** 3 * u4 ** 2 * Rr
        sing = ideal([B] + [B.derivative(v) for v in R.gens()])
        gam3 = ideal([wA, u6, Q])
        gam2 = ideal([wA, u4, Q])
        eq = sing_in_gammas(sing, gam3, gam2, R) and gammas_in_sing(sing, gam3, gam2)
        dimsing = sing.dimension()
        avoid_z = (sing + ideal([zA])).dimension() < 0 if "zA" in chart else True
        print(chart, "sing", eq, int(dimsing), round(time.time() - t0, 1), flush=True)
        # smoothness of the curves inside A (the A-coordinates of the chart)
        acoords = [v for n, v in g.items() if n in a_names]
        def smooth_curve(f1, f2):
            jac = matrix(R, [[f.derivative(v) for v in acoords] for f in (f1, f2)])
            mins = jac.minors(2)
            return (ideal([f1, f2] + mins)).dimension() < 0
        s3 = smooth_curve(u6, Q)
        s2 = smooth_curve(u4, Q)
        r3 = (ideal([u6, Q, Rr]) + ideal([wA])).dimension() <= 0
        r2 = (ideal([u4, Q, Rr]) + ideal([wA])).dimension() <= 0
        charts.append({"chart": chart, "sing_dim": int(dimsing), "sing_equals_Gamma3_u_Gamma2": bool(eq),
                       "sing_avoids_zA": bool(avoid_z), "Gamma3_smooth": bool(s3), "Gamma2_smooth": bool(s2),
                       "R_finite_on_Gamma3": bool(r3), "R_finite_on_Gamma2": bool(r2)})
    # Sigma ~ {Q = 0} in A: alpha, beta on dP2
    fd = task1_lin.fan_dp2()
    dnames = fd.names
    i7 = a_names.index("u7")
    beta_t = [(c, e[:5]) for c, e in Qt if e[i6] == 0]
    alpha_t = [(c, e[:5]) for c, e in Qt if e[i6] == 1]
    assert all(e[i7] == 1 for c, e in Qt if e[i6] == 0)
    dp = []
    total_points = 0
    for cone in fd.cones:
        chart = [dnames[i] for i in sorted(cone)]
        R = PolynomialRing(K, chart, order="degrevlex")
        al = chart_poly(R, alpha_t, dnames, chart)
        be = chart_poly(R, beta_t, dnames, chart)
        g = dict(zip(chart, R.gens()))
        I = ideal([al, be])
        conic_smooth = ideal([be, be.derivative(R.gens()[0]), be.derivative(R.gens()[1])]).dimension() < 0
        reduced = I == I.radical() if I.dimension() == 0 else (I.dimension() < 0)
        on_e = []
        for n in ("u4", "u5"):
            if n in g:
                on_e.append((I + ideal([g[n]])).dimension() < 0)
        dp.append({"chart": chart, "conic_smooth": bool(conic_smooth), "alpha_beta_reduced": bool(reduced),
                   "avoid_e1_e2": bool(all(on_e)), "n_points": int(I.vector_space_dimension()) if I.dimension() == 0 else 0})
    # torus chart count: alpha . beta = 4 total; all four points lie in the open torus of dP2?
    Rt2 = PolynomialRing(K, ["a", "b"], order="degrevlex")
    out = {"seed": seed, "field": field, "charts": charts, "dP2_charts": dp,
           "all_charts_sing_equals_Gammas": all(c["sing_equals_Gamma3_u_Gamma2"] for c in charts),
           "all_charts_sing_avoids_zA": all(c["sing_avoids_zA"] for c in charts),
           "Gamma_curves_smooth": all(c["Gamma3_smooth"] and c["Gamma2_smooth"] for c in charts),
           "R_not_identically_zero_on_Gammas": all(c["R_finite_on_Gamma3"] and c["R_finite_on_Gamma2"] for c in charts),
           "conic_smooth": all(d["conic_smooth"] for d in dp),
           "four_points_reduced_off_e1_e2": all(d["alpha_beta_reduced"] and d["avoid_e1_e2"] for d in dp),
           "max_points_in_one_chart": max(d["n_points"] for d in dp),
           "cpu_seconds": round(time.process_time(), 1)}
    return out


if __name__ == "__main__":
    res = main()
    (HERE / "task1_sing.json").write_text(json.dumps(res, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps({k: v for k, v in res.items() if k not in ("charts", "dP2_charts")}, indent=1))
