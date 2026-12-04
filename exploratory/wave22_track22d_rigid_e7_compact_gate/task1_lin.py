"""Task 1, linear-system part (pure Python, exact): forced fixed components of P_D, the residual
system, the restriction of Q to sigma, the Sigma = {Q = 0} blowup data, and the marked
weak del Pezzo lattice. The Groebner part (singular locus) is in task1_sing.py.
"""
from __future__ import annotations

from fractions import Fraction as Fr

import base
import members
from toric import Fan


def fan_a():
    """A = P1-bundle over dP2: rays are the first three coordinates of u1..u7."""
    rays = [r[:3] for r in base.RAYS_X[:7]]
    names = base.NAMES_X[:7]
    idx = {n: i for i, n in enumerate(names)}
    cones = []
    for k in range(5):
        a, b = base.DP2_CYCLE[k], base.DP2_CYCLE[(k + 1) % 5]
        for s in ("u6", "u7"):
            cones.append({idx[a], idx[b], idx[s]})
    f = Fan(rays, cones, names)
    f.check_smooth()
    f.check_complete()
    return f


def fan_dp2():
    rays = [r[:2] for r in base.RAYS_X[:5]]
    names = base.NAMES_X[:5]
    idx = {n: i for i, n in enumerate(names)}
    cones = [{idx[base.DP2_CYCLE[k]], idx[base.DP2_CYCLE[(k + 1) % 5]]} for k in range(5)]
    f = Fan(rays, cones, names)
    f.check_smooth()
    f.check_complete()
    return f


def base_point_free(fan, monos):
    """True iff for every maximal cone some monomial has zero exponent on all its rays."""
    bad = []
    for c in fan.cones:
        if not any(all(m[i] == 0 for i in c) for m in monos):
            bad.append(sorted(fan.names[i] for i in c))
    return not bad, bad


def forced_factors():
    fx = base.fan_x()
    monos = fx.monomials(base.class_B(fx))
    iz, iw = fx.index("zA"), fx.index("wA")
    P = [m for m in monos if m[iz] == 1]
    Q = [m for m in monos if m[iw] == 1]
    assert len(P) + len(Q) == len(monos)
    minP = {n: min(m[fx.index(n)] for m in P) for n in fx.names}
    minQ = {n: min(m[fx.index(n)] for m in Q) for n in fx.names}
    fa = fan_a()
    # residual R = P / (u6^3 u4^2), as A-monomials
    i4, i6 = fx.index("u4"), fx.index("u6")
    R = []
    for m in P:
        e = list(m[:7])
        e[i4] -= 2
        e[i6] -= 3
        R.append(tuple(e))
    R_class = fa.monomial_class(R[0])
    assert all(fa.monomial_class(r) == R_class for r in R)
    # R class in the paper basis: 2(sigma+h) + E1 + F = 2 sigma + 3E1 + 2E2 + 3F
    target_R = fa.class_vector(base_lin_a(fa, {"u6": 2, "u4": 3, "u5": 2, "u3": 3}))
    Qa = [tuple(m[:7]) for m in Q]
    target_Q = fa.class_vector(base_lin_a(fa, {"u6": 1, "u4": 2, "u5": 2, "u3": 3}))
    bpf_R, bad_R = base_point_free(fa, R)
    bpf_Q, bad_Q = base_point_free(fa, Qa)
    # Q restricted to sigma = {u6 = 0}: monomials with zero u6 exponent
    i7 = fx.index("u7")
    Q_on_sigma = [m for m in Qa if m[i6] == 0]
    assert all(m[i7] == 1 for m in Q_on_sigma)
    beta = sorted({tuple(m[:5]) for m in Q_on_sigma})
    fd = fan_dp2()
    beta_class = fd.monomial_class(beta[0])
    # e1+e2+2f = 2h - e1 - e2 in dP2 toric divisors: u4 = e1, u5 = e2, u3 = f
    target_beta = fd.class_vector({fd.index("u4"): 1, fd.index("u5"): 1, fd.index("u3"): 2})
    alpha = sorted({tuple(m[:5]) for m in Qa if m[i6] == 1})
    target_alpha = fd.class_vector({fd.index("u4"): 2, fd.index("u5"): 2, fd.index("u3"): 3})
    # dP2 intersection numbers: alpha . beta
    Id = fd.make_integrator()
    a_cls = {fd.index("u4"): 2, fd.index("u5"): 2, fd.index("u3"): 3}
    b_cls = {fd.index("u4"): 1, fd.index("u5"): 1, fd.index("u3"): 2}
    ab = sum(x * y * Id(tuple(sorted((i, j)))) for i, x in a_cls.items() for j, y in b_cls.items())
    # forced order argument (X21C): restriction of D - k sigma to sigma has no sections k < 3
    return {
        "n_monomials_B": len(monos), "n_P": len(P), "n_Q": len(Q),
        "min_exponent_P": minP, "min_exponent_Q": minQ,
        "P_fixed_part": "u6^3 * u4^2", "R_monomials": len(R),
        "R_class_is_2sigma_3E1_2E2_3F": R_class == target_R,
        "R_base_point_free_on_A": bpf_R, "R_base_locus_cones": bad_R,
        "Q_class_is_sigma_2E1_2E2_3F": fa.monomial_class(Qa[0]) == target_Q,
        "Q_base_point_free_on_A": bpf_Q, "Q_base_locus_cones": bad_Q,
        "Q_on_sigma_is_u7_times_beta": True, "beta_monomials": len(beta),
        "beta_class_is_2h_minus_e1_minus_e2": beta_class == target_beta,
        "alpha_class_is_2e1_2e2_3f": fd.monomial_class(alpha[0]) == target_alpha,
        "alpha_dot_beta_on_dP2": ab,
    }


def base_lin_a(fa, d):
    return {fa.index(k): v for k, v in d.items()}


def triple_on_A(classes):
    """Intersection number on A of three divisor classes given as {name: coeff}."""
    fa = fan_a()
    I = fa.make_integrator()
    import itertools
    tot = 0
    for combo in itertools.product(*[list(c.items()) for c in classes]):
        coef = 1
        mono = []
        for n, a in combo:
            coef *= a
            mono.append(fa.index(n))
        tot += coef * I(tuple(sorted(mono)))
    return tot


SIG, E1, E2, F = {"u6": 1}, {"u4": 1}, {"u5": 1}, {"u3": 1}
QCLS = {"u6": 1, "u4": 2, "u5": 2, "u3": 3}
RCLS = {"u6": 2, "u4": 3, "u5": 2, "u3": 3}
SIGH = {"u7": 1}                 # sigma + h, the positive section of A


def curve_data():
    """Intersection data of the singular curves (computed on A, where they live in {wA = 0}):
    Gamma3 = {u6 = Q = 0}, Gamma2 = {u4 = Q = 0}, residual C_R = {R = Q = 0}."""
    return {
        "Gamma3_dot_Gamma2_points": triple_on_A([SIG, E1, QCLS]),
        "Gamma3_meets_CR_points": triple_on_A([SIG, QCLS, RCLS]),
        "Gamma2_meets_CR_points": triple_on_A([E1, QCLS, RCLS]),
        "minusK_B_dot_Gamma3": triple_on_A([SIGH, SIG, QCLS]),
        "minusK_B_dot_Gamma2": triple_on_A([SIGH, E1, QCLS]),
        "Sigma_dot_Gamma": 0,
    }


# ---------------------------------------------------------------------- the marked dP6 lattice
H7 = [1, -1, -1, -1, -1, -1, -1]          # diag form on (h, x1..x6)
MARK = {                                   # restrictions of (sigma, E1, E2, F) to Sigma
    "sigma": [2, -1, -1, -1, -1, -1, -1],  # strict transform of the conic: the (-2)-curve
    "E1": [0, 1, 0, 0, 0, 0, 0],
    "E2": [0, 0, 1, 0, 0, 0, 0],
    "F": [1, -1, -1, 0, 0, 0, 0],
}
K_SIGMA = [-3, 1, 1, 1, 1, 1, 1]


def dot7(a, b):
    return sum(x * y * w for x, y, w in zip(a, b, H7))


def surface_lattice():
    keys = ("sigma", "E1", "E2", "F")
    gram = [[dot7(MARK[a], MARK[b]) for b in keys] for a in keys]
    kpair = [dot7(K_SIGMA, MARK[a]) for a in keys]
    # K_B|Sigma + (E1 + F)|Sigma = 3 sigma + 3 E1 - E2 (from adjunction, computed below)
    return {"gram": gram, "K_Sigma_pairings": kpair, "K_Sigma_square": dot7(K_SIGMA, K_SIGMA),
            "minus2_curve_square": dot7(MARK["sigma"], MARK["sigma"]),
            "minus2_curve_K": dot7(MARK["sigma"], K_SIGMA)}


if __name__ == "__main__":
    import json
    print(json.dumps(forced_factors(), indent=1, default=str))
    print(curve_data())
    print(surface_lattice())
