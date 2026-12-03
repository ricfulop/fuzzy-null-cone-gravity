"""Audit of 16B's stretched-cone obstruction, normalization conventions and alpha' proxies (X16B).

Exact parts (Fractions / integers):
  * J_* is derived, not assumed: it is the unique class with J.C = 1 on all ten
    extremal Mori rays;
  * stretched cone S_c = c J_* + Nef(B), hence min tau_K over S_c = c^2 tau_K(J_*) = 84 c^2;
  * convention table for alpha^{-1} versus tau_K;
  * GKSW c3 ratio under three readings of the base-volume conversion;
  * smooth double-cover Euler shift.
Numerical parts (SLSQP multistart; labelled numerical):
  * max-min curve area at fixed tau_K (cross-check of the exact bound);
  * minimum tau_K when the control criterion is "all toric divisor volumes >= c_D".
"""
from __future__ import annotations

import itertools
import math
from fractions import Fraction as Fr

import numpy as np
from scipy.optimize import minimize

import x16b_geometry as G

J_STAR_16B = (1, 1, 3, 1, 3, 3, 4, 6)  # 16B basis (D1,D5,...,D11); D1 ~ D3 so identical in the charge basis
PI_LO, PI_HI = Fr(314159, 100000), Fr(314160, 100000)
ALPHA_INV_WINDOW = (24, 25, Fr(255888, 10000), 26, 27)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def vol_forms(geo):
    """Return functions computing D.J.J and J^3 from a class vector (charge basis)."""
    kappa = geo["kappa"]
    rep = G.class_to_rep
    n = 11

    def triple(a, b, c):
        return G.integrate(kappa, rep(a), rep(b), rep(c))

    return triple


def derive_j_star(geo):
    ext = geo["pic"]["extremal"]
    import sympy as sp
    M = sp.Matrix(ext)
    sol, params = M.gauss_jordan_solve(sp.Matrix([1] * len(ext)))
    assert not params, "J_* not unique"
    js = tuple(int(x) for x in sol)
    assert all(x.q == 1 for x in sol)
    return js


def exact_section(geo):
    triple = vol_forms(geo)
    K = geo["pic"]["Kbar_class"]
    js = derive_j_star(geo)
    assert js == J_STAR_16B
    distinct = geo["pic"]["distinct"]
    ext = geo["pic"]["extremal"]
    tight = [c for c in distinct if dot(js, c) == 1]
    loose = [c for c in distinct if dot(js, c) > 1]
    assert sorted(tight) == sorted(ext)  # tight rows = extremal rays exactly
    tauK_star = Fr(triple(K, js, js), 2)
    vol_star = Fr(triple(js, js, js), 6)
    K2J = triple(K, K, js)
    # Kbar nef and big; J_* ample (J_*.C >= 1 on every curve)
    assert all(dot(K, c) >= 0 for c in distinct) and triple(K, K, K) == 18
    # The structural theorem: S_c = c J_* + Nef(B). Check on the Kähler generators that
    # J_* + k stays stretched and that every stretched J minus J_* is nef (by duality with the extremal rays).
    for k in geo["pic"]["kahler"]:
        assert all(dot([a + b for a, b in zip(js, k)], c) >= 1 for c in ext)
    # Monotonicity: for nef H, tau_K(J_* + H) - tau_K(J_*) = K.J_*.H + K.H.H/2 >= 0 (products of nef classes)
    mono = []
    for k in geo["pic"]["kahler"]:
        mono.append((triple(K, js, k), triple(K, k, k)))
    assert all(a >= 0 and b >= 0 for a, b in mono)
    # alpha^-1 window
    window = []
    for a in ALPHA_INV_WINDOW:
        a = Fr(a)
        c2 = a / tauK_star
        cmax = math.sqrt(c2)
        window.append(dict(alpha_inv=str(a), alpha_inv_float=float(a), cmax_squared=str(c2), cmax=cmax,
                           worldsheet_factor=math.exp(-2 * math.pi * cmax),
                           pq_string_factor_selfdual=math.exp(-2 * math.pi * cmax * (2 / math.sqrt(3)) ** 0.5),
                           radius_sq_over_alphaprime_round_sphere=(4 * math.pi ** 2 * cmax) / (4 * math.pi)))
    return dict(J_star=list(js), tight_rows=[list(c) for c in tight], loose_rows=[list(c) for c in loose],
                tauK_star=str(tauK_star), vol_star=str(vol_star), K2J_star=K2J,
                Kbar_dot_tight=[dot(K, c) for c in tight], Kbar_dot_loose=[dot(K, c) for c in loose],
                n_tight=len(tight), n_loose=len(loose), monotonicity_pairs=[list(m) for m in mono],
                window=window)


def conventions(tauK_star):
    """Bound alpha^{-1}_tree >= B(c) for the unit-area criterion c=1 under several conventions."""
    t = float(tauK_star)
    rows = [
        dict(name="E: 10d Einstein frame g_E=e^{-phi/2} g_s, l_s=2 pi sqrt(a'), tr_f=1/2 (DBI, E3 action 2 pi tau)",
             alpha_inv_of_tau="alpha^-1 = tau_K (Einstein volume / l_s^4)",
             curve_criterion="A_E >= c l_s^2", bound_c1=t, obstruction_at_26=t > 26, status="consistent"),
        dict(name="S: perturbative IIB string frame, uniform g_s",
             alpha_inv_of_tau="alpha^-1 = tau_K,s / g_s",
             curve_criterion="A_s >= c l_s^2", bound_c1="84/g_s", obstruction_at_26=True, status="consistent, stronger for g_s<1"),
        dict(name="E': Einstein frame normalised to the string frame at the vacuum, g_E=e^{-(phi-phi0)/2} g_s",
             alpha_inv_of_tau="alpha^-1 = tau_K / g_s", curve_criterion="A >= c l_s^2 (same frame)",
             bound_c1="84/g_s", obstruction_at_26=True, status="consistent; identical physics to S"),
        dict(name="Q: QSM eq. g^2 = 2/vol(Kbar) read with vol in Einstein l_s^4 units",
             alpha_inv_of_tau="alpha^-1 = 2 pi tau_K", curve_criterion="A_E >= c l_s^2",
             bound_c1=2 * math.pi * t, obstruction_at_26=True,
             status="2 pi too strong; contradicts DBI/E3 normalisation; obstruction stronger"),
        dict(name="Q': QSM eq. read with vol and curve areas both in alpha' units",
             alpha_inv_of_tau="alpha^-1 = 2 pi vol_a'(Kbar)", curve_criterion="A >= c alpha'",
             bound_c1=2 * math.pi * t, obstruction_at_26=True, status="internally consistent naive reading; obstruction stronger"),
        dict(name="M: mixed units (alpha^-1 = tau_K from E, curve criterion A >= alpha' = l_s^2/(4 pi^2))",
             alpha_inv_of_tau="alpha^-1 = tau_K", curve_criterion="A_E >= alpha'",
             bound_c1=t / (4 * math.pi ** 2) ** 2, obstruction_at_26=False,
             status="obstruction disappears; criterion gives no worldsheet-instanton suppression (e^{-1/(2 pi)})"),
    ]
    return rows


def gks_ratio(tau):
    """inf over the Kähler cone at fixed tau_K of |chi_b|/(96 V_b^0) for v_b = s J, s in {1, 2 pi, 4 pi^2}.

    pi_* c3 = -10 Kbar^2. With A = Kbar^2.J, B = Kbar.J^2 = 2 tau, C = J^3, D = Kbar^3 = 18:
    KT gives A/C >= D/B, equality as J -> Kbar. So inf ratio = 10*6*D/(96 s^2 B) = 45/(8 s^2 tau).
    """
    base = Fr(45, 8 * tau)
    return dict(tau=tau, s_1=float(base), s_2pi=float(base) / (4 * math.pi ** 2),
                s_4pi2=float(base) / (16 * math.pi ** 4), base_exact=str(base),
                supV_squared=str(Fr((2 * tau) ** 3, 36 * 18)))


def double_cover(geo):
    chiB = len(geo["base"]["cones"])
    K3, Kc2 = geo["K3"], geo["Kc2"]
    # smooth O7 surface S in |2 Kbar|: chi(S) = S.c2 - Kbar.S^2 + S^3
    chiS = 2 * Kc2 - 4 * K3 + 8 * K3
    chiX = 2 * chiB - chiS
    DO7cube_on_X = 2 * K3  # (pi^* Kbar)^3 on the double cover
    chi_eff = chiX + 2 * DO7cube_on_X
    z3 = 1.2020569031595942
    vmax = math.sqrt(float(Fr(52 ** 3, 36 * 18)))
    ratios = {}
    for gs in (0.05, 0.1, 0.3, 1.0):
        xi_hat = -z3 * chi_eff / (2 * (2 * math.pi) ** 3 * gs ** 1.5)
        ratios[str(gs)] = dict(xi_hat_over_VX=xi_hat / (2 * vmax), MPS_shift_over_VX=xi_hat / 2 / (2 * vmax))
    return dict(chi_B=chiB, chi_O7_surface=chiS, chi_X=chiX, int_X_DO7_cubed=DO7cube_on_X,
                chi_eff=chi_eff, ratios_at_tau26_supV=ratios)


# ----------------------------------------------------------------------------
# Numerical cross-checks
# ----------------------------------------------------------------------------
def _quad(geo):
    triple = vol_forms(geo)
    K = geo["pic"]["Kbar_class"]
    basis = [[int(i == j) for j in range(8)] for i in range(8)]
    QK = np.array([[triple(K, a, b) for b in basis] for a in basis], dtype=float)
    Qrho = []
    for rho in range(1, 12):
        cls = geo["pic"]["classes"][rho - 1]
        Qrho.append(np.array([[triple(cls, a, b) for b in basis] for a in basis], dtype=float))
    return QK, Qrho


def maxmin_curve_numeric(geo, tau=26.0, starts=60, seed=7):
    QK, _ = _quad(geo)
    ext = np.array(geo["pic"]["extremal"], dtype=float)
    kah = np.array(geo["pic"]["kahler"], dtype=float)
    rng = np.random.default_rng(seed)
    best = -1.0
    for _ in range(starts):
        lam0 = rng.exponential(size=len(kah))
        J0 = lam0 @ kah
        J0 *= math.sqrt(tau / (0.5 * J0 @ QK @ J0))
        x0 = np.concatenate([J0, [max(1e-6, (ext @ J0).min())]])
        cons = [dict(type="eq", fun=lambda x: 0.5 * x[:8] @ QK @ x[:8] - tau),
                dict(type="ineq", fun=lambda x: ext @ x[:8] - x[8])]
        res = minimize(lambda x: -x[8], x0, constraints=cons, method="SLSQP",
                       options=dict(maxiter=500, ftol=1e-12))
        if res.success and abs(0.5 * res.x[:8] @ QK @ res.x[:8] - tau) < 1e-6:
            best = max(best, float((ext @ res.x[:8]).min()))
    return dict(tau=tau, numeric_maxmin=best, exact=math.sqrt(tau / 84.0), starts=starts)


def divisor_criterion_numeric(geo, cD=1.0, starts=80, seed=11):
    """min tau_K subject to all prime toric divisor volumes >= cD, J in the Kähler cone (numerical)."""
    QK, Qrho = _quad(geo)
    ext = np.array(geo["pic"]["extremal"], dtype=float)
    kah = np.array(geo["pic"]["kahler"], dtype=float)
    rng = np.random.default_rng(seed)
    best = None
    for _ in range(starts):
        lam0 = rng.exponential(size=len(kah)) * rng.uniform(0.2, 3.0)
        def J(l):
            return l @ kah
        cons = [dict(type="ineq", fun=(lambda l, Q=Q: 0.5 * J(l) @ Q @ J(l) - cD)) for Q in Qrho]
        res = minimize(lambda l: 0.5 * J(l) @ QK @ J(l), lam0, constraints=cons,
                       bounds=[(0, None)] * len(kah), method="SLSQP", options=dict(maxiter=800, ftol=1e-12))
        if not res.success:
            continue
        Jv = J(res.x)
        vols = [0.5 * Jv @ Q @ Jv for Q in Qrho]
        if min(vols) < cD - 1e-6:
            continue
        val = 0.5 * Jv @ QK @ Jv
        if best is None or val < best["tauK"]:
            best = dict(tauK=float(val), min_curve=float((ext @ Jv).min()), J=[float(x) for x in Jv],
                        divisor_volumes=[float(v) for v in vols])
    return dict(cD=cD, best=best, starts=starts)


def evaluate():
    geo = G.build()
    ex = exact_section(geo)
    conv = conventions(Fr(ex["tauK_star"]))
    gks = [gks_ratio(t) for t in (24, 25, 26)]
    dc = double_cover(geo)
    mm = [maxmin_curve_numeric(geo, tau) for tau in (24.0, 26.0, 84.0)]
    dv = [divisor_criterion_numeric(geo, cD) for cD in (1.0,)]
    return dict(geometry=geo, exact=ex, conventions=conv, gks=gks, double_cover=dc,
                maxmin_numeric=mm, divisor_criterion_numeric=dv)


if __name__ == "__main__":
    out = evaluate()
    ex = out["exact"]
    print("J*", ex["J_star"], "tauK*", ex["tauK_star"], "V*", ex["vol_star"], "ntight", ex["n_tight"], "nloose", ex["n_loose"])
    print("Kbar.tight", ex["Kbar_dot_tight"], "Kbar.loose", ex["Kbar_dot_loose"])
    for w in ex["window"]:
        print(w)
    for r in out["gks"]:
        print(r)
    print(out["double_cover"])
    for m in out["maxmin_numeric"]:
        print(m)
    for d in out["divisor_criterion_numeric"]:
        print(d["cD"], d["best"]["tauK"] if d["best"] else None, d["best"]["min_curve"] if d["best"] else None)
