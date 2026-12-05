"""Track 24N Stage A: the I1 controls (P1-P5, N1-N3) and I2 on the frozen pairs.

Certified (exact sympy / Fraction arithmetic): P1, P3, P4, N1, N2a, N2b and every I2 item, the O6 and
twisted fixed-locus counts, the automorphism checks and the open-modulus counts.
Numerical (mpmath at dps 100): P2 (copied 24L engine in this process), P5 and N3 (verbatim 24L modules
in a child process, replay_child.py).
"""
import json
import subprocess
import sys
from fractions import Fraction

import common
import mpmath as mp
import sympy as sp
import iwasawa as iw
import sugra

GATE = common.load_json("design_gate.json")
TH = GATE["thresholds"]
CAND = GATE["candidate"]
DPS = int(TH["dps"])
EFT_FIELDS = ["T1", "T2", "T3", "Phi0", "Phi1", "Phi2", "Phi3"]
EXPECTED_IWASAWA = sorted([-2] * 3 + [0] * 3 + [10] * 3 + [18] * 3 + [70, 88])
UNIT = [[1 if i == j else 0 for j in range(6)] for i in range(6)]
INVOLUTIONS = {"sigma": iw.SIGMA, "theta": iw.THETA, "thetap": iw.THETAP,
               "theta_thetap": tuple(a * b for a, b in zip(iw.THETA, iw.THETAP)),
               "sigma_theta": iw.SPECIES_INVOLUTIONS[3], "sigma_thetap": iw.SPECIES_INVOLUTIONS[1],
               "sigma_theta_thetap": iw.SPECIES_INVOLUTIONS[2]}


def snum(x, n=30):
    return mp.nstr(x, n)


def to_mp(x):
    return mp.mpf(str(sp.N(x, DPS + 30)))


# ------------------------------------------------------------------ flux map (3.1)-(3.5) at m = 0
def flux_map(k, lt, l2, l3, gs):
    return {"f1": sp.Rational(5, 2) * k * lt ** 3 / (gs * l2 * l3), "f2": -sp.Rational(3, 2) * k * lt * l2 / (gs * l3),
            "f3": sp.Rational(3, 2) * k * lt * l3 / (gs * l2), "e0": sp.Rational(3, 2) * k * lt ** 3 * l2 * l3 / gs}


def inverse_flux_map(k, f1, f2, f3, e0):
    """Exact inverse of the flux map (f1, e0 > 0, f2 < 0 < f3): L_T^4 = -3 f1 e0/(5 f2 f3), L_T^2 L_2^2 = e0/f3,
    L_3^2/L_2^2 = -f3/f2, g_s = (3k/2) L_T L_3/(f3 L_2)."""
    k, f1, f2, f3, e0 = (sp.sympify(x) for x in (k, f1, f2, f3, e0))
    lt2 = sp.sqrt(-3 * f1 * e0 / (5 * f2 * f3))
    l22 = e0 / (f3 * lt2)
    l32 = -f3 / f2 * l22
    lt, l2, l3 = sp.sqrt(lt2), sp.sqrt(l22), sp.sqrt(l32)
    gs = sp.Rational(3, 2) * k * lt * l3 / (f3 * l2)
    return {"L_T": lt, "L_2": l2, "L_3": l3, "g_s": gs}


def candidate_point(k=None, flux=None):
    k = CAND["k"] if k is None else k
    fl = CAND["flux"] if flux is None else flux
    pt = inverse_flux_map(k, fl["f1"], fl["f2"], fl["f3"], fl["e0"])
    back = flux_map(k, pt["L_T"], pt["L_2"], pt["L_3"], pt["g_s"])
    pt["roundtrip_exact"] = all(sp.simplify(back[x] - fl[x]) == 0 for x in ("f1", "f2", "f3", "e0"))
    pt["L_H"] = 2 * pt["L_2"] * pt["L_3"] / (k * pt["L_T"])
    pt["mt"] = k * pt["L_T"] / (2 * pt["L_2"] * pt["L_3"])
    return pt


# ------------------------------------------------------------------ I1.P1
def p1_iwasawa_10d():
    k, lt, l2, l3, gs = iw.K, iw.LT, iw.L2, iw.L3, iw.GS
    c = iw.structure_constants(k)
    S = iw.su3_forms(k, lt, l2, l3)
    mt, J, ReO, ImO, W2 = S["mt"], S["J"], S["ReO"], S["ImO"], S["W2"]
    Om = iw.add(ReO, iw.smul(sp.I, ImO))
    Omb = iw.add(ReO, iw.smul(-sp.I, ImO))
    JJ = iw.wedge(J, J)
    JJJ = iw.wedge(JJ, J)
    V = lt * l2 * l3
    top = (0, 1, 2, 3, 4, 5)
    dvol6 = iw.mono(V ** 2, *top)
    fm = flux_map(k, lt, l2, l3, gs)
    F2 = iw.F2_form(fm["f1"], fm["f2"], fm["f3"])
    F6 = iw.mono(fm["e0"], *top)
    zero = {}
    res = {
        "jacobi": iw.jacobi_ok(c),
        "dJ_eq_2mt_ReOmega": iw.add(iw.d(c, J), iw.smul(-2 * mt, ReO)) == zero,
        "dOmega_eq_minus_4_3_i_mt_JJ_plus_W2_J": iw.add(iw.d(c, Om), iw.smul(sp.Rational(4, 3) * sp.I * mt, JJ),
                                                       iw.smul(-1, iw.wedge(W2, J))) == zero,
        "W2_primitive_and_J_wedge_Omega_zero": iw.wedge(W2, JJ) == zero and iw.wedge(J, Om) == zero,
        "i8_Omega_Omegabar_eq_J3_over_6": iw.add(iw.smul(sp.I / 8, iw.wedge(Om, Omb)),
                                                 iw.smul(-sp.Rational(1, 6), JJJ)) == zero,
        "gs_dF2_eq_minus_10_mt2_ReOmega_eq325": iw.add(iw.smul(gs, iw.d(c, F2)), iw.smul(10 * mt ** 2, ReO)) == zero,
        "eq39_at_m0_equals_eq325": iw.add(iw.smul(sp.I, iw.d(c, W2)),
                                          iw.smul((sp.Rational(2, 3) + 10) * mt ** 2, ReO)) == zero,
    }
    extra = {
        "d_squared_zero_on_coframe": all(iw.d(c, iw.d_basis(c, P)) == zero for P in range(6)),
        "eq33_gsF2_eq_mt_J_over_3_plus_iW2": iw.add(iw.smul(gs, F2), iw.smul(-mt / 3, J), iw.smul(-sp.I, W2)) == zero,
        "eq35_gsF6_eq_3mt_dvol6": iw.add(iw.smul(gs, F6), iw.smul(-3 * mt, dvol6)) == zero,
        "convention_J3_eq_minus_6_dvol6": iw.add(JJJ, iw.smul(6, dvol6)) == zero,
        "convention_Omega_Omegabar_eq_8i_dvol6": iw.add(iw.wedge(Om, Omb), iw.smul(-8 * sp.I, dvol6)) == zero,
        "W2_wedge_Omega_zero": iw.wedge(W2, Om) == zero,
        "jacobi_k1_and_k2_numeric": iw.jacobi_ok(iw.structure_constants(1)) and iw.jacobi_ok(iw.structure_constants(2)),
        "L_H_eq38_at_m0": "1/L_H^2 = mt^2 (m = 0), L_H = 2 L_2 L_3/(k L_T)",
    }
    return {"residual_zero": res, "extra_exact_checks": extra,
            "source": "2107.00019 eqs. (3.1)-(3.9), (3.21)-(3.25) at general k (symbolic k, L_T, L_2, L_3, g_s)"}


# ------------------------------------------------------------------ I1.P2 (numerical)
def eft_model(k, f1, f2, f3, e0):
    def W_of(z):
        T1, T2, T3, P0, P1, P2, P3 = z
        return e0 - f1 * T2 * T3 - f2 * T1 * T3 + f3 * T1 * T2 - k * T1 * (P0 + P1 + P2 + P3)
    return sugra.Model(EFT_FIELDS, [1] * 7, W_of)


def eft_phi(pt):
    t = [to_mp(pt["L_T"] ** 2), to_mp(pt["L_2"] ** 2), to_mp(pt["L_3"] ** 2)]
    s = to_mp(pt["L_T"] * pt["L_2"] * pt["L_3"] / pt["g_s"])
    return [mp.mpc(x, 0) for x in t] + [mp.mpc(s, 0)] * 4


def eft_spectrum(k, fl, pt):
    mp.mp.dps = DPS
    model = eft_model(k, fl["f1"], fl["f2"], fl["f3"], fl["e0"])
    phi = eft_phi(pt)
    F = max(abs(x) for x in model.fterms(phi))
    direct, V0 = model.masses_direct(phi)
    ferm, mus = model.masses_fermion(phi)
    dev = max(abs(x - y) for x, y in zip(sorted(direct), EXPECTED_IWASAWA))
    return {"fterm_max_abs": F, "direct": direct, "fermion": ferm, "mus": mus, "V0": V0,
            "route_agreement": sugra.agree(direct, ferm), "dev": dev, "model": model, "phi": phi}


def p2_iwasawa_eft():
    k = CAND["k"]
    fl = CAND["flux"]
    pt = candidate_point()
    r = eft_spectrum(k, {x: sp.Integer(v) for x, v in fl.items()}, pt)
    # robustness: a generic non-integral point at k = 1 (the spectrum must not depend on the point)
    g_pt = {"L_T": sp.Integer(1), "L_2": sp.Rational(3, 2), "L_3": sp.Integer(2), "g_s": sp.Rational(1, 5)}
    g_fl = flux_map(1, g_pt["L_T"], g_pt["L_2"], g_pt["L_3"], g_pt["g_s"])
    rg = eft_spectrum(1, g_fl, g_pt)
    W0 = r["model"].fW(*r["phi"])
    return {
        "fterm_max_abs": float(max(r["fterm_max_abs"], rg["fterm_max_abs"])),
        "spectrum_max_dev": float(max(r["dev"], rg["dev"])),
        "n_real_fields": len(r["direct"]),
        "gate_inputs_are_max_over": ["candidate (k = 2, 12, -20, 20, 400)", "generic point (k = 1, L = (1, 3/2, 2), g_s = 1/5)"],
        "candidate": {"fterm_max_abs": float(r["fterm_max_abs"]), "spectrum_max_dev": float(r["dev"]),
                      "fermion_route_agreement": float(r["route_agreement"]),
                      "m2L2_direct": [snum(x, 40) for x in r["direct"]],
                      "m2L2_fermion": [snum(x, 40) for x in r["fermion"]],
                      "fermion_mass_mu": [snum(x, 30) for x in r["mus"]],
                      "V0": snum(r["V0"], 40), "W0": snum(mp.re(W0), 40),
                      "n_massless_abs_le_1e-20": sum(1 for x in r["direct"] if abs(x) <= TH["massless_tol"])},
        "generic_point": {"fterm_max_abs": float(rg["fterm_max_abs"]), "spectrum_max_dev": float(rg["dev"]),
                          "fermion_route_agreement": float(rg["route_agreement"]),
                          "fluxes": {x: str(v) for x, v in g_fl.items()}},
        "expected": EXPECTED_IWASAWA,
        "source": "Caviezel et al. 0806.3458 section 5.2.3 / Table 2 (Iwasawa, 14 real fields); copied 24L engine sugra.py",
    }


# ------------------------------------------------------------------ I1.P3
def p3_scaling():
    a, b, c, n = sp.symbols("a b c n", positive=True)
    F1, F2, F3, E, k = sp.symbols("F1 F2 F3 E k", positive=True)
    pt = inverse_flux_map(k, F1, -F2 * n ** c, F3 * n ** b, E * n ** a)
    LH = 2 * pt["L_2"] * pt["L_3"] / (k * pt["L_T"])

    def expo(X):
        return sp.simplify(sp.expand_log(n * sp.diff(sp.log(X), n), force=True))
    got = {"L_T": expo(pt["L_T"]), "L_2": expo(pt["L_2"]), "L_3": expo(pt["L_3"]), "L_H": expo(LH),
           "g_s": expo(pt["g_s"])}
    pred = {"L_T": (a - b - c) / 4, "L_2": (a - b + c) / 4, "L_3": (a + b - c) / 4, "L_H": (a + b + c) / 4,
            "g_s": (a - 3 * b - 3 * c) / 4}
    match = {"eq326_" + x: sp.simplify(got[x] - pred[x]) == 0 for x in pred}
    match["eq327_LKK2_over_LH2_exponent_minus_b"] = sp.simplify(expo(pt["L_2"] ** 2 / LH ** 2) + b) == 0
    # the integral family (f2, f3, e0) = (-20 p, 20 p, 400 p^4), n = p^4: exponents of the fluxes in n
    p = n ** sp.Rational(1, 4)
    fam = {"f2": 20 * p, "f3": 20 * p, "e0": 400 * p ** 4}
    fam_exp = {x: expo(v) for x, v in fam.items()}
    match["integral_family_c_b_a_eq_quarter_quarter_one"] = (fam_exp["f2"] == sp.Rational(1, 4)
                                                             and fam_exp["f3"] == sp.Rational(1, 4)
                                                             and fam_exp["e0"] == 1)
    sub = {a: 1, b: sp.Rational(1, 4), c: sp.Rational(1, 4)}
    e328 = {x: got[x].subs(sub) for x in ("L_T", "L_2", "L_H", "g_s")}
    match["eq328_exponents_1_8_1_4_3_8_minus_1_8"] = (e328 == {"L_T": sp.Rational(1, 8), "L_2": sp.Rational(1, 4),
                                                               "L_H": sp.Rational(3, 8), "g_s": -sp.Rational(1, 8)})
    match["integral_family_b_eq_quarter"] = fam_exp["f3"] == sp.Rational(1, 4)
    return {"exponent_match": match, "exponents_from_inverse_map": {x: str(v) for x, v in got.items()},
            "eq328_at_a1_bc_quarter": {x: str(v) for x, v in e328.items()},
            "source": "2107.00019 eqs. (3.26)-(3.28): F6 ~ n^a, F2 along e35 ~ n^b, along e24 ~ n^c, along e16 ~ n^0"}


# ------------------------------------------------------------------ I1.P4
def p4_laplacian():
    y = sp.symbols("y1:7", real=True)
    k = sp.Symbol("k", integer=True, positive=True)
    LT, L2, L3 = sp.symbols("L_T L_2 L_3", positive=True)
    m, mq = sp.symbols("m mq", integer=True)
    frame = [[1, 0, 0, 0, 0, 0], [0, 1, 0, 0, 0, -k * y[4]], [k * y[1], 0, 1, 0, 0, 0],
             [0, 0, 0, 1, 0, k * y[2]], [k * y[3], 0, 0, 0, 1, 0], [0, 0, 0, 0, 0, 1]]
    coframe = [[1, 0, -k * y[1], 0, -k * y[3], 0], [0, 1, 0, 0, 0, 0], [0, 0, 1, 0, 0, 0],
               [0, 0, 0, 1, 0, 0], [0, 0, 0, 0, 1, 0], [0, k * y[4], 0, -k * y[2], 0, 1]]
    Fm, Cm = sp.Matrix(frame), sp.Matrix(coframe)
    duality = sp.simplify(Cm * Fm.T - sp.eye(6)) == sp.zeros(6, 6)

    def apply(a, f):
        return sum(frame[a][i] * sp.diff(f, y[i]) for i in range(6))
    c = iw.structure_constants(k)
    brackets_ok = True
    for A in range(6):
        for B in range(6):
            br = [apply(A, frame[B][i]) - apply(B, frame[A][i]) for i in range(6)]
            want = [sum(c[P][A][B] * frame[P][i] for P in range(6)) for i in range(6)]
            brackets_ok &= all(sp.simplify(u - v) == 0 for u, v in zip(br, want))
    divergence_free = all(sp.simplify(sum(sp.diff(frame[a][i], y[i]) for i in range(6))) == 0 for a in range(6))
    Ls = [LT, L2, L3, L2, L3, LT]

    def lap(f):
        return -sum(apply(a, apply(a, f)) / Ls[a] ** 2 for a in range(6))
    n2, n3, n4, n5 = sp.symbols("n2 n3 n4 n5", integer=True)
    fb = sp.exp(2 * sp.pi * sp.I * (n2 * y[1] + n3 * y[2] + n4 * y[3] + n5 * y[4]))
    lam_b = 4 * sp.pi ** 2 * (n2 ** 2 + n4 ** 2) / L2 ** 2 + 4 * sp.pi ** 2 * (n3 ** 2 + n5 ** 2) / L3 ** 2
    base_ok = sp.simplify(sp.expand(lap(fb) / fb) - lam_b) == 0
    alpha = sp.pi * k * L2 / L3

    def expo(yy, mm, mmq):
        return (2 * sp.pi * sp.I * yy[0] + 2 * sp.pi * sp.I * mm * yy[2] - alpha * (yy[1] + mm / k) ** 2
                + 2 * sp.pi * sp.I * mmq * yy[4] - alpha * (yy[3] + mmq / k) ** 2)
    fl = sp.exp(expo(y, m, mq))
    lam_l = 4 * sp.pi ** 2 / LT ** 2 + 4 * sp.pi * k / (L2 * L3)
    lll_ok = sp.simplify(sp.expand(lap(fl) / fl) - lam_l) == 0
    # Gamma-invariance of the theta sum over m in m0 + k Z, mq in mq0 + k Z: each generator maps f_(m,mq) to
    # f_(m',mq') up to exp(2 pi i * integer polynomial in m, mq)
    shift = {0: (0, 0), 1: (1, 0), 2: (0, 0), 3: (0, 1), 4: (0, 0), 5: (0, 0)}
    gamma_ok = True
    gamma_detail = {}
    for j in range(6):
        e = [0] * 6
        e[j] = 1
        yp = iw.act(k, e, list(y))
        dm, dq = shift[j]
        diff = sp.expand((expo(yp, m, mq) - expo(y, m + k * dm, mq + k * dq)) / (2 * sp.pi * sp.I))
        okj = diff.free_symbols <= {m, mq, k} and all(cf.is_integer for cf in sp.Poly(diff, m, mq, k).coeffs()) \
            if diff != 0 else True
        gamma_ok &= bool(okj)
        gamma_detail["a%d" % (j + 1)] = {"label_shift": [dm, dq], "phase_over_2pi_i": str(diff)}
    pt = candidate_point()
    lt, l2, l3, LH = pt["L_T"], pt["L_2"], pt["L_3"], pt["L_H"]
    lam1_base = 4 * sp.pi ** 2 / sp.Max(l2, l3) ** 2
    central_floor = 4 * sp.pi ** 2 / lt ** 2
    lam1_is_base = bool(sp.simplify(central_floor - lam1_base) > 0)
    spin2 = sp.simplify(lam1_base * LH ** 2)
    res = {"frame_coframe_duality": duality, "frame_brackets_equal_structure_constants": brackets_ok,
           "frame_divergence_free": divergence_free, "base_fourier_mode_eigenvalue": base_ok,
           "lowest_landau_level_eigenvalue": lll_ok, "theta_sum_gamma_invariant": gamma_ok,
           "lambda1_equals_base_mode_at_candidate": lam1_is_base}
    return {"residual_zero": res, "gamma_generators": gamma_detail,
            "laplacian": "Delta = -sum_a E_a^2 / L_a^2 (unimodular nilpotent group, divergence-free frame)",
            "lll_alpha": "pi k L_2/L_3", "lll_eigenvalue": str(lam_l),
            "nonzero_central_character_floor": ("for central character (n1, n6) != 0 the operator is >= 4 pi^2 (n1^2 + n6^2)/L_T^2 "
                                                "because the base part is a sum of squares of skew-adjoint operators"),
            "lambda1_exact": str(sp.simplify(lam1_base)), "spin2_m2LH2_exact": str(spin2),
            "spin2_m2LH2": float(spin2), "central_floor_over_lambda1": str(sp.simplify(central_floor / lam1_base)),
            "source": "2107.00019 App. C (C.8)-(C.13), generalised to twist k"}


# ------------------------------------------------------------------ I2 helpers
def o6_legs(K):
    vecs = [UNIT[i] for i in iw.ALPHA[K]]
    return vecs


def fw_vector(c, vecs):
    """(int H, int d omega_1, int d omega_2, int d omega_3) with H = 0."""
    return [0] + [int(iw.period(iw.d(c, om), vecs)) for om in iw.OMEGA_BASIS]


def same_plane(u, v):
    A, B = sp.Matrix(u).T, sp.Matrix(v).T
    return A.rank() == B.rank() == sp.Matrix.hstack(A, B).rank()


def plane_image(inv, vecs):
    """inv maps the plane to itself; returns (preserved, orientation sign)."""
    img = [[s * x for s, x in zip(inv, v)] for v in vecs]
    if not same_plane(img, vecs):
        return False, 0
    A = sp.Matrix(vecs).T
    coeff = [A.solve_least_squares(sp.Matrix(w)) for w in img]
    det = sp.Matrix.hstack(*coeff).det()
    return True, int(sp.sign(det))


def j3_current(stacks, n_o6):
    parts = []
    for st in stacks.values():
        N = st["N"]
        for ww in (st["w"], iw.sigma_image(st["w"])):
            parts.append(iw.smul(N, iw.smeared_pd(iw.legs(ww))))
    for K in range(4):
        parts.append(iw.smul(-4 * n_o6[K], iw.smeared_pd(o6_legs(K))))
    return iw.add(*parts)


def tadpole(stacks, k, f1_frozen, f1_used=None):
    c = iw.structure_constants(k)
    Q = [sum(st["N"] * iw.q_charges(st["w"])[K] for st in stacks.values()) for K in range(4)]
    n_o6 = [iw.o6_count(k, K) for K in range(4)]
    net = [2 * Q[K] - 4 * n_o6[K] for K in range(4)]
    f1_t = Fraction(-net[0], k)
    integral = len(set(net)) == 1 and f1_t.denominator == 1
    f1 = int(f1_t) if integral else float(f1_t)
    use = f1 if f1_used is None else f1_used
    fl = CAND["flux"]
    F2 = iw.F2_form(use, fl["f2"], fl["f3"])
    resid = iw.add(iw.d(c, F2), iw.smul(-1, j3_current(stacks, n_o6)))
    return {"bianchi_residual_zero": resid == {}, "Q": Q, "n_O6": n_o6, "net_charge_2Q_minus_4n": net,
            "f1_integral": integral, "f1": f1, "f1_frozen": f1_frozen, "f1_in_F2": use,
            "bianchi_residual": {"".join(str(i + 1) for i in key): str(v) for key, v in resid.items()},
            "convention": "dF2 = j3, cover units D6 = 1, O6 = -4, PD in the dvol6 = e123456 orientation of 2107.00019"}


def pair_sector(pid, k=None):
    k = CAND["k"] if k is None else k
    spec = next(p for p in GATE["pairs_in_test_order"] if p["id"] == pid)
    stacks = spec["stacks"]
    c = iw.structure_constants(k)
    Ssym = iw.su3_forms(k)
    pt = candidate_point()
    Snum = iw.su3_forms(k, pt["L_T"], pt["L_2"], pt["L_3"])
    o = iw.torus_orientation_sign()
    closure, calib, fw, pdc, chi, openm, on_o6, orbi = {}, {}, {}, {}, {}, {}, {}, {}
    pds = {}
    for name, st in stacks.items():
        for tag, ww in ((name, st["w"]), (name + "_image", iw.sigma_image(st["w"]))):
            vecs = iw.legs(ww)
            closure[tag] = bool(iw.is_subalgebra(c, vecs))
            per = sp.simplify(iw.period(Snum["ImO"], vecs))
            calib[tag] = {"J_zero": bool(iw.pullback_2form_zero(Ssym["J"], vecs)),
                          "ReOmega_zero": bool(sp.simplify(iw.period(Ssym["ReO"], vecs)) == 0),
                          "ImOmega_period": float(per), "ImOmega_period_exact": str(per),
                          "ImOmega_period_over_V": str(sp.simplify(iw.period(Ssym["ImO"], vecs) / (iw.LT * iw.L2 * iw.L3)))}
            fw[tag] = fw_vector(c, vecs)
            pds[tag] = iw.smeared_pd(vecs)
            pdc[tag] = iw.d(c, pds[tag]) == {}
        vecs = iw.legs(st["w"])
        chi[name] = iw.chi_vector(st["w"])
        openm[name] = {"central_translations": int(iw.central_translations(c, vecs)),
                       "harmonic_wilson_lines_b1": int(iw.b1_subalgebra(c, vecs))}
        openm[name]["certified_flat_real"] = openm[name]["central_translations"] + openm[name]["harmonic_wilson_lines_b1"]
        on_o6[name] = [K for K in range(4) if same_plane(vecs, o6_legs(K))]
        orbi[name] = {g: plane_image(INVOLUTIONS[g], vecs) for g in ("theta", "thetap", "theta_thetap")}
    a, b = spec["pair"]
    wa, wb = stacks[a]["w"], stacks[b]["w"]
    I_ab = int(iw.cohomological_index(pds[a], pds[b]))
    I_abp = int(iw.cohomological_index(pds[a], pds[b + "_image"]))
    t_ab, t_abp = iw.torus_index(wa, wb), iw.torus_index(wa, iw.sigma_image(wb))
    names = list(stacks)
    wall = dict({x: stacks[x]["w"] for x in names}, **{x + "_image": iw.sigma_image(stacks[x]["w"]) for x in names})
    imat = {x + "." + y: int(iw.cohomological_index(pds[x], pds[y])) for x in names for y in wall if y != x}
    imat_t = {x + "." + y: iw.torus_index(wall[x], wall[y]) for x in names for y in wall if y != x}
    chi_rows = [chi[n] for n in names]
    eater_rank = sp.Matrix(chi_rows).rank()
    fl = CAND["flux"]
    top = (0, 1, 2, 3, 4, 5)
    H, F4 = {}, {}
    F2 = iw.F2_form(fl["f1"], fl["f2"], fl["f3"])
    F6 = iw.mono(fl["e0"], *top)
    hb = {"dH_zero": iw.d(c, H) == {},
          "H_restricted_zero_on_every_stack": all(iw.period(H, iw.legs(st["w"])) == 0 for st in stacks.values()),
          "dF4_eq_H_wedge_F2": iw.add(iw.d(c, F4), iw.smul(-1, iw.wedge(H, F2))) == {},
          "dF6_eq_H_wedge_F4": iw.add(iw.d(c, F6), iw.smul(-1, iw.wedge(H, F4))) == {}}
    tori = [[UNIT[i], UNIT[j]] for i, j in iw.TORI]
    fi = {x: isinstance(fl[x], int) for x in ("f1", "f2", "f3", "e0")}
    fi["quantisation_tori_are_subalgebras"] = all(iw.is_subalgebra(c, t) for t in tori)
    fi["F2_periods_on_tori_equal_f1_f2_f3"] = [int(iw.period2(F2, *t)) for t in tori] == [fl["f1"], fl["f2"], fl["f3"]]
    fi["F6_period_equals_e0"] = int(iw.top(F6)) == fl["e0"]
    measured = {
        "closure": closure, "calibration": {t: {x: v[x] for x in ("J_zero", "ReOmega_zero", "ImOmega_period")}
                                            for t, v in calib.items()},
        "freed_witten": fw,
        "chiral_index": {"integral": all(isinstance(x, int) for x in (I_ab, I_abp)),
                         "torus_formula_agrees": (I_ab == t_ab and I_abp == t_abp), "I_ab": I_ab, "I_ab_prime": I_abp},
        "tadpole": tadpole(stacks, k, spec["predicted"]["f1"]),
        "h_bianchi": hb, "flux_integrality": fi,
    }
    extra = {
        "calibration_detail": calib, "pd_closed": pdc,
        "orientation_sign_torus_product_vs_dvol6": o,
        "reorder_sign_ab_frame_vs_interleaved": iw.torus_reorder_sign(),
        "pairing_dvol6_orientation": {"I_ab": int(iw.intersection(pds[a], pds[b])),
                                      "I_ab_prime": int(iw.intersection(pds[a], pds[b + "_image"]))},
        "torus_formula": {"I_ab": t_ab, "I_ab_prime": t_abp},
        "intersection_matrix_cohomological": imat, "intersection_matrix_torus": imat_t,
        "intersection_matrices_agree": imat == imat_t,
        "chi_vectors": chi, "chi_sum_zero": {n: sum(v) == 0 for n, v in chi.items()},
        "eater_rank": int(eater_rank), "predicted": spec["predicted"],
        "open_moduli": openm, "open_certified_flat_real_total": sum(v["certified_flat_real"] for v in openm.values()),
        "stacks_on_O6_component": {n: v for n, v in on_o6.items() if v},
        "orbifold_maps_planes_to_themselves": orbi,
        "family_report": {"cover_abs_I_ab": abs(I_ab), "cover_abs_I_ab_prime": abs(I_abp),
                          "CSU_quotient_count": {"(a, bbar)": I_ab, "(a, b)": I_abp},
                          "rule": "CSU hep-th/0107166 counts on the cover torus with U(N/2) groups, assumed for the Iwasawa "
                                  "orbifold; counts only, no C2 credit"},
    }
    return measured, extra


# ------------------------------------------------------------------ negatives
def n1_closure_rejects():
    c = iw.structure_constants(CAND["k"])
    vecs = [UNIT[5], UNIT[1], UNIT[2]]
    fw = fw_vector(c, vecs)
    return {"plane": "(E6, E2, E3)", "closed": bool(iw.is_subalgebra(c, vecs)), "fw_vector": fw,
            "fw_nonzero": any(x != 0 for x in fw)}


def n2a_jacobi_rejects():
    c = [[[0] * 6 for _ in range(6)] for _ in range(6)]
    for P, M, N in ((0, 1, 2), (4, 0, 3)):      # [E2,E3] = E1, [E1,E4] = E5
        c[P][M][N], c[P][N][M] = 1, -1
    return {"structure_constants": "[E2,E3] = E1, [E1,E4] = E5", "jacobi_ok": iw.jacobi_ok(c),
            "d_squared_e5": {"".join(str(i + 1) for i in key): v for key, v in iw.d(c, iw.d_basis(c, 4)).items()}}


def n2b_tadpole_rejects():
    spec = GATE["pairs_in_test_order"][0]
    t = tadpole(spec["stacks"], CAND["k"], spec["predicted"]["f1"], f1_used=13)
    ok = t["bianchi_residual_zero"] and t["f1_in_F2"] == t["f1"]
    return {"f1_tested": 13, "tadpole_ok": bool(ok), "bianchi_residual": t["bianchi_residual"],
            "net_charge_2Q_minus_4n": t["net_charge_2Q_minus_4n"], "minus_k_f1": -CAND["k"] * 13}


# ------------------------------------------------------------------ replays (child process)
def run_child(which):
    cmd = [sys.executable, "-I", "-B", common.path("replay_child.py"), which, str(DPS)]
    r = subprocess.run(cmd, capture_output=True, text=True, check=True, cwd=common.HERE,
                       preexec_fn=common.child_cpu_limit)
    return json.loads(r.stdout)


def p5_dgkt():
    return run_child("p5")


def n3_cfi():
    return run_child("n3")


# ------------------------------------------------------------------ sector-wide exact counts
def sector_counts():
    out = {"o6": {}, "twisted": {}, "automorphisms": {}, "pullbacks": {}}
    for kk in (2, 1):
        for K in range(4):
            inv = iw.SPECIES_INVOLUTIONS[K]
            p1, c1, _ = iw.fixed_components(kk, inv)
            p2, c2, _ = iw.fixed_components(kk, inv, generic=iw.GENERIC_2)
            out["o6"]["k%d_species%d" % (kk, K)] = {"points_generic_1": p1, "components_generic_1": c1,
                                                     "points_generic_2": p2, "components_generic_2": c2}
        for g in ("theta", "thetap", "theta_thetap"):
            p1, c1, _ = iw.fixed_components(kk, INVOLUTIONS[g])
            p2, c2, _ = iw.fixed_components(kk, INVOLUTIONS[g], generic=iw.GENERIC_2)
            out["twisted"]["k%d_%s" % (kk, g)] = {"points_generic_1": p1, "components_generic_1": c1,
                                                  "points_generic_2": p2, "components_generic_2": c2}
        for g, inv in INVOLUTIONS.items():
            out["automorphisms"]["k%d_%s" % (kk, g)] = {
                "lattice_action": iw.involution_is_automorphism(kk, inv),
                "lie_algebra": iw.preserves_structure_constants(iw.structure_constants(kk), inv)}
    S = iw.su3_forms()
    fl = CAND["flux"]
    F2 = iw.F2_form(fl["f1"], fl["f2"], fl["f3"])
    F6 = iw.mono(fl["e0"], 0, 1, 2, 3, 4, 5)
    forms = {"J": S["J"], "ReOmega": S["ReO"], "ImOmega": S["ImO"], "F2": F2, "F6": F6}
    want = {"sigma": {"J": -1, "ReOmega": -1, "ImOmega": 1, "F2": -1, "F6": -1},
            "theta": {x: 1 for x in forms}, "thetap": {x: 1 for x in forms}}
    for g, w in want.items():
        out["pullbacks"][g] = {x: iw.pull(INVOLUTIONS[g], f) == iw.smul(w[x], f) for x, f in forms.items()}
    out["n_O6_k2"] = [out["o6"]["k2_species%d" % K]["points_generic_1"] for K in range(4)]
    out["twisted_fixed_tori_k2"] = sum(out["twisted"]["k2_%s" % g]["components_generic_1"]
                                       for g in ("theta", "thetap", "theta_thetap"))
    out["center_ad_zero"] = iw.ad_zero_on_center(iw.structure_constants(CAND["k"]))
    return out


def candidate_seed():
    pt = candidate_point()
    fl = CAND["flux"]
    k = CAND["k"]
    vals = {x: pt[x] for x in ("L_T", "L_2", "L_3", "g_s", "L_H", "mt")}
    spin2 = sp.simplify(4 * sp.pi ** 2 / pt["L_2"] ** 2 * pt["L_H"] ** 2)
    return {"k": k, "flux": fl, "family": CAND["family"],
            "inverse_flux_map_exact": {x: str(sp.simplify(v)) for x, v in vals.items()},
            "inverse_flux_map_float": {x: float(v) for x, v in vals.items()},
            "inverse_flux_map_roundtrip_exact": pt["roundtrip_exact"],
            "t_i": [str(sp.simplify(pt[x] ** 2)) for x in ("L_T", "L_2", "L_3")],
            "Re_Phi": str(sp.simplify(pt["L_T"] * pt["L_2"] * pt["L_3"] / pt["g_s"])),
            "spin2_m2LH2_exact": str(spin2), "spin2_m2LH2": float(spin2),
            "spin2_formula_20pi2_over_3_F_over_f1": bool(sp.simplify(spin2 - sp.Rational(20, 3) * sp.pi ** 2 * fl["f3"] / fl["f1"]) == 0),
            "predicted_frozen": CAND["predicted"]}
