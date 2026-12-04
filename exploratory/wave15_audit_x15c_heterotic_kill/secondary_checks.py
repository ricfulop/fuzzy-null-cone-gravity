"""Independent checks of Track 15C's secondary claims (no imports from 15C or Gate 4)."""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product

import sympy as sp

import x15c_core as core

# ---------------------------------------------------------------------------
# Exact line-bundle cohomology on dP6 (all torus weights) and on Z = dP6 x dP6
# ---------------------------------------------------------------------------

HEX = core.HEX_RAYS


def _reduced_cohomology_of_ray_subset(neg):
    """Reduced cohomology dims (h~^-1, h~^0, h~^1) of the full subcomplex of the hexagon fan on neg."""
    n = len(neg)
    if n == 0:
        return (1, 0, 0)
    if n == 6:
        return (0, 0, 1)
    # union of arcs on the 6-cycle; count connected components
    comps = 0
    for a in neg:
        if (a - 1) % 6 not in neg:
            comps += 1
    return (0, comps - 1, 0)


def dp6_cohomology(c, box=8):
    """h^0, h^1, h^2 of O(sum c_a D_a) on dP6 via H^p_u = H~^{p-1}(V_{u}) summed over weights u."""
    h = [0, 0, 0]
    for u0 in range(-box, box + 1):
        for u1 in range(-box, box + 1):
            neg = frozenset(a for a in range(6) if u0 * HEX[a][0] + u1 * HEX[a][1] < -c[a])
            r = _reduced_cohomology_of_ray_subset(neg)
            h[0] += r[0]
            h[1] += r[1]
            h[2] += r[2]
    return tuple(h)


def z_cohomology(c12):
    """h^0..h^4 of O(sum c_i D_i) on Z by Kunneth."""
    a = dp6_cohomology(c12[:6])
    b = dp6_cohomology(c12[6:])
    out = [0] * 5
    for i in range(3):
        for j in range(3):
            out[i + j] += a[i] * b[j]
    return tuple(out)


def vec(**kw):
    """Divisor vector helper: vec(all=1, idx={i: delta})."""
    base = kw.get("all", 0)
    v = [base] * 12
    for i, d in kw.get("idx", {}).items():
        v[i] += d
    return v


def persistence_vanishings():
    """Every ambient vanishing used in the injection and generic-isomorphism chain."""
    checks = {}
    # dP6 sanity numbers quoted by the paper
    checks["h0_dP6_-K"] = dp6_cohomology([1] * 6)[0]
    checks["h0_dP6_-2K"] = dp6_cohomology([2] * 6)[0]
    checks["h0_dP6_-K-D1"] = dp6_cohomology([0, 1, 1, 1, 1, 1])[0]
    checks["h0_dP6_-K+D1"] = dp6_cohomology([2, 1, 1, 1, 1, 1])[0]
    # (P0) H^*(Z, O(-D_i)) = 0 and H^q(Z, O(D_i)) = 0 for q > 0, h^0 = 1
    checks["P0_O(-D_i)_acyclic"] = all(z_cohomology(vec(idx={i: -1})) == (0, 0, 0, 0, 0) for i in range(12))
    checks["P0_O(D_i)_h0_1_only"] = all(z_cohomology(vec(idx={i: 1})) == (1, 0, 0, 0, 0) for i in range(12))
    # (P1) H^1(X, O(D_i)|X) = 0 needs H^1(Z,O(D_i)) = 0 and H^2(Z, O(D_i - sum D)) = 0
    checks["P1_H2_Z_O(D_i-sumD)_zero"] = all(
        z_cohomology(vec(all=-1, idx={i: 1}))[2] == 0 for i in range(12))
    # (P2) H^1(X, L^2) = 0 needs H^1(Z, 2L) = 0 and H^2(Z, L) = 0
    checks["P2_H1_Z_2L_zero"] = z_cohomology([2] * 12)[1] == 0
    checks["P2_H2_Z_L_zero"] = z_cohomology([1] * 12)[2] == 0
    # (P3) H^2(X, O(D_i) (x) L) = 0 needs H^2(Z, O(D_i+sumD)) = 0 and H^3(Z, O(D_i)) = 0
    checks["P3_H2_Z_O(D_i+sumD)_zero"] = all(
        z_cohomology(vec(all=1, idx={i: 1}))[2] == 0 for i in range(12))
    # (P3') H^3(X, L) = 0 needs H^3(Z, L) = 0 and H^4(Z, O) = 0
    checks["P3b_H3_Z_L_and_H4_Z_O_zero"] = z_cohomology([1] * 12)[3] == 0 and z_cohomology([0] * 12)[4] == 0
    # (P4/P5) H^2, H^3 of wedge^2 E = sum O(D_i + D_j) vanish (i < j)
    w2e = [z_cohomology(vec(idx={i: 1, j: 1})) for i, j in combinations(range(12), 2)]
    checks["P4_H2_H3_H4_wedge2E_zero"] = all(h[2] == 0 and h[3] == 0 and h[4] == 0 for h in w2e)
    checks["P4_H1_wedge2E_zero"] = all(h[1] == 0 for h in w2e)
    # (P6) H^q(wedge^2 E*) = sum O(-D_i-D_j): only H^1, total 18
    w2ed = [z_cohomology(vec(idx={i: -1, j: -1})) for i, j in combinations(range(12), 2)]
    checks["P6_h1_wedge2Edual_total"] = sum(h[1] for h in w2ed)
    checks["P6_other_degrees_zero"] = all(h[0] == 0 and h[2] == 0 and h[3] == 0 and h[4] == 0 for h in w2ed)
    # (P7) structure sheaf of Z: (1,0,0,0,0)
    checks["P7_O_Z"] = list(z_cohomology([0] * 12))
    # dimension counts used by the paper / witness
    checks["h0_Z_O(sumD-D_i)"] = z_cohomology(vec(all=1, idx={0: -1}))[0]
    checks["h0_Z_O(sumD+D_i)"] = z_cohomology(vec(all=1, idx={0: 1}))[0]
    checks["h0_Z_2L"] = z_cohomology([2] * 12)[0]
    checks["h0_X_L2"] = z_cohomology([2] * 12)[0] - z_cohomology([1] * 12)[0]
    checks["h0_X_G_tensor_L"] = 12 * (z_cohomology(vec(all=1, idx={0: 1}))[0] - 1) - 6 * (
        z_cohomology([1] * 12)[0] - 1)
    return checks


# ---------------------------------------------------------------------------
# Fan automorphisms, generic stabilizer, Omega phase
# ---------------------------------------------------------------------------


def hex_group():
    rot = ((1, -1), (1, 0))
    ref = ((1, -1), (0, -1))
    mats = []
    cur = ((1, 0), (0, 1))
    for _ in range(6):
        mats.append(cur)
        mats.append(_mm(cur, ref))
        cur = _mm(rot, cur)
    return mats


def _mm(a, b):
    return tuple(tuple(sum(a[i][k] * b[k][j] for k in range(len(b))) for j in range(len(b[0])))
                 for i in range(len(a)))


def fan_automorphisms():
    out = []
    hexes = hex_group()
    for m1 in hexes:
        for m2 in hexes:
            for swap in (False, True):
                m = [[0] * 4 for _ in range(4)]
                if not swap:
                    for i in range(2):
                        for j in range(2):
                            m[i][j] = m1[i][j]
                            m[2 + i][2 + j] = m2[i][j]
                else:
                    for i in range(2):
                        for j in range(2):
                            m[2 + i][j] = m1[i][j]
                            m[i][2 + j] = m2[i][j]
                out.append(tuple(tuple(r) for r in m))
    return out


def ray_perm(m):
    vs = core.rays4()
    return tuple(vs.index(core.matvec(m, v)) for v in vs)


def inverse_transpose(m):
    mat = sp.Matrix(m)
    inv = mat.inv().T
    return tuple(tuple(int(x) for x in inv.row(i)) for i in range(4))


def delta_points():
    """Lattice points u of Delta = {u : <u, v_i> >= -1}."""
    vs = core.rays4()
    pts = []
    for u in product(range(-2, 3), repeat=4):
        if all(sum(u[j] * v[j] for j in range(4)) >= -1 for v in vs):
            pts.append(u)
    return pts


def stabilizer_analysis():
    autos = fan_automorphisms()
    perms = {ray_perm(m) for m in autos}
    AM = inverse_transpose(core.A_N)
    pts = delta_points()
    # Z12 orbits of Delta's points under A_M
    orbits = []
    seen = set()
    for u in pts:
        if u in seen:
            continue
        orb = [u]
        cur = core.matvec(AM, u)
        while cur != u:
            orb.append(cur)
            cur = core.matvec(AM, cur)
        seen.update(orb)
        orbits.append(frozenset(orb))
    gen = core.permutation_from_AN()
    gen_powers = []
    cur = tuple(range(12))
    for _ in range(12):
        gen_powers.append(cur)
        cur = tuple(gen[cur[i]] for i in range(12))
    stab_full = []
    for m in autos:
        mm = inverse_transpose(m)
        if all(frozenset(core.matvec(mm, u) for u in orb) == orb for orb in orbits):
            stab_full.append(m)
    results = []
    for m in stab_full:
        p = ray_perm(m)
        pinv = [0] * 12
        for i, j in enumerate(p):
            pinv[j] = i
        conj = tuple(p[gen[pinv[i]]] for i in range(12))  # p o g o p^-1
        normalizes = conj in [gen_powers[r] for r in (1, 5, 7, 11)]
        in_z12 = p in gen_powers
        results.append({"det": core.det4([list(r) for r in m]), "normalizes_Z12": normalizes,
                        "in_Z12": in_z12, "ray_perm_1based": [x + 1 for x in p]})
    return {
        "fan_automorphism_count": len(autos),
        "distinct_ray_permutations": len(perms),
        "delta_lattice_points": len(pts),
        "z12_orbit_lengths": sorted(len(o) for o in orbits),
        "generic_stabilizer_order": len(stab_full),
        "stabilizer_normalizing_Z12_order": sum(r["normalizes_Z12"] for r in results),
        "stabilizer_dets": sorted({r["det"] for r in results}),
        "elements_with_det_minus_one": sum(r["det"] == -1 for r in results),
        "Z12_inside_stabilizer": sum(r["in_Z12"] for r in results),
        "det_A_N": core.det4(core.A_N),
        "elements": results,
    }


# ---------------------------------------------------------------------------
# Stationary-point inequality from N=1 supergravity, derived from scratch
# ---------------------------------------------------------------------------


def stationary_point_check():
    S, Sb, T, Tb = sp.symbols("S Sb T Tb")
    b = sp.symbols("b", positive=True)
    pr, pi_, wr, wi = sp.symbols("p_r p_i w_r w_i", real=True)
    G = sp.symbols("G_U", nonnegative=True)
    K = -sp.log(S + Sb) - 3 * sp.log(T + Tb)
    KS, KT = sp.diff(K, S), sp.diff(K, T)
    KSb, KTb = sp.diff(K, Sb), sp.diff(K, Tb)
    gSS = sp.diff(K, S, Sb)
    gTT = sp.diff(K, T, Tb)
    if sp.simplify(sp.diff(K, S, Tb)) != 0:
        raise AssertionError("metric not diagonal")
    P = pr + sp.I * pi_
    W = wr + sp.I * wi
    Pc = pr - sp.I * pi_
    Wc = wr - sp.I * wi
    # W = W(S - bT): W_S = P, W_T = -b P
    DS, DT = P + KS * W, -b * P + KT * W
    DSb, DTb = Pc + KSb * Wc, -b * Pc + KTb * Wc
    bracket = DS * DSb / gSS + DT * DTb / gTT - 3 * W * Wc + G
    x, t = sp.symbols("x t", positive=True)
    # Re S = x + b t, Re T = t, at fixed imaginary parts (they drop out of K)
    sub = {S: x + b * t, Sb: x + b * t, T: t, Tb: t}
    bracket_xt = sp.expand(sp.simplify(bracket.subs(sub)))
    eK = sp.simplify(sp.exp(K).subs(sub))
    p2 = pr ** 2 + pi_ ** 2
    claimed = ((2 * x * pr - wr) ** 2 + (2 * x * pi_ - wi) ** 2 + G
               + 8 * x * b * p2 * t + sp.Rational(16, 3) * b ** 2 * p2 * t ** 2)
    numerator_matches = sp.simplify(bracket_xt - sp.expand(claimed)) == 0
    prefactor_matches = sp.simplify(eK - 1 / (16 * (x + b * t) * t ** 3)) == 0
    # monotonicity of each basis term t^k / ((x + b t) t^3), k = 0,1,2
    derivs = []
    for k in range(3):
        d = sp.factor(sp.diff(t ** k / ((x + b * t) * t ** 3), t))
        derivs.append(str(d))
    # explicit sign: numerator of derivative is -( (3-k)(x + b t) + b t ) t^(k-4) / (x+bt)^2
    sign_ok = all(
        sp.simplify(sp.diff(t ** k / ((x + b * t) * t ** 3), t)
                    + ((3 - k) * (x + b * t) + b * t) * t ** (k - 4) / (x + b * t) ** 2) == 0
        for k in range(3))
    # domain dependence: with x < 0 (Re f_hid < 0) the 8 x b |P|^2 t term is negative and
    # monotonicity can fail.  Example: x = -1, b = 1, W = 2 x P, P = 1, G_U = 0 (so s = t - 1 > 0
    # needs t > 1, and the numerator is positive for t > 3/2): V(t) rises from 0 and then falls.
    tt = sp.symbols("tt", positive=True)
    v_ex = (8 * (-1) * 1 * tt + sp.Rational(16, 3) * tt ** 2) / ((-1 + tt) * tt ** 3)
    crit = [r for r in sp.solve(sp.diff(v_ex, tt), tt) if r.is_real and r > sp.Rational(3, 2)]
    increasing_somewhere = len(crit) > 0
    return {
        "kahler_potential": "K = -ln(S+Sbar) - 3 ln(T+Tbar) + K(U,Z) (factorized)",
        "superpotential": "W = W(S - b T, U, Z), P = dW/dX",
        "numerator_matches_15C_display": bool(numerator_matches),
        "exp_K_equals_1_over_16(x+bt)t^3": bool(prefactor_matches),
        "basis_derivatives": derivs,
        "each_basis_term_strictly_decreasing_for_x,b,t>0": bool(sign_ok),
        "monotonicity_can_fail_if_x<0_example": bool(increasing_somewhere),
        "x<0_example_interior_critical_points": [str(c) for c in crit],
    }


# ---------------------------------------------------------------------------
# alpha'^3 scaling and the no-scale breaking coefficient
# ---------------------------------------------------------------------------


def alpha_prime_cubed_check():
    tau, kap, xi, delta, m = sp.symbols("tau kappa xi delta m", positive=True)
    # heterotic: volume cubic in the two-cycle modulus t = (T+Tbar)/2
    het = sp.series(-sp.log(kap * tau ** 3 + xi) + sp.log(kap * tau ** 3), xi, 0, 2).removeO()
    het_ok = sp.simplify(het + xi / (kap * tau ** 3)) == 0
    # type IIB analogue: volume = kappa tau^(3/2) in the four-cycle modulus
    iib = sp.series(-2 * sp.log(kap * tau ** sp.Rational(3, 2) + xi / 2)
                    + 2 * sp.log(kap * tau ** sp.Rational(3, 2)), xi, 0, 2).removeO()
    iib_ok = sp.simplify(iib + xi / (kap * tau ** sp.Rational(3, 2))) == 0
    # no-scale breaking: K = -3 ln t + delta t^-m, K_t^2/K_tt - 3 to first order in delta
    t = sp.symbols("t", positive=True)
    Kt = sp.diff(-3 * sp.log(t) + delta * t ** (-m), t)
    Ktt = sp.diff(Kt, t)
    lin = sp.simplify(sp.diff(Kt ** 2 / Ktt - 3, delta).subs(delta, 0))
    lin_ok = sp.simplify(lin + m * (m - 1) * t ** (-m)) == 0
    return {
        "heterotic_deltaK_is_-xi/(kappa t^3)": bool(het_ok),
        "heterotic_T_plus_Tbar_exponent": -3,
        "typeIIB_deltaK_is_-xi/(kappa tau^(3/2))": bool(iib_ok),
        "typeIIB_T_plus_Tbar_exponent": "-3/2",
        "no_scale_break_linear_coefficient": str(lin),
        "no_scale_break_matches_-m(m-1)t^-m": bool(lin_ok),
    }


# ---------------------------------------------------------------------------
# Helicities and one-loop beta coefficients
# ---------------------------------------------------------------------------


def beta_and_helicities(n_higgs_pairs, n_triplet_pairs):
    """GUT-normalized MSSM-like b_i = sum_chiral T(R) - 3 C2(G), b1 = (3/5) sum Y^2."""
    F = Fraction
    # (count, SU3 dim, SU2 dim, conventional Y)
    chirals = [
        (3, 3, 2, F(1, 6)), (3, 3, 1, F(-2, 3)), (3, 3, 1, F(1, 3)),  # Q, u^c, d^c
        (3, 1, 2, F(-1, 2)), (3, 1, 1, F(1)),  # L, e^c
        (n_higgs_pairs, 1, 2, F(1, 2)), (n_higgs_pairs, 1, 2, F(-1, 2)),  # H_u, H_d
        (n_triplet_pairs, 3, 1, F(-1, 3)), (n_triplet_pairs, 3, 1, F(1, 3)),  # T, Tbar
    ]
    t3 = {1: F(0), 3: F(1, 2)}
    t2 = {1: F(0), 2: F(1, 2)}
    b1 = sum(F(3, 5) * n * d3 * d2 * y * y for n, d3, d2, y in chirals)
    b2 = sum(n * d3 * t2[d2] for n, d3, d2, y in chirals) - 3 * 2
    b3 = sum(n * d2 * t3[d3] for n, d3, d2, y in chirals) - 3 * 3
    n_chiral = sum(n * d3 * d2 for n, d3, d2, y in chirals)
    n_vector = 8 + 3 + 1
    return {
        "b": [str(b1), str(b2), str(b3)],
        "chiral_multiplets": n_chiral,
        "vector_multiplets": n_vector,
        "helicities": 4 * n_chiral + 4 * n_vector,
    }


# ---------------------------------------------------------------------------
# Worldsheet-instanton bookkeeping
# ---------------------------------------------------------------------------


def dp6_intersection(a, b):
    if a == b:
        return -1
    return 1 if (a - b) % 6 in (1, 5) else 0


def h0_p1(d):
    return max(d + 1, 0)


def pfaffian_bookkeeping():
    out = {}
    # degree-one curves C = D_a x {p}: restriction degrees of B, A, L
    a = 0
    degs_B = [dp6_intersection(a, j) for j in range(6)] + [0] * 6
    deg_L = sum(dp6_intersection(a, j) for j in range(6))  # -K.D_a
    out["line_B_degrees_sorted"] = sorted(degs_B)
    out["line_L_degree"] = deg_L
    rows = []
    for d in range(1, 6):
        # d-fold cover: pull back degrees times d, twist by spin O(-1)
        src = sum(h0_p1(d * x - 1) for x in degs_B) - 6 * h0_p1(-1)  # G(-1) sections (6O(-1) acyclic)
        tgt = h0_p1(d * deg_L - 1)
        rows.append({"cover_degree": d, "h0_G(-1)": src, "h0_L(-1)": tgt,
                     "h0_V(-1)_lower_bound": src - tgt})
    out["line_and_covers"] = rows
    out["all_line_pfaffians_forced_zero"] = all(r["h0_V(-1)_lower_bound"] >= 1 for r in rows)
    out["degree_one_curves_per_line"] = 6  # (-K_dP6)^2
    out["degree_one_cover_curves"] = 12 * 6
    out["degree_one_quotient_curves"] = 12 * 6 // 12
    # conics: class D_a + D_{a+1} (C^2 = 0, -K.C = 2)
    cdeg = [dp6_intersection(0, j) + dp6_intersection(1, j) for j in range(6)]
    c2 = sum(dp6_intersection(i, j) for i in (0, 1) for j in (0, 1))
    out["conic_self_intersection"] = c2
    out["conic_anticanonical_degree"] = sum(cdeg)
    out["conic_B_degrees"] = cdeg
    src = sum(h0_p1(x - 1) for x in cdeg + [0] * 6)
    tgt = h0_p1(sum(cdeg) - 1)
    out["conic_twisted_map_dims"] = [src, tgt]
    # count of conics: divisors of classes (1,H),(2,H),(1,H) on P1 x dP6, H^2 = 6
    out["conic_count_per_class"] = (1 + 2 + 1) * 6
    # Z12 action on the six conic classes {D_a + D_{a+1}} modulo D_a + D_{a+1} ~ D_{a+3} + D_{a+4}
    pi = core.permutation_from_AN()

    def cls(i, j):
        fac = i // 6
        a0 = min(i % 6, j % 6)
        if {i % 6, j % 6} == {0, 5}:
            a0 = 5
        return (fac, a0 % 3)

    classes = {(f, r) for f in (0, 1) for r in range(3)}
    start = (0, 0)
    orbit = {start}
    rep = {(f, r): (6 * f + r, 6 * f + (r + 1) % 6) for f, r in classes}
    cur = start
    for _ in range(12):
        i, j = rep[cur]
        cur = cls(pi[i], pi[j])
        orbit.add(cur)
    out["conic_classes"] = len(classes)
    out["deck_transitive_on_conic_classes"] = orbit == classes
    out["conic_quotient_count"] = len(classes) * out["conic_count_per_class"] // 12
    return out


def linear_equivalence_check():
    """D_a + D_{a+1} ~ D_{a+3} + D_{a+4} on dP6: difference is <u, n> for some u in M."""
    ok = True
    for a in range(6):
        diff = [0] * 6
        diff[a] += 1
        diff[(a + 1) % 6] += 1
        diff[(a + 3) % 6] -= 1
        diff[(a + 4) % 6] -= 1
        found = False
        for u0 in range(-3, 4):
            for u1 in range(-3, 4):
                if all(u0 * HEX[k][0] + u1 * HEX[k][1] == diff[k] for k in range(6)):
                    found = True
        ok = ok and found
    return ok


def hidden_wilson_class_count():
    """Homomorphisms Z12 -> E8 up to conjugacy: sum_i a_i s_i = 12 with E8 affine marks."""
    marks = (1, 2, 3, 4, 6, 5, 4, 3, 2)
    count = 0

    def rec(i, rem):
        nonlocal count
        if i == len(marks):
            if rem == 0:
                count += 1
            return
        for k in range(rem // marks[i] + 1):
            rec(i + 1, rem - k * marks[i])

    rec(0, 12)
    return count


def run_all():
    return {
        "persistence_vanishings": persistence_vanishings(),
        "stabilizer": stabilizer_analysis(),
        "stationary_point": stationary_point_check(),
        "alpha_prime_cubed": alpha_prime_cubed_check(),
        "corrected_spectrum_gauge": beta_and_helicities(0, 1),
        "paper_spectrum_gauge": beta_and_helicities(1, 0),
        "pfaffian_bookkeeping": pfaffian_bookkeeping(),
        "conic_classes_linear_equivalence": linear_equivalence_check(),
        "hidden_E8_wilson_classes": hidden_wilson_class_count(),
    }


if __name__ == "__main__":
    import json

    res = run_all()
    res["stabilizer"].pop("elements")
    print(json.dumps(res, indent=1, default=str))
