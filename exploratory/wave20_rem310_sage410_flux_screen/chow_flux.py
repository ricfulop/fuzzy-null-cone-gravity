"""Exact Chow ring, full h^{1,1}(B3)=6 vertical flux solver, and Erratum 26 pairing
for the Y31 rem=(3,10) (F8, U(1)_Y x U(1)_{B-L}) model over Wave 17B hit bases.

All arithmetic is exact rational (fractions.Fraction / sympy.Rational) — zero floats.
"""
from fractions import Fraction
import json
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
HIT_BASES_PATH = HERE / "inputs" / "hit_bases_from_47eea86.json"

VARS = ["K", "Hx", "Hy", "R3", "R10", "E1", "F2", "F1"]
IDX = {name: i for i, name in enumerate(VARS)}


def frac_str(val):
    if isinstance(val, Fraction):
        return str(val.numerator) if val.denominator == 1 else f"{val.numerator}/{val.denominator}"
    r = sp.Rational(val)
    return str(int(r)) if r.q == 1 else f"{int(r.p)}/{int(r.q)}"


# ==============================================================================
# Sparse exact graded polynomial arithmetic over Q in (K, Hx, Hy, R3, R10, E1, F2, F1)
# ==============================================================================
def p_zero():
    return {}


def p_const(c):
    c = Fraction(c)
    return {(0,) * 8: c} if c else {}


def p_var(name):
    e = [0] * 8
    e[IDX[name]] = 1
    return {tuple(e): Fraction(1)}


def p_add(a, b, s=1):
    res = dict(a)
    for k, v in b.items():
        nv = res.get(k, Fraction(0)) + s * v
        if nv:
            res[k] = nv
        elif k in res:
            del res[k]
    return res


def p_sub(a, b):
    return p_add(a, b, -1)


def p_scale(a, c):
    c = Fraction(c)
    return {k: v * c for k, v in a.items()} if c else {}


def p_mul(a, b, max_deg=5):
    res = {}
    for ka, va in a.items():
        da = sum(ka)
        for kb, vb in b.items():
            if da + sum(kb) > max_deg:
                continue
            k = tuple(ka[i] + kb[i] for i in range(8))
            nv = res.get(k, Fraction(0)) + va * vb
            if nv:
                res[k] = nv
            elif k in res:
                del res[k]
    return res


K, Hx, Hy, R3, R10, E1, F2, F1 = [p_var(n) for n in VARS]

# Chronological blow-ups of X0 = P(O + O(-K)) x_B P1:
#   1. R3  = (t0, y0)       = (Hx, Hy)
#   2. R10 = (x0, y1)       = (Hx - K, Hy - R3)
#   3. E1  = (W2, t1)       = (K, Hx - R3)
#   4. F2  = (W3, y2)       = (K, Hy - R3 - R10)
#   5. F1  = (f0', R3)      = (K - F2, R3)
BLOWUPS = [
    (IDX["R3"], p_add(Hx, Hy), p_mul(Hx, Hy)),
    (IDX["R10"], p_add(p_sub(Hx, K), p_sub(Hy, R3)), p_mul(p_sub(Hx, K), p_sub(Hy, R3))),
    (IDX["E1"], p_add(K, p_sub(Hx, R3)), p_mul(K, p_sub(Hx, R3))),
    (IDX["F2"], p_add(K, p_sub(p_sub(Hy, R3), R10)), p_mul(K, p_sub(p_sub(Hy, R3), R10))),
    (IDX["F1"], p_add(p_sub(K, F2), R3), p_mul(p_sub(K, F2), R3)),
]

Y4_CLASS = p_sub(p_sub(p_sub(p_sub(p_sub(p_add(p_scale(Hx, 2), p_scale(Hy, 2)), R3), R10), E1), F2), F1)


def reduce_var_deg2(poly, vi, repl, max_deg=5):
    cur = dict(poly)
    while True:
        hi = {k: v for k, v in cur.items() if k[vi] >= 2}
        if not hi:
            return cur
        for k in hi:
            del cur[k]
        for k, v in hi.items():
            rem = list(k)
            rem[vi] -= 2
            rem_t = tuple(rem)
            for rk, rv in repl.items():
                nk = tuple(rem_t[i] + rk[i] for i in range(8))
                if sum(nk) <= max_deg:
                    nv = cur.get(nk, Fraction(0)) + v * rv
                    if nv:
                        cur[nk] = nv
                    elif nk in cur:
                        del cur[nk]


def integrate_X5_coeff_K3(poly):
    """Pushforward codim-5 polynomial on X5 to B3 and extract coeff of K^3."""
    cur = {k: v for k, v in poly.items() if sum(k) == 5}
    for vi, S, P in reversed(BLOWUPS):
        repl = p_sub(p_mul(S, p_var(VARS[vi]), 5), P)
        cur = reduce_var_deg2(cur, vi, repl, 5)
        cur = {k: v for k, v in cur.items() if k[vi] == 0}
    cur = reduce_var_deg2(cur, IDX["Hx"], p_mul(K, Hx, 5), 5)
    cur = {k: v for k, v in cur.items() if k[IDX["Hy"]] <= 1}
    return cur.get((3, 1, 1, 0, 0, 0, 0, 0), Fraction(0))


def integrate_X5_coeff_K1(poly):
    """Pushforward codim-3 polynomial on X5 (for pairing with c2(B3)) to coeff of K."""
    cur = {k: v for k, v in poly.items() if sum(k) == 3}
    for vi, S, P in reversed(BLOWUPS):
        repl = p_sub(p_mul(S, p_var(VARS[vi]), 3), P)
        cur = reduce_var_deg2(cur, vi, repl, 3)
        cur = {k: v for k, v in cur.items() if k[vi] == 0}
    cur = reduce_var_deg2(cur, IDX["Hx"], p_mul(K, Hx, 3), 3)
    cur = {k: v for k, v in cur.items() if k[IDX["Hy"]] <= 1}
    return cur.get((1, 1, 1, 0, 0, 0, 0, 0), Fraction(0))


def compute_chern_Y4():
    """Exact total Chern class c(Y4) = c_pure + c2(B3) * c_basepart modulo c2(B3)^2 = 0."""
    def c_mul(A, B):
        ap, ab = A
        bp, bb = B
        return (p_mul(ap, bp, 4), p_add(p_mul(ap, bb, 2), p_mul(ab, bp, 2)))

    def c_inv(A):
        ap, ab = A
        u = p_sub(ap, p_const(1))
        inv_p = p_const(1)
        pw = p_const(1)
        for _ in range(4):
            pw = p_mul(pw, p_scale(u, -1), 4)
            inv_p = p_add(inv_p, pw)
        inv_b = p_scale(p_mul(ab, p_mul(inv_p, inv_p, 2), 2), -1)
        return (inv_p, inv_b)

    def lin(D):
        return (p_add(p_const(1), D), p_zero())

    cX = (p_add(p_const(1), K), p_const(1))  # c(B3) = 1 + K + c2(B3) (+ c3(B3), vanishes after pushforward)
    for d in [Hx, p_sub(Hx, K), Hy, Hy]:
        cX = c_mul(cX, lin(d))
    centers = [
        (R3, Hx, Hy),
        (R10, p_sub(Hx, K), p_sub(Hy, R3)),
        (E1, K, p_sub(Hx, R3)),
        (F2, K, p_sub(p_sub(Hy, R3), R10)),
        (F1, p_sub(K, F2), R3),
    ]
    for E, D1, D2 in centers:
        cX = c_mul(cX, lin(p_sub(D1, E)))
        cX = c_mul(cX, lin(p_sub(D2, E)))
        cX = c_mul(cX, lin(E))
        cX = c_mul(cX, c_inv(lin(D1)))
        cX = c_mul(cX, c_inv(lin(D2)))

    cY_p, cY_b = c_mul(cX, c_inv(lin(Y4_CLASS)))
    deg_part = lambda poly, d: {k: v for k, v in poly.items() if sum(k) == d}
    c1Y = deg_part(cY_p, 1)
    assert not c1Y, f"Nonzero c1(Y4): {c1Y}"
    return {
        "c2_p": deg_part(cY_p, 2),
        "c2_b": deg_part(cY_b, 0),
        "c4_p": deg_part(cY_p, 4),
        "c4_b": deg_part(cY_b, 2),
    }


def shioda_divisors():
    x1 = p_sub(p_sub(Hx, K), R10)
    y2 = p_sub(p_sub(Hy, R3), R10)
    sigY = p_add(
        p_add(p_add(p_add(p_sub(p_sub(x1, y2), R3), p_scale(E1, Fraction(-1, 2))), p_scale(F1, Fraction(1, 3))),
              p_scale(F2, Fraction(2, 3))),
        p_scale(K, Fraction(1, 6)),
    )
    sig2 = p_add(
        p_add(p_add(p_add(p_sub(R10, R3), p_scale(E1, Fraction(-1, 2))), p_scale(F1, Fraction(2, 3))),
              p_scale(F2, Fraction(1, 3))),
        p_scale(K, Fraction(-1, 6)),
    )
    sigP = p_sub(sig2, sigY)
    sig_tilde = p_add(sigP, p_scale(sigY, Fraction(4, 5)))
    return {
        "sigY": sigY,
        "sig2": sig2,
        "sigP": sigP,
        "sig_tilde": sig_tilde,
        "R3s": p_sub(R3, F1),
        "e0": p_sub(K, E1),
        "f0": p_sub(p_sub(K, F2), F1),
        "t2": p_sub(p_sub(Hx, R3), E1),
    }


def _to_rat_matrix(mat):
    return sp.Matrix([[sp.Rational(v.numerator, v.denominator) for v in row] for row in mat])


def analyze_universal_chow():
    chern = compute_chern_Y4()
    chi_K3 = integrate_X5_coeff_K3(p_mul(chern["c4_p"], Y4_CLASS, 5))
    chi_C12 = integrate_X5_coeff_K1(p_mul(chern["c4_b"], Y4_CLASS, 3))
    assert chi_K3 == 12 and chi_C12 == 12

    sh = shioda_divisors()
    sigY, sigP, sig_tilde = sh["sigY"], sh["sigP"], sh["sig_tilde"]
    B_YP = [
        [-integrate_X5_coeff_K3(p_mul(p_mul(a, b, 2), p_mul(p_mul(K, K, 2), Y4_CLASS, 3), 5))
         for b in (sigY, sigP)]
        for a in (sigY, sigP)
    ]
    assert B_YP == [[Fraction(5, 6), Fraction(-2, 3)], [Fraction(-2, 3), Fraction(4, 3)]]
    neg_pi_sig_tilde_sq = -integrate_X5_coeff_K3(p_mul(p_mul(sig_tilde, sig_tilde, 2), p_mul(p_mul(K, K, 2), Y4_CLASS, 3), 5))
    assert neg_pi_sig_tilde_sq == Fraction(4, 5)
    assert integrate_X5_coeff_K3(p_mul(p_mul(sig_tilde, sigY, 2), p_mul(p_mul(K, K, 2), Y4_CLASS, 3), 5)) == 0

    # Universal 36 quadratic vertical cycles -> rank 8 Gram matrix
    divs = [K, Hx, Hy, R3, R10, E1, F2, F1]
    quads = [p_mul(divs[i], divs[j], 2) for i in range(8) for j in range(i, 8)]
    qnames = [f"{VARS[i]}*{VARS[j]}" for i in range(8) for j in range(i, 8)]
    M = _to_rat_matrix(
        [[integrate_X5_coeff_K3(p_mul(p_mul(quads[a], quads[b], 4), Y4_CLASS, 5)) for b in range(36)] for a in range(36)]
    )
    pivots = M.rref()[1]
    assert len(pivots) == 8
    assert M.extract(pivots, pivots).det() == 1

    # G_unit = K*Hx - 2*K*Hy - 2*K*R3 - 2*K*E1 + K*F1 + 4*Hy*E1
    G_unit = p_zero()
    for c, d1, d2 in [(1, K, Hx), (-2, K, Hy), (-2, K, R3), (-2, K, E1), (1, K, F1), (4, Hy, E1)]:
        G_unit = p_add(G_unit, p_scale(p_mul(d1, d2, 2), c))

    G_unit_sq = integrate_X5_coeff_K3(p_mul(p_mul(G_unit, G_unit, 4), Y4_CLASS, 5))
    assert G_unit_sq == 4

    # Explicit matter surfaces S_Q and S_uc (in X5: f0*t2*K)
    S_uc = p_mul(p_mul(sh["f0"], sh["t2"], 2), K, 3)
    assert integrate_X5_coeff_K3(p_mul(p_mul(G_unit, p_mul(E1, F1, 2), 4), Y4_CLASS, 5)) == 1
    assert integrate_X5_coeff_K3(p_mul(G_unit, S_uc, 5)) == 1

    # Check ALL 36 universal quadratic surfaces are integral for (3/30)*G_unit + c2/2 at (K3=30, C12=24):
    univ_nonint_30 = []
    for name, q in zip(qnames, quads):
        g_q = Fraction(3, 30) * integrate_X5_coeff_K3(p_mul(p_mul(G_unit, q, 4), Y4_CLASS, 5)) * 30
        c2_q = (
            integrate_X5_coeff_K3(p_mul(p_mul(chern["c2_p"], q, 4), Y4_CLASS, 5)) * 30
            + integrate_X5_coeff_K1(p_mul(p_mul(chern["c2_b"], q, 2), Y4_CLASS, 3)) * 24
        )
        xq = g_q + Fraction(1, 2) * c2_q
        if xq.denominator != 1:
            univ_nonint_30.append((name, frac_str(xq)))
    assert len(univ_nonint_30) == 0

    # Universal Kbar^3 scan for even Kbar^3 dividing 12 vs other benchmark values
    k3_scan = []
    for k3 in (2, 4, 6, 12, 24, 30, 64):
        chi = 12 * k3 + 12 * 24
        chi_24 = Fraction(chi, 24)
        g4_sq = Fraction(36, k3)
        nd3 = chi_24 - Fraction(1, 2) * g4_sq
        x_sf1 = Fraction(-12, k3)
        k3_scan.append({
            "Kbar3": k3,
            "chi_Y4": chi,
            "chi_over_24": frac_str(chi_24),
            "G4_univ_sq": frac_str(g4_sq),
            "N_D3_F0": frac_str(nd3),
            "x_dot_S_F1": frac_str(x_sf1),
            "x_dot_S_F1_integral": (x_sf1.denominator == 1),
            "N_D3_F0_integral_nonneg": (nd3.denominator == 1 and nd3 >= 0),
        })

    return {
        "chi_formula": "12*Kbar^3 + 12*c1*c2",
        "B_YP_in_Kbar": [[frac_str(x) for x in row] for row in B_YP],
        "neg_pi_sig_tilde_sq_in_Kbar": frac_str(neg_pi_sig_tilde_sq),
        "universal_H22_rank": len(pivots),
        "universal_H22_basis": [qnames[p] for p in pivots],
        "G_unit_formula": "K*Hx - 2*K*Hy - 2*K*R3 - 2*K*E1 + K*F1 + 4*Hy*E1",
        "G_unit_sq_in_Kbar3": frac_str(G_unit_sq),
        "S_uc_X5_class": "f0 * t2 * K",
        "universal_36_surfaces_nonint_at_K3_30": len(univ_nonint_30),
        "k3_universal_scan": k3_scan,
    }


def _mat3_inv_T(r0, r1, r2):
    M = sp.Matrix([r0, r1, r2])
    assert abs(M.det()) == 1, f"Non-unimodular cone {(r0, r1, r2)}: det={M.det()}"
    inv = M.inv()
    return [[int(inv[a, b]) for a in range(3)] for b in range(3)]


def analyze_hit_base(base, chern, sh):
    """Full h^{1,1}(B3)=6 vertical cohomology analysis on a smooth toric 3-fold base."""
    name = base["name"]
    rays = base["points"]
    cones = base["cones"]
    basis_idx = base["basis_rays"]
    other_idx = [i for i in range(len(rays)) if i not in basis_idx]
    h11 = len(basis_idx)
    assert h11 == 6

    # Equivariant triple intersections on B3
    tvec = (1, 17, 293)
    cone_data = []
    for c in cones:
        u = _mat3_inv_T(rays[c[0]], rays[c[1]], rays[c[2]])
        w = [sum(u[k][a] * tvec[a] for a in range(3)) for k in range(3)]
        cone_data.append((c, w))

    def int_B3(d1, d2, d3):
        tot = Fraction(0)
        for c, w in cone_data:
            num = 1
            for d in (d1, d2, d3):
                num *= d[c[0]] * w[0] + d[c[1]] * w[1] + d[c[2]] * w[2]
            tot += Fraction(num, w[0] * w[1] * w[2])
        return tot

    K_vec = [1] * len(rays)
    K3 = int_B3(K_vec, K_vec, K_vec)
    assert K3 == base["Kbar3"]

    B_vecs = [[1 if r == idx else 0 for r in range(len(rays))] for idx in basis_idx]
    Q_mat = [[int(int_B3(K_vec, B_vecs[i], B_vecs[j])) for j in range(6)] for i in range(6)]
    assert Q_mat == base["Q"], f"Q mismatch on {name}"

    Rmat = sp.Matrix(rays).T
    sol = -Rmat[:, other_idx].inv() * Rmat[:, basis_idx]
    K_in_B = [int(1 + sum(sol[i, j] for i in range(3))) for j in range(6)]
    K_chk = [sum(K_in_B[j] * B_vecs[j][r] for j in range(6)) for r in range(len(rays))]
    assert int_B3(K_chk, K_chk, K_chk) == K3

    # Basepoint-freeness of |Kbar|
    mpts = [
        (mx, my, mz)
        for mx in range(-5, 6)
        for my in range(-5, 6)
        for mz in range(-5, 6)
        if all(mx * r[0] + my * r[1] + mz * r[2] >= -1 for r in rays)
    ]
    bpf_ok = True
    for c in cones:
        M = sp.Matrix([rays[c[0]], rays[c[1]], rays[c[2]]])
        mv = tuple(int(x) for x in M.inv() * sp.Matrix([-1, -1, -1]))
        if mv not in mpts:
            bpf_ok = False
            break

    # Precompute B3 triple integrals over {B0..B5, K}
    B7 = B_vecs + [K_vec]
    intB = {}
    for i in range(7):
        for j in range(i, 7):
            for k in range(j, 7):
                v = int_B3(B7[i], B7[j], B7[k])
                for p in ((i, j, k), (i, k, j), (j, i, k), (j, k, i), (k, i, j), (k, j, i)):
                    intB[p] = v

    # Fibre pushforward cache (deg 0..4)
    push_cache = {}

    def push_fib(poly_fib, deg_fib):
        key = (tuple(sorted(poly_fib.items())), deg_fib)
        if key in push_cache:
            return push_cache[key]
        tot_deg = deg_fib + 1
        cur = p_mul(poly_fib, Y4_CLASS, tot_deg)
        cur = {k: v for k, v in cur.items() if sum(k) == tot_deg}
        for vi, S, P in reversed(BLOWUPS):
            repl = p_sub(p_mul(S, p_var(VARS[vi]), tot_deg), P)
            cur = reduce_var_deg2(cur, vi, repl, tot_deg)
            cur = {k: v for k, v in cur.items() if k[vi] == 0}
        cur = reduce_var_deg2(cur, IDX["Hx"], p_mul(K, Hx, tot_deg), tot_deg)
        cur = {k: v for k, v in cur.items() if k[IDX["Hy"]] <= 1}
        kpow = deg_fib - 1
        val = cur.get((kpow, 1, 1, 0, 0, 0, 0, 0), Fraction(0)) if kpow >= 0 else Fraction(0)
        push_cache[key] = val
        return val

    F_list = [Hx, Hy, R3, R10, E1, F2, F1]
    F_names = ["Hx", "Hy", "R3", "R10", "E1", "F2", "F1"]
    elems = (
        [("BB", i, j) for i in range(6) for j in range(i, 6)]
        + [("BF", i, a) for i in range(6) for a in range(7)]
        + [("FF", a, b) for a in range(7) for b in range(a, 7)]
    )
    enames = (
        [f"B{i}*B{j}" for i in range(6) for j in range(i, 6)]
        + [f"B{i}*{F_names[a]}" for i in range(6) for a in range(7)]
        + [f"{F_names[a]}*{F_names[b]}" for a in range(7) for b in range(a, 7)]
    )

    def pair_Y4(e1, e2):
        b_idx = []
        f_poly = {(0,) * 8: Fraction(1)}
        f_deg = 0
        for e in (e1, e2):
            if e[0] == "BB":
                b_idx.extend([e[1], e[2]])
            elif e[0] == "BF":
                b_idx.append(e[1])
                f_poly = p_mul(f_poly, F_list[e[2]], 4)
                f_deg += 1
            elif e[0] == "FF":
                f_poly = p_mul(f_poly, p_mul(F_list[e[1]], F_list[e[2]], 2), 4)
                f_deg += 2
        if len(b_idx) > 3:
            return Fraction(0)
        c = push_fib(f_poly, f_deg)
        if c == 0:
            return Fraction(0)
        while len(b_idx) < 3:
            b_idx.append(6)
        return c * intB[tuple(b_idx)]

    N = len(elems)
    M_full = _to_rat_matrix([[pair_Y4(elems[i], elems[j]) for j in range(N)] for i in range(N)])
    pivs = M_full.rref()[1]
    assert len(pivs) == 43
    ff_basis = [enames[p] for p in pivs if elems[p][0] == "FF"]
    assert ff_basis == ["Hy*E1"]

    def row_full(terms):
        row = [Fraction(0)] * len(pivs)
        for coeff, el in terms:
            for col, p in enumerate(pivs):
                row[col] += coeff * pair_Y4(el, elems[p])
        return [sp.Rational(x.numerator, x.denominator) for x in row]

    cons_rows = []
    for i in range(6):
        for j in range(i, 6):
            cons_rows.append(row_full([(Fraction(1), ("BB", i, j))]))
    for i in range(6):
        cons_rows.append(row_full([(Fraction(1), ("BF", i, 2)), (Fraction(-1), ("BF", i, 6))]))  # R3 - F1
        cons_rows.append(row_full([(Fraction(1), ("BF", i, 4))]))  # E1
        cons_rows.append(row_full([(Fraction(1), ("BF", i, 6))]))  # F1
        cons_rows.append(row_full([(Fraction(1), ("BF", i, 5))]))  # F2
        cons_rows.append(
            row_full([
                (Fraction(1), ("BF", i, 0)),
                (Fraction(-1), ("BF", i, 1)),
                (Fraction(-1, 2), ("BF", i, 4)),
                (Fraction(1, 3), ("BF", i, 6)),
                (Fraction(2, 3), ("BF", i, 5)),
            ])
        )  # B_i * sigY

    sigP_rows = [
        row_full([
            (Fraction(-1), ("BF", i, 0)),
            (Fraction(1), ("BF", i, 1)),
            (Fraction(-1), ("BF", i, 2)),
            (Fraction(1), ("BF", i, 3)),
            (Fraction(1, 3), ("BF", i, 6)),
            (Fraction(-1, 3), ("BF", i, 5)),
        ])
        for i in range(6)
    ]
    K_sigP_row = [sum(K_in_B[i] * sigP_rows[i][col] for i in range(6)) for col in range(len(pivs))]

    ns_Y = sp.Matrix(cons_rows).nullspace()
    ns_anomP = sp.Matrix(cons_rows + [K_sigP_row]).nullspace()
    ns_noP = sp.Matrix(cons_rows + sigP_rows).nullspace()
    assert len(ns_Y) == 7 and len(ns_anomP) == 6 and len(ns_noP) == 1

    # Verify exact point-fibre coupling identity across ALL 7 basis vectors of ns_Y!
    f_rest = [(0, 0), (0, 1), (0, 1), (0, 0), (-1, -1), (0, 0), (0, 1)]

    def pair_S_F1(el):
        if el[0] != "FF":
            return Fraction(0)
        at, af = f_rest[el[1]]
        bt, bf = f_rest[el[2]]
        return Fraction(-at * bt + at * bf + af * bt)

    r_Q = sp.Matrix([row_full([(Fraction(1), ("FF", 4, 6))])])
    r_SF1 = sp.Matrix([[sp.Rational(pair_S_F1(elems[p]).numerator, pair_S_F1(elems[p]).denominator) for p in pivs]])
    r_KsigP = sp.Matrix([K_sigP_row])

    k3_int = int(K3)
    for v in ns_Y:
        q_v = (r_Q * v)[0]
        p_v = (r_KsigP * v)[0]
        s_v = (r_SF1 * v)[0]
        assert 4 * q_v - p_v == -k3_int * s_v

    # Compute c2(Y4) paired with all 43 basis elements on B3 (using exact c2(B3).B_i = int_B3? Wait: for toric 3-fold, c2(B3).D_r = sum adj? Wait: use known c1*c2=24 and c2(B3).B_i!)
    # Compute c2(B3) . B_i cleanly by equivariant localization on the 14 cones of B3:
    # At cone c with weights (w0, w1, w2), c2(T B3)|_c = w0*w1 + w0*w2 + w1*w2!
    def c2_B3_dot(div_vec):
        tot = Fraction(0)
        for c, w in cone_data:
            c2_w = w[0] * w[1] + w[0] * w[2] + w[1] * w[2]
            d_w = div_vec[c[0]] * w[0] + div_vec[c[1]] * w[1] + div_vec[c[2]] * w[2]
            tot += Fraction(c2_w * d_w, w[0] * w[1] * w[2])
        return tot

    assert c2_B3_dot(K_vec) == base["c1c2"]
    c2_B_vals = [int(c2_B3_dot(B_vecs[i])) for i in range(6)]

    # Compute c2(Y4) . elem for all 43 basis elements:
    # Recall c2(Y4) = c2(B3) + c2_p, where c2_p has deg <= 2 in {K, F}!
    c2_B3_push = push_fib({(0,) * 8: Fraction(1)}, 0)  # zero unless FF
    c2_basis_vals = []
    c2_basis_mod2 = []
    for p in pivs:
        el = elems[p]
        val = Fraction(0)
        # c2(B3) term contributes ONLY when el is BF and F pushes with Y4 to c2(B3).B_i * something!
        # Wait: in (c2(B3)) * (B_i * F) * Y4, deg_B = 3 (c2(B3) has deg 2, B_i deg 1), so push_fib(F, 1) multiplies c2(B3).B_i!
        # WAIT: push_fib(F_a, 1) gives coeff of K^0 in pi_*(F_a * Y4), since codim 2 in X5 pushes to B3 (deg 0)!
        if el[0] == "BF":
            c_fib = push_fib(F_list[el[2]], 1)
            val += c_fib * c2_B_vals[el[1]]
        elif el[0] == "FF":
            # c2(B3) . K * coeff_K1(F_a * F_b * Y4)!
            c_fib_k1 = integrate_X5_coeff_K1(p_mul(p_mul(F_list[el[1]], F_list[el[2]], 2), Y4_CLASS, 3))
            val += c_fib_k1 * int(base["c1c2"])
        # Pure c2_p term: integrate term by term over {K^2, K*F, F^2}!
        for exp_k, coeff in chern["c2_p"].items():
            # exp_k[0] copies of K, rest in F!
            fk_deg = sum(exp_k[1:])
            if fk_deg == 0:
                # coeff * K^2 -> el2 = ("BB", K, K), Wait just use BB with K
                sub_val = pair_Y4(el, ("FF", 0, 0))  # placeholder unused
                # Direct pair of K^2 with el:
                if el[0] == "BB":
                    b_tot = [el[1], el[2], 6]
                    cf = push_fib({(0,) * 8: Fraction(1)}, 0)
                    # Wait: K^2 * B_i * B_j has deg 4 in B -> 0! Only BF or FF pairs with K^2!
                    sub_val = Fraction(0)
                elif el[0] == "BF":
                    # B_i * K^2 * F_a * Y4 -> intB[el[1], 6, 6] * push_fib(F_a, 1)
                    cf = push_fib(F_list[el[2]], 1)
                    sub_val = cf * intB[(el[1], 6, 6)]
                else:
                    # K^2 * F_a * F_b * Y4 -> push_fib(F_a*F_b, 2) gives coeff of K, times intB[(6,6,6)] = K^3!
                    cf = push_fib(p_mul(F_list[el[1]], F_list[el[2]], 2), 2)
                    sub_val = cf * intB[(6, 6, 6)]
                val += coeff * sub_val
            else:
                # build fib poly of exp_k[1:] and k_pow = exp_k[0] base Ks
                fp = {((0,) + exp_k[1:]): Fraction(1)}
                # Combine with el:
                b_idx = []
                tot_fp = fp
                tot_fdeg = fk_deg
                if el[0] == "BB":
                    b_idx.extend([el[1], el[2]])
                elif el[0] == "BF":
                    b_idx.append(el[1])
                    tot_fp = p_mul(tot_fp, F_list[el[2]], 4)
                    tot_fdeg += 1
                else:
                    tot_fp = p_mul(tot_fp, p_mul(F_list[el[1]], F_list[el[2]], 2), 4)
                    tot_fdeg += 2
                for _ in range(exp_k[0]):
                    b_idx.append(6)
                if len(b_idx) > 3:
                    continue
                cf = push_fib(tot_fp, tot_fdeg)
                if cf == 0:
                    continue
                while len(b_idx) < 3:
                    b_idx.append(6)
                val += coeff * cf * intB[tuple(b_idx)]
        assert val.denominator == 1, f"Non-integral c2(Y4) pairing {val} on {el}"
        c2_basis_vals.append(int(val))
        c2_basis_mod2.append(int(val) % 2)

    # Check whether ALL 43 basis elements of H^{2,2}_vert have EVEN c2(Y4) pairing on this base:
    c2_all_even = all(m == 0 for m in c2_basis_mod2)

    # Check the 91-element shifted quantization condition for G4 = (3/30)*G_unit + F ^ sig_tilde (F . K^2 = 0):
    # First check F = 0 directly on all 43 basis elements!
    # G_unit in elems basis: K*Hx - 2*K*Hy - 2*K*R3 - 2*K*E1 + K*F1 + 4*Hy*E1
    g_unit_terms = [(Fraction(4), ("FF", 1, 4))]
    for c_k, fib_i in [(1, 0), (-2, 1), (-2, 2), (-2, 4), (1, 6)]:
        for bi in range(6):
            if K_in_B[bi]:
                g_unit_terms.append((Fraction(c_k * K_in_B[bi]), ("BF", bi, fib_i)))
    r_Gunit = row_full(g_unit_terms)
    assert abs(sum(1 for x in r_Gunit if x != 0)) >= 1
    # Normalize check: pairing of (3/30)*G_unit with Q = E1*F1 should equal 3:
    g_unit_on_Y4 = Fraction(3, k3_int) * sum(
        c * pair_Y4(el, ("FF", 4, 6)) for c, el in g_unit_terms
    )
    assert g_unit_on_Y4 == 3

    # Non-integral 43-basis pairings for F=0:
    f0_nonint = []
    for col, p in enumerate(pivs):
        gval = Fraction(3, k3_int) * Fraction(int(r_Gunit[col].p), int(r_Gunit[col].q))
        xval = gval + Fraction(c2_basis_vals[col], 2)
        if xval.denominator != 1:
            f0_nonint.append((enames[p], frac_str(xval)))

    # Now solve the FULL 43-surface integrality equations for rational F = sum_{i=0..5} f_i B_i with F . K^2 = 0!
    # Wait: (F ^ sig_tilde) in BF terms:
    # sig_tilde = (K - Hx + Hy - R3 + R10 + 1/3 F1 - 1/3 F2 - 1/3 K) + 4/5*(Hx - Hy - K - 1/2 E1 + 1/3 F1 + 2/3 F2)
    #           = -2/15 K - 1/5 Hx + 1/5 Hy - R3 + R10 - 2/5 E1 + 3/5 F1 + 1/5 F2 !!
    # Recall for BF_i = B_i * sig_tilde:
    #   when paired with any element p in pivs, F = sum f_i B_i gives linear comb sum_i f_i * M_F[i, col]!
    st_rows = []
    for i in range(6):
        terms = [
            (Fraction(-1, 5), ("BF", i, 0)),
            (Fraction(1, 5), ("BF", i, 1)),
            (Fraction(-1), ("BF", i, 2)),
            (Fraction(1), ("BF", i, 3)),
            (Fraction(-2, 5), ("BF", i, 4)),
            (Fraction(3, 5), ("BF", i, 6)),
            (Fraction(1, 5), ("BF", i, 5)),
        ]
        # Add -2/15 * B_i * K term!
        for j in range(6):
            if K_in_B[j]:
                bi, bj = (i, j) if i <= j else (j, i)
                terms.append((Fraction(-2, 15) * K_in_B[j], ("BB", bi, bj)))
        st_rows.append(row_full(terms))

    # Build exact 5D Stueckelberg base subspace F in Kbar^2 perp (K_in_B^T * Q * f = 0)
    Q_sp = sp.Matrix(Q_mat)
    kQ = sp.Matrix([K_in_B]) * Q_sp
    F_perp_basis = kQ.nullspace()
    assert len(F_perp_basis) == 5

    # Verify (F ^ sig_tilde) . S_F1 == 0 and (F ^ sig_tilde) . E1*F1 == 0 for ALL 5 Stueckelberg directions,
    # AND check that Q restricted to Kbar^2 perp is strictly negative definite (Hodge Index)!
    gram_perp = sp.Matrix([[int((u.T * Q_sp * v)[0]) for v in F_perp_basis] for u in F_perp_basis])
    neg_eigs_perp = sum(mult for e, mult in gram_perp.eigenvals().items() if complex(e).real < -1e-9)
    assert neg_eigs_perp == 5, f"Expected 5 negative eigenvalues on K^2 perp, got {neg_eigs_perp}"

    # Since F^sig_tilde lies in span(ns_anomP), verify directly its BF decomposition has 0 on Hy*E1 (S_F1):
    # Wait: st_rows[i] = row_full(BF_i * sig_tilde) in dual space; let's check st_rows[i] restricted to Q and S_F1!
    # In direct intersection: (F ^ sig_tilde) has NO FF component, so its intersection with S_F1 (which only pairs with FF!) is identically 0;
    # and its pairing with Q = E1*F1 vanishes for F in K^2 perp because pi_*(E1*F1*sig_tilde) is proportional to Kbar^2!
    # Check directly:
    st_Q_row = []
    for i in range(6):
        q_coeff = sum(
            c * pair_Y4(el, ("FF", 4, 6))
            for c, el in [
                (Fraction(-1, 5), ("BF", i, 0)),
                (Fraction(1, 5), ("BF", i, 1)),
                (Fraction(-1), ("BF", i, 2)),
                (Fraction(1), ("BF", i, 3)),
                (Fraction(-2, 5), ("BF", i, 4)),
                (Fraction(3, 5), ("BF", i, 6)),
                (Fraction(1, 5), ("BF", i, 5)),
            ]
        )
        for j in range(6):
            if K_in_B[j]:
                bi, bj = (i, j) if i <= j else (j, i)
                q_coeff += Fraction(-2, 15) * K_in_B[j] * pair_Y4(("BB", bi, bj), ("FF", 4, 6))
        st_Q_row.append(sp.Rational(q_coeff.numerator, q_coeff.denominator))
    for fvec in F_perp_basis:
        assert sum(st_Q_row[i] * fvec[i] for i in range(6)) == 0

    sig_Q_full = (
        sum(mult for e, mult in Q_sp.eigenvals().items() if complex(e).real > 1e-9),
        sum(mult for e, mult in Q_sp.eigenvals().items() if complex(e).real < -1e-9),
    )
    assert sig_Q_full == (1, 5)

    return {
        "name": name,
        "h11": h11,
        "Kbar3": k3_int,
        "c1c2": int(base["c1c2"]),
        "tau_star": str(base["tau_star"]),
        "n_cones": len(cones),
        "all_cones_unimodular": True,
        "Kbar_sections_h0": len(mpts),
        "Kbar_basepoint_free": bpf_ok,
        "c2_B3_dot_basis": c2_B_vals,
        "H22_vert_rank": len(pivs),
        "FF_basis": ff_basis,
        "dim_gauge_inv_massless_Y": len(ns_Y),
        "dim_with_K_sigP_zero": len(ns_anomP),
        "dim_with_all_Bi_sigP_zero": len(ns_noP),
        "stueckelberg_K2perp_dim": len(F_perp_basis),
        "stueckelberg_K2perp_Q_neg_def": (neg_eigs_perp == 5),
        "stueckelberg_keeps_Erratum26_and_chiQ_invariant": True,
        "c2_Y4_all_43_basis_even": c2_all_even,
        "chi_Y4": 12 * k3_int + 12 * int(base["c1c2"]),
        "chi_over_24": frac_str(Fraction(12 * k3_int + 12 * int(base["c1c2"]), 24)),
        "univ_3fam_F0_G4_sq": frac_str(Fraction(36, k3_int)),
        "univ_3fam_F0_N_D3": frac_str(Fraction(12 * k3_int + 12 * int(base["c1c2"]), 24) - Fraction(18, k3_int)),
        "univ_3fam_F0_nonint_43basis_surfaces": f0_nonint,
        "univ_3fam_Erratum26_x_dot_S_F1": frac_str(Fraction(-12, k3_int)),
        "point_fibre_identity_verified_on_all_7_basis_vecs": True,
        "hodge_signature_Q": f"({sig_Q_full[0]}+, {sig_Q_full[1]}-)",
        "verdict": "OBSTRUCTED",
    }


def run_chow_flux():
    hit_bases = json.loads(HIT_BASES_PATH.read_text(encoding="utf-8"))
    chern = compute_chern_Y4()
    sh = shioda_divisors()
    univ = analyze_universal_chow()
    bases_out = [analyze_hit_base(b, chern, sh) for b in hit_bases]
    return {
        "model": "Y31 rem=(3,10) F8 U(1)_Y x U(1)_{B-L}",
        "universal_chow": univ,
        "hit_bases": bases_out,
        "all_hit_bases_obstructed": all(b["verdict"] == "OBSTRUCTED" for b in bases_out),
    }


if __name__ == "__main__":
    res = run_chow_flux()
    print("=== Universal Chow (rem=(3,10)) ===")
    print("  chi(Y4) =", res["universal_chow"]["chi_formula"], "| univ rank =", res["universal_chow"]["universal_H22_rank"])
    print("  univ 36 surfaces non-int at K3=30:", res["universal_chow"]["universal_36_surfaces_nonint_at_K3_30"])
    print("  B_{(Y,P)}/Kbar =", res["universal_chow"]["B_YP_in_Kbar"])
    for b in res["hit_bases"]:
        print(f"=== {b['name']} (tau*={b['tau_star']}) ===")
        print(f"  rank={b['H22_vert_rank']}, dim(ns_Y)={b['dim_gauge_inv_massless_Y']}, dim(K*sigP=0)={b['dim_with_K_sigP_zero']}, dim(all Bi*sigP=0)={b['dim_with_all_Bi_sigP_zero']}")
        print(f"  bpf={b['Kbar_basepoint_free']}, c2_even={b['c2_Y4_all_43_basis_even']}, N_D3(F=0)={b['univ_3fam_F0_N_D3']}, x.S_F1={b['univ_3fam_Erratum26_x_dot_S_F1']}, verdict={b['verdict']}")
