"""Probe 1.1 and probe 4: own transcription of BKZ (arXiv:2103.12728).

Sources read through alphaXiv: Eq. (3.3) helicity functions, (3.6)-(3.8)
one-loop GR (24H's F33/F34 labels are BKZ's (3.7)-(3.8) and Appendix F),
(4.1) low-energy expansion with sigma_k = (-1)^k (s^k+t^k+u^k)/k,
(4.5)/(4.13)/(4.14) physical matrices, (6.2), (6.11)-(6.13).  Units: K = 1,
a3 = beta_R3/(kappa/2) (tree single-minus g = a3/(stu), all-plus 10 a3 stu),
f0 multiplies s^4+t^4+u^4 in h so h_{4,0} = 2 f0.  Mandelstams follow BKZ
below (4.4): s = <12>[12], t = <14>[14], u = <13>[13].
"""

from fractions import Fraction as F
from itertools import permutations

from rational_poly import pmul, residues, residue_at_infinity, shift, padd, pscale, ppow


def ang(a, b):
    return F(a[0] * b[1] - a[1] * b[0])


def mandelstam(lam, lamt, i, j):
    return ang(lam[i], lam[j]) * ang(lamt[i], lamt[j])


def conserving(lam, lamt):
    return all(sum(F(a[x]) * b[y] for a, b in zip(lam, lamt)) == 0 for x in range(2) for y in range(2))


def solve_kinematics(lam, lamt12):
    """Fix squares 3, 4 from momentum conservation (contract with <4| and <3|)."""
    l1, l2, l3, l4 = lam
    t1, t2 = lamt12
    d = ang(l4, l3)
    t3 = tuple(-(ang(l4, l1) * t1[k] + ang(l4, l2) * t2[k]) / d for k in range(2))
    d = ang(l3, l4)
    t4 = tuple(-(ang(l3, l1) * t1[k] + ang(l3, l2) * t2[k]) / d for k in range(2))
    return (tuple(map(F, t1)), tuple(map(F, t2)), t3, t4)


KIN_24H = (((1, 0), (0, 1), (1, 1), (2, 3)), ((-4, -7), (-5, -10), (2, 1), (1, 3)))
OWN_LAM = ((1, 2), (3, -1), (2, 5), (-1, 4))
KIN_OWN = (OWN_LAM, solve_kinematics(OWN_LAM, ((2, 1), (1, -3))))
FACTOR_24H = (((1, 0), (0, 1), (1, 1), (1, 0)), ((-3, -4), (-2, -1), (2, 1), (1, 3)))


def stu(kin, order=(0, 1, 2, 3)):
    lam, lamt = kin
    i, j, k, l = order
    return (mandelstam(lam, lamt, i, j), mandelstam(lam, lamt, i, l), mandelstam(lam, lamt, i, k))


def prefactors(kin, order=(0, 1, 2, 3)):
    """BKZ (3.3) helicity prefactors for legs relabelled by `order`."""
    lam, lamt = kin
    a, b, c, d = order
    mhv = (ang(lam[b], lam[c]) * ang(lamt[a], lamt[d])) ** 4
    single = (ang(lamt[a], lamt[b]) * ang(lamt[a], lamt[d]) * ang(lam[a], lam[c])) ** 4
    allplus = (ang(lamt[a], lamt[b]) * ang(lamt[c], lamt[d]) / (ang(lam[a], lam[b]) * ang(lam[c], lam[d]))) ** 2
    return mhv, single, allplus


def h_loop(s, t, u):            # BKZ (3.8) over K
    return -(s * s + t * t + u * u) / 120


def g_loop(s, t, u):            # BKZ (3.7) over K
    return (s * s + t * t + u * u) / (360 * (s * t * u) ** 2)


def h_tree(s, t, u, a3=1, f0=0):
    return 10 * a3 * s * t * u + f0 * (s ** 4 + t ** 4 + u ** 4)


def g_tree(s, t, u, a3=1):
    return a3 / (s * t * u)


def crossing_checks(kin):
    s, t, u = stu(kin)
    assert s + t + u == 0
    _, single0, allplus0 = prefactors(kin)
    counts = {'all_plus': 0, 'single_minus': 0}
    for perm in permutations(range(4)):
        sp, tp, up = stu(kin, perm)
        _, single, allplus = prefactors(kin, perm)
        for fn in (h_loop, h_tree):
            assert allplus * fn(sp, tp, up) == allplus0 * fn(s, t, u)
        counts['all_plus'] += 1
        if perm[2] == 2:   # leg 3 is the negative-helicity leg
            for fn in (g_loop, g_tree):
                assert single * fn(sp, tp, up) == single0 * fn(s, t, u)
            counts['single_minus'] += 1
    return counts


def transcription():
    out = {}
    for name, kin in (('kinematics_24h', KIN_24H), ('kinematics_own', KIN_OWN)):
        assert conserving(*kin)
        s, t, u = stu(kin)
        out[name] = {'stu': [str(s), str(t), str(u)], 'F33_over_K': str(h_loop(s, t, u)),
                     'F34_over_K': str(g_loop(s, t, u)), 'permutation_checks': crossing_checks(kin)}
    return out


# ---------------------------------------------------------------- functionals
# Fixed transfer t = -q, crossing centre c = q/2, s = c + z, u = c - z.

def born_h_in_z(q, a3, f0):
    """Physical all-plus h (|prefactor| = 1) as a polynomial in z."""
    c = q / 2
    s, u = [c, F(1)], [c, F(-1)]
    stu_z = pscale(pmul(s, u), -q)
    quartic = padd(padd(ppow(s, 4), ppow(u, 4)), [q ** 4])
    return padd(pscale(stu_z, 10 * a3), pscale(quartic, f0))


def h_fourth_moment(q, a3, f0):
    poly = born_h_in_z(q, a3, f0)
    return poly[4] if len(poly) > 4 else F(0)


def g_zeroth_contour(q, a3):
    """Sum of residues of a3/(s t u)/(s - c) at s = 0, c, q (crossed poles kept)."""
    c = q / 2
    # a3/(s(-q)(q-s)(s-c)) = (a3/q) / (s (s-q) (s-c))
    res = residues([a3 / q], {F(0): 1, q: 1, c: 1})
    return res, sum(res.values())


def g_loop_contour(q):
    """Residues of g_loop(s)/(s-c) at fixed t=-q (double poles at 0 and q)."""
    c = q / 2
    # (s^2 + q^2 + (q-s)^2) / (360 q^2 s^2 (q-s)^2 (s-c))
    num = padd(padd(pmul([0, 1], [0, 1]), [q * q]), pmul([q, -1], [q, -1]))
    num = pscale(num, F(1) / (360 * q * q))
    res = residues(num, {F(0): 2, q: 2, c: 1})
    return res, sum(res.values()), residue_at_infinity(num, {F(0): 2, q: 2, c: 1})


def response_matrix(q):
    row_h = [h_fourth_moment(q, 1, 0), h_fourth_moment(q, 0, 1)]
    row_g = [g_zeroth_contour(q, F(1))[1], F(0)]   # f0 does not enter g at tree (BKZ 4.1)
    det = row_h[0] * row_g[1] - row_h[1] * row_g[0]
    rank = 2 if det else (1 if any(row_h + row_g) else 0)
    return [row_h, row_g], det, rank


def residue_triples():
    out = {}
    for q in (F(1, 4), F(1, 16)):
        loop, loop_sum, loop_inf = g_loop_contour(q)
        tree, tree_sum = g_zeroth_contour(q, F(1))
        c = q / 2
        out[str(q)] = {
            'loop_residues_0_c_q': [str(loop[F(0)]), str(loop[c]), str(loop[q])],
            'loop_triple_times_30q4': [str(x * 30 * q ** 4) for x in (loop[F(0)], loop[c], loop[q])],
            'loop_sum': str(loop_sum), 'loop_residue_at_infinity': str(loop_inf),
            'tree_residues_0_c_q': [str(tree[F(0)]), str(tree[c]), str(tree[q])],
            'tree_triple_times_q3': [str(x * q ** 3) for x in (tree[F(0)], tree[c], tree[q])],
            'tree_sum': str(tree_sum)}
    return out


# ------------------------------------------------------------ tree sewing (H07)

def sewing():
    """t-channel factorization of the single-minus a3 tree at 24H's point."""
    lam, lamt = FACTOR_24H
    assert conserving(lam, lamt)
    s, t, u = stu(FACTOR_24H)
    assert t == 0 and s * u != 0 and lam[0] == lam[3]
    _, single, _ = prefactors(FACTOR_24H)
    mhv, _, _ = prefactors(FACTOR_24H)
    residue_single = single / (s * u)              # lim t * a3 G/(stu), a3 = 1
    residue_double = mhv * s * u                   # lim t * <23>^4[14]^4 a3^2 su/t
    # Internal line P = p1 + p4 = lam1 (lamt1 + lamt4); -P flips the square spinor.
    lp = lam[0]
    tp = tuple(lamt[0][k] + lamt[3][k] for k in range(2))
    tm = tuple(-x for x in tp)
    left = ang(lamt[0], lamt[3]) * ang(lamt[3], tm) * ang(tm, lamt[0])        # R^3 (+,+,+)
    gr_right = (ang(lp, lam[2]) ** 3 / (ang(lam[2], lam[1]) * ang(lam[1], lp))) ** 2   # GR (P-, 2+, 3-)
    r3_right = ang(lam[1], lam[2]) * ang(lam[2], lp) * ang(lp, lam[1])          # R^3 (-,-,-)
    sewn_single = left ** 2 * gr_right
    sewn_double = (left * r3_right) ** 2
    return {'single_residue': str(residue_single), 'single_sewn': str(sewn_single),
            'single_ratio': str(residue_single / sewn_single),
            'double_residue': str(residue_double), 'double_sewn': str(sewn_double),
            'double_ratio': str(residue_double / sewn_double)}


def all_line_rebuild(kin, refs=((1, 3), (2, 1), (5, -7))):
    """Broedel-Dixon style all-line sum as transcribed by 24H, own code and kinematics."""
    lam, lamt = kin
    s, t, u = stu(kin)
    _, _, allplus = prefactors(kin)
    values = []
    for xi in refs:
        r = [ang(a, xi) ** 2 for a in lam]
        total = F(0)
        for i, j, k, l in permutations(range(4)):
            total += (ang(lamt[i], lamt[j]) ** 5 * ang(lamt[k], lamt[l]) ** 2 * r[i] * r[j]
                      / (ang(lam[i], lam[j]) * r[k] * r[l])) / 4
        values.append(total)
    ratios = [v / (s * t * u * allplus) for v in values]
    return {'reference_spinors': [list(x) for x in refs], 'ratio_to_stu_prefactor': list(map(str, ratios))}


# ---------------------------------------------------------- scalar control (H07)

def scalar_control(mass_squared=F(2), alpha=F(1, 1000)):
    """Parity-even scalar coupled to C+^2 and C-^2: f = a/(m^2-t), h = a sum x^4/(m^2-x)."""
    for kin in (KIN_24H, KIN_OWN):
        lam, lamt = kin
        s, t, u = stu(kin)
        _, _, allplus = prefactors(kin)
        # [12]^4[34]^4 = allplus * s^4 : the all-plus s-channel numerator.
        assert ang(lamt[0], lamt[1]) ** 4 * ang(lamt[2], lamt[3]) ** 4 == allplus * s ** 4
        # massless limit reproduces BKZ (4.1): -3 beta^2 stu
        assert sum(x ** 4 / (-x) for x in (s, t, u)) == -3 * s * t * u
    f00 = alpha / mass_squared
    # h = a sum x^4/m^2 + O(m^-4) and sigma_2^2 = (s^4+t^4+u^4)/2 -> h_{4,0} = 2 a/m^2
    h40 = 2 * alpha / mass_squared
    d = alpha * mass_squared ** 4      # s-channel residue in the forward block
    return {'mass_squared': str(mass_squared), 'alpha': str(alpha), 'f00_g0': str(f00), 'h40': str(h40),
            'bkz_6_2_k2_slack': str(2 * f00 - abs(h40)), 'saturates_6_2': 2 * f00 == abs(h40),
            'gram_eigenvalues': [str(F(0)), str(2 * d)]}


# --------------------------------------------------------- coupled cap (H08)

def psd2(a, b, c):
    return a >= 0 and c >= 0 and a * c - b * b >= 0


def cap_check(d, e, h, g, cap):
    p, r, k = d + h, 2 * e, 2 * g
    pairwise = (h * h <= min(d * d, (cap - d) ** 2)) and (g * g <= min(d * e, (cap - d) * (cap - e)))
    coupled = (0 <= d - h <= cap and psd2(p, k, r) and psd2(cap - p, -k, cap - r))
    return {'pairwise': pairwise, 'coupled': coupled, 'block_det': str(p * r - k * k),
            'cap_block_det': str((cap - p) * (cap - r) - k * k)}


def gram_necessity(samples=((1, 2, -1), (3, -1, 2), (F(1, 2), F(1, 3), F(-1, 5)))):
    """A sum of rank-one Grams v v^T (one per heavy state) meets the coupled block."""
    W = [[F(0)] * 3 for _ in range(3)]
    for v in samples:
        for i in range(3):
            for j in range(3):
                W[i][j] += F(v[i]) * F(v[j])
    minors = [W[0][0], W[0][0] * W[1][1] - W[0][1] ** 2,
              W[0][0] * (W[1][1] * W[2][2] - W[1][2] ** 2) - W[0][1] * (W[0][1] * W[2][2] - W[1][2] * W[0][2])
              + W[0][2] * (W[0][1] * W[1][2] - W[1][1] * W[0][2])]
    return all(m >= 0 for m in minors)


def coupled_caps():
    good = (F(1, 3), F(1, 5), F(1, 12), F(1, 20), F(1))
    bad = (F(1, 2), F(1, 4), F(-1, 4), F(1, 5), F(1))
    return {'good': cap_check(*good), 'bad': cap_check(*bad), 'gram_sum_psd': gram_necessity()}


def run():
    matrices = {}
    for q in (F(1, 4), F(1, 16), F(1, 2500), F(3, 7)):
        m, det, rank = response_matrix(q)
        matrices[str(q)] = {'matrix': [[str(x) for x in row] for row in m], 'det': str(det), 'rank': rank}
    return {'transcription': transcription(), 'response_matrix': matrices,
            'residue_triples': residue_triples(), 'sewing': sewing(),
            'all_line': {'kinematics_24h': all_line_rebuild(KIN_24H), 'kinematics_own': all_line_rebuild(KIN_OWN)},
            'scalar_control': scalar_control(), 'coupled_caps': coupled_caps()}


if __name__ == '__main__':
    import json
    print(json.dumps(run(), indent=1))
