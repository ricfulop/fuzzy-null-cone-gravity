"""Probe 1.2: is the a3 cancellation an artifact of the chosen functionals?

Degree-counting lemma (auditor's).  In BKZ physical normalization (4.5),
(4.13)-(4.14) the a3-linear tree terms are polynomials of degree 2 in the
dispersion variable: 10 a3 stu (all-plus entry h) and 2 a3 stu (single-minus
entry 2 s^2 t^2 u^2 g).  A low-energy contour functional with a rational
kernel K decaying like x^-(2k+1) and all poles inside the contour (crossed
poles retained) equals -Res_inf(K P), which vanishes for deg P <= 2k-1.  So
every functional that converges under BKZ's Regge bound (4.23) (k >= 2 in
(4.24)) is blind to a3 at tree level: every s-derivative, every smearing in
the transfer (impact-parameter or improved combinations), and both the
all-plus and single-minus rows.  Only k = 1 (B_1, a stronger Regge bound) or
a one-loop dressing escapes.  The MHV entry carries a3 only quadratically.
"""

from fractions import Fraction as F
import math

from rational_poly import padd, pmul, pscale, ppow, residues, residue_at_infinity


def a3_polynomial_in_t(s, row):
    """a3-linear physical entry at fixed s as a polynomial in t (u = -s-t)."""
    weight = {'all_plus_h': 10, 'single_minus_2s2t2u2g': 2}[row]
    # s t u = s t (-s - t) = -s^2 t - s t^2
    return [F(0), -weight * s * s, -weight * s]


def bkz_bk(s, k, poly):
    """BKZ (4.24)/(4.25) low-energy arc: sum of residues of P(t)/(t (t(s+t))^k)."""
    poles = {F(0): k + 1, -s: k} if s != 0 else {F(0): 2 * k + 1}
    res = residues(poly, poles)
    total = sum(res.values())
    assert total == -residue_at_infinity(poly, poles)
    return total


def bk_table():
    rows = {}
    samples = (F(1, 3), F(-1, 5), F(2, 7), F(1, 11), F(-3, 13), F(5, 17), F(1, 19), F(-7, 23))
    for row in ('all_plus_h', 'single_minus_2s2t2u2g'):
        for k in (1, 2, 3, 4):
            values = [bkz_bk(s, k, a3_polynomial_in_t(s, row)) for s in samples]
            rows[f'{row}|k={k}'] = [str(v) for v in values]
    return {'s_samples': [str(s) for s in samples], 'values': rows}


def bk_identically(k, row):
    """B_k(s) for the a3 term is a rational function of s; decide it exactly.

    The residue sum is a rational function in s of degree < 12 after clearing
    s^(2k+1); vanishing at 40 distinct points proves it is identically zero,
    and for k = 1 an exact linear fit is checked at the same points.
    """
    points = [F(n, 7) for n in range(1, 41)]
    values = [bkz_bk(s, k, a3_polynomial_in_t(s, row)) for s in points]
    if all(v == 0 for v in values):
        return 'identically 0 (all s-derivatives vanish)'
    slope = values[0] / points[0]
    if all(v == slope * s for v, s in zip(values, points)):
        return f'{slope} * s'
    return 'nonzero'


def crossing_symmetric_moments(q):
    """Fixed t = -q, s = c+z: z^n coefficients of 10 stu (kernel 1/z^(n+1))."""
    c = q / 2
    s, u = [c, F(1)], [c, F(-1)]
    poly = pscale(pmul(s, u), -10 * q)
    out = {}
    for n in range(0, 7):
        coefficient = poly[n] if n < len(poly) else F(0)
        out[f'z^{n}'] = {'coefficient': str(coefficient), 'kernel_decay': n + 1,
                         'class': 'B_1 or weaker (needs Regge < s^1)' if n + 1 < 5 else 'B_k>=2 (BKZ 4.23 enough)'}
    return out


def generic_kernels():
    """Random admissible kernels: poles at the crossed points and inside the arc."""
    out = []
    q = F(1, 4)
    c = q / 2
    poly_s = pscale(pmul([0, 1], [q, -1]), -10 * q)     # 10 stu at t=-q in s
    kernels = [
        ('1/(s-c)^5 (24H h fourth moment)', [F(1)], {c: 5}),
        ('1/(2(stu)^2 (s-c)) (24H stripped g contour, physical)', [F(1) / (2 * q * q)], {F(0): 2, q: 2, c: 1}),
        ('(s+1/3)/(s^3 (s-q)^3)', [F(1, 3), F(1)], {F(0): 3, q: 3}),
        ('(s^2-1/5)/(s^2 (s-q)^2 (s-c)^3)', [F(-1, 5), F(0), F(1)], {F(0): 2, q: 2, c: 3}),
        ('1/(s (s-q) (s-1/7) (s-2/9) (s-c))', [F(1)], {F(0): 1, q: 1, F(1, 7): 1, F(2, 9): 1, c: 1}),
        ('B_1-type 1/(s^2 (s-q))', [F(1)], {F(0): 2, q: 1}),
        ('B_1-type 1/(s-c)^3', [F(1)], {c: 3}),
    ]
    for name, num, poles in kernels:
        degree_den = sum(poles.values())
        decay = degree_den - (len(num) - 1)
        total = sum(residues(pmul(poly_s, num), poles).values())
        out.append({'kernel': name, 'decay': decay, 'a3_response': str(total),
                    'predicted_zero': decay >= 5})
        assert (total == 0) == (decay >= 5)
    return out


def smeared(q_nodes=(F(1, 2500), F(1, 100), F(1, 16), F(1, 4)), weights=(F(3), F(-2), F(5, 7), F(1, 9))):
    """Any transfer smearing (impact parameter, improved) of a vanishing B_k."""
    total = F(0)
    for q, w in zip(q_nodes, weights):
        for k in (2, 3):
            total += w * bkz_bk(-q, k, a3_polynomial_in_t(-q, 'all_plus_h'))
    return str(total)


def mhv_quadratic(m2=F(1)):
    """BKZ (6.11)-(6.12): (1/m^2 + d/ds) of the unsubtracted f rule picks -|a3|^2."""
    # f contains |beta|^2 s u / t with u = -s - t; residue of f/t at t = 0 is -|beta|^2 s.
    out = []
    for s in (F(1, 3), F(-2, 5)):
        num = [-s * s, -s]       # s u = s(-s-t) = -s^2 - s t, times |beta|^2 = 1
        out.append(residues(num, {F(0): 2})[F(0)])
    # residue is -s, so (1/m^2 + d/ds)(-s)|_{s=0} = -1
    slope = out[0] / F(1, 3)
    assert out[1] == slope * F(-2, 5)
    return {'residue_over_s': str(slope), 'quadratic_coefficient': str(slope),
            'bound': '|a3|^2 <= beta+_R4/m^2 (BKZ 6.13); linear response 0, Jacobian at a3=0 vanishes'}


def ir_dressed_moments():
    """One-loop soft dressing (BKZ F35 IR factor s ln(-s)+t ln(-t)+u ln(-u)) times the a3 Born.

    Fixed t=-q, s=c+z, u=c-z, c=q/2.  Even part of (c+z)ln(c+z)+(c-z)ln(c-z):
    A0 = 2c ln c, A2 = 1/c, A4 = 1/(6 c^3); the -i pi (s+u) and t ln(-t)
    pieces are z-independent.  z^4 coefficient of stu * L = -q (c^2 A4 - A2) = 5/3.
    """
    out = {}
    for q in (F(1, 4), F(1, 16), F(1)):
        c = q / 2
        a2, a4 = 1 / c, 1 / (6 * c ** 3)
        unit = -q * (c * c * a4 - a2)
        out[str(q)] = {'stu_L_z4': str(unit), 'h_row_per_a3': str(10 * unit), 'g_row_per_a3': str(2 * unit)}
    return out


def ir_numeric_check(q=1.0, radius_fraction=0.4, nodes=4096):
    """Float contour cross-check of the exact 50/3: (1/2 pi i) closed integral dz 10 stu L / z^5."""
    import cmath
    c = q / 2
    r = radius_fraction * c
    total = 0j
    for n in range(nodes):
        theta = 2 * math.pi * (n + 0.5) / nodes
        z = r * cmath.exp(1j * theta)
        s, u, t = c + z, c - z, -q
        lg = s * (cmath.log(s) - 1j * math.pi) + u * (cmath.log(u) - 1j * math.pi) + t * math.log(q)
        total += 10 * s * t * u * lg / z ** 5 * (1j * z) * (2 * math.pi / nodes)
    return (total / (2j * math.pi)).real


def dressed_matrix(epsilon):
    """Rows (h z^4, physical-g z^4) x columns (a3, f0) with IR strength epsilon (exact)."""
    unit = F(5, 3)
    m = [[10 * unit * epsilon, F(2)], [2 * unit * epsilon, F(0)]]
    return m, m[0][0] * m[1][1] - m[0][1] * m[1][0]


def quadratic_rows():
    """BKZ (4.1) term +a3^2 s u / t in the stripped MHV f, inserted in the 24E rows.

    At t = -q: s u / t = (s^2 - q s)/q.  Row functional: residue at s = 0 of
    P / s^k (k = 1 for R1, R2; k = 3 for R3, R4), Beta(3,3)-smeared in q.
    k = 1 gives 0 exactly; k = 3 gives <1/q> (float quadrature, numerical).
    The indicative |a3| scale uses only the outer support N/lambda of the
    archived rows (no one-loop source, other couplings at 0): an estimate of
    what the pilot would certify, not a certificate.
    """
    from wilson_audit import A_MIN, UPPER, ROWS, POWER
    from common import read_json, HERE
    support = read_json(HERE / 'inputs/24e/support.json')['rows']
    out = {}
    for row in ROWS:
        k = POWER[row]
        # q * (s u / t) = s^2 - q s: the residue of P/s^k at s = 0 is the s^(k-1) coefficient,
        # 0 for k = 1 and 1 (then divided by q) for k = 3; the linear term never contributes here.
        residue_coefficient = {1: F(0), 3: F(1)}[k]
        if k == 1:
            out[row] = {'a3sq_coefficient': '0', 'exact': True}
            continue
        a, b = float(A_MIN), float(UPPER[row])
        n = 20000
        mean = sum(30 * x * x * (1 - x) ** 2 / (a + (b - a) * x)
                   for x in ((i + 0.5) / n for i in range(n))) / n
        coefficient = float(residue_coefficient) * mean
        N = float(F(support[row]['N_upper']))
        scale = {f'lambda={lam}': math.sqrt(N / (float(F(lam)) * coefficient)) for lam in ('1/1600', '1/100')}
        out[row] = {'a3sq_coefficient_float': coefficient, 'exact': False, 'indicative_abs_a3_max': scale}
    return out


def run():
    numeric = ir_numeric_check()
    m, det = dressed_matrix(F(1))
    return {'bk_table': bk_table(),
            'bk_identity': {f'{row}|k={k}': bk_identically(k, row)
                            for row in ('all_plus_h', 'single_minus_2s2t2u2g') for k in (1, 2, 3, 4)},
            'crossing_symmetric_moments_q_1_4': crossing_symmetric_moments(F(1, 4)),
            'generic_kernels': generic_kernels(), 'smeared_B2_B3': smeared(),
            'mhv_quadratic': mhv_quadratic(), 'ir_dressed_exact': ir_dressed_moments(),
            'ir_dressed_numeric_h_row_q1': numeric,
            'ir_dressed_numeric_abs_error': abs(numeric - 50 / 3),
            'dressed_matrix_unit_epsilon': {'matrix': [[str(x) for x in r] for r in m], 'det': str(det)},
            'quadratic_rows': quadratic_rows(),
            'scope': 'tree-level a3-linear response of every B_k>=2 functional, crossed poles kept'}


if __name__ == '__main__':
    import json
    print(json.dumps(run(), indent=1))
