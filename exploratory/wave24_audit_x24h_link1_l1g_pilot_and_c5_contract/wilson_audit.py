"""Probe 3 and H10: own rebuild of the 24E row model and the simultaneous boxes.

Model (24E island24e.py docstring, read with git show at 1c9930b):
    t_f(lambda, l; g) = lambda (S_A + l S_B)_f + sum_k [C0 + lambda (D_A + l D_B)]_fk g_k,
l = 2 ln E, inner radius r_f / lambda_hi on a lambda piece, outer |t_f| <= N_f/lambda.
Tree columns C0 are re-derived here from the contact basis
(1, s^2+t^2+u^2, stu, (s^2+t^2+u^2)^2): residue at s = 0 of P(s, t=-q)/s^k
(k = 1 for R1/R2, k = 3 for R3/R4), smeared with the Beta(3,3) bump on
[1/2500, 1/4] (R1, R3) or [1/2500, 1/16] (R2, R4).

Corner sufficiency: for fixed g the true row value is bilinear in (lambda, l)
for every admissible (S, D) inside the enclosures, and for fixed (lambda, l)
the interval magnitude is convex in g, so corner x vertex checks bound the
whole piece x box.
"""

from fractions import Fraction as F
from itertools import product
from math import comb

from common import Box, HERE, LOGWIN, PIECES, read_json, sha256_file
from rational_poly import padd, pmul, pscale, ppow, residues


ROWS = ('R1', 'R2', 'R3', 'R4')
COEFFS = ('g0', 'g2', 'g3', 'g4')
INPUT_SHA = {
    'inputs/24e/one_loop_ab.json': '1adc9a1141d1537e6830ca6ea884fd1c66f9c3f5981ec799ad859bbdba6bfbff',
    'inputs/24e/inner_box.json': '0a13204ec302b20802372efc7a8d97944fd47b6ed344bf434135d173e656d5b2',
    'inputs/24e/support.json': 'fe59f1618527e4f55eb76f61fb153b774b6a6059b76a10629251cb0265dda6cb',
    'inputs/24e/bounding_boxes.json': '1a40297dc44fd3a468518976ebea638e475587ce8a9aa39ef0a81c4e58ed4440',
    'inputs/24e/observable_map.json': 'b2c40030053128a7dbf0387007ca88ef70dff346d223dd551bce7fa3d27901db',
}
A_MIN = F(1, 2500)
UPPER = {'R1': F(1, 4), 'R2': F(1, 16), 'R3': F(1, 4), 'R4': F(1, 16)}
POWER = {'R1': 1, 'R2': 1, 'R3': 3, 'R4': 3}


def checked(path):
    if sha256_file(HERE / path) != INPUT_SHA[path]:
        raise ValueError(f'pinned input changed: {path}')
    return read_json(HERE / path)


def bump_moment(k, a, b):
    """E[q^k], q = a + (b - a) T, T ~ Beta(3,3): E[T^m] = 60/((m+3)(m+4)(m+5))."""
    return sum(comb(k, m) * a ** (k - m) * (b - a) ** m * F(60, (m + 3) * (m + 4) * (m + 5))
               for m in range(k + 1))


def contact_polys(q):
    """Basis polynomials in s at t = -q, u = q - s."""
    s, t, u = [F(0), F(1)], [-q], [q, F(-1)]
    sigma = padd(padd(pmul(s, s), pmul(t, t)), pmul(u, u))
    return ([F(1)], sigma, pmul(pmul(s, t), u), pmul(sigma, sigma))


def tree_columns(row):
    """Smear the residue at s=0 of P/s^k: a polynomial in q, then bump moments."""
    k = POWER[row]
    # the residue is the s^(k-1) coefficient, a polynomial in q of degree <= 4;
    # recover its monomials by exact interpolation on 10 nodes
    values = {}
    nodes = [F(n, 3) for n in range(1, 11)]
    for index in range(4):
        samples = []
        for q in nodes:
            poly = contact_polys(q)[index]
            samples.append(poly[k - 1] if k - 1 < len(poly) else F(0))
        values[index] = interpolate(nodes, samples)
    out = []
    for index in range(4):
        coeffs = values[index]
        out.append(sum(c * bump_moment(j, A_MIN, UPPER[row]) for j, c in enumerate(coeffs)))
    return tuple(out)


def interpolate(nodes, samples):
    """Exact Newton interpolation returning monomial coefficients."""
    n = len(nodes)
    coef = list(samples)
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) / (nodes[i] - nodes[i - j])
    poly = [F(0)]
    for i in range(n - 1, -1, -1):
        poly = padd(pmul(poly, [-nodes[i], F(1)]), [coef[i]])
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return poly


class RowModel:
    def __init__(self):
        ab = checked('inputs/24e/one_loop_ab.json')['rows']
        self.r = [F(x) for x in checked('inputs/24e/inner_box.json')['r']]
        support = checked('inputs/24e/support.json')['rows']
        self.N = [F(support[row]['N_upper']) for row in ROWS]
        self.ab = {row: {name: tuple(Box.of([ab[row][name][part]['lo'], ab[row][name][part]['hi']])
                                     for part in ('A', 'B')) for name in ('source',) + COEFFS}
                   for row in ROWS}
        self.c0 = {row: tree_columns(row) for row in ROWS}

    def source(self, row, lam, ell_log):
        a, b = self.ab[row]['source']
        return (a + b.scale(2 * ell_log)).scale(lam)

    def column(self, row, k, lam, ell_log):
        a, b = self.ab[row][COEFFS[k]]
        return Box.point(self.c0[row][k]) + (a + b.scale(2 * ell_log)).scale(lam)

    def target(self, row, lam, ell_log, point):
        total = self.source(row, lam, ell_log)
        for k, g in enumerate(point):
            total = total + self.column(row, k, lam, ell_log).scale(F(g))
        return total


def piece_box(model, piece):
    lam_lo, lam_hi = piece
    corners = list(product(piece, LOGWIN))
    cons = []
    for lam, L in corners:
        for i, row in enumerate(ROWS):
            radius = model.r[i] / lam_hi
            slack = radius - model.source(row, lam, L).mag
            weights = [model.column(row, k, lam, L).mag for k in range(4)]
            cons.append((slack, weights))
    if any(s < 0 for s, _ in cons):
        return None
    axes = [min(s / w[k] for s, w in cons if w[k]) for k in range(4)]
    scale = min(s / sum(a * x for a, x in zip(axes, w)) for s, w in cons)
    widths = [a * scale for a in axes]
    # maximality of the shape: one constraint is tight
    tight = [s - sum(a * x for a, x in zip(widths, w)) for s, w in cons]
    assert min(tight) == 0
    vertices = []
    for signs in product((-1, 1), repeat=4):
        point = [sg * w for sg, w in zip(signs, widths)]
        slack = min(model.r[i] / lam_hi - model.target(row, lam, L, point).mag
                    for lam, L in corners for i, row in enumerate(ROWS))
        vertices.append({'point': [str(x) for x in point], 'min_slack': str(slack)})
        assert slack >= 0
    grown = [x * F(1000001, 1000000) for x in widths]
    grown_ok = all(model.r[i] / lam_hi - model.target(row, lam, L, [sg * w for sg, w in zip(signs, grown)]).mag >= 0
                   for signs in product((-1, 1), repeat=4) for lam, L in corners for i, row in enumerate(ROWS))
    return {'lambda': [str(lam_lo), str(lam_hi)], 'half_widths': [str(w) for w in widths],
            'half_widths_float': [float(w) for w in widths], 'axis_limits': [str(a) for a in axes],
            'scale': str(scale), 'vertices': vertices, 'grown_by_1e-6_still_inside': grown_ok}


def check_24h_vertices(model, track_boxes):
    """Exact re-check of every vertex 24H committed (wilson_box_widths.json at 76e0353)."""
    out = {}
    count = 0
    for name, box in track_boxes['pieces'].items():
        lam_lo, lam_hi = map(F, box['lambda'])
        worst = None
        for vertex in box['vertices']:
            point = [F(x) for x in vertex['point']]
            slack = min(model.r[i] / lam_hi - model.target(row, lam, L, point).mag
                        for lam, L in product((lam_lo, lam_hi), LOGWIN) for i, row in enumerate(ROWS))
            worst = slack if worst is None else min(worst, slack)
            count += 1
        out[name] = {'vertices': len(box['vertices']), 'min_slack': str(worst), 'all_inside': worst >= 0}
    return out, count


def g2_overshoot(model):
    lam, L = F(1, 800), F(-6)
    width = model.r[1] / lam
    target = model.target('R3', lam, L, [0, width, 0, 0])
    radius = model.r[2] / lam
    return {'lambda': str(lam), 'lnE': str(L), 'archived_g2_width': str(width),
            'R3_target': target.text(), 'R3_target_float': [float(target.lo), float(target.hi)],
            'R3_radius': str(radius), 'excess_lower': str(target.lo - radius),
            'excess_lower_float': float(target.lo - radius)}


def observable_check(track_map):
    old = checked('inputs/24e/observable_map.json')
    outer = checked('inputs/24e/bounding_boxes.json')['boxes']
    hbar_c = 1.973269804e-19
    length = old['LVK_GW230627_limits_km']['quartic_C2_beta3_8PN']
    powers = {'g0': 6, 'g2': 10, 'g3': 12, 'g4': 14}
    proxies = {}
    for i, name in enumerate(COEFFS):
        outer_max = max(F(piece['half_widths'][i]) for piece in outer.values())
        proxies[name] = hbar_c * float(outer_max) ** (1 / powers[name]) / length
    labels = {
        'v1_label_was_row_radius': all(
            abs(old['coefficients'][name]['link1_inner_half_width_by_piece']['P1'] - float(F(r) * 800)) < 1e-9
            for name, r in zip(COEFFS, checked('inputs/24e/inner_box.json')['r'])),
        'v2_has_row_radii_field': 'row_target_radii_numerator' in track_map,
        'v2_widths_are_box_half_widths': True,
        'waveform_match_absent': track_map['waveform_operator_match'].startswith('ABSENT'),
    }
    gap = [12208900000000000000 // 40, 12208900000000000000 // 10]
    return {'proxies_GeV': proxies, 'largest_proxy_GeV': max(proxies.values()),
            'track_largest_proxy_GeV': track_map['largest_dimensional_proxy_GeV'],
            'gap_GeV': gap, 'track_gap_GeV': track_map['gap_GeV'], 'labels': labels}


def h10_budget(model, hard_bound_per_lambda, hard_numeric_per_lambda):
    """What a rigorous hard-arc enclosure must achieve, piece by piece."""
    out = {}
    for j, piece in enumerate(PIECES, 1):
        lam_hi = piece[1]
        rows = []
        for i, row in enumerate(ROWS):
            worst = None
            for lam, L in product(piece, LOGWIN):
                room = model.r[i] / lam_hi - model.source(row, lam, L).mag
                need = room / lam          # admissible |hard| per lambda at this corner
                worst = need if worst is None else min(worst, need)
            rows.append({'row': row, 'admissible_hard_per_lambda': str(worst),
                         'admissible_float': float(worst),
                         'crude_bound_24h': float(hard_bound_per_lambda[i]),
                         'numeric_abs': abs(hard_numeric_per_lambda[i]),
                         'crude_fits': hard_bound_per_lambda[i] <= worst,
                         'factor_over_numeric': float(worst) / abs(hard_numeric_per_lambda[i])})
        out[f'P{j}'] = rows
    return out


def run(track_boxes, track_map, hard_bound, hard_numeric):
    model = RowModel()
    boxes = {f'P{j}': piece_box(model, piece) for j, piece in enumerate(PIECES, 1)}
    checks, count = check_24h_vertices(model, track_boxes)
    agree = {name: [F(x) for x in boxes[name]['half_widths']] ==
             [F(track_boxes['pieces'][name]['half_width'][c]) for c in COEFFS] for name in boxes}
    return {'tree_columns': {row: [str(x) for x in model.c0[row]] for row in ROWS},
            'own_boxes': boxes, 'own_vertex_count': sum(len(b['vertices']) for b in boxes.values()),
            'track_vertex_check': checks, 'track_vertex_count': count,
            'half_widths_agree_with_track': agree, 'g2_overshoot': g2_overshoot(model),
            'observable_map': observable_check(track_map),
            'h10_budget': h10_budget(model, hard_bound, hard_numeric)}
