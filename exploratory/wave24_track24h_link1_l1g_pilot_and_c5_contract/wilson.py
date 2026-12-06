"""Simultaneous rational Wilson boxes: optimize a frozen shape, verify vertices."""

from itertools import product

from exact import COEFFICIENTS, LOG, PIECES, Model, Q, fixed, load, sum_intervals


def midpoint_inverse(components):
    rows = [[(x.lo+x.hi)/2 for x in cols] + [-(s.lo+s.hi)/2] for s, cols in components]
    for i in range(len(rows)):
        pivot = next(j for j in range(i, len(rows)) if rows[j][i])
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [x/rows[i][i] for x in rows[i]]
        for j, row in enumerate(rows):
            if j != i:
                rows[j] = [x-row[i]*y for x, y in zip(row, rows[i])]
    return [row[-1] for row in rows]


def solve_piece(model, couplings):
    ell = LOG
    inner = [r/couplings[1] for r in model.r]
    corners = list(product(couplings, ell))
    constraints = [(r, source, cols) for a, b in corners
                   for r, (source, cols) in zip(inner, model.components(a, b))]

    def margins(center):
        return [(r-sum_intervals(source, cols, list(map(fixed, center))).magnitude,
                 [col.magnitude for col in cols]) for r, source, cols in constraints]

    center = [Q(0)]*len(COEFFICIENTS)
    limits = margins(center)
    if any(slack < 0 for slack, _ in limits):
        center = midpoint_inverse(model.components(sum(couplings)/2, sum(ell)/2))
        limits = margins(center)
    if any(slack < 0 for slack, _ in limits):
        return {'lambda': list(map(str, couplings)), 'certified_box': None}

    axes = [min(slack/weights[k] for slack, weights in limits if weights[k])
            for k in range(len(center))]
    ratios = [(slack/used, index) for index, (slack, weights) in enumerate(limits)
              if (used := sum(a*w for a, w in zip(axes, weights)))]
    scale, active = min(ratios, default=(Q(0), None))
    widths = [a*scale for a in axes]
    vertices = []
    for signs in product((-1, 1), repeat=len(center)):
        point = [g + sign*h for g, h, sign in zip(center, widths, signs)]
        min_slack = min(r-target.magnitude for a, b in corners
                        for r, target in zip(inner, model.targets(a, b, list(map(fixed, point)))))
        if min_slack < 0:
            raise ArithmeticError('Wilson vertex outside common inner box')
        vertices.append({'point': list(map(str, point)), 'minimum_row_slack': str(min_slack)})
    return {'lambda': list(map(str, couplings)), 'center': list(map(str, center)),
            'half_width': dict(zip(COEFFICIENTS, map(str, widths))),
            'individual_axis_limits': dict(zip(COEFFICIENTS, map(str, axes))),
            'exact_scale': str(scale), 'active_constraint_index': active,
            'common_row_target_radii': list(map(str, inner)), 'vertices': vertices}


def widths():
    model = Model()
    a, log = Q(1, 800), Q(-6)
    old_width = model.r[1]/a
    target = model.targets(a, log, list(map(fixed, [0, old_width, 0, 0])))[2]
    limit = model.r[2]/a
    return {'scope': 'Exact simultaneous boxes over each closed piece; fixed-shape robust LP, not coordinate projections',
            'coordinate_order': list(COEFFICIENTS), 'lnE': list(map(str, LOG)),
            'row_target_radii_numerator': list(map(str, model.r)),
            'pieces': {f'P{i}': solve_piece(model, piece) for i, piece in enumerate(PIECES, 1)},
            'audit_g2_check': {'lambda': str(a), 'lnE': str(log), 'false_g2_width': str(old_width),
                               'R3_target': target.strings(), 'R3_inner_radius': str(limit),
                               'overshoot': str(target.lo-limit)}}


def observable(boxes):
    old = load('inputs/24e/observable_map.json')
    outer = load('inputs/24e/bounding_boxes.json')
    length_km = old['LVK_GW230627_limits_km']['quartic_C2_beta3_8PN']
    hbar_c_gev_km = 1.973269804e-19
    entries = {}
    for i, name in enumerate(COEFFICIENTS):
        entry = old['coefficients'][name]
        power = entry['mass_power']
        max_abs = max(int(Q(piece['half_widths'][i])) for piece in outer['boxes'].values())
        entries[name] = {
            'operator': entry['operator'], 'mass_power': power, 'dimensionful': entry['dimensionful'],
            'certified_outer_max_abs': max_abs,
            'certified_inner_half_width_by_piece': {p: data['half_width'][name] for p, data in boxes['pieces'].items()},
            'dimensional_proxy_GeV': hbar_c_gev_km*max_abs**(1/power)/length_km}
    return {'scope': 'N=8 four-row MHV slice', 'coefficient_order': list(COEFFICIENTS),
            'gap_GeV': [12208900000000000000//40, 12208900000000000000//10],
            'source': 'https://www.alphaxiv.org/abs/2610.36728',
            'GW230627_template_limits_km': old['LVK_GW230627_limits_km'],
            'coefficients': entries, 'row_target_radii_numerator': boxes['row_target_radii_numerator'],
            'largest_dimensional_proxy_GeV': max(e['dimensional_proxy_GeV'] for e in entries.values()),
            'waveform_operator_match': 'ABSENT: C^2 = X^2 + 2XY + Y^2 ties all-plus and MHV, while the MHV-only contact selects XY.',
            'link4_finding': 'No derived Link 4 falsifier from Link 1.'}
