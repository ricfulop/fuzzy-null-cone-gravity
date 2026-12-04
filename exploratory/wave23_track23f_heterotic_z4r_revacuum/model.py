"""Rebuild the marked spectrum and certify the audit's remnant lifts."""
import csv
from fractions import Fraction as Q
from io import StringIO
import json
from math import lcm, prod
from pathlib import Path
from subprocess import check_output

import sympy as sy
from scipy.optimize import linprog
from sympy.matrices.normalforms import smith_normal_decomp

from marked_model import embedding, raw_matter
from mass_shell import dot, root_system

HERE = Path(__file__).resolve().parent
PRIOR = '591e08c949ff337291a8f61a1ec7aa08998abb38'
PREFIX = 'exploratory/wave23_track23d_heterotic_z4r_orbifold_preflight/'
Y = (0, 0, 0, Q(-1, 2), Q(-1, 2), Q(1, 3), Q(1, 3), Q(1, 3), *([0] * 8))
QEX = (0, 0, 0, 2, 2, 2, 2, 2, 0, 0, 0, 0, 5, 5, 0, 0)
FACTORS = ('color', 'weak', 'x', 'z', 'y')
TWISTS = {'U1': 0, 'U2': 0, 'U3': 0, 'T10': 1, 'T01': 2, 'T11': 3}
ORBIT = {0: 0, 1: 0b101000, 2: 0b100010, 3: 0b001010}
HIGGS = ('hb1', 'h1')
FAMILY = tuple(f'{stem}{i}' for stem in ('q', 'ub', 'db', 'l', 'eb') for i in (1, 2, 3))


def prior(name):
    return check_output(['git', 'show', f'{PRIOR}:{PREFIX}{name}'], cwd=HERE, text=True)


def mean(weights):
    return tuple(sum(col) / len(col) for col in zip(*weights))


def quarter(weight):
    return tuple(int(4 * p) for p in weight)


def load_model():
    spec = json.loads(prior('design_gate.json'))['input']
    identifiers = {}
    for row in csv.DictReader(StringIO(prior('table_e2_identifiers.tsv')), delimiter='\t'):
        for i, name in enumerate(row['label'].split(',')):
            key = (row['sector'], row['fixed'].replace('*', str(i)), row['group_dimensions'],
                   int(row['qx']), int(row['q_anom']))
            assert key not in identifiers
            identifiers[key] = name

    data = embedding(spec)
    raw = list(raw_matter(data))
    trace = tuple(map(sum, zip(*(w for *_, weights in raw for w in weights))))
    roots = sorted(root_system((*data[1], *data[2], data[3])))
    fields = {}
    for sector, n, osc, ground, dims, weights in raw:
        assert osc[0] is None
        x = dot(weights[0], spec['qx'])
        anom = dot(weights[0], [t / 6 for t in trace])
        key = (sector, ''.join(map(str, n)), ''.join(map(str, dims)), x, anom)
        name = identifiers.pop(key)
        if name.startswith('x'):
            weights = tuple(sorted(weights, key=lambda p: (p[10], p[11], -p[12]),
                                   reverse=not name.startswith('xb')))
        if name.startswith('y'):
            weights = tuple(sorted(weights, key=lambda p: p[8] - p[14]))
        twist = TWISTS[sector]
        r = tuple(int(-2 * q) % 4 for q in ground)
        loc = sum(bit << i for i, bit in enumerate(n))
        discrete = (*r, twist & 1, (twist >> 1) & 1, n[0], n[2], n[4], (n[1]+n[3]+n[5]) % 2)
        reps = list(dims)
        for factor, axis in ((0, (0, 0, 0, 0, 0, -2, 1, 1, *([0]*8))),
                             (2, (*([0]*10), -2, 1, -1, 0, 0, 0))):
            if reps[factor] == 3 and sum(dot(w, axis)**3 for w in weights) < 0:
                reps[factor] = -3
        avg = mean(weights)
        gauge = tuple(int(24 * p) for p in avg)
        assert all(Q(i, 24) == p for i, p in zip(gauge, avg))
        fields[name] = dict(weights=weights, mean=avg, gauge=gauge, twist=twist, r=r, loc=loc,
                            discrete=discrete, dims=dims, reps=tuple(reps), y=dot(avg, Y))
    assert not identifiers and len(fields) == 92
    assert sum(len(f['weights']) for f in fields.values()) == 178
    assert 2 * dot(Y, Y) == Q(5, 3)
    return fields, roots, trace, spec


def modular_lift(rows, rhs):
    """Solve integral A x = b over Q/Z by the exact Smith transformations."""
    matrix = sy.Matrix(rows)
    diag, left, right = smith_normal_decomp(matrix)
    reduced = left * sy.Matrix(rhs)
    vals = [Q(0)] * matrix.cols
    for i, b in enumerate(reduced):
        d = diag[i, i] if i < matrix.cols else 0
        if d:
            vals[i] = Q(b % 1) / int(d)
        elif b % 1:
            return None
    lift = [Q(v) % 1 for v in right * sy.Matrix(vals)]
    assert all((dot(a, lift) - b) % 1 == 0 for a, b in zip(rows, rhs))
    return lift


def remnant(row, names, fields, roots, trace):
    order = 4 if row['kind'] == 'z4r' else 2
    disc = {name: dot(row['element'], f['discrete']) for name, f in fields.items()}
    theta = sum(row['element'][:3]) % 2 if order == 4 else 0
    weights = {name: [quarter(w) for w in f['weights']] for name, f in fields.items()}
    root_rows = [quarter(root) for root in roots]
    charge_constraints = {n: 0 for n in names}
    charge_constraints.update({n: 1 for n in FAMILY})
    charge_constraints.update({n: 0 for n in HIGGS})
    pairs = [(w, Q(q - disc[n], order))
             for n, q in charge_constraints.items() for w in weights[n]]
    # Take an order-N Cartan rotation on the massless lattice and require its
    # action to be common to the components of each gauge multiplet.
    pairs.extend((a, Q(0)) for a in root_rows)
    pairs.extend((tuple(order*x for x in a), Q(0))
                 for group in weights.values() for a in group)
    # Fix the universal axion under the Z2 subgroup after the gauge anomaly
    # cancellation. The mixed trace for Tr(p) is Tr(p)/24 in index convention.
    pairs = list(dict.fromkeys(pairs))
    lift = modular_lift(*zip(*pairs))
    if lift is None:
        return {'verdict': 'OPEN', 'reason': 'No uniform order-N lift in this search; nonuniform component realizations remain possible.'}
    gauge_turns = [4*x for x in lift]
    space_phase = []
    total_phase = []
    for j, factor in enumerate(FACTORS):
        twice_index = lambda f: prod(f['dims']) // f['dims'][j] if f['dims'][j] > 1 else 0
        phases = sum(Q(twice_index(f) * (disc[n] - theta), order) for n, f in fields.items())
        phases += Q(2 * (3 if j in (0, 2) else 2) * theta, order)
        space_phase.append(phases % 1)
        total_phase.append((phases + dot(trace, gauge_turns) / 12) % 1)
    grav_disc = (sum(prod(f['dims']) * (disc[n] - theta) for n, f in fields.items())
                 + (-21 + len(roots) + 16 - 7) * theta)
    grav = (Q(grav_disc, order) + dot(trace, gauge_turns)) % 1
    phases = {n: [(Q(disc[n], order) + dot(a, lift)) % 1 for a in weights[n]] for n in fields}
    square = [(p * (2 if order == 4 else 1)) % 1 for p in total_phase]
    needed = (theta == int(order == 4) and len(set(total_phase)) == 1
              and not any(square) and (grav - 12*total_phase[0]) % 1 == 0)
    return {'verdict': 'PASS' if needed else 'OPEN', 'order': order, 'theta_charge': theta,
            'turns_per_4p': lift, 'total_anomaly': dict(zip(FACTORS, total_phase)),
            'geometric_anomaly': dict(zip(FACTORS, space_phase)),
            'gauge_mixed_phase': dot(trace, gauge_turns) / 12 % 1,
            'exact_subgroup_anomaly': dict(zip(FACTORS, square)),
            'gravity_phase': grav, 'phases': phases,
            'reason': None if needed else 'This lift does not certify the stated anomaly condition.'}


def invariant_names(row):
    return [tuple(token.split('*')) for token in row['support']]


def invariant_certificate(row, fields, trace):
    """For positive exponents, a nonvanishing FI semi-invariant fixes the stratum."""
    inv = invariant_names(row)
    for names in inv:
        ns = tuple(sorted(names))
        reps = [fields[n]['reps'] for n in ns]
        assert len(set(ns)) == len(ns)
        assert (len(ns) == 1 and reps[0] == (1, 1, 1, 1, 1)
                or len(ns) == 2 and
                (reps[0][2] * reps[1][2] == -9 or
                 any(reps[0][j] == reps[1][j] == 2 for j in [3, 4]))
                or len(ns) == 3 and reps[0][2] == reps[1][2] == reps[2][2] in (-3, 3))
    weights = [tuple(map(sum, zip(*(fields[n]['mean'] for n in ns)))) for ns in inv]
    assert all(dot(q, Y) == 0 for q in weights)
    eqs = list(zip(*weights))
    target = tuple(-t for t in trace)
    result = linprog([1] * len(weights), A_eq=eqs, b_eq=target,
                     bounds=[(1, None)] * len(weights), method='highs')
    rank = sy.Matrix(weights).rank()
    raw = [Q(float(v)).limit_denominator(1000000) for v in result.x] if result.success else []
    valid = bool(raw) and all(v > 0 for v in raw) and all(dot(a, raw) == b for a,b in zip(eqs,target))
    out = {'verdict': 'FAIL' if rank < 8 else ('PASS' if valid else 'OPEN'), 'abelian_rank': rank,
           'component_field_support': sorted({n for ns in inv for n in ns}),
           'rational_exponents': raw if valid else None, 'FI_target': target,
           'invariant_weights': weights, 'invariants': inv}
    if valid:
        scale = lcm(*(v.denominator for v in raw))
        out['exponent_scale'] = scale
        out['integer_exponents'] = [int(scale*v) for v in raw]
    return out
