"""Gauge group, irreps, U(1) generators and table matching for the Kappl et al. model (Audit X23D).

Independent of Track 23D's code.  Exact arithmetic (fractions / sympy rationals) throughout.
"""
import os
import sys
from fractions import Fraction as Fr
from collections import defaultdict

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import sympy as sp  # noqa: E402
import orbifold as O  # noqa: E402
import model_kappl as M  # noqa: E402

dot = O.dot


def build_model():
    return O.Model(M.V1, M.V2, M.WILSON, M.WFREE, M.v1, M.v2)


def to_sp(v):
    return sp.Matrix([sp.Rational(x.numerator, x.denominator) for x in v])


# ---------------------------------------------------------------- gauge group
def factors(roots):
    """Connected components of the root system under non-orthogonality."""
    idx = list(range(len(roots)))
    comp = {}
    c = 0
    for i in idx:
        if i in comp:
            continue
        stack = [i]
        comp[i] = c
        while stack:
            a = stack.pop()
            for b in idx:
                if b not in comp and dot(roots[a], roots[b]) != 0:
                    comp[b] = c
                    stack.append(b)
        c += 1
    out = []
    for k in range(c):
        rs = [roots[i] for i in idx if comp[i] == k]
        # positive roots via a generic functional, simple roots = positive roots not sums
        gen = tuple(Fr(1, 3 ** (j + 1)) + Fr(j, 1000) for j in range(16))
        pos = [r for r in rs if dot(r, gen) > 0]
        simple = []
        for r in pos:
            dec = False
            for a in pos:
                b = tuple(x - y for x, y in zip(r, a))
                if b in pos:
                    dec = True
                    break
            if not dec:
                simple.append(r)
        rank = len(simple)
        typ = {(2, 1): 'SU2', (6, 2): 'SU3'}.get((len(rs), rank), 'other%d_%d' % (len(rs), rank))
        side = 'vis' if all(x == 0 for x in rs[0][8:]) else 'hid'
        out.append(dict(roots=rs, simple=simple, rank=rank, type=typ, side=side))
    return out


def label_factors(facs, states):
    """Name factors: SU3c, SU2L (visible), SU3h, SU2y, SU2z (hidden)."""
    for f in facs:
        if f['side'] == 'vis':
            f['name'] = 'SU3c' if f['type'] == 'SU3' else 'SU2L'
        elif f['type'] == 'SU3':
            f['name'] = 'SU3h'
    return facs


def root_projector(facs):
    B = sp.Matrix.hstack(*[to_sp(r) for f in facs for r in f['simple']])
    P = B * (B.T * B).inv() * B.T
    return P


def u1_part(P, v):
    x = to_sp(v)
    return tuple(x - P * x)


def dynkin(f, w):
    return tuple(dot(w, a) for a in f['simple'])


def irrep_name(f, weights):
    labs = set(dynkin(f, w) for w in weights)
    if f['type'] == 'SU2':
        if labs == {(0,)}:
            return '1'
        if labs == {(1,), (-1,)}:
            return '2'
    else:
        if labs == {(0, 0)}:
            return '1'
        if (1, 0) in labs and len(labs) == 3:
            return '3'
        if (0, 1) in labs and len(labs) == 3:
            return '3b'
    return '?' + str(sorted(labs))


def orient_su3(f, ref_weights, want='3'):
    """Swap the simple roots of an SU(3) factor so that ref_weights form the wanted irrep."""
    if irrep_name(f, ref_weights) != want:
        f['simple'] = [f['simple'][1], f['simple'][0]]
    assert irrep_name(f, ref_weights) == want


# ---------------------------------------------------------------- irreps
def nkey(n):
    return tuple(sorted(n.items()))


def group_irreps(states, P):
    groups = defaultdict(list)
    for s in states:
        key = (s['sector'], nkey(s['n']), s['osc'], s['R'], u1_part(P, s['psh']))
        groups[key].append(s)
    return groups


def irreps(states, facs, P):
    out = []
    for key, sts in group_irreps(states, P).items():
        ws = [s['psh'] for s in sts]
        names = {f['name']: irrep_name(f, ws) for f in facs}
        out.append(dict(sector=key[0], n=dict(key[1]), osc=key[2], R=key[3], u1=key[4],
                        weights=ws, rep=names, dim=len(ws)))
    return out


# ---------------------------------------------------------------- tables
def read_table(path=os.path.join(HERE, 'table_e2_transcription.tsv')):
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            f = line.rstrip('\n').split('\t')
            loc, irr = f[0], f[1].split(',')
            ch = [Fr(x) for x in f[2:12]]
            gl, cl = f[12].split('|'), f[13].split('|')
            if ':' in loc:
                sec, n = loc.split(':')
                nn = n.split(',')
            else:
                sec, nn = loc, None
            for i in range(len(gl)):
                n = None
                if nn is not None:
                    n = {}
                    for a, x in enumerate(nn, start=1):
                        if x == '*':
                            continue
                        n[a] = i if x == 'n1' else int(x)
                rows.append(dict(sector=sec, n=n, irrep=irr, qanom=ch[0], qY=ch[1], qX=ch[2],
                                 q=ch[3:9], qR=ch[9], g=gl[i], c=cl[i]))
    return rows


# ---------------------------------------------------------------- paper convention + matching
Y_PAPER = (0, 0, 0, Fr(1, 2), Fr(1, 2), Fr(-1, 3), Fr(-1, 3), Fr(-1, 3)) + (0,) * 8


def paper_setup():
    """Spectrum in the source's sign convention, named factors, oriented SU(3)s, charges.

    Convention finding: the source's weights are the negatives of this engine's (equivalently
    the engine returns the CPT partners), and the source's hypercharge generator is
    Y = (0,0,0,1/2,1/2,-1/3,-1/3,-1/3; 0^8).  t_anom is fixed from the trace with the
    normalisation q_anom(phi1) = 4 printed in Table E.2.
    """
    m = build_model()
    roots = m.roots()
    facs = factors(roots)
    for f in facs:
        if f['side'] == 'vis':
            f['name'] = 'SU3c' if f['type'] == 'SU3' else 'SU2L'
    hs = sorted([f for f in facs if f['side'] == 'hid' and f['type'] == 'SU2'],
                key=lambda f: tuple(f['roots'][0]))
    hs[0]['name'], hs[1]['name'] = 'SU2a', 'SU2b'
    [f for f in facs if f['side'] == 'hid' and f['type'] == 'SU3'][0]['name'] = 'SU3h'
    P = root_projector(facs)
    st = [dict(s, psh=tuple(-x for x in s['psh'])) for s in m.spectrum()]
    irs = irreps(st, facs, P)
    fc = [f for f in facs if f['name'] == 'SU3c'][0]
    q3 = [i for i in irs if i['sector'] == 'T10' and i['rep']['SU2L'] == '2' and i['rep']['SU3c'] != '1'][0]
    orient_su3(fc, q3['weights'], '3')
    fh = [f for f in facs if f['name'] == 'SU3h'][0]
    x1 = [i for i in irs if i['sector'] == 'T10' and i['n'] == {3: 0, 4: 0, 5: 1, 6: 1}
          and i['rep']['SU3h'] != '1'][0]
    orient_su3(fh, x1['weights'], '3')
    irs = irreps(st, facs, P)
    trace = [Fr(0)] * 16
    for s in st:
        trace = [a + b for a, b in zip(trace, s['psh'])]
    tx = O.fv(M.T_X)
    phi1 = [i for i in irs if i['sector'] == 'U1' and i['rep']['SU2L'] == '1'
            and dot(tx, i['weights'][0]) == -4][0]
    c = Fr(4) / dot(trace, phi1['weights'][0])
    t_anom = tuple(c * x for x in trace)
    for i in irs:
        w = i['weights'][0]
        i['qY'] = dot(Y_PAPER, w)
        i['qA'] = dot(t_anom, w)
        i['qX'] = dot(tx, w)
    return dict(model=m, roots=roots, facs=facs, P=P, states=st, irreps=irs, trace=tuple(trace),
                t_anom=t_anom, norm_c=c)


def match_table(S, table=None, hidden_order=('SU2b', 'SU2a')):
    """Match every expanded Table E.2 row to exactly one computed irrep."""
    tab = table if table is not None else read_table()
    a, b = hidden_order

    def myrep(i):
        return (i['rep']['SU3c'], i['rep']['SU2L'], i['rep']['SU3h'], i['rep'][a], i['rep'][b])

    match, bad = {}, []
    for t in tab:
        cands = [i for i in S['irreps'] if i['sector'] == t['sector']
                 and (t['n'] is None or i['n'] == t['n']) and myrep(i) == tuple(t['irrep'])
                 and i['qY'] == t['qY'] and i['qA'] == t['qanom']]
        if len(cands) != 1:
            bad.append((t['c'], len(cands)))
        else:
            match[t['c']] = cands[0]
    return match, bad, tab
