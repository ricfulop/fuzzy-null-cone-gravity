"""Vacuum rank, unbroken Cartan directions and the extra U(1) of the Kappl et al. vacuum (Audit X23D).

Uses only this folder's independent spectrum (orbifold.py, analysis.py) and the auditor's own
transcription of the source tables.  Exact rational arithmetic (sympy) throughout.
"""
import os
import sys
from fractions import Fraction as Fr
from itertools import combinations

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import sympy as sp  # noqa: E402
import analysis as A  # noqa: E402
import orbifold as O  # noqa: E402
import model_kappl as M  # noqa: E402

# Component labels: triplet [1],[2],[3] <-> SU(3)_h Dynkin labels (1,0),(-1,1),(0,-1);
# antitriplet [i] carries minus the triplet weight i, so the meson xb[i] x[i] is the invariant.
# SU(2) doublet [1],[2] <-> Dynkin (1), (-1).  Any relabelling is a Weyl transformation.
SU3_TRIPLET = {1: (1, 0), 2: (-1, 1), 3: (0, -1)}
SU3_ANTI = {1: (-1, 0), 2: (1, -1), 3: (0, 1)}
SU2_DOUBLET = {1: (1,), 2: (-1,)}

T_EXTRA_23D = (0, 0, 0, 2, 2, 2, 2, 2) + (0, 0, 0, 0, 5, 5, 0, 0)  # 23D handoff, for comparison only


def R(x):
    x = Fr(x)
    return sp.Rational(x.numerator, x.denominator)


def vec(v):
    return sp.Matrix([R(x) for x in v])


def setup():
    S = A.paper_setup()
    mt, bad, tab = A.match_table(S)
    assert not bad and len(mt) == 92
    S['match'] = mt
    S['table'] = tab
    S['fac'] = {f['name']: f for f in S['facs']}
    return S


def component(S, label, comp):
    irr = S['match'][label]
    rep = irr['rep']
    if rep['SU3h'] in ('3', '3b'):
        f = S['fac']['SU3h']
        want = (SU3_TRIPLET if rep['SU3h'] == '3' else SU3_ANTI)[comp]
    elif rep['SU2a'] == '2':
        f = S['fac']['SU2a']
        want = SU2_DOUBLET[comp]
    else:
        assert comp is None
        assert irr['dim'] == 1
        return irr['weights'][0]
    ws = [w for w in irr['weights'] if A.dynkin(f, w) == want]
    assert len(ws) == 1, (label, comp, len(ws))
    return ws[0]


def vev_weights(S):
    out = []
    for lab in M.VEV_SINGLETS:
        out.append((lab, None, component(S, lab, None)))
    for lab, comps in list(M.VEV_X.items()) + list(M.VEV_Y.items()):
        for c in comps:
            out.append((lab, c, component(S, lab, c)))
    return out


def u1_basis(S):
    """Orthonormal-free basis of the U(1) subspace (orthogonal complement of all roots)."""
    Rm = sp.Matrix.hstack(*[vec(r) for r in S['roots']]).T
    return Rm.nullspace()


def invariant_generators(S):
    """U(1)-parts of a generating set of the holomorphic invariants built from the VEV support:
    the abelian singlets, all mesons xb_j x_i, all baryons x_i x_j x_k, all antibaryons, and all
    SU(2)_y bilinears y_i y_j (i != j).  Their span does not depend on component choices."""
    P = S['P']
    u = {}
    for lab in M.VEV_SINGLETS + list(M.VEV_X) + list(M.VEV_Y):
        u[lab] = sp.Matrix(A.u1_part(P, S['match'][lab]['weights'][0]))
    gens = []
    xs = [k for k in M.VEV_X if not k.startswith('xb')]
    xbs = [k for k in M.VEV_X if k.startswith('xb')]
    ys = list(M.VEV_Y)
    for lab in M.VEV_SINGLETS:
        gens.append((lab, u[lab]))
    for a in xs:
        for b in xbs:
            gens.append((b + '*' + a, u[a] + u[b]))
    for c in combinations(xs, 3):
        gens.append(('*'.join(c), u[c[0]] + u[c[1]] + u[c[2]]))
    for c in combinations(xbs, 3):
        gens.append(('*'.join(c), u[c[0]] + u[c[1]] + u[c[2]]))
    for a, b in combinations(ys, 2):
        gens.append((a + '*' + b, u[a] + u[b]))
    return gens


def analyse():
    S = setup()
    vw = vev_weights(S)
    Wm = sp.Matrix([[R(x) for x in w] for _, _, w in vw])
    comp_rank = Wm.rank()
    # unbroken Cartan: null space of VEV weights
    null = Wm.nullspace()
    # canonical t_ex: in null space, orthogonal to Y and to all unbroken non-abelian roots
    unbroken_roots = [r for f in S['facs'] if f['name'] in ('SU3c', 'SU2L', 'SU2b') for r in f['roots']]
    t = sp.symbols('c0:%d' % len(null))
    v = sum((t[i] * null[i] for i in range(len(null))), sp.zeros(16, 1))
    Y = vec(A.Y_PAPER)
    eqs = [(v.T * Y)[0]] + [(v.T * vec(r))[0] for r in unbroken_roots]
    sol = sp.linsolve(eqs, t)
    s = list(sol)[0]
    free = sorted(set().union(*[e.free_symbols for e in s]), key=str)
    assert len(free) == 1, free
    tex = v.subs(dict(zip(t, s))).subs(free[0], 1)
    tex = sp.simplify(tex)
    # normalise: Q_ex(q) = +1 for the left-handed quark doublets q3 (10 of SU(5): +1)
    q3w = vec(S['match']['q3']['weights'][0])
    tex = tex / (tex.T * q3w)[0]
    t23 = vec(T_EXTRA_23D)
    # invariant charge rank in the U(1) space
    gens = invariant_generators(S)
    G = sp.Matrix.hstack(*[g for _, g in gens]).T
    inv_rank = G.rank()
    U = u1_basis(S)
    return dict(S=S, vev=vw, Wm=Wm, comp_rank=comp_rank, null_dim=len(null), t_ex=tex,
                t_ex_23d=t23, inv_gens=gens, inv_rank=inv_rank, u1_dim=len(U),
                unbroken_roots=unbroken_roots)


if __name__ == '__main__':
    r = analyse()
    print('VEV components', len(r['vev']), 'component rank', r['comp_rank'], 'unbroken Cartan dim', r['null_dim'])
    print('U(1) dim', r['u1_dim'], 'invariant-charge rank', r['inv_rank'], 'of', len(r['inv_gens']), 'generators')
    print('t_ex (auditor, Q(q)=1):', list(r['t_ex']))
    print('23D t_extra orthogonal to VEV weights:', list(r['Wm'] * r['t_ex_23d']) == [0] * len(r['vev']))
