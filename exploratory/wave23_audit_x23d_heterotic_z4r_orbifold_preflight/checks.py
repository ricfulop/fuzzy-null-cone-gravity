"""Spot checks of Track 23D's surviving claims with this folder's independent engine (Audit X23D):
sector counts and charges, Z4^R anomalies, operator charge sums, the dimension-5 estimate,
F-gradient ranks of the R-charge-2 monomials, bare trilinear Yukawa ranks and a D-flatness LP."""
import os
import random
import sys
from fractions import Fraction as Fr
from itertools import combinations

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import sympy as sp  # noqa: E402
import analysis as A  # noqa: E402
import model_kappl as M  # noqa: E402
import singlets as SG  # noqa: E402
import vacuum as Vm  # noqa: E402

PAPER_Z4R = (0, 1, 0, 0, 0, 0, 1, 0, 0)   # R'_2 + 2 n3 (the q_X part is a gauge rotation)


def sector_counts(S):
    out = {}
    for irr in S['irreps']:
        out[irr['sector']] = out.get(irr['sector'], 0) + 1
    return dict(sorted(out.items()))


def electric_charges_integral(S):
    """Color singlets: T3 + Y integral; color triplets: charges in Z +- 1/3 (no fractional exotics)."""
    f2 = S['fac']['SU2L']
    bad = []
    for irr in S['irreps']:
        for w in irr['weights']:
            t3 = Fr(A.dynkin(f2, w)[0], 2)
            q = t3 - A.dot(A.Y_PAPER, w)   # standard Y = -printed
            if irr['rep']['SU3c'] == '1' and q.denominator != 1:
                bad.append(irr['sector'])
            if irr['rep']['SU3c'] != '1' and (3 * q).denominator != 1:
                bad.append(irr['sector'])
    return len(bad) == 0


def gravitational_anomaly(S):
    """A_grav for the source's Z4^R in 23D's bookkeeping: gravitino -21, gauginos +1 each,
    six geometric modulini and the dilatino -1 each, chiral matter sum dim*(q - 1)."""
    qr = {row['c']: row['qR'] for row in S['table']}
    lab = {id(v): k for k, v in S['match'].items()}
    matter = sum(irr['dim'] * (qr[lab[id(irr)]] - 1) for irr in S['irreps'])
    n_gauge = sum(len(f['roots']) for f in S['facs']) + 16
    return dict(gravitino=-21, gauginos=n_gauge, moduli_dilatino=-7, matter=int(matter),
                total=int(-21 + n_gauge - 7 + matter))


def mixed_anomalies_23d_units(S):
    """A_G = sum over chiral multiplets of l(r) (q - 1) + l(adj), l(fund) = 1/2, printed charges."""
    qr = {row['c']: row['qR'] for row in S['table']}
    lab = {id(v): k for k, v in S['match'].items()}
    out = {}
    for g in SG.GROUPS:
        s = Fr(SG.ADJ_TWO_L[g], 2)
        for irr in S['irreps']:
            r = irr['rep'][g]
            if r == '1':
                continue
            mult = irr['dim'] // A_dim(r)
            s += Fr(SG.TWO_L[r], 2) * mult * (qr[lab[id(irr)]] - 1)
        out[g] = s
    return out


def A_dim(r):
    return SG.DIM[r]


def operator_sums():
    """Z4^R charges: matter 1, Higgs 0, W charge 2."""
    q = dict(Q=1, U=1, D=1, L=1, E=1, Hu=0, Hd=0)
    ops = {'mu HuHd': ('Hu', 'Hd'), 'QQQL': ('Q', 'Q', 'Q', 'L'), 'UUDE': ('U', 'U', 'D', 'E'),
           'LQD': ('L', 'Q', 'D'), 'LLE': ('L', 'L', 'E'), 'UDD': ('U', 'D', 'D'), 'LHu': ('L', 'Hu'),
           'QUHu': ('Q', 'U', 'Hu'), 'QDHd': ('Q', 'D', 'Hd'), 'LEHd': ('L', 'E', 'Hd'),
           'LHuLHu': ('L', 'Hu', 'L', 'Hu')}
    return {k: sum(q[x] for x in v) % 4 for k, v in ops.items()}


def dim5_coefficient(m32_gev=Fr(1000), mpl_gev=Fr(2435, 1000) * 10 ** 18):
    return float(m32_gev / mpl_gev ** 2)


# ---------------------------------------------------------------- F-gradient ranks
def _comp_symbols(S, label):
    irr = S['match'][label]
    rep = irr['rep']
    n = 3 if rep['SU3h'] != '1' else 2 if rep['SU2a'] == '2' else 1
    return [sp.Symbol('%s_%d' % (label, c)) for c in range(1, n + 1)]


def r2_monomials(S):
    """R-charge-2 (mod 4) holomorphic invariants: SU(3)_h mesons/baryons/antibaryons of all
    x, xb; SU(2)_y bilinears of all y; hidden-singlet SM singlets.  Built from printed charges."""
    qr = {row['c']: row['qR'] for row in S['table']}
    xs = ['x%d' % i for i in range(1, 6)]
    xbs = ['xb%d' % i for i in range(1, 6)]
    ys = ['y%d' % i for i in range(1, 7)]
    sym = {l: _comp_symbols(S, l) for l in xs + xbs + ys}
    su3, su2, sing = [], [], []
    for a in xs:
        for b in xbs:
            if (qr[a] + qr[b]) % 4 == 2:
                su3.append((b + '*' + a, sum(sym[a][c] * sym[b][c] for c in range(3))))
    for trip in combinations(xs, 3):
        if sum(qr[t] for t in trip) % 4 == 2:
            su3.append(('*'.join(trip), sp.Matrix([sym[t] for t in trip]).det()))
    for trip in combinations(xbs, 3):
        if sum(qr[t] for t in trip) % 4 == 2:
            su3.append(('*'.join(trip), sp.Matrix([sym[t] for t in trip]).det()))
    for a, b in combinations(ys, 2):
        if (qr[a] + qr[b]) % 4 == 2:
            su2.append((a + '*' + b, sym[a][0] * sym[b][1] - sym[a][1] * sym[b][0]))
    lab = {id(v): k for k, v in S['match'].items()}
    for irr in S['irreps']:
        r = irr['rep']
        if r['SU3c'] == '1' and r['SU2L'] == '1' and r['SU3h'] == '1' and r['SU2a'] == '1' \
                and r['SU2b'] == '1' and irr['qY'] == 0:
            l = lab[id(irr)]
            if qr[l] % 4 == 2:
                sing.append((l, sp.Symbol(l)))
    return dict(SU3=su3, SU2=su2, singlet=sing, sym=sym)


def f_gradient_ranks(S, seed=20261204):
    mons = r2_monomials(S)
    rng = random.Random(seed)
    vac = {}
    for l, comps in list(M.VEV_X.items()) + list(M.VEV_Y.items()):
        for c in comps:
            vac[sp.Symbol('%s_%d' % (l, c))] = rng.randint(2, 97)
    for l in M.VEV_SINGLETS:
        vac[sp.Symbol(l)] = rng.randint(2, 97)
    out = {}
    for key in ('SU3', 'SU2', 'singlet'):
        exprs = [e for _, e in mons[key]]
        if key == 'singlet':
            # each R=2 singlet phi enters linearly: dW/d(phibar_i) = f_i(M0): one constraint each
            out[key] = len(exprs)
            continue
        vars_ = sorted(set().union(*[e.free_symbols for e in exprs]), key=str)
        J = sp.Matrix([[sp.diff(e, v) for v in vars_] for e in exprs])
        Jv = J.subs({v: vac.get(v, 0) for v in vars_})
        out[key] = Jv.rank()
    out['counts'] = {k: len(mons[k]) for k in ('SU3', 'SU2', 'singlet')}
    out['labels'] = {k: [n for n, _ in mons[k]] for k in ('SU3', 'SU2', 'singlet')}
    return out


# ---------------------------------------------------------------- trilinear Yukawas
def allowed_trilinear(S, a, b, c):
    ia, ib, ic = (S['match'][x] for x in (a, b, c))
    da, db, dc = (SG.discrete_charges(i) for i in (ia, ib, ic))
    for j in range(3):
        if (da[j] + db[j] + dc[j]) % 4 != 2:
            return False
    for j in range(3, 9):
        if (da[j] + db[j] + dc[j]) % 2:
            return False
    wb = set(ib['weights'])
    for wa in ia['weights']:
        for wc in ic['weights']:
            need = tuple(-(x + y) for x, y in zip(wa, wc))
            if need in wb:
                return True
    return False


def yukawa_ranks(S, seed=7):
    rng = random.Random(seed)
    hu = ['hb1', 'hb3', 'hb4']
    hd = ['h1', 'h3', 'h5', 'h6']
    sets = {'u': (['q1', 'q2', 'q3'], ['ub1', 'ub2', 'ub3'], hu),
            'd': (['q1', 'q2', 'q3'], ['db1', 'db2', 'db3'], hd),
            'e': (['l1', 'l2', 'l3'], ['eb1', 'eb2', 'eb3'], hd)}
    out, allowed = {}, {}
    for k, (L, R, H) in sets.items():
        ov = {h: rng.randint(2, 50) for h in H}
        Mx = sp.zeros(3, 3)
        lst = []
        for i, a in enumerate(L):
            for j, b in enumerate(R):
                for h in H:
                    if allowed_trilinear(S, a, b, h):
                        Mx[i, j] += rng.randint(2, 50) * ov[h]
                        lst.append('%s %s %s' % (a, b, h))
        out[k] = Mx.rank()
        allowed[k] = lst
    return out, allowed


def marked_support_dflat(S):
    inv = [v for v in SG.generating_invariants(S)
           if all(n in set(M.VEV_SINGLETS) | set(M.VEV_X) | set(M.VEV_Y) for n in v['names'])
           and int(v['qZ4R']) % 4 == 0]
    fields = sorted(set(M.VEV_SINGLETS) | set(M.VEV_X) | set(M.VEV_Y))
    return SG.dflat_lp(S, inv, require_all=False, cover=fields)


def dflat_cones(S, res):
    """Maximal leading-order D-flat cones (numerical LP) of four invariant sets: the marked support
    (all its invariants / its R-neutral ones), every source-parity-even generating invariant of the
    model, and all 112 generating invariants.  Their abelian ranks show where U(1)_ex can break."""
    tex = [Fr(int(x.p), int(x.q)) for x in res['t_ex']]
    inv = SG._charged_invariants(S, tex)
    fields = set(M.VEV_SINGLETS) | set(M.VEV_X) | set(M.VEV_Y)
    marked = [v for v in inv if all(n in fields for n in v['names'])]
    sets = {'marked_all': marked,
            'marked_R_neutral': [v for v in marked if int(v['qZ4R']) % 4 == 0],
            'source_parity_even': [v for v in inv if int(v['qZ4R']) % 2 == 0],
            'all': inv}
    out = {}
    for k, v in sets.items():
        d = SG.dflat_support(S, v)
        d.pop('support', None)
        d.pop('max_eq_residual', None)
        d.pop('anomalous_charge', None)
        d['n_invariants'] = len(v)
        out[k] = d
    return out


def run():
    res = Vm.analyse()
    S = res['S']
    out = {}
    out['sector_counts'] = sector_counts(S)
    out['n_irreps'] = len(S['irreps'])
    out['n_weights'] = sum(i['dim'] for i in S['irreps'])
    out['k_Y'] = str(2 * A.dot(A.Y_PAPER, A.Y_PAPER))
    out['charges_integral'] = electric_charges_integral(S)
    A_, N = SG.anomaly_coefficients(S)
    out['Z4R_anomaly_phases'] = {g: str(v) for g, v in SG.anomaly_phases(PAPER_Z4R, A_, N).items()}
    out['parity_anomaly_phases'] = {g: str(v) for g, v in
                                    SG.anomaly_phases(tuple(2 * x for x in PAPER_Z4R), A_, N).items()}
    out['mixed_23d_units'] = {g: str(v) for g, v in mixed_anomalies_23d_units(S).items()}
    out['A_grav'] = gravitational_anomaly(S)
    out['operator_sums_mod4'] = operator_sums()
    out['dim5_coefficient_per_GeV'] = dim5_coefficient()
    out['F_gradient'] = f_gradient_ranks(S)
    yr, yl = yukawa_ranks(S)
    out['yukawa_ranks'] = yr
    out['yukawa_allowed'] = yl
    out['dflat_lp'] = marked_support_dflat(S)
    out['dflat_cones'] = dflat_cones(S, res)
    return out


if __name__ == '__main__':
    import json
    print(json.dumps(run(), indent=1, default=str))
