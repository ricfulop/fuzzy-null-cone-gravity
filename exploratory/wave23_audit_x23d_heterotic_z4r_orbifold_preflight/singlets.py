"""SM-singlet enumeration under the extra U(1) and the matter-parity remnant test (Audit X23D).

Remnant test.  A candidate matter parity is an element of
    (gauge Cartan torus, t in R^16)  x  Z4^3 (plane H-momenta R'_j)
    x Z2^6 (point-group numbers k, l and space-group numbers n1, n3, n5, n2+n4+n6)
acting on the scalar of a state (p, R', k, l, n) with phase
    t.p + sum_j r_j R'_j / 4 + sum_a s_a d_a / 2   (mod 1).
It must (i) leave every VEV component invariant, (ii) commute with SU(3)_C x SU(2)_L,
(iii) act as -1 on the 15 MSSM matter multiplets, optionally (iv) as +1 on the seven Higgs
candidates of Eq. (3.4), and (v) rotate theta by +-1 (sum r_j even).  This group contains
every symmetry the source uses (the Z4^R = q_X + R'_2 + 2 n3 and its lifts by hidden
Cartans) and more; elements need not be anomaly free, so "no element" is a conservative
statement.  Solvability of A t = b (mod 1) for real t is decided exactly: it holds iff
y.b is an integer for every y in a Z-basis of the integer left kernel {y : y^T A = 0}.
"""
import os
import sys
from fractions import Fraction as Fr
from itertools import product
from math import gcd

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import sympy as sp  # noqa: E402
import analysis as A  # noqa: E402
import vacuum as Vm  # noqa: E402

MATTER = ['q1', 'q2', 'q3', 'ub1', 'ub2', 'ub3', 'db1', 'db2', 'db3',
          'l1', 'l2', 'l3', 'eb1', 'eb2', 'eb3']
HIGGS = ['hb1', 'hb3', 'hb4', 'h1', 'h3', 'h5', 'h6']   # Eq. (3.4): h_u, h_d candidates
MODULI = (4, 4, 4, 2, 2, 2, 2, 2, 2)


def discrete_charges(irr):
    Rp = tuple(int(2 * x) for x in irr['R'])
    sec = irr['sector']
    k = 1 if sec in ('T10', 'T11') else 0
    l_ = 1 if sec in ('T01', 'T11') else 0
    n = irr['n']
    d = (n.get(1, 0), n.get(3, 0), n.get(5, 0), n.get(2, 0) + n.get(4, 0) + n.get(6, 0))
    return Rp + (k, l_) + d


# ---------------------------------------------------------------- exact integer left kernel
def int_left_kernel(rows):
    """Z-basis of {y in Z^m : sum_i y_i rows_i = 0} for rational row vectors (unimodular reduction)."""
    m = len(rows)
    den = 1
    for r in rows:
        for x in r:
            den = den * Fr(x).denominator // gcd(den, Fr(x).denominator)
    M = [[int(Fr(x) * den) for x in r] for r in rows]
    U = [[1 if i == j else 0 for j in range(m)] for i in range(m)]
    ncol = len(M[0]) if M else 0
    piv_row = 0
    for c in range(ncol):
        # bring gcd of column c (rows >= piv_row) to piv_row using extended Euclid row operations
        while True:
            nz = [i for i in range(piv_row, m) if M[i][c] != 0]
            if not nz:
                break
            i0 = min(nz, key=lambda i: abs(M[i][c]))
            M[piv_row], M[i0] = M[i0], M[piv_row]
            U[piv_row], U[i0] = U[i0], U[piv_row]
            done = True
            for i in range(piv_row + 1, m):
                if M[i][c] != 0:
                    qt = M[i][c] // M[piv_row][c]
                    M[i] = [a - qt * b for a, b in zip(M[i], M[piv_row])]
                    U[i] = [a - qt * b for a, b in zip(U[i], U[piv_row])]
                    if M[i][c] != 0:
                        done = False
            if done:
                break
        if any(M[i][c] != 0 for i in range(piv_row, m)):
            piv_row += 1
        if piv_row == m:
            break
    ker = [U[i] for i in range(m) if all(x == 0 for x in M[i])]
    for y in ker:  # exact verification
        for c in range(ncol):
            assert sum(y[i] * Fr(rows[i][c]) for i in range(m)) == 0
    return ker


# ---------------------------------------------------------------- data
def build(res=None):
    res = res or Vm.analyse()
    S = res['S']
    tex = [Fr(int(sp.fraction(x)[0]), int(sp.fraction(x)[1])) for x in res['t_ex']]
    sm_roots = [r for f in S['facs'] if f['name'] in ('SU3c', 'SU2L') for r in f['simple']]
    return res, S, tex, sm_roots


def sm_singlet_components(S, tex):
    """Every SM-singlet component (SU(3)_C, SU(2)_L trivial and Y = 0) of the 92 irreps."""
    qr = {row['c']: row['qR'] for row in S['table']}
    lab = {id(v): k for k, v in S['match'].items()}
    out = []
    for irr in S['irreps']:
        if irr['rep']['SU3c'] != '1' or irr['rep']['SU2L'] != '1' or irr['qY'] != 0:
            continue
        name = lab[id(irr)]
        for w in irr['weights']:
            comp = {}
            for fn in ('SU3h', 'SU2a', 'SU2b'):
                if irr['rep'][fn] != '1':
                    comp[fn] = A.dynkin(S['fac'][fn], w)
            out.append(dict(label=name, irrep=irr, weight=w, comp=comp,
                            Qex=A.dot(tex, w), qZ4R=qr[name], disc=discrete_charges(irr)))
    return out


def comp_label(c):
    if not c['comp']:
        return c['label']
    inv3 = {v: k for k, v in Vm.SU3_TRIPLET.items()}
    inv3b = {v: k for k, v in Vm.SU3_ANTI.items()}
    inv2 = {v: k for k, v in Vm.SU2_DOUBLET.items()}
    parts = []
    for fn, d in sorted(c['comp'].items()):
        if fn == 'SU3h':
            idx = inv3.get(d) if c['irrep']['rep']['SU3h'] == '3' else inv3b.get(d)
        else:
            idx = inv2.get(d)
        parts.append('%s[%s]' % ({'SU3h': '', 'SU2a': '', 'SU2b': ''}[fn], idx))
    return c['label'] + ''.join(parts)


# ---------------------------------------------------------------- remnant test
class RemnantTest:
    def __init__(self, S, vev_rows, sm_roots, matter, higgs=None, matter_phase=Fr(1, 2), theta_mod4=(0, 2)):
        # each row: (weight, disc, target)   target: required phase mod 1
        # matter_phase 1/2 with theta in {0, 2}/4: matter parity (times (-1)^F);
        # matter_phase 1/4 with theta 1/4: a Z4^R with the source's charges (matter 1, Higgs 0).
        self.theta_mod4 = tuple(theta_mod4)
        self.rows = []
        for r in sm_roots:
            self.rows.append((r, (0,) * 9, Fr(0)))
        for w, d in vev_rows:
            self.rows.append((w, d, Fr(0)))
        for lab in matter:
            irr = S['match'][lab]
            self.rows.append((irr['weights'][0], discrete_charges(irr), matter_phase))
        for lab in (higgs or []):
            irr = S['match'][lab]
            self.rows.append((irr['weights'][0], discrete_charges(irr), Fr(0)))

    def solutions(self, extra=(), allowed=None):
        rows = list(self.rows) + [(w, d, Fr(0)) for w, d in extra]
        ker = int_left_kernel([w for w, _, _ in rows])
        # y.b = y.target - sum_j r_j (y.R'_j)/4 - sum_a s_a (y.d_a)/2 must be an integer
        pre = []
        for y in ker:
            s0 = sum(yi * t for yi, (_, _, t) in zip(y, rows))
            sd = [sum(yi * d[j] for yi, (_, d, _) in zip(y, rows)) for j in range(9)]
            pre.append((s0, sd))
        sols = []
        space = allowed if allowed is not None else product(*[range(mm) for mm in MODULI])
        for choice in space:
            if (choice[0] + choice[1] + choice[2]) % 4 not in self.theta_mod4:
                continue
            ok = True
            for s0, sd in pre:
                v = s0 - sum(Fr(choice[j] * sd[j], MODULI[j]) for j in range(9))
                if v.denominator != 1:
                    ok = False
                    break
            if ok:
                sols.append(choice)
        return sols


# ---------------------------------------------------------------- discrete anomalies
GROUPS = ('SU3c', 'SU2L', 'SU3h', 'SU2a', 'SU2b')
DIM = {'1': 1, '2': 2, '3': 3, '3b': 3}
TWO_L = {'1': 0, '2': 1, '3': 1, '3b': 1}
ADJ_TWO_L = {'SU3c': 6, 'SU2L': 4, 'SU3h': 6, 'SU2a': 4, 'SU2b': 4}


def anomaly_coefficients(S):
    """A[G][j] = sum over chiral multiplets of (2 x Dynkin index) x (boson charge j); N[G] = sum of 2l."""
    A_ = {g: [0] * 9 for g in GROUPS}
    N = {g: 0 for g in GROUPS}
    for irr in S['irreps']:
        d = discrete_charges(irr)
        for g in GROUPS:
            r = irr['rep'][g]
            if r == '1':
                continue
            mult = 1
            for h in GROUPS:
                if h != g:
                    mult *= DIM[irr['rep'][h]]
            N[g] += mult * TWO_L[r]
            for j in range(9):
                A_[g][j] += mult * TWO_L[r] * d[j]
    return A_, N


def anomaly_phases(choice, A_, N):
    """Mixed G-G-element anomaly in phase units mod 1 (fermion phase = boson phase - theta phase;
    gauginos carry the theta phase).  The gauge-torus part is universal and is dropped."""
    th = Fr(choice[0] + choice[1] + choice[2], 4)
    return {g: (sum(Fr(choice[j] * A_[g][j], MODULI[j]) for j in range(9)) - th * N[g] + th * ADJ_TWO_L[g]) % 1
            for g in GROUPS}


def universal_choices(S, strict=True, theta_mod4=(0, 2), values=None):
    """Discrete parts whose mixed anomalies vanish for every gauge factor (strict: an exact,
    non-perturbatively unbroken parity, like the source's matter parity), or are merely universal
    (strict=False: Green-Schwarz cancelled, hence broken by e^{-aS} effects, like the source's Z4^R)."""
    A_, N = anomaly_coefficients(S)
    out = []
    for choice in product(*[range(mm) for mm in MODULI]):
        if (choice[0] + choice[1] + choice[2]) % 4 not in theta_mod4:
            continue
        ph = set(anomaly_phases(choice, A_, N).values())
        ok = (ph == {Fr(0)}) if strict else (len(ph) == 1)
        if ok and values is not None:
            ok = ph <= set(values)
        if ok:
            out.append(choice)
    return out


def single_invariant_test(S, inv, allowed):
    """For each U(1)_ex-charged generating invariant: number of allowed matter-parity elements
    (no other VEVs imposed) under which it is even.  Zero for all of them is a model-wide no-go."""
    T = RemnantTest(S, [], [r for f in S['facs'] if f['name'] in ('SU3c', 'SU2L') for r in f['simple']],
                    MATTER, None)
    out = []
    for v in inv:
        if v['Qex'] == 0:
            continue
        out.append(dict(invariant='*'.join(v['names']), Qex=str(v['Qex']), qZ4R=str(v['qZ4R']),
                        n_even_parities=len(T.solutions(extra=[(v['weight'], v['disc'])], allowed=allowed))))
    return out


def run(verbose=True):
    res, S, tex, sm_roots = build()
    vev = [(w, discrete_charges(S['match'][lab])) for lab, _, w in res['vev']]
    comps = sm_singlet_components(S, tex)
    out = dict(t_ex=[str(x) for x in tex])
    out['n_sm_singlet_components'] = len(comps)
    hist = {}
    for c in comps:
        hist[str(c['Qex'])] = hist.get(str(c['Qex']), 0) + 1
    out['Qex_histogram'] = hist
    tests = {}
    for mode, higgs in (('matter_only', None), ('matter_and_higgs', HIGGS)):
        T = RemnantTest(S, vev, sm_roots, MATTER, higgs)
        base = T.solutions()
        rows = []
        for c in comps:
            if c['Qex'] == 0:
                continue
            sol = T.solutions(extra=[(c['weight'], c['disc'])])
            rows.append(dict(component=comp_label(c), Qex=str(c['Qex']), qZ4R=str(c['qZ4R']),
                             n_parity_elements=len(sol)))
        tests[mode] = dict(baseline_discrete_solutions=len(base), baseline_example=list(base[0]) if base else None,
                           charged=rows)
    out['remnant'] = tests
    out['components'] = [dict(component=comp_label(c), Qex=str(c['Qex']), qZ4R=str(c['qZ4R']),
                              Rprime=list(c['disc'][:3])) for c in comps]
    if verbose:
        print('SM-singlet components', len(comps), 'Q_ex histogram', hist)
        for mode, t in tests.items():
            nz = [r for r in t['charged'] if r['n_parity_elements']]
            print(mode, 'baseline solutions', t['baseline_discrete_solutions'], 'example', t['baseline_example'],
                  '| charged components', len(t['charged']), 'with a surviving parity:', len(nz))
    return out


# ---------------------------------------------------------------- D-flatness LP (numerical)
def dflat_lp(S, inv, require_all=True, cover=None):
    """Numerical LP: exists c (c_i >= 1 on every listed invariant if require_all) with zero charge
    under every non-anomalous U(1) and anomalous charge <= -1 (FI cancellation with the sign of
    the source's M_FI)?  A leading-order D-flatness witness, not a proof."""
    import numpy as np
    from scipy.optimize import linprog
    U = Vm.u1_basis(S)
    tA = Vm.vec(S['t_anom'])
    Ub = sp.Matrix.hstack(*U)
    tA_u = Ub * ((Ub.T * Ub).inv() * Ub.T * tA)
    na = [u - (u.T * tA_u)[0] / (tA_u.T * tA_u)[0] * tA_u for u in U]
    Wm = np.array([[float(x) for x in v['weight']] for v in inv])
    Aeq = np.array([[float(x) for x in u] for u in na]) @ Wm.T
    qa = Wm @ np.array([float(x) for x in tA])
    lb = 1.0 if require_all else 0.0
    Aub, bub = [qa], [-1.0]
    for f in (cover or []):   # every listed field must enter the D-flat monomial
        Aub.append(-np.array([1.0 if f in v['names'] else 0.0 for v in inv]))
        bub.append(-1.0)
    res = linprog(np.ones(len(inv)), A_ub=np.array(Aub), b_ub=np.array(bub), A_eq=Aeq,
                  b_eq=np.zeros(Aeq.shape[0]), bounds=[(lb, None)] * len(inv), method='highs')
    return dict(n_invariants=len(inv), feasible=bool(res.status == 0),
                max_eq_residual=float(abs(Aeq @ res.x).max()) if res.status == 0 else None)


def dflat_support(S, inv):
    """Numerical LP for the maximal D-flat cone inside a support: maximise sum s_v with
    0 <= s_v <= min(1, c_v), c >= 0, zero non-anomalous charge and anomalous charge <= -1.
    The cone is closed under addition, so the optimum's support is the union of the supports of
    all D-flat monomials built from these invariants.  Reports its size, its abelian rank and how
    many U(1)_ex-charged invariants it contains (leading-order Kahler metric; a witness, not a proof)."""
    import numpy as np
    from scipy.optimize import linprog
    U = Vm.u1_basis(S)
    tA = Vm.vec(S['t_anom'])
    Ub = sp.Matrix.hstack(*U)
    tA_u = Ub * ((Ub.T * Ub).inv() * Ub.T * tA)
    na = [u - (u.T * tA_u)[0] / (tA_u.T * tA_u)[0] * tA_u for u in U]
    n = len(inv)
    Wm = np.array([[float(x) for x in v['weight']] for v in inv])
    Aeq_c = np.array([[float(x) for x in u] for u in na]) @ Wm.T
    qa = Wm @ np.array([float(x) for x in tA])
    Aeq = np.hstack([Aeq_c, np.zeros((Aeq_c.shape[0], n))])
    Aub = [np.concatenate([qa, np.zeros(n)])]
    bub = [-1.0]
    for i in range(n):
        row = np.zeros(2 * n)
        row[i], row[n + i] = -1.0, 1.0
        Aub.append(row)
        bub.append(0.0)
    cost = np.concatenate([np.zeros(n), -np.ones(n)])
    res = linprog(cost, A_ub=np.array(Aub), b_ub=np.array(bub), A_eq=Aeq, b_eq=np.zeros(Aeq.shape[0]),
                  bounds=[(0, None)] * n + [(0, 1)] * n, method='highs')
    if res.status != 0:
        return dict(feasible=False, n_support=0, support_rank=0, n_charged_in_support=0)
    c = res.x[:n]
    sup = [i for i in range(n) if res.x[n + i] > 0.5]
    rank = u1_rank(S, [inv[i]['weight'] for i in sup])
    nch = sum(1 for i in sup if inv[i].get('Qex', 0) != 0)
    return dict(feasible=True, n_support=len(sup), support_rank=rank, n_charged_in_support=nch,
                max_eq_residual=float(abs(Aeq_c @ c).max()), anomalous_charge=float(qa @ c),
                support=['*'.join(inv[i]['names']) for i in sup])


# ---------------------------------------------------------------- model-wide (any support) search
def generating_invariants(S):
    """Generating set of hidden-gauge-invariant SM-singlet monomials of the whole spectrum:
    hidden-singlet SM singlets, mesons, baryons, antibaryons and SU(2) bilinears.  Each is
    returned with its total weight (U(1) part; nonabelian parts cancel), its discrete charges
    and its printed Z4R charge."""
    from itertools import combinations
    lab = {id(v): k for k, v in S['match'].items()}
    qr = {row['c']: row['qR'] for row in S['table']}
    sing = [i for i in S['irreps'] if i['rep']['SU3c'] == '1' and i['rep']['SU2L'] == '1' and i['qY'] == 0]
    g = {'1': [], '3': [], '3b': [], 'y': [], 'z': []}
    for i in sing:
        r = i['rep']
        key = ('3' if r['SU3h'] == '3' else '3b' if r['SU3h'] == '3b' else
               'y' if r['SU2a'] == '2' else 'z' if r['SU2b'] == '2' else '1')
        g[key].append(i)
    combos = [(i,) for i in g['1']]
    combos += [(a, b) for a in g['3'] for b in g['3b']]
    combos += list(combinations(g['3'], 3)) + list(combinations(g['3b'], 3))
    combos += list(combinations(g['y'], 2)) + list(combinations(g['z'], 2))
    out = []
    for c in combos:
        w = [Fr(0)] * 16
        for i in c:
            u = A.u1_part(S['P'], i['weights'][0])
            w = [a + Fr(int(sp.fraction(b)[0]), int(sp.fraction(b)[1])) for a, b in zip(w, u)]
        d = tuple(sum(discrete_charges(i)[j] for i in c) for j in range(9))
        names = tuple(lab[id(i)] for i in c)
        out.append(dict(names=names, weight=tuple(w), disc=d, qZ4R=sum(qr[n] for n in names)))
    return out


def u1_rank(S, weights):
    if not weights:
        return 0
    return sp.Matrix([[Vm.R(x) for x in w] for w in weights]).rank()


def _charged_invariants(S, tex):
    u_ex = [Fr(int(sp.fraction(x)[0]), int(sp.fraction(x)[1])) for x in A.u1_part(S['P'], tuple(tex))]
    inv = generating_invariants(S)
    for v in inv:
        v['Qex'] = A.dot(u_ex, v['weight'])
        v['qA'] = A.dot(S['t_anom'], v['weight'])
    return inv


def _greedy_runs(S, inv, T, allowed, n_runs, seed, verbose, tag):
    """Randomised greedy supports.  Every run starts with the invariants of negative anomalous
    charge (the only ones that can cancel the FI term; none is U(1)_ex-charged), then takes the
    U(1)_ex-charged invariants before the neutral ones (even runs) or interleaved with them (odd
    runs).  An invariant is kept whenever an allowed symmetry element still exists.  Each final
    support is then tested for leading-order D-flatness by the maximal-cone LP."""
    import random
    rng = random.Random(seed)
    runs = []
    for k in range(n_runs):
        neg = [v for v in inv if v['qA'] < 0]
        charged = [v for v in inv if v['Qex'] != 0]
        neutral = [v for v in inv if v['Qex'] == 0 and v['qA'] >= 0]
        rng.shuffle(neg)
        rng.shuffle(charged)
        rng.shuffle(neutral)
        rest = charged + neutral
        if k % 2:
            rng.shuffle(rest)
        V = []
        for v in neg + rest:
            if T.solutions(extra=[(x['weight'], x['disc']) for x in V + [v]], allowed=allowed):
                V.append(v)
        sols = T.solutions(extra=[(x['weight'], x['disc']) for x in V], allowed=allowed)
        rank = u1_rank(S, [x['weight'] for x in V])
        nch = sum(1 for x in V if x['Qex'] != 0)
        d = dflat_support(S, V)
        full = bool(d['feasible'] and d['support_rank'] == 8 and d['n_charged_in_support'] > 0)
        runs.append(dict(run=k, order='charged_first' if k % 2 == 0 else 'interleaved',
                         n_invariants=len(V), abelian_rank=rank, n_Qex_charged=nch,
                         n_negative_qanom=sum(1 for x in V if x['qA'] < 0),
                         n_symmetry_elements=len(sols), example_element=list(sols[0]) if sols else None,
                         charged=[['*'.join(x['names']), str(x['Qex']), str(x['qZ4R'])] for x in V if x['Qex'] != 0],
                         support=['*'.join(x['names']) for x in V], dflat=d, full_breaking_dflat=full))
        if verbose:
            print(tag, 'run', k, runs[-1]['order'], 'kept', len(V), 'abelian rank', rank, 'Qex-charged kept', nch,
                  '| D-flat cone', d['n_support'], 'rank', d['support_rank'], 'charged', d['n_charged_in_support'],
                  flush=True)
    return runs


def model_wide_search(n_runs=16, seed=20261204, verbose=True, strict=True, higgs=('hb1', 'h1')):
    """Search for a D-flat support that breaks every U(1) but Y (abelian rank 8, nine U(1)s minus
    hypercharge, with a U(1)_ex-charged invariant) while an exact matter parity survives: an element
    of the Cartan torus x discrete group that is -1 on the 15 matter multiplets, +1 on the light
    Higgs pair (hb1, h1), and whose discrete anomaly phases all vanish (strict).  A run that succeeds
    is a counterexample to a model-wide obstruction; none succeeding would be evidence, not proof."""
    res, S, tex, sm_roots = build()
    inv = _charged_invariants(S, tex)
    T = RemnantTest(S, [], sm_roots, MATTER, list(higgs) if higgs else None)
    allowed = universal_choices(S, strict)
    runs = _greedy_runs(S, inv, T, allowed, n_runs, seed, verbose, 'parity')
    return dict(n_generating_invariants=len(inv), higgs_even=list(higgs or []), strict=strict,
                n_allowed_discrete=len(allowed), n_negative_qanom=sum(1 for v in inv if v['qA'] < 0),
                n_negative_qanom_charged=sum(1 for v in inv if v['qA'] < 0 and v['Qex'] != 0),
                Qex_vs_parity=sorted({(str(v['Qex']), int(v['qZ4R']) % 2) for v in inv}),
                runs=runs, n_full_breaking_dflat=sum(1 for r in runs if r['full_breaking_dflat']))


def z4r_search(n_runs=8, seed=20261205, higgs=('hb1', 'h1'), verbose=True):
    """As model_wide_search, but the surviving element must be a Z4^R with the source's charges
    (matter 1, light Higgs pair 0, theta 1) whose discrete anomaly is universal with value 0 or 1/2
    (Green-Schwarz, as for the source's Z4^R), so that its square, matter parity, is exact."""
    res, S, tex, sm_roots = build()
    inv = _charged_invariants(S, tex)
    allowed = universal_choices(S, strict=False, theta_mod4=(1,), values=(Fr(0), Fr(1, 2)))
    T = RemnantTest(S, [], sm_roots, MATTER, list(higgs), matter_phase=Fr(1, 4), theta_mod4=(1,))
    vev = [(w, discrete_charges(S['match'][lab])) for lab, _, w in res['vev']]
    base = T.solutions(extra=vev, allowed=allowed)
    runs = _greedy_runs(S, inv, T, allowed, n_runs, seed, verbose, 'Z4R')
    return dict(n_allowed_discrete=len(allowed), baseline_marked_support=len(base), higgs_zero=list(higgs),
                runs=runs, n_full_breaking_dflat=sum(1 for r in runs if r['full_breaking_dflat']))


if __name__ == '__main__':
    run()
