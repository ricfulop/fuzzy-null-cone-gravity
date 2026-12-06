"""Tests for Track 23H: verdict code (erratum 51 grade flips, erratum 33 reachability), provenance, hygiene,
kernels, controls, and (once they exist) every handoff field.

Run from this folder: python -m pytest -p no:cacheprovider -W error -v test_track23h.py
"""
from __future__ import annotations

import copy
import hashlib
import json
import os
import re
import subprocess
import sys

sys.dont_write_bytecode = True

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import verdicts as V  # noqa: E402

BANNED = chr(111) + chr(114) + chr(120)
SHA_18D = {
    'ikkt_a.py': '8344571ad240e11b2c00af835c93ab9fa4a6704531c69d64570cde5a7d4bab3b',
    'ikkt_b.py': '4c704de99e88850acaedb6d1a9baa8883410ce8e7bf234ae33ed576f50d7ee9f',
    'analysis.py': '5a4fc0a84a3f54e8de3d342a335ea38f101e255c38d2ba71e79617e938128035',
    'npzclean.py': '78c09bb9f188e812c8d6dc17dd115e90e63770eb2e7ddb5e33a52ff2d3739020',
    'oneloop.py': 'ba820afcdcd7a730c02b9fc95d7b67d89aaa78330af38d5df73d3b1460a60d85',
}
SHA_X17D_TABLE = 'c583078e808aaf8d47efb79e4b200eae974d7535056c8661059db8db9809c4e5'


def _read(p, mode='r'):
    with open(os.path.join(HERE, p), mode) as f:
        return f.read()


def _sha(p):
    return hashlib.sha256(_read(p, 'rb')).hexdigest()


@pytest.fixture(scope='session', autouse=True)
def _cleanup_pyc():
    yield
    for root, dirs, files in os.walk(HERE):
        for fn in files:
            if fn.endswith('.pyc'):
                os.remove(os.path.join(root, fn))
        for dn in list(dirs):
            if dn == '__pycache__':
                p = os.path.join(root, dn)
                for fn in os.listdir(p):
                    os.remove(os.path.join(p, fn))
                os.rmdir(p)


# ------------------------------------------------------------------------------------------- provenance

def test_reused_18d_files_byte_identical():
    for f, h in SHA_18D.items():
        assert _sha(f) == h, f


def test_x17d_table_byte_identical():
    assert _sha('inputs/x17d_sector_table.tsv') == SHA_X17D_TABLE


def test_design_gate_mirrors_thresholds_and_hashes():
    d = json.loads(_read('design_gate.json'))
    assert d['frozen'] is True
    assert d['criteria']['thresholds'] == V.THRESH
    for f, h in d['inputs']['18D']['reused_verbatim'].items():
        assert SHA_18D[f] == h
    assert d['targets']['su4_gate'] == {'4.2': 10.7867059753, '8': 45.0}
    assert abs(d['targets']['x17d']['SU(4) Omega=4.2']['gate_target'] - 10.7867059753) < 1e-9
    assert d['targets']['x17d']['SU(4) Omega=8.0']['gate_target'] == 45.0
    assert d['ladder']['initial']['su4'] == [4.2, 4.5, 4.8, 5.2, 5.7, 6.3, 7.0, 8.0]
    assert d['budget']['total_cap_core_hours'] == 30.0
    assert d['budget']['stage_cap_core_hours'] == {'1a': 1.5, '1b': 4.0}


def test_design_gate_regenerates_identically():
    import design_gate
    assert json.dumps(design_gate.build(), indent=1, allow_nan=False) + '\n' == _read('design_gate.json')


# ------------------------------------------------------------------------------------------- verdict code

GOOD_1A = {'n_round_trips': 40, 'n_sector_rt': 10, 'n_sector_rt_walkers': 5, 'outside_n': 3000,
           'outside_gate_err': 0.05, 'z_gate': 0.3, 'z_X3': -0.5, 'z_X10': 1.0}


def test_1a_reachability():
    assert V.verdict_1a(V.grade_1a(GOOD_1A)) == 'M1(SU(3)) RESOLVED'
    bad = dict(GOOD_1A, z_gate=3.0)
    assert V.verdict_1a(V.grade_1a(bad)) == 'M1(SU(3)) REFUTED'
    opn = dict(GOOD_1A, n_round_trips=0)
    assert V.verdict_1a(V.grade_1a(opn)) == 'M1(SU(3)) OPEN'


def test_1a_grade_flips():
    g = V.grade_1a(GOOD_1A)
    base = V.verdict_1a(g)
    for k in g:
        g2 = dict(g)
        g2[k] = 'FAIL'
        assert V.verdict_1a(g2) != base, k


def test_1a_threshold_edges():
    assert V.grade_1a(dict(GOOD_1A, z_gate=2.0))['G_gate'] == 'PASS'
    assert V.grade_1a(dict(GOOD_1A, z_gate=2.0001))['G_gate'] == 'FAIL'
    assert V.grade_1a(dict(GOOD_1A, z_X3=2.24))['G_X3'] == 'PASS'
    assert V.grade_1a(dict(GOOD_1A, z_X10=-2.2401))['G_X10'] == 'FAIL'
    assert V.grade_1a(dict(GOOD_1A, n_round_trips=3))['R1_round_trips'] == 'FAIL'
    assert V.grade_1a(dict(GOOD_1A, outside_gate_err=0.151))['R3_outside_sample'] == 'FAIL'


GOOD_CTRL = {'pc_z': {'gate': 0.1, 'X3': -1.0, 'X10': 1.9, 'target': 0.5}, 'nc1_correct': 1e-12, 'nc1_bad': 0.3,
             'nc2_correct_maxz': 2.5, 'nc2_bad_maxz': 12.0}


def test_controls_reachability_and_flips():
    g = V.grade_controls(GOOD_CTRL)
    assert V.verdict_controls(g) == {'positive': 'REPRODUCED', 'negative': 'DETECTED'}
    for k in g:
        g2 = dict(g)
        g2[k] = 'FAIL'
        v2 = V.verdict_controls(g2)
        assert v2 != {'positive': 'REPRODUCED', 'negative': 'DETECTED'}, k
    assert V.verdict_controls(V.grade_controls(dict(GOOD_CTRL, nc2_bad_maxz=3.0)))['negative'] == 'NOT-DETECTED'
    assert V.verdict_controls(V.grade_controls(dict(GOOD_CTRL, pc_z={'gate': 2.5, 'X3': 0, 'X10': 0, 'target': 0})))['positive'] == 'NOT-REPRODUCED'


GOOD_KER = {'force_rel_err_A': 1e-8, 'force_rel_err_C': 1e-8, 'SB_abs_diff_A_C': 1e-14,
            'logpf_abs_diff_householder_parlett': 1e-13, 'logpf_abs_diff_lu_parlett': 1e-13, 'phase_abs_diff_A_C': 1e-15,
            'reflection_conj_err': 0.0, 'reversibility_A': 1e-15, 'reversibility_C': 1e-15}
GOOD_MOB = {'min_edge_acc': 0.3, 'n_round_trips': 20, 'basin_walkers': 5, 'basin_changes': 30, 'arrivals': 4}
GOOD_PROJ = {'required_core_hours': 10.0, 'available_core_hours': 20.0}


def _pilot(**kw):
    ker = kw.get('ker', GOOD_KER)
    ctrl = kw.get('ctrl', {'positive': 'REPRODUCED', 'negative': 'DETECTED'})
    mob = kw.get('mob', {'A': GOOD_MOB, 'C': GOOD_MOB})
    proj = kw.get('proj', GOOD_PROJ)
    return V.grade_pilot(V.grade_kernels(ker), ctrl, mob, proj)


def test_pilot_reachability_and_flips():
    g = _pilot()
    assert V.verdict_pilot(g) == 'PILOT-PASS'
    for k in g:
        g2 = dict(g)
        g2[k] = 'FAIL'
        assert V.verdict_pilot(g2) == 'PILOT-STOP', k
    assert V.verdict_pilot(_pilot(mob={'A': GOOD_MOB, 'C': dict(GOOD_MOB, min_edge_acc=0.15)})) == 'PILOT-STOP'
    assert V.verdict_pilot(_pilot(mob={'A': dict(GOOD_MOB, n_round_trips=3), 'C': GOOD_MOB})) == 'PILOT-STOP'
    assert V.verdict_pilot(_pilot(mob={'A': dict(GOOD_MOB, basin_walkers=1), 'C': GOOD_MOB})) == 'PILOT-STOP'
    assert V.verdict_pilot(_pilot(mob={'A': GOOD_MOB, 'C': dict(GOOD_MOB, arrivals=1)})) == 'PILOT-STOP'
    assert V.verdict_pilot(_pilot(proj={'required_core_hours': 21.0, 'available_core_hours': 20.0})) == 'PILOT-STOP'
    assert V.verdict_pilot(_pilot(ctrl={'positive': 'REPRODUCED', 'negative': 'NOT-DETECTED'})) == 'PILOT-STOP'
    assert V.verdict_pilot(_pilot(ker=dict(GOOD_KER, force_rel_err_C=1e-3))) == 'PILOT-STOP'


GOOD_2 = {'z_gate': {'4.2': 0.5, '8': -1.0},
          'rel_err': {('X3', '4.2'): 0.01, ('X10', '4.2'): 0.02, ('X3', '8'): 0.001, ('X10', '8'): 0.005},
          'z_ladders': [0.1, -0.5, 1.0, 2.0, -1.2, 0.3], 'z_starts': [0.5, -0.2, 1.1, -2.0],
          'mobility': {'A': GOOD_MOB, 'C': GOOD_MOB}}


def test_stage2_reachability_and_flips():
    assert V.verdict_2(V.grade_2(GOOD_2)) == 'PASS'
    assert V.verdict_2(V.grade_2(dict(GOOD_2, z_gate={'4.2': 2.5, '8': 0.0}))) == 'FAIL'
    assert V.verdict_2(V.grade_2(dict(GOOD_2, z_gate={'4.2': 0.0, '8': -2.25}))) == 'FAIL'
    re2 = dict(GOOD_2['rel_err'])
    re2[('X10', '4.2')] = 0.05
    hold = dict(GOOD_2, rel_err=re2)
    assert V.verdict_2(V.grade_2(hold)) == 'HOLD'
    nomob = dict(GOOD_2, z_gate={'4.2': 3.0, '8': 0.0}, mobility={'A': dict(GOOD_MOB, n_round_trips=0), 'C': GOOD_MOB})
    assert V.verdict_2(V.grade_2(nomob)) == 'HOLD'
    g = V.grade_2(GOOD_2)
    for k in g:
        g2 = dict(g)
        g2[k] = 'FAIL'
        assert V.verdict_2(g2) != 'PASS', k


def test_route_reachability_and_flips():
    g1 = V.grade_1a(GOOD_1A)
    assert V.route('M1(SU(3)) RESOLVED', g1, 'PILOT-PASS', 'PASS') == 'PASS'
    assert V.route('M1(SU(3)) RESOLVED', g1, 'PILOT-PASS', 'FAIL') == 'KILL'
    assert V.route('M1(SU(3)) RESOLVED', g1, 'PILOT-PASS', 'HOLD') == 'HOLD'
    assert V.route('M1(SU(3)) RESOLVED', g1, 'PILOT-STOP', 'NOT-RUN') == 'HOLD'
    assert V.route('M1(SU(3)) OPEN', g1, 'PILOT-PASS', 'PASS') == 'HOLD'
    gref = V.grade_1a(dict(GOOD_1A, z_gate=5.0))
    assert V.route('M1(SU(3)) REFUTED', gref, 'PILOT-STOP', 'NOT-RUN') == 'KILL'
    gtr = V.grade_1a(dict(GOOD_1A, z_X3=5.0))
    assert V.route('M1(SU(3)) REFUTED', gtr, 'PILOT-PASS', 'PASS') == 'HOLD'


# ------------------------------------------------------------------------------------------- kernels

def test_kernel_checks_live_small():
    import kernel_checks as KC
    import ikkt_a as A
    import sampler_c as C
    rng = np.random.default_rng(3)
    mA = A.Model(3, 4.2)
    mC = C.ModelC(3, 4.2)
    X = mA.saddle((3,)) + 0.1 * rng.standard_normal((10, mA.D))
    Y = mC.coords(mA.to_mats(X))
    assert KC.fd_check(mC.S_eff, lambda Z: mC.force_parts(Z)[0], Y, rng, nprobe=4) < 1e-6
    assert abs(mA.S_eff(X) - mC.S_eff(Y)) < 1e-9


def test_kernel_c_force_mutation_detected():
    """A planted error in sampler C's fermion force (factor 0.9) is caught by the finite-difference check."""
    import kernel_checks as KC
    import sampler_c as C
    rng = np.random.default_rng(4)
    mC = C.ModelC(3, 4.2)
    Y = mC.coords(mC.mats(rng.standard_normal((10, mC.D))))

    def bad(Z):
        M = mC.fermion_matrix(Z)
        W = np.linalg.inv(M)
        return mC.grad_SB(Z) - 0.9 * np.real(mC.grad_logpf(W))
    assert KC.fd_check(mC.S_eff, bad, Y, rng, nprobe=6) > 1e-4


def test_swap_logratio_antisymmetric_and_misspecified_breaks_it():
    import kernels
    import pt
    rng = np.random.default_rng(5)
    ka, kb = kernels.KernelA(2, 4.2, 1, 1, None), kernels.KernelA(2, 5.0, 1, 1, None)
    ks = kernels.KernelA(2, 4.6, 1, 1, None)
    Xa = ka.saddle((2,)) + 0.1 * rng.standard_normal((10, 3))
    Xb = kb.saddle((2,)) + 0.1 * rng.standard_normal((10, 3))
    r1 = pt.swap_logratio(ka.S_eff(Xa), kb.S_eff(Xb), ka.S_eff(Xb), kb.S_eff(Xa))
    r2 = pt.swap_logratio(ka.S_eff(Xb), kb.S_eff(Xa), ka.S_eff(Xa), kb.S_eff(Xb))
    assert abs(r1 + r2) < 1e-10
    b1 = pt.swap_logratio_misspecified(ka, ks, kb, Xa, Xb)
    b2 = pt.swap_logratio_misspecified(ka, ks, kb, Xb, Xa)
    assert abs(b1 + b2) > 1e-3


# ------------------------------------------------------------------------------------------- hygiene

def _deliverables():
    out = []
    for root, dirs, files in os.walk(HERE):
        dirs[:] = [x for x in dirs if x != '__pycache__']
        for fn in files:
            if fn.endswith('.pyc'):
                continue
            out.append(os.path.join(root, fn))
    return out


def test_banned_token_absent_everywhere():
    for p in _deliverables():
        rel = os.path.relpath(p, HERE)
        assert BANNED not in rel.lower(), rel
        with open(p, 'rb') as f:
            assert BANNED.encode() not in f.read().lower(), rel


def test_json_strict():
    def no_const(x):
        raise ValueError('non-finite constant ' + x)
    for p in _deliverables():
        if p.endswith('.json'):
            with open(p) as f:
                json.loads(f.read(), parse_constant=no_const)


def test_decisions_tsv_unique():
    rows = _read('decisions.tsv').strip().split('\n')
    assert rows[0] == 'id\tdecision\treason'
    assert len(rows) == len(set(rows))
    ids = [r.split('\t')[0] for r in rows[1:]]
    assert len(ids) == len(set(ids))
    assert all(len(r.split('\t')) == 3 for r in rows)


# ------------------------------------------------------------------------------------------- results and handoff

def _j(p):
    return json.loads(_read(p))


def _mutate(v):
    if isinstance(v, bool):
        return not v
    if isinstance(v, int):
        return v + 1
    if isinstance(v, float):
        return v * (1.0 + 1e-6) + 1e-9
    if isinstance(v, str):
        return v + 'x'
    if v is None:
        return 0
    raise TypeError(type(v))


def test_handoff_matches_recomputation():
    import build_handoff as BH
    assert BH.validate_file() == []


def test_handoff_every_field_mutation_detected():
    import build_handoff as BH
    h = _j('wave24_handoff.json')
    ref = BH.expected()
    assert BH.validate(h, ref) == []
    paths = [p for p, _ in BH.leaves(h)]
    assert len(paths) >= 100
    for p in paths:
        m = copy.deepcopy(h)
        parent = BH.get(m, p[:-1])
        parent[p[-1]] = _mutate(parent[p[-1]])
        assert p in BH.validate(m, ref), p
    for k in list(h):
        m = copy.deepcopy(h)
        del m[k]
        assert BH.validate(m, ref), k
    m = copy.deepcopy(h)
    m['extra_field'] = 1
    assert ('extra_field',) in BH.validate(m, ref)


def test_results_and_handoff_agree():
    R = _j('results.json')
    h = _j('wave24_handoff.json')
    assert R['stage1a']['verdict_1a'] == h['verdicts']['stage1a_M1_SU3']
    assert R['stage1a']['controls']['verdicts'] == {'positive': h['verdicts']['positive_control'],
                                                    'negative': h['verdicts']['negative_control']}
    assert R['pilot']['verdict'] == h['verdicts']['pilot']
    assert R['stage2'].get('verdict') == h['verdicts']['stage2']
    assert R['route_recommendation'] == h['verdicts']['route_recommendation']
    assert _j('pilot.json')['verdict'] == h['verdicts']['pilot']


# Brief section 3 and the frozen criteria re-implemented here with literal thresholds (independent of verdicts.py).

def _indep_1a(m):
    mob = m['n_round_trips'] >= 4 and m['n_sector_rt'] >= 2 and m['n_sector_rt_walkers'] >= 2 \
        and m['outside_n'] >= 200 and m['outside_gate_err'] <= 0.15
    if not mob:
        return 'M1(SU(3)) OPEN'
    ok = abs(m['z_gate']) <= 2.0 and abs(m['z_X3']) <= 2.24 and abs(m['z_X10']) <= 2.24
    return 'M1(SU(3)) RESOLVED' if ok else 'M1(SU(3)) REFUTED'


def _indep_pilot(pl, kc, ctrl):
    ok = ctrl == {'positive': 'REPRODUCED', 'negative': 'DETECTED'}
    mx = kc['max']
    ok = ok and max(mx['force_rel_err_A'], mx['force_rel_err_C']) <= 1e-6
    ok = ok and max(mx['SB_abs_diff_A_C'], mx['logpf_abs_diff_householder_parlett'], mx['logpf_abs_diff_lu_parlett'],
                    mx['phase_abs_diff_A_C']) <= 1e-9
    ok = ok and max(mx['reversibility_A'], mx['reversibility_C']) <= 1e-9 and mx['reflection_conj_err'] <= 1e-9
    for lad in ('P_A', 'P_C'):
        m = pl['ladders'][lad]['mobility']
        ok = ok and all(a > 0.15 for a in m['edge_acc']) and m['n_round_trips'] >= 4
        ok = ok and m['basin_walkers'] >= 2 and m['basin_changes'] >= 4 and m['arrivals'] >= 2
    ok = ok and pl['projection']['required_core_hours'] <= pl['projection']['available_core_hours']
    return 'PILOT-PASS' if ok else 'PILOT-STOP'


def _indep_controls(mc):
    pos = all(abs(z) <= 2.0 for z in mc['pc_z'].values())
    neg = mc['nc1_correct'] <= 1e-7 and mc['nc1_bad'] >= 1e-3 and mc['nc2_correct_maxz'] <= 4.0 and mc['nc2_bad_maxz'] > 4.0
    return {'positive': 'REPRODUCED' if pos else 'NOT-REPRODUCED', 'negative': 'DETECTED' if neg else 'NOT-DETECTED'}


def test_verdicts_independent_reimplementation():
    h = _j('wave24_handoff.json')
    s1 = _j('results/stage1a.json')
    pl = _j('pilot.json')
    kc = _j('results/kernel_checks.json')
    assert _indep_1a(s1['metrics_1a']) == h['verdicts']['stage1a_M1_SU3']
    ctrl = _indep_controls(s1['controls']['metrics'])
    assert ctrl == {'positive': h['verdicts']['positive_control'], 'negative': h['verdicts']['negative_control']}
    assert _indep_pilot(pl, kc, ctrl) == h['verdicts']['pilot']
    assert min(pl['ladders']['P_A']['mobility']['edge_acc']) == pl['ladders']['P_A']['mobility']['min_edge_acc']


def test_grade_flip_on_measured_data():
    """Erratum 51: one item grade (or one metric across its threshold) flips the stored verdict."""
    s1 = _j('results/stage1a.json')
    g = V.grade_1a(s1['metrics_1a'])
    v = V.verdict_1a(g)
    assert v == s1['verdict_1a']
    flipped = 0
    for k in g:
        g2 = dict(g)
        g2[k] = 'FAIL' if g[k] == 'PASS' else 'PASS'
        flipped += V.verdict_1a(g2) != v
    assert flipped >= 1
    m = dict(s1['metrics_1a'], n_round_trips=0)
    assert V.verdict_1a(V.grade_1a(m)) == 'M1(SU(3)) OPEN'
    pl = _j('pilot.json')
    gp = dict(pl['grades'])
    key = sorted(gp)[0]
    gp[key] = 'FAIL' if gp[key] == 'PASS' else 'PASS'
    all_pass = all(x == 'PASS' for x in gp.values())
    assert V.verdict_pilot(gp) == ('PILOT-PASS' if all_pass else 'PILOT-STOP')
    if pl['verdict'] == 'PILOT-PASS':
        assert V.verdict_pilot(gp) == 'PILOT-STOP'


def test_headline_z_scores_from_literals():
    h = _j('wave24_handoff.json')
    o = h['su3_omega8_outside_arrived']
    assert abs(o['z_gate_vs_18'] - (o['gate']['value'] - 17.9999999852) / o['gate']['error']) < 1e-9
    assert abs(o['z_X3_vs_erratum52'] - (o['X3']['value'] - 18.2139) / np.hypot(o['X3']['error'], 0.0289)) < 1e-9
    assert abs(o['z_X10_vs_erratum52'] - (o['X10']['value'] - 0.2361) / np.hypot(o['X10']['error'], 0.0017)) < 1e-9
    pc = h['su3_omega42_positive_control']
    assert abs(pc['z']['gate'] - (pc['gate']['value'] - 2.3509) / np.hypot(pc['gate']['error'], 0.0828)) < 1e-9
    assert abs(pc['z']['X3'] - (pc['X3']['value'] - 4.0542) / np.hypot(pc['X3']['error'], 0.0522)) < 1e-9
    assert abs(pc['z']['X10'] - (pc['X10']['value'] - 1.7032) / np.hypot(pc['X10']['error'], 0.0310)) < 1e-9
    assert abs(pc['z']['target'] - (pc['gate']['value'] - 2.36040006537) / pc['gate']['error']) < 1e-9
    s = h['su4']
    for name, t in (('4.2', 10.7867059753), ('8', 45.0)):
        g = s['combined'][name]['gate']
        assert abs(s['z_gate'][name] - (g['value'] - t) / g['error']) < 1e-9
        for ob in ('X3', 'X10'):
            c = s['combined'][name][ob]
            assert abs(s['relative_errors'][f'{ob}@{name}'] - c['error'] / abs(c['value'])) < 1e-12


def test_budget_from_raw_ledger():
    by = {}
    for line in _read('runs/ledger.jsonl').splitlines():
        if line.strip():
            d = json.loads(line)
            st = d['label'].split(':')[0]
            by[st] = by.get(st, 0.0) + float(d['cpu'])
    h = _j('wave24_handoff.json')
    assert set(by) == set(h['budget']['core_hours_by_stage'])
    for st, sec in by.items():
        assert abs(h['budget']['core_hours_by_stage'][st] - sec / 3600.0) < 1e-9
    assert by['1a'] / 3600.0 <= 1.5
    assert by['1b'] / 3600.0 <= 4.0
    assert sum(by.values()) / 3600.0 <= 30.0
    assert h['budget']['remote_dollars'] == 0 and h['gpu']['spend_dollars'] == 0


def _indep_round_trips(wa):
    """Top -> bottom -> top completions, counted per walker with a separate implementation."""
    n, K = wa.shape
    pos = np.argsort(wa, axis=1)  # pos[t, w] = slot of walker w
    total = 0
    for w in range(K):
        s = pos[:, w]
        state = None  # last end visited
        armed = False
        for x in s:
            if x == K - 1:
                if state == 'B' and armed:
                    total += 1
                armed = True
                state = 'T'
            elif x == 0 and state == 'T':
                state = 'B'
    return total


def test_round_trips_independent_count():
    import build_results as BR
    assert BR.sha256(os.path.join(HERE, 'results', 'walkers.npz')) == _j('results.json')['walkers_npz_sha256']
    with np.load(os.path.join(HERE, 'results', 'walkers.npz')) as z:
        wa1 = z['S1a_A__measure__walker_at']
        assert _indep_round_trips(wa1) == _j('results/stage1a.json')['mobility']['n_round_trips']
        for lad in ('P_A', 'P_C'):
            wa = z[f'{lad}__measure__walker_at']
            assert _indep_round_trips(wa) == _j('pilot.json')['ladders'][lad]['mobility']['n_round_trips']
            assert sorted(wa[0].tolist()) == list(range(wa.shape[1]))


def test_chain_hashes_match_present_files():
    R = _j('results.json')
    n = 0
    for rel, rec in R['chains']['files'].items():
        p = os.path.join(HERE, rel)
        if os.path.exists(p):
            assert _sha(rel) == rec['sha256'], rel
            n += 1
    assert R['chains']['total_bytes'] == sum(v['bytes'] for v in R['chains']['files'].values())
    assert n == len(R['chains']['files']) or R['chains']['total_bytes'] >= 50_000_000


def test_lean_checks_live():
    import lean_checks as LC
    r = LC.run()
    assert r['exit_code'] == 0 and r['errors'] == 0 and r['warnings'] == 0
    assert r['sorry'] == 0 and r['native_decide'] == 0 and r['axioms_ok']
    assert set(r['axioms']) <= {'propext', 'Classical.choice', 'Quot.sound'}
    assert r['mutations_live'] == len(r['mutations']) >= 3
    assert r['theorems'] == _j('wave24_handoff.json')['lean']['theorems']


def test_exact_values_match_lean_statements():
    from fractions import Fraction as F
    import build_results as BR
    assert F(3 * 8, 8) ** 2 * 4 * 15 / 12 == 45
    assert (F(3) * F(21, 5) / 8) ** 2 * 4 * 15 / 12 == F(3969, 320)
    assert sum(F(2 * j + 1) / (F(9, 64) * j * (j + 1) + F(1, 32)) for j in (1, 2, 3)) == F(7464, 385)
    assert sum(F(2 * j + 1) / (F(9, 64) * j * (j + 1) + F(1, 32)) for j in (1, 2)) == F(536, 35)
    assert BR.C_N[4] == F(7464, 385) and BR.C_N[3] == F(536, 35)
    assert abs(BR.classical(4, 8.0) - 45.0) < 1e-12 and abs(BR.classical(4, 4.2) - 3969 / 320) < 1e-12
    lean = _read('Track23H.lean')
    for s in ('= 45', '= 3969 / 320', '= 7464 / 385', '= 536 / 35', '= 3136 / 625', '= 4356 / 625', '= 25 / 2'):
        assert s in lean, s


def test_oneloop_closed_forms():
    ol = _j('results/oneloop.json')
    assert ol['max_X10_rel_dev'] < 1e-8
    assert ol['max_diff_rel_dev'] < 1e-8
    assert abs(ol['4@8']['X10'] - 7464 / 385 / 64) < 1e-9


def test_figures_arial_only_and_present():
    import shutil
    figs = sorted(f for f in os.listdir(os.path.join(HERE, 'figures')) if f.endswith('.pdf'))
    assert len(figs) >= 4
    tool = shutil.which('pdffonts') or '/opt/homebrew/bin/pdffonts'
    for f in figs:
        assert os.path.exists(os.path.join(HERE, 'figures', f[:-4] + '.png')), f
        out = subprocess.run([tool, os.path.join(HERE, 'figures', f)], capture_output=True, text=True).stdout
        names = {ln.split()[0].split('+')[-1] for ln in out.splitlines()[2:] if ln.strip()}
        assert names and names <= {'ArialMT', 'Arial-BoldMT'}, (f, names)
        assert b'CreationDate' not in _read(os.path.join('figures', f), 'rb')
    src = _read('make_figures.py')
    assert '$' not in src


def test_ladder_json_frozen_and_stage2_rule():
    """ladder.json records the pilot's final ladders and verdict; Stage 2 output exists only after PILOT-PASS."""
    import build_results as BR
    pl = _j('pilot.json')
    L = _j('ladder.json')
    assert L['frozen'] is True and L['pilot_verdict'] == pl['verdict']
    assert L['stage2_authorized_by_frozen_rule'] == (pl['verdict'] == 'PILOT-PASS')
    assert L['pilot_sha256'] == BR.sha256(os.path.join(HERE, 'pilot.json'))
    for lad in ('P_A', 'P_C'):
        assert L['ladders'][lad]['omegas'] == pl['ladders'][lad]['omegas']
        fin = _j(f'runs/{lad}/final_ladder.json')
        assert L['ladders'][lad]['eps'] == fin['eps']
        assert L['ladders'][lad]['checkpoint_sha256'] == BR.sha256(os.path.join(HERE, 'runs', lad, 'state_measure.json'))
    ran = os.path.exists(os.path.join(HERE, 'results', 'stage2.json'))
    prod = any(f.startswith('prod_') for lad in ('P_A', 'P_C') for f in os.listdir(os.path.join(HERE, 'runs', lad)))
    if pl['verdict'] != 'PILOT-PASS':
        assert not ran and not prod
        assert _j('wave24_handoff.json')['verdicts']['stage2'] == 'NOT-RUN'
    with open(os.path.join(HERE, 'run_stage2.py')) as f:
        assert "pilot['verdict'] != 'PILOT-PASS'" in f.read()


def _report_tally(text):
    sec = text.split('## Findings', 1)[1].split('\n## ', 1)[0]
    labels = re.findall(r'^\| [A-Za-z]\d+ \| (CRITICAL|MAJOR|MINOR|VERIFIED_PASS|OPEN) \|', sec, flags=re.M)
    return {k: labels.count(k) for k in ('CRITICAL', 'MAJOR', 'MINOR', 'VERIFIED_PASS', 'OPEN')}


def test_report_complete_and_tally_consistent():
    """report.md: no placeholders, a verdict per task, a findings tally that matches the table, Honest Open Limits last."""
    text = _read('report.md')
    assert 'PENDING' not in text
    heads = re.findall(r'^## (.+)$', text, flags=re.M)
    assert heads[-1] == 'Honest Open Limits'
    for t, v in (('Task 0.', 'VERIFIED_PASS'), ('Task 1.', 'M1(SU(3)) RESOLVED'), ('Task 2.', 'PILOT-STOP'),
                 ('Task 3.', 'NOT RUN'), ('Route recommendation', 'HOLD')):
        h = [x for x in heads if x.startswith(t)]
        assert len(h) == 1 and v in h[0], (t, h)
    tally = _report_tally(text)
    line = ', '.join(f'{k} {tally[k]}' for k in ('CRITICAL', 'MAJOR', 'MINOR', 'VERIFIED_PASS', 'OPEN'))
    assert text.count(f'Tally: {line}.') == 1
    assert text.count(f'**{line}.**') == 1
    assert tally['CRITICAL'] == 0 and sum(tally.values()) == 18


def test_report_tally_mutation_detected():
    text = _read('report.md')
    bad = text.replace('| m4 | MINOR |', '| m4 | OPEN |')
    assert bad != text and _report_tally(bad) != _report_tally(text)


def test_report_headline_numbers_match_results():
    """Headline numbers quoted in report.md are the values in results.json / pilot.json / the handoff."""
    text = _read('report.md')
    R, h, pl = _j('results.json'), _j('wave24_handoff.json'), _j('pilot.json')
    o8 = R['stage1a']['omega8_outside_arrived']
    expect = [
        f"{o8['gate']['value']:.4f} ± {o8['gate']['error']:.4f}",
        f"{o8['X3']['value']:.4f} ± {o8['X3']['error']:.4f}",
        f"{o8['X10']['value']:.5f} ± {o8['X10']['error']:.5f}",
        f"{pl['projection']['required_core_hours']:.2f} core-h",
        f"{pl['projection']['available_core_hours']:.2f} core-h",
        f"{R['budget']['total_core_hours']:.3f} of 30",
        f"**{pl['ladders']['P_A']['mobility']['n_round_trips']}** (14 walkers)",
        f"**{pl['ladders']['P_C']['mobility']['n_round_trips']}** ({pl['ladders']['P_C']['mobility']['walkers_with_round_trip']} walkers)",
        f"min {pl['ladders']['P_A']['mobility']['min_edge_acc']:.3f}",
        f"min {pl['ladders']['P_C']['mobility']['min_edge_acc']:.3f}",
        f"{pl['ladders']['P_A']['mobility']['arrivals']} of 11", f"{pl['ladders']['P_C']['mobility']['arrivals']} of 11",
        f"{R['chains']['total_bytes'] / 1e6:.1f} MB",
        f"z = {h['su4']['z_gate']['4.2']:+.2f}".replace('-', '−'),
        f"z = {h['su4']['z_gate']['8']:+.2f}".replace('-', '−'),
    ]
    c = h['su4']['combined']
    expect += [f"{c['8']['gate']['value']:.3f} ± {c['8']['gate']['error']:.3f}",
               f"{c['8']['X10']['value']:.5f} ± {c['8']['X10']['error']:.5f}",
               f"{c['4.2']['gate']['value']:.2f} ± {c['4.2']['gate']['error']:.2f}"]
    r = R['task4']['ratios']
    expect += [f"{r['3']['8']['ratio_X10_oneloop']['value']:.4f} ± {r['3']['8']['ratio_X10_oneloop']['error']:.4f}",
               f"{r['4']['8']['ratio_X10_oneloop']['value']:.4f} ± {r['4']['8']['ratio_X10_oneloop']['error']:.4f}",
               f"{r['4']['4.2']['ratio_X3_classical']['value']:.3f} ± {r['4']['4.2']['ratio_X3_classical']['error']:.3f}"]
    nc = h['next_computation']
    expect += [f"≈ {nc['su5_projected_core_hours']:.0f} core-h", f"{nc['factors']['total']:.1f}×"]
    for w in ('P_A', 'P_C'):
        for n in ('4.2', '8'):
            z = h['ward_diagnostics']['su4_pilot'][w][n]['W1_z']
            expect.append(f"(z = {z:+.2f})".replace('-', '−'))
    missing = [e for e in expect if e not in text]
    assert not missing, missing
    assert h['verdicts']['pilot'] == 'PILOT-STOP' and h['verdicts']['route_recommendation'] == 'HOLD'


def test_ward_pilot_recomputed_from_chains():
    import common as CM
    wp = _j('results/ward_pilot.json')
    for lad in ('P_A', 'P_C'):
        info = CM.ladder_info(lad)
        got = {'4.2': CM.ward(info, 0, wp['burn_sweeps'], 4, info['omegas'][0]),
               '8': CM.ward(info, info['K'] - 1, wp['burn_sweeps'], 4, info['omegas'][-1])}
        for n in ('4.2', '8'):
            for k, v in got[n].items():
                assert v == pytest.approx(wp['ladders'][lad][n][k], rel=1e-12, abs=1e-12), (lad, n, k)
    assert wp['ladders']['P_A']['8']['W1_target'] == 67.5 and wp['ladders']['P_A']['8']['W2_target'] == 270.0
