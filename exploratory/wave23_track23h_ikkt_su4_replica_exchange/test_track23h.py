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
