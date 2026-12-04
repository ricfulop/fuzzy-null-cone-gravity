"""Tests for Wave 18 Track 18D. Run: pytest -p no:cacheprovider -W error -v (from this folder).

Covers the model conventions, both samplers' building blocks, the one-loop check and its mutation,
the error analysis, recomputation of the headline numbers from the stored runs, the handoff file
(including mutation detection), the Lean file, and the hygiene contract.
"""
from __future__ import annotations

import copy
import glob
import hashlib
import json
import math
import os
import re
import subprocess
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import analysis as an  # noqa: E402
import build_handoff as bh  # noqa: E402
import ikkt_a as A  # noqa: E402
import ikkt_b as B  # noqa: E402
import oneloop  # noqa: E402
import summarize as sm  # noqa: E402

TOKEN = bytes([111, 114, 120])
LEAN = '/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean'
PDFFONTS = '/opt/homebrew/bin/pdffonts'
TEXT_EXT = {'.py', '.md', '.tsv', '.json', '.lean', '.sh', '.txt'}


def _read(path, mode='r'):
    with open(path, mode) as fh:
        return fh.read()


def _json(path):
    def bad(c):
        raise ValueError(f'non-finite JSON constant {c} in {path}')
    with open(path) as fh:
        return json.load(fh, parse_constant=bad)


@pytest.fixture(scope='session', autouse=True)
def _no_bytecode():
    yield
    for p in glob.glob(os.path.join(HERE, '**', '*.pyc'), recursive=True):
        os.remove(p)
    for d in sorted(glob.glob(os.path.join(HERE, '**', '__pycache__'), recursive=True), reverse=True):
        if os.path.isdir(d) and not os.listdir(d):
            os.rmdir(d)


@pytest.fixture(scope='module')
def results():
    return _json(os.path.join(HERE, 'results', 'results.json'))


@pytest.fixture(scope='module')
def handoff():
    return _json(os.path.join(HERE, 'track18d_handoff.json'))


@pytest.fixture(scope='module')
def manifest():
    return _json(os.path.join(HERE, 'runs', 'manifest.json'))


# ---------------------------------------------------------------- conventions and models

def test_clifford_algebra_both_transcriptions():
    for g in (A.GAM9, B.gammas_b()):
        g = np.asarray(g)
        for i in range(9):
            for j in range(9):
                ac = g[i] @ g[j] + g[j] @ g[i]
                assert np.allclose(ac, 2.0 * (i == j) * np.eye(16), atol=1e-13)
        prod = np.eye(16)
        for i in range(9):
            prod = prod @ g[i]
        assert np.allclose(prod, np.eye(16), atol=1e-12)          # gamma^1 ... gamma^9 = +1 (D02)
    assert np.allclose(A.GBAR[9], 1j * np.eye(16))


def test_models_agree_on_action_and_pfaffian():
    rng = np.random.default_rng(7)
    for Om in (2.0, 4.2, 8.0):
        ma, mb = A.Model(3, Om), B.ModelB(3, Om)
        for _ in range(3):
            X = 0.6 * rng.standard_normal((10, ma.D))
            Xm = ma.to_mats(X)
            pa, la = A.pfaffian_householder(ma.fermion_matrix(X))
            pb, lb = B.pfaffian_parlett_reid(mb.fermion_matrix(Xm))
            assert abs(la - lb) < 1e-10
            assert abs(pa - pb) < 1e-9
            assert abs(ma.SB(X) - sum(mb.bosonic_action(Xm))) < 1e-10 * max(1.0, abs(ma.SB(X)))


def test_pfaffian_at_origin_and_symmetries():
    Om = 4.2
    m = A.Model(3, Om)
    ph, lg = A.pfaffian_householder(m.fermion_matrix(np.zeros((10, m.D))))
    assert abs(ph - 1.0) < 1e-12 and abs(lg - 64 * math.log(Om / 4)) < 1e-10
    rng = np.random.default_rng(3)
    X = 0.7 * rng.standard_normal((10, m.D))
    p0, l0 = A.pfaffian_householder(m.fermion_matrix(X))
    Xr = X.copy()
    Xr[9] *= -1                                                    # X10 -> -X10: complex conjugate
    p1, l1 = A.pfaffian_householder(m.fermion_matrix(Xr))
    assert abs(l1 - l0) < 1e-10 and abs(p1 - np.conj(p0)) < 1e-9
    Xr = X.copy()
    Xr[8] *= -1
    Xr[9] *= -1                                                    # pi rotation in the (9,10) plane: invariant
    p2, l2 = A.pfaffian_householder(m.fermion_matrix(Xr))
    assert abs(l2 - l0) < 1e-10 and abs(p2 - p0) < 1e-9


def test_pfaffian_methods_agree_with_determinant():
    rng = np.random.default_rng(11)
    for n in (4, 8, 16):
        K = rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))
        K = K - K.T
        ph1, l1 = A.pfaffian_householder(K)
        ph2, l2 = B.pfaffian_parlett_reid(K)
        assert abs(l1 - l2) < 1e-10 and abs(ph1 - ph2) < 1e-10
        assert abs(2 * l1 - math.log(abs(np.linalg.det(K)))) < 1e-8
        assert abs(ph1 ** 2 - np.linalg.det(K) / abs(np.linalg.det(K))) < 1e-8
    K4 = rng.standard_normal((4, 4))
    K4 = K4 - K4.T
    pf = K4[0, 1] * K4[2, 3] - K4[0, 2] * K4[1, 3] + K4[0, 3] * K4[1, 2]
    ph, lg = A.pfaffian_householder(K4)
    assert abs(ph * math.exp(lg) - pf) < 1e-12


def test_effective_action_gradient():
    m = A.Model(3, 4.2)
    rng = np.random.default_rng(5)
    X = 0.5 * rng.standard_normal((10, m.D))
    S, g = m.S_eff_and_grad(X)
    h = 1e-6
    for (I, a) in ((0, 0), (2, 5), (6, 3), (9, 7)):
        E = np.zeros_like(X)
        E[I, a] = h
        fd = (m.S_eff(X + E) - m.S_eff(X - E)) / (2 * h)
        assert abs(fd - g[I, a]) < 1e-6 * max(1.0, abs(g[I, a]))


def test_gibbs_conditional_is_exact_quadratic():
    mb = B.ModelB(3, 4.2)
    rng = np.random.default_rng(9)
    Xm = mb.mats(0.6 * rng.standard_normal((10, mb.D)))
    for I in (0, 4, 9):
        Q, b = mb.conditional(Xm, I)
        x1, x2 = rng.standard_normal(mb.D), rng.standard_normal(mb.D)
        X1, X2 = Xm.copy(), Xm.copy()
        X1[I] = np.tensordot(x1, mb.B, axes=(0, 0))
        X2[I] = np.tensordot(x2, mb.B, axes=(0, 0))
        dS = sum(mb.bosonic_action(X2)) - sum(mb.bosonic_action(X1))
        quad = 0.5 * (x2 @ Q @ x2 - x1 @ Q @ x1) + b @ (x2 - x1)
        assert abs(dS - quad) < 1e-9 * max(1.0, abs(dS))


def test_localization_targets_reproduce_x17d():
    sys.path.insert(0, os.path.join(HERE, 'inputs'))
    import x17d_ikkt_core as K
    for Om, t in sm.TARGET.items():
        assert abs(K.totals(K.sector_table(3, Om))[1] - t) < 1e-9
    assert abs(K.totals(K.sector_table(2, 2.0))[1] - (-4.48356198110)) < 1e-9
    assert abs(K.totals(K.sector_table(2, 4.2))[1] - (-0.00514835481)) < 1e-9


def test_input_hashes_match_sources():
    rows = [l.split('\t') for l in _read(os.path.join(HERE, 'sources.tsv')).strip().split('\n')[1:]]
    sha = {r[0]: r[3] for r in rows}
    assert hashlib.sha256(_read(os.path.join(HERE, 'inputs', 'x17d_sector_table.tsv'), 'rb')).hexdigest() == sha['S3']
    assert hashlib.sha256(_read(os.path.join(HERE, 'inputs', 'x17d_ikkt_core.py'), 'rb')).hexdigest() == sha['S4']


# ---------------------------------------------------------------- one-loop check and mutations

def test_oneloop_cancellation_exact():
    for Om in (8.0, 12.0):
        r = oneloop.oneloop(3, Om)
        assert abs(r['diff_X3_X10'] - r['classical_target']) < 1e-9 * r['classical_target']
        assert abs(r['TrX10sq']['total'] - oneloop.analytic_x10(Om)) < 1e-11
        assert abs(r['TrX10sq']['total'] * Om ** 2 - 536 / 35) < 1e-9
        assert abs(r['TrX3sq']['total'] - 9 * Om ** 2 / 32 - (536 / 35) / Om ** 2) < 1e-9


@pytest.mark.parametrize('factor,expected', [(-1.0, 20.3844155844156), (2.0, 18.77), (0.0, 18.21)])
def test_oneloop_fermion_mass_mutations_break_cancellation(factor, expected):
    r = oneloop.oneloop(3, 8.0, fermion_mass_factor=factor)
    assert abs(r['diff_X3_X10'] - 18.0) > 0.15
    assert abs(r['diff_X3_X10'] - expected) < 0.01


# ---------------------------------------------------------------- error analysis

def test_gamma_method_on_ar1():
    for phi in (0.5, 0.9):
        x = an.ar1(200000, phi, seed=1)
        g = an.gamma_method(x[None, :])
        exact = (1 + phi) / (2 * (1 - phi))
        assert abs(g['tau_int'] - exact) < 0.1 * exact
        exact_err = math.sqrt(2 * exact / len(x) / (1 - phi ** 2))
        assert abs(g['error'] - exact_err) < 0.15 * exact_err


def test_combine_and_gate_mutation():
    a, b = {'value': 1.0, 'error': 0.1}, {'value': 1.2, 'error': 0.2}
    c = sm.combine(a, b)
    assert abs(c['value'] - (1.0 * 100 + 1.2 * 25) / 125) < 1e-12
    assert abs(c['error'] - math.sqrt(1 / 125)) < 1e-12
    assert abs(c['z_AB'] - (-0.2 / math.sqrt(0.05))) < 1e-12
    # mutation: shifting the target by 3 sigma flips the pre-registered 2-sigma gate
    tgt = c['value']
    assert abs((c['value'] - tgt) / c['error']) <= 2
    assert abs((c['value'] - (tgt + 3 * c['error'])) / c['error']) > 2


# ---------------------------------------------------------------- headline recomputed from runs

def _prod(manifest, samp, Om):
    recs = []
    for r in manifest['runs']:
        if r['role'] == 'production' and r['N'] == 3 and r['sampler'] == samp and abs(r['Omega'] - Om) < 1e-9:
            meta, rec = sm.load(os.path.join(HERE, r['file']))
            assert meta['nmeas_done'] == meta['nmeas_target'] == r['nmeas']
            assert meta['seed'] == r['seed'] and meta['start'] == r['start']
            recs.append(rec)
    return recs


@pytest.mark.parametrize('Om', [8.0, 4.2, 2.0])
def test_headline_recomputed_from_runs(results, manifest, Om):
    key = f'{Om:g}'
    ent = results['omegas'][key]
    names = ['TrX3sq_sym', 'TrX10sq_sym', 'Trphi2_sym', 'cos_theta']
    per = {}
    for samp in ('A', 'B'):
        # all observables, as in analyze.py: the D13 block length follows tau_max over every monitored observable,
        # and the block length fixes how many trailing measurements of each chain fall outside whole blocks
        est = sm.estimate(_prod(manifest, samp, Om), Om)
        assert est['_block'] == ent['samplers'][samp]['block']
        assert est['_block_capped'] == ent['samplers'][samp]['block_capped']
        per[samp] = est
        for k in names:
            ref = ent['samplers'][samp]['estimates'][k]
            assert abs(est[k]['value'] - ref['value']) < 1e-10 * max(1, abs(ref['value']))
            assert abs(est[k]['error'] - ref['error']) < 1e-10 * max(1, abs(ref['error']))
    c = sm.combine(per['A']['Trphi2_sym'], per['B']['Trphi2_sym'])
    g = ent['gate']
    assert abs(c['value'] - g['combined']) < 1e-10 * max(1, abs(g['combined']))
    z = (c['value'] - sm.TARGET[Om]) / c['error']
    assert abs(z - g['z']) < 1e-8
    assert g['verdict'] == ('PASS' if abs(z) <= 2 else 'FAIL')
    assert g['target'] == sm.TARGET[Om]


def test_production_settings_match_manifest(manifest):
    import make_manifest as mm
    for r in manifest['runs']:
        meta, _ = sm.load(os.path.join(HERE, r['file']))
        assert meta.get('N', 3) == r['N'] and abs(meta['Omega'] - r['Omega']) < 1e-12
        if r['sampler'] == 'A':
            assert meta['eps'] == r['eps'] and meta['traj_len'] == r['traj_len']
            assert (r['eps'], r['traj_len']) == (mm.A_SET[r['Omega']]['eps'], mm.A_SET[r['Omega']]['traj_len'])
        else:
            assert meta['delta'] == r['delta'] == mm.B_SET[r['Omega']]['delta']
            assert meta['meas_every'] == r['meas_every']
            assert list(meta['rho_set']) == list(B.RHO_SET)


def test_su2_validation(results):
    v = results['validation_su2']['samplers']
    assert set(v) == {'A_2', 'B_2', 'A_4.2', 'B_4.2'}
    for key, x in v.items():
        assert x['max_abs_phase_imag'] < 1e-8 and x['min_phase_real'] > 0.999999     # real positive Pf at N = 2
        assert x['within3'] == (abs(x['z']) <= 3)
        # regression for the D31 Jacobian bug (it gave W1 = 25.7 against 13.5 at Omega = 2)
        assert abs(x['W1_z']) < 4 and abs(x['W2_z']) < 4, key


def test_superseded_su2_run_shows_the_bug():
    meta, rec = sm.load(os.path.join(HERE, 'runs', 'superseded', 'v_b_N2_om2_triv_s1002_jacobian_bug.npz'))
    e = sm.estimate([rec], 2.0, names=['W1_SB_plus_3Om2_128_Trphi2'])['W1_SB_plus_3Om2_128_Trphi2']
    assert (e['value'] - 13.5) / e['error'] > 10        # the archived pre-fix run violates W1 badly


def test_ward_identities_reported(results):
    for key, ent in results['omegas'].items():
        for w in ('W1_SB_plus_3Om2_128_Trphi2', 'W2_virial_plus_tm'):
            z = ent['ward_z'][w]
            for s in ('A', 'B', 'combined'):
                assert math.isfinite(z[s])


# ---------------------------------------------------------------- handoff consistency and mutation

def _handoff_consistent(H, R, L):
    hd = bh.headline(R, L)
    return (H == bh.build() and H['headline'] == hd and H['recommendation'] == bh.recommendation(hd)
            and H['results_sha256'] == bh.sha256(os.path.join(HERE, 'results', 'results.json'))
            and H['lean_checks_sha256'] == bh.sha256(os.path.join(HERE, 'results', 'lean_checks.json')))


def test_handoff_consistent(handoff, results):
    L = _json(os.path.join(HERE, 'results', 'lean_checks.json'))
    assert _handoff_consistent(handoff, results, L)


def _mutate(v):
    if isinstance(v, bool):
        return not v
    if isinstance(v, str):
        return {'PASS': 'FAIL', 'FAIL': 'PASS', 'HOLD': 'KILL'}.get(v, v + ' (altered)')
    if isinstance(v, int):
        return v + 1
    if isinstance(v, float):
        return v * 1.001 + 1e-6
    if v is None:
        return 0
    if isinstance(v, list):          # empty list (e.g. no flagged comparisons)
        return ['altered']
    if isinstance(v, dict):          # empty dict
        return {'altered': 1}
    raise TypeError(type(v))


def _leaves(d, path=()):
    if isinstance(d, dict):
        for k, v in d.items():
            yield from _leaves(v, path + (k,))
    elif isinstance(d, list) and d:
        for i, v in enumerate(d):
            yield from _leaves(v, path + (i,))
    else:
        yield path


@pytest.mark.parametrize('path', [('gate', '4.2', 'verdict'), ('gate', '8', 'combined_Trphi2'),
                                  ('unprotected', '4.2', 'TrX3sq', 'combined'), ('unprotected', '8', 'TrX10sq', 'error'),
                                  ('phase_average', '2', 'combined')])
def test_handoff_mutation_detected(handoff, results, path):
    L = _json(os.path.join(HERE, 'results', 'lean_checks.json'))
    H = copy.deepcopy(handoff)
    d = H['headline']
    for k in path[:-1]:
        d = d[k]
    d[path[-1]] = _mutate(d[path[-1]])
    assert not _handoff_consistent(H, results, L)


def test_every_handoff_field_is_guarded(handoff, results):
    """Exhaustive: altering any single serialized leaf of the handoff (headline or metadata) is detected."""
    L = _json(os.path.join(HERE, 'results', 'lean_checks.json'))
    paths = list(_leaves(handoff))
    assert len(paths) > 100
    for path in paths:
        H = copy.deepcopy(handoff)
        d = H
        for k in path[:-1]:
            d = d[k]
        d[path[-1]] = _mutate(d[path[-1]])
        assert not _handoff_consistent(H, results, L), path


def test_recommendation_rule_mutation():
    H = {'gate': {k: {'verdict': 'FAIL'} for k in ('8', '4.2', '2')}}
    assert bh.recommendation(H) == 'KILL'


# ---------------------------------------------------------------- Lean

def test_lean_checks_record():
    L = _json(os.path.join(HERE, 'results', 'lean_checks.json'))
    assert L['exit_code'] == 0 and L['n_warnings'] == 0 and L['n_errors'] == 0
    assert L['n_sorry'] == 0 and L['n_native_decide'] == 0 and L['axioms_ok']
    assert L['n_theorems'] >= 8 and len(L['mutations']) >= 3
    assert L['n_mutations_rejected'] == len(L['mutations'])


def test_lean_live_compile_and_mutation():
    env = dict(os.environ, ELAN_OFFLINE='1')
    p = subprocess.run([LEAN, os.path.join(HERE, 'Track18D.lean')], capture_output=True, text=True, env=env)
    assert p.returncode == 0 and 'warning' not in (p.stdout + p.stderr).lower()
    src = _read(os.path.join(HERE, 'Track18D.lean'))
    bad = src.replace('(6032 / 945 : Rat) + 1688 / 189 = 536 / 35', '(6032 / 945 : Rat) + 1688 / 189 = 535 / 35')
    assert bad != src
    q = subprocess.run([LEAN, '--stdin'], input=bad, capture_output=True, text=True, env=env)
    assert q.returncode != 0


# ---------------------------------------------------------------- hygiene

def _all_files():
    out = []
    for root, dirs, files in os.walk(HERE):
        dirs[:] = [d for d in dirs if d not in ('__pycache__', '.pytest_cache')]
        for f in files:
            if not f.endswith('.pyc'):
                out.append(os.path.join(root, f))
    return out


def test_banned_token_absent_everywhere():
    hits = [p for p in _all_files() if TOKEN in _read(p, 'rb').lower()]
    assert hits == []
    names = [p for p in _all_files() if TOKEN.decode() in os.path.relpath(p, HERE).lower()]
    assert names == []


def test_banned_token_absent_from_commit_messages():
    p = subprocess.run(['git', 'log', '--format=%B', '35f67a9..HEAD'], cwd=HERE, capture_output=True, text=True)
    assert p.returncode == 0 and p.stdout.strip()
    assert TOKEN.decode() not in p.stdout.lower()


def test_json_files_strict():
    files = [p for p in _all_files() if p.endswith('.json')]
    assert len(files) >= 4
    for p in files:
        _json(p)


def test_decisions_unique():
    lines = [l for l in _read(os.path.join(HERE, 'decisions.tsv')).split('\n') if l.strip()]
    assert len(lines) == len(set(lines))
    ids = [l.split('\t')[0] for l in lines[1:]]
    assert len(ids) == len(set(ids))
    assert all(len(l.split('\t')) == 3 for l in lines)


def test_text_files_have_no_control_bytes():
    for p in _all_files():
        if os.path.splitext(p)[1] in TEXT_EXT:
            b = _read(p, 'rb')
            assert not re.search(rb'[\x00-\x08\x0b\x0c\x0e-\x1f\x7f]', b), p


def test_report_structure():
    rep = _read(os.path.join(HERE, 'report.md'))
    for lab in ('CRITICAL', 'MAJOR', 'MINOR', 'VERIFIED_PASS', 'OPEN'):
        assert lab in rep
    assert re.search(r'^## .*[Cc]ertified', rep, flags=re.M) and re.search(r'^## .*[Nn]umerical', rep, flags=re.M)
    heads = re.findall(r'^## (.+)$', rep, flags=re.M)
    assert heads[-1].strip() == 'Honest Open Limits'
    for t in range(1, 7):
        assert re.search(rf'Task {t}\b', rep)


def test_report_quotes_handoff_verdicts(handoff):
    rep = _read(os.path.join(HERE, 'report.md'))
    for k, g in handoff['headline']['gate'].items():
        assert re.search(rf'Omega = {re.escape(k)}\b[^\n]*\b{g["verdict"]}\b', rep), k
    assert f'**{handoff["recommendation"]}**' in rep


def test_figures_fonts_dpi_and_pairs():
    from PIL import Image
    pdfs = sorted(glob.glob(os.path.join(HERE, 'figures', '*.pdf')))
    pngs = sorted(glob.glob(os.path.join(HERE, 'figures', '*.png')))
    assert len(pdfs) >= 5 and [p[:-4] for p in pdfs] == [p[:-4] for p in pngs]
    for p in pdfs:
        out = subprocess.run([PDFFONTS, p], capture_output=True, text=True).stdout.strip().split('\n')[2:]
        fonts = {line.split()[0].split('+')[-1] for line in out if line.strip()}
        assert fonts and fonts <= {'ArialMT', 'Arial-BoldMT'}, (p, fonts)
    for p in pngs:
        with Image.open(p) as im:
            dpi = im.info.get('dpi')
            assert dpi and abs(dpi[0] - 300) < 1 and abs(dpi[1] - 300) < 1
    assert '$' not in _read(os.path.join(HERE, 'make_figures.py'))
