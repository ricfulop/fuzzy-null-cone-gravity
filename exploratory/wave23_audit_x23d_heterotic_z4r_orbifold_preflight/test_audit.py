"""Tests for Audit X23D: hygiene contract, headline numbers recomputed live, the counterexample
supports re-verified, Lean status and mutations, 23D replay, and a mutation of every handoff leaf.

    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \\
        python3 -B -m pytest -p no:cacheprovider -W error -v test_audit.py
"""
import copy
import csv
import json
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Fr

import pytest

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import reproduce as RP  # noqa: E402

OUT = os.path.join(HERE, 'outputs')
BANNED = chr(111) + chr(114) + chr(120)
ALLOWED_AXIOMS = {'propext', 'Classical.choice', 'Quot.sound'}


# ---------------------------------------------------------------- fixtures
@pytest.fixture(scope='session', autouse=True)
def _clean_bytecode():
    yield
    for root, dirs, files in os.walk(HERE, topdown=False):
        for f in files:
            if f.endswith('.pyc'):
                os.remove(os.path.join(root, f))
        if os.path.basename(root) == '__pycache__':
            os.rmdir(root)


@pytest.fixture(scope='module')
def handoff():
    with open(os.path.join(HERE, 'wave24_handoff.json')) as fh:
        return json.load(fh)


@pytest.fixture(scope='module')
def outputs():
    out = {}
    for f in sorted(os.listdir(OUT)):
        if f.endswith('.json'):
            out[f[:-5]] = RP.load(os.path.join(OUT, f))
    return out


@pytest.fixture(scope='module')
def built():
    import singlets as SG
    return SG.build()


def folder_files():
    out = []
    for root, dirs, files in os.walk(HERE):
        dirs[:] = [d for d in dirs if d != '__pycache__']
        for f in files:
            if not f.endswith('.pyc'):
                out.append(os.path.join(root, f))
    return sorted(out)


# ---------------------------------------------------------------- hygiene
def test_banned_token_absent():
    for p in folder_files():
        assert BANNED not in os.path.relpath(p, HERE).lower(), p
        with open(p, 'rb') as fh:
            assert BANNED.encode() not in fh.read().lower(), p


def test_no_control_bytes():
    bad = set(range(0x20)) - {0x09, 0x0A}
    bad.add(0x7F)
    for p in folder_files():
        with open(p, 'rb') as fh:
            data = fh.read()
        assert not (set(data) & bad), p


def test_json_strict_everywhere():
    def no_constants(x):
        raise ValueError('non-RFC-8259 constant ' + x)
    for p in folder_files():
        if p.endswith('.json'):
            with open(p) as fh:
                obj = json.load(fh, parse_constant=no_constants)
            json.dumps(obj, allow_nan=False)


def test_no_pdf_or_figures():
    for p in folder_files():
        assert not p.lower().endswith(('.pdf', '.png', '.svg', '.jpg')), p


def test_decisions_unique_rows():
    with open(os.path.join(HERE, 'decisions.tsv')) as fh:
        lines = [x for x in fh.read().splitlines() if x.strip()]
    assert len(lines) == len(set(lines)) and len(lines) > 5
    ids = [x.split('\t')[0] for x in lines[1:]]
    assert len(ids) == len(set(ids))


def test_findings_and_report_labels():
    fi = RP.read_findings()
    assert len({f['id'] for f in fi}) == len(fi) == 23
    assert all(f['severity'] in RP.SEVERITIES for f in fi)
    with open(os.path.join(HERE, 'report.md')) as fh:
        rep = fh.read()
    for f in fi:
        assert '**%s — %s' % (f['severity'], f['id']) in rep, f['id']
    heads = [x for x in rep.splitlines() if x.startswith('## ')]
    assert heads[-1].startswith('## Honest Open Limits')
    assert '## Certified results' in rep and '## Numerical results' in rep
    for word in ('CONFIRMED', 'SUPPORT-ONLY', 'HOLD', 'KILL'):
        assert word in rep


# ---------------------------------------------------------------- live recomputation of every output
def test_spectrum_block_live(outputs):
    live = json.loads(json.dumps(RP.spectrum_block()))
    assert live == outputs['spectrum_match']
    assert live['matched'] == live['qX_agree'] == live['qZ4R_formula_agree'] == live['qY_agree_with_paper_Y'] == 92
    assert live['n_irreps'] == 92 and live['n_weights'] == 178 and live['n_roots'] == 18
    assert live['t_anom_equals_23D'] and live['tr_Qanom'] == '360' and live['tr_Y2_Qanom'] == '25'
    assert set(live['mixed_Qanom'].values()) == {'15'}
    assert all(v is not None for v in live['u1_generator_fits'].values())


def test_vacuum_block_live(outputs):
    live = json.loads(json.dumps(RP.vacuum_block()))
    assert live == outputs['vacuum_rank']
    assert (live['n_vev_components'], live['component_rank'], live['unbroken_cartan_dim']) == (29, 10, 6)
    assert live['t_ex'] == ['0', '0', '0', '2', '2', '2', '2', '2', '0', '0', '0', '0', '5', '5', '0', '0']
    assert live['t_ex_equals_23D'] and live['t_ex_level'] == '140' and live['t_BL_level'] == '20/3'
    assert live['t_ex_dot_t_anom'] == live['t_ex_dot_Y'] == live['tr_Qex'] == live['tr_Qex3'] == '0'
    assert live['invariant_rank_support_R_neutral'] == 7
    q = live['family_Qex']
    bl = live['family_BL']
    for lab in q:
        y = {'q': Fr(1, 6), 'ub': Fr(-2, 3), 'db': Fr(1, 3), 'l': Fr(-1, 2), 'eb': Fr(1), 'hb': Fr(1, 2),
             'h': Fr(-1, 2)}[lab.rstrip('0123456789')]
        assert Fr(q[lab]) == 5 * Fr(bl[lab]) - 4 * y, lab
    assert live['z_doublet_Qex'] == ['0']


def test_singlet_enumeration_live(outputs):
    import singlets as SG
    live = json.loads(json.dumps(SG.run(verbose=False)))
    assert live == outputs['singlet_enumeration']
    assert live['Qex_histogram'].get('5') == 13 and live['Qex_histogram'].get('-5') == 10
    for mode in ('matter_only', 'matter_and_higgs'):
        t = live['remnant'][mode]
        assert t['baseline_discrete_solutions'] > 0
        assert len(t['charged']) == 23 and all(c['n_parity_elements'] == 0 for c in t['charged'])


def test_invariants_block_live(outputs):
    live = json.loads(json.dumps(RP.invariants_block()))
    assert live == outputs['generating_invariants']
    assert live['n'] == 112 and live['lock_holds'] and live['Qex_values'] == ['-5', '0', '5']
    assert live['n_negative_qanom'] == 11 and live['n_negative_qanom_charged'] == 0


def test_spot_checks_live(outputs):
    import checks as C
    live = json.loads(json.dumps(C.run()))
    assert live == outputs['spot_checks']
    assert set(live['Z4R_anomaly_phases'].values()) == {'1/2'}
    assert set(live['parity_anomaly_phases'].values()) == {'0'}
    assert live['operator_sums_mod4'] == {'LEHd': 2, 'LHu': 1, 'LHuLHu': 2, 'LLE': 3, 'LQD': 3, 'QDHd': 2,
                                          'QQQL': 0, 'QUHu': 2, 'UDD': 3, 'UUDE': 0, 'mu HuHd': 0}
    f = live['F_gradient']
    assert (f['SU3'], f['SU2'], f['singlet']) == (7, 4, 12)
    assert live['yukawa_ranks'] == {'u': 3, 'd': 2, 'e': 2}
    assert math.isclose(live['dim5_coefficient_per_GeV'], 1.6866e-34, rel_tol=1e-3)
    c = live['dflat_cones']
    assert c['marked_R_neutral']['support_rank'] == 7 and c['source_parity_even']['support_rank'] == 7
    assert c['all']['support_rank'] == 8


# ---------------------------------------------------------------- counterexample supports, re-verified exactly
def _reverify(built, best, z4r):
    import singlets as SG
    from fractions import Fraction
    res, S, tex, sm_roots = built
    inv = {'*'.join(v['names']): v for v in SG._charged_invariants(S, tex)}
    V = [inv[n] for n in best['support']]
    if z4r:
        allowed = SG.universal_choices(S, strict=False, theta_mod4=(1,), values=(Fraction(0), Fraction(1, 2)))
        T = SG.RemnantTest(S, [], sm_roots, SG.MATTER, ['hb1', 'h1'], matter_phase=Fraction(1, 4), theta_mod4=(1,))
    else:
        allowed = SG.universal_choices(S, True)
        T = SG.RemnantTest(S, [], sm_roots, SG.MATTER, ['hb1', 'h1'])
    sols = T.solutions(extra=[(v['weight'], v['disc']) for v in V], allowed=allowed)
    assert best['example_element'] in [list(x) for x in sols]
    assert SG.u1_rank(S, [v['weight'] for v in V]) == 8
    assert sum(1 for v in V if v['Qex'] != 0) == best['n_Qex_charged'] > 0
    d = SG.dflat_support(S, V)
    assert d['feasible'] and d['support_rank'] == 8 and d['n_charged_in_support'] == best['dflat_cone_charged'] > 0
    # the element is an exact parity (strict) or a GS-universal Z4R whose square is exact
    A_, N = SG.anomaly_coefficients(S)
    ph = set(SG.anomaly_phases(tuple(best['example_element']), A_, N).values())
    sq = set(SG.anomaly_phases(tuple(2 * x for x in best['example_element']), A_, N).values())
    assert (len(ph) == 1 and sq == {0}) if z4r else ph == {0}


def test_best_parity_support_reverified(built, handoff):
    _reverify(built, handoff['scope']['best_parity_support'], z4r=False)


def test_best_z4r_support_reverified(built, handoff):
    _reverify(built, handoff['scope']['best_z4r_support'], z4r=True)


def test_search_outputs_consistent(outputs):
    for key in ('parity_search', 'z4r_search'):
        s = outputs[key]
        assert s['n_full_breaking_dflat'] == sum(1 for r in s['runs'] if r['full_breaking_dflat']) > 0
        for r in s['runs']:
            assert r['full_breaking_dflat'] == (r['dflat']['feasible'] and r['dflat']['support_rank'] == 8
                                                and r['dflat']['n_charged_in_support'] > 0)


# ---------------------------------------------------------------- input mutations (key inputs matter)
def test_mutation_table_entry_breaks_match():
    import analysis as A
    import vacuum as Vm
    S = Vm.setup()
    tab = A.read_table()
    tab[0] = dict(tab[0], qX=tab[0]['qX'] + 1)
    mt, bad, _ = A.match_table(S, table=tab)
    assert sum(1 for t in tab if t['c'] in mt and mt[t['c']]['qX'] == t['qX']) == 91


def test_mutation_tex_breaks_vev_orthogonality(built):
    import analysis as A
    import vacuum as Vm
    res = Vm.analyse()
    tex = [Fr(int(x.p), int(x.q)) for x in res['t_ex']]
    assert all(A.dot(tex, w) == 0 for _, _, w in res['vev'])
    tex[13] += 1
    assert any(A.dot(tex, w) != 0 for _, _, w in res['vev'])


def test_mutation_hidden_slot_order_breaks_match():
    import analysis as A
    import vacuum as Vm
    S = Vm.setup()
    tab = A.read_table()
    good, _, _ = A.match_table(S, table=tab)
    mt, bad, _ = A.match_table(S, table=tab, hidden_order=('SU2a', 'SU2b'))
    assert sum(1 for t in tab if mt[t['c']]['qX'] == t['qX']) == 80
    assert sum(1 for t in tab if good[t['c']]['qX'] == t['qX']) == 92


# ---------------------------------------------------------------- Lean
def test_lean_status(outputs):
    live = RP.lean_block()
    assert live == outputs['lean_status']
    assert live['exit_code'] == 0 and live['warnings'] == 0 and live['sorry'] == 0 and live['native_decide'] == 0
    assert set(live['axioms']) == set(live['theorems']) and live['axioms_allowed']
    assert all(set(v) <= ALLOWED_AXIOMS for v in live['axioms'].values())
    assert live['n_live_mutations'] == len(live['mutations']) >= 3


# ---------------------------------------------------------------- 23D replay (read via git archive only)
def test_23d_replay(handoff):
    t = handoff['target']
    folder = 'exploratory/wave23_track23d_heterotic_z4r_orbifold_preflight'
    with tempfile.TemporaryDirectory() as d:
        top = subprocess.run(['git', '-C', HERE, 'rev-parse', '--show-toplevel'], capture_output=True, text=True,
                             check=True).stdout.strip()
        arc = subprocess.run(['git', '-C', top, 'archive', t['commit'], '--', folder], capture_output=True, check=True)
        subprocess.run(['tar', '-x', '-C', d], input=arc.stdout, check=True)
        wd = os.path.join(d, folder)
        pdf = os.path.join(wd, 'sources', '1012.4574v1', 'source.pdf')
        assert os.path.getsize(pdf) == handoff['hygiene_23D']['committed_source_pdf_bytes']
        import hashlib
        with open(pdf, 'rb') as fh:
            assert hashlib.sha256(fh.read()).hexdigest() == t['source_sha256']
        env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1', ELAN_OFFLINE='1')
        r = subprocess.run([sys.executable, '-B', '-m', 'pytest', '-p', 'no:cacheprovider', '-q'], cwd=wd,
                           capture_output=True, text=True, env=env)
        tail = r.stdout.strip().splitlines()[-1]
        assert r.returncode == 0, tail
        assert '%d passed' % handoff['hygiene_23D']['pytest_passed'] in tail and 'skipped' not in tail
        with open(os.path.join(wd, 'Checks.lean')) as fh:
            assert sum(1 for x in fh if x.startswith('theorem ')) == handoff['hygiene_23D']['lean_theorems']


# ---------------------------------------------------------------- handoff: equality and one mutation per leaf
_EXPECTED = []


def validate(h):
    json.dumps(h, allow_nan=False)
    if not _EXPECTED:
        _EXPECTED.append(RP.build_handoff())
    return h == _EXPECTED[0]


def leaves(obj, path=()):
    if isinstance(obj, dict):
        if not obj:
            yield path
        for k, v in obj.items():
            yield from leaves(v, path + (k,))
    elif isinstance(obj, list):
        if not obj:
            yield path
        for i, v in enumerate(obj):
            yield from leaves(v, path + (i,))
    else:
        yield path


def mutate(h, path):
    g = copy.deepcopy(h)
    cur = g
    for k in path[:-1]:
        cur = cur[k]
    if not path:
        return None
    k = path[-1]
    v = cur[k]
    if isinstance(v, bool):
        cur[k] = not v
    elif isinstance(v, int):
        cur[k] = v + 1
    elif isinstance(v, float):
        cur[k] = v * 1.5 + 1.0
    elif isinstance(v, str):
        cur[k] = v + 'x'
    elif v is None:
        cur[k] = 0
    elif isinstance(v, list):
        cur[k] = v + [0]
    elif isinstance(v, dict):
        cur[k] = dict(v, extra=0)
    return g


def test_handoff_matches_outputs(handoff):
    assert validate(handoff)
    assert handoff['spend_usd'] == 0 and handoff['pushed'] is False and handoff['pull_request'] is False
    assert handoff['verdicts']['extra_U1'] == 'CONFIRMED' and handoff['verdicts']['scope'] == 'SUPPORT-ONLY'
    assert handoff['verdicts']['route'] == 'HOLD' and handoff['verdicts']['marked_support'] == 'KILL'
    fi = RP.read_findings()
    assert handoff['tally'] == {k: sum(1 for f in fi if f['severity'] == k) for k in RP.SEVERITIES}
    assert sum(handoff['tally'].values()) == len(handoff['findings']) == 23


def test_every_handoff_leaf_mutation_detected(handoff):
    paths = list(leaves(handoff))
    assert len(paths) > 100
    missed = [p for p in paths if validate(mutate(handoff, p))]
    assert not missed, missed[:5]


def test_handoff_keys_mutation_detected(handoff):
    for k in list(handoff):
        g = copy.deepcopy(handoff)
        del g[k]
        assert not validate(g), k
