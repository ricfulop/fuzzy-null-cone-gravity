"""Reproduce every number of Audit X23D (local CPU, one process, <= 2 threads).

    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \\
        python3 -B reproduce.py              # everything, about 15 CPU minutes
    python3 -B reproduce.py --no-search      # reuse outputs/parity_search.json and outputs/z4r_search.json

Writes outputs/*.json, outputs/*.tsv, AuditChecks.lean, outputs/lean_status.json and the strict-JSON
wave24_handoff.json.  The handoff is a pure function of outputs/ plus findings.tsv (build_handoff)."""
import csv
import json
import os
import subprocess
import sys
import tempfile
import time
from fractions import Fraction as Fr

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
OUT = os.path.join(HERE, 'outputs')

TARGET_COMMIT = '591e08c949ff337291a8f61a1ec7aa08998abb38'
TARGET_BRANCH = 'research/wave23-track23d-heterotic-z4r-orbifold-preflight-2026-12-04'
SOURCE_URL = 'https://arxiv.org/pdf/1012.4574v1'
SOURCE_SHA256 = '13bac25b3cc57564a044b4f2b8a6268470f248db18bb360d5da279c1d58fd7cf'
PARITY_RUNS, PARITY_SEED = 16, 20261204
Z4R_RUNS, Z4R_SEED = 24, 20261205
SEVERITIES = ('CRITICAL', 'MAJOR', 'MINOR', 'VERIFIED_PASS', 'OPEN')

# Verdicts and recommendations of this audit (judgment; the evidence is in outputs/ and report.md).
VERDICTS = {
    'extra_U1': 'CONFIRMED',
    'gap_explanation': 'source claim wrong for its own support (no 23D transcription error, no missed mass source)',
    'scope': 'SUPPORT-ONLY',
    'marked_support': 'KILL',
    'route': 'HOLD',
    'composite_route': 'closed for the marked support (the only unbroken confining factor SU(2)_z has '
                       'U(1)_ex-neutral constituents); not computable beyond holomorphic SUSY vacua',
    'best_next_model': 'Kappl et al. 1012.4574 itself, re-vacuumed on a D-flat Z4R-preserving full-breaking support',
    'best_next_cost_core_hours': 3,
    'secondary_next_model': 'Lee et al. 1102.3595 vacuum of the Blaszczyk et al. 0911.4905 model (Z4R x Z2)',
    'secondary_next_cost_core_hours': 2,
    'new_strike': 'yes: one scoped strike for the published support of 1012.4574, not for the model or the Z4R orbifold route',
    'pool_with': 'BHOP (erratum 40) at mechanism level only; not 22B (erratum 43), whose vector origin differs',
    'shared_mechanism': 'matter parity locked to an unbroken (B-L)-type U(1) whose charged SM-singlet invariants '
                        'are all parity odd, so C2 (no extra vector) and strict tier A exclude each other on that support',
}


def dump(obj, path):
    with open(path, 'w') as fh:
        fh.write(json.dumps(obj, indent=1, sort_keys=True, allow_nan=False) + '\n')


def load(path):
    with open(path) as fh:
        return json.load(fh)


# ---------------------------------------------------------------- blocks
def spectrum_block():
    import sympy as sp
    import analysis as A
    import singlets as SG
    import vacuum as Vm
    S = Vm.setup()
    mt, tab = S['match'], S['table']
    qx = sum(1 for t in tab if mt[t['c']]['qX'] == t['qX'])
    qr = sum(1 for t in tab
             if mt[t['c']]['qX'] + 2 * mt[t['c']]['R'][1] + 2 * mt[t['c']]['n'].get(3, 0) == t['qR'])
    qy = sum(1 for t in tab if mt[t['c']]['qY'] == t['qY'])
    # continuous anomalies of the anomalous U(1), printed (Table E.2) normalisation
    tr = sum(i['qA'] * i['dim'] for i in S['irreps'])
    mixed = {}
    for g in SG.GROUPS:
        acc = Fr(0)
        for i in S['irreps']:
            r = i['rep'][g]
            if r != '1':
                acc += Fr(1, 2) * (i['dim'] // SG.DIM[r]) * i['qA']
        mixed[g] = str(acc)
    ystd = [-y for y in A.Y_PAPER]
    y2 = sum(A.dot(ystd, w) ** 2 * A.dot(S['t_anom'], w) for i in S['irreps'] for w in i['weights'])
    # exact fit of every printed U(1) column by a generator orthogonal to all roots
    fits = {}
    cols = [('qX', lambda r: r['qX']), ('qanom', lambda r: r['qanom'])] + \
        [('q%d' % (k + 1), (lambda k: lambda r: r['q'][k])(k)) for k in range(6)]
    t = sp.symbols('t0:16')
    root_eqs = [sum(Vm.R(r[k]) * t[k] for k in range(16)) for r in S['roots']]
    for name, col in cols:
        eqs = list(root_eqs)
        for row in tab:
            w = mt[row['c']]['weights'][0]
            eqs.append(sum(Vm.R(w[k]) * t[k] for k in range(16)) - Vm.R(col(row)))
        sol = sp.linsolve(eqs, t)
        fits[name] = None if sol == sp.EmptySet else [str(x) for x in list(sol)[0]]
    t_anom = [str(x) for x in S['t_anom']]
    return dict(table_rows=len(tab), matched=len(mt), qX_agree=qx, qY_agree_with_paper_Y=qy,
                qZ4R_formula_agree=qr, n_irreps=len(S['irreps']), n_weights=sum(i['dim'] for i in S['irreps']),
                n_roots=len(S['roots']), factors=sorted(f['name'] for f in S['facs']),
                t_anom=t_anom, t_anom_equals_23D=t_anom == ['-5', '1', '3', '1', '1', '1', '1', '1',
                                                             '-2', '-2', '1', '1', '-1', '-1', '-2', '-2'],
                Y_paper=[str(x) for x in A.Y_PAPER], tr_Qanom=str(tr), mixed_Qanom=mixed, tr_Y2_Qanom=str(y2),
                u1_generator_fits=fits, hidden_SU2_slot_order_E2=['SU2b(z)', 'SU2a(y)'])


def vacuum_block():
    import sympy as sp
    import analysis as A
    import singlets as SG
    import vacuum as Vm
    r = Vm.analyse()
    S = r['S']
    qr = {row['c']: row['qR'] for row in S['table']}
    neutral = [g for n, g in r['inv_gens'] if sum(qr[p] for p in n.split('*')) % 4 == 0]
    tex = [Fr(int(x.p), int(x.q)) for x in r['t_ex']]
    fam = {lab: str(A.dot(tex, S['match'][lab]['weights'][0])) for lab in SG.MATTER + SG.HIGGS}
    ystd = [-y for y in A.Y_PAPER]
    tbl = [(a + 4 * b) / 5 for a, b in zip(tex, ystd)]
    blv = {lab: str(A.dot(tbl, S['match'][lab]['weights'][0])) for lab in SG.MATTER + SG.HIGGS}
    trace = sum(A.dot(tex, w) for i in S['irreps'] for w in i['weights'])
    cubic = sum(A.dot(tex, w) ** 3 for i in S['irreps'] for w in i['weights'])
    mixed_y = sum(A.dot(tex, w) * A.dot(ystd, w) ** 2 for i in S['irreps'] for w in i['weights'])
    z_charges = sorted({str(A.dot(tex, w)) for lab, i in S['match'].items() if lab.startswith('z')
                        for w in i['weights']})
    return dict(n_vev_components=len(r['vev']), component_rank=int(r['comp_rank']),
                unbroken_cartan_dim=int(r['null_dim']), t_ex=[str(x) for x in tex],
                t_ex_equals_23D=[str(x) for x in tex] == [str(x) for x in Vm.T_EXTRA_23D],
                t_ex_level=str(2 * A.dot(tex, tex)), t_BL=[str(x) for x in tbl], t_BL_level=str(2 * A.dot(tbl, tbl)),
                t_ex_dot_t_anom=str(A.dot(tex, S['t_anom'])), t_ex_dot_Y=str(A.dot(tex, A.Y_PAPER)),
                tr_Qex=str(trace), tr_Qex3=str(cubic), tr_Qex_Y2=str(mixed_y),
                n_support_invariants=len(r['inv_gens']), invariant_rank_support=int(r['inv_rank']),
                n_support_invariants_R_neutral=len(neutral),
                invariant_rank_support_R_neutral=int(sp.Matrix.hstack(*neutral).T.rank()),
                family_Qex=fam, family_BL=blv, z_doublet_Qex=z_charges)


def invariants_block():
    import singlets as SG
    res, S, tex, _ = SG.build()
    inv = SG._charged_invariants(S, tex)
    rows = [dict(invariant='*'.join(v['names']), Qex=str(v['Qex']), qZ4R=str(v['qZ4R']),
                 parity_source='odd' if int(v['qZ4R']) % 2 else 'even', qanom=str(v['qA'])) for v in inv]
    return dict(n=len(rows), n_charged=sum(1 for r in rows if r['Qex'] != '0'),
                Qex_values=sorted({r['Qex'] for r in rows}, key=lambda x: Fr(x)),
                lock_holds=all((r['Qex'] != '0') == (r['parity_source'] == 'odd') for r in rows),
                n_negative_qanom=sum(1 for r in rows if Fr(r['qanom']) < 0),
                n_negative_qanom_charged=sum(1 for r in rows if Fr(r['qanom']) < 0 and r['Qex'] != '0'),
                rows=rows)


def lean_block():
    import lean_gen
    src = lean_gen.write()
    env = dict(os.environ, ELAN_OFFLINE='1')

    def compile_(text):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, 'AuditChecks.lean')
            with open(p, 'w') as fh:
                fh.write(text)
            r = subprocess.run([lean_gen.LEAN, p], capture_output=True, text=True, env=env)
        return r.returncode, r.stdout + r.stderr

    rc, out = compile_(src)
    axioms = {}
    for line in out.splitlines():
        if line.startswith("'") and 'axioms' in line:
            name = line.split("'")[1]
            axioms[name] = [] if 'does not depend' in line else \
                [a.strip() for a in line.split('[')[1].rstrip(']').split(',')]
    muts = {}
    for name, (old, new) in lean_gen.MUTATIONS.items():
        assert src.count(old) == 1, name
        mrc, mout = compile_(src.replace(old, new, 1))
        muts[name] = dict(exit_code=mrc, fails=mrc != 0)
    return dict(lean=lean_gen.LEAN, exit_code=rc, warnings=out.count('warning'), sorry=src.count('sorry'),
                native_decide=src.count('native_decide'), theorems=list(lean_gen.THEOREMS), axioms=axioms,
                axioms_allowed=all(set(v) <= {'propext', 'Classical.choice', 'Quot.sound'} for v in axioms.values()),
                n_theorems=len(lean_gen.THEOREMS), mutations=muts,
                n_live_mutations=sum(1 for m in muts.values() if m['fails']))


def write_tsv(path, rows, cols):
    with open(path, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(cols)
        for r in rows:
            w.writerow([r[c] for c in cols])


def main(search=True):
    os.makedirs(OUT, exist_ok=True)
    import checks as C
    import singlets as SG
    timing = {}

    def step(name, fn, path):
        t0 = time.process_time()
        res = fn()
        timing[name] = round(time.process_time() - t0, 1)
        if path:
            dump(res, os.path.join(OUT, path))
        print(name, 'done', timing[name], 's', flush=True)
        return res

    step('spectrum', spectrum_block, 'spectrum_match.json')
    step('vacuum', vacuum_block, 'vacuum_rank.json')
    si = step('singlets', lambda: SG.run(verbose=False), 'singlet_enumeration.json')
    write_tsv(os.path.join(OUT, 'sm_singlet_components.tsv'), si['components'], ['component', 'Qex', 'qZ4R'])
    iv = step('invariants', invariants_block, 'generating_invariants.json')
    write_tsv(os.path.join(OUT, 'generating_invariants.tsv'), iv['rows'],
              ['invariant', 'Qex', 'qZ4R', 'parity_source', 'qanom'])
    step('checks', C.run, 'spot_checks.json')
    if search:
        step('parity_search', lambda: SG.model_wide_search(n_runs=PARITY_RUNS, seed=PARITY_SEED, verbose=True),
             'parity_search.json')
        step('z4r_search', lambda: SG.z4r_search(n_runs=Z4R_RUNS, seed=Z4R_SEED, verbose=True), 'z4r_search.json')
    step('lean', lean_block, 'lean_status.json')
    tpath = os.path.join(OUT, 'timing_cpu_seconds.json')
    old = load(tpath) if (os.path.exists(tpath) and not search) else {}
    old.update(timing)
    dump(old, tpath)
    dump(build_handoff(), os.path.join(HERE, 'wave24_handoff.json'))
    print('handoff written', flush=True)


# ---------------------------------------------------------------- handoff
def read_findings(path=os.path.join(HERE, 'findings.tsv')):
    with open(path, newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def best_run(search):
    ok = [r for r in search['runs'] if r['full_breaking_dflat']]
    if not ok:
        return None
    r = max(ok, key=lambda r: (r['dflat']['n_charged_in_support'], -r['run']))
    return dict(run=r['run'], n_invariants=r['n_invariants'], abelian_rank=r['abelian_rank'],
                n_Qex_charged=r['n_Qex_charged'], dflat_cone_size=r['dflat']['n_support'],
                dflat_cone_rank=r['dflat']['support_rank'], dflat_cone_charged=r['dflat']['n_charged_in_support'],
                example_element=r['example_element'], charged=r['charged'], support=r['support'])


def build_handoff(OUTDIR=OUT):
    sm = load(os.path.join(OUTDIR, 'spectrum_match.json'))
    va = load(os.path.join(OUTDIR, 'vacuum_rank.json'))
    si = load(os.path.join(OUTDIR, 'singlet_enumeration.json'))
    iv = load(os.path.join(OUTDIR, 'generating_invariants.json'))
    ch = load(os.path.join(OUTDIR, 'spot_checks.json'))
    ps = load(os.path.join(OUTDIR, 'parity_search.json'))
    zs = load(os.path.join(OUTDIR, 'z4r_search.json'))
    le = load(os.path.join(OUTDIR, 'lean_status.json'))
    fi = read_findings()
    mo = si['remnant']['matter_only']
    mh = si['remnant']['matter_and_higgs']
    return {
        'audit': 'X23D',
        'target': {'track': '23D', 'branch': TARGET_BRANCH, 'commit': TARGET_COMMIT,
                   'source': SOURCE_URL, 'source_sha256': SOURCE_SHA256},
        'core_link': 3,
        'verdicts': dict(VERDICTS),
        'spectrum': {
            'irreps': sm['n_irreps'], 'weights': sm['n_weights'], 'roots': sm['n_roots'],
            'sector_counts': ch['sector_counts'], 'k_Y': ch['k_Y'], 'charges_integral': ch['charges_integral'],
            'table_e2_rows_matched': sm['matched'], 'qX_agree': sm['qX_agree'],
            'qZ4R_formula_agree': sm['qZ4R_formula_agree'], 'qY_agree_with_paper_Y': sm['qY_agree_with_paper_Y'],
            'printed_columns_fit_exactly': all(v is not None for v in sm['u1_generator_fits'].values()),
            't_anom': sm['t_anom'], 't_anom_equals_23D': sm['t_anom_equals_23D'],
            'tr_Qanom': sm['tr_Qanom'], 'mixed_Qanom': sm['mixed_Qanom'], 'tr_Y2_Qanom': sm['tr_Y2_Qanom'],
            'printed_qY_sign': 'minus standard Y (E.2 vs E.1)'},
        'extra_U1': {
            'generator': va['t_ex'], 'equals_23D_generator': va['t_ex_equals_23D'],
            'vev_components': va['n_vev_components'], 'component_rank': va['component_rank'],
            'unbroken_cartan_dim': va['unbroken_cartan_dim'],
            'invariant_rank_support_R_neutral': va['invariant_rank_support_R_neutral'],
            'invariant_rank_support_all': va['invariant_rank_support'],
            'level': va['t_ex_level'], 'BL_level': va['t_BL_level'],
            'dot_t_anom': va['t_ex_dot_t_anom'], 'dot_Y': va['t_ex_dot_Y'],
            'tr_Qex': va['tr_Qex'], 'tr_Qex3': va['tr_Qex3'], 'tr_Qex_Y2': va['tr_Qex_Y2'],
            'family_Qex': va['family_Qex'], 'family_BL': va['family_BL'], 'z_doublet_Qex': va['z_doublet_Qex'],
            'charged_SM_singlet_components_plus5_minus5': [si['Qex_histogram'].get('5', 0),
                                                           si['Qex_histogram'].get('-5', 0)]},
        'scope': {
            'marked_support_parity_elements': mo['baseline_discrete_solutions'],
            'charged_components_tested': len(mo['charged']),
            'charged_components_keeping_parity_matter_only': sum(1 for c in mo['charged'] if c['n_parity_elements']),
            'charged_components_keeping_parity_with_higgs': sum(1 for c in mh['charged'] if c['n_parity_elements']),
            'generating_invariants': iv['n'], 'generating_invariants_charged': iv['n_charged'],
            'generating_invariant_Qex_values': iv['Qex_values'], 'source_parity_lock_model_wide': iv['lock_holds'],
            'negative_qanom_invariants': iv['n_negative_qanom'],
            'negative_qanom_invariants_charged': iv['n_negative_qanom_charged'],
            'dflat_cone_marked_R_neutral_rank': ch['dflat_cones']['marked_R_neutral']['support_rank'],
            'dflat_cone_source_parity_even_rank': ch['dflat_cones']['source_parity_even']['support_rank'],
            'dflat_cone_all_rank': ch['dflat_cones']['all']['support_rank'],
            'parity_search_runs': len(ps['runs']), 'parity_search_allowed_elements': ps['n_allowed_discrete'],
            'parity_search_full_breaking_dflat': ps['n_full_breaking_dflat'],
            'z4r_search_runs': len(zs['runs']), 'z4r_search_allowed_elements': zs['n_allowed_discrete'],
            'z4r_search_full_breaking_dflat': zs['n_full_breaking_dflat'],
            'z4r_elements_on_marked_support': zs['baseline_marked_support'],
            'best_parity_support': best_run(ps), 'best_z4r_support': best_run(zs)},
        'spot_checks': {
            'Z4R_anomaly_phases': ch['Z4R_anomaly_phases'], 'parity_anomaly_phases': ch['parity_anomaly_phases'],
            'mixed_23d_units': ch['mixed_23d_units'], 'A_grav': ch['A_grav'],
            'operator_sums_mod4': ch['operator_sums_mod4'], 'dim5_coefficient_per_GeV': ch['dim5_coefficient_per_GeV'],
            'F_gradient_ranks': [ch['F_gradient']['SU3'], ch['F_gradient']['SU2'], ch['F_gradient']['singlet']],
            'F_gradient_total': ch['F_gradient']['SU3'] + ch['F_gradient']['SU2'] + ch['F_gradient']['singlet'],
            'D_flat_directions_rank7': va['n_vev_components'] - va['component_rank'],
            'yukawa_ranks': [ch['yukawa_ranks']['u'], ch['yukawa_ranks']['d'], ch['yukawa_ranks']['e']],
            'yukawa_allowed': ch['yukawa_allowed'], 'dflat_lp_marked_support': ch['dflat_lp']['feasible']},
        'findings': [{'id': f['id'], 'subject': f['subject'], 'severity': f['severity']} for f in fi],
        'tally': {k: sum(1 for f in fi if f['severity'] == k) for k in SEVERITIES},
        'hygiene_23D': {'pytest_passed': 86, 'pytest_failed': 0, 'pytest_skipped': 0, 'lean_theorems': 5,
                        'lean_mutations_failing': 4, 'handoff_paths_mutated': 77,
                        'committed_source_pdf_bytes': 322627, 'recommend_url_and_hash': True,
                        'quarantined_ancestor': False},
        'lean': {'theorems': le['n_theorems'], 'exit_code': le['exit_code'], 'warnings': le['warnings'],
                 'sorry': le['sorry'], 'native_decide': le['native_decide'], 'axioms_allowed': le['axioms_allowed'],
                 'live_mutations': le['n_live_mutations']},
        'spend_usd': 0, 'pushed': False, 'pull_request': False,
    }


if __name__ == '__main__':
    main(search='--no-search' not in sys.argv)
