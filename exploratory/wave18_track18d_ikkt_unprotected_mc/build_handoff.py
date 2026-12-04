"""Write track18d_handoff.json: the headline fields, derived only from results/results.json and
results/lean_checks.json, plus the recommendation rule (stated in report.md).

Recommendation rule (fixed before the gate was evaluated, decision D29):
  PASS : gate PASS at every Omega, no sampler disagreement (|z_AB| > 3) on a reported observable,
         SU(2) validation within 3 sigma for both samplers, and <= 2% on both unprotected
         observables at Omega = 4.2 and 8 (combined estimator).
  KILL : gate FAIL at every Omega.
  HOLD : anything else.
"""
from __future__ import annotations

import hashlib
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        h.update(fh.read())
    return h.hexdigest()


def headline(R, L):
    out = {'gate': {}, 'unprotected': {}, 'phase_average': {}, 'sampler_agreement': {}, 'ward_z': {}}
    for k, ent in R['omegas'].items():
        g = ent['gate']
        out['gate'][k] = {'verdict': g['verdict'], 'combined_Trphi2': g['combined'], 'error': g['error'],
                          'target_x17d': g['target'], 'z': g['z'], 'z_A': g['z_A'], 'z_B': g['z_B']}
        u = {}
        for obs, name in (('TrX3sq_sym', 'TrX3sq'), ('TrX10sq_sym', 'TrX10sq')):
            c = ent['combined'][obs]
            u[name] = {'combined': c['value'], 'error': c['error'], 'rel_err': c['error'] / abs(c['value']),
                       'A': ent['samplers']['A']['estimates'][obs]['value'], 'A_err': ent['samplers']['A']['estimates'][obs]['error'],
                       'B': ent['samplers']['B']['estimates'][obs]['value'], 'B_err': ent['samplers']['B']['estimates'][obs]['error'],
                       'z_AB': c['z_AB']}
        out['unprotected'][k] = u
        out['phase_average'][k] = {s: ent['samplers'][s]['estimates']['cos_theta']['value'] for s in ('A', 'B')}
        out['phase_average'][k]['combined'] = ent['combined']['cos_theta']['value']
        out['sampler_agreement'][k] = {'max_abs_z_AB': ent['max_abs_z_AB'],
                                       'flags_gt2': sorted(ent['agreement_flags_gt2']),
                                       'disagreements_gt3': sorted(ent['agreement_disagreements_gt3'])}
        out['ward_z'][k] = {w: v['combined'] for w, v in ent['ward_z'].items()}
    v = R['validation_su2']['samplers']
    out['validation_su2'] = {key: {'Trphi2': x['Trphi2'], 'error': x['error'], 'target': x['target'], 'z': x['z'],
                                   'within3': x['within3']} for key, x in v.items()}
    out['sector_start_omega8'] = [{'sampler': d['sampler'], 'start': d['start'],
                                   'first_measurement_in_(3)': d['first_measurement_in_(3)'],
                                   'frac_(3)_after_first': d['frac_(3)_after_first']} for d in R['sector_start_chains']]
    out['cpu_core_h_total'] = R['cpu_ledger']['total_core_h']
    out['lean'] = {'n_theorems': L['n_theorems'], 'n_warnings': L['n_warnings'], 'n_sorry': L['n_sorry'],
                   'axioms_ok': L['axioms_ok'], 'n_mutations_rejected': L['n_mutations_rejected'],
                   'n_mutations': len(L['mutations'])}
    return out


def recommendation(H):
    verdicts = [g['verdict'] for g in H['gate'].values()]
    if all(x == 'FAIL' for x in verdicts):
        return 'KILL'
    ok = (all(x == 'PASS' for x in verdicts)
          and all(not a['disagreements_gt3'] for a in H['sampler_agreement'].values())
          and all(x['within3'] for x in H['validation_su2'].values())
          and all(H['unprotected'][k][o]['rel_err'] <= 0.02 for k in ('4.2', '8') for o in ('TrX3sq', 'TrX10sq')))
    return 'PASS' if ok else 'HOLD'


def build():
    """The complete handoff dict, rebuilt from results.json and lean_checks.json (the tests compare every field)."""
    rp = os.path.join(HERE, 'results', 'results.json')
    lp = os.path.join(HERE, 'results', 'lean_checks.json')
    with open(rp) as fh:
        R = json.load(fh)
    with open(lp) as fh:
        L = json.load(fh)
    H = {'track': 'Wave 18 Track 18D', 'title': 'Polarized IKKT SU(3) Monte Carlo of <Tr X3^2> and <Tr X10^2>',
         'branch': 'research/wave18-track18d-ikkt-unprotected-mc-2026-12-03',
         'base_commit': '35f67a9beda43ede9f3e26620517ffbb4a975e1b',
         'results_sha256': sha256(rp), 'lean_checks_sha256': sha256(lp),
         'scope_note': 'Polarized (mass-deformed) IKKT at SU(3); a localization cross-check, not full-phase IKKT and not '
                       'evidence of full gravitational consistency.'}
    H['headline'] = headline(R, L)
    H['recommendation'] = recommendation(H['headline'])
    H['recommendation_rule'] = __doc__.split('Recommendation rule')[1].strip()
    return H


def main():
    H = build()
    with open(os.path.join(HERE, 'track18d_handoff.json'), 'w') as fh:
        json.dump(H, fh, indent=1, allow_nan=False)
    print(json.dumps({'recommendation': H['recommendation'],
                      'gate': {k: v['verdict'] for k, v in H['headline']['gate'].items()}}))


if __name__ == '__main__':
    main()
