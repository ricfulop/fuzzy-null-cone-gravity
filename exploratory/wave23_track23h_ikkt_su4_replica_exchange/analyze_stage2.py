"""Stage 2 analysis (frozen with ladder.json before any Stage 2 measurement): SU(4) gate, traces, agreement.

Only Stage 2 (phase 'prod') sweeps enter the estimates; the pilot measurement window enters only P4 (arrivals).
Criteria (design_gate.json criteria.stage2, verdicts.grade_2 / verdict_2):
  gate        <Tr X3^2> - <Tr X10^2> (symmetrized, phase-reweighted) vs 10.7867059753 (Omega = 4.2) and 45
              (Omega = 8), each |z| <= 2.24, on the inverse-variance combination of the two ladders (Birge);
  precision   combined relative error <= 4% for X3 and X10 at both Omega (quoted errors max(b, 2b));
  agreement   ladders: |z| <= 2.64 on gate, X3, X10 at both Omega; start classes (walkers seeded inside vs
              outside the irreducible basin): |z| <= 2.64 on the gate per ladder and Omega;
  mobility    P1-P3 on the Stage 2 window and P4 over pilot + Stage 2, per ladder.
Diagnostics (not graded): errors at 4b, phase average, phase-reweighted basin occupation next to X17D's
classical-basin weights (not localization weights), Ward identities W1 and W2.

Usage: python analyze_stage2.py [--progress]
  --progress  error-only progress check (precision and mobility; no gate value, no trace value is printed or
              written), for the single allotment decision of design_gate.json measurement.2.
"""
from __future__ import annotations

import json
import os
import sys

sys.dont_write_bytecode = True

import numpy as np

import analysis as AN
import common as CM
import pt_analysis as PA
import verdicts

LADDERS = ('P_A', 'P_C')
OMEGA_KEYS = ('4.2', '8')


def stage2_info(lad):
    info = CM.ladder_info(lad, phases=('measure', 'prod'))
    prod = PA.load_phase(info['rdir'], 'prod')
    s2 = int(prod['sweeps'][0])
    info['s2'] = s2
    info['prod_cpu'] = PA.cpu_of(prod)
    info['prod_sweeps'] = int(len(prod['sweeps']))
    return info


def start_class_weights(info, k, inside):
    """1 for measurements at slot k made on walkers whose frozen seed partition is (inside) or is not the
    irreducible one."""
    mw = info['data']['m_walker'][:, k]
    seeded_irr = np.array([info['seed_parts'][int(w)] == info['irr'] for w in mw])
    return (seeded_irr if inside else ~seeded_irr).astype(float)


def block_ladder(info, k, est):
    """Errors at b, 2b and 4b for X3 and X10 (stability as blocks lengthen; diagnostic)."""
    ser = PA.slot_series(info['data'], k, info['s2'])
    b = est['block']
    out = {}
    for o in ('X3', 'X10', 'gate'):
        row = {}
        for mult in (1, 2, 4):
            if ser.shape[1] // (mult * b) >= 5:
                row[str(mult)] = AN.blocked_jackknife(ser, PA.FUNCS[o], mult * b)['error']
            else:
                row[str(mult)] = None
        out[o] = row
    return out


def per_ladder(lad):
    info = stage2_info(lad)
    K = info['K']
    s2 = info['s2']
    mob = CM.mobility(info, s2, window_start=s2)
    trt = mob['per_walker_round_trip_time']
    est, blocks, starts, occ, wrd = {}, {}, {}, {}, {}
    for name, k in (('4.2', 0), ('8', K - 1)):
        e = CM.slot_estimate(info, k, s2, trt)
        est[name] = e
        blocks[name] = block_ladder(info, k, e)
        st = {}
        for cls, inside in (('inside', True), ('outside', False)):
            w = start_class_weights(info, k, inside)
            st[cls] = CM.slot_estimate(info, k, s2, trt, w)
            st[cls + '_n'] = int(w[info['data']['m_sweep'] >= s2].sum())
        st['z_gate'] = PA.zscore(st['inside']['gate']['value'], st['inside']['gate']['error'],
                                 st['outside']['gate']['value'], st['outside']['gate']['error'])
        starts[name] = st
        occ[name] = CM.occupation(info, k, s2)
        om = info['omegas'][k]
        wrd[name] = CM.ward(info, k, s2, info['L']['N'], om)
    return info, {
        'kind': info['L']['kind'], 'omegas': info['omegas'], 'K': K, 'stage2_first_sweep': s2,
        'stage2_sweeps': info['prod_sweeps'], 'stage2_mc_cpu_seconds': info['prod_cpu'],
        'mobility': mob, 'estimates': est, 'block_ladder': blocks, 'start_classes': starts,
        'occupation': occ, 'ward': wrd,
    }


def progress():
    """Error-only check: relative errors of the combined X3 and X10 and mobility; no values."""
    out = {lad: per_ladder(lad)[1] for lad in LADDERS}
    rel = {}
    for name in OMEGA_KEYS:
        for o in ('X3', 'X10'):
            errs = [out[lad]['estimates'][name][o]['error'] / abs(out[lad]['estimates'][name][o]['value']) for lad in LADDERS]
            rel[f'{o}@{name}'] = float(1.0 / np.sqrt(sum(1.0 / x ** 2 for x in errs)))
    mob = {lad: {k: v for k, v in out[lad]['mobility'].items() if k in ('min_edge_acc', 'n_round_trips', 'basin_walkers',
                                                                     'basin_changes', 'arrivals')} for lad in LADDERS}
    return {'relative_error_estimate': rel, 'mobility': mob}


def run():
    c0 = CM.cpu()
    d = CM.design()
    tgt = d['targets']['su4_gate']
    lads = {}
    for lad in LADDERS:
        _, lads[lad] = per_ladder(lad)
    comb = {}
    for name in OMEGA_KEYS:
        comb[name] = {}
        for o in ('gate', 'X3', 'X10', 'cos'):
            comb[name][o] = PA.combine([(lads[l]['estimates'][name][o]['value'], lads[l]['estimates'][name][o]['error'])
                                        for l in LADDERS])
    z_gate = {name: (comb[name]['gate']['value'] - float(tgt[name])) / comb[name]['gate']['error'] for name in OMEGA_KEYS}
    rel_err = {f'{o}@{name}': comb[name][o]['error'] / abs(comb[name][o]['value']) for name in OMEGA_KEYS for o in ('X3', 'X10')}
    z_lad = {}
    for name in OMEGA_KEYS:
        for o in ('gate', 'X3', 'X10'):
            a, b = (lads[l]['estimates'][name][o] for l in LADDERS)
            z_lad[f'{o}@{name}'] = PA.zscore(a['value'], a['error'], b['value'], b['error'])
    z_st = {f'{l}@{name}': lads[l]['start_classes'][name]['z_gate'] for l in LADDERS for name in OMEGA_KEYS}
    m = {'z_gate': z_gate, 'rel_err': rel_err, 'z_ladders': list(z_lad.values()), 'z_starts': list(z_st.values()),
         'mobility': {'A': lads['P_A']['mobility'], 'C': lads['P_C']['mobility']}}
    g = verdicts.grade_2(m)
    v = verdicts.verdict_2(g)
    x17 = {'4.2': d['targets']['x17d']['SU(4) Omega=4.2']['sector_weights'],
           '8': d['targets']['x17d']['SU(4) Omega=8.0']['sector_weights']}
    out = {
        'targets': tgt, 'ladders': lads, 'combined': comb, 'z_gate': z_gate, 'relative_errors': rel_err,
        'z_ladders': z_lad, 'z_start_classes': z_st, 'grades': g, 'verdict': v,
        'x17d_classical_basin_weights': x17,
        'note_occupation': 'phase-reweighted gradient-flow basin occupation; X17D weights are classical-basin '
                           'saddle weights, not localization weights, and are shown for orientation only',
    }
    CM.write_json(os.path.join(CM.HERE, 'results', 'stage2.json'), out)
    CM.ledger('2:analysis', CM.cpu() - c0, 'analyze_stage2')
    print(json.dumps(CM.clean({'verdict': v, 'grades': g, 'z_gate': z_gate, 'rel_err': rel_err, 'z_ladders': z_lad,
                               'z_starts': z_st}), indent=1))


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == '--progress':
        c0 = CM.cpu()
        p = progress()
        CM.ledger('2:progress', CM.cpu() - c0, 'analyze_stage2 --progress')
        print(json.dumps(CM.clean(p), indent=1))
    else:
        run()
