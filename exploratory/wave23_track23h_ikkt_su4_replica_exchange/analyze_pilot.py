"""Stage 1b analysis: the SU(4) pilot (criteria K, P0-P5 of design_gate.json) -> pilot.json.

Projection (P5): for each ladder L, observable O in {X3, X10} and Omega in {4.2, 8}, the quoted relative error
r_L measured on the pilot measurement window (sweeps >= burn) is scaled as 1/sqrt(CPU). With CPU c per ladder
(equal split), the combined error is (c sum_L 1/(r_L^2 C_L))^(-1/2), with C_L the MC CPU behind r_L. The required
production CPU is 2 c*, with c* the largest over (O, Omega) of the c that reaches 4%/1.25, plus the label cost
at the measured label CPU per sweep. P5 passes if that is at most the remaining cap minus the analysis reserve.
"""
from __future__ import annotations

import json
import os
import sys

sys.dont_write_bytecode = True

import common as CM
import pt_analysis as PA
import verdicts

LADDERS = ('P_A', 'P_C')


def label_cpu(rdir, phase):
    import glob
    tot = 0.0
    for fn in glob.glob(os.path.join(rdir, f'labels_{phase}_c*.json')):
        with open(fn) as f:
            tot += float(json.load(f)['cpu_seconds'])
    return tot


def ledger_spent(prefix=None):
    tot = 0.0
    with open(os.path.join(CM.RUNS, 'ledger.jsonl')) as f:
        for line in f:
            if line.strip():
                d = json.loads(line)
                if prefix is None or d['label'].startswith(prefix + ':'):
                    tot += float(d['cpu'])
    return tot


def run():
    c0 = CM.cpu()
    d = CM.design()
    burn = int(d['measurement']['1b']['burn_sweeps'])
    with open(os.path.join(CM.HERE, 'results', 'kernel_checks.json')) as f:
        kc = json.load(f)
    gk = verdicts.grade_kernels(kc['max'])
    with open(os.path.join(CM.HERE, 'results', 'stage1a.json')) as f:
        s1a = json.load(f)
    vctrl = s1a['controls']['verdicts']
    out = {'burn_sweeps': burn, 'ladders': {}}
    mob = {}
    for lad in LADDERS:
        info = CM.ladder_info(lad)
        data, K, om = info['data'], info['K'], info['omegas']
        m = CM.mobility(info, burn)
        mob[lad] = m
        trt = m['per_walker_round_trip_time']
        nsw = int(len(data['sweeps']))
        mc_cpu = PA.cpu_of(data)
        cps = mc_cpu / nsw
        lab_cps = label_cpu(info['rdir'], 'measure') / nsw
        used = int((data['sweeps'] >= burn).sum())
        est = {}
        for k, name in ((0, '4.2'), (K - 1, '8')):
            e = CM.slot_estimate(info, k, burn, trt)
            est[name] = e
        with open(os.path.join(info['rdir'], 'final_ladder.json')) as f:
            fin = json.load(f)
        warm = []
        j = 0
        while os.path.exists(os.path.join(info['rdir'], f'adapt_round{j}.json')):
            with open(os.path.join(info['rdir'], f'adapt_round{j}.json')) as f:
                r = json.load(f)
            warm.append({'round': j, 'omegas': r['stats']['omegas'], 'acc_rb': r['stats']['acc_rb'],
                         'mu': r['stats']['mu'], 'hmc_acc': r['stats']['hmc_acc'], 'next_omegas': r['next_omegas'],
                         'info': r['info']})
            j += 1
        out['ladders'][lad] = {
            'kind': info['L']['kind'], 'omegas': om, 'K': K, 'final_ladder': fin, 'warmup': warm,
            'n_sweeps': nsw, 'mc_cpu_seconds': mc_cpu, 'cpu_per_sweep': cps, 'label_cpu_per_sweep': lab_cps,
            'mobility': m, 'estimates': est, 'sweeps_used': used,
            'occupation': {'4.2': CM.occupation(info, 0, burn), '8': CM.occupation(info, K - 1, burn)},
            'cost_per_effective_draw': {name: {o: (used * cps) / max(1e-9, est[name]['ess'][o]) for o in ('gate', 'X3', 'X10')}
                                        for name in est},
        }
    # projection
    target = verdicts.THRESH['rel_err_max'] / verdicts.THRESH['projection_safety']
    need = 0.0
    detail = {}
    for name in ('4.2', '8'):
        for o in ('X3', 'X10'):
            s = 0.0
            for lad in LADDERS:
                L = out['ladders'][lad]
                e = L['estimates'][name][o]
                r = e['error'] / abs(e['value'])
                C_L = L['sweeps_used'] * L['cpu_per_sweep']
                s += 1.0 / (r * r * C_L)
            c = 1.0 / (target * target * s)
            detail[f'{o}@{name}'] = c
            need = max(need, c)
    lab_frac = max(out['ladders'][lad]['label_cpu_per_sweep'] / out['ladders'][lad]['cpu_per_sweep'] for lad in LADDERS)
    required = 2.0 * need * (1.0 + lab_frac) / 3600.0
    spent_total = ledger_spent() + (CM.cpu() - c0)
    available = float(d['budget']['total_cap_core_hours']) - spent_total / 3600.0 - float(d['budget']['analysis_reserve_core_hours'])
    proj = {'target_rel_err': target, 'per_ladder_cpu_seconds_needed': detail, 'label_fraction': lab_frac,
            'required_core_hours': required, 'available_core_hours': available, 'spent_core_hours': spent_total / 3600.0}
    g = verdicts.grade_pilot(gk, vctrl, {'A': mob['P_A'], 'C': mob['P_C']}, proj)
    v = verdicts.verdict_pilot(g)
    out.update({'kernel_checks_max': kc['max'], 'controls_from_stage1a': vctrl, 'projection': proj, 'grades': g, 'verdict': v,
                'stage_cpu_core_hours': {'1a': ledger_spent('1a') / 3600.0, '1b': ledger_spent('1b') / 3600.0}})
    CM.write_json(os.path.join(CM.HERE, 'pilot.json'), out)
    CM.ledger('1b:analysis', CM.cpu() - c0, 'analyze_pilot')
    print(json.dumps(CM.clean({'verdict': v, 'grades': g, 'projection': proj,
                               'mobility': {k: {kk: vv for kk, vv in m.items() if kk not in ('basin_change_examples',)}
                                            for k, m in mob.items()}}), indent=1))


if __name__ == '__main__':
    run()
