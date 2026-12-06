"""Stage 1a analysis: SU(3) start-independence at Omega = 8 (M1), positive and negative controls.

Reads runs/S1a_A (measure phase + labels), writes results/stage1a.json. Grades and verdicts come from verdicts.py.
"""
from __future__ import annotations

import json
import os
import sys

sys.dont_write_bytecode = True

import numpy as np

import common as CM
import controls
import pt_analysis as PA
import verdicts

LAD = 'S1a_A'


def run():
    c0 = CM.cpu()
    d = CM.design()
    burn = int(d['measurement']['1a']['burn_sweeps'])
    info = CM.ladder_info(LAD)
    data, K, om = info['data'], info['K'], info['omegas']
    sw = data['sweeps']
    mob = CM.mobility(info, burn)
    trt = mob['per_walker_round_trip_time']
    hist = PA.walker_label_history(data['c_sweep'], data['c_walker'], info['labels'])
    flag = PA.outside_flag_times(hist, info['seed_parts'], info['seed_slot'], info['irr'], info['valid'], K)
    arrive = PA.arrival_after_flag(data['walker_at'], sw, flag, K)
    # outside-arrived weights for the top slot
    mw = data['m_walker'][:, K - 1]
    msw = data['m_sweep']
    wgt = np.array([1.0 if (int(w) in arrive and s >= arrive[int(w)]) else 0.0 for w, s in zip(mw, msw)])
    wgt[msw < burn] = 0.0
    out_est = CM.slot_estimate(info, K - 1, burn, trt, wgt)
    out_n = int(wgt.sum())
    top_all = CM.slot_estimate(info, K - 1, burn, trt)
    bottom = CM.slot_estimate(info, 0, burn, trt)
    srt = PA.sector_round_trips(data['walker_at'], sw, hist, info['irr'], info['valid'], info['seed_parts'],
                                info['seed_slot'], K)
    n_srt = int(sum(len(v) for v in srt.values()))
    n_srt_w = int(sum(1 for v in srt.values() if v))
    e52 = d['targets']['erratum52']
    t8 = d['targets']['su3_gate']['8']
    m1a = {
        'n_round_trips': mob['n_round_trips'], 'n_sector_rt': n_srt, 'n_sector_rt_walkers': n_srt_w,
        'outside_n': out_n, 'outside_gate_err': out_est['gate']['error'],
        'z_gate': (out_est['gate']['value'] - t8) / out_est['gate']['error'],
        'z_X3': PA.zscore(out_est['X3']['value'], out_est['X3']['error'], *e52['8']['X3']),
        'z_X10': PA.zscore(out_est['X10']['value'], out_est['X10']['error'], *e52['8']['X10']),
    }
    g1a = verdicts.grade_1a(m1a)
    v1a = verdicts.verdict_1a(g1a)
    # controls
    pcz = controls.positive_control(bottom, e52['4.2'], d['targets']['su3_gate']['4.2'])
    n1 = controls.nc1(data, 'A', 3, om, pairs_per_edge=12, seed=1)
    n2 = controls.nc2(data, burn)
    mc = {'pc_z': pcz, 'nc1_correct': n1['max_residual_correct'], 'nc1_bad': n1['max_residual_bad'],
          'nc2_correct_maxz': n2['max_abs_z_correct'], 'nc2_bad_maxz': n2['max_abs_z_bad']}
    gc = verdicts.grade_controls(mc)
    vc = verdicts.verdict_controls(gc)
    res = {
        'ladder': LAD, 'omegas': om, 'K': K, 'burn_sweeps': burn, 'n_sweeps': int(len(sw)),
        'mc_cpu_seconds': PA.cpu_of(data), 'mobility': mob,
        'walker_seed_parts': info['seed_parts'], 'outside_flag_sweep': {str(k): v for k, v in flag.items()},
        'outside_arrival_sweep': {str(k): v for k, v in arrive.items()},
        'sector_round_trips': {str(k): v for k, v in srt.items()},
        'omega8_outside_arrived': out_est, 'omega8_outside_n': out_n, 'omega8_all': top_all,
        'omega42': bottom,
        'occupation_top': CM.occupation(info, K - 1, burn), 'occupation_bottom': CM.occupation(info, 0, burn),
        'ward_top': CM.ward(info, K - 1, burn, 3, om[-1]), 'ward_bottom': CM.ward(info, 0, burn, 3, om[0]),
        'metrics_1a': m1a, 'grades_1a': g1a, 'verdict_1a': v1a,
        'controls': {'positive_z': pcz, 'nc1': {k: v for k, v in n1.items() if k != 'rows'},
                     'nc1_rows': n1['rows'][:40], 'nc2': n2, 'metrics': mc, 'grades': gc, 'verdicts': vc},
    }
    os.makedirs(os.path.join(CM.HERE, 'results'), exist_ok=True)
    CM.write_json(os.path.join(CM.HERE, 'results', 'stage1a.json'), res)
    CM.ledger('1a:analysis', CM.cpu() - c0, 'analyze_1a')
    print(json.dumps(CM.clean({'verdict_1a': v1a, 'grades': g1a, 'controls': vc, 'gc': gc, 'm1a': m1a, 'pc_z': pcz}), indent=1))


if __name__ == '__main__':
    run()
