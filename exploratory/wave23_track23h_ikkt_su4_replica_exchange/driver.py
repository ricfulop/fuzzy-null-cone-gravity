"""Sequential stage driver for the Track 23H ladders (one compute process at a time).

    python driver.py warmup LADDER              warm-up rounds with the frozen adaptation rule (adapt.py)
    python driver.py measure LADDER CPU_S       measurement phase on the final ladder, re-seeded per design
    python driver.py prod LADDER CPU_S          Stage 2 production, continuing the measurement checkpoint
    python driver.py labels LADDER PHASE        gradient-flow labels of a phase

LADDER is a key of design_gate.json['ladders']. Every chunk is a separate `python pt.py` process limited to
CHUNK_CPU CPU seconds (<= 30 core-minutes); each chunk and each label job appends its CPU seconds to
runs/ledger.jsonl, and the driver refuses to start a chunk once the stage's CPU cap would be passed. The
driver waits while the 1-minute load average exceeds 16.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time

sys.dont_write_bytecode = True

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, 'runs')
LEDGER = os.path.join(RUNS, 'ledger.jsonl')
CHUNK_CPU = 1700.0
PY = sys.executable
ENV = dict(os.environ, OMP_NUM_THREADS='2', OPENBLAS_NUM_THREADS='2', MKL_NUM_THREADS='2', TORCH_NUM_THREADS='4',
           ELAN_OFFLINE='1', PYTHONDONTWRITEBYTECODE='1')


def design():
    with open(os.path.join(HERE, 'design_gate.json')) as f:
        return json.load(f)


def spent(stage=None):
    """CPU seconds in the ledger, all stages or one stage (ledger labels start with '<stage>:')."""
    tot = 0.0
    if not os.path.exists(LEDGER):
        return 0.0
    with open(LEDGER) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            d = json.loads(line)
            if stage is None or d.get('label', '').startswith(stage + ':'):
                tot += float(d['cpu'])
    return tot


def wait_load():
    while os.getloadavg()[0] > 16.0:
        time.sleep(30)


def ledger_note(entry):
    os.makedirs(RUNS, exist_ok=True)
    with open(LEDGER, 'a') as f:
        f.write(json.dumps(entry) + '\n')


def run_chunks(state_path, out_dir, max_sweeps, cpu_allot, stage):
    """Run chunks until max_sweeps, cpu_allot (this call), the stage cap or the 30 core-hour total cap."""
    cap = stage_cap_seconds(stage)
    total = 3600.0 * float(design()['budget']['total_cap_core_hours'])
    used = 0.0
    while True:
        with open(state_path) as f:
            st = json.load(f)
        if st['sweep'] >= max_sweeps or used >= cpu_allot:
            return used
        room = min(cap - spent(stage), total - spent())
        if room < 30:
            print('cap reached', flush=True)
            return used
        lim = min(CHUNK_CPU, cpu_allot - used, room)
        if lim < 30:
            return used
        wait_load()
        before = spent()
        r = subprocess.run([PY, '-B', os.path.join(HERE, 'pt.py'), state_path, out_dir, str(lim), str(max_sweeps), LEDGER],
                           env=ENV, cwd=HERE, capture_output=True, text=True)
        if r.returncode != 0:
            print(r.stdout, r.stderr, flush=True)
            raise SystemExit('chunk failed')
        print(r.stdout.strip(), flush=True)
        used += spent() - before


def stage_cap_seconds(stage):
    d = design()
    if stage == '2':
        return 3600.0 * float(d['budget']['total_cap_core_hours']) - spent('1a') - spent('1b') \
            - 3600.0 * float(d['budget']['analysis_reserve_core_hours'])
    return 3600.0 * float(d['budget']['stage_cap_core_hours'][stage])


def warmup(lad):
    import adapt
    import pt
    import pt_analysis as PA
    d = design()
    L = d['ladders'][lad]
    W = d['ladder']['warmup'][L['stage']]
    rdir = os.path.join(RUNS, lad)
    os.makedirs(rdir, exist_ok=True)
    final_fn = os.path.join(rdir, 'final_ladder.json')
    om = list(L['initial_omegas'])
    eps = [float(np.interp(o, L['eps0_omegas'], L['eps0'])) for o in om]
    configs = None
    for j in range(W['J_max']):
        if os.path.exists(final_fn):
            return
        sp = os.path.join(rdir, f'state_warmup{j}.json')
        rec_fn = os.path.join(rdir, f'adapt_round{j}.json')
        if os.path.exists(rec_fn):
            rec = json.load(open(rec_fn))
            om, eps, configs = rec['next_omegas'], rec['next_eps'], rec['next_configs']
            continue
        if not os.path.exists(sp):
            parts = pt.seed_assignment(L['N'], len(om), L['seed_cycle_from_top'])
            st = pt.new_state(L['kind'], L['N'], om, eps, [8.886 / o for o in om], L['seed'] + 1000 * (j + 1), parts,
                              f'warmup{j}', L['measure_every'], L['conf_every'], shadow=False,
                              label=L['stage'] + ':' + lad)
            if configs is not None:
                st['configs'] = configs
            pt.save_json(sp, st)
        run_chunks(sp, rdir, W['sweeps_per_round'], 1e12, L['stage'])
        data = PA.load_phase(rdir, f'warmup{j}')
        stats = adapt.evaluate_round(data, L['kind'], L['N'], W['sweeps_per_round'])
        final, new_om, new_eps, info = adapt.decide(stats, j, L['kind'], W['K_min'], W['K_max'], W['J_max'])
        last = json.load(open(sp))
        nxt = adapt.map_configs(last['omegas'], last['configs'], new_om)
        rec = {'round': j, 'stats': stats, 'final': final, 'next_omegas': new_om, 'next_eps': new_eps, 'info': info,
               'next_configs': nxt}
        pt.save_json(rec_fn, rec)
        print(json.dumps({'round': j, 'acc_rb': [round(a, 3) for a in stats['acc_rb']], 'final': final,
                          'next_omegas': new_om, 'info': info['rule']}), flush=True)
        om, eps, configs = new_om, new_eps, nxt
        if final:
            pt.save_json(final_fn, {'omegas': new_om, 'eps': new_eps, 'traj_len': [8.886 / o for o in new_om],
                                    'from_round': j, 'rule': info['rule']})
            return


# CPU kept free inside a stage cap for the label jobs and the analysis that follow the measurement (T25)
POST_RESERVE = {'1a': 0.0, '1b': 900.0}


def measure_allotment(stage, cpu_s, n_left):
    """Frozen allotment cpu_s, reduced if needed to an equal share of what the stage cap leaves after
    POST_RESERVE, split over the n_left ladders of the stage still to be measured (this one included)."""
    room = stage_cap_seconds(stage) - spent(stage) - POST_RESERVE.get(stage, 0.0)
    return max(0.0, min(cpu_s, room / max(1, n_left)))


def measure(lad, cpu_s, n_left=1):
    import pt
    d = design()
    L = d['ladders'][lad]
    cpu_s = measure_allotment(L['stage'], cpu_s, n_left)
    print(json.dumps({'measure': lad, 'allotment_cpu_seconds': round(cpu_s, 1)}), flush=True)
    rdir = os.path.join(RUNS, lad)
    fin = json.load(open(os.path.join(rdir, 'final_ladder.json')))
    sp = os.path.join(rdir, 'state_measure.json')
    if not os.path.exists(sp):
        parts = pt.seed_assignment(L['N'], len(fin['omegas']), L['seed_cycle_from_top'])
        st = pt.new_state(L['kind'], L['N'], fin['omegas'], fin['eps'], fin['traj_len'], L['seed'], parts, 'measure',
                          L['measure_every'], L['conf_every'], shadow=True, label=L['stage'] + ':' + lad)
        pt.save_json(sp, st)
    run_chunks(sp, rdir, 10 ** 9, cpu_s, L['stage'])


def prod(lad, cpu_s):
    import pt
    rdir = os.path.join(RUNS, lad)
    sp = os.path.join(rdir, 'state_prod.json')
    if not os.path.exists(sp):
        st = json.load(open(os.path.join(rdir, 'state_measure.json')))
        st['phase'] = 'prod'
        st['chunk'] = 0
        st['shadow'] = False
        st['label'] = '2:' + lad
        pt.save_json(sp, st)
    return run_chunks(sp, rdir, 10 ** 9, cpu_s, '2')


def prod_chunk(lad, cpu_s):
    """Stage 2 production on one ladder for at most cpu_s CPU seconds (<= one chunk); returns the CPU used."""
    return prod(lad, min(cpu_s, CHUNK_CPU))


def labels(lad, phase):
    wait_load()
    stage = '2' if phase == 'prod' else design()['ladders'][lad]['stage']
    r = subprocess.run([PY, '-B', os.path.join(HERE, 'labels.py'), os.path.join(RUNS, lad), phase, LEDGER,
                        stage + ':labels:' + lad + ':' + phase],
                       env=ENV, cwd=HERE, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout, r.stderr, flush=True)
        raise SystemExit('labels failed')


def main(argv):
    cmd = argv[1]
    if cmd == 'warmup':
        warmup(argv[2])
    elif cmd == 'measure':
        measure(argv[2], float(argv[3]), int(argv[4]) if len(argv) > 4 else 1)
    elif cmd == 'prod':
        prod(argv[2], float(argv[3]))
    elif cmd == 'labels':
        labels(argv[2], argv[3])
    else:
        raise SystemExit('unknown command')


if __name__ == '__main__':
    main(sys.argv)
