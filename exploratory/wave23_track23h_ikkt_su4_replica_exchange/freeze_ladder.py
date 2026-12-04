"""Write ladder.json (Task 0: the final SU(4) ladders, frozen before any Stage 2 measurement).

Runs after the pilot, whatever its verdict. Records, per ladder, the final rungs, frozen HMC step sizes and
trajectory lengths from the warm-up (runs/<ladder>/final_ladder.json), the pilot checkpoint a Stage 2 would continue
from, the pilot verdict, and the sha256 of pilot.json and design_gate.json. Stage 2 (run_stage2.py) refuses to start
without it, and also without PILOT-PASS; after PILOT-STOP the file is the frozen record a separately authorized
Stage 2 would start from.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys

sys.dont_write_bytecode = True

import common as CM

LADDERS = ('P_A', 'P_C')


def sha256(p):
    with open(p, 'rb') as f:
        return hashlib.sha256(f.read()).hexdigest()


def main():
    with open(os.path.join(CM.HERE, 'pilot.json')) as f:
        pl = json.load(f)
    out = {'frozen': True, 'stage': '2', 'pilot_verdict': pl['verdict'],
           'stage2_authorized_by_frozen_rule': pl['verdict'] == 'PILOT-PASS',
           'design_gate_sha256': sha256(os.path.join(CM.HERE, 'design_gate.json')),
           'pilot_sha256': sha256(os.path.join(CM.HERE, 'pilot.json')), 'ladders': {}}
    for lad in LADDERS:
        rdir = os.path.join(CM.RUNS, lad)
        with open(os.path.join(rdir, 'final_ladder.json')) as f:
            fin = json.load(f)
        with open(os.path.join(rdir, 'state_measure.json')) as f:
            st = json.load(f)
        if fin['omegas'] != pl['ladders'][lad]['omegas'] or st['omegas'] != fin['omegas']:
            raise SystemExit(f'{lad}: ladder mismatch between warm-up, pilot and checkpoint')
        out['ladders'][lad] = {'omegas': fin['omegas'], 'eps': fin['eps'], 'traj_len': fin['traj_len'],
                               'from_warmup_round': fin['from_round'], 'continue_from': f'runs/{lad}/state_measure.json',
                               'checkpoint_sweep': st['sweep'],
                               'checkpoint_sha256': sha256(os.path.join(rdir, 'state_measure.json'))}
    CM.write_json(os.path.join(CM.HERE, 'ladder.json'), out)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
