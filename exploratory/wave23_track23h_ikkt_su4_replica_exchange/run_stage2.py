"""Stage 2 runner (design_gate.json measurement.2; runs only after PILOT-PASS with ladder.json committed).

Allotment: per ladder A = min(R/2, 1.5 x c*), R = Stage 2 room (30 h - 1a - 1b - analysis reserve, minus Stage 2
CPU already spent) shared out with the pilot's label fraction, c* = the pilot-projected MC CPU per ladder for a
combined 3.2% on all four traces (pilot.json projection). Chunks alternate between the two ladders. After the
allotment: labels, then one error-only progress check (analyze_stage2.py --progress: relative errors and mobility,
no gate or trace values). If any relative error is above 4%, one extension runs to the cap (alternating, keeping
room for labels and the final analysis), then labels. The gate is evaluated once, by analyze_stage2.py at the end.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

sys.dont_write_bytecode = True

import driver as DR

HERE = DR.HERE
LADDERS = ('P_A', 'P_C')


def py(*args):
    r = subprocess.run([DR.PY, '-B', *args], cwd=HERE, env=DR.ENV, capture_output=True, text=True)
    print(r.stdout.strip(), flush=True)
    if r.returncode != 0:
        print(r.stderr, flush=True)
        raise SystemExit(f'failed: {args}')
    return r.stdout


def room(lab_frac):
    """Stage 2 MC CPU still available, after keeping the label share and 600 s for the final analysis."""
    r = DR.stage_cap_seconds('2') - DR.spent('2') - 600.0
    return max(0.0, r / (1.0 + lab_frac))


def alternate(targets, used):
    """Alternate chunks of at most CHUNK_CPU between the ladders until each reaches its target or the cap."""
    while True:
        progressed = False
        for lad in LADDERS:
            left = targets[lad] - used[lad]
            if left < 60:
                continue
            got = DR.prod_chunk(lad, min(DR.CHUNK_CPU, left))
            used[lad] += got
            progressed = progressed or got > 0
        if not progressed:
            return used


def main():
    with open(os.path.join(HERE, 'pilot.json')) as f:
        pilot = json.load(f)
    if pilot['verdict'] != 'PILOT-PASS':
        raise SystemExit('pilot did not pass; Stage 2 does not run')
    if not os.path.exists(os.path.join(HERE, 'ladder.json')):
        raise SystemExit('ladder.json must be frozen and committed first')
    proj = pilot['projection']
    lab_frac = float(proj['label_fraction'])
    c_star = max(proj['per_ladder_cpu_seconds_needed'].values())
    R = room(lab_frac)
    A = min(R / 2.0, 1.5 * c_star)
    used = {lad: 0.0 for lad in LADDERS}
    print(json.dumps({'allotment_per_ladder_cpu_seconds': A, 'room': R, 'c_star': c_star}), flush=True)
    alternate({lad: A for lad in LADDERS}, used)
    for lad in LADDERS:
        DR.labels(lad, 'prod')
    out = py('analyze_stage2.py', '--progress')
    rel = json.loads(out[out.index('{'):])['relative_error_estimate']
    short = any(v > 0.04 for v in rel.values())
    print(json.dumps({'progress_relative_errors': rel, 'extend': short}), flush=True)
    if short:
        R2 = room(lab_frac)
        alternate({lad: used[lad] + R2 / 2.0 for lad in LADDERS}, used)
        for lad in LADDERS:
            DR.labels(lad, 'prod')
    py('analyze_stage2.py')


if __name__ == '__main__':
    main()
