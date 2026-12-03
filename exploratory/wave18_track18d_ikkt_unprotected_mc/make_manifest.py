"""Write runs/manifest.json: every production, sector-start and SU(2)-validation run (decisions D24-D27).

The settings come from the pilots (pilots/, logs/pilot*_log.txt) and are frozen here before any
production data. Extension passes (D27) append runs with new seeds; existing entries never change.
Usage: python make_manifest.py [PASS] [SAMPLER:OMEGA ...]   (PASS = 1 writes the first pass; k > 1 appends
pass k extending those groups)
       python make_manifest.py k diag SAMPLER:OMEGA:START:NMEAS ...   (appends sector-start diagnostics)
"""
from __future__ import annotations

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PATH = os.path.join(HERE, 'runs', 'manifest.json')

# Frozen per-Omega settings (D25).
A_SET = {8.0: {'eps': 0.10, 'traj_len': 1.1, 'ntherm': 200, 'nmeas': 3000},
         4.2: {'eps': 0.09, 'traj_len': 2.1, 'ntherm': 500, 'nmeas': 8000},
         2.0: {'eps': 0.06, 'traj_len': 4.4, 'ntherm': 500, 'nmeas': 8000}}
B_SET = {8.0: {'delta': 0.08, 'ntherm': 500, 'nmeas': 3000, 'meas_every': 1},
         4.2: {'delta': 0.35, 'ntherm': 2000, 'nmeas': 7500, 'meas_every': 4},
         2.0: {'delta': 0.20, 'ntherm': 2000, 'nmeas': 7500, 'meas_every': 4}}
STARTS = {8.0: ('fs3',), 4.2: ('fs3', 'triv'), 2.0: ('triv', 'fs12')}       # production pools (D26)


def run_entry(sampler, N, Om, start, role, seed, tag, save_every, **over):
    if sampler == 'A':
        st = dict(A_SET[Om])
    else:
        st = dict(B_SET[Om])
    st.update(over)
    name = f"{tag}_{sampler.lower()}_N{N}_om{Om:g}_{start}_s{seed}".replace('.', 'p')
    return {'id': name, 'file': f'runs/{name}.npz', 'sampler': sampler, 'N': N, 'Omega': Om, 'start': start,
            'role': role, 'seed': seed, 'save_every': save_every, **st}


def first_pass():
    runs = []
    seed = 1000
    # SU(2) validation (D24)
    for Om in (2.0, 4.2):
        seed += 1
        runs.append(run_entry('A', 2, Om, 'triv', 'validation_su2', seed, 'v', 20, ntherm=200, nmeas=4000))
        seed += 1
        runs.append(run_entry('B', 2, Om, 'triv', 'validation_su2', seed, 'v', 20, ntherm=500, nmeas=2000))
    # Omega = 8: two production chains per sampler from (3); sector-start diagnostics from (1,2) and trivial
    for _ in range(2):
        for samp in ('A', 'B'):
            seed += 1
            runs.append(run_entry(samp, 3, 8.0, 'fs3', 'production', seed, 'p1', 10))
    for samp in ('A', 'B'):
        for start in ('fs12', 'triv'):
            seed += 1
            runs.append(run_entry(samp, 3, 8.0, start, 'sector_start', seed, 'd1', 5, ntherm=0))
    # Omega = 4.2 and 2: two chains per start type per sampler, interleaved A/B
    for Om in (4.2, 2.0):
        for rep in range(2):
            for start in STARTS[Om]:
                for samp in ('A', 'B'):
                    seed += 1
                    runs.append(run_entry(samp, 3, Om, start, 'production', seed, 'p1', 20))
    return runs


def extension_pass(k, prev, which):
    """which: list of (sampler, Omega) pairs to extend; same settings and start types, new seeds."""
    seed = max(r['seed'] for r in prev) + 1
    runs = []
    for samp, Om in which:
        for start in STARTS[Om]:
            for rep in range(2):
                runs.append(run_entry(samp, 3, Om, start, 'production', seed, f'p{k}', 20 if Om != 8.0 else 10))
                seed += 1
    return runs


def main(argv):
    k = int(argv[1]) if len(argv) > 1 else 1
    if k == 1:
        if os.path.exists(PATH):
            raise SystemExit('manifest exists; first pass is frozen')
        man = {'description': 'Track 18D runs; settings frozen from pilots before production (decisions D24-D27).',
               'passes': [{'pass': 1, 'extends': []}], 'runs': first_pass()}
    else:
        with open(PATH) as fh:
            man = json.load(fh)
        if len(argv) > 2 and argv[2] == 'diag':
            # SAMPLER:OMEGA:START:NMEAS sector-start diagnostics (no thermalization discarded)
            seed = max(r['seed'] for r in man['runs']) + 1
            specs = [a.split(':') for a in argv[3:]]
            man['passes'].append({'pass': k, 'diagnostics': argv[3:]})
            for s_, o_, st_, n_ in specs:
                man['runs'].append(run_entry(s_, 3, float(o_), st_, 'sector_start', seed, f'd{k}', 20, ntherm=0, nmeas=int(n_)))
                seed += 1
        else:
            which = [(a.split(':')[0], float(a.split(':')[1])) for a in argv[2:]]
            if not which:
                raise SystemExit('extension pass needs SAMPLER:OMEGA arguments')
            man['passes'].append({'pass': k, 'extends': [f'{s}:{o:g}' for s, o in which]})
            man['runs'] += extension_pass(k, man['runs'], which)
    os.makedirs(os.path.dirname(PATH), exist_ok=True)
    with open(PATH, 'w') as fh:
        json.dump(man, fh, indent=1, allow_nan=False)
    print(len(man['runs']), 'runs in manifest')


if __name__ == '__main__':
    main(sys.argv)
