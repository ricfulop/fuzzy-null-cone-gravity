"""Writes design_gate.json, the Task 0 freeze of Track 23H (committed before any Stage 1 measurement).

The thresholds are those of verdicts.THRESH (the verdict code reads them from there; the tests check that the
JSON mirrors them). Targets come from X17D's audited sector table (inputs/x17d_sector_table.tsv, commit 8cdf148).
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import sys

sys.dont_write_bytecode = True

import verdicts

HERE = os.path.dirname(os.path.abspath(__file__))


def x17d_targets():
    with open(os.path.join(HERE, 'inputs', 'x17d_sector_table.tsv')) as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    out = {}
    for N in ('3', '4'):
        for om in ('4.2', '8.0'):
            r = [x for x in rows if x['N'] == N and x['omega'] == om]
            Z = sum(float(x['z_audit']) for x in r)
            t = sum(float(x['z_audit']) * float(x['trphi2_audit']) for x in r) / Z
            out[f'SU({N}) Omega={om}'] = {'gate_target': t,
                                          'sector_weights': {x['sector']: float(x['z_audit']) / Z for x in r},
                                          'sector_trphi2': {x['sector']: float(x['trphi2_audit']) for x in r}}
    return out


def sha(path):
    with open(os.path.join(HERE, path), 'rb') as f:
        return hashlib.sha256(f.read()).hexdigest()


def build():
    X18D_LADDER = [4.2, 4.5, 4.8, 5.2, 5.7, 6.3, 7.0, 8.0]
    d = {
        'track': 'Wave 23 Track 23H', 'frozen': True, 'date': '2026-12-04',
        'scope': ('Polarized Euclidean IKKT (2411.18678 v2 Eq. 3.4), SU(3) and SU(4), replica exchange in Omega with '
                  'Pfaffian-phase reweighting. Not full-phase unpolarized IKKT, not dynamical (3+1)D emergence, not '
                  'evidence of gravitational consistency (errata 8, 20, 52). No Complex Langevin, no contour deformation.'),
        'inputs': {
            '18D': {'branch': 'research/wave18-track18d-ikkt-unprotected-mc-2026-12-03',
                    'commits': 'd84cc26..6d56f1291719e46f6a39fdf8567534863c80eb33',
                    'reused_verbatim': {f: sha(f) for f in ('ikkt_a.py', 'ikkt_b.py', 'analysis.py', 'npzclean.py')},
                    'reused_conventions': ['D01', 'D02', 'D03', 'D04', 'D05', 'D06', 'D07', 'D08', 'D10', 'D16', 'D17',
                                           'D19', 'D21', 'D28 (generalized to N = 4 in basins.py)'],
                    'reused_samplers': 'A (ikkt_a.HMC, unchanged) for ladder 1; B\'s model representation (ikkt_b.ModelB) '
                                       'under the new kernel C for ladder 2'},
            'X18D': {'commit': '800aa0442b12bd35f9edfc3cb715c09e730dd58f', 'use': 'data only (erratum 52 values, '
                     'ladder suggestion, pilot criteria); its sampler is neither imported nor copied'},
            'X17D': {'commit': '8cdf148', 'file': 'inputs/x17d_sector_table.tsv', 'sha256': sha('inputs/x17d_sector_table.tsv')},
        },
        'targets': {
            'x17d': x17d_targets(),
            'su4_gate': {'4.2': 10.7867059753, '8': 45.0},
            'su3_gate': {'4.2': 2.36040006537, '8': 17.9999999852},
            'erratum52': {'4.2': {'gate': [2.3509, 0.0828], 'X3': [4.0542, 0.0522], 'X10': [1.7032, 0.0310]},
                          '8': {'gate': [17.9770, 0.0299], 'X3': [18.2139, 0.0289], 'X10': [0.2361, 0.0017],
                                'status': 'conditional on the (3) sector'}},
        },
        'ladder': {
            'initial': {'su3': X18D_LADDER, 'su4': X18D_LADDER, 'source': 'X18D report, SU(4) design and budget'},
            'adaptation': {
                'when': 'warm-up rounds only (Stage 1a warm-up for SU(3); Stage 1b warm-up for SU(4)); never after',
                'statistics': 'second half of each round: per edge mu_e = max(0, -<r_e>), A_e = <min(1, e^r_e)>',
                'placement': 'thermodynamic length d_e = sqrt(mu_e); K = clip(ceil(Lambda/d*) + 1, K_min, K_max) rungs at '
                             'equal Lambda, endpoints 4.2 and 8 fixed, 3 decimals; d* = 2 erfcinv(0.40)',
                'stop': 'from round 1 on, if every A_e >= 0.25 the measured ladder is final; else adopt the proposal; '
                        'after J_max rounds the last proposal is final',
                'lower_anchor': 'Omega = 3.6 prepended only if the bottom slot Casimir marker never changes in a round '
                                '(4.2 fails to mix)',
                'step_size': 'eps <- eps exp(clip(2 (acc - acc*), -0.35, 0.35)), acc* = 0.88 (A), 0.85 (C); new rungs '
                             'interpolate log eps linearly in Omega; trajectory length 8.886/Omega (18D D08)',
                'code': 'adapt.py',
            },
            'warmup': {'1a': {'sweeps_per_round': 300, 'J_max': 4, 'K_min': 8, 'K_max': 14},
                       '1b': {'sweeps_per_round': 200, 'J_max': 4, 'K_min': 8, 'K_max': 16}},
            'freeze': 'ladder.json (SU(4) ladders, step sizes, seeds) is committed before any Stage 2 measurement',
        },
        'swap': {
            'rule': ('r = [S_k(X_k) + S_k+1(X_k+1)] - [S_k(X_k+1) + S_k+1(X_k)], the exact phase-quenched action '
                     'S = S_B - log|Pf M| at both adjacent Omega for both configurations; accept with min(1, e^r)'),
            'schedule': 'deterministic even/odd: at sweep t every edge (k, k+1) with k = t mod 2, after one HMC trajectory per slot',
            'reweighting': 'within each Omega slot, <O> = <O cos theta>/<cos theta>, theta measured at the slot Omega',
            'code': 'pt.swap_logratio',
        },
        'ladders': {
            'S1a_A': {'stage': '1a', 'kind': 'A', 'N': 3, 'initial_omegas': X18D_LADDER, 'eps0_omegas': [4.2, 8.0],
                      'eps0': [0.09, 0.10], 'seed': 23001, 'measure_every': 2, 'conf_every': 20,
                      'seed_cycle_from_top': [[1, 2], [3], [1, 1, 1]]},
            'P_A': {'stage': '1b', 'kind': 'A', 'N': 4, 'initial_omegas': X18D_LADDER, 'eps0_omegas': [4.2, 8.0],
                    'eps0': [0.072, 0.08], 'seed': 23101, 'measure_every': 2, 'conf_every': 20,
                    'seed_cycle_from_top': [[1, 3], [4], [2, 2], [1, 1, 2], [1, 1, 1, 1]]},
            'P_C': {'stage': '1b', 'kind': 'C', 'N': 4, 'initial_omegas': X18D_LADDER, 'eps0_omegas': [4.2, 8.0],
                    'eps0': [0.04, 0.045], 'seed': 23201, 'measure_every': 2, 'conf_every': 20,
                    'seed_cycle_from_top': [[2, 2], [1, 1, 1, 1], [4], [1, 3], [1, 1, 2]]},
        },
        'kernels': {
            'A': 'ladder 1: 18D sampler A unchanged (Omelyan 2MN HMC, random length in [0.5, 1.5] tau, |Pf| by scipy LU, '
                 'phase by Householder)',
            'C': 'ladder 2: sampler_c.py, new leapfrog HMC (fixed steps, eps jitter U(0.9, 1.1)) on 18D sampler B\'s '
                 'representation; force through the commutator tensor with numpy inv; |Pf| and phase by Parlett-Reid. '
                 'Shares no code with A. Sampler B\'s Gibbs kernel is not used (18D: 50-60x less efficient at 4.2).',
            'exact_checks': 'kernel_checks.py: forces vs finite differences, A vs C actions and Pfaffians, reversibility, '
                            'X10 reflection',
        },
        'measurement': {
            'every': 'every 2 sweeps, every slot, at the slot Omega; configurations stored every 20 sweeps (float32)',
            'observables': 'per matrix Tr X_I^2 (symmetrized X3, X10), Tr X3 X10, S4, S2, S3, log|Pf|, phase, '
                           't_m = 1/2 Tr(M^-1 M_mass), Casimir spectrum, g = dS_eff/dOmega',
            '1a': {'cpu_seconds': 3600, 'burn_sweeps': 300},
            '1b': {'cpu_seconds_per_ladder': 5000, 'burn_sweeps': 300},
            '2': {'continues': 'each ladder from its pilot checkpoint; only Stage 2 sweeps enter Stage 2 estimates',
                  'allotment': 'per ladder min(remaining/2, 1.5 x pilot-projected need for 3.2% on all four traces); '
                               'one error-only progress check (no gate value), one extension to the cap if precision is '
                               'short; the gate is evaluated once, at the end',
                  'interleave': 'chunks alternate between the two ladders'},
            'reseed': 'after warm-up, every ladder is re-seeded on its final ladder from its frozen partition cycle',
        },
        'basins': {'method': '18D D28 gradient flow (basins.py), Casimir templates for every partition of N, tol 0.05',
                   'mobile_end': 'slots 0 and 1 (the two lowest Omega)', 'note': 'classical basins are not localization weights (erratum 52)'},
        'error_method': {
            'per_ladder': ('delete-one-block jackknife on the slot series; block = max(50, 20 tau_int (Gamma method, S = 1.5, '
                           'gate/X3/X10), 3 per-walker round-trip times), capped at n/10; quoted = max(err(b), err(2b)) '
                           'when >= 5 blocks of 2b exist'),
            'combined': 'inverse variance over the two independent ladders, Birge-inflated if chi2/dof > 1',
            'ess': 'multichain ESS per observable = n / (2 tau_int) per ladder, summed over ladders',
            'code': 'pt_analysis.estimate, pt_analysis.combine',
        },
        'criteria': {
            'thresholds': dict(verdicts.THRESH),
            'stage1a': {
                'round_trips': 'full round trips (top -> bottom -> top) in the SU(3) ladder >= rt_min',
                'sector_round_trips': 'round trips carrying a non-(3) basin label (or a walker\'s first trip if seeded outside) '
                                      '>= sector_rt_min from >= sector_rt_walkers_min distinct walkers',
                'outside_arrived': 'Omega = 8 measurements of walkers after they arrived at the top slot, having been outside (3) '
                                   '(seeded or labelled) and then in the bottom slot; n >= outside_n_min, gate error <= outside_gate_err_max',
                'RESOLVED': 'round trips and sample hold, |z_gate| <= 2 vs 17.9999999852, |z| <= 2.24 vs erratum 52 for X3 and X10',
                'REFUTED': 'round trips and sample hold, and any of those three fails',
                'OPEN': 'otherwise (with the measured times)',
            },
            'controls': {
                'positive': 'Stage 1a bottom slot (Omega = 4.2): |z| <= 2 vs erratum 52 gate, X3, X10 and vs 2.36040006537',
                'negative': ('mis-specified swap (first action at Omega_mid) detected by NC1 (exact residual >= 1e-3) and NC2 '
                             '(max_e |T/sigma_T| > 4), with the correct swap passing both (NC1 <= 1e-7, NC2 <= 4)'),
            },
            'pilot': {
                'K': 'exact-kernel checks within thresholds',
                'P0': 'positive control REPRODUCED and negative control DETECTED (Stage 1a)',
                'P1': 'per ladder, every edge Rao-Blackwell swap acceptance > 0.15 (measurement window after burn)',
                'P2': 'per ladder, >= 4 full round trips',
                'P3': 'per ladder, >= 2 walkers with a gradient-flow basin change in the mobile end, >= 4 changes in total',
                'P4': 'per ladder, >= 2 walkers seeded outside (4) seen in the top slot with label (4) after visiting slot 0',
                'P5': ('projected Stage 2 CPU for a combined relative error <= 4%/1.25 on X3 and X10 at Omega = 4.2 and 8 '
                       '(errors scaled as 1/sqrt(CPU), equal split) <= remaining cap minus the analysis reserve'),
                'PILOT-PASS': 'every grade PASS', 'PILOT-STOP': 'any grade FAIL; Stage 2 does not run',
            },
            'stage2': {
                'gate': '|z| <= 2.24 at Omega = 4.2 (10.7867059753) and at Omega = 8 (45), combined over the two ladders',
                'precision': 'combined relative error <= 4% for X3 and X10 at both Omega, quoted errors max(b, 2b)',
                'agreement': 'ladders: |z| <= 2.64 on gate, X3, X10 at both Omega; start classes (seeded inside vs outside the '
                             'irreducible basin): |z| <= 2.64 on the gate per ladder and Omega',
                'mobility': 'P1-P3 on the Stage 2 window and P4 over pilot + Stage 2, per ladder',
                'PASS': 'gates, precision, agreement and mobility all PASS',
                'HOLD': 'gates pass but something else is short at the cap (or a gate fails without mobility)',
                'FAIL': 'a gate fails with mobility demonstrated; reported as a failure, conventions never tuned',
            },
            'route': ('PASS if Stage 2 PASS, M1 RESOLVED and PILOT-PASS; KILL if Stage 2 FAIL or M1 REFUTED with a failing '
                      'SU(3) Omega = 8 gate; HOLD otherwise. A recommendation only; the orchestrator decides.'),
            'verdict_code': 'verdicts.py (grade_* -> verdict_*), erratum 51',
        },
        'budget': {'total_cap_core_hours': 30.0, 'stage_cap_core_hours': {'1a': 1.5, '1b': 4.0},
                   'analysis_reserve_core_hours': 1.0, 'chunk_cpu_seconds': 1700, 'load_backoff_1min': 16.0,
                   'threads': 2, 'processes': 1, 'ledger': 'runs/ledger.jsonl (CPU seconds of every chunk and label job)',
                   'remote_dollars': 0},
        'storage': ('chains (npz) are hashed; kept in git only if their total stays below 50 MB, otherwise reproducible from '
                    'the fixed seeds and the chunk checkpoints (restart is bit-identical on the same stack)'),
    }
    return d


def main():
    d = build()
    with open(os.path.join(HERE, 'design_gate.json'), 'w') as f:
        json.dump(d, f, indent=1, allow_nan=False)
        f.write('\n')


if __name__ == '__main__':
    main()
