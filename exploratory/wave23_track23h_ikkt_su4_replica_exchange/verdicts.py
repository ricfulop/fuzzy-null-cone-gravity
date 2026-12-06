"""Verdict code for Track 23H (erratum 51): numbers -> per-item grades -> verdicts.

Every verdict in results.json, pilot.json and wave24_handoff.json is produced by the functions below from
per-item grades ('PASS' or 'FAIL'); grades are produced by the grade_* functions from measured numbers and the
thresholds frozen in design_gate.json (THRESH, mirrored there and checked by the tests). No verdict string is
ever written by hand. test_track23h.py flips single grades and checks that the verdicts flip, and feeds
synthetic numbers that reach every verdict class (reachability, erratum 33).
"""
from __future__ import annotations

THRESH = {
    # Stage 1a (M1 for SU(3))
    'rt_min': 4,                 # full round trips in the ladder
    'sector_rt_min': 2,          # round trips that carried a non-(3) basin label
    'sector_rt_walkers_min': 2,  # ... by at least this many distinct walkers
    'outside_n_min': 200,        # outside-arrived Omega = 8 measurements
    'outside_gate_err_max': 0.15,
    'z_gate_1a': 2.0,            # gate within 2 sigma (brief)
    'z_traces_1a': 2.24,         # traces consistent with erratum 52
    # controls
    'z_pc': 2.0,                 # positive control, each of gate, X3, X10 and the localization target
    'nc1_correct_max': 1e-7,     # exact detailed-balance residual of the correct swap
    'nc1_bad_min': 1e-3,         # ... of the mis-specified swap must exceed this
    'nc2_z': 4.0,                # swap fluctuation-theorem statistic, |T/sigma_T|
    # kernel checks
    'force_rel_max': 1e-6, 'cross_impl_max': 1e-9, 'reversibility_max': 1e-9, 'reflection_max': 1e-9,
    # pilot (X18D criteria)
    'swap_acc_min': 0.15,        # every edge, strictly above
    'pilot_rt_min': 4,           # per ladder
    'basin_walkers_min': 2,      # walkers with a basin change at the mobile end, per ladder
    'basin_changes_min': 4,      # total basin changes at the mobile end, per ladder
    'arrivals_min': 2,           # outside-seeded walkers arriving at the top with the irreducible label
    'projection_safety': 1.25,   # projected combined error must reach 4% / 1.25
    # Stage 2
    'z_gate_2': 2.24,            # per target, about 5% family-wise for two targets
    'rel_err_max': 0.04,
    'z_agree': 2.64,             # ladder and start-class agreement (Bonferroni 5% over 6 comparisons)
}


def _pf(ok):
    return 'PASS' if ok else 'FAIL'


# ------------------------------------------------------------------------------------------------- Stage 1a

def grade_1a(m):
    """m: n_round_trips, n_sector_rt, n_sector_rt_walkers, outside_n, outside_gate_err, z_gate, z_X3, z_X10."""
    t = THRESH
    return {
        'R1_round_trips': _pf(m['n_round_trips'] >= t['rt_min']),
        'R2_sector_round_trips': _pf(m['n_sector_rt'] >= t['sector_rt_min'] and m['n_sector_rt_walkers'] >= t['sector_rt_walkers_min']),
        'R3_outside_sample': _pf(m['outside_n'] >= t['outside_n_min'] and m['outside_gate_err'] <= t['outside_gate_err_max']),
        'G_gate': _pf(abs(m['z_gate']) <= t['z_gate_1a']),
        'G_X3': _pf(abs(m['z_X3']) <= t['z_traces_1a']),
        'G_X10': _pf(abs(m['z_X10']) <= t['z_traces_1a']),
    }


def verdict_1a(g):
    if any(g[k] != 'PASS' for k in ('R1_round_trips', 'R2_sector_round_trips', 'R3_outside_sample')):
        return 'M1(SU(3)) OPEN'
    if all(g[k] == 'PASS' for k in ('G_gate', 'G_X3', 'G_X10')):
        return 'M1(SU(3)) RESOLVED'
    return 'M1(SU(3)) REFUTED'


# ------------------------------------------------------------------------------------------------- controls

def grade_controls(m):
    """m: pc_z (dict gate/X3/X10/target -> z), nc1_correct, nc1_bad, nc2_correct_maxz, nc2_bad_maxz."""
    t = THRESH
    g = {f'PC_{k}': _pf(abs(v) <= t['z_pc']) for k, v in m['pc_z'].items()}
    g['NC1_correct_passes'] = _pf(m['nc1_correct'] <= t['nc1_correct_max'])
    g['NC1_bad_detected'] = _pf(m['nc1_bad'] >= t['nc1_bad_min'])
    g['NC2_correct_passes'] = _pf(m['nc2_correct_maxz'] <= t['nc2_z'])
    g['NC2_bad_detected'] = _pf(m['nc2_bad_maxz'] > t['nc2_z'])
    return g


def verdict_controls(g):
    pc = all(v == 'PASS' for k, v in g.items() if k.startswith('PC_'))
    nc = all(g[k] == 'PASS' for k in ('NC1_correct_passes', 'NC1_bad_detected', 'NC2_correct_passes', 'NC2_bad_detected'))
    return {'positive': 'REPRODUCED' if pc else 'NOT-REPRODUCED', 'negative': 'DETECTED' if nc else 'NOT-DETECTED'}


# ------------------------------------------------------------------------------------------------- kernels

def grade_kernels(mx):
    t = THRESH
    return {
        'K_force': _pf(max(mx['force_rel_err_A'], mx['force_rel_err_C']) <= t['force_rel_max']),
        'K_cross': _pf(max(mx['SB_abs_diff_A_C'], mx['logpf_abs_diff_householder_parlett'], mx['logpf_abs_diff_lu_parlett'],
                           mx['phase_abs_diff_A_C']) <= t['cross_impl_max']),
        'K_reversible': _pf(max(mx['reversibility_A'], mx['reversibility_C']) <= t['reversibility_max']),
        'K_reflection': _pf(mx['reflection_conj_err'] <= t['reflection_max']),
    }


# ------------------------------------------------------------------------------------------------- pilot

def grade_ladder_mobility(m, tag):
    """m: min_edge_acc, n_round_trips, basin_walkers, basin_changes, arrivals (one ladder)."""
    t = THRESH
    return {
        f'P1_swap_{tag}': _pf(m['min_edge_acc'] > t['swap_acc_min']),
        f'P2_round_trips_{tag}': _pf(m['n_round_trips'] >= t['pilot_rt_min']),
        f'P3_basin_changes_{tag}': _pf(m['basin_walkers'] >= t['basin_walkers_min'] and m['basin_changes'] >= t['basin_changes_min']),
        f'P4_arrivals_{tag}': _pf(m['arrivals'] >= t['arrivals_min']),
    }


def grade_pilot(kernel_grades, control_verdicts, mob, projection):
    """mob: {tag: mobility metrics}; projection: required_core_hours, available_core_hours."""
    g = dict(kernel_grades)
    g['P0_controls'] = _pf(control_verdicts['positive'] == 'REPRODUCED' and control_verdicts['negative'] == 'DETECTED')
    for tag, m in mob.items():
        g.update(grade_ladder_mobility(m, tag))
    g['P5_projection'] = _pf(projection['required_core_hours'] <= projection['available_core_hours'])
    return g


def verdict_pilot(g):
    return 'PILOT-PASS' if all(v == 'PASS' for v in g.values()) else 'PILOT-STOP'


# ------------------------------------------------------------------------------------------------- Stage 2

def grade_2(m):
    """m: z_gate {'4.2','8'}, rel_err {(obs, omega): value}, z_ladders [..], z_starts [..], mobility {tag: metrics}."""
    t = THRESH
    g = {
        'G_4.2': _pf(abs(m['z_gate']['4.2']) <= t['z_gate_2']),
        'G_8': _pf(abs(m['z_gate']['8']) <= t['z_gate_2']),
        'Precision': _pf(all(v <= t['rel_err_max'] for v in m['rel_err'].values())),
        'Agree_ladders': _pf(all(abs(z) <= t['z_agree'] for z in m['z_ladders'])),
        'Agree_starts': _pf(all(abs(z) <= t['z_agree'] for z in m['z_starts'])),
    }
    mob_ok = True
    for tag, mm in m['mobility'].items():
        gm = grade_ladder_mobility(mm, tag)
        mob_ok = mob_ok and all(v == 'PASS' for v in gm.values())
    g['Mobility'] = _pf(mob_ok)
    return g


def verdict_2(g):
    gates = g['G_4.2'] == 'PASS' and g['G_8'] == 'PASS'
    if not gates and g['Mobility'] == 'PASS':
        return 'FAIL'
    if gates and all(g[k] == 'PASS' for k in ('Precision', 'Agree_ladders', 'Agree_starts', 'Mobility')):
        return 'PASS'
    return 'HOLD'


# ------------------------------------------------------------------------------------------------- route

def route(v1a, g1a, vpilot, v2):
    """Route recommendation for the polarized IKKT Monte Carlo route (the orchestrator decides)."""
    if v2 == 'FAIL':
        return 'KILL'
    if v1a == 'M1(SU(3)) REFUTED' and g1a.get('G_gate') == 'FAIL':
        return 'KILL'
    if v2 == 'PASS' and v1a == 'M1(SU(3)) RESOLVED' and vpilot == 'PILOT-PASS':
        return 'PASS'
    return 'HOLD'
