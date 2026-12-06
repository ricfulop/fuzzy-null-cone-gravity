"""Subprocess harness: probe Track 24H's verdict.py and pilot grade wiring.

Run as `python -I -B harness_verdict.py <24H folder> <out.json>` inside a
git-archive extraction of 76e0353 that carries read-only git metadata.
"""

import hashlib
import json
import sys

FIXTURES = '3e1ac64771acd03cf49c6bcb2cefd7553392606a'
TRACK_DIR = 'exploratory/wave24_track24h_link1_l1g_pilot_and_c5_contract'


def main(folder, out_path):
    sys.path.insert(0, folder)
    import verdict                                    # 24H code, separate process
    from exact import load
    from pilot import controls

    certified = dict.fromkeys(verdict.DEFINITION['grades'], 'CERTIFIED')
    refs = {}
    for role in verdict.ARTIFACTS:
        path = f'{TRACK_DIR}/fixtures/{role}.json'
        blob = verdict.committed_bytes(FIXTURES, path)
        refs[role] = {'commit': FIXTURES, 'path': path, 'sha256': hashlib.sha256(blob).hexdigest()}
    out = {
        'production_with_fixture_refs': verdict.link1(certified, refs, 'synthetic-only'),
        'production_grades_only': verdict.link1(certified),
        'test_approval_reaches_pass': verdict._link1(certified, refs, 'synthetic-only', refs,
                                                     verdict.committed_bytes),
        'wrong_contract': verdict._link1(certified, refs, 'other', refs, verdict.committed_bytes),
        'approved_registry_size': len(verdict.APPROVED_LINK1_ARTIFACTS),
        'roles': sorted(verdict.ARTIFACTS),
    }
    essential = {}
    for role in verdict.ARTIFACTS:
        partial = {k: v for k, v in refs.items() if k != role}
        essential[role] = verdict._link1(certified, partial, 'synthetic-only', refs, verdict.committed_bytes)
    out['drop_one_role'] = essential
    flips = {}
    for grade in verdict.DEFINITION['grades']:
        for value in ('CONDITIONAL', 'OBSTRUCTED'):
            flips[f'{grade}={value}'] = verdict._link1(dict(certified, **{grade: value}), refs, 'synthetic-only',
                                                       refs, verdict.committed_bytes)
    out['grade_flips'] = flips
    saved = verdict.ARTIFACTS
    try:
        verdict.ARTIFACTS = {}
        out['empty_definition_roles_grades_only'] = verdict.link1(certified)
        out['empty_definition_roles_with_contract'] = verdict.link1(certified, {}, 'any-contract')
    finally:
        verdict.ARTIFACTS = saved

    # pilot wiring: is a rank PASS reachable from the production run()?
    original = controls.poles
    try:
        controls.poles = lambda q: dict(original(q), a3_contour='1')
        stage = controls.run(load('wilson_box_widths.json'), load('replay_results.json'), load('design_gate.json'))
        out['rank_grade_when_determinant_nonzero'] = stage['grades']['rank']
        out['determinant_when_patched'] = stage['rank']['determinant']
        out['pilot_label_when_determinant_nonzero'] = verdict.pilot(stage['grades'], {})
    finally:
        controls.poles = original
    stage = controls.run(load('wilson_box_widths.json'), load('replay_results.json'), load('design_gate.json'))
    out['pilot_label_production'] = verdict.pilot(stage['grades'], {'support': 'NOT_RUN', 'enclosures': 'NOT_RUN'})
    out['literal_stage1_grades'] = {k: v for k, v in stage['grades'].items()}
    out['interface_grade_all_pass'] = verdict.interface_grade(dict.fromkeys(verdict.C5, 'PASS'))
    with open(out_path, 'w', encoding='utf-8') as stream:
        json.dump(out, stream, indent=1, sort_keys=True, allow_nan=False)


if __name__ == '__main__':
    main(*sys.argv[1:3])
