"""Audit verdicts computed from probe grades (erratum 51): no verdict is typed by hand."""

H09_RULE = 'REFUTED if the matrix is not reproduced; CONFIRMED-SCOPED if an a3-linear functional exists inside the class; else CONFIRMED-GENERAL'


def h09(grades):
    if grades['matrix_reproduced'] != 'PASS':
        return 'REFUTED'
    if grades['linear_functional_in_class'] == 'FOUND':
        return 'CONFIRMED-SCOPED'
    return 'CONFIRMED-GENERAL'


def c5(grades):
    """READY on the slice iff replay, guards and reachability hold and no unreviewed input reaches PASS."""
    core = all(grades[k] == 'PASS' for k in ('replay', 'critical_guards', 'reachability', 'own_classifier_agrees'))
    if core and grades['unreviewed_pass'] == 0:
        return 'READY'
    return 'NOT-READY'


def c5_link3(grades, link1_verdict):
    return 'READY' if link1_verdict == 'LINK1-PASS' and c5(grades) == 'READY' else 'NOT-READY'


def pass_definition(grades):
    faithful = (grades['erratum60_elements_mapped'] == 'PASS' and grades['production_unreachable'] == 'PASS'
                and grades['fixtures_test_only'] == 'PASS')
    return 'FAITHFUL' if faithful else 'AMENDED'


def link1(grades):
    values = list(grades.values())
    if 'OBSTRUCTED' in values:
        return 'LINK1-FAIL'
    if all(v == 'CERTIFIED' for v in values):
        return 'LINK1-PASS'
    return 'LINK1-CONDITIONAL'


def link1_confirmation(own, track):
    return 'CONFIRMED' if own == track else 'AMENDED'


def next_computation(candidates):
    """Cheapest unblocked candidate whose positive outcome moves Link 1 and that sees a3 at tree level;
    otherwise the cheapest unblocked one that moves Link 1."""
    live = [c for c in candidates if not c['blocked'] and c['moves_link1']]
    sensitive = [c for c in live if c['a3_at_tree']]
    pool = sensitive or live
    return min(pool, key=lambda c: (c['core_hours'][1], c['id']))['id'] if pool else None


def tally(rows):
    out = {}
    for row in rows:
        out[row['severity']] = out.get(row['severity'], 0) + 1
    return dict(sorted(out.items()))
