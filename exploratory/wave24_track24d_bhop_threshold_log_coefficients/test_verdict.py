from verdict import gauge_grade, gauge_verdict, m02_verdict


def test_gauge_pass_reachable_and_fit_rejected():
    witness = dict(fitted=False, derived_match=True, all_limits_excluded=False)
    assert gauge_verdict(gauge_grade(**witness)) == "GAUGE-FEASIBLE"
    assert gauge_verdict(gauge_grade(**(witness | {"fitted": True}))) == "REJECTED FIT"


def test_m02_grade_flip():
    grades = dict.fromkeys(("freeze", "operators", "lifetimes", "gauge", "higgs"), "PASS")
    assert m02_verdict(grades) == "M02-PASS"
    grades["gauge"] = gauge_grade(fitted=False, derived_match=False, all_limits_excluded=False)
    assert m02_verdict(grades) == "M02-CONDITIONAL"
    grades["gauge"] = gauge_grade(fitted=False, derived_match=False, all_limits_excluded=True)
    assert gauge_verdict(grades["gauge"]) == "GAUGE-FAIL (scoped)"
    assert m02_verdict(grades) == "M02-FAIL (scoped)"
