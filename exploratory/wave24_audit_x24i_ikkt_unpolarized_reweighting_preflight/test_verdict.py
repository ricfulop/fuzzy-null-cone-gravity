"""Erratum 51 reachability and grade-flip tests for the frozen X24I verdict code."""
import copy

import verdict as V

BASE = {
    "su3": {"z_24i_vs_indep": 0.5, "z_between_indep": 0.7, "flips_24i": 500, "se_ratio_24i": 1.0},
    "change": {"grades_pre": {"cutoffs": "PASS"}, "grades_aligned": {"cutoffs": "PASS"},
               "verdict_pre": "REWEIGHT-GO", "verdict_aligned": "REWEIGHT-GO", "text_match": True,
               "estimate_before_change": False, "su4_incomplete_at_change": True},
    "go": {"kernel": "PASS", "reflection": "PASS", "recomputed_verdict": "REWEIGHT-GO",
           "indep_phase": "OK", "indep_snr": 40.0, "indep_ward": "PASS", "indep_dist": "OK",
           "winding": "PASS", "scope_flags": []},
    "cost": {"su5_hours_snr5": 3.0, "su5_ceiling": 24.0, "named_changes": []},
}


def run(mut=None):
    g = copy.deepcopy(BASE)
    if mut:
        mut(g)
    return V.all_verdicts(g)


def test_all_clean_is_confirmed_and_a():
    out = run()
    assert out == {"su3_calibration": "OK", "change_6ff03d8": "CLEAN",
                   "reweight_go": "CONFIRMED", "recommendation": "a"}


def test_every_class_reachable():
    seen = {k: set() for k in ("su3_calibration", "change_6ff03d8", "reweight_go", "recommendation")}
    muts = [None,
            lambda g: g["su3"].update(flips_24i=10),
            lambda g: g["su3"].update(z_24i_vs_indep=5.0),
            lambda g: g["change"].update(estimate_before_change=None),
            lambda g: g["change"]["grades_aligned"].update(cutoffs="FAIL"),
            lambda g: g["go"].update(indep_phase="BAD"),
            lambda g: g["go"].update(indep_ward="FAIL"),
            lambda g: g["go"].update(scope_flags=["ward_phase_blind"]),
            lambda g: g["cost"].update(su5_hours_snr5=100.0),
            lambda g: g["cost"].update(named_changes=["timing"])]
    for m in muts:
        out = run(m)
        for k, v in out.items():
            seen[k].add(v)
    assert seen["su3_calibration"] == set(V.SU3_CAL)
    assert seen["change_6ff03d8"] == set(V.CHANGE)
    assert seen["reweight_go"] == set(V.GO)
    assert seen["recommendation"] == set(V.RECOMMEND)


def test_grade_flips():
    assert run(lambda g: g["go"].update(kernel="FAIL"))["reweight_go"] == "REFUTED"
    assert run(lambda g: g["go"].update(recomputed_verdict="REWEIGHT-MARGINAL"))["reweight_go"] == "REFUTED"
    assert run(lambda g: g["go"].update(indep_snr=1.5))["reweight_go"] == "REFUTED"
    assert run(lambda g: g["go"].update(winding="FAIL"))["reweight_go"] == "AMENDED"
    assert run(lambda g: g["su3"].update(se_ratio_24i=3.0))["su3_calibration"] == "AT-RISK"
    assert run(lambda g: g["su3"].update(z_between_indep=4.5))["reweight_go"] == "AMENDED"
    assert run(lambda g: g["go"].update(kernel="FAIL"))["recommendation"] == "d"
    assert run(lambda g: g["change"].update(verdict_aligned="REWEIGHT-MARGINAL"))["change_6ff03d8"] == "GRADE-CHANGING"
