"""Tests for the cross-lab verification of the short-range gravity Day-0 filter.

Run:  PYTHONDONTWRITEBYTECODE=1 python3 -B -m pytest -p no:cacheprovider -W error -v test_verify.py
Every recomputed claim has a positive test. Each mutation test breaks one
ingredient and must fail the matching claim, so the claim check is live.
"""
import json
import os
import sys
from fractions import Fraction

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import verify as v  # noqa: E402

mp.mp.dps = 40


def test_c08_closed_forms_equal_direct_mode_sums():
    ok, info = v.c08_closed_vs_sum()
    assert ok, info


def test_c09_table_matches_stated_percentages():
    ok, rows = v.table_check()
    assert ok, rows


def test_c10_both_tails_decrease_so_maximum_is_at_52_um():
    ok, info = v.c10_monotone()
    assert ok, info


def test_c11_ten_percent_cut_radius_is_17_6991_um():
    ok, info = v.c11_check()
    assert ok, info


def test_c05_mev_conversions_for_38_6_and_30_um():
    ok, rows = v.c05_check()
    assert ok, rows


def test_c12_massive_to_massless_ratio_is_exactly_four_thirds():
    ok, info = v.c12_check()
    assert ok, info


def test_c13_arccos_bound_and_sampled_profiles_keep_alpha1_at_least_one():
    ok, info = v.c13_check()
    assert ok, info


def test_gate_and_results_cover_the_same_claim_ids():
    res = v.run()
    with open(os.path.join(HERE, "design_gate.json"), encoding="utf-8") as fh:
        gate_ids = [c["id"] for c in json.load(fh)["claims"]]
    assert sorted(res["verdicts"]) == sorted(gate_ids)
    assert len(gate_ids) == 16


def test_overall_verdict_is_pending_crosscheck_because_hust_48_um_is_unverified():
    res = v.run()
    assert res["verdicts"]["C04"] == "INCONCLUSIVE"
    assert res["verdicts"]["C07c"] == "VERIFIED"
    assert res["overall"] == "VERIFIED_WITH_PENDING_CROSSCHECK"


def test_verdict_vocabulary_is_reachable():
    ids = ["C01", "C02", "C03", "C04", "C05", "C06", "C07a", "C07b",
           "C07c", "C08", "C09", "C10", "C11", "C12", "C13", "C14"]
    base = {c: "VERIFIED" for c in ids}
    assert v.overall(base) == "VERIFIED"
    pending = dict(base, C04="INCONCLUSIVE")
    assert v.overall(pending) == "VERIFIED_WITH_PENDING_CROSSCHECK"
    open_id = dict(pending, C07c="INCONCLUSIVE")
    assert v.overall(open_id) == "VERIFIED_WITH_OPEN_IDENTIFICATION"
    bad = dict(base, C01="NOT_VERIFIED")
    assert v.overall(bad) == "NOT_VERIFIED"


def test_results_json_is_rfc8259_without_nan_or_infinity():
    v.run()
    with open(os.path.join(HERE, "results.json"), encoding="utf-8") as fh:
        def _reject(token):
            raise ValueError("non-RFC-8259 token: " + token)
        json.load(fh, parse_constant=_reject)


# ---- mutation tests: each broken ingredient must fail its claim ----

def test_mutation_dropping_the_force_x_term_breaks_c09():
    def force_without_x(x):
        q = v.q_of(x)
        return q / (1 - q)
    ok, rows = v.table_check(force_fn=force_without_x)
    assert not ok


def test_mutation_one_state_per_level_breaks_c12():
    ok, info = v.c12_check(states_per_level=1)
    assert not ok


def test_mutation_massive_equal_to_massless_breaks_c12():
    ok, info = v.c12_check(massive_factor=Fraction(1, 2))
    assert not ok


def test_mutation_ten_percent_target_moved_to_twelve_breaks_c11():
    ok, info = v.c11_check(target=mp.mpf("0.12"))
    assert not ok


def test_mutation_hbar_c_typo_breaks_c05():
    ok, rows = v.c05_check(hbarc=mp.mpf("197.0"))
    assert not ok


def test_mutation_arc_wider_than_bound_breaks_c13():
    # Two equal points at +-w give alpha_1 = (8/3) cos^2 w, which drops below 1
    # once w exceeds arccos sqrt(3/8). The check must reject this arc.
    bound = float(mp.acos(mp.sqrt(mp.mpf(3) / 8)))
    ok, info = v.c13_check(edge_width=bound + 0.02)
    assert not ok, info
