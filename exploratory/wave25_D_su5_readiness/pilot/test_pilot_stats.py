"""Tests for the pilot analysis (pilot_stats.py). No sampling: synthetic series and fixed numbers only.

Run from this folder with:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1 \
    python3 -m pytest -p no:cacheprovider -W error -v
"""
import glob
import math
import os
import shutil
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import pilot_stats as ps  # noqa: E402

BANNED = chr(111) + chr(114) + chr(120)
CENTRAL_COST = 0.4808157771051015   # s per sweep, central q34 law (results.json, d959b63)
DENSE_COST = 0.6227792699733332     # s per sweep, dense cubic law


@pytest.fixture(scope="session", autouse=True)
def _teardown_pycache():
    yield
    for root, dirs, files in os.walk(HERE):
        for name in files:
            if name.endswith(".pyc"):
                os.remove(os.path.join(root, name))
        for name in dirs:
            if name == "__pycache__":
                shutil.rmtree(os.path.join(root, name), ignore_errors=True)


# ----------------------------------------------------------------- autocorrelation and blocks

def test_geyer_constant_series_is_half():
    assert ps.geyer_tau(np.ones(500)) == 0.5


def test_geyer_iid_series_is_half_within_noise():
    rng = np.random.default_rng(7)
    assert abs(ps.geyer_tau(rng.standard_normal(20000)) - 0.5) < 0.05


def test_geyer_ar1_matches_closed_form():
    # tau = 1/2 + sum_{t >= 1} phi^t = (1 + phi) / (2 (1 - phi)); phi = 0.5 gives 1.5
    phi = 0.5
    noise = np.random.default_rng(11).standard_normal(200000)
    series = np.zeros_like(noise)
    for t in range(1, len(noise)):
        series[t] = phi * series[t - 1] + noise[t]
    expected = (1 + phi) / (2 * (1 - phi))
    assert abs(ps.geyer_tau(series) - expected) / expected < 0.05


def test_block_size_rule():
    assert ps.block_size([1.0, 2.0]) == 50          # max(50, 40)
    assert ps.block_size([5.8082]) == 117           # ceil(116.16)
    assert ps.block_size([0.5, 3.0, 2.0]) == 60     # ceil(60.0)


def test_blocked_matches_explicit_delete_one_jackknife():
    rng = np.random.default_rng(3)
    phase = rng.standard_normal(480) + 0.2 + 1j * (0.3 * rng.standard_normal(480))
    ward = 432.0 + rng.standard_normal(480)
    size = 40
    est = ps.blocked(phase, ward, size)
    count = 480 // size
    means = []
    for b in range(count):
        keep = np.ones(480, bool)
        keep[b * size:(b + 1) * size] = False
        means.append(phase[keep])
    re_means = np.array([m.real.mean() for m in means])
    im_means = np.array([m.imag.mean() for m in means])
    expected_re = math.sqrt((count - 1) * np.mean((re_means - re_means.mean()) ** 2))
    expected_im = math.sqrt((count - 1) * np.mean((im_means - im_means.mean()) ** 2))
    assert est["phase_re_se"] == pytest.approx(expected_re, rel=1e-12)
    assert est["phase_im_se"] == pytest.approx(expected_im, rel=1e-12)
    assert est["phase_se"] == pytest.approx(math.hypot(expected_re, expected_im), rel=1e-12)
    assert est["phase"][0] == pytest.approx(phase.mean().real, rel=1e-13)
    assert est["ward"] == pytest.approx(ward.mean(), rel=1e-13)


def test_blocked_drops_the_tail_that_does_not_fill_a_block():
    rng = np.random.default_rng(5)
    phase = rng.standard_normal(483) + 0j
    ward = np.full(483, 432.0)
    est = ps.blocked(phase, ward, 40)
    assert est["used"] == 480 and est["count"] == 12
    assert est["phase"][0] == pytest.approx(phase[:480].mean(), rel=1e-13)


def test_blocked_returns_none_below_four_blocks():
    assert ps.blocked(np.ones(100, complex), np.ones(100), 50) is None


# ----------------------------------------------------------------- checkpoint arithmetic

def test_projection_boundaries_reproduce_the_frozen_budget():
    n_central = ps.projected_post_rows(2400.0, CENTRAL_COST)
    n_dense = ps.projected_post_rows(2400.0, DENSE_COST)
    assert n_central == 4391
    assert n_dense == 3253
    assert ps.tau_star(n_central) == pytest.approx(27.4)
    assert ps.tau_star(n_dense) == pytest.approx(20.3)


def test_qualification_threshold_is_eight_blocks():
    assert ps.qualifies(400, 50) is True
    assert ps.qualifies(399, 50) is False


# ----------------------------------------------------------------- estimators

def test_snr_and_ward_z_definitions():
    est = {"phase": [3.0, 4.0], "phase_se": 0.5, "ward": 430.0, "ward_se": 2.0}
    assert ps.snr(est) == pytest.approx(10.0)
    assert ps.ward_z(est, 432.0) == pytest.approx(1.0)
    assert ps.snr({"phase": [0.0, 0.0], "phase_se": 0.0, "ward": 432.0, "ward_se": 0.0}) is None
    assert ps.ward_z(None) is None


def test_agreement_checks_each_component_separately():
    a = {"phase": [0.5, 0.0], "phase_re_se": 0.02, "phase_im_se": 0.01}
    b_close = {"phase": [0.53, 0.02], "phase_re_se": 0.02, "phase_im_se": 0.01}
    b_far_im = {"phase": [0.5, 0.2], "phase_re_se": 0.02, "phase_im_se": 0.01}
    assert ps.agreement(a, b_close)["pass"] is True
    assert ps.agreement(a, b_far_im)["pass"] is False
    assert ps.agreement(a, b_far_im)["im"]["pass"] is False
    assert ps.agreement(a, b_far_im)["re"]["pass"] is True


def test_traversals_counts_band_crossings():
    sequence = [0.0, 0.1, 0.9, 0.5, 0.05, 0.95, 0.5]     # bands (0.2, 0.8)
    assert ps.traversals(sequence, (0.2, 0.8)) == 3
    assert ps.traversals([0.5, 0.5, 0.5], (0.2, 0.8)) == 0


def test_post_columns_use_s_b_before_refresh():
    post = np.zeros((3, 9))
    post[:, 6] = [4.0, 8.0, 12.0]
    post[:, 8] = [1.0, 2.0, 3.0]
    cols = ps.post_columns(post)
    assert list(cols["S_B"]) == [1.0, 2.0, 3.0]
    assert list(cols["R"]) == [1.0, 2.0, 3.0]


# ----------------------------------------------------------------- verdict rules

def _start(**overrides):
    base = {"status": "COMPLETE", "qualifies": True, "snr_min": 9.0, "ward_pass": True,
            "numerical_pass": True, "mobility_pass": True}
    base.update(overrides)
    return base


def _decide(starts=None, preflight=True, regression=True, agree=True):
    if starts is None:
        starts = {"spread": _start(), "near_commuting": _start()}
    return ps.decide(preflight_pass=preflight, regression_pass=regression, starts=starts, agree_pass=agree)


def test_qualifies_when_every_check_passes_and_snr_is_high():
    verdict, _ = _decide()
    assert verdict == "PILOT-QUALIFIES"


def test_marginal_when_one_snr_sits_between_two_and_five():
    verdict, _ = _decide({"spread": _start(snr_min=3.0), "near_commuting": _start()})
    assert verdict == "PILOT-MARGINAL"


def test_no_go_when_a_qualified_start_has_snr_below_two():
    verdict, _ = _decide({"spread": _start(snr_min=1.5), "near_commuting": _start()})
    assert verdict == "PILOT-NO-GO"


def test_no_go_when_starts_disagree_after_mobility_pass():
    verdict, _ = _decide(agree=False)
    assert verdict == "PILOT-NO-GO"


def test_disagreement_with_failed_mobility_is_incomplete_not_no_go():
    verdict, _ = _decide({"spread": _start(mobility_pass=False), "near_commuting": _start()}, agree=False)
    assert verdict == "INCOMPLETE"


def test_blocked_mixing_takes_precedence_over_no_go():
    starts = {"spread": _start(status="BLOCKED-MIXING", qualifies=False, snr_min=1.0),
              "near_commuting": _start(snr_min=1.0)}
    verdict, _ = _decide(starts)
    assert verdict == "PILOT-BLOCKED-MIXING"


def test_completed_start_that_fails_the_block_rule_is_blocked_mixing():
    verdict, _ = _decide({"spread": _start(qualifies=False), "near_commuting": _start()})
    assert verdict == "PILOT-BLOCKED-MIXING"


def test_pre_flight_or_regression_failure_is_a_blocker():
    assert _decide(preflight=False)[0] == "INCOMPLETE"
    assert _decide(regression=False)[0] == "INCOMPLETE"


def test_ward_numerical_or_mobility_failure_is_incomplete_even_with_low_snr():
    for key in ("ward_pass", "numerical_pass", "mobility_pass"):
        starts = {"spread": _start(snr_min=1.0, **{key: False}), "near_commuting": _start()}
        assert _decide(starts)[0] == "INCOMPLETE", key


def test_budget_or_guard_stop_is_incomplete():
    for status in ("BUDGET-STOP", "MEMORY-BACKOFF", "LOAD-BACKOFF", "NOT-RUN"):
        starts = {"spread": _start(status=status, qualifies=False), "near_commuting": _start(status="NOT-RUN")}
        assert _decide(starts)[0] in ("INCOMPLETE", "PILOT-BLOCKED-MIXING"), status


def test_undefined_snr_is_incomplete():
    verdict, _ = _decide({"spread": _start(snr_min=None), "near_commuting": _start()})
    assert verdict == "INCOMPLETE"


def test_mutation_moving_the_no_go_threshold_flips_the_verdict(monkeypatch):
    starts = {"spread": _start(snr_min=1.5), "near_commuting": _start()}
    assert _decide(starts)[0] == "PILOT-NO-GO"
    monkeypatch.setattr(ps, "SNR_NO_GO", 1.2)
    assert _decide(starts)[0] == "PILOT-MARGINAL"


def test_mutation_moving_the_pass_threshold_flips_the_verdict(monkeypatch):
    starts = {"spread": _start(snr_min=4.0), "near_commuting": _start()}
    assert _decide(starts)[0] == "PILOT-MARGINAL"
    monkeypatch.setattr(ps, "SNR_PASS", 3.5)
    assert _decide(starts)[0] == "PILOT-QUALIFIES"


# ----------------------------------------------------------------- pre-launch defect regressions (#847, #689, #752)

def test_geyer_of_a_non_finite_series_is_undefined_not_half():
    # A NaN must not pass through max(0.5, ...) and read as tau = 0.5
    assert math.isnan(ps.geyer_tau(np.array([1.0, float("nan"), 2.0, 0.5])))


def test_snr_and_ward_z_are_undefined_for_non_finite_inputs():
    assert ps.snr({"phase": [1.0, 0.0], "phase_se": float("nan"), "ward": 432.0, "ward_se": 1.0}) is None
    assert ps.snr({"phase": [float("nan"), 0.0], "phase_se": 0.1, "ward": 432.0, "ward_se": 1.0}) is None
    assert ps.ward_z({"phase": [1.0, 0.0], "phase_se": 0.1, "ward": 432.0, "ward_se": float("nan")}) is None


def test_nan_snr_is_undefined_and_never_qualifies():
    verdict, _ = _decide({"spread": _start(snr_min=float("nan")), "near_commuting": _start()})
    assert verdict == "INCOMPLETE"


def test_boolean_snr_is_undefined():
    verdict, _ = _decide({"spread": _start(snr_min=True), "near_commuting": _start()})
    assert verdict == "INCOMPLETE"


def test_negative_snr_is_outside_the_domain_and_incomplete():
    # M-4 / I10: an SNR is |mean| / sd >= 0, so -10 is malformed and is not a PILOT-NO-GO.
    verdict, reasons = _decide({"spread": _start(snr_min=-10.0), "near_commuting": _start()})
    assert verdict == "INCOMPLETE"
    assert any("outside [0, inf)" in reason for reason in reasons)


def test_zero_snr_is_a_valid_no_go_not_undefined():
    verdict, _ = _decide({"spread": _start(snr_min=0.0), "near_commuting": _start()})
    assert verdict == "PILOT-NO-GO"


def test_string_or_non_bool_gates_are_refused():
    for key in ("qualifies", "ward_pass", "numerical_pass", "mobility_pass"):
        starts = {"spread": _start(**{key: "False"}), "near_commuting": _start()}
        assert _decide(starts)[0] == "INCOMPLETE", key
    assert _decide(preflight="True")[0] == "INCOMPLETE"
    assert _decide(regression="False")[0] == "INCOMPLETE"
    assert _decide(agree="False")[0] == "INCOMPLETE"


def test_empty_or_partial_starts_are_incomplete_without_an_exception():
    assert _decide({})[0] == "INCOMPLETE"
    assert _decide({"spread": _start()})[0] == "INCOMPLETE"


def test_undefined_tau_status_is_incomplete_even_beside_a_passing_start():
    verdict, _ = _decide({"spread": _start(status="TAU-UNDEFINED", qualifies=False, snr_min=None),
                          "near_commuting": _start()})
    assert verdict == "INCOMPLETE"


# ----------------------------------------------------------------- lane hygiene

def test_no_banned_token_in_lane_files():
    hits = []
    for path in glob.glob(os.path.join(HERE, "**", "*"), recursive=True):
        if os.path.isfile(path) and not path.endswith(".pyc"):
            with open(path, "rb") as handle:
                if BANNED in handle.read().decode("utf-8", errors="ignore").lower():
                    hits.append(path)
    assert hits == []
