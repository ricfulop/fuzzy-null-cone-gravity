"""Tests for the sd correction (photon #321, P3). Run from the lane directory."""
import json
import math
import os

import pytest

import sd_correction as sc

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_SHA256 = "1ee5fac53361ae9a421b87351364fe9f260a86f6874d1f6e0cf3803c966119c4"
BANNED = "o" + "rx"  # platform token: must not appear in lane files
PHI5_MIN = 0.3920130074728284
TAU_MEASURED = 5.808200825572661


def _refuse(token):
    raise ValueError("non-RFC-8259 constant: " + token)


@pytest.fixture(scope="module")
def results():
    return sc.load_results()


@pytest.fixture(scope="module")
def payload(results):
    return sc.build(results, sc.sha256_of(sc.RESULTS_PATH))


def test_results_json_is_the_frozen_projection():
    assert sc.sha256_of(sc.RESULTS_PATH) == RESULTS_SHA256


def test_bound_is_the_unit_modulus_bound():
    assert sc.sd_bound(PHI5_MIN) == pytest.approx(math.sqrt(1.0 - PHI5_MIN * PHI5_MIN), rel=1e-15)
    assert sc.sd_bound(PHI5_MIN) == pytest.approx(0.9200, abs=1e-4)


def test_bound_dominates_bounded_samples():
    # For |X| <= 1, Var(X) <= 1 - mean^2. Checked on deterministic samples.
    samples = [
        [1.0, -1.0, 1.0, 1.0, -1.0, 1.0, 1.0, 1.0],
        [0.9, -0.2, 0.4, 0.1, -0.7, 0.8, 0.3, -0.1],
        [0.5, 0.5, -0.5, -0.5, 0.25, -0.25, 0.75, -0.75],
    ]
    for xs in samples:
        n = len(xs)
        mean = sum(xs) / n
        var = sum((x - mean) ** 2 for x in xs) / n
        assert var <= 1.0 - mean * mean + 1e-12


def test_frozen_snr_is_reproduced_by_the_formula(payload):
    for row in payload["pilot_rows_7_15"] + payload["production_rows"]:
        assert row["snr_recomputed_old"] == pytest.approx(row["snr_stored_old"], rel=1e-9)


def test_frozen_tau_star_is_reproduced_by_the_formula(payload):
    for row in payload["boundaries_and_alternatives"]:
        assert row["tau_star_recomputed_old"] == pytest.approx(row["tau_star_snr5_stored"], rel=1e-9)


def test_correction_scales_every_snr_exactly(payload):
    ratio = payload["sd_old"] / payload["sd_new"]
    for row in payload["pilot_rows_7_15"] + payload["production_rows"]:
        assert row["snr_new"] == pytest.approx(row["snr_recomputed_old"] * ratio, rel=1e-12)


def test_pilot_20min_dense_flips_to_marginal(payload):
    h = payload["headline"]["pilot_20min_dense_7_15_at_measured_tau"]
    assert round(h["snr_old"], 2) == 5.58
    assert round(h["snr_new"], 2) == 4.55
    assert h["band_new"] == "MARGINAL"
    assert h["flipped"] is True


def test_pilot_20min_dense_boundary_moves_below_measured_tau(payload):
    h = payload["headline"]["pilot_20min_dense_tau_star_snr5"]
    assert round(h["old"], 2) == 7.23
    assert round(h["new"], 2) == 4.82
    assert h["new"] < TAU_MEASURED


def test_single_40min_setting_still_qualifies(payload):
    dense = payload["headline"]["single_40min_dense_at_measured_tau"]
    central = payload["headline"]["single_40min_central_at_measured_tau"]
    assert dense["n_post_burn"] == 3253
    assert central["n_post_burn"] == 4391
    assert round(dense["snr_new"], 2) == 7.13
    assert round(central["snr_new"], 2) == 8.28
    assert dense["snr_new"] >= 5.0 and central["snr_new"] >= 5.0


def test_single_40min_snr_boundaries_move(payload):
    assert round(payload["headline"]["single_40min_dense_tau_star_snr5"]["new"], 2) == 11.81
    assert round(payload["headline"]["single_40min_central_tau_star_snr5"]["new"], 2) == 15.95


def test_mutation_frozen_sd_keeps_the_row_at_pass():
    # The flip comes from the correction alone: the same row is PASS under the frozen sd.
    snr_frozen = sc.snr(PHI5_MIN, 1326, TAU_MEASURED, 0.7510203476133345)
    snr_bound = sc.snr(PHI5_MIN, 1326, TAU_MEASURED, sc.sd_bound(PHI5_MIN))
    assert sc.band(snr_frozen) == "PASS"
    assert sc.band(snr_bound) == "MARGINAL"


def test_mutation_must_use_the_minimum_phi(results, payload):
    phi_min = results["phi"]["phi5_min_spread"]
    phi_max = results["phi"]["phi5_max_spread"]
    assert payload["phi5_min_spread"] == phi_min
    assert sc.sd_bound(phi_min) != pytest.approx(sc.sd_bound(phi_max), rel=1e-6)


def test_photon_adversarial_check_uses_its_own_bound(payload):
    note = payload["adversarial_check"][0]
    assert note["photon_quoted"] == 6.04
    assert note["phi"] == 0.3397
    assert note["sd"] == pytest.approx(sc.sd_bound(0.3397), rel=1e-15)
    assert round(note["recomputed"], 2) == 6.04


def test_adversarial_check_is_not_the_mixed_phi_value(payload, results):
    # pumice #1519: the earlier build paired phi = 0.3397 with sd_bound(phi5_min) and printed 6.18.
    note = payload["adversarial_check"][0]
    n_post = results["alternatives"]["pilot_single_setting_40min"]["D_law_dense_cubic"]["n_post_burn"]
    tau = results["tau"]["scenarios"]["measured_su4_spread"]
    mixed = sc.snr(0.3397, n_post, tau, sc.sd_bound(PHI5_MIN))
    assert round(mixed, 2) == 6.18
    assert abs(note["recomputed"] - mixed) > 0.1
    assert note["recomputed"] == pytest.approx(sc.snr(0.3397, n_post, tau, sc.sd_bound(0.3397)), rel=1e-12)


def test_committed_output_is_current(payload):
    with open(os.path.join(HERE, "sd_correction.json"), encoding="utf-8") as handle:
        committed = json.loads(handle.read(), parse_constant=_refuse)
    assert committed == payload


def test_output_is_strict_rfc8259_json():
    with open(os.path.join(HERE, "sd_correction.json"), encoding="utf-8") as handle:
        json.loads(handle.read(), parse_constant=_refuse)


def test_load_results_rejects_non_rfc8259_constants(tmp_path):
    # pumice #1519: load_results must reject NaN and Infinity, not parse them.
    for token in ("NaN", "Infinity", "-Infinity"):
        bad = tmp_path / "bad.json"
        bad.write_text('{"x": %s}' % token, encoding="utf-8")
        with pytest.raises(ValueError):
            sc.load_results(str(bad))
    good = tmp_path / "good.json"
    good.write_text('{"x": 1.5}', encoding="utf-8")
    assert sc.load_results(str(good)) == {"x": 1.5}


def test_no_platform_token_in_new_files():
    for name in ("sd_correction.py", "test_sd_correction.py", "sd_correction.json"):
        with open(os.path.join(HERE, name), encoding="utf-8") as handle:
            assert BANNED not in handle.read().lower(), name
