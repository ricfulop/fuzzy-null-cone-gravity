"""Pins for diagnose_bhsr_stellar_tie: the stellar EXCLUDED_95 at tau = 1/pi is margin-robust."""

import contextlib
import io
import json

import pytest

import diagnose_bhsr_stellar_tie as diag


@pytest.fixture(scope="module")
def report():
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        assert diag.main() == 0
    return json.loads(buf.getvalue())


def point(report, lam):
    return next(p for p in report["points"] if p["lambda_GeV"] == lam)


def test_low_and_inter_band_points_are_within_screen_on_both_sides(report):
    for lam in (1e-8, 0.0015):
        p = point(report, lam)
        assert p["owner_map_status"] == "WITHIN_SCREEN", lam
        assert p["matrix"]["raw"] == "WITHIN_SCREEN", lam
    assert point(report, 1e-8)["matrix"]["log_space_shortcut"] is True
    assert point(report, 0.0015)["matrix"]["log_space_shortcut"] is False


# Larger-side margins at lambda = 0.03 GeV. These match the 225-bit Arb replay (nickel #1925, #1963)
# to six digits. The #1920 figures (0.41-0.72) used the threshold as denominator and are superseded.
RECONCILED_MARGINS = {"Cyg_X1_Cnsrv": 0.551112, "GRS_1915_105": 0.684862, "LMC_X1": 0.289044, "M33_X7": 0.503348}
RECONCILED_BINDING = {
    "Cyg_X1_Cnsrv": "alpha_box_hi <= alpha_m1_cap",
    "GRS_1915_105": "alpha_box_lo >= alpha_bin_lo",
    "LMC_X1": "alpha_box_lo >= alpha_bin_lo",
    "M33_X7": "alpha_box_lo >= alpha_bin_lo",
}


def test_stellar_exclusion_is_decided_by_margin_not_by_rounding(report):
    p = point(report, 0.03)
    assert p["owner_map_status"] == "EXCLUDED_95"
    assert p["matrix"]["raw"] == "EXCLUDED_95"
    excluding = sorted(name for name, b in p["owner_margins"].items() if b["all_five_hold"])
    assert excluding == ["Cyg_X1_Cnsrv", "GRS_1915_105", "LMC_X1", "M33_X7"]
    for name in excluding:
        binding = p["owner_margins"][name]
        assert binding["binding_margin"] == pytest.approx(RECONCILED_MARGINS[name], abs=1e-6), name
        assert binding["binding_term"] == RECONCILED_BINDING[name], name
    assert min(p["owner_margins"][name]["binding_margin"] for name in excluding) > 0.25
    assert all(row["owner_direct_status"] == "EXCLUDED_95" for row in p["ulp_outward_test"])
