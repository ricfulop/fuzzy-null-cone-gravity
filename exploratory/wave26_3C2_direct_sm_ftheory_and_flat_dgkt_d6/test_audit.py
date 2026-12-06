"""Regression tests for the numerical and physical distinctions in the audit."""

import json
from pathlib import Path

import pytest

from dgkt import run as d6_rows
from reproduce import anomaly_sums
from verdict import grade


@pytest.fixture(scope="module")
def results():
    return json.loads(Path(__file__).with_name("results.json").read_bytes())


def test_chirality_and_tadpoles(results):
    assert len(results["ftheory"]) == 10
    assert [row["d3"] for row in results["ftheory"]] == ["33", "43", "38", "44", "39"] * 2
    for row in results["ftheory"]:
        assert list(map(int, row["chirality"])) == (
            [-3, 0, 3, 0, 3, 0, -3, 3, 0] if row["top"] == 31
            else [0, 3, 3, 0, -3, 0, 3, 3, 0]
        )
        assert row["hrr_chi_o"] == "2"


def test_product_lattice_is_only_a_sufficient_witness_if_order_one(results):
    for row, order in zip(results["ftheory"], [4, 12, 24, 24, 24] * 2, strict=True):
        assert row["shifted_pairs_integrally_with_products"]
        assert row["wu_products_and_shift"]
        assert row["shifted_order_in_discriminant_group"] == order
        assert row["required_index_multiple_compatible"]


def test_mixed_nonabelian_anomalies():
    anomaly = anomaly_sums()
    assert all(anomaly[name] == 0 for name in (
        "SU3_cubed", "SU3_squared_6Y", "SU2_squared_6Y", "6Y_cubed", "gravity_6Y"
    ))
    assert [anomaly[key] for key in ("SU2_Witten_doublets", "SU3_squared_Z2", "SU2_squared_Z2")] == [12]*3


def test_bulk_saturation_and_shape_control():
    first, second = d6_rows()
    for data in (first, second):
        assert data["bulk_total"] == [-16, 16, 16, 16]
        assert data["bulk_residual"] == [0, 0, 0, 0]
        assert data["bulk_h_flux_rank_allowed_at_nonzero_mass"] == 0
    assert [first["fw_period_by_stack"][key] for key in ("a3", "a4")] == ["-24", "-2"]
    assert first["tuned_shape"] == (8, 4, 4)
    assert first["tuned_fw_periods_zero"] and first["tuned_min_real_calibration"] > 0
    assert [data["rr_axions_flat_min_one_flux_direction"] for data in (first, second)] == [36, 38]


def test_no_link4_from_partial_evidence(results):
    verdict = grade(results["candidates"])
    assert verdict["verdict"] == "SCOPED_OBSTRUCTION"
    assert verdict["link4_day0"] == "WITHHELD"
    assert verdict["fabricated_proxy_spectrum_used"] is False
    assert len(verdict["candidate_outcomes"]) == 12
    assert not verdict["eligible_candidate_ids"]
