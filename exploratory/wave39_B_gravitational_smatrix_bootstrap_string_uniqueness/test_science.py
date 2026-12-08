from fractions import Fraction as F

import pytest

import crosscheck_independent
import regimes
import spectral
import wave25


@pytest.fixture(scope="module")
def residue_data():
    return spectral.results()


@pytest.fixture(scope="module")
def pinned_floor():
    return wave25.replay()


def test_independent_exact_replay(residue_data):
    assert crosscheck_independent.check(residue_data)["exact_equalities"] == 3854


def test_critical_channel_and_normalization(residue_data):
    rows = residue_data["polynomial_rows"]
    assert len(rows) == 264
    assert all(F(v) >= 0 for row in rows if row["family"] != "Coon ordered scalar control"
               for v in row["coefficients"])
    assert any(F(v) < 0 for row in rows if row["family"] == "Coon ordered scalar control"
               and row["dimension"] == 10 for v in row["coefficients"])
    assert residue_data["mixed_rows"][1]["d4_wigner"] == ["1/10", "1/12", "1/15"]


def test_regge_obstructions_and_parity_are_distinct(residue_data):
    assert residue_data["regge_cancellation_roots"]["2"] == ["15/16", "125/112"]
    assert residue_data["regge_cancellation_roots"]["1/3"] == ["0", "0"]
    for n, c in residue_data["finite_product_regge_t_minus_half"].items():
        assert F(c) == F(2, 2*int(n)+1) > 0
    assert all(values == ["0", "0", "0"]
               for values in residue_data["six_point_derived_wilson_residuals"].values())


def test_pinned_ir_scope(pinned_floor):
    assert len(pinned_floor["hashes"]) == 5
    assert pinned_floor["l1_open_03"] == "OPEN_R4_G0_SEPARATE"
    assert pinned_floor["integrated_det"] == "-95/256"
    assert pinned_floor["determinant3"] == "-49/32"
    assert pinned_floor["bessel_upper"] == "-39407/99225"


def test_capture_and_chirality(pinned_floor):
    result = regimes.results(pinned_floor)
    ten = result["at_reference_s_996_58"]["10"]
    assert ten["eikonal"] == pytest.approx(8.89, abs=0.005)
    assert ten["capture"] == pytest.approx(6.62, abs=0.005)
    assert result["matter_and_ir"]["weyl_fields"] == 48
    assert result["matter_and_ir"]["hypercharge_moments"] == {"1": "0", "2": "10", "3": "0"}
