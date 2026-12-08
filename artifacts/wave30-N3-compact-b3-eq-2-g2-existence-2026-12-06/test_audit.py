from decimal import Decimal
from fractions import Fraction

import pytest

from audit import ROOT
from reproduce import read_json
from verdict import HOLD


@pytest.fixture(scope="module")
def result():
    return read_json(ROOT/"results/audit.json")


def test_qualifies_only_restricted_obstruction(result):
    assert result["decision"]["verdict"] == HOLD
    assert result["decision"]["link4"] == "OPEN"
    assert result["w29_n3_intake"]["passes_current_meson_screen"] is False
    assert result["analytic_eft_controls"]["formal_example_has_microscopic_matching"] is False


def test_continuation_holds_prefactors_fixed_and_loses_de_sitter(result):
    rows = result["racetrack_controls"]
    assert len(rows) == 9
    for group in range(3):
        base, small, large = rows[3*group:3*group+3]
        assert base["log_A2_over_A1"] == small["log_A2_over_A1"] == large["log_A2_over_A1"]
        assert Decimal(base["V_over_m32_squared"]) > 0
        assert Decimal("-0.0420") < Decimal(small["V_over_m32_squared"]) < Decimal("-0.0419")
        assert Decimal(large["V_over_m32_squared"]) < Decimal(small["V_over_m32_squared"])
        for row in (base, small, large):
            assert row["exact_flat_phase_lower_bound"] == 2
            assert Decimal(row["normalized_gradient_inf"]) < Decimal("1e-90")
            assert Decimal(row["meson_convention_sqrt_rho"]) > Decimal("0.3")


def test_day_zero_controls_remain_conditional(result):
    phen = result["phenomenology"]
    assert Fraction(phen["bhsr_iid_log_prior_survival_two_light"]) == Fraction(169, 225)
    assert Decimal(phen["proton_lifetime_yr"]["2"]) < Decimal("2.4e34")
    assert Decimal("2.4e34") < Decimal(phen["proton_lifetime_yr"]["1"]) < Decimal("7.8e34")
    assert phen["non_wino_dark_matter"] == "UNSCORED"
    assert result["dark_radiation_controls"]["democratic_b3_2"] == "0"
    assert all(Decimal(n) > Decimal("0.17") for n in
               result["dark_radiation_controls"]["democratic_b3_3"].values())


def test_strict_json_rejects_invalid_values(tmp_path):
    path = tmp_path/"invalid.json"
    for invalid in ['{"x": NaN}', '{"x": Infinity}', '{"x": 1, "x": 2}']:
        path.write_text(invalid)
        with pytest.raises(ValueError):
            read_json(path)
