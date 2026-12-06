"""Exercise the mathematical breaks and nearest controls in the audit."""

from fractions import Fraction
from math import gcd

import pytest

from audit import build, cohomology_rank, complete_intersection_fibration, bundle, lock_ratios
from verdict import evaluate


@pytest.mark.parametrize("d,expected", [(2, (504, 660)), (3, (24, 140))])
def test_generic_c0_section_absent_with_positive_control(d, expected):
    row = complete_intersection_fibration(d)
    rank = row["c0_cohomology"]
    assert (rank["columns"], rank["rows"]) == expected
    assert rank["h0"] == 0 and rank["rank"] == rank["columns"]
    assert cohomology_rank(1, d, d)["h0"] == 2
    assert row["flatness_pairing"] == 0


@pytest.mark.parametrize("n,genus", [(0, "0"), (2, "1"), (3, "0")])
@pytest.mark.parametrize("a", [1, 2])
def test_bundle_no_base_locus_and_no_hypercharge(n, a, genus):
    row = bundle(n, a)
    assert row["flatness_pairing"] == 0
    assert row["generated_coefficient_count"] == 8
    assert row["hypercharge_kernel_rank"] == 0
    assert row["m5_arithmetic_genus_section"] == genus
    assert row["m5_arithmetic_genus_pullback"] == "-1"


def test_locked_ratio_negative_and_massive_bianchi():
    assert len(set(lock_ratios(2, (2, 3, 5, 3, 5, 2)))) == 1
    assert len(set(lock_ratios(2, (2, 3, 5, 3, 6, 2)))) != 1
    data = build()["type_iia"]
    assert (data["positive_metric_tuples"], data["locked_tuples"]) == (4096, 64)
    baseline = Fraction(data["bianchi"][0]["gs_j3_over_ReOmega_tilde_m_squared"])
    assert baseline == -10
    assert all(Fraction(row["gs_j3_over_ReOmega_tilde_m_squared"]) < baseline
               for row in data["bianchi"][1:])
    assert data["bbb_d9_massless_margins"] == {"0": 6, "1": 0, "2": -6, "4": -18}


def test_point_blowup_formula_and_superselection_of_evidence():
    data = build()
    residues = data["f_theory"]["wall2"]["point_blowup_control"]
    assert [r["denominator"] for r in residues] == [1123, 37, 811, 133, 157, 499, 27]
    assert all(gcd(r["denominator"], 20) == 1 for r in residues)
    assert data["verdict"] == "SCOPED_OBSTRUCTION"
    assert data["fabricated_proxy_spectrum_used"] is False
    assert data["link3_full_pass_claimed"] is False
    assert len(data["evidence"]["rows"]) == 15
    row = data["evidence"]["rows"][0]
    row["checks"]["d9_obstruction_escape"]["grade"] = "OPEN"
    assert evaluate(data["evidence"]) == "INSUFFICIENT_EVIDENCE"
