from fractions import Fraction as Q
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))

from reproduce import archived, figure_checks


@pytest.mark.parametrize(("L","expected"),[(2,18),(3,40),(4,75),(6,196),(8,405),(12,1183),(16,2601)])
def test_cubic_counts_and_windows(L,expected):
    rows = archived("independent")["A"]["bandlimit_window"]
    row = next(r for r in rows if r["L"]==L)
    assert row["cubic_mismatches"]==0
    assert row["cubic_pairs_checked"]==expected
    for m,key in enumerate(("quartic","sextic","octic"),2):
        assert row[key]["max_exact_degree"]==L//m
        assert Q(row[key]["sharpness_missing_sq"])>0


def test_parenthesization_witness():
    a = archived("independent")["A"]
    row = a["scalar_boundary_residuals"][0]["sextic"]
    assert Q(row["iterated_binary_r2"])==Q(5741,300125)
    assert Q(row["projected"])==Q(1,25)
    assert a["associator_L2_P2_P2_P1"]=="27*x/175"


def test_live_catalog_and_forgery():
    assert archived("live")["totals"]["digest_matches"]==8
    fresh = archived("replay")["fresh"]
    assert fresh["L01"]["packet"]["verdict"]=="INVALID_FAIL_CLOSED"
    assert fresh["L02"]["packet"]["verdict"]=="BOUNDARY5_FOUR_REGULATOR_DICTIONARY_VERIFIED"
    assert "pinned declarations_sha256 drift" in fresh["L02"]["crossref"]


def test_pade_enclosure_and_false_packet():
    a = archived("independent")["A"]["einstein_angular_density"]
    assert len(a["independent_grid"])==50
    assert Q(a["eps_scan"][-1]["pade_lower_rational"]) < Q(a["independent_grid"][-1]["r1"])
    assert Q(a["eps_scan"][-1]["pade_upper_rational"]) > Q(a["independent_grid"][-1]["r1"])
    assert "reason" not in archived("replay")["fresh"]["L04"]["packet"]


def test_scale_witnesses():
    b = archived("independent")["B"]
    assert len(b["r3_thresholds"])==11
    assert len(b["r4_horizon_rungs"])==15
    assert sum(r["admitted_W48"] and r["admitted_Cinf"] for r in b["r4_horizon_rungs"])==4
    assert b["counterexamples"]["C3_gauge_unification_failure"]["naive_gauge_spread_at_k_Amax"]==pytest.approx(31.53000518)
    assert b["counterexamples"]["C4_commutator_decay_inversion"]["total_swing_orders_of_magnitude_MZ_to_MU"]==pytest.approx(85.57164808)


def test_lean_semantic_mutations():
    lean = archived("lean")
    assert len(lean["upstream"]["all_axioms"])==42
    assert all(a==[] for a in lean["upstream"]["all_axioms"].values())
    assert len(lean["audit"]["mutations"])==lean["audit"]["theorems"]==20
    assert all(m["rejected"] and m["negation_axioms"]==[] for m in lean["audit"]["mutations"].values())


def test_figure_artifacts():
    assert figure_checks()==3
