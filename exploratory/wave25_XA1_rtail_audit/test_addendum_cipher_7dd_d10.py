"""Cross-lab addendum tests verifying cipher 7dd6061 & d10f19e audit, Ig2 alternating Lemma A,
AuditLemmaA.lean pure-Init Lean 4.36.0 proofs (4/4 mutations), and all-l >= 200 large-x Ig1 theorem.
"""
from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"


def test_addendum_cipher_7dd6061_and_d10f19e_verified() -> None:
    data = json.loads((RESULTS / "addendum_7dd6061_d10f19e.json").read_text(encoding="utf-8"))
    c7 = data["cipher_7dd6061_cinf_audit"]
    assert c7["verdict"] == "VERIFIED_PASS"
    assert all(c7["method_checks"].values())
    for c1 in ("28.0033", "28.01", "28.1", "29", "30"):
        assert c7["per_c1_comparison"][c1]["match"] is True
    assert c7["per_c1_comparison"]["28.0033"]["witness_confirmed_strictly_negative"] is True
    assert c7["per_c1_comparison"]["28.0033"]["independent_arb_val_at_296p0625"] < -2.0e-12

    cd = data["cipher_d10f19e_lemma_a_audit"]
    assert cd["verdict"] == "VERIFIED_WITH_SCOPE"
    assert cd["holds_universally_for_all_j_ge_2_and_c1_le_84"] is True
    for c1 in ("28.0033", "28.01", "28.1", "29", "30"):
        row = cd["per_c1_results"][c1]
        assert row["cipher_mu2_exact_match"] is True
        assert Fraction(row["exact_mu2"]) < Fraction(row["exact_mu3"]) < 0
        assert 0.30 < row["ig2_over_ig1_ratio_at_x1"] < 0.32
        assert row["ig2_requires_separate_bound_from_ig1"] is True


def test_addendum_all_l_ge_200_large_x_ig1_arb_theorem() -> None:
    data = json.loads((RESULTS / "addendum_7dd6061_d10f19e.json").read_text(encoding="utf-8"))
    doms = data["all_l_ge_200_large_x_ig1_theorem"]["per_c1_certified_domains"]
    for c1 in ("28.0034", "28.01", "28.1", "29", "30"):
        d = doms[c1]
        assert d["ell_min"] == 200
        assert 0.0 < d["certified_x_crit_at_ell_min"] < 0.15
        assert d["mass_fraction_of_unit_interval_certified_for_all_l_ge_ell_min"] > 0.85
        assert d["K_ibp_rigorous_upper_bound"] < 25.0


def test_addendum_lean_lemma_a_status_and_4_mutations() -> None:
    lean = json.loads((RESULTS / "lean_lemma_a_status.json").read_text(encoding="utf-8"))
    assert lean["lean_version"] == "4.36.0"
    assert lean["imports"] == ["Init"]
    assert lean["returncode"] == 0
    assert lean["warnings"] == 0
    assert lean["sorry_count"] == 0
    assert lean["native_decide_count"] == 0
    assert lean["theorem_count"] == 7
    assert lean["axioms_subset_allowed"] is True
    assert set(lean["used_axioms"]) <= {"propext", "Classical.choice", "Quot.sound"}
    assert lean["mutations_total"] == 4
    assert lean["mutations_rejected"] == 4
