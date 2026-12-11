"""Verification tests for Wave 59 Track 3A audit receipts, probes, and formal outputs."""
import json
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import probe_formal
import reproduce
import verdict


def _read(name):
    return json.loads((ROOT / "results" / name).read_bytes())


def test_evidence_classifies_consistently():
    ev = _read("evidence.json")
    vd = _read("verdict.json")
    res = verdict.classify(ev)
    assert res == vd
    assert res["verdict"] == verdict.AMENDED
    assert ev["counts"]["target_pytest_passed"] == 45
    assert ev["counts"]["target_files_per_copy"] == 25
    assert ev["counts"]["tamper_cases"] >= 30
    assert ev["counts"]["tamper_accepted"] > 0
    assert ev["counts"]["audit_lean_theorems"] >= 24
    assert ev["counts"]["audit_lean_mutations_killed"] == ev["counts"]["audit_lean_theorems"]
    assert ev["counts"]["target_lean_theorems"] == 27
    assert ev["counts"]["target_lean_mutations_killed"] == 27
    assert ev["counts"]["target_pins_verified"] == 5
    assert ev["counts"]["target_pin_declarations"] == 295
    assert all(v == 0 for v in ev["budget"].values())


def test_probe2_tail_and_eikonal_findings():
    p2 = _read("probe2_positivity.json")
    assert p2["virasoro_shapiro"]["vs_g4"] == pytest.approx(2.4041138063191885, rel=1e-12)
    assert abs(p2["virasoro_shapiro"]["vs_g5_over_g4"]) < 1e-12
    assert p2["virasoro_shapiro"]["negative_r4_slack"] == -1.0
    assert p2["j_le_2_ceiling"]["j_le_2_exact_upper"] == "2496054/1761577"
    assert p2["j_le_2_ceiling"]["required_pole_ratio_exact"] == "56/27"
    assert p2["positivity_and_tail"]["all_b_f0_obstruction_holds"] is True
    ir = p2["positivity_and_tail"]["ir_regulated_positive_hankel"]
    assert ir["all_feasible_and_positive_tail"] is True
    assert ir["asymptotic_log_slope"] > 30.0
    eik = p2["black_disc_and_eikonal"]
    assert eik["black_disc_controls"] == 60
    assert eik["black_disc_pole_min_pct"] == pytest.approx(0.5940, abs=1e-3)
    assert eik["black_disc_pole_max_pct"] == pytest.approx(0.8781, abs=1e-3)
    assert eik["best_eikonal_plus_disc_I0_pct"] > 99.0
    assert eik["pure_h0_disc_eikonal_x4_positive"] is True
    wit = eik["crossing_null_h4_broad_witness"]
    assert wit["strictly_unitary_broad_solution_exists"] is True
    assert abs(wit["x4_residual_after_broad_h4_cancellation"]) < 1e-12
    assert wit["unregulated_mIR_1e3_x4_exceeds_unitarity_ceiling"] is True


def test_probe3_loop_cut_and_c2_bounds():
    p3 = _read("probe3_loop.json")
    cut = p3["massless_1loop_cut"]
    assert cut["log_coefficient"] == pytest.approx(3.992674044, rel=1e-8)
    assert cut["u_nonuniversal_cut"] == pytest.approx(-0.246160475, rel=1e-8)
    assert cut["cut_max_rel_error"] < 1e-11
    assert cut["cut_j0_optical_rel_error"] < 1e-40
    c2 = p3["c2_higher_moment_and_arc_bounds"]
    assert c2["cut_shift_invariance_holds"] is True
    assert c2["higher_moment_c2_sensitivity"] < 1e-11
    assert c2["cauchy_regge_test"]["cauchy_closure_error"] < 1e-12
    assert c2["cauchy_regge_test"]["arc_within_ml_bound"] is True
    assert c2["subquadratic_arc_c2_halfwidth"] < 1.0


def test_probe4_formal_and_strict_pin_validator():
    pins = _read("probe4_pins.json")
    assert probe_formal.validate_saved_pins(pins) is True
    assert pins["all_match_target_pins"] is True
    assert pins["vbm_writes"] == 0
    # Verify our hardened offline pin validator rejects all 5 PR 157 pin bypasses
    bad_dup = json.loads(json.dumps(pins))
    bad_dup["records"] = [bad_dup["records"][0]] * 5
    with pytest.raises(ValueError):
        probe_formal.validate_saved_pins(bad_dup)
    bad_zero = json.loads(json.dumps(pins))
    bad_zero["records"][0]["declarations"] = 0
    with pytest.raises(ValueError):
        probe_formal.validate_saved_pins(bad_zero)
    bad_branch = json.loads(json.dumps(pins))
    bad_branch["records"][0]["url"] = "https://github.com/leanprover-community/mathlib4/blob/main/x.lean"
    with pytest.raises(ValueError):
        probe_formal.validate_saved_pins(bad_branch)
    bad_digest = json.loads(json.dumps(pins))
    bad_digest["records"][0].pop("declarations_sha256")
    with pytest.raises(ValueError):
        probe_formal.validate_saved_pins(bad_digest)
    bad_failed = json.loads(json.dumps(pins))
    bad_failed["failed"] = [{"path": "x"}]
    with pytest.raises(ValueError):
        probe_formal.validate_saved_pins(bad_failed)


def test_counterfactuals_and_figures():
    cf = _read("counterfactuals.json")
    assert len(cf) == 7
    verdicts = {row["verdict"] for row in cf.values()}
    assert verdicts == {verdict.CONFIRMED, verdict.AMENDED, verdict.REFUTED}
    reproduce.figure_checks()
    reproduce.check_hygiene(ROOT)
