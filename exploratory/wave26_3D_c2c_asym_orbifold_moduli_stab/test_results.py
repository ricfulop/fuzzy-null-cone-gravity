"""Result tests for W26-3D (added after the sealed Task 0 gate; the gate files are not edited)."""

from __future__ import annotations

import math
import sys
from pathlib import Path

LANE_DIR = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

import mpmath as mp  # noqa: E402

import reproduce as R  # noqa: E402
from verdict import VERDICT_OBSTRUCTION, evaluate_from_file  # noqa: E402

RES = LANE_DIR / "results"


def _branches():
    return R.read_json(RES / "branches.json")["branches"]


def _by_id(bid):
    return [r for r in _branches() if r["branch_id"] == bid][0]


def test_verdict_is_scoped_obstruction_and_matches_record():
    v = evaluate_from_file(RES / "branches.json")
    assert v["verdict"] == VERDICT_OBSTRUCTION
    assert v["passing_branches"] == []
    stored = R.read_json(RES / "verdict.json")
    assert stored == v


def test_custody_of_frozen_gate():
    ok, _ = R.check_custody()
    assert ok


def test_every_numeric_record_uses_full_basis():
    n_dof = {"DFP_CLASS_0": 14, "DFP_CLASS_1B": 10, "DFP_CLASS_2A": 6}
    count = 0
    for r in _branches():
        if r["vacuum_class"] in ("DS", "ADS", "MINKOWSKI"):
            assert r["n_real_dof"] == n_dof[r["model_class"]]
            assert len(r["mass_eigenvalues"]) == r["n_real_dof"]
            assert all(math.isfinite(x) for x in r["mass_eigenvalues"])
            assert r["stationarity_rel_residual"] <= 1e-20
            count += 1
    assert count >= 20


def test_in_model_point_is_ds_maximum_with_flat_axion():
    r = _by_id("B1_in_model_condensation:DFP_CLASS_0:H_n0_p0")
    assert r["vacuum_class"] == "DS" and r["V0"] > 0
    assert r["n_negative_eigenvalues"] == 7 and r["n_zero_eigenvalues"] == 1
    s_star = math.sqrt(2) / (8 * math.pi ** 2)
    assert abs(r["re_S"] - s_star) < 1e-15
    assert r["g_s"] > 7.4
    assert r["min_im_tau"] == 1.0
    assert r["fterm_ratio_moduli_sum"] < 1e-30


def test_all_in_model_records_obstructed():
    for r in _branches():
        if r["branch_id"].startswith("B1_") and r["vacuum_class"] == "DS":
            assert r["n_negative_eigenvalues"] >= 1
            assert "DINE_SEIBERG_RUNAWAY" in r["obstruction_codes"]


def test_no_ds_minimum_anywhere_and_racetracks_ads():
    minima = 0
    for r in _branches():
        if "V0_sign" in r and r["V0_sign"] != 0 and r["n_negative_eigenvalues"] == 0 and r["n_zero_eigenvalues"] == 0:
            minima += 1
            assert r["V0_sign"] < 0 and r["V0"] < 0
            assert r["vacuum_class"] == "ADS" or r["gate_minkowski_tolerance_applied"] is True
            assert r["mechanism_in_model"] is False
            assert "ADS_ONLY_NO_CONTROLLED_UPLIFT" in r["obstruction_codes"]
            assert r["bf_satisfied"] is True
    assert minima >= 12


def test_flat_branches_have_zero_hessian():
    for bid in ("B0_tree_level:DFP_CLASS_0", "B7_discrete_wilson_lines:class0"):
        r = _by_id(bid)
        assert r["mass_eigenvalues"] == [0.0] * 14 and r["lambda_min"] == 0.0


def test_dterm_scan_respects_strong_coupling_bound():
    r = [x for x in _branches() if x["branch_id"].startswith("B5_")][0]
    assert r["max_stationary_re_S_found"] <= r["re_S_upper_bound"] * (1 + 1e-12)
    assert r["g_s_lower_bound"] > 7.4


def test_live_in_model_point_recompute():
    import branches as B
    mp.mp.dps = B.DPS
    recs, _ = B.branch_B1()
    stored = {r["branch_id"]: r for r in _branches()}
    for rec in recs:
        assert not R.compare_records(rec, stored[rec["branch_id"]]), rec["branch_id"]


def test_single_exponent_lemma_numerically():
    # V proportional to exp(-x)((1+x)^2 + c)/x: derivative sign pattern of the Lean lemma
    def g(x, c):
        return math.exp(-x) * ((1 + x) ** 2 + c) / x
    for c in (-3.0, -2.5, -1.5):
        xs = math.sqrt(-1 - c)
        h = 1e-5
        assert g(xs + h, c) < g(xs, c) and g(xs - h, c) < g(xs, c)
        assert g(xs, c) > 0
    for c in (-1.0, 0.0, 2.0):
        assert all(g(x + 0.01, c) < g(x, c) for x in [0.05 * k for k in range(1, 200)])


def test_lean_certificate_record_and_live_compile():
    rec = R.read_json(RES / "lean_certificate.json")
    assert rec["verified_pass"] and rec["theorem_count"] >= 12
    assert rec["mutations_killed"] == rec["mutations_total"] >= 8
    assert rec["sorry_count"] == 0 and rec["custom_axiom_declarations"] == 0 and rec["imports"] == 0
    import lean_check
    live = lean_check.audit(full_mutations=False)
    assert live["compile_rc"] == 0 and live["warnings"] == 0 and not live["nonstandard_axioms"]
    assert live["lean_sha256"] == rec["lean_sha256"]


def test_hygiene():
    assert R.check_hygiene() == []


def test_manifest():
    assert R.check_manifest() == []
