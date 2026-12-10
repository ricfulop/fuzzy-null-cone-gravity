"""End-to-end verification tests for Wave 52 Track 3 audit deliverables."""
from __future__ import annotations

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parents[1]
RESULTS = HERE / "results"
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import verdict as v


def test_hygiene_entire_lane():
    v.hygiene(HERE)


def test_probe_a_replays_and_tampers():
    pa = v.parse((RESULTS / "probe_a.json").read_bytes())
    iso = pa["isolated_replay"]
    assert iso["pr103"]["pytest_passed"] == 44
    assert iso["pr103"]["reproduce_returncode"] == 0
    assert iso["pr103"]["lean_theorems"] == 91
    assert iso["pr103"]["lean_mutations_killed"] == 91
    assert iso["pr103"]["lean_axioms"] == []
    assert iso["pr102"]["pytest_passed"] == 22
    assert iso["pr102"]["full_object_reproduce_returncode"] == 0
    assert iso["pr102"]["lean_theorems"] == 20
    assert iso["pr102"]["lean_mutations_killed"] == 20
    assert pa["pr102_pr103_consistency"]["all_shared_quantities_consistent"] is True

    t38 = pa["tamper_38_replay"]
    assert t38["total_vectors"] == 38
    assert t38["rejected_count"] == 38
    assert t38["caught_by_physical_or_structural_check"] + t38["caught_solely_by_pinned_digest"] == 38

    l4 = pa["level4_tampers"]
    assert l4["total_vectors"] == 10
    assert set(l4["vectors"]) == {f"G{i:02}" for i in range(1, 11)}
    assert l4["survived_verdict_py_count"] == 10
    assert l4["survived_secondary_checker"] == ["G02"]


def test_probe_b_spark_cross_check():
    pb = v.parse((RESULTS / "probe_b.json").read_bytes())
    assert pb["all_scientific_checks_passed"] is True
    assert pb["ledger"]["host"] == "spark-0808"
    assert pb["ledger"]["architecture"] == "aarch64"
    assert pb["ledger"]["paid_usd"] == 0
    assert 0 < pb["ledger"]["archive_gzip_bytes"] < 2_500_000
    assert pb["rge18"]["points_evaluated"] == 18
    assert pb["rge18"]["split_passes"] == 9
    assert pb["rge18"]["control_passes"] == 0
    assert pb["amd98"]["total_scores"] == 98
    assert pb["amd98"]["status_matches"] == 98
    assert pb["amd98"]["bounds_sha256"] == v.GATE["amd_bounds_sha256"]
    assert pb["klt50"]["total_blocks"] == 50
    assert pb["klt50"]["exact_rational_psd_blocks"] == 50
    assert pb["klt50"]["n1_J3_normalized_determinant"] == "1/72"
    assert pb["species11"]["total_roots"] == 11
    assert abs(pb["species11"]["alpha_1000p5_mass_over_MP"] - 0.00430828470419949) < 1e-10
    assert pb["area_kA"]["areas_checked"] == 15
    assert pb["no2to2_hp"]["max_rel_spread_across_5_solvers"] <= 1e-8
    assert pb["no2to2_hp"]["rel_diff_radau_ultra_vs_pr103"] <= 1e-6
    assert pb["no2to2_hp"]["reproduced_bdf_div0_fallback_calls"] == 6
    fp = pb["no2to2_hp"]["fortran_lsoda_diagnostic_probes"]
    assert fp["no2to2_lsoda"]["lsoda_warning_line_count"] == 0
    assert fp["kinetic_lsoda"]["lsoda_warning_line_count"] > 0
    assert any("BDF_CAUGHT_WARNING" in ln for ln in fp["no2to2_bdf_werror"]["stdout_lines"])


def test_probe_c_gigalean_lean_and_regulators():
    pc = v.parse((RESULTS / "probe_c.json").read_bytes())
    gl = pc["gigalean"]
    assert gl["mode"] == "read_only_get_only"
    assert gl["vbm_writes_performed"] == 0
    assert gl["total_records"] == 9
    assert gl["all_signatures_match"] is True
    assert gl["all_zero_sorries"] is True
    assert gl["all_zero_axioms"] is True
    assert gl["external_shas_exact_match"] is True

    l103 = pc["pr103_lean_audit"]
    assert l103["theorems_total"] == 91
    assert l103["zero_axiom_theorems"] == 91
    assert l103["axioms_union"] == []
    assert l103["sorry_count"] == 0
    assert l103["warnings"] == 0
    assert pc["regulator_and_scope_audit"]["all_checks_passed"] is True


def test_probe_d_counterfactuals_and_non_null_verdict():
    pd = v.parse((RESULTS / "probe_d.json").read_bytes())
    vr = v.parse((RESULTS / "verdict.json").read_bytes())
    assert vr == v.reduce(pd["audit_record"])
    assert vr["verdict"] in v.GATE["allowed_verdicts"]
    assert vr["pending"] == []
    assert vr["physical_refutations"] == []
    assert vr["verdict"] == "AMENDED"
    rsets = pd["counterfactuals"]["repair_sets"]
    assert set(rsets) == {"F0", "F1", "F2", "F3", "F123"}
    for row in rsets.values():
        assert row["reducer_sha256"] == v.TARGET_REDUCER_SHA256
        assert row["verdict"] == v.TARGET_PASS
    assert pd["counterfactuals"]["pinned_digest_sensitivity_probe"]["caught_solely_by_pinned_digest"] is True
    assert pd["counterfactuals"]["rge_to_vl_tolerance_mismatch_probe"]["rejected_by_tighter_2e8_vl_tol"] is True


def test_lean_audit_certificate_and_figures_present():
    la = v.parse((RESULTS / "lean_audit.json").read_bytes())
    assert la["version"] == "4.36.0"
    assert la["theorems"] >= v.GATE["lean"]["min_theorems"]
    assert la["semantic_mutations_killed"] == la["theorems"]
    assert la["external_imports"] == 0
    assert la["sorry"] == 0
    assert la["warnings"] == 0
    assert set(la["axioms"]) <= set(v.GATE["lean"]["allowed_axioms"])

    fd = v.parse((RESULTS / "figure_data.json").read_bytes())
    for name in ("01_tamper_and_level4", "02_no2to2_and_species", "03_spark_parity_and_area"):
        assert name in fd
        assert (HERE / "figures" / f"{name}.pdf").is_file()
        assert (HERE / "figures" / f"{name}.png").is_file()
