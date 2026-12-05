"""Comprehensive Probe G6 end-to-end verification & exhaustive tamper-rejection test suite for Wave 25 C1b."""
from __future__ import annotations

import json
from pathlib import Path
import shutil
import subprocess
import sys

import matplotlib
import pytest

import make_figures as mf
import reproduce as rep
import verdict as v0
import verdict_guarded_v3 as vg3

LANE_DIR = Path(__file__).resolve().parent


def _copy_lane_gitless(dst: Path) -> Path:
    """Copy the complete C1b lane into a .git-less temporary directory."""
    ignore = shutil.ignore_patterns("__pycache__", ".pytest_cache", "*.pyc")
    shutil.copytree(LANE_DIR, dst, ignore=ignore)
    return dst


def test_reproduce_check_passes_in_worktree_and_gitless_mirror(tmp_path: Path) -> None:
    res_wt = rep.check_all(LANE_DIR)
    assert res_wt["check_pass"] is True
    assert res_wt["overall_verdict"] == "C1B_OBSTRUCTED_SCOPED_CONSTRUCTION_OR_RANK"
    assert res_wt["d00_d01_d04_frozen_verified"] == 9
    assert res_wt["d06_artifacts_verified"] == 13
    assert res_wt["zero_import_systems_screened"] == 14698
    assert res_wt["zero_import_clean_splits_verified"] == 4254

    mirror = _copy_lane_gitless(tmp_path / "gitless_mirror")
    res_m = rep.check_all(mirror)
    assert res_m == res_wt


def test_standalone_zero_import_crosscheck_subprocess() -> None:
    proc = subprocess.run(
        [sys.executable, "-I", "-B", str(LANE_DIR / "crosscheck_zero_import.py")],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"crosscheck failed:\n{proc.stdout}\n{proc.stderr}"
    payload = json.loads(proc.stdout)
    assert payload["zero_import_crosscheck_pass"] is True
    assert payload["upstream_pins_verified"] == 12
    assert payload["frozen_d00_d01_d04_files_verified"] == 9
    assert payload["explicit_bases_recomputed"] == 8
    assert payload["exhaustive_dp2_dp8_systems_screened"] == 14698
    assert payload["exhaustive_dp2_dp8_chirality_clean_recomputed"] == 4254
    assert payload["clean_n_nonzero"] == 2470
    assert payload["clean_n0_dp2_dp7_and_m1"] == 632
    assert payload["clean_dp8_q0"] == 1152
    assert payload["half_integer_tadpole_survivors"] == 0
    assert payload["anomaly_completed_survivors"] == 0
    assert payload["anomaly_completed_min_doubled_residue"] == "3/4220"
    assert payload["lean_theorems_verified"] == 34
    assert payload["lean_mutations_verified"] == 16


def test_figure_arial_only_deterministic_and_lean_certificate_hygiene(tmp_path: Path) -> None:
    pdf_path = LANE_DIR / "figures" / "c1b_nontoric_z2_escape_summary.pdf"
    png_path = LANE_DIR / "figures" / "c1b_nontoric_z2_escape_summary.png"
    arial_ok, fonts = mf.verify_pdf_arial_only(pdf_path)
    assert arial_ok is True
    assert len(fonts) >= 1
    assert all("arial" in f.lower() for f in fonts)

    # Verify two-run self-determinism & Arial-only fonts on ANY matplotlib version (cipher #10156 MINOR-1, helix #10179),
    # and exact bit-identity against committed figures under the pinned reference matplotlib==3.10.6.
    mirror = _copy_lane_gitless(tmp_path / "fig_det")
    fig_res_1 = mf.build_figure(mirror)
    fig_res_2 = mf.build_figure(mirror)
    assert fig_res_1["figure_arial_only_pass"] is True
    assert fig_res_1["png_sha256"] == fig_res_2["png_sha256"]
    assert fig_res_1["pdf_sha256"] == fig_res_2["pdf_sha256"]
    if matplotlib.__version__ == "3.10.6":
        assert fig_res_1["png_sha256"] == rep._sha256_file(png_path)
        assert fig_res_1["pdf_sha256"] == rep._sha256_file(pdf_path)

    g5 = v0.strict_load_file(LANE_DIR / "results" / "g5_lean_status.json")
    assert g5["lean_version"] == "4.36.0"
    assert g5["theorem_count"] == 34
    assert g5["axiom_free_theorem_count"] >= 15
    assert g5["live_mutations_killed"] == 16
    assert g5["zero_imports"] is True
    assert g5["zero_forbidden_tokens"] is True
    assert g5["zero_warnings"] is True
    assert all(set(t["axioms"]).issubset({"propext", "Quot.sound"}) for t in g5["theorems"])
    assert rep.check_hygiene(LANE_DIR) == []


def test_exhaustive_every_leaf_handoff_tamper_rejected() -> None:
    handoff = v0.strict_load_file(LANE_DIR / "wave25_handoff.json")
    n_leaves, n_rejected = rep.run_every_leaf_handoff_tamper_audit(handoff)
    assert n_leaves >= 110
    assert n_rejected == n_leaves

    with_extra = dict(handoff)
    with_extra["extra_injected_field"] = True
    ok_e, _ = rep.verify_handoff_strict(with_extra, handoff)
    assert ok_e is False

    with_missing = dict(handoff)
    del with_missing["open_scope_limits"]
    ok_m, _ = rep.verify_handoff_strict(with_missing, handoff)
    assert ok_m is False


def test_build_g6_prewrite_guard_preserves_handoff_on_tampered_g4(tmp_path: Path) -> None:
    """Reproduce nickel #9837: tampered G4 causes build_g6_and_handoff() to fail WITHOUT touching disk handoff."""
    mirror = _copy_lane_gitless(tmp_path / "prewrite_guard")
    handoff_before = (mirror / "wave25_handoff.json").read_bytes()
    g6_before = (mirror / "results" / "g6_packaging_status.json").read_bytes()

    g4_path = mirror / "results" / "g4_quantization_tadpole.json"
    g4 = json.loads(g4_path.read_text("utf-8"))
    row = g4["quantization_audits"][0]
    row["hypercharge_flux_squared"] = "5427/2246"
    row["witten_shifted_quantization_integral"] = True
    row["n_D3_integral"] = True
    row["n_D3_nonnegative"] = True
    g4_path.write_text(json.dumps(g4, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    with pytest.raises(AssertionError):
        rep.build_g6_and_handoff(mirror)

    assert (mirror / "wave25_handoff.json").read_bytes() == handoff_before
    assert (mirror / "results" / "g6_packaging_status.json").read_bytes() == g6_before


def test_coherent_raw_and_handoff_tamper_rejected(tmp_path: Path) -> None:
    """Coherently mutating a raw result AND wave25_handoff.json MUST still fail check_all()."""
    mirror = _copy_lane_gitless(tmp_path / "coherent_tamper")
    g4_path = mirror / "results" / "g4_quantization_tadpole.json"
    g4 = json.loads(g4_path.read_text("utf-8"))
    g4["exhaustive_dp2_dp8_clean_splits_audited"] = 4255
    g4_path.write_text(json.dumps(g4, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    ho_path = mirror / "wave25_handoff.json"
    ho = json.loads(ho_path.read_text("utf-8"))
    ho["raw_results_manifest_sha256"]["results/g4_quantization_tadpole.json"] = rep._sha256_file(g4_path)
    ho["headline_metrics"]["exhaustive_dp2_dp8_clean_splits_audited"] = 4255
    ho_path.write_text(json.dumps(ho, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    with pytest.raises(AssertionError):
        rep.check_all(mirror)


def test_raw_result_frozen_custody_and_hygiene_tampers_rejected(tmp_path: Path) -> None:
    """Mutating any raw result, witness, frozen D00/D01/D04 file, or leaking a host path fails check_all()."""
    targets = [
        ("results/g1_universal_tau41.json", lambda d: d["baseline_b0_replay"].__setitem__("chi_Y4", "3295")),
        ("results/g2_base_family.json", lambda d: d["bases"][4].__setitem__("fixed_base_component_count", 1)),
        ("results/g3_fourfold_flux_rank.json", lambda d: d["fourfold_bases"][0].__setitem__("allowed_vertical_flux_rank", 3)),
        ("results/g3_rank2_universal_obstruction.json", lambda d: d["universal_proof_summary"].__setitem__("universal_rank_bound", 3)),
        ("results/g4_quantization_tadpole.json", lambda d: d["quantization_audits"][7].__setitem__("n_D3_without_hypercharge", "6828/77")),
        ("results/g4_dp2_dp8_quantization_obstruction.json", lambda d: d["exhaustive_dp2_dp8_scan"].__setitem__("total_half_integer_tadpole_survivors", 1)),
        ("results/g5_lean_status.json", lambda d: d.__setitem__("theorem_count", 33)),
        ("results/g6_packaging_status.json", lambda d: d.__setitem__("handoff_leaves_tested", 99)),
    ]
    for idx, (rel, mutator) in enumerate(targets):
        mirror = _copy_lane_gitless(tmp_path / f"raw_tamper_{idx}")
        p = mirror / rel
        doc = json.loads(p.read_text("utf-8"))
        mutator(doc)
        p.write_text(json.dumps(doc, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        with pytest.raises(AssertionError):
            rep.check_all(mirror)

    # Frozen D04 file tamper (verdict_guarded_v2.py)
    mirror_f = _copy_lane_gitless(tmp_path / "frozen_d04_tamper")
    vg2_path = mirror_f / "verdict_guarded_v2.py"
    vg2_path.write_text(vg2_path.read_text("utf-8") + "\n", encoding="utf-8")
    with pytest.raises(AssertionError):
        rep.check_all(mirror_f)

    # Host-path hygiene tamper (cipher #9822 / swift-pyrite #9840)
    mirror_h = _copy_lane_gitless(tmp_path / "host_path_tamper")
    rep_md = mirror_h / "report.md"
    rep_md.write_text(rep_md.read_text("utf-8") + "\n" + "/" + "Users/fake/path\n", encoding="utf-8")
    with pytest.raises(AssertionError):
        rep.check_all(mirror_h)


def test_b7_projected_360_79_negative_control_rejected(tmp_path: Path) -> None:
    """Negative control (helix #10127, calcite #10161): B7 projected norm 360/79 & tadpole 7009/79 -> GATE_ERROR."""
    mirror = _copy_lane_gitless(tmp_path / "b7_proj_360_79")
    g4_path = mirror / "results" / "g4_quantization_tadpole.json"
    g4 = json.loads(g4_path.read_text("utf-8"))
    b7 = g4["quantization_audits"][7]
    b7["G4_squared_algebraic"] = "360/79"
    b7["n_D3_without_hypercharge"] = "7009/79"
    b7["bounded_coset_residue"] = "57/79"
    b7["bounded_coset_m_max"] = 88
    b7.pop("horizontal_orthogonal_flux_coset", None)
    g4_path.write_text(json.dumps(g4, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    manifest = {rel: rep._sha256_file(mirror / rel) for rel in vg3.RAW_RESULT_KEYS}
    res = vg3.evaluate_from_result_files_v3(manifest, mirror, gate_dir=mirror)
    assert res["overall_verdict"] == "GATE_ERROR"
    assert any("3x3 chirality Gram M solve 360/77" in e for e in res["errors"])
    assert any("g4 witness values mismatch g4 on B7_BlL4_BlL3_B0_dP4_FlatOptB" in e for e in res["errors"])
