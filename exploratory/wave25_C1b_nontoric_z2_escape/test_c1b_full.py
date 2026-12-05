"""Comprehensive Probe G6 end-to-end verification & exhaustive tamper-rejection test suite for Wave 25 C1b."""
from __future__ import annotations

import json
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

import make_figures as mf
import reproduce as rep
import verdict as v0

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
    assert res_wt["d00_d01_frozen_verified"] == 6
    assert res_wt["d04_artifacts_verified"] == 13
    assert res_wt["zero_import_splits_verified"] == 1400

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
    assert payload["frozen_d00_d01_files_verified"] == 6
    assert payload["explicit_bases_recomputed"] == 8
    assert payload["exhaustive_dp2_dp8_splits_recomputed"] == 1400
    assert payload["half_integer_tadpole_survivors"] == 0
    assert payload["lean_theorems_verified"] == 32
    assert payload["lean_mutations_verified"] == 14


def test_figure_arial_only_and_lean_certificate_hygiene() -> None:
    pdf_path = LANE_DIR / "figures" / "c1b_nontoric_z2_escape_summary.pdf"
    arial_ok, fonts = mf.verify_pdf_arial_only(pdf_path)
    assert arial_ok is True
    assert len(fonts) >= 1
    assert all("arial" in f.lower() for f in fonts)

    g5 = v0.strict_load_file(LANE_DIR / "results" / "g5_lean_status.json")
    assert g5["lean_version"] == "4.36.0"
    assert g5["theorem_count"] == 32
    assert g5["axiom_free_theorem_count"] >= 12
    assert g5["live_mutations_killed"] == 14
    assert g5["zero_imports"] is True
    assert g5["zero_forbidden_tokens"] is True
    assert g5["zero_warnings"] is True
    assert all(set(t["axioms"]).issubset({"propext", "Quot.sound"}) for t in g5["theorems"])
    assert rep.check_hygiene(LANE_DIR) == []


def test_exhaustive_every_leaf_handoff_tamper_rejected() -> None:
    handoff = v0.strict_load_file(LANE_DIR / "wave25_handoff.json")
    n_leaves, n_rejected = rep.run_every_leaf_handoff_tamper_audit(handoff)
    assert n_leaves >= 100
    assert n_rejected == n_leaves

    # Also test extra-key and missing-key rejection
    with_extra = dict(handoff)
    with_extra["extra_injected_field"] = True
    ok_e, _ = rep.verify_handoff_strict(with_extra, handoff)
    assert ok_e is False

    with_missing = dict(handoff)
    del with_missing["open_scope_limits"]
    ok_m, _ = rep.verify_handoff_strict(with_missing, handoff)
    assert ok_m is False


def test_coherent_raw_and_handoff_tamper_rejected(tmp_path: Path) -> None:
    """Coherently mutating a raw result AND rebuilding wave25_handoff.json MUST still fail check_all()."""
    mirror = _copy_lane_gitless(tmp_path / "coherent_tamper")
    g4_path = mirror / "results" / "g4_quantization_tadpole.json"
    g4 = json.loads(g4_path.read_text("utf-8"))
    g4["exhaustive_dp2_dp8_clean_splits_audited"] = 1401
    g4_path.write_text(json.dumps(g4, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    # Coherently update wave25_handoff.json to match tampered g4 SHA & value
    ho_path = mirror / "wave25_handoff.json"
    ho = json.loads(ho_path.read_text("utf-8"))
    ho["raw_results_manifest_sha256"]["results/g4_quantization_tadpole.json"] = rep._sha256_file(g4_path)
    ho["headline_metrics"]["exhaustive_dp2_dp8_clean_splits_audited"] = 1401
    ho_path.write_text(json.dumps(ho, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    with pytest.raises(AssertionError):
        rep.check_all(mirror)


def test_raw_result_and_frozen_custody_single_leaf_tampers_rejected(tmp_path: Path) -> None:
    """Mutating any individual raw result, witness, Lean file, or frozen D00/D01 file fails check_all()."""
    targets = [
        ("results/g1_universal_tau41.json", lambda d: d["baseline_b0_replay"].__setitem__("chi_Y4", "3295")),
        ("results/g2_base_family.json", lambda d: d["bases"][4].__setitem__("fixed_base_component_count", 1)),
        ("results/g3_fourfold_flux_rank.json", lambda d: d["fourfold_bases"][0].__setitem__("allowed_vertical_flux_rank", 3)),
        ("results/g3_rank2_universal_obstruction.json", lambda d: d["universal_proof_summary"].__setitem__("universal_rank_bound", 3)),
        ("results/g4_quantization_tadpole.json", lambda d: d["quantization_audits"][7].__setitem__("n_D3_without_hypercharge", "6828/77")),
        ("results/g4_dp2_dp8_quantization_obstruction.json", lambda d: d["exhaustive_dp2_dp8_scan"].__setitem__("total_half_integer_tadpole_survivors", 1)),
        ("results/g5_lean_status.json", lambda d: d.__setitem__("theorem_count", 31)),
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

    # Frozen D01 file tamper
    mirror_f = _copy_lane_gitless(tmp_path / "frozen_d01_tamper")
    vg_path = mirror_f / "verdict_guarded.py"
    vg_path.write_text(vg_path.read_text("utf-8") + "\n", encoding="utf-8")
    with pytest.raises(AssertionError):
        rep.check_all(mirror_f)
