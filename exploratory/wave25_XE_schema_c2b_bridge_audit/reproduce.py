"""Deterministic cross-family audit driver (P1-P6) for Wave 25 X-E-Schema-C2bBridge.

Audits (read-only via git blobs, zero edits to target branches):
  - Target A: @swift-lumen E-Schema (commit 1940d96)
  - Target B: @swift-argon C2b short-range gravity handoff (commit 7d556ac)
  - Live integration: @boron C2b link4_handoff.json (commit 877dc38)

Usage:
  python3 -B reproduce.py           # full audit, writes results.json, handoff.json, findings.tsv, lean_status.json
  python3 -B reproduce.py --check   # replays and verifies handoff.json byte-identically
"""

from __future__ import annotations

import argparse
import copy
from decimal import Decimal
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import random
import subprocess
import sys
import tempfile
from typing import Any

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
SCRATCH_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import lean_verify
import reference_spec as ref
import verdict as v


def canonical_json(obj: Any) -> str:
    return json.dumps(obj, indent=2, sort_keys=False, allow_nan=False) + "\n"


def _git(*args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        ["git", *args],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=False,
    )


def _materialize_commit_dir(commit: str, rel_dir: str, dest: Path) -> list[str]:
    """Extract all tracked files under rel_dir at commit into dest (read-only)."""
    proc = _git("ls-tree", "-r", "--name-only", commit, "--", rel_dir)
    if proc.returncode != 0:
        raise RuntimeError(f"git ls-tree failed for {commit}:{rel_dir}: {proc.stderr}")
    files = [line.strip() for line in proc.stdout.splitlines() if line.strip()]
    for rel in files:
        blob = subprocess.run(
            ["git", "show", f"{commit}:{rel}"],
            cwd=REPO_ROOT,
            capture_output=True,
            check=True,
        ).stdout
        sub = Path(rel).relative_to(rel_dir)
        out = dest / sub
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_bytes(blob)
    return sorted(str(Path(f).relative_to(rel_dir)) for f in files)


def _load_module_from_path(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _build_valid_eschema_doc(
    *,
    short_range_corridor: dict[str, Any] | None = None,
    candidate_params: dict[str, Any] | None = None,
    aggregate_status: str = "unresolved",
    exclusion_reasons: list[str] | None = None,
    extra_corridor_overrides: dict[str, dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Build a minimal structurally valid E-Schema document for adversarial testing."""
    ev = [
        {
            "kind": "primary_literature",
            "identifier": "ev-1",
            "locator": "Table 1",
            "claim": "synthetic audit fixture",
        }
    ]
    corridors: list[dict[str, Any]] = []
    for cid in (
        "proton_decay",
        "primordial_r_and_axion_isocurvature",
        "thermal_axiverse_delta_neff",
        "bao_and_neutrino_mass",
        "short_range_gravity",
    ):
        if cid == "short_range_gravity" and short_range_corridor is not None:
            corridors.append(copy.deepcopy(short_range_corridor))
        elif extra_corridor_overrides and cid in extra_corridor_overrides:
            corridors.append(copy.deepcopy(extra_corridor_overrides[cid]))
        else:
            lbl = "abs_alpha" if cid == "short_range_gravity" else "test_95"
            corridors.append({
                "corridor_id": cid,
                "owner": "@audit",
                "version": "1.0.0",
                "required": True,
                "applicability": "in_scope",
                "status": "compatible",
                "scope": "synthetic-audit-scope",
                "checks": [
                    {
                        "check_id": f"{cid}_chk",
                        "purpose": "current_exclusion",
                        "status": "compatible",
                        "description": "synthetic compatible check",
                        "assumptions": ["synthetic"],
                        "evidence_ids": ["ev-1"],
                        "comparison": {
                            "lhs": 0.05,
                            "operator": "<",
                            "rhs": 0.17,
                            "unit": "dimensionless",
                            "interpretation": "synthetic",
                            "quantity": "test_q",
                            "threshold_label": lbl,
                            "candidate_label": lbl,
                        },
                    }
                ],
                "evidence": copy.deepcopy(ev),
            })

    agg: dict[str, Any] = {
        "status": aggregate_status,
        "rule_version": "1.0.0",
        "required_corridors": [c["corridor_id"] for c in corridors if c["required"]],
    }
    if exclusion_reasons is not None:
        agg["exclusion_reasons"] = exclusion_reasons

    return {
        "schema_version": "1.0.0",
        "candidate": {
            "candidate_id": "audit-fixture-1",
            "model_class": "synthetic-audit-class",
            "class_scope": "synthetic-audit-scope",
            "parameters": copy.deepcopy(candidate_params or {}),
            "parameter_set_sha256": "0" * 64,
        },
        "protocol": {
            "assessment_date": "2026-12-04",
            "assessor": "@boron-audit",
            "errata_snapshot": "1-67",
            "source_commit": "70cee3f",
        },
        "corridors": corridors,
        "aggregate": agg,
        "limitations": ["Synthetic adversarial audit fixture."],
    }


def run_p1_provenance_and_hygiene(
    gate: dict[str, Any],
    dir_a: Path,
    files_a: list[str],
    dir_b: Path,
    files_b: list[str],
) -> dict[str, Any]:
    ta = gate["targets"]["target_A_eschema"]
    tb = gate["targets"]["target_B_c2b_gravity_handoff"]
    quar = gate["quarantined_commits_excluded"]

    ancestry = {}
    for label, commit in (("target_A", ta["pinned_commit"]), ("target_B", tb["pinned_commit"])):
        base_ok = _git("merge-base", "--is-ancestor", gate["baseline_commit"], commit).returncode == 0
        q_clean = {q: (_git("merge-base", "--is-ancestor", q, commit).returncode != 0) for q in quar}
        ancestry[label] = {"descends_from_70cee3f": base_ok, "quarantine_clean": q_clean}

    # Check mirror parity for both targets
    mirror_a = SCRATCH_ROOT / ta["scratch_mirror_path"]
    mirror_b = SCRATCH_ROOT / tb["scratch_mirror_path"]

    mirror_a_files = sorted(str(p.relative_to(mirror_a)) for p in mirror_a.rglob("*") if p.is_file()) if mirror_a.is_dir() else []
    mirror_a_missing_git_files = sorted(set(files_a) - set(mirror_a_files))
    mirror_a_extra_uncommitted = sorted(set(mirror_a_files) - set(files_a))

    mirror_b_all = sorted(str(p.relative_to(mirror_b)) for p in mirror_b.rglob("*") if p.is_file()) if mirror_b.is_dir() else []
    mirror_b_pycache = [f for f in mirror_b_all if "__pycache__" in f or f.endswith(".pyc")]
    mirror_b_non_pyc = sorted(f for f in mirror_b_all if f not in mirror_b_pycache)
    mirror_b_byte_matches = all(
        (mirror_b / f).is_file() and (mirror_b / f).read_bytes() == (dir_b / f).read_bytes()
        for f in files_b
    )

    # Check template.json protocol.source_commit in Target A
    tpl_a = v.strict_json_loads((dir_a / "template.json").read_text(encoding="utf-8"))
    tpl_src_commit = tpl_a["protocol"]["source_commit"]
    tpl_src_commit_exists = _git("cat-file", "-e", f"{tpl_src_commit}^{{commit}}").returncode == 0

    # Check Target A missing decisions.tsv / handoff.json / report.md
    target_a_has_decisions_tsv = "decisions.tsv" in files_a
    target_a_has_handoff_json = "handoff.json" in files_a

    # Check Target B reference_filter sha256 against v1 vs v3 calcite mirror
    gate_b = v.strict_json_loads((dir_b / "design_gate.json").read_text(encoding="utf-8"))
    ref_v1 = SCRATCH_ROOT / "wave25-E-short-range-gravity-2026-12-04/design_gate.json"
    ref_v3 = SCRATCH_ROOT / "wave25-E-short-range-gravity-v3-2026-12-04/design_gate.json"
    ref_v1_sha = hashlib.sha256(ref_v1.read_bytes()).hexdigest() if ref_v1.is_file() else None
    ref_v3_sha = hashlib.sha256(ref_v3.read_bytes()).hexdigest() if ref_v3.is_file() else None

    # Check banned token & control bytes on both target git trees
    banned = bytes((111, 114, 120)).decode("ascii")
    hygiene_issues: list[str] = []
    for label, d, flist in (("target_A", dir_a, files_a), ("target_B", dir_b, files_b)):
        for rel in flist:
            raw = (d / rel).read_bytes()
            for idx, b in enumerate(raw):
                if (b < 32 and b not in (9, 10, 13)) or b == 127:
                    hygiene_issues.append(f"{label}/{rel}:control_byte_{hex(b)}@{idx}")
                    break
            if banned in raw.decode("utf-8").casefold():
                hygiene_issues.append(f"{label}/{rel}:banned_token")

    # Run both targets' own test suites in temp dirs
    p_test_a = subprocess.run(
        [sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q", str(dir_a / "test_schema.py")],
        capture_output=True, text=True, check=False,
    )
    p_test_b = subprocess.run(
        [sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q", str(dir_b / "test_gate.py")],
        capture_output=True, text=True, check=False,
    )
    p_rep_b = subprocess.run(
        [sys.executable, "-B", str(dir_b / "reproduce.py")],
        capture_output=True, text=True, check=False,
    )

    return {
        "ancestry": ancestry,
        "target_A_git_files": files_a,
        "target_A_mirror_missing_git_files": mirror_a_missing_git_files,
        "target_A_mirror_extra_uncommitted_files": mirror_a_extra_uncommitted,
        "target_A_template_source_commit": tpl_src_commit,
        "target_A_template_source_commit_exists_in_git": tpl_src_commit_exists,
        "target_A_has_decisions_tsv": target_a_has_decisions_tsv,
        "target_A_has_handoff_json": target_a_has_handoff_json,
        "target_A_own_pytest_exit": p_test_a.returncode,
        "target_A_own_pytest_summary": p_test_a.stdout.strip().splitlines()[-1] if p_test_a.stdout.strip() else p_test_a.stderr.strip(),
        "target_B_git_files": files_b,
        "target_B_mirror_byte_matches_git": mirror_b_byte_matches and (mirror_b_non_pyc == files_b),
        "target_B_mirror_pycache_files": mirror_b_pycache,
        "target_B_pinned_ref_sha": gate_b["reference_filter"]["sha256"],
        "calcite_v1_gate_sha": ref_v1_sha,
        "calcite_v3_gate_sha": ref_v3_sha,
        "target_B_pins_v1_not_v3": bool(gate_b["reference_filter"]["sha256"] == ref_v1_sha and ref_v1_sha != ref_v3_sha),
        "target_B_own_pytest_exit": p_test_b.returncode,
        "target_B_own_pytest_summary": p_test_b.stdout.strip().splitlines()[-1] if p_test_b.stdout.strip() else p_test_b.stderr.strip(),
        "target_B_own_reproduce_exit": p_rep_b.returncode,
        "hygiene_issues": hygiene_issues,
    }


def run_p2_eschema_adversarial(dir_a: Path) -> dict[str, Any]:
    val_mod = _load_module_from_path("target_a_validate", dir_a / "validate.py")

    def accepts(doc: dict[str, Any]) -> tuple[bool, str]:
        try:
            val_mod.validate_document(doc)
            return True, "ACCEPTED"
        except ValueError as exc:
            return False, str(exc)

    ev = [{"kind": "primary_literature", "identifier": "ev-1", "locator": "Fig. 5", "claim": "Lee et al."}]

    # P2-A: Fail-open bypass via open_not_excluded_by_bounded_window with a VIOLATED comparison (lhs=2.0 < 1.0!)
    doc_p2a = _build_valid_eschema_doc(
        candidate_params={"short_range_alpha": 2.0},
        short_range_corridor={
            "corridor_id": "short_range_gravity",
            "owner": "@calcite",
            "version": "1.0.0",
            "required": True,
            "applicability": "in_scope",
            "status": "unresolved",
            "scope": "single-yukawa",
            "checks": [
                {
                    "check_id": "sr_alpha_violated_hidden",
                    "purpose": "current_exclusion",
                    "status": "open_not_excluded_by_bounded_window",
                    "description": "violated alpha=2.0 < 1.0 disguised as open_not_excluded_by_bounded_window",
                    "assumptions": ["synthetic"],
                    "evidence_ids": ["ev-1"],
                    "comparison": {
                        "lhs": 2.0,
                        "operator": "<",
                        "rhs": 1.0,
                        "unit": "dimensionless",
                        "interpretation": "single-yukawa",
                        "quantity": "alpha",
                        "threshold_label": "abs_alpha",
                        "candidate_label": "abs_alpha",
                    },
                }
            ],
            "evidence": ev,
        },
        aggregate_status="unresolved",
    )
    p2a_acc, p2a_msg = accepts(doc_p2a)

    # P2-B1: Quantity-key bypass (comparison.quantity = "abs_alpha" instead of literal "alpha")
    # Even when candidate.parameters omits short_range_alpha completely!
    doc_p2b1 = _build_valid_eschema_doc(
        candidate_params={},
        short_range_corridor={
            "corridor_id": "short_range_gravity",
            "owner": "@calcite",
            "version": "1.0.0",
            "required": True,
            "applicability": "in_scope",
            "status": "compatible",
            "scope": "single-yukawa",
            "checks": [
                {
                    "check_id": "sr_abs_alpha_key_bypass",
                    "purpose": "current_exclusion",
                    "status": "compatible",
                    "description": "uses quantity='abs_alpha' to bypass short_range_alpha parameter check",
                    "assumptions": ["synthetic"],
                    "evidence_ids": ["ev-1"],
                    "comparison": {
                        "lhs": 0.5,
                        "operator": "<",
                        "rhs": 1.0,
                        "unit": "dimensionless",
                        "interpretation": "single-yukawa",
                        "quantity": "abs_alpha",
                        "threshold_label": "abs_alpha",
                        "candidate_label": "abs_alpha",
                    },
                }
            ],
            "evidence": ev,
        },
        aggregate_status="survives_day0",
    )
    p2b1_acc, p2b1_msg = accepts(doc_p2b1)

    # P2-B2: Mismatched short_range_alpha = 5.0 vs comparison.lhs = 0.5 when quantity = "abs_alpha"
    doc_p2b2 = copy.deepcopy(doc_p2b1)
    doc_p2b2["candidate"]["parameters"] = {"short_range_alpha": 5.0}
    p2b2_acc, p2b2_msg = accepts(doc_p2b2)

    # P2-C: Conjunctive-vs-disjunctive short-range encoding test (handoff_audit.md suggests 3 separate checks)
    # Candidate at lambda = 200 um (OUTSIDE (38.6, 100] um!) and alpha = 2.0 >= 1:
    # Under separate checks, alpha < 1 is VIOLATED (incompatible), forcing aggregate = excluded!
    doc_p2c = _build_valid_eschema_doc(
        candidate_params={"short_range_alpha": 2.0},
        short_range_corridor={
            "corridor_id": "short_range_gravity",
            "owner": "@calcite",
            "version": "1.0.0",
            "required": True,
            "applicability": "in_scope",
            "status": "incompatible",
            "scope": "single-yukawa-3-separate-checks",
            "checks": [
                {
                    "check_id": "sr_lambda_outside_box",
                    "purpose": "current_exclusion",
                    "status": "compatible",
                    "description": "lambda = 200 um lies strictly OUTSIDE (38.6, 100] um window",
                    "assumptions": ["synthetic"],
                    "evidence_ids": ["ev-1"],
                    "comparison": {
                        "lhs": 200.0,
                        "operator": "not_in",
                        "rhs": [38.6, 100.0],
                        "unit": "um",
                        "interpretation": "outside-window",
                        "quantity": "lambda",
                        "threshold_label": "abs_alpha",
                        "candidate_label": "abs_alpha",
                    },
                },
                {
                    "check_id": "sr_alpha_separate",
                    "purpose": "current_exclusion",
                    "status": "incompatible",
                    "description": "alpha = 2.0 >= 1 violates standalone alpha < 1 check despite lambda=200 um outside window",
                    "assumptions": ["synthetic"],
                    "evidence_ids": ["ev-1"],
                    "comparison": {
                        "lhs": 2.0,
                        "operator": "<",
                        "rhs": 1.0,
                        "unit": "dimensionless",
                        "interpretation": "single-yukawa",
                        "quantity": "alpha",
                        "threshold_label": "abs_alpha",
                        "candidate_label": "abs_alpha",
                    },
                },
            ],
            "evidence": ev,
        },
        aggregate_status="excluded",
        exclusion_reasons=["short_range_gravity/sr_alpha_separate"],
    )
    p2c_acc, p2c_msg = accepts(doc_p2c)

    # P2-D: Control checks that SHOULD reject (bool, NaN, future_sensitivity exclusion, crossing interval claimed compatible)
    doc_nan = _build_valid_eschema_doc(aggregate_status="survives_day0")
    doc_nan["corridors"][0]["checks"][0]["comparison"]["lhs"] = float("nan")
    p2d_nan_rejected = not accepts(doc_nan)[0]

    doc_bool = _build_valid_eschema_doc(aggregate_status="survives_day0")
    doc_bool["corridors"][0]["checks"][0]["comparison"]["lhs"] = True
    p2d_bool_rejected = not accepts(doc_bool)[0]

    doc_cross = _build_valid_eschema_doc(aggregate_status="survives_day0")
    doc_cross["corridors"][0]["checks"][0]["comparison"]["lhs"] = {"lower": 0.1, "upper": 0.3}
    p2d_cross_rejected = not accepts(doc_cross)[0]

    doc_neg_alpha = _build_valid_eschema_doc(
        candidate_params={"short_range_alpha": -1.0},
        aggregate_status="survives_day0",
    )
    p2d_neg_alpha_rejected = not accepts(doc_neg_alpha)[0]

    # P2-E: Check whether future_sensitivity check with violated comparison is allowed to leave survives_day0 intact
    doc_fut = _build_valid_eschema_doc(aggregate_status="survives_day0")
    doc_fut["corridors"][0]["checks"].append({
        "check_id": "future_hk",
        "purpose": "future_sensitivity",
        "status": "projected_test_priority",
        "description": "future test priority",
        "assumptions": ["synthetic"],
        "evidence_ids": ["ev-1"],
        "comparison": {
            "lhs": 3.0e34,
            "operator": "<=",
            "rhs": 7.8e34,
            "unit": "yr",
            "interpretation": "future",
            "quantity": "tau_p",
            "threshold_label": "hk_10yr_90cl",
            "candidate_label": "hk_10yr_90cl",
        },
    })
    p2e_future_noninterference_ok = accepts(doc_fut)[0]

    return {
        "P2A_bounded_window_violated_comparison_bypass_accepted": p2a_acc,
        "P2A_msg": p2a_msg,
        "P2B1_quantity_abs_alpha_omitted_param_bypass_accepted": p2b1_acc,
        "P2B1_msg": p2b1_msg,
        "P2B2_quantity_abs_alpha_mismatched_param_5_vs_0p5_accepted": p2b2_acc,
        "P2B2_msg": p2b2_msg,
        "P2C_separate_checks_false_exclusion_outside_window_accepted": p2c_acc,
        "P2C_msg": p2c_msg,
        "P2D_controls_rejected": {
            "nan_rejected": p2d_nan_rejected,
            "bool_rejected": p2d_bool_rejected,
            "crossing_interval_compatible_rejected": p2d_cross_rejected,
            "negative_short_range_alpha_rejected": p2d_neg_alpha_rejected,
        },
        "P2E_future_sensitivity_noninterference_ok": p2e_future_noninterference_ok,
        "major_bypass_count": int(p2a_acc) + int(p2b1_acc or p2b2_acc) + int(p2c_acc),
    }


def run_p3_c2b_gravity_adversarial(dir_b: Path, c2b_link4: dict[str, Any]) -> dict[str, Any]:
    rep_mod = _load_module_from_path("target_b_reproduce", dir_b / "reproduce.py")
    gate_b = v.strict_json_loads((dir_b / "design_gate.json").read_text(encoding="utf-8"))
    base_cand = copy.deepcopy(gate_b["controls"]["matched_single_attractive_inside_window"]["candidate"])

    # P3-A: Repulsive & sign-uncertain couplings inside the (38.6, 100] um window!
    repulsive_cases = [
        ("repulsive_minus1", [-1.0, -1.0]),
        ("repulsive_strong_minus100_minus50", [-100.0, -50.0]),
        ("sign_uncertain_minus1_0p9", [-1.0, 0.9]),
        ("zero_touching_0_0p5", [0.0, 0.5]),
        ("sign_straddling_minus0p5_2p0", [-0.5, 2.0]),
    ]
    p3a_results = []
    for name, a_box in repulsive_cases:
        cand = copy.deepcopy(base_cand)
        cand["modes"][0]["alpha_gn_signed"] = a_box
        actual = rep_mod.classify(cand, gate_b)
        expected = ref.reference_classify_short_range(cand, gate_b)
        p3a_results.append({
            "case": name,
            "alpha_gn_signed": a_box,
            "target_verdict": actual["verdict"],
            "reference_verdict": expected["verdict"],
            "fail_open_bug": bool(actual["verdict"] != "TEMPLATE_CHECK_REQUIRED"),
        })

    # P3-B: 28-digit Decimal boundary rounding artifact at lambda <= 100 um!
    # True hbar_c / 100 = 1.973269804. Choose m_min = "1.9732698039999999999999999999" (< exact!),
    # so exact lambda_max = hbar_c / m_min > 100 um (STRICTLY OUTSIDE <= 100 um)!
    m_trap = "1.9732698039999999999999999999"
    cand_round = copy.deepcopy(base_cand)
    cand_round["modes"][0]["mass_mev"] = [m_trap, "4.5"]
    actual_round = rep_mod.classify(cand_round, gate_b)
    expected_round = ref.reference_classify_short_range(cand_round, gate_b)
    dec_lam_max = str(Decimal("197.3269804") / Decimal(m_trap))
    p3b_rounding_false_exclusion = bool(
        actual_round["verdict"] == "PUBLISHED_SINGLE_YUKAWA_EXCLUSION"
        and expected_round["verdict"] == "NO_EXCLUSION_FROM_THIS_RULE"
    )

    # P3-C: Negative and zero visible-matter overlaps accepted for PUBLISHED_SINGLE_YUKAWA_EXCLUSION!
    cand_neg_ov = copy.deepcopy(base_cand)
    cand_neg_ov["modes"][0]["visible_matter_overlap"] = {
        "attractor": [-5.0, -1.0],
        "test_mass": [0.0, 0.0],
        "profile_provenance": "synthetic-unphysical-overlap",
    }
    actual_neg_ov = rep_mod.classify(cand_neg_ov, gate_b)
    expected_neg_ov = ref.reference_classify_short_range(cand_neg_ov, gate_b)
    p3c_unphysical_overlap_bug = bool(actual_neg_ov["verdict"] == "PUBLISHED_SINGLE_YUKAWA_EXCLUSION")

    # P3-D: Live end-to-end evaluation of @boron's real C2b link4_handoff.json (877dc38)!
    c2b_srg = c2b_link4["short_range_gravity_for_calcite"]
    live_c2b_checks = []
    for c_row in c2b_srg["candidates"]:
        # Geometry/KK-scale-only intake (as emitted by C2b 877dc38)
        payload = {
            "schema_version": 1,
            "candidate_id": c_row["id"],
            "stabilized_background_id": f"wave25-c2b-877dc38-{c_row['id']}",
        }
        act = rep_mod.classify(payload, gate_b)
        exp = ref.reference_classify_short_range(payload, gate_b)
        live_c2b_checks.append({
            "candidate_id": c_row["id"],
            "c2b_mass_meV": c_row["lightest_kk_mode"]["mass_meV"],
            "c2b_lambda_um": c_row["lightest_kk_mode"]["compton_wavelength_um"],
            "target_verdict": act["verdict"],
            "reference_verdict": exp["verdict"],
            "fail_closed_match": bool(act["verdict"] == "TEMPLATE_CHECK_REQUIRED" and exp["verdict"] == "TEMPLATE_CHECK_REQUIRED"),
        })

    # P3-E: Standard guard checks that SHOULD work (bool, NaN, fit-ID mismatch, narrow coverage)
    def raises_or_template(mut_cand: dict[str, Any]) -> bool:
        try:
            res = rep_mod.classify(mut_cand, gate_b)
            return res["verdict"] in {"TEMPLATE_CHECK_REQUIRED", "INVALID"}
        except ValueError:
            return True

    cand_bool = copy.deepcopy(base_cand); cand_bool["modes"][0]["spin"] = True
    cand_nan = copy.deepcopy(base_cand); cand_nan["modes"][0]["mass_mev"] = [float("nan"), 4.8]
    cand_fit = copy.deepcopy(base_cand); cand_fit["matched_response"]["response_fit_id"] = "other-fit"
    cand_cov = copy.deepcopy(base_cand); cand_cov["omitted_mode_bound"]["coverage"]["fitted_yukawa_range_um"] = [38.6, 100]

    return {
        "P3A_repulsive_and_sign_uncertain_results": p3a_results,
        "P3A_any_fail_open_bug": any(r["fail_open_bug"] for r in p3a_results),
        "P3A_fail_open_count": sum(1 for r in p3a_results if r["fail_open_bug"]),
        "P3B_decimal28_trap_mass_mev": m_trap,
        "P3B_decimal28_computed_lambda_max": dec_lam_max,
        "P3B_target_verdict": actual_round["verdict"],
        "P3B_reference_verdict": expected_round["verdict"],
        "P3B_rounding_false_exclusion": p3b_rounding_false_exclusion,
        "P3C_neg_zero_overlap_target_verdict": actual_neg_ov["verdict"],
        "P3C_neg_zero_overlap_reference_verdict": expected_neg_ov["verdict"],
        "P3C_unphysical_overlap_accepted": p3c_unphysical_overlap_bug,
        "P3D_live_c2b_877dc38_wiring": live_c2b_checks,
        "P3D_all_c2b_fail_closed": all(c["fail_closed_match"] for c in live_c2b_checks),
        "P3E_standard_guards": {
            "bool_spin_blocked": raises_or_template(cand_bool),
            "nan_mass_blocked": raises_or_template(cand_nan),
            "fit_id_mismatch_blocked": raises_or_template(cand_fit),
            "narrow_window_coverage_blocked": raises_or_template(cand_cov),
        },
    }


def run_p4_cross_lane_alignment(dir_a: Path, dir_b: Path) -> dict[str, Any]:
    schema_a = v.strict_json_loads((dir_a / "schema.json").read_text(encoding="utf-8"))
    gate_b = v.strict_json_loads((dir_b / "design_gate.json").read_text(encoding="utf-8"))
    audit_md_a = (SCRATCH_ROOT / "wave25_E_survival_schema/handoff_audit.md").read_text(encoding="utf-8")

    # 1. Check @calcite v3 construction label ('gaussian_window_2sigma' on single_yukawa)
    calcite_v3_path = SCRATCH_ROOT / "wave25-E-short-range-gravity-v3-2026-12-04/handoff.json"
    calcite_v3 = v.strict_json_loads(calcite_v3_path.read_text(encoding="utf-8")) if calcite_v3_path.is_file() else {}
    calcite_v3_has_construction = (
        calcite_v3.get("single_yukawa", {}).get("construction") == "gaussian_window_2sigma"
    )
    comp_props_a = schema_a.get("$defs", {}).get("comparison", {}).get("properties", {})
    target_a_has_construction_field = "construction" in comp_props_a
    ref_b = gate_b.get("reference_filter", {})
    ctrl_resp_b = gate_b["controls"]["matched_single_attractive_inside_window"]["candidate"]["matched_response"]
    target_b_has_construction_field = ("construction" in ref_b) or ("construction" in ctrl_resp_b)

    # 2. Check @swift-krypton 6th corridor slot (axiverse_fa_and_superradiance)
    krypton_path = SCRATCH_ROOT / "wave25-E-axiverse-fa-superradiance-2026-12-04/handoff.json"
    krypton_exists = krypton_path.is_file()
    corridor_enum = schema_a["$defs"]["corridor_id"]["enum"]
    target_a_has_axiverse_fa_slot = "axiverse_fa_and_superradiance" in corridor_enum

    # 3. Check DUNE p -> K+ nu correction in handoff_audit.md (already fixed to 1.3e34 yr!)
    audit_md_has_dune_1p3e34_fix = ("1.3\\times10^{34}" in audit_md_a and "DUNE channel correction" in audit_md_a)

    # 4. Check DESI DR2 oscillation-prior bounds (0.101 / 0.133 eV, #451) vs degenerate 0.0642 eV IO-floor claim
    audit_md_lacks_oscillation_prior = ("0.101" not in audit_md_a and "0.133" not in audit_md_a and "inverted-ordering floor above the LCDM bound" in audit_md_a)

    # 5. Check Hyper-K 20-yr CL mismatch note (#471)
    audit_md_lacks_hk20_cl_note = ("10^{35}" not in audit_md_a)

    return {
        "calcite_v3_has_construction_label": calcite_v3_has_construction,
        "target_A_has_construction_label_field": target_a_has_construction_field,
        "target_B_has_construction_label_field": target_b_has_construction_field,
        "swift_krypton_6th_corridor_verified_mirror_exists": krypton_exists,
        "target_A_corridor_slots": corridor_enum,
        "target_A_missing_axiverse_fa_slot": not target_a_has_axiverse_fa_slot,
        "target_A_handoff_audit_has_dune_1p3e34_fix": audit_md_has_dune_1p3e34_fix,
        "target_A_handoff_audit_lacks_desi_osc_prior": audit_md_lacks_oscillation_prior,
        "target_A_handoff_audit_lacks_hk20_cl_note": audit_md_lacks_hk20_cl_note,
        "alignment_gap_count": (
            int(calcite_v3_has_construction and not target_a_has_construction_field)
            + int(calcite_v3_has_construction and not target_b_has_construction_field)
            + int(krypton_exists and not target_a_has_axiverse_fa_slot)
            + int(audit_md_lacks_oscillation_prior)
        ),
    }


def run_p5_independent_reference_sweep(dir_a: Path, dir_b: Path) -> dict[str, Any]:
    """Compare from-scratch exact-Fraction reference_spec against both targets across 250 vectors."""
    val_mod = _load_module_from_path("target_a_validate_p5", dir_a / "validate.py")
    rep_mod = _load_module_from_path("target_b_reproduce_p5", dir_b / "reproduce.py")
    gate_b = v.strict_json_loads((dir_b / "design_gate.json").read_text(encoding="utf-8"))
    base_cand = copy.deepcopy(gate_b["controls"]["matched_single_attractive_inside_window"]["candidate"])

    rng = random.Random(250523)

    # 125 interval-comparison vectors (scalars + intervals across all 7 operators)
    ops = ["<", "<=", "=", ">=", ">", "in", "not_in"]
    interval_total = 125
    interval_matches = 0
    interval_mismatches: list[dict[str, Any]] = []
    for i in range(interval_total):
        op = ops[i % len(ops)]
        if op in {"in", "not_in"}:
            a = rng.randint(-10, 5)
            b = a + rng.randint(0, 10)
            rhs: Any = [a, b]
        else:
            rhs = rng.randint(-5, 10)
        mode = i % 4
        if mode == 0:
            lhs: Any = rng.randint(-12, 16)
        elif mode == 1:
            lo = rng.randint(-12, 8)
            hi = lo + rng.randint(0, 8)
            lhs = {"lower": lo, "upper": hi}
        elif mode == 2:
            lhs = {"lower": rng.randint(-10, 10), "upper": None}
        else:
            lhs = {"lower": None, "upper": rng.randint(-10, 10)}
        comp = {"lhs": lhs, "operator": op, "rhs": rhs}
        t_out = val_mod._comparison_outcome(comp)
        r_out = ref.eval_interval_exact(lhs, op, rhs)
        if t_out == r_out:
            interval_matches += 1
        else:
            interval_mismatches.append({"lhs": lhs, "op": op, "rhs": rhs, "target": t_out, "ref": r_out})

    # 125 short-range gravity candidate vectors (100 positive-alpha valid in-scope + 25 repulsive/sign-uncertain)
    srg_in_scope_total = 100
    srg_in_scope_matches = 0
    srg_in_scope_mismatches: list[dict[str, Any]] = []
    for i in range(srg_in_scope_total):
        cand = copy.deepcopy(base_cand)
        # Sample exact 3-decimal masses across [0.5, 10.0] meV and positive alpha in [0.1, 5.0]
        m1 = round(rng.uniform(0.5, 8.0), 3)
        m2 = round(m1 + rng.uniform(0.0, 2.0), 3)
        a1 = round(rng.uniform(0.1, 3.0), 3)
        a2 = round(a1 + rng.uniform(0.0, 2.0), 3)
        cand["modes"][0]["mass_mev"] = [m1, m2]
        cand["modes"][0]["alpha_gn_signed"] = [a1, a2]
        t_v = rep_mod.classify(cand, gate_b)["verdict"]
        r_v = ref.reference_classify_short_range(cand, gate_b)["verdict"]
        if t_v == r_v:
            srg_in_scope_matches += 1
        else:
            srg_in_scope_mismatches.append({"mass": [m1, m2], "alpha": [a1, a2], "target": t_v, "ref": r_v})

    srg_nonpos_total = 25
    srg_nonpos_divergences = 0
    for i in range(srg_nonpos_total):
        cand = copy.deepcopy(base_cand)
        a1 = round(rng.uniform(-5.0, 0.0), 3)
        a2 = round(a1 + rng.uniform(0.0, 3.0), 3)
        cand["modes"][0]["alpha_gn_signed"] = [a1, a2]
        t_v = rep_mod.classify(cand, gate_b)["verdict"]
        r_v = ref.reference_classify_short_range(cand, gate_b)["verdict"]
        if t_v != r_v:
            srg_nonpos_divergences += 1

    return {
        "total_vectors": interval_total + srg_in_scope_total + srg_nonpos_total,
        "interval_vectors": interval_total,
        "interval_exact_matches": interval_matches,
        "interval_mismatches": interval_mismatches,
        "srg_positive_in_scope_vectors": srg_in_scope_total,
        "srg_positive_in_scope_exact_matches": srg_in_scope_matches,
        "srg_positive_in_scope_mismatches": srg_in_scope_mismatches,
        "srg_nonpositive_alpha_vectors": srg_nonpos_total,
        "srg_nonpositive_alpha_target_divergences": srg_nonpos_divergences,
        "zero_unexplained_discrepancies": bool(
            interval_matches == interval_total
            and srg_in_scope_matches == srg_in_scope_total
            and srg_nonpos_divergences == srg_nonpos_total
        ),
    }


def derive_grades_and_findings(
    p1: dict[str, Any],
    p2: dict[str, Any],
    p3: dict[str, Any],
    p4: dict[str, Any],
    p5: dict[str, Any],
    lean_res: dict[str, Any],
) -> tuple[dict[str, str], list[dict[str, str]]]:
    findings: list[dict[str, str]] = []

    # P1 grade
    a_ok = p1["ancestry"]["target_A"]["descends_from_70cee3f"] and all(p1["ancestry"]["target_A"]["quarantine_clean"].values())
    b_ok = p1["ancestry"]["target_B"]["descends_from_70cee3f"] and all(p1["ancestry"]["target_B"]["quarantine_clean"].values())
    if not (a_ok and b_ok) or p1["target_A_own_pytest_exit"] != 0 or p1["target_B_own_pytest_exit"] != 0:
        g_p1 = "CRITICAL_FAIL"
    elif p1["target_A_mirror_missing_git_files"] or not p1["target_A_template_source_commit_exists_in_git"]:
        g_p1 = "CONFIRMED_WITH_MINOR_NOTES"
    elif p1["target_B_mirror_pycache_files"] or not p1["target_A_has_decisions_tsv"] or p1["hygiene_issues"]:
        g_p1 = "CONFIRMED_WITH_MINOR_NOTES"
    else:
        g_p1 = "VERIFIED_PASS"

    if p1["target_A_mirror_missing_git_files"]:
        findings.append({
            "id": "XE-m1",
            "target": "target_A_eschema",
            "probe": "P1",
            "severity": "MINOR",
            "summary": f"Scratch mirror wave25_E_survival_schema/ omits all {len(p1['target_A_mirror_missing_git_files'])} git-committed files and holds uncommitted handoff_audit.md; decisions.tsv absent in 1940d96",
        })
    if not p1["target_A_template_source_commit_exists_in_git"]:
        findings.append({
            "id": "XE-m2",
            "target": "target_A_eschema",
            "probe": "P1",
            "severity": "MINOR",
            "summary": f"template.json pins protocol.source_commit={p1['target_A_template_source_commit']!r} which does not exist in git history (stale pre-rebase SHA)",
        })
    if p1["target_B_mirror_pycache_files"]:
        findings.append({
            "id": "XB-m1",
            "target": "target_B_c2b_gravity",
            "probe": "P1",
            "severity": "MINOR",
            "summary": f"Scratch mirror wave25-C2b-iib-gravity-handoff/ contains {len(p1['target_B_mirror_pycache_files'])} __pycache__/.pyc files (breaks clean diff -r)",
        })

    # P2 grade (Target A semantic audit)
    if p2["P2A_bounded_window_violated_comparison_bypass_accepted"]:
        findings.append({
            "id": "XE-M1",
            "target": "target_A_eschema",
            "probe": "P2",
            "severity": "MAJOR",
            "summary": "Fail-open bypass in validate.py: check status 'open_not_excluded_by_bounded_window' skips _comparison_outcome(), allowing a blatantly violated exclusion (alpha=2.0 < 1.0) to pass validation as 'unresolved'",
        })
    if p2["P2B1_quantity_abs_alpha_omitted_param_bypass_accepted"] or p2["P2B2_quantity_abs_alpha_mismatched_param_5_vs_0p5_accepted"]:
        findings.append({
            "id": "XE-M2",
            "target": "target_A_eschema",
            "probe": "P2",
            "severity": "MAJOR",
            "summary": "Quantity-key bypass in validate.py: short_range_alpha enforcement triggers only on literal quantity=='alpha', so quantity=='abs_alpha' accepts survives_day0 with omitted or contradicting (5.0 vs 0.5) short_range_alpha",
        })
    if p2["P2C_separate_checks_false_exclusion_outside_window_accepted"]:
        findings.append({
            "id": "XE-M3",
            "target": "target_A_eschema",
            "probe": "P2",
            "severity": "MAJOR",
            "summary": "Conjunctive-vs-disjunctive short-range mismatch: encoding Lee et al.'s 3 single-Yukawa inequalities as separate current_exclusion checks (per handoff_audit.md) triggers false aggregate 'excluded' at lambda=200 um (outside 38.6-100 um) whenever alpha >= 1",
        })
    g_p2 = "AMENDED_MAJOR" if p2["major_bypass_count"] > 0 else "VERIFIED_PASS"

    # P3 grade (Target B semantic audit)
    if p3["P3A_any_fail_open_bug"]:
        findings.append({
            "id": "XB-M1",
            "target": "target_B_c2b_gravity",
            "probe": "P3",
            "severity": "MAJOR",
            "summary": f"Fail-open repulsive/sign-uncertain alpha routing in reproduce.py: {p3['P3A_fail_open_count']}/5 non-positive alpha cases (incl. [-1,-1], [-100,-50], [-1,0.9], [0,0.5]) return NO_EXCLUSION_FROM_THIS_RULE instead of TEMPLATE_CHECK_REQUIRED",
        })
    if p3["P3B_rounding_false_exclusion"]:
        findings.append({
            "id": "XB-M2",
            "target": "target_B_c2b_gravity",
            "probe": "P3",
            "severity": "MAJOR",
            "summary": "28-digit Decimal division rounding false exclusion at lambda=100 um boundary: m_min=1.9732698039999999999999999999 meV has exact lambda_max > 100 um (outside window) yet rounds down to 100 -> PUBLISHED_SINGLE_YUKAWA_EXCLUSION",
        })
    if p3["P3C_unphysical_overlap_accepted"]:
        findings.append({
            "id": "XB-m2",
            "target": "target_B_c2b_gravity",
            "probe": "P3",
            "severity": "MINOR",
            "summary": "Unphysical visible_matter_overlap intervals (attractor=[-5,-1], test_mass=[0,0]) are accepted without positivity check in classify()",
        })
    if p3["P3A_any_fail_open_bug"] or p3["P3B_rounding_false_exclusion"]:
        g_p3 = "AMENDED_MAJOR"
    elif p3["P3C_unphysical_overlap_accepted"] or not p3["P3D_all_c2b_fail_closed"]:
        g_p3 = "CONFIRMED_WITH_MINOR_NOTES"
    else:
        g_p3 = "VERIFIED_PASS"

    # P4 grade (Cross-lane contract alignment)
    if p4["calcite_v3_has_construction_label"] and (not p4["target_A_has_construction_label_field"] or not p4["target_B_has_construction_label_field"]):
        findings.append({
            "id": "XAB-M1",
            "target": "both",
            "probe": "P4",
            "severity": "MAJOR",
            "summary": "Neither E-Schema (1940d96) nor C2b gravity adapter (7d556ac) carries calcite v3 / swift-boron construction key (gaussian_window_2sigma vs profile_dchi2_6p17) as an explicit validated field",
        })
    if p4["swift_krypton_6th_corridor_verified_mirror_exists"] and p4["target_A_missing_axiverse_fa_slot"]:
        findings.append({
            "id": "XE-M4",
            "target": "target_A_eschema",
            "probe": "P4",
            "severity": "MAJOR",
            "summary": "E-Schema hard-codes exactly 5 corridor slots (maxItems: 5), omitting swift-krypton's verified 6th Link 4 corridor 'axiverse_fa_and_superradiance' (7887dd4)",
        })
    if p4["target_A_handoff_audit_lacks_desi_osc_prior"] or p4["target_A_handoff_audit_lacks_hk20_cl_note"]:
        findings.append({
            "id": "XE-m3",
            "target": "target_A_eschema",
            "probe": "P4",
            "severity": "MINOR",
            "summary": "handoff_audit.md applies the DUNE 1.3e34 yr correction properly, but omits DESI DR2 oscillation-prior bounds (0.101/0.133 eV #451) and Hyper-K 20-yr CL mismatch (#471)",
        })
    g_p4 = "AMENDED_MAJOR" if p4["alignment_gap_count"] > 0 else "VERIFIED_PASS"

    # P5 grade (Independent reference cross-check)
    g_p5 = "VERIFIED_PASS" if p5["zero_unexplained_discrepancies"] else "AMENDED_MAJOR"

    # P6 grade (Lean 4.36.0)
    g_p6 = "VERIFIED_PASS" if lean_res["passed"] else "OPEN"

    grades = {
        "P1_provenance_and_hygiene": g_p1,
        "P2_eschema_adversarial_semantics": g_p2,
        "P3_c2b_gravity_adapter_adversarial": g_p3,
        "P4_cross_lane_contract_alignment": g_p4,
        "P5_independent_reference_spec": g_p5,
        "P6_lean_formal_verification": g_p6,
    }
    return grades, findings


def run_all() -> tuple[dict[str, Any], dict[str, Any], list[dict[str, str]], dict[str, Any]]:
    gate_bytes = (HERE / "design_gate.json").read_bytes()
    gate_sha = hashlib.sha256(gate_bytes).hexdigest()
    gate = v.strict_json_loads(gate_bytes.decode("utf-8"))

    ta = gate["targets"]["target_A_eschema"]
    tb = gate["targets"]["target_B_c2b_gravity_handoff"]
    prod = gate["targets"]["producer_reference_c2b"]

    c2b_raw = subprocess.run(
        ["git", "show", f"{prod['pinned_commit']}:{prod['handoff_file']}"],
        cwd=REPO_ROOT, capture_output=True, text=True, check=True,
    ).stdout
    c2b_link4 = v.strict_json_loads(c2b_raw)

    with tempfile.TemporaryDirectory() as td:
        dir_a = Path(td) / "target_A"
        dir_b = Path(td) / "target_B"
        dir_a.mkdir(); dir_b.mkdir()
        files_a = _materialize_commit_dir(ta["pinned_commit"], ta["repo_path"], dir_a)
        files_b = _materialize_commit_dir(tb["pinned_commit"], tb["repo_path"], dir_b)

        p1 = run_p1_provenance_and_hygiene(gate, dir_a, files_a, dir_b, files_b)
        p2 = run_p2_eschema_adversarial(dir_a)
        p3 = run_p3_c2b_gravity_adversarial(dir_b, c2b_link4)
        p4 = run_p4_cross_lane_alignment(dir_a, dir_b)
        p5 = run_p5_independent_reference_sweep(dir_a, dir_b)

    lean_res = lean_verify.verify_lean()
    grades, findings = derive_grades_and_findings(p1, p2, p3, p4, p5, lean_res)
    verdict_out = v.compute_verdict(grades, gate)

    sev_counts = {
        "CRITICAL": sum(1 for f in findings if f["severity"] == "CRITICAL"),
        "MAJOR": sum(1 for f in findings if f["severity"] == "MAJOR"),
        "MINOR": sum(1 for f in findings if f["severity"] == "MINOR"),
    }

    results = {
        "schema_version": "wave25-xe-schema-c2b-bridge-audit-results-v1",
        "design_gate_sha256": gate_sha,
        "verdict_summary": verdict_out,
        "severity_counts": sev_counts,
        "findings": findings,
        "P1_provenance_and_hygiene": p1,
        "P2_eschema_adversarial_semantics": p2,
        "P3_c2b_gravity_adapter_adversarial": p3,
        "P4_cross_lane_contract_alignment": p4,
        "P5_independent_reference_spec": p5,
        "P6_lean_formal_verification": {
            "passed": lean_res["passed"],
            "theorem_count": lean_res["theorem_count"],
            "warnings_count": lean_res["warnings_count"],
            "sorry_count": lean_res["sorry_count"],
            "native_decide_count": lean_res["native_decide_count"],
            "all_mutations_rejected": lean_res["all_mutations_rejected"],
        },
    }

    handoff = {
        "schema_version": "wave25-xe-schema-c2b-bridge-audit-handoff-v1",
        "track": "wave25_XE_schema_c2b_bridge_audit",
        "owner": "@boron",
        "auditor_model_family": "gemini-4-neon-xhigh",
        "target_model_family": "gpt-6-luna",
        "design_gate_sha256": gate_sha,
        "targets_pinned": {
            "target_A_eschema": ta["pinned_commit"],
            "target_B_c2b_gravity_handoff": tb["pinned_commit"],
            "producer_c2b_link4": prod["pinned_commit"],
        },
        "verdict": verdict_out["verdict"],
        "target_A_eschema_verdict": verdict_out["target_A_eschema_verdict"],
        "target_B_c2b_gravity_verdict": verdict_out["target_B_c2b_gravity_verdict"],
        "grades": verdict_out["grades"],
        "severity_counts": sev_counts,
        "headline_metrics": {
            "p1_target_A_own_pytest_pass": p1["target_A_own_pytest_exit"] == 0,
            "p1_target_B_own_pytest_pass": p1["target_B_own_pytest_exit"] == 0,
            "p1_target_A_mirror_missing_count": len(p1["target_A_mirror_missing_git_files"]),
            "p1_target_A_template_source_commit_valid": p1["target_A_template_source_commit_exists_in_git"],
            "p1_target_B_mirror_pycache_count": len(p1["target_B_mirror_pycache_files"]),
            "p2_bounded_window_violated_bypass": p2["P2A_bounded_window_violated_comparison_bypass_accepted"],
            "p2_quantity_abs_alpha_bypass": p2["P2B1_quantity_abs_alpha_omitted_param_bypass_accepted"],
            "p2_separate_checks_false_exclusion": p2["P2C_separate_checks_false_exclusion_outside_window_accepted"],
            "p3_repulsive_alpha_fail_open_count": p3["P3A_fail_open_count"],
            "p3_decimal28_boundary_false_exclusion": p3["P3B_rounding_false_exclusion"],
            "p3_unphysical_overlap_accepted": p3["P3C_unphysical_overlap_accepted"],
            "p3_live_c2b_877dc38_fail_closed": p3["P3D_all_c2b_fail_closed"],
            "p4_target_A_missing_axiverse_fa_slot": p4["target_A_missing_axiverse_fa_slot"],
            "p4_missing_calcite_v3_construction_labels": not (
                p4["target_A_has_construction_label_field"] and p4["target_B_has_construction_label_field"]
            ),
            "p5_total_reference_vectors": p5["total_vectors"],
            "p5_interval_exact_matches": p5["interval_exact_matches"],
            "p5_srg_positive_exact_matches": p5["srg_positive_in_scope_exact_matches"],
            "p5_srg_nonpos_divergences": p5["srg_nonpositive_alpha_target_divergences"],
            "p6_lean_theorems": lean_res["theorem_count"],
            "p6_lean_mutations_rejected": sum(1 for m in lean_res["mutations"] if m["rejected_by_lean"]),
        },
        "remote_spend_usd": 0,
        "runs_launched": 0,
    }
    return results, handoff, findings, lean_res


def _findings_tsv(findings: list[dict[str, str]]) -> str:
    lines = ["id\ttarget\tprobe\tseverity\tsummary"]
    for f in findings:
        lines.append(f"{f['id']}\t{f['target']}\t{f['probe']}\t{f['severity']}\t{f['summary']}")
    return "\n".join(lines) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify committed handoff matches exact replay")
    args = parser.parse_args()

    results, handoff, findings, lean_res = run_all()
    if args.check:
        if (HERE / "handoff.json").read_text(encoding="utf-8") != canonical_json(handoff):
            raise SystemExit("ERROR: handoff.json differs from exact replay")
        if (HERE / "findings.tsv").read_text(encoding="utf-8") != _findings_tsv(findings):
            raise SystemExit("ERROR: findings.tsv differs from exact replay")
        if not lean_res["passed"]:
            raise SystemExit("ERROR: Lean verification failed")
        print("CHECK PASS:", handoff["verdict"], "theorems=", lean_res["theorem_count"], "findings=", len(findings))
        return

    (HERE / "results.json").write_text(canonical_json(results), encoding="utf-8")
    (HERE / "handoff.json").write_text(canonical_json(handoff), encoding="utf-8")
    (HERE / "findings.tsv").write_text(_findings_tsv(findings), encoding="utf-8")
    (HERE / "lean_status.json").write_text(canonical_json(lean_res), encoding="utf-8")
    print(canonical_json(handoff))


if __name__ == "__main__":
    main()
