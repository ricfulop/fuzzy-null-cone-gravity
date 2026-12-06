"""Executable Probes S1-S5 for Wave 25 X-E-Schema-v31 cross-family audit."""
from __future__ import annotations

import copy
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
from decimal import Decimal
from pathlib import Path
from typing import Any

from reference_spec import (
    classify_lee_box_exact,
    exact_comparison_outcome,
    to_exact_fraction,
)
from verdict import dump_strict_json, load_strict_json

ROOT = Path(__file__).resolve().parent
REPO_ROOT = ROOT.parent.parent
SCRATCH_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def _git_bytes(commit: str, rel_path: str) -> bytes:
    return subprocess.run(
        ["git", "show", f"{commit}:{rel_path}"],
        cwd=REPO_ROOT,
        check=True,
        capture_output=True,
    ).stdout


def _extract_target(commit: str, folder: str, tmp_dir: Path) -> Path:
    tar = subprocess.run(
        ["git", "archive", commit, folder],
        cwd=REPO_ROOT,
        check=True,
        capture_output=True,
    ).stdout
    subprocess.run(["tar", "-xf", "-", "-C", str(tmp_dir)], input=tar, check=True)
    return tmp_dir / folder


def _load_validate_module(target_dir: Path):
    import importlib.util

    spec = importlib.util.spec_from_file_location("target_eschema_validate", target_dir / "validate.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["target_eschema_validate"] = mod
    spec.loader.exec_module(mod)
    return mod


def _make_compatible_corridor(cid: str, lhs: Any = Decimal("10"), op: str = "<", rhs: Any = Decimal("20")) -> dict[str, Any]:
    return {
        "corridor_id": cid,
        "owner": "@owner",
        "version": "1.0",
        "required": True,
        "applicability": "in_scope",
        "status": "compatible",
        "scope": "Scoped synthetic check.",
        "checks": [
            {
                "check_id": "chk1",
                "purpose": "current_exclusion",
                "status": "compatible",
                "description": "Synthetic check",
                "assumptions": [],
                "evidence_ids": ["ev1"],
                "comparison": {
                    "lhs": lhs,
                    "operator": op,
                    "rhs": rhs,
                    "unit": "1",
                    "interpretation": "Synthetic bound",
                    "quantity": "q",
                    "threshold_label": "lbl",
                    "candidate_label": "lbl",
                },
            }
        ],
        "evidence": [
            {
                "kind": "peer_artifact",
                "identifier": "ev1",
                "locator": "artifacts/synthetic.json",
                "claim": "Synthetic claim",
            }
        ],
    }


def _make_oos_corridor(cid: str) -> dict[str, Any]:
    return {
        "corridor_id": cid,
        "owner": "@owner",
        "version": "1.0",
        "required": True,
        "applicability": "out_of_scope",
        "status": "not_applicable",
        "scope": "Out of scope",
        "scope_reason": "Declared out of scope",
        "checks": [
            {
                "check_id": "na1",
                "purpose": "current_exclusion",
                "status": "not_applicable",
                "description": "Not applicable",
                "assumptions": [],
            }
        ],
        "evidence": [],
    }


def _make_sr_box_doc(
    base_template: dict[str, Any],
    ref: dict[str, Any],
    alpha_val: Any,
    lambda_val: Any,
    box_status: str,
    *,
    corridor_status: str | None = None,
    unresolved_reason: str | None = None,
    candidate_id: str = "cand-sr",
    param_sha: str = "b" * 64,
    term_count: int = 1,
    template_id: str = "single_attractive_yukawa",
    box_template_id: str = "single_attractive_yukawa",
    apparatus_match: str = "matched",
    extra_params: dict[str, Any] | None = None,
) -> dict[str, Any]:
    doc = copy.deepcopy(base_template)
    doc["candidate"]["candidate_id"] = candidate_id
    doc["candidate"]["model_class"] = "synthetic_single_yukawa"
    doc["candidate"]["parameter_set_sha256"] = param_sha
    doc["candidate"]["short_range_template"] = {
        "template_id": template_id,
        "term_count": term_count,
        "evidence_id": "tpl_ev",
    }
    params: dict[str, Any] = {}
    if alpha_val is not None:
        params["short_range_alpha"] = alpha_val
    if lambda_val is not None:
        params["short_range_lambda_um"] = lambda_val
    if extra_params:
        params.update(extra_params)
    doc["candidate"]["parameters"] = params

    if corridor_status is None:
        corridor_status = "incompatible" if box_status == "incompatible" else "unresolved"

    check: dict[str, Any] = {
        "check_id": "lee_box",
        "purpose": "current_exclusion",
        "status": box_status,
        "description": "Registered Lee 2020 single-Yukawa box",
        "assumptions": [],
        "evidence_ids": ["match_ev", "tpl_ev"],
        "box_exclusion": {
            "reference_id": ref["reference_id"],
            "reference_sha256": ref["source_handoff_sha256"],
            "experiment": ref["rule"]["experiment"],
            "construction": ref["rule"]["construction"],
            "likelihood_convention": ref["rule"]["likelihood_convention"],
            "candidate_sign_convention": ref["rule"]["candidate_sign_convention"],
            "apparatus_match": apparatus_match,
            "candidate_model_id": candidate_id,
            "candidate_template_id": box_template_id,
            "match_evidence_id": "match_ev",
        },
    }
    if box_status == "unresolved":
        check["unresolved_reason"] = unresolved_reason or "interval_straddle"
    if apparatus_match != "matched":
        check["box_exclusion"].pop("match_evidence_id", None)

    doc["corridors"][5] = {
        "corridor_id": "short_range_gravity",
        "owner": "@calcite",
        "version": "v3",
        "required": True,
        "applicability": "in_scope",
        "status": corridor_status,
        "scope": "Matched single-Yukawa box",
        "checks": [check],
        "evidence": [
            {"kind": "peer_artifact", "identifier": "match_ev", "locator": "artifacts/match.json", "claim": "Matched"},
            {"kind": "internal_derivation", "identifier": "tpl_ev", "locator": "artifacts/tpl.json", "claim": "Single term"},
        ],
    }
    if corridor_status == "incompatible":
        doc["aggregate"]["status"] = "excluded"
        doc["aggregate"]["exclusion_reasons"] = ["short_range_gravity/lee_box"]
    else:
        doc["aggregate"]["status"] = "unresolved"
        doc["aggregate"].pop("exclusion_reasons", None)
    return doc


def _accepts(validate_mod: Any, doc: dict[str, Any] | None, *, raw_json: str | None = None) -> tuple[bool, str]:
    try:
        if raw_json is not None:
            parsed = validate_mod.strict_json_loads(raw_json)
            validate_mod.validate_document(parsed)
        else:
            assert doc is not None
            validate_mod.validate_document(doc)
        return (True, "")
    except Exception as exc:
        return (False, f"{type(exc).__name__}: {exc}")


def run_probes_s1_to_s5() -> tuple[dict[str, Any], list[dict[str, Any]]]:
    gate = load_strict_json(ROOT / "design_gate.json")
    target_commit = gate["target"]["commit"]
    target_folder = gate["target"]["folder"]
    pinned_files: dict[str, str] = gate["target"]["pinned_files_sha256"]
    findings: list[dict[str, Any]] = []

    tmp_dir = Path(tempfile.mkdtemp(prefix="xe_schema_v31_audit_"))
    try:
        target_dir = _extract_target(target_commit, target_folder, tmp_dir)

        # ==================== S1: Provenance, Hygiene & Replay ====================
        sha_matches = 0
        sha_mismatches: list[str] = []
        banned_hits: list[str] = []
        control_hits: list[str] = []
        for rel_path, expected_sha in sorted(pinned_files.items()):
            raw = _git_bytes(target_commit, rel_path)
            actual_sha = hashlib.sha256(raw).hexdigest()
            if actual_sha == expected_sha:
                sha_matches += 1
            else:
                sha_mismatches.append(f"{rel_path}: {actual_sha} != {expected_sha}")
            for b in raw:
                if not (b in (9, 10) or (32 <= b <= 126) or b >= 128):
                    control_hits.append(f"{rel_path}:0x{b:02x}")
                    break
            if BANNED_TOKEN in raw.decode("utf-8").lower():
                banned_hits.append(rel_path)

        base_anc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", gate["baseline_commit"], target_commit],
            cwd=REPO_ROOT,
        ).returncode
        quarantine_rcs = {
            q: subprocess.run(
                ["git", "merge-base", "--is-ancestor", q, target_commit],
                cwd=REPO_ROOT,
            ).returncode
            for q in gate["quarantined_commits_must_not_be_ancestors"]
        }

        mirror_source = SCRATCH_ROOT / "wave25_E_survival_schema" / "source"
        mirror_rc = subprocess.run(
            ["diff", "-rq", str(target_dir), str(mirror_source)],
            capture_output=True,
            text=True,
        ).returncode if mirror_source.exists() else -1

        pytest_proc = subprocess.run(
            [sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q", "test_schema.py"],
            cwd=target_dir,
            capture_output=True,
            text=True,
        )
        # Clean __pycache__ generated inside tmp target_dir
        for p in target_dir.rglob("__pycache__"):
            shutil.rmtree(p, ignore_errors=True)
        tpl_proc = subprocess.run(
            [sys.executable, "validate.py", "template.json"],
            cwd=target_dir,
            capture_output=True,
            text=True,
        )

        # Verify short_range_reference.json git pin
        ref_doc = load_strict_json(target_dir / "short_range_reference.json")
        ff_handoff_sha = hashlib.sha256(
            _git_bytes(ref_doc["source_branch_commit"], "exploratory/wave25_E_short_range_gravity/handoff.json")
        ).hexdigest()
        ff_gate_sha = hashlib.sha256(
            _git_bytes(ref_doc["source_branch_commit"], "exploratory/wave25_E_short_range_gravity/design_gate.json")
        ).hexdigest()
        ref_pin_exact = (
            ff_handoff_sha == ref_doc["source_handoff_sha256"]
            and ff_gate_sha == ref_doc["source_gate_sha256"]
        )

        s1_results = {
            "pinned_files_matched": sha_matches,
            "pinned_files_total": len(pinned_files),
            "sha_mismatches": sha_mismatches,
            "baseline_ancestor_rc": base_anc,
            "quarantine_ancestor_rcs": quarantine_rcs,
            "banned_token_hits": banned_hits,
            "control_byte_hits": control_hits,
            "mirror_source_diff_rc": mirror_rc,
            "target_pytest_rc": pytest_proc.returncode,
            "target_pytest_summary": pytest_proc.stdout.strip().splitlines()[-1] if pytest_proc.stdout.strip() else "",
            "validate_template_rc": tpl_proc.returncode,
            "short_range_ref_git_pin_exact": ref_pin_exact,
        }

        validate_mod = _load_validate_module(target_dir)
        base_template = validate_mod.strict_json_loads((target_dir / "template.json").read_text(encoding="utf-8"))

        # ==================== S2: Schema & Parser Boundary Fuzzing ====================
        # Build clean base survives_day0 doc for S2/S4 probes
        def clean_survives_doc() -> dict[str, Any]:
            d = copy.deepcopy(base_template)
            d["candidate"]["candidate_id"] = "cand-clean-01"
            d["candidate"]["model_class"] = "synthetic_class"
            d["candidate"]["parameter_set_sha256"] = "a" * 64
            d["candidate"]["parameters"] = {}
            d["corridors"] = [
                _make_oos_corridor("proton_decay"),
                _make_oos_corridor("primordial_r_and_axion_isocurvature"),
                _make_oos_corridor("thermal_axiverse_delta_neff"),
                _make_oos_corridor("axiverse_fa_and_superradiance"),
                _make_compatible_corridor("bao_and_neutrino_mass"),
                _make_oos_corridor("short_range_gravity"),
            ]
            d["aggregate"]["status"] = "survives_day0"
            return d

        # S2.1 Duplicate JSON keys
        raw_clean = json.dumps(clean_survives_doc(), default=str)
        raw_dup = raw_clean.replace('"status": "survives_day0"', '"status": "unresolved", "status": "survives_day0"')
        dup_ok, _ = _accepts(validate_mod, None, raw_json=raw_dup)

        # S2.2 Non-finite tokens (NaN / Infinity)
        raw_nan = raw_clean.replace('"lhs": "10"', '"lhs": NaN')
        nan_ok, _ = _accepts(validate_mod, None, raw_json=raw_nan)
        raw_inf = raw_clean.replace('"lhs": "10"', '"lhs": Infinity')
        inf_ok, _ = _accepts(validate_mod, None, raw_json=raw_inf)

        # S2.3 Bool smuggling (5 vectors)
        bool_vectors_rejected = 0
        for bname, fn in [
            ("schema_version_bool", lambda d: d.__setitem__("schema_version", True)),
            ("lhs_bool", lambda d: d["corridors"][4]["checks"][0]["comparison"].__setitem__("lhs", True)),
            ("rhs_bool", lambda d: d["corridors"][4]["checks"][0]["comparison"].__setitem__("rhs", False)),
            ("term_count_bool", lambda d: d["candidate"].__setitem__("short_range_template", {"template_id": "single_attractive_yukawa", "term_count": True, "evidence_id": "ev1"})),
            ("axiverse_verified_int", lambda d: (d["candidate"]["parameters"].update({"axiverse_scope_verified": 1, "f_a_GeV": Decimal("1e12"), "is_qcd_axion": True}), d["corridors"].__setitem__(3, _make_compatible_corridor("axiverse_fa_and_superradiance")))),
        ]:
            dm = clean_survives_doc()
            fn(dm)
            ok, _ = _accepts(validate_mod, dm)
            if not ok:
                bool_vectors_rejected += 1

        # S2.4 Raw JSON exact Decimal on '<' (5.89999999999999999999e33 < 5.9e33) & 40-digit box
        d_lt = clean_survives_doc()
        d_lt["corridors"][4]["checks"][0]["comparison"]["lhs"] = 1
        d_lt["corridors"][4]["checks"][0]["comparison"]["rhs"] = 2
        raw_lt = json.dumps(d_lt).replace('"lhs": 1', '"lhs": 5.89999999999999999999e33').replace('"rhs": 2', '"rhs": 5.9e33')
        raw_lt_exact_ok, _ = _accepts(validate_mod, None, raw_json=raw_lt)

        # S2.5 LIVE DEFECT S2-F1: operator '=' collapses exact Decimal via math.isclose
        d_eq_proton = clean_survives_doc()
        d_eq_proton["corridors"][4]["checks"][0]["comparison"]["operator"] = "="
        d_eq_proton["corridors"][4]["checks"][0]["comparison"]["lhs"] = Decimal("5.89999999999999999999e33")
        d_eq_proton["corridors"][4]["checks"][0]["comparison"]["rhs"] = Decimal("5.9e33")
        eq_proton_false_pass, _ = _accepts(validate_mod, d_eq_proton)

        d_eq_inf = clean_survives_doc()
        d_eq_inf["corridors"][4]["checks"][0]["comparison"]["operator"] = "="
        d_eq_inf["corridors"][4]["checks"][0]["comparison"]["lhs"] = Decimal("1e400")
        d_eq_inf["corridors"][4]["checks"][0]["comparison"]["rhs"] = Decimal("2e400")
        eq_inf_false_pass, _ = _accepts(validate_mod, d_eq_inf)

        d_eq_zero = clean_survives_doc()
        d_eq_zero["corridors"][4]["checks"][0]["comparison"]["operator"] = "="
        d_eq_zero["corridors"][4]["checks"][0]["comparison"]["lhs"] = Decimal("1e-350")
        d_eq_zero["corridors"][4]["checks"][0]["comparison"]["rhs"] = Decimal("2e-350")
        eq_zero_false_pass, _ = _accepts(validate_mod, d_eq_zero)

        d_float_mix = clean_survives_doc()
        d_float_mix["corridors"][4]["checks"][0]["comparison"]["operator"] = ">"
        d_float_mix["corridors"][4]["checks"][0]["comparison"]["lhs"] = 38.6  # Python float
        d_float_mix["corridors"][4]["checks"][0]["comparison"]["rhs"] = Decimal("38.6")
        float_gt_dec_false_pass, _ = _accepts(validate_mod, d_float_mix)

        if eq_proton_false_pass or eq_inf_false_pass or eq_zero_false_pass or float_gt_dec_false_pass:
            findings.append(
                {
                    "finding_id": "S2-F1",
                    "probe": "S2_schema_and_parser_boundary_fuzzing",
                    "severity": "MAJOR",
                    "summary": (
                        "validate.py:83,128 uses math.isclose(..., rel_tol=1e-12) for operator '=', "
                        "coercing Decimal to binary64 float and accepting unequal values as compatible: "
                        "Decimal('5.89999999999999999999e33') == Decimal('5.9e33') (1e13 gap), "
                        "Decimal('1e400') == Decimal('2e400') (inf==inf), and Decimal('1e-350') == Decimal('2e-350') (0==0); "
                        "direct API validate_document also evaluates float(38.6) > Decimal('38.6') as True."
                    ),
                }
            )

        # S2.6 LIVE DEFECT S2-F2: Placeholder candidate_id + zero parameter_set_sha256 reaches survives_day0
        d_placeholder = clean_survives_doc()
        d_placeholder["candidate"]["candidate_id"] = base_template["candidate"]["candidate_id"]
        d_placeholder["candidate"]["model_class"] = base_template["candidate"]["model_class"]
        d_placeholder["candidate"]["parameter_set_sha256"] = "0" * 64
        d_placeholder["candidate"]["parameters"] = {"m_a_eV": Decimal("1e-12")}
        placeholder_zero_hash_survives, _ = _accepts(validate_mod, d_placeholder)

        if placeholder_zero_hash_survives:
            findings.append(
                {
                    "finding_id": "S2-F2",
                    "probe": "S2_schema_and_parser_boundary_fuzzing",
                    "severity": "MAJOR",
                    "summary": (
                        "validate.py accepts template.json placeholders (candidate_id='REPLACE_WITH_LINK3_CANDIDATE_ID', "
                        "model_class='REPLACE_WITH_SCOPED_MODEL_CLASS') and unverified zero parameter_set_sha256='0'*64 "
                        "(even with non-empty candidate.parameters) on decisive survives_day0 documents, contradicting README.md:12."
                    ),
                }
            )

        s2_results = {
            "duplicate_json_key_rejected": not dup_ok,
            "nan_token_rejected": not nan_ok,
            "infinity_token_rejected": not inf_ok,
            "bool_smuggling_rejected": bool_vectors_rejected,
            "bool_smuggling_total": 5,
            "raw_json_decimal_lt_5p89999e33_exact": raw_lt_exact_ok,
            "eq_proton_1e13_gap_false_compatible": eq_proton_false_pass,
            "eq_1e400_vs_2e400_false_compatible": eq_inf_false_pass,
            "eq_1e_350_vs_2e_350_false_compatible": eq_zero_false_pass,
            "float_38p6_gt_decimal_38p6_false_compatible": float_gt_dec_false_pass,
            "placeholder_zero_hash_reaches_survives_day0": placeholder_zero_hash_survives,
        }

        # ==================== S3: Short-Range 2D Box & Single-Yukawa Scope ====================
        box_fixtures = validate_mod.strict_json_loads(
            (target_dir / "short_range_box_fixtures.json").read_text(encoding="utf-8")
        )
        owner_box_matches = 0
        owner_box_details: list[dict[str, Any]] = []
        for case in box_fixtures["cases"]:
            a_lo, a_hi = to_exact_fraction(case["alpha"][0]), to_exact_fraction(case["alpha"][1])
            l_lo, l_hi = to_exact_fraction(case["range_um"][0]), to_exact_fraction(case["range_um"][1])
            rel_exact, status_exact = classify_lee_box_exact(a_lo, a_hi, l_lo, l_hi)
            assert rel_exact == case["expected"], f"Owner box fixture {case['id']} mismatch vs exact spec"
            doc_c = _make_sr_box_doc(
                base_template,
                ref_doc,
                {"lower": case["alpha"][0], "upper": case["alpha"][1]},
                {"lower": case["range_um"][0], "upper": case["range_um"][1]},
                status_exact,
                unresolved_reason="interval_straddle" if status_exact == "unresolved" else None,
            )
            ok_exp, _ = _accepts(validate_mod, doc_c)
            # Also verify opposite decisive status is REJECTED
            alt_status = "open_not_excluded_by_bounded_window" if status_exact == "incompatible" else "incompatible"
            doc_alt = _make_sr_box_doc(
                base_template,
                ref_doc,
                {"lower": case["alpha"][0], "upper": case["alpha"][1]},
                {"lower": case["range_um"][0], "upper": case["range_um"][1]},
                alt_status,
            )
            ok_alt, _ = _accepts(validate_mod, doc_alt)
            if ok_exp and not ok_alt:
                owner_box_matches += 1
            owner_box_details.append(
                {
                    "id": case["id"],
                    "alpha": [str(case["alpha"][0]), str(case["alpha"][1])],
                    "range_um": [str(case["range_um"][0]), str(case["range_um"][1])],
                    "exact_relation": rel_exact,
                    "expected_status": status_exact,
                    "target_matches_exact": ok_exp and not ok_alt,
                }
            )

        raw_fixtures = validate_mod.strict_json_loads(
            (target_dir / "short_range_raw_json_fixtures.json").read_text(encoding="utf-8")
        )
        raw_fixture_matches = 0
        raw_fixture_details: list[dict[str, Any]] = []
        for case in raw_fixtures["cases"]:
            parsed_raw = validate_mod.strict_json_loads(case["raw_case"])
            a_lo, a_hi = to_exact_fraction(parsed_raw["alpha"][0]), to_exact_fraction(parsed_raw["alpha"][1])
            l_lo, l_hi = to_exact_fraction(parsed_raw["range_um"][0]), to_exact_fraction(parsed_raw["range_um"][1])
            rel_exact, status_exact = classify_lee_box_exact(a_lo, a_hi, l_lo, l_hi)
            assert rel_exact == case["box_relation"], f"Raw fixture {case['id']} mismatch vs exact spec"
            doc_r = _make_sr_box_doc(
                base_template,
                ref_doc,
                {"lower": parsed_raw["alpha"][0], "upper": parsed_raw["alpha"][1]},
                {"lower": parsed_raw["range_um"][0], "upper": parsed_raw["range_um"][1]},
                status_exact,
                unresolved_reason="interval_straddle" if status_exact == "unresolved" else None,
            )
            ok_r, _ = _accepts(validate_mod, doc_r)
            if ok_r:
                raw_fixture_matches += 1
            raw_fixture_details.append(
                {
                    "id": case["id"],
                    "exact_relation": rel_exact,
                    "expected_status": status_exact,
                    "target_matches_exact": ok_r,
                }
            )

        # Extended exact-Fraction adversarial 2D box matrix (20 cases: 40-digit Decimals, semi-infinite, negative/zero, scope)
        ext_cases = [
            ("dec40_alpha_below_1", Decimal("0." + "9" * 40), Decimal("0." + "9" * 40), Decimal("50"), Decimal("50"), "disjoint", "open_not_excluded_by_bounded_window", None),
            ("dec40_lambda_above_38p6", Decimal("1"), Decimal("1"), Decimal("38.6" + "0" * 38 + "1"), Decimal("50"), "contained", "incompatible", None),
            ("dec40_lambda_above_100", Decimal("1"), Decimal("1"), Decimal("100." + "0" * 38 + "1"), Decimal("100." + "0" * 38 + "1"), "disjoint", "open_not_excluded_by_bounded_window", None),
            ("dec40_lambda_straddle_100", Decimal("1"), Decimal("1"), Decimal("50"), Decimal("100." + "0" * 38 + "1"), "partial_overlap", "unresolved", "interval_straddle"),
            ("semi_inf_alpha_contained", Decimal("1"), None, Decimal("40"), Decimal("100"), "contained", "incompatible", None),
            ("semi_inf_alpha_straddle", Decimal("0.5"), None, Decimal("50"), Decimal("50"), "partial_overlap", "unresolved", "interval_straddle"),
            ("semi_inf_lambda_above_100", Decimal("2"), Decimal("2"), Decimal("100.1"), None, "disjoint", "open_not_excluded_by_bounded_window", None),
            ("semi_inf_lambda_straddle_upper", Decimal("2"), Decimal("2"), Decimal("50"), None, "partial_overlap", "unresolved", "partial_coverage"),
            ("semi_inf_lambda_straddle_below", Decimal("2"), Decimal("2"), Decimal("20"), None, "partial_overlap", "unresolved", "partial_coverage"),
            ("zero_lambda_lower", Decimal("2"), Decimal("2"), Decimal("0"), Decimal("50"), "invalid_domain", "unresolved", "invalid_candidate_input"),
            ("neg_lambda_lower", Decimal("2"), Decimal("2"), Decimal("-5"), Decimal("50"), "invalid_domain", "unresolved", "invalid_candidate_input"),
            ("neg_lambda_both", Decimal("2"), Decimal("2"), Decimal("-20"), Decimal("-10"), "invalid_domain", "unresolved", "invalid_candidate_input"),
            ("neg_alpha_both", Decimal("-5"), Decimal("-1"), Decimal("50"), Decimal("50"), "invalid_domain", "unresolved", "template_scope"),
            ("zero_alpha_straddle", Decimal("0"), Decimal("5"), Decimal("50"), Decimal("50"), "invalid_domain", "unresolved", "template_scope"),
            ("neg_zero_alpha", Decimal("-0.0"), Decimal("-0.0"), Decimal("50"), Decimal("50"), "invalid_domain", "unresolved", "template_scope"),
        ]
        ext_box_matches = 0
        for name, alo, ahi, llo, lhi, exp_rel, exp_st, exp_reason in ext_cases:
            fa_lo = None if alo is None else to_exact_fraction(alo)
            fa_hi = None if ahi is None else to_exact_fraction(ahi)
            fl_lo = None if llo is None else to_exact_fraction(llo)
            fl_hi = None if lhi is None else to_exact_fraction(lhi)
            rel_ex, st_ex = classify_lee_box_exact(fa_lo, fa_hi, fl_lo, fl_hi)
            assert rel_ex == exp_rel and st_ex == exp_st, f"Ext case {name} spec mismatch"
            doc_e = _make_sr_box_doc(
                base_template,
                ref_doc,
                {"lower": alo, "upper": ahi},
                {"lower": llo, "upper": lhi},
                exp_st,
                unresolved_reason=exp_reason,
            )
            ok_e, _ = _accepts(validate_mod, doc_e)
            # Verify cannot force incompatible when expected != incompatible
            doc_bad = _make_sr_box_doc(
                base_template,
                ref_doc,
                {"lower": alo, "upper": ahi},
                {"lower": llo, "upper": lhi},
                "incompatible" if exp_st != "incompatible" else "open_not_excluded_by_bounded_window",
            )
            ok_bad, _ = _accepts(validate_mod, doc_bad)
            if ok_e and not ok_bad:
                ext_box_matches += 1

        # Scope/reference tamper rejections (8 cases)
        scope_tampers_rejected = 0
        scope_tamper_builders = [
            ("term_count_2", lambda: _make_sr_box_doc(base_template, ref_doc, Decimal("5"), Decimal("50"), "incompatible", term_count=2)),
            ("multi_yukawa_template", lambda: _make_sr_box_doc(base_template, ref_doc, Decimal("5"), Decimal("50"), "incompatible", template_id="multiple_yukawa_terms", box_template_id="multiple_yukawa_terms")),
            ("mismatched_template_ids", lambda: _make_sr_box_doc(base_template, ref_doc, Decimal("5"), Decimal("50"), "incompatible", template_id="other", box_template_id="single_attractive_yukawa")),
            ("two_terms_list", lambda: _make_sr_box_doc(base_template, ref_doc, Decimal("5"), Decimal("50"), "incompatible", extra_params={"short_range_yukawa_terms": [{"alpha": Decimal("5")}, {"alpha": Decimal("1")}]})),
            ("unmatched_apparatus", lambda: _make_sr_box_doc(base_template, ref_doc, Decimal("5"), Decimal("50"), "incompatible", apparatus_match="unmatched")),
            ("wrong_ref_sha", lambda: (lambda d: (d["corridors"][5]["checks"][0]["box_exclusion"].__setitem__("reference_sha256", "f" * 64), d)[1])(_make_sr_box_doc(base_template, ref_doc, Decimal("5"), Decimal("50"), "incompatible"))),
            ("signed_positive_likelihood", lambda: (lambda d: (d["corridors"][5]["checks"][0]["box_exclusion"].__setitem__("likelihood_convention", "signed_positive"), d)[1])(_make_sr_box_doc(base_template, ref_doc, Decimal("5"), Decimal("50"), "incompatible"))),
            ("wrong_construction", lambda: (lambda d: (d["corridors"][5]["checks"][0]["box_exclusion"].__setitem__("construction", "profile_dchi2_6p17"), d)[1])(_make_sr_box_doc(base_template, ref_doc, Decimal("5"), Decimal("50"), "incompatible"))),
        ]
        for _, builder in scope_tamper_builders:
            ok_t, _ = _accepts(validate_mod, builder())
            if not ok_t:
                scope_tampers_rejected += 1

        # S3-F1 (MAJOR): Contradictory repulsive term inside 1-element short_range_yukawa_terms accepted as incompatible
        d_s3_f1 = _make_sr_box_doc(
            base_template,
            ref_doc,
            Decimal("5"),
            Decimal("50"),
            "incompatible",
            extra_params={"short_range_yukawa_terms": [{"alpha": Decimal("-5"), "lambda_um": Decimal("50"), "sign": "repulsive"}]},
        )
        s3_f1_repulsive_term_accepted, _ = _accepts(validate_mod, d_s3_f1)
        if s3_f1_repulsive_term_accepted:
            findings.append(
                {
                    "finding_id": "S3-F1",
                    "probe": "S3_short_range_2d_box_and_yukawa_scope",
                    "severity": "MAJOR",
                    "summary": (
                        "validate.py:342-354 checks short_range_yukawa_terms only via isinstance(term_list, list) and len(term_list)==1, "
                        "never verifying the term's sign or consistency with short_range_alpha/short_range_lambda_um: a contradictory "
                        "repulsive entry [{'alpha': -5, 'lambda_um': 50, 'sign': 'repulsive'}] is accepted as incompatible/excluded."
                    ),
                }
            )

        # S3-F2 (MINOR): Inverted short_range_lambda_um [60, 50] silently absorbed as missing_prediction; [null, -10] as partial_coverage
        d_s3_inv_lam = _make_sr_box_doc(
            base_template,
            ref_doc,
            Decimal("5"),
            {"lower": Decimal("60"), "upper": Decimal("50")},
            "unresolved",
            unresolved_reason="missing_prediction",
        )
        s3_f2_inv_lam_accepted, _ = _accepts(validate_mod, d_s3_inv_lam)
        d_s3_neg_unb_lam = _make_sr_box_doc(
            base_template,
            ref_doc,
            Decimal("5"),
            {"lower": None, "upper": Decimal("-10")},
            "unresolved",
            unresolved_reason="partial_coverage",
        )
        s3_f2_neg_unb_accepted, _ = _accepts(validate_mod, d_s3_neg_unb_lam)
        if s3_f2_inv_lam_accepted or s3_f2_neg_unb_accepted:
            findings.append(
                {
                    "finding_id": "S3-F2",
                    "probe": "S3_short_range_2d_box_and_yukawa_scope",
                    "severity": "MINOR",
                    "summary": (
                        "Asymmetric short_range_lambda_um validation (validate.py:368-376 vs 467-484): inverted interval "
                        "{lower: 60, upper: 50} is silently accepted as unresolved_reason='missing_prediction' rather than "
                        "rejected as malformed, and purely negative {lower: null, upper: -10} is tagged 'partial_coverage' "
                        "rather than 'invalid_candidate_input' (both stay fail-closed unresolved)."
                    ),
                }
            )

        s3_results = {
            "owner_box_fixtures_matched": owner_box_matches,
            "owner_box_fixtures_total": len(box_fixtures["cases"]),
            "owner_box_details": owner_box_details,
            "raw_json_fixtures_matched": raw_fixture_matches,
            "raw_json_fixtures_total": len(raw_fixtures["cases"]),
            "raw_fixture_details": raw_fixture_details,
            "extended_exact_box_cases_matched": ext_box_matches,
            "extended_exact_box_cases_total": len(ext_cases),
            "scope_and_reference_tampers_rejected": scope_tampers_rejected,
            "scope_and_reference_tampers_total": len(scope_tamper_builders),
            "s3_f1_contradictory_repulsive_term_accepted": s3_f1_repulsive_term_accepted,
            "s3_f2_inverted_lambda_as_missing_prediction": s3_f2_inv_lam_accepted,
            "s3_f2_negative_unbounded_lambda_as_partial_coverage": s3_f2_neg_unb_accepted,
        }

        # ==================== S4: General Comparisons, Axiverse & Lattice ====================
        # Independent exact rational check across all comparison operators (<, <=, >, >=, in, not_in)
        comp_cases = [
            (Decimal("10"), Decimal("10"), "<", Decimal("10"), "unresolved"),
            (Decimal("10"), Decimal("10"), ">", Decimal("10"), "unresolved"),
            (Decimal("5"), Decimal("10"), "<", Decimal("10"), "unresolved"),
            (Decimal("5"), Decimal("10"), "<=", Decimal("10"), "satisfied"),
            (Decimal("10"), Decimal("15"), ">=", Decimal("10"), "satisfied"),
            (Decimal("10"), Decimal("15"), ">", Decimal("10"), "unresolved"),
            (Decimal("11"), Decimal("15"), ">", Decimal("10"), "satisfied"),
            (Decimal("1"), Decimal("9"), "<", Decimal("10"), "satisfied"),
            (Decimal("10"), Decimal("20"), "in", [Decimal("10"), Decimal("20")], "satisfied"),
            (Decimal("9"), Decimal("20"), "in", [Decimal("10"), Decimal("20")], "unresolved"),
            (Decimal("1"), Decimal("9"), "not_in", [Decimal("10"), Decimal("20")], "satisfied"),
            (Decimal("20"), Decimal("25"), "not_in", [Decimal("10"), Decimal("20")], "unresolved"),
        ]
        comp_exact_matches = 0
        for lo, hi, op, rhs, exp_out in comp_cases:
            rhs_f = (to_exact_fraction(rhs[0]), to_exact_fraction(rhs[1])) if isinstance(rhs, list) else to_exact_fraction(rhs)
            ex = exact_comparison_outcome(to_exact_fraction(lo), to_exact_fraction(hi), op, rhs_f)
            assert ex == exp_out
            actual_out = validate_mod._comparison_outcome({"lhs": {"lower": lo, "upper": hi}, "operator": op, "rhs": rhs})
            if actual_out == ex:
                comp_exact_matches += 1

        # Lattice fail-closed guards (6 negative cases must all be rejected)
        lattice_guards_passed = 0
        # 1. All 6 out_of_scope cannot reach survives_day0
        d_all_oos = clean_survives_doc()
        d_all_oos["corridors"][4] = _make_oos_corridor("bao_and_neutrino_mass")
        if not _accepts(validate_mod, d_all_oos)[0]:
            lattice_guards_passed += 1
        # 2. Future sensitivity violated cannot trigger excluded
        d_fut = clean_survives_doc()
        d_fut["corridors"][4]["checks"].append(
            {
                "check_id": "fut_fail",
                "purpose": "future_sensitivity",
                "status": "beyond_projected_sensitivity",
                "description": "future",
                "assumptions": [],
                "evidence_ids": ["ev1"],
                "comparison": {
                    "lhs": Decimal("10"), "operator": ">", "rhs": Decimal("20"),
                    "unit": "1", "interpretation": "fut", "quantity": "q",
                    "threshold_label": "lbl", "candidate_label": "lbl",
                },
            }
        )
        d_fut_excl = copy.deepcopy(d_fut)
        d_fut_excl["aggregate"]["status"] = "excluded"
        d_fut_excl["aggregate"]["exclusion_reasons"] = ["bao_and_neutrino_mass/fut_fail"]
        if _accepts(validate_mod, d_fut)[0] and not _accepts(validate_mod, d_fut_excl)[0]:
            lattice_guards_passed += 1
        # 3. Axiverse compatible without axiverse_scope_verified=true rejected
        d_ax_no_v = clean_survives_doc()
        d_ax_no_v["candidate"]["parameters"] = {"f_a_GeV": Decimal("1e12"), "is_qcd_axion": True}
        d_ax_no_v["corridors"][3] = _make_compatible_corridor("axiverse_fa_and_superradiance")
        if not _accepts(validate_mod, d_ax_no_v)[0]:
            lattice_guards_passed += 1
        # 4. Axiverse compatible with axiverse_scope_verified=true but NO stabilized pair rejected
        d_ax_no_p = clean_survives_doc()
        d_ax_no_p["candidate"]["parameters"] = {"axiverse_scope_verified": True}
        d_ax_no_p["corridors"][3] = _make_compatible_corridor("axiverse_fa_and_superradiance")
        if not _accepts(validate_mod, d_ax_no_p)[0]:
            lattice_guards_passed += 1
        # 5. Inverted comparison interval rejected
        d_inv_cmp = clean_survives_doc()
        d_inv_cmp["corridors"][4]["checks"][0]["comparison"]["lhs"] = {"lower": Decimal("20"), "upper": Decimal("10")}
        if not _accepts(validate_mod, d_inv_cmp)[0]:
            lattice_guards_passed += 1
        # 6. Label mismatch rejected
        d_lbl = clean_survives_doc()
        d_lbl["corridors"][4]["checks"][0]["comparison"]["candidate_label"] = "other_lbl"
        if not _accepts(validate_mod, d_lbl)[0]:
            lattice_guards_passed += 1

        # S4-F1 (MAJOR): Unbacked out_of_scope escape hatch reaches survives_day0 with evidence=[] even when short_range_alpha=5, lambda=50 (in exclusion box!)
        d_s4_f1_in_box = clean_survives_doc()
        d_s4_f1_in_box["candidate"]["parameters"] = {
            "short_range_alpha": Decimal("5"),
            "short_range_lambda_um": Decimal("50"),
        }
        s4_f1_inbox_oos_survives, _ = _accepts(validate_mod, d_s4_f1_in_box)
        # Contrast with alpha=-5 (blocked by validate.py:479!)
        d_s4_f1_neg = clean_survives_doc()
        d_s4_f1_neg["candidate"]["parameters"] = {"short_range_alpha": Decimal("-5")}
        s4_f1_neg_oos_blocked = not _accepts(validate_mod, d_s4_f1_neg)[0]

        if s4_f1_inbox_oos_survives:
            findings.append(
                {
                    "finding_id": "S4-F1",
                    "probe": "S4_general_comparisons_axiverse_and_lattice",
                    "severity": "MAJOR",
                    "summary": (
                        "Unbacked out_of_scope escape hatch to survives_day0 (validate.py:422-425, 479-484, 495-500; "
                        "schema.json:115-118): 5/6 corridors may be marked applicability='out_of_scope' with evidence=[] "
                        "and still reach survives_day0, even when candidate.parameters carries short_range_alpha=5, "
                        "short_range_lambda_um=50 (inside Lee's exclusion box). Asymmetric with validate.py:479-483, "
                        "which blocks out_of_scope for alpha<=0 but not for positive in-box alpha."
                    ),
                }
            )

        # S4-F2 (MINOR): Axiverse parameter-to-check decoupling & unbacked axiverse_scope_verified boolean
        d_s4_f2 = clean_survives_doc()
        d_s4_f2["candidate"]["parameters"] = {
            "axiverse_scope_verified": True,
            "f_a_GeV": Decimal("1"),
            "is_qcd_axion": True,
        }
        d_s4_f2["corridors"][3] = _make_compatible_corridor(
            "axiverse_fa_and_superradiance", lhs=Decimal("1e16"), op=">", rhs=Decimal("1e12")
        )
        s4_f2_axiverse_decoupled, _ = _accepts(validate_mod, d_s4_f2)
        if s4_f2_axiverse_decoupled:
            findings.append(
                {
                    "finding_id": "S4-F2",
                    "probe": "S4_general_comparisons_axiverse_and_lattice",
                    "severity": "MINOR",
                    "summary": (
                        "axiverse_fa_and_superradiance (validate.py:268-276) does not bind comparison.lhs to "
                        "candidate.parameters (accepts f_a_GeV=1 alongside comparison lhs=1e16) and requires no "
                        "evidence_id backing axiverse_scope_verified=true."
                    ),
                }
            )

        # S4-F3 (MINOR): proton_decay single-check compatible (does not enforce separate dim-6 & dim-5 checks per README.md)
        d_s4_f3 = clean_survives_doc()
        d_s4_f3["corridors"][0] = _make_compatible_corridor(
            "proton_decay", lhs=Decimal("1e35"), op=">", rhs=Decimal("2.4e34")
        )
        s4_f3_proton_single_check, _ = _accepts(validate_mod, d_s4_f3)
        if s4_f3_proton_single_check:
            findings.append(
                {
                    "finding_id": "S4-F3",
                    "probe": "S4_general_comparisons_axiverse_and_lattice",
                    "severity": "MINOR",
                    "summary": (
                        "proton_decay accepts a compatible status with a single current_exclusion check, without "
                        "enforcing README.md's requirement that dimension-6 and dimension-5 channels be kept as separate checks."
                    ),
                }
            )

        s4_results = {
            "comparison_exact_matches": comp_exact_matches,
            "comparison_exact_total": len(comp_cases),
            "lattice_fail_closed_guards_passed": lattice_guards_passed,
            "lattice_fail_closed_guards_total": 6,
            "s4_f1_in_box_alpha5_lambda50_oos_survives_day0": s4_f1_inbox_oos_survives,
            "s4_f1_asymmetry_neg_alpha_oos_blocked": s4_f1_neg_oos_blocked,
            "s4_f2_axiverse_uncoupled_param_accepted": s4_f2_axiverse_decoupled,
            "s4_f3_proton_single_check_accepted": s4_f3_proton_single_check,
        }

        # ==================== S5: Closure of Prior 1940d96 Findings & Live Cross-Lane Alignment ====================
        # Verify closure of all 5 Target-A MAJORs from @boron's bb85b57 audit of 1940d96:
        # XE-M1: open_not_excluded_by_bounded_window with violated comparison -> must be REJECTED
        d_xem1 = clean_survives_doc()
        d_xem1["corridors"][5] = {
            "corridor_id": "short_range_gravity",
            "owner": "@calcite",
            "version": "v3",
            "required": True,
            "applicability": "in_scope",
            "status": "unresolved",
            "scope": "test",
            "checks": [
                {
                    "check_id": "bad_open",
                    "purpose": "current_exclusion",
                    "status": "open_not_excluded_by_bounded_window",
                    "description": "violated alpha",
                    "assumptions": [],
                    "evidence_ids": ["ev1"],
                    "comparison": {
                        "lhs": Decimal("2"), "operator": "<", "rhs": Decimal("1"),
                        "unit": "1", "interpretation": "test", "quantity": "alpha",
                        "threshold_label": "abs_alpha", "candidate_label": "abs_alpha",
                    },
                }
            ],
            "evidence": [{"kind": "peer_artifact", "identifier": "ev1", "locator": "a", "claim": "c"}],
        }
        d_xem1["aggregate"]["status"] = "unresolved"
        xem1_closed = not _accepts(validate_mod, d_xem1)[0]

        # XE-M2: quantity='abs_alpha' standalone current_exclusion comparison -> must be REJECTED
        d_xem2 = clean_survives_doc()
        d_xem2["corridors"][5] = _make_compatible_corridor("short_range_gravity", lhs=Decimal("0.5"), op="<", rhs=Decimal("1"))
        d_xem2["corridors"][5]["checks"][0]["comparison"]["quantity"] = "abs_alpha"
        d_xem2["corridors"][5]["checks"][0]["comparison"]["threshold_label"] = "abs_alpha"
        d_xem2["corridors"][5]["checks"][0]["comparison"]["candidate_label"] = "abs_alpha"
        xem2_closed = not _accepts(validate_mod, d_xem2)[0]

        # XE-M3: alpha=5, lambda=200 um via conjunctive box -> open_not_excluded_by_bounded_window (NOT excluded!)
        d_xem3_excl = _make_sr_box_doc(base_template, ref_doc, Decimal("5"), Decimal("200"), "incompatible")
        d_xem3_open = _make_sr_box_doc(base_template, ref_doc, Decimal("5"), Decimal("200"), "open_not_excluded_by_bounded_window")
        xem3_closed = (not _accepts(validate_mod, d_xem3_excl)[0]) and _accepts(validate_mod, d_xem3_open)[0]

        # XAB-M1: construction='gaussian_window_2sigma' explicitly pinned & enforced
        d_xabm1 = _make_sr_box_doc(base_template, ref_doc, Decimal("5"), Decimal("50"), "incompatible")
        d_xabm1["corridors"][5]["checks"][0]["box_exclusion"]["construction"] = "profile_dchi2_6p17"
        xabm1_closed = (ref_doc["rule"]["construction"] == "gaussian_window_2sigma") and (not _accepts(validate_mod, d_xabm1)[0])

        # XE-M4: 6th slot axiverse_fa_and_superradiance present & required
        xem4_closed = "axiverse_fa_and_superradiance" in validate_mod.CORRIDOR_IDS and len(validate_mod.CORRIDOR_IDS) == 6

        # XE-m1: source mirror diff -rq exit 0
        xem1_minor_closed = mirror_rc == 0

        # Live Link 4 cross-lane alignment: gravity v3 vs v4.1 + E-Axiverse-fa 7887dd4 + template source_commit
        v3_handoff = load_strict_json(SCRATCH_ROOT / "wave25-E-short-range-gravity-v3-2026-12-04" / "handoff.json")
        v41_handoff = load_strict_json(SCRATCH_ROOT / "wave25-E-short-range-gravity-v4.1-2026-12-04" / "handoff.json")
        v3_v41_box_params_identical = all(
            v3_handoff["single_yukawa"][k] == v41_handoff["single_yukawa"][k]
            for k in (
                "alpha_at_least",
                "lambda_strictly_above_um",
                "use_upper_um_inclusive",
                "construction",
                "likelihood_convention",
                "candidate_alpha_sign_convention",
            )
        )
        v41_has_gaussian_cov = "gaussian_window_coverage_percent" in v41_handoff["single_yukawa"]
        ref_has_gaussian_cov = "gaussian_window_coverage_percent" in ref_doc["rule"]
        template_source_commit = base_template["protocol"]["source_commit"]

        if v41_has_gaussian_cov and not ref_has_gaussian_cov:
            findings.append(
                {
                    "finding_id": "S5-F1",
                    "probe": "S5_cross_lane_handoff_alignment",
                    "severity": "MINOR",
                    "summary": (
                        "short_range_reference.json pins @calcite gravity v3 (ff70da48, published_confidence_percent=95) "
                        "and lags v4.1 (6dd9851, which added gaussian_window_coverage_percent=95.4499736104 while keeping "
                        "all 2D box endpoints identical); template.json also retains protocol.source_commit='f1d4b6d' instead of 'c5d2a44'."
                    ),
                }
            )

        s5_results = {
            "prior_1940d96_target_A_majors_closed": {
                "XE-M1_bounded_window_bypass": xem1_closed,
                "XE-M2_quantity_abs_alpha_bypass": xem2_closed,
                "XE-M3_separate_checks_false_exclusion": xem3_closed,
                "XAB-M1_construction_key_enforced": xabm1_closed,
                "XE-M4_sixth_axiverse_slot_required": xem4_closed,
            },
            "prior_1940d96_majors_closed_count": sum([xem1_closed, xem2_closed, xem3_closed, xabm1_closed, xem4_closed]),
            "prior_1940d96_majors_total": 5,
            "prior_1940d96_mirror_minor_closed": xem1_minor_closed,
            "gravity_v3_vs_v41_box_endpoints_identical": v3_v41_box_params_identical,
            "gravity_v41_adds_gaussian_coverage_pct": v41_has_gaussian_cov,
            "reference_lags_v41_coverage_field": v41_has_gaussian_cov and not ref_has_gaussian_cov,
            "template_protocol_source_commit": template_source_commit,
        }

        results = {
            "schema_version": "wave25-x-e-schema-v31-results-v1",
            "target_commit": target_commit,
            "S1_provenance_hygiene_replay": s1_results,
            "S2_schema_and_parser_boundary_fuzzing": s2_results,
            "S3_short_range_2d_box_and_yukawa_scope": s3_results,
            "S4_general_comparisons_axiverse_and_lattice": s4_results,
            "S5_cross_lane_handoff_alignment": s5_results,
        }
        return results, findings
    finally:
        sys.modules.pop("target_eschema_validate", None)
        shutil.rmtree(tmp_dir, ignore_errors=True)


if __name__ == "__main__":
    res, fnds = run_probes_s1_to_s5()
    (ROOT / "results.json").write_text(dump_strict_json(res), encoding="utf-8")
    print(f"Probes S1-S5 complete: {len(fnds)} findings")
    for f in fnds:
        print(f"  [{f['severity']}] {f['finding_id']} ({f['probe']}): {f['summary']}")
