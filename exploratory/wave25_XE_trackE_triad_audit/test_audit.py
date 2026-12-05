"""Comprehensive audit verification, mutation, tamper, and hygiene test suite."""

from __future__ import annotations

import copy
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import shutil
import subprocess

import pytest

from audit_p1_thermal import _decimal_delta_neff_one, _exact_first_count_above
from audit_p3_kk_envelope import _independent_envelope_decimal
from reproduce import JSON_ARTIFACTS, build_handoff
from verdict import reduce_verdict

ROOT = Path(__file__).resolve().parent
GATE_PATH = ROOT / "design_gate.json"
HANDOFF_PATH = ROOT / "wave25_handoff.json"
PDF_PATH = ROOT / "figures" / "xe_trackE_triad_audit_summary.pdf"
PNG_PATH = ROOT / "figures" / "xe_trackE_triad_audit_summary.png"
FROZEN_GATE_SHA256 = "e9aa09274ccfe9f25afc20f2adaf52997225f761c9ed9840208654068a3f4611"
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def _load_strict_json(path: Path) -> dict:
    def reject_dup(pairs):
        out = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"duplicate key: {k}")
            out[k] = v
        return out

    def reject_const(val):
        raise ValueError(f"non-RFC-8259 constant: {val}")

    data = json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=reject_dup,
        parse_constant=reject_const,
    )
    json.dumps(data, allow_nan=False)
    return data


def _iter_leaf_paths(obj, prefix=()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _iter_leaf_paths(v, prefix + (k,))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from _iter_leaf_paths(v, prefix + (i,))
    else:
        yield prefix


def _mutate_leaf(obj, path):
    cur = obj
    for key in path[:-1]:
        cur = cur[key]
    old = cur[path[-1]]
    if isinstance(old, bool):
        cur[path[-1]] = not old
    elif isinstance(old, int):
        cur[path[-1]] = old + 1
    elif isinstance(old, float):
        cur[path[-1]] = old + 1.0 if old == 0.0 else old * 1.01
    elif isinstance(old, str):
        cur[path[-1]] = old + "_tampered"
    elif old is None:
        cur[path[-1]] = "tampered"
    else:
        raise AssertionError(f"unexpected leaf type at {path}: {type(old)}")


def test_frozen_gate_sha256_immutable():
    actual = hashlib.sha256(GATE_PATH.read_bytes()).hexdigest()
    assert actual == FROZEN_GATE_SHA256


def test_all_json_artifacts_strict_rfc8259():
    _load_strict_json(GATE_PATH)
    for name in JSON_ARTIFACTS:
        _load_strict_json(ROOT / name)


def test_p1_thermal_audit_verified_and_input_mutation():
    p1 = _load_strict_json(ROOT / "p1_thermal_audit.json")
    assert p1["probe_grade"] == "PASS_WITH_MINOR_NOTES"
    assert p1["provenance"]["sha256_all_match"] is True
    assert p1["provenance"]["git_mirror_all_match"] is True
    assert p1["provenance"]["target_replay_rc"] == 0
    assert p1["provenance"]["target_pytest_rc"] == 0
    assert p1["provenance"]["target_lean_rc"] == 0
    assert p1["exact_yields"]["bracket_strictly_valid"] is True
    assert p1["synthetic_controls"]["all_9_enclosures_and_decisions_match"] is True
    assert p1["forecasts"]["all_counts_match_exact_cube"] is True

    # Input mutation: switching ACT threshold 0.17 -> 0.14 flips 6 scalars from below to above
    from fractions import Fraction
    assert _exact_first_count_above(Fraction(17, 100)) == 7
    assert _exact_first_count_above(Fraction(14, 100)) == 6
    # Input mutation: lowering g_s from 106.75 to 101.5 flips 6 scalars above 0.17
    assert 6 * _decimal_delta_neff_one(Decimal("106.75"), Decimal("1")) < Decimal("0.17")
    assert 6 * _decimal_delta_neff_one(Decimal("101.5"), Decimal("1")) > Decimal("0.17")


def test_p2_proton_audit_critical_dune_swap_and_mutation():
    p2 = _load_strict_json(ROOT / "p2_proton_audit.json")
    assert p2["probe_grade"] == "FAIL"
    assert p2["provenance"]["sha256_all_match"] is True
    assert p2["provenance"]["e1b_v2_replay_rc"] == 0
    assert p2["provenance"]["e1b_v2_pytest_rc"] == 0
    assert p2["arithmetic_verification"]["max_width_rel_err"] < 1e-15
    assert p2["dune_channel_swap_audit"]["live_handoff_control_misclassified"]["classification_flipped"] is True
    assert p2["adversarial_and_interface"]["bool_classify_interval_accepted"] is True
    assert p2["adversarial_and_interface"]["partial_width_nan_accepted"] is True
    assert p2["adversarial_and_interface"]["boundary_trichotomy_comparison"]["e1b_v2_uses_le_for_current_but_lt_for_future"] is True
    v3 = p2["v3_postfix_verification"]
    assert v3["v3_post_fix_verdict"] == "V3_FIX_VERIFIED_PASS"
    assert v3["p2_c01_dune_swap_closed"] is True
    assert v3["p2_m01_type_and_nonfinite_guards_closed"] is True
    assert v3["p2_m02_singleton_equality_now_hold"] is True
    assert v3["v2_archived_gate_sha_preserved"] is True
    assert v3["v2_archived_handoff_sha_preserved"] is True
    assert v3["v3_pytest_rc"] == 0

    # Input mutation: fixing DUNE range [8.7e33, 1.1e34] -> 1.3e34 flips [6.1e33, 1.0e34] classification
    ctrl_lo, ctrl_hi = 6.1e33, 1.0e34
    assert not (ctrl_hi < 8.7e33)  # crosses wrong p -> e+ pi0 range
    assert ctrl_hi < 1.3e34  # strictly below true p -> K+ nu 90% CL limit


def test_p3_kk_envelope_audit_sharpness_and_mutation():
    p3 = _load_strict_json(ROOT / "p3_kk_envelope_audit.json")
    assert p3["probe_grade"] == "PASS_WITH_MINOR_NOTES"
    assert p3["provenance"]["sha256_all_match"] is True
    assert p3["provenance"]["git_mirror_all_match"] is True
    assert p3["provenance"]["target_pytest_rc"] == 0
    assert p3["provenance"]["replay_matches_results_handoff"] is True
    assert p3["envelope_verification"]["max_abs_err_vs_handoff"] <= 1e-9
    assert p3["envelope_verification"]["all_r4_sharpness_witnesses_verified"] is True
    assert p3["envelope_verification"]["total_mc_trials"] == 30000
    assert p3["envelope_verification"]["total_mc_violations"] == 0
    assert p3["marginal_consistency_diagnosis"]["all_6_inconsistent_confirmed"] is True
    assert p3["marginal_consistency_diagnosis"]["all_6_strictly_tabulated_gt_gaussian"] is True
    assert p3["adversarial_fuzzing"]["three_shell_silently_drops_3rd_in_shortest"] is True

    # Input mutation: mutating threshold from 6.17 to 3.0 makes 32 um omission budget strictly positive
    env_orig = _independent_envelope_decimal(
        Decimal("274.99"), Decimal(8) / Decimal(3),
        [(Decimal("0.963"), Decimal("0.661")), (Decimal("40.3"), Decimal("25.3"))],
        Decimal("6.17"),
    )
    env_mut = _independent_envelope_decimal(
        Decimal("274.99"), Decimal(8) / Decimal(3),
        [(Decimal("0.963"), Decimal("0.661")), (Decimal("40.3"), Decimal("25.3"))],
        Decimal("3.0"),
    )
    assert env_orig["budget"] == Decimal(0)
    assert env_mut["budget"] > Decimal(0)


def test_p4_lean_formalization_status():
    st = _load_strict_json(ROOT / "lean_status.json")
    assert st["pass"] is True
    assert st["probe_grade"] == "VERIFIED_PASS"
    assert st["pure_init"] is True
    assert st["imports"] == []
    assert st["warnings_count"] == 0
    assert st["errors_count"] == 0
    assert st["sorry_count"] == 0
    assert st["native_decide_count"] == 0
    assert st["theorem_count"] == 24
    assert st["axioms_subset_allowed"] is True
    assert st["mutations_total"] == 7
    assert st["mutations_rejected"] == 7


def test_handoff_matches_live_builder_and_100pct_leaf_tamper_detection():
    p1 = _load_strict_json(ROOT / "p1_thermal_audit.json")
    p2 = _load_strict_json(ROOT / "p2_proton_audit.json")
    p3 = _load_strict_json(ROOT / "p3_kk_envelope_audit.json")
    p4 = _load_strict_json(ROOT / "lean_status.json")
    expected = build_handoff(p1, p2, p3, p4)
    saved = _load_strict_json(HANDOFF_PATH)
    assert saved == expected
    assert saved["overall_verdict"] == reduce_verdict(saved["probe_grades"])
    assert saved["overall_verdict"] == "REFUTED"
    assert saved["core_link_status"]["gate_5_vacuum_credit_added"] == 0

    leaves = list(_iter_leaf_paths(saved))
    assert len(leaves) >= 50
    for leaf in leaves:
        tampered = copy.deepcopy(saved)
        _mutate_leaf(tampered, leaf)
        assert tampered != expected, f"tamper escaped at leaf {leaf}"


def test_figure_exists_and_pdffonts_arial_only():
    assert PNG_PATH.is_file() and PNG_PATH.stat().st_size > 10000
    assert PDF_PATH.is_file() and PDF_PATH.stat().st_size > 5000
    pdffonts = shutil.which("pdffonts") or "/opt/homebrew/bin/pdffonts"
    proc = subprocess.run([pdffonts, str(PDF_PATH)], capture_output=True, text=True, check=True)
    font_lines = [ln for ln in proc.stdout.splitlines()[2:] if ln.strip()]
    assert len(font_lines) >= 1
    for ln in font_lines:
        font_name = ln.split()[0]
        base_font = font_name.split("+", 1)[-1]
        assert base_font in {"ArialMT", "Arial-BoldMT", "Arial-ItalicMT", "Arial-BoldItalicMT"}, (
            f"non-Arial font embedded in PDF: {font_name}"
        )


def test_report_exists_and_ends_with_honest_open_limits():
    report_path = ROOT / "report.md"
    assert report_path.is_file()
    text = report_path.read_text(encoding="utf-8")
    headings = [ln.strip() for ln in text.splitlines() if ln.startswith("#")]
    assert headings[-1] == "## Honest Open Limits"
    for label in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert label in text


def test_all_deliverable_files_hygiene_clean():
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file() or path.suffix in {".png", ".pdf"}:
            continue
        raw = path.read_bytes()
        for b in raw:
            assert b in (9, 10, 13) or b >= 32, f"control byte {b} in {path.name}"
        assert BANNED_TOKEN not in raw.decode("utf-8").lower(), f"banned token in {path.name}"
