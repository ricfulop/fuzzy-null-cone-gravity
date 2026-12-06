"""Task-0 gate, verdict fuzzing, strict JSON, and hygiene tests for Wave 25 Lane B9."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from verdict import VALID_VERDICTS, evaluate_b9_verdict

LANE_DIR = Path(__file__).resolve().parent
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def _strict_json_load(path: Path) -> object:
    def _no_dups(pairs: list[tuple[str, object]]) -> dict[str, object]:
        out: dict[str, object] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"duplicate JSON key {k!r} in {path}")
            out[k] = v
        return out

    def _no_nonfinite(tok: str) -> object:
        raise ValueError(f"non-finite JSON constant {tok!r} in {path}")

    return json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=_no_dups,
        parse_constant=_no_nonfinite,
    )


def _base_valid_summary() -> dict[str, object]:
    return {
        "upstream_pins_verified": True,
        "w1_complete": True,
        "w2_complete": True,
        "w3_complete": True,
        "w4_complete": True,
        "w5a_zero_import_crosscheck_pass": True,
        "w5b_lean_pure_init_pass": True,
        "w5b_lean_theorem_count": 20,
        "w5b_lean_mutants_killed": 8,
        "w5b_lean_uses_classical_choice": False,
        "link3_full_pass_claimed": False,
        "link4_day0_pass_claimed": False,
        "fabricated_proxy_spectrum_used": False,
        "w1_classification": "FACTORIZED_INTO_BRANE_PAIRS",
        "w1_whitney_proper_nonfactorized": False,
        "w1_split_brane_escape_viable": False,
        "w1_fw_and_chirality_ok": False,
        "w1_tadpole_ok_for_w2": True,
        "w1_whitney_escape_viable": False,
        "w2_blowup_pure_exceptional_nogo_proved": True,
        "w2_ambient_chirality_clean_nogo_proved": True,
        "w2_nonambient_nikulin_coset_exists": True,
        "w2_min_tadpole_cost_quotient": "4",
        "w2_available_w2_margin_quotient": "35/2",
        "w2_nonambient_escape_viable": True,
        "w3_obstructed_e3_with_odd_h11_count": 0,
        "w3_odd_flux_escape_viable": False,
        "w4_full_rank_73_classification": "EXTREME_PFAFFIAN_HIERARCHY_OR_UNCONTROLLED_REGIME",
        "w4_full_rank_73_obstructed": False,
    }


def test_design_gate_strict_json_and_pins() -> None:
    gate_path = LANE_DIR / "design_gate.json"
    gate = _strict_json_load(gate_path)
    assert isinstance(gate, dict)
    assert gate["schema_version"] == "wave25_b9_design_gate_v1"
    assert gate["target_mark"]["mark_id"] == "KS_74_4_28_CASE1_R69_53b6e8b0"
    assert gate["target_mark"]["nonrigid_o7_ray"] == 96
    assert gate["target_mark"]["obstructed_e3_rays_at_delta0"] == [2, 11, 62, 79]
    assert tuple(gate["verdict_taxonomy"]) == VALID_VERDICTS
    assert len(gate["upstream_pins"]) == 9
    for pin_name, pin in gate["upstream_pins"].items():
        assert len(pin["sha256"]) == 64, f"bad sha256 on {pin_name}"


def test_hygiene_zero_banned_tokens_and_controls() -> None:
    for path in sorted(LANE_DIR.rglob("*")):
        if path.is_dir() or "__pycache__" in path.parts:
            continue
        if path.suffix in {".pdf", ".png"}:
            continue
        text = path.read_text(encoding="utf-8")
        assert BANNED_TOKEN not in text.lower(), f"banned token in {path}"
        for ch in text:
            code = ord(ch)
            if code < 0x20 and ch not in ("\n", "\r", "\t"):
                raise AssertionError(f"disallowed C0 control U+{code:04X} in {path}")
            if code == 0x7F or 0x80 <= code <= 0x9F:
                raise AssertionError(f"disallowed DEL/C1 control U+{code:04X} in {path}")
        if path.suffix == ".json":
            _strict_json_load(path)


def test_verdict_all_valid_branches() -> None:
    # 1. Conditional non-ambient escape
    s1 = _base_valid_summary()
    r1 = evaluate_b9_verdict(s1)
    assert r1["valid"] is True
    assert r1["verdict"] == "B9-CONDITIONAL-NONAMBIENT-OR-WHITNEY-ESCAPE"
    assert r1["viable_escape_routes"] == ["W2_NONAMBIENT_K3_FLUX"]

    # 2. All escapes obstructed (none viable)
    s2 = _base_valid_summary()
    s2["w2_nonambient_escape_viable"] = False
    r2 = evaluate_b9_verdict(s2)
    assert r2["valid"] is True
    assert r2["verdict"] == "B9-ALL-ESCAPES-OBSTRUCTED"

    # 3. All escapes obstructed because W4 full-rank 73/73 is obstructed
    s3 = _base_valid_summary()
    s3["w4_full_rank_73_classification"] = "OBSTRUCTED_KAHLER_OR_BBHL_OR_HESSIAN"
    s3["w4_full_rank_73_obstructed"] = True
    r3 = evaluate_b9_verdict(s3)
    assert r3["valid"] is True
    assert r3["verdict"] == "B9-ALL-ESCAPES-OBSTRUCTED"

    # 4. Odd-flux only suppressed
    s4 = _base_valid_summary()
    s4["w2_nonambient_escape_viable"] = False
    s4["w3_obstructed_e3_with_odd_h11_count"] = 4
    s4["w3_odd_flux_escape_viable"] = True
    r4 = evaluate_b9_verdict(s4)
    assert r4["valid"] is True
    assert r4["verdict"] == "B9-ODD-FLUX-ONLY-SUPPRESSED"


@pytest.mark.parametrize(
    "mut",
    [
        {"link3_full_pass_claimed": True},
        {"link4_day0_pass_claimed": True},
        {"fabricated_proxy_spectrum_used": True},
        {"w5b_lean_uses_classical_choice": True},
        {"w5b_lean_theorem_count": 19},
        {"w5b_lean_mutants_killed": 7},
        {"w5b_lean_theorem_count": True},
        {"w1_complete": 1},
        {"w1_whitney_escape_viable": True},
        {"w1_classification": "PROPER_NONFACTORIZED_WHITNEY", "w1_whitney_proper_nonfactorized": False},
        {"w2_min_tadpole_cost_quotient": "20", "w2_available_w2_margin_quotient": "35/2", "w2_nonambient_escape_viable": True},
        {"w2_nonambient_nikulin_coset_exists": False, "w2_nonambient_escape_viable": True},
        {"w3_obstructed_e3_with_odd_h11_count": 3, "w3_odd_flux_escape_viable": True},
        {"w4_full_rank_73_classification": "OBSTRUCTED_KAHLER_OR_BBHL_OR_HESSIAN", "w4_full_rank_73_obstructed": False},
        {"upstream_pins_verified": False},
        {"w5a_zero_import_crosscheck_pass": False},
    ],
)
def test_verdict_fail_closed_rejections(mut: dict[str, object]) -> None:
    s = _base_valid_summary()
    s.update(mut)
    res = evaluate_b9_verdict(s)
    assert res["valid"] is False
    assert res["verdict"] == "B9-INCOMPLETE-OR-INVALID"
    assert len(res["errors"]) >= 1


def test_verdict_rejects_missing_key_and_non_dict() -> None:
    assert evaluate_b9_verdict("bad")["verdict"] == "B9-INCOMPLETE-OR-INVALID"  # type: ignore[arg-type]
    s = _base_valid_summary()
    del s["w2_min_tadpole_cost_quotient"]
    res = evaluate_b9_verdict(s)
    assert res["valid"] is False
    assert res["verdict"] == "B9-INCOMPLETE-OR-INVALID"
