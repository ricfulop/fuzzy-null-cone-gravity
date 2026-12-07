"""Fail-closed frozen verdict evaluator for Wave 31 Track W31-A."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List, Tuple

VERDICT_SURVIVOR = "SURVIVOR_SEQUESTERED_UNIMODULAR_TOE"
VERDICT_SCOPED_OBSTRUCTION = "SCOPED_OBSTRUCTION_SEQUESTERED_UNIMODULAR"
VERDICT_HOLD = "HOLD_EXACT_OPEN_GAP"

VALID_VERDICTS = (
    VERDICT_SURVIVOR,
    VERDICT_SCOPED_OBSTRUCTION,
    VERDICT_HOLD,
)


def _is_finite_number(val: Any) -> bool:
    if isinstance(val, bool):
        return False
    if isinstance(val, (int, float)):
        return math.isfinite(float(val))
    return False


def assert_strict_json_value(obj: Any, path: str = "$") -> None:
    """Reject NaN, Infinity, or non-JSON-compliant scalars recursively."""
    if obj is None or isinstance(obj, (bool, str, int)):
        return
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float at {path}: {obj!r}")
        return
    if isinstance(obj, list):
        for idx, item in enumerate(obj):
            assert_strict_json_value(item, f"{path}[{idx}]")
        return
    if isinstance(obj, dict):
        for k, v in obj.items():
            if not isinstance(k, str):
                raise ValueError(f"Non-string dict key at {path}: {k!r}")
            assert_strict_json_value(v, f"{path}.{k}")
        return
    raise ValueError(f"Unsupported JSON type at {path}: {type(obj).__name__}")


def load_design_gate(gate_path: Path | None = None) -> Dict[str, Any]:
    path = gate_path or (Path(__file__).resolve().parent / "design_gate.json")
    raw = path.read_text(encoding="utf-8")
    data = json.loads(raw)
    assert_strict_json_value(data, "design_gate")
    return data


def _check_required_booleans(
    block: Dict[str, Any], keys: List[str], prefix: str, reasons: List[str]
) -> bool:
    ok = True
    checks = block.get("checks")
    if not isinstance(checks, dict):
        reasons.append(f"{prefix}.checks missing or not a dict")
        return False
    for key in keys:
        if checks.get(key) is not True:
            reasons.append(f"{prefix}.checks.{key} is not True")
            ok = False
    return ok


def evaluate_verdict(
    bundle: Dict[str, Any], gate: Dict[str, Any] | None = None
) -> Dict[str, Any]:
    """Deterministically evaluate the frozen 3-way verdict fail-closed."""
    gate_cfg = gate if gate is not None else load_design_gate()
    inv = gate_cfg["governance_invariants"]
    pg = gate_cfg["pillar_gates"]

    integrity_failures: List[str] = []
    try:
        assert_strict_json_value(bundle, "bundle")
    except ValueError as exc:
        return {
            "verdict": VERDICT_HOLD,
            "integrity_passed": False,
            "integrity_failures": [str(exc)],
            "pillar_statuses": {},
            "link3_full_pass_claimed": False,
            "link4_day0_pass_claimed": False,
            "gate_5_credit": "OPEN",
        }

    # 1. Governance & provenance invariants
    gov = bundle.get("governance")
    if not isinstance(gov, dict):
        integrity_failures.append("governance block missing")
        gov = {}

    if gov.get("fabricated_proxy_spectrum_used") is not False:
        integrity_failures.append("fabricated_proxy_spectrum_used must be False")
    if gov.get("w26_1_ab0ae252_dependency_used") is not False:
        integrity_failures.append("w26_1_ab0ae252_dependency_used must be False")
    if gov.get("remote_cloud_spend_usd") != inv["remote_cloud_spend_usd"]:
        integrity_failures.append("remote_cloud_spend_usd must be 0")
    if gov.get("tracked_cloud_runs") != inv["tracked_cloud_runs"]:
        integrity_failures.append("tracked_cloud_runs must be 0")
    if gov.get("banned_token_hits") != inv["banned_token_hits_allowed"]:
        integrity_failures.append("banned_token_hits must be 0")
    if gov.get("home_path_leak_hits") != 0:
        integrity_failures.append("home_path_leak_hits must be 0")
    if gov.get("baseline_commit") != gate_cfg["baseline_commit"]:
        integrity_failures.append("baseline_commit mismatch")

    quarantine_rcs = gov.get("quarantined_commit_exit_codes")
    if not isinstance(quarantine_rcs, dict):
        integrity_failures.append("quarantined_commit_exit_codes missing")
    else:
        for commit in gate_cfg["quarantined_commits"]:
            if quarantine_rcs.get(commit) != 1:
                integrity_failures.append(
                    f"quarantined commit {commit} exit code != 1"
                )

    if gov.get("task0_freeze_verified") is not True:
        integrity_failures.append("task0_freeze_verified is not True")

    # 2. Wave 25 Link-1 pin & live calibration integrity
    w25 = bundle.get("wave25_link1_integrity")
    if not isinstance(w25, dict):
        integrity_failures.append("wave25_link1_integrity block missing")
        w25 = {}
    pin_matches = w25.get("pin_matches")
    if not isinstance(pin_matches, dict):
        integrity_failures.append("wave25_link1_integrity.pin_matches missing")
    else:
        for rel_path in gate_cfg["wave25_link1_pins"]:
            if pin_matches.get(rel_path) is not True:
                integrity_failures.append(f"Wave 25 SHA-256 pin failed: {rel_path}")
    if w25.get("live_sm_positivity_pass") is not True:
        integrity_failures.append("live_sm_positivity_pass is not True")
    if w25.get("live_negative_control_rejected") is not True:
        integrity_failures.append("live_negative_control_rejected is not True")

    # 3. Pillar blocks presence, precision, and required checks
    pillar_statuses: Dict[str, str] = {}
    pillars: Dict[str, Dict[str, Any]] = {}
    for pname in ("pillar1", "pillar2", "pillar3", "pillar4"):
        pblock = bundle.get(pname)
        if not isinstance(pblock, dict):
            integrity_failures.append(f"{pname} block missing")
            pillars[pname] = {}
            pillar_statuses[pname] = "MISSING"
            continue
        pillars[pname] = pblock
        if pblock.get("execution_ok") is not True:
            integrity_failures.append(f"{pname}.execution_ok is not True")
        dps = pblock.get("mpmath_dps")
        if not isinstance(dps, int) or isinstance(dps, bool) or dps < inv["min_mpmath_dps"]:
            integrity_failures.append(
                f"{pname}.mpmath_dps < {inv['min_mpmath_dps']}"
            )
        _check_required_booleans(
            pblock, pg[pname]["required_checks"], pname, integrity_failures
        )
        pillar_statuses[pname] = str(pblock.get("status", "UNKNOWN"))

    # 4. Independent zero-local-import cross-check
    xc = bundle.get("independent_crosscheck")
    if not isinstance(xc, dict):
        integrity_failures.append("independent_crosscheck block missing")
        xc = {}
    if xc.get("passed") is not True:
        integrity_failures.append("independent_crosscheck.passed is not True")
    if xc.get("ast_zero_local_imports") is not True:
        integrity_failures.append("independent_crosscheck.ast_zero_local_imports is not True")
    xc_checks = xc.get("checks_passed")
    xc_total = xc.get("checks_total")
    if (
        not isinstance(xc_checks, int)
        or not isinstance(xc_total, int)
        or isinstance(xc_checks, bool)
        or isinstance(xc_total, bool)
        or xc_total < inv["min_crosscheck_checks"]
        or xc_checks != xc_total
    ):
        integrity_failures.append("independent_crosscheck count insufficient or incomplete")
    xc_err = xc.get("max_rel_err")
    if not _is_finite_number(xc_err) or float(xc_err) > inv["max_crosscheck_rel_err"]:
        integrity_failures.append("independent_crosscheck.max_rel_err exceeds tolerance")

    # 5. Pure-Init Lean 4 certificate + live adversarial mutations
    lean = bundle.get("lean4_certificate")
    if not isinstance(lean, dict):
        integrity_failures.append("lean4_certificate block missing")
        lean = {}
    if lean.get("build_ok") is not True:
        integrity_failures.append("lean4_certificate.build_ok is not True")
    if lean.get("pure_init_no_mathlib") is not True:
        integrity_failures.append("lean4_certificate.pure_init_no_mathlib is not True")
    if lean.get("warnings") != 0:
        integrity_failures.append("lean4_certificate.warnings != 0")
    if lean.get("sorry_count") != 0:
        integrity_failures.append("lean4_certificate.sorry_count != 0")
    if lean.get("native_decide_count") != 0:
        integrity_failures.append("lean4_certificate.native_decide_count != 0")
    if lean.get("classical_choice_used") is not False:
        integrity_failures.append("lean4_certificate.classical_choice_used must be False")
    thm_cnt = lean.get("theorem_count")
    if not isinstance(thm_cnt, int) or isinstance(thm_cnt, bool) or thm_cnt < inv["min_lean_theorems"]:
        integrity_failures.append("lean4_certificate.theorem_count below minimum")
    mut_rej = lean.get("mutations_rejected")
    mut_tot = lean.get("mutations_total")
    if (
        not isinstance(mut_rej, int)
        or not isinstance(mut_tot, int)
        or isinstance(mut_rej, bool)
        or isinstance(mut_tot, bool)
        or mut_tot < inv["min_lean_mutations_rejected"]
        or mut_rej != mut_tot
        or lean.get("mutations_escaped") != 0
    ):
        integrity_failures.append("lean4_certificate live mutations failed or escaped")

    # 6. Figures & strict JSON hygiene
    fig = bundle.get("figures_and_hygiene")
    if not isinstance(fig, dict):
        integrity_failures.append("figures_and_hygiene block missing")
        fig = {}
    fig_cnt = fig.get("figure_count")
    if not isinstance(fig_cnt, int) or isinstance(fig_cnt, bool) or fig_cnt < inv["min_figures_count"]:
        integrity_failures.append("figures_and_hygiene.figure_count below minimum")
    if fig.get("all_png_ge_300dpi") is not True:
        integrity_failures.append("figures_and_hygiene.all_png_ge_300dpi is not True")
    if fig.get("all_pdf_arial_only") is not True:
        integrity_failures.append("figures_and_hygiene.all_pdf_arial_only is not True")
    if fig.get("strict_rfc8259_json") is not True:
        integrity_failures.append("figures_and_hygiene.strict_rfc8259_json is not True")

    # 7. Fail-closed gate on any integrity failure
    if integrity_failures:
        return {
            "verdict": VERDICT_HOLD,
            "integrity_passed": False,
            "integrity_failures": integrity_failures,
            "pillar_statuses": pillar_statuses,
            "link3_full_pass_claimed": False,
            "link4_day0_pass_claimed": False,
            "gate_5_credit": "OPEN",
        }

    # 8. Extract pillar outcome flags & credit claims
    p1 = pillars["pillar1"]
    p2 = pillars["pillar2"]
    p3 = pillars["pillar3"]
    p4 = pillars["pillar4"]

    claims = bundle.get("credit_claims")
    if not isinstance(claims, dict):
        return {
            "verdict": VERDICT_HOLD,
            "integrity_passed": False,
            "integrity_failures": ["credit_claims block missing"],
            "pillar_statuses": pillar_statuses,
            "link3_full_pass_claimed": False,
            "link4_day0_pass_claimed": False,
            "gate_5_credit": "OPEN",
        }

    link1_full = claims.get("link1_full_pass_granted") is True
    link3_full = claims.get("link3_full_pass_claimed") is True
    link4_day0 = claims.get("link4_day0_pass_claimed") is True
    gate5_credit = claims.get("gate_5_credit")

    survivors = p3.get("unified_string_unlock_survivors")
    if not isinstance(survivors, int) or isinstance(survivors, bool) or survivors < 0:
        return {
            "verdict": VERDICT_HOLD,
            "integrity_passed": False,
            "integrity_failures": ["pillar3.unified_string_unlock_survivors invalid"],
            "pillar_statuses": pillar_statuses,
            "link3_full_pass_claimed": False,
            "link4_day0_pass_claimed": False,
            "gate_5_credit": "OPEN",
        }

    # 9. Branch A: SURVIVOR_SEQUESTERED_UNIMODULAR_TOE
    all_toe_clear = (
        p1.get("toe_clear") is True
        and p2.get("toe_clear") is True
        and p3.get("toe_clear") is True
        and p4.get("unconditional_cosmo_clear") is True
        and survivors >= 1
        and link1_full
    )
    if all_toe_clear:
        return {
            "verdict": VERDICT_SURVIVOR,
            "integrity_passed": True,
            "integrity_failures": [],
            "pillar_statuses": pillar_statuses,
            "unified_string_unlock_survivors": survivors,
            "link1_full_pass_granted": True,
            "link3_full_pass_claimed": link3_full,
            "link4_day0_pass_claimed": link4_day0,
            "gate_5_credit": gate5_credit,
        }

    # 10. Branch B: SCOPED_OBSTRUCTION_SEQUESTERED_UNIMODULAR
    # Reject overclaimed credits fail-closed!
    overclaim_errors: List[str] = []
    if link1_full:
        overclaim_errors.append("link1_full_pass_granted must be False under obstruction")
    if link3_full:
        overclaim_errors.append("link3_full_pass_claimed must be False under obstruction")
    if link4_day0:
        overclaim_errors.append("link4_day0_pass_claimed must be False under obstruction")
    if gate5_credit != "OPEN":
        overclaim_errors.append("gate_5_credit must be 'OPEN' under obstruction")
    if overclaim_errors:
        return {
            "verdict": VERDICT_HOLD,
            "integrity_passed": False,
            "integrity_failures": overclaim_errors,
            "pillar_statuses": pillar_statuses,
            "link3_full_pass_claimed": False,
            "link4_day0_pass_claimed": False,
            "gate_5_credit": "OPEN",
        }

    obstruction_proven = (
        p1.get("scoped_obstruction_proven") is True
        and p2.get("scoped_obstruction_proven") is True
        and p3.get("scoped_obstruction_proven") is True
        and p4.get("conditional_constraints_proven") is True
        and survivors == 0
    )
    if obstruction_proven:
        return {
            "verdict": VERDICT_SCOPED_OBSTRUCTION,
            "integrity_passed": True,
            "integrity_failures": [],
            "pillar_statuses": pillar_statuses,
            "unified_string_unlock_survivors": 0,
            "link1_full_pass_granted": False,
            "link3_full_pass_claimed": False,
            "link4_day0_pass_claimed": False,
            "gate_5_credit": "OPEN",
        }

    # 11. Default fail-closed HOLD_EXACT_OPEN_GAP
    return {
        "verdict": VERDICT_HOLD,
        "integrity_passed": True,
        "integrity_failures": ["Neither full TOE survival nor complete scoped obstruction proven"],
        "pillar_statuses": pillar_statuses,
        "unified_string_unlock_survivors": survivors,
        "link1_full_pass_granted": False,
        "link3_full_pass_claimed": False,
        "link4_day0_pass_claimed": False,
        "gate_5_credit": "OPEN",
    }
