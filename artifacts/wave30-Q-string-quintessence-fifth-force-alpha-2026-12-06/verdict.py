"""Frozen Task-0 fail-closed 3-way verdict judge for Wave 30 Track W30-Q.

Enforces:
- Strict RFC-8259 JSON (rejects NaN, Infinity, -Infinity).
- Zero reliance on refuted W26-1 (ab0ae252); anchors Link 1 solely on audited
  Wave 25 A5, A1c, A2d, and A3g pins merged on 1dcaa9a6.
- Zero Link 4 Gate 5 credit unless a concrete microscopic model clears all four
  pillars (otherwise fail-closed OPEN or EXCLUDED).
- Three-way frozen verdict enum:
    SURVIVOR_STRING_QUINTESSENCE_N5B
    SCOPED_OBSTRUCTION_STRING_QUINTESSENCE_N5B
    HOLD_EXACT_OPEN_GAP
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
DESIGN_GATE_PATH = HERE / "design_gate.json"

VERDICT_SURVIVOR = "SURVIVOR_STRING_QUINTESSENCE_N5B"
VERDICT_OBSTRUCTION = "SCOPED_OBSTRUCTION_STRING_QUINTESSENCE_N5B"
VERDICT_HOLD = "HOLD_EXACT_OPEN_GAP"

VALID_VERDICTS = (VERDICT_SURVIVOR, VERDICT_OBSTRUCTION, VERDICT_HOLD)


def _reject_non_rfc8259_constant(val: str) -> Any:
    raise ValueError(f"Non-RFC-8259 JSON constant rejected: {val!r}")


def load_strict_json(path: Path) -> Any:
    raw = path.read_text(encoding="utf-8")
    return json.loads(raw, parse_constant=_reject_non_rfc8259_constant)


def _is_bool(x: Any) -> bool:
    return isinstance(x, bool)


def _is_finite_number(x: Any) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(float(x))


def _check_non_empty_str_list(x: Any) -> bool:
    return isinstance(x, list) and len(x) > 0 and all(isinstance(s, str) and len(s.strip()) > 0 for s in x)


def judge_track_w30_q(
    evidence: dict[str, Any],
    design: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Evaluate all frozen Task-0 gates and return a fail-closed verdict record."""
    if design is None:
        design = load_strict_json(DESIGN_GATE_PATH)

    if not isinstance(evidence, dict):
        raise TypeError("evidence must be a dict")

    reasons: list[str] = []
    checks: dict[str, bool] = {}

    # 1. Governance & quarantine
    gov = evidence.get("governance")
    gov_ok = (
        isinstance(gov, dict)
        and gov.get("fabricated_proxy_spectrum_used") is False
        and gov.get("refuted_w26_1_cited_as_valid") is False
        and gov.get("remote_cloud_spend_usd") == 0
        and not isinstance(gov.get("remote_cloud_spend_usd"), bool)
        and gov.get("tracked_cloud_runs") == 0
        and not isinstance(gov.get("tracked_cloud_runs"), bool)
        and gov.get("single_thread_local_cpu_only") is True
    )
    checks["governance_clean"] = gov_ok
    if not gov_ok:
        reasons.append("governance_failed_or_missing")

    prov = evidence.get("provenance")
    prov_ok = False
    if isinstance(prov, dict):
        q_rcs = prov.get("quarantine_merge_base_rcs")
        req_q = design["quarantined_non_ancestors"]
        q_ok = (
            isinstance(q_rcs, dict)
            and all(q_rcs.get(c) == 1 and not isinstance(q_rcs.get(c), bool) for c in req_q)
        )
        pins_ok = prov.get("audited_wave25_pins_verified") is True
        pin_count = prov.get("audited_wave25_pins_count")
        expected_pins = len(design["audited_wave25_pins"])
        base_ok = prov.get("baseline_commit") == design["baseline_commit"] and prov.get("baseline_is_ancestor") is True
        prov_ok = q_ok and pins_ok and pin_count == expected_pins and not isinstance(pin_count, bool) and base_ok
    checks["provenance_and_wave25_pins_clean"] = prov_ok
    if not prov_ok:
        reasons.append("provenance_or_wave25_pins_failed")

    # 2. Pillar completeness checks
    p1 = evidence.get("pillar1_slopes")
    p1_ok = (
        isinstance(p1, dict)
        and p1.get("completed") is True
        and p1.get("asymptotic_strong_ds_verified") is True
        and p1.get("fibred_cy3_metric_verified") is True
        and p1.get("hyperbolic_multifield_verified") is True
        and p1.get("hilltop_lifetime_verified") is True
    )
    checks["pillar1_complete"] = p1_ok
    if not p1_ok:
        reasons.append("pillar1_incomplete")

    p2 = evidence.get("pillar2_fifth_force_alpha")
    p2_ok = (
        isinstance(p2, dict)
        and p2.get("completed") is True
        and p2.get("microscope_audited") is True
        and p2.get("cassini_audited") is True
        and p2.get("atomic_clock_audited") is True
        and p2.get("oklo_audited") is True
        and p2.get("quasar_cmb_bbn_audited") is True
        and p2.get("radiative_loop_and_kinetic_mixing_audited") is True
    )
    checks["pillar2_complete"] = p2_ok
    if not p2_ok:
        reasons.append("pillar2_incomplete")

    p3 = evidence.get("pillar3_ebao_cosmology")
    p3_ok = (
        isinstance(p3, dict)
        and p3.get("completed") is True
        and p3.get("precision_digits") == 120
        and not isinstance(p3.get("precision_digits"), bool)
        and p3.get("direct_desi_dr2_ebao_profiled") is True
        and p3.get("cpl_projection_crosschecked") is True
        and p3.get("bbn_cmp_dneff_bhsr_audited") is True
        and _is_finite_number(p3.get("lambda_crit_ebao_95cl_exact"))
        and float(p3["lambda_crit_ebao_95cl_exact"]) > 0.0
    )
    checks["pillar3_complete"] = p3_ok
    if not p3_ok:
        reasons.append("pillar3_incomplete")

    p4 = evidence.get("pillar4_link1_scoring")
    p4_ok = (
        isinstance(p4, dict)
        and p4.get("completed") is True
        and p4.get("anchored_on_audited_wave25_only") is True
        and p4.get("w26_1_used") is False
        and p4.get("wave25_a5_link1_full_pass_granted") is False
        and p4.get("a5_a1c_a2d_a3g_all_verified") is True
    )
    checks["pillar4_link1_complete"] = p4_ok
    if not p4_ok:
        reasons.append("pillar4_link1_incomplete_or_contaminated")

    # 3. Verification gates: zero-import crosscheck, Pure-Init Lean 4.36.0, Arial figures
    thresh = design["verification_thresholds"]
    xc = evidence.get("independent_crosscheck")
    xc_ok = (
        isinstance(xc, dict)
        and xc.get("zero_local_imports") is True
        and xc.get("all_passed") is True
        and isinstance(xc.get("checks_passed"), int)
        and not isinstance(xc.get("checks_passed"), bool)
        and xc.get("checks_passed") == xc.get("checks_total")
        and xc.get("checks_passed") >= 10
        and _is_finite_number(xc.get("max_rel_err"))
        and 0.0 <= float(xc["max_rel_err"]) <= float(thresh["crosscheck_max_rel_err"])
    )
    checks["independent_crosscheck_passed"] = xc_ok
    if not xc_ok:
        reasons.append("independent_crosscheck_failed")

    ln = evidence.get("lean_certificate")
    ln_ok = (
        isinstance(ln, dict)
        and ln.get("build_succeeded") is True
        and isinstance(ln.get("lean_version"), str)
        and thresh["lean_required_version_substring"] in ln["lean_version"]
        and ln.get("external_import_count") == 0
        and not isinstance(ln.get("external_import_count"), bool)
        and ln.get("classical_choice_count") == 0
        and not isinstance(ln.get("classical_choice_count"), bool)
        and ln.get("native_decide_count") == 0
        and not isinstance(ln.get("native_decide_count"), bool)
        and ln.get("sorry_count") == 0
        and not isinstance(ln.get("sorry_count"), bool)
        and ln.get("warning_count") == 0
        and not isinstance(ln.get("warning_count"), bool)
        and isinstance(ln.get("theorem_count"), int)
        and not isinstance(ln.get("theorem_count"), bool)
        and ln["theorem_count"] >= thresh["lean_min_theorems"]
        and isinstance(ln.get("mutations_killed"), int)
        and not isinstance(ln.get("mutations_killed"), bool)
        and ln["mutations_killed"] >= thresh["lean_min_mutations_killed"]
        and ln.get("mutations_escaped") == 0
        and not isinstance(ln.get("mutations_escaped"), bool)
    )
    checks["lean_certificate_passed"] = ln_ok
    if not ln_ok:
        reasons.append("lean_certificate_failed")

    figs = evidence.get("figures")
    figs_ok = (
        isinstance(figs, dict)
        and figs.get("arial_only_verified") is True
        and figs.get("dpi_300_verified") is True
        and isinstance(figs.get("figure_count"), int)
        and not isinstance(figs.get("figure_count"), bool)
        and figs["figure_count"] >= thresh["figures_min_count"]
    )
    checks["figures_verified"] = figs_ok
    if not figs_ok:
        reasons.append("figures_verification_failed")

    # 4. Candidate family audit & consistency
    candidates = evidence.get("candidate_families")
    req_families = set(design["required_candidate_families"])
    cand_ok = isinstance(candidates, list) and len(candidates) >= len(req_families)
    seen_ids: set[str] = set()
    survivors: list[str] = []
    obstructed: list[str] = []
    unresolved: list[str] = []

    if cand_ok:
        for row in candidates:
            if not isinstance(row, dict):
                cand_ok = False
                reasons.append("malformed_candidate_row")
                break
            cid = row.get("family_id")
            if not isinstance(cid, str) or cid in seen_ids:
                cand_ok = False
                reasons.append(f"invalid_or_duplicate_family_id:{cid}")
                break
            seen_ids.add(cid)

            bool_fields = (
                "pillar1_pass",
                "pillar2_pass",
                "pillar3_ebao_pass",
                "pillar3_cosmo_pass",
                "same_cy3_sm_pass",
                "pillar4_link1_slice_pass",
            )
            if not all(_is_bool(row.get(k)) for k in bool_fields):
                cand_ok = False
                reasons.append(f"non_bool_pillar_flag:{cid}")
                break

            walls = row.get("blocking_walls")
            if not isinstance(walls, list) or not all(isinstance(w, str) and w.strip() for w in walls):
                cand_ok = False
                reasons.append(f"invalid_blocking_walls:{cid}")
                break

            status = row.get("status")
            all_pass = all(row[k] is True for k in bool_fields)

            if status == "UNRESOLVED":
                unresolved.append(cid)
            elif status == "SURVIVOR":
                if not all_pass or len(walls) != 0:
                    cand_ok = False
                    reasons.append(f"inconsistent_survivor_claim:{cid}")
                    break
                survivors.append(cid)
            elif status == "OBSTRUCTED":
                if all_pass or len(walls) == 0:
                    cand_ok = False
                    reasons.append(f"inconsistent_obstruction_claim:{cid}")
                    break
                obstructed.append(cid)
            else:
                cand_ok = False
                reasons.append(f"unknown_candidate_status:{cid}:{status}")
                break

        missing_fams = sorted(req_families - seen_ids)
        if missing_fams:
            cand_ok = False
            reasons.append(f"missing_required_families:{','.join(missing_fams)}")

    checks["candidate_families_consistent"] = cand_ok and len(unresolved) == 0
    if len(unresolved) > 0:
        reasons.append(f"unresolved_candidate_families:{','.join(sorted(unresolved))}")

    caveats_ok = _check_non_empty_str_list(evidence.get("out_of_scope_caveats"))
    checks["honest_scope_caveats_present"] = caveats_ok
    if not caveats_ok:
        reasons.append("missing_honest_scope_caveats")

    # 5. Link 3 / Link 4 fail-closed credit guard
    claims = evidence.get("link_claims")
    claims_ok = False
    if isinstance(claims, dict):
        l3 = claims.get("link3_full_pass_claimed")
        l4 = claims.get("link4_day0_pass_claimed")
        g5 = claims.get("gate_5_credit")
        if _is_bool(l3) and _is_bool(l4) and isinstance(g5, str):
            if len(survivors) == 0:
                claims_ok = (l3 is False) and (l4 is False) and (g5 in ("OPEN", "EXCLUDED"))
            else:
                # Even with a microscopic survivor, Wave 25 A5 has link1_full_pass_granted=False,
                # so Link 4 Gate 5 cannot claim full Link 1 closure unilaterally.
                claims_ok = (g5 in ("OPEN", "CONDITIONAL_A5_SLICE"))
    checks["link_claims_fail_closed"] = claims_ok
    if not claims_ok:
        reasons.append("link_claims_violate_fail_closed_rule")

    all_gates_ok = all(checks.values())

    if not all_gates_ok:
        verdict = VERDICT_HOLD
    elif len(survivors) >= 1:
        verdict = VERDICT_SURVIVOR
    else:
        verdict = VERDICT_OBSTRUCTION

    return {
        "schema_version": "wave30-Q-verdict-v1",
        "track_id": design["track_id"],
        "verdict": verdict,
        "all_gates_ok": all_gates_ok,
        "unified_survivor_count": len(survivors),
        "unified_survivors": sorted(survivors),
        "obstructed_family_count": len(obstructed),
        "obstructed_families": sorted(obstructed),
        "unresolved_family_count": len(unresolved),
        "unresolved_families": sorted(unresolved),
        "checks": checks,
        "failure_reasons": reasons,
    }
