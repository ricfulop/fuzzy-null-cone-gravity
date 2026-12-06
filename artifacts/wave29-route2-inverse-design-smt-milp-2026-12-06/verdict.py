"""Frozen Task-0 fail-closed verdict reducer for Wave 29 Route II (W29-R2).

Evaluates constraint-bank provenance, exact ALL-MUS / ALL-MCS enumeration,
Mode A / Mode B SAT inverse-design witnesses with 120-digit interval checks,
Pure-Init Lean 4.36.0 formalization + mutation kill battery, and independent
verification hygiene.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

REQUIRED_BLOCKS = (
    "B1_lattice_tadpole",
    "B2_moduli_axion",
    "B3_uplift_vs_nonmetastable",
    "B4_sm_cosmo_link1",
)

REQUIRED_MODEL_VARIABLES = (
    "h11",
    "h21_or_b3",
    "h11_minus",
    "Q_max",
    "Q_throat",
    "g_s",
    "V_E",
    "M_flux",
    "K_flux",
    "N_cond",
    "P_eff",
    "G_hid_rank",
    "n_axion",
    "n_flat",
    "m_32",
    "m_mod",
    "m_KK",
    "lambda_DE",
    "k_Y",
    "N_gen",
    "is_metastable_dS",
    "corner_class",
)

REFUTED_W26_1_SHAS = (
    "ab0ae252",
    "ab0ae252909ea3676fcc61daf1d6cb4ac542625e",
)

VALID_VERDICTS = (
    "GLOBAL_UNSAT_UNDER_ENCODING",
    "AUDITED_UNSAT_NOVEL_SAT_WITH_EXPLICIT_GAPS",
    "PARTIAL_AUDIT_OR_INCOMPLETE_MUS",
    "FAIL_CLOSED_INTEGRITY_ERROR",
)

_CONSTRAINT_ID_RE = re.compile(r"^C[1-4]_[A-Z0-9_]+$")
_HEX_SHA_RE = re.compile(r"^[0-9a-f]{7,40}$")


def _strict_bool(value: Any, name: str) -> bool:
    if type(value) is not bool:
        raise TypeError(f"{name} must be native bool, got {type(value).__name__}")
    return value


def _strict_int(value: Any, name: str) -> int:
    if type(value) is not int:
        raise TypeError(f"{name} must be native int, got {type(value).__name__}")
    return value


def validate_constraint_bank_structure(bank: dict[str, Any]) -> list[str]:
    """Validate constraint_bank.json against the frozen Task-0 contract."""
    errors: list[str] = []
    if not isinstance(bank, dict):
        return ["constraint_bank must be a JSON object"]

    if bank.get("schema_version") != "wave29-route2-constraint-bank/1":
        errors.append("invalid schema_version")

    baseline = bank.get("baseline_commit")
    if not isinstance(baseline, str) or not re.match(r"^[0-9a-f]{40}$", baseline):
        errors.append("baseline_commit must be a 40-char lowercase hex SHA")

    w28 = bank.get("wave28_commits")
    if not isinstance(w28, dict) or set(w28.keys()) != {"W28-A", "W28-B1", "W28-B2", "W28-C"}:
        errors.append("wave28_commits must contain exact keys W28-A, W28-B1, W28-B2, W28-C")

    excluded = bank.get("excluded_refuted_sources")
    if not isinstance(excluded, list) or not any(
        isinstance(e, dict) and e.get("track_code") == "W26-1" for e in excluded
    ):
        errors.append("excluded_refuted_sources must explicitly list refuted W26-1")

    var_list = bank.get("model_variables")
    if not isinstance(var_list, list):
        errors.append("model_variables must be a list")
    else:
        var_names = {v.get("name") for v in var_list if isinstance(v, dict)}
        missing_vars = [v for v in REQUIRED_MODEL_VARIABLES if v not in var_names]
        if missing_vars:
            errors.append(f"missing required model variables: {missing_vars}")

    if tuple(bank.get("blocks", ())) != REQUIRED_BLOCKS:
        errors.append("blocks must match REQUIRED_BLOCKS exactly")

    constraints = bank.get("constraints")
    if not isinstance(constraints, list) or len(constraints) < 30:
        errors.append("constraints must be a list with at least 30 entries")
        return errors

    seen_ids: set[str] = set()
    seen_blocks: set[str] = set()
    for idx, entry in enumerate(constraints):
        if not isinstance(entry, dict):
            errors.append(f"constraint[{idx}] is not an object")
            continue
        cid = entry.get("id", "")
        if not isinstance(cid, str) or not _CONSTRAINT_ID_RE.match(cid):
            errors.append(f"constraint[{idx}] invalid id {cid!r}")
        if cid in seen_ids:
            errors.append(f"duplicate constraint id {cid!r}")
        seen_ids.add(cid)

        blk = entry.get("block")
        if blk not in REQUIRED_BLOCKS:
            errors.append(f"{cid}: invalid block {blk!r}")
        else:
            seen_blocks.add(blk)

        sha = entry.get("commit_sha", "")
        if not isinstance(sha, str) or not _HEX_SHA_RE.match(sha):
            errors.append(f"{cid}: invalid commit_sha {sha!r}")
        if any(sha.startswith(bad) for bad in REFUTED_W26_1_SHAS):
            errors.append(f"{cid}: FORBIDDEN citation of refuted W26-1 commit {sha}")

        repo_path = entry.get("repo_path", "")
        if not isinstance(repo_path, str) or len(repo_path) < 5:
            errors.append(f"{cid}: invalid repo_path")
        if "wave26_1_coupled_multichannel_eft_sdp" in repo_path:
            errors.append(f"{cid}: FORBIDDEN citation of refuted W26-1 path {repo_path}")

        for req_field in (
            "name",
            "line_or_equation",
            "gate_id",
            "constraint_kind",
            "applies_to_modes",
            "symbolic_form",
            "source_verification_anchor",
        ):
            val = entry.get(req_field)
            if not isinstance(val, str) or not val.strip():
                errors.append(f"{cid}: missing or empty {req_field}")

        if not isinstance(entry.get("applies_to_cells"), list) or not entry["applies_to_cells"]:
            errors.append(f"{cid}: applies_to_cells must be non-empty list")
        if not isinstance(entry.get("variables_used"), list) or not entry["variables_used"]:
            errors.append(f"{cid}: variables_used must be non-empty list")
        if not isinstance(entry.get("exact_rational_params"), dict):
            errors.append(f"{cid}: exact_rational_params must be a dict")

    missing_blocks = [b for b in REQUIRED_BLOCKS if b not in seen_blocks]
    if missing_blocks:
        errors.append(f"missing blocks in constraints: {missing_blocks}")

    return errors


def evaluate_verdict(
    gate: dict[str, Any],
    evidence: dict[str, Any],
) -> dict[str, Any]:
    """Fail-closed reducer computing the frozen Wave 29 Route II verdict."""
    reasons: list[str] = []

    # 1. Governance & compute invariants (fail closed)
    remote_spend = evidence.get("remote_spend_usd")
    if type(remote_spend) not in (int, float) or remote_spend != 0:
        reasons.append("remote_spend_usd must be exactly 0")
    tracked_runs = _strict_int(evidence.get("tracked_runs_count"), "tracked_runs_count")
    if tracked_runs != 0:
        reasons.append("tracked_runs_count must be 0")

    if _strict_bool(evidence.get("fabricated_proxy_spectrum_used"), "fabricated_proxy_spectrum_used"):
        reasons.append("fabricated_proxy_spectrum_used must be false")
    if _strict_bool(evidence.get("refuted_w26_1_cited_as_valid"), "refuted_w26_1_cited_as_valid"):
        reasons.append("refuted W26-1 (ab0ae252) must never be cited as valid")
    if _strict_bool(evidence.get("link3_full_pass_claimed"), "link3_full_pass_claimed"):
        reasons.append("link3_full_pass_claimed must remain false")
    if _strict_bool(evidence.get("link4_day0_pass_claimed"), "link4_day0_pass_claimed"):
        reasons.append("link4_day0_pass_claimed must remain false")
    if evidence.get("gate_5_credit") != "OPEN":
        reasons.append("gate_5_credit must remain OPEN")
    if not _strict_bool(evidence.get("quarantined_ancestors_clean"), "quarantined_ancestors_clean"):
        reasons.append("quarantined_ancestors_clean must be true")

    # 2. Provenance & constraint bank integrity
    if not _strict_bool(evidence.get("constraint_bank_schema_valid"), "constraint_bank_schema_valid"):
        reasons.append("constraint_bank_schema_valid failed")
    if not _strict_bool(evidence.get("all_git_provenance_verified"), "all_git_provenance_verified"):
        reasons.append("all_git_provenance_verified failed")

    # 3. Audited cells & complete MUS/MCS checks
    audited_cells = gate["paradigm_cells"]["audited_mode_a"]
    novel_cells = gate["paradigm_cells"]["novel_mode_a"] + gate["paradigm_cells"]["novel_mode_b"]
    cell_results = evidence.get("cell_results", {})
    if not isinstance(cell_results, dict):
        reasons.append("cell_results must be a dict")
        cell_results = {}

    audited_unsat_count = 0
    audited_mus_complete = True
    total_muses = 0
    for cell in audited_cells:
        rec = cell_results.get(cell)
        if not isinstance(rec, dict):
            audited_mus_complete = False
            reasons.append(f"missing audited cell result: {cell}")
            continue
        if rec.get("status") != "UNSAT":
            reasons.append(f"audited cell {cell} unexpectedly has status {rec.get('status')!r}")
        else:
            audited_unsat_count += 1
        muses = rec.get("muses", [])
        if not isinstance(muses, list) or len(muses) == 0:
            audited_mus_complete = False
            reasons.append(f"audited cell {cell} has 0 MUSes")
        else:
            total_muses += len(muses)
        if not _strict_bool(rec.get("all_muses_verified_minimal"), f"{cell}.all_muses_verified_minimal"):
            audited_mus_complete = False
            reasons.append(f"audited cell {cell} failed MUS minimality verification")
        if not _strict_bool(rec.get("marco_enumeration_complete"), f"{cell}.marco_enumeration_complete"):
            audited_mus_complete = False
            reasons.append(f"audited cell {cell} MARCO enumeration incomplete")
        if not _strict_bool(rec.get("milp_crosscheck_consistent"), f"{cell}.milp_crosscheck_consistent"):
            audited_mus_complete = False
            reasons.append(f"audited cell {cell} MILP crosscheck inconsistent")

    # 4. Novel cells (Mode A + Mode B) & SAT witness verification
    novel_sat_cells: list[str] = []
    novel_unsat_cells: list[str] = []
    novel_complete = True
    for cell in novel_cells:
        rec = cell_results.get(cell)
        if not isinstance(rec, dict):
            novel_complete = False
            reasons.append(f"missing novel cell result: {cell}")
            continue
        st = rec.get("status")
        if st == "SAT":
            novel_sat_cells.append(cell)
            witnesses = rec.get("sat_witnesses", [])
            if not isinstance(witnesses, list) or len(witnesses) == 0:
                reasons.append(f"novel SAT cell {cell} has no witness tuples")
                novel_complete = False
            else:
                for w_idx, w in enumerate(witnesses):
                    if not isinstance(w, dict):
                        reasons.append(f"{cell}.witness[{w_idx}] invalid")
                        novel_complete = False
                        continue
                    if not _strict_bool(w.get("interval_verified_120dps"), f"{cell}.w[{w_idx}].interval_verified_120dps"):
                        reasons.append(f"{cell}.witness[{w_idx}] failed 120-dps interval verification")
                        novel_complete = False
                    if not _strict_bool(w.get("outside_waves_14_28_catalogs"), f"{cell}.w[{w_idx}].outside_waves_14_28_catalogs"):
                        reasons.append(f"{cell}.witness[{w_idx}] is not strictly outside Waves 14-28 catalogs")
                        novel_complete = False
                    gaps = w.get("microscopic_gap_tags", [])
                    if not isinstance(gaps, list) or len(gaps) == 0:
                        reasons.append(f"{cell}.witness[{w_idx}] missing explicit microscopic_gap_tags")
                        novel_complete = False
        elif st == "UNSAT":
            novel_unsat_cells.append(cell)
            if not _strict_bool(rec.get("all_muses_verified_minimal"), f"{cell}.all_muses_verified_minimal"):
                novel_complete = False
                reasons.append(f"novel UNSAT cell {cell} failed MUS minimality")
            if not _strict_bool(rec.get("marco_enumeration_complete"), f"{cell}.marco_enumeration_complete"):
                novel_complete = False
                reasons.append(f"novel UNSAT cell {cell} MARCO incomplete")
            muses = rec.get("muses", [])
            if isinstance(muses, list):
                total_muses += len(muses)
        else:
            novel_complete = False
            reasons.append(f"novel cell {cell} has invalid status {st!r}")

    # 5. Lean 4.36.0 & independent cross-check & hygiene
    lean = evidence.get("lean_verification", {})
    min_thms = int(gate["frozen_physics_thresholds"]["min_lean_theorems"])
    min_muts = int(gate["frozen_physics_thresholds"]["min_lean_mutations_rejected"])
    lean_ok = (
        isinstance(lean, dict)
        and lean.get("lean_passed") is True
        and lean.get("pure_init_only") is True
        and lean.get("warnings_count") == 0
        and lean.get("sorry_count") == 0
        and lean.get("classical_choice_count") == 0
        and lean.get("native_decide_count") == 0
        and isinstance(lean.get("theorems_count"), int)
        and lean["theorems_count"] >= min_thms
        and isinstance(lean.get("mutations_rejected"), int)
        and isinstance(lean.get("mutations_total"), int)
        and lean["mutations_rejected"] == lean["mutations_total"]
        and lean["mutations_rejected"] >= min_muts
    )
    if not lean_ok:
        reasons.append("Lean 4.36.0 pure-Init theorem or mutation battery failed")

    crosscheck_ok = _strict_bool(evidence.get("independent_crosscheck_passed"), "independent_crosscheck_passed")
    if not crosscheck_ok:
        reasons.append("independent zero-import cross-check failed")

    figures_ok = _strict_bool(evidence.get("figures_arial_pdffonts_verified"), "figures_arial_pdffonts_verified")
    if not figures_ok:
        reasons.append("Arial-only PDF/PNG figure verification failed")

    relaxation_ok = _strict_bool(evidence.get("one_axiom_relaxation_complete"), "one_axiom_relaxation_complete")
    if not relaxation_ok:
        reasons.append("1-axiom relaxation ablation incomplete")

    # Classify final verdict deterministically
    integrity_failures = [
        r for r in reasons
        if any(
            tok in r
            for tok in (
                "remote_spend_usd",
                "tracked_runs_count",
                "fabricated_proxy",
                "W26-1",
                "link3_full_pass_claimed",
                "link4_day0_pass_claimed",
                "gate_5_credit",
                "quarantined_ancestors",
                "constraint_bank_schema_valid",
                "all_git_provenance_verified",
            )
        )
    ]

    if integrity_failures:
        verdict = "FAIL_CLOSED_INTEGRITY_ERROR"
    elif not (
        audited_unsat_count == len(audited_cells)
        and audited_mus_complete
        and novel_complete
        and lean_ok
        and crosscheck_ok
        and figures_ok
        and relaxation_ok
    ):
        verdict = "PARTIAL_AUDIT_OR_INCOMPLETE_MUS"
    elif len(novel_sat_cells) > 0:
        verdict = "AUDITED_UNSAT_NOVEL_SAT_WITH_EXPLICIT_GAPS"
    else:
        verdict = "GLOBAL_UNSAT_UNDER_ENCODING"

    return {
        "verdict": verdict,
        "audited_cells_total": len(audited_cells),
        "audited_cells_unsat": audited_unsat_count,
        "novel_cells_total": len(novel_cells),
        "novel_cells_sat": sorted(novel_sat_cells),
        "novel_cells_unsat": sorted(novel_unsat_cells),
        "total_muses_extracted": total_muses,
        "lean_ok": lean_ok,
        "crosscheck_ok": crosscheck_ok,
        "figures_ok": figures_ok,
        "relaxation_ok": relaxation_ok,
        "link3_full_pass_claimed": False,
        "link4_day0_pass_claimed": False,
        "gate_5_credit": "OPEN",
        "fabricated_proxy_spectrum_used": False,
        "reasons": reasons,
    }


def load_gate(path: Path | None = None) -> dict[str, Any]:
    target = path or (Path(__file__).resolve().parent / "design_gate.json")
    return json.loads(target.read_text(encoding="utf-8"))
