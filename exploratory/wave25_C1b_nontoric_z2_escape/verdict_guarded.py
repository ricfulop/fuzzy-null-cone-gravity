"""Acyclic Amendment-01 guarded verdict reducer and SHA-pinned raw-result builder for Wave 25 C1b.

Keeps frozen Task-0 D00 (design_gate.json, verdict.py, test_gate.py at 10ed1cae) strictly immutable
and closes audit findings X1 (MAJOR), X2 (MINOR), and X3 (MINOR) from cipher #9179 and helix #9184.
"""
from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any

import verdict as v0

AMENDED_ALLOWED_VERDICTS: frozenset[str] = frozenset(
    {
        "C1B_GLOBAL_QUANTIZED_Z2_CANDIDATE_FOUND",
        "C1B_CONDITIONAL_QUANTIZED_WITH_BASE_LOCUS",
        "C1B_OBSTRUCTED_SCOPED_ALGEBRAIC_QUANTIZATION",
        "C1B_OBSTRUCTED_SCOPED_CONSTRUCTION_OR_RANK",
        "C1B_INCOMPLETE_OR_OPEN",
        "GATE_ERROR",
    }
)

RAW_RESULT_KEYS: tuple[str, ...] = (
    "results/g1_universal_tau41.json",
    "results/g2_base_family.json",
    "results/g3_fourfold_flux_rank.json",
    "results/g4_quantization_tadpole.json",
    "results/g5_lean_status.json",
    "results/g6_packaging_status.json",
)

ALLOWED_LEAN_AXIOMS: frozenset[str] = frozenset({"propext", "Quot.sound"})


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _is_hex64(val: Any) -> bool:
    return (
        type(val) is str
        and len(val) == 64
        and all(ch in "0123456789abcdef" for ch in val)
    )


def _req_bool(d: dict[str, Any], key: str, errors: list[str]) -> bool | None:
    val = d.get(key)
    if type(val) is not bool:
        errors.append(f"{key} must be strict bool, got {type(val).__name__}")
        return None
    return val


def _req_nonneg_int(d: dict[str, Any], key: str, errors: list[str]) -> int | None:
    val = d.get(key)
    if type(val) is not int or val < 0:
        errors.append(f"{key} must be strict non-negative int, got {val!r}")
        return None
    return val


def _req_nonempty_str(d: dict[str, Any], key: str, errors: list[str]) -> str | None:
    val = d.get(key)
    if type(val) is not str or not val.strip():
        errors.append(f"{key} must be non-empty str, got {val!r}")
        return None
    return val


def verify_frozen_d00_custody(gate_dir: Path) -> tuple[dict[str, Any], dict[str, Any], list[str]]:
    """Verify frozen D00 files against design_gate_amendment_01.json fail-closed."""
    errors: list[str] = []
    try:
        gate0 = v0.strict_load_file(gate_dir / "design_gate.json")
        amend1 = v0.strict_load_file(gate_dir / "design_gate_amendment_01.json")
    except Exception as exc:
        return {}, {}, [f"Gate JSON load failed: {exc}"]

    frozen_pins = amend1.get("frozen_d00_file_sha256")
    if not isinstance(frozen_pins, dict):
        errors.append("design_gate_amendment_01.json missing frozen_d00_file_sha256")
        return gate0, amend1, errors

    for fname in ("design_gate.json", "verdict.py", "test_gate.py"):
        exp_sha = frozen_pins.get(fname)
        fpath = gate_dir / fname
        if not _is_hex64(exp_sha):
            errors.append(f"Invalid pinned D00 sha256 for {fname}")
        elif not fpath.is_file():
            errors.append(f"Missing frozen D00 file: {fname}")
        elif _sha256_file(fpath) != exp_sha:
            errors.append(f"Frozen D00 file mutated: {fname}")

    return gate0, amend1, errors


def evaluate_verdict_amendment_01(summary: dict[str, Any]) -> dict[str, Any]:
    """Fail-closed Amendment-01 production reducer closing X1 (MAJOR).

    Routes honest negative results (universal vertical rank <= 2, construction obstruction,
    or G1 PASS_CONDITIONAL with verified pins/B0) to dedicated scoped classes rather than
    GATE_ERROR, while keeping GATE_ERROR strict for schema, custody, tamper, non-physical,
    Lean, or metric-contradiction failures.
    """
    errors: list[str] = []
    if not isinstance(summary, dict):
        return {
            "overall_verdict": "GATE_ERROR",
            "gate_ok": False,
            "errors": ["summary must be dict"],
        }

    missing = sorted(v0.REQUIRED_TOP_KEYS - set(summary.keys()))
    extra = sorted(set(summary.keys()) - v0.REQUIRED_TOP_KEYS)
    if missing:
        errors.append(f"Missing required keys: {missing}")
    if extra:
        errors.append(f"Unexpected extra keys: {extra}")

    schema_version = _req_nonneg_int(summary, "schema_version", errors)
    if schema_version is not None and schema_version != 1:
        errors.append(f"schema_version must be 1, got {schema_version}")

    ctrl = summary.get("control_classification")
    if type(ctrl) is not str or ctrl != "physical":
        errors.append(
            f"control_classification must be strictly 'physical', got {ctrl!r}"
        )

    probe_grades = summary.get("probe_grades")
    grades: dict[str, str] = {}
    if not isinstance(probe_grades, dict):
        errors.append("probe_grades must be dict")
    else:
        pg_missing = sorted(set(v0.REQUIRED_PROBES) - set(probe_grades.keys()))
        pg_extra = sorted(set(probe_grades.keys()) - set(v0.REQUIRED_PROBES))
        if pg_missing:
            errors.append(f"Missing probe_grades keys: {pg_missing}")
        if pg_extra:
            errors.append(f"Unexpected probe_grades keys: {pg_extra}")
        for pname in v0.REQUIRED_PROBES:
            gval = probe_grades.get(pname)
            if type(gval) is not str or gval not in v0.ALLOWED_PROBE_GRADES:
                errors.append(f"Invalid grade for {pname}: {gval!r}")
            else:
                grades[pname] = gval

    pins_ver = _req_nonneg_int(summary, "upstream_pins_verified_count", errors)
    pins_exp = _req_nonneg_int(summary, "upstream_pins_expected_count", errors)
    b0_pass = _req_bool(summary, "baseline_b0_exact_replay_pass", errors)
    bases_n = _req_nonneg_int(summary, "bases_audited_count", errors)
    picard_n = _req_nonneg_int(summary, "distinct_picard_ranks_count", errors)
    rank3_n = _req_nonneg_int(summary, "bases_with_rank_ge_3_vertical_flux", errors)
    clear_fix_n = _req_nonneg_int(summary, "bases_clearing_fixed_base_component", errors)
    quant_n = _req_nonneg_int(
        summary, "bases_with_quantized_integral_g4_and_positive_tadpole", errors
    )
    quant_clear_n = _req_nonneg_int(
        summary, "bases_with_zero_forced_fixed_components_and_quantized_g4", errors
    )

    lean_thms = _req_nonneg_int(summary, "lean_theorem_count", errors)
    lean_muts = _req_nonneg_int(summary, "lean_live_mutations_killed", errors)
    lean_zimp = _req_bool(summary, "lean_zero_imports", errors)
    lean_zcc = _req_bool(summary, "lean_zero_classical_choice", errors)
    lean_zforb = _req_bool(summary, "lean_zero_forbidden_tokens", errors)

    xcheck_ok = _req_bool(summary, "zero_import_crosscheck_pass", errors)
    fig_ok = _req_bool(summary, "figure_arial_only_pass", errors)
    tamper_ok = _req_bool(summary, "every_leaf_handoff_tamper_pass", errors)

    spend_usd = _req_nonneg_int(summary, "remote_spend_usd", errors)
    tracked_runs = _req_nonneg_int(summary, "tracked_runs_count", errors)

    for k in (
        "link3_full_pass_claimed",
        "link4_gate5_claimed",
        "dim5_proton_decay_protected_by_z2",
        "moduli_stabilization_claimed",
        "c3_yukawa_rank3_claimed",
    ):
        val = _req_bool(summary, k, errors)
        if val is True:
            errors.append(f"{k} must remain False under frozen Task-0 scope")

    if spend_usd is not None and spend_usd != 0:
        errors.append(f"remote_spend_usd must be 0, got {spend_usd}")
    if tracked_runs is not None and tracked_runs != 0:
        errors.append(f"tracked_runs_count must be 0, got {tracked_runs}")
    if pins_exp is not None and pins_exp != 12:
        errors.append(f"upstream_pins_expected_count must be 12, got {pins_exp}")
    if pins_ver is not None and pins_exp is not None and pins_ver > pins_exp:
        errors.append("upstream_pins_verified_count exceeds upstream_pins_expected_count")

    if bases_n is not None:
        if rank3_n is not None and rank3_n > bases_n:
            errors.append("bases_with_rank_ge_3_vertical_flux > bases_audited_count")
        if clear_fix_n is not None and clear_fix_n > bases_n:
            errors.append("bases_clearing_fixed_base_component > bases_audited_count")
        if quant_n is not None and quant_n > bases_n:
            errors.append(
                "bases_with_quantized_integral_g4_and_positive_tadpole > bases_audited_count"
            )
        if quant_clear_n is not None and quant_n is not None and quant_clear_n > quant_n:
            errors.append(
                "bases_with_zero_forced_fixed_components_and_quantized_g4 > quantized count"
            )
        if (
            quant_clear_n is not None
            and clear_fix_n is not None
            and quant_clear_n > clear_fix_n
        ):
            errors.append(
                "bases_with_zero_forced_fixed_components_and_quantized_g4 > clear_fix count"
            )
        if picard_n is not None and picard_n > bases_n:
            errors.append("distinct_picard_ranks_count > bases_audited_count")

    if errors:
        return {"overall_verdict": "GATE_ERROR", "gate_ok": False, "errors": errors}

    if any(grades[p] == "FAIL" for p in v0.REQUIRED_PROBES):
        return {
            "overall_verdict": "GATE_ERROR",
            "gate_ok": False,
            "errors": [
                f"Probe failed: {p}" for p in v0.REQUIRED_PROBES if grades[p] == "FAIL"
            ],
        }

    if any(grades[p] == "OPEN" for p in v0.REQUIRED_PROBES):
        return {
            "overall_verdict": "C1B_INCOMPLETE_OR_OPEN",
            "gate_ok": True,
            "errors": [],
        }

    g1 = grades["G1_upstream_pins_and_universal_tau41_pushforward"]
    g2 = grades["G2_nontoric_global_base_family_geometry"]
    g3 = grades["G3_multibase_fourfold_vertical_flux_rank"]
    g4 = grades["G4_algebraic_g4_quantization_and_tadpole_audit"]
    g5 = grades["G5_pure_init_lean_certificates"]
    g6 = grades["G6_zero_import_crosscheck_figure_and_packaging"]

    # G1: pins and B0 replay must hold even under PASS_CONDITIONAL; OBSTRUCTED_SCOPED on G1 is broken custody
    if g1 not in ("VERIFIED_PASS", "PASS_CONDITIONAL"):
        errors.append(f"G1 must be VERIFIED_PASS or PASS_CONDITIONAL, got {g1}")
    if pins_ver != 12 or not b0_pass:
        errors.append("G1 requires 12/12 upstream pins verified and baseline B0 replay PASS")

    # G2: VERIFIED_PASS requires full >=5 bases / >=3 Picard ranks; PASS_CONDITIONAL or OBSTRUCTED_SCOPED requires >=1 base (at least B0)
    if g2 == "VERIFIED_PASS":
        if bases_n < 5 or picard_n < 3:
            errors.append("G2 VERIFIED_PASS requires >= 5 bases across >= 3 Picard ranks")
    elif g2 in ("PASS_CONDITIONAL", "OBSTRUCTED_SCOPED"):
        if bases_n < 1 or picard_n < 1:
            errors.append(f"G2 {g2} requires >= 1 audited base and >= 1 Picard rank")

    # G3: OBSTRUCTED_SCOPED requires rank3_n == 0 (universal rank <= 2); VERIFIED_PASS allows rank3_n == 0 (e.g. Case B or rank-2 + A(C1) escape)
    if g3 == "OBSTRUCTED_SCOPED" and rank3_n != 0:
        errors.append("G3 OBSTRUCTED_SCOPED contradicts bases_with_rank_ge_3_vertical_flux > 0")

    # G5 and G6: verification/packaging infrastructure must strictly PASS for any decisive verdict
    if g5 != "VERIFIED_PASS":
        errors.append("G5 must be VERIFIED_PASS for final verdict")
    if (
        lean_thms < 24
        or lean_muts < 10
        or not lean_zimp
        or not lean_zcc
        or not lean_zforb
    ):
        errors.append("G5 Lean thresholds not met (>=24 thms, >=10 muts, pure-Init, 0 CC)")

    if g6 != "VERIFIED_PASS":
        errors.append("G6 must be VERIFIED_PASS for final verdict")
    if not (xcheck_ok and fig_ok and tamper_ok):
        errors.append("G6 requires zero-import crosscheck, Arial figure, and leaf-tamper PASS")

    if errors:
        return {"overall_verdict": "GATE_ERROR", "gate_ok": False, "errors": errors}

    # Final grade-driven routing (all 6 classes cleanly reachable, zero contradictions)
    if g4 == "VERIFIED_PASS":
        if g2 == "OBSTRUCTED_SCOPED" or g3 == "OBSTRUCTED_SCOPED":
            return {
                "overall_verdict": "GATE_ERROR",
                "gate_ok": False,
                "errors": ["G4 VERIFIED_PASS contradicts OBSTRUCTED_SCOPED on G2 or G3"],
            }
        if quant_n < 1 or quant_clear_n < 1:
            return {
                "overall_verdict": "GATE_ERROR",
                "gate_ok": False,
                "errors": [
                    "G4 VERIFIED_PASS requires quantized_integral_g4 >= 1 and zero_forced_fixed_components_and_quantized_g4 >= 1"
                ],
            }
        if g1 == "VERIFIED_PASS" and g2 == "VERIFIED_PASS" and g3 == "VERIFIED_PASS":
            return {
                "overall_verdict": "C1B_GLOBAL_QUANTIZED_Z2_CANDIDATE_FOUND",
                "gate_ok": True,
                "errors": [],
            }
        return {
            "overall_verdict": "C1B_CONDITIONAL_QUANTIZED_WITH_BASE_LOCUS",
            "gate_ok": True,
            "errors": [],
        }

    if g4 == "PASS_CONDITIONAL":
        if g2 == "OBSTRUCTED_SCOPED" or g3 == "OBSTRUCTED_SCOPED":
            return {
                "overall_verdict": "GATE_ERROR",
                "gate_ok": False,
                "errors": ["G4 PASS_CONDITIONAL contradicts OBSTRUCTED_SCOPED on G2 or G3"],
            }
        if quant_n < 1 or quant_clear_n != 0:
            return {
                "overall_verdict": "GATE_ERROR",
                "gate_ok": False,
                "errors": [
                    "G4 PASS_CONDITIONAL requires quantized_integral_g4 >= 1 and zero_forced_fixed_components_and_quantized_g4 == 0"
                ],
            }
        return {
            "overall_verdict": "C1B_CONDITIONAL_QUANTIZED_WITH_BASE_LOCUS",
            "gate_ok": True,
            "errors": [],
        }

    if g4 == "OBSTRUCTED_SCOPED":
        if quant_n != 0 or quant_clear_n != 0:
            return {
                "overall_verdict": "GATE_ERROR",
                "gate_ok": False,
                "errors": ["G4 OBSTRUCTED_SCOPED requires quantized counts == 0"],
            }
        if (
            g2 == "OBSTRUCTED_SCOPED"
            or g3 == "OBSTRUCTED_SCOPED"
            or rank3_n == 0
            or bases_n < 5
            or picard_n < 3
        ):
            return {
                "overall_verdict": "C1B_OBSTRUCTED_SCOPED_CONSTRUCTION_OR_RANK",
                "gate_ok": True,
                "errors": [],
            }
        return {
            "overall_verdict": "C1B_OBSTRUCTED_SCOPED_ALGEBRAIC_QUANTIZATION",
            "gate_ok": True,
            "errors": [],
        }

    return {
        "overall_verdict": "GATE_ERROR",
        "gate_ok": False,
        "errors": [f"Unhandled G4 grade: {g4!r}"],
    }


def _check_obstruction_witness(
    raw_obj: dict[str, Any], base_dir: Path, label: str, errors: list[str]
) -> None:
    """Require any OBSTRUCTED_SCOPED probe to name an existing, SHA-256-matched witness file."""
    wpath_rel = _req_nonempty_str(raw_obj, "obstruction_witness_file", errors)
    wsha = raw_obj.get("obstruction_witness_sha256")
    if not _is_hex64(wsha):
        errors.append(f"{label} OBSTRUCTED_SCOPED missing valid 64-hex obstruction_witness_sha256")
        return
    if wpath_rel is None:
        return
    wpath = (base_dir / wpath_rel).resolve()
    try:
        wpath.relative_to(base_dir.resolve())
    except ValueError:
        errors.append(f"{label} obstruction_witness_file escapes base_dir: {wpath_rel!r}")
        return
    if not wpath.is_file():
        errors.append(f"{label} obstruction_witness_file not found: {wpath_rel!r}")
        return
    if _sha256_file(wpath) != wsha:
        errors.append(f"{label} obstruction_witness_sha256 mismatch for {wpath_rel!r}")


def build_summary_from_results(
    results_manifest: dict[str, str],
    base_dir: Path,
    gate_dir: Path | None = None,
) -> tuple[dict[str, Any] | None, list[str]]:
    """Derive a complete verdict summary directly from SHA-256-pinned raw probe JSON files (X2).

    Never trusts caller-supplied counts, booleans, or composite summary flags.
    """
    gdir = gate_dir if gate_dir is not None else base_dir
    gate0, amend1, errors = verify_frozen_d00_custody(gdir)
    if errors:
        return None, errors

    if not isinstance(results_manifest, dict):
        return None, ["results_manifest must be dict"]

    missing_m = sorted(set(RAW_RESULT_KEYS) - set(results_manifest.keys()))
    extra_m = sorted(set(results_manifest.keys()) - set(RAW_RESULT_KEYS))
    if missing_m or extra_m:
        return None, [
            f"results_manifest key mismatch: missing={missing_m}, extra={extra_m}"
        ]

    loaded: dict[str, dict[str, Any]] = {}
    for rel in RAW_RESULT_KEYS:
        exp_sha = results_manifest[rel]
        if not _is_hex64(exp_sha):
            errors.append(f"Invalid manifest sha256 for {rel}: {exp_sha!r}")
            continue
        fpath = (base_dir / rel).resolve()
        try:
            fpath.relative_to(base_dir.resolve())
        except ValueError:
            errors.append(f"Path escape rejected for {rel}")
            continue
        if not fpath.is_file():
            errors.append(f"Missing raw result file: {rel}")
            continue
        actual_sha = _sha256_file(fpath)
        if actual_sha != exp_sha:
            errors.append(f"SHA-256 mismatch on {rel}: expected {exp_sha}, got {actual_sha}")
            continue
        try:
            doc = v0.strict_load_file(fpath)
        except Exception as exc:
            errors.append(f"Strict JSON load failed on {rel}: {exc}")
            continue
        if not isinstance(doc, dict):
            errors.append(f"{rel} top-level must be dict")
            continue
        if doc.get("control_classification") != "physical":
            errors.append(
                f"{rel} control_classification must be strictly 'physical', got {doc.get('control_classification')!r}"
            )
            continue
        loaded[rel] = doc

    if errors:
        return None, errors

    g1_raw = loaded["results/g1_universal_tau41.json"]
    g2_raw = loaded["results/g2_base_family.json"]
    g3_raw = loaded["results/g3_fourfold_flux_rank.json"]
    g4_raw = loaded["results/g4_quantization_tadpole.json"]
    g5_raw = loaded["results/g5_lean_status.json"]
    g6_raw = loaded["results/g6_packaging_status.json"]

    # --- Derive G1 directly from upstream pin records and pinned B0 targets (X3) ---
    expected_pins: dict[str, Any] = gate0["upstream_pinned_inputs"]
    raw_pins = g1_raw.get("upstream_pins_verified")
    pins_verified_count = 0
    if not isinstance(raw_pins, dict):
        errors.append("g1 missing dict upstream_pins_verified")
    else:
        for pin_name, spec in expected_pins.items():
            rec = raw_pins.get(pin_name)
            if (
                isinstance(rec, dict)
                and rec.get("sha256") == spec["sha256"]
                and type(rec.get("bytes")) is int
                and rec.get("bytes") == spec["bytes"]
                and rec.get("verified") is True
            ):
                pins_verified_count += 1
            else:
                errors.append(f"g1 upstream pin failed verification: {pin_name}")

    b0_targets: dict[str, Any] = amend1["baseline_b0_expected_targets"]
    raw_b0 = g1_raw.get("baseline_b0_replay")
    b0_replay_ok = True
    if not isinstance(raw_b0, dict):
        errors.append("g1 missing dict baseline_b0_replay")
        b0_replay_ok = False
    else:
        for tkey, tspec in b0_targets.items():
            if (
                tkey not in raw_b0
                or type(raw_b0[tkey]) is not type(tspec["value"])
                or raw_b0[tkey] != tspec["value"]
            ):
                errors.append(
                    f"g1 baseline B0 target mismatch for {tkey}: expected {tspec['value']!r}, got {raw_b0.get(tkey)!r}"
                )
                b0_replay_ok = False

    g1_scope_cond = g1_raw.get("conditional_scope_note")
    if g1_scope_cond is not None and type(g1_scope_cond) is not str:
        errors.append("g1 conditional_scope_note must be str or null")
    g1_grade = (
        "PASS_CONDITIONAL"
        if (b0_replay_ok and pins_verified_count == 12 and isinstance(g1_scope_cond, str) and g1_scope_cond.strip())
        else ("VERIFIED_PASS" if (b0_replay_ok and pins_verified_count == 12) else "FAIL")
    )

    # --- Derive G2 directly from raw base records ---
    raw_bases = g2_raw.get("bases")
    if not isinstance(raw_bases, list) or len(raw_bases) == 0:
        errors.append("g2 bases must be non-empty list")
        raw_bases = []

    base_ids: set[str] = set()
    picard_ranks: set[int] = set()
    clear_fixed_ids: set[str] = set()
    for idx, b in enumerate(raw_bases):
        if not isinstance(b, dict):
            errors.append(f"g2 bases[{idx}] must be dict")
            continue
        bid = _req_nonempty_str(b, "base_id", errors)
        if bid is not None:
            if bid in base_ids:
                errors.append(f"g2 duplicate base_id: {bid!r}")
            base_ids.add(bid)
        h11 = _req_nonneg_int(b, "h11_B", errors)
        if h11 is not None:
            if h11 < 1:
                errors.append(f"g2 {bid}: h11_B must be >= 1")
            picard_ranks.add(h11)
        fixed_cnt = _req_nonneg_int(b, "fixed_base_component_count", errors)
        c_perp = _req_bool(b, "c_perp_pic_B", errors)
        b2_meets = _req_bool(b, "b2_meets_S", errors)
        g4_nz = _req_bool(b, "gamma4_nonzero", errors)
        smooth = _req_bool(b, "smooth_nontoric_verified", errors)
        if smooth is False:
            errors.append(f"g2 {bid}: smooth_nontoric_verified is False")
        if (
            bid is not None
            and fixed_cnt == 0
            and c_perp is True
            and b2_meets is False
            and g4_nz is True
            and smooth is True
        ):
            clear_fixed_ids.add(bid)

    g2_obstructed = _req_bool(g2_raw, "construction_obstructed", errors)
    if g2_obstructed is True:
        _check_obstruction_witness(g2_raw, base_dir, "g2", errors)
        g2_grade = "OBSTRUCTED_SCOPED"
    elif len(base_ids) >= 5 and len(picard_ranks) >= 3:
        g2_grade = "VERIFIED_PASS"
    elif len(base_ids) >= 1:
        g2_grade = "PASS_CONDITIONAL"
    else:
        g2_grade = "FAIL"

    # --- Derive G3 directly from raw fourfold vertical-flux records ---
    raw_ff = g3_raw.get("fourfold_bases")
    if not isinstance(raw_ff, list) or len(raw_ff) == 0:
        errors.append("g3 fourfold_bases must be non-empty list")
        raw_ff = []

    ff_ids: set[str] = set()
    rank3_ids: set[str] = set()
    for idx, f in enumerate(raw_ff):
        if not isinstance(f, dict):
            errors.append(f"g3 fourfold_bases[{idx}] must be dict")
            continue
        bid = _req_nonempty_str(f, "base_id", errors)
        if bid is not None:
            if bid in ff_ids:
                errors.append(f"g3 duplicate base_id: {bid!r}")
            ff_ids.add(bid)
        vrank = _req_nonneg_int(f, "allowed_vertical_flux_rank", errors)
        c1_ok = _req_bool(f, "c1_Y4_zero_verified", errors)
        if c1_ok is False:
            errors.append(f"g3 {bid}: c1_Y4_zero_verified is False")
        if bid is not None and vrank is not None and vrank >= 3:
            rank3_ids.add(bid)

    if ff_ids != base_ids:
        errors.append(f"g3 base_id set mismatch vs g2: g2={sorted(base_ids)}, g3={sorted(ff_ids)}")

    g3_obstructed = _req_bool(g3_raw, "rank_obstructed", errors)
    if g3_obstructed is True:
        _check_obstruction_witness(g3_raw, base_dir, "g3", errors)
        g3_grade = "OBSTRUCTED_SCOPED"
    else:
        g3_grade = "VERIFIED_PASS"

    # --- Derive G4 directly from raw quantization/tadpole records ---
    raw_q = g4_raw.get("quantization_audits")
    if not isinstance(raw_q, list) or len(raw_q) == 0:
        errors.append("g4 quantization_audits must be non-empty list")
        raw_q = []

    q_ids: set[str] = set()
    quant_pass_ids: set[str] = set()
    for idx, q in enumerate(raw_q):
        if not isinstance(q, dict):
            errors.append(f"g4 quantization_audits[{idx}] must be dict")
            continue
        bid = _req_nonempty_str(q, "base_id", errors)
        if bid is not None:
            if bid in q_ids:
                errors.append(f"g4 duplicate base_id: {bid!r}")
            q_ids.add(bid)
        chi10 = q.get("chi_10")
        chi5m = q.get("chi_5bar_M")
        chih1 = q.get("chi_H_C1")
        chih2 = q.get("chi_H_C2")
        witten_ok = _req_bool(q, "witten_shifted_quantization_integral", errors)
        nd3_int = _req_bool(q, "n_D3_integral", errors)
        nd3_nonneg = _req_bool(q, "n_D3_nonnegative", errors)
        if (
            bid is not None
            and type(chi10) is int
            and chi10 == 3
            and type(chi5m) is int
            and chi5m == 3
            and type(chih1) is int
            and chih1 == 0
            and type(chih2) is int
            and chih2 == 0
            and witten_ok is True
            and nd3_int is True
            and nd3_nonneg is True
        ):
            quant_pass_ids.add(bid)

    if q_ids != base_ids:
        errors.append(f"g4 base_id set mismatch vs g2: g2={sorted(base_ids)}, g4={sorted(q_ids)}")

    quant_clear_ids = quant_pass_ids & clear_fixed_ids
    if len(quant_pass_ids) >= 1 and len(quant_clear_ids) >= 1:
        g4_grade = "VERIFIED_PASS"
    elif len(quant_pass_ids) >= 1:
        g4_grade = "PASS_CONDITIONAL"
    else:
        _check_obstruction_witness(g4_raw, base_dir, "g4", errors)
        g4_grade = "OBSTRUCTED_SCOPED"

    # --- Derive G5 directly from raw Lean theorem & mutation lists ---
    raw_thms = g5_raw.get("theorems")
    raw_muts = g5_raw.get("mutations")
    lean_zimp = _req_bool(g5_raw, "zero_imports", errors)
    lean_zforb = _req_bool(g5_raw, "zero_forbidden_tokens", errors)
    lean_ver = _req_nonempty_str(g5_raw, "lean_version", errors)
    if lean_ver is not None and lean_ver != "4.36.0":
        errors.append(f"g5 lean_version must be '4.36.0', got {lean_ver!r}")

    lean_thm_count = 0
    lean_zcc = True
    if not isinstance(raw_thms, list):
        errors.append("g5 theorems must be list")
        lean_zcc = False
    else:
        seen_thms: set[str] = set()
        for idx, t in enumerate(raw_thms):
            if not isinstance(t, dict):
                errors.append(f"g5 theorems[{idx}] must be dict")
                lean_zcc = False
                continue
            tname = _req_nonempty_str(t, "name", errors)
            axioms = t.get("axioms")
            if tname is not None:
                if tname in seen_thms:
                    errors.append(f"g5 duplicate theorem name: {tname!r}")
                seen_thms.add(tname)
            if not isinstance(axioms, list) or not all(type(a) is str for a in axioms):
                errors.append(f"g5 theorem {tname}: axioms must be list[str]")
                lean_zcc = False
                continue
            if not set(axioms).issubset(ALLOWED_LEAN_AXIOMS):
                errors.append(f"g5 theorem {tname}: disallowed axioms {axioms!r}")
                lean_zcc = False
        lean_thm_count = len(seen_thms)

    lean_muts_killed = 0
    if not isinstance(raw_muts, list):
        errors.append("g5 mutations must be list")
    else:
        for idx, m in enumerate(raw_muts):
            if not isinstance(m, dict):
                errors.append(f"g5 mutations[{idx}] must be dict")
                continue
            _req_nonempty_str(m, "name", errors)
            rej = _req_bool(m, "rejected", errors)
            if rej is True:
                lean_muts_killed += 1

    g5_grade = (
        "VERIFIED_PASS"
        if (
            lean_thm_count >= 24
            and lean_muts_killed >= 10
            and lean_zimp is True
            and lean_zcc is True
            and lean_zforb is True
        )
        else "FAIL"
    )

    # --- Derive G6 directly from raw packaging record ---
    xcheck_ok = _req_bool(g6_raw, "zero_import_crosscheck_pass", errors)
    fig_ok = _req_bool(g6_raw, "figure_arial_only_pass", errors)
    tamper_ok = _req_bool(g6_raw, "every_leaf_handoff_tamper_pass", errors)
    spend_usd = _req_nonneg_int(g6_raw, "remote_spend_usd", errors)
    tracked_runs = _req_nonneg_int(g6_raw, "tracked_runs_count", errors)
    l3_flag = _req_bool(g6_raw, "link3_full_pass_claimed", errors)
    l4_flag = _req_bool(g6_raw, "link4_gate5_claimed", errors)
    d5_flag = _req_bool(g6_raw, "dim5_proton_decay_protected_by_z2", errors)
    mod_flag = _req_bool(g6_raw, "moduli_stabilization_claimed", errors)
    c3_flag = _req_bool(g6_raw, "c3_yukawa_rank3_claimed", errors)

    g6_grade = (
        "VERIFIED_PASS"
        if (xcheck_ok is True and fig_ok is True and tamper_ok is True)
        else "FAIL"
    )

    if errors:
        return None, errors

    summary: dict[str, Any] = {
        "schema_version": 1,
        "control_classification": "physical",
        "probe_grades": {
            "G1_upstream_pins_and_universal_tau41_pushforward": g1_grade,
            "G2_nontoric_global_base_family_geometry": g2_grade,
            "G3_multibase_fourfold_vertical_flux_rank": g3_grade,
            "G4_algebraic_g4_quantization_and_tadpole_audit": g4_grade,
            "G5_pure_init_lean_certificates": g5_grade,
            "G6_zero_import_crosscheck_figure_and_packaging": g6_grade,
        },
        "upstream_pins_verified_count": pins_verified_count,
        "upstream_pins_expected_count": 12,
        "baseline_b0_exact_replay_pass": b0_replay_ok,
        "bases_audited_count": len(base_ids),
        "distinct_picard_ranks_count": len(picard_ranks),
        "bases_with_rank_ge_3_vertical_flux": len(rank3_ids),
        "bases_clearing_fixed_base_component": len(clear_fixed_ids),
        "bases_with_quantized_integral_g4_and_positive_tadpole": len(quant_pass_ids),
        "bases_with_zero_forced_fixed_components_and_quantized_g4": len(quant_clear_ids),
        "lean_theorem_count": lean_thm_count,
        "lean_live_mutations_killed": lean_muts_killed,
        "lean_zero_imports": lean_zimp,
        "lean_zero_classical_choice": lean_zcc,
        "lean_zero_forbidden_tokens": lean_zforb,
        "zero_import_crosscheck_pass": xcheck_ok,
        "figure_arial_only_pass": fig_ok,
        "every_leaf_handoff_tamper_pass": tamper_ok,
        "remote_spend_usd": spend_usd,
        "tracked_runs_count": tracked_runs,
        "link3_full_pass_claimed": l3_flag,
        "link4_gate5_claimed": l4_flag,
        "dim5_proton_decay_protected_by_z2": d5_flag,
        "moduli_stabilization_claimed": mod_flag,
        "c3_yukawa_rank3_claimed": c3_flag,
    }
    return summary, []


def evaluate_from_result_files(
    results_manifest: dict[str, str],
    base_dir: Path,
    gate_dir: Path | None = None,
) -> dict[str, Any]:
    """Trust-boundary-closed production entry point: SHA-pinned raw files -> summary -> verdict."""
    summary, errors = build_summary_from_results(results_manifest, base_dir, gate_dir=gate_dir)
    if errors or summary is None:
        return {
            "overall_verdict": "GATE_ERROR",
            "gate_ok": False,
            "errors": errors,
            "derived_summary": None,
        }
    res = evaluate_verdict_amendment_01(summary)
    res["derived_summary"] = summary
    return res
