"""Acyclic Amendment-02 hardened verdict reducer and raw-result trust-boundary verifier for Wave 25 C1b.

Keeps frozen D00 (10ed1cae) and D01 (a1ddb135) files 0-byte untouched while closing:
- Y1 (MAJOR, cipher #9401, krypton #9417, helix #9445): strict G4 schema + live Wu/HRR n_D3 recomputation
- Y2 (MINOR, cipher #9401): strict JSON parsing & base_id cross-join of obstruction witness contents
- Y3 (MINOR, cipher #9401): preregistered G2 family coverage required before any OBSTRUCTED_* headline
- Y4 (MINOR, cipher #9401): SHA-256 custody pins over all 6 frozen D00 + D01 files
- Z1/Z2 (MINOR, cipher #9458, krypton #9477, helix #9490): basis-independent pre-fit B0 matrix verification
"""
from __future__ import annotations

from fractions import Fraction as Fr
import hashlib
from pathlib import Path
from typing import Any

import verdict as v0
import verdict_guarded as vg1

ALLOWED_LEAN_AXIOMS: frozenset[str] = frozenset({"propext", "Quot.sound"})
RAW_RESULT_KEYS: tuple[str, ...] = vg1.RAW_RESULT_KEYS


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _is_hex64(val: Any) -> bool:
    return (
        type(val) is str
        and len(val) == 64
        and all(ch in "0123456789abcdef" for ch in val)
    )


def _req_bool(d: dict[str, Any], key: str, errors: list[str], ctx: str = "") -> bool | None:
    prefix = f"{ctx}." if ctx else ""
    if key not in d:
        errors.append(f"Missing required bool {prefix}{key}")
        return None
    val = d[key]
    if type(val) is not bool:
        errors.append(f"{prefix}{key} must be strict bool, got {type(val).__name__}")
        return None
    return val


def _req_int(d: dict[str, Any], key: str, errors: list[str], ctx: str = "") -> int | None:
    prefix = f"{ctx}." if ctx else ""
    if key not in d:
        errors.append(f"Missing required int {prefix}{key}")
        return None
    val = d[key]
    if type(val) is not int:
        errors.append(f"{prefix}{key} must be strict int, got {type(val).__name__}")
        return None
    return val


def _req_nonneg_int(d: dict[str, Any], key: str, errors: list[str], ctx: str = "") -> int | None:
    val = _req_int(d, key, errors, ctx=ctx)
    if val is not None and val < 0:
        prefix = f"{ctx}." if ctx else ""
        errors.append(f"{prefix}{key} must be >= 0, got {val}")
        return None
    return val


def _req_nonempty_str(d: dict[str, Any], key: str, errors: list[str], ctx: str = "") -> str | None:
    prefix = f"{ctx}." if ctx else ""
    if key not in d:
        errors.append(f"Missing required str {prefix}{key}")
        return None
    val = d[key]
    if type(val) is not str or not val.strip():
        errors.append(f"{prefix}{key} must be non-empty str, got {val!r}")
        return None
    return val


def _req_fraction_str(d: dict[str, Any], key: str, errors: list[str], ctx: str = "") -> Fr | None:
    raw = _req_nonempty_str(d, key, errors, ctx=ctx)
    if raw is None:
        return None
    if "." in raw or "e" in raw.lower():
        prefix = f"{ctx}." if ctx else ""
        errors.append(f"{prefix}{key} must be exact integer or p/q rational string, got {raw!r}")
        return None
    try:
        return Fr(raw)
    except Exception as exc:
        prefix = f"{ctx}." if ctx else ""
        errors.append(f"{prefix}{key} invalid rational string {raw!r}: {exc}")
        return None


def verify_frozen_d00_d01_custody(
    gate_dir: Path,
) -> tuple[dict[str, Any], dict[str, Any], dict[str, Any], list[str]]:
    """Verify all 6 frozen D00 + D01 files against design_gate_amendment_02.json (Y4)."""
    errors: list[str] = []
    try:
        gate0 = v0.strict_load_file(gate_dir / "design_gate.json")
        amend1 = v0.strict_load_file(gate_dir / "design_gate_amendment_01.json")
        amend2 = v0.strict_load_file(gate_dir / "design_gate_amendment_02.json")
    except Exception as exc:
        return {}, {}, {}, [f"Gate JSON load failed: {exc}"]

    frozen_pins = amend2.get("frozen_d00_d01_file_sha256")
    if not isinstance(frozen_pins, dict):
        return gate0, amend1, amend2, ["design_gate_amendment_02.json missing frozen_d00_d01_file_sha256"]

    expected_files = (
        "design_gate.json",
        "verdict.py",
        "test_gate.py",
        "design_gate_amendment_01.json",
        "verdict_guarded.py",
        "test_amendment_01.py",
    )
    for fname in expected_files:
        exp_sha = frozen_pins.get(fname)
        fpath = gate_dir / fname
        if not _is_hex64(exp_sha):
            errors.append(f"Invalid pinned D00/D01 sha256 for {fname}")
        elif not fpath.is_file():
            errors.append(f"Missing frozen D00/D01 file: {fname}")
        elif _sha256_file(fpath) != exp_sha:
            errors.append(f"Frozen D00/D01 file mutated: {fname}")

    return gate0, amend1, amend2, errors


def _load_and_verify_witness_json(
    raw_obj: dict[str, Any],
    base_dir: Path,
    label: str,
    errors: list[str],
) -> dict[str, Any] | None:
    """Strictly parse and SHA-verify an obstruction witness JSON file (Y2)."""
    wpath_rel = _req_nonempty_str(raw_obj, "obstruction_witness_file", errors, ctx=label)
    wsha = raw_obj.get("obstruction_witness_sha256")
    if not _is_hex64(wsha):
        errors.append(f"{label} OBSTRUCTED_SCOPED missing valid 64-hex obstruction_witness_sha256")
        return None
    if wpath_rel is None:
        return None
    wpath = (base_dir / wpath_rel).resolve()
    try:
        wpath.relative_to(base_dir.resolve())
    except ValueError:
        errors.append(f"{label} obstruction_witness_file escapes base_dir: {wpath_rel!r}")
        return None
    if not wpath.is_file():
        errors.append(f"{label} obstruction_witness_file not found: {wpath_rel!r}")
        return None
    if _sha256_file(wpath) != wsha:
        errors.append(f"{label} obstruction_witness_sha256 mismatch for {wpath_rel!r}")
        return None
    try:
        wdoc = v0.strict_load_file(wpath)
    except Exception as exc:
        errors.append(f"{label} obstruction_witness_file strict JSON parse failed: {exc}")
        return None
    if not isinstance(wdoc, dict):
        errors.append(f"{label} obstruction witness top-level must be JSON object")
        return None
    if wdoc.get("control_classification") != "physical":
        errors.append(
            f"{label} obstruction witness control_classification must be 'physical', got {wdoc.get('control_classification')!r}"
        )
        return None
    _req_nonempty_str(wdoc, "statement", errors, ctx=f"{label}.witness")
    return wdoc


def _det_int_matrix(mat: list[list[int]]) -> Fr:
    """Exact Fraction determinant of a square integer matrix."""
    n = len(mat)
    A = [[Fr(mat[r][c]) for c in range(n)] for r in range(n)]
    det = Fr(1)
    for col in range(n):
        piv = next((r for r in range(col, n) if A[r][col] != 0), None)
        if piv is None:
            return Fr(0)
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = -det
        pv = A[col][col]
        det *= pv
        for r in range(col + 1, n):
            if A[r][col] != 0:
                fac = A[r][col] / pv
                for c in range(col, n):
                    A[r][c] -= fac * A[col][c]
    return det


def _verify_shifted_lattice_witness(
    witness: Any,
    expected_g4_sq: Fr,
    errors: list[str],
    ctx: str,
) -> bool | None:
    """Verify an explicit unimodular shifted-quantization lattice witness (krypton #9523, helix #9529).

    Returns live-computed bool (True iff G4 + c2/2 is integral in the certified unimodular basis),
    or None if the witness schema/math fails validation (recording errors).
    """
    if not isinstance(witness, dict):
        errors.append(f"{ctx}.shifted_lattice_witness must be dict")
        return None
    M = witness.get("gram_matrix")
    c2 = witness.get("c2_coords")
    g4_raw = witness.get("G4_coords")
    if not isinstance(M, list) or len(M) == 0:
        errors.append(f"{ctx}.shifted_lattice_witness.gram_matrix must be non-empty square int matrix")
        return None
    m = len(M)
    for r_idx, row in enumerate(M):
        if not isinstance(row, list) or len(row) != m or not all(type(x) is int for x in row):
            errors.append(f"{ctx}.shifted_lattice_witness.gram_matrix[{r_idx}] must be length-{m} list[int]")
            return None
    for i in range(m):
        for j in range(i + 1, m):
            if M[i][j] != M[j][i]:
                errors.append(f"{ctx}.shifted_lattice_witness.gram_matrix is not symmetric at ({i},{j})")
                return None
    det_m = _det_int_matrix(M)
    if abs(det_m) != 1:
        errors.append(f"{ctx}.shifted_lattice_witness.gram_matrix is not unimodular (det={det_m})")
        return None
    if not isinstance(c2, list) or len(c2) != m or not all(type(x) is int for x in c2):
        errors.append(f"{ctx}.shifted_lattice_witness.c2_coords must be length-{m} list[int]")
        return None
    # Characteristic check: v^T M v === v^T M c2 (mod 2) on every basis vector e_i
    for i in range(m):
        dot_c2 = sum(M[i][j] * c2[j] for j in range(m))
        if (M[i][i] - dot_c2) % 2 != 0:
            errors.append(
                f"{ctx}.shifted_lattice_witness.c2_coords is not characteristic on basis vector {i}"
            )
            return None
    if not isinstance(g4_raw, list) or len(g4_raw) != m:
        errors.append(f"{ctx}.shifted_lattice_witness.G4_coords must be length-{m} list[exact rational str]")
        return None
    g4_vec: list[Fr] = []
    for i, item in enumerate(g4_raw):
        if type(item) is not str or not item.strip() or "." in item or "e" in item.lower():
            errors.append(f"{ctx}.shifted_lattice_witness.G4_coords[{i}] invalid exact rational str {item!r}")
            return None
        try:
            g4_vec.append(Fr(item))
        except Exception as exc:
            errors.append(f"{ctx}.shifted_lattice_witness.G4_coords[{i}] parse error: {exc}")
            return None
    norm_sq = sum(g4_vec[i] * Fr(M[i][j]) * g4_vec[j] for i in range(m) for j in range(m))
    if norm_sq != expected_g4_sq:
        errors.append(
            f"{ctx}.shifted_lattice_witness G4 norm mismatch: G4^T M G4 = {norm_sq} != {expected_g4_sq}"
        )
        return None
    shifted = [g4_vec[i] + Fr(c2[i], 2) for i in range(m)]
    return all(x.denominator == 1 for x in shifted)


def evaluate_verdict_amendment_02(summary: dict[str, Any]) -> dict[str, Any]:
    """Amendment-02 reducer implementing Y3 coverage + W1 rank-2 escape reachability + G4 INCOMPLETE routing."""
    errors: list[str] = []
    if not isinstance(summary, dict):
        return {"overall_verdict": "GATE_ERROR", "gate_ok": False, "errors": ["summary must be dict"]}

    # Enforce strict physical-only control classification
    ctrl = summary.get("control_classification")
    if ctrl != "physical":
        errors.append(f"control_classification must be 'physical', got {ctrl!r}")

    grades = summary.get("probe_grades")
    if not isinstance(grades, dict):
        errors.append("probe_grades must be dict")
        grades = {}
    else:
        missing = sorted(set(v0.REQUIRED_PROBES) - set(grades.keys()))
        extra = sorted(set(grades.keys()) - set(v0.REQUIRED_PROBES))
        if missing or extra:
            errors.append(f"probe_grades key mismatch: missing={missing}, extra={extra}")
        for k, val in grades.items():
            if val not in v0.ALLOWED_PROBE_GRADES:
                errors.append(f"probe_grades[{k}] invalid grade {val!r}")

    # Zero-spend & zero-tracked-runs invariants
    spend = _req_nonneg_int(summary, "remote_spend_usd", errors)
    tracked = _req_nonneg_int(summary, "tracked_runs_count", errors)
    if spend is not None and spend != 0:
        errors.append(f"remote_spend_usd must be 0, got {spend}")
    if tracked is not None and tracked != 0:
        errors.append(f"tracked_runs_count must be 0, got {tracked}")

    # Non-overclaiming locks
    for lock_key in (
        "link3_full_pass_claimed",
        "link4_gate5_claimed",
        "dim5_proton_decay_protected_by_z2",
        "moduli_stabilization_claimed",
        "c3_yukawa_rank3_claimed",
    ):
        val = _req_bool(summary, lock_key, errors)
        if val is True:
            errors.append(f"Non-overclaiming lock violated: {lock_key} is True")

    pins_v = _req_nonneg_int(summary, "upstream_pins_verified_count", errors)
    pins_e = _req_nonneg_int(summary, "upstream_pins_expected_count", errors)
    b0_ok = _req_bool(summary, "baseline_b0_exact_replay_pass", errors)
    bases_n = _req_nonneg_int(summary, "bases_audited_count", errors)
    picard_n = _req_nonneg_int(summary, "distinct_picard_ranks_count", errors)
    rank3_n = _req_nonneg_int(summary, "bases_with_rank_ge_3_vertical_flux", errors)
    clear_n = _req_nonneg_int(summary, "bases_clearing_fixed_base_component", errors)
    quant_n = _req_nonneg_int(summary, "bases_with_quantized_integral_g4_and_positive_tadpole", errors)
    quant_clear_n = _req_nonneg_int(summary, "bases_with_zero_forced_fixed_components_and_quantized_g4", errors)
    lean_thms = _req_nonneg_int(summary, "lean_theorem_count", errors)
    lean_muts = _req_nonneg_int(summary, "lean_live_mutations_killed", errors)
    lean_zimp = _req_bool(summary, "lean_zero_imports", errors)
    lean_zcc = _req_bool(summary, "lean_zero_classical_choice", errors)
    lean_zforb = _req_bool(summary, "lean_zero_forbidden_tokens", errors)
    xcheck_ok = _req_bool(summary, "zero_import_crosscheck_pass", errors)
    fig_ok = _req_bool(summary, "figure_arial_only_pass", errors)
    tamper_ok = _req_bool(summary, "every_leaf_handoff_tamper_pass", errors)

    if errors:
        return {"overall_verdict": "GATE_ERROR", "gate_ok": False, "errors": errors}

    assert pins_v is not None and pins_e is not None and bases_n is not None
    assert picard_n is not None and rank3_n is not None and clear_n is not None
    assert quant_n is not None and quant_clear_n is not None
    assert lean_thms is not None and lean_muts is not None

    # Count monotonicity
    if rank3_n > bases_n:
        errors.append("bases_with_rank_ge_3_vertical_flux > bases_audited_count")
    if clear_n > bases_n:
        errors.append("bases_clearing_fixed_base_component > bases_audited_count")
    if quant_n > bases_n:
        errors.append("bases_with_quantized_integral_g4_and_positive_tadpole > bases_audited_count")
    if quant_clear_n > quant_n or quant_clear_n > clear_n:
        errors.append("bases_with_zero_forced_fixed_components_and_quantized_g4 exceeds quant or clear count")

    g1 = grades["G1_upstream_pins_and_universal_tau41_pushforward"]
    g2 = grades["G2_nontoric_global_base_family_geometry"]
    g3 = grades["G3_multibase_fourfold_vertical_flux_rank"]
    g4 = grades["G4_algebraic_g4_quantization_and_tadpole_audit"]
    g5 = grades["G5_pure_init_lean_certificates"]
    g6 = grades["G6_zero_import_crosscheck_figure_and_packaging"]

    # G1, G5, G6 structural checks
    if g1 == "VERIFIED_PASS" and not (pins_v == pins_e and pins_e >= 12 and b0_ok is True):
        errors.append("G1 VERIFIED_PASS requires all 12 upstream pins verified and baseline_b0_exact_replay_pass=True")
    if g3 == "OBSTRUCTED_SCOPED" and rank3_n > 0:
        errors.append("G3 OBSTRUCTED_SCOPED contradicts bases_with_rank_ge_3_vertical_flux > 0")
    if g4 == "VERIFIED_PASS" and quant_clear_n < 1:
        errors.append("G4 VERIFIED_PASS requires >= 1 quantized base with zero forced fixed components")
    if g4 == "PASS_CONDITIONAL" and quant_n < 1:
        errors.append("G4 PASS_CONDITIONAL requires >= 1 quantized base")
    if g4 in ("VERIFIED_PASS", "PASS_CONDITIONAL") and g2 == "OBSTRUCTED_SCOPED":
        # Note (W1, cipher #9515): G3=OBSTRUCTED_SCOPED (vertical rank <= 2) with genuinely quantized G4
        # IS ALLOWED (the #9238 rank-2 + A(C1) escape), whereas G2=OBSTRUCTED_SCOPED (no valid smooth base) is contradictory.
        errors.append("G4 VERIFIED_PASS/PASS_CONDITIONAL contradicts G2 OBSTRUCTED_SCOPED")
    if g5 == "VERIFIED_PASS" and not (
        lean_thms >= 24 and lean_muts >= 10 and lean_zimp is True and lean_zcc is True and lean_zforb is True
    ):
        errors.append("G5 VERIFIED_PASS violates Lean pure-Init gate requirements")
    if g6 == "VERIFIED_PASS" and not (xcheck_ok is True and fig_ok is True and tamper_ok is True):
        errors.append("G6 VERIFIED_PASS violates packaging requirements")

    if errors:
        return {"overall_verdict": "GATE_ERROR", "gate_ok": False, "errors": errors}

    # Infrastructure / verification failures
    if any(g == "FAIL" for g in (g1, g2, g3, g4, g5, g6)):
        return {
            "overall_verdict": "GATE_ERROR",
            "gate_ok": False,
            "errors": [f"Probe failed: {p}" for p in v0.REQUIRED_PROBES if grades[p] == "FAIL"],
        }

    # Incomplete / OPEN probes (including unresolved G4 e.g. unwitnessed integral n_D3, krypton #9523)
    if any(g == "OPEN" for g in (g1, g2, g3, g4, g5, g6)) or any(
        g not in ("VERIFIED_PASS", "PASS_CONDITIONAL") for g in (g1,)
    ) or any(g != "VERIFIED_PASS" for g in (g5, g6)):
        return {"overall_verdict": "C1B_INCOMPLETE_OR_OPEN", "gate_ok": True, "errors": []}

    # Positive candidate routes (including W1 rank-2 + A(C1) escape when G3=OBSTRUCTED_SCOPED & G4 passes!)
    if g4 == "VERIFIED_PASS" and quant_clear_n >= 1:
        return {"overall_verdict": "C1B_GLOBAL_QUANTIZED_Z2_CANDIDATE_FOUND", "gate_ok": True, "errors": []}
    if g4 == "PASS_CONDITIONAL" and quant_n >= 1:
        return {"overall_verdict": "C1B_CONDITIONAL_QUANTIZED_WITH_BASE_LOCUS", "gate_ok": True, "errors": []}

    # Y3 coverage check before any OBSTRUCTED_* verdict
    if g2 != "OBSTRUCTED_SCOPED" and (bases_n < 5 or picard_n < 3):
        return {
            "overall_verdict": "C1B_INCOMPLETE_OR_OPEN",
            "gate_ok": True,
            "errors": [],
            "y3_downgrade_note": (
                f"Preregistered G2 family incomplete (bases={bases_n}<5 or picard_ranks={picard_n}<3 "
                "without witnessed G2 construction_obstructed=True); downgraded from OBSTRUCTED_* to INCOMPLETE."
            ),
        }

    # Scoped obstruction verdicts (X1 6-class split)
    if g2 == "OBSTRUCTED_SCOPED" or g3 == "OBSTRUCTED_SCOPED":
        return {"overall_verdict": "C1B_OBSTRUCTED_SCOPED_CONSTRUCTION_OR_RANK", "gate_ok": True, "errors": []}
    if g4 == "OBSTRUCTED_SCOPED":
        return {"overall_verdict": "C1B_OBSTRUCTED_SCOPED_ALGEBRAIC_QUANTIZATION", "gate_ok": True, "errors": []}

    return {"overall_verdict": "C1B_INCOMPLETE_OR_OPEN", "gate_ok": True, "errors": []}


def build_summary_from_results_v2(
    results_manifest: dict[str, str],
    base_dir: Path,
    gate_dir: Path | None = None,
) -> tuple[dict[str, Any] | None, list[str]]:
    """Amendment-02 trust-boundary-closed builder closing Y1, Y2, Y3, Y4, Z1, Z2."""
    gdir = gate_dir if gate_dir is not None else base_dir
    gate0, amend1, amend2, errors = verify_frozen_d00_d01_custody(gdir)
    if errors:
        return None, errors

    if not isinstance(results_manifest, dict):
        return None, ["results_manifest must be dict"]

    missing_m = sorted(set(RAW_RESULT_KEYS) - set(results_manifest.keys()))
    extra_m = sorted(set(results_manifest.keys()) - set(RAW_RESULT_KEYS))
    if missing_m or extra_m:
        return None, [f"results_manifest key mismatch: missing={missing_m}, extra={extra_m}"]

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

    # --- G1: 12/12 upstream pins + 10/10 B0 targets + Z1/Z2 basis-independent pre-fit matrices ---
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

    # Z1/Z2: Verify basis-independent pre-fit invariants in g1
    bi_targets: dict[str, Any] = amend2["basis_independent_b0_targets"]
    raw_bi = g1_raw.get("basis_independent_b0_invariants")
    if not isinstance(raw_bi, dict):
        errors.append("g1 missing dict basis_independent_b0_invariants (Z1)")
        b0_replay_ok = False
    else:
        for k in (
            "C_H_M2inv_CH_T",
            "det_C_H_M2inv_CH_T",
            "C3_M3inv_C3_T",
            "det_C3_M3inv_C3_T",
            "basis_free_G4_squared_at_3_0_0",
            "signed_det_3x3_in_ordered_c1_basis",
        ):
            if raw_bi.get(k) != bi_targets[k]:
                errors.append(
                    f"g1 basis-independent invariant mismatch for {k}: expected {bi_targets[k]!r}, got {raw_bi.get(k)!r}"
                )
                b0_replay_ok = False

    g1_scope_cond = g1_raw.get("conditional_scope_note")
    if g1_scope_cond is not None and type(g1_scope_cond) is not str:
        errors.append("g1 conditional_scope_note must be str or null")
    g1_grade = (
        "PASS_CONDITIONAL"
        if (
            b0_replay_ok
            and pins_verified_count == 12
            and isinstance(g1_scope_cond, str)
            and g1_scope_cond.strip()
        )
        else ("VERIFIED_PASS" if (b0_replay_ok and pins_verified_count == 12) else "FAIL")
    )

    # --- G2: smooth non-toric base family ---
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
        ctx = f"g2.bases[{idx}]"
        bid = _req_nonempty_str(b, "base_id", errors, ctx=ctx)
        if bid is not None:
            if bid in base_ids:
                errors.append(f"g2 duplicate base_id: {bid!r}")
            base_ids.add(bid)
        h11 = _req_nonneg_int(b, "h11_B", errors, ctx=ctx)
        if h11 is not None:
            if h11 < 1:
                errors.append(f"{ctx}: h11_B must be >= 1")
            picard_ranks.add(h11)
        fixed_cnt = _req_nonneg_int(b, "fixed_base_component_count", errors, ctx=ctx)
        c_perp = _req_bool(b, "c_perp_pic_B", errors, ctx=ctx)
        b2_meets = _req_bool(b, "b2_meets_S", errors, ctx=ctx)
        g4_nz = _req_bool(b, "gamma4_nonzero", errors, ctx=ctx)
        smooth = _req_bool(b, "smooth_nontoric_verified", errors, ctx=ctx)
        if smooth is False:
            errors.append(f"{ctx} ({bid}): smooth_nontoric_verified is False")
        if (
            bid is not None
            and fixed_cnt == 0
            and c_perp is True
            and b2_meets is False
            and g4_nz is True
            and smooth is True
        ):
            clear_fixed_ids.add(bid)

    g2_obstructed = _req_bool(g2_raw, "construction_obstructed", errors, ctx="g2")
    if g2_obstructed is True:
        wdoc2 = _load_and_verify_witness_json(g2_raw, base_dir, "g2", errors)
        if wdoc2 is not None:
            wrows2 = wdoc2.get("attempted_bases")
            if not isinstance(wrows2, list) or len(wrows2) == 0:
                errors.append("g2 witness missing non-empty attempted_bases list (Y2)")
            else:
                wids2 = {r.get("base_id") for r in wrows2 if isinstance(r, dict)}
                if not base_ids.issubset(wids2):
                    errors.append("g2 witness attempted_bases does not cover g2 base_ids (Y2)")
        g2_grade = "OBSTRUCTED_SCOPED"
    elif len(base_ids) >= 5 and len(picard_ranks) >= 3:
        g2_grade = "VERIFIED_PASS"
    elif len(base_ids) >= 1:
        g2_grade = "PASS_CONDITIONAL"
    else:
        g2_grade = "FAIL"

    # --- G3: fourfold vertical flux rank & chi_over_24 table ---
    raw_ff = g3_raw.get("fourfold_bases")
    if not isinstance(raw_ff, list) or len(raw_ff) == 0:
        errors.append("g3 fourfold_bases must be non-empty list")
        raw_ff = []

    ff_by_id: dict[str, dict[str, Any]] = {}
    rank3_ids: set[str] = set()
    for idx, f in enumerate(raw_ff):
        if not isinstance(f, dict):
            errors.append(f"g3 fourfold_bases[{idx}] must be dict")
            continue
        ctx = f"g3.fourfold_bases[{idx}]"
        bid = _req_nonempty_str(f, "base_id", errors, ctx=ctx)
        vrank = _req_nonneg_int(f, "allowed_vertical_flux_rank", errors, ctx=ctx)
        c1_ok = _req_bool(f, "c1_Y4_zero_verified", errors, ctx=ctx)
        chi24 = _req_fraction_str(f, "chi_over_24", errors, ctx=ctx)
        if c1_ok is False:
            errors.append(f"{ctx} ({bid}): c1_Y4_zero_verified is False")
        if bid is not None:
            if bid in ff_by_id:
                errors.append(f"g3 duplicate base_id: {bid!r}")
            ff_by_id[bid] = {"allowed_vertical_flux_rank": vrank, "chi_over_24": chi24}
            if vrank is not None and vrank >= 3:
                rank3_ids.add(bid)

    if set(ff_by_id.keys()) != base_ids:
        errors.append(f"g3 base_id set mismatch vs g2: g2={sorted(base_ids)}, g3={sorted(ff_by_id.keys())}")

    g3_obstructed = _req_bool(g3_raw, "rank_obstructed", errors, ctx="g3")
    if g3_obstructed is True:
        wdoc3 = _load_and_verify_witness_json(g3_raw, base_dir, "g3", errors)
        if wdoc3 is not None:
            # Y2: strictly verify witness explicit_base_rank_table cross-joins to g3
            rtbl = wdoc3.get("explicit_base_rank_table")
            if not isinstance(rtbl, list) or len(rtbl) == 0:
                errors.append("g3 witness missing non-empty explicit_base_rank_table (Y2)")
            else:
                w3_map: dict[str, int] = {}
                for ridx, r in enumerate(rtbl):
                    if not isinstance(r, dict):
                        errors.append(f"g3 witness row[{ridx}] not dict")
                        continue
                    rbid = _req_nonempty_str(r, "base_id", errors, ctx=f"g3.witness[{ridx}]")
                    rrk = _req_nonneg_int(r, "allowed_vertical_flux_rank", errors, ctx=f"g3.witness[{ridx}]")
                    if rbid is not None and rrk is not None:
                        w3_map[rbid] = rrk
                if set(w3_map.keys()) != base_ids:
                    errors.append("g3 witness explicit_base_rank_table base_ids do not match g3 (Y2)")
                else:
                    for bid, rrk in w3_map.items():
                        if rrk != ff_by_id[bid]["allowed_vertical_flux_rank"] or rrk >= 3:
                            errors.append(f"g3 witness rank mismatch or >=3 on {bid} (Y2)")
        g3_grade = "OBSTRUCTED_SCOPED"
    else:
        g3_grade = "VERIFIED_PASS"

    # --- G4: Y1 STRICT SCHEMA + LIVE WU/HRR RECOMPUTATION + SHIFTED-LATTICE WITNESS (krypton #9523) + Y2 CROSS-JOIN ---
    raw_q = g4_raw.get("quantization_audits")
    if not isinstance(raw_q, list) or len(raw_q) == 0:
        errors.append("g4 quantization_audits must be non-empty list")
        raw_q = []

    q_by_id: dict[str, dict[str, Any]] = {}
    quant_pass_ids: set[str] = set()
    unresolved_quant_ids: set[str] = set()
    for idx, q in enumerate(raw_q):
        if not isinstance(q, dict):
            errors.append(f"g4 quantization_audits[{idx}] must be dict")
            continue
        ctx = f"g4.quantization_audits[{idx}]"
        bid = _req_nonempty_str(q, "base_id", errors, ctx=ctx)
        # Y1: strictly require all 4 chiralities as int (NEVER silently default missing fields to OBSTRUCTED!)
        chi10 = _req_int(q, "chi_10", errors, ctx=ctx)
        chi5m = _req_int(q, "chi_5bar_M", errors, ctx=ctx)
        chih1 = _req_int(q, "chi_H_C1", errors, ctx=ctx)
        chih2 = _req_int(q, "chi_H_C2", errors, ctx=ctx)
        smooth_y4 = _req_bool(q, "smooth_fourfold_verified", errors, ctx=ctx)
        smooth_cy4_premise = _req_bool(q, "smooth_cy4_premise", errors, ctx=ctx)
        g4_sq = _req_fraction_str(q, "G4_squared_algebraic", errors, ctx=ctx)
        nd3 = _req_fraction_str(q, "n_D3_without_hypercharge", errors, ctx=ctx)
        witten_ok = _req_bool(q, "witten_shifted_quantization_integral", errors, ctx=ctx)
        nd3_int = _req_bool(q, "n_D3_integral", errors, ctx=ctx)
        nd3_nonneg = _req_bool(q, "n_D3_nonnegative", errors, ctx=ctx)
        denoms = q.get("n_D3_denominators_over_hypercharge_scan")
        if not isinstance(denoms, list) or len(denoms) == 0 or not all(type(d) is int and d >= 1 for d in denoms):
            errors.append(f"{ctx}: n_D3_denominators_over_hypercharge_scan must be non-empty list[pos int]")

        # Optional hypercharge flux norm (defaults to 0)
        hyp_sq = Fr(0)
        if q.get("hypercharge_flux_squared") is not None:
            parsed_h = _req_fraction_str(q, "hypercharge_flux_squared", errors, ctx=ctx)
            if parsed_h is not None:
                hyp_sq = parsed_h
        g4_total_sq = (g4_sq + hyp_sq) if g4_sq is not None else None
        nd3_eff: Fr | None = nd3
        if hyp_sq != 0 and g4_total_sq is not None and bid is not None and bid in ff_by_id:
            chi24_h = ff_by_id[bid]["chi_over_24"]
            if chi24_h is not None:
                nd3_eff = chi24_h - g4_total_sq / 2

        # Live Wu/HRR arithmetic verification (krypton #9417, helix #9445, krypton #9523):
        witness_raw = q.get("shifted_lattice_witness")
        witness_integral: bool | None = None
        if witness_raw is not None and g4_total_sq is not None:
            witness_integral = _verify_shifted_lattice_witness(witness_raw, g4_total_sq, errors, ctx=ctx)

        row_unresolved = False
        if bid is not None and bid in ff_by_id and g4_sq is not None and nd3 is not None and nd3_eff is not None:
            chi24 = ff_by_id[bid]["chi_over_24"]
            if chi24 is not None:
                expected_nd3 = chi24 - g4_sq / 2
                if expected_nd3 != nd3:
                    errors.append(
                        f"{ctx} ({bid}): Wu/HRR tadpole mismatch: chi/24 - G4^2/2 = {expected_nd3} != {nd3}"
                    )
            actual_nd3_int = (nd3_eff.denominator == 1)
            actual_nd3_nonneg = (nd3_eff >= 0)
            if nd3_int is not None and nd3_int != actual_nd3_int:
                errors.append(
                    f"{ctx} ({bid}): claimed n_D3_integral={nd3_int} contradicts exact n_D3={nd3_eff}"
                )
            if nd3_nonneg is not None and nd3_nonneg != actual_nd3_nonneg:
                errors.append(
                    f"{ctx} ({bid}): claimed n_D3_nonnegative={nd3_nonneg} contradicts exact n_D3={nd3_eff}"
                )

            # Three-way shifted-quantization routing (krypton #9417/#9523, helix #9502/#9529):
            if not actual_nd3_int:
                # Fractional n_D3 rules out shifted quantization under smooth c1=0 premise
                if witten_ok is True:
                    errors.append(
                        f"{ctx} ({bid}): claimed witten_shifted_quantization_integral=True with fractional n_D3={nd3_eff}"
                    )
                if smooth_cy4_premise is not True and witness_integral is not False:
                    row_unresolved = True
            elif actual_nd3_nonneg:
                # Integral nonnegative n_D3 ALONE does NOT certify G4 + c2/2 integral (krypton #9523)!
                if witness_raw is None:
                    if witten_ok is True:
                        errors.append(
                            f"{ctx} ({bid}): witten_shifted_quantization_integral=True requires a certified shifted_lattice_witness (krypton #9523)"
                        )
                    else:
                        row_unresolved = True
                elif witness_integral is not None:
                    if witten_ok is not None and witten_ok != witness_integral:
                        errors.append(
                            f"{ctx} ({bid}): claimed witten_shifted_quantization_integral={witten_ok} contradicts shifted_lattice_witness={witness_integral}"
                        )
                    if witness_integral is True and (smooth_y4 is not True or smooth_cy4_premise is not True):
                        errors.append(
                            f"{ctx} ({bid}): positive shifted_lattice_witness requires smooth_fourfold_verified & smooth_cy4_premise True"
                        )

        # Optional horizontal orthogonal flux coset check (krypton #9459, cipher #9471)
        h_coset = q.get("horizontal_orthogonal_flux_coset")
        if h_coset is not None:
            if not isinstance(h_coset, dict):
                errors.append(f"{ctx}: horizontal_orthogonal_flux_coset must be dict or null")
            else:
                p_val = _req_nonneg_int(h_coset, "prime_p", errors, ctx=f"{ctx}.h_coset")
                h_half = _req_fraction_str(h_coset, "required_h_half_norm_mod_Zp", errors, ctx=f"{ctx}.h_coset")
                if p_val is not None and h_half is not None and nd3 is not None:
                    if p_val < 2 or h_half.denominator != p_val:
                        errors.append(f"{ctx}.h_coset: invalid prime_p/denominator {p_val}/{h_half}")
                    else:
                        # Check (nd3 - h_half) has denominator not divisible by p_val!
                        diff_p = nd3 - h_half
                        if diff_p.denominator % p_val == 0:
                            errors.append(
                                f"{ctx}.h_coset: required_h_half_norm_mod_Zp={h_half} does not cancel p={p_val} part of n_D3={nd3}"
                            )

        is_quant_pass = (
            bid is not None
            and chi10 == 3
            and chi5m == 3
            and chih1 == 0
            and chih2 == 0
            and smooth_y4 is True
            and smooth_cy4_premise is True
            and witness_integral is True
            and witten_ok is True
            and nd3_int is True
            and nd3_nonneg is True
        )
        if is_quant_pass:
            quant_pass_ids.add(bid)
        elif row_unresolved:
            if bid is not None:
                unresolved_quant_ids.add(bid)
        else:
            # Y1: every certified non-quantized base must explicitly name its failing check!
            _req_nonempty_str(q, "failing_check", errors, ctx=ctx)

        if bid is not None:
            if bid in q_by_id:
                errors.append(f"g4 duplicate base_id: {bid!r}")
            q_by_id[bid] = {"G4_squared_algebraic": str(g4_sq), "n_D3_without_hypercharge": str(nd3)}

    if set(q_by_id.keys()) != base_ids:
        errors.append(f"g4 base_id set mismatch vs g2: g2={sorted(base_ids)}, g4={sorted(q_by_id.keys())}")

    quant_clear_ids = quant_pass_ids & clear_fixed_ids
    if len(quant_pass_ids) >= 1 and len(quant_clear_ids) >= 1:
        g4_grade = "VERIFIED_PASS"
    elif len(quant_pass_ids) >= 1:
        g4_grade = "PASS_CONDITIONAL"
    elif len(unresolved_quant_ids) >= 1:
        g4_grade = "OPEN"
    else:
        wdoc4 = _load_and_verify_witness_json(g4_raw, base_dir, "g4", errors)
        if wdoc4 is not None:
            # Y2: strictly cross-join explicit_8_base_summary (or explicit_base_summary) against g4
            btbl = wdoc4.get("explicit_8_base_summary") or wdoc4.get("explicit_base_summary")
            if not isinstance(btbl, list) or len(btbl) == 0:
                errors.append("g4 witness missing non-empty explicit_8_base_summary (Y2)")
            else:
                w4_map: dict[str, tuple[str, str]] = {}
                for ridx, r in enumerate(btbl):
                    if not isinstance(r, dict):
                        errors.append(f"g4 witness row[{ridx}] not dict")
                        continue
                    rbid = _req_nonempty_str(r, "base_id", errors, ctx=f"g4.witness[{ridx}]")
                    rg4 = _req_nonempty_str(r, "G4_squared_algebraic", errors, ctx=f"g4.witness[{ridx}]")
                    rnd = _req_nonempty_str(r, "n_D3_without_hypercharge", errors, ctx=f"g4.witness[{ridx}]")
                    if rbid is not None and rg4 is not None and rnd is not None:
                        w4_map[rbid] = (rg4, rnd)
                if set(w4_map.keys()) != base_ids:
                    errors.append("g4 witness base_ids do not match g4 (Y2)")
                else:
                    for bid, (rg4, rnd) in w4_map.items():
                        if (
                            rg4 != q_by_id[bid]["G4_squared_algebraic"]
                            or rnd != q_by_id[bid]["n_D3_without_hypercharge"]
                        ):
                            errors.append(f"g4 witness values mismatch g4 on {bid} (Y2)")
        g4_grade = "OBSTRUCTED_SCOPED"

    # --- G5: Lean 4.36.0 pure-Init theorem & mutation lists ---
    raw_thms = g5_raw.get("theorems")
    raw_muts = g5_raw.get("mutations")
    lean_zimp = _req_bool(g5_raw, "zero_imports", errors, ctx="g5")
    lean_zforb = _req_bool(g5_raw, "zero_forbidden_tokens", errors, ctx="g5")
    lean_ver = _req_nonempty_str(g5_raw, "lean_version", errors, ctx="g5")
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
            tname = _req_nonempty_str(t, "name", errors, ctx=f"g5.theorems[{idx}]")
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
            _req_nonempty_str(m, "name", errors, ctx=f"g5.mutations[{idx}]")
            rej = _req_bool(m, "rejected", errors, ctx=f"g5.mutations[{idx}]")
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

    # --- G6: packaging record ---
    xcheck_ok = _req_bool(g6_raw, "zero_import_crosscheck_pass", errors, ctx="g6")
    fig_ok = _req_bool(g6_raw, "figure_arial_only_pass", errors, ctx="g6")
    tamper_ok = _req_bool(g6_raw, "every_leaf_handoff_tamper_pass", errors, ctx="g6")
    spend_usd = _req_nonneg_int(g6_raw, "remote_spend_usd", errors, ctx="g6")
    tracked_runs = _req_nonneg_int(g6_raw, "tracked_runs_count", errors, ctx="g6")
    l3_flag = _req_bool(g6_raw, "link3_full_pass_claimed", errors, ctx="g6")
    l4_flag = _req_bool(g6_raw, "link4_gate5_claimed", errors, ctx="g6")
    d5_flag = _req_bool(g6_raw, "dim5_proton_decay_protected_by_z2", errors, ctx="g6")
    mod_flag = _req_bool(g6_raw, "moduli_stabilization_claimed", errors, ctx="g6")
    c3_flag = _req_bool(g6_raw, "c3_yukawa_rank3_claimed", errors, ctx="g6")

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


def evaluate_from_result_files_v2(
    results_manifest: dict[str, str],
    base_dir: Path,
    gate_dir: Path | None = None,
) -> dict[str, Any]:
    """Amendment-02 trust-boundary-closed production entry point."""
    summary, errors = build_summary_from_results_v2(results_manifest, base_dir, gate_dir=gate_dir)
    if errors or summary is None:
        return {
            "overall_verdict": "GATE_ERROR",
            "gate_ok": False,
            "errors": errors,
            "derived_summary": None,
        }
    res = evaluate_verdict_amendment_02(summary)
    res["derived_summary"] = summary
    return res
