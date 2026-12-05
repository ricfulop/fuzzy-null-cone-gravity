"""Frozen Task-0 fail-closed physical verdict reducer for Wave 25 Lane C2c.

Strict contracts enforced from D00:
1. Never default missing fields to failing values (missing/mistyped fields ->
   C2C_INCOMPLETE_OR_FAILED_CONSISTENCY, never OBSTRUCTED_SCOPED).
2. Strict Python type checks (bool is never conflated with int; str flags rejected).
3. Production reducers (evaluate_verdict, evaluate_from_result_files) strictly
   reject any non-"physical" control_classification and unknown probe/model IDs.
4. Synthetic controls must use evaluate_synthetic_control(), which returns only
   SYNTHETIC_CONTROL_ONLY and never emits a physical verdict.
5. Every OBSTRUCTED_SCOPED probe requires a non-empty obstruction_witness_file
   pinned in the manifest (when reducing from files) plus an explicit obstruction_code.
6. All 5 physical verdict classes are cleanly reachable from raw evidence without
   collapsing honest physical obstructions into GATE_ERROR.
"""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Tuple


REQUIRED_PROBES: Tuple[str, ...] = (
    "P1_narain_spectrum_and_rigidity",
    "P2_gs_anomalies_and_ky_unification",
    "P3_dflat_fflat_and_discrete_parity",
    "P4_holomorphic_masses_and_dilaton_racetrack",
    "P5_lean_formalization",
    "P6_repro_hygiene_and_handoff",
)

ALLOWED_GRADES = frozenset(
    {
        "VERIFIED_PASS",
        "PASS_CONDITIONAL",
        "OBSTRUCTED_SCOPED",
        "FAIL_CONSISTENCY",
    }
)

ALLOWED_MODEL_IDS = frozenset(
    {
        "BKK_Z3_L30_1603_08313",
        "DFP_Class0_Sec8",
        "DFP_Class1b_Sec9",
        "DFP_Class2a_Sec10",
    }
)

VERDICT_SURVIVES_CONDITIONAL = "C2C_SURVIVES_PREFLIGHT_CONDITIONAL"
VERDICT_OBSTRUCTED_SPECTRUM_PARITY = "C2C_OBSTRUCTED_SCOPED_SPECTRUM_OR_PARITY"
VERDICT_OBSTRUCTED_DILATON_HESSIAN = "C2C_OBSTRUCTED_SCOPED_DILATON_OR_HESSIAN"
VERDICT_OBSTRUCTED_BOTH = "C2C_OBSTRUCTED_SCOPED_BOTH_C1_AND_C2C4"
VERDICT_INCOMPLETE_OR_FAILED = "C2C_INCOMPLETE_OR_FAILED_CONSISTENCY"
VERDICT_SYNTHETIC_ONLY = "SYNTHETIC_CONTROL_ONLY"


class GateValidationError(ValueError):
    """Raised when a probe payload violates schema, typing, or custody rules."""


def strict_json_loads(raw_text: str) -> Any:
    """Parse strict RFC-8259 JSON rejecting NaN/Infinity and duplicate keys."""

    def _reject_dup_keys(pairs: List[Tuple[str, Any]]) -> Dict[str, Any]:
        out: Dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise GateValidationError(f"Duplicate JSON key: {k!r}")
            out[k] = v
        return out

    def _reject_nonfinite(token: str) -> Any:
        raise GateValidationError(f"Non-finite JSON constant forbidden: {token!r}")

    return json.loads(
        raw_text,
        object_pairs_hook=_reject_dup_keys,
        parse_constant=_reject_nonfinite,
    )


def _req(mapping: Mapping[str, Any], key: str, ctx: str) -> Any:
    if key not in mapping:
        raise GateValidationError(f"Missing required field {ctx}.{key}")
    return mapping[key]


def _req_bool(mapping: Mapping[str, Any], key: str, ctx: str) -> bool:
    val = _req(mapping, key, ctx)
    if type(val) is not bool:
        raise GateValidationError(
            f"Field {ctx}.{key} must be strict bool, got {type(val).__name__}: {val!r}"
        )
    return val


def _req_int(mapping: Mapping[str, Any], key: str, ctx: str) -> int:
    val = _req(mapping, key, ctx)
    if type(val) is not int:
        raise GateValidationError(
            f"Field {ctx}.{key} must be strict int (not bool), got {type(val).__name__}: {val!r}"
        )
    return val


def _req_str(mapping: Mapping[str, Any], key: str, ctx: str, *, nonempty: bool = True) -> str:
    val = _req(mapping, key, ctx)
    if type(val) is not str:
        raise GateValidationError(
            f"Field {ctx}.{key} must be str, got {type(val).__name__}: {val!r}"
        )
    if nonempty and not val.strip():
        raise GateValidationError(f"Field {ctx}.{key} must be non-empty")
    return val


def _req_fraction(mapping: Mapping[str, Any], key: str, ctx: str) -> Fraction:
    raw = _req_str(mapping, key, ctx)
    try:
        return Fraction(raw)
    except Exception as exc:
        raise GateValidationError(f"Field {ctx}.{key} invalid exact Fraction {raw!r}: {exc}") from exc


def _req_str_list(mapping: Mapping[str, Any], key: str, ctx: str) -> List[str]:
    val = _req(mapping, key, ctx)
    if not isinstance(val, list) or not all(type(x) is str for x in val):
        raise GateValidationError(f"Field {ctx}.{key} must be list[str]")
    return list(val)


def _check_common_probe_header(
    probe_id: str,
    rec: Mapping[str, Any],
    *,
    allow_synthetic: bool = False,
) -> Tuple[str, str]:
    if not isinstance(rec, Mapping):
        raise GateValidationError(f"Probe {probe_id} must be a JSON object")
    rec_probe = _req_str(rec, "probe_id", probe_id)
    if rec_probe != probe_id:
        raise GateValidationError(f"Probe ID mismatch: expected {probe_id!r}, got {rec_probe!r}")
    model_id = _req_str(rec, "model_id", probe_id)
    if model_id not in ALLOWED_MODEL_IDS:
        raise GateValidationError(f"Unknown model_id {model_id!r} in {probe_id}")
    classification = _req_str(rec, "control_classification", probe_id)
    if not allow_synthetic and classification != "physical":
        raise GateValidationError(
            f"Production reducer rejected non-physical control_classification={classification!r} in {probe_id}"
        )
    grade = _req_str(rec, "claimed_grade", probe_id)
    if grade not in ALLOWED_GRADES:
        raise GateValidationError(f"Unknown claimed_grade {grade!r} in {probe_id}")
    return classification, grade


def _check_obstruction_witness(
    probe_id: str,
    rec: Mapping[str, Any],
    derived_grade: str,
    manifest_witness_hashes: Optional[Mapping[str, str]],
) -> None:
    if derived_grade == "OBSTRUCTED_SCOPED":
        _req_str(rec, "obstruction_code", probe_id, nonempty=True)
        witness_rel = _req_str(rec, "obstruction_witness_file", probe_id, nonempty=True)
        if manifest_witness_hashes is not None and witness_rel not in manifest_witness_hashes:
            raise GateValidationError(
                f"Obstruction witness {witness_rel!r} for {probe_id} is not SHA-pinned in manifest"
            )


def _derive_p1(rec: Mapping[str, Any]) -> str:
    ctx = "P1_narain_spectrum_and_rigidity"
    narain_even_self_dual = _req_bool(rec, "narain_even_self_dual", ctx)
    modular_3vl2_even = _req_bool(rec, "modular_3vl2_even", ctx)
    bad_shift_control_rejected = _req_bool(rec, "bad_shift_control_rejected", ctx)
    rows_total = _req_int(rec, "table1_rows_reconstructed", ctx)
    rows_untwisted = _req_int(rec, "untwisted_rows", ctx)
    rows_twisted = _req_int(rec, "twisted_rows", ctx)
    degeneracy_D = _req_int(rec, "twisted_degeneracy_D", ctx)
    chiral_gen = _req_int(rec, "net_chiral_generations", ctx)
    geom_moduli = _req_int(rec, "untwisted_geometric_moduli_count", ctx)
    nonstd_currents = _req_int(rec, "nonstandard_neutral_marginal_currents", ctx)
    dfp_controls_verified = _req_bool(rec, "dfp_nonclass3_controls_verified", ctx)

    if not (narain_even_self_dual and modular_3vl2_even and bad_shift_control_rejected and dfp_controls_verified):
        return "FAIL_CONSISTENCY"
    if rows_total != rows_untwisted + rows_twisted or rows_total != 48 or rows_untwisted != 12 or rows_twisted != 36:
        return "FAIL_CONSISTENCY"
    if degeneracy_D != 3:
        return "FAIL_CONSISTENCY"
    if chiral_gen != 3 or geom_moduli != 0 or nonstd_currents != 0:
        return "OBSTRUCTED_SCOPED"
    return "VERIFIED_PASS"


def _derive_p2(rec: Mapping[str, Any]) -> str:
    ctx = "P2_gs_anomalies_and_ky_unification"
    nonabelian_cubic_zero = _req_bool(rec, "nonabelian_cubic_anomalies_zero", ctx)
    gs_nonabelian_ok = _req_bool(rec, "gs_nonabelian_universality_exact", ctx)
    gs_abelian_ok = _req_bool(rec, "gs_abelian_cubic_universality_exact", ctx)
    gs_grav_ok = _req_bool(rec, "gs_gravitational_universality_exact", ctx)
    qy_qa_orthogonal = _req_bool(rec, "qy_qa_orthogonal_exact", ctx)
    delta_sq = _req_fraction(rec, "gs_delta_sq_exact", ctx)
    k_y = _req_fraction(rec, "k_Y_exact", ctx)
    sin2_theta_w = _req_fraction(rec, "tree_sin2_theta_W_exact", ctx)
    hidden_su4_hadrons_int = _req_bool(rec, "hidden_su4_confined_electric_charges_integral", ctx)
    unification_compatible = _req_bool(rec, "k_Y_gauge_unification_compatible", ctx)

    if k_y <= 0 or sin2_theta_w != Fraction(1, 1) / (Fraction(1, 1) + k_y):
        return "FAIL_CONSISTENCY"
    if not (
        nonabelian_cubic_zero
        and gs_nonabelian_ok
        and gs_abelian_ok
        and gs_grav_ok
        and qy_qa_orthogonal
        and delta_sq == Fraction(5, 12)
    ):
        return "FAIL_CONSISTENCY"
    if not hidden_su4_hadrons_int or not unification_compatible:
        return "OBSTRUCTED_SCOPED"
    return "VERIFIED_PASS"


def _derive_p3(rec: Mapping[str, Any]) -> str:
    ctx = "P3_dflat_fflat_and_discrete_parity"
    abelian_dflat = _req_bool(rec, "abelian_dflat_fi_cancelled_exact", ctx)
    nonabelian_dflat = _req_bool(rec, "nonabelian_su2_dflat_exact", ctx)
    tree_fflat = _req_bool(rec, "tree_superpotential_fflat_exact", ctx)
    extra_u1_remaining = _req_int(rec, "extra_continuous_u1_remaining", ctx)
    snf_invariants = _req(rec, "breaking_lattice_snf_invariants", ctx)
    if not isinstance(snf_invariants, list) or not all(type(x) is int and x >= 1 for x in snf_invariants):
        raise GateValidationError(f"{ctx}.breaking_lattice_snf_invariants must be list[positive int]")
    discrete_parity_order = _req_int(rec, "surviving_sm_discrete_parity_order", ctx)
    dim4_forbidden = _req_bool(rec, "dim4_proton_decay_forbidden", ctx)
    yukawa_caveat_logged = _req_bool(rec, "c3_yukawa_mc_mt_caveat_logged", ctx)

    if not yukawa_caveat_logged or discrete_parity_order < 1 or extra_u1_remaining < 0:
        return "FAIL_CONSISTENCY"
    if not (abelian_dflat and nonabelian_dflat and tree_fflat):
        return "OBSTRUCTED_SCOPED"
    if extra_u1_remaining != 0:
        return "OBSTRUCTED_SCOPED"
    if discrete_parity_order < 2 or not dim4_forbidden:
        return "OBSTRUCTED_SCOPED"
    return "PASS_CONDITIONAL"


def _derive_p4(rec: Mapping[str, Any]) -> str:
    ctx = "P4_holomorphic_masses_and_dilaton_racetrack"
    m2_allowed = _req_bool(rec, "su3_2_mass_operators_holomorphically_allowed", ctx)
    mprime_allowed = _req_bool(rec, "su4_mass_operators_holomorphically_allowed", ctx)
    m1_allowed = _req_bool(rec, "su3_1_mass_operators_holomorphically_allowed", ctx)
    stationary_found = _req_bool(rec, "racetrack_stationary_point_certified", ctx)
    hessian_pos_def = _req_bool(rec, "dilaton_hessian_positive_definite", ctx)
    re_s = _req_fraction(rec, "certified_ReS_exact", ctx)
    decoupling_hierarchy_ok = _req_bool(rec, "flavor_decoupling_m_gt_lambda_ok", ctx)
    weak_coupling_kahler_ok = _req_bool(rec, "weak_coupling_and_kahler_control_ok", ctx)
    iss_uplift_controlled = _req_bool(rec, "iss_metastable_uplift_controlled", ctx)

    if re_s <= 0:
        return "FAIL_CONSISTENCY"
    if not (
        m2_allowed
        and mprime_allowed
        and m1_allowed
        and stationary_found
        and hessian_pos_def
        and decoupling_hierarchy_ok
        and weak_coupling_kahler_ok
        and iss_uplift_controlled
    ):
        return "OBSTRUCTED_SCOPED"
    return "PASS_CONDITIONAL"


def _derive_p5(rec: Mapping[str, Any], gate: Mapping[str, Any]) -> str:
    ctx = "P5_lean_formalization"
    lc = gate["lean_contract"]
    thms = _req_int(rec, "theorem_count", ctx)
    muts = _req_int(rec, "live_mutations_killed", ctx)
    muts_total = _req_int(rec, "live_mutations_total", ctx)
    warnings = _req_int(rec, "compiler_warnings", ctx)
    pure_init = _req_bool(rec, "pure_init_zero_imports", ctx)
    axioms = _req_str_list(rec, "axioms_used", ctx)

    forbidden = set(lc["forbidden_axioms"])
    allowed = set(lc["allowed_axioms"])
    if not pure_init or warnings > lc["max_warnings"]:
        return "FAIL_CONSISTENCY"
    if any(a in forbidden or a not in allowed for a in axioms):
        return "FAIL_CONSISTENCY"
    if thms < lc["min_theorems"] or muts < lc["min_live_mutations_killed"] or muts != muts_total:
        return "FAIL_CONSISTENCY"
    return "VERIFIED_PASS"


def _derive_p6(rec: Mapping[str, Any]) -> str:
    ctx = "P6_repro_hygiene_and_handoff"
    repro_ok = _req_bool(rec, "reproduce_check_passed", ctx)
    strict_json = _req_bool(rec, "all_jsons_strict_rfc8259", ctx)
    banned_zero = _req_bool(rec, "zero_banned_tokens", ctx)
    mirror_ok = _req_bool(rec, "mirror_diff_exit_zero", ctx)
    figure_arial = _req_bool(rec, "figure_arial_only_verified", ctx)
    link3_flag = _req_bool(rec, "link3_full_pass_granted", ctx)
    if link3_flag is not False:
        raise GateValidationError(f"{ctx}.link3_full_pass_granted must be False (honest scope ceiling)")
    if not (repro_ok and strict_json and banned_zero and mirror_ok and figure_arial):
        return "FAIL_CONSISTENCY"
    return "VERIFIED_PASS"


def evaluate_verdict(
    probe_records: Mapping[str, Mapping[str, Any]],
    gate: Mapping[str, Any],
    *,
    manifest_witness_hashes: Optional[Mapping[str, str]] = None,
) -> Dict[str, Any]:
    """Fail-closed physical verdict reducer from raw probe records."""
    if not isinstance(probe_records, Mapping):
        raise GateValidationError("probe_records must be a mapping")

    unknown = sorted(set(probe_records.keys()) - set(REQUIRED_PROBES))
    if unknown:
        raise GateValidationError(f"Unknown probe IDs rejected: {unknown}")

    missing = [p for p in REQUIRED_PROBES if p not in probe_records]
    if missing:
        return {
            "verdict": VERDICT_INCOMPLETE_OR_FAILED,
            "link3_full_pass_granted": False,
            "derived_grades": {},
            "errors": [f"Missing required probes: {missing}"],
        }

    derived: Dict[str, str] = {}
    errors: List[str] = []

    derivers = {
        "P1_narain_spectrum_and_rigidity": lambda r: _derive_p1(r),
        "P2_gs_anomalies_and_ky_unification": lambda r: _derive_p2(r),
        "P3_dflat_fflat_and_discrete_parity": lambda r: _derive_p3(r),
        "P4_holomorphic_masses_and_dilaton_racetrack": lambda r: _derive_p4(r),
        "P5_lean_formalization": lambda r: _derive_p5(r, gate),
        "P6_repro_hygiene_and_handoff": lambda r: _derive_p6(r),
    }

    for pid in REQUIRED_PROBES:
        rec = probe_records[pid]
        try:
            _classification, claimed_grade = _check_common_probe_header(pid, rec, allow_synthetic=False)
            g = derivers[pid](rec)
            _check_obstruction_witness(pid, rec, g, manifest_witness_hashes)
            if claimed_grade != g:
                raise GateValidationError(
                    f"Claimed grade mismatch in {pid}: claimed={claimed_grade!r}, derived={g!r}"
                )
            derived[pid] = g
        except GateValidationError as exc:
            errors.append(str(exc))

    if errors:
        return {
            "verdict": VERDICT_INCOMPLETE_OR_FAILED,
            "link3_full_pass_granted": False,
            "derived_grades": derived,
            "errors": errors,
        }

    # Any consistency, Lean, or hygiene failure blocks promotion or scoped obstruction.
    if any(derived[pid] == "FAIL_CONSISTENCY" for pid in REQUIRED_PROBES):
        return {
            "verdict": VERDICT_INCOMPLETE_OR_FAILED,
            "link3_full_pass_granted": False,
            "derived_grades": derived,
            "errors": ["One or more probes failed consistency/formalization/hygiene checks"],
        }

    c2c4_obstructed = (
        derived["P1_narain_spectrum_and_rigidity"] == "OBSTRUCTED_SCOPED"
        or derived["P2_gs_anomalies_and_ky_unification"] == "OBSTRUCTED_SCOPED"
        or derived["P3_dflat_fflat_and_discrete_parity"] == "OBSTRUCTED_SCOPED"
    )
    c1_obstructed = derived["P4_holomorphic_masses_and_dilaton_racetrack"] == "OBSTRUCTED_SCOPED"

    if c2c4_obstructed and c1_obstructed:
        verdict = VERDICT_OBSTRUCTED_BOTH
    elif c2c4_obstructed:
        verdict = VERDICT_OBSTRUCTED_SPECTRUM_PARITY
    elif c1_obstructed:
        verdict = VERDICT_OBSTRUCTED_DILATON_HESSIAN
    else:
        verdict = VERDICT_SURVIVES_CONDITIONAL

    return {
        "verdict": verdict,
        "link3_full_pass_granted": False,
        "derived_grades": derived,
        "errors": [],
    }


def evaluate_from_result_files(manifest_path: Path, gate_path: Path) -> Dict[str, Any]:
    """Production entry point: verify raw file SHA-256s in manifest, then reduce."""
    gate = strict_json_loads(gate_path.read_text(encoding="utf-8"))
    manifest = strict_json_loads(manifest_path.read_text(encoding="utf-8"))
    base_dir = manifest_path.parent

    if not isinstance(manifest, Mapping) or "probes" not in manifest:
        raise GateValidationError("Manifest must be a JSON object containing 'probes'")
    probes_map = manifest["probes"]
    if not isinstance(probes_map, Mapping):
        raise GateValidationError("Manifest 'probes' must be a mapping")

    witness_hashes: Dict[str, str] = {}
    raw_witnesses = manifest.get("obstruction_witnesses", {})
    if not isinstance(raw_witnesses, Mapping):
        raise GateValidationError("Manifest 'obstruction_witnesses' must be a mapping")
    for rel_path, expected_sha in raw_witnesses.items():
        if type(rel_path) is not str or type(expected_sha) is not str:
            raise GateValidationError("obstruction_witnesses must map str -> str")
        wpath = base_dir / rel_path
        if not wpath.is_file():
            raise GateValidationError(f"Pinned obstruction witness missing: {rel_path}")
        actual_sha = hashlib.sha256(wpath.read_bytes()).hexdigest()
        if actual_sha != expected_sha:
            raise GateValidationError(
                f"SHA-256 mismatch on obstruction witness {rel_path}: {actual_sha} != {expected_sha}"
            )
        witness_hashes[rel_path] = actual_sha

    records: Dict[str, Mapping[str, Any]] = {}
    for pid, entry in probes_map.items():
        if not isinstance(entry, Mapping):
            raise GateValidationError(f"Manifest entry for {pid} must be object")
        rel_file = _req_str(entry, "file", f"manifest.probes.{pid}")
        expected_sha = _req_str(entry, "sha256", f"manifest.probes.{pid}")
        fpath = base_dir / rel_file
        if not fpath.is_file():
            raise GateValidationError(f"Probe file missing: {rel_file}")
        raw_bytes = fpath.read_bytes()
        actual_sha = hashlib.sha256(raw_bytes).hexdigest()
        if actual_sha != expected_sha:
            raise GateValidationError(
                f"SHA-256 tamper detected on {rel_file}: {actual_sha} != {expected_sha}"
            )
        records[pid] = strict_json_loads(raw_bytes.decode("utf-8"))

    return evaluate_verdict(records, gate, manifest_witness_hashes=witness_hashes)


def evaluate_synthetic_control(
    probe_records: Mapping[str, Mapping[str, Any]],
    gate: Mapping[str, Any],
) -> Dict[str, Any]:
    """Explicit non-decisive control-only harness; never emits a physical verdict."""
    if not isinstance(probe_records, Mapping):
        raise GateValidationError("probe_records must be a mapping")
    classifications: Dict[str, str] = {}
    for pid in REQUIRED_PROBES:
        if pid not in probe_records:
            raise GateValidationError(f"Missing probe {pid} in synthetic control")
        cls_name, _grade = _check_common_probe_header(pid, probe_records[pid], allow_synthetic=True)
        classifications[pid] = cls_name
    if all(c == "physical" for c in classifications.values()):
        raise GateValidationError(
            "evaluate_synthetic_control requires at least one non-physical control_classification"
        )
    return {
        "verdict": VERDICT_SYNTHETIC_ONLY,
        "link3_full_pass_granted": False,
        "synthetic_control_only": True,
        "classifications": classifications,
        "gate_schema": gate.get("schema_version", ""),
    }
