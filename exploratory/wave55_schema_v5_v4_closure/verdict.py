"""Frozen Task-0 Schema v5 v4 fail-closed verifier and Waves 1-55 Master Rollup reducer."""
from __future__ import annotations

import argparse
from base64 import b64decode
from decimal import Decimal, InvalidOperation
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory
import zlib

HERE = Path(__file__).resolve().parent
HEX64_RE = re.compile(r"^[a-f0-9]{64}$")
HEX40_RE = re.compile(r"^[a-f0-9]{40}$")
UUID_RE = re.compile(r"^[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}$")
NIL_UUID = "00000000-0000-0000-0000-000000000000"
MP_GEV = 2.43536e18
RFC8259_NUM_RE = re.compile(r"^-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?$")

LEAN_DECL_LINE_RE = re.compile(r"^theorem\s+(\w+)\s*:\s*(.+?)\s*=\s*true\s*:=\s*by\s+decide\s*$")
LEAN_FORBIDDEN_SOURCE_RE = re.compile(
    r"(?m)^\s*(?:import|axiom)\b|\b(?:sorry|admit|native_decide|unsafe|implemented_by|extern|partial)\b"
)
LEAN_FORBIDDEN_MUT_RE = re.compile(
    r"(?:--|/-|-/|:=|;|[\r\n\t])|\b(?:import|axiom|sorry|admit|theorem|def|lemma|native_decide|unsafe|partial|extern)\b"
)
LEAN_ZERO_AXIOM_RE = re.compile(r"^'[^']+' does not depend on any axioms$")
LEAN_MUT_ERR_HEAD_RE = re.compile(
    r"^Mut\.lean:(\d+):\d+: error: Tactic `decide` proved that the proposition\b"
)


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def is_ascii_printable_key(key) -> bool:
    return type(key) is str and len(key) > 0 and key.isascii() and all(32 <= ord(ch) <= 126 for ch in key)


def is_exact_int(value) -> bool:
    return type(value) is int


def to_decimal(value, label: str = "number") -> Decimal:
    """Convert exact int, Decimal, or finite float into a finite exact Decimal (rejecting bool and binary64 overflow)."""
    if type(value) is bool:
        raise ValueError(f"{label} must be real number (got bool: {value!r})")
    if type(value) is Decimal:
        require(value.is_finite(), f"{label}: nonfinite value")
        try:
            fval = float(value)
        except OverflowError as exc:
            raise ValueError(f"{label}: nonfinite value") from exc
        require(math.isfinite(fval), f"{label}: nonfinite value")
        return value
    if type(value) is int:
        dec = Decimal(value)
        try:
            fval = float(dec)
        except OverflowError as exc:
            raise ValueError(f"{label}: nonfinite value") from exc
        require(math.isfinite(fval), f"{label}: nonfinite value")
        return dec
    if type(value) is float:
        require(math.isfinite(value), f"{label}: nonfinite value")
        return Decimal(repr(value))
    raise ValueError(f"{label} must be finite real number (got {type(value).__name__}: {value!r})")


def is_real_num(value) -> bool:
    if type(value) is bool:
        return False
    if type(value) is int:
        return True
    if type(value) is Decimal:
        if not value.is_finite():
            return False
        try:
            return math.isfinite(float(value))
        except OverflowError:
            return False
    if type(value) is float:
        return math.isfinite(value)
    return False


def _reject_constant(token: str):
    raise ValueError("nonfinite value")


def scan_raw_json_numbers(text: str) -> None:
    """Strict RFC-8259 raw JSON token scanner validating numbers via Decimal before json.loads.

    Closes L7-02/03/04/05/18 and L6-06/07 at the raw byte/text boundary.
    """
    require("\x00" not in text, "NUL byte in JSON input")
    require(not text.startswith("\ufeff"), "UTF-8 BOM disallowed in JSON input")
    n = len(text)
    i = 0
    while i < n:
        ch = text[i]
        if ch in " \t\r\n{}[],:":
            i += 1
            continue
        if ch == '"':
            i += 1
            while i < n:
                c = text[i]
                if c == "\\":
                    i += 2
                    continue
                if c == '"':
                    i += 1
                    break
                i += 1
            else:
                raise json.JSONDecodeError("unterminated string", text, i)
            continue
        start = i
        while i < n and text[i] not in ' \t\r\n{}[],:"':
            i += 1
        tok = text[start:i]
        if tok in ("true", "false", "null"):
            continue
        if tok in ("NaN", "Infinity", "-Infinity", "+Infinity", "+NaN", "-NaN"):
            raise ValueError("nonfinite value")
        if not RFC8259_NUM_RE.fullmatch(tok):
            raise json.JSONDecodeError(f"invalid JSON token: {tok!r}", text, start)
        if "." in tok or "e" in tok or "E" in tok:
            try:
                dec = Decimal(tok)
            except InvalidOperation as exc:
                raise ValueError("nonfinite value") from exc
            require(dec.is_finite(), "nonfinite value")
            try:
                fval = float(dec)
            except OverflowError as exc:
                raise ValueError("nonfinite value") from exc
            require(math.isfinite(fval), "nonfinite value")


def finite_tree(value, *, no_null: bool = False) -> None:
    if isinstance(value, dict):
        for k, item in value.items():
            require(is_ascii_printable_key(k), f"L6-13/L6-14: non-ASCII or non-printable key: {k!r}")
            finite_tree(item, no_null=no_null)
    elif isinstance(value, list):
        for item in value:
            finite_tree(item, no_null=no_null)
    elif isinstance(value, Decimal):
        require(value.is_finite(), "nonfinite value")
        try:
            fval = float(value)
        except OverflowError as exc:
            raise ValueError("nonfinite value") from exc
        require(math.isfinite(fval), "nonfinite value")
    elif isinstance(value, float):
        require(math.isfinite(value), "nonfinite value")
    elif value is None:
        require(not no_null, "null value")


def _unique_pairs(pairs):
    out = {}
    for key, value in pairs:
        require(key not in out, f"duplicate JSON key: {key}")
        out[key] = value
    return out


def parse(blob: bytes | str):
    """Strict exact-Decimal JSON parser: raw scanner + parse_float=Decimal + duplicate & ASCII key guards."""
    if isinstance(blob, (bytes, bytearray)):
        text = bytes(blob).decode("utf-8", errors="strict")
    elif isinstance(blob, str):
        text = blob
    else:
        raise ValueError(f"JSON input must be bytes or str (got {type(blob).__name__})")
    scan_raw_json_numbers(text)
    value = json.loads(
        text,
        parse_float=Decimal,
        parse_int=int,
        parse_constant=_reject_constant,
        object_pairs_hook=_unique_pairs,
    )
    finite_tree(value)
    return value


def _to_json_canonical_obj(value, *, preserve_non_binary64: bool = True):
    if isinstance(value, dict):
        return {k: _to_json_canonical_obj(v, preserve_non_binary64=preserve_non_binary64) for k, v in value.items()}
    if isinstance(value, list):
        return [_to_json_canonical_obj(item, preserve_non_binary64=preserve_non_binary64) for item in value]
    if isinstance(value, Decimal):
        require(value.is_finite(), "nonfinite value")
        fval = float(value)
        require(math.isfinite(fval), "nonfinite value")
        if Decimal(repr(fval)) == value:
            return fval
        if preserve_non_binary64:
            return {"__exact_decimal__": str(value.normalize())}
        return fval
    if isinstance(value, float):
        require(math.isfinite(value), "nonfinite value")
        return value
    return value


def canonical(value) -> bytes:
    return json.dumps(
        _to_json_canonical_obj(value, preserve_non_binary64=True),
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False,
    ).encode("utf-8")


def dump_json(value, *, indent: int = 2) -> bytes:
    return (
        json.dumps(
            _to_json_canonical_obj(value, preserve_non_binary64=False),
            indent=indent,
            sort_keys=True,
            allow_nan=False,
        )
        + "\n"
    ).encode("utf-8")


def serialize_pins_file(gigalean: dict) -> bytes:
    return (
        json.dumps(
            _to_json_canonical_obj(gigalean, preserve_non_binary64=False),
            indent=2,
            sort_keys=True,
            ensure_ascii=False,
            allow_nan=False,
        )
        + "\n"
    ).encode("utf-8")


def digest(blob: bytes) -> str:
    return sha256(blob).hexdigest()


DESIGN = parse((HERE / "design_gate.json").read_bytes())
SCHEMA_PASS = DESIGN["schema_v5_pass"]
SCHEMA_REJECT = DESIGN["schema_v5_reject"]
ROLLUP_PASS = DESIGN["rollup_pass"]
ROLLUP_REJECT = DESIGN["rollup_reject"]
ALLOWED_VERDICTS = tuple(DESIGN["allowed_verdicts"])
ALLOWED_GIGALEAN_ROLES = frozenset(DESIGN["allowed_gigalean_roles"])
ALLOWED_HEAD_STATUSES = frozenset(DESIGN["allowed_gigalean_head_statuses"])


# --- Strict closed key sets & recursive schemas (fail closed on ANY unknown, omitted, or non-ASCII key) ---
MAX_SPREADS_SCHEMA = ("dict", {
    "mutual_info": "real",
    "renyi2": "real",
    "spectrum": "real",
    "trace_distance": "real",
})
MAX_SPREADS_KEYS = frozenset(MAX_SPREADS_SCHEMA[1].keys())

LEAN_MUTATION_ENTRY_SCHEMA = ("dict", {
    "mutation": "str",
    "original": "str",
    "rejected": "bool",
})

LEAN_AUDIT_SCHEMA = ("dict", {
    "axioms": ("list", "str"),
    "external_imports": "exact_int",
    "mutations": ("map", LEAN_MUTATION_ENTRY_SCHEMA),
    "semantic_mutations_killed": "exact_int",
    "sorry": "exact_int",
    "source_sha256": "str",
    "theorems": "exact_int",
    "version": "str",
    "warnings": "exact_int",
})

B4_CUSTODY_SCHEMA = ("dict", {
    "b4a_semantic_sha256": "str",
    "b4b_semantic_sha256": "str",
    "b4c_semantic_sha256": "str",
    "pr_family": "str",
    "spark_run_id": "str",
})
B4_CUSTODY_KEYS = frozenset(B4_CUSTODY_SCHEMA[1].keys())

PILLAR_H_SCHEMA = ("dict", {
    "amendments_closed": ("list", "str"),
    "combined_fortress_total": "exact_int",
    "completed": "bool",
    "g02_pin_verifier_rejected": "bool",
    "g02_variants_rejected_count": "exact_int",
    "g02f_rejected_count": "exact_int",
    "gigalean_advanced_heads_preserved": "exact_int",
    "gigalean_exact_heads": "exact_int",
    "gigalean_pins_file_sha256": "str",
    "gigalean_pins_verified": "exact_int",
    "gigalean_total_declarations": "exact_int",
    "gigalean_vbm_writes": "exact_int",
    "level4_rejected_count": "exact_int",
    "level5_rejected_count": "exact_int",
    "level6_hostile_rejected_count": "exact_int",
    "level6_spelling_contracts_verified": "exact_int",
    "level7_binding_gaps": "exact_int",
    "level7_fixtures_passed": "exact_int",
    "level7_wrong_acceptances": "exact_int",
    "level7_wrong_rejections": "exact_int",
    "lsoda_kinetic_warnings": "exact_int",
    "lsoda_no2to2_warnings": "exact_int",
    "pr103_tampers_rejected_count": "exact_int",
    "regge_audit_recorded": "bool",
    "regge_primary_recorded": "bool",
    "rge_vl_corrupt_rejected": "bool",
    "rge_vl_coupled_pass": "bool",
    "schema_v5_baseline_verdict": "str",
    "single_branch_portable": "bool",
    "total_rejections_count": "exact_int",
})

PILLAR_B4A_SCHEMA = ("dict", {
    "areas_checked": ("list", "exact_int"),
    "completed": "bool",
    "dims_checked": ("list", "exact_int"),
    "dressing_max_abs_vs_mp60": "real",
    "matrices_compared": "exact_int",
    "max_svd_unitarity_defect": "real",
    "mp60_max_eigen_residual": "real",
    "mpmath_dps": "exact_int",
    "raw_max_evr_vs_evd": "real",
    "skipped": "exact_int",
    "unified_max_evr_vs_evd": "real",
    "unified_max_evr_vs_evx": "real",
    "unified_max_rel_vs_mp60": "real",
})

PILLAR_B4B_SCHEMA = ("dict", {
    "completed": "bool",
    "configs_checked": "exact_int",
    "gigalean_entropy_pins_verified": "exact_int",
    "max_spreads": MAX_SPREADS_SCHEMA,
    "min_mutual_info_ablation": "real",
    "min_renyi2_ablation": "real",
    "min_trace_distance_ablation": "real",
    "raw_step7_all_flip_sign": "bool",
    "rotations_per_config": "exact_int",
    "total_rotated_pairs": "exact_int",
})

PILLAR_B4C_SCHEMA = ("dict", {
    "collinear_2to1_max": "real",
    "collinear_3to2_max": "real",
    "completed": "bool",
    "double_soft_consec_mp_max": "real",
    "double_soft_consec_pp_max": "real",
    "double_soft_simul_mp_max": "real",
    "double_soft_simul_pp_max": "real",
    "exact_momentum_conservation_and_onshell": "bool",
    "kinematic_points": "exact_int",
    "klt_basis_max": "real",
    "multi_regge_max_slope": "real",
    "multi_regge_rows": "exact_int",
    "pole_3particle_max": "real",
    "sectors": ("list", "str"),
    "soft_cs_max": "real",
    "soft_low_max": "real",
    "soft_weinberg_max": "real",
    "ward_diffeo_max": "real",
    "ward_u1_max": "real",
})

SPARK_CUSTODY_SCHEMA = ("dict", {
    "architecture": "str",
    "archive_gzip_bytes": "exact_int",
    "host": "str",
    "mem_available_kib": "exact_int",
    "omp_num_threads": "exact_int",
    "openblas_num_threads": "exact_int",
    "paid_usd": "exact_int",
    "rss_peak_bytes": "exact_int",
    "runId": "str",
    "transport_verified": "bool",
    "workers": "exact_int",
})

FIGURES_SCHEMA = ("dict", {
    "all_300_dpi": "bool",
    "all_arial_only": "bool",
    "all_svg_present": "bool",
    "count": "exact_int",
    "visually_inspected": "bool",
    "zero_banned_pdf_tokens": "bool",
    "zero_raster_images_in_pdf": "bool",
})

RECORD_SCHEMA = ("dict", {
    "b4_custody": B4_CUSTODY_SCHEMA,
    "baseline_commit": "str",
    "figures": FIGURES_SCHEMA,
    "lean_certificate": LEAN_AUDIT_SCHEMA,
    "pillar_B4a": PILLAR_B4A_SCHEMA,
    "pillar_B4b": PILLAR_B4B_SCHEMA,
    "pillar_B4c": PILLAR_B4C_SCHEMA,
    "pillar_H": PILLAR_H_SCHEMA,
    "schema": "exact_int",
    "schema_revision": "exact_int",
    "spark_custody": SPARK_CUSTODY_SCHEMA,
    "track": "str",
})
RECORD_KEYS = frozenset(RECORD_SCHEMA[1].keys())

GIGALEAN_DECL_SCHEMA = ("dict", {
    "kind": "str",
    "name": "str",
    "signature_sha256": "str",
})
GIGALEAN_STATS_SCHEMA = ("dict", {
    "checked_at_utc": "str",
    "lean4_total_files": "exact_int",
    "total_formalized_papers": "exact_int",
    "total_repositories": "exact_int",
})
GIGALEAN_HEAD_SUMMARY_SCHEMA = ("dict", {
    "advanced_signature_preserved_count": "exact_int",
    "exact_head_count": "exact_int",
    "policy": "str",
    "total_pins": "exact_int",
})
GIGALEAN_DISCLOSURE_V1_SCHEMA = ("dict", {
    "all_four_files_byte_identical_to_pr104": "bool",
    "indexed_head_sha": ("list", "str"),
    "repo": "str",
    "target_baseline_sha": "str",
})
GIGALEAN_DISCLOSURE_V2_SCHEMA = ("dict", {
    "all_four_files_byte_identical_to_baseline": "bool",
    "indexed_head_sha": ("list", "str"),
    "repo": "str",
    "target_baseline_sha": "str",
})
_GIGALEAN_RECORD_V1_FIELDS = {
    "axiom_count": "exact_int",
    "custom_axioms": ("list", "str"),
    "declaration_count": "exact_int",
    "declarations": ("list", GIGALEAN_DECL_SCHEMA),
    "declarations_sha256": "str",
    "module": "str",
    "own_blob_status": "str",
    "path": "str",
    "repo": "str",
    "role": "str",
    "sha": "str",
    "sorry_count": "exact_int",
    "theorem_names": ("list", "str"),
    "url": "str",
}
_GIGALEAN_RECORD_V2_FIELDS = _GIGALEAN_RECORD_V1_FIELDS | {
    "head_status": "str",
    "pinned_head_sha": "str",
}
GIGALEAN_RECORD_V1_SCHEMA = ("dict", _GIGALEAN_RECORD_V1_FIELDS)
GIGALEAN_RECORD_V2_SCHEMA = ("dict", _GIGALEAN_RECORD_V2_FIELDS)

GIGALEAN_TOP_V1_SCHEMA = ("dict", {
    "corpus_stats": GIGALEAN_STATS_SCHEMA,
    "endpoint": "str",
    "mode": "str",
    "own_repo_index_disclosure": GIGALEAN_DISCLOSURE_V1_SCHEMA,
    "records": ("list", GIGALEAN_RECORD_V1_SCHEMA),
    "schema": "exact_int",
    "vbm_writes_performed": "exact_int",
})
GIGALEAN_TOP_V2_SCHEMA = ("dict", {
    "corpus_stats": GIGALEAN_STATS_SCHEMA,
    "endpoint": "str",
    "head_drift_summary": GIGALEAN_HEAD_SUMMARY_SCHEMA,
    "mode": "str",
    "own_repo_index_disclosure": GIGALEAN_DISCLOSURE_V2_SCHEMA,
    "records": ("list", GIGALEAN_RECORD_V2_SCHEMA),
    "schema": "exact_int",
    "schema_revision": "exact_int",
    "vbm_writes_performed": "exact_int",
})

# --- Card recursive schemas (v4, v5 v1, v5 v2, v5 v3, v5 v4) ---
_CARD_ROTATION_ROW_SCHEMA = ("dict", {
    "A": "exact_int",
    "adapted_digits": "str",
    "adapted_intertwiner_defect": "real",
    "adapted_iso_norm": "real",
    "adapted_metric_defect": "real",
    "cg_intertwiner_defect": "real",
    "closed_form_defect": "real",
    "comm_defect": "real",
    "comm_digits": "str",
    "dps": "exact_int",
    "k4_adapted_intertwiner_defect": "real",
    "k4_cg_intertwiner_defect": "real",
    "k4_closed_form_defect": "real",
    "k4_comm_defect": "real",
    "leakage": "real",
    "level_k": "exact_int",
    "p": "exact_int",
    "scaled_adapted_p2": "real",
    "scaled_cg_p1": "real",
    "scaled_comm_p2": "real",
    "scaled_leakage_p1": "real",
    "singlet_lowering_residual": "real",
})
_CARD_HORIZON_ROOT_SCHEMA = ("dict", {
    "alpha": "real",
    "collision_energy_over_MP": "real",
    "mass_GeV": "real",
    "mass_over_MP": "real",
    "sector_W": "exact_int",
})
_CARD_GRID_COUNT_SCHEMA = ("dict", {"passes": "exact_int", "total": "exact_int"})
_CARD_SPARK_PACKET_SCHEMA = ("dict", {
    "auxiliary_stdout_lines": "exact_int",
    "bytes": "exact_int",
    "chunks": "exact_int",
    "sha256": "str",
})
_CARD_PILLAR_3_V4_FIELDS = {
    "AMD01_bounds_sha256": "str",
    "Cinf_4pt_error_enlarged_minimum": "real",
    "Cinf_4pt_partial_wave_entries": "exact_int",
    "Cinf_4pt_resolved_linear_negatives": "exact_int",
    "KLT_det": "str",
    "c_R2": "real",
    "c_hh": "real",
    "double_Regge_max_local_slope": "real",
    "double_Regge_rows": "exact_int",
    "exact_PSD_blocks": "exact_int",
    "five_point_residual_maxima": ("dict", {
        "bms_double_soft": "real",
        "collinear": "real",
        "permutation": "real",
        "soft_cachazo_strominger": "real",
        "soft_low": "real",
        "soft_weinberg": "real",
        "ward_diffeo": "real",
        "ward_u1": "real",
    }),
    "omitted_sector_max_slopes": ("dict", {
        "central_fermion": "real",
        "central_photon": "real",
    }),
    "scope": "str",
}
_CARD_PILLAR_3_V5_FIELDS = _CARD_PILLAR_3_V4_FIELDS | {
    "double_Regge_audit_display": "real",
    "double_Regge_max_local_slope_audit": "real",
    "double_Regge_max_local_slope_primary": "real",
    "double_Regge_primary_vs_audit_delta": "real",
}


def _card_pillars_schema(schema_num: int):
    return ("dict", {
        "1_INV1": ("dict", {
            "IR_gluon_context": ("dict", {
                "commit": "str",
                "energy_GeV": "real",
                "path": "str",
                "scope": "str",
                "sha256": "str",
            }),
            "delta_B_nonzero_overlaps": "exact_int",
            "exact_proton": ("dict", {
                "Weyl_components": "exact_int",
                "anomaly_traces": ("dict", {
                    "SU2_doublet_global_parity": "exact_int",
                    "SU2_squared_scaled": "exact_int",
                    "SU3_cubed_scaled": "exact_int",
                    "SU3_squared_scaled": "exact_int",
                    "sum_3B_minus_3L": "exact_int",
                    "sum_3B_minus_3L_cubed": "exact_int",
                    "sum_6Y": "exact_int",
                    "sum_6Y_cubed": "exact_int",
                }),
                "charge_histogram_6Y_3B_L": ("dict", {"(0, 0, 0)": "exact_int"}),
                "operator_charges_6Y_3B_L": ("dict", {
                    "QQQL": ("list", "exact_int"),
                    "uude": ("list", "exact_int"),
                }),
                "projection_nonzero_counts": ("dict", {
                    "QQQL": "exact_int",
                    "uude": "exact_int",
                }),
                "tensor_count": "exact_int",
            }),
            "m_beta_beta": "exact_int",
            "matter_source": ("dict", {
                "commit": "str",
                "path": "str",
                "pr": "exact_int",
                "sha256": "str",
            }),
            "symmetry": "str",
        }),
        "2_Horizon_Page": ("dict", {
            "W": "exact_int",
            "c_log": "real",
            "first_counting_area_ellP2": "exact_int",
            "inherited_A_min_ellP2": "exact_int",
            "min_rotated_Page_signal": "real",
            "recalibrated_W48_A_min_ellP2": "real",
            "rotated_Page_signal_count": "exact_int",
            "rotation": ("list", _CARD_ROTATION_ROW_SCHEMA),
            "scope": "str",
            "step7_signed_intervals": ("list", ("tuple", ("real", "real"))),
        }),
        "3_Scattering": ("dict", _CARD_PILLAR_3_V5_FIELDS if schema_num >= 5 else _CARD_PILLAR_3_V4_FIELDS),
        "4_Eikonal_3PM": ("dict", {
            "A13": ("dict", {
                "classification": "str",
                "root_at_1000p5": _CARD_HORIZON_ROOT_SCHEMA,
                "scope": "str",
            }),
            "A3": ("dict", {"subtracted_box_anchor_delay_upper": "real"}),
            "A4": ("dict", {"box_remainder_over_2PM_max_relative": "real"}),
            "A5": ("dict", {"scaled_absorptive_remainder_max": "real"}),
            "A7": ("dict", {
                "negative_for_IR_variant": "real",
                "negative_without_universal_Shapiro": "real",
            }),
            "W292_finite_horizon_roots": ("list", _CARD_HORIZON_ROOT_SCHEMA),
            "registered_energy_max_over_MP": "exact_int",
            "registered_mass_over_MP": "real",
            "registered_positive_delay_over_MP_inverse": "real",
            "scope": "str",
        }),
        "5_Desert_Cosmo": ("dict", {
            "AMD01_admitted": "exact_int",
            "AMD01_negative_rejected": "exact_int",
            "M_U_GeV": "real",
            "PQ_A": ("dict", {
                "C_a_gamma": "real",
                "E_over_N": "str",
                "N_DW": "exact_int",
                "Omega_a_h2": "real",
                "PQ_assignment": "str",
                "f_a_GeV": "real",
                "g_a_gamma_GeV_inv": "real",
                "m_a_microeV": "real",
            }),
            "degenerate": _CARD_GRID_COUNT_SCHEMA,
            "grids": ("dict", {"2": _CARD_GRID_COUNT_SCHEMA, "3": _CARD_GRID_COUNT_SCHEMA}),
            "rank2_VL_n_stable": "exact_int",
            "rank2_VL_singular_values": ("dict", {
                "d": ("list", "real"),
                "q": ("list", "real"),
            }),
        }),
        "6_Coupled_Audit": ("dict", {
            "CP_normalized_off_shell_Phi2": ("dict", {
                "Delta_N_eff_FD": "real",
                "T_dec_GeV": "real",
                "g_rho": "real",
                "g_s": "real",
                "sin_delta": "real",
            }),
            "covariant_two_field_inflation": ("dict", {
                "A_s": "real",
                "n_s": "real",
                "r": "real",
            }),
            "repair_sets": ("list", "str"),
            "spurion_max_FCNC_ratio": "real",
            "spurion_relative_M_U_shift": "real",
            "verdict": "str",
        }),
    })


_CARD_COMMON_FIELDS = {
    "baseline": "str",
    "calibration": ("dict", {
        "Cinf_W292_GeV": "real",
        "Cinf_W411_GeV": "real",
        "MP_GeV": "real",
        "SM48_W": "exact_int",
        "W48_W292_GeV": "real",
        "W48_W411_GeV": "real",
        "unified_W": "exact_int",
    }),
    "canonical_parameters": ("dict", {
        "M_Phi1": "real",
        "M_Phi2": "real",
        "M_S": "real",
        "PQ_charges": ("dict", {"D1L": "exact_int", "D1R": "exact_int", "P": "exact_int"}),
        "SMG": "real",
        "V_cb_CKM": "real",
        "cp_phase_sin_delta_seed": "real",
        "delta_lambda_H_reference": "real",
        "f_a": "real",
        "lambda_PQ": "real",
        "lambda_Phi_init": ("list", "real"),
        "lambda_S": "real",
        "model": "str",
        "mu_3": "real",
        "mu_HS": "real",
        "r_QD": "real",
        "schema": "exact_int",
        "vl_texture": "str",
        "xi_H": "real",
        "xi_S": "real",
        "y_mix": "real",
        "y_nu_Phi": ("list", "real"),
        "y_u_Phi": ("list", "real"),
    }),
    "model": "str",
    "model_type": "str",
    "parameter_sha256": "str",
    "provenance": ("map", ("dict", {"commit": "str", "pr": "exact_int", "source_keys": ("list", "str")})),
    "quarantine": ("dict", {
        "Theorem_A_finite_shell_UV_edge": "real",
        "W4_structural_walls": ("dict", {
            "eternal_inflation": "bool",
            "graviton_loop": "bool",
            "non_circularity": "bool",
            "retrocausal": "bool",
        }),
        "moonshot": ("dict", {"w1": "str", "w2": "str", "w3": "str", "w4": "str"}),
        "scope": "str",
    }),
    "regulators": ("dict", {
        "Paper I": "str",
        "Paper II": "str",
        "RG k": "str",
        "cavity k(A)": "str",
        "relation": "str",
    }),
    "schema": "exact_int",
    "spark": ("dict", {
        "architecture": "str",
        "archive_gzip_bytes": "exact_int",
        "bundle_sha256": "str",
        "commit": "str",
        "experiment": "str",
        "experiment_id": "str",
        "host": "str",
        "packets": ("dict", {
            "amd": _CARD_SPARK_PACKET_SCHEMA,
            "desert": _CARD_SPARK_PACKET_SCHEMA,
            "horizon": _CARD_SPARK_PACKET_SCHEMA,
            "offshell": _CARD_SPARK_PACKET_SCHEMA,
            "reheating": _CARD_SPARK_PACKET_SCHEMA,
            "species": _CARD_SPARK_PACKET_SCHEMA,
        }),
        "paid_usd": "exact_int",
        "run": "str",
        "transport_sha256": "str",
        "wall_s": "real",
    }),
    "spark_replay_summary": ("dict", {
        "AMD01_total": "exact_int",
        "horizon_roots": "exact_int",
        "no_2to2_LSODA_fallback_calls": "exact_int",
        "points": "exact_int",
        "stages": ("list", "str"),
    }),
    "track": "str",
    "uv_spectrum": ("dict", {
        "E_over_N": "str",
        "Lambda_sp_Cinf": "real",
        "Lambda_sp_W48": "real",
        "N_DW": "exact_int",
        "PQ": "str",
        "UV_bosonic_dof": "exact_int",
        "UV_fermionic_dof": "exact_int",
        "W": "exact_int",
        "additional_colored_multiplets": "exact_int",
        "fa_GeV": "real",
        "gstar_UV": "real",
        "supertrace_UV": "exact_int",
    }),
}

_CARD_LSODA_SCHEMA = ("dict", {
    "attribution_summary": "str",
    "five_solver_max_rel_spread": "real",
    "kinetic_fortran_lsoda_warnings": "exact_int",
    "kinetic_x0_frag_ln_z": "real",
    "no_2to2_fortran_lsoda_warnings": "exact_int",
    "pr103_no_2to2_bdf_to_lsoda_fallback_calls": "exact_int",
    "radau_ultra_no2to2_T_frag_GeV": "real",
    "wave52_audit_analytical_plateau_fallback_calls": "exact_int",
})
_CARD_RGE_VL_SCHEMA = ("dict", {
    "pr104_coupled_flow_M_D_rel_diff": "real",
    "pr104_coupled_flow_M_Q_rel_diff": "real",
    "reconciled_policy": "str",
    "rge_mass_rel_tol": "real",
    "vl_coupled_rge_rel_tol": "real",
    "vl_fixed_mass_rel_tol": "real",
})
_CARD_GIGALEAN_V1_SUMMARY_SCHEMA = ("dict", {
    "all_zero_axiom": "bool",
    "all_zero_sorry": "bool",
    "b4b_entropy_pins": "exact_int",
    "mode": "str",
    "own_repo_index_disclosure": GIGALEAN_DISCLOSURE_V1_SCHEMA,
    "pins_file_sha256": "str",
    "pr103_pins": "exact_int",
    "total_pins": "exact_int",
    "vbm_writes_performed": "exact_int",
})
_CARD_GIGALEAN_V2_SUMMARY_SCHEMA = ("dict", {
    "advanced_signature_preserved_count": "exact_int",
    "all_zero_axiom": "bool",
    "all_zero_sorry": "bool",
    "b4b_entropy_pins": "exact_int",
    "exact_head_count": "exact_int",
    "mode": "str",
    "own_repo_index_disclosure": GIGALEAN_DISCLOSURE_V2_SCHEMA,
    "pins_file_sha256": "str",
    "pr103_pins": "exact_int",
    "total_pins": "exact_int",
    "vbm_writes_performed": "exact_int",
})
_CARD_PORTABILITY_V1_SCHEMA = ("dict", {
    "no_bare_merge_base_exit_128": "bool",
    "single_branch_clone_mechanism": "str",
})
_CARD_PORTABILITY_V2_SCHEMA = ("dict", {
    "no_bare_merge_base_exit_128": "bool",
    "sibling_merge_safe_commit_scope": "bool",
    "single_branch_clone_mechanism": "str",
})
_CARD_LEVEL5_R2_SCHEMA = ("dict", {
    "g02_rejected": "exact_int",
    "level4_rejected": "exact_int",
    "level5_rejected": "exact_int",
    "pr103_tampers_rejected": "exact_int",
    "pr107_physics_passed": "bool",
    "pr109_physics_passed": "bool",
    "total_rejected": "exact_int",
})
_CARD_LEVEL6_R3_SCHEMA = ("dict", {
    "g02_rejected": "exact_int",
    "g02f_rejected": "exact_int",
    "level4_rejected": "exact_int",
    "level5_rejected": "exact_int",
    "level6_hostile_rejected": "exact_int",
    "level6_spelling_contracts_verified": "exact_int",
    "pr103_tampers_rejected": "exact_int",
    "pr107_physics_passed": "bool",
    "pr109_physics_passed": "bool",
    "total_rejected": "exact_int",
})
_CARD_LEVEL7_V4_SCHEMA = ("dict", {
    "combined_fortress_total": "exact_int",
    "g02_rejected": "exact_int",
    "g02f_rejected": "exact_int",
    "legacy_total_rejected": "exact_int",
    "level4_rejected": "exact_int",
    "level5_rejected": "exact_int",
    "level6_hostile_rejected": "exact_int",
    "level6_spelling_contracts_verified": "exact_int",
    "level7_binding_gaps": "exact_int",
    "level7_fixtures_passed": "exact_int",
    "level7_wrong_acceptances": "exact_int",
    "level7_wrong_rejections": "exact_int",
    "pr103_tampers_rejected": "exact_int",
    "pr107_physics_passed": "bool",
    "pr109_physics_passed": "bool",
})

CARD_V4_SCHEMA = ("dict", _CARD_COMMON_FIELDS | {"pillars": _card_pillars_schema(4)})
CARD_V5_V1_SCHEMA = ("dict", _CARD_COMMON_FIELDS | {
    "gigalean_v5_summary": _CARD_GIGALEAN_V1_SUMMARY_SCHEMA,
    "lsoda_attribution": _CARD_LSODA_SCHEMA,
    "pillars": _card_pillars_schema(5),
    "portability": _CARD_PORTABILITY_V1_SCHEMA,
    "rge_vl_tolerance_reconciliation": _CARD_RGE_VL_SCHEMA,
})
CARD_V5_V2_SCHEMA = ("dict", _CARD_COMMON_FIELDS | {
    "gigalean_v5_summary": _CARD_GIGALEAN_V2_SUMMARY_SCHEMA,
    "level5_r2_closure": _CARD_LEVEL5_R2_SCHEMA,
    "lsoda_attribution": _CARD_LSODA_SCHEMA,
    "pillars": _card_pillars_schema(5),
    "portability": _CARD_PORTABILITY_V2_SCHEMA,
    "rge_vl_tolerance_reconciliation": _CARD_RGE_VL_SCHEMA,
    "schema_revision": "exact_int",
})
CARD_V5_V3_SCHEMA = ("dict", _CARD_COMMON_FIELDS | {
    "gigalean_v5_summary": _CARD_GIGALEAN_V2_SUMMARY_SCHEMA,
    "level6_r3_closure": _CARD_LEVEL6_R3_SCHEMA,
    "lsoda_attribution": _CARD_LSODA_SCHEMA,
    "pillars": _card_pillars_schema(5),
    "portability": _CARD_PORTABILITY_V2_SCHEMA,
    "rge_vl_tolerance_reconciliation": _CARD_RGE_VL_SCHEMA,
    "schema_revision": "exact_int",
})
CARD_V5_V4_SCHEMA = ("dict", _CARD_COMMON_FIELDS | {
    "gigalean_v5_summary": _CARD_GIGALEAN_V2_SUMMARY_SCHEMA,
    "level7_v4_closure": _CARD_LEVEL7_V4_SCHEMA,
    "lsoda_attribution": _CARD_LSODA_SCHEMA,
    "pillars": _card_pillars_schema(5),
    "portability": _CARD_PORTABILITY_V2_SCHEMA,
    "rge_vl_tolerance_reconciliation": _CARD_RGE_VL_SCHEMA,
    "schema_revision": "exact_int",
})

# --- Figure-data recursive schemas ---
FIG_ANCHOR_SCHEMA = ("dict", {
    "a13_root_mass_over_MP": "real",
    "no_2to2_control_ratio": "real",
    "proton_floor_GeV": "real",
    "regge_audit_max": "real",
    "regge_primary_max": "real",
})
FIG_PR103_SCHEMA = ("dict", {
    "01_scale_and_species": ("dict", {
        "Cinf_W411_over_MP": "real",
        "W292_roots": ("list", _CARD_HORIZON_ROOT_SCHEMA),
        "W48_W411_over_MP": "real",
        "energy_anchors_GeV": ("list", ("tuple", ("str", "real"))),
    }),
    "02_cavity_and_page": ("dict", {
        "compact_rows": ("list", _CARD_ROTATION_ROW_SCHEMA),
        "page_W": ("list", "exact_int"),
        "page_k": ("list", "exact_int"),
        "rotated_signal_counts": ("list", "exact_int"),
        "step7_signed_intervals": ("list", ("tuple", ("real", "real"))),
    }),
    "03_regge_and_klt": ("dict", {
        "KLT_determinant": "str",
        "KLT_exact_psd_blocks": "exact_int",
        "omitted_maxima": ("dict", {"central_fermion": "real", "central_photon": "real"}),
        "rows": ("list", "real"),
    }),
    "04_desert_grid": ("dict", {
        "control": ("list", ("dict", {"M_U": "real", "offsets": ("list", "exact_int")})),
        "mass_split": ("list", ("dict", {"Higgs": "real", "M_U": "real", "offsets": ("list", "exact_int")})),
        "offset_order": ("list", "str"),
        "proton_floor_GeV": "real",
    }),
    "05_reheating_and_walls": ("dict", {
        "control_ratio": "real",
        "epoch_temperatures_GeV": ("dict", {
            "Annihilation": "real",
            "Coherent formation": "real",
            "Domination threshold": "real",
            "Fragmented formation": "real",
        }),
        "fragmentation_ratios": ("list", "real"),
    }),
})
FIG_PR107_SCHEMA = ("dict", {
    "01_schema_v5_hardening": ("dict", {
        "amendments_closed": "exact_int",
        "gigalean_pins": "exact_int",
        "level4_matrix": ("list", ("dict", {
            "code": "str",
            "pr103_secondary_closed": "bool",
            "pr103_verdict_closed": "bool",
            "w53_schema_v5_closed": "bool",
        })),
        "pr103_38_prior_physical": "exact_int",
        "w53_38_physical": "exact_int",
        "w53_38_pinned": "exact_int",
    }),
    "02_b4a_blas_svd_unification": ("dict", {
        "gate_1e15": "real",
        "gate_5e15": "real",
        "rows": ("list", ("dict", {
            "dressing_vs_mp60_abs": "real",
            "label": "str",
            "perturbation_vs_mp60_abs": "real",
            "raw_evr_evd": "real",
            "svd_unitarity": "real",
            "unified_evr_evd": "real",
            "unified_evr_evx": "real",
            "unified_vs_mp60_rel": "real",
        })),
    }),
    "03_b4b_page_invariants": ("dict", {
        "configs": ("list", ("dict", {
            "W": "exact_int",
            "label": "str",
            "level_k": "exact_int",
            "max_spreads": MAX_SPREADS_SCHEMA,
            "mutual_info_delta": ("list", "real"),
            "raw_step7_all": ("list", "real"),
            "raw_step7_max": "real",
            "raw_step7_min": "real",
            "renyi2_delta": ("list", "real"),
            "steps": ("list", "exact_int"),
            "trace_distance": ("list", "real"),
        })),
        "overall_max_spreads": MAX_SPREADS_SCHEMA,
        "spread_gate": "real",
    }),
    "04_b4c_6pt_klt_multiregge": ("dict", {
        "mrk_curves": ("list", ("dict", {
            "asymptotic_T1": "real",
            "form": "str",
            "local_slopes": ("list", "real"),
            "s_mid": ("list", "real"),
            "transfers": ("list", "real"),
            "tree_local_slopes": ("list", "real"),
        })),
        "mrk_max_slope": "real",
        "mrk_rows_total": "exact_int",
        "residuals": ("list", ("dict", {"gate": "real", "label": "str", "measured": "real"})),
    }),
    "pr103_anchors": FIG_ANCHOR_SCHEMA,
})
_FIG_B4C_SUMMARY_SCHEMA = ("dict", {
    "klt_basis_max": "real",
    "mrk_max_slope": "real",
    "mrk_max_slope_pr109": "real",
    "mrk_rows_total": "exact_int",
    "ward_diffeo_max": "real",
    "ward_u1_max": "real",
})
_FIG_GIGALEAN_LEAN_SCHEMA = ("dict", {
    "gigalean_pins": ("list", ("dict", {
        "axiom_count": "exact_int",
        "declaration_count": "exact_int",
        "head_status": "str",
        "repo": "str",
        "role": "str",
        "short_name": "str",
        "sorry_count": "exact_int",
    })),
    "lean_certificates": ("list", ("dict", {
        "axioms": "exact_int",
        "label": "str",
        "mutations_killed": "exact_int",
        "theorems": "exact_int",
    })),
})
_FIG_SCHEMA_GUARD_ROW_SCHEMA = ("dict", {"defects": "str", "keys": "exact_int", "object": "str"})

FIG_R2_SCHEMA = ("dict", {
    "01_rejection_matrix_71": ("dict", {
        "level5_rows": ("list", ("dict", {
            "entry": "str",
            "id": "str",
            "pr107_rejected": "bool",
            "v2_rejected": "bool",
            "v2_verdict": "str",
        })),
        "summary_bars": ("list", ("dict", {
            "pr103": "exact_int",
            "pr107": "exact_int",
            "suite": "str",
            "total": "exact_int",
            "track1r": "exact_int",
        })),
        "total_rejected": "exact_int",
    }),
    "02_domain_bounds_and_schema": ("dict", {
        "domain_intervals": ("list", ("dict", {
            "adv_id": "str",
            "adversarial": "real",
            "label": "str",
            "lower": "real",
            "pr107": "real",
            "pr109": "real",
            "unit": "str",
            "upper": "real",
            "verdict": "str",
        })),
        "schema_guards": ("list", _FIG_SCHEMA_GUARD_ROW_SCHEMA),
    }),
    "03_gigalean_and_lean_audit": _FIG_GIGALEAN_LEAN_SCHEMA,
    "04_b4c_6pt_klt_multiregge": _FIG_B4C_SUMMARY_SCHEMA,
    "pr103_anchors": FIG_ANCHOR_SCHEMA,
})
FIG_R3_SCHEMA = ("dict", {
    "01_rejection_matrix_108": ("dict", {
        "level5_rows": ("list", ("dict", {
            "entry": "str",
            "id": "str",
            "pr107_rejected": "bool",
            "v2_rejected": "bool",
            "v3_rejected": "bool",
            "v3_verdict": "str",
        })),
        "level6_rows": ("list", ("dict", {
            "boundary": "str",
            "category": "str",
            "id": "str",
            "pr113_rejected": "bool",
            "v3_rejected": "bool",
            "v3_verdict": "str",
        })),
        "summary_bars": ("list", ("dict", {
            "pr103": "exact_int",
            "pr107": "exact_int",
            "pr113": "exact_int",
            "suite": "str",
            "total": "exact_int",
            "track1r3": "exact_int",
        })),
        "total_rejected": "exact_int",
    }),
    "02_level6_gap_closures": ("dict", {
        "boundary_closures": ("list", ("dict", {
            "boundary": "str",
            "label": "str",
            "pr113_closed": "exact_int",
            "pr113_open": "exact_int",
            "total_cases": "exact_int",
            "v3_closed": "exact_int",
        })),
        "schema_guards": ("list", _FIG_SCHEMA_GUARD_ROW_SCHEMA),
    }),
    "03_gigalean_and_lean_audit": _FIG_GIGALEAN_LEAN_SCHEMA,
    "04_b4c_6pt_klt_multiregge": _FIG_B4C_SUMMARY_SCHEMA,
    "pr103_anchors": FIG_ANCHOR_SCHEMA,
})
FIG_V4_SCHEMA = ("dict", {
    "01_schema_v5_fortress_v1_to_v4": ("dict", {
        "fortress_progression": ("list", ("dict", {
            "label": "str",
            "total": "exact_int",
            "version": "str",
        })),
        "level7_v4_outcomes": ("dict", {
            "binding_gap": "exact_int",
            "holds": "exact_int",
            "total": "exact_int",
            "wrong_acceptance": "exact_int",
            "wrong_rejection": "exact_int",
        }),
        "level7_v3_outcomes": ("dict", {
            "binding_gap": "exact_int",
            "holds": "exact_int",
            "total": "exact_int",
            "wrong_acceptance": "exact_int",
            "wrong_rejection": "exact_int",
        }),
        "suite_breakdown": ("list", ("dict", {
            "passed": "exact_int",
            "suite": "str",
            "total": "exact_int",
        })),
    }),
    "02_lean_census_and_gigalean_pins": ("dict", {
        "census_checkpoints": ("list", ("dict", {
            "count": "exact_int",
            "label": "str",
            "step": "exact_int",
        })),
        "gigalean_pins": ("list", ("dict", {
            "axiom_count": "exact_int",
            "declaration_count": "exact_int",
            "head_status": "str",
            "repo": "str",
            "role": "str",
            "short_name": "str",
            "sorry_count": "exact_int",
        })),
        "historical_unmerged_delta": "exact_int",
        "historical_ledger_tally": "exact_int",
        "lean_certificates": ("list", ("dict", {
            "axioms": "exact_int",
            "label": "str",
            "mutations_killed": "exact_int",
            "theorems": "exact_int",
        })),
    }),
    "04_b4c_6pt_klt_multiregge": _FIG_B4C_SUMMARY_SCHEMA,
    "pr103_anchors": FIG_ANCHOR_SCHEMA,
})

FIG_PR103_TOP_KEYS = frozenset(FIG_PR103_SCHEMA[1].keys())
FIG_PR107_TOP_KEYS = frozenset(FIG_PR107_SCHEMA[1].keys())
FIG_R2_TOP_KEYS = frozenset(FIG_R2_SCHEMA[1].keys())
FIG_R3_TOP_KEYS = frozenset(FIG_R3_SCHEMA[1].keys())
FIG_V4_TOP_KEYS = frozenset(FIG_V4_SCHEMA[1].keys())


def require_exact_int(value, label: str) -> int:
    require(type(value) is int, f"{label} must be exact int (not bool/float/Decimal)")
    return value


def require_exact_keys(mapping, allowed: frozenset[str], label: str) -> None:
    require(isinstance(mapping, dict), f"{label} must be a dict")
    for k in mapping:
        require(is_ascii_printable_key(k), f"L6-13/L6-14: {label} non-ASCII or non-printable key: {k!r}")
    actual = set(mapping.keys())
    extra = sorted(actual - allowed)
    missing = sorted(allowed - actual)
    require(not extra, f"{label} unexpected keys: {extra}")
    require(not missing, f"{label} missing required keys: {missing}")


def validate_schema_tree(value, spec, label: str) -> None:
    """Recursively enforce closed dict keys, printable ASCII keys, and strict exact-int/real/bool/str types."""
    if spec == "exact_int":
        require(type(value) is int, f"L6-09/L6-10: {label} must be exact int (got {type(value).__name__}: {value!r})")
    elif spec == "real":
        require(is_real_num(value), f"{label} must be finite real number (got {type(value).__name__}: {value!r})")
    elif spec == "bool":
        require(type(value) is bool, f"{label} must be bool (got {type(value).__name__}: {value!r})")
    elif spec == "str":
        require(type(value) is str, f"{label} must be str (got {type(value).__name__})")
    elif isinstance(spec, tuple):
        kind = spec[0]
        if kind == "list":
            require(type(value) is list, f"{label} must be list")
            elem_spec = spec[1]
            for idx, item in enumerate(value):
                validate_schema_tree(item, elem_spec, f"{label}[{idx}]")
        elif kind == "tuple":
            elem_specs = spec[1]
            require(type(value) is list and len(value) == len(elem_specs),
                    f"{label} must be list of length {len(elem_specs)}")
            for idx, (item, sub_spec) in enumerate(zip(value, elem_specs, strict=True)):
                validate_schema_tree(item, sub_spec, f"{label}[{idx}]")
        elif kind == "dict":
            fields = spec[1]
            require_exact_keys(value, frozenset(fields.keys()), label)
            for k, sub_spec in fields.items():
                validate_schema_tree(value[k], sub_spec, f"{label}.{k}")
        elif kind == "map":
            val_spec = spec[1]
            require(type(value) is dict, f"{label} must be dict")
            for k, v in value.items():
                require(is_ascii_printable_key(k), f"L6-13/L6-14: {label} non-ASCII or non-printable key: {k!r}")
                validate_schema_tree(v, val_spec, f"{label}[{k}]")
        else:
            raise ValueError(f"unsupported schema spec kind: {kind}")
    else:
        raise ValueError(f"unsupported schema spec: {spec!r}")


def strict_json_equal(a, b, label: str) -> None:
    """Recursive JSON equality preserving exact-int vs real vs bool separation and exact Decimal values."""
    if type(a) is bool or type(b) is bool:
        require(type(a) is bool and type(b) is bool and a == b, f"{label}: bool mismatch ({a!r} != {b!r})")
        return
    if type(a) is int or type(b) is int:
        require(type(a) is int and type(b) is int and a == b,
                f"{label}: exact-int mismatch ({type(a).__name__}:{a!r} != {type(b).__name__}:{b!r})")
        return
    if isinstance(a, (Decimal, float)) or isinstance(b, (Decimal, float)):
        da = to_decimal(a, label)
        db = to_decimal(b, label)
        require(da == db, f"{label}: exact decimal mismatch ({da!r} != {db!r})")
        return
    require(type(a) is type(b), f"{label}: type mismatch ({type(a).__name__} != {type(b).__name__})")
    if isinstance(a, dict):
        require_exact_keys(a, frozenset(b.keys()), label)
        for k in b:
            strict_json_equal(a[k], b[k], f"{label}.{k}")
    elif isinstance(a, list):
        require(len(a) == len(b), f"{label}: list length mismatch ({len(a)} != {len(b)})")
        for idx, (x, y) in enumerate(zip(a, b, strict=True)):
            strict_json_equal(x, y, f"{label}[{idx}]")
    else:
        require(a == b, f"{label}: value mismatch ({a!r} != {b!r})")


def require_nondegenerate_hex(value, length: int, label: str) -> str:
    pattern = HEX64_RE if length == 64 else HEX40_RE
    require(
        isinstance(value, str) and bool(pattern.fullmatch(value)) and len(set(value)) >= 4,
        f"{label} invalid or degenerate {length}-hex digest: {value!r}",
    )
    return value


def require_uuid(value, label: str) -> str:
    require(
        isinstance(value, str) and bool(UUID_RE.fullmatch(value)) and value != NIL_UUID,
        f"{label} invalid or nil UUID: {value!r}",
    )
    return value


def close(archived, fresh, label: str, *, rel: float = 2e-8, absolute: float = 0.0) -> None:
    require(is_real_num(archived) and is_real_num(fresh), label)
    fa = float(to_decimal(archived, label))
    fb = float(to_decimal(fresh, label))
    require(math.isfinite(fa) and math.isfinite(fb) and math.isclose(fa, fb, rel_tol=rel, abs_tol=absolute), label)


def hygiene(root: Path) -> None:
    forbidden = [bytes(codes) for codes in DESIGN["forbidden_byte_sequences"]]
    for path in sorted(Path(root).rglob("*")):
        require(not path.is_symlink(), f"symlink present: {path.name}")
        require(path.name != "__pycache__" and path.suffix.lower() != ".pyc", f"bytecode present: {path.name}")
        if path.is_file() and path.suffix.lower() not in {".png", ".pdf"}:
            raw = path.read_bytes().lower()
            require(not any(token in raw for token in forbidden), f"forbidden content in {path.name}")


def read_sources(repo: Path) -> dict:
    sources = {}
    for name, item in DESIGN["sources"].items():
        raw = subprocess.check_output(["git", "show", f"{item['commit']}:{item['path']}"], cwd=repo)
        require(digest(raw) == item["sha256"], f"pinned bytes: {name}")
        sources[name] = parse(raw)
    return sources


def read_pinned_blob(repo: Path, section: str, key: str) -> bytes:
    item = DESIGN[section][key]
    raw = subprocess.check_output(["git", "show", f"{item['commit']}:{item['path']}"], cwd=repo)
    require(digest(raw) == item["sha256"], f"pinned blob digest mismatch: {section}.{key}")
    return raw


def _lean_binary() -> str:
    env_bin = os.environ.get("LEAN_BIN")
    if env_bin and Path(env_bin).is_file():
        return env_bin
    for rel in (".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean", ".elan/bin/lean"):
        cand = Path.home() / rel
        if cand.is_file():
            return str(cand)
    found = shutil.which("lean")
    require(found is not None, "Lean 4.36.0 binary not found")
    return found


def _balanced_parens(expr: str) -> bool:
    depth = 0
    for ch in expr:
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
            if depth < 0:
                return False
    return depth == 0


def _resolve_repo_for_git(repo: Path | None) -> Path | None:
    cand = repo if repo is not None else HERE.parents[1]
    if (cand / ".git").exists():
        return cand
    probe = subprocess.run(
        ["git", "rev-parse", "--git-dir"],
        cwd=cand if cand.exists() else HERE,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    return cand if probe.returncode == 0 else None


def verify_gigalean_payload_v4(
    gigalean: dict,
    *,
    expected_roles: set[str] | None = None,
    allow_live_unlisted_advanced_head: bool = False,
) -> dict:
    """Strictly verify read-only GigaLean pins with recursive schemas and disclosure binding."""
    require(isinstance(gigalean, dict), "gigalean payload must be a dict")
    finite_tree(gigalean, no_null=True)

    if "schema_revision" in gigalean:
        validate_schema_tree(gigalean, GIGALEAN_TOP_V2_SCHEMA, "gigalean")
        schema_rev = gigalean["schema_revision"]
        require(schema_rev in (2, 3, 4), f"gigalean unsupported schema_revision: {schema_rev}")
    else:
        validate_schema_tree(gigalean, GIGALEAN_TOP_V1_SCHEMA, "gigalean")
        schema_rev = 1

    require(gigalean["schema"] == 5, "gigalean schema != 5")
    require(gigalean["endpoint"] == "https://api.gigalean.org/api/v1/decls", "gigalean endpoint mismatch")
    require(gigalean["mode"] == "read_only_get_only", "gigalean mode must be read_only_get_only")
    require(gigalean["vbm_writes_performed"] == 0, "gigalean VBM writes must be zero")

    stats = gigalean["corpus_stats"]
    require(bool(stats["checked_at_utc"].strip()), "gigalean checked_at_utc empty")
    for k in ("lean4_total_files", "total_formalized_papers", "total_repositories"):
        require(stats[k] > 0, f"nonpositive {k}")

    disc = gigalean["own_repo_index_disclosure"]
    require(disc["repo"] == "ricfulop/fuzzy-null-cone-gravity", "gigalean disclosure repo mismatch")
    target_base = require_nondegenerate_hex(disc["target_baseline_sha"], 40, "gigalean.disclosure.target_baseline_sha")
    expected_baseline = {
        1: DESIGN["prs"]["104"],
        2: DESIGN["prs"]["109"],
        3: DESIGN["prs"]["115"],
        4: DESIGN["baseline_commit"],
    }[schema_rev]
    require(
        target_base == expected_baseline,
        f"L6-28: own_repo_index_disclosure.target_baseline_sha={target_base} != pinned {expected_baseline}",
    )

    idx_heads = disc["indexed_head_sha"]
    require(len(idx_heads) >= 1 and len(idx_heads) == len(set(idx_heads)),
            "L6-27: gigalean indexed_head_sha missing or duplicated")
    allowed_own_heads = {
        h
        for p in DESIGN["gigalean_pins"]
        if p["repo"] == "ricfulop/fuzzy-null-cone-gravity"
        for h in (p["head_sha"], *p["allowed_advanced_head_shas"])
    }
    for s in idx_heads:
        require_nondegenerate_hex(s, 40, "gigalean.disclosure.indexed_head_sha")
        require(s in allowed_own_heads, f"L6-27: unapproved own_repo_index_disclosure.indexed_head_sha: {s}")
    byte_id_key = "all_four_files_byte_identical_to_baseline" if schema_rev >= 2 else "all_four_files_byte_identical_to_pr104"
    require(disc[byte_id_key] is True, "own-repo files must be byte-identical to baseline")

    records = gigalean["records"]
    require(len(records) > 0, "gigalean records missing")

    if expected_roles is not None:
        require(set(expected_roles) <= ALLOWED_GIGALEAN_ROLES, f"unknown expected_roles: {expected_roles}")
    pins = [
        pin for pin in DESIGN["gigalean_pins"]
        if expected_roles is None or pin["role"] in expected_roles
    ]
    require(len(records) == len(pins), f"gigalean record count mismatch: {len(records)} != {len(pins)}")

    by_key = {}
    for row in records:
        key = (row["repo"], row["path"])
        require(key not in by_key, f"duplicate gigalean record key: {key}")
        by_key[key] = row

    total_decls = 0
    exact_heads = 0
    advanced_heads = 0
    own_record_heads: set[str] = set()
    for pin in pins:
        key = (pin["repo"], pin["path"])
        require(key in by_key, f"missing gigalean pin: {key}")
        row = by_key[key]

        role = row["role"]
        require(role in ALLOWED_GIGALEAN_ROLES, f"L11: disallowed gigalean role {role!r} for {pin['path']}")
        require(role == pin["role"], f"L11: gigalean role mismatch for {pin['path']}: {role!r} != {pin['role']!r}")

        sha = require_nondegenerate_hex(row["sha"], 40, f"gigalean sha for {pin['path']}")
        expected_url = f"https://github.com/{pin['repo']}/blob/{sha}/{pin['path']}"
        require(row["url"] == expected_url, f"gigalean url mismatch for {pin['path']}")

        if pin["repo"] == "ricfulop/fuzzy-null-cone-gravity":
            own_record_heads.add(sha)
            expected_blob_status = "byte_identical_to_baseline" if schema_rev >= 2 else "byte_identical_to_pr104"
            require(row["own_blob_status"] == expected_blob_status,
                    f"gigalean own_blob_status mismatch for {pin['path']}")
        else:
            require(row["own_blob_status"] == "external_repo", f"gigalean own_blob_status mismatch for {pin['path']}")

        if schema_rev >= 2:
            pinned_sha = require_nondegenerate_hex(
                row["pinned_head_sha"], 40, f"gigalean pinned_head_sha for {pin['path']}"
            )
            require(pinned_sha == pin["head_sha"], f"gigalean pinned_head_sha anchor mismatch for {pin['path']}")
            status = row["head_status"]
            require(status in ALLOWED_HEAD_STATUSES, f"invalid gigalean head_status {status!r} for {pin['path']}")
            if status == "exact":
                require(sha == pin["head_sha"], f"G02e: head_status='exact' but sha != pinned for {pin['path']}")
                exact_heads += 1
            else:
                require(sha != pin["head_sha"],
                        f"head_status='advanced_signature_preserved' but sha == pinned for {pin['path']}")
                if not allow_live_unlisted_advanced_head:
                    require(
                        sha in pin["allowed_advanced_head_shas"],
                        f"G02e: unapproved advanced head_sha {sha} for {pin['path']}",
                    )
                advanced_heads += 1
        else:
            require(sha == pin["head_sha"], f"G02e: gigalean head_sha mismatch for {pin['path']}")
            exact_heads += 1

        require(row["module"] == pin["module"], f"gigalean module mismatch for {pin['path']}")
        require(row["sorry_count"] == 0, f"gigalean nonzero sorry_count for {pin['path']}")
        require(row["axiom_count"] == 0, f"gigalean nonzero axiom_count for {pin['path']}")
        require(len(row["custom_axioms"]) == 0, f"gigalean custom axioms for {pin['path']}")

        decls = row["declarations"]
        decl_count = row["declaration_count"]
        require(len(decls) > 0, f"L10: empty declarations for {pin['path']}")
        require(
            decl_count > 0 and decl_count == len(decls) == pin["declaration_count"],
            f"L10: gigalean declaration_count mismatch for {pin['path']}: "
            f"field={decl_count}, len={len(decls)}, pinned={pin['declaration_count']}",
        )

        normalized = []
        for d_idx, d in enumerate(decls):
            name = d["name"]
            kind = d["kind"]
            sig_sha = require_nondegenerate_hex(
                d["signature_sha256"], 64, f"signature_sha256[{d_idx}] in {pin['path']}"
            )
            require(bool(name.strip()), f"empty declaration name in {pin['path']}")
            require(bool(kind.strip()), f"empty declaration kind in {pin['path']}")
            require(kind != "axiom", f"axiom declaration present in {pin['path']}: {name}")
            normalized.append({"kind": kind, "name": name, "signature_sha256": sig_sha})

        actual_decls_sha = digest(canonical(normalized))
        require(actual_decls_sha == pin["declarations_sha256"],
                f"gigalean declarations_sha256 mismatch for {pin['path']}")
        stored_decls_sha = require_nondegenerate_hex(
            row["declarations_sha256"], 64, f"stored declarations_sha256 for {pin['path']}"
        )
        require(stored_decls_sha == pin["declarations_sha256"],
                f"gigalean stored declarations_sha256 mismatch for {pin['path']}")

        expected_thms = [d["name"] for d in normalized if d["kind"] in ("lemma", "theorem")]
        require(row["theorem_names"] == expected_thms, f"gigalean theorem_names mismatch for {pin['path']}")
        require(len(expected_thms) == pin["theorem_count"], f"gigalean theorem_count mismatch for {pin['path']}")
        total_decls += len(normalized)

    if own_record_heads:
        expected_own_heads = sorted(own_record_heads)
        require(
            idx_heads == expected_own_heads,
            f"L6-27: own_repo_index_disclosure.indexed_head_sha={idx_heads} != own-repo records {expected_own_heads}",
        )

    if schema_rev >= 2:
        hs = gigalean["head_drift_summary"]
        require(hs["exact_head_count"] == exact_heads, "head_drift_summary exact_head_count mismatch")
        require(hs["advanced_signature_preserved_count"] == advanced_heads,
                "head_drift_summary advanced_signature_preserved_count mismatch")
        require(hs["total_pins"] == len(pins), "head_drift_summary total_pins mismatch")
        require(exact_heads + advanced_heads == len(pins), "head status counts do not sum to total_pins")
        require(bool(hs["policy"].strip()), "head_drift_summary policy empty")

    return {
        "verified_records": len(pins),
        "total_declarations": total_decls,
        "entropy_pins": sum(1 for p in pins if p["role"] == "b4b_entropy_pin"),
        "pr103_pins": sum(1 for p in pins if p["role"] == "pr103_pin"),
        "exact_head_count": exact_heads,
        "advanced_signature_preserved_count": advanced_heads,
        "vbm_writes_performed": 0,
    }


def verify_b4_sources_v5_v4(
    *,
    b4a: dict | None = None,
    b4b: dict | None = None,
    b4c: dict | None = None,
) -> str | None:
    """Pin supplied b4a/b4b/b4c payloads strictly to Git-committed PR #107 or PR #109 semantic digests."""
    anchors = DESIGN["b4_pinned_anchors"]
    detected: str | None = None
    for label, payload, key in (
        ("b4a", b4a, "b4a_semantic_sha256"),
        ("b4b", b4b, "b4b_semantic_sha256"),
        ("b4c", b4c, "b4c_semantic_sha256"),
    ):
        if payload is None:
            continue
        require(isinstance(payload, dict), f"L6-35/L6-36/L6-38: {label} must be a dict")
        finite_tree(payload, no_null=True)
        actual_sha = digest(canonical(payload))
        matched = [fam for fam in ("pr107", "pr109") if actual_sha == anchors[fam][key]]
        require(
            len(matched) == 1,
            f"L6-35/L6-36/L6-38: supplied {label} semantic_sha256={actual_sha} does not match pinned PR #107 or PR #109 Git blob",
        )
        fam = matched[0]
        if detected is None:
            detected = fam
        else:
            require(fam == detected, f"L6-35/L6-36/L6-38: mixed B4 source families ({detected} vs {fam})")
    return detected


def verify_rank_v5(evidence: dict, fresh_rank: dict | None) -> None:
    tol = DESIGN["tolerances"]
    fixed_tol = float(tol["vl_fixed_mass_rel"])
    rge_tol = float(tol["rge_mass_rel"])
    coupled_tol = float(tol["vl_coupled_rge_rel"])

    decay = evidence["rge"]["decay"]
    mix = float(to_decimal(evidence["parameters"]["y_mix"], "y_mix"))
    close(decay["y_mix"], mix, "VL mixing", rel=fixed_tol)

    for species in ("q", "d"):
        singular = [float(to_decimal(s, "VL singular")) for s in decay[species + "_singular_values"]]
        require(len(singular) == 2 and all(s > 0 for s in singular), "VL rank")
        widths = [float(to_decimal(w, "VL width")) for w in decay[species + "_width_matrix_eigenvalues_GeV"]]
        require(len(widths) == 2 and all(w > 0 for w in widths), "VL widths")
        fixed_mass = float(to_decimal(decay[f"fixed_M_{species.upper()}_GeV"], "fixed_M"))
        denom = 32.0 * math.pi if species == "q" else 16.0 * math.pi

        for s, width in zip(singular, widths, strict=True):
            close(s, abs(mix), "VL singular values vs texture", rel=fixed_tol)
            close(width, fixed_mass * s * s / denom, "VL widths vs singular values", rel=fixed_tol)

        close(decay[f"tau_{species.upper()}_s"], 6.582119569e-25 / min(widths), "VL lifetime", rel=fixed_tol)
        require(require_exact_int(decay[f"n_stable_{species.upper()}"], "n_stable") == 0, "VL stable state")

        if fresh_rank is not None:
            fresh_widths = [float(to_decimal(w, "fresh VL width")) for w in fresh_rank[species + "_width_matrix_eigenvalues_GeV"]]
            require(len(fresh_widths) == 2 and all(w > 0 for w in fresh_widths), "fresh VL widths")
            mass_key = f"coupled_M_{species.upper()}_GeV"
            if mass_key in fresh_rank:
                coupled_mass = float(to_decimal(fresh_rank[mass_key], mass_key))
                close(fixed_mass, coupled_mass, f"coupled RGE {mass_key} tolerance", rel=rge_tol)
                for s, arch_w, fr_w in zip(singular, widths, fresh_widths, strict=True):
                    close(fr_w, coupled_mass * s * s / denom,
                          f"coupled VL width formula consistency ({species})", rel=fixed_tol)
                    close(arch_w, fr_w, f"coupled VL width RGE envelope ({species})", rel=coupled_tol)
            else:
                for arch_w, fr_w in zip(widths, fresh_widths, strict=True):
                    close(arch_w, fr_w, "VL fixed-mass width replay", rel=fixed_tol)


def verify_reheat_v5(evidence: dict, fresh_reheat: dict | None) -> None:
    rh = evidence["cosmology"]["reheating"]
    quad = rh["quadrature_verification"]
    for key, ceiling in DESIGN["quadrature_errors"].items():
        qval = to_decimal(quad[key], f"quadrature.{key}")
        require(Decimal("0") < qval <= to_decimal(ceiling, key), f"quadrature error: {key}")
        if fresh_reheat is not None:
            close(quad[key], fresh_reheat["quadrature"][key], f"quadrature replay: {key}",
                  rel=0.05, absolute=5e-14)

    stress = rh["tfrag_2to2_sensitivity"]
    rows = stress["rows"]
    control = stress["no_2to2_control"]
    expected = set(product(
        (Decimal("0.25"), Decimal("0.5"), Decimal("1.0"), Decimal("2.0")),
        ("none", "sqrt_one_minus_mH_over_ES_squared", "one_minus_mH_over_ES_squared"),
        ("bose", "maxwell_boltzmann"),
    ))
    actual = {(to_decimal(r["rate_normalization"]), r["phase_space"], r["statistics"]) for r in rows}
    require(len(rows) == 24 and actual == expected, "T_frag stress grid")
    m_phi = float(to_decimal(evidence["parameters"]["M_Phi1"], "M_Phi1"))
    t_frag_base = float(to_decimal(rh["T_frag_GeV"], "T_frag_GeV"))
    for row in (*rows, control):
        tf = float(to_decimal(row["T_frag_GeV"], "row.T_frag_GeV"))
        require(row["solved"] is True and tf > m_phi, "T_frag thermal floor")
        close(row["T_over_MPhi1"], tf / m_phi, "T_frag ratio")
        if row is not control:
            close(row["rel_to_baseline"], tf / t_frag_base - 1.0, "T_frag baseline ratio")
    temps = [float(to_decimal(row["T_frag_GeV"], "T_frag")) for row in (*rows, control)]
    for key, exp_val in (
        ("T_frag_min_GeV", min(temps)),
        ("T_frag_max_GeV", max(temps)),
        ("T_frag_over_MPhi1_min", min(temps) / m_phi),
        ("rel_spread", max(temps) / min(temps) - 1.0),
    ):
        close(stress[key], exp_val, "T_frag " + key)

    if fresh_reheat is not None:
        for row, replay in zip((*rows, control), fresh_reheat["stress"], strict=True):
            for key in ("T_frag_GeV", "T_max_GeV"):
                close(row[key], replay[key], "T_frag solver replay", rel=1e-6)
            if row is not control:
                close(row["G_22_eq_GeV"], replay["G_22_eq_GeV"], "T_frag scattering replay",
                      rel=1e-5, absolute=1e-10)

    wall = evidence["cosmology"]["wall"]
    t_ann = max(float(to_decimal(wall["T_ann"])), float(to_decimal(wall["physical_gstar"]["T_ann_GeV"])))
    tc = float(to_decimal(wall["T_c_unbiased"]))
    close(tc, rh["T_c_Z2_GeV"], "wall T_c cross-bind")
    for key, bath in (("coherent", float(to_decimal(rh["T_reh_GeV"]))), ("fragmented", t_frag_base)):
        row = wall["histories"][key]
        t_form = tc if bath > tc else float(to_decimal(rh["fragmented_switch_point"]["T_GeV"]))
        close(row["T_form_GeV"], t_form, "wall T_form")
        close(row["T_form_over_T_ann"], t_form / t_ann, "wall T_form/T_ann")
        require(row["forms_before_annihilation"] is True and t_form > t_ann, "wall ordering")
    if fresh_reheat is not None:
        wall_replay = fresh_reheat["wall"]
        for key in ("T_c_unbiased", "T_ann"):
            close(wall[key], wall_replay[key], "wall solver replay")
        close(wall["physical_gstar"]["T_ann_GeV"], wall_replay["physical_gstar"]["T_ann_GeV"],
              "wall physical T_ann replay")
        for key in wall["histories"]:
            close(wall["histories"][key]["T_form_GeV"], wall_replay["histories"][key]["T_form_GeV"],
                  "wall formation replay")


def verify_kinetics_v5(evidence: dict, fresh_kinetics: dict | None) -> None:
    kinetics = evidence["kinetics"]
    names = [
        f"{history}_{initial}_Phi1"
        for history in ("coherent", "fragmented")
        for initial in ("empty", "equilibrium")
    ]
    phase = kinetics["canonical_sin_delta"]
    for name in names:
        close(kinetics[name]["sin_delta"], phase, "shared solver phase")
    etas = [float(to_decimal(kinetics[name]["Radau"]["eta_B"])) for name in names]
    spread = 2.0 * (max(etas) - min(etas)) / (max(etas) + min(etas))
    close(kinetics["four_way_relative_spread"], spread, "four-history spread", rel=0.0, absolute=1e-12)
    if fresh_kinetics is not None:
        close(kinetics["four_way_relative_spread"], fresh_kinetics["four_way_relative_spread"],
              "four-history fresh unit-phase spread", rel=0.0, absolute=1e-11)


def verify_horizon_v5(packet: dict, ledger: dict, transport: bytes) -> None:
    expected = DESIGN["horizon_transport"]
    lines = transport.splitlines()
    require(len(lines) >= 3 and lines[0].startswith(b"R3_ADMITTED ") and lines[-1].startswith(b"R3_LEDGER "),
            "Horizon transport framing")
    start, end = (parse(line.split(b" ", 1)[1]) for line in (lines[0], lines[-1]))
    for key in ("runId", "commit", "runner_exp_ref"):
        require(start[key] == end[key] == ledger[key] == expected[key], f"Horizon Spark identity {key}")
    require(ledger["expId"] == expected["expId"], "Horizon Spark experiment identity")

    chunks = []
    for index, line in enumerate(lines[1:-1]):
        marker, ordinal, chunk = line.split(b" ", 2)
        require(marker == b"R3_DATA" and ordinal == str(index).encode(), "Horizon chunk order")
        chunks.append(chunk)
    raw = zlib.decompress(b64decode(b"".join(chunks), validate=True))
    require(
        len(chunks) == ledger["chunks"] == end["chunks"]
        and len(raw) == ledger["bytes"] == end["bytes"]
        and digest(raw) == ledger["sha256"] == end["sha256"]
        and digest(transport) == ledger["transport_sha256"],
        "Horizon chunk ledger",
    )
    require(canonical(parse(raw)) == canonical(packet), "Horizon transport payload")

    rot_rows = packet["h1"]["rotation"]
    require(len(rot_rows) == 15, "Horizon H1 15 area rungs")
    for row in rot_rows:
        x_val = math.pi / (row["A"] // 4 + 2)
        expected_closed = 2.0 * (math.cosh(x_val) - math.cos(x_val))
        closed = float(to_decimal(row["closed_form_defect"]))
        comm = float(to_decimal(row["comm_defect"]))
        adapt = float(to_decimal(row["adapted_intertwiner_defect"]))
        close(closed, expected_closed, "Horizon H1 closed_form_defect analytic", rel=1e-4)
        ratio_comm = comm / closed
        ratio_adapt = adapt / comm
        require(0.20 < ratio_comm < 0.25, "Horizon H1 comm/closed_form physical ratio")
        require(0.70 < ratio_adapt < 0.72, "Horizon H1 adapted/comm 1/sqrt(2) ratio")

    block = packet["h2"]["four"]["fixed"][0]["blocks"][2]
    matrix = [[Fraction(entry) for entry in row] for row in block["exact"]]
    a, b = matrix[0]
    c, d = matrix[1]
    require(b == c and b != 0, "Horizon KLT n=1 J=3 off-diagonal nonzero symmetry")
    det = a * d - b * c
    scaled_det = float(det) * math.prod(float(to_decimal(scale)) ** 2 for scale in block["scale"])
    require(
        math.isclose(scaled_det, 1.0 / 72.0, rel_tol=1e-14)
        and packet["h2"]["four"]["klt_det_n1_J3"] == [1, 72],
        "Horizon KLT determinant",
    )

    regge_rows = packet["h2"]["regge"]["rows"]
    require(len(regge_rows) == 24, "Horizon Regge 24 production rows")
    for row in regge_rows:
        slopes = row["local_slopes"]
        require(
            len(slopes) > 0 and all(Decimal("0") < to_decimal(s) < Decimal("2") for s in slopes),
            "Horizon Regge interior slope bounds",
        )

    h3_wilson = packet["h3"]["wilson"]["values"]
    require(0.5 < float(h3_wilson["c_R2F2"]) < 0.6, "Horizon H3 Wilson c_R2F2 physical value")
    h3_rungs = packet["h3"]["gate"]["rungs"]
    require(len(h3_rungs) >= 3, "Horizon H3 gate rungs")
    for rung in h3_rungs[:3]:
        for unit in rung["units"].values():
            require(
                unit["status"] == "ADMISSIBLE"
                and to_decimal(unit["min_margin"]) > Decimal("0")
                and len(unit.get("failed_bounds", [])) == 0,
                "Horizon H3 in-scope rung admission",
            )


def verify_sources_physical(sources: dict, transport: bytes) -> None:
    evidence = sources["desert"]
    old_card = sources["desert_card"]
    rge = evidence["rge"]
    eft = evidence["eft"]
    species = old_card["uv_spectrum"]
    w48 = float(to_decimal(species["Lambda_sp_W48"]))

    def rge_ok(row):
        return (
            1.11e16 < float(to_decimal(row["M_U"])) < w48
            and to_decimal(row["min_lambda_H"]) > Decimal("0")
            and to_decimal(row["min_unit_sphere_V4_lower_bound"]) > Decimal("0")
            and float(to_decimal(row["max_yukawa_squared"])) < 4.0 * math.pi
        )

    for sigma, total in (("2", 125), ("3", 343)):
        rows = sources["desert_boxes"][sigma]
        require(len(rows) == total and all(rge_ok(r) for r in rows), f"Desert {sigma}-sigma RGE box closure")
    controls = rge["controls"]["degenerate_rQD1_cube"]
    require(
        len(controls) == 27 and all(r["r_QD"] == 1 and float(to_decimal(r["M_U"])) < 1.11e16 for r in controls),
        "Desert degenerate r_QD=1 control",
    )
    require(
        eft["bounds_sha256"] == sources["horizon"]["h3"]["gate"]["bounds_sha256"]
        == sources["cinf_eft"]["sha256"] == DESIGN["amd_bounds_sha256"],
        "shared AMD-01 bounds SHA",
    )
    require(to_decimal(eft["c_hh"]) == Decimal("0") and to_decimal(eft["c_R2"]) == Decimal("0"),
            "Desert protected Wilson channels")
    require(
        len(eft["live_scores"]) + len(eft["live_scores_2x"]) == 72
        and all(r["status"] == "ADMISSIBLE" for r in eft["live_scores"] + eft["live_scores_2x"])
        and len(eft["controls"]) == 8
        and all(r["status"] in ("EXCLUDED", "INVALID") for r in eft["controls"]),
        "Desert AMD-01 live scores and controls",
    )
    verify_horizon_v5(sources["horizon"], sources["horizon_ledger"], transport)


def verify_card_v5_v4(
    sources: dict,
    card: dict,
    fresh: dict | None = None,
    *,
    gigalean: dict | None = None,
    gigalean_bytes: bytes | None = None,
    gigalean_summary: dict | None = None,
) -> None:
    """Strictly verify Schema v4 / v5 v1..v4 card with MANDATORY GigaLean pin ledger raw-byte cross-binding.

    Closes L7-16 & L7-17 (rejects None/missing gigalean or gigalean_bytes or altered card pins_file_sha256).
    """
    require(isinstance(card, dict), "card must be a dict")
    finite_tree(card, no_null=True)

    schema_num = require_exact_int(card.get("schema"), "card.schema")
    if schema_num == 4:
        validate_schema_tree(card, CARD_V4_SCHEMA, "card")
        card_mode = "v4"
    elif schema_num == 5 and "schema_revision" in card:
        rev = require_exact_int(card["schema_revision"], "card.schema_revision")
        if rev == 2:
            validate_schema_tree(card, CARD_V5_V2_SCHEMA, "card")
            card_mode = "v5_r2"
        elif rev == 3:
            validate_schema_tree(card, CARD_V5_V3_SCHEMA, "card")
            card_mode = "v5_r3"
        elif rev == 4:
            validate_schema_tree(card, CARD_V5_V4_SCHEMA, "card")
            card_mode = "v5_v4"
        else:
            raise ValueError(f"unsupported card schema_revision: {rev}")
    elif schema_num == 5:
        validate_schema_tree(card, CARD_V5_V1_SCHEMA, "card")
        card_mode = "v5_v1"
    else:
        raise ValueError(f"unsupported card schema: {schema_num}")

    r5 = sources["desert"]
    r5_card = sources["desert_card"]
    horizon = sources["horizon"]
    h1, h2, _h3, scale = (horizon[k] for k in ("h1", "h2", "h3", "scale"))
    species = r5_card["uv_spectrum"]
    w48 = float(to_decimal(species["Lambda_sp_W48"]))
    cinf = float(to_decimal(species["Lambda_sp_Cinf"]))

    strict_json_equal(card["canonical_parameters"], r5["parameters"], "L6-09: card.canonical_parameters")
    require(card["parameter_sha256"] == r5["parameter_sha256"], "parameter_sha256 mismatch")
    strict_json_equal(card["uv_spectrum"], species, "card.uv_spectrum")
    require(card["model"] == r5_card["model"] and card["model_type"] == "pure Dirac", "model identity mismatch")

    regs = card["regulators"]
    require(
        regs["Paper I"] != regs["Paper II"]
        and regs["RG k"] != regs["cavity k(A)"]
        and "no regulator identification" in regs["relation"],
        "regulator separation violated",
    )

    q = card["quarantine"]
    moon = sources["moonshot"]
    w4 = moon["mechanisms"]["w4"]["traps_fired"]
    strict_json_equal(q["moonshot"], moon["labels"], "G01: card.quarantine.moonshot")
    require(q["moonshot"]["w1"] == "OBSTRUCTED" and q["moonshot"]["w2"] == "OBSTRUCTED", "G01: moonshot quarantine")
    strict_json_equal(q["W4_structural_walls"], w4, "G01: card.quarantine.W4_structural_walls")
    require(
        all(q["W4_structural_walls"][k] is True for k in ("graviton_loop", "eternal_inflation", "non_circularity")),
        "G01: W4 structural walls quarantine",
    )
    close(q["Theorem_A_finite_shell_UV_edge"], h1["theorem_a"]["uv_edge_norm_high"],
          "G01: Theorem A finite-shell UV edge")
    require(to_decimal(q["Theorem_A_finite_shell_UV_edge"]) > Decimal("193.0"), "G01: Theorem A UV edge floor")

    prov = card["provenance"]
    if card_mode == "v4":
        required_prs = frozenset({"86", "88", "90", "96", "98", "100", "101"})
    elif card_mode == "v5_v1":
        required_prs = frozenset({"83", "86", "88", "90", "96", "98", "100", "101", "102", "103", "104"})
    elif card_mode == "v5_r2":
        required_prs = frozenset({"83", "86", "88", "90", "96", "98", "100", "101", "102", "103", "104", "107", "109"})
    elif card_mode == "v5_r3":
        required_prs = frozenset({"83", "86", "88", "90", "96", "98", "100", "101", "102", "103", "104", "107", "109", "113", "115"})
    else:
        required_prs = frozenset(DESIGN["prs"].keys())
    require_exact_keys(prov, required_prs, "G06: card.provenance")
    for pr_key, entry in prov.items():
        require_nondegenerate_hex(entry["commit"], 40, f"G06: provenance commit {pr_key}")
        require(entry["commit"] == DESIGN["prs"][pr_key], f"G06: provenance commit mismatch for PR {pr_key}")
        require(entry["pr"] == int(pr_key), f"G06: provenance PR int mismatch for {pr_key}")

    cal = card["calibration"]
    close(cal["MP_GeV"], MP_GEV, "G07: MP_GeV")
    require(cal["SM48_W"] == 292 and cal["unified_W"] == 411, "G07: species counts")
    close(cal["W48_W411_GeV"], w48, "G07: W48_W411_GeV")
    close(cal["Cinf_W411_GeV"], cinf, "G07: Cinf_W411_GeV")
    close(cal["W48_W292_GeV"], w48 * math.sqrt(411.0 / 292.0), "G07: W48_W292 scaling")
    close(cal["Cinf_W292_GeV"], cinf * math.sqrt(411.0 / 292.0), "G07: Cinf_W292 scaling")

    pillars = card["pillars"]
    p1 = pillars["1_INV1"]
    require(
        p1["delta_B_nonzero_overlaps"] == 0
        and p1["m_beta_beta"] == 0
        and p1["exact_proton"]["Weyl_components"] == 48
        and p1["exact_proton"]["tensor_count"] == 4608,
        "Pillar 1 INV1 check",
    )

    p2 = pillars["2_Horizon_Page"]
    count = next(row for row in h1["counting"] if row["W"] == 411)
    require(
        p2["W"] == 411
        and p2["inherited_A_min_ellP2"] == 1163623
        and p2["first_counting_area_ellP2"] == 2**21
        and p2["rotated_Page_signal_count"] == 128
        and Decimal("1e-6") < to_decimal(p2["min_rotated_Page_signal"]) <= Decimal("2.0"),
        "Pillar 2 Horizon/Page check",
    )
    close(p2["recalibrated_W48_A_min_ellP2"], scale["A_min"]["411"], "Pillar 2 A_min")
    close(p2["c_log"], count["c_log"], "Pillar 2 c_log")

    p3 = pillars["3_Scattering"]
    require(to_decimal(p3["c_hh"]) == Decimal("0") and to_decimal(p3["c_R2"]) == Decimal("0"),
            "G08: protected c_hh / c_R2 must be zero")
    require(p3["KLT_det"] == "1/72" and p3["exact_PSD_blocks"] == 50, "Pillar 3 KLT block/det")
    require(p3["Cinf_4pt_partial_wave_entries"] == 72846 and p3["Cinf_4pt_resolved_linear_negatives"] == 0,
            "Pillar 3 Cinf 4pt")
    require(p3["AMD01_bounds_sha256"] == DESIGN["amd_bounds_sha256"], "Pillar 3 AMD-01 bounds SHA")
    primary_regge = max(max(to_decimal(s) for s in r["local_slopes"]) for r in h2["regge"]["rows"])
    audit_regge_max = max(max(to_decimal(s) for s in r["slopes"]) for r in sources["horizon_audit_regge"]["rows"])
    regge_ceil = to_decimal(DESIGN["tolerances"]["regge_ceiling"])
    close(p3["double_Regge_max_local_slope"], primary_regge, "Pillar 3 primary Regge slope")
    require(Decimal("0") < to_decimal(p3["double_Regge_max_local_slope"]) < regge_ceil,
            "Pillar 3 primary Regge two-sided bounds")
    if schema_num >= 5:
        close(p3["double_Regge_max_local_slope_primary"], primary_regge, "Amendment 5 primary Regge slope")
        close(p3["double_Regge_max_local_slope_audit"], audit_regge_max, "Amendment 5 audit Regge slope")
        require(Decimal("0") < to_decimal(p3["double_Regge_max_local_slope_audit"]) < regge_ceil,
                "Amendment 5 audit Regge two-sided bounds")

    p4 = pillars["4_Eikonal_3PM"]
    trans = sources["cinf_delay"]["transplanckian_sub_ceiling"]
    eik_audit = sources["eikonal_audit"]["p2"]
    box = eik_audit["box"]
    variants = eik_audit["regulator"]["variants"]
    close(p4["registered_energy_max_over_MP"], trans["energy_max"], "G03: energy_max")
    close(p4["registered_positive_delay_over_MP_inverse"], trans["min_delay_minus_fd_error"], "G03: pos delay")
    close(p4["A3"]["subtracted_box_anchor_delay_upper"], box["w48_anchor_min_delay_iter_sub_plus_err"], "G03: A3")
    require(to_decimal(p4["A3"]["subtracted_box_anchor_delay_upper"]) < Decimal("0"), "G03: A3 sign")
    close(p4["A4"]["box_remainder_over_2PM_max_relative"], box["remainder_vs_2pm_rel_max"], "G03: A4")
    require(to_decimal(p4["A4"]["box_remainder_over_2PM_max_relative"]) > Decimal("0.5"), "G03: A4 lower bound")
    close(p4["A5"]["scaled_absorptive_remainder_max"], box["im_remainder_scaled_max"], "G03: A5")
    require(to_decimal(p4["A5"]["scaled_absorptive_remainder_max"]) > Decimal("1e-9"), "G03: A5 lower bound")
    close(p4["A7"]["negative_without_universal_Shapiro"], variants["nonuniversal"]["min_delay_plus_err"], "G03: A7 nonuniv")
    close(p4["A7"]["negative_for_IR_variant"], variants["ir_mu2_1e-4"]["min_delay_plus_err"], "G03: A7 IR")
    require(
        to_decimal(p4["A7"]["negative_without_universal_Shapiro"]) < Decimal("0")
        and to_decimal(p4["A7"]["negative_for_IR_variant"]) < Decimal("0"),
        "G03: A7 signs",
    )

    horizons = {float(a): float(to_decimal(row["root_gev_250"])) for a, row in sources["e1"]["species"]["horizons"].items()}
    horizons.update({
        float(to_decimal(row["result"]["alpha"])): float(to_decimal(row["result"]["roots"][-1]["root"]))
        for row in sources["species_roots"]["rows"]
    })
    expected_last_alpha, expected_last_m = sorted(horizons.items())[-1]
    a13_root = p4["A13"]["root_at_1000p5"]
    close(a13_root["alpha"], expected_last_alpha, "G03: A13 alpha")
    close(a13_root["mass_GeV"], expected_last_m, "G03: A13 mass_GeV")
    close(a13_root["mass_over_MP"], expected_last_m / MP_GEV, "G03: A13 mass_over_MP")
    require(len(p4["W292_finite_horizon_roots"]) == len(horizons) == 11, "G03: W292 root count")

    p5 = pillars["5_Desert_Cosmo"]
    strict_json_equal(p5["grids"]["2"], {"passes": 125, "total": 125}, "Pillar 5 grid 2")
    strict_json_equal(p5["grids"]["3"], {"passes": 343, "total": 343}, "Pillar 5 grid 3")
    strict_json_equal(p5["degenerate"], {"passes": 0, "total": 27}, "Pillar 5 degenerate")
    require(
        p5["rank2_VL_n_stable"] == 0 and p5["AMD01_admitted"] == 72 and p5["AMD01_negative_rejected"] == 8,
        "Pillar 5 Desert/Cosmo counts",
    )
    close(p5["M_U_GeV"], r5["rge"]["M_U"], "Pillar 5 M_U_GeV")

    p6 = pillars["6_Coupled_Audit"]
    off = sources["audit_kinetics"]["RIS_crossed_CP_normalized"]
    inf = sources["audit_inflation"]["baseline"]
    sp = sources["audit_spurion"]
    require(p6["repair_sets"] == ["F0", "F1", "F2", "F3", "F123"], "Pillar 6 repair sets")
    close(p6["CP_normalized_off_shell_Phi2"]["sin_delta"], off["sin_delta_fit"], "Pillar 6 sin_delta")
    close(p6["CP_normalized_off_shell_Phi2"]["Delta_N_eff_FD"], off["three_gen"]["Delta_N_eff_FD"],
          "Pillar 6 Delta_N_eff")
    for k in ("n_s", "r", "A_s"):
        close(p6["covariant_two_field_inflation"][k], inf[k], f"Pillar 6 inflation {k}")
    close(p6["spurion_relative_M_U_shift"], sp["relative_shifts"]["M_U"], "Pillar 6 spurion shift")

    srs = card["spark_replay_summary"]
    require(srs["points"] == 18 and srs["AMD01_total"] == 98 and srs["horizon_roots"] == 11,
            "G04: spark_replay_summary counts")
    require(sorted(srs["stages"]) == ["amd", "desert", "horizon", "offshell", "reheating", "species"],
            "G04: spark_replay_summary stages")
    require(srs["no_2to2_LSODA_fallback_calls"] == 6,
            "G05: PR #103 no_2to2_LSODA_fallback_calls must equal 6")
    if fresh is not None and "reheat" in fresh and "no_2to2_LSODA_fallback_calls" in fresh["reheat"]:
        require(
            require_exact_int(fresh["reheat"]["no_2to2_LSODA_fallback_calls"], "G05: fresh fallback") == 6,
            "G05: fresh vs card no_2to2_LSODA_fallback_calls mismatch",
        )

    if schema_num >= 5:
        attr = card["lsoda_attribution"]
        require(attr["no_2to2_fortran_lsoda_warnings"] == 0, "Amendment 3: no_2to2 must emit 0 Fortran lines")
        require(attr["kinetic_fortran_lsoda_warnings"] == 8, "Amendment 3: kinetic.py emits 8 Fortran lines")
        expected_x0 = math.log(
            float(to_decimal(r5["parameters"]["M_Phi1"]))
            / float(to_decimal(r5["cosmology"]["reheating"]["T_frag_GeV"]))
        )
        close(attr["kinetic_x0_frag_ln_z"], expected_x0, "Amendment 3: kinetic x0", rel=1e-4)
        require(
            Decimal("0") < to_decimal(attr["five_solver_max_rel_spread"]) <= to_decimal(DESIGN["tolerances"]["no2to2_5solver_spread_rel"]),
            "Amendment 3: 5-solver spread",
        )

        # L7-16 & L7-17: GigaLean pin ledger raw bytes AND parsed JSON are STRICTLY MANDATORY for Schema v5
        gsum = card["gigalean_v5_summary"]
        require_nondegenerate_hex(gsum["pins_file_sha256"], 64, "L7-17: card.gigalean_v5_summary.pins_file_sha256")
        require(gsum["mode"] == "read_only_get_only" and gsum["vbm_writes_performed"] == 0,
                "card.gigalean_v5_summary read-only policy violated")
        require(gsum["all_zero_sorry"] is True and gsum["all_zero_axiom"] is True,
                "card.gigalean_v5_summary zero sorry/axiom violated")
        require(gigalean is not None, "L7-16: parsed GigaLean pin ledger is strictly mandatory for Schema v5")
        require(
            isinstance(gigalean_bytes, (bytes, bytearray)) and len(gigalean_bytes) > 0,
            "L7-16/L7-17: raw GigaLean pin ledger bytes are strictly mandatory for Schema v5",
        )
        require(gigalean_summary is not None, "L7-16: verified GigaLean summary is strictly mandatory for Schema v5")
        strict_json_equal(parse(bytes(gigalean_bytes)), gigalean, "L7-16/L7-17: gigalean_bytes vs gigalean dict")
        expected_pins_sha = digest(bytes(gigalean_bytes))
        require(
            gsum["pins_file_sha256"] == expected_pins_sha,
            f"L7-17/L6-34: card.gigalean_v5_summary.pins_file_sha256={gsum['pins_file_sha256']} != {expected_pins_sha}",
        )
        strict_json_equal(
            gsum["own_repo_index_disclosure"],
            gigalean["own_repo_index_disclosure"],
            "L7-17/L6-34: card.gigalean_v5_summary.own_repo_index_disclosure",
        )
        require(
            gsum["total_pins"] == gigalean_summary["verified_records"] == 12
            and gsum["pr103_pins"] == gigalean_summary["pr103_pins"] == 9
            and gsum["b4b_entropy_pins"] == gigalean_summary["entropy_pins"] == 3,
            "L7-16/L6-34: card.gigalean_v5_summary pin count mismatch",
        )
        if card_mode in ("v5_r2", "v5_r3", "v5_v4"):
            require(
                gsum["exact_head_count"] == gigalean_summary["exact_head_count"]
                and gsum["advanced_signature_preserved_count"]
                == gigalean_summary["advanced_signature_preserved_count"],
                "L7-16/L6-34: card.gigalean_v5_summary head status count mismatch",
            )

    if card_mode == "v5_r2":
        l5r2 = card["level5_r2_closure"]
        require(
            l5r2["level5_rejected"] == 18
            and l5r2["level4_rejected"] == 10
            and l5r2["g02_rejected"] == 5
            and l5r2["pr103_tampers_rejected"] == 38
            and l5r2["total_rejected"] == 71
            and l5r2["pr107_physics_passed"] is True
            and l5r2["pr109_physics_passed"] is True,
            "card.level5_r2_closure mismatch",
        )
    elif card_mode == "v5_r3":
        l6r3 = card["level6_r3_closure"]
        require(
            l6r3["level6_hostile_rejected"] == 36
            and l6r3["level6_spelling_contracts_verified"] == 3
            and l6r3["level5_rejected"] == 18
            and l6r3["level4_rejected"] == 10
            and l6r3["g02_rejected"] == 5
            and l6r3["g02f_rejected"] == 1
            and l6r3["pr103_tampers_rejected"] == 38
            and l6r3["total_rejected"] == 108
            and l6r3["pr107_physics_passed"] is True
            and l6r3["pr109_physics_passed"] is True,
            "card.level6_r3_closure mismatch",
        )
    elif card_mode == "v5_v4":
        require(card["baseline"] == DESIGN["baseline_commit"], "card.baseline mismatch for Schema v5 v4")
        require(card["track"] == DESIGN["track"], "card.track mismatch for Schema v5 v4")
        l7v4 = card["level7_v4_closure"]
        require(
            l7v4["level6_hostile_rejected"] == 36
            and l7v4["level6_spelling_contracts_verified"] == 3
            and l7v4["level5_rejected"] == 18
            and l7v4["level4_rejected"] == 10
            and l7v4["g02_rejected"] == 5
            and l7v4["g02f_rejected"] == 1
            and l7v4["pr103_tampers_rejected"] == 38
            and l7v4["legacy_total_rejected"] == 108
            and l7v4["level7_fixtures_passed"] == 29
            and l7v4["level7_wrong_acceptances"] == 0
            and l7v4["level7_wrong_rejections"] == 0
            and l7v4["level7_binding_gaps"] == 0
            and l7v4["combined_fortress_total"] == 137
            and l7v4["pr107_physics_passed"] is True
            and l7v4["pr109_physics_passed"] is True,
            "card.level7_v4_closure mismatch",
        )


def verify_lean_audit_v5_v4(
    lean_audit: dict,
    *,
    lean_source_path: Path | None = None,
    lean_source_bytes: bytes | None = None,
    min_theorems: int | None = None,
    canonical_cert_id: str | None = None,
    repo: Path | None = None,
) -> str:
    """Strictly verify Lean 4.36.0 zero-axiom audit with authoritative SHA-256 + Git blob + theorem signature pin.

    Closes L7-14 (rejects substituting unrelated valid theorems such as true = true even with rebound ledgers),
    plus G09, L07, L08, L14, L6-19..L6-22.
    """
    require(isinstance(lean_audit, dict), "G09: lean_audit must be a dict")
    finite_tree(lean_audit, no_null=True)
    validate_schema_tree(lean_audit, LEAN_AUDIT_SCHEMA, "G09: lean_audit")

    require(lean_audit["version"] == DESIGN["lean"]["version"], "G09: Lean version mismatch")
    require(lean_audit["sorry"] == 0, "G09: Lean sorry count nonzero")
    require(lean_audit["external_imports"] == 0, "G09: Lean external imports nonzero")
    require(lean_audit["warnings"] == 0, "G09: Lean warnings nonzero")
    axioms = lean_audit["axioms"]
    require(len(axioms) == 0, f"G09/L14: Lean axioms non-empty: {axioms}")

    thms = lean_audit["theorems"]
    killed = lean_audit["semantic_mutations_killed"]
    floor = DESIGN["lean"]["min_theorems"] if min_theorems is None else min_theorems
    require(thms >= floor, f"G09: Lean theorem count {thms} below {floor}")
    require(killed == thms, f"G09/L08: Lean live mutations killed ({killed}) != theorem count ({thms})")

    src_sha = require_nondegenerate_hex(lean_audit["source_sha256"], 64, "L07: lean.source_sha256")
    if lean_source_bytes is None:
        src_path = Path(lean_source_path) if lean_source_path is not None else (HERE / DESIGN["lean"]["source_relpath"])
        require(src_path.is_file(), f"L07: Lean source file missing on disk: {src_path.name}")
        lean_source_bytes = src_path.read_bytes()
    actual_sha = digest(lean_source_bytes)
    require(src_sha == actual_sha, f"L07: Lean source_sha256 mismatch: audit={src_sha} != disk={actual_sha}")

    # L7-14: Authoritative canonical Lean certificate SHA-256 + Git blob + theorem names/signatures pin
    registry = DESIGN["canonical_lean_certificates"]
    if canonical_cert_id is not None:
        require(canonical_cert_id in registry, f"L7-14: unknown canonical_cert_id: {canonical_cert_id!r}")
        matched_ids = [canonical_cert_id] if registry[canonical_cert_id]["source_sha256"] == actual_sha else []
    else:
        matched_ids = [cid for cid, entry in registry.items() if entry["source_sha256"] == actual_sha]
    require(
        len(matched_ids) == 1,
        f"L7-14: Lean source_sha256={actual_sha} is not an authoritative pinned canonical Lean certificate",
    )
    cert_id = matched_ids[0]
    pin_entry = registry[cert_id]
    expected_theorems = pin_entry["expected_theorems"]
    require(
        thms == pin_entry["theorems_count"] == len(expected_theorems),
        f"L7-14: canonical Lean theorem count mismatch for {cert_id}",
    )

    if "git_commit" in pin_entry and "git_path" in pin_entry:
        git_repo = _resolve_repo_for_git(repo)
        require(git_repo is not None, f"L7-14: Git repository required to verify pinned blob for {cert_id}")
        git_blob = subprocess.check_output(
            ["git", "show", f"{pin_entry['git_commit']}:{pin_entry['git_path']}"],
            cwd=git_repo,
        )
        require(
            digest(git_blob) == pin_entry["source_sha256"] == actual_sha and lean_source_bytes == git_blob,
            f"L7-14: Lean source bytes do not match pinned Git blob for {cert_id}",
        )

    src_text = lean_source_bytes.decode("utf-8")
    require(not LEAN_FORBIDDEN_SOURCE_RE.search(src_text), "G09: Lean source contains forbidden dependency/construct")

    lines = src_text.splitlines()
    declared_exprs: dict[str, str] = {}
    for ln in lines:
        if ln.lstrip().startswith("theorem "):
            m = LEAN_DECL_LINE_RE.fullmatch(ln)
            require(m is not None, f"L6-19/L6-21: unsupported theorem syntax in Lean source: {ln!r}")
            name, expr = m.group(1), m.group(2)
            require(name not in declared_exprs, f"L08: duplicate theorem name in Lean source: {name}")
            declared_exprs[name] = expr
    require(len(declared_exprs) == thms, f"L08: Lean source theorem count ({len(declared_exprs)}) != audit ({thms})")
    require(
        declared_exprs == expected_theorems,
        f"L7-14: Lean declared theorem names/signatures do not match pinned canonical certificate {cert_id}",
    )

    mutations = lean_audit["mutations"]
    require(len(mutations) > 0, "L08: Lean mutations ledger empty")
    require(
        set(mutations.keys()) == set(declared_exprs.keys()),
        f"L08/L6-22: Lean mutations keys mismatch declared theorems "
        f"(missing={sorted(set(declared_exprs) - set(mutations))}, extra={sorted(set(mutations) - set(declared_exprs))})",
    )
    for name, src_expr in declared_exprs.items():
        entry = mutations[name]
        orig = entry["original"]
        mut = entry["mutation"]
        require(
            orig == src_expr == expected_theorems[name],
            f"L7-14/L6-19/L6-21: Lean mutation original mismatch for {name}: {orig!r} != {expected_theorems[name]!r}",
        )
        require(bool(mut.strip()) and orig != mut, f"L08: empty or degenerate no-op mutation for {name}")
        require(
            mut.isascii() and all(32 <= ord(ch) <= 126 for ch in mut)
            and not LEAN_FORBIDDEN_MUT_RE.search(mut)
            and _balanced_parens(mut),
            f"L6-20: unsafe or malformed Lean mutation expression for {name}: {mut!r}",
        )
        require(entry["rejected"] is True, f"L08: unkilled mutation for {name}")

    lean_bin = _lean_binary()
    clean_prog = re.sub(r"^#print axioms .*\n?", "", src_text, flags=re.M)
    close_pos = clean_prog.rfind("\nend ")
    require(close_pos > 0, "G09: Lean source missing named namespace end")
    clean_with_axioms = (
        clean_prog[:close_pos]
        + "\n"
        + "\n".join(f"#print axioms {n}" for n in declared_exprs)
        + clean_prog[close_pos:]
    )

    mut_lines: list[str] = []
    decl_by_line: dict[int, str] = {}
    for ln in lines:
        if ln.startswith("#print axioms"):
            continue
        m = LEAN_DECL_LINE_RE.fullmatch(ln)
        if m is not None:
            name = m.group(1)
            mut_expr = mutations[name]["mutation"]
            mut_lines.append(f"theorem {name} : ({mut_expr}) = true := by decide")
            decl_by_line[len(mut_lines)] = name
        else:
            mut_lines.append(ln)
    require(len(decl_by_line) == thms, "L6-20: mutated Lean source line map mismatch")

    with TemporaryDirectory(prefix="w55-v4-lean-live-") as td:
        td_path = Path(td)
        clean_f = td_path / "Clean.lean"
        clean_f.write_text(clean_with_axioms, encoding="utf-8")
        cres = subprocess.run(
            [lean_bin, "-j1", "-DwarningAsError=true", clean_f.name],
            cwd=td_path, capture_output=True, text=True, timeout=90,
        )
        clog = cres.stdout + cres.stderr
        require(cres.returncode == 0 and "warning:" not in clog, f"G09: clean Lean compile failed: {clog[:400]}")
        clines = [ln.strip() for ln in clog.splitlines() if ln.strip()]
        require(
            len(clines) == thms and all(LEAN_ZERO_AXIOM_RE.fullmatch(ln) for ln in clines),
            f"G09/L14: clean Lean axiom report failed ({len(clines)} lines for {thms} theorems)",
        )

        mut_f = td_path / "Mut.lean"
        mut_f.write_text("\n".join(mut_lines) + "\n", encoding="utf-8")
        mres = subprocess.run(
            [lean_bin, "-j1", "-DwarningAsError=true", mut_f.name],
            cwd=td_path, capture_output=True, text=True, timeout=90,
        )
        mlog = mres.stdout + mres.stderr
        require(mres.returncode != 0 and "warning:" not in mlog,
                f"L6-20: mutated Lean file unexpectedly compiled or warned (rc={mres.returncode})")
        blocks = [b.strip() for b in re.split(r"(?=^Mut\.lean:\d+:\d+: )", mlog, flags=re.M) if b.strip()]
        killed_names: set[str] = set()
        for block in blocks:
            hm = LEAN_MUT_ERR_HEAD_RE.match(block)
            require(hm is not None and block.endswith("is false"),
                    f"L6-20: non-semantic Lean mutation diagnostic: {block[:240]}")
            lineno = int(hm.group(1))
            require(lineno in decl_by_line, f"L6-20: diagnostic outside mutated theorem line {lineno}")
            tname = decl_by_line[lineno]
            require(tname not in killed_names, f"L6-20: duplicate diagnostic for theorem {tname}")
            killed_names.add(tname)
        require(
            killed_names == set(declared_exprs.keys()) and len(blocks) == thms,
            f"L6-20: live Lean mutation check failed: killed {len(killed_names)}/{thms} "
            f"(survived={sorted(set(declared_exprs) - killed_names)})",
        )
    return cert_id


def verify_figure_data_v5_v4(
    sources: dict,
    card: dict,
    figure_data: dict,
    *,
    b4a: dict | None = None,
    b4b: dict | None = None,
    b4c: dict | None = None,
    b4_family: str | None = None,
) -> None:
    """Strictly cross-bind figure_data anchors and B4c/B4b/B4a metrics with recursive closed schemas."""
    require(isinstance(figure_data, dict) and len(figure_data) > 0, "G10: figure_data missing")
    finite_tree(figure_data, no_null=True)
    tol = DESIGN["tolerances"]
    anchors = DESIGN["b4_pinned_anchors"]
    r5 = sources["desert"]
    expected_a13_mp = card["pillars"]["4_Eikonal_3PM"]["A13"]["root_at_1000p5"]["mass_over_MP"]
    expected_ctrl_ratio = r5["cosmology"]["reheating"]["tfrag_2to2_sensitivity"]["no_2to2_control"]["T_over_MPhi1"]
    top_keys = frozenset(figure_data.keys())

    if top_keys == FIG_PR103_TOP_KEYS:
        validate_schema_tree(figure_data, FIG_PR103_SCHEMA, "figure_data")
        close(figure_data["04_desert_grid"]["proton_floor_GeV"], 1.11e16, "G10: proton_floor_GeV")
        roots = figure_data["01_scale_and_species"]["W292_roots"]
        require(len(roots) == 11, "G10: W292_roots length")
        close(roots[-1]["mass_over_MP"], expected_a13_mp, "G10: W292 last root mass_over_MP")
        close(figure_data["05_reheating_and_walls"]["control_ratio"], expected_ctrl_ratio, "G10: control_ratio")
        return

    if top_keys == FIG_PR107_TOP_KEYS:
        validate_schema_tree(figure_data, FIG_PR107_SCHEMA, "figure_data")
        layout = "pr107"
    elif top_keys == FIG_R2_TOP_KEYS:
        validate_schema_tree(figure_data, FIG_R2_SCHEMA, "figure_data")
        layout = "r2"
    elif top_keys == FIG_R3_TOP_KEYS:
        validate_schema_tree(figure_data, FIG_R3_SCHEMA, "figure_data")
        layout = "r3"
    elif top_keys == FIG_V4_TOP_KEYS:
        validate_schema_tree(figure_data, FIG_V4_SCHEMA, "figure_data")
        layout = "v4"
    else:
        raise ValueError(f"G10/L09: figure_data unexpected top-level keys: {sorted(top_keys)}")

    anc = figure_data["pr103_anchors"]
    regge_ceil = to_decimal(tol["regge_ceiling"])
    close(anc["proton_floor_GeV"], 1.11e16, "G10: proton_floor_GeV")
    close(anc["a13_root_mass_over_MP"], expected_a13_mp, "G10: a13_root_mass_over_MP")
    close(anc["no_2to2_control_ratio"], expected_ctrl_ratio, "G10: control_ratio")
    require(Decimal("0") < to_decimal(anc["regge_primary_max"]) < regge_ceil, "L16: regge_primary_max out of (0, 2)")
    close(anc["regge_primary_max"], card["pillars"]["3_Scattering"]["double_Regge_max_local_slope"],
          "L16: regge_primary_max")
    require(Decimal("0") < to_decimal(anc["regge_audit_max"]) < regge_ceil, "L16: regge_audit_max out of (0, 2)")
    close(anc["regge_audit_max"], card["pillars"]["3_Scattering"]["double_Regge_max_local_slope_audit"],
          "L16: regge_audit_max")

    pinned_slope_107 = anchors["pr107"]["pillar_B4c"]["multi_regge_max_slope"]
    pinned_slope_109 = anchors["pr109"]["pillar_B4c"]["multi_regge_max_slope"]
    mrk_lo = to_decimal(tol["b4c_multi_regge_slope_lower_exclusive"])
    mrk_hi = to_decimal(tol["b4c_multi_regge_slope_ceiling"])

    if layout == "pr107":
        h_sec = figure_data["01_schema_v5_hardening"]
        require(h_sec["amendments_closed"] == 7, "fig amendments != 7")
        require(h_sec["gigalean_pins"] == 12, "fig gigalean_pins != 12")
        require(len(h_sec["level4_matrix"]) == 10
                and all(row["w53_schema_v5_closed"] is True for row in h_sec["level4_matrix"]),
                "fig level4_matrix incomplete")
        require(h_sec["w53_38_physical"] + h_sec["w53_38_pinned"] == 38, "fig 38 tamper sum mismatch")

        a_sec = figure_data["02_b4a_blas_svd_unification"]
        require(len(a_sec["rows"]) == 4, "fig b4a rows != 4")
        for row in a_sec["rows"]:
            for k, cap in (
                ("unified_evr_evd", tol["b4a_unified_cross_driver_max"]),
                ("unified_evr_evx", tol["b4a_unified_cross_driver_max"]),
                ("unified_vs_mp60_rel", tol["b4a_unified_vs_mp60_rel_max"]),
                ("dressing_vs_mp60_abs", tol["b4a_dressing_vs_mp60_abs_max"]),
                ("svd_unitarity", tol["b4a_svd_unitarity_max"]),
            ):
                require(Decimal("0") <= to_decimal(row[k]) < to_decimal(cap), f"fig b4a {k} out of bounds")
        close(max(to_decimal(r["unified_evr_evd"]) for r in a_sec["rows"]),
              anchors["pr107"]["pillar_B4a"]["unified_max_evr_vs_evd"], "fig b4a unified_evr_evd vs pinned PR #107")
        close(max(to_decimal(r["unified_evr_evx"]) for r in a_sec["rows"]),
              anchors["pr107"]["pillar_B4a"]["unified_max_evr_vs_evx"], "fig b4a unified_evr_evx vs pinned PR #107")
        if b4a is not None and b4_family != "pr109":
            close(max(to_decimal(r["unified_evr_evd"]) for r in a_sec["rows"]), b4a["unified_max_evr_vs_evd"],
                  "fig b4a unified_evr_evd vs source")
            close(max(to_decimal(r["unified_evr_evx"]) for r in a_sec["rows"]), b4a["unified_max_evr_vs_evx"],
                  "fig b4a unified_evr_evx vs source")

        b_sec = figure_data["03_b4b_page_invariants"]
        for obs, val in b_sec["overall_max_spreads"].items():
            require(Decimal("0") <= to_decimal(val) < to_decimal(tol["b4b_invariant_max_spread"]), f"fig b4b spread {obs}")
        require(len(b_sec["configs"]) == 4, "fig b4b configs != 4")
        for cfg in b_sec["configs"]:
            td_vals = [to_decimal(x) for x in cfg["trace_distance"]]
            require(len(td_vals) == 8 and all(Decimal("0") <= x <= to_decimal(tol["b4b_trace_distance_upper"]) for x in td_vals),
                    "fig b4b trace_distance domain")
            require(min(td_vals) >= to_decimal(tol["b4b_ablation_signal_min"]), "fig b4b min trace_distance")
        close(min(min(to_decimal(x) for x in c["trace_distance"]) for c in b_sec["configs"]),
              anchors["pr107"]["pillar_B4b"]["min_trace_distance_ablation"], "fig b4b min_trace_distance vs pinned PR #107")
        if b4b is not None and b4_family != "pr109":
            close(min(min(to_decimal(x) for x in c["trace_distance"]) for c in b_sec["configs"]),
                  b4b["min_trace_distance_ablation"], "fig b4b min_trace_distance vs source")

        c_sec = figure_data["04_b4c_6pt_klt_multiregge"]
        mrk_max = to_decimal(c_sec["mrk_max_slope"])
        require(mrk_lo < mrk_max < mrk_hi, f"L09: figure_data mrk_max_slope={mrk_max} out of (0, 2.0)")
        close(mrk_max, pinned_slope_107, "L6-38: figure_data mrk_max_slope vs pinned PR #107", rel=1e-12)
        require(c_sec["mrk_rows_total"] == 48, "L09: mrk_rows_total != 48")
        require(len(c_sec["mrk_curves"]) >= 4, "L09: mrk_curves missing")
        curve_max = Decimal("0")
        for curve in c_sec["mrk_curves"]:
            slopes = [to_decimal(s) for s in curve["local_slopes"]]
            require(len(slopes) > 0, "L09: empty curve local_slopes")
            for s in slopes:
                require(Decimal("0") < s < mrk_hi, f"L09: plotted multi-Regge slope={s} out of (0, 2.0)")
                if s > curve_max:
                    curve_max = s
        require(mrk_max >= curve_max - Decimal("1e-12"), f"L09: mrk_max_slope {mrk_max} < plotted curve max {curve_max}")
        for res in c_sec["residuals"]:
            require(Decimal("0") <= to_decimal(res["measured"]) <= to_decimal(res["gate"]),
                    f"L09: plotted residual {res['label']} out of [0, gate]")
        if b4c is not None and b4_family != "pr109":
            close(mrk_max, b4c["multi_regge_max_slope"], "L09: mrk_max_slope vs b4c source", rel=1e-12)
            require(c_sec["mrk_rows_total"] == b4c["multi_regge_rows"], "L09: mrk_rows_total vs b4c source")
        return

    c_sec = figure_data["04_b4c_6pt_klt_multiregge"]
    for k in ("mrk_max_slope", "mrk_max_slope_pr109"):
        val = to_decimal(c_sec[k])
        require(mrk_lo < val < mrk_hi, f"L09: figure_data {k}={val} out of (0, 2.0)")
    close(c_sec["mrk_max_slope"], pinned_slope_107,
          "L6-29/L6-38: figure_data mrk_max_slope vs pinned PR #107 B4c", rel=1e-12)
    close(c_sec["mrk_max_slope_pr109"], pinned_slope_109,
          "L6-30: figure_data mrk_max_slope_pr109 vs pinned PR #109 B4c", rel=1e-12)
    require(c_sec["mrk_rows_total"] == 48, "L09: mrk_rows_total != 48")
    for k, cap in (
        ("ward_diffeo_max", tol["b4c_ward_max"]),
        ("ward_u1_max", tol["b4c_ward_max"]),
        ("klt_basis_max", tol["b4c_klt_basis_max"]),
    ):
        require(Decimal("0") <= to_decimal(c_sec[k]) <= to_decimal(cap), f"L09: figure_data {k} out of [0, {cap}]")
        close(c_sec[k], anchors["pr107"]["pillar_B4c"][k], f"figure_data {k} vs pinned PR #107 B4c",
              rel=0.0, absolute=1e-24)
    if b4c is not None:
        if b4_family == "pr109":
            close(c_sec["mrk_max_slope_pr109"], b4c["multi_regge_max_slope"],
                  "L6-30: mrk_max_slope_pr109 vs supplied PR #109 b4c", rel=1e-12)
        else:
            close(c_sec["mrk_max_slope"], b4c["multi_regge_max_slope"],
                  "L09: mrk_max_slope vs supplied PR #107 b4c", rel=1e-12)
        require(c_sec["mrk_rows_total"] == b4c["multi_regge_rows"], "L09: mrk_rows_total vs supplied b4c")

    if layout in ("r2", "r3"):
        g_sec = figure_data["03_gigalean_and_lean_audit"]
        require(
            len(g_sec["gigalean_pins"]) == 12
            and sum(p["declaration_count"] for p in g_sec["gigalean_pins"]) == 320
            and all(p["sorry_count"] == 0 and p["axiom_count"] == 0 for p in g_sec["gigalean_pins"]),
            "fig gigalean_pins summary invalid",
        )
        require(
            len(g_sec["lean_certificates"]) >= 3
            and all(c["theorems"] == c["mutations_killed"] and c["axioms"] == 0 for c in g_sec["lean_certificates"]),
            "fig lean_certificates summary invalid",
        )
        if layout == "r2":
            m_sec = figure_data["01_rejection_matrix_71"]
            require(m_sec["total_rejected"] == 71, "fig total_rejected != 71")
            require(len(m_sec["level5_rows"]) == 18 and all(r["v2_rejected"] is True for r in m_sec["level5_rows"]),
                    "fig level5_rows must all be rejected in v2")
            d_sec = figure_data["02_domain_bounds_and_schema"]
            require(len(d_sec["domain_intervals"]) >= 5 and len(d_sec["schema_guards"]) >= 6,
                    "fig domain_bounds_and_schema incomplete")
        else:
            m_sec = figure_data["01_rejection_matrix_108"]
            require(m_sec["total_rejected"] == 108, "fig total_rejected != 108")
            require(len(m_sec["level5_rows"]) == 18 and all(r["v3_rejected"] is True for r in m_sec["level5_rows"]),
                    "fig level5_rows must all be rejected in v3")
            l6_rows = m_sec["level6_rows"]
            require(len(l6_rows) == 39, "fig level6_rows != 39")
            spelling_set = set(DESIGN["level6_spelling_contracts"])
            require(
                sum(1 for r in l6_rows if r["v3_rejected"] is True) == 36
                and {r["id"] for r in l6_rows if r["v3_rejected"] is False} == spelling_set,
                "fig level6_rows counts mismatch",
            )
            require(sum(b["track1r3"] for b in m_sec["summary_bars"]) == 108,
                    "fig summary_bars track1r3 sum != 108")
            d_sec = figure_data["02_level6_gap_closures"]
            require(len(d_sec["boundary_closures"]) >= 4 and len(d_sec["schema_guards"]) >= 6,
                    "fig 02_level6_gap_closures incomplete")
    else:
        f1 = figure_data["01_schema_v5_fortress_v1_to_v4"]
        require(
            [row["total"] for row in f1["fortress_progression"]] == [53, 71, 108, 137],
            "fig v4 fortress progression != [53, 71, 108, 137]",
        )
        l7_out = f1["level7_v4_outcomes"]
        require(
            l7_out["total"] == 29
            and l7_out["holds"] == 29
            and l7_out["wrong_acceptance"] == 0
            and l7_out["wrong_rejection"] == 0
            and l7_out["binding_gap"] == 0,
            "fig v4 level7 outcomes mismatch",
        )
        require(
            sum(row["passed"] for row in f1["suite_breakdown"]) == 137
            and sum(row["total"] for row in f1["suite_breakdown"]) == 137,
            "fig v4 suite breakdown != 137",
        )
        f2 = figure_data["02_lean_census_and_gigalean_pins"]
        require(
            len(f2["gigalean_pins"]) == 12
            and sum(p["declaration_count"] for p in f2["gigalean_pins"]) == 320
            and all(p["sorry_count"] == 0 and p["axiom_count"] == 0 for p in f2["gigalean_pins"]),
            "fig v4 gigalean_pins summary invalid",
        )
        require(
            len(f2["lean_certificates"]) >= 4
            and all(c["theorems"] == c["mutations_killed"] and c["axioms"] == 0 for c in f2["lean_certificates"]),
            "fig v4 lean_certificates summary invalid",
        )
        require(
            f2["historical_unmerged_delta"] == 18
            and f2["historical_ledger_tally"] == 9343,
            "fig v4 historical delta mismatch",
        )
        cps = [row["count"] for row in f2["census_checkpoints"]]
        require(
            len(cps) == 4 and cps[:3] == [8792, 9301, 9325] and cps[3] >= 9349,
            f"fig v4 census checkpoints invalid: {cps}",
        )


def _verify_pr_family_custody(
    record: dict,
    *,
    exact_anchors: bool,
    b4a: dict | None = None,
    b4b: dict | None = None,
    b4c: dict | None = None,
    b4_family: str | None = None,
) -> str:
    """Enforce explicit PR-family custody binding (pr107 vs pr109 digests and exact numerical anchors).

    Closes L7-29 across BOTH full-bundle API and single-record CLI.
    """
    anchors = DESIGN["b4_pinned_anchors"]
    cust = record["b4_custody"]
    validate_schema_tree(cust, B4_CUSTODY_SCHEMA, "L7-29: record.b4_custody")
    family = cust["pr_family"]
    require(family in ("pr107", "pr109"), f"L7-29: unsupported b4_custody.pr_family={family!r}")
    pinned = anchors[family]

    run_id = record["spark_custody"]["runId"]
    require(
        cust["spark_run_id"] == run_id == pinned["spark_run_id"],
        f"L7-29: b4_custody.spark_run_id ({cust['spark_run_id']}) / spark_custody.runId ({run_id}) "
        f"mismatch pinned {family} ({pinned['spark_run_id']})",
    )
    if b4_family is not None:
        require(
            family == b4_family,
            f"L7-29: record b4_custody.pr_family ({family}) != supplied B4 source family ({b4_family})",
        )

    for digest_key in ("b4a_semantic_sha256", "b4b_semantic_sha256", "b4c_semantic_sha256"):
        val = require_nondegenerate_hex(cust[digest_key], 64, f"L7-29: record.b4_custody.{digest_key}")
        require(
            val == pinned[digest_key],
            f"L7-29: record.b4_custody.{digest_key}={val} != pinned {family} ({pinned[digest_key]})",
        )

    other_family = "pr109" if family == "pr107" else "pr107"
    other_pinned = anchors[other_family]

    if exact_anchors:
        rec_a_meas = {k: record["pillar_B4a"][k] for k in pinned["pillar_B4a"]}
        strict_json_equal(rec_a_meas, pinned["pillar_B4a"], f"L7-29/L6-31: record.pillar_B4a vs pinned {family}")
        rec_b_meas = {k: record["pillar_B4b"][k] for k in pinned["pillar_B4b"]}
        strict_json_equal(rec_b_meas, pinned["pillar_B4b"], f"L7-29/L6-32: record.pillar_B4b vs pinned {family}")
        rec_c_meas = {k: record["pillar_B4c"][k] for k in pinned["pillar_B4c"]}
        strict_json_equal(rec_c_meas, pinned["pillar_B4c"], f"L7-29/L6-33: record.pillar_B4c vs pinned {family}")
        require(record["pillar_B4c"]["multi_regge_rows"] == 48, "L6-39: record.pillar_B4c.multi_regge_rows != 48")
    else:
        # Even in threshold-gate mode, reject cross-family contamination from the opposite PR family!
        a_matches_other = (
            to_decimal(record["pillar_B4a"]["dressing_max_abs_vs_mp60"])
            == to_decimal(other_pinned["pillar_B4a"]["dressing_max_abs_vs_mp60"])
            and to_decimal(record["pillar_B4a"]["raw_max_evr_vs_evd"])
            == to_decimal(other_pinned["pillar_B4a"]["raw_max_evr_vs_evd"])
        )
        require(not a_matches_other, f"L7-29: pillar_B4a carries {other_family} physics under {family} custody")
        b_matches_other = (
            to_decimal(record["pillar_B4b"]["max_spreads"]["mutual_info"])
            == to_decimal(other_pinned["pillar_B4b"]["max_spreads"]["mutual_info"])
            and to_decimal(record["pillar_B4b"]["max_spreads"]["trace_distance"])
            == to_decimal(other_pinned["pillar_B4b"]["max_spreads"]["trace_distance"])
        )
        require(not b_matches_other, f"L7-29: pillar_B4b carries {other_family} physics under {family} custody")
        c_matches_other = (
            to_decimal(record["pillar_B4c"]["collinear_2to1_max"])
            == to_decimal(other_pinned["pillar_B4c"]["collinear_2to1_max"])
            and to_decimal(record["pillar_B4c"]["pole_3particle_max"])
            == to_decimal(other_pinned["pillar_B4c"]["pole_3particle_max"])
        )
        require(not c_matches_other, f"L7-29: pillar_B4c carries {other_family} physics under {family} custody")

    if b4a is not None:
        src_a_meas = {k: b4a[k] for k in pinned["pillar_B4a"]}
        rec_a_meas = {k: record["pillar_B4a"][k] for k in pinned["pillar_B4a"]}
        strict_json_equal(rec_a_meas, src_a_meas, "L6-31: record.pillar_B4a vs supplied b4a")
    if b4b is not None:
        src_b_meas = {k: b4b[k] for k in pinned["pillar_B4b"]}
        rec_b_meas = {k: record["pillar_B4b"][k] for k in pinned["pillar_B4b"]}
        strict_json_equal(rec_b_meas, src_b_meas, "L6-32: record.pillar_B4b vs supplied b4b")
    if b4c is not None:
        src_c_meas = {k: b4c[k] for k in pinned["pillar_B4c"]}
        rec_c_meas = {k: record["pillar_B4c"][k] for k in pinned["pillar_B4c"]}
        strict_json_equal(rec_c_meas, src_c_meas, "L6-33/L6-39: record.pillar_B4c vs supplied b4c")

    return family


def _verify_mandatory_gigalean_and_card_binding(
    record: dict,
    *,
    gigalean_bytes: bytes | None,
    gigalean: dict | None,
    card: dict | None,
    gl_summary: dict | None,
    exact_pin_counts: bool,
) -> dict:
    """Enforce mandatory GigaLean pin ledger raw bytes + parsed JSON + card pin digest cross-binding (L7-16 & L7-17)."""
    require(
        isinstance(gigalean_bytes, (bytes, bytearray)) and len(gigalean_bytes) > 0,
        "L7-16: raw GigaLean pin ledger bytes are strictly mandatory",
    )
    raw_bytes = bytes(gigalean_bytes)
    parsed_gl = parse(raw_bytes)
    if gigalean is not None:
        strict_json_equal(parsed_gl, gigalean, "L7-16: gigalean_bytes vs gigalean dict")
    summary = gl_summary if gl_summary is not None else verify_gigalean_payload_v4(parsed_gl)
    pins_sha = digest(raw_bytes)

    require(isinstance(card, dict), "L7-17: card is strictly mandatory for GigaLean pin digest cross-binding")
    finite_tree(card, no_null=True)
    require("gigalean_v5_summary" in card and isinstance(card["gigalean_v5_summary"], dict),
            "L7-17: card.gigalean_v5_summary missing")
    gsum = card["gigalean_v5_summary"]
    card_sha = require_nondegenerate_hex(
        gsum.get("pins_file_sha256"), 64, "L7-17: card.gigalean_v5_summary.pins_file_sha256"
    )
    require(
        card_sha == pins_sha,
        f"L7-17: card.gigalean_v5_summary.pins_file_sha256={card_sha} != gigalean_bytes sha256={pins_sha}",
    )
    strict_json_equal(
        gsum.get("own_repo_index_disclosure"),
        parsed_gl["own_repo_index_disclosure"],
        "L7-17: card.gigalean_v5_summary.own_repo_index_disclosure",
    )
    require(
        gsum.get("total_pins") == summary["verified_records"] == 12
        and gsum.get("pr103_pins") == summary["pr103_pins"] == 9
        and gsum.get("b4b_entropy_pins") == summary["entropy_pins"] == 3
        and gsum.get("vbm_writes_performed") == 0
        and gsum.get("all_zero_sorry") is True
        and gsum.get("all_zero_axiom") is True,
        "L7-16/L7-17: card.gigalean_v5_summary inconsistent with verified GigaLean pin ledger",
    )

    ph = record["pillar_H"]
    rec_pins_sha = require_nondegenerate_hex(
        ph["gigalean_pins_file_sha256"], 64, "L7-16/L7-17: record.pillar_H.gigalean_pins_file_sha256"
    )
    require(
        rec_pins_sha == pins_sha,
        f"L7-16/L7-17: record.pillar_H.gigalean_pins_file_sha256={rec_pins_sha} != gigalean_bytes sha256={pins_sha}",
    )
    if exact_pin_counts:
        require(
            ph["gigalean_pins_verified"] == summary["verified_records"]
            and ph["gigalean_exact_heads"] == summary["exact_head_count"]
            and ph["gigalean_advanced_heads_preserved"] == summary["advanced_signature_preserved_count"]
            and ph["gigalean_total_declarations"] == summary["total_declarations"]
            and ph["gigalean_vbm_writes"] == summary["vbm_writes_performed"] == 0,
            "L7-16: record.pillar_H GigaLean counts mismatch vs supplied gigalean ledger",
        )
    else:
        require(
            ph["gigalean_pins_verified"] <= summary["verified_records"]
            and ph["gigalean_exact_heads"] == summary["exact_head_count"]
            and ph["gigalean_advanced_heads_preserved"] <= summary["advanced_signature_preserved_count"]
            and ph["gigalean_total_declarations"] == summary["total_declarations"]
            and ph["gigalean_vbm_writes"] == summary["vbm_writes_performed"] == 0,
            "L7-16: record.pillar_H GigaLean counts exceed or contradict supplied gigalean ledger",
        )
    return summary


def validate_schema_v5_v4(
    sources: dict,
    transport: bytes,
    *,
    card: dict,
    fresh: dict | None = None,
    gigalean: dict | None = None,
    gigalean_bytes: bytes | None = None,
    lean_audit: dict | None = None,
    lean_source_path: Path | None = None,
    lean_source_bytes: bytes | None = None,
    figure_data: dict | None = None,
    b4a: dict | None = None,
    b4b: dict | None = None,
    b4c: dict | None = None,
    record: dict | None = None,
    check_source_hashes: bool = True,
    gigalean_roles: set[str] | None = None,
    min_lean_theorems: int | None = None,
    canonical_cert_id: str | None = None,
    repo: Path | None = None,
) -> None:
    """Full Schema v5 v4 bundle verification closing all 108 legacy + 29 Level-7 vectors."""
    finite_tree(sources)
    finite_tree(card, no_null=True)
    if fresh is not None:
        finite_tree(fresh, no_null=True)
    require(set(sources) == set(DESIGN["sources"]), "source coverage")

    evidence = sources["desert"]
    old_card = sources["desert_card"]
    for key in ("y_u_Phi", "y_nu_Phi", "y_mix", "r_QD"):
        strict_json_equal(old_card["canonical_parameters"][key], evidence["parameters"][key], f"legacy card/evidence {key}")

    verify_sources_physical(sources, transport)
    horizon_cont = old_card["cross_pillar_continuity"]["horizon_page_5pt_pillar"]
    for label, pr in (("primary", "96"), ("cross_family_audit", "98")):
        require(horizon_cont[label + "_commit"] == DESIGN["prs"][pr][:8], "Horizon card commit")
    require(
        horizon_cont["primary_spark_run_id"] == DESIGN["horizon_transport"]["runId"]
        and horizon_cont["primary_spark_payload_sha256"] == sources["horizon_ledger"]["sha256"]
        and horizon_cont["cross_family_audit_spark_run_id"] == sources["horizon_audit_ledger"]["run"],
        "Horizon card/ledger metadata",
    )

    verify_rank_v5(evidence, fresh.get("rank") if fresh is not None else None)
    verify_reheat_v5(evidence, fresh.get("reheat") if fresh is not None else None)
    verify_kinetics_v5(evidence, fresh.get("kinetics") if fresh is not None else None)

    b4_family = verify_b4_sources_v5_v4(b4a=b4a, b4b=b4b, b4c=b4c)

    # L7-16 & L7-17: GigaLean pin ledger raw bytes + parsed JSON are STRICTLY MANDATORY
    require(gigalean is not None, "L7-16: gigalean pin ledger is strictly mandatory in Schema v5 v4")
    require(
        isinstance(gigalean_bytes, (bytes, bytearray)) and len(gigalean_bytes) > 0,
        "L7-16/L7-17: gigalean_bytes raw ledger bytes are strictly mandatory in Schema v5 v4",
    )
    if card.get("schema") == 5 or record is not None:
        require(gigalean_roles is None, "L7-16: role-filtered partial pin ledger disallowed for Schema v5 bundle")
    strict_json_equal(parse(bytes(gigalean_bytes)), gigalean, "L7-16: gigalean_bytes vs gigalean dict")
    gl_summary = verify_gigalean_payload_v4(gigalean, expected_roles=gigalean_roles)

    verify_card_v5_v4(
        sources,
        card,
        fresh,
        gigalean=gigalean,
        gigalean_bytes=bytes(gigalean_bytes),
        gigalean_summary=gl_summary,
    )

    if figure_data is not None:
        verify_figure_data_v5_v4(
            sources, card, figure_data, b4a=b4a, b4b=b4b, b4c=b4c, b4_family=b4_family,
        )

    if check_source_hashes:
        for key, item in DESIGN["sources"].items():
            require(digest(canonical(sources[key])) == item["semantic_sha256"], f"pinned content: {key}")
        require(digest(transport) == DESIGN["horizon_transport"]["transport_sha256"], "pinned Horizon transport")

    if lean_audit is not None:
        verify_lean_audit_v5_v4(
            lean_audit,
            lean_source_path=lean_source_path,
            lean_source_bytes=lean_source_bytes,
            min_theorems=min_lean_theorems,
            canonical_cert_id=canonical_cert_id,
            repo=repo,
        )

    if record is not None:
        validate_schema_tree(record, RECORD_SCHEMA, "record")
        family = _verify_pr_family_custody(
            record, exact_anchors=True, b4a=b4a, b4b=b4b, b4c=b4c, b4_family=b4_family,
        )
        if figure_data is not None and "04_b4c_6pt_klt_multiregge" in figure_data:
            c_sec = figure_data["04_b4c_6pt_klt_multiregge"]
            require(
                record["pillar_B4c"]["multi_regge_rows"] == c_sec["mrk_rows_total"] == 48,
                "L6-39: record.pillar_B4c.multi_regge_rows mismatch vs figure_data.mrk_rows_total",
            )
            slope_key = "mrk_max_slope_pr109" if (family == "pr109" and "mrk_max_slope_pr109" in c_sec) else "mrk_max_slope"
            close(
                record["pillar_B4c"]["multi_regge_max_slope"],
                c_sec[slope_key],
                f"L6-33: record.pillar_B4c.multi_regge_max_slope vs figure_data.{slope_key}",
                rel=1e-12,
            )
        if lean_audit is not None:
            strict_json_equal(record["lean_certificate"], lean_audit, "L6-23: record.lean_certificate vs lean_audit")
        reduced = _reduce_wave55_v4_impl(
            record,
            lean_source_path=lean_source_path,
            lean_source_bytes=lean_source_bytes,
            gigalean_bytes=bytes(gigalean_bytes),
            gigalean=gigalean,
            card=card,
            gl_summary=gl_summary,
            exact_custody=True,
            skip_live_lean=(lean_audit is not None),
            canonical_cert_id=canonical_cert_id,
            repo=repo,
        )
        require(reduced["verdict"] == SCHEMA_PASS, f"record failed Schema v5 v4 gate: {reduced}")


def evaluate_schema_v5_v4(sources: dict, transport: bytes, **kwargs) -> dict:
    try:
        validate_schema_v5_v4(sources, transport, **kwargs)
    except (KeyError, IndexError, TypeError, AttributeError, ValueError, OverflowError,
            ZeroDivisionError, zlib.error, subprocess.SubprocessError, json.JSONDecodeError, OSError) as exc:
        return {"verdict": SCHEMA_REJECT, "reason": str(exc)}
    return {"verdict": SCHEMA_PASS}


def _reduce_wave55_v4_impl(
    record: dict,
    *,
    lean_source_path: Path | None = None,
    lean_source_bytes: bytes | None = None,
    gigalean_path: Path | None = None,
    gigalean_bytes: bytes | None = None,
    gigalean: dict | None = None,
    card_path: Path | None = None,
    card_bytes: bytes | None = None,
    card: dict | None = None,
    gl_summary: dict | None = None,
    exact_custody: bool = True,
    skip_live_lean: bool = False,
    canonical_cert_id: str | None = None,
    repo: Path | None = None,
) -> dict:
    """Deterministically compute strict fail-closed Schema v5 v4 verdict using exact Decimal bounds."""
    tol = DESIGN["tolerances"]
    sp_lim = DESIGN["spark"]
    gate_mode = "custody_bound" if exact_custody else "threshold_gate"
    schema_errors: list[str] = []
    obstructions: list[str] = []
    incomplete: list[str] = []
    checks: dict[str, bool] = {
        "pillar_H": False,
        "pillar_B4a": False,
        "pillar_B4b": False,
        "pillar_B4c": False,
        "b4_custody": False,
        "spark_custody": False,
        "gigalean_binding": False,
        "lean_certificate": False,
        "figures": False,
    }

    def fail_result(errors: list[str]) -> dict:
        return {
            "track": DESIGN["track"],
            "schema": DESIGN["schema"],
            "schema_revision": DESIGN["schema_revision"],
            "gate_mode": gate_mode,
            "verdict": SCHEMA_REJECT,
            "checks": checks,
            "schema_errors": errors,
            "obstructions": obstructions,
            "incomplete": incomplete,
        }

    try:
        require(isinstance(record, dict), "record must be a dict")
        finite_tree(record, no_null=True)
        require_exact_keys(record, RECORD_KEYS, "record")
        require(record["track"] == DESIGN["track"], f"record.track mismatch: {record['track']!r}")
        require(require_exact_int(record["schema"], "record.schema") == DESIGN["schema"], "record.schema mismatch")
        require(
            require_exact_int(record["schema_revision"], "record.schema_revision") == DESIGN["schema_revision"],
            "record.schema_revision mismatch",
        )
        require_nondegenerate_hex(record["baseline_commit"], 40, "record.baseline_commit")
        require(record["baseline_commit"] == DESIGN["baseline_commit"], "record.baseline_commit mismatch")
    except (ValueError, KeyError, TypeError) as exc:
        return fail_result([str(exc)])

    # --- Pillar H ---
    try:
        ph = record["pillar_H"]
        validate_schema_tree(ph, PILLAR_H_SCHEMA, "pillar_H")
        h_completed = ph["completed"]
        l5_cnt = ph["level5_rejected_count"]
        l4_cnt = ph["level4_rejected_count"]
        g02_cnt = ph["g02_variants_rejected_count"]
        g02f_cnt = ph["g02f_rejected_count"]
        t38_cnt = ph["pr103_tampers_rejected_count"]
        l6_cnt = ph["level6_hostile_rejected_count"]
        l6_spell = ph["level6_spelling_contracts_verified"]
        tot_cnt = ph["total_rejections_count"]
        l7_pass = ph["level7_fixtures_passed"]
        l7_wa = ph["level7_wrong_acceptances"]
        l7_wr = ph["level7_wrong_rejections"]
        l7_gap = ph["level7_binding_gaps"]
        comb_tot = ph["combined_fortress_total"]
        require(
            0 <= l5_cnt <= 18
            and 0 <= l4_cnt <= 10
            and 0 <= g02_cnt <= 5
            and 0 <= g02f_cnt <= 1
            and 0 <= t38_cnt <= 38
            and 0 <= l6_cnt <= 36
            and 0 <= l6_spell <= 3
            and 0 <= l7_pass <= 29
            and l7_wa >= 0 and l7_wr >= 0 and l7_gap >= 0,
            "pillar_H: rejection or fixture counts out of bounds",
        )
        require(
            tot_cnt == l5_cnt + l4_cnt + g02_cnt + g02f_cnt + t38_cnt + l6_cnt,
            f"pillar_H: total_rejections_count={tot_cnt} mismatch",
        )
        require(
            comb_tot == tot_cnt + l7_pass,
            f"pillar_H: combined_fortress_total={comb_tot} != {tot_cnt}+{l7_pass}",
        )
        require_nondegenerate_hex(ph["gigalean_pins_file_sha256"], 64, "pillar_H.gigalean_pins_file_sha256")

        gl_pins = ph["gigalean_pins_verified"]
        gl_exact = ph["gigalean_exact_heads"]
        gl_adv = ph["gigalean_advanced_heads_preserved"]
        gl_decls = ph["gigalean_total_declarations"]
        gl_vbm = ph["gigalean_vbm_writes"]
        require(0 <= gl_pins <= 12 and 0 <= gl_exact <= 12 and 0 <= gl_adv <= 12 and gl_decls >= 0 and gl_vbm >= 0,
                "pillar_H: negative or out-of-range gigalean count")
        require(gl_exact + gl_adv == gl_pins,
                f"pillar_H: gigalean exact({gl_exact}) + advanced({gl_adv}) != verified({gl_pins})")

        no22_w = ph["lsoda_no2to2_warnings"]
        kin_w = ph["lsoda_kinetic_warnings"]
        require(no22_w >= 0 and kin_w >= 0, "pillar_H: negative LSODA warning count")

        amends = ph["amendments_closed"]
        require(len(amends) == len(set(amends)), "pillar_H: duplicate amendments_closed")

        if not h_completed:
            incomplete.append("pillar_H:incomplete")
        else:
            if ph["schema_v5_baseline_verdict"] != SCHEMA_PASS:
                obstructions.append(f"pillar_H:baseline_failed:{ph['schema_v5_baseline_verdict']}")
            if l7_wa > 0 or l7_wr > 0 or l7_gap > 0:
                obstructions.append(f"pillar_H:level7_defects_open(wa={l7_wa},wr={l7_wr},gap={l7_gap})")
            h_ok = (
                ph["schema_v5_baseline_verdict"] == SCHEMA_PASS
                and l5_cnt == 18
                and l4_cnt == 10
                and g02_cnt == 5
                and g02f_cnt == 1
                and ph["g02_pin_verifier_rejected"] is True
                and t38_cnt == 38
                and l6_cnt == 36
                and l6_spell == 3
                and tot_cnt == 108
                and l7_pass == 29
                and l7_wa == 0
                and l7_wr == 0
                and l7_gap == 0
                and comb_tot == 137
                and ph["rge_vl_coupled_pass"] is True
                and ph["rge_vl_corrupt_rejected"] is True
                and no22_w == 0
                and kin_w == 8
                and ph["regge_primary_recorded"] is True
                and ph["regge_audit_recorded"] is True
                and ph["single_branch_portable"] is True
                and gl_pins == 12
                and gl_decls == 320
                and gl_vbm == 0
                and set(amends) == set(DESIGN["pr104_amendments"])
            )
            checks["pillar_H"] = bool(h_ok)
            if not h_ok and not obstructions:
                incomplete.append("pillar_H:hardening_criteria_unmet")
    except (ValueError, KeyError, TypeError) as exc:
        schema_errors.append(str(exc))

    # --- Pillar B4a (exact Decimal bounds) ---
    try:
        b4a = record["pillar_B4a"]
        validate_schema_tree(b4a, PILLAR_B4A_SCHEMA, "pillar_B4a")
        a_completed = b4a["completed"]
        areas = b4a["areas_checked"]
        dims = b4a["dims_checked"]
        require(all(x > 0 for x in areas), "pillar_B4a.areas_checked nonpositive")
        require(all(x > 0 for x in dims), "pillar_B4a.dims_checked nonpositive")
        mats = b4a["matrices_compared"]
        skipped = b4a["skipped"]
        dps = b4a["mpmath_dps"]
        require(mats > 0 and skipped >= 0 and dps > 0, "pillar_B4a: nonpositive matrix/dps count or negative skipped")

        b4a_dec = {}
        for k in (
            "raw_max_evr_vs_evd",
            "unified_max_evr_vs_evd",
            "unified_max_evr_vs_evx",
            "unified_max_rel_vs_mp60",
            "dressing_max_abs_vs_mp60",
            "max_svd_unitarity_defect",
            "mp60_max_eigen_residual",
        ):
            val = to_decimal(b4a[k], f"pillar_B4a.{k}")
            require(val >= Decimal("0"), f"L7-05: pillar_B4a:{k}={val}<0 (non-negative norm violated)")
            b4a_dec[k] = val

        raw_cross = b4a_dec["raw_max_evr_vs_evd"]
        uni_evd = b4a_dec["unified_max_evr_vs_evd"]
        uni_evx = b4a_dec["unified_max_evr_vs_evx"]
        uni_mp60 = b4a_dec["unified_max_rel_vs_mp60"]
        dress_mp60 = b4a_dec["dressing_max_abs_vs_mp60"]
        svd_unit = b4a_dec["max_svd_unitarity_defect"]
        mp60_res = b4a_dec["mp60_max_eigen_residual"]

        cap_cross = to_decimal(tol["b4a_unified_cross_driver_max"])
        cap_mp60 = to_decimal(tol["b4a_unified_vs_mp60_rel_max"])
        cap_dress = to_decimal(tol["b4a_dressing_vs_mp60_abs_max"])
        cap_svd = to_decimal(tol["b4a_svd_unitarity_max"])
        cap_eig = to_decimal(tol["b4a_mp60_eigen_residual_max"])
        raw_lo = to_decimal(tol["b4a_raw_cross_driver_min"])
        raw_hi = to_decimal(tol["b4a_raw_cross_driver_max"])

        if not a_completed:
            incomplete.append("pillar_B4a:incomplete")
        else:
            if uni_evd >= cap_cross:
                obstructions.append(f"pillar_B4a:unified_evr_vs_evd={uni_evd}>={cap_cross}")
            if uni_evx >= cap_cross:
                obstructions.append(f"pillar_B4a:unified_evr_vs_evx={uni_evx}>={cap_cross}")
            if uni_mp60 >= cap_mp60:
                obstructions.append(f"pillar_B4a:unified_vs_mp60_rel={uni_mp60}>={cap_mp60}")
            if dress_mp60 >= cap_dress:
                obstructions.append(f"pillar_B4a:dressing_vs_mp60={dress_mp60}>={cap_dress}")
            if svd_unit >= cap_svd:
                obstructions.append(f"pillar_B4a:svd_unitarity={svd_unit}>={cap_svd}")
            if mp60_res >= cap_eig:
                obstructions.append(f"pillar_B4a:mp60_residual={mp60_res}>={cap_eig}")

            a_ok = (
                areas == DESIGN["b4a_spec"]["areas"]
                and dims == DESIGN["b4a_spec"]["dims"]
                and mats == 24
                and skipped == 0
                and dps == 60
                and raw_lo <= raw_cross <= raw_hi
                and uni_evd < cap_cross
                and uni_evx < cap_cross
                and uni_mp60 < cap_mp60
                and dress_mp60 < cap_dress
                and svd_unit < cap_svd
                and mp60_res < cap_eig
            )
            checks["pillar_B4a"] = bool(a_ok)
            if not a_ok and not any(o.startswith("pillar_B4a:") for o in obstructions):
                incomplete.append("pillar_B4a:spec_unmet")
    except (ValueError, KeyError, TypeError) as exc:
        schema_errors.append(str(exc))

    # --- Pillar B4b (exact Decimal bounds) ---
    try:
        b4b = record["pillar_B4b"]
        validate_schema_tree(b4b, PILLAR_B4B_SCHEMA, "pillar_B4b")
        b_completed = b4b["completed"]
        cfgs = b4b["configs_checked"]
        rots = b4b["rotations_per_config"]
        total_pairs = b4b["total_rotated_pairs"]
        require(cfgs > 0 and rots > 0 and total_pairs > 0, "L05: nonpositive B4b sample counts")
        require(
            total_pairs == cfgs * rots == tol["b4b_total_rotated_pairs"],
            f"L05: total_rotated_pairs={total_pairs} != configs({cfgs})*rotations({rots}) != 512",
        )
        raw_flip = b4b["raw_step7_all_flip_sign"]
        ent_pins = b4b["gigalean_entropy_pins_verified"]
        require(0 <= ent_pins <= 3, f"pillar_B4b: gigalean_entropy_pins_verified={ent_pins} out of [0, 3]")

        td_upper = to_decimal(tol["b4b_trace_distance_upper"])
        ent_upper = to_decimal(tol["b4b_entropy_ablation_upper"])
        spread_cap = to_decimal(tol["b4b_invariant_max_spread"])
        ablation_min = to_decimal(tol["b4b_ablation_signal_min"])

        spreads_dec = {}
        for obs in ("spectrum", "renyi2", "mutual_info", "trace_distance"):
            val = to_decimal(b4b["max_spreads"][obs], f"pillar_B4b.max_spreads.{obs}")
            require(val >= Decimal("0"), f"L7-05: pillar_B4b:spread_{obs}={val}<0 (non-negative norm violated)")
            if obs == "trace_distance":
                require(val <= td_upper, f"pillar_B4b:spread_trace_distance={val}>2.0 (trace norm domain violated)")
            spreads_dec[obs] = val

        min_td = to_decimal(b4b["min_trace_distance_ablation"], "min_trace_distance_ablation")
        min_r2 = to_decimal(b4b["min_renyi2_ablation"], "min_renyi2_ablation")
        min_mi = to_decimal(b4b["min_mutual_info_ablation"], "min_mutual_info_ablation")
        require(
            Decimal("0") <= min_td <= td_upper,
            f"L04: pillar_B4b:min_trace_distance_ablation={min_td} outside density-operator trace-norm [0, 2]",
        )
        require(
            Decimal("0") <= min_r2 <= ent_upper,
            f"pillar_B4b:min_renyi2_ablation={min_r2} outside 8-qubit entropy bound [0, 8 ln 2]",
        )
        require(
            Decimal("0") <= min_mi <= ent_upper,
            f"pillar_B4b:min_mutual_info_ablation={min_mi} outside 8-qubit mutual-info bound [0, 8 ln 2]",
        )

        if not b_completed:
            incomplete.append("pillar_B4b:incomplete")
        else:
            for obs, val in spreads_dec.items():
                if val >= spread_cap:
                    obstructions.append(f"pillar_B4b:spread_{obs}={val}>={spread_cap}")
            if min(min_td, min_r2, min_mi) <= Decimal("0"):
                obstructions.append("pillar_B4b:nonpositive_ablation_signal")

            b_ok = (
                cfgs == tol["b4b_configs_count"]
                and rots >= tol["b4b_rotations_min"]
                and total_pairs == tol["b4b_total_rotated_pairs"]
                and raw_flip is True
                and all(spreads_dec[k] < spread_cap for k in MAX_SPREADS_KEYS)
                and min_td >= ablation_min
                and min_r2 >= ablation_min
                and min_mi >= ablation_min
                and ent_pins >= tol["b4b_gigalean_entropy_pins_min"]
            )
            checks["pillar_B4b"] = bool(b_ok)
            if not b_ok and not any(o.startswith("pillar_B4b:") for o in obstructions):
                incomplete.append("pillar_B4b:spec_unmet")
    except (ValueError, KeyError, TypeError) as exc:
        schema_errors.append(str(exc))

    # --- Pillar B4c (exact Decimal bounds: closes L7-05 & L7-18) ---
    try:
        b4c = record["pillar_B4c"]
        validate_schema_tree(b4c, PILLAR_B4C_SCHEMA, "pillar_B4c")
        c_completed = b4c["completed"]
        sectors = b4c["sectors"]
        require(len(sectors) == len(set(sectors)), "pillar_B4c.sectors duplicated")
        kpts = b4c["kinematic_points"]
        mr_rows = b4c["multi_regge_rows"]
        require(kpts > 0 and mr_rows > 0, "pillar_B4c: nonpositive kinematic/MRK counts")
        exact_cons = b4c["exact_momentum_conservation_and_onshell"]

        res_checks = [
            ("ward_diffeo_max", to_decimal(tol["b4c_ward_max"])),
            ("ward_u1_max", to_decimal(tol["b4c_ward_max"])),
            ("klt_basis_max", to_decimal(tol["b4c_klt_basis_max"])),
            ("soft_weinberg_max", to_decimal(tol["b4c_single_soft_weinberg_max"])),
            ("soft_cs_max", to_decimal(tol["b4c_single_soft_cs_max"])),
            ("soft_low_max", to_decimal(tol["b4c_single_soft_low_max"])),
            ("double_soft_simul_pp_max", to_decimal(tol["b4c_double_soft_simultaneous_max"])),
            ("double_soft_simul_mp_max", to_decimal(tol["b4c_double_soft_simultaneous_max"])),
            ("double_soft_consec_pp_max", to_decimal(tol["b4c_double_soft_consecutive_max"])),
            ("double_soft_consec_mp_max", to_decimal(tol["b4c_double_soft_consecutive_max"])),
            ("collinear_2to1_max", to_decimal(tol["b4c_collinear_2to1_max"])),
            ("collinear_3to2_max", to_decimal(tol["b4c_collinear_3to2_max"])),
            ("pole_3particle_max", to_decimal(tol["b4c_pole_3particle_max"])),
        ]
        res_dec = {}
        for key, _ceiling in res_checks:
            val = to_decimal(b4c[key], f"pillar_B4c.{key}")
            require(val >= Decimal("0"), f"L7-05/L01: pillar_B4c:{key}={val}<0 (non-negative norm violated)")
            res_dec[key] = val

        mr_max = to_decimal(b4c["multi_regge_max_slope"], "pillar_B4c.multi_regge_max_slope")
        mr_lo = to_decimal(tol["b4c_multi_regge_slope_lower_exclusive"])
        mr_ceil = to_decimal(tol["b4c_multi_regge_slope_ceiling"])
        require(
            mr_max > mr_lo,
            f"L02: pillar_B4c:multi_regge_max_slope={mr_max}<=0 (near-forward graviton grid maximum must be > 0)",
        )

        if not c_completed:
            incomplete.append("pillar_B4c:incomplete")
        else:
            all_res_ok = True
            for key, ceiling in res_checks:
                val = res_dec[key]
                if val > ceiling:
                    all_res_ok = False
                    obstructions.append(f"pillar_B4c:{key}={val}>{ceiling}")
            if mr_max >= mr_ceil:
                obstructions.append(f"pillar_B4c:multi_regge_max_slope={mr_max}>={mr_ceil}")

            c_ok = (
                set(sectors) == set(tol["b4c_sectors"])
                and kpts >= tol["b4c_min_kinematic_points"]
                and exact_cons is True
                and mr_rows >= tol["b4c_multi_regge_min_rows"]
                and all_res_ok
                and mr_max < mr_ceil
            )
            checks["pillar_B4c"] = bool(c_ok)
            if not c_ok and not any(o.startswith("pillar_B4c:") for o in obstructions):
                incomplete.append("pillar_B4c:spec_unmet")
    except (ValueError, KeyError, TypeError) as exc:
        schema_errors.append(str(exc))

    # --- Spark Custody ---
    try:
        sp = record["spark_custody"]
        validate_schema_tree(sp, SPARK_CUSTODY_SCHEMA, "spark_custody")
        run_id = require_uuid(sp["runId"], "L06: spark_custody.runId")
        require(run_id in sp_lim["authorized_run_ids"], f"L06: unauthorized spark_custody.runId={run_id}")
        paid = sp["paid_usd"]
        gz_b = sp["archive_gzip_bytes"]
        workers = sp["workers"]
        blas_t = sp["openblas_num_threads"]
        omp_t = sp["omp_num_threads"]
        mem_kib = sp["mem_available_kib"]
        rss_b = sp["rss_peak_bytes"]
        trans_ok = sp["transport_verified"]
        require(paid >= 0 and gz_b > 0 and workers > 0 and blas_t > 0 and omp_t > 0 and mem_kib > 0 and rss_b > 0,
                "spark_custody: nonpositive custody metric")

        sp_ok = (
            sp["host"] == sp_lim["host"]
            and sp["architecture"] == sp_lim["architecture"]
            and paid == sp_lim["paid_usd"]
            and gz_b < sp_lim["max_archive_gzip_bytes_exclusive"]
            and workers <= sp_lim["max_workers"]
            and blas_t == sp_lim["openblas_num_threads"]
            and omp_t == sp_lim["omp_num_threads"]
            and mem_kib >= sp_lim["min_mem_available_kib"]
            and rss_b <= sp_lim["max_rss_bytes"]
            and trans_ok is True
        )
        checks["spark_custody"] = bool(sp_ok)
        if not sp_ok:
            incomplete.append("spark_custody:unmet")
    except (ValueError, KeyError, TypeError) as exc:
        schema_errors.append(str(exc))

    # --- Explicit PR-Family Custody Binding (L7-29) ---
    try:
        _verify_pr_family_custody(record, exact_anchors=exact_custody)
        checks["b4_custody"] = True
    except (ValueError, KeyError, TypeError) as exc:
        schema_errors.append(str(exc))

    # --- Mandatory GigaLean Pin Ledger + Card Pin Digest Cross-Binding (L7-16 & L7-17) ---
    try:
        resolved_gl_bytes = gigalean_bytes
        if resolved_gl_bytes is None and gigalean_path is not None:
            gp = Path(gigalean_path)
            require(gp.is_file(), f"L7-16: GigaLean pin ledger file missing: {gp.name}")
            resolved_gl_bytes = gp.read_bytes()
        resolved_card = card
        if resolved_card is None:
            if card_bytes is not None:
                resolved_card = parse(card_bytes)
            elif card_path is not None:
                cp = Path(card_path)
                require(cp.is_file(), f"L7-17: card file missing: {cp.name}")
                resolved_card = parse(cp.read_bytes())
        _verify_mandatory_gigalean_and_card_binding(
            record,
            gigalean_bytes=resolved_gl_bytes,
            gigalean=gigalean,
            card=resolved_card,
            gl_summary=gl_summary,
            exact_pin_counts=exact_custody,
        )
        checks["gigalean_binding"] = True
    except (ValueError, KeyError, TypeError, json.JSONDecodeError, OSError) as exc:
        schema_errors.append(str(exc))

    # --- Figures ---
    try:
        fg = record["figures"]
        validate_schema_tree(fg, FIGURES_SCHEMA, "figures")
        fg_cnt = fg["count"]
        require(fg_cnt >= 0, "figures.count < 0")
        fg_ok = (
            fg_cnt >= DESIGN["figures"]["min_count"]
            and fg["all_arial_only"] is True
            and fg["all_300_dpi"] is True
            and fg["all_svg_present"] is True
            and fg["zero_banned_pdf_tokens"] is True
            and fg["zero_raster_images_in_pdf"] is True
            and fg["visually_inspected"] is True
        )
        checks["figures"] = bool(fg_ok)
        if not fg_ok:
            incomplete.append("figures:unmet")
    except (ValueError, KeyError, TypeError) as exc:
        schema_errors.append(str(exc))

    # --- Lean 4.36.0 Certificate (L7-14 authoritative pin + live execution) ---
    try:
        if skip_live_lean:
            validate_schema_tree(record["lean_certificate"], LEAN_AUDIT_SCHEMA, "lean_certificate")
        else:
            verify_lean_audit_v5_v4(
                record["lean_certificate"],
                lean_source_path=lean_source_path,
                lean_source_bytes=lean_source_bytes,
                min_theorems=DESIGN["lean"]["min_theorems"],
                canonical_cert_id=canonical_cert_id,
                repo=repo,
            )
        checks["lean_certificate"] = True
    except (ValueError, KeyError, TypeError, subprocess.SubprocessError) as exc:
        schema_errors.append(str(exc))

    if schema_errors:
        verdict = SCHEMA_REJECT
    elif obstructions:
        verdict = "OBSTRUCTED"
    elif all(checks.values()):
        verdict = SCHEMA_PASS
    else:
        verdict = "PARTIAL_V4"

    return {
        "track": DESIGN["track"],
        "schema": DESIGN["schema"],
        "schema_revision": DESIGN["schema_revision"],
        "gate_mode": gate_mode,
        "verdict": verdict,
        "checks": checks,
        "schema_errors": schema_errors,
        "obstructions": obstructions,
        "incomplete": incomplete,
    }


def reduce_wave55_v4(
    record: dict,
    *,
    lean_source_path: Path | None = None,
    lean_source_bytes: bytes | None = None,
    gigalean_path: Path | None = None,
    gigalean_bytes: bytes | None = None,
    gigalean: dict | None = None,
    card_path: Path | None = None,
    card_bytes: bytes | None = None,
    card: dict | None = None,
    canonical_cert_id: str | None = None,
    repo: Path | None = None,
) -> dict:
    """Public fail-closed custody-bound single-record reducer (enforces L7-14, L7-16/17, L7-29, L7-05/18)."""
    return _reduce_wave55_v4_impl(
        record,
        lean_source_path=lean_source_path,
        lean_source_bytes=lean_source_bytes,
        gigalean_path=gigalean_path,
        gigalean_bytes=gigalean_bytes,
        gigalean=gigalean,
        card_path=card_path,
        card_bytes=card_bytes,
        card=card,
        exact_custody=True,
        skip_live_lean=False,
        canonical_cert_id=canonical_cert_id,
        repo=repo,
    )


def reduce_threshold_gate_v4(
    record: dict,
    *,
    lean_source_path: Path | None = None,
    lean_source_bytes: bytes | None = None,
    gigalean_path: Path | None = None,
    gigalean_bytes: bytes | None = None,
    gigalean: dict | None = None,
    card_path: Path | None = None,
    card_bytes: bytes | None = None,
    card: dict | None = None,
    canonical_cert_id: str | None = None,
    repo: Path | None = None,
) -> dict:
    """Exact-Decimal physical gate-boundary reducer (still enforces L7-14, L7-16/17, L7-29 cross-family rejection)."""
    return _reduce_wave55_v4_impl(
        record,
        lean_source_path=lean_source_path,
        lean_source_bytes=lean_source_bytes,
        gigalean_path=gigalean_path,
        gigalean_bytes=gigalean_bytes,
        gigalean=gigalean,
        card_path=card_path,
        card_bytes=card_bytes,
        card=card,
        exact_custody=False,
        skip_live_lean=False,
        canonical_cert_id=canonical_cert_id,
        repo=repo,
    )


def reduce_master_rollup_v4(
    groups: dict[str, bool],
    verified_prs: list[int],
    ledger: dict,
    *,
    boundary_4_invariants: dict,
    boundary_4_checks: dict,
    schema_v4_verdict: str,
    level7_outcomes: dict,
) -> str:
    """Deterministically reduce reconciled Waves 1-55 Master Rollup (PR #103..#122)."""
    r_cfg = DESIGN["rollup"]
    c_cfg = r_cfg["lean_census_contract"]
    b4_cfg = r_cfg["boundary_4_contract"]

    required_groups = r_cfg["required_groups"]
    groups_ok = all(groups.get(g) is True for g in required_groups)
    prs_ok = (
        isinstance(verified_prs, list)
        and all(type(x) is int for x in verified_prs)
        and len(verified_prs) == len(r_cfg["required_prs"])
        and set(verified_prs) == set(r_cfg["required_prs"])
    )

    before_103 = ledger.get("before_103")
    d_103_120 = ledger.get("delta_103_to_120")
    at_120 = ledger.get("at_120")
    d_121 = ledger.get("delta_121")
    d_122 = ledger.get("delta_122")
    base = ledger.get("base")
    hist_delta = ledger.get("historical_unmerged_entry_delta")
    hist_tally = ledger.get("historical_ledger_tally")
    new_cnt = ledger.get("new")
    total = ledger.get("total")
    ledger_ok = (
        all(type(x) is int for x in (before_103, d_103_120, at_120, d_121, d_122, base, hist_delta, hist_tally, new_cnt, total))
        and before_103 == c_cfg["before_103"] == 8792
        and d_103_120 == c_cfg["delta_103_to_120"] == 509
        and at_120 == c_cfg["at_120"] == 9301
        and before_103 + d_103_120 == at_120
        and d_121 == c_cfg["delta_121"] == 0
        and d_122 == c_cfg["delta_122"] == 24
        and base == c_cfg["at_122_base"] == 9325
        and at_120 + d_121 + d_122 == base
        and hist_delta == c_cfg["historical_unmerged_entry_delta"] == 18
        and hist_tally == c_cfg["historical_ledger_tally_at_122"] == 9343
        and base + hist_delta == hist_tally
        and new_cnt >= c_cfg["minimum_new_theorems"]
        and total == base + new_cnt
        and ledger.get("pr_delta_reconciles") is True
    )

    try:
        blas_abs = to_decimal(boundary_4_invariants.get("blas_max_abs"))
        blas_rel = to_decimal(boundary_4_invariants.get("reference_max_rel"))
        b4_ok = (
            type(boundary_4_invariants.get("amplitude_external_legs")) is int
            and boundary_4_invariants["amplitude_external_legs"] == b4_cfg["amplitude_external_legs"] == 6
            and type(boundary_4_invariants.get("amplitude_kinematic_points")) is int
            and boundary_4_invariants["amplitude_kinematic_points"] == b4_cfg["amplitude_kinematic_points"] == 8
            and boundary_4_checks.get("eight_external_legs_mhv_nmhv") is False
            and boundary_4_checks.get("six_external_legs_eight_kinematic_configs") is True
            and boundary_4_checks.get("full_precision_blas_bounds") is True
            and blas_abs == Decimal(b4_cfg["blas_max_abs_exact"])
            and blas_abs <= Decimal(b4_cfg["blas_max_abs_bound"])
            and blas_rel == Decimal(b4_cfg["reference_max_rel_exact"])
            and blas_rel <= Decimal(b4_cfg["reference_max_rel_bound"])
        )
    except ValueError:
        b4_ok = False

    schema_ok = (
        schema_v4_verdict == SCHEMA_PASS
        and level7_outcomes.get("total") == 29
        and level7_outcomes.get("holds") == 29
        and level7_outcomes.get("wrong_acceptance") == 0
        and level7_outcomes.get("wrong_rejection") == 0
        and level7_outcomes.get("binding_gap") == 0
    )

    if groups_ok and prs_ok and ledger_ok and b4_ok and schema_ok:
        return ROLLUP_PASS
    return ROLLUP_REJECT


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", type=Path)
    parser.add_argument("--lean-source", type=Path, default=None)
    parser.add_argument("--gigalean-pins", type=Path, default=None)
    parser.add_argument("--card", type=Path, default=None)
    parser.add_argument("--threshold-gate", action="store_true",
                        help="Evaluate exact-Decimal tolerance gates while still enforcing L7-14, L7-16/17, and L7-29 cross-family rejection.")
    args = parser.parse_args()
    try:
        parsed = parse(args.record.read_bytes())
        fn = reduce_threshold_gate_v4 if args.threshold_gate else reduce_wave55_v4
        result = fn(
            parsed,
            lean_source_path=args.lean_source,
            gigalean_path=args.gigalean_pins,
            card_path=args.card,
        )
    except (ValueError, KeyError, TypeError, json.JSONDecodeError, OSError) as exc:
        result = {
            "track": DESIGN["track"],
            "schema": DESIGN["schema"],
            "schema_revision": DESIGN["schema_revision"],
            "gate_mode": "threshold_gate" if args.threshold_gate else "custody_bound",
            "verdict": SCHEMA_REJECT,
            "checks": {},
            "schema_errors": [str(exc)],
            "obstructions": [],
            "incomplete": [],
        }
    print(json.dumps(result, indent=2, sort_keys=True))
