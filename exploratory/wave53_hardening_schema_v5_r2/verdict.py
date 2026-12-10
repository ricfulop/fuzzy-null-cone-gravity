"""Frozen Task-0 Schema v5 v2 fail-closed verifier and Wave 53 Track 1R verdict reducer."""
from __future__ import annotations

import argparse
from base64 import b64decode
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path
import re
import subprocess
import zlib

HERE = Path(__file__).resolve().parent
DESIGN = json.loads((HERE / "design_gate.json").read_bytes())
SCHEMA_PASS = DESIGN["schema_v5_pass"]
SCHEMA_REJECT = DESIGN["schema_v5_reject"]
ALLOWED_VERDICTS = tuple(DESIGN["allowed_verdicts"])
ALLOWED_GIGALEAN_ROLES = frozenset(DESIGN["allowed_gigalean_roles"])
ALLOWED_HEAD_STATUSES = frozenset(DESIGN["allowed_gigalean_head_statuses"])
HEX64_RE = re.compile(r"^[a-f0-9]{64}$")
HEX40_RE = re.compile(r"^[a-f0-9]{40}$")
UUID_RE = re.compile(r"^[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}$")
NIL_UUID = "00000000-0000-0000-0000-000000000000"
MP_GEV = 2.43536e18

# --- Strict closed key sets (fail closed on ANY unknown OR omitted key) ---
RECORD_KEYS = frozenset({
    "baseline_commit",
    "figures",
    "lean_certificate",
    "pillar_B4a",
    "pillar_B4b",
    "pillar_B4c",
    "pillar_H",
    "schema",
    "schema_revision",
    "spark_custody",
    "track",
})
PILLAR_H_KEYS = frozenset({
    "amendments_closed",
    "completed",
    "g02_pin_verifier_rejected",
    "g02_variants_rejected_count",
    "gigalean_advanced_heads_preserved",
    "gigalean_exact_heads",
    "gigalean_pins_verified",
    "gigalean_total_declarations",
    "gigalean_vbm_writes",
    "level4_rejected_count",
    "level5_rejected_count",
    "lsoda_kinetic_warnings",
    "lsoda_no2to2_warnings",
    "pr103_tampers_rejected_count",
    "regge_audit_recorded",
    "regge_primary_recorded",
    "rge_vl_corrupt_rejected",
    "rge_vl_coupled_pass",
    "schema_v5_baseline_verdict",
    "single_branch_portable",
    "total_rejections_count",
})
PILLAR_B4A_KEYS = frozenset({
    "areas_checked",
    "completed",
    "dims_checked",
    "dressing_max_abs_vs_mp60",
    "matrices_compared",
    "max_svd_unitarity_defect",
    "mp60_max_eigen_residual",
    "mpmath_dps",
    "raw_max_evr_vs_evd",
    "skipped",
    "unified_max_evr_vs_evd",
    "unified_max_evr_vs_evx",
    "unified_max_rel_vs_mp60",
})
PILLAR_B4B_KEYS = frozenset({
    "completed",
    "configs_checked",
    "gigalean_entropy_pins_verified",
    "max_spreads",
    "min_mutual_info_ablation",
    "min_renyi2_ablation",
    "min_trace_distance_ablation",
    "raw_step7_all_flip_sign",
    "rotations_per_config",
    "total_rotated_pairs",
})
MAX_SPREADS_KEYS = frozenset({"mutual_info", "renyi2", "spectrum", "trace_distance"})
PILLAR_B4C_KEYS = frozenset({
    "collinear_2to1_max",
    "collinear_3to2_max",
    "completed",
    "double_soft_consec_mp_max",
    "double_soft_consec_pp_max",
    "double_soft_simul_mp_max",
    "double_soft_simul_pp_max",
    "exact_momentum_conservation_and_onshell",
    "kinematic_points",
    "klt_basis_max",
    "multi_regge_max_slope",
    "multi_regge_rows",
    "pole_3particle_max",
    "sectors",
    "soft_cs_max",
    "soft_low_max",
    "soft_weinberg_max",
    "ward_diffeo_max",
    "ward_u1_max",
})
SPARK_CUSTODY_KEYS = frozenset({
    "architecture",
    "archive_gzip_bytes",
    "host",
    "mem_available_kib",
    "omp_num_threads",
    "openblas_num_threads",
    "paid_usd",
    "rss_peak_bytes",
    "runId",
    "transport_verified",
    "workers",
})
FIGURES_KEYS = frozenset({
    "all_300_dpi",
    "all_arial_only",
    "count",
    "visually_inspected",
    "zero_banned_pdf_tokens",
    "zero_raster_images_in_pdf",
})
LEAN_AUDIT_KEYS = frozenset({
    "axioms",
    "external_imports",
    "mutations",
    "semantic_mutations_killed",
    "sorry",
    "source_sha256",
    "theorems",
    "version",
    "warnings",
})
LEAN_MUTATION_ENTRY_KEYS = frozenset({"mutation", "original", "rejected"})

GIGALEAN_TOP_V1_KEYS = frozenset({
    "corpus_stats",
    "endpoint",
    "mode",
    "own_repo_index_disclosure",
    "records",
    "schema",
    "vbm_writes_performed",
})
GIGALEAN_TOP_V2_KEYS = GIGALEAN_TOP_V1_KEYS | frozenset({
    "head_drift_summary",
    "schema_revision",
})
GIGALEAN_RECORD_V1_KEYS = frozenset({
    "axiom_count",
    "custom_axioms",
    "declaration_count",
    "declarations",
    "declarations_sha256",
    "module",
    "own_blob_status",
    "path",
    "repo",
    "role",
    "sha",
    "sorry_count",
    "theorem_names",
    "url",
})
GIGALEAN_RECORD_V2_KEYS = GIGALEAN_RECORD_V1_KEYS | frozenset({
    "head_status",
    "pinned_head_sha",
})
GIGALEAN_DECL_KEYS = frozenset({"kind", "name", "signature_sha256"})
GIGALEAN_STATS_KEYS = frozenset({
    "checked_at_utc",
    "lean4_total_files",
    "total_formalized_papers",
    "total_repositories",
})
GIGALEAN_HEAD_SUMMARY_KEYS = frozenset({
    "advanced_signature_preserved_count",
    "exact_head_count",
    "policy",
    "total_pins",
})
GIGALEAN_DISCLOSURE_V1_KEYS = frozenset({
    "all_four_files_byte_identical_to_pr104",
    "indexed_head_sha",
    "repo",
    "target_baseline_sha",
})
GIGALEAN_DISCLOSURE_V2_KEYS = frozenset({
    "all_four_files_byte_identical_to_baseline",
    "indexed_head_sha",
    "repo",
    "target_baseline_sha",
})

CARD_V4_KEYS = frozenset({
    "baseline",
    "calibration",
    "canonical_parameters",
    "model",
    "model_type",
    "parameter_sha256",
    "pillars",
    "provenance",
    "quarantine",
    "regulators",
    "schema",
    "spark",
    "spark_replay_summary",
    "track",
    "uv_spectrum",
})
CARD_V5_V1_KEYS = CARD_V4_KEYS | frozenset({
    "gigalean_v5_summary",
    "lsoda_attribution",
    "portability",
    "rge_vl_tolerance_reconciliation",
})
CARD_V5_V2_KEYS = CARD_V5_V1_KEYS | frozenset({
    "level5_r2_closure",
    "schema_revision",
})
CARD_PROVENANCE_ENTRY_KEYS = frozenset({"commit", "pr", "source_keys"})
CARD_QUARANTINE_KEYS = frozenset({"Theorem_A_finite_shell_UV_edge", "W4_structural_walls", "moonshot", "scope"})
CARD_CALIBRATION_KEYS = frozenset({
    "Cinf_W292_GeV",
    "Cinf_W411_GeV",
    "MP_GeV",
    "SM48_W",
    "W48_W292_GeV",
    "W48_W411_GeV",
    "unified_W",
})
CARD_SPARK_SUMMARY_KEYS = frozenset({
    "AMD01_total",
    "horizon_roots",
    "no_2to2_LSODA_fallback_calls",
    "points",
    "stages",
})
CARD_LSODA_KEYS = frozenset({
    "attribution_summary",
    "five_solver_max_rel_spread",
    "kinetic_fortran_lsoda_warnings",
    "kinetic_x0_frag_ln_z",
    "no_2to2_fortran_lsoda_warnings",
    "pr103_no_2to2_bdf_to_lsoda_fallback_calls",
    "radau_ultra_no2to2_T_frag_GeV",
    "wave52_audit_analytical_plateau_fallback_calls",
})
CARD_LEVEL5_R2_KEYS = frozenset({
    "g02_rejected",
    "level4_rejected",
    "level5_rejected",
    "pr103_tampers_rejected",
    "pr107_physics_passed",
    "pr109_physics_passed",
    "total_rejected",
})

FIG_PR103_TOP_KEYS = frozenset({
    "01_scale_and_species",
    "02_cavity_and_page",
    "03_regge_and_klt",
    "04_desert_grid",
    "05_reheating_and_walls",
})
FIG_PR107_TOP_KEYS = frozenset({
    "01_schema_v5_hardening",
    "02_b4a_blas_svd_unification",
    "03_b4b_page_invariants",
    "04_b4c_6pt_klt_multiregge",
    "pr103_anchors",
})
FIG_R2_TOP_KEYS = frozenset({
    "01_rejection_matrix_71",
    "02_domain_bounds_and_schema",
    "03_gigalean_and_lean_audit",
    "04_b4c_6pt_klt_multiregge",
    "pr103_anchors",
})
FIG_ANCHOR_KEYS = frozenset({
    "a13_root_mass_over_MP",
    "no_2to2_control_ratio",
    "proton_floor_GeV",
    "regge_audit_max",
    "regge_primary_max",
})
FIG_PR107_B4C_KEYS = frozenset({"mrk_curves", "mrk_max_slope", "mrk_rows_total", "residuals"})
FIG_R2_B4C_KEYS = frozenset({
    "klt_basis_max",
    "mrk_max_slope",
    "mrk_max_slope_pr109",
    "mrk_rows_total",
    "ward_diffeo_max",
    "ward_u1_max",
})


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def is_exact_int(value) -> bool:
    return type(value) is int


def is_real_num(value) -> bool:
    return type(value) in (int, float) and math.isfinite(value)


def require_bool(value, label: str) -> bool:
    require(type(value) is bool, f"{label} must be bool")
    return value


def require_exact_int(value, label: str) -> int:
    require(type(value) is int, f"{label} must be exact int (not bool/float)")
    return value


def require_exact_keys(mapping, allowed: frozenset[str], label: str) -> None:
    require(isinstance(mapping, dict), f"{label} must be a dict")
    actual = set(mapping.keys())
    extra = sorted(actual - allowed)
    missing = sorted(allowed - actual)
    require(not extra, f"{label} unexpected keys: {extra}")
    require(not missing, f"{label} missing required keys: {missing}")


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


def finite_tree(value, *, no_null: bool = False) -> None:
    if isinstance(value, dict):
        for item in value.values():
            finite_tree(item, no_null=no_null)
    elif isinstance(value, list):
        for item in value:
            finite_tree(item, no_null=no_null)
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
    value = json.loads(blob, object_pairs_hook=_unique_pairs)
    finite_tree(value)
    return value


def canonical(value) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def digest(blob: bytes) -> str:
    return sha256(blob).hexdigest()


def close(archived, fresh, label: str, *, rel: float = 2e-8, absolute: float = 0.0) -> None:
    require(
        is_real_num(archived)
        and is_real_num(fresh)
        and math.isclose(archived, fresh, rel_tol=rel, abs_tol=absolute),
        label,
    )


def hygiene(root: Path) -> None:
    forbidden = [bytes(codes) for codes in DESIGN["forbidden_byte_sequences"]]
    for path in sorted(Path(root).rglob("*")):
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


def verify_gigalean_payload_v2(
    gigalean: dict,
    *,
    expected_roles: set[str] | None = None,
    allow_live_unlisted_advanced_head: bool = False,
) -> dict:
    """Strictly verify read-only GigaLean pins with closed key sets and separated head-drift policy.

    Closes L10 (declaration_count == len(declarations) > 0), L11 (strict role allow-list),
    L12 (strict closed key set rejecting extra head_sha injection), L15, and G02a..G02e.
    """
    require(isinstance(gigalean, dict), "gigalean payload must be a dict")
    finite_tree(gigalean, no_null=True)

    is_v2 = "schema_revision" in gigalean
    if is_v2:
        require_exact_keys(gigalean, GIGALEAN_TOP_V2_KEYS, "gigalean v2 payload")
        require(require_exact_int(gigalean["schema"], "gigalean.schema") == 5, "gigalean schema != 5")
        require(require_exact_int(gigalean["schema_revision"], "gigalean.schema_revision") == 2,
                "gigalean schema_revision != 2")
    else:
        require_exact_keys(gigalean, GIGALEAN_TOP_V1_KEYS, "gigalean v1 payload")
        require(require_exact_int(gigalean["schema"], "gigalean.schema") == 5, "gigalean schema != 5")

    require(gigalean["endpoint"] == "https://api.gigalean.org/api/v1/decls", "gigalean endpoint mismatch")
    require(gigalean["mode"] == "read_only_get_only", "gigalean mode must be read_only_get_only")
    require(require_exact_int(gigalean["vbm_writes_performed"], "gigalean.vbm_writes_performed") == 0,
            "gigalean VBM writes must be zero")

    stats = gigalean["corpus_stats"]
    require_exact_keys(stats, GIGALEAN_STATS_KEYS, "gigalean.corpus_stats")
    require(isinstance(stats["checked_at_utc"], str) and bool(stats["checked_at_utc"].strip()),
            "gigalean checked_at_utc empty")
    for k in ("lean4_total_files", "total_formalized_papers", "total_repositories"):
        require(require_exact_int(stats[k], f"gigalean.corpus_stats.{k}") > 0, f"nonpositive {k}")

    disc = gigalean["own_repo_index_disclosure"]
    require_exact_keys(
        disc,
        GIGALEAN_DISCLOSURE_V2_KEYS if is_v2 else GIGALEAN_DISCLOSURE_V1_KEYS,
        "gigalean.own_repo_index_disclosure",
    )
    require(disc["repo"] == "ricfulop/fuzzy-null-cone-gravity", "gigalean disclosure repo mismatch")
    require_nondegenerate_hex(disc["target_baseline_sha"], 40, "gigalean.disclosure.target_baseline_sha")
    require(isinstance(disc["indexed_head_sha"], list) and len(disc["indexed_head_sha"]) >= 1,
            "gigalean indexed_head_sha missing")
    for s in disc["indexed_head_sha"]:
        require_nondegenerate_hex(s, 40, "gigalean.disclosure.indexed_head_sha")
    byte_id_key = "all_four_files_byte_identical_to_baseline" if is_v2 else "all_four_files_byte_identical_to_pr104"
    require(require_bool(disc[byte_id_key], f"gigalean.disclosure.{byte_id_key}") is True,
            "own-repo files must be byte-identical to baseline")

    records = gigalean["records"]
    require(isinstance(records, list) and len(records) > 0, "gigalean records missing")

    if expected_roles is not None:
        require(set(expected_roles) <= ALLOWED_GIGALEAN_ROLES, f"unknown expected_roles: {expected_roles}")
    pins = [
        pin for pin in DESIGN["gigalean_pins"]
        if expected_roles is None or pin["role"] in expected_roles
    ]
    require(len(records) == len(pins), f"gigalean record count mismatch: {len(records)} != {len(pins)}")

    rec_allowed = GIGALEAN_RECORD_V2_KEYS if is_v2 else GIGALEAN_RECORD_V1_KEYS
    by_key = {}
    for idx, row in enumerate(records):
        require_exact_keys(row, rec_allowed, f"gigalean record[{idx}]")
        key = (row["repo"], row["path"])
        require(key not in by_key, f"duplicate gigalean record key: {key}")
        by_key[key] = row

    total_decls = 0
    exact_heads = 0
    advanced_heads = 0
    for pin in pins:
        key = (pin["repo"], pin["path"])
        require(key in by_key, f"missing gigalean pin: {key}")
        row = by_key[key]

        # L11: strict role allow-list and exact pin role binding
        role = row["role"]
        require(isinstance(role, str) and role in ALLOWED_GIGALEAN_ROLES,
                f"L11: disallowed gigalean role {role!r} for {pin['path']}")
        require(role == pin["role"], f"L11: gigalean role mismatch for {pin['path']}: {role!r} != {pin['role']!r}")

        # SHA & URL & head-drift separation (closes G02e and L12 while cleanly supporting upstream head drift)
        sha = require_nondegenerate_hex(row["sha"], 40, f"gigalean sha for {pin['path']}")
        expected_url = f"https://github.com/{pin['repo']}/blob/{sha}/{pin['path']}"
        require(row["url"] == expected_url, f"gigalean url mismatch for {pin['path']}")

        if is_v2:
            pinned_sha = require_nondegenerate_hex(
                row["pinned_head_sha"], 40, f"gigalean pinned_head_sha for {pin['path']}"
            )
            require(pinned_sha == pin["head_sha"], f"gigalean pinned_head_sha anchor mismatch for {pin['path']}")
            status = row["head_status"]
            require(isinstance(status, str) and status in ALLOWED_HEAD_STATUSES,
                    f"invalid gigalean head_status {status!r} for {pin['path']}")
            if status == "exact":
                require(sha == pin["head_sha"], f"G02e: head_status='exact' but sha != pinned for {pin['path']}")
                exact_heads += 1
            else:
                require(sha != pin["head_sha"], f"head_status='advanced_signature_preserved' but sha == pinned for {pin['path']}")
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
        require(require_exact_int(row["sorry_count"], f"sorry_count:{pin['path']}") == 0,
                f"gigalean nonzero sorry_count for {pin['path']}")
        require(require_exact_int(row["axiom_count"], f"axiom_count:{pin['path']}") == 0,
                f"gigalean nonzero axiom_count for {pin['path']}")
        custom_ax = row["custom_axioms"]
        require(isinstance(custom_ax, list) and len(custom_ax) == 0, f"gigalean custom axioms for {pin['path']}")

        # L10: strict cross-bind declaration_count == len(declarations) > 0 == pin["declaration_count"]
        decls = row["declarations"]
        decl_count = require_exact_int(row["declaration_count"], f"L10: declaration_count:{pin['path']}")
        require(isinstance(decls, list) and len(decls) > 0, f"L10: empty declarations for {pin['path']}")
        require(
            decl_count > 0 and decl_count == len(decls) == pin["declaration_count"],
            f"L10: gigalean declaration_count mismatch for {pin['path']}: "
            f"field={decl_count}, len={len(decls)}, pinned={pin['declaration_count']}",
        )

        normalized = []
        for d_idx, d in enumerate(decls):
            require_exact_keys(d, GIGALEAN_DECL_KEYS, f"gigalean decl[{d_idx}] in {pin['path']}")
            name = d["name"]
            kind = d["kind"]
            sig_sha = require_nondegenerate_hex(
                d["signature_sha256"], 64, f"signature_sha256[{d_idx}] in {pin['path']}"
            )
            require(isinstance(name, str) and bool(name.strip()), f"empty declaration name in {pin['path']}")
            require(isinstance(kind, str) and bool(kind.strip()), f"empty declaration kind in {pin['path']}")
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

    if is_v2:
        hs = gigalean["head_drift_summary"]
        require_exact_keys(hs, GIGALEAN_HEAD_SUMMARY_KEYS, "gigalean.head_drift_summary")
        require(require_exact_int(hs["exact_head_count"], "head_drift_summary.exact_head_count") == exact_heads,
                "head_drift_summary exact_head_count mismatch")
        require(
            require_exact_int(
                hs["advanced_signature_preserved_count"], "head_drift_summary.advanced_signature_preserved_count"
            ) == advanced_heads,
            "head_drift_summary advanced_signature_preserved_count mismatch",
        )
        require(require_exact_int(hs["total_pins"], "head_drift_summary.total_pins") == len(pins),
                "head_drift_summary total_pins mismatch")
        require(exact_heads + advanced_heads == len(pins), "head status counts do not sum to total_pins")
        require(isinstance(hs["policy"], str) and bool(hs["policy"].strip()), "head_drift_summary policy empty")

    return {
        "verified_records": len(pins),
        "total_declarations": total_decls,
        "entropy_pins": sum(1 for p in pins if p["role"] == "b4b_entropy_pin"),
        "pr103_pins": sum(1 for p in pins if p["role"] == "pr103_pin"),
        "exact_head_count": exact_heads,
        "advanced_signature_preserved_count": advanced_heads,
        "vbm_writes_performed": 0,
    }


def verify_rank_v5(evidence: dict, fresh_rank: dict | None) -> None:
    """Verify rank-2 VL widths with reconciled RGE-vs-VL tolerance coupling."""
    tol = DESIGN["tolerances"]
    fixed_tol = tol["vl_fixed_mass_rel"]
    rge_tol = tol["rge_mass_rel"]
    coupled_tol = tol["vl_coupled_rge_rel"]

    decay = evidence["rge"]["decay"]
    mix = evidence["parameters"]["y_mix"]
    close(decay["y_mix"], mix, "VL mixing", rel=fixed_tol)

    for species in ("q", "d"):
        singular = decay[species + "_singular_values"]
        require(len(singular) == 2 and all(is_real_num(s) and s > 0 for s in singular), "VL rank")
        widths = decay[species + "_width_matrix_eigenvalues_GeV"]
        require(len(widths) == 2 and all(is_real_num(w) and w > 0 for w in widths), "VL widths")
        fixed_mass = decay[f"fixed_M_{species.upper()}_GeV"]
        denom = 32.0 * math.pi if species == "q" else 16.0 * math.pi

        for s, width in zip(singular, widths, strict=True):
            close(s, abs(mix), "VL singular values vs texture", rel=fixed_tol)
            close(width, fixed_mass * s * s / denom, "VL widths vs singular values", rel=fixed_tol)

        close(decay[f"tau_{species.upper()}_s"], 6.582119569e-25 / min(widths), "VL lifetime", rel=fixed_tol)
        require(require_exact_int(decay[f"n_stable_{species.upper()}"], "n_stable") == 0, "VL stable state")

        if fresh_rank is not None:
            fresh_widths = fresh_rank[species + "_width_matrix_eigenvalues_GeV"]
            require(len(fresh_widths) == 2 and all(is_real_num(w) and w > 0 for w in fresh_widths), "fresh VL widths")
            mass_key = f"coupled_M_{species.upper()}_GeV"
            if mass_key in fresh_rank:
                coupled_mass = fresh_rank[mass_key]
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
        require(is_real_num(quad[key]) and 0 < quad[key] <= ceiling, f"quadrature error: {key}")
        if fresh_reheat is not None:
            close(quad[key], fresh_reheat["quadrature"][key], f"quadrature replay: {key}",
                  rel=0.05, absolute=5e-14)

    stress = rh["tfrag_2to2_sensitivity"]
    rows = stress["rows"]
    control = stress["no_2to2_control"]
    expected = set(product(
        (0.25, 0.5, 1.0, 2.0),
        ("none", "sqrt_one_minus_mH_over_ES_squared", "one_minus_mH_over_ES_squared"),
        ("bose", "maxwell_boltzmann"),
    ))
    actual = {(r["rate_normalization"], r["phase_space"], r["statistics"]) for r in rows}
    require(len(rows) == 24 and actual == expected, "T_frag stress grid")
    m_phi = evidence["parameters"]["M_Phi1"]
    for row in (*rows, control):
        require(row["solved"] is True and is_real_num(row["T_frag_GeV"]) and row["T_frag_GeV"] > m_phi,
                "T_frag thermal floor")
        close(row["T_over_MPhi1"], row["T_frag_GeV"] / m_phi, "T_frag ratio")
        if row is not control:
            close(row["rel_to_baseline"], row["T_frag_GeV"] / rh["T_frag_GeV"] - 1.0, "T_frag baseline ratio")
    temps = [row["T_frag_GeV"] for row in (*rows, control)]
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
    t_ann = max(wall["T_ann"], wall["physical_gstar"]["T_ann_GeV"])
    tc = wall["T_c_unbiased"]
    close(tc, rh["T_c_Z2_GeV"], "wall T_c cross-bind")
    for key, bath in (("coherent", rh["T_reh_GeV"]), ("fragmented", rh["T_frag_GeV"])):
        row = wall["histories"][key]
        t_form = tc if bath > tc else rh["fragmented_switch_point"]["T_GeV"]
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
    etas = [kinetics[name]["Radau"]["eta_B"] for name in names]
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
        close(row["closed_form_defect"], expected_closed, "Horizon H1 closed_form_defect analytic", rel=1e-4)
        ratio_comm = row["comm_defect"] / row["closed_form_defect"]
        ratio_adapt = row["adapted_intertwiner_defect"] / row["comm_defect"]
        require(0.20 < ratio_comm < 0.25, "Horizon H1 comm/closed_form physical ratio")
        require(0.70 < ratio_adapt < 0.72, "Horizon H1 adapted/comm 1/sqrt(2) ratio")

    block = packet["h2"]["four"]["fixed"][0]["blocks"][2]
    matrix = [[Fraction(entry) for entry in row] for row in block["exact"]]
    a, b = matrix[0]
    c, d = matrix[1]
    require(b == c and b != 0, "Horizon KLT n=1 J=3 off-diagonal nonzero symmetry")
    det = a * d - b * c
    scaled_det = float(det) * math.prod(scale ** 2 for scale in block["scale"])
    require(
        math.isclose(scaled_det, 1.0 / 72.0, rel_tol=1e-14)
        and packet["h2"]["four"]["klt_det_n1_J3"] == [1, 72],
        "Horizon KLT determinant",
    )

    regge_rows = packet["h2"]["regge"]["rows"]
    require(len(regge_rows) == 24, "Horizon Regge 24 production rows")
    for row in regge_rows:
        slopes = row["local_slopes"]
        require(len(slopes) > 0 and all(is_real_num(s) and 0.0 < s < 2.0 for s in slopes),
                "Horizon Regge interior slope bounds")

    h3_wilson = packet["h3"]["wilson"]["values"]
    require(0.5 < float(h3_wilson["c_R2F2"]) < 0.6, "Horizon H3 Wilson c_R2F2 physical value")
    h3_rungs = packet["h3"]["gate"]["rungs"]
    require(len(h3_rungs) >= 3, "Horizon H3 gate rungs")
    for rung in h3_rungs[:3]:
        for unit in rung["units"].values():
            require(unit["status"] == "ADMISSIBLE" and unit["min_margin"] > 0
                    and len(unit.get("failed_bounds", [])) == 0,
                    "Horizon H3 in-scope rung admission")


def verify_sources_physical(sources: dict, transport: bytes) -> None:
    evidence = sources["desert"]
    old_card = sources["desert_card"]
    rge = evidence["rge"]
    eft = evidence["eft"]
    species = old_card["uv_spectrum"]
    w48 = species["Lambda_sp_W48"]

    def rge_ok(row):
        return (
            1.11e16 < row["M_U"] < w48
            and row["min_lambda_H"] > 0
            and row["min_unit_sphere_V4_lower_bound"] > 0
            and row["max_yukawa_squared"] < 4.0 * math.pi
        )

    for sigma, total in (("2", 125), ("3", 343)):
        rows = sources["desert_boxes"][sigma]
        require(len(rows) == total and all(rge_ok(r) for r in rows), f"Desert {sigma}-sigma RGE box closure")
    controls = rge["controls"]["degenerate_rQD1_cube"]
    require(len(controls) == 27 and all(r["r_QD"] == 1 and r["M_U"] < 1.11e16 for r in controls),
            "Desert degenerate r_QD=1 control")
    require(
        eft["bounds_sha256"] == sources["horizon"]["h3"]["gate"]["bounds_sha256"]
        == sources["cinf_eft"]["sha256"] == DESIGN["amd_bounds_sha256"],
        "shared AMD-01 bounds SHA",
    )
    require(eft["c_hh"] == 0 and eft["c_R2"] == 0, "Desert protected Wilson channels")
    require(
        len(eft["live_scores"]) + len(eft["live_scores_2x"]) == 72
        and all(r["status"] == "ADMISSIBLE" for r in eft["live_scores"] + eft["live_scores_2x"])
        and len(eft["controls"]) == 8
        and all(r["status"] in ("EXCLUDED", "INVALID") for r in eft["controls"]),
        "Desert AMD-01 live scores and controls",
    )
    verify_horizon_v5(sources["horizon"], sources["horizon_ledger"], transport)


def verify_card_v5_r2(sources: dict, card: dict, fresh: dict | None = None) -> None:
    """Strictly verify Schema v4 / v5 v1 / v5 v2 parameter card with closed key sets and two-sided bounds."""
    require(isinstance(card, dict), "card must be a dict")
    finite_tree(card, no_null=True)

    schema_num = require_exact_int(card.get("schema"), "card.schema")
    if schema_num == 4:
        require_exact_keys(card, CARD_V4_KEYS, "card v4")
        card_mode = "v4"
    elif schema_num == 5 and "schema_revision" in card:
        require_exact_keys(card, CARD_V5_V2_KEYS, "card v5 r2")
        require(require_exact_int(card["schema_revision"], "card.schema_revision") == 2,
                "card schema_revision != 2")
        card_mode = "v5_r2"
    elif schema_num == 5:
        require_exact_keys(card, CARD_V5_V1_KEYS, "card v5 v1")
        card_mode = "v5_v1"
    else:
        raise ValueError(f"unsupported card schema: {schema_num}")

    r5 = sources["desert"]
    r5_card = sources["desert_card"]
    horizon = sources["horizon"]
    h1, h2, h3, scale = (horizon[k] for k in ("h1", "h2", "h3", "scale"))
    species = r5_card["uv_spectrum"]
    w48, cinf = species["Lambda_sp_W48"], species["Lambda_sp_Cinf"]

    require(card["canonical_parameters"] == r5["parameters"], "full canonical_parameters mismatch")
    require(card["parameter_sha256"] == r5["parameter_sha256"], "parameter_sha256 mismatch")
    require(card["uv_spectrum"] == species, "uv_spectrum mismatch")
    require(card["model"] == r5_card["model"] and card["model_type"] == "pure Dirac", "model identity mismatch")

    regs = card["regulators"]
    require_exact_keys(regs, frozenset({"Paper I", "Paper II", "RG k", "cavity k(A)", "relation"}), "card.regulators")
    require(
        regs["Paper I"] != regs["Paper II"]
        and regs["RG k"] != regs["cavity k(A)"]
        and "no regulator identification" in regs["relation"],
        "regulator separation violated",
    )

    # G01: Quarantine
    q = card["quarantine"]
    require_exact_keys(q, CARD_QUARANTINE_KEYS, "card.quarantine")
    moon = sources["moonshot"]
    w4 = moon["mechanisms"]["w4"]["traps_fired"]
    require(q["moonshot"] == moon["labels"] and q["moonshot"]["w1"] == "OBSTRUCTED"
            and q["moonshot"]["w2"] == "OBSTRUCTED", "G01: moonshot quarantine")
    require(q["W4_structural_walls"] == w4
            and all(q["W4_structural_walls"][k] is True for k in ("graviton_loop", "eternal_inflation", "non_circularity")),
            "G01: W4 structural walls quarantine")
    close(q["Theorem_A_finite_shell_UV_edge"], h1["theorem_a"]["uv_edge_norm_high"],
          "G01: Theorem A finite-shell UV edge")
    require(q["Theorem_A_finite_shell_UV_edge"] > 193.0, "G01: Theorem A UV edge floor")

    # G06 / L17: Full provenance check
    prov = card["provenance"]
    require(isinstance(prov, dict), "G06: provenance must be dict")
    if card_mode == "v4":
        required_prs = frozenset({"86", "88", "90", "96", "98", "100", "101"})
    elif card_mode == "v5_v1":
        required_prs = frozenset({"83", "86", "88", "90", "96", "98", "100", "101", "102", "103", "104"})
    else:
        required_prs = frozenset(DESIGN["prs"].keys())
    require_exact_keys(prov, required_prs, "G06: card.provenance")
    for pr_key, entry in prov.items():
        require_exact_keys(entry, CARD_PROVENANCE_ENTRY_KEYS, f"G06: card.provenance[{pr_key}]")
        require_nondegenerate_hex(entry["commit"], 40, f"G06: provenance commit {pr_key}")
        require(entry["commit"] == DESIGN["prs"][pr_key], f"G06: provenance commit mismatch for PR {pr_key}")
        require(require_exact_int(entry["pr"], f"G06: pr int {pr_key}") == int(pr_key),
                f"G06: provenance PR int mismatch for {pr_key}")

    # G07: Calibration scaling
    cal = card["calibration"]
    require_exact_keys(cal, CARD_CALIBRATION_KEYS, "G07: card.calibration")
    close(cal["MP_GeV"], MP_GEV, "G07: MP_GeV")
    require(require_exact_int(cal["SM48_W"], "G07: SM48_W") == 292
            and require_exact_int(cal["unified_W"], "G07: unified_W") == 411, "G07: species counts")
    close(cal["W48_W411_GeV"], w48, "G07: W48_W411_GeV")
    close(cal["Cinf_W411_GeV"], cinf, "G07: Cinf_W411_GeV")
    close(cal["W48_W292_GeV"], w48 * math.sqrt(411.0 / 292.0), "G07: W48_W292 scaling")
    close(cal["Cinf_W292_GeV"], cinf * math.sqrt(411.0 / 292.0), "G07: Cinf_W292 scaling")

    pillars = card["pillars"]
    require_exact_keys(
        pillars,
        frozenset({"1_INV1", "2_Horizon_Page", "3_Scattering", "4_Eikonal_3PM", "5_Desert_Cosmo", "6_Coupled_Audit"}),
        "card.pillars",
    )

    p1 = pillars["1_INV1"]
    require(require_exact_int(p1["delta_B_nonzero_overlaps"], "p1.delta_B") == 0
            and p1["m_beta_beta"] == 0
            and require_exact_int(p1["exact_proton"]["Weyl_components"], "p1.Weyl") == 48
            and require_exact_int(p1["exact_proton"]["tensor_count"], "p1.tensors") == 4608,
            "Pillar 1 INV1 check")

    p2 = pillars["2_Horizon_Page"]
    count = next(row for row in h1["counting"] if row["W"] == 411)
    require(require_exact_int(p2["W"], "p2.W") == 411
            and require_exact_int(p2["inherited_A_min_ellP2"], "p2.A_min") == 1163623
            and require_exact_int(p2["first_counting_area_ellP2"], "p2.first_area") == 2**21
            and require_exact_int(p2["rotated_Page_signal_count"], "p2.rot_count") == 128
            and is_real_num(p2["min_rotated_Page_signal"]) and 1e-6 < p2["min_rotated_Page_signal"] <= 2.0,
            "Pillar 2 Horizon/Page check")
    close(p2["recalibrated_W48_A_min_ellP2"], scale["A_min"]["411"], "Pillar 2 A_min")
    close(p2["c_log"], count["c_log"], "Pillar 2 c_log")

    # G08: Pillar 3 Scattering
    p3 = pillars["3_Scattering"]
    require(p3["c_hh"] == 0 and p3["c_R2"] == 0, "G08: protected c_hh / c_R2 must be zero")
    require(p3["KLT_det"] == "1/72" and require_exact_int(p3["exact_PSD_blocks"], "p3.PSD") == 50,
            "Pillar 3 KLT block/det")
    require(require_exact_int(p3["Cinf_4pt_partial_wave_entries"], "p3.4pt") == 72846
            and require_exact_int(p3["Cinf_4pt_resolved_linear_negatives"], "p3.neg") == 0,
            "Pillar 3 Cinf 4pt")
    require(p3["AMD01_bounds_sha256"] == DESIGN["amd_bounds_sha256"], "Pillar 3 AMD-01 bounds SHA")
    primary_regge = max(max(r["local_slopes"]) for r in h2["regge"]["rows"])
    audit_regge_max = max(max(r["slopes"]) for r in sources["horizon_audit_regge"]["rows"])
    close(p3["double_Regge_max_local_slope"], primary_regge, "Pillar 3 primary Regge slope")
    require(0.0 < p3["double_Regge_max_local_slope"] < DESIGN["tolerances"]["regge_ceiling"],
            "Pillar 3 primary Regge two-sided bounds")
    if schema_num >= 5:
        close(p3["double_Regge_max_local_slope_audit"], audit_regge_max, "Amendment 5 audit Regge slope")
        require(0.0 < p3["double_Regge_max_local_slope_audit"] < DESIGN["tolerances"]["regge_ceiling"],
                "Amendment 5 audit Regge two-sided bounds")

    # G03: Pillar 4 Eikonal & 3PM
    p4 = pillars["4_Eikonal_3PM"]
    trans = sources["cinf_delay"]["transplanckian_sub_ceiling"]
    eik_audit = sources["eikonal_audit"]["p2"]
    box = eik_audit["box"]
    variants = eik_audit["regulator"]["variants"]
    close(p4["registered_energy_max_over_MP"], trans["energy_max"], "G03: energy_max")
    close(p4["registered_positive_delay_over_MP_inverse"], trans["min_delay_minus_fd_error"], "G03: pos delay")
    close(p4["A3"]["subtracted_box_anchor_delay_upper"], box["w48_anchor_min_delay_iter_sub_plus_err"], "G03: A3")
    require(p4["A3"]["subtracted_box_anchor_delay_upper"] < 0, "G03: A3 sign")
    close(p4["A4"]["box_remainder_over_2PM_max_relative"], box["remainder_vs_2pm_rel_max"], "G03: A4")
    require(p4["A4"]["box_remainder_over_2PM_max_relative"] > 0.5, "G03: A4 lower bound")
    close(p4["A5"]["scaled_absorptive_remainder_max"], box["im_remainder_scaled_max"], "G03: A5")
    require(p4["A5"]["scaled_absorptive_remainder_max"] > 1e-9, "G03: A5 lower bound")
    close(p4["A7"]["negative_without_universal_Shapiro"], variants["nonuniversal"]["min_delay_plus_err"], "G03: A7 nonuniv")
    close(p4["A7"]["negative_for_IR_variant"], variants["ir_mu2_1e-4"]["min_delay_plus_err"], "G03: A7 IR")
    require(p4["A7"]["negative_without_universal_Shapiro"] < 0 and p4["A7"]["negative_for_IR_variant"] < 0,
            "G03: A7 signs")

    horizons = {float(a): row["root_gev_250"] for a, row in sources["e1"]["species"]["horizons"].items()}
    horizons.update({row["result"]["alpha"]: row["result"]["roots"][-1]["root"]
                     for row in sources["species_roots"]["rows"]})
    expected_last_alpha, expected_last_m = sorted(horizons.items())[-1]
    a13_root = p4["A13"]["root_at_1000p5"]
    close(a13_root["alpha"], expected_last_alpha, "G03: A13 alpha")
    close(a13_root["mass_GeV"], expected_last_m, "G03: A13 mass_GeV")
    close(a13_root["mass_over_MP"], expected_last_m / MP_GEV, "G03: A13 mass_over_MP")
    require(len(p4["W292_finite_horizon_roots"]) == len(horizons) == 11, "G03: W292 root count")

    # Pillar 5 Desert/Cosmo
    p5 = pillars["5_Desert_Cosmo"]
    require(p5["grids"]["2"] == {"passes": 125, "total": 125}
            and p5["grids"]["3"] == {"passes": 343, "total": 343}
            and p5["degenerate"] == {"passes": 0, "total": 27}
            and require_exact_int(p5["rank2_VL_n_stable"], "p5.n_stable") == 0
            and require_exact_int(p5["AMD01_admitted"], "p5.admitted") == 72
            and require_exact_int(p5["AMD01_negative_rejected"], "p5.neg_rej") == 8,
            "Pillar 5 Desert/Cosmo counts")
    close(p5["M_U_GeV"], r5["rge"]["M_U"], "Pillar 5 M_U_GeV")

    # Pillar 6 Coupled Audit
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

    # G04 + G05: spark_replay_summary
    srs = card["spark_replay_summary"]
    require_exact_keys(srs, CARD_SPARK_SUMMARY_KEYS, "G04: card.spark_replay_summary")
    require(require_exact_int(srs["points"], "G04: points") == 18
            and require_exact_int(srs["AMD01_total"], "G04: AMD01_total") == 98
            and require_exact_int(srs["horizon_roots"], "G04: horizon_roots") == 11,
            "G04: spark_replay_summary counts")
    require(sorted(srs["stages"]) == ["amd", "desert", "horizon", "offshell", "reheating", "species"],
            "G04: spark_replay_summary stages")
    require(require_exact_int(srs["no_2to2_LSODA_fallback_calls"], "G05: fallback calls") == 6,
            "G05: PR #103 no_2to2_LSODA_fallback_calls must equal 6")
    if fresh is not None and "reheat" in fresh and "no_2to2_LSODA_fallback_calls" in fresh["reheat"]:
        require(fresh["reheat"]["no_2to2_LSODA_fallback_calls"] == srs["no_2to2_LSODA_fallback_calls"] == 6,
                "G05: fresh vs card no_2to2_LSODA_fallback_calls mismatch")

    if schema_num >= 5:
        attr = card["lsoda_attribution"]
        require_exact_keys(attr, CARD_LSODA_KEYS, "Amendment 3: card.lsoda_attribution")
        require(require_exact_int(attr["no_2to2_fortran_lsoda_warnings"], "no_2to2 warnings") == 0,
                "Amendment 3: no_2to2 must emit 0 Fortran lines")
        require(require_exact_int(attr["kinetic_fortran_lsoda_warnings"], "kinetic warnings") == 8,
                "Amendment 3: kinetic.py emits 8 Fortran lines")
        expected_x0 = math.log(r5["parameters"]["M_Phi1"] / r5["cosmology"]["reheating"]["T_frag_GeV"])
        close(attr["kinetic_x0_frag_ln_z"], expected_x0, "Amendment 3: kinetic x0", rel=1e-4)
        require(0 < attr["five_solver_max_rel_spread"] <= DESIGN["tolerances"]["no2to2_5solver_spread_rel"],
                "Amendment 3: 5-solver spread")

    if card_mode == "v5_r2":
        l5r2 = card["level5_r2_closure"]
        require_exact_keys(l5r2, CARD_LEVEL5_R2_KEYS, "card.level5_r2_closure")
        require(require_exact_int(l5r2["level5_rejected"], "l5r2.level5_rejected") == 18, "level5_rejected != 18")
        require(require_exact_int(l5r2["level4_rejected"], "l5r2.level4_rejected") == 10, "level4_rejected != 10")
        require(require_exact_int(l5r2["g02_rejected"], "l5r2.g02_rejected") == 5, "g02_rejected != 5")
        require(require_exact_int(l5r2["pr103_tampers_rejected"], "l5r2.pr103") == 38, "pr103_tampers != 38")
        require(require_exact_int(l5r2["total_rejected"], "l5r2.total") == 71, "total_rejected != 71")
        require(require_bool(l5r2["pr107_physics_passed"], "l5r2.pr107") is True, "pr107_physics_passed != True")
        require(require_bool(l5r2["pr109_physics_passed"], "l5r2.pr109") is True, "pr109_physics_passed != True")


def verify_lean_audit_v5_r2(
    lean_audit: dict,
    *,
    lean_source_path: Path | None = None,
    lean_source_bytes: bytes | None = None,
    min_theorems: int | None = None,
) -> None:
    """Strictly verify Lean 4.36.0 zero-axiom audit summary against actual .lean source bytes.

    Closes G09, L07 (cryptographic source_sha256 recomputation), L08 (non-empty per-theorem mutations
    matching every declared theorem), and L14 (empty axioms).
    """
    require(isinstance(lean_audit, dict), "G09: lean_audit must be a dict")
    finite_tree(lean_audit, no_null=True)
    require_exact_keys(lean_audit, LEAN_AUDIT_KEYS, "G09: lean_audit")

    require(lean_audit["version"] == DESIGN["lean"]["version"], "G09: Lean version mismatch")
    require(require_exact_int(lean_audit["sorry"], "G09: lean.sorry") == 0, "G09: Lean sorry count nonzero")
    require(require_exact_int(lean_audit["external_imports"], "G09: lean.external_imports") == 0,
            "G09: Lean external imports nonzero")
    require(require_exact_int(lean_audit["warnings"], "G09: lean.warnings") == 0,
            "G09: Lean warnings nonzero")
    axioms = lean_audit["axioms"]
    require(isinstance(axioms, list) and len(axioms) == 0, f"G09/L14: Lean axioms non-empty: {axioms}")

    thms = require_exact_int(lean_audit["theorems"], "G09: lean.theorems")
    killed = require_exact_int(lean_audit["semantic_mutations_killed"], "G09: lean.semantic_mutations_killed")
    floor = DESIGN["lean"]["min_theorems"] if min_theorems is None else min_theorems
    require(thms >= floor, f"G09: Lean theorem count {thms} below {floor}")
    require(killed == thms, f"G09/L08: Lean live mutations killed ({killed}) != theorem count ({thms})")

    # L07: Cryptographic source_sha256 verification against actual .lean source on disk (or pinned bytes)
    src_sha = require_nondegenerate_hex(lean_audit["source_sha256"], 64, "L07: lean.source_sha256")
    if lean_source_bytes is None:
        src_path = Path(lean_source_path) if lean_source_path is not None else (HERE / DESIGN["lean"]["source_relpath"])
        require(src_path.is_file(), f"L07: Lean source file missing on disk: {src_path.name}")
        lean_source_bytes = src_path.read_bytes()
    actual_sha = digest(lean_source_bytes)
    require(src_sha == actual_sha, f"L07: Lean source_sha256 mismatch: audit={src_sha} != disk={actual_sha}")

    # Parse actual .lean source for Pure-Init invariants and exact theorem declarations
    src_text = lean_source_bytes.decode("utf-8")
    require(not re.search(r"(?m)^\s*import\b", src_text), "G09: Lean source contains explicit import")
    require(not re.search(r"\bsorry\b|\badmit\b", src_text), "G09: Lean source contains sorry/admit")
    require(not re.search(r"(?m)^\s*axiom\b", src_text), "G09: Lean source declares custom axiom")

    declared = re.findall(r"^theorem\s+(\w+)\b", src_text, re.M)
    require(len(declared) == len(set(declared)), "L08: duplicate theorem names in Lean source")
    require(len(declared) == thms, f"L08: Lean source theorem count ({len(declared)}) != audit ({thms})")

    # L08: Non-empty per-theorem mutations ledger matching EVERY declared theorem
    mutations = lean_audit["mutations"]
    require(isinstance(mutations, dict) and len(mutations) > 0, "L08: Lean mutations ledger empty or invalid")
    require(
        set(mutations.keys()) == set(declared),
        f"L08: Lean mutations keys mismatch declared theorems "
        f"(missing={sorted(set(declared) - set(mutations))}, extra={sorted(set(mutations) - set(declared))})",
    )
    killed_entries = 0
    for name in declared:
        entry = mutations[name]
        require_exact_keys(entry, LEAN_MUTATION_ENTRY_KEYS, f"L08: lean.mutations[{name}]")
        orig = entry["original"]
        mut = entry["mutation"]
        require(isinstance(orig, str) and bool(orig.strip()), f"L08: empty original in mutation {name}")
        require(isinstance(mut, str) and bool(mut.strip()), f"L08: empty mutation in mutation {name}")
        require(orig != mut, f"L08: degenerate no-op mutation for {name}")
        require(require_bool(entry["rejected"], f"L08: mutation[{name}].rejected") is True,
                f"L08: unkilled mutation for {name}")
        killed_entries += 1
    require(killed_entries == killed == thms, "L08: killed mutation entry count mismatch")


def verify_figure_data_v5_r2(
    sources: dict,
    card: dict,
    figure_data: dict,
    *,
    b4a: dict | None = None,
    b4b: dict | None = None,
    b4c: dict | None = None,
) -> None:
    """Strictly cross-bind figure_data anchors and B4c/B4b/B4a metrics with closed key sets.

    Closes G10, L09 (04_b4c_6pt_klt_multiregge.mrk_max_slope < 2.0 + source cross-bind), and L16.
    """
    require(isinstance(figure_data, dict) and len(figure_data) > 0, "G10: figure_data missing")
    finite_tree(figure_data, no_null=True)
    tol = DESIGN["tolerances"]
    r5 = sources["desert"]
    expected_a13_mp = card["pillars"]["4_Eikonal_3PM"]["A13"]["root_at_1000p5"]["mass_over_MP"]
    expected_ctrl_ratio = r5["cosmology"]["reheating"]["tfrag_2to2_sensitivity"]["no_2to2_control"]["T_over_MPhi1"]
    top_keys = frozenset(figure_data.keys())

    # Layout 1: PR #103 legacy figure_data schema (direct G10 replay)
    if top_keys == FIG_PR103_TOP_KEYS:
        close(figure_data["04_desert_grid"]["proton_floor_GeV"], 1.11e16, "G10: proton_floor_GeV")
        roots = figure_data["01_scale_and_species"]["W292_roots"]
        require(isinstance(roots, list) and len(roots) == 11, "G10: W292_roots length")
        close(roots[-1]["mass_over_MP"], expected_a13_mp, "G10: W292 last root mass_over_MP")
        close(figure_data["05_reheating_and_walls"]["control_ratio"], expected_ctrl_ratio, "G10: control_ratio")
        return

    # Shared pr103_anchors verification for Wave 53 PR #107 and Track 1R schemas (closes L16)
    require(top_keys in (FIG_PR107_TOP_KEYS, FIG_R2_TOP_KEYS),
            f"G10/L09: figure_data unexpected top-level keys: {sorted(top_keys)}")

    anc = figure_data["pr103_anchors"]
    require_exact_keys(anc, FIG_ANCHOR_KEYS, "G10/L16: figure_data.pr103_anchors")
    close(anc["proton_floor_GeV"], 1.11e16, "G10: Wave 53 proton_floor_GeV")
    close(anc["a13_root_mass_over_MP"], expected_a13_mp, "G10: Wave 53 a13_root_mass_over_MP")
    close(anc["no_2to2_control_ratio"], expected_ctrl_ratio, "G10: Wave 53 control_ratio")
    require(0.0 < anc["regge_primary_max"] < tol["regge_ceiling"], "L16: regge_primary_max out of (0, 2)")
    close(anc["regge_primary_max"], card["pillars"]["3_Scattering"]["double_Regge_max_local_slope"],
          "L16: Wave 53 regge_primary_max")
    require(0.0 < anc["regge_audit_max"] < tol["regge_ceiling"], "L16: regge_audit_max out of (0, 2)")
    close(anc["regge_audit_max"], card["pillars"]["3_Scattering"]["double_Regge_max_local_slope_audit"],
          "L16: Wave 53 regge_audit_max")

    # Layout 2: Wave 53 PR #107 figure_data schema (full cross-bind closing L09)
    if top_keys == FIG_PR107_TOP_KEYS:
        h_sec = figure_data["01_schema_v5_hardening"]
        require_exact_keys(
            h_sec,
            frozenset({"amendments_closed", "gigalean_pins", "level4_matrix",
                       "pr103_38_prior_physical", "w53_38_physical", "w53_38_pinned"}),
            "figure_data.01_schema_v5_hardening",
        )
        require(require_exact_int(h_sec["amendments_closed"], "fig.amendments") == 7, "fig amendments != 7")
        require(require_exact_int(h_sec["gigalean_pins"], "fig.pins") == 12, "fig gigalean_pins != 12")
        require(len(h_sec["level4_matrix"]) == 10
                and all(row["w53_schema_v5_closed"] is True for row in h_sec["level4_matrix"]),
                "fig level4_matrix incomplete")
        require(
            require_exact_int(h_sec["w53_38_physical"], "fig.phys")
            + require_exact_int(h_sec["w53_38_pinned"], "fig.pin") == 38,
            "fig 38 tamper sum mismatch",
        )

        a_sec = figure_data["02_b4a_blas_svd_unification"]
        require_exact_keys(a_sec, frozenset({"gate_1e15", "gate_5e15", "rows"}), "figure_data.02_b4a")
        require(len(a_sec["rows"]) == 4, "fig b4a rows != 4")
        for row in a_sec["rows"]:
            for k, cap in (
                ("unified_evr_evd", tol["b4a_unified_cross_driver_max"]),
                ("unified_evr_evx", tol["b4a_unified_cross_driver_max"]),
                ("unified_vs_mp60_rel", tol["b4a_unified_vs_mp60_rel_max"]),
                ("dressing_vs_mp60_abs", tol["b4a_dressing_vs_mp60_abs_max"]),
                ("svd_unitarity", tol["b4a_svd_unitarity_max"]),
            ):
                require(is_real_num(row[k]) and 0.0 <= row[k] < cap, f"fig b4a {k} out of bounds")
        if b4a is not None:
            close(max(r["unified_evr_evd"] for r in a_sec["rows"]), b4a["unified_max_evr_vs_evd"],
                  "fig b4a unified_evr_evd vs source")
            close(max(r["unified_evr_evx"] for r in a_sec["rows"]), b4a["unified_max_evr_vs_evx"],
                  "fig b4a unified_evr_evx vs source")

        b_sec = figure_data["03_b4b_page_invariants"]
        require_exact_keys(b_sec, frozenset({"configs", "overall_max_spreads", "spread_gate"}), "figure_data.03_b4b")
        require_exact_keys(b_sec["overall_max_spreads"], MAX_SPREADS_KEYS, "fig b4b overall_max_spreads")
        for obs, val in b_sec["overall_max_spreads"].items():
            require(is_real_num(val) and 0.0 <= val < tol["b4b_invariant_max_spread"], f"fig b4b spread {obs}")
        require(len(b_sec["configs"]) == 4, "fig b4b configs != 4")
        for cfg in b_sec["configs"]:
            td_vals = cfg["trace_distance"]
            require(len(td_vals) == 8 and all(is_real_num(x) and 0.0 <= x <= tol["b4b_trace_distance_upper"]
                                              for x in td_vals), "fig b4b trace_distance domain")
            require(min(td_vals) >= tol["b4b_ablation_signal_min"], "fig b4b min trace_distance")
        if b4b is not None:
            close(min(min(c["trace_distance"]) for c in b_sec["configs"]), b4b["min_trace_distance_ablation"],
                  "fig b4b min_trace_distance vs source")

        # L09: strict 04_b4c_6pt_klt_multiregge cross-binding and < 2.0 ceiling
        c_sec = figure_data["04_b4c_6pt_klt_multiregge"]
        require_exact_keys(c_sec, FIG_PR107_B4C_KEYS, "L09: figure_data.04_b4c_6pt_klt_multiregge")
        mrk_max = c_sec["mrk_max_slope"]
        require(
            is_real_num(mrk_max)
            and tol["b4c_multi_regge_slope_lower_exclusive"] < mrk_max < tol["b4c_multi_regge_slope_ceiling"],
            f"L09: figure_data mrk_max_slope={mrk_max} out of (0, 2.0)",
        )
        require(require_exact_int(c_sec["mrk_rows_total"], "L09: mrk_rows_total") >= tol["b4c_multi_regge_min_rows"],
                "L09: mrk_rows_total below floor")
        require(isinstance(c_sec["mrk_curves"], list) and len(c_sec["mrk_curves"]) >= 4, "L09: mrk_curves missing")
        curve_max = 0.0
        for curve in c_sec["mrk_curves"]:
            slopes = curve["local_slopes"]
            require(isinstance(slopes, list) and len(slopes) > 0, "L09: empty curve local_slopes")
            for s in slopes:
                require(is_real_num(s) and 0.0 < s < tol["b4c_multi_regge_slope_ceiling"],
                        f"L09: plotted multi-Regge slope={s} out of (0, 2.0)")
                if s > curve_max:
                    curve_max = s
        require(mrk_max >= curve_max - 1e-12, f"L09: mrk_max_slope {mrk_max} < plotted curve max {curve_max}")
        for res in c_sec["residuals"]:
            require(is_real_num(res["measured"]) and is_real_num(res["gate"])
                    and 0.0 <= res["measured"] <= res["gate"],
                    f"L09: plotted residual {res['label']} out of [0, gate]")
        if b4c is not None:
            close(mrk_max, b4c["multi_regge_max_slope"], "L09: mrk_max_slope vs b4c source")
            require(c_sec["mrk_rows_total"] == b4c["multi_regge_rows"], "L09: mrk_rows_total vs b4c source")
        return

    # Layout 3: Wave 53 Track 1R figure_data schema
    c_sec = figure_data["04_b4c_6pt_klt_multiregge"]
    require_exact_keys(c_sec, FIG_R2_B4C_KEYS, "L09: figure_data.04_b4c_6pt_klt_multiregge")
    for k in ("mrk_max_slope", "mrk_max_slope_pr109"):
        val = c_sec[k]
        require(
            is_real_num(val)
            and tol["b4c_multi_regge_slope_lower_exclusive"] < val < tol["b4c_multi_regge_slope_ceiling"],
            f"L09: figure_data {k}={val} out of (0, 2.0)",
        )
    require(require_exact_int(c_sec["mrk_rows_total"], "L09: mrk_rows_total") == 48, "L09: mrk_rows_total != 48")
    for k, cap in (
        ("ward_diffeo_max", tol["b4c_ward_max"]),
        ("ward_u1_max", tol["b4c_ward_max"]),
        ("klt_basis_max", tol["b4c_klt_basis_max"]),
    ):
        require(is_real_num(c_sec[k]) and 0.0 <= c_sec[k] <= cap, f"L09: figure_data {k} out of [0, {cap}]")
    if b4c is not None:
        close(c_sec["mrk_max_slope"], b4c["multi_regge_max_slope"], "L09: mrk_max_slope vs b4c source")

    m_sec = figure_data["01_rejection_matrix_71"]
    require_exact_keys(m_sec, frozenset({"level5_rows", "summary_bars", "total_rejected"}),
                       "figure_data.01_rejection_matrix_71")
    require(require_exact_int(m_sec["total_rejected"], "fig.total_rejected") == 71, "fig total_rejected != 71")
    require(len(m_sec["level5_rows"]) == 18
            and all(r["v2_rejected"] is True for r in m_sec["level5_rows"]),
            "fig level5_rows must all be rejected in v2")

    d_sec = figure_data["02_domain_bounds_and_schema"]
    require_exact_keys(d_sec, frozenset({"domain_intervals", "schema_guards"}),
                       "figure_data.02_domain_bounds_and_schema")
    require(len(d_sec["domain_intervals"]) >= 5 and len(d_sec["schema_guards"]) >= 6,
            "fig domain_bounds_and_schema incomplete")

    g_sec = figure_data["03_gigalean_and_lean_audit"]
    require_exact_keys(g_sec, frozenset({"gigalean_pins", "lean_certificates"}),
                       "figure_data.03_gigalean_and_lean_audit")
    require(len(g_sec["gigalean_pins"]) == 12
            and sum(p["declaration_count"] for p in g_sec["gigalean_pins"]) == 320
            and all(p["sorry_count"] == 0 and p["axiom_count"] == 0 for p in g_sec["gigalean_pins"]),
            "fig gigalean_pins summary invalid")
    require(len(g_sec["lean_certificates"]) >= 3
            and all(c["theorems"] == c["mutations_killed"] and c["axioms"] == 0 for c in g_sec["lean_certificates"]),
            "fig lean_certificates summary invalid")


def validate_schema_v5_r2(
    sources: dict,
    transport: bytes,
    *,
    card: dict,
    fresh: dict | None = None,
    gigalean: dict | None = None,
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
) -> None:
    """Full Schema v5 v2 verification closing ALL 18 Level-5, 10 Level-4, 5 G02, and 38 PR #103 vectors."""
    finite_tree(sources)
    finite_tree(card, no_null=True)
    if fresh is not None:
        finite_tree(fresh, no_null=True)
    require(set(sources) == set(DESIGN["sources"]), "source coverage")

    evidence = sources["desert"]
    old_card = sources["desert_card"]
    for key in ("y_u_Phi", "y_nu_Phi", "y_mix", "r_QD"):
        require(old_card["canonical_parameters"][key] == evidence["parameters"][key], f"legacy card/evidence {key}")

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
    verify_card_v5_r2(sources, card, fresh)

    if gigalean is not None:
        verify_gigalean_payload_v2(gigalean, expected_roles=gigalean_roles)
    if lean_audit is not None:
        verify_lean_audit_v5_r2(
            lean_audit,
            lean_source_path=lean_source_path,
            lean_source_bytes=lean_source_bytes,
            min_theorems=min_lean_theorems,
        )
    if figure_data is not None:
        verify_figure_data_v5_r2(sources, card, figure_data, b4a=b4a, b4b=b4b, b4c=b4c)
    if record is not None:
        reduced = reduce_wave53_r2(
            record,
            lean_source_path=lean_source_path,
            lean_source_bytes=lean_source_bytes,
        )
        require(reduced["verdict"] == SCHEMA_PASS, f"record failed Schema v5 v2 gate: {reduced}")

    if check_source_hashes:
        for key, item in DESIGN["sources"].items():
            require(digest(canonical(sources[key])) == item["semantic_sha256"], f"pinned content: {key}")
        require(digest(transport) == DESIGN["horizon_transport"]["transport_sha256"], "pinned Horizon transport")


def evaluate_schema_v5_r2(sources: dict, transport: bytes, **kwargs) -> dict:
    try:
        validate_schema_v5_r2(sources, transport, **kwargs)
    except (KeyError, IndexError, TypeError, AttributeError, ValueError, OverflowError,
            ZeroDivisionError, zlib.error) as exc:
        return {"verdict": SCHEMA_REJECT, "reason": str(exc)}
    return {"verdict": SCHEMA_PASS}


def reduce_wave53_r2(
    record: dict,
    *,
    lean_source_path: Path | None = None,
    lean_source_bytes: bytes | None = None,
) -> dict:
    """Deterministically compute strict fail-closed Schema v5 v2 verdict from measured outputs."""
    tol = DESIGN["tolerances"]
    sp_lim = DESIGN["spark"]
    schema_errors: list[str] = []
    obstructions: list[str] = []
    incomplete: list[str] = []
    checks: dict[str, bool] = {
        "pillar_H": False,
        "pillar_B4a": False,
        "pillar_B4b": False,
        "pillar_B4c": False,
        "spark_custody": False,
        "lean_certificate": False,
        "figures": False,
    }

    def fail_result(errors: list[str]) -> dict:
        return {
            "track": DESIGN["track"],
            "schema": DESIGN["schema"],
            "schema_revision": DESIGN["schema_revision"],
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
    except ValueError as exc:
        return fail_result([str(exc)])

    # --- Pillar H ---
    try:
        ph = record["pillar_H"]
        require_exact_keys(ph, PILLAR_H_KEYS, "pillar_H")
        h_completed = require_bool(ph["completed"], "pillar_H.completed")
        l5_cnt = require_exact_int(ph["level5_rejected_count"], "pillar_H.level5_rejected_count")
        l4_cnt = require_exact_int(ph["level4_rejected_count"], "pillar_H.level4_rejected_count")
        g02_cnt = require_exact_int(ph["g02_variants_rejected_count"], "pillar_H.g02_variants_rejected_count")
        t38_cnt = require_exact_int(ph["pr103_tampers_rejected_count"], "pillar_H.pr103_tampers_rejected_count")
        tot_cnt = require_exact_int(ph["total_rejections_count"], "pillar_H.total_rejections_count")
        require(0 <= l5_cnt <= 18 and 0 <= l4_cnt <= 10 and 0 <= g02_cnt <= 5 and 0 <= t38_cnt <= 38,
                "pillar_H: rejection counts out of bounds")
        require(tot_cnt == l5_cnt + l4_cnt + g02_cnt + t38_cnt,
                f"pillar_H: total_rejections_count={tot_cnt} != sum({l5_cnt}+{l4_cnt}+{g02_cnt}+{t38_cnt})")

        gl_pins = require_exact_int(ph["gigalean_pins_verified"], "pillar_H.gigalean_pins_verified")
        gl_exact = require_exact_int(ph["gigalean_exact_heads"], "pillar_H.gigalean_exact_heads")
        gl_adv = require_exact_int(ph["gigalean_advanced_heads_preserved"],
                                   "pillar_H.gigalean_advanced_heads_preserved")
        gl_decls = require_exact_int(ph["gigalean_total_declarations"], "pillar_H.gigalean_total_declarations")
        gl_vbm = require_exact_int(ph["gigalean_vbm_writes"], "pillar_H.gigalean_vbm_writes")
        require(0 <= gl_pins <= 12 and 0 <= gl_exact <= 12 and 0 <= gl_adv <= 12 and gl_decls >= 0 and gl_vbm >= 0,
                "pillar_H: negative or out-of-range gigalean count")
        require(gl_exact + gl_adv == gl_pins,
                f"pillar_H: gigalean exact({gl_exact}) + advanced({gl_adv}) != verified({gl_pins})")

        no22_w = require_exact_int(ph["lsoda_no2to2_warnings"], "pillar_H.lsoda_no2to2_warnings")
        kin_w = require_exact_int(ph["lsoda_kinetic_warnings"], "pillar_H.lsoda_kinetic_warnings")
        require(no22_w >= 0 and kin_w >= 0, "pillar_H: negative LSODA warning count")

        for bk in ("g02_pin_verifier_rejected", "rge_vl_coupled_pass", "rge_vl_corrupt_rejected",
                   "regge_primary_recorded", "regge_audit_recorded", "single_branch_portable"):
            require_bool(ph[bk], f"pillar_H.{bk}")
        amends = ph["amendments_closed"]
        require(isinstance(amends, list) and all(isinstance(a, str) for a in amends)
                and len(amends) == len(set(amends)), "pillar_H: malformed amendments_closed")

        if not h_completed:
            incomplete.append("pillar_H:incomplete")
        else:
            if ph["schema_v5_baseline_verdict"] != SCHEMA_PASS:
                obstructions.append(f"pillar_H:baseline_failed:{ph['schema_v5_baseline_verdict']}")
            h_ok = (
                ph["schema_v5_baseline_verdict"] == SCHEMA_PASS
                and l5_cnt == 18
                and l4_cnt == 10
                and g02_cnt == 5
                and ph["g02_pin_verifier_rejected"] is True
                and t38_cnt == 38
                and tot_cnt == 71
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
    except ValueError as exc:
        schema_errors.append(str(exc))

    # --- Pillar B4a (closes L03, L18, and negative error norm impossibilities) ---
    try:
        b4a = record["pillar_B4a"]
        require_exact_keys(b4a, PILLAR_B4A_KEYS, "pillar_B4a")
        a_completed = require_bool(b4a["completed"], "pillar_B4a.completed")
        areas = b4a["areas_checked"]
        dims = b4a["dims_checked"]
        require(isinstance(areas, list) and all(is_exact_int(x) and x > 0 for x in areas), "pillar_B4a.areas_checked")
        require(isinstance(dims, list) and all(is_exact_int(x) and x > 0 for x in dims), "pillar_B4a.dims_checked")
        mats = require_exact_int(b4a["matrices_compared"], "pillar_B4a.matrices_compared")
        skipped = require_exact_int(b4a["skipped"], "pillar_B4a.skipped")
        dps = require_exact_int(b4a["mpmath_dps"], "pillar_B4a.mpmath_dps")
        require(mats > 0 and skipped >= 0 and dps > 0, "pillar_B4a: nonpositive matrix/dps count or negative skipped")

        for k in (
            "raw_max_evr_vs_evd",
            "unified_max_evr_vs_evd",
            "unified_max_evr_vs_evx",
            "unified_max_rel_vs_mp60",
            "dressing_max_abs_vs_mp60",
            "max_svd_unitarity_defect",
            "mp60_max_eigen_residual",
        ):
            val = b4a[k]
            require(is_real_num(val) and val >= 0.0, f"pillar_B4a:{k}={val}<0 (non-negative norm violated)")

        raw_cross = b4a["raw_max_evr_vs_evd"]
        uni_evd = b4a["unified_max_evr_vs_evd"]
        uni_evx = b4a["unified_max_evr_vs_evx"]
        uni_mp60 = b4a["unified_max_rel_vs_mp60"]
        dress_mp60 = b4a["dressing_max_abs_vs_mp60"]
        svd_unit = b4a["max_svd_unitarity_defect"]
        mp60_res = b4a["mp60_max_eigen_residual"]

        if not a_completed:
            incomplete.append("pillar_B4a:incomplete")
        else:
            if uni_evd >= tol["b4a_unified_cross_driver_max"]:
                obstructions.append(f"pillar_B4a:unified_evr_vs_evd={uni_evd:.3e}>=1e-15")
            if uni_evx >= tol["b4a_unified_cross_driver_max"]:
                obstructions.append(f"pillar_B4a:unified_evr_vs_evx={uni_evx:.3e}>=1e-15")
            if uni_mp60 >= tol["b4a_unified_vs_mp60_rel_max"]:
                obstructions.append(f"pillar_B4a:unified_vs_mp60_rel={uni_mp60:.3e}>=1e-15")
            if dress_mp60 >= tol["b4a_dressing_vs_mp60_abs_max"]:
                obstructions.append(f"pillar_B4a:dressing_vs_mp60={dress_mp60:.3e}>=1e-15")
            if svd_unit >= tol["b4a_svd_unitarity_max"]:
                obstructions.append(f"pillar_B4a:svd_unitarity={svd_unit:.3e}>=1e-14")
            if mp60_res >= tol["b4a_mp60_eigen_residual_max"]:
                obstructions.append(f"pillar_B4a:mp60_residual={mp60_res:.3e}>=1e-50")

            a_ok = (
                areas == DESIGN["b4a_spec"]["areas"]
                and dims == DESIGN["b4a_spec"]["dims"]
                and mats == 24
                and skipped == 0
                and dps == 60
                and tol["b4a_raw_cross_driver_min"] <= raw_cross <= tol["b4a_raw_cross_driver_max"]
                and uni_evd < tol["b4a_unified_cross_driver_max"]
                and uni_evx < tol["b4a_unified_cross_driver_max"]
                and uni_mp60 < tol["b4a_unified_vs_mp60_rel_max"]
                and dress_mp60 < tol["b4a_dressing_vs_mp60_abs_max"]
                and svd_unit < tol["b4a_svd_unitarity_max"]
                and mp60_res < tol["b4a_mp60_eigen_residual_max"]
            )
            checks["pillar_B4a"] = bool(a_ok)
            if not a_ok and not any(o.startswith("pillar_B4a:") for o in obstructions):
                incomplete.append("pillar_B4a:spec_unmet")
    except ValueError as exc:
        schema_errors.append(str(exc))

    # --- Pillar B4b (closes L04 trace norm <= 2.0, L05 total_rotated_pairs == 512) ---
    try:
        b4b = record["pillar_B4b"]
        require_exact_keys(b4b, PILLAR_B4B_KEYS, "pillar_B4b")
        b_completed = require_bool(b4b["completed"], "pillar_B4b.completed")
        cfgs = require_exact_int(b4b["configs_checked"], "pillar_B4b.configs_checked")
        rots = require_exact_int(b4b["rotations_per_config"], "pillar_B4b.rotations_per_config")
        total_pairs = require_exact_int(b4b["total_rotated_pairs"], "L05: pillar_B4b.total_rotated_pairs")
        require(cfgs > 0 and rots > 0 and total_pairs > 0, "L05: nonpositive B4b sample counts")
        require(
            total_pairs == cfgs * rots == tol["b4b_total_rotated_pairs"],
            f"L05: total_rotated_pairs={total_pairs} != configs({cfgs})*rotations({rots}) != 512",
        )
        raw_flip = require_bool(b4b["raw_step7_all_flip_sign"], "pillar_B4b.raw_step7_all_flip_sign")
        ent_pins = require_exact_int(b4b["gigalean_entropy_pins_verified"], "pillar_B4b.gigalean_entropy_pins_verified")
        require(0 <= ent_pins <= 3, f"pillar_B4b: gigalean_entropy_pins_verified={ent_pins} out of [0, 3]")

        spreads = b4b["max_spreads"]
        require_exact_keys(spreads, MAX_SPREADS_KEYS, "pillar_B4b.max_spreads")
        for obs in ("spectrum", "renyi2", "mutual_info", "trace_distance"):
            val = spreads[obs]
            require(is_real_num(val) and val >= 0.0, f"pillar_B4b:spread_{obs}={val}<0 (non-negative norm violated)")
            if obs == "trace_distance":
                require(val <= tol["b4b_trace_distance_upper"],
                        f"pillar_B4b:spread_trace_distance={val}>2.0 (trace norm domain violated)")

        min_td = b4b["min_trace_distance_ablation"]
        min_r2 = b4b["min_renyi2_ablation"]
        min_mi = b4b["min_mutual_info_ablation"]
        require(
            is_real_num(min_td) and 0.0 <= min_td <= tol["b4b_trace_distance_upper"],
            f"L04: pillar_B4b:min_trace_distance_ablation={min_td} outside density-operator trace-norm [0, 2]",
        )
        require(
            is_real_num(min_r2) and 0.0 <= min_r2 <= tol["b4b_entropy_ablation_upper"],
            f"pillar_B4b:min_renyi2_ablation={min_r2} outside 8-qubit entropy bound [0, 8 ln 2]",
        )
        require(
            is_real_num(min_mi) and 0.0 <= min_mi <= tol["b4b_entropy_ablation_upper"],
            f"pillar_B4b:min_mutual_info_ablation={min_mi} outside 8-qubit mutual-info bound [0, 8 ln 2]",
        )

        if not b_completed:
            incomplete.append("pillar_B4b:incomplete")
        else:
            for obs in ("spectrum", "renyi2", "mutual_info", "trace_distance"):
                val = spreads[obs]
                if val >= tol["b4b_invariant_max_spread"]:
                    obstructions.append(f"pillar_B4b:spread_{obs}={val:.3e}>=1e-13")
            if min(min_td, min_r2, min_mi) <= 0.0:
                obstructions.append("pillar_B4b:nonpositive_ablation_signal")

            b_ok = (
                cfgs == tol["b4b_configs_count"]
                and rots >= tol["b4b_rotations_min"]
                and total_pairs == tol["b4b_total_rotated_pairs"]
                and raw_flip is True
                and all(spreads[k] < tol["b4b_invariant_max_spread"] for k in MAX_SPREADS_KEYS)
                and min_td >= tol["b4b_ablation_signal_min"]
                and min_r2 >= tol["b4b_ablation_signal_min"]
                and min_mi >= tol["b4b_ablation_signal_min"]
                and ent_pins >= tol["b4b_gigalean_entropy_pins_min"]
            )
            checks["pillar_B4b"] = bool(b_ok)
            if not b_ok and not any(o.startswith("pillar_B4b:") for o in obstructions):
                incomplete.append("pillar_B4b:spec_unmet")
    except ValueError as exc:
        schema_errors.append(str(exc))

    # --- Pillar B4c (closes L01 non-negative residuals, L02 signed grid-max lower bound, L13) ---
    try:
        b4c = record["pillar_B4c"]
        require_exact_keys(b4c, PILLAR_B4C_KEYS, "pillar_B4c")
        c_completed = require_bool(b4c["completed"], "pillar_B4c.completed")
        sectors = b4c["sectors"]
        require(isinstance(sectors, list) and all(isinstance(s, str) for s in sectors)
                and len(sectors) == len(set(sectors)), "pillar_B4c.sectors malformed")
        kpts = require_exact_int(b4c["kinematic_points"], "pillar_B4c.kinematic_points")
        mr_rows = require_exact_int(b4c["multi_regge_rows"], "pillar_B4c.multi_regge_rows")
        require(kpts > 0 and mr_rows > 0, "pillar_B4c: nonpositive kinematic/MRK counts")
        exact_cons = require_bool(
            b4c["exact_momentum_conservation_and_onshell"], "pillar_B4c.exact_momentum_conservation_and_onshell"
        )

        res_checks = [
            ("ward_diffeo_max", tol["b4c_ward_max"]),
            ("ward_u1_max", tol["b4c_ward_max"]),
            ("klt_basis_max", tol["b4c_klt_basis_max"]),
            ("soft_weinberg_max", tol["b4c_single_soft_weinberg_max"]),
            ("soft_cs_max", tol["b4c_single_soft_cs_max"]),
            ("soft_low_max", tol["b4c_single_soft_low_max"]),
            ("double_soft_simul_pp_max", tol["b4c_double_soft_simultaneous_max"]),
            ("double_soft_simul_mp_max", tol["b4c_double_soft_simultaneous_max"]),
            ("double_soft_consec_pp_max", tol["b4c_double_soft_consecutive_max"]),
            ("double_soft_consec_mp_max", tol["b4c_double_soft_consecutive_max"]),
            ("collinear_2to1_max", tol["b4c_collinear_2to1_max"]),
            ("collinear_3to2_max", tol["b4c_collinear_3to2_max"]),
            ("pole_3particle_max", tol["b4c_pole_3particle_max"]),
        ]
        for key, _ceiling in res_checks:
            val = b4c[key]
            require(is_real_num(val) and val >= 0.0, f"L01: pillar_B4c:{key}={val}<0 (non-negative norm violated)")

        # L02: multi_regge_max_slope is the grid maximum over near-forward spin-2 graviton transfers
        # (including t = (-0.002, -0.0015, -0.0012) approaching j=2), so it is strictly positive (> 0.0)
        # even though individual far-spacelike slopes could in principle be negative.
        mr_max = b4c["multi_regge_max_slope"]
        require(
            is_real_num(mr_max) and mr_max > tol["b4c_multi_regge_slope_lower_exclusive"],
            f"L02: pillar_B4c:multi_regge_max_slope={mr_max}<=0 (near-forward graviton grid maximum must be > 0)",
        )

        if not c_completed:
            incomplete.append("pillar_B4c:incomplete")
        else:
            all_res_ok = True
            for key, ceiling in res_checks:
                val = b4c[key]
                if val > ceiling:
                    all_res_ok = False
                    obstructions.append(f"pillar_B4c:{key}={val}>{ceiling}")
            if mr_max >= tol["b4c_multi_regge_slope_ceiling"]:
                obstructions.append(f"pillar_B4c:multi_regge_max_slope={mr_max}>=2.0")

            c_ok = (
                set(sectors) == set(tol["b4c_sectors"])
                and kpts >= tol["b4c_min_kinematic_points"]
                and exact_cons is True
                and mr_rows >= tol["b4c_multi_regge_min_rows"]
                and all_res_ok
                and mr_max < tol["b4c_multi_regge_slope_ceiling"]
            )
            checks["pillar_B4c"] = bool(c_ok)
            if not c_ok and not any(o.startswith("pillar_B4c:") for o in obstructions):
                incomplete.append("pillar_B4c:spec_unmet")
    except ValueError as exc:
        schema_errors.append(str(exc))

    # --- Spark Custody (closes L06 UUID + authorized runId + strict closed key set) ---
    try:
        sp = record["spark_custody"]
        require_exact_keys(sp, SPARK_CUSTODY_KEYS, "spark_custody")
        run_id = require_uuid(sp["runId"], "L06: spark_custody.runId")
        require(run_id in sp_lim["authorized_run_ids"], f"L06: unauthorized spark_custody.runId={run_id}")
        paid = require_exact_int(sp["paid_usd"], "spark_custody.paid_usd")
        gz_b = require_exact_int(sp["archive_gzip_bytes"], "spark_custody.archive_gzip_bytes")
        workers = require_exact_int(sp["workers"], "spark_custody.workers")
        blas_t = require_exact_int(sp["openblas_num_threads"], "spark_custody.openblas_num_threads")
        omp_t = require_exact_int(sp["omp_num_threads"], "spark_custody.omp_num_threads")
        mem_kib = require_exact_int(sp["mem_available_kib"], "spark_custody.mem_available_kib")
        rss_b = require_exact_int(sp["rss_peak_bytes"], "spark_custody.rss_peak_bytes")
        trans_ok = require_bool(sp["transport_verified"], "spark_custody.transport_verified")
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
    except ValueError as exc:
        schema_errors.append(str(exc))

    # --- Lean 4.36.0 Certificate (closes L07, L08, L14) ---
    try:
        verify_lean_audit_v5_r2(
            record["lean_certificate"],
            lean_source_path=lean_source_path,
            lean_source_bytes=lean_source_bytes,
            min_theorems=DESIGN["lean"]["min_theorems"],
        )
        checks["lean_certificate"] = True
    except ValueError as exc:
        schema_errors.append(str(exc))

    # --- Figures ---
    try:
        fg = record["figures"]
        require_exact_keys(fg, FIGURES_KEYS, "figures")
        fg_cnt = require_exact_int(fg["count"], "figures.count")
        require(fg_cnt >= 0, "figures.count < 0")
        fg_ok = (
            fg_cnt >= DESIGN["figures"]["min_count"]
            and require_bool(fg["all_arial_only"], "figures.all_arial_only") is True
            and require_bool(fg["all_300_dpi"], "figures.all_300_dpi") is True
            and require_bool(fg["zero_banned_pdf_tokens"], "figures.zero_banned_pdf_tokens") is True
            and require_bool(fg["zero_raster_images_in_pdf"], "figures.zero_raster_images_in_pdf") is True
            and require_bool(fg["visually_inspected"], "figures.visually_inspected") is True
        )
        checks["figures"] = bool(fg_ok)
        if not fg_ok:
            incomplete.append("figures:unmet")
    except ValueError as exc:
        schema_errors.append(str(exc))

    if schema_errors:
        verdict = SCHEMA_REJECT
    elif obstructions:
        verdict = "OBSTRUCTED"
    elif all(checks.values()):
        verdict = SCHEMA_PASS
    else:
        verdict = "PARTIAL_R2"

    return {
        "track": DESIGN["track"],
        "schema": DESIGN["schema"],
        "schema_revision": DESIGN["schema_revision"],
        "verdict": verdict,
        "checks": checks,
        "schema_errors": schema_errors,
        "obstructions": obstructions,
        "incomplete": incomplete,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", type=Path)
    parser.add_argument("--lean-source", type=Path, default=None)
    args = parser.parse_args()
    try:
        parsed = parse(args.record.read_bytes())
        result = reduce_wave53_r2(parsed, lean_source_path=args.lean_source)
    except (ValueError, json.JSONDecodeError, OSError) as exc:
        result = {
            "track": DESIGN["track"],
            "schema": DESIGN["schema"],
            "schema_revision": DESIGN["schema_revision"],
            "verdict": SCHEMA_REJECT,
            "checks": {},
            "schema_errors": [str(exc)],
            "obstructions": [],
            "incomplete": [],
        }
    print(json.dumps(result, indent=2, sort_keys=True))
