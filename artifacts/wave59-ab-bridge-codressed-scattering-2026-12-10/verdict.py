"""Frozen Task-0 fail-closed gate and deterministic verdict reducer for Wave 59 Track 2."""
from __future__ import annotations

import argparse
from decimal import Decimal, InvalidOperation
from hashlib import sha256
import json
import math
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
HEX64_RE = re.compile(r"^[0-9a-f]{64}$")
RFC8259_NUM_RE = re.compile(r"^-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?$")
IPV4_RE = re.compile(
    r"(?<![0-9.])(?:25[0-5]|2[0-4][0-9]|1[0-9]{2}|[1-9]?[0-9])"
    r"(?:\.(?:25[0-5]|2[0-4][0-9]|1[0-9]{2}|[1-9]?[0-9])){3}(?![0-9.])"
)
CHAT_ID_RE = re.compile(r"\bchat_[0-9a-f]{8}(?:-[0-9a-f]{4}){3}-[0-9a-f]{12}\b", re.IGNORECASE)

CLOSED = "AB_BRIDGE_CLOSED_ASYMPTOTICALLY"
SCOPED = "AB_BRIDGE_PARTIALLY_SCOPED"
OBSTRUCTED = "AB_BRIDGE_OBSTRUCTED"
INVALID = "INVALID_FAIL_CLOSED"


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def digest(blob: bytes) -> str:
    return sha256(blob).hexdigest()


def is_ascii_printable_key(key) -> bool:
    return type(key) is str and len(key) > 0 and key.isascii() and all(32 <= ord(ch) <= 126 for ch in key)


def _reject_constant(token: str):
    raise ValueError(f"nonfinite JSON constant: {token}")


def scan_raw_json_numbers(text: str) -> None:
    """Strict RFC-8259 raw JSON token scanner rejecting NaN, Inf, BOM, NUL, and binary64 overflow."""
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
                raise ValueError("unterminated JSON string")
            continue
        start = i
        while i < n and text[i] not in ' \t\r\n{}[],:"':
            i += 1
        tok = text[start:i]
        if tok in ("true", "false", "null"):
            continue
        if tok in ("NaN", "Infinity", "-Infinity", "+Infinity", "+NaN", "-NaN"):
            raise ValueError("nonfinite JSON token")
        if not RFC8259_NUM_RE.fullmatch(tok):
            raise ValueError(f"invalid JSON token: {tok!r}")
        if "." in tok or "e" in tok or "E" in tok:
            try:
                dec = Decimal(tok)
            except InvalidOperation as exc:
                raise ValueError("invalid decimal number") from exc
            require(dec.is_finite(), "nonfinite decimal number")
            try:
                fval = float(dec)
            except OverflowError as exc:
                raise ValueError("binary64 overflow number") from exc
            require(math.isfinite(fval), "nonfinite float conversion")


def _unique_pairs(pairs):
    out = {}
    for key, value in pairs:
        require(is_ascii_printable_key(key), f"invalid JSON key: {key!r}")
        require(key not in out, f"duplicate JSON key: {key}")
        out[key] = value
    return out


def finite_tree(value) -> None:
    if type(value) is dict:
        for k, v in value.items():
            require(is_ascii_printable_key(k), f"non-ASCII or non-printable key: {k!r}")
            finite_tree(v)
    elif type(value) is list:
        for item in value:
            finite_tree(item)
    elif type(value) is Decimal:
        require(value.is_finite(), "nonfinite Decimal")
        try:
            fval = float(value)
        except OverflowError as exc:
            raise ValueError("binary64 overflow Decimal") from exc
        require(math.isfinite(fval), "nonfinite Decimal float")
    elif type(value) is float:
        require(math.isfinite(value), "nonfinite float")


def parse(blob: bytes | str):
    """Strict exact-Decimal JSON parser enforcing zero silent fallbacks."""
    if isinstance(blob, (bytes, bytearray)):
        text = bytes(blob).decode("utf-8", errors="strict")
    elif isinstance(blob, str):
        text = blob
    else:
        raise ValueError(f"JSON input must be bytes or str (got {type(blob).__name__})")
    scan_raw_json_numbers(text)
    try:
        value = json.loads(
            text,
            parse_float=Decimal,
            parse_int=int,
            parse_constant=_reject_constant,
            object_pairs_hook=_unique_pairs,
        )
    except json.JSONDecodeError as exc:
        raise ValueError(f"malformed JSON: {exc}") from exc
    finite_tree(value)
    return value


def _to_json_obj(value):
    if isinstance(value, dict):
        return {k: _to_json_obj(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_to_json_obj(v) for v in value]
    if isinstance(value, Decimal):
        require(value.is_finite(), "nonfinite Decimal")
        fval = float(value)
        require(math.isfinite(fval), "nonfinite float")
        return fval
    if isinstance(value, float):
        require(math.isfinite(value), "nonfinite float")
        return value
    return value


def canonical_bytes(value) -> bytes:
    return (
        json.dumps(
            _to_json_obj(value),
            indent=2,
            sort_keys=True,
            allow_nan=False,
        )
        + "\n"
    ).encode("utf-8")


DESIGN = parse((HERE / "design_gate.json").read_bytes())


def exact_int(value, label: str, *, nonneg: bool = False) -> int:
    require(type(value) is int, f"{label} must be exact int (got {type(value).__name__})")
    require(not nonneg or value >= 0, f"{label} must be nonnegative int")
    return value


def exact_bool(value, label: str) -> bool:
    require(type(value) is bool, f"{label} must be bool (got {type(value).__name__})")
    return value


def exact_str(value, label: str) -> str:
    require(type(value) is str and len(value) > 0, f"{label} must be nonempty str")
    return value


def exact_real(value, label: str, *, nonneg: bool = False, positive: bool = False) -> Decimal:
    require(type(value) is not bool, f"{label} must be real number (got bool)")
    if type(value) is Decimal:
        dec = value
    elif type(value) is int:
        dec = Decimal(value)
    elif type(value) is float:
        require(math.isfinite(value), f"{label} must be finite float")
        dec = Decimal(repr(value))
    else:
        raise ValueError(f"{label} must be finite real number (got {type(value).__name__})")
    require(dec.is_finite(), f"{label} nonfinite")
    try:
        fval = float(dec)
    except OverflowError as exc:
        raise ValueError(f"{label} binary64 overflow") from exc
    require(math.isfinite(fval), f"{label} nonfinite float")
    if positive:
        require(dec > 0, f"{label} must be strictly positive")
    elif nonneg:
        require(dec >= 0, f"{label} must be nonnegative")
    return dec


def check_closed_dict(obj, expected_keys: set[str], label: str) -> dict:
    require(type(obj) is dict, f"{label} must be dict")
    actual = set(obj.keys())
    extra = sorted(actual - expected_keys)
    missing = sorted(expected_keys - actual)
    require(not extra, f"{label} has undeclared keys: {extra}")
    require(not missing, f"{label} missing required keys: {missing}")
    return obj


def _tol(name: str) -> Decimal:
    val = DESIGN["tolerances"][name]
    return val if type(val) is Decimal else Decimal(str(val))


def verify_hygiene_tree(root: Path) -> None:
    """Reject forbidden byte sequences, private host paths, IPv4, chat IDs, and em/en dashes."""
    forbidden = [bytes(seq) for seq in DESIGN["forbidden_byte_sequences"]]
    text_exts = {".py", ".json", ".md", ".lean", ".svg", ".txt", ".csv", ".ini", ".sh"}
    for path in sorted(root.rglob("*")):
        rel = path.relative_to(root).as_posix()
        require(not path.is_symlink(), f"symlink disallowed: {rel}")
        require("__pycache__" not in rel and not rel.endswith(".pyc"), f"bytecode present: {rel}")
        if not path.is_file():
            continue
        if path.suffix.lower() in (".png", ".pdf"):
            continue
        data = path.read_bytes()
        lower = data.lower()
        name_lower = rel.lower().encode("utf-8")
        for seq in forbidden:
            require(seq not in data and seq not in lower and seq not in name_lower, f"hygiene violation in {rel}")
        if path.suffix.lower() in text_exts:
            txt = data.decode("utf-8", errors="strict")
            require("\u2013" not in txt and "\u2014" not in txt, f"en/em dash disallowed in {rel}")
            require(CHAT_ID_RE.search(txt) is None, f"chat ID disallowed in {rel}")
            require(IPV4_RE.search(txt) is None, f"IPv4 address disallowed in {rel}")


def verify_local_sources(repo_root: Path) -> None:
    """Verify every pinned baseline input file exists on disk with exact SHA-256."""
    pinned = DESIGN["pinned_baseline_inputs"]
    root_resolved = repo_root.resolve()
    for rel, expected_sha in pinned.items():
        require(bool(HEX64_RE.fullmatch(expected_sha)), f"bad pinned digest for {rel}")
        target = (root_resolved / rel).resolve()
        require(root_resolved in target.parents and target.is_file(), f"missing baseline input: {rel}")
        actual_sha = digest(target.read_bytes())
        require(actual_sha == expected_sha, f"baseline input digest drift: {rel}")


def _validate_source_digests(doc_digests, repo_root: Path | None) -> None:
    pinned = DESIGN["pinned_baseline_inputs"]
    sd = check_closed_dict(doc_digests, set(pinned.keys()), "source_digests")
    for rel, expected_sha in pinned.items():
        got = exact_str(sd[rel], f"source_digests[{rel}]")
        require(bool(HEX64_RE.fullmatch(got)), f"invalid SHA-256 format for {rel}")
        require(got == expected_sha, f"source_digests mismatch for {rel}")
    if repo_root is not None:
        verify_local_sources(repo_root)


def _validate_ab1(raw) -> dict:
    keys = {
        "areas_count",
        "clock_ranks_count",
        "grid_points_total",
        "lorentz_relations_per_point",
        "slab_dimension",
        "sinh_taylor_vs_mpmath_max_err",
        "full_delta_omega_included",
        "full_vs_truncated_omega_excited_rel_diff_a23",
        "signed_chart_roundtrip_err",
        "fiber_constraint_defect",
        "adjoint_defect_max",
        "codressed_raw_area_exponent",
        "codressed_norm_area_exponent",
        "codressed_norm_eps_a23_k128",
        "codressed_norm_eps_a26_k512",
        "k_truncation_raw_k32",
        "k_truncation_raw_k512",
        "k_truncation_suppression_ratio",
        "fixed_k_high_a_turnover_observed",
        "negative_q_spill_prob_shape4_j4",
        "signed_q_defect_shape4_j4_a23",
        "physical_q_ge0_proj_defect_shape4_j4_a23",
        "full_opnorm_k64_a23",
        "full_opnorm_k256_a23",
        "full_opnorm_k_growth_exponent",
        "angular_wall_l3_defect_k512_a23",
        "spacelike_ideal_exact_commutator",
        "spacelike_grav_linear_area_exponent",
        "spacelike_grav_nonlinear_area_exponent",
        "spacelike_grav_linear_a26_k512",
        "spacelike_k_boundary_k32",
        "spacelike_k_boundary_k512",
        "ab1_lorentz_scaling_pass",
        "ab1_k_separation_pass",
        "ab1_microcausality_decay_pass",
        "ab1_scope_walls_measured_pass",
    }
    s = check_closed_dict(raw, keys, "ab1_codressed_boost_microcausality")

    n_a = exact_int(s["areas_count"], "ab1.areas_count", nonneg=True)
    n_k = exact_int(s["clock_ranks_count"], "ab1.clock_ranks_count", nonneg=True)
    n_pts = exact_int(s["grid_points_total"], "ab1.grid_points_total", nonneg=True)
    n_rel = exact_int(s["lorentz_relations_per_point"], "ab1.lorentz_relations_per_point", nonneg=True)
    slab_dim = exact_int(s["slab_dimension"], "ab1.slab_dimension", nonneg=True)
    require(n_pts >= n_a * n_k, "ab1.grid_points_total smaller than areas_count * clock_ranks_count")

    sinh_err = exact_real(s["sinh_taylor_vs_mpmath_max_err"], "ab1.sinh_taylor_vs_mpmath_max_err", nonneg=True)
    full_dw = exact_bool(s["full_delta_omega_included"], "ab1.full_delta_omega_included")
    dw_diff = exact_real(
        s["full_vs_truncated_omega_excited_rel_diff_a23"],
        "ab1.full_vs_truncated_omega_excited_rel_diff_a23",
        nonneg=True,
    )
    rt_err = exact_real(s["signed_chart_roundtrip_err"], "ab1.signed_chart_roundtrip_err", nonneg=True)
    fib_err = exact_real(s["fiber_constraint_defect"], "ab1.fiber_constraint_defect", nonneg=True)
    adj_err = exact_real(s["adjoint_defect_max"], "ab1.adjoint_defect_max", nonneg=True)

    raw_exp = exact_real(s["codressed_raw_area_exponent"], "ab1.codressed_raw_area_exponent")
    norm_exp = exact_real(s["codressed_norm_area_exponent"], "ab1.codressed_norm_area_exponent")
    eps_23 = exact_real(s["codressed_norm_eps_a23_k128"], "ab1.codressed_norm_eps_a23_k128", nonneg=True)
    eps_26 = exact_real(s["codressed_norm_eps_a26_k512"], "ab1.codressed_norm_eps_a26_k512", nonneg=True)

    k32 = exact_real(s["k_truncation_raw_k32"], "ab1.k_truncation_raw_k32", nonneg=True)
    k512 = exact_real(s["k_truncation_raw_k512"], "ab1.k_truncation_raw_k512", nonneg=True)
    k_ratio = exact_real(s["k_truncation_suppression_ratio"], "ab1.k_truncation_suppression_ratio", nonneg=True)
    turnover = exact_bool(s["fixed_k_high_a_turnover_observed"], "ab1.fixed_k_high_a_turnover_observed")

    neg_spill = exact_real(s["negative_q_spill_prob_shape4_j4"], "ab1.negative_q_spill_prob_shape4_j4", nonneg=True)
    require(neg_spill <= Decimal(1), "ab1.negative_q_spill_prob_shape4_j4 cannot exceed 1")
    sq_def = exact_real(s["signed_q_defect_shape4_j4_a23"], "ab1.signed_q_defect_shape4_j4_a23", nonneg=True)
    pq_def = exact_real(
        s["physical_q_ge0_proj_defect_shape4_j4_a23"],
        "ab1.physical_q_ge0_proj_defect_shape4_j4_a23",
        nonneg=True,
    )
    op_64 = exact_real(s["full_opnorm_k64_a23"], "ab1.full_opnorm_k64_a23", nonneg=True)
    op_256 = exact_real(s["full_opnorm_k256_a23"], "ab1.full_opnorm_k256_a23", nonneg=True)
    op_exp = exact_real(s["full_opnorm_k_growth_exponent"], "ab1.full_opnorm_k_growth_exponent")
    wall_l3 = exact_real(s["angular_wall_l3_defect_k512_a23"], "ab1.angular_wall_l3_defect_k512_a23", nonneg=True)

    sl_ideal = exact_real(s["spacelike_ideal_exact_commutator"], "ab1.spacelike_ideal_exact_commutator", nonneg=True)
    sl_lin_exp = exact_real(s["spacelike_grav_linear_area_exponent"], "ab1.spacelike_grav_linear_area_exponent")
    sl_nonlin_exp = exact_real(
        s["spacelike_grav_nonlinear_area_exponent"], "ab1.spacelike_grav_nonlinear_area_exponent"
    )
    sl_lin_26 = exact_real(s["spacelike_grav_linear_a26_k512"], "ab1.spacelike_grav_linear_a26_k512", nonneg=True)
    sl_k32 = exact_real(s["spacelike_k_boundary_k32"], "ab1.spacelike_k_boundary_k32", nonneg=True)
    sl_k512 = exact_real(s["spacelike_k_boundary_k512"], "ab1.spacelike_k_boundary_k512", nonneg=True)

    f_scale = exact_bool(s["ab1_lorentz_scaling_pass"], "ab1.ab1_lorentz_scaling_pass")
    f_ksep = exact_bool(s["ab1_k_separation_pass"], "ab1.ab1_k_separation_pass")
    f_micro = exact_bool(s["ab1_microcausality_decay_pass"], "ab1.ab1_microcausality_decay_pass")
    f_walls = exact_bool(s["ab1_scope_walls_measured_pass"], "ab1.ab1_scope_walls_measured_pass")

    calc_scale = (
        n_a >= 6
        and n_k >= 5
        and n_pts >= 30
        and n_rel == 15
        and slab_dim == 480
        and sinh_err <= _tol("ab1_sinh_taylor_mpmath_max")
        and full_dw
        and rt_err <= _tol("ab1_roundtrip_err_max")
        and fib_err <= _tol("ab1_fiber_constraint_max")
        and adj_err <= _tol("ab1_adjoint_defect_max")
        and _tol("ab1_raw_area_exp_min") <= raw_exp <= _tol("ab1_raw_area_exp_max")
        and _tol("ab1_norm_area_exp_min") <= norm_exp <= _tol("ab1_norm_area_exp_max")
        and eps_23 <= _tol("ab1_codressed_norm_a23_k128_max")
        and eps_26 <= _tol("ab1_codressed_norm_a26_k512_max")
    )
    calc_ksep = (
        k512 <= _tol("ab1_k_trunc_raw_k512_max")
        and k32 > k512
        and k_ratio >= _tol("ab1_k_suppression_ratio_min")
    )
    calc_micro = (
        sl_ideal <= _tol("ab1_spacelike_ideal_max")
        and _tol("ab1_spacelike_grav_lin_exp_min") <= sl_lin_exp <= _tol("ab1_spacelike_grav_lin_exp_max")
        and _tol("ab1_spacelike_grav_nonlin_exp_min") <= sl_nonlin_exp <= _tol("ab1_spacelike_grav_nonlin_exp_max")
        and sl_lin_26 <= _tol("ab1_spacelike_grav_lin_a26_max")
        and sl_k512 <= _tol("ab1_spacelike_k_boundary_k512_max")
        and sl_k512 < sl_k32
    )
    calc_walls = (
        _tol("ab1_full_vs_trunc_omega_diff_min") <= dw_diff <= _tol("ab1_full_vs_trunc_omega_diff_max")
        and _tol("ab1_neg_q_spill_min") <= neg_spill <= _tol("ab1_neg_q_spill_max")
        and sq_def <= _tol("ab1_signed_q_shape4_max")
        and pq_def >= _tol("ab1_phys_qge0_defect_min")
        and op_64 >= _tol("ab1_opnorm_k64_min")
        and op_256 >= _tol("ab1_opnorm_k256_min")
        and op_256 > op_64
        and _tol("ab1_opnorm_k_exp_min") <= op_exp <= _tol("ab1_opnorm_k_exp_max")
        and wall_l3 >= _tol("ab1_angular_wall_l3_min")
    )

    require(f_scale == calc_scale, "ab1.ab1_lorentz_scaling_pass inconsistent with AB1 scaling metrics")
    require(f_ksep == calc_ksep, "ab1.ab1_k_separation_pass inconsistent with AB1 K-truncation metrics")
    require(f_micro == calc_micro, "ab1.ab1_microcausality_decay_pass inconsistent with AB1 microcausality metrics")
    require(f_walls == calc_walls, "ab1.ab1_scope_walls_measured_pass inconsistent with AB1 scope-wall metrics")

    return {
        "ab1_lorentz_scaling_pass": f_scale,
        "ab1_k_separation_pass": f_ksep,
        "ab1_microcausality_decay_pass": f_micro,
        "ab1_scope_walls_measured_pass": f_walls,
        "fixed_k_high_a_turnover_observed": turnover,
    }


def _validate_ab2(raw) -> dict:
    keys = {
        "energies_count",
        "impacts_count",
        "ir_lv_codressed_area_exponent",
        "ir_lv_codressed_a26_k512",
        "ir_lv_horizon_deflection_exponent",
        "ir_lv_horizon_deflection_a26",
        "interior_vs_qge0_smatrix_defect_ratio",
        "opnorm_smatrix_boost_defect_k256_a23",
        "smooth_regge_slope_q2_0p25",
        "smooth_regge_max_slope_strip",
        "smooth_regge_local_max_slope",
        "smooth_regge_pr153_diff",
        "smooth_s_unitarity_err_max",
        "smooth_s_optical_err_max",
        "smooth_elastic_norm_max",
        "smooth_ews_proj_el_min_delay",
        "smooth_ews_ws_min_delay",
        "smooth_precursor_weight_max",
        "ab2_ir_lorentz_decay_pass",
        "ab2_smooth_regge_pass",
        "ab2_smooth_ews_causal_pass",
    }
    s = check_closed_dict(raw, keys, "ab2_relational_smatrix_flat_limit")

    n_e = exact_int(s["energies_count"], "ab2.energies_count", nonneg=True)
    n_b = exact_int(s["impacts_count"], "ab2.impacts_count", nonneg=True)
    ir_exp = exact_real(s["ir_lv_codressed_area_exponent"], "ab2.ir_lv_codressed_area_exponent")
    ir_26 = exact_real(s["ir_lv_codressed_a26_k512"], "ab2.ir_lv_codressed_a26_k512", nonneg=True)
    def_exp = exact_real(s["ir_lv_horizon_deflection_exponent"], "ab2.ir_lv_horizon_deflection_exponent")
    def_26 = exact_real(s["ir_lv_horizon_deflection_a26"], "ab2.ir_lv_horizon_deflection_a26", nonneg=True)
    qge0_rat = exact_real(
        s["interior_vs_qge0_smatrix_defect_ratio"],
        "ab2.interior_vs_qge0_smatrix_defect_ratio",
        nonneg=True,
    )
    op_smat = exact_real(
        s["opnorm_smatrix_boost_defect_k256_a23"],
        "ab2.opnorm_smatrix_boost_defect_k256_a23",
        nonneg=True,
    )

    sl_025 = exact_real(s["smooth_regge_slope_q2_0p25"], "ab2.smooth_regge_slope_q2_0p25", nonneg=True)
    sl_max = exact_real(s["smooth_regge_max_slope_strip"], "ab2.smooth_regge_max_slope_strip", nonneg=True)
    sl_loc = exact_real(s["smooth_regge_local_max_slope"], "ab2.smooth_regge_local_max_slope", nonneg=True)
    pr_diff = exact_real(s["smooth_regge_pr153_diff"], "ab2.smooth_regge_pr153_diff", nonneg=True)

    u_err = exact_real(s["smooth_s_unitarity_err_max"], "ab2.smooth_s_unitarity_err_max", nonneg=True)
    o_err = exact_real(s["smooth_s_optical_err_max"], "ab2.smooth_s_optical_err_max", nonneg=True)
    el_norm = exact_real(s["smooth_elastic_norm_max"], "ab2.smooth_elastic_norm_max", nonneg=True)
    el_del = exact_real(s["smooth_ews_proj_el_min_delay"], "ab2.smooth_ews_proj_el_min_delay")
    ws_del = exact_real(s["smooth_ews_ws_min_delay"], "ab2.smooth_ews_ws_min_delay")
    sm_prec = exact_real(s["smooth_precursor_weight_max"], "ab2.smooth_precursor_weight_max", nonneg=True)

    f_ir = exact_bool(s["ab2_ir_lorentz_decay_pass"], "ab2.ab2_ir_lorentz_decay_pass")
    f_regge = exact_bool(s["ab2_smooth_regge_pass"], "ab2.ab2_smooth_regge_pass")
    f_ews = exact_bool(s["ab2_smooth_ews_causal_pass"], "ab2.ab2_smooth_ews_causal_pass")

    calc_ir = (
        n_e >= 6
        and n_b >= 4
        and ir_exp <= _tol("ab2_ir_codressed_exp_max")
        and ir_26 <= _tol("ab2_ir_codressed_a26_max")
        and def_exp <= _tol("ab2_ir_horizon_deflection_exp_max")
        and def_26 <= _tol("ab2_ir_horizon_deflection_a26_max")
        and qge0_rat >= _tol("ab2_interior_vs_qge0_ratio_min")
        and op_smat >= _tol("ab2_opnorm_smatrix_defect_min")
    )
    calc_regge = (
        sl_025 < _tol("ab2_smooth_regge_q2_0p25_max")
        and sl_max < _tol("ab2_smooth_regge_strip_max")
        and sl_loc < _tol("ab2_smooth_regge_local_max")
        and pr_diff <= _tol("ab2_smooth_regge_pr153_diff_max")
    )
    calc_ews = (
        u_err <= _tol("ab2_unitarity_err_max")
        and o_err <= _tol("ab2_optical_err_max")
        and el_norm <= _tol("ab2_elastic_norm_max")
        and el_del >= _tol("ab2_ews_delay_floor")
        and ws_del >= _tol("ab2_ews_delay_floor")
        and sm_prec <= _tol("ab2_smooth_precursor_max")
    )

    require(f_ir == calc_ir, "ab2.ab2_ir_lorentz_decay_pass inconsistent with AB2 IR metrics")
    require(f_regge == calc_regge, "ab2.ab2_smooth_regge_pass inconsistent with AB2 Regge metrics")
    require(f_ews == calc_ews, "ab2.ab2_smooth_ews_causal_pass inconsistent with AB2 EWS/unitarity metrics")

    return {
        "ab2_ir_lorentz_decay_pass": f_ir,
        "ab2_smooth_regge_pass": f_regge,
        "ab2_smooth_ews_causal_pass": f_ews,
        "smooth_precursor_weight_max": sm_prec,
    }


def _validate_ab3(raw, smooth_precursor: Decimal) -> dict:
    keys = {
        "undressed_boost_defect_a23_k128_low",
        "undressed_boost_defect_a23_k128_exc",
        "undressed_vs_codressed_suppression_factor",
        "undressed_ir_lv_a26_nonvanishing",
        "sharp_regge_local_spike_max",
        "sharp_ews_min_delay",
        "sharp_precursor_weight_max",
        "sharp_vs_smooth_precursor_ratio",
        "ab3_undressed_control_pass",
        "ab3_sharp_vs_smooth_pass",
        "fixed_k_flat_space_limit_unobstructed",
        "physical_q_ge0_and_opnorm_closure_holds",
        "microscopic_hamiltonian_bridge_closed",
        "c2_and_massless_2grav_closed",
        "counterfactuals",
    }
    s = check_closed_dict(raw, keys, "ab3_controls_and_scope")

    und_low = exact_real(s["undressed_boost_defect_a23_k128_low"], "ab3.undressed_boost_defect_a23_k128_low", nonneg=True)
    und_exc = exact_real(s["undressed_boost_defect_a23_k128_exc"], "ab3.undressed_boost_defect_a23_k128_exc", nonneg=True)
    und_sup = exact_real(
        s["undressed_vs_codressed_suppression_factor"],
        "ab3.undressed_vs_codressed_suppression_factor",
        nonneg=True,
    )
    und_ir = exact_real(s["undressed_ir_lv_a26_nonvanishing"], "ab3.undressed_ir_lv_a26_nonvanishing", nonneg=True)

    sh_spike = exact_real(s["sharp_regge_local_spike_max"], "ab3.sharp_regge_local_spike_max", nonneg=True)
    sh_ews = exact_real(s["sharp_ews_min_delay"], "ab3.sharp_ews_min_delay")
    sh_prec = exact_real(s["sharp_precursor_weight_max"], "ab3.sharp_precursor_weight_max", nonneg=True)
    sh_ratio = exact_real(s["sharp_vs_smooth_precursor_ratio"], "ab3.sharp_vs_smooth_precursor_ratio", nonneg=True)

    f_und = exact_bool(s["ab3_undressed_control_pass"], "ab3.ab3_undressed_control_pass")
    f_sharp = exact_bool(s["ab3_sharp_vs_smooth_pass"], "ab3.ab3_sharp_vs_smooth_pass")

    s_fk = exact_bool(s["fixed_k_flat_space_limit_unobstructed"], "ab3.fixed_k_flat_space_limit_unobstructed")
    s_qop = exact_bool(
        s["physical_q_ge0_and_opnorm_closure_holds"], "ab3.physical_q_ge0_and_opnorm_closure_holds"
    )
    s_ham = exact_bool(s["microscopic_hamiltonian_bridge_closed"], "ab3.microscopic_hamiltonian_bridge_closed")
    s_c2 = exact_bool(s["c2_and_massless_2grav_closed"], "ab3.c2_and_massless_2grav_closed")

    calc_und = (
        _tol("ab3_undressed_low_min") <= und_low <= _tol("ab3_undressed_low_max")
        and _tol("ab3_undressed_exc_min") <= und_exc <= _tol("ab3_undressed_exc_max")
        and und_sup >= _tol("ab3_undressed_suppression_min")
        and und_ir >= _tol("ab3_undressed_ir_lv_min")
    )
    calc_sharp = (
        sh_spike > _tol("ab3_sharp_regge_spike_min")
        and sh_ews <= _tol("ab3_sharp_ews_negative_max")
        and sh_prec > smooth_precursor
        and sh_ratio >= _tol("ab3_sharp_precursor_ratio_min")
    )

    require(f_und == calc_und, "ab3.ab3_undressed_control_pass inconsistent with undressed control metrics")
    require(f_sharp == calc_sharp, "ab3.ab3_sharp_vs_smooth_pass inconsistent with sharp-vs-smooth metrics")

    cf_keys = set(DESIGN["counterfactual_keys"])
    cf = check_closed_dict(s["counterfactuals"], cf_keys, "ab3.counterfactuals")
    allowed = set(DESIGN["allowed_verdicts"]) - {INVALID}
    for k in cf_keys:
        val = exact_str(cf[k], f"ab3.counterfactuals[{k}]")
        require(val in allowed, f"ab3.counterfactuals[{k}] invalid verdict: {val}")

    return {
        "ab3_undressed_control_pass": f_und,
        "ab3_sharp_vs_smooth_pass": f_sharp,
        "fixed_k_flat_space_limit_unobstructed": s_fk,
        "physical_q_ge0_and_opnorm_closure_holds": s_qop,
        "microscopic_hamiltonian_bridge_closed": s_ham,
        "c2_and_massless_2grav_closed": s_c2,
        "counterfactuals": dict(cf),
    }


def _validate_ledger(raw) -> dict:
    keys = {
        "mass_dim_R1", "mass_dim_R2", "mass_dim_R3", "mass_dim_R4",
        "slope_R1", "slope_R2", "slope_R3", "slope_R4",
        "r1_r4_non_conflation_preserved",
        "boundary_open_items_tracked",
        "lean_version", "lean_theorems", "lean_mutations_killed",
        "lean_axioms", "lean_sorry", "lean_warnings", "lean_imports",
        "lean_ground_filler", "lean_all_parametric",
        "gigalean_pins", "gigalean_declarations", "gigalean_sorry",
        "gigalean_axioms", "gigalean_vbm_writes",
        "tamper_kills", "paid_usd", "spark_launches",
        "figures_count", "figures_arial_only", "figures_zero_raster",
        "figures_300dpi", "figures_svg_present", "figures_visually_inspected",
    }
    l3 = check_closed_dict(raw, keys, "ledger_and_verification")

    dims = {f"R{i}": exact_int(l3[f"mass_dim_R{i}"], f"ledger.mass_dim_R{i}") for i in range(1, 5)}
    slopes = {f"R{i}": exact_int(l3[f"slope_R{i}"], f"ledger.slope_R{i}") for i in range(1, 5)}
    r_preserved = exact_bool(l3["r1_r4_non_conflation_preserved"], "ledger.r1_r4_non_conflation_preserved")
    calc_r = (
        dims == DESIGN["required_r_mass_dims"]
        and slopes == DESIGN["required_r_slopes"]
        and slopes["R3"] * slopes["R4"] < 0
    )
    require(r_preserved == calc_r, "ledger.r1_r4_non_conflation_preserved inconsistent with mass_dims/slopes")

    open_tracked = exact_bool(l3["boundary_open_items_tracked"], "ledger.boundary_open_items_tracked")

    lean_ver = exact_str(l3["lean_version"], "ledger.lean_version")
    n_thm = exact_int(l3["lean_theorems"], "ledger.lean_theorems", nonneg=True)
    n_kill = exact_int(l3["lean_mutations_killed"], "ledger.lean_mutations_killed", nonneg=True)
    n_ax = exact_int(l3["lean_axioms"], "ledger.lean_axioms", nonneg=True)
    n_sor = exact_int(l3["lean_sorry"], "ledger.lean_sorry", nonneg=True)
    n_warn = exact_int(l3["lean_warnings"], "ledger.lean_warnings", nonneg=True)
    n_imp = exact_int(l3["lean_imports"], "ledger.lean_imports", nonneg=True)
    n_fill = exact_int(l3["lean_ground_filler"], "ledger.lean_ground_filler", nonneg=True)
    all_param = exact_bool(l3["lean_all_parametric"], "ledger.lean_all_parametric")

    gl_pins = exact_int(l3["gigalean_pins"], "ledger.gigalean_pins", nonneg=True)
    gl_decls = exact_int(l3["gigalean_declarations"], "ledger.gigalean_declarations", nonneg=True)
    gl_sor = exact_int(l3["gigalean_sorry"], "ledger.gigalean_sorry", nonneg=True)
    gl_ax = exact_int(l3["gigalean_axioms"], "ledger.gigalean_axioms", nonneg=True)
    gl_vbm = exact_int(l3["gigalean_vbm_writes"], "ledger.gigalean_vbm_writes", nonneg=True)

    t_kills = exact_int(l3["tamper_kills"], "ledger.tamper_kills", nonneg=True)
    paid = exact_int(l3["paid_usd"], "ledger.paid_usd", nonneg=True)
    sparks = exact_int(l3["spark_launches"], "ledger.spark_launches", nonneg=True)

    f_cnt = exact_int(l3["figures_count"], "ledger.figures_count", nonneg=True)
    f_arial = exact_bool(l3["figures_arial_only"], "ledger.figures_arial_only")
    f_vec = exact_bool(l3["figures_zero_raster"], "ledger.figures_zero_raster")
    f_dpi = exact_bool(l3["figures_300dpi"], "ledger.figures_300dpi")
    f_svg = exact_bool(l3["figures_svg_present"], "ledger.figures_svg_present")
    f_vis = exact_bool(l3["figures_visually_inspected"], "ledger.figures_visually_inspected")

    fig_cfg = DESIGN["figures"]
    cmp_cfg = DESIGN["compute_policy"]
    require(lean_ver == "4.36.0", "Lean version must be 4.36.0")
    require(n_thm >= DESIGN["minimum_lean_theorems"], "insufficient Lean theorems")
    require(n_ax == 0 and n_sor == 0 and n_warn == 0 and n_imp == 0 and n_fill == 0, "Lean hygiene gate failed")
    require(n_kill == n_thm and all_param, "Lean mutation or parametric gate failed")
    require(gl_pins >= DESIGN["minimum_gigalean_pins"] and gl_decls > 0, "insufficient GigaLean pins")
    require(gl_sor == 0 and gl_ax == 0 and gl_vbm <= cmp_cfg["max_vbm_writes"], "GigaLean hygiene gate failed")
    require(t_kills >= DESIGN["minimum_tamper_kills"], "insufficient tamper kills")
    require(paid <= cmp_cfg["max_paid_usd"] and sparks <= cmp_cfg["max_spark_launches"], "compute budget violated")
    require(fig_cfg["min_count"] <= f_cnt <= fig_cfg["max_count"], "figure count out of bounds")
    require(f_arial and f_vec and f_dpi and f_svg and f_vis, "figure verification gate failed")

    return {
        "r1_r4_non_conflation_preserved": r_preserved,
        "boundary_open_items_tracked": open_tracked,
    }


def evaluate(doc, *, repo_root: Path | None = None) -> dict:
    top_keys = {
        "schema_version",
        "track",
        "baseline_commit",
        "lane",
        "mirror",
        "source_digests",
        "ab1_codressed_boost_microcausality",
        "ab2_relational_smatrix_flat_limit",
        "ab3_controls_and_scope",
        "ledger_and_verification",
    }
    root = check_closed_dict(doc, top_keys, "evidence")
    require(exact_int(root["schema_version"], "schema_version") == DESIGN["schema_version"], "schema_version mismatch")
    require(exact_str(root["track"], "track") == DESIGN["track"], "track mismatch")
    require(exact_str(root["baseline_commit"], "baseline_commit") == DESIGN["baseline_commit"], "baseline_commit mismatch")
    require(exact_str(root["lane"], "lane") == DESIGN["lane"], "lane mismatch")
    require(exact_str(root["mirror"], "mirror") == DESIGN["mirror"], "mirror mismatch")

    _validate_source_digests(root["source_digests"], repo_root)
    ab1 = _validate_ab1(root["ab1_codressed_boost_microcausality"])
    ab2 = _validate_ab2(root["ab2_relational_smatrix_flat_limit"])
    ab3 = _validate_ab3(root["ab3_controls_and_scope"], ab2["smooth_precursor_weight_max"])
    led = _validate_ledger(root["ledger_and_verification"])

    # Cross-section scope consistency: if fixed-K turnover was observed, fixed-K limit cannot be unobstructed.
    require(
        not (ab1["fixed_k_high_a_turnover_observed"] and ab3["fixed_k_flat_space_limit_unobstructed"]),
        "contradictory fixed-K turnover vs fixed_k_flat_space_limit_unobstructed",
    )

    obstructed = (
        not ab1["ab1_lorentz_scaling_pass"]
        or not ab1["ab1_k_separation_pass"]
        or not ab1["ab1_microcausality_decay_pass"]
        or not ab1["ab1_scope_walls_measured_pass"]
        or not ab2["ab2_ir_lorentz_decay_pass"]
        or not ab2["ab2_smooth_regge_pass"]
        or not ab2["ab2_smooth_ews_causal_pass"]
        or not ab3["ab3_undressed_control_pass"]
        or not ab3["ab3_sharp_vs_smooth_pass"]
        or not led["r1_r4_non_conflation_preserved"]
        or not led["boundary_open_items_tracked"]
    )
    all_scope_closed = (
        ab3["fixed_k_flat_space_limit_unobstructed"]
        and ab3["physical_q_ge0_and_opnorm_closure_holds"]
        and ab3["microscopic_hamiltonian_bridge_closed"]
        and ab3["c2_and_massless_2grav_closed"]
    )
    if obstructed:
        verdict = OBSTRUCTED
    elif all_scope_closed:
        verdict = CLOSED
    else:
        verdict = SCOPED

    cf = ab3["counterfactuals"]
    require(cf["F0_baseline"] == verdict, "counterfactual F0_baseline disagrees with computed verdict")
    expected_f1 = OBSTRUCTED if obstructed else CLOSED
    require(cf["F1_all_scope_closed"] == expected_f1, "counterfactual F1_all_scope_closed inconsistent")
    for key in ("F2_undressed_only", "F3_sharp_truncation_only", "F4_microcausality_nondecay", "F5_r_conflated"):
        require(cf[key] == OBSTRUCTED, f"counterfactual {key} must classify as {OBSTRUCTED}")

    return {
        "verdict": verdict,
        "ab1_lorentz_scaling_pass": ab1["ab1_lorentz_scaling_pass"],
        "ab1_k_separation_pass": ab1["ab1_k_separation_pass"],
        "ab1_microcausality_decay_pass": ab1["ab1_microcausality_decay_pass"],
        "ab1_scope_walls_measured_pass": ab1["ab1_scope_walls_measured_pass"],
        "ab2_ir_lorentz_decay_pass": ab2["ab2_ir_lorentz_decay_pass"],
        "ab2_smooth_regge_pass": ab2["ab2_smooth_regge_pass"],
        "ab2_smooth_ews_causal_pass": ab2["ab2_smooth_ews_causal_pass"],
        "ab3_undressed_control_pass": ab3["ab3_undressed_control_pass"],
        "ab3_sharp_vs_smooth_pass": ab3["ab3_sharp_vs_smooth_pass"],
        "fixed_k_flat_space_limit_unobstructed": ab3["fixed_k_flat_space_limit_unobstructed"],
        "physical_q_ge0_and_opnorm_closure_holds": ab3["physical_q_ge0_and_opnorm_closure_holds"],
        "microscopic_hamiltonian_bridge_closed": ab3["microscopic_hamiltonian_bridge_closed"],
        "c2_and_massless_2grav_closed": ab3["c2_and_massless_2grav_closed"],
        "r1_r4_non_conflation_preserved": led["r1_r4_non_conflation_preserved"],
        "boundary_open_items_tracked": led["boundary_open_items_tracked"],
    }


def classify(blob: bytes | str, *, repo_root: Path | None = None) -> dict:
    try:
        parsed = parse(blob)
        return evaluate(parsed, repo_root=repo_root)
    except (ValueError, TypeError, OverflowError, RecursionError, UnicodeDecodeError) as exc:
        return {"verdict": INVALID, "error": str(exc)}


def read_verdict(path: Path | str, *, repo_root: Path | None = None) -> dict:
    try:
        raw = Path(path).read_bytes()
    except OSError as exc:
        return {"verdict": INVALID, "error": str(exc)}
    return classify(raw, repo_root=repo_root)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "evidence",
        nargs="?",
        type=Path,
        default=HERE / "results/evidence.json",
    )
    parser.add_argument("--repo", type=Path, default=HERE.parents[1])
    args = parser.parse_args()
    res = read_verdict(args.evidence, repo_root=args.repo)
    print(res["verdict"])
    raise SystemExit(1 if res["verdict"] == INVALID else 0)


if __name__ == "__main__":
    main()
