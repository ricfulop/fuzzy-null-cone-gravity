"""Frozen Task-0 Schema v5 v4 fail-closed gate and verdict reducer for Wave 58 Track 2."""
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

VERIFIED = "EINSTEIN_1LOOP_CAUSAL_UV_VERIFIED"
PARTIAL = "EINSTEIN_1LOOP_PARTIALLY_CLOSED"
OBSTRUCTED = "EINSTEIN_1LOOP_CAUSALITY_OBSTRUCTED"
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
    """Strict exact-Decimal JSON parser enforcing Schema v5 v4 hygiene."""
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


def _validate_l1(l1_raw) -> dict:
    keys = {
        "sinpi_eg_forward_rel_diff_alpha316",
        "sinpi_yg_buggy_forward_rel_diff_alpha316",
        "hh_pp_2j0_alpha1000_deficit",
        "hh_pp_2j0_lvl1_lvl2_err",
        "hh_pp_2j0_buggy_lvl1_lvl2_err",
        "hg_pp_2j2_alpha1000_deficit",
        "bare_v_theta_symmetry_max_err",
        "gamma_reflection_probes_count",
        "gamma_reflection_max_rel_err",
        "klt_crossed_channels_count",
        "klt_kinematic_configs_per_channel",
        "klt_gauge_ward_max_rel_err",
        "klt_soft_weinberg_max_rel_err",
        "klt_crossing_s_u_max_rel_err",
        "klt_little_group_scaling_max_rel_err",
        "l1_kernel_fix_pass",
        "l1_klt_crossing_pass",
    }
    l1 = check_closed_dict(l1_raw, keys, "l1_kernel_and_klt")

    fwd_fixed = exact_real(l1["sinpi_eg_forward_rel_diff_alpha316"], "l1.sinpi_eg_forward_rel_diff_alpha316", nonneg=True)
    fwd_buggy = exact_real(l1["sinpi_yg_buggy_forward_rel_diff_alpha316"], "l1.sinpi_yg_buggy_forward_rel_diff_alpha316", nonneg=True)
    hh_def = exact_real(l1["hh_pp_2j0_alpha1000_deficit"], "l1.hh_pp_2j0_alpha1000_deficit")
    hh_err = exact_real(l1["hh_pp_2j0_lvl1_lvl2_err"], "l1.hh_pp_2j0_lvl1_lvl2_err", nonneg=True)
    hh_buggy_err = exact_real(l1["hh_pp_2j0_buggy_lvl1_lvl2_err"], "l1.hh_pp_2j0_buggy_lvl1_lvl2_err", nonneg=True)
    hg_def = exact_real(l1["hg_pp_2j2_alpha1000_deficit"], "l1.hg_pp_2j2_alpha1000_deficit")
    sym_err = exact_real(l1["bare_v_theta_symmetry_max_err"], "l1.bare_v_theta_symmetry_max_err", nonneg=True)
    gam_cnt = exact_int(l1["gamma_reflection_probes_count"], "l1.gamma_reflection_probes_count", nonneg=True)
    gam_err = exact_real(l1["gamma_reflection_max_rel_err"], "l1.gamma_reflection_max_rel_err", nonneg=True)

    klt_ch = exact_int(l1["klt_crossed_channels_count"], "l1.klt_crossed_channels_count", nonneg=True)
    klt_cfg = exact_int(l1["klt_kinematic_configs_per_channel"], "l1.klt_kinematic_configs_per_channel", nonneg=True)
    ward_err = exact_real(l1["klt_gauge_ward_max_rel_err"], "l1.klt_gauge_ward_max_rel_err", nonneg=True)
    soft_err = exact_real(l1["klt_soft_weinberg_max_rel_err"], "l1.klt_soft_weinberg_max_rel_err", nonneg=True)
    cross_err = exact_real(l1["klt_crossing_s_u_max_rel_err"], "l1.klt_crossing_s_u_max_rel_err", nonneg=True)
    lg_err = exact_real(l1["klt_little_group_scaling_max_rel_err"], "l1.klt_little_group_scaling_max_rel_err", nonneg=True)

    kernel_flag = exact_bool(l1["l1_kernel_fix_pass"], "l1.l1_kernel_fix_pass")
    klt_flag = exact_bool(l1["l1_klt_crossing_pass"], "l1.l1_klt_crossing_pass")

    calc_kernel = (
        fwd_fixed <= _tol("forward_fixed_max")
        and fwd_buggy >= _tol("forward_buggy_min")
        and abs(hh_def - _tol("hh_pp_2j0_deficit_target")) <= _tol("hh_pp_2j0_deficit_tol")
        and hh_err <= _tol("hh_pp_2j0_fixed_err_max")
        and hh_buggy_err >= _tol("hh_pp_2j0_buggy_err_min")
        and abs(hg_def - _tol("hg_pp_2j2_deficit_target")) <= _tol("hg_pp_2j2_deficit_tol")
        and sym_err <= _tol("bare_v_sym_tol")
        and gam_cnt >= 26
        and gam_err <= _tol("gamma_reflection_tol")
    )
    calc_klt = (
        klt_ch >= 6
        and klt_cfg >= 8
        and ward_err <= _tol("klt_identity_tol")
        and soft_err <= _tol("klt_identity_tol")
        and cross_err <= _tol("klt_identity_tol")
        and lg_err <= _tol("klt_identity_tol")
    )
    require(kernel_flag == calc_kernel, "l1.l1_kernel_fix_pass inconsistent with kernel metrics")
    require(klt_flag == calc_klt, "l1.l1_klt_crossing_pass inconsistent with KLT metrics")
    return {
        "l1_kernel_fix_pass": kernel_flag,
        "l1_klt_crossing_pass": klt_flag,
    }


def _validate_l2(l2_raw) -> dict:
    keys = {
        "theta_1pm_solar_limb_arcsec",
        "theta_1pm_equivalence_max_rel_diff",
        "theta_2pm_coeff_geodesic",
        "theta_2pm_coeff_fourier",
        "theta_2pm_solar_limb_uas",
        "shapiro_cassini_delay_us",
        "cassini_gamma_minus_1_sigma",
        "vlbi_gamma_minus_1_sigma",
        "uv_suppression_solar_ratio",
        "ir_lensing_benchmark_pass",
        "analyticity_strip_iff_verified",
        "compact_bump_disp_max_rel_err",
        "heavy_regge_slope_q2_0p25",
        "heavy_regge_max_slope_on_strip",
        "heavy_regge_disp_quad_max_drift",
        "heavy_uv_grid_alphas_count",
        "heavy_uv_grid_max_alpha",
        "heavy_uv_grid_impacts_count",
        "heavy_uv_grid_points_total",
        "heavy_uv_c2_sensitivity_max_rel",
        "heavy_uv_dispersion_converged_pass",
        "ews_blocks_evaluated",
        "ews_elastic_norm_max",
        "ews_unitarity_err_max",
        "ews_optical_err_max",
        "ews_projected_elastic_min_delay",
        "ews_projected_elastic_shift_min",
        "ews_one_sided_ws_min_delay",
        "ews_one_sided_ws_shift_min",
        "ews_two_sided_artifact_min_eig",
        "ews_delta_sq_identity_max_err",
        "ews_causal_observables_pass",
        "c2_uniquely_fixed",
        "massless_2grav_nonfactorized_closed",
    }
    l2 = check_closed_dict(l2_raw, keys, "l2_dispersion_lensing_causality")

    th1_sol = exact_real(l2["theta_1pm_solar_limb_arcsec"], "l2.theta_1pm_solar_limb_arcsec", positive=True)
    th1_eq = exact_real(l2["theta_1pm_equivalence_max_rel_diff"], "l2.theta_1pm_equivalence_max_rel_diff", nonneg=True)
    th2_geo = exact_real(l2["theta_2pm_coeff_geodesic"], "l2.theta_2pm_coeff_geodesic", positive=True)
    th2_fou = exact_real(l2["theta_2pm_coeff_fourier"], "l2.theta_2pm_coeff_fourier", positive=True)
    exact_real(l2["theta_2pm_solar_limb_uas"], "l2.theta_2pm_solar_limb_uas", positive=True)
    shap_us = exact_real(l2["shapiro_cassini_delay_us"], "l2.shapiro_cassini_delay_us", positive=True)
    cas_sig = exact_real(l2["cassini_gamma_minus_1_sigma"], "l2.cassini_gamma_minus_1_sigma", nonneg=True)
    vlb_sig = exact_real(l2["vlbi_gamma_minus_1_sigma"], "l2.vlbi_gamma_minus_1_sigma", nonneg=True)
    uv_sup = exact_real(l2["uv_suppression_solar_ratio"], "l2.uv_suppression_solar_ratio", nonneg=True)
    ir_flag = exact_bool(l2["ir_lensing_benchmark_pass"], "l2.ir_lensing_benchmark_pass")

    calc_ir = (
        abs(th1_sol - _tol("theta_1pm_solar_target_arcsec")) <= _tol("theta_1pm_solar_tol_arcsec")
        and th1_eq <= _tol("theta_1pm_equiv_tol")
        and abs(th2_geo - _tol("theta_2pm_coeff_target")) <= _tol("theta_2pm_geodesic_tol")
        and abs(th2_fou - _tol("theta_2pm_coeff_target")) <= _tol("theta_2pm_fourier_tol")
        and shap_us >= _tol("shapiro_cassini_min_us")
        and cas_sig <= _tol("cassini_vlbi_sigma_max")
        and vlb_sig <= _tol("cassini_vlbi_sigma_max")
        and uv_sup <= _tol("uv_suppression_solar_max")
    )
    require(ir_flag == calc_ir, "l2.ir_lensing_benchmark_pass inconsistent with IR lensing metrics")

    strip_ok = exact_bool(l2["analyticity_strip_iff_verified"], "l2.analyticity_strip_iff_verified")
    comp_err = exact_real(l2["compact_bump_disp_max_rel_err"], "l2.compact_bump_disp_max_rel_err", nonneg=True)
    slope_025 = exact_real(l2["heavy_regge_slope_q2_0p25"], "l2.heavy_regge_slope_q2_0p25", nonneg=True)
    slope_max = exact_real(l2["heavy_regge_max_slope_on_strip"], "l2.heavy_regge_max_slope_on_strip", nonneg=True)
    quad_dr = exact_real(l2["heavy_regge_disp_quad_max_drift"], "l2.heavy_regge_disp_quad_max_drift", nonneg=True)
    n_alp = exact_int(l2["heavy_uv_grid_alphas_count"], "l2.heavy_uv_grid_alphas_count", nonneg=True)
    max_alp = exact_real(l2["heavy_uv_grid_max_alpha"], "l2.heavy_uv_grid_max_alpha", positive=True)
    n_imp = exact_int(l2["heavy_uv_grid_impacts_count"], "l2.heavy_uv_grid_impacts_count", nonneg=True)
    n_pts = exact_int(l2["heavy_uv_grid_points_total"], "l2.heavy_uv_grid_points_total", nonneg=True)
    exact_real(l2["heavy_uv_c2_sensitivity_max_rel"], "l2.heavy_uv_c2_sensitivity_max_rel", nonneg=True)
    disp_flag = exact_bool(l2["heavy_uv_dispersion_converged_pass"], "l2.heavy_uv_dispersion_converged_pass")

    require(n_pts >= n_alp * n_imp, "l2.heavy_uv_grid_points_total smaller than alphas * impacts")
    calc_disp = (
        strip_ok
        and comp_err <= _tol("compact_disp_rel_tol")
        and slope_025 < _tol("heavy_regge_slope_q2_0p25_max")
        and slope_max < _tol("heavy_regge_slope_strip_max")
        and quad_dr <= _tol("heavy_regge_quad_drift_max")
        and n_alp >= 11
        and max_alp >= Decimal(1000)
        and n_imp >= 4
        and n_pts >= 44
    )
    require(disp_flag == calc_disp, "l2.heavy_uv_dispersion_converged_pass inconsistent with dispersion metrics")

    ews_cnt = exact_int(l2["ews_blocks_evaluated"], "l2.ews_blocks_evaluated", nonneg=True)
    el_norm = exact_real(l2["ews_elastic_norm_max"], "l2.ews_elastic_norm_max", nonneg=True)
    unit_err = exact_real(l2["ews_unitarity_err_max"], "l2.ews_unitarity_err_max", nonneg=True)
    opt_err = exact_real(l2["ews_optical_err_max"], "l2.ews_optical_err_max", nonneg=True)
    el_delay = exact_real(l2["ews_projected_elastic_min_delay"], "l2.ews_projected_elastic_min_delay")
    el_shift = exact_real(l2["ews_projected_elastic_shift_min"], "l2.ews_projected_elastic_shift_min")
    ws_delay = exact_real(l2["ews_one_sided_ws_min_delay"], "l2.ews_one_sided_ws_min_delay")
    ws_shift = exact_real(l2["ews_one_sided_ws_shift_min"], "l2.ews_one_sided_ws_shift_min")
    art_eig = exact_real(l2["ews_two_sided_artifact_min_eig"], "l2.ews_two_sided_artifact_min_eig")
    dsq_err = exact_real(l2["ews_delta_sq_identity_max_err"], "l2.ews_delta_sq_identity_max_err", nonneg=True)
    ews_flag = exact_bool(l2["ews_causal_observables_pass"], "l2.ews_causal_observables_pass")

    calc_ews = (
        ews_cnt >= 44
        and el_norm <= _tol("ews_elastic_norm_max")
        and unit_err <= _tol("ews_unitarity_tol")
        and opt_err <= _tol("ews_unitarity_tol")
        and el_delay >= _tol("ews_delay_floor")
        and el_shift >= _tol("ews_shift_floor")
        and ws_delay >= _tol("ews_delay_floor")
        and ws_shift >= _tol("ews_shift_floor")
        and art_eig <= _tol("ews_artifact_min_eig_max")
        and dsq_err <= _tol("ews_delta_sq_tol")
    )
    require(ews_flag == calc_ews, "l2.ews_causal_observables_pass inconsistent with EWS/unitarity metrics")

    c2_fixed = exact_bool(l2["c2_uniquely_fixed"], "l2.c2_uniquely_fixed")
    m2g_closed = exact_bool(l2["massless_2grav_nonfactorized_closed"], "l2.massless_2grav_nonfactorized_closed")
    return {
        "ir_lensing_benchmark_pass": ir_flag,
        "heavy_uv_dispersion_converged_pass": disp_flag,
        "ews_causal_observables_pass": ews_flag,
        "c2_uniquely_fixed": c2_fixed,
        "massless_2grav_nonfactorized_closed": m2g_closed,
    }


def _validate_l3(l3_raw) -> dict:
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
    l3 = check_closed_dict(l3_raw, keys, "l3_boundary_ledger")

    dims = {f"R{i}": exact_int(l3[f"mass_dim_R{i}"], f"l3.mass_dim_R{i}") for i in range(1, 5)}
    slopes = {f"R{i}": exact_int(l3[f"slope_R{i}"], f"l3.slope_R{i}") for i in range(1, 5)}
    r_preserved = exact_bool(l3["r1_r4_non_conflation_preserved"], "l3.r1_r4_non_conflation_preserved")
    calc_r = (
        dims == DESIGN["required_r_mass_dims"]
        and slopes == DESIGN["required_r_slopes"]
        and slopes["R3"] * slopes["R4"] < 0
    )
    require(r_preserved == calc_r, "l3.r1_r4_non_conflation_preserved inconsistent with mass_dims/slopes")

    open_tracked = exact_bool(l3["boundary_open_items_tracked"], "l3.boundary_open_items_tracked")

    lean_ver = exact_str(l3["lean_version"], "l3.lean_version")
    n_thm = exact_int(l3["lean_theorems"], "l3.lean_theorems", nonneg=True)
    n_kill = exact_int(l3["lean_mutations_killed"], "l3.lean_mutations_killed", nonneg=True)
    n_ax = exact_int(l3["lean_axioms"], "l3.lean_axioms", nonneg=True)
    n_sor = exact_int(l3["lean_sorry"], "l3.lean_sorry", nonneg=True)
    n_warn = exact_int(l3["lean_warnings"], "l3.lean_warnings", nonneg=True)
    n_imp = exact_int(l3["lean_imports"], "l3.lean_imports", nonneg=True)
    n_fill = exact_int(l3["lean_ground_filler"], "l3.lean_ground_filler", nonneg=True)
    all_param = exact_bool(l3["lean_all_parametric"], "l3.lean_all_parametric")

    gl_pins = exact_int(l3["gigalean_pins"], "l3.gigalean_pins", nonneg=True)
    gl_decls = exact_int(l3["gigalean_declarations"], "l3.gigalean_declarations", nonneg=True)
    gl_sor = exact_int(l3["gigalean_sorry"], "l3.gigalean_sorry", nonneg=True)
    gl_ax = exact_int(l3["gigalean_axioms"], "l3.gigalean_axioms", nonneg=True)
    gl_vbm = exact_int(l3["gigalean_vbm_writes"], "l3.gigalean_vbm_writes", nonneg=True)

    t_kills = exact_int(l3["tamper_kills"], "l3.tamper_kills", nonneg=True)
    paid = exact_int(l3["paid_usd"], "l3.paid_usd", nonneg=True)
    sparks = exact_int(l3["spark_launches"], "l3.spark_launches", nonneg=True)

    f_cnt = exact_int(l3["figures_count"], "l3.figures_count", nonneg=True)
    f_arial = exact_bool(l3["figures_arial_only"], "l3.figures_arial_only")
    f_vec = exact_bool(l3["figures_zero_raster"], "l3.figures_zero_raster")
    f_dpi = exact_bool(l3["figures_300dpi"], "l3.figures_300dpi")
    f_svg = exact_bool(l3["figures_svg_present"], "l3.figures_svg_present")
    f_vis = exact_bool(l3["figures_visually_inspected"], "l3.figures_visually_inspected")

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
        "l1_kernel_and_klt",
        "l2_dispersion_lensing_causality",
        "l3_boundary_ledger",
    }
    root = check_closed_dict(doc, top_keys, "evidence")
    require(exact_int(root["schema_version"], "schema_version") == DESIGN["schema_version"], "schema_version mismatch")
    require(exact_str(root["track"], "track") == DESIGN["track"], "track mismatch")
    require(exact_str(root["baseline_commit"], "baseline_commit") == DESIGN["baseline_commit"], "baseline_commit mismatch")
    require(exact_str(root["lane"], "lane") == DESIGN["lane"], "lane mismatch")
    require(exact_str(root["mirror"], "mirror") == DESIGN["mirror"], "mirror mismatch")

    _validate_source_digests(root["source_digests"], repo_root)
    l1 = _validate_l1(root["l1_kernel_and_klt"])
    l2 = _validate_l2(root["l2_dispersion_lensing_causality"])
    l3 = _validate_l3(root["l3_boundary_ledger"])

    obstructed = (
        not l1["l1_kernel_fix_pass"]
        or not l1["l1_klt_crossing_pass"]
        or not l2["ir_lensing_benchmark_pass"]
        or not l2["heavy_uv_dispersion_converged_pass"]
        or not l2["ews_causal_observables_pass"]
        or not l3["r1_r4_non_conflation_preserved"]
        or not l3["boundary_open_items_tracked"]
    )
    if obstructed:
        verdict = OBSTRUCTED
    elif l2["c2_uniquely_fixed"] and l2["massless_2grav_nonfactorized_closed"]:
        verdict = VERIFIED
    else:
        verdict = PARTIAL

    return {
        "verdict": verdict,
        "l1_kernel_fix_pass": l1["l1_kernel_fix_pass"],
        "l1_klt_crossing_pass": l1["l1_klt_crossing_pass"],
        "ir_lensing_benchmark_pass": l2["ir_lensing_benchmark_pass"],
        "heavy_uv_dispersion_converged_pass": l2["heavy_uv_dispersion_converged_pass"],
        "ews_causal_observables_pass": l2["ews_causal_observables_pass"],
        "c2_uniquely_fixed": l2["c2_uniquely_fixed"],
        "massless_2grav_nonfactorized_closed": l2["massless_2grav_nonfactorized_closed"],
        "r1_r4_non_conflation_preserved": l3["r1_r4_non_conflation_preserved"],
        "boundary_open_items_tracked": l3["boundary_open_items_tracked"],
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
