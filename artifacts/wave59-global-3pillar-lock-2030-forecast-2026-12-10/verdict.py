"""Frozen Task-0 Schema v5 v4 fail-closed gate and verdict reducer for Wave 59 Track 4."""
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

CONSISTENT = "THREE_PILLAR_INTERSECTION_CONSISTENT"
TENSIONED = "THREE_PILLAR_INTERSECTION_TENSIONED"
EMPTY = "THREE_PILLAR_INTERSECTION_EMPTY"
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


def exact_unit_interval(value, label: str) -> Decimal:
    dec = exact_real(value, label, nonneg=True)
    require(dec <= Decimal(1), f"{label} must lie in [0, 1]")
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


def _validate_g1(g1_raw, g2_info: dict) -> dict:
    keys = {
        "scan_points_total",
        "w_fixed",
        "lambda_sp_w48_gev",
        "lambda_sp_cinf_gev",
        "a_min_w411_ellp2",
        "k_min_codressed_floor",
        "epsilon_l_codressed_k128",
        "epsilon_l_codressed_full_dw_k128",
        "epsilon_l_faithful_k128",
        "epsilon_l_operator_norm_k256",
        "epsilon_l_q_nonneg_projected",
        "weyl_kasner_o_l4_vanishes",
        "regge_max_slope_strip",
        "regge_6pt_max_slope",
        "heavy_uv_c2_width_alpha1000",
        "rg_mu_central_gev",
        "rg_min_lambda_h_3sigma",
        "rg_grid_pass_fraction",
        "inflation_ns_central",
        "inflation_r_central",
        "inflation_lambda_uni_vac_gev",
        "xi_inf_canonical",
        "xi_inf_as_critical_max",
        "frg_b_mat_canonical",
        "frg_b_tot_canonical",
        "frg_as_1loop_roots_plateau",
        "sum_m_nu_no_floor_ev",
        "sum_m_nu_lcdm_upper_ev",
        "sum_m_nu_w0wa_upper_ev",
        "cassini_unscreened_gamma_abs",
        "llr_unscreened_gdot_per_yr",
        "desy5_lcdm_delta_chi2_rdom",
        "desy5_lcdm_delta_chi2_theta",
        "desy5_unscreened_gap_rdom",
        "desy5_unscreened_gap_theta",
        "desy5_screened_cassini_ratio",
        "desy5_screened_llr_ratio",
        "surviving_fraction_regge_core",
        "surviving_fraction_regge_lcdm",
        "surviving_fraction_with_1loop_as",
        "surviving_fraction_unscreened_desy5_close",
        "surviving_fraction_uncodressed_lorentz",
        "core_p1_horizon_pass",
        "core_p2_regge_pass",
        "core_p3_rg_cosmo_pass",
        "as_1loop_obstructed",
        "desy5_unscreened_tensioned",
        "lorentz_codressed_conditional",
        "c2_and_2grav_open",
        "cc_radiative_obstructed",
    }
    g1 = check_closed_dict(g1_raw, keys, "g1_global_intersection")

    n_pts = exact_int(g1["scan_points_total"], "g1.scan_points_total", nonneg=True)
    require(n_pts >= 10000, "g1.scan_points_total must be >= 10000")
    w_fixed = exact_int(g1["w_fixed"], "g1.w_fixed", nonneg=True)
    lam_w48 = exact_real(g1["lambda_sp_w48_gev"], "g1.lambda_sp_w48_gev", positive=True)
    lam_cinf = exact_real(g1["lambda_sp_cinf_gev"], "g1.lambda_sp_cinf_gev", positive=True)
    a_min = exact_real(g1["a_min_w411_ellp2"], "g1.a_min_w411_ellp2", positive=True)
    k_floor = exact_int(g1["k_min_codressed_floor"], "g1.k_min_codressed_floor", nonneg=True)
    eps_co = exact_real(g1["epsilon_l_codressed_k128"], "g1.epsilon_l_codressed_k128", nonneg=True)
    eps_co_full = exact_real(g1["epsilon_l_codressed_full_dw_k128"], "g1.epsilon_l_codressed_full_dw_k128", nonneg=True)
    eps_raw = exact_real(g1["epsilon_l_faithful_k128"], "g1.epsilon_l_faithful_k128", nonneg=True)
    eps_opnorm = exact_real(g1["epsilon_l_operator_norm_k256"], "g1.epsilon_l_operator_norm_k256", nonneg=True)
    eps_qpos = exact_real(g1["epsilon_l_q_nonneg_projected"], "g1.epsilon_l_q_nonneg_projected", nonneg=True)
    weyl_l4_zero = exact_bool(g1["weyl_kasner_o_l4_vanishes"], "g1.weyl_kasner_o_l4_vanishes")

    slope_strip = exact_real(g1["regge_max_slope_strip"], "g1.regge_max_slope_strip", nonneg=True)
    slope_6pt = exact_real(g1["regge_6pt_max_slope"], "g1.regge_6pt_max_slope", nonneg=True)
    c2_width = exact_real(g1["heavy_uv_c2_width_alpha1000"], "g1.heavy_uv_c2_width_alpha1000", nonneg=True)

    rg_mu = exact_real(g1["rg_mu_central_gev"], "g1.rg_mu_central_gev", positive=True)
    rg_lh_min = exact_real(g1["rg_min_lambda_h_3sigma"], "g1.rg_min_lambda_h_3sigma")
    rg_pass_frac = exact_unit_interval(g1["rg_grid_pass_fraction"], "g1.rg_grid_pass_fraction")

    ns = exact_real(g1["inflation_ns_central"], "g1.inflation_ns_central", positive=True)
    r_val = exact_real(g1["inflation_r_central"], "g1.inflation_r_central", nonneg=True)
    lam_uni = exact_real(g1["inflation_lambda_uni_vac_gev"], "g1.inflation_lambda_uni_vac_gev", positive=True)

    xi_can = exact_real(g1["xi_inf_canonical"], "g1.xi_inf_canonical")
    xi_as_max = exact_real(g1["xi_inf_as_critical_max"], "g1.xi_inf_as_critical_max")
    b_mat = exact_real(g1["frg_b_mat_canonical"], "g1.frg_b_mat_canonical")
    b_tot = exact_real(g1["frg_b_tot_canonical"], "g1.frg_b_tot_canonical")
    require(abs((b_mat - Decimal(46)) - b_tot) <= Decimal("1e-9"), "g1.frg_b_tot_canonical must equal frg_b_mat_canonical - 46")
    as_roots = exact_int(g1["frg_as_1loop_roots_plateau"], "g1.frg_as_1loop_roots_plateau", nonneg=True)

    nu_floor = exact_real(g1["sum_m_nu_no_floor_ev"], "g1.sum_m_nu_no_floor_ev", positive=True)
    nu_lcdm = exact_real(g1["sum_m_nu_lcdm_upper_ev"], "g1.sum_m_nu_lcdm_upper_ev", positive=True)
    nu_w0wa = exact_real(g1["sum_m_nu_w0wa_upper_ev"], "g1.sum_m_nu_w0wa_upper_ev", positive=True)
    require(nu_lcdm <= nu_w0wa, "g1.sum_m_nu_lcdm_upper_ev must not exceed w0wa upper bound")

    cas_gam = exact_real(g1["cassini_unscreened_gamma_abs"], "g1.cassini_unscreened_gamma_abs", nonneg=True)
    llr_gdot = exact_real(g1["llr_unscreened_gdot_per_yr"], "g1.llr_unscreened_gdot_per_yr", nonneg=True)

    exact_real(g1["desy5_lcdm_delta_chi2_rdom"], "g1.desy5_lcdm_delta_chi2_rdom", nonneg=True)
    exact_real(g1["desy5_lcdm_delta_chi2_theta"], "g1.desy5_lcdm_delta_chi2_theta", nonneg=True)
    gap_rdom = exact_real(g1["desy5_unscreened_gap_rdom"], "g1.desy5_unscreened_gap_rdom", nonneg=True)
    gap_theta = exact_real(g1["desy5_unscreened_gap_theta"], "g1.desy5_unscreened_gap_theta", nonneg=True)
    exact_real(g1["desy5_screened_cassini_ratio"], "g1.desy5_screened_cassini_ratio", nonneg=True)
    exact_real(g1["desy5_screened_llr_ratio"], "g1.desy5_screened_llr_ratio", nonneg=True)

    f_core = exact_unit_interval(g1["surviving_fraction_regge_core"], "g1.surviving_fraction_regge_core")
    f_lcdm = exact_unit_interval(g1["surviving_fraction_regge_lcdm"], "g1.surviving_fraction_regge_lcdm")
    f_as = exact_unit_interval(g1["surviving_fraction_with_1loop_as"], "g1.surviving_fraction_with_1loop_as")
    f_desy5 = exact_unit_interval(g1["surviving_fraction_unscreened_desy5_close"], "g1.surviving_fraction_unscreened_desy5_close")
    f_raw = exact_unit_interval(g1["surviving_fraction_uncodressed_lorentz"], "g1.surviving_fraction_uncodressed_lorentz")

    require(f_lcdm <= f_core, "g1.surviving_fraction_regge_lcdm exceeds core fraction")
    require(f_as <= f_core, "g1.surviving_fraction_with_1loop_as exceeds core fraction")
    require(f_desy5 <= f_core, "g1.surviving_fraction_unscreened_desy5_close exceeds core fraction")
    require(f_raw <= f_core, "g1.surviving_fraction_uncodressed_lorentz exceeds core fraction")

    p1_flag = exact_bool(g1["core_p1_horizon_pass"], "g1.core_p1_horizon_pass")
    p2_flag = exact_bool(g1["core_p2_regge_pass"], "g1.core_p2_regge_pass")
    p3_flag = exact_bool(g1["core_p3_rg_cosmo_pass"], "g1.core_p3_rg_cosmo_pass")
    as_obs = exact_bool(g1["as_1loop_obstructed"], "g1.as_1loop_obstructed")
    de_ten = exact_bool(g1["desy5_unscreened_tensioned"], "g1.desy5_unscreened_tensioned")
    lor_cond = exact_bool(g1["lorentz_codressed_conditional"], "g1.lorentz_codressed_conditional")
    c2_open = exact_bool(g1["c2_and_2grav_open"], "g1.c2_and_2grav_open")
    cc_obs = exact_bool(g1["cc_radiative_obstructed"], "g1.cc_radiative_obstructed")

    calc_p1 = (
        w_fixed == 411
        and _tol("lambda_sp_w48_min_gev") <= lam_w48 <= _tol("lambda_sp_w48_max_gev")
        and lam_cinf >= lam_w48
        and _tol("a_min_w411_min") <= a_min <= _tol("a_min_w411_max")
        and k_floor >= 128
        and eps_co <= _tol("epsilon_l_codressed_max")
        and eps_co_full <= _tol("epsilon_l_gate_max")
        and weyl_l4_zero
    )
    calc_p2 = (
        slope_strip < _tol("regge_slope_strict_max")
        and slope_6pt < _tol("regge_slope_strict_max")
    )
    calc_p3 = (
        _tol("superk_mu_floor_gev") < rg_mu < lam_w48
        and rg_lh_min > Decimal(0)
        and rg_pass_frac > Decimal(0)
        and _tol("inflation_ns_min") <= ns <= _tol("inflation_ns_max")
        and r_val < _tol("inflation_r_max")
        and lam_uni > lam_w48
        and nu_floor < nu_w0wa
        and cas_gam <= _tol("cassini_2sigma_max")
        and llr_gdot <= _tol("llr_gdot_max_per_yr")
    )
    calc_as_obs = (
        b_tot > Decimal(0)
        or as_roots == 0
        or xi_can > xi_as_max
        or f_as == Decimal(0)
    )
    calc_de_ten = (
        gap_rdom > _tol("desy5_cpl_closure_gap_max")
        or gap_theta > _tol("desy5_cpl_closure_gap_max")
        or f_desy5 == Decimal(0)
    )
    calc_lor_cond = (
        eps_raw > _tol("epsilon_l_gate_max")
        or eps_opnorm > _tol("epsilon_l_gate_max")
        or eps_qpos > _tol("epsilon_l_gate_max")
        or f_raw == Decimal(0)
    )
    calc_c2_open = c2_width > _tol("c2_open_width_threshold")
    calc_cc_obs = (
        not g2_info["finite_4d_reproduces_misaligned_susy_tower"]
        and g2_info["orbifold_10d_s3_a0"] != g2_info["c1a_n1_str_m0"]
    )

    require(p1_flag == calc_p1, "g1.core_p1_horizon_pass inconsistent with P1 metrics")
    require(p2_flag == calc_p2, "g1.core_p2_regge_pass inconsistent with P2 metrics")
    require(p3_flag == calc_p3, "g1.core_p3_rg_cosmo_pass inconsistent with P3 metrics")
    require(as_obs == calc_as_obs, "g1.as_1loop_obstructed inconsistent with FRG/AS metrics")
    require(de_ten == calc_de_ten, "g1.desy5_unscreened_tensioned inconsistent with DESY5 metrics")
    require(lor_cond == calc_lor_cond, "g1.lorentz_codressed_conditional inconsistent with Lorentz metrics")
    require(c2_open == calc_c2_open, "g1.c2_and_2grav_open inconsistent with c2 width metric")
    require(cc_obs == calc_cc_obs, "g1.cc_radiative_obstructed inconsistent with CC/G2 metrics")

    return {
        "core_p1_horizon_pass": p1_flag,
        "core_p2_regge_pass": p2_flag,
        "core_p3_rg_cosmo_pass": p3_flag,
        "surviving_fraction_regge_core": f_core,
        "as_1loop_obstructed": as_obs,
        "desy5_unscreened_tensioned": de_ten,
        "lorentz_codressed_conditional": lor_cond,
        "c2_and_2grav_open": c2_open,
        "cc_radiative_obstructed": cc_obs,
    }


def _validate_g2(g2_raw) -> dict:
    keys = {
        "sm48_weyl_count",
        "sm48_str_m0",
        "c1a_n1_str_m0",
        "orbifold_10d_s3_a0",
        "orbifold_10d_gap_to_target",
        "candidate_families_enumerated",
        "anomaly_free_families_count",
        "perturbative_stable_s3_families_count",
        "chiral_diophantine_solutions_checked",
        "all_six_anomalies_exact_zero",
        "witten_su2_parity_even_verified",
        "odd_real_scalar_parity_theorem_verified",
        "minimal_4d_str_zero_from_sm48_delta_ns",
        "minimal_4d_str_zero_from_c1a_n1_delta_ns",
        "minimal_4d_str_zero_max_alpha_lambda_sp",
        "minimal_4d_str_zero_min_lambda_h",
        "veltman_quad_cancellation_achievable_1loop",
        "finite_4d_reproduces_misaligned_susy_tower",
        "g2_spectrum_census_pass",
    }
    g2 = check_closed_dict(g2_raw, keys, "g2_4d_anomaly_spectrum")

    sm48_w = exact_int(g2["sm48_weyl_count"], "g2.sm48_weyl_count", nonneg=True)
    sm48_str = exact_int(g2["sm48_str_m0"], "g2.sm48_str_m0")
    c1a_str = exact_int(g2["c1a_n1_str_m0"], "g2.c1a_n1_str_m0")
    orb_a0 = exact_int(g2["orbifold_10d_s3_a0"], "g2.orbifold_10d_s3_a0")
    orb_gap = exact_int(g2["orbifold_10d_gap_to_target"], "g2.orbifold_10d_gap_to_target")
    require(sm48_w == 48, "g2.sm48_weyl_count must equal 48")
    require(sm48_str == -68, "g2.sm48_str_m0 must equal -68")
    require(c1a_str == -129, "g2.c1a_n1_str_m0 must equal -129")
    require(orb_gap == orb_a0 - c1a_str, "g2.orbifold_10d_gap_to_target must equal orbifold_10d_s3_a0 - c1a_n1_str_m0")

    n_cand = exact_int(g2["candidate_families_enumerated"], "g2.candidate_families_enumerated", nonneg=True)
    n_af = exact_int(g2["anomaly_free_families_count"], "g2.anomaly_free_families_count", nonneg=True)
    n_ps = exact_int(g2["perturbative_stable_s3_families_count"], "g2.perturbative_stable_s3_families_count", nonneg=True)
    n_dio = exact_int(g2["chiral_diophantine_solutions_checked"], "g2.chiral_diophantine_solutions_checked", nonneg=True)
    require(n_af <= n_cand, "g2.anomaly_free_families_count exceeds candidate_families_enumerated")
    require(n_ps <= n_af, "g2.perturbative_stable_s3_families_count exceeds anomaly_free_families_count")

    anom_zero = exact_bool(g2["all_six_anomalies_exact_zero"], "g2.all_six_anomalies_exact_zero")
    witten_ok = exact_bool(g2["witten_su2_parity_even_verified"], "g2.witten_su2_parity_even_verified")
    odd_par = exact_bool(g2["odd_real_scalar_parity_theorem_verified"], "g2.odd_real_scalar_parity_theorem_verified")
    d_ns_sm = exact_int(g2["minimal_4d_str_zero_from_sm48_delta_ns"], "g2.minimal_4d_str_zero_from_sm48_delta_ns", nonneg=True)
    d_ns_c1a = exact_int(g2["minimal_4d_str_zero_from_c1a_n1_delta_ns"], "g2.minimal_4d_str_zero_from_c1a_n1_delta_ns", nonneg=True)
    require(d_ns_sm == -sm48_str, "g2.minimal_4d_str_zero_from_sm48_delta_ns must equal 68")
    require(d_ns_c1a == -c1a_str, "g2.minimal_4d_str_zero_from_c1a_n1_delta_ns must equal 129")

    max_alpha = exact_real(g2["minimal_4d_str_zero_max_alpha_lambda_sp"], "g2.minimal_4d_str_zero_max_alpha_lambda_sp", nonneg=True)
    min_lh = exact_real(g2["minimal_4d_str_zero_min_lambda_h"], "g2.minimal_4d_str_zero_min_lambda_h")
    exact_bool(g2["veltman_quad_cancellation_achievable_1loop"], "g2.veltman_quad_cancellation_achievable_1loop")
    msusy_4d = exact_bool(g2["finite_4d_reproduces_misaligned_susy_tower"], "g2.finite_4d_reproduces_misaligned_susy_tower")
    g2_flag = exact_bool(g2["g2_spectrum_census_pass"], "g2.g2_spectrum_census_pass")

    calc_g2 = (
        n_cand >= 40
        and n_af >= 20
        and n_ps >= 10
        and n_dio >= 10
        and anom_zero
        and witten_ok
        and odd_par
        and max_alpha < Decimal(1)
        and min_lh > Decimal(0)
    )
    require(g2_flag == calc_g2, "g2.g2_spectrum_census_pass inconsistent with G2 metrics")
    require(g2_flag, "g2.g2_spectrum_census_pass failed")

    return {
        "c1a_n1_str_m0": c1a_str,
        "orbifold_10d_s3_a0": orb_a0,
        "finite_4d_reproduces_misaligned_susy_tower": msusy_4d,
        "g2_spectrum_census_pass": g2_flag,
    }


def _validate_g3(g3_raw) -> dict:
    keys = {
        "observatories_count",
        "timeline_years_count",
        "competitor_frameworks_count",
        "comparison_observables_count",
        "roman_2026_commissioning_only_disclosed",
        "roman_2026_sigma_cosmology",
        "legend_nexo_io_falsification_sigma_2030",
        "so_neff_3gen_sigma_2030",
        "so_r_sigma_2030",
        "litebird_r_sigma_post2030",
        "desi_y5_lcdm_tension_sigma_2030",
        "hllhc_torsion_sigma_2030",
        "belle2_charm_fcnc_sigma_2030",
        "cited_primary_references_count",
        "g3_forecast_pass",
    }
    g3 = check_closed_dict(g3_raw, keys, "g3_2030_forecast_scorecard")

    n_obs = exact_int(g3["observatories_count"], "g3.observatories_count", nonneg=True)
    n_yrs = exact_int(g3["timeline_years_count"], "g3.timeline_years_count", nonneg=True)
    n_fw = exact_int(g3["competitor_frameworks_count"], "g3.competitor_frameworks_count", nonneg=True)
    n_cmp = exact_int(g3["comparison_observables_count"], "g3.comparison_observables_count", nonneg=True)
    rom_disc = exact_bool(g3["roman_2026_commissioning_only_disclosed"], "g3.roman_2026_commissioning_only_disclosed")
    rom_sig = exact_real(g3["roman_2026_sigma_cosmology"], "g3.roman_2026_sigma_cosmology", nonneg=True)
    leg_sig = exact_real(g3["legend_nexo_io_falsification_sigma_2030"], "g3.legend_nexo_io_falsification_sigma_2030", nonneg=True)
    exact_real(g3["so_neff_3gen_sigma_2030"], "g3.so_neff_3gen_sigma_2030", nonneg=True)
    exact_real(g3["so_r_sigma_2030"], "g3.so_r_sigma_2030", nonneg=True)
    lb_sig = exact_real(g3["litebird_r_sigma_post2030"], "g3.litebird_r_sigma_post2030", nonneg=True)
    exact_real(g3["desi_y5_lcdm_tension_sigma_2030"], "g3.desi_y5_lcdm_tension_sigma_2030", nonneg=True)
    hl_sig = exact_real(g3["hllhc_torsion_sigma_2030"], "g3.hllhc_torsion_sigma_2030", nonneg=True)
    b2_sig = exact_real(g3["belle2_charm_fcnc_sigma_2030"], "g3.belle2_charm_fcnc_sigma_2030", nonneg=True)
    n_refs = exact_int(g3["cited_primary_references_count"], "g3.cited_primary_references_count", nonneg=True)
    g3_flag = exact_bool(g3["g3_forecast_pass"], "g3.g3_forecast_pass")

    calc_g3 = (
        n_obs >= 8
        and n_yrs == 5
        and n_fw == 4
        and n_cmp >= 10
        and rom_disc
        and rom_sig == Decimal(0)
        and leg_sig >= Decimal(5)
        and lb_sig >= Decimal(3)
        and hl_sig <= _tol("hllhc_null_sigma_max")
        and b2_sig <= _tol("belle2_null_sigma_max")
        and n_refs >= 12
    )
    require(g3_flag == calc_g3, "g3.g3_forecast_pass inconsistent with G3 metrics")
    require(g3_flag, "g3.g3_forecast_pass failed")
    return {"g3_forecast_pass": g3_flag}


def _validate_ledger(led_raw) -> dict:
    keys = {
        "mass_dim_R1", "mass_dim_R2", "mass_dim_R3", "mass_dim_R4",
        "slope_R1", "slope_R2", "slope_R3", "slope_R4",
        "r1_r4_non_conflation_preserved",
        "lean_version", "lean_theorems", "lean_mutations_killed",
        "lean_axioms", "lean_sorry", "lean_warnings", "lean_imports",
        "lean_ground_filler", "lean_all_parametric",
        "gigalean_pins", "gigalean_declarations", "gigalean_sorry",
        "gigalean_axioms", "gigalean_vbm_writes",
        "counterfactuals_verified", "tamper_kills",
        "paid_usd", "spark_launches",
        "figures_count", "figures_arial_only", "figures_zero_raster",
        "figures_300dpi", "figures_svg_present", "figures_visually_inspected",
    }
    led = check_closed_dict(led_raw, keys, "verification_ledger")

    dims = {f"R{i}": exact_int(led[f"mass_dim_R{i}"], f"ledger.mass_dim_R{i}") for i in range(1, 5)}
    slopes = {f"R{i}": exact_int(led[f"slope_R{i}"], f"ledger.slope_R{i}") for i in range(1, 5)}
    r_preserved = exact_bool(led["r1_r4_non_conflation_preserved"], "ledger.r1_r4_non_conflation_preserved")
    calc_r = (
        dims == DESIGN["required_r_mass_dims"]
        and slopes == DESIGN["required_r_slopes"]
        and slopes["R3"] * slopes["R4"] < 0
    )
    require(r_preserved == calc_r, "ledger.r1_r4_non_conflation_preserved inconsistent with mass_dims/slopes")

    lean_ver = exact_str(led["lean_version"], "ledger.lean_version")
    n_thm = exact_int(led["lean_theorems"], "ledger.lean_theorems", nonneg=True)
    n_kill = exact_int(led["lean_mutations_killed"], "ledger.lean_mutations_killed", nonneg=True)
    n_ax = exact_int(led["lean_axioms"], "ledger.lean_axioms", nonneg=True)
    n_sor = exact_int(led["lean_sorry"], "ledger.lean_sorry", nonneg=True)
    n_warn = exact_int(led["lean_warnings"], "ledger.lean_warnings", nonneg=True)
    n_imp = exact_int(led["lean_imports"], "ledger.lean_imports", nonneg=True)
    n_fill = exact_int(led["lean_ground_filler"], "ledger.lean_ground_filler", nonneg=True)
    all_param = exact_bool(led["lean_all_parametric"], "ledger.lean_all_parametric")

    gl_pins = exact_int(led["gigalean_pins"], "ledger.gigalean_pins", nonneg=True)
    gl_decls = exact_int(led["gigalean_declarations"], "ledger.gigalean_declarations", nonneg=True)
    gl_sor = exact_int(led["gigalean_sorry"], "ledger.gigalean_sorry", nonneg=True)
    gl_ax = exact_int(led["gigalean_axioms"], "ledger.gigalean_axioms", nonneg=True)
    gl_vbm = exact_int(led["gigalean_vbm_writes"], "ledger.gigalean_vbm_writes", nonneg=True)

    n_cf = exact_int(led["counterfactuals_verified"], "ledger.counterfactuals_verified", nonneg=True)
    t_kills = exact_int(led["tamper_kills"], "ledger.tamper_kills", nonneg=True)
    paid = exact_int(led["paid_usd"], "ledger.paid_usd", nonneg=True)
    sparks = exact_int(led["spark_launches"], "ledger.spark_launches", nonneg=True)

    f_cnt = exact_int(led["figures_count"], "ledger.figures_count", nonneg=True)
    f_arial = exact_bool(led["figures_arial_only"], "ledger.figures_arial_only")
    f_vec = exact_bool(led["figures_zero_raster"], "ledger.figures_zero_raster")
    f_dpi = exact_bool(led["figures_300dpi"], "ledger.figures_300dpi")
    f_svg = exact_bool(led["figures_svg_present"], "ledger.figures_svg_present")
    f_vis = exact_bool(led["figures_visually_inspected"], "ledger.figures_visually_inspected")

    fig_cfg = DESIGN["figures"]
    cmp_cfg = DESIGN["compute_policy"]
    require(lean_ver == "4.36.0", "Lean version must be 4.36.0")
    require(n_thm >= DESIGN["minimum_lean_theorems"], "insufficient Lean theorems")
    require(n_ax == 0 and n_sor == 0 and n_warn == 0 and n_imp == 0 and n_fill == 0, "Lean hygiene gate failed")
    require(n_kill == n_thm and all_param, "Lean mutation or parametric gate failed")
    require(gl_pins >= DESIGN["minimum_gigalean_pins"] and gl_decls > 0, "insufficient GigaLean pins")
    require(gl_sor == 0 and gl_ax == 0 and gl_vbm <= cmp_cfg["max_vbm_writes"], "GigaLean hygiene gate failed")
    require(n_cf >= DESIGN["minimum_counterfactuals"], "insufficient verified counterfactuals")
    require(t_kills >= DESIGN["minimum_tamper_kills"], "insufficient tamper kills")
    require(paid <= cmp_cfg["max_paid_usd"] and sparks <= cmp_cfg["max_spark_launches"], "compute budget violated")
    require(fig_cfg["min_count"] <= f_cnt <= fig_cfg["max_count"], "figure count out of bounds")
    require(f_arial and f_vec and f_dpi and f_svg and f_vis, "figure verification gate failed")

    return {"r1_r4_non_conflation_preserved": r_preserved}


def evaluate(doc, *, repo_root: Path | None = None) -> dict:
    top_keys = {
        "schema_version",
        "track",
        "baseline_commit",
        "lane",
        "mirror",
        "source_digests",
        "g1_global_intersection",
        "g2_4d_anomaly_spectrum",
        "g3_2030_forecast_scorecard",
        "verification_ledger",
    }
    root = check_closed_dict(doc, top_keys, "evidence")
    require(exact_int(root["schema_version"], "schema_version") == DESIGN["schema_version"], "schema_version mismatch")
    require(exact_str(root["track"], "track") == DESIGN["track"], "track mismatch")
    require(exact_str(root["baseline_commit"], "baseline_commit") == DESIGN["baseline_commit"], "baseline_commit mismatch")
    require(exact_str(root["lane"], "lane") == DESIGN["lane"], "lane mismatch")
    require(exact_str(root["mirror"], "mirror") == DESIGN["mirror"], "mirror mismatch")

    _validate_source_digests(root["source_digests"], repo_root)
    g2 = _validate_g2(root["g2_4d_anomaly_spectrum"])
    g1 = _validate_g1(root["g1_global_intersection"], g2)
    g3 = _validate_g3(root["g3_2030_forecast_scorecard"])
    led = _validate_ledger(root["verification_ledger"])

    core_open = (
        g1["core_p1_horizon_pass"]
        and g1["core_p2_regge_pass"]
        and g1["core_p3_rg_cosmo_pass"]
        and g1["surviving_fraction_regge_core"] > Decimal(0)
        and led["r1_r4_non_conflation_preserved"]
    )
    any_tension = (
        g1["as_1loop_obstructed"]
        or g1["desy5_unscreened_tensioned"]
        or g1["lorentz_codressed_conditional"]
        or g1["c2_and_2grav_open"]
        or g1["cc_radiative_obstructed"]
    )
    if not core_open:
        verdict = EMPTY
    elif any_tension:
        verdict = TENSIONED
    else:
        verdict = CONSISTENT

    return {
        "verdict": verdict,
        "core_p1_horizon_pass": g1["core_p1_horizon_pass"],
        "core_p2_regge_pass": g1["core_p2_regge_pass"],
        "core_p3_rg_cosmo_pass": g1["core_p3_rg_cosmo_pass"],
        "as_1loop_obstructed": g1["as_1loop_obstructed"],
        "desy5_unscreened_tensioned": g1["desy5_unscreened_tensioned"],
        "lorentz_codressed_conditional": g1["lorentz_codressed_conditional"],
        "c2_and_2grav_open": g1["c2_and_2grav_open"],
        "cc_radiative_obstructed": g1["cc_radiative_obstructed"],
        "g2_spectrum_census_pass": g2["g2_spectrum_census_pass"],
        "g3_forecast_pass": g3["g3_forecast_pass"],
        "r1_r4_non_conflation_preserved": led["r1_r4_non_conflation_preserved"],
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
