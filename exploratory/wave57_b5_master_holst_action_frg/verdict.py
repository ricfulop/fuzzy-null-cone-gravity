"""Frozen Task-0 Schema v5 v4 fail-closed gate and verdict reducer for Wave 57 Track 2."""
from __future__ import annotations

from decimal import Decimal, InvalidOperation
from hashlib import sha256
import json
import math
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
HEX64_RE = re.compile(r"^[0-9a-f]{64}$")
HEX40_RE = re.compile(r"^[0-9a-f]{40}$")
RFC8259_NUM_RE = re.compile(r"^-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?$")

VERIFIED = "MASTER_HOLST_R3_R4_BRIDGE_VERIFIED"
PARTIAL = "MASTER_HOLST_PARTIALLY_BRIDGED"
OBSTRUCTED = "MASTER_HOLST_OBSTRUCTED"
INVALID = "INVALID_FAIL_CLOSED"

ALLOWED_CUTOFFS = frozenset({"litim", "exponential", "proper_time", "sharp_wh"})
ALLOWED_REGIMES = frozenset({"pure_gravity", "sm48", "single_fermion_bs", "c1a_n1_minimal", "c1a_n1_nonminimal"})
ALLOWED_GAMMA_FP_CLASSES = frozenset({
    "zero_and_infinity",
    "finite_uv_attractive",
    "finite_ir_attractive_uv_repulsive",
    "basis_dependent_finite",
    "destabilized_none",
})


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


def verify_hygiene_tree(root: Path) -> None:
    """Reject forbidden byte sequences and private host paths in non-binary owned files."""
    forbidden = [bytes(seq) for seq in DESIGN["forbidden_byte_sequences"]]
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


def verify_local_sources(repo_root: Path) -> None:
    """Verify every pinned local baseline input file exists on disk with exact SHA-256."""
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


def _validate_m1(m1_raw) -> dict:
    keys = {
        "N_S", "N_W", "N_D", "N_V", "B", "F", "W", "gstar_UV", "supertrace_UV", "SM48_W",
        "holst_det_identity_zero", "symplectic_cs_level_identity_zero",
        "area_gap_large_k_limit_zero", "torsion_elimination_identity_zero",
        "minimal_limit_identity_zero", "einstein_cartan_limit_identity_zero",
        "self_dual_pole_verified", "nieh_yan_cancellation_identity_zero",
        "omega_c_radius_invariance_zero", "symbolic_bridge_exact",
        "gamma_0_U1", "gamma_0_SU2", "a_half_over_ellP2_U1", "a_half_over_ellP2_SU2",
    }
    m1 = check_closed_dict(m1_raw, keys, "m1_action_bridge")
    inv = DESIGN["c1a_n1_invariants"]
    n_s = exact_int(m1["N_S"], "m1.N_S", nonneg=True)
    n_w = exact_int(m1["N_W"], "m1.N_W", nonneg=True)
    n_d = exact_int(m1["N_D"], "m1.N_D", nonneg=True)
    n_v = exact_int(m1["N_V"], "m1.N_V", nonneg=True)
    b_dof = exact_int(m1["B"], "m1.B", nonneg=True)
    f_dof = exact_int(m1["F"], "m1.F", nonneg=True)
    w_val = exact_int(m1["W"], "m1.W", nonneg=True)
    sm48_w = exact_int(m1["SM48_W"], "m1.SM48_W", nonneg=True)
    str_uv = exact_int(m1["supertrace_UV"], "m1.supertrace_UV")
    gstar = exact_real(m1["gstar_UV"], "m1.gstar_UV", positive=True)

    require(n_s == inv["N_S"] and n_w == inv["N_W"] and n_d == inv["N_D"] and n_v == inv["N_V"],
            "C1a-N1 matter counts mismatch")
    require(n_w == 2 * n_d, "N_W must equal 2 * N_D")
    require(b_dof == n_s + 2 * n_v == inv["B"], "bosonic dof mismatch")
    require(f_dof == 4 * n_d == inv["F"], "fermionic dof mismatch")
    require(w_val == n_s + 6 * n_d + 12 * n_v == inv["W"], "species weight W mismatch")
    require(sm48_w == inv["SM48_W"], "SM48_W mismatch")
    require(str_uv == b_dof - f_dof == inv["supertrace_UV"], "supertrace_UV mismatch")
    require(Decimal(8) * gstar == Decimal(8 * b_dof + 7 * f_dof) and gstar == Decimal(inv["gstar_UV"]),
            "gstar_UV mismatch")

    sym_flags = [
        exact_bool(m1["holst_det_identity_zero"], "m1.holst_det_identity_zero"),
        exact_bool(m1["symplectic_cs_level_identity_zero"], "m1.symplectic_cs_level_identity_zero"),
        exact_bool(m1["area_gap_large_k_limit_zero"], "m1.area_gap_large_k_limit_zero"),
        exact_bool(m1["torsion_elimination_identity_zero"], "m1.torsion_elimination_identity_zero"),
        exact_bool(m1["minimal_limit_identity_zero"], "m1.minimal_limit_identity_zero"),
        exact_bool(m1["einstein_cartan_limit_identity_zero"], "m1.einstein_cartan_limit_identity_zero"),
        exact_bool(m1["self_dual_pole_verified"], "m1.self_dual_pole_verified"),
        exact_bool(m1["nieh_yan_cancellation_identity_zero"], "m1.nieh_yan_cancellation_identity_zero"),
        exact_bool(m1["omega_c_radius_invariance_zero"], "m1.omega_c_radius_invariance_zero"),
    ]
    bridge_exact = exact_bool(m1["symbolic_bridge_exact"], "m1.symbolic_bridge_exact")
    require(bridge_exact == all(sym_flags), "m1.symbolic_bridge_exact inconsistent with symbolic flags")

    g_u1 = exact_real(m1["gamma_0_U1"], "m1.gamma_0_U1", positive=True)
    g_su2 = exact_real(m1["gamma_0_SU2"], "m1.gamma_0_SU2", positive=True)
    require(g_u1 < g_su2, "gamma_0_U1 must be strictly less than gamma_0_SU2")
    exact_real(m1["a_half_over_ellP2_U1"], "m1.a_half_over_ellP2_U1", positive=True)
    exact_real(m1["a_half_over_ellP2_SU2"], "m1.a_half_over_ellP2_SU2", positive=True)

    return {"symbolic_bridge_exact": bridge_exact}


def _validate_m2(m2_raw) -> dict:
    keys = {
        "pure_gravity_control_pass",
        "schemes",
        "any_c1a_n1_uv_fp_exists",
        "minimal_c1a_n1_uv_fp_exists",
        "nonminimal_c1a_n1_uv_fp_exists",
        "frg_finite_gamma_fp_scheme_robust",
        "frg_no_scheme_breakdown",
        "frg_uniquely_fixes_ir_gamma0",
        "ir_gamma0_unique_prediction_ok",
        "lambda_sp_W411_GeV",
        "A_min_W411_ellP2",
    }
    m2 = check_closed_dict(m2_raw, keys, "m2_frg_flow")
    pure_ctrl = exact_bool(m2["pure_gravity_control_pass"], "m2.pure_gravity_control_pass")
    any_c1a = exact_bool(m2["any_c1a_n1_uv_fp_exists"], "m2.any_c1a_n1_uv_fp_exists")
    min_c1a = exact_bool(m2["minimal_c1a_n1_uv_fp_exists"], "m2.minimal_c1a_n1_uv_fp_exists")
    nonmin_c1a = exact_bool(m2["nonminimal_c1a_n1_uv_fp_exists"], "m2.nonminimal_c1a_n1_uv_fp_exists")
    gamma_robust = exact_bool(m2["frg_finite_gamma_fp_scheme_robust"], "m2.frg_finite_gamma_fp_scheme_robust")
    no_breakdown = exact_bool(m2["frg_no_scheme_breakdown"], "m2.frg_no_scheme_breakdown")
    unique_ir = exact_bool(m2["frg_uniquely_fixes_ir_gamma0"], "m2.frg_uniquely_fixes_ir_gamma0")
    ir_pred_ok = exact_bool(m2["ir_gamma0_unique_prediction_ok"], "m2.ir_gamma0_unique_prediction_ok")
    exact_real(m2["lambda_sp_W411_GeV"], "m2.lambda_sp_W411_GeV", positive=True)
    exact_real(m2["A_min_W411_ellP2"], "m2.A_min_W411_ellP2", positive=True)

    schemes = m2["schemes"]
    required_names = list(DESIGN["required_frg_schemes"])
    require(type(schemes) is list and len(schemes) == len(required_names), "m2.schemes length mismatch")

    row_keys = {
        "name", "cutoff", "matter_regime", "B_tot_uv", "uv_fp_exists",
        "g_star", "lambda_star", "gamma_fp_class", "gamma_star", "beta_gamma_sign_at_gamma0",
    }
    seen = set()
    by_name = {}
    for idx, row_raw in enumerate(schemes):
        row = check_closed_dict(row_raw, row_keys, f"m2.schemes[{idx}]")
        name = exact_str(row["name"], f"m2.schemes[{idx}].name")
        require(name in required_names and name not in seen, f"unknown or duplicate FRG scheme: {name}")
        seen.add(name)
        cutoff = exact_str(row["cutoff"], f"m2.schemes[{name}].cutoff")
        require(cutoff in ALLOWED_CUTOFFS, f"invalid cutoff in {name}: {cutoff}")
        regime = exact_str(row["matter_regime"], f"m2.schemes[{name}].matter_regime")
        require(regime in ALLOWED_REGIMES, f"invalid matter_regime in {name}: {regime}")
        exact_real(row["B_tot_uv"], f"m2.schemes[{name}].B_tot_uv")
        fp_exists = exact_bool(row["uv_fp_exists"], f"m2.schemes[{name}].uv_fp_exists")
        if fp_exists:
            exact_real(row["g_star"], f"m2.schemes[{name}].g_star", positive=True)
            exact_real(row["lambda_star"], f"m2.schemes[{name}].lambda_star")
        else:
            require(row["g_star"] is None and row["lambda_star"] is None,
                    f"non-null fixed point coordinates when uv_fp_exists is False in {name}")
        gclass = exact_str(row["gamma_fp_class"], f"m2.schemes[{name}].gamma_fp_class")
        require(gclass in ALLOWED_GAMMA_FP_CLASSES, f"invalid gamma_fp_class in {name}: {gclass}")
        if gclass in ("finite_uv_attractive", "finite_ir_attractive_uv_repulsive", "basis_dependent_finite"):
            exact_real(row["gamma_star"], f"m2.schemes[{name}].gamma_star", positive=True)
        else:
            require(row["gamma_star"] is None, f"gamma_star must be null for {gclass} in {name}")
        bg_sign = exact_int(row["beta_gamma_sign_at_gamma0"], f"m2.schemes[{name}].beta_gamma_sign_at_gamma0")
        require(bg_sign in (-1, 0, 1), f"beta_gamma_sign_at_gamma0 must be in {{-1,0,1}} in {name}")
        by_name[name] = row

    pure_rows = [by_name[n] for n in ("pure_gravity_litim_control", "pure_gravity_exp_control")]
    require(pure_ctrl == all(r["uv_fp_exists"] for r in pure_rows),
            "m2.pure_gravity_control_pass inconsistent with pure gravity control rows")

    min_rows = [r for r in schemes if r["matter_regime"] == "c1a_n1_minimal"]
    nonmin_rows = [r for r in schemes if r["matter_regime"] == "c1a_n1_nonminimal"]
    require(min_rows and nonmin_rows, "missing c1a_n1 minimal or nonminimal scheme rows")

    calc_min = any(r["uv_fp_exists"] for r in min_rows)
    calc_nonmin = any(r["uv_fp_exists"] for r in nonmin_rows)
    calc_any = calc_min or calc_nonmin
    require(min_c1a == calc_min, "m2.minimal_c1a_n1_uv_fp_exists inconsistent with scheme rows")
    require(nonmin_c1a == calc_nonmin, "m2.nonminimal_c1a_n1_uv_fp_exists inconsistent with scheme rows")
    require(any_c1a == calc_any, "m2.any_c1a_n1_uv_fp_exists inconsistent with scheme rows")

    holst_rows = [by_name[n] for n in (
        "holst_daum_reuter_pure", "holst_harst_reuter_b1_pure", "holst_benedetti_speziale_fermion"
    )]
    holst_signs = {r["beta_gamma_sign_at_gamma0"] for r in holst_rows if r["beta_gamma_sign_at_gamma0"] != 0}
    consistent_gamma_sign = len(holst_signs) <= 1

    all_c1a_fp = all(r["uv_fp_exists"] for r in (min_rows + nonmin_rows))
    all_finite_uv_gamma = all(
        r["gamma_fp_class"] == "finite_uv_attractive"
        for r in (min_rows + nonmin_rows + holst_rows)
    )
    if gamma_robust:
        require(all_c1a_fp and all_finite_uv_gamma and consistent_gamma_sign,
                "forged frg_finite_gamma_fp_scheme_robust contradicts scheme rows")
    if no_breakdown:
        require(all_c1a_fp and consistent_gamma_sign,
                "forged frg_no_scheme_breakdown contradicts scheme rows")
    if unique_ir:
        require(gamma_robust and ir_pred_ok,
                "forged frg_uniquely_fixes_ir_gamma0 without robust finite gamma fixed point")

    return {
        "pure_gravity_control_pass": pure_ctrl,
        "any_c1a_n1_uv_fp_exists": any_c1a,
        "frg_finite_gamma_fp_scheme_robust": gamma_robust,
        "frg_no_scheme_breakdown": no_breakdown,
        "frg_uniquely_fixes_ir_gamma0": unique_ir,
    }


def _validate_m3(m3_raw) -> dict:
    keys = {
        "lhc_lambda_aa_bound_TeV",
        "ewpo_lambda_bound_TeV",
        "min_lambda_aa_minimal_TeV",
        "lambda_aa_gamma_U1_TeV",
        "lambda_aa_gamma_SU2_TeV",
        "excluded_alpha_H_min_at_gamma_SU2",
        "excluded_M_eff_max_TeV_at_gamma_SU2",
        "lhc_minimal_canonical_pass",
        "lvk_events",
        "lvk_canonical_natural_pass",
        "nonextensive_control_enters_band",
    }
    m3 = check_closed_dict(m3_raw, keys, "m3_observational_bounds")
    lhc_bound = exact_real(m3["lhc_lambda_aa_bound_TeV"], "m3.lhc_lambda_aa_bound_TeV", positive=True)
    ewpo_bound = exact_real(m3["ewpo_lambda_bound_TeV"], "m3.ewpo_lambda_bound_TeV", positive=True)
    require(lhc_bound == Decimal(str(DESIGN["lhc_lambda_aa_bound_TeV"])), "LHC bound mismatch")
    require(ewpo_bound == Decimal(str(DESIGN["ewpo_lambda_bound_TeV"])), "EWPO bound mismatch")

    min_lam = exact_real(m3["min_lambda_aa_minimal_TeV"], "m3.min_lambda_aa_minimal_TeV", positive=True)
    lam_u1 = exact_real(m3["lambda_aa_gamma_U1_TeV"], "m3.lambda_aa_gamma_U1_TeV", positive=True)
    lam_su2 = exact_real(m3["lambda_aa_gamma_SU2_TeV"], "m3.lambda_aa_gamma_SU2_TeV", positive=True)
    exact_real(m3["excluded_alpha_H_min_at_gamma_SU2"], "m3.excluded_alpha_H_min_at_gamma_SU2", positive=True)
    exact_real(m3["excluded_M_eff_max_TeV_at_gamma_SU2"], "m3.excluded_M_eff_max_TeV_at_gamma_SU2", positive=True)
    require(min_lam <= lam_su2 <= lam_u1, "minimal axial-torsion scale ordering violated")

    lhc_pass = exact_bool(m3["lhc_minimal_canonical_pass"], "m3.lhc_minimal_canonical_pass")
    calc_lhc = (min_lam >= lhc_bound and lam_u1 >= lhc_bound and lam_su2 >= lhc_bound and min_lam >= ewpo_bound)
    require(lhc_pass == calc_lhc, "m3.lhc_minimal_canonical_pass inconsistent with torsion scales")

    events = m3["lvk_events"]
    req_events = list(DESIGN["lvk_events"])
    require(type(events) is list and len(events) == len(req_events), "m3.lvk_events length mismatch")
    ev_keys = {
        "event", "M_source_Msun", "spin_chi", "area_ellP2",
        "f_220_source_Hz", "tau_220_source_ms", "kerr_dev_bound_frac",
        "omega_c_over_omega_220_natural", "omega_c_over_omega_220_nonextensive_control",
        "gamma_eta1_min_band", "gamma_eta1_min_unit_transfer",
        "kerr_baseline_consistent", "transfer_map_explicitly_separated",
    }
    seen_ev = set()
    ev_natural_ok = []
    ev_nonext_in_band = []
    for idx, row_raw in enumerate(events):
        row = check_closed_dict(row_raw, ev_keys, f"m3.lvk_events[{idx}]")
        ev_name = exact_str(row["event"], f"m3.lvk_events[{idx}].event")
        require(ev_name in req_events and ev_name not in seen_ev, f"unknown or duplicate LVK event: {ev_name}")
        seen_ev.add(ev_name)
        exact_real(row["M_source_Msun"], f"m3.{ev_name}.M_source_Msun", positive=True)
        chi = exact_real(row["spin_chi"], f"m3.{ev_name}.spin_chi", nonneg=True)
        require(chi < Decimal(1), f"m3.{ev_name}.spin_chi must be < 1")
        exact_real(row["area_ellP2"], f"m3.{ev_name}.area_ellP2", positive=True)
        exact_real(row["f_220_source_Hz"], f"m3.{ev_name}.f_220_source_Hz", positive=True)
        exact_real(row["tau_220_source_ms"], f"m3.{ev_name}.tau_220_source_ms", positive=True)
        dev = exact_real(row["kerr_dev_bound_frac"], f"m3.{ev_name}.kerr_dev_bound_frac", positive=True)
        require(dev <= Decimal(1), f"m3.{ev_name}.kerr_dev_bound_frac must be <= 1")
        r_nat = exact_real(row["omega_c_over_omega_220_natural"], f"m3.{ev_name}.omega_c_over_omega_220_natural", positive=True)
        r_non = exact_real(row["omega_c_over_omega_220_nonextensive_control"], f"m3.{ev_name}.omega_c_over_omega_220_nonextensive_control", positive=True)
        g_band = exact_real(row["gamma_eta1_min_band"], f"m3.{ev_name}.gamma_eta1_min_band", positive=True)
        g_unit = exact_real(row["gamma_eta1_min_unit_transfer"], f"m3.{ev_name}.gamma_eta1_min_unit_transfer", positive=True)
        require(g_unit >= g_band, f"m3.{ev_name}.gamma_eta1_min_unit_transfer must be >= gamma_eta1_min_band")
        kerr_ok = exact_bool(row["kerr_baseline_consistent"], f"m3.{ev_name}.kerr_baseline_consistent")
        sep_ok = exact_bool(row["transfer_map_explicitly_separated"], f"m3.{ev_name}.transfer_map_explicitly_separated")
        ev_natural_ok.append(r_nat > Decimal(1) and g_band < Decimal(1) and g_unit < Decimal(1) and kerr_ok and sep_ok)
        ev_nonext_in_band.append(r_non < Decimal(1))

    lvk_pass = exact_bool(m3["lvk_canonical_natural_pass"], "m3.lvk_canonical_natural_pass")
    nonext_flag = exact_bool(m3["nonextensive_control_enters_band"], "m3.nonextensive_control_enters_band")
    require(lvk_pass == all(ev_natural_ok), "m3.lvk_canonical_natural_pass inconsistent with event rows")
    require(nonext_flag == all(ev_nonext_in_band), "m3.nonextensive_control_enters_band inconsistent with event rows")

    return {
        "lhc_minimal_canonical_pass": lhc_pass,
        "lvk_canonical_natural_pass": lvk_pass,
        "nonextensive_control_enters_band": nonext_flag,
    }


def _validate_r_sep(r_raw) -> dict:
    keys = {
        "mass_dim_R1", "mass_dim_R2", "mass_dim_R3", "mass_dim_R4",
        "slope_R1", "slope_R2", "slope_R3", "slope_R4",
        "running_G_gamma_preserves_r4_slope",
        "r1_r4_non_conflation_preserved",
    }
    rs = check_closed_dict(r_raw, keys, "r1_r4_separation")
    dims = {f"R{i}": exact_int(rs[f"mass_dim_R{i}"], f"r1_r4.mass_dim_R{i}") for i in range(1, 5)}
    slopes = {f"R{i}": exact_int(rs[f"slope_R{i}"], f"r1_r4.slope_R{i}") for i in range(1, 5)}
    running_ok = exact_bool(rs["running_G_gamma_preserves_r4_slope"], "r1_r4.running_G_gamma_preserves_r4_slope")
    preserved = exact_bool(rs["r1_r4_non_conflation_preserved"], "r1_r4.r1_r4_non_conflation_preserved")
    calc = (
        dims == DESIGN["required_r_mass_dims"]
        and slopes == DESIGN["required_r_slopes"]
        and slopes["R3"] * slopes["R4"] < 0
        and running_ok
    )
    require(preserved == calc, "r1_r4_non_conflation_preserved inconsistent with mass_dims/slopes")
    return {"r1_r4_non_conflation_preserved": preserved}


def _validate_m4(m4_raw) -> bool:
    keys = {
        "lean_version", "lean_theorems", "lean_axioms", "lean_sorry",
        "lean_warnings", "lean_external_imports", "lean_mutations_killed",
        "lean_all_parametric", "gigalean_pins", "gigalean_declarations",
        "gigalean_sorry", "gigalean_axioms", "gigalean_vbm_writes",
        "tamper_kills", "paid_usd", "spark_launches",
        "figures_count", "figures_arial_only", "figures_zero_raster",
        "figures_300dpi", "figures_svg_present", "figures_visually_inspected",
    }
    m4 = check_closed_dict(m4_raw, keys, "m4_proofs_and_figures")
    lean_ver = exact_str(m4["lean_version"], "m4.lean_version")
    n_thm = exact_int(m4["lean_theorems"], "m4.lean_theorems", nonneg=True)
    n_ax = exact_int(m4["lean_axioms"], "m4.lean_axioms", nonneg=True)
    n_sor = exact_int(m4["lean_sorry"], "m4.lean_sorry", nonneg=True)
    n_warn = exact_int(m4["lean_warnings"], "m4.lean_warnings", nonneg=True)
    n_imp = exact_int(m4["lean_external_imports"], "m4.lean_external_imports", nonneg=True)
    n_kill = exact_int(m4["lean_mutations_killed"], "m4.lean_mutations_killed", nonneg=True)
    all_param = exact_bool(m4["lean_all_parametric"], "m4.lean_all_parametric")
    gl_pins = exact_int(m4["gigalean_pins"], "m4.gigalean_pins", nonneg=True)
    gl_decls = exact_int(m4["gigalean_declarations"], "m4.gigalean_declarations", nonneg=True)
    gl_sor = exact_int(m4["gigalean_sorry"], "m4.gigalean_sorry", nonneg=True)
    gl_ax = exact_int(m4["gigalean_axioms"], "m4.gigalean_axioms", nonneg=True)
    gl_vbm = exact_int(m4["gigalean_vbm_writes"], "m4.gigalean_vbm_writes", nonneg=True)
    t_kills = exact_int(m4["tamper_kills"], "m4.tamper_kills", nonneg=True)
    paid = exact_int(m4["paid_usd"], "m4.paid_usd", nonneg=True)
    sparks = exact_int(m4["spark_launches"], "m4.spark_launches", nonneg=True)
    f_cnt = exact_int(m4["figures_count"], "m4.figures_count", nonneg=True)
    f_arial = exact_bool(m4["figures_arial_only"], "m4.figures_arial_only")
    f_vec = exact_bool(m4["figures_zero_raster"], "m4.figures_zero_raster")
    f_dpi = exact_bool(m4["figures_300dpi"], "m4.figures_300dpi")
    f_svg = exact_bool(m4["figures_svg_present"], "m4.figures_svg_present")
    f_vis = exact_bool(m4["figures_visually_inspected"], "m4.figures_visually_inspected")

    fig_cfg = DESIGN["figures"]
    cmp_cfg = DESIGN["compute_policy"]
    require(lean_ver == "4.36.0", "Lean version must be 4.36.0")
    require(n_thm >= DESIGN["minimum_lean_theorems"], "insufficient Lean theorems")
    require(n_ax == 0 and n_sor == 0 and n_warn == 0 and n_imp == 0, "Lean hygiene gate failed")
    require(n_kill == n_thm and all_param, "Lean mutation or parametric gate failed")
    require(gl_pins >= DESIGN["minimum_gigalean_pins"] and gl_decls > 0, "insufficient GigaLean pins")
    require(gl_sor == 0 and gl_ax == 0 and gl_vbm <= cmp_cfg["max_vbm_writes"], "GigaLean hygiene gate failed")
    require(t_kills >= DESIGN["minimum_tamper_kills"], "insufficient tamper kills")
    require(paid <= cmp_cfg["max_paid_usd"] and sparks <= cmp_cfg["max_spark_launches"], "compute budget violated")
    require(fig_cfg["min_count"] <= f_cnt <= fig_cfg["max_count"], "figure count out of bounds")
    require(f_arial and f_vec and f_dpi and f_svg and f_vis, "figure verification gate failed")
    return True


def evaluate(doc, *, repo_root: Path | None = None) -> dict:
    top_keys = {
        "baseline_commit", "lane", "mirror", "source_digests",
        "m1_action_bridge", "m2_frg_flow", "m3_observational_bounds",
        "r1_r4_separation", "m4_proofs_and_figures",
    }
    root = check_closed_dict(doc, top_keys, "evidence")
    require(exact_str(root["baseline_commit"], "baseline_commit") == DESIGN["baseline_commit"],
            "baseline_commit mismatch")
    require(exact_str(root["lane"], "lane") == DESIGN["lane"], "lane mismatch")
    require(exact_str(root["mirror"], "mirror") == DESIGN["mirror"], "mirror mismatch")

    _validate_source_digests(root["source_digests"], repo_root)
    m1 = _validate_m1(root["m1_action_bridge"])
    m2 = _validate_m2(root["m2_frg_flow"])
    m3 = _validate_m3(root["m3_observational_bounds"])
    rs = _validate_r_sep(root["r1_r4_separation"])
    _validate_m4(root["m4_proofs_and_figures"])

    obstructed = (
        not m1["symbolic_bridge_exact"]
        or not m2["pure_gravity_control_pass"]
        or not m2["any_c1a_n1_uv_fp_exists"]
        or not m3["lhc_minimal_canonical_pass"]
        or not m3["lvk_canonical_natural_pass"]
        or not rs["r1_r4_non_conflation_preserved"]
    )
    if obstructed:
        verdict = OBSTRUCTED
    elif (
        m2["frg_finite_gamma_fp_scheme_robust"]
        and m2["frg_no_scheme_breakdown"]
        and m2["frg_uniquely_fixes_ir_gamma0"]
    ):
        verdict = VERIFIED
    else:
        verdict = PARTIAL

    return {
        "verdict": verdict,
        "symbolic_bridge_exact": m1["symbolic_bridge_exact"],
        "any_c1a_n1_uv_fp_exists": m2["any_c1a_n1_uv_fp_exists"],
        "frg_finite_gamma_fp_scheme_robust": m2["frg_finite_gamma_fp_scheme_robust"],
        "frg_no_scheme_breakdown": m2["frg_no_scheme_breakdown"],
        "frg_uniquely_fixes_ir_gamma0": m2["frg_uniquely_fixes_ir_gamma0"],
        "lhc_minimal_canonical_pass": m3["lhc_minimal_canonical_pass"],
        "lvk_canonical_natural_pass": m3["lvk_canonical_natural_pass"],
        "r1_r4_non_conflation_preserved": rs["r1_r4_non_conflation_preserved"],
    }


def classify(blob: bytes | str, *, repo_root: Path | None = None) -> dict:
    try:
        parsed = parse(blob)
        return evaluate(parsed, repo_root=repo_root)
    except (ValueError, TypeError, OverflowError, RecursionError, UnicodeDecodeError) as exc:
        return {"verdict": INVALID, "error": str(exc)}
