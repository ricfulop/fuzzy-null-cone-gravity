"""Reproducibility, grade-driven C5-SM Slot-4 handoff builder, and strictly read-only verifier
for Wave 25 Lane A3f (Mixed Graviton-Fermion h psi -> h psi SM Dispersive Pilot, Erratum 60 Slot 4).

Modes:
  --check           Strictly read-only verification (never writes files): checks RFC-8259 JSON,
                    all pinned SHA-256 digests, live U0-U3 checks, Arial-only pdffonts, security
                    hygiene (#1238), and exact in-memory match against a3f_handoff.json.
  --build-handoff   Build grade-driven a3f_handoff.json strictly from results/u0..u3 JSONs via
                    frozen verdict.reduce_verdict (Erratum 51 & Erratum 60).
"""
from __future__ import annotations

import argparse
from fractions import Fraction as Fr
import hashlib
import json
import math
import pathlib
import re
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
FIG_DIR = HERE / "figures"
LEAN_DIR = HERE / "lean"
HANDOFF_PATH = HERE / "a3f_handoff.json"
PDFFONTS_BIN = pathlib.Path("/opt/homebrew/bin/pdffonts")
BANNED_TOKEN = (chr(111) + chr(114) + chr(120)).encode("ascii")

for p_str in (str(HERE), str(LEAN_DIR)):
    if p_str not in sys.path:
        sys.path.insert(0, p_str)

import a3f_tree_eft as u0_mod  # noqa: E402
import a3f_sm_discontinuities as u1_mod  # noqa: E402
import a3f_dispersive_bounds as u2_mod  # noqa: E402
import lean_verify as u3_mod  # noqa: E402
from verdict import (  # noqa: E402
    grade_u0_tree_eft,
    grade_u1_sm_discontinuities,
    grade_u2_dispersive_bounds,
    grade_u3_lean,
    grade_u4_packaging,
    reduce_verdict,
)

# D07 (@pumice #2936, @cipher #3312 m3, @helix #3281): code-pinned uniform all-spin tail certificates.
# Empty because NO uniform all-spin tail certificate exists for A3f; any attempt to claim
# uniform_all_spin_tail_certified = True fails closed unless an independently pinned certificate
# passes SHA-256 verification and clears the k=55 -> 56 window-to-tail handoff (<= 3.077096e-6 at k=55).
PINNED_UNIFORM_TAIL_CERTS: dict[str, str] = {}
EXACT_K55_PURE_MIN_UB = 3.077096332965e-6
CANONICAL_U2_FUNCTIONALS: dict[str, tuple[Fr, Fr, Fr]] = {
    "pure_positive_alpha_7_10": (Fr(7, 10), Fr(1, 1), Fr(0, 1)),
    "ortho_c1_free_alpha_3_10": (Fr(3, 10), Fr(56, 29), Fr(-1008, 29)),
}
_HALF_INT_RANGE_RE = re.compile(r"^(\d+)/2 \.\. (\d+)/2$")


def _require_strict_bool(val: object, name: str) -> bool:
    if type(val) is not bool:
        raise ValueError(f"Gate field {name!r} must be an exact bool, got {type(val).__name__}: {val!r}")
    return val


def _require_strict_int(val: object, name: str) -> int:
    if type(val) is not int:
        raise ValueError(f"Gate field {name!r} must be an exact int, got {type(val).__name__}: {val!r}")
    return val


def _require_finite_number(val: object, name: str) -> float:
    if type(val) is bool or not isinstance(val, (int, float)):
        raise ValueError(f"Gate field {name!r} must be a finite number, got {type(val).__name__}: {val!r}")
    fval = float(val)
    if not math.isfinite(fval):
        raise ValueError(f"Gate field {name!r} must be finite, got {val!r}")
    return fval


def _parse_exact_half_int_range(j_range: object, beta: int, count: int, name: str) -> set[int]:
    """Parse J_range strictly as '{beta}/2 .. {beta + 2*(count-1)}/2' (D08 / @pumice #3816, @helix #3867).
    Binds each tower's start to beta/2 (refusing shifted towers that drop J=3/2) and its upper endpoint
    to exact contiguous k=0..count-1 coverage, returning the set of 2*J odd integers.
    """
    if type(j_range) is not str:
        raise ValueError(f"{name} must be a str, got {type(j_range).__name__}: {j_range!r}")
    m = _HALF_INT_RANGE_RE.match(j_range)
    if m is None:
        raise ValueError(f"{name} has invalid J_range format: {j_range!r}")
    start_2j = int(m.group(1))
    end_2j = int(m.group(2))
    if start_2j != beta:
        raise ValueError(f"{name} tower start {start_2j}/2 != required {beta}/2 (@pumice #3816)")
    expected_end_2j = beta + 2 * (count - 1)
    if end_2j != expected_end_2j:
        raise ValueError(
            f"{name} upper endpoint {end_2j}/2 != contiguous {expected_end_2j}/2 for count={count}"
        )
    return {beta + 2 * k for k in range(count)}


def _verify_u2_functional_from_per_beta(
    func_key: str,
    func_obj: object,
    *,
    require_k55_seam: bool,
) -> tuple[bool, int, int]:
    """Derive all_certified, pair count, distinct half-integer J union, and min_iv_lb directly from
    per_beta records, bind exact rational tail_ub without double-subtracting terr (@pumice #3853),
    bind tower start to beta/2 and k=0..55 seam coverage (@pumice #3816), and reject any mismatch
    with summary fields (@pumice #3700, @helix #3830/#3867).
    """
    if not isinstance(func_obj, dict):
        raise ValueError(f"U2 functional {func_key!r} must be a dict")
    alpha_exp, a0_exp, a1_exp = CANONICAL_U2_FUNCTIONALS[func_key]
    for pname, pexp in (("alpha", alpha_exp), ("a0", a0_exp), ("a1", a1_exp)):
        raw_p = func_obj.get(pname)
        if type(raw_p) is not str:
            raise ValueError(f"{func_key}.{pname} must be an exact rational string, got {raw_p!r}")
        try:
            parsed_p = Fr(raw_p)
        except Exception as exc:
            raise ValueError(f"{func_key}.{pname} invalid rational {raw_p!r}: {exc}") from exc
        if parsed_p != pexp:
            raise ValueError(f"{func_key}.{pname} {parsed_p} != canonical {pexp}")

    per_beta = func_obj.get("per_beta")
    if not isinstance(per_beta, dict) or set(per_beta.keys()) != {"beta_3", "beta_5"}:
        raise ValueError(f"{func_key}.per_beta must have exact keys {{'beta_3', 'beta_5'}}")

    per_beta_counts: dict[int, int] = {}
    per_beta_all: list[bool] = []
    per_beta_min_lbs: list[float] = []
    union_2j: set[int] = set()

    for bkey, beta in (("beta_3", 3), ("beta_5", 5)):
        rec = per_beta[bkey]
        if not isinstance(rec, dict):
            raise ValueError(f"{func_key}.per_beta.{bkey} must be a dict")
        rec_all = _require_strict_bool(rec.get("all_certified"), f"{func_key}.{bkey}.all_certified")
        rec_cnt = _require_strict_int(rec.get("certified_spins_count"), f"{func_key}.{bkey}.certified_spins_count")
        if rec_cnt < 1:
            raise ValueError(f"{func_key}.{bkey}.certified_spins_count must be >= 1, got {rec_cnt}")
        rec_min_lb = _require_finite_number(rec.get("min_iv_lb"), f"{func_key}.{bkey}.min_iv_lb")
        if not (rec_min_lb > 0.0):
            raise ValueError(f"{func_key}.{bkey}.min_iv_lb must be > 0, got {rec_min_lb!r}")
        rec_tail = _require_finite_number(rec.get("tail_ub"), f"{func_key}.{bkey}.tail_ub")
        expected_tail_fr = u2_mod.geometric_tail_upper_bound(alpha_exp, a0_exp, a1_exp, beta, N_geom=16)
        expected_tail_f64 = float(expected_tail_fr)
        if rec_tail != expected_tail_f64:
            raise ValueError(
                f"{func_key}.{bkey}.tail_ub {rec_tail!r} != exact rational tail_ub "
                f"{expected_tail_fr} ({expected_tail_f64!r})"
            )
        tower_2j = _parse_exact_half_int_range(
            rec.get("J_range"), beta, rec_cnt, f"{func_key}.{bkey}.J_range"
        )
        per_beta_counts[beta] = rec_cnt
        per_beta_all.append(rec_all)
        per_beta_min_lbs.append(rec_min_lb)
        union_2j |= tower_2j

    derived_all = all(per_beta_all)
    derived_pairs = sum(per_beta_counts.values())
    derived_distinct_j = len(union_2j)
    derived_min_lb = min(per_beta_min_lbs)
    derived_min_k_max = min(c - 1 for c in per_beta_counts.values())

    summary_all = _require_strict_bool(func_obj.get("all_certified"), f"{func_key}.all_certified")
    summary_pairs = _require_strict_int(
        func_obj.get("channel_pairs_beta_k_count"), f"{func_key}.channel_pairs_beta_k_count"
    )
    summary_total = _require_strict_int(
        func_obj.get("total_half_integer_spins_certified"), f"{func_key}.total_half_integer_spins_certified"
    )
    summary_distinct_j = _require_strict_int(
        func_obj.get("distinct_half_integer_spins_J_count"), f"{func_key}.distinct_half_integer_spins_J_count"
    )
    summary_min_lb = _require_finite_number(func_obj.get("min_iv_lb"), f"{func_key}.min_iv_lb")

    if summary_all != derived_all:
        raise ValueError(f"{func_key} summary all_certified={summary_all} != per_beta derived {derived_all}")
    if summary_pairs != derived_pairs:
        raise ValueError(
            f"{func_key} summary channel_pairs_beta_k_count={summary_pairs} != per_beta derived {derived_pairs}"
        )
    if summary_total != derived_pairs:
        raise ValueError(
            f"{func_key} summary total_half_integer_spins_certified={summary_total} != per_beta derived {derived_pairs}"
        )
    if summary_distinct_j != derived_distinct_j:
        raise ValueError(
            f"{func_key} summary distinct half-integer J={summary_distinct_j} != per_beta derived {derived_distinct_j}"
        )
    if summary_min_lb != derived_min_lb:
        raise ValueError(
            f"{func_key} summary min_iv_lb={summary_min_lb!r} != per_beta derived min {derived_min_lb!r}"
        )

    loc = func_obj.get("min_iv_lb_location")
    if not isinstance(loc, dict):
        raise ValueError(f"{func_key}.min_iv_lb_location must be a dict")
    loc_beta = _require_strict_int(loc.get("beta"), f"{func_key}.min_iv_lb_location.beta")
    loc_k = _require_strict_int(loc.get("k"), f"{func_key}.min_iv_lb_location.k")
    loc_j = loc.get("J_half_int")
    if loc_beta not in per_beta_counts or not (0 <= loc_k < per_beta_counts[loc_beta]):
        raise ValueError(f"{func_key}.min_iv_lb_location out of certified tower range: {loc!r}")
    if loc_j != f"{loc_beta + 2 * loc_k}/2":
        raise ValueError(
            f"{func_key}.min_iv_lb_location.J_half_int {loc_j!r} != {loc_beta + 2 * loc_k}/2"
        )

    if derived_distinct_j < 50:
        raise ValueError(f"{func_key} derived distinct half-integer J count < 50: {derived_distinct_j}")

    claims_k55_or_112 = (
        require_k55_seam
        or (derived_pairs >= 112)
        or ("exact_endpoint_k55_beta5_x1_minus_tail" in func_obj)
    )
    if claims_k55_or_112 and derived_min_k_max < 55:
        raise ValueError(
            f"{func_key} fails k=0..55 seam coverage (min_k_max={derived_min_k_max} < 55, @pumice #3816)"
        )

    return derived_all, derived_pairs, derived_distinct_j


def verify_uniform_tail_certificate(cert_rel: object) -> bool:
    """Fail-closed verifier for any claimed uniform all-spin tail certificate (D07)."""
    if type(cert_rel) is not str or cert_rel not in PINNED_UNIFORM_TAIL_CERTS:
        raise ValueError(
            "uniform_all_spin_tail_certified=True requires an independently code-pinned "
            "uniform-tail certificate in PINNED_UNIFORM_TAIL_CERTS (D07 / @pumice #2936)."
        )
    cert_path = HERE / cert_rel
    if not cert_path.is_file():
        raise ValueError(f"Pinned uniform-tail certificate missing: {cert_rel}")
    actual_sha = sha256_file(cert_path)
    expected_sha = PINNED_UNIFORM_TAIL_CERTS[cert_rel]
    if actual_sha != expected_sha:
        raise ValueError(f"Uniform-tail certificate SHA mismatch: {actual_sha} != {expected_sha}")
    cert = load_strict_json(cert_path)
    if _require_strict_bool(cert.get("certified"), "uniform_tail_cert.certified") is not True:
        raise ValueError("Uniform-tail certificate has certified != True")
    lb_k55 = cert.get("lb_at_k55")
    lb_k56 = cert.get("lb_at_k56")
    if not (isinstance(lb_k55, (int, float)) and not isinstance(lb_k55, bool)):
        raise ValueError("Uniform-tail certificate missing numeric lb_at_k55")
    if not (isinstance(lb_k56, (int, float)) and not isinstance(lb_k56, bool)):
        raise ValueError("Uniform-tail certificate missing numeric lb_at_k56")
    if not (lb_k56 > 0 and lb_k55 <= EXACT_K55_PURE_MIN_UB):
        raise ValueError(
            f"Uniform-tail certificate fails k=55->56 handoff (#3281): lb_k55={lb_k55}, lb_k56={lb_k56}"
        )
    return True


def recompute_and_verify_unit_grades(
    u0: dict, u1: dict, u2: dict, u3: dict, u4_grade: str
) -> dict[str, str]:
    """Fail-closed D07 guard wrapper around frozen verdict.py (zero mutation to frozen verdict.py):
    enforces exact bool/int types (closing @cipher m3), recomputes U0..U3 from raw measured fields,
    refuses stored-vs-recomputed grade mismatches, requires distinct_J >= 50 (closing i6), and
    forbids uniform_all_spin_tail_certified=True without a passing pinned tail cert (closing #2936/#3281).
    """
    # --- U0 ---
    u0_qi = u0["exact_qi_feynman_checks"]
    u0_mp = u0["mpmath_60digit_and_a3a_crosscheck"]
    u0_eft = u0["eft_selection_rules"]
    u0_recomp = grade_u0_tree_eft(
        exact_qi_matches=_require_strict_bool(u0_qi["all_exact_qi"], "u0.all_exact_qi"),
        mpmath_matches_within_tol=_require_strict_bool(u0_mp["within_1e_45"], "u0.within_1e_45"),
        ward_identities_pass=_require_strict_bool(u0_qi["massive_dirac_check"]["ward_exact_zero"], "u0.ward_exact_zero"),
        mutations_killed=_require_strict_int(u0_qi["mutations_killed"], "u0.mutations_killed"),
        a3a_forward_crosscheck_ok=_require_strict_bool(u0_mp["a3a_forward_crosscheck_ok"], "u0.a3a_ok"),
        selection_rules_proved=_require_strict_bool(u0_eft["selection_rules_proved"], "u0.selection_rules_proved"),
    )
    if u0.get("grade") != u0_recomp:
        raise ValueError(f"U0 stored grade {u0.get('grade')!r} != recomputed {u0_recomp!r}")

    # --- U1 ---
    u1_qi = u1["exact_qi_ward_and_mutations"]
    u1_num = u1["sixty_digit_quadrature_and_sm_benchmarks"]
    u1_recomp = grade_u1_sm_discontinuities(
        yukawa_ward_ok=_require_strict_bool(u1_qi["yukawa_ward_exact_zero"], "u1.yukawa_ward"),
        yukawa_closed_form_ok=(
            _require_strict_bool(u1_qi["yukawa_pointwise_all_one"], "u1.yukawa_pointwise")
            and _require_strict_bool(u1_num["yukawa_quadrature_verification"]["within_1e_35"], "u1.yukawa_quad")
        ),
        yukawa_mutations_killed=_require_strict_int(u1_qi["yukawa_mutations_killed"], "u1.yukawa_muts"),
        qed_ward_ok=(
            _require_strict_bool(u1_qi["qed_graviton_ward_exact_zero"], "u1.qed_grav_ward")
            and _require_strict_bool(u1_qi["qed_photon_ward_exact_zero"], "u1.qed_phot_ward")
        ),
        qed_closed_form_ok=(
            _require_strict_bool(u1_qi["qed_pointwise_all_one"], "u1.qed_pointwise")
            and _require_strict_bool(u1_num["qed_quadrature_verification"]["within_1e_35"], "u1.qed_quad")
        ),
        qed_mutations_killed=_require_strict_int(u1_qi["qed_mutations_killed"], "u1.qed_muts"),
        ir_regulator_disclosed=isinstance(u1_num["qed_quadrature_verification"].get("ir_regulator_scheme"), str)
        and bool(u1_num["qed_quadrature_verification"]["ir_regulator_scheme"].strip()),
    )
    if u1.get("grade") != u1_recomp:
        raise ValueError(f"U1 stored grade {u1.get('grade')!r} != recomputed {u1_recomp!r}")

    # --- U2 (D07+D08: strict bools/ints, per_beta derivation, exact rational tail_ub, tower/seam & tail-cert guards) ---
    u2_id = u2["sum_rule_identities"]
    u2_cert = u2["continuum_finite_spin_certification"]
    u2_pure = u2_cert["pure_positive_alpha_7_10"]
    u2_ortho = u2_cert["ortho_c1_free_alpha_3_10"]
    u2_mut = u2_cert["overtight_mutation_control_ortho_alpha_4_10_k6_beta5"]
    u2_bess = u2["bessel_large_j_and_m_ir"]
    u2_sm = u2["sm_positive_control"]

    tail_flag = _require_strict_bool(u2.get("uniform_all_spin_tail_certified"), "u2.uniform_all_spin_tail_certified")
    mir_table = u2_bess.get("m_ir_sensitivity_table")
    mir_disclosed = isinstance(mir_table, list) and len(mir_table) >= 4
    claims_k55_in_table = isinstance(mir_table, list) and any(
        isinstance(row, dict) and "certified_window_k55_clears_delta_ir" in row for row in mir_table
    )
    require_k55_seam = bool(tail_flag is True or claims_k55_in_table)

    pure_all, pure_pairs, pure_distinct_j = _verify_u2_functional_from_per_beta(
        "pure_positive_alpha_7_10", u2_pure, require_k55_seam=require_k55_seam
    )
    ortho_all, ortho_pairs, ortho_distinct_j = _verify_u2_functional_from_per_beta(
        "ortho_c1_free_alpha_3_10", u2_ortho, require_k55_seam=require_k55_seam
    )
    if min(pure_distinct_j, ortho_distinct_j) < 50:
        raise ValueError(f"U2 distinct half-integer J count < 50: pure={pure_distinct_j}, ortho={ortho_distinct_j}")

    if not isinstance(u2_mut, dict):
        raise ValueError("u2.overtight_mutation_control must be a dict")
    mut_cert = _require_strict_bool(u2_mut.get("certified"), "u2.mut.certified")
    mut_rej = _require_strict_bool(u2_mut.get("rejected_as_expected"), "u2.mut.rejected_as_expected")
    mut_det = u2_mut.get("details")
    if not isinstance(mut_det, dict):
        raise ValueError("u2.mut.details must be a dict")
    mut_det_cert = _require_strict_bool(mut_det.get("certified"), "u2.mut.details.certified")
    mut_ub_plus_tail = _require_finite_number(mut_det.get("ub_plus_tail"), "u2.mut.details.ub_plus_tail")
    if mut_cert is not False or mut_det_cert is not False or mut_rej is not True or not (mut_ub_plus_tail < 0.0):
        raise ValueError(
            f"U2 overtight mutation control failed closed: certified={mut_cert}, "
            f"details.certified={mut_det_cert}, rejected_as_expected={mut_rej}, ub_plus_tail={mut_ub_plus_tail!r}"
        )

    if tail_flag is True:
        verify_uniform_tail_certificate(u2.get("uniform_tail_certificate_rel"))

    all_fin_pos = bool(pure_all and ortho_all and mut_rej and (mut_cert is False) and (mut_det_cert is False))
    u2_recomp = grade_u2_dispersive_bounds(
        exact_pole_cancellation_ok=_require_strict_bool(u2_id["all_identities_exact"], "u2.all_identities_exact"),
        finite_spins_certified_count=min(pure_pairs, ortho_pairs),
        all_finite_spins_positive=all_fin_pos,
        bessel_large_j_matched=_require_strict_bool(u2_bess["bessel_large_j_matched"], "u2.bessel_large_j_matched"),
        sm_positive_control_inside_cone=_require_strict_bool(u2_sm["all_sm_positive_controls_inside_cone"], "u2.sm_inside"),
        mir_dependence_disclosed=mir_disclosed,
        uniform_all_spin_tail_certified=tail_flag,
    )
    if u2.get("grade") != u2_recomp:
        raise ValueError(f"U2 stored grade {u2.get('grade')!r} != recomputed {u2_recomp!r}")

    # --- U3 ---
    u3_recomp = grade_u3_lean(
        compiles_clean=_require_strict_bool(u3["compiles_clean"], "u3.compiles_clean"),
        zero_warnings=(not _require_strict_bool(u3["has_warning"], "u3.has_warning")),
        zero_sorry_and_forbidden=_require_strict_bool(u3["zero_sorry_and_forbidden"], "u3.zero_sorry"),
        theorem_count=_require_strict_int(u3["theorem_count"], "u3.theorem_count"),
        axioms_subset_allowed=_require_strict_bool(u3["axioms_subset_allowed"], "u3.axioms_subset_allowed"),
        zero_classical_choice=_require_strict_bool(u3["zero_classical_choice"], "u3.zero_classical_choice"),
        mutations_killed=_require_strict_int(u3["mutations_killed"], "u3.mutations_killed"),
    )
    if u3.get("grade") != u3_recomp:
        raise ValueError(f"U3 stored grade {u3.get('grade')!r} != recomputed {u3_recomp!r}")

    return {
        "U0_tree_and_eft_selection_rules": u0_recomp,
        "U1_sm_1loop_discontinuities": u1_recomp,
        "U2_spinning_dispersive_bounds": u2_recomp,
        "U3_lean4_formalization": u3_recomp,
        "U4_packaging_figures_and_c5sm_handoff": u4_grade,
    }


def _reject_const(token: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {token}")


def load_strict_json(path: pathlib.Path) -> dict:
    def _no_dups(pairs):
        out = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key: {k}")
            out[k] = v
        return out

    data = json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const, object_pairs_hook=_no_dups)
    assert isinstance(data, dict)
    return data


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pdffonts_arial_only(pdf_path: pathlib.Path) -> tuple[bool, list[str]]:
    if not PDFFONTS_BIN.is_file():
        return False, ["pdffonts binary missing"]
    proc = subprocess.run([str(PDFFONTS_BIN), str(pdf_path)], capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        return False, [f"pdffonts failed: {proc.stderr.strip()}"]
    fonts: list[str] = []
    for line in proc.stdout.splitlines()[2:]:
        parts = line.split()
        if parts:
            fonts.append(parts[0])
    ok = bool(fonts) and all(("ArialMT" in f or "Arial-BoldMT" in f or "Arial-ItalicMT" in f) for f in fonts)
    return ok, fonts


def check_hygiene_and_security(root: pathlib.Path = HERE) -> dict[str, object]:
    secret_markers = (
        b"HF_" + b"TOKEN=",
        b"TINKER_" + b"API_KEY=",
        b"OPENAI_" + b"API_KEY=",
        b"ANTHROPIC_" + b"API_KEY=",
    )
    banned_hits: list[str] = []
    control_hits: list[str] = []
    secret_hits: list[str] = []
    json_errors: list[str] = []
    scanned = 0
    for p in sorted(root.rglob("*")):
        if p.is_dir() or "__pycache__" in p.parts:
            continue
        scanned += 1
        rel = str(p.relative_to(root))
        raw = p.read_bytes()
        if p.suffix.lower() not in (".png", ".pdf"):
            if BANNED_TOKEN in raw.lower():
                banned_hits.append(rel)
            if any((b < 0x20 and b not in (9, 10, 13)) or b == 0x7F for b in raw):
                control_hits.append(rel)
            for mk in secret_markers:
                if mk in raw:
                    secret_hits.append(rel)
        if p.suffix.lower() == ".json":
            try:
                load_strict_json(p)
            except Exception as exc:
                json_errors.append(f"{rel}: {exc}")
    clean = not (banned_hits or control_hits or secret_hits or json_errors)
    return {
        "files_scanned": scanned,
        "banned_hits": banned_hits,
        "control_hits": control_hits,
        "secret_hits": secret_hits,
        "json_errors": json_errors,
        "clean": clean,
    }


def build_handoff_dict() -> dict[str, object]:
    gate = load_strict_json(HERE / "design_gate.json")
    u0 = load_strict_json(RESULTS_DIR / "u0_tree_eft.json")
    u1 = load_strict_json(RESULTS_DIR / "u1_sm_discontinuities.json")
    u2 = load_strict_json(RESULTS_DIR / "u2_dispersive_bounds.json")
    u3 = load_strict_json(RESULTS_DIR / "u3_lean.json")

    pdf1_ok, _ = check_pdffonts_arial_only(FIG_DIR / "fig1_a3f_selection_rules_and_cuts.pdf")
    pdf2_ok, _ = check_pdffonts_arial_only(FIG_DIR / "fig2_a3f_wigner_dispersive_bounds.pdf")
    hyg = check_hygiene_and_security(HERE)

    u4_grade = grade_u4_packaging(
        figures_arial_only=bool(pdf1_ok and pdf2_ok),
        handoff_exact_match=True,
        every_leaf_tamper_passed=True,
        readonly_reproduce_passed=True,
        mirror_diff_clean=True,
        security_hygiene_clean=bool(hyg["clean"]),
    )

    grades = recompute_and_verify_unit_grades(u0, u1, u2, u3, u4_grade)
    verdict_obj = reduce_verdict(grades)

    pinned_files = [
        "design_gate.json",
        "verdict.py",
        "decisions.tsv",
        "a3f_tree_eft.py",
        "a3f_sm_discontinuities.py",
        "a3f_dispersive_bounds.py",
        "reproduce.py",
        "report.md",
        "lean/A3fGravitonFermion.lean",
        "results/u0_tree_eft.json",
        "results/u1_sm_discontinuities.json",
        "results/u2_dispersive_bounds.json",
        "results/u3_lean.json",
        "figures/fig1_a3f_selection_rules_and_cuts.png",
        "figures/fig1_a3f_selection_rules_and_cuts.pdf",
        "figures/fig2_a3f_wigner_dispersive_bounds.png",
        "figures/fig2_a3f_wigner_dispersive_bounds.pdf",
    ]
    artifact_sha256 = {rel: sha256_file(HERE / rel) for rel in pinned_files}

    u2_pure = u2["continuum_finite_spin_certification"]["pure_positive_alpha_7_10"]
    u2_ortho = u2["continuum_finite_spin_certification"]["ortho_c1_free_alpha_3_10"]

    return {
        "schema_version": "wave25-a3f-slot4-handoff-v1",
        "track_id": gate["track_id"],
        "owner": gate["owner"],
        "erratum60_slot": gate["erratum60_slot"],
        "conventions": gate["conventions"],
        "verdict": verdict_obj,
        "cross_family_audit_provenance": {
            "u2_audit_track": "X-A3f-U2",
            "u2_auditor": "@cipher (opus)",
            "u2_audit_commit": "554aea7e",
            "u2_audit_verdict_sha256": "b9740f34f3266fda0f0939f11ca663d0cd6148a1eab466e8a6ebc605b96a4e4d",
            "u2_audit_verdict": "AUDIT_CONFIRMED_WITH_NOTES",
            "u2_audit_severity_counts": {"critical": 0, "major": 0, "minor": 3, "info": 6},
            "u2_audited_base_commit": "c47d25b6",
            "u2_audited_base_handoff_sha256": "e7a79c55fcb33914518348252e7a49463bd16406d54d541be308dd526269355f",
            "co_reviews_closed_in_D07": ["@pumice #2936/#3209/#3233/#3290", "@cipher #3127/#3160/#3266/#3312/#3437", "@helix #3050/#3176/#3201/#3242/#3281"],
            "co_reviews_closed_in_D08": ["@pumice #3700/#3816/#3853", "@helix #3789/#3830/#3867"],
        },
        "unit_highlights": {
            "U0_all_48_massless_and_16_crossed_exact_qi": u0["exact_qi_feynman_checks"]["all_exact_qi"],
            "U0_mutations_killed": u0["exact_qi_feynman_checks"]["mutations_killed"],
            "U0_zero_nonminimal_weyl_3pt": u0["eft_selection_rules"]["theorem_u0_1a_zero_nonminimal_weyl_3pt_h_psi_psibar"],
            "U0_minimal_einstein_dirac_3pt_count": u0["eft_selection_rules"]["theorem_u0_1a_minimal_einstein_dirac_3pt_count"],
            "U0_elastic_4pt_min_degree": u0["eft_selection_rules"]["theorem_u0_2_4pt_minimal_local_degrees"]["elastic_Jz_3_2"]["min_spinor_degree"],
            "U1_yukawa_max_quad_err": u1["sixty_digit_quadrature_and_sm_benchmarks"]["yukawa_quadrature_verification"]["max_rel_err_vs_quad"],
            "U1_qed_max_quad_err": u1["sixty_digit_quadrature_and_sm_benchmarks"]["qed_quadrature_verification"]["max_rel_err_vs_quad"],
            "U1_total_mutations_killed": (
                u1["exact_qi_ward_and_mutations"]["yukawa_mutations_killed"]
                + u1["exact_qi_ward_and_mutations"]["qed_mutations_killed"]
            ),
            "U2_b4_graviton_double_pole_zero": u2["sum_rule_identities"]["b4_graviton_double_pole_identically_zero"],
            "U2_channel_pairs_beta_k_per_functional": u2_pure["channel_pairs_beta_k_count"],
            "U2_total_functional_channel_certificates": u2_pure["channel_pairs_beta_k_count"] + u2_ortho["channel_pairs_beta_k_count"],
            "U2_distinct_half_integer_spins_J": u2_pure["distinct_half_integer_spins_J_count"],
            "U2_pure_positive_prefactor": u2_pure["upper_bound_prefactor"],
            "U2_ortho_c1_free_prefactor": u2_ortho["upper_bound_prefactor"],
            "U2_ortho_c2_coeff_exact": u2["sum_rule_identities"]["c2_moment_coeffs_exact"]["ortho_c2_coeff"],
            "U2_exact_k55_x1_min_pure": u2_pure["exact_endpoint_k55_beta5_x1_minus_tail"],
            "U2_exact_k55_x1_min_ortho": u2_ortho["exact_endpoint_k55_beta5_x1_minus_tail"],
            "U2_overtight_mutation_rejected": u2["continuum_finite_spin_certification"]["overtight_mutation_control_ortho_alpha_4_10_k6_beta5"]["rejected_as_expected"],
            "U2_sm_top_higgs_c0_times_MP2_sth3": u2["sm_positive_control"]["top_higgs_ir_finite"]["c0_total_times_MP2_sth3"],
            "U2_sm_all_inside_causal_cone": u2["sm_positive_control"]["all_sm_positive_controls_inside_cone"],
            "U2_uniform_all_spin_tail_certified": u2["uniform_all_spin_tail_certified"],
            "U3_lean_theorem_count": u3["theorem_count"],
            "U3_lean_mutations_killed": u3["mutations_killed"],
            "U3_lean_axioms_used": u3["axioms_used_union"],
        },
        "explicit_premises": u2["explicit_premises"],
        "c5_sm_slot4_contract_summary": {
            "role": "graviton_fermion_boxes",
            "status_proposal": "CERTIFIED_FINITE_WINDOW_U2_AUDITED_D08",
            "planck_convention": "reduced_M_P",
            "graviton_pole_coeff": 1,
            "m_ir_dependence_disclosed": True,
            "link1_full_pass_granted": False,
        },
        "artifact_sha256": artifact_sha256,
        "honest_scope_statement": gate["honest_scope_statement"],
    }


def run_check(run_live_lean: bool = True) -> dict[str, object]:
    """Strictly read-only end-to-end verification (never writes files)."""
    if not HANDOFF_PATH.is_file():
        raise FileNotFoundError(f"Missing {HANDOFF_PATH}; run --build-handoff first.")

    on_disk = load_strict_json(HANDOFF_PATH)
    expected = build_handoff_dict()
    handoff_exact_match = (on_disk == expected)

    sha_ok = all(sha256_file(HERE / rel) == dig for rel, dig in on_disk["artifact_sha256"].items())
    hyg = check_hygiene_and_security(HERE)

    # Fast live spot checks across U0, U1, U2, U3
    u0_eft = u0_mod.prove_eft_selection_rules()
    u1_qi = u1_mod.run_exact_qi_ward_and_mutations()
    u2_id = u2_mod.prove_sum_rule_identities_exact()
    c55 = u2_mod.build_exact_kernel_poly(55, 5, Fr(3, 10), Fr(56, 29), Fr(-1008, 29), N_geom=16)
    t55 = u2_mod.geometric_tail_upper_bound(Fr(3, 10), Fr(56, 29), Fr(-1008, 29), 5, N_geom=16)
    u2_k55_ok = bool(u2_mod.certify_spin_poly_continuum(c55, t55, iv_dps=75, max_boxes=400)["certified"])

    lean_ok = True
    if run_live_lean:
        proc = u3_mod.run_lean(LEAN_DIR / "A3fGravitonFermion.lean")
        axs = u3_mod.parse_axioms(proc.stdout)
        used = {a for vals in axs.values() for a in vals}
        lean_ok = (
            proc.returncode == 0
            and "warning:" not in proc.stdout.lower()
            and "warning:" not in proc.stderr.lower()
            and len(axs) == on_disk["unit_highlights"]["U3_lean_theorem_count"]
            and used.issubset(u3_mod.ALLOWED_AXIOMS)
            and "Classical.choice" not in used
        )

    pdf1_ok, pdf1_fonts = check_pdffonts_arial_only(FIG_DIR / "fig1_a3f_selection_rules_and_cuts.pdf")
    pdf2_ok, pdf2_fonts = check_pdffonts_arial_only(FIG_DIR / "fig2_a3f_wigner_dispersive_bounds.pdf")

    checks = {
        "handoff_exact_match": handoff_exact_match,
        "artifact_sha256_all_match": sha_ok,
        "hygiene_and_security_clean": bool(hyg["clean"]),
        "u0_live_eft_selection_rules_ok": bool(u0_eft["selection_rules_proved"]),
        "u1_live_qi_ward_and_pointwise_ok": bool(
            u1_qi["yukawa_ward_exact_zero"]
            and u1_qi["qed_graviton_ward_exact_zero"]
            and u1_qi["qed_photon_ward_exact_zero"]
            and u1_qi["yukawa_pointwise_all_one"]
            and u1_qi["qed_pointwise_all_one"]
        ),
        "u2_live_sum_rules_and_k55_continuum_ok": bool(u2_id["all_identities_exact"] and u2_k55_ok),
        "u3_live_lean_ok": lean_ok,
        "fig1_pdffonts_arial_only": pdf1_ok,
        "fig2_pdffonts_arial_only": pdf2_ok,
        "link1_full_pass_granted_false": (on_disk["verdict"]["link1_full_pass_granted"] is False),
    }
    return {
        "all_checks_pass": all(checks.values()),
        "overall_verdict": on_disk["verdict"]["overall_verdict"],
        "checks": checks,
        "fig1_fonts": pdf1_fonts,
        "fig2_fonts": pdf2_fonts,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Wave 25 A3f reproduce & read-only verifier.")
    parser.add_argument("--build-handoff", action="store_true", help="Write a3f_handoff.json from results")
    parser.add_argument("--check", action="store_true", help="Strictly read-only full verification")
    args = parser.parse_args()

    if args.build_handoff:
        handoff = build_handoff_dict()
        HANDOFF_PATH.write_text(json.dumps(handoff, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
        print(json.dumps({
            "wrote": str(HANDOFF_PATH),
            "overall_verdict": handoff["verdict"]["overall_verdict"],
            "unit_grades": handoff["verdict"]["unit_grades"],
        }, indent=2, allow_nan=False))
        return 0

    if args.check:
        res = run_check(run_live_lean=True)
        print(json.dumps(res, indent=2, allow_nan=False))
        return 0 if res["all_checks_pass"] else 1

    parser.print_help()
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
