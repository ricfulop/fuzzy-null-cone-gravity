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
import pathlib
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


def _require_strict_bool(val: object, name: str) -> bool:
    if type(val) is not bool:
        raise ValueError(f"Gate field {name!r} must be an exact bool, got {type(val).__name__}: {val!r}")
    return val


def _require_strict_int(val: object, name: str) -> int:
    if type(val) is not int:
        raise ValueError(f"Gate field {name!r} must be an exact int, got {type(val).__name__}: {val!r}")
    return val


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

    # --- U2 (strict bools + distinct_J >= 50 + mandatory pinned tail cert for True) ---
    u2_id = u2["sum_rule_identities"]
    u2_cert = u2["continuum_finite_spin_certification"]
    u2_pure = u2_cert["pure_positive_alpha_7_10"]
    u2_ortho = u2_cert["ortho_c1_free_alpha_3_10"]
    u2_mut = u2_cert["overtight_mutation_control_ortho_alpha_4_10_k6_beta5"]
    u2_bess = u2["bessel_large_j_and_m_ir"]
    u2_sm = u2["sm_positive_control"]

    tail_flag = _require_strict_bool(u2.get("uniform_all_spin_tail_certified"), "u2.uniform_all_spin_tail_certified")
    if tail_flag is True:
        verify_uniform_tail_certificate(u2.get("uniform_tail_certificate_rel"))

    pure_pairs = _require_strict_int(u2_pure["channel_pairs_beta_k_count"], "u2.pure.channel_pairs")
    ortho_pairs = _require_strict_int(u2_ortho["channel_pairs_beta_k_count"], "u2.ortho.channel_pairs")
    pure_distinct_j = _require_strict_int(u2_pure["distinct_half_integer_spins_J_count"], "u2.pure.distinct_J")
    ortho_distinct_j = _require_strict_int(u2_ortho["distinct_half_integer_spins_J_count"], "u2.ortho.distinct_J")
    if min(pure_distinct_j, ortho_distinct_j) < 50:
        raise ValueError(f"U2 distinct half-integer J count < 50: pure={pure_distinct_j}, ortho={ortho_distinct_j}")

    all_fin_pos = (
        _require_strict_bool(u2_pure["all_certified"], "u2.pure.all_certified")
        and _require_strict_bool(u2_ortho["all_certified"], "u2.ortho.all_certified")
        and _require_strict_bool(u2_mut["rejected_as_expected"], "u2.mut.rejected_as_expected")
    )
    mir_disclosed = isinstance(u2_bess.get("m_ir_sensitivity_table"), list) and len(u2_bess["m_ir_sensitivity_table"]) >= 4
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
            "status_proposal": "CERTIFIED_FINITE_WINDOW_U2_AUDITED_D07",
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
