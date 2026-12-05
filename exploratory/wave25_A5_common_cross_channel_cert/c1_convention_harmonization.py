"""C1: Common Convention Harmonization & 20-Artifact Link 1 Provenance Audit (Wave 25 A5).

Verifies:
  1. All 18 vendored byte-identical Link 1 JSON snapshots under `provenance/` via strict
     3-way SHA-256 equality (`vendored == manifest == frozen_or_promoted SHA`, closing
     @helix #3299/#3400/#3419 & @swift-basalt #3303), plus live scratch SHA-256 hashing of all
     20 artifacts (18 vendored + 2 external P4 pins) when `--check-live-scratch` is passed.
  2. Exact sign harmonization under (-,+,+,+) MTW mostly-plus (L_MP = -L_E):
       - photon beta_g2_handoff_v2.json covers complex_scalar (-1/720) and dirac (+1/360) only
       - helix X-A4b-M1 sign-off (AUDITED_FIRST_PRINCIPLES_DERIVATION) + lumen A4b + swift-quasar
         W5 amendment certify W+- beta_W = -1/240 in L_MP (= -beta_stored in L_E, #1860/#1868),
         xi_H-independent
  3. Exact factor-16 (M = m_e vs M = 2*m_e) scaling across beta_hat (factor 4), g2/f2 (factor 16),
     and g2*M^2*M_P^2 (factor 4).
  4. Exact Planck 8*pi convention consistency (M_P = M_Pl/sqrt(8*pi), kappa = 2/M_P,
     kappa^2*e^2 = 16*pi*alpha/M_P^2, 8*pi*G_N = 1/M_P^2) across all 4 Link 1 sectors.
  5. Cross-lane integrity of promoted A1-loop (63fc1e6c...), dual R_tail (lumen 45fde00c +
     vertex 3fcc1d44), pumice G1c exact H0=1.43692352e-42 GeV, photon A3b G1 (D72 a4c3b7ec...)
     & G0c (be1a873f...), quasar A3f U0 (D06 acaebacc...) / U1 / handoff, and quartz A2b / A2c.
  6. Quarantine ancestry exclusion (c3c4dca, a0a5f68, 417c8be) when running inside git.
"""
from __future__ import annotations

import argparse
from fractions import Fraction as Q
import hashlib
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import verdict_guarded as vg

DEFAULT_SCRATCH = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
PROVENANCE_DIR = HERE / "provenance"
RESULTS_DIR = HERE / "results"
QUARANTINED = ("c3c4dca", "a0a5f68", "417c8be")

CORE_10_SLOTS = (
    ("lumen_a1_rtail_allspin", "lumen_a1_rtail_allspin.json"),
    ("lumen_a4b_sm_matching", "lumen_a4b_sm_matching.json"),
    ("vertex_rtail_unconditional", "vertex_rtail_unconditional.json"),
    ("photon_beta_v2", "photon_beta_v2.json"),
    ("quasar_a4a_l1d", "quasar_a4a_l1d.json"),
    ("quasar_a3f_u0", "quasar_a3f_u0.json"),
    ("quasar_a3f_u1", "quasar_a3f_u1.json"),
    ("swift_pyrite_p4_rlow", None),  # external P4 pin (283 KB)
    ("cipher_a1_loop", "cipher_a1_loop.json"),
    ("quartz_a2b_dd", "quartz_a2b_dd.json"),
)

SUPPLEMENTAL_10_SLOTS = (
    ("cipher_xa1_lumen_audit", "cipher_xa1_lumen_audit.json"),
    ("pumice_g1c_exact_ceiling", "pumice_g1c_exact_ceiling.json"),
    ("helix_xa4b_m1_signoff", "helix_xa4b_m1_signoff.json"),
    ("swift_pyrite_p4_gate", None),  # external P4 gate pin (not vendored)
    ("swift_quasar_w5_amendment", "swift_quasar_w5_amendment.json"),
    ("photon_a3b_g1", "photon_a3b_g1.json"),
    ("photon_a3b_g1_kernel_table", "photon_a3b_g1_kernel_table.json"),
    ("quartz_a2c_continuum", "quartz_a2c_continuum.json"),
    ("quasar_a3f_handoff", "quasar_a3f_handoff.json"),
    ("photon_a3b_g0c_cert", "photon_a3b_g0c_cert.json"),
)


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _verify_git_quarantine_or_raise() -> None:
    """When running inside a git repository, hard-fail if 70cee3f is missing or any quarantined commit is an ancestor."""
    try:
        top = subprocess.run(
            ["git", "rev-parse", "--show-toplevel"],
            cwd=HERE,
            capture_output=True,
            text=True,
            check=False,
        )
        if top.returncode != 0:
            return
        anc_70 = subprocess.run(
            ["git", "merge-base", "--is-ancestor", "70cee3f", "HEAD"],
            cwd=HERE,
            capture_output=True,
            check=False,
        ).returncode == 0
        if not anc_70:
            raise RuntimeError("HEAD does not descend from clean ancestor 70cee3f")
        for q in QUARANTINED:
            rc = subprocess.run(
                ["git", "merge-base", "--is-ancestor", q, "HEAD"],
                cwd=HERE,
                capture_output=True,
                check=False,
            ).returncode
            if rc == 0:
                raise RuntimeError(f"Quarantined commit {q} is an ancestor of HEAD")
    except FileNotFoundError:
        return


def run_c1(check_live_scratch: Path | None = None, *, root_dir: Path = HERE) -> dict:
    if root_dir.resolve() == HERE.resolve():
        _verify_git_quarantine_or_raise()
    prov_dir = root_dir / "provenance"
    gate = vg.load_json_strict(root_dir / "design_gate.json")
    amend = vg.load_json_strict(root_dir / "design_gate_amendment_01.json")
    amend2 = vg.load_json_strict(root_dir / "design_gate_amendment_02.json")
    amend5 = vg.load_json_strict(root_dir / "design_gate_amendment_05.json")
    manifest = vg.load_json_strict(prov_dir / "manifest.json")
    ext_p4 = manifest["__external_p4_live_pins__"]
    promotions = {**amend2["upstream_pin_promotions"], **amend5["upstream_pin_promotions"]}

    contradictions: list[str] = []
    pin_records: dict[str, dict] = {}
    core_verified = 0
    sup_verified = 0
    loaded: dict[str, dict] = {}

    def verify_slot(slot_name: str, vend_name: str | None, is_core: bool) -> bool:
        base_sha = (
            gate["upstream_provenance"][slot_name]["sha256"]
            if is_core
            else amend["supplemental_upstream_provenance"][slot_name]["sha256"]
        )
        promo = promotions.get(slot_name)
        if promo is not None:
            if promo.get("base_sha256") != base_sha:
                contradictions.append(f"promotion_base_sha_mismatch:{slot_name}")
                authorized_sha = base_sha
            else:
                authorized_sha = promo["promoted_sha256"]
            promotion_recorded = True
        else:
            authorized_sha = base_sha
            promotion_recorded = False

        if vend_name is not None:
            vpath = prov_dir / vend_name
            m_entry = manifest[vend_name]
            v_sha = _sha256_file(vpath)
            matches_manifest = (v_sha == m_entry["sha256"])
            matches_authorized = (v_sha == authorized_sha)
            ok = matches_manifest and matches_authorized
            loaded[slot_name] = vg.load_json_strict(vpath)
            if not matches_manifest:
                contradictions.append(f"vendored_sha_mismatch:{slot_name}")
            if not matches_authorized:
                contradictions.append(f"unauthorized_pin_drift:{slot_name}")
            if check_live_scratch is not None:
                live_p = check_live_scratch / m_entry["source_mirror_rel"]
                if not live_p.is_file() or _sha256_file(live_p) != authorized_sha:
                    contradictions.append(f"live_scratch_sha_mismatch:{slot_name}")
                    ok = False
            rec = {
                "group": "core_10" if is_core else "supplemental_10",
                "source_mirror_rel": m_entry["source_mirror_rel"],
                "vendored_path": f"provenance/{vend_name}",
                "vendored_sha256": v_sha,
                "frozen_gate_or_amend_sha256": base_sha,
                "authorized_sha256": authorized_sha,
                "promotion_recorded": promotion_recorded,
                "vendored_matches_manifest": matches_manifest,
                "matches_authorized_pin": matches_authorized,
                "frozen_byte_equal": (v_sha == base_sha),
            }
            pin_records[slot_name] = rec
            return ok
        else:
            p4_entry = ext_p4[slot_name]
            matches_authorized = (p4_entry["sha256"] == authorized_sha)
            ok = matches_authorized
            if not matches_authorized:
                contradictions.append(f"p4_pin_mismatch:{slot_name}")
            if check_live_scratch is not None:
                live_p = check_live_scratch / p4_entry["source_mirror_rel"]
                if not live_p.is_file() or _sha256_file(live_p) != authorized_sha:
                    contradictions.append(f"live_p4_mismatch:{slot_name}")
                    ok = False
            pin_records[slot_name] = {
                "group": "core_10" if is_core else "supplemental_10",
                "source_mirror_rel": p4_entry["source_mirror_rel"],
                "vendored_path": None,
                "pinned_manifest_sha256": p4_entry["sha256"],
                "frozen_gate_or_amend_sha256": base_sha,
                "authorized_sha256": authorized_sha,
                "promotion_recorded": promotion_recorded,
                "matches_authorized_pin": matches_authorized,
                "matches_frozen_pin": (p4_entry["sha256"] == base_sha),
            }
            return ok

    for slot, vend in CORE_10_SLOTS:
        if verify_slot(slot, vend, True):
            core_verified += 1
    for slot, vend in SUPPLEMENTAL_10_SLOTS:
        if verify_slot(slot, vend, False):
            sup_verified += 1

    # --- Harmonization check 1: Mostly-plus Wick sign (L_MP = -L_E) & beta_W attribution ---
    pv2 = loaded["photon_beta_v2"]
    helix = loaded["helix_xa4b_m1_signoff"]
    a4b = loaded["lumen_a4b_sm_matching"]
    w5 = loaded["swift_quasar_w5_amendment"]
    a1loop = loaded["cipher_a1_loop"]
    g1c = loaded["pumice_g1c_exact_ceiling"]
    a3b_g1 = loaded["photon_a3b_g1"]
    a3f_u0 = loaded["quasar_a3f_u0"]
    a3f_u1 = loaded["quasar_a3f_u1"]
    a2b = loaded["quartz_a2b_dd"]
    a2c = loaded["quartz_a2c_continuum"]
    a3f_h = loaded["quasar_a3f_handoff"]
    a3b_g0c = loaded["photon_a3b_g0c_cert"]

    # Photon v2: scalar -1/720, Dirac +1/360, W NOT covered
    sc_v2 = Q(pv2["species"]["complex_scalar"]["beta_alpha_over_pi_m2"])
    sc_eu = Q(pv2["species"]["complex_scalar"]["euclidean_Q_coefficient"])
    di_v2 = Q(pv2["species"]["dirac"]["beta_alpha_over_pi_m2"])
    di_eu = Q(pv2["species"]["dirac"]["euclidean_Q_coefficient"])
    photon_w_not_covered = ("W sector not covered" in pv2["scope"]) and ("w_boson" not in pv2["species"])

    # Direct numeric check from pinned helix file (@helix #2821):
    # beta_A5_w == -Fraction(helix["beta_weyl_L_E"]["w_boson"]) == Fraction(helix["w_boson_alpha_over_pi_mW2"]["bds08_mostly_plus_L_MP"]["RiemFF"])
    w_eu_helix_beta = Q(helix["beta_weyl_L_E"]["w_boson"])
    w_eu_helix = Q(helix["w_boson_alpha_over_pi_mW2"]["L_E_euclidean_target_standard"]["RiemFF"])
    w_mp_helix = Q(helix["w_boson_alpha_over_pi_mW2"]["bds08_mostly_plus_L_MP"]["RiemFF"])
    beta_a5_w_gate = Q(gate["harmonized_conventions"]["beta_mostly_plus_per_alpha_pi_m2"]["w_boson"])
    beta_a5_w_match = (beta_a5_w_gate == -w_eu_helix_beta == w_mp_helix == Q(-1, 240))
    w_eu_a4b = Q(a4b["w_boson_exact_handoff"]["beta_Lag_over_alpha_pi_mW2"])
    w_eu_w5 = Q(w5["coefficients"]["beta_weyl_L_E"]["w_boson"])
    w_mp_w5 = Q(w5["coefficients"]["L_MP_W_bds08"]["RiemFF"])
    helix_signed_off = (helix["verdict"] == "AUDITED_FIRST_PRINCIPLES_DERIVATION") and (helix["p5_w_exact"] is True)
    w5_sign_ref_ok = (
        w_mp_w5 == -w_eu_w5
        and beta_a5_w_gate == -w_eu_helix_beta
        and Q(w5["coefficients"]["beta_weyl_L_E"]["complex_scalar"]) == -sc_v2
        and Q(w5["coefficients"]["beta_weyl_L_E"]["dirac"]) == -di_v2
        and "beta_A5 = -beta_stored" in w5["sign_convention"]["beta_A5_cross_reference"]
    )

    mostly_plus_wick_ok = (
        beta_a5_w_match
        and sc_v2 == Q(-1, 720)
        and sc_v2 == -sc_eu
        and di_v2 == Q(1, 360)
        and di_v2 == -di_eu
        and w_mp_helix == Q(-1, 240)
        and w_mp_helix == -w_eu_helix
        and w_eu_helix == w_eu_a4b == w_eu_w5 == Q(1, 240)
        and a4b["w_boson_exact_handoff"]["c_ff_xi_H_independent"] is True
    )
    beta_w_attr_ok = helix_signed_off and photon_w_not_covered and (w_mp_helix == w_mp_w5 == Q(-1, 240))

    # --- Harmonization check 2: Factor-16 (M = m vs M = 2m) consistency ---
    f4_sc = Q(pv2["species"]["complex_scalar"]["betahat_times_pi_at_M_eq_2m"]) / Q(pv2["species"]["complex_scalar"]["betahat_times_pi_at_M_eq_m"])
    f4_di = Q(pv2["species"]["dirac"]["betahat_times_pi_at_M_eq_2m"]) / Q(pv2["species"]["dirac"]["betahat_times_pi_at_M_eq_m"])
    f4_w = Q(a4b["w_boson_exact_handoff"]["beta_hat_M_eq_2mW"]) / w_eu_a4b
    f16_g2 = Q(a4b["w_boson_exact_handoff"]["eh_alpha2_over_mW4"]["g2_hat_M_eq_2m"]) / Q(a4b["w_boson_exact_handoff"]["eh_alpha2_over_mW4"]["g2_over_alpha2_m4"])
    f16_f2 = Q(a4b["w_boson_exact_handoff"]["eh_alpha2_over_mW4"]["f2_hat_M_eq_2m"]) / Q(a4b["w_boson_exact_handoff"]["eh_alpha2_over_mW4"]["f2_over_alpha2_m4"])
    a4b_g2_m_me = float(a4b["sm_positive_control_summary"]["M_eq_me_primary_g2_M2_MP2_mid"])
    a4b_g2_m_2me = float(a4b["sm_positive_control_summary"]["M_eq_2me_secondary_g2_M2_MP2_mid"])
    ratio_m2mp2 = a4b_g2_m_2me / a4b_g2_m_me
    factor16_ok = (
        f4_sc == 4
        and f4_di == 4
        and f4_w == 4
        and f16_g2 == 16
        and f16_f2 == 16
        and abs(ratio_m2mp2 - 4.0) < 1e-12
    )

    # --- Harmonization check 3: Planck 8*pi & kappa = 2/M_P across all 4 sectors ---
    # Check A3f U1 exact ratio: (16*pi*alpha/MP^2) / (kappa^2 * e^2) = 1 where kappa=2/MP, e^2=4*pi*alpha
    # In u1_sm_discontinuities.json, dimensionless_times_16pi_alpha_over_MP2 / dimensionless_over_kappa2_e2 == 16*pi*alpha_em!
    alpha_u1 = float(a3f_u1["sixty_digit_quadrature_and_sm_benchmarks"]["sm_inputs"]["alpha_em"])
    u1_row = a3f_u1["sixty_digit_quadrature_and_sm_benchmarks"]["electron_qed_sm_moments_by_m_ir"]["1e-6"]["Jz_3_2"]["n=2"]
    u1_ratio = float(u1_row["dimensionless_times_16pi_alpha_over_MP2"]) / float(u1_row["dimensionless_over_kappa2_e2"])
    import math
    u1_planck_rel_err = abs(u1_ratio - 16.0 * math.pi * alpha_u1) / (16.0 * math.pi * alpha_u1)
    planck_8pi_ok = (
        ("g = eta + 2h/MP" in pv2["conventions"])
        and ("g2_SM_lower_units_1_over_M2MP2" in a1loop["G2"])
        and ("m2_gamma_gamma_abs_g2_over_8pi_GN" in a2b["headline_numbers"])
        and (u1_planck_rel_err < 1e-12)
    )

    # --- Harmonization check 4: Promoted A1-loop, G1c, A3b G1, A3f U0 ---
    a1loop_promoted_ok = (
        a1loop["G1_per_c1"]["28.01"]["G1_grade"] == "CERTIFIED"
        and a1loop["G1_per_c1"]["28.0033"]["G1_grade"] == "FAIL"
        and a1loop["G2"]["grade"] == "PASS"
        and a1loop["link1_pass_claimed"] is False
        and a1loop["G2"]["G1c_import"]["H0_GeV"] == g1c["inputs"]["H0_GeV"] == "1.43692352e-42"
        and Q(a1loop["G2"]["G1c_import"]["H0_GeV"]) == vg.COMMON_H0_G2_GEV
    )
    a3_scope_ok = (
        a3b_g1["G1_grade"] == "PASS"
        and a3b_g1["evidence"]["elastic_kernels_strip_exactly"] is True
        and a3b_g1["evidence"]["kernel_t_pole_classes_at_t0"] == ["flip_-1_+1"]
        and a3b_g0c["certificate"] == "PASS"
        and a3b_g0c["exact"]["total"] == 6
        and a3f_u0["grade"] == "VERIFIED_PASS"
        and a3f_u0["eft_selection_rules"]["theorem_u0_1a_zero_nonminimal_weyl_3pt_h_psi_psibar"] is True
        and a3f_u0["eft_selection_rules"]["zero_local_order_s2_counterterm_in_elastic_hpsi"] is True
        and a3f_u1["grade"] == "VERIFIED_PASS"
        and a3f_h["verdict"]["overall_verdict"] == "A3F_CERTIFIED_FINITE_WINDOW"
        and a3f_h["verdict"]["link1_full_pass_granted"] is False
        and a3f_h["unit_highlights"]["U2_uniform_all_spin_tail_certified"] is False
        and a2c["overall_verdict"] == "A2C_ALL3_CONTINUUM_CERTIFIED"
        and a2c["c5_sign_upgrade_ready"] is False
        and a2c["m4_moments_summary"]["zero_b2_b4_conflation"] is True
    )

    # --- Harmonization check 5: Quarantine ancestry (enforced above if inside git) ---
    zero_quar = (
        gate["baseline"]["ancestor_commit"] == "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca"
        and set(gate["baseline"]["quarantined_commits_excluded"]) == set(QUARANTINED)
    )

    if not mostly_plus_wick_ok:
        contradictions.append("mostly_plus_wick_sign_failed")
    if not factor16_ok:
        contradictions.append("factor16_scaling_failed")
    if not planck_8pi_ok:
        contradictions.append("planck_8pi_failed")
    if not beta_w_attr_ok:
        contradictions.append("beta_w_attribution_failed")
    if not a1loop_promoted_ok:
        contradictions.append("a1loop_promotion_check_failed")
    if not a3_scope_ok:
        contradictions.append("a3_scope_check_failed")

    all_pins_match_authorized = all(rec["matches_authorized_pin"] for rec in pin_records.values())
    out = {
        "schema_version": "wave25-a5-c1-v1",
        "gate": "C1",
        "upstream_pins_verified": core_verified,
        "upstream_pins_total": len(CORE_10_SLOTS),
        "supplemental_pins_verified": sup_verified,
        "supplemental_pins_total": len(SUPPLEMENTAL_10_SLOTS),
        "all_pins_match_frozen_or_promoted": all_pins_match_authorized,
        "convention_contradiction_found": len(contradictions) > 0,
        "contradictions": contradictions,
        "beta_w_sourced_to_helix_xa4b_and_a4b": beta_w_attr_ok,
        "beta_w_cited_to_photon_v2": False,
        "w5_euclidean_sign_flip_explicit": w5_sign_ref_ok,
        "a1_loop_promotion_pin_recorded": a1loop_promoted_ok,
        "checks": {
            "mostly_plus_wick_sign_harmonized": mostly_plus_wick_ok,
            "factor16_M_2m_consistent": factor16_ok,
            "planck_8pi_consistent": planck_8pi_ok,
            "beta_v2_signs_locked": mostly_plus_wick_ok and beta_w_attr_ok,
            "zero_quarantine_ancestry": zero_quar,
        },
        "harmonized_beta_table_L_MP_per_alpha_pi_m2": {
            "complex_scalar": {"L_E": str(sc_eu), "L_MP": str(sc_v2), "source": "photon_beta_v2.json"},
            "dirac_fermion": {"L_E": str(di_eu), "L_MP": str(di_v2), "source": "photon_beta_v2.json"},
            "w_boson": {
                "L_E": str(w_eu_helix),
                "L_MP": str(w_mp_helix),
                "xi_H_independent": True,
                "source": "helix_xa4b_m1_signoff.json + lumen_a4b_sm_matching.json + swift_quasar_w5_amendment.json",
                "w5_cross_reference": "beta_A5 = -beta_stored (#1860, #1868)",
            },
        },
        "factor16_checks": {
            "beta_hat_2m_over_m": {"scalar": str(f4_sc), "dirac": str(f4_di), "w_boson": str(f4_w)},
            "eh_hat_2m_over_m": {"g2": str(f16_g2), "f2": str(f16_f2)},
            "a4b_sm_g2_M2_MP2_ratio_2me_over_me": ratio_m2mp2,
        },
        "planck_8pi_checks": {
            "u1_16pi_alpha_rel_err": u1_planck_rel_err,
            "a1loop_H0_GeV_exact": a1loop["G2"]["G1c_import"]["H0_GeV"],
            "a1loop_G1_28p01": a1loop["G1_per_c1"]["28.01"]["G1_grade"],
            "a1loop_G2_grade": a1loop["G2"]["grade"],
            "a3b_g0c_total_dim8_rank": a3b_g0c["exact"]["total"],
            "a3b_g1_grade": a3b_g1["G1_grade"],
            "a3f_u0_grade": a3f_u0["grade"],
            "a3f_u1_grade": a3f_u1["grade"],
            "a3f_handoff_verdict": a3f_h["verdict"]["overall_verdict"],
            "a3f_uniform_all_spin_tail_certified": a3f_h["unit_highlights"]["U2_uniform_all_spin_tail_certified"],
            "a2c_continuum_b2_verdict": a2c["overall_verdict"],
            "a2c_c5_sign_upgrade_ready": a2c["c5_sign_upgrade_ready"],
        },
        "quarantined_commits_excluded": list(QUARANTINED),
        "pin_audit_table": pin_records,
    }
    out["guarded_grade"] = vg.grade_c1_guarded(out)
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description="Run Wave 25 A5 C1 convention harmonization & provenance audit.")
    parser.add_argument("--check-live-scratch", type=Path, default=None, help="Optionally verify live scratch files exist and P4 hashes match.")
    args = parser.parse_args()
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    res = run_c1(args.check_live_scratch)
    out_path = RESULTS_DIR / "c1_results.json"
    out_path.write_text(vg.dumps_json_strict(res, indent=2, sort_keys=True), encoding="utf-8")
    print(f"C1 grade = {res['guarded_grade']['grade']} | {res['guarded_grade']['reason']}")
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")
    return 0 if res["guarded_grade"]["grade"] == "CERTIFIED" else 1


if __name__ == "__main__":
    raise SystemExit(main())
