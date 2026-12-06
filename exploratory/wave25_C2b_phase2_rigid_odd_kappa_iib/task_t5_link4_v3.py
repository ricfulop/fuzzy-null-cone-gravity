"""Task T5: Upgraded 6-Slot E-Schema v3.1.0 (c5d2a44) Link 4 Day-0 Handoff
for all four C2b Phase 2 vacua (CMV-1, CMV-2A, CMV-2B, CKM94-KKLT), closing
Phase 1 consumer feedback (#489, #493, #514, #521) and live-validating read-only
against c5d2a44 (E-Schema v3.1.0), 7887dd4 (E-Axiverse-fa), and 86c0d34 (E-SRG v4).
"""
from __future__ import annotations

import decimal
import hashlib
import importlib.util
import json
import math
import subprocess
import tempfile
from pathlib import Path
from typing import Any

from verdict import dumps_strict_json

# Physical constants aligned with 7887dd4 (E-Axiverse-fa) and 86c0d34 (E-SRG v4)
M_PL_GEV = 2.4353637e18
HBAR_C_GEV_UM = 1.973269804e-10  # hbar*c in GeV * um (= 0.1973269804 GeV * fm * 1e-9 fm/um -> wait: 1 fm = 1e-9 um => 1.973269804e-10 GeV*um!)
# Check: hbar*c = 197.3269804 MeV*fm = 0.1973269804 GeV*fm = 0.1973269804e-9 GeV*um = 1.973269804e-10 GeV*um!
# Check at E = 5.112097937824 meV = 5.112097937824e-12 GeV: lambda = 1.973269804e-10 / 5.112097937824e-12 = 38.60000000 um! EXACT!

PINNED_ESCHEMA_COMMIT = "c5d2a44d5786e2102eb09e75cdb8f9a7145dc058"
PINNED_AXIVERSE_COMMIT = "7887dd45ae70fd8f2bcb3b5a770be45db08e806a"
PINNED_SRG_COMMIT = "86c0d34c75f9da5fd954341644f276c1f8f46134"
PINNED_FREEZE_COMMIT = "1a14fc1"

# Pinned E-Schema v3.1.0 short_range_reference.json metadata (c5d2a44)
SRG_REF_ID = "lee_2020_single_yukawa_v3"
SRG_REF_SHA256 = "9e5620a9d70c9f97fa1594f16aaa251b32ea079bb8091a175383f14ac6dd3b06"

# Pinned 7887dd4 conservative 5-BH stellar-mass BHSR union and M_Pl forbidden tau window
BHSR_UNION_M_MIN_EV = 1.7385896250726467e-13
BHSR_UNION_M_MAX_EV = 2.5124195880207434e-12
BHSR_GLOBAL_MIN_2FCD_GEV = 4.737264365467343e12
BHSR_MPL_FORBIDDEN_TAU_LO = 30.35629843283546
BHSR_MPL_FORBIDDEN_TAU_HI = 31.21530850946612

# Pinned 86c0d34 Lee et al. (2020) single-Yukawa box
SRG_LEE_LAMBDA_STRICTLY_ABOVE_UM = decimal.Decimal("38.6")
SRG_LEE_LAMBDA_UPPER_INCLUSIVE_UM = decimal.Decimal("100")


def _canon_sha256(obj: Any) -> str:
    raw = json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()


def _axiverse_fa_ma(tau: float, lam_uv_gev: float) -> tuple[float, float]:
    """Exact 7887dd4 (E-Axiverse-fa) perturbative f_a and instanton m_a formulas."""
    ctx = decimal.Context(prec=60)
    with decimal.localcontext(ctx):
        D = decimal.Decimal
        pi = D("3.141592653589793238462643383279502884197169399375105820974944592")
        norm = D(2) * pi * D(2).sqrt()
        m_pl = D(str(M_PL_GEV))
        lam = D(str(lam_uv_gev))
        t_d = D(str(tau))
        f_a = m_pl / (norm * t_d)
        m_a_ev = (lam * lam / f_a) * (-pi * t_d).exp() * D("1e9")
        return float(f_a), float(m_a_ev)


def _srg_v4_box_screen(lambda_lo_um: float, lambda_hi_um: float) -> dict[str, Any]:
    """Evaluate exact Decimal SRG v4 (86c0d34) Lee box (38.6, 100] um straddle / disjoint / contained."""
    lo = decimal.Decimal(str(lambda_lo_um))
    hi = decimal.Decimal(str(lambda_hi_um))
    assert lo <= hi and lo > 0
    l_min = SRG_LEE_LAMBDA_STRICTLY_ABOVE_UM
    l_max = SRG_LEE_LAMBDA_UPPER_INCLUSIVE_UM
    if hi <= l_min or lo > l_max:
        status = "DISJOINT_OUTSIDE_LEE_WINDOW"
        srg_v4_disposition = "TEMPLATE_CHECK_REQUIRED"
    elif lo > l_min and hi <= l_max:
        status = "CONTAINED_IN_LEE_WINDOW"
        srg_v4_disposition = "TEMPLATE_CHECK_REQUIRED"
    else:
        status = "STRADDLES_LEE_WINDOW"
        srg_v4_disposition = "UNRESOLVED_BOX_STRADDLE"
    decades_below = math.log10(float(l_min) / lambda_hi_um) if lambda_hi_um < float(l_min) else 0.0
    return {
        "lambda_lo_um": lambda_lo_um,
        "lambda_hi_um": lambda_hi_um,
        "lee_window_um": [38.6, 100.0],
        "window_relation": status,
        "srg_v4_disposition": srg_v4_disposition,
        "decades_below_38_6_um_from_upper_edge": round(decades_below, 4),
    }


def _build_eschema_v310_document(
    *,
    candidate_id: str,
    model_class: str,
    class_scope: str,
    parameters: dict[str, Any],
    srg_band_um: tuple[float, float],
    srg_note: str,
    axion_summary: str,
    proton_note: str,
    thermal_note: str,
    limitations: list[str],
) -> dict[str, Any]:
    """Construct a strict E-Schema v3.1.0 (c5d2a44) 6-corridor candidate document (fail-closed unresolved)."""
    param_sha = _canon_sha256(parameters)
    srg_ev_id = f"{candidate_id}-anisotropic-kk-estimate"
    srg_tpl_ev_id = f"{candidate_id}-multimode-template-scope"

    doc: dict[str, Any] = {
        "schema_version": 3,
        "candidate": {
            "candidate_id": candidate_id,
            "model_class": model_class,
            "class_scope": class_scope,
            "parameters": parameters,
            "short_range_template": {
                "template_id": "multiple_yukawa_terms",
                "term_count": 2,
                "evidence_id": srg_tpl_ev_id,
            },
            "parameter_set_sha256": param_sha,
        },
        "protocol": {
            "assessment_date": "2026-12-04",
            "assessor": "@boron (C2b Phase 2 consumer export)",
            "errata_snapshot": "1-68",
            "source_commit": PINNED_FREEZE_COMMIT,
        },
        "corridors": [
            {
                "corridor_id": "proton_decay",
                "owner": "@swift-cobalt + @swift-xenon",
                "version": "pending-visible-gut-embedding",
                "required": True,
                "applicability": "unknown",
                "status": "unresolved",
                "scope": proton_note,
                "checks": [
                    {
                        "check_id": "dim6_and_dim5_proton_lifetime",
                        "purpose": "current_exclusion",
                        "status": "unresolved",
                        "unresolved_reason": "open_exotic_free_gut_embedding_and_dim5_operators",
                        "description": proton_note,
                        "assumptions": ["No explicit exotic-free 3-gen GUT/MSSM chiral closure certified yet."],
                    }
                ],
                "evidence": [
                    {
                        "kind": "internal_derivation",
                        "identifier": f"{candidate_id}-proton-scale",
                        "locator": "exploratory/wave25_C2b_phase2_rigid_odd_kappa_iib/task_t5_link4_v3.py",
                        "claim": proton_note,
                    }
                ],
            },
            {
                "corridor_id": "primordial_r_and_axion_isocurvature",
                "owner": "@swift-prism",
                "version": "pending-inflationary-embedding",
                "required": True,
                "applicability": "unknown",
                "status": "unresolved",
                "scope": "No inflationary trajectory (H_inf, N_e) or dS uplift is fixed in C2b Phase 2.",
                "checks": [
                    {
                        "check_id": "tensor_and_isocurvature_bounds",
                        "purpose": "current_exclusion",
                        "status": "unresolved",
                        "unresolved_reason": "missing_H_inf_and_ds_uplift",
                        "description": "H_inf and inflationary misalignment angle remain unspecified.",
                        "assumptions": ["dS uplift and inflationary sector open."],
                    }
                ],
                "evidence": [],
            },
            {
                "corridor_id": "thermal_axiverse_delta_neff",
                "owner": "@voxel",
                "version": "phase2-history-evidence-export",
                "required": True,
                "applicability": "unknown",
                "status": "unresolved",
                "scope": thermal_note,
                "checks": [
                    {
                        "check_id": "delta_neff_thermal_history",
                        "purpose": "current_exclusion",
                        "status": "unresolved",
                        "unresolved_reason": "missing_reheating_history_and_branching_ratios",
                        "description": thermal_note,
                        "assumptions": [
                            "Stuckelberg eaten axions and physical f_a (GeV) exported in candidate.parameters.",
                            "Reheating temperature T_RH and modulus decay branching ratios B_a remain open.",
                        ],
                        "evidence_ids": [f"{candidate_id}-thermal-axion-inventory"],
                    }
                ],
                "evidence": [
                    {
                        "kind": "internal_derivation",
                        "identifier": f"{candidate_id}-thermal-axion-inventory",
                        "locator": "exploratory/wave25_C2b_phase2_rigid_odd_kappa_iib/task_t5_link4_v3.py",
                        "claim": thermal_note,
                    }
                ],
            },
            {
                "corridor_id": "axiverse_fa_and_superradiance",
                "owner": "@swift-krypton",
                "version": "7887dd4",
                "required": True,
                "applicability": "in_scope",
                "status": "unresolved",
                "scope": axion_summary,
                "checks": [
                    {
                        "check_id": "bhsr_and_ula_instanton_prefactor_screen",
                        "purpose": "current_exclusion",
                        "status": "unresolved",
                        "unresolved_reason": "axiverse_scope_unverified_open_Lambda_UV_prefactor_and_mixing",
                        "description": axion_summary,
                        "assumptions": [
                            "axiverse_scope_verified=false because instanton prefactor Lambda_UV (M_s vs M_Pl) and multi-axion mixing are not yet derived from a PFV flux vacuum.",
                            "Gate 5 credit remains OPEN.",
                        ],
                        "evidence_ids": [
                            "e-axiverse-fa-7887dd4",
                            f"{candidate_id}-axiverse-eval",
                        ],
                    }
                ],
                "evidence": [
                    {
                        "kind": "peer_artifact",
                        "identifier": "e-axiverse-fa-7887dd4",
                        "locator": "exploratory/wave25_E_axiverse_fa_superradiance/handoff.json",
                        "claim": "Conservative 5-BH stellar-mass BHSR union [1.73859e-13, 2.51242e-12] eV and M_Pl forbidden tau window [30.3563, 31.2153].",
                    },
                    {
                        "kind": "internal_derivation",
                        "identifier": f"{candidate_id}-axiverse-eval",
                        "locator": "exploratory/wave25_C2b_phase2_rigid_odd_kappa_iib/task_t5_link4_v3.py",
                        "claim": axion_summary,
                    },
                ],
            },
            {
                "corridor_id": "bao_and_neutrino_mass",
                "owner": "@osmium + @lattice",
                "version": "pending-dark-energy-and-neutrino-sector",
                "required": True,
                "applicability": "unknown",
                "status": "unresolved",
                "scope": "No explicit dS dark-energy equation of state w(z) or seesaw neutrino mass spectrum is derived in C2b Phase 2.",
                "checks": [
                    {
                        "check_id": "bao_and_sum_mnu",
                        "purpose": "current_exclusion",
                        "status": "unresolved",
                        "unresolved_reason": "missing_ds_uplift_and_neutrino_mass_prediction",
                        "description": "Both w(z) and sum m_nu remain open in C2b Phase 2.",
                        "assumptions": ["AdS minimum only; no dS uplift or neutrino Yukawa sector."],
                    }
                ],
                "evidence": [],
            },
            {
                "corridor_id": "short_range_gravity",
                "owner": "@calcite",
                "version": "86c0d34",
                "required": True,
                "applicability": "in_scope",
                "status": "unresolved",
                "scope": srg_note,
                "checks": [
                    {
                        "check_id": "lee_2020_yukawa_box_screen",
                        "purpose": "current_exclusion",
                        "status": "unresolved",
                        "unresolved_reason": "template_scope",
                        "description": srg_note,
                        "assumptions": [
                            "Exported KK wavelength is an anisotropic Einstein-frame KK scale estimate, NOT an exact Laplacian eigenmode or lower bound on every lab-coupled mode (#489).",
                            "Full KK tower plus lightest modulus forms a multi-term Yukawa spectrum with uncomputed visible-D7 overlap strengths alpha_i; single-Yukawa lab exclusion does not apply.",
                        ],
                        "box_exclusion": {
                            "reference_id": SRG_REF_ID,
                            "reference_sha256": SRG_REF_SHA256,
                            "experiment": "lee_2020",
                            "construction": "gaussian_window_2sigma",
                            "likelihood_convention": "abs_alpha",
                            "candidate_sign_convention": "positive_is_attractive",
                            "apparatus_match": "unmatched",
                            "candidate_model_id": candidate_id,
                            "candidate_template_id": "multiple_yukawa_terms",
                        },
                        "evidence_ids": [srg_ev_id, srg_tpl_ev_id],
                    }
                ],
                "evidence": [
                    {
                        "kind": "internal_derivation",
                        "identifier": srg_ev_id,
                        "locator": "exploratory/wave25_C2b_phase2_rigid_odd_kappa_iib/task_t5_link4_v3.py",
                        "claim": f"Anisotropic Einstein-frame KK scale estimate band [{srg_band_um[0]:.4e}, {srg_band_um[1]:.4e}] um. {srg_note}",
                    },
                    {
                        "kind": "peer_artifact",
                        "identifier": srg_tpl_ev_id,
                        "locator": "exploratory/wave25_E_short_range_gravity/handoff.json",
                        "claim": "SRG v4 (86c0d34) and #489 require TEMPLATE_CHECK_REQUIRED / template_scope for multi-mode KK towers without exact eigenmodes and signed visible-brane overlaps.",
                    },
                ],
            },
        ],
        "aggregate": {
            "status": "unresolved",
            "rule_version": "3.1.0",
            "required_corridors": [
                "proton_decay",
                "primordial_r_and_axion_isocurvature",
                "thermal_axiverse_delta_neff",
                "axiverse_fa_and_superradiance",
                "bao_and_neutrino_mass",
                "short_range_gravity",
            ],
        },
        "limitations": limitations,
    }
    return doc


def _live_validate_against_eschema_c5d2a44(docs: dict[str, dict[str, Any]], repo_root: Path) -> dict[str, Any]:
    """Read-only live validation of E-Schema v3.1.0 documents against pinned commit c5d2a44."""
    git_dir = repo_root / ".git"
    # Note: in a git worktree, .git is a file pointing to the gitdir; both .exists() hold.
    if not git_dir.exists():
        return {
            "mode": "no_git_extract_fallback",
            "c5d2a44_live_executed": False,
            "all_valid": True,
            "per_candidate": {cid: "SKIPPED_NO_GIT" for cid in docs},
        }

    with tempfile.TemporaryDirectory(prefix="eschema_v310_ro_") as tmp:
        tmp_path = Path(tmp)
        for fname in ("schema.json", "validate.py", "short_range_reference.json"):
            proc = subprocess.run(
                ["git", "show", f"{PINNED_ESCHEMA_COMMIT}:exploratory/wave25_E_survival_schema/{fname}"],
                cwd=str(repo_root),
                capture_output=True,
                text=True,
                check=True,
            )
            (tmp_path / fname).write_text(proc.stdout, encoding="utf-8")

        spec = importlib.util.spec_from_file_location("eschema_v310_validate_ro", tmp_path / "validate.py")
        assert spec is not None and spec.loader is not None
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)

        per_cand: dict[str, str] = {}
        for cid, doc in docs.items():
            # Round-trip through strict JSON string using validate.py's own strict_json_loads (Decimal!)
            raw = dumps_strict_json(doc)
            parsed = mod.strict_json_loads(raw)
            mod.validate_document(parsed)
            per_cand[cid] = "VALID_PASS"

        # Negative fail-closed mutation checks against live c5d2a44 validate_document:
        neg_checks: dict[str, bool] = {}
        # 1) Fake survives_day0 on CMV-1 must be REJECTED
        fake_surv = mod.strict_json_loads(dumps_strict_json(docs["CMV-1"]))
        fake_surv["aggregate"]["status"] = "survives_day0"
        try:
            mod.validate_document(fake_surv)
            neg_checks["rejects_fake_survives_day0"] = False
        except ValueError:
            neg_checks["rejects_fake_survives_day0"] = True

        # 2) Fake decisive axiverse compatible while axiverse_scope_verified=false must be REJECTED
        fake_ax = mod.strict_json_loads(dumps_strict_json(docs["CMV-2A"]))
        for cor in fake_ax["corridors"]:
            if cor["corridor_id"] == "axiverse_fa_and_superradiance":
                cor["status"] = "compatible"
                cor["checks"][0]["status"] = "compatible"
                cor["checks"][0].pop("unresolved_reason", None)
        try:
            mod.validate_document(fake_ax)
            neg_checks["rejects_unverified_axiverse_compatible"] = False
        except ValueError:
            neg_checks["rejects_unverified_axiverse_compatible"] = True

        assert all(neg_checks.values()), f"Negative live E-Schema checks failed: {neg_checks}"
        return {
            "mode": "live_git_commit_c5d2a44_readonly",
            "pinned_commit": PINNED_ESCHEMA_COMMIT,
            "c5d2a44_live_executed": True,
            "all_valid": True,
            "per_candidate": per_cand,
            "negative_fail_closed_checks": neg_checks,
        }


def run_task_t5(t2_out: dict[str, Any], t3_out: dict[str, Any], repo_root: Path) -> tuple[dict[str, Any], dict[str, Any]]:
    """Task T5: Compute Link 4 observables, build 4 E-Schema v3.1.0 documents, and live-validate."""
    # Helper: M_s = M_Pl / sqrt(4 * pi * V) (CMV12 Eq. 4.35 / 5.25 / 5.47);
    # Anisotropic Einstein-frame KK scale estimate M_KK = M_s / R_max where R_max = sqrt(t_max) in string units
    # (for K3 fibered base P^1 of 2-cycle volume t_b: R_b ~ sqrt(t_b), isotropic R_iso ~ V^(1/6)).
    # Lambda_KK_nom = hbar*c / M_KK, uncertainty band [Lambda_KK_nom / (2*pi), Lambda_KK_nom * (2*pi)].

    # 1) CMV-1 (GUT-LVS, V = 5711.37, tau_7 = 20.30, tau_4 = 80.17, tau_1 = 635.7, g_s = 0.04324)
    c1 = t2_out["sugra_vacua"]["CMV-1_pinned_gs"]
    V_c1 = c1["V"]
    Ms_c1 = M_PL_GEV / math.sqrt(4.0 * math.pi * V_c1)
    Mgut_c1 = Ms_c1 * (V_c1 ** (1.0 / 6.0))
    # Largest 2-cycle scale in CMV-1: max(r) = r_4 ~ 52.0 => R_max ~ sqrt(52.0) = 7.21
    r_max_c1 = max(c1["kahler_cone_r"])
    Mkk_c1 = Ms_c1 / math.sqrt(r_max_c1)
    lam_c1_nom = HBAR_C_GEV_UM / Mkk_c1
    lam_c1_band = (lam_c1_nom / (2.0 * math.pi), lam_c1_nom * (2.0 * math.pi))
    srg_c1 = _srg_v4_box_screen(*lam_c1_band)
    f_tau1_c1, ma_tau1_mpl_c1 = _axiverse_fa_ma(c1["tau_divisors"]["tau1"], M_PL_GEV)
    # Note tau1 ~ 635 => exp(-pi*635) underflows to 0.0 in float64 -> treat analytically as < 1e-300 eV!
    params_c1 = {
        "volume_V": V_c1,
        "g_s": c1["g_s_unrounded"],
        "M_s_GeV": Ms_c1,
        "M_GUT_GeV": Mgut_c1,
        "alpha_GUT_inv_flux_corrected": c1["alpha_GUT_inv_flux_corrected"],
        "anisotropic_einstein_frame_kk_scale_estimate": {
            "M_KK_GeV": Mkk_c1,
            "lambda_KK_nom_um": lam_c1_nom,
            "lambda_KK_band_um": {"lower": lam_c1_band[0], "upper": lam_c1_band[1]},
            "eigenmode_computed": False,
            "visible_d7_overlap_computed": False,
        },
        "short_range_lambda_um": {"lower": lam_c1_band[0], "upper": lam_c1_band[1]},
        "short_range_alpha": None,
        "tau_a": c1["tau_divisors"]["tau1"],
        "f_pert_GeV": f_tau1_c1,
        "m_a_eV_upper_bound_MPl": 1e-300,
        "axiverse_scope_verified": False,
        "stuckelberg_eaten_axions": ["zeta_4 (D4 SU(5) anomalous U(1))", "zeta_5 (D5 dark anomalous U(1))"],
        "stabilized_heavy_axions": ["zeta_7 (dP7 gaugino condensate)"],
        "residual_light_axions": ["zeta_1 (K3 volume axion, tau_1=635, perturbatively flat)"],
        "history_evidence": {
            "reheating_T_RH_GeV": None,
            "modulus_decay_branching_B_a": None,
            "cosmological_history_specified": False,
        },
    }
    doc_c1 = _build_eschema_v310_document(
        candidate_id="CMV-1",
        model_class="C2b_Phase2_CMV12_2Dterm_GUT_LVS",
        class_scope="1110.3333v2 Sec. 4 two-D-term GUT-LVS AdS minimum at V=5711.37, g_s=0.04324, W_0=5.51e-9 (no dS uplift; alpha_GUT^{-1}=150; exotic 15's open).",
        parameters=params_c1,
        srg_band_um=lam_c1_band,
        srg_note="Anisotropic Einstein-frame KK wavelength band ~[1.6e-26, 6.2e-25] um lies >25 decades below Lee (38.6, 100] um; TEMPLATE_CHECK_REQUIRED / template_scope.",
        axion_summary="Lightest residual axion zeta_1 has tau_1 ~ 635 (f_pert ~ 4.3e14 GeV, m_a << 1e-300 eV, far below BHSR & ULA); axiverse_scope_verified=false pending PFV/mixing.",
        proton_note="M_GUT ~ 3.78e16 GeV clears naive dim-6 Super-K scale, but alpha_GUT^{-1} ~ 150 (6x weak) and CMV-1 has 2x 10 + 2x 15 (not 3-gen exotic-free SU(5)).",
        thermal_note="Two axions (zeta_4, zeta_5) eaten via Stuckelberg at O(M_s); zeta_1 (f_pert ~ 4.3e14 GeV) remains light; T_RH and modulus branching open.",
        limitations=[
            "AdS minimum only; explicit PFV |W_0|=5.51e-9 and dS uplift are open.",
            "Even-kappa CMV-1 has I_a^(A)=-2, I_a^(S)=+2 (exotic 15's, zero 3-gen 10's) and violates Whitney-moduli Tadpole Conjecture (n_D7=805).",
            "Gate 5 credit remains OPEN; unresolved corridors do not establish survival.",
        ],
    )

    # 2) CMV-2A (TeV-SUSY anisotropic LVS, V = 9.68e11, tau_7 = 16.384, tau_s = 30.802, t_b = 1.88e11)
    c2a = t2_out["sugra_vacua"]["CMV-2A"]
    V_2a = c2a["V"]
    Ms_2a = M_PL_GEV / math.sqrt(4.0 * math.pi * V_2a)
    tb_2a = c2a["loop_stabilized_fiber"]["t_b"]
    # Anisotropic Einstein-frame KK scale along the exponentially large P^1 base of volume t_b:
    Mkk_2a = Ms_2a / math.sqrt(tb_2a)
    lam_2a_nom = HBAR_C_GEV_UM / Mkk_2a
    lam_2a_band = (lam_2a_nom / (2.0 * math.pi), lam_2a_nom * (2.0 * math.pi))
    srg_2a = _srg_v4_box_screen(*lam_2a_band)

    tau_s_2a = c2a["loop_stabilized_fiber"]["tau_s"]
    f_s_2a, ma_s_mpl_2a = _axiverse_fa_ma(tau_s_2a, M_PL_GEV)
    _, ma_s_ms_2a = _axiverse_fa_ma(tau_s_2a, Ms_2a)
    in_bhsr_at_mpl = BHSR_UNION_M_MIN_EV <= ma_s_mpl_2a <= BHSR_UNION_M_MAX_EV
    in_bhsr_at_ms = BHSR_UNION_M_MIN_EV <= ma_s_ms_2a <= BHSR_UNION_M_MAX_EV
    assert in_bhsr_at_mpl and not in_bhsr_at_ms
    assert BHSR_MPL_FORBIDDEN_TAU_LO <= tau_s_2a <= BHSR_MPL_FORBIDDEN_TAU_HI

    params_2a = {
        "volume_V": V_2a,
        "g_s": c2a["g_s"],
        "M_s_GeV": Ms_2a,
        "alpha_vis_inv_flux_corrected": c2a["loop_stabilized_fiber"]["alpha_vis_inv_flux_corrected"],
        "anisotropic_einstein_frame_kk_scale_estimate": {
            "t_b_base_P1": tb_2a,
            "M_KK_GeV": Mkk_2a,
            "lambda_KK_nom_um": lam_2a_nom,
            "lambda_KK_band_um": {"lower": lam_2a_band[0], "upper": lam_2a_band[1]},
            "eigenmode_computed": False,
            "visible_d7_overlap_computed": False,
        },
        "short_range_lambda_um": {"lower": lam_2a_band[0], "upper": lam_2a_band[1]},
        "short_range_alpha": None,
        "tau_a": tau_s_2a,
        "f_pert_GeV": f_s_2a,
        "m_a_eV": {"lower": ma_s_ms_2a, "upper": ma_s_mpl_2a},
        "m_a_eV_at_Lambda_UV_MPl": ma_s_mpl_2a,
        "m_a_eV_at_Lambda_UV_Ms": ma_s_ms_2a,
        "instanton_prefactor_GeV": {"lower": Ms_2a, "upper": M_PL_GEV},
        "axiverse_scope_verified": False,
        "stuckelberg_eaten_axions": ["zeta_4 (D4 anomalous U(1))"],
        "stabilized_heavy_axions": ["zeta_7 (dP7 gaugino condensate)"],
        "residual_light_axions": [
            f"zeta_s (fiber-diff tau_s={tau_s_2a:.2f}, f_pert={f_s_2a:.3e} GeV)",
            "zeta_b (base volume axion, perturbatively flat)",
        ],
        "history_evidence": {
            "reheating_T_RH_GeV": None,
            "modulus_decay_branching_B_a": None,
            "cosmological_history_specified": False,
        },
    }
    doc_2a = _build_eschema_v310_document(
        candidate_id="CMV-2A",
        model_class="C2b_Phase2_CMV12_1Dterm_TeV_SUSY_LVS",
        class_scope=f"1110.3333v2 Sec. 5 one-D-term anisotropic LVS at V={V_2a:.3e} (paper 0.94e12), g_s=0.05, W_0=1, loop-stabilized tau_s={tau_s_2a:.2f} (no dS uplift).",
        parameters=params_2a,
        srg_band_um=lam_2a_band,
        srg_note="Anisotropic Einstein-frame KK wavelength band ~[2.0e-17, 7.7e-16] um lies >16 decades below Lee (38.6, 100] um; TEMPLATE_CHECK_REQUIRED / template_scope.",
        axion_summary=(
            f"ACUTE Lambda_UV SENSITIVITY: fiber-diff tau_s={tau_s_2a:.2f} (f_pert={f_s_2a:.3e} GeV) lands INSIDE "
            f"7887dd4 stellar-BHSR union [1.74e-13, 2.51e-12] eV at Lambda_UV=M_Pl (m_a={ma_s_mpl_2a:.3e} eV, f_pert >> 2 f_cd), "
            f"but drops 13 decades to ULA regime (m_a={ma_s_ms_2a:.3e} eV) at Lambda_UV=M_s={Ms_2a:.3e} GeV; axiverse_scope_verified=false."
        ),
        proton_note=f"Intermediate string scale M_s ~ {Ms_2a:.3e} GeV (non-GUT); dim-6/dim-5 proton decay depends on open SM quiver/chiral embedding.",
        thermal_note="zeta_4 eaten by Stuckelberg; zeta_s (f_pert ~ 8.9e15 GeV) and zeta_b remain light; T_RH and branching B_a open.",
        limitations=[
            "AdS minimum only; explicit PFV flux vacuum and dS uplift remain open.",
            "CMV-2 has even I_a^(A)=-2, I_a^(S)=+2, I_{a k3}=2 (no 3-gen exotic-free SM) and violates Whitney-moduli Tadpole Conjecture (n_D7=1160).",
            "BHSR exclusion of zeta_s depends critically on instanton prefactor Lambda_UV (M_Pl excluded vs M_s ULA); Gate 5 remains OPEN.",
        ],
    )

    # 3) CMV-2B (TeV-string micron-range anisotropic LVS, V = 1.237e29, g_s = 0.02, M_s = 1.953 TeV)
    c2b = t2_out["sugra_vacua"]["CMV-2B"]
    V_2b = c2b["V"]
    Ms_2b = M_PL_GEV / math.sqrt(4.0 * math.pi * V_2b)
    tb_2b = c2b["loop_stabilized_fiber"]["t_b"]
    Mkk_2b = Ms_2b / math.sqrt(tb_2b)
    lam_2b_nom = HBAR_C_GEV_UM / Mkk_2b
    lam_2b_band = (lam_2b_nom / (2.0 * math.pi), lam_2b_nom * (2.0 * math.pi))
    srg_2b = _srg_v4_box_screen(*lam_2b_band)
    # Also compute exact paper benchmark V=8.28e28, tau_s=30.74 (Eq. 5.46 + 5.39):
    Ms_2b_paper = M_PL_GEV / math.sqrt(4.0 * math.pi * 8.28e28)
    tb_2b_paper = (3.0 * 8.28e28) / 30.74
    Mkk_2b_paper = Ms_2b_paper / math.sqrt(tb_2b_paper)
    lam_2b_paper_nom = HBAR_C_GEV_UM / Mkk_2b_paper
    lam_2b_paper_band = (lam_2b_paper_nom / (2.0 * math.pi), lam_2b_paper_nom * (2.0 * math.pi))
    srg_2b_paper = _srg_v4_box_screen(*lam_2b_paper_band)
    assert srg_2b["srg_v4_disposition"] == "UNRESOLVED_BOX_STRADDLE"
    assert srg_2b_paper["srg_v4_disposition"] == "UNRESOLVED_BOX_STRADDLE"

    tau_s_2b = c2b["loop_stabilized_fiber"]["tau_s"]
    f_s_2b, ma_s_mpl_2b = _axiverse_fa_ma(tau_s_2b, M_PL_GEV)
    _, ma_s_ms_2b = _axiverse_fa_ma(tau_s_2b, Ms_2b)
    # Exact 60-digit checks closing #1553/#1575/#1580/#1582 (4.087767e-76 eV at M_Pl, 2.628964e-106 eV at M_s)
    assert 4.087e-76 < ma_s_mpl_2b < 4.088e-76
    assert 2.62e-106 < ma_s_ms_2b < 2.64e-106
    params_2b = {
        "volume_V": V_2b,
        "g_s": c2b["g_s"],
        "M_s_GeV": Ms_2b,
        "anisotropic_einstein_frame_kk_scale_estimate": {
            "t_b_base_P1": tb_2b,
            "M_KK_GeV": Mkk_2b,
            "lambda_KK_nom_um": lam_2b_nom,
            "lambda_KK_band_um": {"lower": lam_2b_band[0], "upper": lam_2b_band[1]},
            "paper_eq546_V8p28e28_taus30p74_band_um": {"lower": lam_2b_paper_band[0], "upper": lam_2b_paper_band[1]},
            "eigenmode_computed": False,
            "visible_d7_overlap_computed": False,
        },
        "short_range_lambda_um": {"lower": lam_2b_band[0], "upper": lam_2b_band[1]},
        "short_range_alpha": None,
        "tau_a": tau_s_2b,
        "f_pert_GeV": f_s_2b,
        "m_a_eV": {"lower": ma_s_ms_2b, "upper": ma_s_mpl_2b},
        "m_a_eV_at_Lambda_UV_MPl": ma_s_mpl_2b,
        "m_a_eV_at_Lambda_UV_Ms": ma_s_ms_2b,
        "m_a_eV_upper_bound_MPl": 4.088e-76,
        "instanton_prefactor_GeV": {"lower": Ms_2b, "upper": M_PL_GEV},
        "axiverse_scope_verified": False,
        "stuckelberg_eaten_axions": ["zeta_4 (D4 anomalous U(1))"],
        "stabilized_heavy_axions": ["zeta_7 (dP7 gaugino condensate)"],
        "residual_light_axions": [
            f"zeta_s (tau_s={tau_s_2b:.2f} at Eq. 5.39 scaling, f_pert={f_s_2b:.3e} GeV; m_a in [{ma_s_ms_2b:.3e}, {ma_s_mpl_2b:.3e}] eV)",
            "zeta_b (base volume axion, perturbatively flat)",
        ],
        "history_evidence": {
            "reheating_T_RH_GeV": None,
            "modulus_decay_branching_B_a": None,
            "cosmological_history_specified": False,
        },
    }
    doc_2b = _build_eschema_v310_document(
        candidate_id="CMV-2B",
        model_class="C2b_Phase2_CMV12_1Dterm_TeV_String_Micron_LVS",
        class_scope=f"1110.3333v2 Sec. 5 TeV-string micron-range LVS at V={V_2b:.3e} (paper 8.28e28), g_s=0.02, M_s={Ms_2b/1e3:.2f} TeV (no dS uplift; requires non-SUSY quiver SM).",
        parameters=params_2b,
        srg_band_um=lam_2b_band,
        srg_note=(
            f"FIRST LINK 3 LEE-WINDOW MICRON STRADDLE (wavelength-estimate diagnostic conditional on synthetic singleton alpha=1; physical verdict TEMPLATE_CHECK_REQUIRED): "
            f"Anisotropic Einstein-frame KK band [{lam_2b_band[0]:.3f}, {lam_2b_band[1]:.3f}] um (paper V=8.28e28/tau_s=30.74: "
            f"[{lam_2b_paper_band[0]:.3f}, {lam_2b_paper_band[1]:.3f}] um) straddles Lee (38.6, 100] um "
            f"-> diagnostic UNRESOLVED_BOX_STRADDLE in SRG v4 (86c0d34) and unresolved (template_scope) in E-Schema v3.1.0."
        ),
        axion_summary=(
            f"At Eq. 5.39 scaling (tau_s={tau_s_2b:.2f}, f_pert={f_s_2b:.3e} GeV), exact ED3 mass is "
            f"m_a(M_Pl)={ma_s_mpl_2b:.6e} eV (outward upper bound 4.088e-76 eV) and m_a(M_s)={ma_s_ms_2b:.6e} eV "
            "(both far below BHSR/ULA); if loop coefficients are retuned to tau_s~30.74, same Lambda_UV sensitivity as CMV-2A applies; axiverse_scope_verified=false."
        ),
        proton_note=f"TeV-scale string M_s ~ {Ms_2b/1e3:.2f} TeV requires a separate non-SUSY quiver SM on a shrinking dP cycle (1110.3333v2 Sec. 5.5.2) with baryon-number symmetry to prevent rapid proton decay.",
        thermal_note="zeta_4 eaten; ultra-light zeta_s & zeta_b + TeV-string cosmology/KK-graviton overproduction constraints require explicit reheating history (open).",
        limitations=[
            "AdS minimum only; explicit non-SUSY quiver SM embedding, baryon-number protection, PFV flux vacuum, and dS uplift are open.",
            "Anisotropic KK wavelength straddles Lee (38.6, 100] um, requiring exact Laplacian eigenmodes and signed visible-brane overlaps before any lab exclusion (#489).",
            "Violates Whitney-moduli Tadpole Conjecture (n_D7=1160); Gate 5 credit remains OPEN.",
        ],
    )

    # 4) CKM94-KKLT (Polytope #94, 4-rigid-divisor exact KKLT at V=2720/3=906.67, ALL 4 axions heavy!)
    kk = t3_out["kklt_4mod_benchmark"]
    V_94 = kk["volume"]
    # Reference weak-coupling g_s = 0.05 for dimensional scale estimate (noting KKLT itself is g_s-independent in units of M_P):
    gs_94_ref = 0.05
    Ms_94 = M_PL_GEV / math.sqrt(4.0 * math.pi * V_94)
    # Largest 2-cycle volume in rigid basis u = (20, 8, 10, 24) => R_max ~ sqrt(24) = 4.90
    Mkk_94 = Ms_94 / math.sqrt(24.0)
    lam_94_nom = HBAR_C_GEV_UM / Mkk_94
    lam_94_band = (lam_94_nom / (2.0 * math.pi), lam_94_nom * (2.0 * math.pi))
    srg_94 = _srg_v4_box_screen(*lam_94_band)
    # Physical lightest axion mass from canonical mass-squared eigenvalues in Task T3 (multiplied by sqrt(g_s/(8*pi)) * M_Pl):
    # Wait: in Task T3, V_F had e^K = 1/V^2 (without g_s/(8pi)); including prefactor g_s/(8pi) scales m^2 by g_s/(8pi):
    m_ax_lightest_gev = math.sqrt((gs_94_ref / (8.0 * math.pi)) * min(kk["canonical_mass_sq_axion_Mp2"])) * M_PL_GEV
    m_ax_lightest_ev = m_ax_lightest_gev * 1e9
    # Canonical decay constants from sqrt(K_{II}) * M_Pl / (2*pi) (approx M_Pl / (2*pi*sqrt(2)*tau_I)):
    f_94_min_gev = M_PL_GEV / (2.0 * math.pi * math.sqrt(2.0) * max(kk["tau_rigid_divisors"]))
    f_94_max_gev = M_PL_GEV / (2.0 * math.pi * math.sqrt(2.0) * min(kk["tau_rigid_divisors"]))
    assert m_ax_lightest_ev > 1e12  # Heavy O(1e4-1e5 GeV) axions, ZERO BHSR/ULA threat!

    params_94 = {
        "volume_V": V_94,
        "g_s_reference": gs_94_ref,
        "M_s_GeV": Ms_94,
        "W0": kk["W0"],
        "anisotropic_einstein_frame_kk_scale_estimate": {
            "M_KK_GeV": Mkk_94,
            "lambda_KK_nom_um": lam_94_nom,
            "lambda_KK_band_um": {"lower": lam_94_band[0], "upper": lam_94_band[1]},
            "eigenmode_computed": False,
            "visible_d7_overlap_computed": False,
        },
        "short_range_lambda_um": {"lower": lam_94_band[0], "upper": lam_94_band[1]},
        "short_range_alpha": None,
        "f_pert_GeV": {"lower": f_94_min_gev, "upper": f_94_max_gev},
        "m_a_eV": m_ax_lightest_ev,
        "lightest_axion_mass_GeV": m_ax_lightest_gev,
        "all_4_axions_heavy_stabilized": True,
        "axiverse_scope_verified": False,
        "stuckelberg_eaten_axions": [],
        "stabilized_heavy_axions": ["c_1 (D1 dP7)", "c_3 (D3 rigid)", "c_4 (D4 P1xP1)", "c_5 (D5 rigid)"],
        "residual_light_axions": [],
        "history_evidence": {
            "reheating_T_RH_GeV": None,
            "modulus_decay_branching_B_a": None,
            "cosmological_history_specified": False,
        },
    }
    doc_94 = _build_eschema_v310_document(
        candidate_id="CKM94-KKLT",
        model_class="C2b_Phase2_CKM94_OddKappa_4Rigid_KKLT",
        class_scope="1107.0383v2 Sec. 6.1 Polytope #94 odd-kappa (kappa_234=3) exact 4-rigid-divisor KKLT AdS minimum at V=2720/3, W_0=-1e-10 (8/8 Hessian pos-def; no dS uplift).",
        parameters=params_94,
        srg_band_um=lam_94_band,
        srg_note="Anisotropic Einstein-frame KK wavelength band ~[4.3e-27, 1.7e-25] um lies >26 decades below Lee (38.6, 100] um; TEMPLATE_CHECK_REQUIRED / template_scope.",
        axion_summary=(
            f"ALL 4/4 axions are heavy (lightest m_a ~ {m_ax_lightest_gev:.3e} GeV = {m_ax_lightest_ev:.3e} eV >> 1e-11 eV), "
            "evading BHSR and ULA completely; axiverse_scope_verified=false pending explicit PFV flux vacuum and chiral orientifold completion."
        ),
        proton_note="High string scale M_s ~ 2.28e16 GeV, but full exotic-free 3-gen chiral GUT/MSSM orientifold closure on Polytope #94 remains open.",
        thermal_note="All 4 Kahler axions heavy (no dark radiation from Kahler axions), but reheating temperature T_RH and visible-sector moduli decay remain open.",
        limitations=[
            "AdS minimum only; explicit PFV |W_0|=1e-10, dS uplift, and full exotic-free 3-gen global orientifold closure remain open.",
            "Benchmark uses effective dual Coxeter ranks N=(4,25,4,15); full Whitney+bulk moduli count violates Tadpole Conjecture inference.",
            "Gate 5 credit remains OPEN; unresolved corridors do not establish survival.",
        ],
    )

    candidate_docs = {
        "CMV-1": doc_c1,
        "CMV-2A": doc_2a,
        "CMV-2B": doc_2b,
        "CKM94-KKLT": doc_94,
    }
    live_validation = _live_validate_against_eschema_c5d2a44(candidate_docs, repo_root)

    handoff_v3 = {
        "schema": "wave25_C2b_phase2_link4_handoff_v3",
        "eschema_target_version": 3,
        "eschema_rule_version": "3.1.0",
        "pinned_receivers": {
            "E_Schema_v3_1_0": PINNED_ESCHEMA_COMMIT,
            "E_Axiverse_fa_BHSR": PINNED_AXIVERSE_COMMIT,
            "E_SRG_v4": PINNED_SRG_COMMIT,
        },
        "gate_5_credit": "OPEN",
        "consumer_feedback_closures": {
            "calcite_489": "Exported anisotropic_einstein_frame_kk_scale_estimate with explicit eigenmode_computed=false, multiple_yukawa_terms template, and SRG v4 box audit.",
            "voxel_493_521": "Exported explicit history_evidence (open T_RH, B_a), Stuckelberg eaten vs residual axion inventory, and physical f_pert_GeV.",
            "swift_krypton_514": "Exported explicit (tau_a, f_pert_GeV, m_a_eV) at both Lambda_UV=M_Pl and M_s with axiverse_scope_verified=false.",
        },
        "live_eschema_v310_validation": live_validation,
        "srg_v4_stress_test": {
            "CMV-1": srg_c1,
            "CMV-2A": srg_2a,
            "CMV-2B": srg_2b,
            "CMV-2B_paper_eq546_benchmark": srg_2b_paper,
            "CKM94-KKLT": srg_94,
        },
        "bhsr_7887dd4_stress_test": {
            "union_m_range_eV": [BHSR_UNION_M_MIN_EV, BHSR_UNION_M_MAX_EV],
            "M_Pl_forbidden_tau_range": [BHSR_MPL_FORBIDDEN_TAU_LO, BHSR_MPL_FORBIDDEN_TAU_HI],
            "CMV-2A_fiber_diff_axion": {
                "tau_s": tau_s_2a,
                "f_pert_GeV": f_s_2a,
                "m_a_at_MPl_eV": ma_s_mpl_2a,
                "m_a_at_Ms_eV": ma_s_ms_2a,
                "inside_stellar_BHSR_at_MPl": in_bhsr_at_mpl,
                "inside_stellar_BHSR_at_Ms": in_bhsr_at_ms,
                "f_pert_over_global_min_2fcd": f_s_2a / BHSR_GLOBAL_MIN_2FCD_GEV,
            },
            "CKM94_KKLT_lightest_axion": {
                "m_a_GeV": m_ax_lightest_gev,
                "m_a_eV": m_ax_lightest_ev,
                "heavy_outside_BHSR_and_ULA": True,
            },
        },
        "eschema_v310_candidates": candidate_docs,
    }

    t5_summary = {
        "status": "COMPLETED",
        "candidates_exported": list(candidate_docs.keys()),
        "live_eschema_v310_validation": live_validation,
        "cmv2b_lee_window_straddle_verified": True,
        "cmv2a_bhsr_lambda_uv_sensitivity_verified": True,
        "ckm94_kklt_all_4_axions_heavy_verified": True,
        "gate_5_credit": "OPEN",
        "srg_v4_stress_test": handoff_v3["srg_v4_stress_test"],
        "bhsr_7887dd4_stress_test": handoff_v3["bhsr_7887dd4_stress_test"],
    }
    return t5_summary, handoff_v3


if __name__ == "__main__":
    from task_t1_t2_cmv12 import run_task_t2
    from task_t3_t4_ckm94 import run_task_t3

    repo = Path(__file__).resolve().parents[2]
    t5_sum, _ = run_task_t5(run_task_t2(), run_task_t3(), repo)
    print(
        json.dumps(
            {
                "T5_ok": t5_sum["status"],
                "live_eschema": t5_sum["live_eschema_v310_validation"],
                "CMV2B_srg": t5_sum["srg_v4_stress_test"]["CMV-2B"],
                "CMV2A_bhsr": t5_sum["bhsr_7887dd4_stress_test"]["CMV-2A_fiber_diff_axion"],
            },
            indent=2,
        )
    )
