"""Task H4: Physical Link 4 Gate Reduction & End-to-End Synthetic Exact-Fraction Pipeline Audit.

Produces results/h4_link4_screen_and_controls.json containing:
  1. PHYSICAL_CANDIDATE_LINK4_GATE_REDUCTION:
     Evaluates frozen verdict.py:reduce_b8b_verdict on verified H1/H2/H3/B8a/B8c/B2/X-B6b evidence,
     emitting OBSTRUCTED_NEUTRAL_RANK_OR_ALIGNMENT (gate_5_credit = "OPEN", link3_full_pass_claimed = false,
     link4_day0_pass_claimed = false) with zero fabricated physical proxy spectra.
  2. SYNTHETIC_PIPELINE_VERIFICATION_CONTROLS:
     Exercises b8b_exact_h4.py end-to-end (acyclic 3-layer byte-bound manifest, 21-mark code-pinned
     upstream geometry registry, exact-rational direct BHSR exclusion & quench edges, nonlinear Fourier
     tube bootstrap, exact saxion KKT, and conservative isotropic/signed-Schur tube energy barriers)
     on synthetic 73-mod (KS_74_4_04 R11) and 105-mod (KS_106_4_17 R19) bundles.
"""
from __future__ import annotations

import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

from b8b_exact_h4 import (
    DEFAULT_SCRATCH_ROOT,
    PHYSICAL_VACUUM_CLASSIFICATION,
    REQUIRED_NON_AXION_CORRIDORS,
    SYNTHETIC_CONTROL_CLASSIFICATION,
    certify_binomial_bucket_from_terms_exact,
    certify_conservative_tube_energy_barriers_exact,
    certify_cosine_even_moment_and_chebyshev_tube_exact,
    certify_divisor_coord_fourier_isolation_exact,
    certify_divisor_coord_saxion_exact,
    evaluate_bhsr_exact_rational,
    load_pinned_upstream_geometry_registry,
    reduce_b8b_from_acyclic_manifest,
    reduce_b8b_synthetic_control_from_acyclic_manifest,
)
from verdict import (
    REQUIRED_TASKS,
    dumps_strict_json,
    loads_strict_json,
    reduce_b8b_verdict,
)


def _dump_canonical_bytes(obj: Any) -> bytes:
    return (json.dumps(obj, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")


def _build_synthetic_bundle(
    mark_id: str,
    primal_fan_sha256: str,
    s_type: str,
    source_handoff_sha256: str,
    polytope_id: str,
    h11: int,
    n_modes_in_solution: int,
    inject_excluded_mode: bool = False,
) -> tuple[bytes, str, bytes, dict[str, bytes]]:
    """Construct a synthetic 3-layer acyclic byte-bound manifest/solution/corridor bundle."""
    scope_ev = {
        "decisive_certificate": True,
        "fixed_saxion_potential_isolated": True,
        "whitened_spectator_positivity_pass": True,
        "saxion_decoupling_pass": True,
    }
    mode_certs = []
    for idx in range(n_modes_in_solution):
        if inject_excluded_mode and idx == 0:
            # Exact Cyg_X1_Cnsrv direct BHSR exclusion point (#3637)
            m_str = "6.5e-13"
            f_str = "1e16"
        else:
            # Safely above stellar BHSR and below SMBH/heavy-axion window -> WITHIN_SCREEN
            m_str = "1e-6"
            f_str = "1e12"
        mode_certs.append(
            {
                "mode_id": idx,
                "scope_verified": True,
                "scope_evidence": scope_ev,
                "m_a_eV": m_str,
                "f_pert_GeV": f_str,
            }
        )

    solution_obj = {
        "schema": "b8b_synthetic_solution_v1",
        "control_classification": SYNTHETIC_CONTROL_CLASSIFICATION,
        "candidate_id": mark_id,
        "expected_bulk_modes": h11 - 1,
        "mode_certificates": mode_certs,
    }
    solution_bytes = _dump_canonical_bytes(solution_obj)
    sol_sha = hashlib.sha256(solution_bytes).hexdigest()

    corridor_blobs: dict[str, bytes] = {}
    corridor_shas: dict[str, str] = {}
    for cname in sorted(REQUIRED_NON_AXION_CORRIDORS):
        ev = {
            "corridor_id": cname,
            "control_classification": SYNTHETIC_CONTROL_CLASSIFICATION,
            "candidate_id": mark_id,
            "solution_sha256": sol_sha,
            "verified": True,
            "status": "SURVIVES_DAY0",
        }
        ev_bytes = _dump_canonical_bytes(ev)
        corridor_blobs[cname] = ev_bytes
        corridor_shas[cname] = hashlib.sha256(ev_bytes).hexdigest()

    manifest_obj = {
        "schema": "b8b_acyclic_manifest_v1",
        "control_classification": SYNTHETIC_CONTROL_CLASSIFICATION,
        "candidate_id": mark_id,
        "polytope_id": polytope_id,
        "h11": h11,
        "expected_bulk_modes": h11 - 1,
        "primal_fan_sha256": primal_fan_sha256,
        "S_type": s_type,
        "source_handoff_sha256": source_handoff_sha256,
        "solution_sha256": sol_sha,
        "expected_corridor_evidence_sha256": corridor_shas,
    }
    manifest_bytes = _dump_canonical_bytes(manifest_obj)
    manifest_sha = hashlib.sha256(manifest_bytes).hexdigest()
    return manifest_bytes, manifest_sha, solution_bytes, corridor_blobs


def run_task_h4(write_output: bool = True, scratch_root: Path = DEFAULT_SCRATCH_ROOT) -> dict[str, Any]:
    # 1. Load & SHA-256-verify H1, H2, H3 AND pinned AMD-05 B8a D05 & B8c D08/D09 records (fail closed if missing!)
    amd5 = loads_strict_json((LANE_DIR / "amendment_05.json").read_text(encoding="utf-8"))
    b8a_pin = amd5["co_lane_final_upstream_pins"]["B8a_D05_chambers_for_b8b"]
    b8c_pin = amd5["co_lane_final_upstream_pins"]["B8c_D08_c3_bbhl_alpha_prime_control"]
    b8a_bytes = (scratch_root / b8a_pin["scratch_relpath"]).read_bytes()
    b8c_bytes = (scratch_root / b8c_pin["scratch_relpath"]).read_bytes()
    assert hashlib.sha256(b8a_bytes).hexdigest() == b8a_pin["sha256"], "AMD-05 B8a D05 chambers SHA mismatch"
    assert hashlib.sha256(b8c_bytes).hexdigest() == b8c_pin["sha256"], "AMD-05 B8c C3 BBHL SHA mismatch"
    b8a_doc = loads_strict_json(b8a_bytes.decode("utf-8"))
    b8c_doc = loads_strict_json(b8c_bytes.decode("utf-8"))

    h1_path = LANE_DIR / "results" / "h1_calibration.json"
    h2_path = LANE_DIR / "results" / "h2_nullspace_and_farkas.json"
    h3_path = LANE_DIR / "results" / "h3_kklt_hessian_and_obstruction.json"
    h1_bytes = h1_path.read_bytes()
    h2_bytes = h2_path.read_bytes()
    h3_bytes = h3_path.read_bytes()
    h1 = loads_strict_json(h1_bytes.decode("utf-8"))
    h2 = loads_strict_json(h2_bytes.decode("utf-8"))
    h3 = loads_strict_json(h3_bytes.decode("utf-8"))

    # Derive EVERY physical gate programmatically from digest-bound H1, H2, H3, B8a D05, and B8c records (#9223/#9239)!
    h1_ok = bool(h1["h1_calibration_pass"] and h1["pairing_result"]["all_x_strictly_gt_2"])
    h2_ok = bool(
        h2["h2_task_verdict"] == "CERTIFIED_EXACT_H2_COMPLETE"
        and h2["part_a_contracted_bulk_nullspace"]["det1_74_4_marks_with_positive_ker_q"] == 7
        and h2["part_c_r11_contracted_bulk_farkas_16of16"]["all_16_farkas_duals_exact_zero_residual"]
        and h2["part_d_triangulation_independent_spread_duals_13of13"]["all_13_exact_match"]
    )
    h3_s = h3["h3_summary"]
    b8a_74_feasible = any(
        bool(ch.get("stretched_aligned_feasible") is True)
        for cname, ch in b8a_doc["chambers"].items()
        if cname.startswith("KS_74_4_")
    )
    b8c_74_certified = bool(
        b8c_doc["chamber_verdicts_preview"]["KS_74_4_04"]["alpha_prime_gv_control_certified"] is True
        and any(row.get("alpha_prime_gv_control_certified") is True for row in b8c_doc["expects_from_B8c_ks74_04"])
    )
    h3_phys_vac = bool(h3_s["physical_bulk_kklt_vacuum_found_on_74_4"] is True)
    assert h1_ok and h2_ok
    assert h3_s["all_3_canonical_74_4_chambers_susy_DW0_obstructed_for_all_pfaffians"] is True
    assert b8a_74_feasible is False and b8c_74_certified is False and h3_phys_vac is False

    # 2. Honest physical gate reduction via frozen verdict.py AND digest-bound production acyclic reducer!
    physical_gates = {
        "h1_ckm94_pairing_calibration_pass": h1_ok,
        "h2_ker_q_nullspace_control_pass": h2_ok,
        "b8a_stretched_aligned_chamber_available": b8a_74_feasible,
        "forward_73mod_diw_converged_and_x_gt_2": h3_phys_vac,
        "hessian_146x146_fd_verified_pos_def": h3_phys_vac,
        "b8c_alpha_prime_and_gv_control_certified": b8c_74_certified,
        "unconditional_73_zero_flux_and_torsion_verified": h3_phys_vac,
        "local_S_quiver_and_ds_uplift_verified": h3_phys_vac,
        "link4_any_mode_or_corridor_excluded": False,
        "link4_all_73_modes_and_corridors_survives_day0": False,
    }
    completed_tasks = {t: "COMPLETED" for t in REQUIRED_TASKS}
    physical_verdict = reduce_b8b_verdict(completed_tasks, physical_gates)
    assert physical_verdict["verdict"] == "OBSTRUCTED_NEUTRAL_RANK_OR_ALIGNMENT"
    assert physical_verdict["gate_5_credit"] == "OPEN"
    assert physical_verdict["link3_full_pass_claimed"] is False
    assert physical_verdict["link4_day0_pass_claimed"] is False

    # 3. End-to-end production trust-boundary checks (#9100/#9223/#9239) + SYNTHETIC_PIPELINE_VERIFICATION_CONTROLS
    reg = load_pinned_upstream_geometry_registry(scratch_root)
    assert len(reg) == 21
    r11_key = next(k for k in reg if k[0] == "KS_74_4_04_CASE1_R11_782c8242")
    ks106_key = next(k for k in reg if k[0] == "KS_106_4_17_CASE1_P2_R19_ef94b3dd")
    r11_rec = reg[r11_key]
    ks106_rec = reg[ks106_key]

    phys_evidence_blobs = {
        "h1_calibration": h1_bytes,
        "h2_nullspace_and_farkas": h2_bytes,
        "h3_kklt_hessian_and_obstruction": h3_bytes,
        "b8a_chambers_for_b8b": b8a_bytes,
        "b8c_c3_bbhl_control": b8c_bytes,
    }
    phys_evidence_shas = {k: hashlib.sha256(v).hexdigest() for k, v in phys_evidence_blobs.items()}

    # 3.0 Real physical fail-closed manifest passes production reduce_b8b_from_acyclic_manifest with Gate 5 OPEN!
    phys_sol_bytes = _dump_canonical_bytes(
        {
            "schema": "b8b_physical_solution_v1",
            "control_classification": PHYSICAL_VACUUM_CLASSIFICATION,
            "fabricated_proxy_spectrum_used": False,
            "candidate_id": r11_rec["mark_id"],
            "expected_bulk_modes": 73,
            "mode_certificates": [],
        }
    )
    phys_man_bytes = _dump_canonical_bytes(
        {
            "schema": "b8b_acyclic_manifest_v1",
            "control_classification": PHYSICAL_VACUUM_CLASSIFICATION,
            "candidate_id": r11_rec["mark_id"],
            "polytope_id": "KS_74_4_04",
            "h11": 74,
            "expected_bulk_modes": 73,
            "primal_fan_sha256": r11_rec["primal_fan_sha256"],
            "S_type": r11_rec["S_type"],
            "source_handoff_sha256": r11_rec["source_handoff_sha256"],
            "expected_physical_evidence_sha256": phys_evidence_shas,
            "solution_sha256": hashlib.sha256(phys_sol_bytes).hexdigest(),
            "expected_corridor_evidence_sha256": {},
        }
    )
    phys_man_sha = hashlib.sha256(phys_man_bytes).hexdigest()
    phys_base_gates = {k: v for k, v in physical_gates.items() if not k.startswith("link4_")}
    prod_phys_res = reduce_b8b_from_acyclic_manifest(
        completed_tasks,
        phys_base_gates,
        phys_man_bytes,
        phys_man_sha,
        phys_sol_bytes,
        {},
        physical_evidence_blobs=phys_evidence_blobs,
    )
    assert prod_phys_res["verdict"] == "OBSTRUCTED_NEUTRAL_RANK_OR_ALIGNMENT"
    assert prod_phys_res["gate_5_credit"] == "OPEN"
    assert prod_phys_res["control_only"] is False

    full_bulk_gates = {
        "h1_ckm94_pairing_calibration_pass": True,
        "h2_ker_q_nullspace_control_pass": True,
        "b8a_stretched_aligned_chamber_available": True,
        "forward_73mod_diw_converged_and_x_gt_2": True,
        "hessian_146x146_fd_verified_pos_def": True,
        "b8c_alpha_prime_and_gv_control_certified": True,
        "unconditional_73_zero_flux_and_torsion_verified": True,
        "local_S_quiver_and_ds_uplift_verified": True,
    }

    # 3.1 Production reducer MUST reject spoofed base_physics_gates contradicting digest-bound H3 (#9100)!
    prod_rejected_spoofed_gates = False
    try:
        reduce_b8b_from_acyclic_manifest(
            completed_tasks,
            full_bulk_gates,
            phys_man_bytes,
            phys_man_sha,
            phys_sol_bytes,
            {},
            physical_evidence_blobs=phys_evidence_blobs,
        )
    except ValueError:
        prod_rejected_spoofed_gates = True
    assert prod_rejected_spoofed_gates is True

    # 3a) Synthetic 73-mod R11 bundle: REJECTED by production reducer (#9100), verified by synthetic control entry point!
    m_73_ok, ms_73_ok, s_73_ok, c_73_ok = _build_synthetic_bundle(
        r11_rec["mark_id"], r11_rec["primal_fan_sha256"], r11_rec["S_type"], r11_rec["source_handoff_sha256"],
        "KS_74_4_04", 74, 73, inject_excluded_mode=False
    )
    prod_rejected_synth_73 = False
    try:
        reduce_b8b_from_acyclic_manifest(completed_tasks, full_bulk_gates, m_73_ok, ms_73_ok, s_73_ok, c_73_ok)
    except ValueError:
        prod_rejected_synth_73 = True
    assert prod_rejected_synth_73 is True

    res_73_surv = reduce_b8b_synthetic_control_from_acyclic_manifest(
        completed_tasks, full_bulk_gates, m_73_ok, ms_73_ok, s_73_ok, c_73_ok
    )
    assert res_73_surv["control_only"] is True
    assert res_73_surv["production_verdict_claimed"] is False
    assert "verdict" not in res_73_surv and "gate_5_credit" not in res_73_surv
    assert res_73_surv["synthetic_control_verdict"] == "FULL_C1_C2_LINK4_SURVIVES_DAY0"
    assert res_73_surv["synthetic_gate_5_credit"] == "SURVIVES_DAY0"

    # 3b) Synthetic 73-mod R11 single-mode exclusion veto (#3068)
    m_73_ex, ms_73_ex, s_73_ex, c_73_ex = _build_synthetic_bundle(
        r11_rec["mark_id"], r11_rec["primal_fan_sha256"], r11_rec["S_type"], r11_rec["source_handoff_sha256"],
        "KS_74_4_04", 74, 73, inject_excluded_mode=True
    )
    res_73_excl = reduce_b8b_synthetic_control_from_acyclic_manifest(
        completed_tasks, full_bulk_gates, m_73_ex, ms_73_ex, s_73_ex, c_73_ex
    )
    assert res_73_excl["synthetic_control_verdict"] == "BULK_73MOD_KKLT_CERTIFIED_LINK4_EXCLUDED"
    assert res_73_excl["synthetic_gate_5_credit"] == "EXCLUDED"

    # 3c) Synthetic 105-mod KS_106_4_17 R19 bundle: REJECTED by production reducer (#9100), verified by synthetic control!
    m_105_ok, ms_105_ok, s_105_ok, c_105_ok = _build_synthetic_bundle(
        ks106_rec["mark_id"], ks106_rec["primal_fan_sha256"], ks106_rec["S_type"], ks106_rec["source_handoff_sha256"],
        "KS_106_4_17", 106, 105, inject_excluded_mode=False
    )
    prod_rejected_synth_105 = False
    try:
        reduce_b8b_from_acyclic_manifest(completed_tasks, full_bulk_gates, m_105_ok, ms_105_ok, s_105_ok, c_105_ok)
    except ValueError:
        prod_rejected_synth_105 = True
    assert prod_rejected_synth_105 is True

    res_105_surv = reduce_b8b_synthetic_control_from_acyclic_manifest(
        completed_tasks, full_bulk_gates, m_105_ok, ms_105_ok, s_105_ok, c_105_ok
    )
    assert res_105_surv["synthetic_control_verdict"] == "FULL_C1_C2_LINK4_SURVIVES_DAY0"

    # 3d) Synthetic 104-mode header-spoof (h11=105 vs pinned 106) truncation MUST FAIL CLOSED (#4067/#4273)
    m_104_bad, ms_104_bad, s_104_bad, c_104_bad = _build_synthetic_bundle(
        ks106_rec["mark_id"], ks106_rec["primal_fan_sha256"], ks106_rec["S_type"], ks106_rec["source_handoff_sha256"],
        "KS_106_4_17", 105, 104, inject_excluded_mode=False
    )
    truncation_rejected = False
    truncation_error = ""
    try:
        reduce_b8b_synthetic_control_from_acyclic_manifest(
            completed_tasks, full_bulk_gates, m_104_bad, ms_104_bad, s_104_bad, c_104_bad
        )
    except ValueError as exc:
        truncation_rejected = True
        truncation_error = str(exc)
    assert truncation_rejected is True

    # 3d-ii) Direct 104-of-105-row incomplete mode ledger under correct h11=106 (#9143) MUST hold Gate 5 OPEN!
    m_104_row, ms_104_row, s_104_row, c_104_row = _build_synthetic_bundle(
        ks106_rec["mark_id"], ks106_rec["primal_fan_sha256"], ks106_rec["S_type"], ks106_rec["source_handoff_sha256"],
        "KS_106_4_17", 106, 104, inject_excluded_mode=False
    )
    res_104_of_105 = reduce_b8b_synthetic_control_from_acyclic_manifest(
        completed_tasks, full_bulk_gates, m_104_row, ms_104_row, s_104_row, c_104_row
    )
    assert res_104_of_105["acyclic_manifest_audit"]["full_mode_ledger"] is False
    assert res_104_of_105["acyclic_manifest_audit"]["n_mode_rows"] == 104
    assert res_104_of_105["acyclic_manifest_audit"]["expected_bulk_modes"] == 105
    assert res_104_of_105["synthetic_control_verdict"] == "BULK_73MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN"
    assert res_104_of_105["synthetic_gate_5_credit"] == "OPEN"

    # 3e) Exact-rational BHSR binary64-indistinguishable exclusion & quench edge controls (#3175/#3248/#3637/#4433)
    f_ex_lo = "43183203011870.9882660889040716324122002739"
    f_ex_hi = "43183203011870.9882660889040716324322002739"
    q_lo = "451886461784.481345479206084931754635811727"
    q_eq = "451886461784.481345479206084931764635811727"
    q_hi = "451886461784.481345479206084931774635811727"
    assert float(f_ex_lo) == float(f_ex_hi)
    assert float(q_lo) == float(q_eq) == float(q_hi)
    bhsr_edges = {
        "exclusion_below_2fCD": evaluate_bhsr_exact_rational("6.5e-13", f_ex_lo)["status"],
        "exclusion_above_2fCD": evaluate_bhsr_exact_rational("6.5e-13", f_ex_hi)["status"],
        "quench_below_Q": evaluate_bhsr_exact_rational("6.5e-13", q_lo)["status"],
        "quench_exact_Q": evaluate_bhsr_exact_rational("6.5e-13", q_eq)["status"],
        "quench_above_Q": evaluate_bhsr_exact_rational("6.5e-13", q_hi)["status"],
    }
    assert bhsr_edges == {
        "exclusion_below_2fCD": "OPEN",
        "exclusion_above_2fCD": "EXCLUDED_95",
        "quench_below_Q": "WITHIN_SCREEN",
        "quench_exact_Q": "WITHIN_SCREEN",
        "quench_above_Q": "OPEN",
    }

    # 3f) Exact nonlinear Fourier+tube isolation (#4478), binomial cone (#4330/#4485), Chebyshev (#4363),
    #     saxion KKT (#3698), & conservative tube energy barriers (#4616/#4625/#4666/#4668)
    iso_4478 = certify_divisor_coord_fourier_isolation_exact(
        [([1, 0], -3, 0), ([0, 100], Fraction(-1, 10000), 0)],
        [[1, 0], [0, 1]],
        [1, 0],
        s_variation_L1=0,
        T_forced=3,
        u0_forced=Fraction(1, 20),
        u_budget_forced=Fraction(1, 10),
        y0_H0_sq_forced=0,
        ydot0_G_sq_forced=Fraction(1, 400),
    )
    iso_pos = certify_divisor_coord_fourier_isolation_exact(
        [([1, 0], -3, 0), ([0, 1], -1, 0)],
        [[1, 0], [0, 1]],
        [1, 0],
        s_variation_L1=0,
        T_forced=3,
        u0_forced=Fraction(1, 4),
        u_budget_forced=Fraction(1, 2),
        y0_H0_sq_forced=0,
        ydot0_G_sq_forced=Fraction(1, 16),
    )
    binom_ok = certify_binomial_bucket_from_terms_exact(
        [[1]], [1], [([99], -1), ([101], 3), ([103], -3), ([105], 1)], [102], [2], 3, Fraction(1, 2), 0, 1, 102, 2
    )
    cheb_ok = certify_cosine_even_moment_and_chebyshev_tube_exact(
        [([1], -270), ([2], 27), ([3], -2)], H0_spec=[[1]], d_radius=Fraction(1, 2), max_even_m=3
    )
    sax_ok = certify_divisor_coord_saxion_exact(
        G_s=[[1]],
        H_s=[[100]],
        C_vec=[Fraction(1, 100)],
        g_prime_vec=[Fraction(1, 1000)],
        m_ax_sq=Fraction(1, 100),
        lambda_frozen=Fraction(-1),
    )
    bar_iso = certify_conservative_tube_energy_barriers_exact(
        V0=1, E0=Fraction(1, 2), d_radius=Fraction(1, 4), kappa_iso=1, Q_iso=4
    )
    bar_rad = certify_conservative_tube_energy_barriers_exact(
        V0=2,
        E0=2,
        d_radius=Fraction(1, 2),
        K_mat=[[1, 0], [0, 100]],
        H0_spec=[[1, 0], [0, 1]],
        F_vec=[0, 2],
        s_proc_lambda=Fraction(-1, 2),
        boundary_type="radial_sphere",
    )
    bar_iso_rad = certify_conservative_tube_energy_barriers_exact(
        V0=2,
        E0=Fraction(33, 16),
        d_radius=Fraction(1, 2),
        kappa_iso=1,
        Q_iso=0,
        boundary_type="radial_sphere",
    )
    bar_psd_ok = certify_conservative_tube_energy_barriers_exact(
        V0=2,
        E0=Fraction(21, 10),
        d_radius=Fraction(1, 2),
        K_mat=[[1, 0], [0, 100]],
        H0_spec=[[1, 0], [0, 1]],
        F_vec=[0, 2],
        s_proc_lambda=-1,
        boundary_type="radial_sphere",
    )
    bar_psd_bad = certify_conservative_tube_energy_barriers_exact(
        V0=2,
        E0=Fraction(21, 10),
        d_radius=Fraction(1, 2),
        K_mat=[[1, 0], [0, 100]],
        H0_spec=[[1, 0], [0, 1]],
        F_vec=[Fraction(1, 1 << 80), 2],
        s_proc_lambda=-1,
        boundary_type="radial_sphere",
    )
    eps24 = Fraction(1, 1 << 24)
    iso_4951_missing_ft = certify_divisor_coord_fourier_isolation_exact(
        [([1, 0], -3, 0), ([0, 1], -1, eps24), ([1, 1], 0, -eps24 / 2), ([1, -1], 0, eps24 / 2)],
        [[1, 0], [0, 1]],
        [1, 0],
    )
    iso_4959_partial_ft = certify_divisor_coord_fourier_isolation_exact(
        [([1, 0], -3, 0), ([0, 1], -1, 0)],
        [[1, 0], [0, 1]],
        [1, 0],
        d_tube_nonlinear=Fraction(1, 2),
    )
    assert iso_4478["finite_time_trajectory_certified"] is False
    assert iso_pos["finite_time_trajectory_certified"] is True
    assert binom_ok["derivative_sq_upper_exact"] == Fraction(10431)
    assert cheb_ok["chebyshev_abs_bound_exact"] == Fraction(9, 64)
    assert sax_ok["steady_state_decoupling_pass"] is True
    assert bar_iso["barrier_certified"] is True and bar_iso["margin_exact"] == Fraction(33, 1088)
    assert bar_rad["barrier_certified"] is True and bar_rad["margin_exact"] == Fraction(135, 3184)
    assert bar_iso_rad["barrier_certified"] is True and bar_iso_rad["margin_exact"] == Fraction(1, 32)
    assert bar_iso_rad["s_proc_lambda_exact"] == Fraction(-3, 4)
    assert bar_psd_ok["barrier_certified"] is True and bar_psd_ok["margin_exact"] == Fraction(19, 3960)
    assert bar_psd_bad["barrier_certified"] is False and bar_psd_bad["rhs_in_range"] is False
    assert iso_4951_missing_ft["decisive_certificate"] is False
    assert iso_4959_partial_ft["decisive_certificate"] is False

    payload: dict[str, Any] = {
        "schema": "wave25_B8b_task_h4_v1",
        "task_id": "H4",
        "physical_candidate_link4_gate_reduction": {
            "classification": "PHYSICAL_VERDICT_FAIL_CLOSED",
            "physical_bulk_kklt_vacuum_available_on_74_4": False,
            "fabricated_proxy_spectrum_used": False,
            "physics_gates": physical_gates,
            "verdict_output": physical_verdict,
            "production_acyclic_manifest_verdict_matches": prod_phys_res["verdict"] == physical_verdict["verdict"],
            "upstream_evidence_sha256": {
                "h1_calibration.json": phys_evidence_shas["h1_calibration"],
                "h2_nullspace_and_farkas.json": phys_evidence_shas["h2_nullspace_and_farkas"],
                "h3_kklt_hessian_and_obstruction.json": phys_evidence_shas["h3_kklt_hessian_and_obstruction"],
                "b8a_chambers_for_b8b.json": phys_evidence_shas["b8a_chambers_for_b8b"],
                "c3_bbhl_alpha_prime_control.json": phys_evidence_shas["b8c_c3_bbhl_control"],
            },
            "open_scope_not_closed_by_this_obstruction": [
                "Non-ambient Noether-Lefschetz flux on KS_74_4_28 R69 D_96 (rank-13 {160,40,10} glue coset with -F^2 >= 2) paired with X-B6b w[2] (c0_init=10, tau_re=10.000163, relative phase (s2-s1)Re(tau)=1/2, g_s=0.119450, |W_0|=3.214e-4).",
                "Full-rank (105/105 on P2/dP0 rows R19/R30, ker(q)=0, smooth K3 O7; dP1/F0 rows remain 104/105) KS_106_4_17 105-modulus Kahler/Hessian stabilization & same-sign Re(tau)!=0 racetracks.",
                "Non-SUSY (D_I W != 0) or non-neutral / mobile-divisor instanton completions (noting chi > 0 => xi_BBHL < 0 obstructs standard LVS).",
            ],
        },
        "synthetic_pipeline_verification_controls": {
            "classification": SYNTHETIC_CONTROL_CLASSIFICATION,
            "control_only": True,
            "production_verdict_claimed": False,
            "code_pinned_upstream_geometry_registry_size": len(reg),
            "production_trust_boundary_controls_9100": {
                "production_rejects_synthetic_73mod_bundle": prod_rejected_synth_73,
                "production_rejects_synthetic_105mod_bundle": prod_rejected_synth_105,
                "production_rejects_spoofed_base_physics_gates": prod_rejected_spoofed_gates,
                "production_accepts_physical_fail_closed_manifest": prod_phys_res["gate_5_credit"] == "OPEN",
            },
            "r11_73mod_synthetic_survives_day0_verdict": res_73_surv["synthetic_control_verdict"],
            "r11_73mod_synthetic_single_mode_exclusion_veto_verdict": res_73_excl["synthetic_control_verdict"],
            "ks106_105mod_synthetic_survives_day0_verdict": res_105_surv["synthetic_control_verdict"],
            "ks106_104mod_header_spoof_truncation_rejected": truncation_rejected,
            "ks106_104mod_header_spoof_truncation_error": truncation_error,
            "ks106_104of105_row_incomplete_ledger_held_open_9143": (
                res_104_of_105["acyclic_manifest_audit"]["full_mode_ledger"] is False
                and res_104_of_105["synthetic_gate_5_credit"] == "OPEN"
            ),
            "ks106_104of105_row_incomplete_ledger_verdict": res_104_of_105["synthetic_control_verdict"],
            "exact_rational_bhsr_edges": bhsr_edges,
            "exact_h4_dynamical_controls": {
                "voxel_4478_nonlinear_escape_rejected": not iso_4478["finite_time_trajectory_certified"],
                "voxel_4478_linearized_flag_separated": bool(iso_4478["linearized_axis_response_pass"]),
                "positive_nonlinear_tube_certified": bool(iso_pos["finite_time_trajectory_certified"]),
                "nonzero_force_missing_ft_4951_5313_rejected": not iso_4951_missing_ft["decisive_certificate"],
                "partial_ft_spec_4959_rejected": not iso_4959_partial_ft["decisive_certificate"],
                "binomial_4330_4485_deriv_sq_exact": str(binom_ok["derivative_sq_upper_exact"]),
                "chebyshev_4363_abs_bound_exact": str(cheb_ok["chebyshev_abs_bound_exact"]),
                "saxion_kkt_3698_pass": bool(sax_ok["steady_state_decoupling_pass"]),
                "isotropic_face_barrier_4616_4625_margin_exact": str(bar_iso["margin_exact"]),
                "isotropic_radial_sphere_4936_4970_margin_exact": str(bar_iso_rad["margin_exact"]),
                "signed_radial_schur_4668_margin_exact": str(bar_rad["margin_exact"]),
                "singular_psd_schur_4679_4992_margin_exact": str(bar_psd_ok["margin_exact"]),
                "singular_psd_out_of_range_4693_4992_rejected": not bar_psd_bad["barrier_certified"],
            },
        },
        "h4_summary": {
            "physical_verdict": physical_verdict["verdict"],
            "gate_5_credit": physical_verdict["gate_5_credit"],
            "all_synthetic_link4_and_h4_controls_passed": True,
        },
    }

    if write_output:
        out_path = LANE_DIR / "results" / "h4_link4_screen_and_controls.json"
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(dumps_strict_json(payload), encoding="utf-8")
    return payload


if __name__ == "__main__":
    out = run_task_h4(write_output=True)
    print(
        "H4 PASS:",
        f"physical_verdict={out['h4_summary']['physical_verdict']}",
        f"| gate_5_credit={out['h4_summary']['gate_5_credit']}",
        f"| registry={out['synthetic_pipeline_verification_controls']['code_pinned_upstream_geometry_registry_size']}",
        "| all synthetic Link 4 & H4 controls verified!",
    )
