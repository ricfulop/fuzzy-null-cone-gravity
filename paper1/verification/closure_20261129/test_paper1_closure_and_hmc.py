#!/usr/bin/env python3
"""Unified local pytest verification suite for Paper I Part 1 (oblate closure)
and Part 3 (S_FSG audit + distinct reduced-TT HMC 1-loop observable map).

Safe for local execution: NEVER launches Modal GPU jobs.
"""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pytest
import torch

HERE = Path(__file__).resolve().parent
PAPER1_ROOT = HERE.parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import paper1_constraint_closure as closure
import paper1_hmc_bridge as bridge
import hmc_oneloop_observable_map as omap


EXPECTED_ARCHIVED_FSG_SHA256 = (
    "ec70f8e4cc658bcf707a0c5132596b8296fec8db89da48e8d0a2421110af5610"
)


def test_part1_certified_closure_replay_and_artifacts():
    """Replay certified Part 1 interval closure at r0=3/2, eps=1/100 and check
    agreement with saved paper1_constraint_closure_results.json."""
    res = closure.run_all()
    assert res["cross_method_agreement"]["passed"] is True
    assert res["cross_method_agreement"]["Omega_01_rel_diff"] < 1e-14
    assert res["cross_method_agreement"]["W3_rel_diff"] < 1e-14

    cfg = res["certified_iv_operator_closure"]["configuration_branch"]
    mom = res["certified_iv_operator_closure"]["nonzero_momentum_branch"]
    gr = res["certified_iv_operator_closure"]["compact_invariant_graph_test"]

    assert cfg["Delta_0"]["certified_sign"] == -1
    assert -5.292 < cfg["Delta_0"]["mid"] < -5.291
    assert cfg["Omega_01"]["certified_sign"] == 1
    assert 266.855 < cfg["Omega_01"]["mid"] < 266.856
    assert cfg["W3_Delta_0_1_2"]["certified_sign"] == 1
    assert cfg["W3_Delta_0_1_2"]["mid"] > 4.7e5
    assert cfg["W4_Delta_0_1_2_3"]["certified_sign"] == 1
    assert cfg["W4_Delta_0_1_2_3"]["mid"] > 1.0e10

    assert mom["det_v0_v1_v2_3x3"]["certified_sign"] == 1
    assert mom["det_v0_v1_v2_3x3"]["mid"] > 5.8e24
    assert mom["W4_v0_v1_v2_v3_lambda"]["certified_sign"] == 1
    assert mom["W4_v0_v1_v2_v3_lambda"]["mid"] > 2.0e38
    assert mom["combined_phase_space_codim_E4_x_E4p"] == 8

    coeffs = gr["operator_coefficients_at_3_over_2"]
    for m in range(4):
        assert coeffs[f"A_{m}"]["strictly_nonzero"] is True
    for m in range(4, 7):
        assert coeffs[f"A_{m}"]["certified_sign"] == 0
    assert gr["shift_invariance_passed"] is True
    assert gr["graph_identity_falsified_at_r0_3_over_2"] is True

    saved = json.loads((HERE / "paper1_constraint_closure_results.json").read_text())
    assert abs(saved["certified_iv_operator_closure"]["configuration_branch"]["W4_Delta_0_1_2_3"]["mid"]
               - cfg["W4_Delta_0_1_2_3"]["mid"]) < 1e-3


def test_archived_s_fsg_untouched_and_mismatches_verified():
    """Ensure archived modal_fsg_hmc.py is bit-for-bit untouched and exhibits all
    audited Einstein vertex/symmetry mismatches while S_redTT_HMC matches."""
    fsg_sha = hashlib.sha256((PAPER1_ROOT / "verification/modal_fsg_hmc.py").read_bytes()).hexdigest()
    assert fsg_sha == EXPECTED_ARCHIVED_FSG_SHA256

    audit = bridge.audit_archived_s_fsg_vs_einstein()
    assert len(audit["s_fsg_per_N_measurements"]) == 3
    for row in audit["s_fsg_per_N_measurements"]:
        assert row["phi_quad_coeff_T20_per_site"] > 0.0
        assert abs(row["phi_quad_coeff_T20_per_site"] - row["phi_quad_coeff_exact"]) < 1e-9
        assert row["u1_invariance_residual"] < 1e-13
        assert row["z_cubic_asymmetry"] < 1e-14
        assert row["z_quartic_bare_deviation"] < 1e-13
        assert row["mixed_V_phi_zz_rel_err"] < 1e-7
        assert row["dewitt_vs_ultralocal_Z_jacobian_residual"] < 1e-12

    m3 = audit["continuum_einstein_m3_benchmark"]["redtt_r3_match"]
    assert m3["complex_rel_err"] < 1e-13
    assert abs(m3["tamper_u1_zero_rel_err"] - 1.0) < 1e-12
    assert abs(m3["tamper_flipped_sign_rel_err"] - 2.0) < 1e-12


def test_redtt_gauge_vertices_positivity_and_tampers():
    """Verify exact TT isometry, zero aliasing, Taylor vertex matching, positivity
    bound S/S_quad >= 0.5 across 6 orders of magnitude, and negative tampers."""
    eng6 = bridge.RedTTHMCEngine(Nt=2, k_max=1, L=6, kappa=0.1, w0=0.5, device="cpu")
    eng12 = bridge.RedTTHMCEngine(Nt=2, k_max=1, L=12, kappa=0.1, w0=0.5, device="cpu")
    map12 = {tuple(int(v) for v in kv): idx for idx, kv in enumerate(eng12.k_vecs.numpy())}
    perm = [map12[tuple(int(v) for v in kv)] for kv in eng6.k_vecs.numpy()]

    torch.manual_seed(17)
    u6 = 0.25 * torch.randn((1, 2, eng6.M, 2, 2), dtype=torch.float64)
    u12 = torch.zeros_like(u6)
    for i6, i12 in enumerate(perm):
        u12[:, :, i12] = u6[:, :, i6]
    c6 = eng6.action_components(u6)
    c12 = eng12.action_components(u12)
    for key in ("S_kin_quad", "S_pot_quad", "V3_sum", "V4_sum", "V4_lich_sum"):
        rel = abs(c6[key].item() - c12[key].item()) / max(1e-12, abs(c12[key].item()))
        assert rel < 1e-13

    res = bridge.verify_vertex_and_tamper_suite()
    assert res["all_passed"] is True
    assert res["taylor_vertex_matching"]["V3_rel_err"] < 1e-7
    assert res["taylor_vertex_matching"]["V4_rel_err"] < 1e-5
    assert res["taylor_vertex_matching"]["T4_sl3_kinetic_rel_err"] < 1e-6

    eng = bridge.RedTTHMCEngine(Nt=4, k_max=1, L=6, kappa=0.5, w0=0.5, device="cpu")
    torch.manual_seed(314)
    u_base = torch.randn((4, eng.Nt, eng.M, 2, 2), dtype=torch.float64)
    for scale in (1e-4, 1e-1, 10.0, 1e3):
        for sgn in (+1.0, -1.0):
            comps = eng.action_components(sgn * scale * u_base)
            assert float((comps["S_total"] / comps["S_quad_total"]).min().item()) >= 0.5 - 1e-12


def test_exact_oneloop_autograd_wick_and_tampers():
    """Verify exact 4-diagram 1-loop self-energy against direct torch.autograd,
    Gaussian connected Wick check, diagram signs, and OS RP tamper rejection."""
    ag = omap.verify_oneloop_against_direct_autograd(Nt=4, k_max=1, L=6)
    assert ag["all_exact_checks_passed"] is True
    assert ag["max_abs_err_curv_tadpole"] < 1e-12
    assert ag["max_abs_err_lich_tadpole"] < 1e-13
    assert ag["max_abs_err_sunset"] < 1e-12
    assert ag["max_abs_err_kin_tadpole"] < 1e-13
    assert ag["gaussian_connected_wick_check"]["z_score"] < 3.5

    eng = bridge.RedTTHMCEngine(Nt=12, k_max=1, L=6, kappa=0.05, w0=0.5, device="cpu")
    ol = omap.compute_exact_oneloop_self_energy(eng)
    pred = omap.predict_correlator_at_kappa(ol, 0.05)
    G_dyson = np.array(pred["per_shell"]["1"]["G_dyson_1loop"], dtype=np.float64)
    rng = np.random.default_rng(123)
    C_chains = G_dyson[None, :] + 1e-6 * rng.standard_normal((16, 12))
    C_chains = 0.5 * (C_chains + C_chains[:, [0] + list(range(11, 0, -1))])
    rp = omap.analyze_reflection_positivity_and_tampers(C_chains)
    for mat_name in ("H_site", "H_link", "M_toeplitz", "H_site_sub", "H_link_sub"):
        assert rp["matrices"][mat_name]["psd_within_3sigma"] is True
    assert rp["negative_tampers"]["stelle_unit_ghost_detected_3sigma"] is True
    assert rp["negative_tampers"]["alternating_sign_detected"] is True


def test_cpu_hmc_smoke_and_fuzzy_s2n_compatibility():
    """Verify local CPU FAHMC smoke test and fuzzy-S^2_N O(1/N^2) compatibility
    plus unsymmetrized O(1/N) tamper detection."""
    hmc_int = omap.run_observable_hmc_ensemble(
        Nt=8, k_max=1, L=6, kappa=0.08, w0=0.5,
        n_chains=8, n_warmup=25, n_meas=50, n_steps=6, init_eps=0.14, seed=402, device="cpu", verbose=False,
    )
    d = hmc_int["diagnostics"]
    assert d["acceptance_rate"] > 0.65
    assert 0.85 < d["creutz_exp_neg_dH"] < 1.15
    assert abs(d["schwinger_dyson_mean"] - 1.0) < 0.06
    assert d["strict_positivity_bound_satisfied"] is True
    for mname in ("H_site", "H_link", "M_toeplitz"):
        assert hmc_int["reflection_positivity_shell1"]["matrices"][mname]["psd_within_3sigma"] is True
    disp = hmc_int["dispersion"]
    assert disp["1"]["omega_eff_dt01"] < disp["2"]["omega_eff_dt01"] < disp["3"]["omega_eff_dt01"]

    fz = omap.run_fuzzy_s2n_compatibility_audit(N_list=(6, 8, 12, 16, 24, 32))
    assert fz["verdict"]["all_five_vertices_O_1_over_N2"] is True
    assert fz["verdict"]["global_positive_lower_bound_preserved_all_N"] is True
    assert fz["verdict"]["unsymmetrized_tamper_has_O_1_over_N_parity_leakage"] is True
    assert fz["parity_symmetrized_rows"][-1]["div_rms"] < 4e-4
    assert fz["unsymmetrized_tamper_rows"][-1]["div_rms"] > 50.0 * fz["parity_symmetrized_rows"][-1]["div_rms"]


def test_archived_modal_gpu_artifacts_consistent():
    """Verify archived Modal A100 and 21x H100 results JSONs end-to-end."""
    a100 = json.loads((HERE / "modal_gpu_hmc_results.json").read_text())
    assert a100["interacting_gpu"]["config"]["device"] == "cuda"
    assert a100["interacting_gpu"]["acceptance_rate"] > 0.80
    assert abs(a100["interacting_gpu"]["schwinger_dyson_mean"] - 1.0) < 0.01

    h100 = json.loads((HERE / "results_hmc_map.json").read_text())
    assert len(h100["gpu_hmc_ensembles"]) == 9
    for r in h100["gpu_hmc_ensembles"]:
        assert r["config"]["device"] == "cuda"
        assert r["diagnostics"]["action_split_rhat"] < 1.01
        for mname in ("H_site", "H_link", "M_toeplitz", "H_site_sub", "H_link_sub"):
            assert r["reflection_positivity_shell1"]["matrices"][mname]["psd_within_3sigma"] is True
    cmp = h100["oneloop_vs_hmc_comparison"]
    ext = cmp["kappa_to_zero_extrapolation"]["all_mode_dt0"]
    assert abs(ext["z_intercept_vs_exact"]) < 2.0
    assert ext["rel_diff_intercept_vs_exact"] < 0.025
    row_005 = next(row for row in cmp["coupling_sweep"] if abs(row["kappa"] - 0.05) < 1e-9)
    assert abs(row_005["ablation_z_all_mode"]["ablation_no_sunset"]) > 70.0
    assert abs(row_005["ablation_z_all_mode"]["ablation_no_kin"]) > 10.0
    assert abs(row_005["ablation_z_all_mode"]["ablation_no_lich"]) > 6.0
    for k_key in ("0.050", "0.080"):
        assert cmp["w0_regulator_independence"][k_key]["all_mode_const_test"]["max_pairwise_z"] < 2.0
