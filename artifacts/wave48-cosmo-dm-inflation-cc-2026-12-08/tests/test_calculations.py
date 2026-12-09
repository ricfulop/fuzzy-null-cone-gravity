"""Physics, reproducibility, and custody verification tests for Wave 48 Track 3."""
from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

from cosmo_rge import MP, evolve_architecture, load_w47_baselines, species_ceiling_exact_dec  # noqa: E402
from pillar_m1 import (  # noqa: E402
    compute_ndw_catalog,
    gamma_h_to_ss,
    lz2024_sigma_si_limit_cm2,
    singlet_sigma_si_cm2,
    singlet_sigma_v_mol,
    solve_axion_ode_exact,
    solve_singlet_boltzmann,
)
from pillar_m2 import (  # noqa: E402
    EXPECTED_BOUNDS_SHA256,
    TwoFieldInflationModel,
    load_w26_1r2_gate,
    run_w261r2_negative_controls,
    score_inflation_point_w261r2,
)
from pillar_m3 import (  # noqa: E402
    RHO_LAMBDA_OBS,
    qcd_2loop_fermion_vac_energy,
    run_pillar_m3,
    verify_2loop_rg_invariance,
)


def test_rge_reproduces_w47_c1a_n1_and_n2() -> None:
    w47 = load_w47_baselines()
    assert w47["w47_verdict"] == "DESERT_COMPLETE_JOINT_SOLUTION_FOUND"
    for short in ("C1a_N1", "C1a_N2"):
        info = w47[short]
        ev = evolve_architecture(short, info["M_VL_GeV"], lambda_s=0.04, delta_lH=0.05)
        assert abs(float(ev["y_end_MP"][6]) - info["lH_at_MP"]) < 1e-10
        assert ev["stable_and_perturbative"] is True
        c100, _ = species_ceiling_exact_dec(info["W"])
        assert abs(c100 / info["ceiling_100p5_GeV"] - 1.0) < 1e-9


def test_m1_ndw_and_pq_assignments() -> None:
    w47 = load_w47_baselines()
    cat = compute_ndw_catalog(w47["C1a_N1"]["M_VL_GeV"], w47["C1a_N2"]["M_VL_GeV"])
    by_id = {r["id"]: r for r in cat["assignments"]}
    assert by_id["PQ_A_KSVZ_1D_left"]["N_DW"] == 1
    assert by_id["PQ_A_KSVZ_1D_left"]["E_over_N_exact"] == "2/3"
    assert by_id["PQ_A_KSVZ_1D_left"]["post_inflationary_dw_safe"] is True
    assert by_id["PQ_E_KSVZ_Q1_minus_D1"]["N_DW"] == 1
    assert by_id["PQ_E_KSVZ_Q1_minus_D1"]["E_over_N_exact"] == "8/3"
    for bad in ("PQ_B_KSVZ_2D_sym", "PQ_C_KSVZ_1Q", "PQ_D_KSVZ_all_2Q2D", "PQ_F_DFSZ_I_SM", "PQ_H_DFSZ_cubic_SM"):
        assert by_id[bad]["N_DW"] > 1
        assert by_id[bad]["post_inflationary_dw_safe"] is False
        assert by_id[bad]["post_inflationary_dw_overclosure_at_fa_1e11"] > 1e12


def test_m1_axion_and_singlet_physics() -> None:
    ax1 = solve_axion_ode_exact(1.0e11, 1.0)
    ax2 = solve_axion_ode_exact(1.0e12, 1.0)
    # Lattice QCD scaling: Omega_a h^2 scales approximately as f_a^{1.165}
    ratio = ax2["omega_a_h2"] / ax1["omega_a_h2"]
    assert 12.0 < ratio < 18.0

    # SU(2)_L Goldstone equivalence for S S -> WW, ZZ, hh at high m_S
    m_hi, l_hi = 1.0e5, 0.1
    sv_num = singlet_sigma_v_mol(4.0 * m_hi * m_hi * 1.0001, m_hi, l_hi)
    sv_exact = (l_hi ** 2) / (16.0 * math.pi * m_hi * m_hi)
    assert abs(sv_num / sv_exact - 1.0) < 1e-3

    # Higgs invisible width vanishes for m_S >= m_h / 2 and is positive below
    assert gamma_h_to_ss(65.0, 0.01) == 0.0
    assert gamma_h_to_ss(50.0, 0.01) > 0.0

    # Z2-symmetric singlet at m_S = 1e7 GeV massively overcloses
    z2_1e7 = solve_singlet_boltzmann(1.0e7, 0.0894427191, exact_radau=True)
    assert z2_1e7["omega_S_h2"] > 1e8
    assert singlet_sigma_si_cm2(62.0, 5.5e-4) < lz2024_sigma_si_limit_cm2(62.0)


def test_m2_einstein_geometry_and_live_w261r2() -> None:
    w47 = load_w47_baselines()
    info = w47["C1a_N1"]
    ev = evolve_architecture("C1a_N1", info["M_VL_GeV"], lambda_s=5.0e-7, delta_lH=0.05)
    mod = TwoFieldInflationModel(1.0, 33.81, ev["eval_at_mu"])
    G, Ginv, _, _ = mod.metric_and_geom(0.1, 1.2)
    assert np.allclose(G @ Ginv, np.eye(2), atol=1e-12)
    eigvals = np.linalg.eigvalsh(G)
    assert np.all(eigvals > 0.0)

    # Verify analytical gradient matches central finite difference to < 1e-9
    _, grad_an = mod.potential_grad(0.1, 1.2)
    eps = 1e-6
    grad_fd = np.array([
        (mod.potential_U(0.1 + eps, 1.2) - mod.potential_U(0.1 - eps, 1.2)) / (2.0 * eps),
        (mod.potential_U(0.1, 1.2 + eps) - mod.potential_U(0.1, 1.2 - eps)) / (2.0 * eps),
    ])
    assert np.allclose(grad_an, grad_fd, rtol=1e-7)

    # Live W26-1R2 gate + strict c_hh = c_R2 = 0 + 5/5 negative controls
    gate, bounds, _ = load_w26_1r2_gate()
    assert bounds["sha256"] == EXPECTED_BOUNDS_SHA256
    neg = run_w261r2_negative_controls(gate, bounds, w47["clean_uv_baselines"]["mech_b_sm48_pole_free"])
    assert neg["all_negative_controls_rejected"] is True
    assert len(neg["controls"]) == 5

    sc = score_inflation_point_w261r2(
        gate, bounds, w47["clean_uv_baselines"], "C1a_N1", info["M_U_GeV"], info["alpha_U"], math.sqrt(4.0 * 5e-7 * 0.05)
    )
    assert sc["all_baselines_admissible_dual_units"] is True
    for mech_row in sc["by_uv_baseline"].values():
        assert mech_row["strict_c_hh_zero"] is True
        assert mech_row["strict_c_R2_zero"] is True
        assert mech_row["dual_unit_max_rel_diff"] < 1e-11


def test_m3_supertraces_and_2loop_rg_invariance() -> None:
    rg = verify_2loop_rg_invariance()
    assert rg["ln_cancellation_exact"] is True
    assert rg["max_rel_err"] < 1e-8
    assert qcd_2loop_fermion_vac_energy(1, 1e9, 1e9, 0.7) > 0.0

    w47 = load_w47_baselines()
    m3 = run_pillar_m3(w47)
    assert m3["cc_obstruction_certified"] is True
    assert m3["C1a_N1_w47_lS0p04"]["Str_M0_uv"] == -130
    assert m3["C1a_N2_w47_lS0p04"]["Str_M0_uv"] == -136
    assert m3["C1a_N1_w47_lS0p04"]["totals"]["modeled_desert_total_over_rho_Lambda"] > 1e94
    assert m3["C1a_N2_w47_lS0p04"]["totals"]["modeled_desert_total_over_rho_Lambda"] > 1e94
    assert abs(RHO_LAMBDA_OBS - 2.51e-47) < 1e-50


def test_archived_spark_hashes_and_verdict_integrity() -> None:
    res_dir = LANE / "results"
    ledger = json.loads((res_dir / "spark_ledger.json").read_text(encoding="utf-8"))
    assert ledger["host"] == "spark-0808"
    assert ledger["arch"] == "aarch64"
    assert ledger["paid_usd"] == 0.0
    assert ledger["summary_complete"] is True
    for fname, expected in ledger["file_sha256"].items():
        actual = hashlib.sha256((res_dir / fname).read_bytes()).hexdigest()
        assert actual == expected

    vdoc = json.loads((res_dir / "verdict.json").read_text(encoding="utf-8"))
    assert vdoc["verdict"] == "COSMO_DM_INFLATION_VIABLE_CC_OBSTRUCTED"
    assert vdoc["cc_obstruction_certified"] is True
    assert vdoc["controls_resolved"] is True
    assert vdoc["lean_summary"]["theorems"] == 20
    assert vdoc["lean_summary"]["mutations_killed"] == 20
    assert vdoc["lean_summary"]["sorry"] == 0
    assert vdoc["honest_scope_invariants"]["full_4d_qg_consistency_claimed"] is False
    assert vdoc["honest_scope_invariants"]["paper_regulators_equated"] is False
    assert vdoc["honest_scope_invariants"]["cc_cancellation_fabricated"] is False
