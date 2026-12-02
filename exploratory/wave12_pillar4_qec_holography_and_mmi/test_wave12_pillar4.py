"""Verification test suite for Wave 12 Pillar 4: Holographic QEC, Petz Recovery, MMI, & Type II_1 JLMS.

Verifies live U_q(sl_2)_k / G_q > 0 / HaPPY [[5,1,3]] / Type II_1 crossed-product
identities, Module 4a-4c JSON results, offline Lean 4.36.0 theorems (0 sorry, 0 warnings,
clean axioms), Arial-only PDF fonts via pdffonts, strict JSON allow_nan=False,
banned-token guardrails, and report relative links.
"""

from __future__ import annotations

import csv
import json
import math
import os
import subprocess

import pytest

from common_pillar4_qec import (
    DECISIONS_TSV,
    FIG_DIR,
    LEAN_BIN,
    PILLAR4_DIR,
    assert_no_banned_tokens,
    build_uq_half_cell,
    check_no_nans,
    load_json,
    singlet_invariance_error,
    verify_pdf_arial_only,
)
from module4a_uq_diamond_qec_petz import (
    build_happy_513_encoder,
    build_multi_diamond_encoders,
    summarize_erasure_sweep,
)
from module4c_typeII1_clock_jlms_entropy import compute_ii1_relative_entropy_and_clock_channel


def test_uq_half_cell_metric_and_negative_control() -> None:
    """Verify live Paper II Wenzl-Kirillov G_q > 0 and naive Euclidean projection negativity."""
    import scipy.linalg as la

    hc4 = build_uq_half_cell(4)
    assert hc4["G_q_min_eig"] == pytest.approx(0.61721696, rel=1e-5)
    assert hc4["q2"] == pytest.approx(math.sqrt(3.0), rel=1e-12)
    naive_re_p0 = 0.5 * (hc4["P0_alg"] + hc4["P0_alg"].conj().T)
    assert float(min(la.eigvalsh(naive_re_p0))) < -0.05

    m4 = build_multi_diamond_encoders(4)
    assert singlet_invariance_error(m4["2d_6leg"]["V_raw_alg"], 6, 4) < 1e-14
    assert singlet_invariance_error(m4["4d_hyp10"]["V_raw_alg"], 10, 4) < 1e-14
    assert m4["4d_c4_8leg"]["uq_singlet_err"] < 1e-14
    assert m4["4d_k4_4leg"]["uq_singlet_err"] < 1e-14


def test_happy_513_live_positive_control() -> None:
    """Verify HaPPY [[5,1,3]] achieves exact 0 KL defect and F_Petz = 1 for all 1- and 2-edge erasures."""
    v_happy = build_happy_513_encoder()
    res = summarize_erasure_sweep(v_happy, n_legs=5, erase_sizes=(1, 2))
    assert res["isometry_err"] < 1e-14
    assert res["max_petz_cptp_err"] < 1e-14
    assert res["erasures"]["1_edge"]["max_eps_KL"] < 1e-14
    assert res["erasures"]["1_edge"]["min_F_Petz"] == pytest.approx(1.0, abs=1e-13)
    assert res["erasures"]["2_edge"]["max_eps_KL"] < 1e-14
    assert res["erasures"]["2_edge"]["min_F_Petz"] == pytest.approx(1.0, abs=1e-13)


def test_module4a_qec_convergence_and_capacity_collapse() -> None:
    """Check G_q^{1/2} isometricity, CPTP Petz (< 1e-13), 1/k convergence, and hyp vs sphere rank."""
    m4a = load_json(PILLAR4_DIR / "module4a_results.json")
    check_no_nans(m4a, "module4a_results")
    assert m4a["max_petz_cptp_err_all"] < 1e-13
    assert m4a["happy_513_positive_control"]["erasures"]["2_edge"]["min_F_Petz"] == pytest.approx(1.0, abs=1e-13)

    recs = m4a["k_sweep"]
    assert [r["k"] for r in recs] == ["4", "6", "8", "12", "16", "32", "inf"]

    # Monotonic 1-edge KL decrease and F_Petz -> 1 across k for 4v, 5v, 6v, 2d, 4d_hyp10
    for key in ("single_4valent", "single_5valent", "single_6valent_5d", "multi_2d_6leg_full", "multi_4d_hyp10_full"):
        eps_seq = [r[key]["erasures"]["1_edge"]["max_eps_KL"] for r in recs]
        f_seq = [r[key]["erasures"]["1_edge"]["min_F_Petz"] for r in recs]
        assert eps_seq == sorted(eps_seq, reverse=True), f"Non-monotonic eps_KL for {key}: {eps_seq}"
        assert f_seq == sorted(f_seq), f"Non-monotonic F_Petz for {key}: {f_seq}"
        assert f_seq[-1] == pytest.approx(1.0, abs=1e-12)
        assert max(r[key]["isometry_err"] for r in recs) < 1e-13

    # Naive non-G_q negative control strictly fails isometry & degrades KL by > 15x at k=4
    r4 = recs[0]
    assert r4["single_4valent"]["naive_non_Gq_isometry_err"] > 0.2
    assert (
        r4["single_4valent"]["naive_non_Gq_1edge_max_eps_KL"]
        > 15.0 * r4["single_4valent"]["erasures"]["1_edge"]["max_eps_KL"]
    )

    # 2-diamond complementary wedge & 4-diamond leaf-erasure recovery
    assert r4["multi_2d_6leg_q0_wedge"]["erase_complement_diamond_345"]["F_Petz"] > 0.996
    assert recs[-1]["multi_2d_6leg_q0_wedge"]["erase_complement_diamond_345"]["F_Petz"] == pytest.approx(1.0, abs=1e-12)
    assert recs[-1]["multi_4d_hyp10_q0_wedge"]["erase_leaf3_678"]["F_Petz"] == pytest.approx(1.0, abs=1e-12)

    # Hyperbolic full rank (16) vs Spherical loop capacity collapse (C4=12, K4=2)
    for r in recs:
        assert r["multi_4d_hyp10_full"]["rank"] == 16
        assert r["multi_4d_c4_spherical_8leg"]["rank"] == 12
        assert r["multi_4d_k4_spherical_4leg"]["rank"] == 2

    # 1/(k+2) convergence slope > 3.0
    fits = m4a["convergence_1_over_k_fits"]
    assert fits["single_4v_1edge_eps_KL"]["power_exponent_in_1_over_kp2"] > 3.0


def test_module4b_curvature_ssa_mmi_and_ghz_control() -> None:
    """Verify SSA >= 0 (< 1e-13), U_q singlet invariance, GHZ I_3 = +ln 2 control, and H^2 vs S^2 transition."""
    m4b = load_json(PILLAR4_DIR / "module4b_results.json")
    check_no_nans(m4b, "module4b_results")
    assert m4b["max_ssa_violation_nats"] < 1e-13
    assert m4b["max_uq_singlet_err_all"] < 1e-14

    ghz = m4b["ghz8_negative_control"]
    assert ghz["all_tripartitions"]["min_I3"] == pytest.approx(math.log(2.0), rel=1e-12)
    assert ghz["all_tripartitions"]["max_I3"] == pytest.approx(math.log(2.0), rel=1e-12)
    assert ghz["all_tripartitions"]["mmi_nonpos_fraction"] == 0.0

    haar = m4b["haar8_scrambling_benchmark"]
    assert haar["rt_accuracy"]["min_RT_minus_S_ln2"] < -1.0  # Haar violates RT bound

    for r in m4b["k_sweep"]:
        g = r["geometries"]
        # Hyperbolic H^2 fits bulk Hilbert space; Spherical S^2/dS collapses bulk capacity & degrades RT error
        assert g["H2_tree3_8leg"]["bulk_fits_in_boundary_code"] is True
        assert g["H2_tree4_10leg"]["bulk_fits_in_boundary_code"] is True
        assert g["S2_cube8_8leg"]["bulk_fits_in_boundary_code"] is False
        assert g["S2_cap6_8v"]["bulk_fits_in_boundary_code"] is False
        assert g["S2_cube8_8leg"]["rt_accuracy"]["mean_rel_err_ln2"] > g["H2_tree3_8leg"]["rt_accuracy"]["mean_rel_err_ln2"] + 0.08
        assert g["S2_cap6_8v"]["rt_accuracy"]["mean_rel_err_ln2"] > g["H2_tree3_8leg"]["rt_accuracy"]["mean_rel_err_ln2"] + 0.04

    # Finite-k non-factorizing G_q^{1/2} slack decays monotonically toward exact 0.0 at k -> inf
    slacks_h2 = [r["geometries"]["H2_tree3_8leg"]["rt_accuracy"]["min_RT_minus_S_ln2"] for r in m4b["k_sweep"]]
    assert slacks_h2 == sorted(slacks_h2)
    assert slacks_h2[-1] >= -1e-12

    rinf = m4b["k_sweep"][-1]["geometries"]
    assert rinf["H2_tree3_8leg"]["rt_accuracy"]["mean_rel_err_ln2"] < 0.09
    assert rinf["S2_cube8_8leg"]["rt_accuracy"]["mean_rel_err_ln2"] > 0.24
    assert rinf["S2_cap6_8v"]["rt_accuracy"]["mean_rel_err_ln2"] > 0.29


def test_module4c_typeII1_jlms_dpi_and_backreaction() -> None:
    """Verify Type II_1 trace=1 (< 1e-13), live quadrature, DPI, JLMS convergence, and outside-wedge locality."""
    import numpy as np

    # Live continuous quadrature spot-check
    rho_c = np.array([[0.75, 0.22], [0.22, 0.25]], dtype=np.complex128)
    sig_t = np.diag([0.45, 0.55]).astype(np.complex128)
    live = compute_ii1_relative_entropy_and_clock_channel([0.0, 1.2], rho_c, sig_t, beta=1.0, k_cl=28.0)
    assert live["tr_II1_rho_err"] < 1e-13
    assert live["tr_II1_sigma_err"] < 1e-13
    assert live["clock_cptp_err"] < 1e-13
    assert live["D_clock_marginal"] <= live["D_II1"] <= live["D_bare"]

    m4c = load_json(PILLAR4_DIR / "module4c_results.json")
    check_no_nans(m4c, "module4c_results")
    assert m4c["max_tr_II1_err"] < 1e-13
    assert m4c["max_clock_cptp_err"] < 1e-13
    assert m4c["max_dpi_violation"] < 1e-13
    assert m4c["max_petz_cptp_err"] < 1e-13

    # Check JLMS & Petz monotonic improvement across k_cl and k
    r4 = m4c["records"][0]["clock_sweep"]
    rinf = m4c["records"][-1]["clock_sweep"]
    d_jlms_vals_inf = [
        c["pairs"]["coherent_excited"]["subregions"]["wedge_A_012"]["delta_JLMS_total_vs_II1"]
        for c in rinf
    ]
    assert d_jlms_vals_inf == sorted(d_jlms_vals_inf, reverse=True)
    assert d_jlms_vals_inf[-1] < 0.002

    f_petz_vals_4 = [c["backreaction_petz_wedge_erase_345"]["F_Petz_dressed"] for c in r4]
    f_petz_vals_inf = [c["backreaction_petz_wedge_erase_345"]["F_Petz_dressed"] for c in rinf]
    assert f_petz_vals_4 == sorted(f_petz_vals_4)
    assert f_petz_vals_inf == sorted(f_petz_vals_inf)
    assert f_petz_vals_inf[-1] > 0.994

    from module4d_spin1_higher_bond_and_jlms_phase import (
        build_uq_spin1_cell,
        get_spin1_intertwiners,
        singlet_invariance_error_v1,
    )

    # Negative control: outside entanglement wedge A'={3,4,5} stays < 1e-3 at k=4 and < 1e-14 at k=inf
    assert r4[0]["pairs"]["coherent_excited"]["subregions"]["outside_wedge_Ap_345"]["D_boundary_dressed"] < 1e-3
    assert rinf[-1]["pairs"]["coherent_excited"]["subregions"]["outside_wedge_Ap_345"]["D_boundary_dressed"] < 1e-14
    del build_uq_spin1_cell, get_spin1_intertwiners, singlet_invariance_error_v1


def test_stage2_spin1_qec_h2_mmi_and_negative_control() -> None:
    """Verify live Spin-1 V_1 G_q > 0, dim Inv(V_1^4)=3, naive non-G_q failure, and H^2 RT/MMI scaling."""
    from module4d_spin1_higher_bond_and_jlms_phase import (
        build_uq_spin1_cell,
        get_spin1_intertwiners,
        singlet_invariance_error_v1,
    )

    c4 = build_uq_spin1_cell(4)
    assert c4["G_q_min_eig"] == pytest.approx(0.240537, rel=1e-4)
    assert c4["G_q_max_eig"] == pytest.approx(9.145762, rel=1e-4)
    assert c4["Gq_star_unitarity_err"] < 1e-13
    assert c4["naive_Re_P0_min_eig"] < -0.20

    t4_inf = get_spin1_intertwiners(4, None)
    assert t4_inf.shape == (81, 3)
    assert singlet_invariance_error_v1(t4_inf, 4, None) < 1e-14

    m4d = load_json(PILLAR4_DIR / "module4d_results.json")
    check_no_nans(m4d, "module4d_results")
    p1 = m4d["spin1_qec_and_h2_mmi"]
    assert p1["max_petz_cptp_err_all"] < 1e-13
    assert p1["max_uq_singlet_err_all"] < 1e-14
    assert p1["max_ssa_violation_nats"] < 1e-13

    recs = p1["k_sweep"]
    assert [r["k"] for r in recs] == ["4", "6", "8", "12", "16", "32", "inf"]

    # Monotonic convergence to F_Petz = 1.0 for 4v 3D, 4v opt-2D, 2-diam 9D, and q0 wedge
    f_4v3d = [r["spin1_4valent_3d"]["erasures"]["1_edge"]["min_F_Petz"] for r in recs]
    f_4v2d = [r["spin1_4valent_opt_2d"]["erasures_1edge"]["min_F_Petz"] for r in recs]
    f_2d9d = [r["spin1_2d_6leg_9d"]["erasures"]["1_edge"]["min_F_Petz"] for r in recs]
    f_q0 = [r["spin1_2d_6leg_9d"]["q0_wedge_erase_345"]["F_Petz"] for r in recs]
    for seq in (f_4v3d, f_4v2d, f_2d9d, f_q0):
        assert seq == sorted(seq)
        assert seq[-1] == pytest.approx(1.0, abs=1e-12)

    # Optimal 2D subcode drastically beats full 3D qutrit at finite k=4
    assert f_4v2d[0] > 0.998 and f_4v3d[0] < 0.96

    # Naive non-G_q negative control fails raw isometry at k=4 and degrades Euclidean eps_KL > 10x at k=32
    assert recs[0]["spin1_4valent_3d"]["naive_non_Gq_raw_isometry_err"] > 1.0
    assert (
        recs[-2]["spin1_4valent_3d"]["naive_non_Gq_euc_1edge_max_eps_KL"]
        > 10.0 * recs[-2]["spin1_4valent_3d"]["erasures"]["1_edge"]["max_eps_KL"]
    )

    # H^2 2-diamond 6-leg generic-bulk RT improvement & MMI lift vs chi=2 (k -> inf)
    cmp_inf = recs[-1]["h2_2d_6leg_comparison"]
    assert cmp_inf["spin1_rand12_mean"]["mean_RT_rel_err_ln3"] < 0.19
    assert cmp_inf["spin_half_rand12_mean"]["mean_RT_rel_err_ln2"] > 0.29
    assert cmp_inf["spin1_rand12_mean"]["mean_mmi_nonpos_fraction"] > cmp_inf["spin_half_rand12_mean"]["mean_mmi_nonpos_fraction"] + 0.05
    assert cmp_inf["spin1_opt"]["mean_RT_rel_err_ln_chi"] < cmp_inf["spin_half_hs"]["mean_RT_rel_err_ln_chi"]

    # Honest bounds: k=4 finite-k slack remains negative and Haar chi=3 violates RT bound
    assert recs[0]["h2_2d_6leg_comparison"]["spin1_opt"]["min_RT_minus_S_nats"] < -0.05
    assert p1["haar_chi3_benchmarks"]["6leg_729_rt_mmi"]["min_RT_minus_S_nats"] < -1.5
    assert p1["ghz6_chi3_negative_control"]["mmi_nonpos_fraction"] == 0.0
    assert p1["ghz6_chi3_negative_control"]["min_I3"] == pytest.approx(math.log(3.0), rel=1e-12)


def test_stage2_2d_jlms_phase_diagram_and_module4c_parity() -> None:
    """Verify 2D (beta, k_cl) Type II_1 quadrature accuracy, DPI, Module 4c parity, and Goldilocks law."""
    m4c = load_json(PILLAR4_DIR / "module4c_results.json")
    m4d = load_json(PILLAR4_DIR / "module4d_results.json")
    p2 = m4d["jlms_2d_phase_diagram"]

    assert p2["max_tr_II1_err"] < 1e-13
    assert p2["max_clock_cptp_err"] < 1e-13
    assert p2["max_dpi_violation"] < 1e-13
    assert p2["max_petz_cptp_err"] < 1e-13

    # Exact parity at beta = 1.0 with Module 4c
    k_map_4c = {r["k"]: r for r in m4c["records"]}
    for ks in p2["k_sections"]:
        r4c = k_map_4c[ks["k"]]
        for c4c in r4c["clock_sweep"]:
            kcl = c4c["k_clock"]
            if kcl not in (4.0, 36.0):
                continue
            row = [g for g in ks["grid"] if g["beta"] == 1.0 and g["k_clock"] == kcl][0]
            assert row["delta_JLMS_vs_II1"] == pytest.approx(
                c4c["pairs"]["coherent_excited"]["subregions"]["wedge_A_012"]["delta_JLMS_total_vs_II1"],
                abs=1e-7,
            )
            assert row["F_Petz_dressed"] == pytest.approx(
                c4c["backreaction_petz_wedge_erase_345"]["F_Petz_dressed"],
                abs=1e-12,
            )

    # Goldilocks window counts and Fisher quadratic scaling law
    assert [ks["goldilocks_count"] for ks in p2["k_sections"]] == [10, 12, 12]
    fit_eta = p2["scaling_fits"]["one_minus_eta"]
    assert fit_eta["beta_dE_exponent"] == pytest.approx(2.0, abs=0.05)
    assert fit_eta["mean_ratio_over_x2_over_kclm1"] == pytest.approx(0.125, rel=0.05)
    assert fit_eta["r2_loglog"] > 0.995


def test_lean4_theorems_compile_clean_offline() -> None:
    """Invoke offline Lean 4.36.0 and require exit 0, zero warnings, zero sorryAx, clean axioms."""
    lean_file = PILLAR4_DIR / "wave12_pillar4_qec_holography_theorems.lean"
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    proc = subprocess.run(
        [str(LEAN_BIN), str(lean_file)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    combined = proc.stdout + "\n" + proc.stderr
    assert proc.returncode == 0, f"Lean 4 failed:\n{combined}"
    assert "warning:" not in combined.lower(), f"Lean 4 emitted warning:\n{combined}"
    assert "sorryAx" not in combined, f"Lean 4 proof depends on sorryAx:\n{combined}"
    for thm in (
        "Wave12Pillar4QEC.rt_cut_submodularity_implies_mmi_nonpos",
        "Wave12Pillar4QEC.ghz_state_violates_holographic_mmi",
        "Wave12Pillar4QEC.ghz8_concrete_mmi_witness",
        "Wave12Pillar4QEC.knill_laflamme_erasure_unitary_recovery_witness",
        "Wave12Pillar4QEC.concrete_kl_2x2_recovery_witness",
        "Wave12Pillar4QEC.jlms_data_processing_monotonicity_gap",
        "Wave12Pillar4QEC.hyperbolic_vs_spherical_boundary_capacity_bound",
        "Wave12Pillar4QEC.concrete_network_capacities",
        "Wave12Pillar4QEC.spin1_higher_bond_capacity_and_mmi_gain",
        "Wave12Pillar4QEC.spin1_concrete_capacity_and_goldilocks_witness",
    ):
        assert thm in proc.stdout, f"Missing #print axioms output for {thm}"


def test_figures_arial_only_and_repo_guardrails() -> None:
    """Verify 4 PNG/PDF/SVG figure triplets, strictly Arial fonts, TSV schema, relative links, and zero banned tokens."""
    stems = (
        "fig1_uq_diamond_qec_petz_convergence",
        "fig2_curvature_h2_vs_s2_mmi_rt_phase",
        "fig3_typeII1_clock_jlms_backreaction",
        "fig4_spin1_bond_scaling_and_jlms_phase",
    )
    for stem in stems:
        for ext in ("png", "pdf", "svg"):
            p = FIG_DIR / f"{stem}.{ext}"
            assert p.exists() and p.stat().st_size > 1000, f"Missing/tiny figure {p}"
        fonts = verify_pdf_arial_only(FIG_DIR / f"{stem}.pdf")
        assert len(fonts) >= 1

    # Check decisions.tsv schema
    assert DECISIONS_TSV.exists()
    with DECISIONS_TSV.open("r", encoding="utf-8") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    assert rows[0] == ["ts", "phase", "decision", "why", "evidence", "result"]
    assert len(rows) >= 5

    # Check all files for banned tokens, JSON NaNs, and report.md relative links
    for path in sorted(PILLAR4_DIR.rglob("*")):
        if not path.is_file():
            continue
        if path.suffix in (".py", ".json", ".lean", ".svg", ".md", ".tsv"):
            text = path.read_text(encoding="utf-8", errors="ignore")
            assert_no_banned_tokens(text, context=str(path.relative_to(PILLAR4_DIR)))
            if path.suffix == ".json":
                check_no_nans(json.loads(text), path.name)
        if path.name == "report.md":
            md_text = path.read_text(encoding="utf-8")
            assert "file://" not in md_text, "report.md must use strictly relative links"
            assert "worktrees/" not in md_text, "report.md must not contain worktrees/ paths"
