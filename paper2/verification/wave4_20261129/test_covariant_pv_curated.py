#!/usr/bin/env python3
"""Unit & physics-behavior test suite for the Curated Paper II v0.4 Covariant Background-Field
Higher-Order Pauli-Villars + Finite-Rank 4D Spectral 1-Loop Regulator.

Strictly local CPU only (zero GPU/Modal calls, zero hardcoded user paths).
Tests observable physics across all 6 parts, all 6 negative controls (T1-T5 engine tampers
and T6 v0.3 3D ADM baseline reproduction control), AST zero-circularity, and every one of
the 7 mandatory Red-Team curation fixes. Compatible with both pytest and unittest discover.
"""
from __future__ import annotations

import ast
import json
import math
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import covariant_pv_curated as cpv  # noqa: E402

ENGINE_PY = HERE / "covariant_pv_curated.py"
RESULTS_JSON = HERE / "results_covariant_pv_curated.json"


class TestCovariantPVCurated(unittest.TestCase):
    results_data: dict
    bench_kin: dict

    @classmethod
    def setUpClass(cls) -> None:
        assert RESULTS_JSON.exists(), f"Missing results JSON: {RESULTS_JSON}"
        cls.results_data = json.loads(RESULTS_JSON.read_text(encoding="utf-8"))
        p4_cm = cpv.make_4pt_kinematics(1.2, math.pi / 3.0, phi=0.4, euler=(0.0, 0.0, 0.0), boost=(0.0, 0.0, 0.0))
        p4_b1 = cpv.make_4pt_kinematics(1.2, math.pi / 3.0, phi=0.4, euler=(0.31, -0.47, 0.22), boost=(0.18, -0.12, 0.21))
        H_cm_mmpp = [cpv.cov_pol_tensor(p, h) for p, h in zip(p4_cm, (-2, -2, +2, +2))]
        H_b1_mmpp = [cpv.cov_pol_tensor(p, h) for p, h in zip(p4_b1, (-2, -2, +2, +2))]
        H_b1_pppp = [cpv.cov_pol_tensor(p, +2) for p in p4_b1]
        cls.bench_kin = {
            "p4_cm": p4_cm,
            "p4_b1": p4_b1,
            "H_cm_mmpp": H_cm_mmpp,
            "H_b1_mmpp": H_b1_mmpp,
            "H_b1_pppp": H_b1_pppp,
            "tree_cm": cpv.klt_einstein_m4_mhv(p4_cm, (0, 1)),
            "tree_b1": cpv.klt_einstein_m4_mhv(p4_b1, (0, 1)),
            "ref_pppp": cpv.continuum_all_plus_reference(p4_b1),
            "cache_cm_mmpp": cpv.Gravitational4PtCache(p4_cm, H_cm_mmpp, species="gravity", build_ir_opp=True),
            "cache_b1_mmpp": cpv.Gravitational4PtCache(p4_b1, H_b1_mmpp, species="gravity", build_ir_opp=True),
            "cache_b1_pppp": cpv.Gravitational4PtCache(p4_b1, H_b1_pppp, species="gravity", build_ir_opp=True),
        }

    # =========================================================================
    # Fix 1 (C11) & Fix 7 — Portability, Dead-Code Removal, CPU-Only & AST
    # =========================================================================
    def test_fix1_repo_portability_no_hardcoded_paths_and_zero_dead_code(self) -> None:
        src_engine = ENGINE_PY.read_text(encoding="utf-8")
        src_test = Path(__file__).resolve().read_text(encoding="utf-8")
        forbidden_prefix = "/" + "Users" + "/"
        assert forbidden_prefix not in src_engine, "Engine contains hardcoded user path"
        assert forbidden_prefix not in src_test, "Test suite contains hardcoded user path"
        assert "chat_eee4c12f" not in src_engine, "Engine contains hardcoded private checkout ID"
        assert not hasattr(cpv, "_eval_triangle_multi_M"), "Dead legacy helper _eval_triangle_multi_M still present"
        assert not hasattr(cpv, "_eval_box_opp_multi_M"), "Dead legacy helper _eval_box_opp_multi_M still present"

        # AST check: zero unused top-level helper functions
        tree = ast.parse(src_engine)
        called_names: set[str] = set()
        for node in ast.walk(tree):
            if isinstance(node, ast.Call):
                if isinstance(node.func, ast.Name):
                    called_names.add(node.func.id)
                elif isinstance(node.func, ast.Attribute):
                    called_names.add(node.func.attr)
        top_defs = [n.name for n in tree.body if isinstance(n, ast.FunctionDef)]
        unused = [n for n in top_defs if n not in called_names and n not in ("main", "_build_600cell_s3")]
        assert unused == [], f"Unused top-level functions detected: {unused}"

        # Verify all 3 dynamic discover_repo_root() resolution paths:
        with tempfile.TemporaryDirectory() as td:
            tmp_path = Path(td)
            # (i) Upward walk from paper2/verification/wave4_20261129/
            fake_repo = tmp_path / "fake_repo"
            marker = fake_repo / "paper2" / "verification" / "bondi_sachs_4pt_scattering.py"
            marker.parent.mkdir(parents=True)
            marker.write_text("# marker\n", encoding="utf-8")
            nested_script = fake_repo / "paper2" / "verification" / "wave4_20261129" / "covariant_pv_curated.py"
            nested_script.parent.mkdir(parents=True)
            nested_script.write_text("# nested\n", encoding="utf-8")

            env_no_root = {k: v for k, v in os.environ.items() if k != "FNCG_REPO_ROOT"}
            with mock.patch.dict(os.environ, env_no_root, clear=True):
                assert cpv.discover_repo_root(start_path=nested_script) == fake_repo.resolve()

            # (ii) FNCG_REPO_ROOT fallback from an isolated non-repo directory
            isolated = tmp_path / "isolated_dir"
            isolated.mkdir()
            with mock.patch.dict(os.environ, {"FNCG_REPO_ROOT": str(fake_repo)}, clear=False):
                assert cpv.discover_repo_root(start_path=isolated) == fake_repo.resolve()

            # (iii) git rev-parse --show-toplevel fallback from active checkout
            with mock.patch.dict(os.environ, env_no_root, clear=True):
                real_root = cpv.discover_repo_root(start_path=isolated)
                assert (real_root / cpv.REPO_MARKER_REL).is_file()

    def test_fix7_strict_cpu_only_and_ast_zero_circularity(self) -> None:
        tree = ast.parse(ENGINE_PY.read_text(encoding="utf-8"))
        imported: set[str] = set()
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                imported.update(alias.name.split(".")[0] for alias in node.names)
            elif isinstance(node, ast.ImportFrom) and node.module:
                imported.add(node.module.split(".")[0])
        assert "modal" not in imported
        assert "cupy" not in imported

        call_graph: dict[str, set[str]] = {}
        for node in tree.body:
            if isinstance(node, ast.FunctionDef):
                calls: set[str] = set()
                for sub in ast.walk(node):
                    if isinstance(sub, ast.Call):
                        if isinstance(sub.func, ast.Name):
                            calls.add(sub.func.id)
                        elif isinstance(sub.func, ast.Attribute):
                            calls.add(sub.func.attr)
                call_graph[node.name] = calls
            elif isinstance(node, ast.ClassDef):
                for item in node.body:
                    if isinstance(item, ast.FunctionDef):
                        calls = set()
                        for sub in ast.walk(item):
                            if isinstance(sub, ast.Call):
                                if isinstance(sub.func, ast.Name):
                                    calls.add(sub.func.id)
                                elif isinstance(sub.func, ast.Attribute):
                                    calls.add(sub.func.attr)
                        call_graph[f"{node.name}.{item.name}"] = calls

        analytic_refs = {
            "continuum_all_plus_reference",
            "continuum_mhv_dunbar_norridge_nonanalytic",
            "klt_einstein_m4_mhv",
            "analytic_all_plus_pv_O_invM2_coeff",
        }
        core_evaluators = [
            "build_background_operators",
            "build_4pt_background_jet",
            "Gravitational4PtCache.__init__",
            "Gravitational4PtCache._fit_box_opp",
            "Gravitational4PtCache.evaluate",
            "eval_4pt_oneloop_gravitational",
            "eval_1pt_and_2pt_self_energy",
            "eval_2pt_spectral_uv_tail",
            "pv_prop_product_exact",
            "eval_unshifted_4d_grav_integrand_pv",
            "eval_4d_spectral_uv_tail",
        ]
        for fn in core_evaluators:
            assert fn in call_graph, f"Missing core evaluator in AST: {fn}"
            leaks = analytic_refs.intersection(call_graph[fn])
            assert leaks == set(), f"Circularity leak in {fn}: {sorted(leaks)}"

    def test_fix7_results_meta_epistemic_boundary_and_overall_pass(self) -> None:
        results_data = self.results_data
        meta = results_data["meta"]
        assert meta["compute_backend"] == "local_cpu_only"
        assert meta["gpu_or_modal_launched"] is False
        dist = meta["paper1_paper2_regulator_distinction"]
        assert "S_FSG" in dist
        assert "S_redTT_HMC" in dist
        assert "E << M_PV << Lambda_spec" in dist
        assert "NOT a unitary UV completion above M_PV" in dist
        assert results_data["overall_pass"] is True
        assert results_data["part1_operators_and_tree"]["pass_all"] is True
        assert results_data["part2_symmetries_and_ward"]["pass_all"] is True
        assert results_data["part3_noncircular_all_plus"]["pass_all"] is True
        assert results_data["part4_finite_rank_spectral"]["pass_all"] is True
        assert results_data["part5_mhv_ir_and_eft"]["pass_all"] is True
        assert results_data["part6_adversarial_tampers"]["all_6_tampers_failed_decisively"] is True

    # =========================================================================
    # Part 1 — Exact Background-Field Operators (SymPy) & 5-Helicity Tree
    # =========================================================================
    def test_part1_sympy_operators_zero_residual_and_seeley_dewitt(self) -> None:
        sym = cpv.derive_background_field_operators_sympy()
        assert sym["spin2_symbolic_residual_nonzero_entries"] == 0
        assert sym["spin1_symbolic_residual_nonzero_entries"] == 0
        assert sym["ricci_flat_spin2_riemann_coeff"] == -2
        assert sym["ricci_flat_spin2_residual_nonzero"] == 0
        assert sym["ricci_flat_spin1_residual_nonzero"] == 0
        assert sym["ricci_flat_weyl_nonzero_components"] > 0
        assert sym["seeley_dewitt_a0_net_dof"] == 2
        assert sym["seeley_dewitt_a1_err"] < 1e-13
        assert sym["thooft_veltman_max_err"] < 1e-13

    def test_part1_background_H2_bianchi_and_ricci_flatness(self) -> None:
        bench_kin = self.bench_kin
        ops, _, dinfo = cpv.build_4pt_background_jet(bench_kin["p4_b1"], bench_kin["H_b1_mmpp"])
        assert dinfo["max_bianchi_div_G2"] < 1e-13
        assert dinfo["max_ricci_through_O2"] < 1e-13
        amp_tree = 1j * complex(ops["S_eh_full"][15])
        assert abs(amp_tree - bench_kin["tree_b1"]) / abs(bench_kin["tree_b1"]) < 1e-13

    def test_part1_5helicity_tree_equivalence_adm_and_bondi_sachs(self) -> None:
        p1 = self.results_data["part1_operators_and_tree"]
        assert p1["offshell_self_adjointness_spin2"] < 1e-13
        assert p1["offshell_self_adjointness_spin1"] < 1e-13
        assert len(p1["tree_4pt_equivalence"]) == 5
        assert p1["max_tree_err_vs_adm"] < 1e-13
        assert p1["max_tree_err_vs_bondi_sachs"] < 1e-13
        assert p1["max_tree_err_vs_klt"] < 1e-13

    # =========================================================================
    # Part 2 & Fix 3 (C3/C7) — Continuum PV vs Finite-Rank P_R & 600-Cell Scope
    # =========================================================================
    def test_part2_continuum_zero_mass_shift_and_1pt_counterterm(self) -> None:
        r00 = cpv.eval_1pt_and_2pt_self_energy(np.zeros(4), cpv.B10[0], cpv.B10[0], M_pv=10.0, pv_order=5, m_ir=0.05)
        assert abs(r00["iG1_ren"]) < 1e-12
        assert abs(r00["iG2_ren"]) < 1e-12
        assert abs(r00["dLam_from_1pt"] - r00["dLam_exact"]) / abs(r00["dLam_exact"]) < 1e-13
        p_null = np.array([1.2, 0.3, -0.7, math.sqrt(1.2**2 - 0.3**2 - 0.7**2)], dtype=np.complex128)
        r_tt = cpv.eval_1pt_and_2pt_self_energy(
            p_null, cpv.cov_pol_tensor(p_null, +2), cpv.cov_pol_tensor(p_null, -2), M_pv=10.0, pv_order=5, m_ir=0.05
        )
        assert abs(r_tt["iG2_ren"]) < 1e-12

    def test_part2_continuum_offshell_2pt_ward_spacelike_and_timelike(self) -> None:
        for k_vec in (np.array([0.7, 1.3, -0.9, 0.5]), np.array([1.8, 0.5, -0.4, 0.3])):
            k_cov = cpv.ETA @ k_vec
            ref = abs(cpv.eval_1pt_and_2pt_self_energy(k_vec, cpv.B10[0], cpv.B10[5], M_pv=10.0, pv_order=5, m_ir=0.05)["iG2_ren"])
            xi = np.array([0.4, -0.7, 1.1, 0.3], dtype=np.complex128)
            H_diff = np.outer(k_cov, xi) + np.outer(xi, k_cov)
            rw = cpv.eval_1pt_and_2pt_self_energy(k_vec, H_diff, cpv.B10[5], M_pv=10.0, pv_order=5, m_ir=0.05)["iG2_ren"]
            assert abs(rw) / ref < 1e-11

    def test_fix3_continuum_vs_finite_rank_PR_symmetries_and_600cell_scope(self) -> None:
        bench_kin = self.bench_kin
        results_data = self.results_data
        # Live continuum (Lambda_spec = inf) 4D Lorentz boost invariance
        r_cm = bench_kin["cache_cm_mmpp"].evaluate(m_ir=0.05, M_pv=15.0, pv_order=5)["total_ren"] / bench_kin["tree_cm"]
        r_b1 = bench_kin["cache_b1_mmpp"].evaluate(m_ir=0.05, M_pv=15.0, pv_order=5)["total_ren"] / bench_kin["tree_b1"]
        assert abs(r_cm - r_b1) / abs(r_cm) < 1e-11

        # Live finite-rank P_R Pi^(1)(0) residual: 3-ghost broken (>0.5) vs 6-ghost Lambda^{-8} suppressed
        pv3 = cpv.pv_parameters(15.0, 3, m_ir=0.05)
        pv6 = cpv.pv_parameters(15.0, 6, m_ir=0.05)
        pi0_3_12 = abs(cpv.eval_2pt_spectral_uv_tail(np.zeros(4), cpv.B10[0], cpv.B10[0], 12.0 * pv3["M_max"], pv3["Ms"], pv3["cs"])["tail_ren"])
        pi0_6_12 = abs(cpv.eval_2pt_spectral_uv_tail(np.zeros(4), cpv.B10[0], cpv.B10[0], 12.0 * pv6["M_max"], pv6["Ms"], pv6["cs"])["tail_ren"])
        pi0_6_16 = abs(cpv.eval_2pt_spectral_uv_tail(np.zeros(4), cpv.B10[0], cpv.B10[0], 16.0 * pv6["M_max"], pv6["Ms"], pv6["cs"])["tail_ren"])
        assert pi0_3_12 > 0.5
        assert pi0_6_12 < 1e-7
        assert pi0_6_16 < 1e-8
        assert 9.0 <= (pi0_6_12 / pi0_6_16) <= 11.0

        # Persisted Part 2 audit verifying strict continuum vs finite-rank separation and 600-cell scope
        p2 = results_data["part2_symmetries_and_ward"]
        c2 = p2["continuum_pv_Lambda_inf"]
        assert c2["graviton_mass_shift_Pi_k0_ren_max"] < 1e-12
        assert c2["graviton_mass_shift_onshell_TT_abs"] < 1e-12
        assert c2["ward_4pt_onshell_rel"] < 1e-11
        assert c2["max_integrand_boost_rel_diff_3frame"] < 1e-11
        assert c2["max_amplitude_boost_rel_diff_3frame"] < 1e-11
        assert c2["extreme_boost_amplitude_rel_diff"] < 1e-10

        f2 = p2["finite_rank_PR_radial_truncation"]
        assert f2["pass_finite_rank_PR"] is True
        assert len(f2["rows"]) == 6
        r3_12 = next(r for r in f2["rows"] if r["pv_order"] == 3 and r["Lambda_over_Mmax"] == 12.0)
        r6_12 = next(r for r in f2["rows"] if r["pv_order"] == 6 and r["Lambda_over_Mmax"] == 12.0)
        r6_16 = next(r for r in f2["rows"] if r["pv_order"] == 6 and r["Lambda_over_Mmax"] == 16.0)
        assert r3_12["Ward_4pt_PR_rel"] > 1.0
        assert r6_12["Ward_4pt_PR_rel"] < 1e-7
        assert r6_16["Ward_4pt_PR_rel"] < 1e-8

        sc = p2["angular_600cell_scope_audit"]
        assert sc["pass_scope_audit"] is True
        assert sc["uv_tail_600cell_vs_refined_S3_3456"][0]["rel_diff_600cell_vs_S3_3456"] < 1e-9
        assert sc["unshifted_ir_ball_2pt_ward_test"]["angular_truncation_inflation_factor"] > 500.0

    # =========================================================================
    # Part 3 — Non-Circular Gravitational Derivation of ++++ Rational Amplitude
    # =========================================================================
    def test_part3_noncircular_all_plus_convergence_and_state_count(self) -> None:
        bench_kin = self.bench_kin
        results_data = self.results_data
        res80 = bench_kin["cache_b1_pppp"].evaluate(m_ir=0.002, M_pv=80.0, pv_order=5)
        rel_err = abs(res80["total_bare"] - bench_kin["ref_pppp"]) / abs(bench_kin["ref_pppp"])
        assert rel_err < 1e-4

        p4, H1s = bench_kin["p4_b1"], bench_kin["H_b1_pppp"]
        a0 = cpv.eval_4pt_oneloop_gravitational(p4, H1s, m_ir=6.0, M_pv=10.0, pv_order=5, species="scalar")["total_bare"]
        a1 = cpv.eval_4pt_oneloop_gravitational(p4, H1s, m_ir=6.0, M_pv=10.0, pv_order=5, species="spin1")["total_bare"]
        a2 = cpv.eval_4pt_oneloop_gravitational(p4, H1s, m_ir=6.0, M_pv=10.0, pv_order=5, species="spin2")["total_bare"]
        agr = cpv.eval_4pt_oneloop_gravitational(p4, H1s, m_ir=6.0, M_pv=10.0, pv_order=5, species="gravity")["total_bare"]
        assert abs(a1 / a0 - 4.0) < 1e-4
        assert abs(a2 / a0 - 10.0) < 1e-4
        assert abs(agr / a0 - 2.0) < 1e-4
        assert abs(agr - (a2 - 2.0 * a1)) < 1e-11
        assert abs(agr - (a2 - 2.0 * a1)) / abs(agr) < 1e-5

        p3 = results_data["part3_noncircular_all_plus"]
        assert len(p3["multi_kinematic_state_count_10_minus_8_eq_2"]) >= 3
        for row in p3["multi_kinematic_state_count_10_minus_8_eq_2"]:
            assert row["err_spin2_vs_10"] < 1e-4
            assert row["err_spin1_vs_4"] < 1e-4
            assert row["err_gravity_vs_2"] < 1e-4
        assert p3["M_pv_convergence_scan"][-1]["rel_err_vs_one_loop_all_plus"] < 1e-4

    # =========================================================================
    # Part 4 & Fix 2 (C6) & Fix 4 (C7) — Finite-Rank Spectral & Double-Scaling
    # =========================================================================
    def test_part4_exact_pv_moment_identities(self) -> None:
        for R_pv in (3, 5, 6):
            for m_ir in (0.0, 0.05, 0.10):
                pv = cpv.pv_parameters(20.0, R_pv, m_ir=m_ir)
                assert abs(pv["sum_c_ghosts"] - (-1.0)) < 1e-14
                for p in range(R_pv):
                    mom = float(np.sum(pv["cs"] * (pv["Ms"] ** (2 * p))))
                    scale = float(np.sum(np.abs(pv["cs"]) * (pv["Ms"] ** (2 * p))))
                    assert abs(mom) / max(1.0, scale) < 1e-13
        pv3 = cpv.pv_parameters(1.0, 3, m_ir=0.0)
        assert sp.Rational(pv3["moments_exact"]["sum_c_r8"]) == -504
        for R_hi in (5, 6):
            pv_hi = cpv.pv_parameters(1.0, R_hi, m_ir=0.0)
            exact_m8 = sum(sp.Rational(c) * (r**8) for c, r in zip(pv_hi["c_ghosts_exact"], range(1, R_hi + 1)))
            assert exact_m8 == 0

    def test_fix2_smooth_supergauss_full_range_p8_and_p12(self) -> None:
        bench_kin = self.bench_kin
        results_data = self.results_data
        ops_p, p_cov_p, _ = cpv.build_4pt_background_jet(bench_kin["p4_b1"], bench_kin["H_b1_pppp"])
        pv3 = cpv.pv_parameters(20.0, 3, m_ir=0.0)
        pv6 = cpv.pv_parameters(20.0, 6, m_ir=0.0)
        L3 = 12.0 * pv3["M_max"]
        L6 = 12.0 * pv6["M_max"]

        # Live sharp-ball 3-ghost failure vs 6-ghost resolution
        t3 = cpv.eval_4d_spectral_uv_tail(ops_p, p_cov_p, L3, pv3["Ms"], pv3["cs"], envelope="sharp_ball", n_rad=16)
        t6 = cpv.eval_4d_spectral_uv_tail(ops_p, p_cov_p, L6, pv6["Ms"], pv6["cs"], envelope="sharp_ball", n_rad=16)
        rel3 = abs(t3["tail_ren"]) / abs(bench_kin["ref_pppp"])
        rel6 = abs(t6["tail_ren"]) / abs(bench_kin["ref_pppp"])
        assert rel3 > 1000.0
        assert rel6 < 0.005
        assert rel3 / rel6 > 1e6

        # Live full-range smooth_supergauss p=8 vs p=12 at 6-ghost M_PV=20, Lambda/M_max=12
        sm8 = cpv.eval_4d_spectral_uv_tail(
            ops_p, p_cov_p, L6, pv6["Ms"], pv6["cs"], envelope="smooth_supergauss", n_rad=18, supergauss_p=8
        )
        sm12 = cpv.eval_4d_spectral_uv_tail(
            ops_p, p_cov_p, L6, pv6["Ms"], pv6["cs"], envelope="smooth_supergauss", n_rad=18, supergauss_p=12
        )
        err_p8 = abs(sm8["tail_ren"]) / abs(bench_kin["ref_pppp"])
        err_p12 = abs(sm12["tail_ren"]) / abs(bench_kin["ref_pppp"])
        # Honest p=8 full-range error is ~1.50% (>1% due to dr/(r*Lambda^8) plateau on [M_max, 0.5*Lambda])
        assert 0.013 < err_p8 < 0.017
        assert sm8["panel_breakdown"]["r_Mmax_to_halfLambda_abs"] > sm8["panel_breakdown"]["r_halfLambda_to_inf_abs"]
        # p=12 removes the plateau and restores sub-percent smooth convergence (~0.294% < 0.5%)
        assert err_p12 < 0.005
        assert sm12["panel_breakdown"]["r_Mmax_to_halfLambda_abs"] < 0.1 * sm12["panel_breakdown"]["r_halfLambda_to_inf_abs"]

        # Persisted Part 4 audit + accurate UV-shell spectral basis count labeling
        p4 = results_data["part4_finite_rank_spectral"]
        s4 = p4["summary_M20_L12"]
        assert abs(s4["3ghost_bddk_rel_err"] - 313.75) / 313.75 < 0.01
        assert s4["6ghost_grav_rel_err"] < 0.005
        assert s4["6ghost_L16_grav_rel_err"] < 5e-4
        assert 0.013 < s4["6ghost_L12_smooth_p8_rel_err"] < 0.017
        assert 0.0015 < s4["6ghost_L16_smooth_p8_rel_err"] < 0.0020
        assert s4["6ghost_L12_smooth_p12_rel_err"] < 0.005
        assert s4["6ghost_L16_smooth_p12_rel_err"] < 5e-4
        assert p4["wrong_limit_order_fixed_Lambda40"][-1]["grav_tail_rel_err"] > 100.0
        sample_scan = p4["grid_comparison"][0]["scan"][0]
        assert "uv_shell_spectral_basis_count_R" in sample_scan
        assert "hilbert_rank_R" not in sample_scan

    def test_fix4_double_scaling_exact_analytic_coeff_and_live_6ghost(self) -> None:
        bench_kin = self.bench_kin
        results_data = self.results_data
        s_b, t_b, u_b = cpv.mandelstam_stu(bench_kin["p4_b1"])
        coeff_6g = cpv.analytic_all_plus_pv_O_invM2_coeff(s_b, t_b, u_b, pv_order=6)
        assert abs(coeff_6g - 0.472) < 1e-6

        # Live 6-ghost ++++ evaluation at M_PV = 20 agrees with exact analytic 0.472 / 20^2 within 2%
        amp6 = bench_kin["cache_b1_pppp"].evaluate(m_ir=0.002, M_pv=20.0, pv_order=6)["total_bare"]
        meas6 = abs(amp6 - bench_kin["ref_pppp"]) / abs(bench_kin["ref_pppp"])
        pred6 = coeff_6g / (20.0**2)
        assert abs(meas6 / pred6 - 1.0) < 0.02

        # Persisted double-scaling trajectory aligns Lambda_over_Mmax = 14.0 and matches live 6-ghost
        ds = results_data["part4_finite_rank_spectral"]["double_scaling_6ghost_trajectory"]
        assert len(ds) == 3
        for row in ds:
            assert row["Lambda_over_Mmax"] == 14.0
            assert abs(row["Lambda_spec"] - 14.0 * 6.0 * row["M_pv"]) < 1e-9
            assert 0.95 <= row["ratio_actual_over_analytic"] <= 1.05

    # =========================================================================
    # Part 5 & Fix 5 (C8/C9) — Massive Optical, Full DN Eq. (5.8) & Boost
    # =========================================================================
    def test_fix5_massive_graviton_optical_theorem_and_weinberg_live(self) -> None:
        bench_kin = self.bench_kin
        s_b, t_b, u_b = cpv.mandelstam_stu(bench_kin["p4_cm"])
        dn1 = cpv.continuum_mhv_dunbar_norridge_nonanalytic(s_b, t_b, u_b, m_ir=0.01)
        dn2 = cpv.continuum_mhv_dunbar_norridge_nonanalytic(s_b, t_b, u_b, m_ir=0.005)
        r_cm_1 = bench_kin["cache_cm_mmpp"].evaluate(m_ir=0.01, M_pv=20.0, pv_order=5)["total_ren"] / bench_kin["tree_cm"]
        r_b1_1 = bench_kin["cache_b1_mmpp"].evaluate(m_ir=0.01, M_pv=20.0, pv_order=5)["total_ren"] / bench_kin["tree_b1"]
        r_cm_2 = bench_kin["cache_cm_mmpp"].evaluate(m_ir=0.005, M_pv=20.0, pv_order=5)["total_ren"] / bench_kin["tree_cm"]

        # Zero CM pinch
        assert abs(r_cm_1 - r_b1_1) / abs(r_cm_1) < 1e-10

        # Weinberg real & imaginary single-log slopes (< 1%)
        dL = math.log(1.0 / 0.005**2) - math.log(1.0 / 0.01**2)
        sl_re = (r_cm_2.real - r_cm_1.real) / dL
        sl_im = (r_cm_2.imag - r_cm_1.imag) / dL
        assert abs(sl_re - dn1["weinberg_re_slope_exact"]) / abs(dn1["weinberg_re_slope_exact"]) < 0.01
        assert abs(sl_im - dn1["weinberg_im_slope_exact"]) / abs(dn1["weinberg_im_slope_exact"]) < 0.01

        # True massive-graviton optical theorem agrees to <= 1e-10
        err_true_1 = abs(r_cm_1.imag - dn1["im_ratio_true_massive_graviton_optical"]) / abs(dn1["im_ratio_true_massive_graviton_optical"])
        err_true_2 = abs(r_cm_2.imag - dn2["im_ratio_true_massive_graviton_optical"]) / abs(dn2["im_ratio_true_massive_graviton_optical"])
        assert err_true_1 <= 1e-10
        assert err_true_2 <= 1e-10

        # Massless-numerator massive-box approximation differs precisely by |c_box(m^2)/c_box(0) - 1|
        err_ml_1 = abs(r_cm_1.imag - dn1["im_ratio_massless_num_massive_box"]) / abs(dn1["im_ratio_massless_num_massive_box"])
        shift_1 = abs(dn1["massive_box_numerator_poly_factor"] - 1.0)
        assert abs(err_ml_1 - shift_1) / shift_1 < 1e-6

    def test_fix5_full_dunbar_norridge_real_part_scale_invariance_and_extreme_boost(self) -> None:
        bench_kin = self.bench_kin
        results_data = self.results_data
        # Live full Dunbar-Norridge Eq. (5.8) real-part check at theta=pi/3, m_IR=1e-4, M_PV=80
        s_b, t_b, u_b = cpv.mandelstam_stu(bench_kin["p4_cm"])
        rat = bench_kin["cache_cm_mmpp"].evaluate(m_ir=1e-4, M_pv=80.0, pv_order=5)["total_ren"] / bench_kin["tree_cm"]
        dn = cpv.continuum_mhv_dunbar_norridge_nonanalytic(s_b, t_b, u_b, m_ir=1e-4)
        full_dn_re = float(dn["ratio_full_dn_total"].real)
        assert abs(rat.real - full_dn_re) / abs(full_dn_re) <= 5e-6

        # Full persisted Part 5 audit
        p5 = results_data["part5_mhv_ir_and_eft"]
        opt = p5["optical_massive_graviton_poly_check"]
        assert opt["poly_max_err"] < 1e-12
        assert opt["max_err_vs_true_massive_optical"] <= 1e-10
        assert p5["max_cm_vs_boost_rel_diff"] < 1e-10
        assert p5["extreme_boost_lorentz_check"]["beta_mag"] > 0.59
        assert p5["extreme_boost_lorentz_check"]["rel_diff"] < 1e-10

        dn_re = p5["full_dunbar_norridge_real_part_check"]
        assert dn_re["zero_extra_fitted_constant"] is True
        assert len(dn_re["angles"]) == 5
        assert dn_re["max_total_real_rel_err"] <= 5e-6
        assert dn_re["scale_invariance_E1p2_vs_E2p4_th90"]["rel_diff"] < 5e-6

        w5 = p5["weinberg_benchmark_fits"]
        assert w5["re_slope_3param_rel_err"] < 0.01
        assert w5["im_slope_3param_rel_err"] < 0.01
        for row in p5["weinberg_multi_angle"]:
            assert row["re_slope_rel_err"] < 0.01
            assert row["im_slope_rel_err"] < 0.01
        asymp = [r for r in p5["uv_ir_mixing_shell_audit"] if r["regime"] == "asymptotic_uv_above_Mmax"]
        assert len(asymp) == 2
        assert abs(asymp[0]["dRe_m0p10_minus_m0p015"]) < 1e-6
        assert abs(asymp[1]["dRe_m0p10_minus_m0p015"]) < 0.05 * abs(asymp[0]["dRe_m0p10_minus_m0p015"])
        for row in p5["crossed_t_channel_dunbar_norridge"]:
            assert row["rel_err_vs_full_dn"] < 0.01
            assert row["quad_cut_box_st_rel_err"] < 1e-10
        for row in p5["s_channel_dunbar_norridge"]:
            assert row["im_rel_err_vs_dn"] < 0.01
            assert row["quad_cut_tu_rel_err"] < 1e-10
            assert row["quad_cut_st_rel_err"] < 1e-10
        don = p5["donoghue_small_angle_extraction"]
        assert don["A2_rel_err_vs_exact"] < 1e-8
        assert don["A1_rel_err_vs_exact"] < 0.01

    # =========================================================================
    # Part 6 & Fix 6 (C10) — Apples-to-Apples Tamper T1 & T6 Scope Control
    # =========================================================================
    def test_fix6_tampers_live_and_apples_to_apples_t1_t6_scope(self) -> None:
        bench_kin = self.bench_kin
        results_data = self.results_data
        # Live T4: dropping delta_Lambda_cc induces huge 1-pt tadpole & graviton mass shift
        f_t4 = cpv.OperatorTamperFlags(drop_dlam_cc=True)
        r_t4 = cpv.eval_1pt_and_2pt_self_energy(np.zeros(4), cpv.B10[0], cpv.B10[0], M_pv=10.0, pv_order=5, m_ir=0.05, flags=f_t4)
        assert abs(r_t4["iG1_ren"]) > 10.0
        assert abs(r_t4["iG2_ren"]) > 10.0

        # Live T1: dropping spin-1 ghost breaks off-shell 2-pt self-energy by > 30%
        k_off = np.array([0.7, 1.3, -0.9, 0.5])
        r_ok = cpv.eval_1pt_and_2pt_self_energy(k_off, cpv.B10[0], cpv.B10[5], M_pv=10.0, pv_order=5, m_ir=0.05)["iG2_ren"]
        r_ng = cpv.eval_1pt_and_2pt_self_energy(
            k_off, cpv.B10[0], cpv.B10[5], M_pv=10.0, pv_order=5, m_ir=0.05, flags=cpv.OperatorTamperFlags(drop_ghost=True)
        )["iG2_ren"]
        assert abs(r_ng - r_ok) / abs(r_ok) > 0.30

        # Live T2: dropping H^{(2)} breaks classical Ricci-flatness at O(kappa^2)
        _, _, dinfo_noH2 = cpv.build_4pt_background_jet(
            bench_kin["p4_b1"], bench_kin["H_b1_mmpp"], flags=cpv.OperatorTamperFlags(drop_H2=True)
        )
        assert dinfo_noH2["max_ricci_through_O2"] > 0.1

        # Persisted Part 6 audit: T1 apples-to-apples ratios & T6 scope
        p6 = results_data["part6_adversarial_tampers"]
        assert p6["all_6_tampers_failed_decisively"] is True
        assert len(p6["tampers"]) == 6
        by_name = {t["name"]: t for t in p6["tampers"]}
        assert set(by_name.keys()) == {
            "T1_drop_spin1_ghost",
            "T2_drop_H2_1pr_completion",
            "T3_drop_spin2_riemann_endomorphism",
            "T4_drop_delta_Lambda_cc",
            "T5_revert_3ghost_pv_finite_Lambda12",
            "T6_3d_yukawa_cm_pinch_recreation",
        }
        for t in p6["tampers"]:
            assert t["fails_decisively"] is True

        t1 = by_name["T1_drop_spin1_ghost"]
        assert "2000x" not in t1["note"] and "2,000x" not in t1["note"]
        assert 25.0 < t1["crossed_t_ch_degradation_m0p01_M15"] < 40.0
        assert 90.0 < t1["crossed_t_ch_degradation_m0p005_M20"] < 130.0
        for row in t1["crossed_t_ch_apples_to_apples"]:
            # Same-denominator check: ratio against im_full equals ratio against im_nb identically
            rat_full = row["noghost_err_vs_im_full"] / row["clean_err_vs_im_full"]
            rat_nb = row["noghost_err_vs_im_nb"] / row["clean_err_vs_im_nb"]
            assert abs(rat_full - rat_nb) / rat_full < 1e-12
            assert abs(rat_full - row["apples_to_apples_degradation_factor"]) / rat_full < 1e-12

        t6 = by_name["T6_3d_yukawa_cm_pinch_recreation"]
        assert t6["control_type"] == "side_by_side_paper2_v03_3d_adm_baseline_reproduction"
        assert abs(t6["projected_4corner_1_over_mIR_coeff"] - 4.0 * t6["fitted_single_corner_1_over_mIR_coeff"]) < 1e-15
        assert 0.0055 < t6["projected_4corner_1_over_mIR_coeff"] < 0.0075


if __name__ == "__main__":
    unittest.main(verbosity=2)
