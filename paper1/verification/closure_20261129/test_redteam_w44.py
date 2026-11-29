#!/usr/bin/env python3
"""100% Local CPU Red-Team Unit Test Suite for W4.5-RT-W44.

Zero Modal launches, zero skipped tests, zero relaxed tolerances, mandatory
negative tampers across all 5 audit pillars.
"""

from __future__ import annotations

import ast
import itertools
import json
import math
import os
import re
import sys
import unittest
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np
import torch

OUT_DIR = Path(__file__).resolve().parent
if str(OUT_DIR) not in sys.path:
    sys.path.insert(0, str(OUT_DIR))

import redteam_w44 as rt


class TestRedTeamW44(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        torch.manual_seed(2026)
        np.random.seed(2026)
        cls.w44_mod = rt.load_w44_readonly()
        cls.w44_json = rt.load_w44_json()
        cls.bridge = cls.w44_mod.load_bridge()
        cls.omap = cls.w44_mod.load_omap()
        cls.basis16 = cls.w44_mod._build_orthonormal_s2_divfree_basis(n_th=16, n_ph=32)

    def test_01_isolation_hygiene_modal_guardrails_and_regulator_purity(self) -> None:
        """Verify CPU import never instantiates Modal App, timeout<=1800,
        Paper I regulator purity, SHA-256 integrity, and positivity tamper."""
        self.assertFalse(hasattr(self.w44_mod, "app"))
        src = (rt.W44_DIR / "nonpert_4pt_hmc_gpu.py").read_text(encoding="utf-8")
        timeouts = [int(x) for x in re.findall(r"timeout\s*=\s*(\d+)", src)]
        self.assertGreaterEqual(len(timeouts), 3)
        for t in timeouts:
            self.assertLessEqual(t, 1800)

        # AST: _exact_unimodular_spatial_R_action must be called ONLY inside probe_unregulated_w0_zero_instability
        tree = ast.parse(src)
        callers: list[str] = []

        class _V(ast.NodeVisitor):
            def __init__(self) -> None:
                self.fn: list[str] = []

            def visit_FunctionDef(self, node: ast.FunctionDef) -> None:
                self.fn.append(node.name)
                self.generic_visit(node)
                self.fn.pop()

            def visit_Call(self, node: ast.Call) -> None:
                if isinstance(node.func, ast.Name) and node.func.id == "_exact_unimodular_spatial_R_action":
                    callers.append(self.fn[-1] if self.fn else "<module>")
                self.generic_visit(node)

        _V().visit(tree)
        self.assertEqual(callers, ["probe_unregulated_w0_zero_instability"])

        _w44_rep = OUT_DIR.parent.parent / "reports/nonpert-4pt-hmc-2026-11-29/w4-4-nonpert-4pt-hmc-report.md"
        _rt_rep = OUT_DIR.parent.parent / "reports/nonpert-4pt-hmc-2026-11-29/w45-redteam-w44-report.md"
        # Hygiene across W4-4 files and local red-team deliverables
        for p in [
            rt.W44_DIR / "nonpert_4pt_hmc_gpu.py",
            rt.W44_DIR / "test_nonpert_4pt_hmc.py",
            rt.W44_DIR / "results_nonpert_4pt_hmc_gpu.json",
            _w44_rep if _w44_rep.exists() else (rt.W44_DIR / "report.md"),
            OUT_DIR / "redteam_w44.py",
            OUT_DIR / "results_redteam_w44.json",
            _rt_rep if _rt_rep.exists() else (OUT_DIR / "report.md"),
            Path(__file__),
        ]:
            self.assertNotIn(rt.FORBIDDEN_TOKEN, p.read_text(encoding="utf-8").lower())

        # Reference SHA-256 verification against archived modal_fsg_hmc.py and closure baselines
        ref_sha = self.w44_json["readonly_reference_sha256"]
        self.assertEqual(rt.sha256_file(rt.ARCHIVED_FSG_PATH), ref_sha["modal_fsg_hmc.py"])
        self.assertEqual(rt.sha256_file(rt.PAPER1_CLOSURE_DIR / "paper1_hmc_bridge.py"), ref_sha["paper1_hmc_bridge.py"])
        self.assertEqual(rt.sha256_file(rt.PAPER1_CLOSURE_DIR / "hmc_oneloop_observable_map.py"), ref_sha["hmc_oneloop_observable_map.py"])
        self.assertEqual(rt.sha256_file(rt.W44_DIR / "nonpert_4pt_hmc_gpu.py"), self.w44_json["deliverable_sha256"]["nonpert_4pt_hmc_gpu.py"])
        self.assertEqual(rt.sha256_file(rt.W44_DIR / "test_nonpert_4pt_hmc.py"), self.w44_json["deliverable_sha256"]["test_nonpert_4pt_hmc.py"])

        # Positivity bound + negative tamper (unbounded exact R[exp(kQ)] violates global lower bound)
        eng_pos = self.bridge.RedTTHMCEngine(Nt=4, k_max=1, L=6, kappa=0.12, w0=0.50, kinetic_order=6)
        torch.manual_seed(11)
        u = eng_pos.apply_M_power(torch.randn((2, 4, eng_pos.M, 2, 2), dtype=torch.float64), -0.5)
        for sc in (0.05, 1.0, 25.0):
            co = eng_pos.action_components(sc * u)
            ratio = float((co["S_total"] / torch.clamp(co["S_quad_total"], min=1e-30)).min().item())
            self.assertGreaterEqual(ratio, 0.50 - 1e-12)

        # Negative tamper: unregulated exact -2 int sqrt(g) R[exp(kQ)] goes strongly negative at moderate k*Q
        u_tamper = 25.0 * u
        Q_tamper = eng_pos.unpack_Q(u_tamper)
        r_exact = self.w44_mod._exact_unimodular_spatial_R_action(Q_tamper, 0.12, 6)
        self.assertLess(float(r_exact.min().item()), -10.0)

    def test_02_hmc_forces_reversibility_symplectic_jacobian_and_gradient_tamper(self) -> None:
        """Verify centered FD gradients (<1e-6), leapfrog time-reversibility (<1e-13),
        unit symplectic Jacobian, unimodular det(exp(kQ))=1, and force tamper failure."""
        torch.manual_seed(101)
        rng = np.random.default_rng(101)
        eps_fd = 1e-6
        engines = [
            (self.bridge.RedTTHMCEngine(Nt=4, k_max=1, L=6, kappa=0.12, w0=0.50, kinetic_order=6), (1, 4, 13, 2, 2), 1.0),
            (self.bridge.RedTTHMCEngine(Nt=4, k_max=1, L=6, kappa=0.12, w0=0.01, kinetic_order=6), (1, 4, 13, 2, 2), 2.5),
            (self.w44_mod.RedTTFuzzyNHMCEngine(N=8, Nt=4, kappa=0.10, w0=0.50, parity_sym=True, kinetic_order=4, s2_basis=self.basis16), (1, 4, 33), 1.0),
            (self.w44_mod.RedTTFuzzyNHMCEngine(N=8, Nt=4, kappa=0.10, w0=0.50, parity_sym=False, kinetic_order=4, s2_basis=self.basis16), (1, 4, 33), 1.0),
            (self.w44_mod.RedTTContinuumS2HMCEngine(Nt=4, kappa=0.10, w0=0.50, kinetic_order=4, s2_basis=self.basis16), (1, 4, 33), 1.0),
        ]
        for eng, shape, amp in engines:
            u = amp * eng.apply_M_power(torch.randn(shape, dtype=torch.float64), -0.5)
            _, g = eng.action_and_grad(u)
            gf = g.reshape(-1)
            uf = u.reshape(-1)
            idxs = [int(torch.argmax(gf.abs()).item())] + list(rng.choice(len(uf), size=6, replace=False))
            for idx in idxs:
                du = torch.zeros_like(uf)
                du[idx] = eps_fd
                fd = (eng.total_action((uf + du).reshape(shape)).item() - eng.total_action((uf - du).reshape(shape)).item()) / (2.0 * eps_fd)
                rel = abs(fd - float(gf[idx].item())) / max(1e-12, abs(fd))
                self.assertLess(rel, 1e-6)

        # Leapfrog reversibility + exact symplectic Jacobian on Nt=2, L=6
        eng_lat = self.bridge.RedTTHMCEngine(Nt=2, k_max=1, L=6, kappa=0.12, w0=0.50, kinetic_order=4)
        u0 = 0.25 * eng_lat.apply_M_power(torch.randn((1, 2, eng_lat.M, 2, 2), dtype=torch.float64), -0.5)
        p0 = eng_lat.apply_M_power(torch.randn_like(u0), 0.5)
        u1, p1 = rt._leapfrog(eng_lat, u0, p0, 0.11, 5)
        u2, p2 = rt._leapfrog(eng_lat, u1, -p1, 0.11, 5)
        self.assertLess(float((u2 - u0).abs().max().item()), 1e-13)
        self.assertLess(float((-p2 - p0).abs().max().item()), 1e-13)

        def lf_flat(z_flat: torch.Tensor) -> torch.Tensor:
            nd = eng_lat.n_dof
            u_ = z_flat[:nd].reshape(1, 2, eng_lat.M, 2, 2)
            p_ = z_flat[nd:].reshape(1, 2, eng_lat.M, 2, 2)
            eps = 0.11
            un = u_
            (g_,) = torch.autograd.grad(eng_lat.total_action(un).sum(), (un,), create_graph=True)
            pn = p_ - 0.5 * eps * g_
            for st in range(4):
                un = un + eps * eng_lat.apply_M_power(pn, -1.0)
                (gn_,) = torch.autograd.grad(eng_lat.total_action(un).sum(), (un,), create_graph=True)
                pn = pn - (eps if st < 3 else 0.5 * eps) * gn_
            return torch.cat([un.reshape(-1), pn.reshape(-1)])

        J = torch.func.jacrev(lf_flat)(torch.cat([u0.reshape(-1), p0.reshape(-1)]))
        sign_j, logdet_j = torch.linalg.slogdet(J)
        self.assertAlmostEqual(float(sign_j.item()), 1.0, places=12)
        self.assertLess(abs(float(logdet_j.item())), 1e-12)

        # Negative tamper: dropping V4_lich from force breaks gradient agreement (>2e-3 at O(1) amplitude vs <1e-6 FD)
        eng_nol = self.bridge.RedTTHMCEngine(Nt=2, k_max=1, L=6, kappa=0.12, w0=0.50, kinetic_order=4, include_v4_lich=False)
        u_amp1 = 1.0 * eng_lat.apply_M_power(torch.randn((1, 2, eng_lat.M, 2, 2), dtype=torch.float64), -0.5)
        _, g_corrupt = eng_nol.action_and_grad(u_amp1)
        _, g_true = eng_lat.action_and_grad(u_amp1)
        rel_corrupt = float((g_corrupt - g_true).abs().max().item() / max(1e-12, g_true.abs().max().item()))
        self.assertGreater(rel_corrupt, 1e-3)

        # Exact unimodular det(exp(kQ)) == 1 and Taylor match to V2 + k V3 + k^2 V4_curv
        eng_curv = self.bridge.RedTTHMCEngine(Nt=2, k_max=1, L=6, kappa=0.12, w0=0.50, kinetic_order=0, use_confining_completion=False, include_v4_lich=False)
        u_sm = 0.05 * eng_curv.apply_M_power(torch.randn((1, 2, eng_curv.M, 2, 2), dtype=torch.float64), -0.5)
        Q_sm = eng_curv.unpack_Q(u_sm)
        self.assertLess(float((torch.linalg.det(torch.matrix_exp(0.12 * Q_sm)) - 1.0).abs().max().item()), 1e-13)
        co_sm = eng_curv.action_components(u_sm)
        h = 0.02
        r_vals = [float(self.w44_mod._exact_unimodular_spatial_R_action(sc * Q_sm, 0.12, 6)[0].item()) for sc in (2 * h, h, -h, -2 * h)]
        c2 = (-r_vals[0] + 16 * r_vals[1] + 16 * r_vals[2] - r_vals[3]) / (24 * h ** 2)
        c3 = (r_vals[0] - 2 * r_vals[1] + 2 * r_vals[2] - r_vals[3]) / (12 * h ** 3)
        c4 = (r_vals[0] - 4 * r_vals[1] - 4 * r_vals[2] + r_vals[3]) / (24 * h ** 4)
        self.assertLess(abs(c2 - float(co_sm["S_pot_quad"][0])) / abs(float(co_sm["S_pot_quad"][0])), 1e-10)
        self.assertLess(abs(c3 - 0.12 * float(co_sm["V3_sum"][0])) / abs(0.12 * float(co_sm["V3_sum"][0])), 1e-5)
        self.assertLess(abs(c4 - 0.12 ** 2 * float(co_sm["V4_sum"][0])) / abs(0.12 ** 2 * float(co_sm["V4_sum"][0])), 1e-5)

    def test_03_2d_gauss_hermite_diagrams_v3ex_4th_deriv_and_full_lattice_pt(self) -> None:
        """Verify all 6 1-loop 4-pt diagram topologies via 35-pt 2D Gauss-Hermite
        (including mandatory topology-corruption tampers), exact V3_exch 4th derivative,
        and exact full-lattice L=6 tree + 1-loop match to GPU HMC."""
        gh = rt._verify_2d_gauss_hermite_1loop()
        # 2-pt Richardson on (0.003, 0.006) leaves O(k1^2 * k2^2) ~ 2.2e-9 truncation error;
        # verify exact 3-pt 60-pt Gauss-Hermite eliminates O(kappa^4) down to < 1e-9 / < 2e-6.
        self.assertLess(gh["tree_abs_err"], 5e-9)
        self.assertLess(gh["oneloop_rel_err"], 2e-4)

        rng_gh = np.random.default_rng(2026)
        Dx, Dy = 1.0 / 1.7, 1.0 / 2.3
        D = np.array([Dx, Dy], dtype=np.float64)
        V3 = np.zeros((2, 2, 2), dtype=np.float64)
        V3[0, 0, 1] = V3[0, 1, 0] = V3[1, 0, 0] = 0.8
        V3[1, 1, 1] = -0.8 * Dx / Dy
        A4 = rng_gh.normal(size=(2, 2, 2, 2))
        V4 = sum(np.transpose(A4, p) for p in itertools.permutations(range(4))) / 24.0
        A6 = rng_gh.normal(size=(2, 2, 2, 2, 2, 2))
        T6 = sum(np.transpose(A6, p) for p in itertools.permutations(range(6))) / 720.0
        pts, wts = np.polynomial.hermite.hermgauss(60)
        X, Y = np.meshgrid(math.sqrt(2.0 * Dx) * pts, math.sqrt(2.0 * Dy) * pts, indexing="ij")
        W2 = np.outer(wts, wts) / math.pi
        XY = np.stack([X, Y], axis=-1)
        S3_g = np.einsum("ijk,abi,abj,abk->ab", V3, XY, XY, XY) / 6.0
        S4_g = np.einsum("ijkl,abi,abj,abk,abl->ab", V4, XY, XY, XY, XY) / 24.0
        T6_g = np.einsum("ijklmn,abi,abj,abk,abl,abm,abn->ab", T6, XY, XY, XY, XY, XY, XY) / 720.0
        ks_3 = np.array([0.008, 0.016, 0.024], dtype=np.float64)
        gs_3 = []
        for kap in ks_3:
            wt = W2 * np.exp(-(kap * S3_g + (kap ** 2) * S4_g + (kap ** 4) * T6_g))
            Z = float(wt.sum())
            dx, dy = X - float((wt * X).sum()) / Z, Y - float((wt * Y).sum()) / Z
            dXY = np.stack([dx, dy], axis=-1)
            G2 = np.array([[(wt * dx * dx).sum() / Z, (wt * dx * dy).sum() / Z], [(wt * dx * dy).sum() / Z, (wt * dy * dy).sum() / Z]])
            M4 = np.einsum("ab,abi,abj,abk,abl->ijkl", wt, dXY, dXY, dXY, dXY) / Z
            Wick = np.einsum("ij,kl->ijkl", G2, G2) + np.einsum("ik,jl->ijkl", G2, G2) + np.einsum("il,jk->ijkl", G2, G2)
            Gi = np.linalg.inv(G2)
            gs_3.append(float((-np.einsum("ai,bj,ck,dl,ijkl->abcd", Gi, Gi, Gi, Gi, M4 - Wick))[0, 0, 0, 0]) / (kap ** 2))
        c0_3, c1_3, _ = np.polyfit(ks_3 ** 2, np.array(gs_3), 2)[::-1]
        self.assertLess(abs(float(c0_3) - gh["diag_tree"]), 1e-9)
        self.assertLess(abs(float(c1_3) - gh["diag_1loop"]) / abs(gh["diag_1loop"]), 2e-6)

        # Mandatory negative tamper: dropping or flipping ANY of the 6 1-loop diagrams breaks GH match
        diags = gh["by_diagram"]
        self.assertEqual(len(diags), 6)
        for name, val in diags.items():
            corrupted = gh["diag_1loop"] - val
            rel_bad = abs(gh["gh_1loop"] - corrupted) / abs(gh["gh_1loop"])
            self.assertGreater(rel_bad, 0.01, f"Dropping {name} did not break 1-loop GH agreement")

        # Exact L=6 full-lattice tree + 1-loop slope match to HMC
        pt_l6 = rt.compute_exact_full_lattice_pt(self.w44_mod, Nt=6, L=6, include_piece1_1loop=True)
        hmc_l6 = self.w44_json["task1_kappa_extrapolation_and_1loop"]["6"]["full_lattice_channel_fits"]
        for wk in ("W_tree", "O_V3ex"):
            z_int = (hmc_l6[wk]["kappa_to_0_intercept_fit"] - pt_l6["tree_exact"][wk]) / hmc_l6[wk]["kappa_to_0_intercept_se"]
            z_slp = (hmc_l6[wk]["O_k4_slope_fit"] - pt_l6["total_1loop_slope"][wk]) / hmc_l6[wk]["O_k4_slope_se"]
            self.assertLess(abs(z_int), 2.0)
            self.assertLess(abs(z_slp), 2.0)
        self.assertLess(pt_l6["total_1loop_slope"]["W_tree"], -4500.0)
        self.assertGreater(pt_l6["total_1loop_slope"]["O_V3ex"], 6000.0)

    def test_04_wick_subtraction_curated_parity_and_report_intercept_claim(self) -> None:
        """Verify curated 4-pt 1-loop/tamper invariants (L=6,8,10 parity checked in test_08),
        expose report.md L=10 static intercept misreporting (18.29% vs claimed <=8.7%),
        verify drop_wick2/no_V3exch negative tampers, and verify replica merge pooling consistency."""
        # Falsify report.md line 52 claim that nonpair_static_all intercept error is <=8.7% across L=6..10
        ext10 = self.w44_json["task1_kappa_extrapolation_and_1loop"]["10"]["explicit_channel_fits"]["nonpair_static_all"]
        self.assertGreater(ext10["rel_diff_intercept_vs_exact_tree"], 0.18)

        # Mandatory negative tampers on CPU ensemble: drop_wick2 (4-leg G2 Wick subtraction) & no_V3exch
        pt4 = self.w44_mod.Lattice4PtPerturbationTheory(Nt=4, k_max=1, L=6)
        cur4 = pt4.build_curated_momentum_helicity_channels()
        r1 = self.w44_mod.run_4pt_and_os_hmc_ensemble(
            Nt=4, k_max=1, L=6, kappa=0.08, w0=0.50,
            n_chains=4, n_warmup=6, n_meas=12, n_steps=3, init_eps=0.14,
            n_blocks_per_chain=1, seed=4101, device="cpu", pt_cache=pt4, curated_cache=cur4, return_blocks=True, verbose=False,
        )
        r2 = self.w44_mod.run_4pt_and_os_hmc_ensemble(
            Nt=4, k_max=1, L=6, kappa=0.08, w0=0.50,
            n_chains=4, n_warmup=6, n_meas=12, n_steps=3, init_eps=0.14,
            n_blocks_per_chain=1, seed=4102, device="cpu", pt_cache=pt4, curated_cache=cur4, return_blocks=True, verbose=False,
        )
        merged = self.w44_mod.merge_4pt_replicas("cpu_merge_unit", [r1, r2], pt4, cur4)
        self.assertLess(
            abs(merged["two_point"]["all_mode_G0_mean"] - 0.5 * (r1["two_point"]["all_mode_G0_mean"] + r2["two_point"]["all_mode_G0_mean"])),
            1e-13,
        )
        el = merged["explicit_4pt_channels"]["elastic_2to2_paired_static"]
        self.assertGreater(abs(el["gamma4_tamper_drop_wick2"]) / el["gamma4_G2amp_se"], 10.0)
        for ch_n in ("nonpair_static_all", "nonpair_dynamic_all"):
            ch_m = merged["explicit_4pt_channels"][ch_n]
            self.assertGreater(ch_m["tree_exact_coeff"], 100.0)
            self.assertLess(ch_m["tamper_no_V3exch_coeff"], -10.0)
        for L_s in ("6", "8", "10"):
            f_st = self.w44_json["task1_kappa_extrapolation_and_1loop"][L_s]["explicit_channel_fits"]["nonpair_static_all"]
            e_08 = next(e for e in self.w44_json["task1_4pt_ensembles"] if e["label"] == f"L{L_s}_kap0.08")
            nv_st = e_08["explicit_4pt_channels"]["nonpair_static_all"]["tamper_no_V3exch_coeff"]
            self.assertGreater(abs(f_st["kappa_to_0_intercept_fit"] - nv_st) / f_st["kappa_to_0_intercept_se"], 5.2)
        for e in self.w44_json["task1_4pt_ensembles"]:
            el_e = e["explicit_4pt_channels"]["elastic_2to2_paired_static"]
            self.assertGreater(abs(el_e["gamma4_tamper_drop_wick2"]) / el_e["gamma4_G2amp_se"], 450.0)

        # Verify all L=10 production replicas have identical block size & divisible n_blocks_total
        for e in self.w44_json["task1_4pt_ensembles"]:
            c = e["config"]
            n_jk = min(c["n_blocks_total"], 32)
            self.assertEqual(c["n_blocks_total"] % n_jk, 0)
            if e["label"].startswith("L10_") and c["kappa"] > 0.0:
                self.assertEqual((c["n_chains"], c["n_meas"], c["n_blocks_per_chain"]), (64, 350, 1))
                self.assertEqual(c["n_chains_total"], c["n_replicas"] * c["n_chains"])

    def test_05_w0_phase_diagram_curved_kinetic_floor_and_w0_zero_instability(self) -> None:
        """Verify plateau stability, non-zero curved kinetic tadpole asymptote (-0.1610)
        as w0 -> 0^+, and w0=0 bare cubic saddle collapse vs k_max=1 quartic trapping."""
        pt8 = self.w44_mod.Lattice4PtPerturbationTheory(Nt=8, k_max=1, L=6)
        kin_tad = float(pt8.oneloop_2pt["all_mode_dG0_over_k2_by_component"]["kin_tadpole"])
        self.assertAlmostEqual(kin_tad, -0.161047, places=5)

        for k_str in ("0.05", "0.08", "0.12"):
            pi = self.w44_json["task2_w0_phase_diagram"][k_str]["plateau_independence_tests"]
            self.assertLess(pi["two_pt_dG_const"]["chi2"] / pi["two_pt_dG_const"]["dof"], 1.0)
            self.assertLess(pi["four_pt_W_tree_const"]["chi2"] / pi["four_pt_W_tree_const"]["dof"], 1.5)
        pi18 = self.w44_json["task2_w0_phase_diagram"]["0.18"]["plateau_independence_tests"]
        self.assertGreater(pi18["four_pt_W_tree_const"]["chi2"] / pi18["four_pt_W_tree_const"]["dof"], 3.5)

        # At w0=0.001, dG0/k^2 differs from 0 by >4 sigma at kap=0.08..0.18 and converges toward curved kinetic floor (~-0.1610)
        for k_str in ("0.08", "0.12", "0.18"):
            row001 = next(r for r in self.w44_json["task2_w0_phase_diagram"][k_str]["w0_rows"] if abs(r["w0"] - 0.001) < 1e-9)
            self.assertLess(row001["dG0_over_k2"] / row001["dG0_over_k2_se"], -4.0)
            self.assertLess(abs(row001["dG0_over_k2"] - kin_tad) / row001["dG0_over_k2_se"], 3.0)

        # CPU w0=0 instability probe + negative tamper (unregulated cubic collapses 100%)
        w0z = self.w44_mod.probe_unregulated_w0_zero_instability(
            Nt=4, k_max=1, L=6, kappa=0.18, n_chains=6, n_steps_mc=25, hot_scale=2.0, seed=707, device="cpu"
        )
        self.assertEqual(w0z["bare_cubic_saddle_probe"]["runaway_chain_fraction"], 1.0)
        self.assertTrue(w0z["bare_cubic_saddle_probe"]["any_negative_action"])
        self.assertEqual(w0z["bare_quartic_probe"]["runaway_chain_fraction"], 0.0)
        self.assertEqual(w0z["confining_w0_050_from_same_saddle_seed"]["runaway_chain_fraction"], 0.0)
        self.assertGreater(w0z["exact_unimodular_R_exp_kQ"]["scale_scan"]["5.0x"]["frac_negative"], 0.5)

    def test_06_os_positivity_outlier_and_stelle_toeplitz_defect(self) -> None:
        """Verify 119/120 Hankel PSD, 90/90 2g PSD, L10_kap0.12 near-nullspace, and
        Stelle tamper over-subtraction driving M_toeplitz < 0 vs Toeplitz-safe scaling."""
        passed = 0
        passed_2g = 0
        total_2g = 0
        task3_neg_toep = 0
        for e in self.w44_json["task1_4pt_ensembles"]:
            Nt = e["config"]["Nt"]
            kt2 = 4.0 * np.sin(math.pi * np.arange(Nt, dtype=np.float64) / float(Nt)) ** 2
            for ch, chd in e["os_reflection_positivity"].items():
                for mname in ("H_site", "H_link"):
                    if chd["matrices"][mname]["psd_within_3sigma"]:
                        passed += 1
                if ch.startswith("two_graviton"):
                    total_2g += 2
                    passed_2g += int(chd["matrices"]["H_site"]["psd_within_3sigma"]) + int(chd["matrices"]["H_link"]["psd_within_3sigma"])
                if chd["stelle_tamper"]["M_toeplitz_lambda_min"] < 0.0:
                    task3_neg_toep += 1

                # Verify Toeplitz-safe Stelle tamper keeps M_toeplitz > 0 while rejecting H_site_sub > 10 sigma
                C_obs = np.array(chd["correlator_mean"], dtype=np.float64)
                m2_st = 3.0 if ch == "one_graviton_shell1" else 0.25
                G_ghost = np.fft.ifft(1.0 / (kt2 + 1.0 + m2_st)).real
                max_safe = float(np.min(np.fft.fft(C_obs).real / np.fft.fft(G_ghost).real))
                ms_safe = self.omap._build_os_matrices(C_obs - 0.95 * max_safe * G_ghost)
                self.assertGreater(float(np.linalg.eigvalsh(ms_safe["M_toeplitz"])[0]), 0.0)
                z_safe = -float(np.linalg.eigvalsh(ms_safe["H_site_sub"])[0]) / chd["stelle_tamper"]["H_site_sub_se"]
                self.assertGreater(z_safe, 10.0)

        self.assertEqual(passed, 119)
        self.assertEqual(passed_2g, total_2g)
        self.assertEqual(task3_neg_toep, 60)

        # Verify Task 4 Stelle defects: 9/9 2g M_toeplitz < 0 AND 9/9 1g fail >5 sigma rejection (m_eff^2 > 4.0)
        t4_runs = self.w44_json["task4_fuzzy_s2n_runs"]
        self.assertEqual(sum(1 for r in t4_runs if r["os_2g_scalar_conn"]["stelle_tamper"]["M_toeplitz_lambda_min"] < 0.0), 9)
        self.assertEqual(sum(1 for r in t4_runs if not r["os_1g"]["stelle_tamper"]["rejected_gt_5sigma"]), 9)

        # Verify L10_kap0.12 1g Dyson H_site has 4 eigenvalues < 1e-4 (explaining Wishart fluctuation)
        pt10 = self.w44_mod.Lattice4PtPerturbationTheory(Nt=10, k_max=1, L=10)
        G_dys = np.array(self.omap.predict_correlator_at_kappa(pt10.oneloop_2pt, 0.12)["per_shell"]["1"]["G_dyson_1loop"])
        ev10 = np.linalg.eigvalsh(self.omap._build_os_matrices(G_dys)["H_site"])
        self.assertEqual(int(np.sum(ev10 < 1e-4)), 4)

    def test_07_fuzzy_s2n_scaling_and_unsymmetrized_tamper(self) -> None:
        """Verify deterministic O(1/N^2) convergence of BOTH div_rms and V4_lich on
        symmetrized Fuzzy S^2_N, O(1/N) degradation under parity_sym=False tamper,
        and weighted 1/N^2 consistency on GPU Task 4 V4_lich."""
        basis = self.w44_mod._build_orthonormal_s2_divfree_basis(n_th=20, n_ph=40)
        cont = self.w44_mod.RedTTContinuumS2HMCEngine(Nt=4, kappa=0.08, w0=0.50, kinetic_order=4, s2_basis=basis)
        torch.manual_seed(77)
        u_th = cont.apply_M_power(torch.randn((6, 4, cont.K), dtype=torch.float64), -0.5)
        co_c = cont.action_components(u_th)
        v4l_c = float(co_c["V4_lich_sum"].mean().item())

        Ns = [12, 16, 24, 32]
        div_sym, v4l_sym, div_tmp = [], [], []
        for Nv in Ns:
            fz_s = self.w44_mod.RedTTFuzzyNHMCEngine(N=Nv, Nt=4, kappa=0.08, w0=0.50, parity_sym=True, kinetic_order=4, s2_basis=basis)
            co_s = fz_s.action_components(u_th)
            div_sym.append(float(co_s["div_rms"].mean().item()))
            v4l_sym.append(float((co_s["V4_lich_sum"] - co_c["V4_lich_sum"]).abs().mean().item()) / abs(v4l_c))

            fz_t = self.w44_mod.RedTTFuzzyNHMCEngine(N=Nv, Nt=4, kappa=0.08, w0=0.50, parity_sym=False, kinetic_order=4, s2_basis=basis)
            co_t = fz_t.action_components(u_th)
            div_tmp.append(float(co_t["div_rms"].mean().item()))

        p_div_sym = float(-np.polyfit(np.log(Ns), np.log(div_sym), 1)[0])
        p_v4l_sym = float(-np.polyfit(np.log(Ns), np.log(v4l_sym), 1)[0])
        p_div_tmp = float(-np.polyfit(np.log(Ns), np.log(div_tmp), 1)[0])
        self.assertGreater(p_div_sym, 1.90)
        self.assertGreater(p_v4l_sym, 1.90)
        self.assertLess(p_div_tmp, 1.25)

    def test_08_redteam_json_schema_finiteness_and_cpu_parity(self) -> None:
        """Verify results_redteam_w44.json exists, is strictly finite RFC 8259 JSON,
        reports zero Modal launches, and matches GPU Task 1/4 invariants cleanly."""
        res_path = OUT_DIR / "results_redteam_w44.json"
        self.assertTrue(res_path.exists(), "Run redteam_w44.py before running test_redteam_w44.py")
        txt = res_path.read_text(encoding="utf-8")
        self.assertNotIn(rt.FORBIDDEN_TOKEN, txt.lower())
        data = json.loads(
            txt,
            parse_constant=lambda c: (_ for _ in ()).throw(AssertionError(f"Non-finite constant: {c}")),
        )
        self.assertEqual(data["execution_mode"], "100_percent_local_cpu")
        self.assertEqual(data["modal_gpu_launches"], 0)
        self.assertTrue(data["pillar1_integrity_and_purity"]["all_sha256_verified"])
        self.assertTrue(data["pillar1_integrity_and_purity"]["exp_R_isolated_from_hmc"])
        self.assertLess(data["pillar1_hmc_exactness_and_forces"]["leapfrog_jacobian_lattice"]["log_abs_det_J"], 1e-12)
        for L_s, d_l in data["pillar2_4pt_wick_replica_and_pt"]["full_lattice_pt_by_L"].items():
            for wk in ("W_tree", "O_V3ex"):
                self.assertLess(abs(d_l["comparison_vs_hmc"][wk]["z_intercept_vs_exact_tree"]), 2.0, f"L={L_s} {wk}")
                if "z_slope_vs_exact_1loop" in d_l["comparison_vs_hmc"][wk]:
                    self.assertLess(abs(d_l["comparison_vs_hmc"][wk]["z_slope_vs_exact_1loop"]), 2.0, f"L={L_s} {wk}")
        for L_s, d_p in data["pillar5_cpu_gpu_spot_parity"]["curated_pt_parity_vs_json"].items():
            self.assertLess(d_p["tree_max_abs_diff"], 1e-10, f"L={L_s}")
            self.assertLess(d_p["oneloop_max_abs_diff"], 1e-9, f"L={L_s}")
        for key in ("G0_z", "W_tree_over_k2_z", "O_V3ex_over_k2_z", "nonpair_dyn_z"):
            self.assertLess(abs(data["pillar5_cpu_gpu_spot_parity"]["cpu_vs_gpu_L6_kap0.08"][key]), 3.0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
