#!/usr/bin/env python3
"""100% Local CPU Unit Test Suite for Covariant 4D ADM One-Loop Quantum Gravity (W4-1-FIX).

Strictly zero Modal launches, zero skipped tests, zero relaxed tolerances, and
zero forbidden identifier substrings. Includes negative tamper checks proving
measurable failure when mu^2, subspace projectors, constraints, R^(d), or Gaunt
modes are corrupted, and closes all 5 W4.5-RT-W41 coverage gaps.
"""
from __future__ import annotations

import ast
import inspect
import json
import math
import os
import sys
import unittest

import numpy as np
import torch

_HERE = os.path.dirname(os.path.abspath(__file__))
_REF_UNIFIED = os.path.abspath(os.path.join(_HERE, "..", "..", "unified_20261129"))
for _p in (_HERE, _REF_UNIFIED):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import covariant_adm_oneloop as mod  # noqa: E402
import oneloop_4pt_amplitude as ref_amp  # noqa: E402
import redteam_oneloop as rt  # noqa: E402


class TestCovariantADMOneLoopFix(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.dev = torch.device("cpu")
        cls.p4_b = ref_amp.make_4pt_kinematics(
            1.2, math.pi / 3.0, 0.4, (0.31, -0.47, 0.22), (0.18, -0.12, 0.21)
        )
        cls.p4_cm = ref_amp.make_4pt_kinematics(
            1.2, math.pi / 3.0, 0.4, (0.31, -0.47, 0.22), (0.0, 0.0, 0.0)
        )

    def test_01_zero_modal_and_naming_hygiene(self) -> None:
        """Never import modal at top level or instantiate modal.App on CPU; enforce timeout<=1800 and hygiene."""
        import unittest.mock as mock

        self.assertFalse(hasattr(mod, "app"))
        self.assertFalse(hasattr(ref_amp, "app"))

        import types

        # Verify CPU execution never instantiates modal.App or imports modal into sys.modules
        _fake_modal = types.SimpleNamespace(
            App=mock.MagicMock(side_effect=AssertionError("modal.App must never be instantiated on CPU"))
        )
        with mock.patch.dict(sys.modules, {"modal": _fake_modal}):
            _ = mod.pv_5ghost_params(2.5)
        self.assertNotIn("modal", sys.modules)

        fp_mod = os.path.join(_HERE, "covariant_adm_oneloop.py")
        with open(fp_mod, "r", encoding="utf-8") as f:
            src_mod = f.read()
        tree = ast.parse(src_mod, filename=fp_mod)
        for node in tree.body:
            if isinstance(node, ast.Import):
                for alias in node.names:
                    self.assertNotEqual(alias.name.split(".")[0], "modal")
            elif isinstance(node, ast.ImportFrom) and node.module:
                self.assertNotEqual(node.module.split(".")[0], "modal")

        # AST verify @app.function timeout <= 1800 inside _launch_modal_campaign
        modal_ast = ast.parse(inspect.getsource(mod._launch_modal_campaign))
        timeouts = []
        for n in ast.walk(modal_ast):
            if isinstance(n, ast.Call):
                for kw in n.keywords:
                    if kw.arg == "timeout" and isinstance(kw.value, ast.Constant):
                        timeouts.append(int(kw.value.value))
        self.assertTrue(len(timeouts) >= 1)
        for t_val in timeouts:
            self.assertLessEqual(t_val, 1800)

        forbidden = "".join(["o", "r", "x"])
        for fn in ("covariant_adm_oneloop.py", "test_covariant_adm_oneloop.py"):
            fp = os.path.join(_HERE, fn)
            self.assertTrue(os.path.isfile(fp), f"Missing core file {fn}")
            with open(fp, "r", encoding="utf-8") as f:
                self.assertNotIn(forbidden, f.read().lower(), f"Found forbidden string in {fn}")

        for opt_fn in ("report.md", "results_covariant_adm_oneloop.json"):
            fp = os.path.join(_HERE, opt_fn)
            if os.path.isfile(fp):
                with open(fp, "r", encoding="utf-8") as f:
                    txt = f.read()
                self.assertNotIn(forbidden, txt.lower(), f"Found forbidden string in {opt_fn}")
                if opt_fn.endswith(".json"):
                    data = json.loads(txt, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))
                    if data.get("mode") == "full" and os.path.isfile(os.path.join(_HERE, "report.md")):
                        exp_hashes = mod.compute_sha256_manifest(
                            _HERE, ["covariant_adm_oneloop.py", "test_covariant_adm_oneloop.py", "report.md"]
                        )
                        self.assertEqual(data.get("sha256_hashes"), exp_hashes)

    def test_02_adm_4d_and_jet_exact_identities_and_d4_dh3_subspace(self) -> None:
        """Verify 3D/4D/d-dim lift, ADMJetND(4/5/6, d=4, dh=3.0) < 1e-12 vs 3D H4/H5/H6, and Q->0 trace identities."""
        lt = torch.tensor([[1.7, -0.9, 2.3], [-2.1, 1.4, -0.8]], dtype=torch.float64)
        ev_ref = ref_amp.ADMOneLoop4PtEvaluator(self.p4_b, (+2, +2, +2, +2), m_ir=0.0)
        r_ref = ev_ref.eval_integrand_batch(lt, "single_ball", 1e9)
        r_4d = mod.eval_adm_4d(self.p4_b, (+2, +2, +2, +2), lt, mu=0.0, scheme="fdh_2pol")
        for k, kr in (
            ("box", "box"),
            ("triangle", "triangle"),
            ("bubble", "bubble"),
            ("1pr_vertex", "1pr_vertex"),
            ("1pr_self", "1pr_self"),
            ("total", "total_h3_h4"),
        ):
            rel = float(torch.max((r_4d[k] - r_ref[kr]).abs() / r_ref[kr].abs().clamp(min=1e-30)).item())
            self.assertLess(rel, 1e-13, f"3D reference mismatch in {k}: {rel}")

        # Verify n=4 (d=3, dh=3), (d=4, dh=4), and fixed (d=4, dh=3.0) vs eval_H4_d_sym
        ks4 = [
            np.array([0.7, -0.4, 0.5]),
            np.array([-0.5, 0.8, -0.2]),
            np.array([0.2, 0.3, -0.6]),
            np.array([-0.4, -0.7, 0.3]),
        ]
        Q4, P4, K4 = [], [], []
        for k in ks4:
            p_t = np.array([np.linalg.norm(k), k[0], k[1], k[2]], dtype=complex)
            Qt = torch.tensor(ref_amp.spatial_tt_pol(p_t, +2)[0], dtype=torch.complex128).unsqueeze(0)
            Q4.append(Qt)
            P4.append(-1j * np.linalg.norm(k) * Qt)
            K4.append(torch.tensor(k, dtype=torch.complex128).unsqueeze(0))
        v4_sym3 = mod.eval_H4_d_sym(Q4, P4, K4, d_h4=3.0)[0]
        v4_jet3 = mod.ADMJetND(4, 3, 3.0).eval_H_n_batch(Q4, P4, K4)["total"][0]
        self.assertLess(abs(v4_sym3 - v4_jet3) / abs(v4_sym3), 1e-13)

        Q4d = [torch.zeros((1, 4, 4), dtype=torch.complex128) for _ in range(4)]
        P4d = [torch.zeros((1, 4, 4), dtype=torch.complex128) for _ in range(4)]
        K4d = [torch.zeros((1, 4), dtype=torch.complex128) for _ in range(4)]
        for i in range(4):
            Q4d[i][:, :3, :3] = Q4[i]
            P4d[i][:, :3, :3] = P4[i]
            K4d[i][:, :3] = K4[i]
        v4_sym4 = mod.eval_H4_d_sym(Q4d, P4d, K4d, d_h4=4.0)[0]
        v4_jet4 = mod.ADMJetND(4, 4, 4.0).eval_H_n_batch(Q4d, P4d, K4d)["total"][0]
        self.assertLess(abs(v4_sym4 - v4_jet4) / abs(v4_sym4), 1e-13)

        # REAL_ISSUE #1 fix: ADMJetND(4, d=4, dh=3.0) at mu=0 MUST match eval_H4_d_sym(dh=3.0) to < 1e-12!
        v4_sym_dh3 = mod.eval_H4_d_sym(Q4d, P4d, K4d, d_h4=3.0)[0]
        j4_sub = mod.ADMJetND(4, 4, 3.0)
        self.assertTrue(j4_sub.use_subspace)
        v4_jet_d4_dh3 = j4_sub.eval_H_n_batch(Q4d, P4d, K4d)["total"][0]
        self.assertLess(abs(v4_sym_dh3 - v4_jet_d4_dh3) / abs(v4_sym_dh3), 1e-12)

        # Negative tamper on ADMJetND(4, d=4, dh=3.0): disabling use_subspace MUST fail measurably (> 0.2)!
        j4_bad = mod.ADMJetND(4, 4, 3.0)
        j4_bad.use_subspace = False
        j4_bad.dh_sub = 4
        v4_bad = j4_bad.eval_H_n_batch(Q4d, P4d, K4d)["total"][0]
        self.assertGreater(abs(v4_bad - v4_sym_dh3) / abs(v4_sym_dh3), 0.2)

        # Full verify_local_identities covers ADMJetND(4/5/6, d=4, dh=3.0), H56 mu=0 sub-channels, and Q->0 traces
        ids = mod.verify_local_identities(self.dev)
        self.assertLess(ids["rel_err_adm_4d_vs_ref3d"], 1e-13)
        self.assertLess(ids["rel_err_adm_jet5_vs_ref"], 1e-12)
        self.assertLess(ids["rel_err_adm_jet6_vs_ref"], 1e-12)
        self.assertLess(ids["rel_err_adm_jet4_d4_dh3_vs_sym"], 1e-12)
        self.assertLess(ids["rel_err_adm_jet4_d4_dh3_vs_ref3d"], 1e-12)
        self.assertLess(ids["rel_err_adm_jet5_d4_dh3_vs_ref3d"], 1e-12)
        self.assertLess(ids["rel_err_adm_jet6_d4_dh3_vs_ref3d"], 1e-12)
        self.assertLess(ids["rel_err_h56_mu0_fdh_vs_ref3d"], 1e-12)
        self.assertLess(ids["q0_trace_flat_tt_err"], 1e-14)
        self.assertLess(ids["q0_off_block_flat_tt_err"], 1e-14)
        self.assertLess(ids["q0_trace_curved_L_sub_err"], 1e-14)
        self.assertLess(ids["q0_extra_diag_curved_L_err"], 1e-14)
        self.assertLess(ids["rel_err_exact_ddim_d3_vs_ref"], 1e-10)

        # Explicit Q->0 trace tamper check: disabling use_subspace breaks tr(apply_flat_TT) and extra diag of curved_L
        rng = np.random.default_rng(7)
        T_r = torch.tensor(rng.normal(size=(1, 4, 4)) + 1j * rng.normal(size=(1, 4, 4)), dtype=torch.complex128)
        T_r = 0.5 * (T_r + T_r.transpose(-1, -2))
        W_r = torch.tensor(rng.normal(size=(1, 4)) + 1j * rng.normal(size=(1, 4)), dtype=torch.complex128)
        q0_bad = j4_bad.check_q0_trace_identities(K4d, T_r, W_r)
        self.assertGreater(q0_bad["tr_apply_flat_TT_err"], 0.1)

        # Verify Sector S + V == brute-force full d=5 TT basis
        B_modes = mod.build_full_ddim_tt_basis(torch.tensor([[1.7, -0.9, 2.3, 1.3, 0.0]], dtype=torch.float64))
        S_m = mod.build_sector_modes_in_d(torch.tensor([[1.7, -0.9, 2.3]], dtype=torch.float64), 1.3, 5, "S")
        V_m = mod.build_sector_modes_in_d(torch.tensor([[1.7, -0.9, 2.3]], dtype=torch.float64), 1.3, 5, "V")
        Bf = B_modes.reshape(9, 25)
        Pf = Bf.T.conj() @ Bf
        SV = torch.cat([S_m, V_m], dim=1).reshape(9, 25)
        PSV = SV.T.conj() @ SV
        self.assertLess(float(torch.max(torch.abs(Pf - PSV)).item()), 1e-13)

    def test_03_pv_moments_and_mu_parity(self) -> None:
        """5-ghost PV parameters must cancel all 5 moment conditions and ADM integrand must satisfy mu -> -mu."""
        for m_ir, M_pv in ((0.0, 2.5), (0.04, 2.0)):
            if m_ir == 0.0:
                Ms, cs = mod.pv_5ghost_params(M_pv)
                mu2 = np.concatenate([[0.0], Ms * Ms])
                all_c = np.concatenate([[1.0], cs])
                ln2 = np.concatenate([[0.0], np.log(Ms * Ms)])
            else:
                Ms, cs = mod.pv_5ghost_shifted(m_ir, M_pv)
                mu2 = np.concatenate([[m_ir * m_ir], Ms * Ms])
                all_c = np.concatenate([[1.0], cs])
                ln2 = np.log(mu2)
            self.assertLess(abs(np.sum(all_c)), 1e-12)
            self.assertLess(abs(np.sum(all_c * mu2)), 1e-11)
            self.assertLess(abs(np.sum(all_c * mu2 * mu2)), 1e-10)
            self.assertLess(abs(np.sum(all_c * mu2 * ln2)), 1e-11)
            self.assertLess(abs(np.sum(all_c * mu2 * mu2 * ln2)), 1e-10)

        lt = torch.tensor([[1.9, -1.3, 2.1]], dtype=torch.float64)
        for sch in ("fdh_2pol", "hv_5pol_4d"):
            rp = mod.eval_adm_4d(self.p4_b, (+2, +2, +2, +2), lt, mu=+1.7, scheme=sch)["total"]
            rm = mod.eval_adm_4d(self.p4_b, (+2, +2, +2, +2), lt, mu=-1.7, scheme=sch)["total"]
            self.assertLess(float(torch.abs(rp - rm).max().item()), 1e-13)

    def test_04_all_plus_tampers_baseline_and_hv5_h56(self) -> None:
        """Verify Test 1 tamper baseline indexing (M_pv=2.5, not 4.0), negative tampers, hv_5pol_4d H5+H6, and BDDK."""
        t1 = mod.run_test1_all_plus(
            device=self.dev,
            n_theta=2,
            n_phi=4,
            n_rad=2,
            M_pv_list=(1.5, 2.5, 4.0),
            include_h56=False,
            angles_and_boosts=[(math.pi / 3.0, (0.18, -0.12, 0.21), "boost_1_pi3")],
            run_exact_d_spot=False,
            schemes=("fdh_2pol",),
            run_tampers=True,
        )
        meta = t1["tamper_baseline_meta"]
        self.assertEqual(meta["baseline_idx"], 1)
        self.assertAlmostEqual(meta["baseline_M_pv"], 2.5, places=12)
        base_m25 = complex(*t1["mpv_scan"][1]["fdh_2pol"]["h34"])
        base_m40 = complex(*t1["mpv_scan"][2]["fdh_2pol"]["h34"])
        self.assertLess(abs(complex(*meta["baseline_h34"]) - base_m25), 1e-14)

        for name, thresh in (
            ("drop_mu", 0.99),
            ("no_lichnerowicz", 0.25),
            ("no_york", 0.02),
            ("no_R4", 0.15),
        ):
            entry = t1["tampers"][name]
            tv = complex(*entry["h34"])
            rel_25 = abs(tv - base_m25) / abs(base_m25)
            rel_40 = abs(tv - base_m40) / abs(base_m40)
            self.assertLess(abs(entry["rel_shift_vs_base"] - rel_25), 1e-14)
            self.assertGreater(entry["rel_shift_vs_base"], thresh)
            if name in ("no_york", "no_R4"):
                self.assertGreater(abs(rel_40 - rel_25), 1e-3)

        # Also check pointwise eval_adm_4d negative tampers (> 5% shift)
        lt_pw = torch.tensor([[2.1, -1.4, 3.2], [-1.7, 2.5, -0.9]], dtype=torch.float64)
        base_pw = mod.eval_adm_4d(self.p4_b, (+2, +2, +2, +2), lt_pw, mu=2.3, scheme="fdh_2pol")["total"]
        for name, kw in (
            ("drop_mu", dict(mu=0.0)),
            ("no_lich", dict(mu=2.3, include_lichnerowicz=False)),
            ("no_york", dict(mu=2.3, include_york=False)),
            ("no_R4", dict(mu=2.3, include_R4=False)),
        ):
            corrupt = mod.eval_adm_4d(self.p4_b, (+2, +2, +2, +2), lt_pw, scheme="fdh_2pol", **kw)["total"]
            rel = float(torch.max((corrupt - base_pw).abs() / base_pw.abs()).item())
            self.assertGreater(rel, 0.05, f"Pointwise tamper {name} had negligible effect ({rel})")

        # Verify genuine hv_5pol_4d (d_dim=4, d_h4=4.0) H5+H6 returns finite nonzero amplitudes
        lt1 = torch.tensor([[1.7, -0.9, 2.3]], dtype=torch.float64)
        r_hv56 = mod.eval_adm_h5_h6_mu(self.p4_b, (+2, +2, +2, +2), lt1, mu=1.5, scheme="hv_5pol_4d", batch_size=1)
        val_hv56 = complex(r_hv56["total_h5_h6"][0].item())
        self.assertTrue(math.isfinite(val_hv56.real) and math.isfinite(val_hv56.imag))
        self.assertGreater(abs(val_hv56), 1e-3)

        # Check BDDK reference boost invariance across frames
        ref_b = ref_amp.continuum_all_plus_reference(self.p4_b)
        ref_cm = ref_amp.continuum_all_plus_reference(self.p4_cm)
        self.assertLess(abs(abs(ref_b) - abs(ref_cm)) / abs(ref_cm), 1e-12)

    def test_05_self_energy_cusp_split_rmax_and_darboux_metric(self) -> None:
        """Verify E_p^2 Sigma_PP, cusp-split (1000,2000) M_pv=6.0 negative cancellation, and Darboux d/12, d/24."""
        n_hat, W_ang = mod.make_s2_grid(4, 8)
        inv_2pi3 = 1.0 / ((2.0 * math.pi) ** 3)
        p_ext = self.p4_b[0]
        kp_norm = float(np.linalg.norm(np.real(p_ext[1:])))

        # 1) Naive 3D ball Lambda=8: E_p^2 Sigma_PP is nonzero
        x, w = np.polynomial.legendre.leggauss(6)
        rn = 4.0 * (x + 1.0)
        drn = 4.0 * w
        lt8 = torch.tensor((rn[None, :, None] * n_hat[:, None, :]).reshape(-1, 3), dtype=torch.float64)
        wt8 = torch.tensor((drn[None, :] * (rn[None, :] ** 2) * W_ang[:, None] * inv_2pi3).reshape(-1), dtype=torch.complex128)
        _, _, p_qq, _ = mod.eval_pi1_self_energy_integrand(p_ext, -2, lt8, 0.0, "fdh_2pol", mode_P="QQ_only")
        _, _, p_pp, _ = mod.eval_pi1_self_energy_integrand(p_ext, -2, lt8, 0.0, "fdh_2pol", mode_P="PP_only")
        _, _, p_full, _ = mod.eval_pi1_self_energy_integrand(p_ext, -2, lt8, 0.0, "fdh_2pol", mode_P="full")
        v_qq = complex((wt8 * p_qq).sum().item()).real
        v_pp = complex((wt8 * p_pp).sum().item()).real
        v_full = complex((wt8 * p_full).sum().item()).real
        self.assertGreater(abs(v_pp), 0.1)
        self.assertGreater(abs(v_full - v_qq) / abs(v_full), 0.01)

        # 2) Cusp-split check + M_pv=6.0 unsplit (300,500) artifact vs cusp-split (1000,2000) restoration on 6x12!
        rn_sp, _ = mod._make_radial_panels_pv(6.0, 1000.0, 6, cusp_split_r=kp_norm)
        self.assertEqual(len(rn_sp), 24)
        self.assertTrue(np.all(rn_sp[:6] < kp_norm) and np.all((rn_sp[6:12] > kp_norm) & (rn_sp[6:12] < 3.0)))

        n_6, W_6 = mod.make_s2_grid(6, 12)
        res_old_6 = mod._eval_pi1_pv_richardson(p_ext, n_6, W_6, "fdh_2pol", 6.0, 300.0, 500.0, 10, self.dev, cusp_split_r=None)
        res_fix_6 = mod._eval_pi1_pv_richardson(p_ext, n_6, W_6, "fdh_2pol", 6.0, 1000.0, 2000.0, 10, self.dev, cusp_split_r=kp_norm)
        self.assertGreater(res_old_6["tot"], +3e-4)  # Unsplit (300,500) flips falsely positive!
        self.assertLess(res_fix_6["tot"], 0.0)       # Fixed cusp-split (1000,2000) restores negative!
        self.assertLess(abs(res_fix_6["tot"]), 2e-4)
        self.assertGreater(res_fix_6["cancel_frac_1_minus_abs_tot_over_bub"], 0.99)

        # 3) Negative tamper: nonuniform_constraints_mu0=True at M_pv=2.5 corrupts cancellation!
        Ms25, cs25 = mod.pv_5ghost_params(2.5)
        res_25 = mod._eval_pi1_pv_richardson(p_ext, n_hat, W_ang, "fdh_2pol", 2.5, 1000.0, 2000.0, 8, self.dev, cusp_split_r=kp_norm)
        outs_bad = []
        for Rm in (300.0, 500.0):
            rp, drp = mod._make_radial_panels_pv(2.5, Rm, 8, cusp_split_r=kp_norm)
            ltp = torch.tensor((rp[None, :, None] * n_hat[:, None, :]).reshape(-1, 3), dtype=torch.float64)
            wtp = (drp[None, :] * (rp[None, :] ** 2) * W_ang[:, None] * inv_2pi3).reshape(-1)
            pt_bad = np.zeros(len(wtp), dtype=np.complex128)
            for Mr, cr in zip([0.0] + list(Ms25), [1.0] + list(cs25)):
                _, _, ptot, _ = mod.eval_pi1_self_energy_integrand(
                    p_ext, -2, ltp, float(Mr), "fdh_2pol", mode_P="full", nonuniform_constraints_mu0=True
                )
                pt_bad += cr * ptot.numpy()
            outs_bad.append(complex(np.sum(wtp * pt_bad)))
        tot_bad = ((500.0**2 * outs_bad[1] - 300.0**2 * outs_bad[0]) / (500.0**2 - 300.0**2)).real
        self.assertGreater(abs(tot_bad), 10.0 * abs(res_25["tot"]))

        # 4) Darboux metric Jacobian d in {3, 4, 5}: G_Q -> d/12, M^{-1/2} -> d/24, M -> -d/12 (< 0.5%) + PV weight sum
        djac = mod.verify_darboux_metric_jacobian()
        for d_dim, n_dof in ((3, 5), (4, 9), (5, 14)):
            row = djac[f"d_{d_dim}"]
            self.assertEqual(row["n_traceless_sym_dof"], n_dof)
            self.assertLess(row["rel_err_G_vs_d_over_12"], 0.005)
            self.assertLess(row["rel_err_M_inv_half_vs_d_over_24"], 0.005)
            self.assertLess(row["rel_err_M_vs_minus_d_over_12"], 0.005)
        self.assertLess(abs(1.0 + np.sum(cs25)), 1e-13)

    def test_06_mmpp_uv_ir_healing_cm_pinch_scut_and_re_shortfall(self) -> None:
        """Verify [80,160] suppression, 0.15-ball CM pinch (+0.00668), tightened 12x24 s_cut (<2%), and Re shortfall."""
        n_u, W_u = mod.make_s2_grid(3, 6)
        inv_2pi3 = 1.0 / ((2.0 * math.pi) ** 3)
        xr, wr = np.polynomial.legendre.leggauss(3)
        tr_r, wt_r = 0.5 * (xr + 1.0), 0.5 * wr
        tr_b = ref_amp.klt_einstein_m4_mhv(self.p4_b, (0, 1))

        lr = math.log(160.0 / 80.0)
        rn = 80.0 * np.exp(lr * tr_r)
        drn = rn * lr * wt_r
        lt = torch.tensor((rn[None, :, None] * n_u[:, None, :]).reshape(-1, 3), dtype=torch.float64)
        wt = torch.tensor((drn[None, :] * (rn[None, :] ** 2) * W_u[:, None] * inv_2pi3).reshape(-1), dtype=torch.complex128)
        raw, pv_u = {}, {}
        for mv in (0.10, 0.015):
            Ms, cs = mod.pv_5ghost_shifted(mv, 1.5)
            v0 = complex((wt * mod.eval_adm_4d(self.p4_b, (-2, -2, +2, +2), lt, mu=mv, scheme="fdh_2pol")["total"]).sum().item()) / tr_b
            vu = v0
            for Mr, cr in zip(Ms, cs):
                vu += cr * complex((wt * mod.eval_adm_4d(self.p4_b, (-2, -2, +2, +2), lt, mu=float(Mr), scheme="fdh_2pol")["total"]).sum().item()) / tr_b
            raw[mv], pv_u[mv] = v0.real, vu.real
        d_raw = abs(raw[0.10] - raw[0.015])
        d_pv = abs(pv_u[0.10] - pv_u[0.015])
        self.assertGreater(d_raw, 0.05)
        self.assertLess(d_pv, 5e-5)
        self.assertGreater(d_raw / d_pv, 1000.0)

        # Negative tamper: nonuniform_constraints_mu0=True blows up CM Coulomb pole l = -k_0
        k_cm = [np.real(p[1:]) for p in self.p4_cm]
        v_mk0 = -k_cm[0]
        tr_cm = ref_amp.klt_einstein_m4_mhv(self.p4_cm, (0, 1))
        pts = torch.tensor(v_mk0[None, :] + 1e-3 * n_u, dtype=torch.float64)
        w_pin = torch.tensor(0.5 * ((1e-3) ** 3) * W_u * inv_2pi3, dtype=torch.complex128)
        b_uni = abs(complex((w_pin * mod.eval_adm_4d(self.p4_cm, (-2, -2, +2, +2), pts, mu=0.05)["bubble"]).sum().item()) / tr_cm)
        b_nonuni = abs(complex((w_pin * mod.eval_adm_4d(self.p4_cm, (-2, -2, +2, +2), pts, mu=0.05, nonuniform_constraints_mu0=True)["bubble"]).sum().item()) / tr_cm)
        self.assertLess(b_uni, 1e-4)
        self.assertGreater(b_nonuni, 0.1)
        self.assertGreater(b_nonuni / max(b_uni, 1e-30), 10000.0)

        # Direct 0.15-ball CM pinch verification: c_{-1} ~ +0.00668 / m_IR and Lichnerowicz tamper collapses it!
        lb = mod.eval_cm_local_ball_0p15_pinch(self.dev)
        self.assertGreater(lb["c_inv_m_4corners_sum"], 0.0065)
        self.assertLess(lb["c_inv_m_4corners_sum"], 0.0069)
        self.assertGreater(lb["c_inv_m_4x_k0"], 0.0065)
        self.assertLess(lb["c_inv_m_4x_k0"], 0.0069)
        self.assertLess(abs(lb["c_inv_m_no_lich"]), 1e-4)

        # Tightened s_cut_im grid (12x24, 10, 8, 10, sigma2=0.06) at m=0.08: < 2% error vs exact Dunbar-Norridge!
        sig_def = inspect.signature(mod.eval_mmpp_covariant_amplitude).parameters["sigma2"].default
        self.assertAlmostEqual(sig_def, 0.06, places=12)
        mv_cut = 0.08
        P_s4 = self.p4_b[0] + self.p4_b[1]
        Es = abs(float(np.real(P_s4[0])))
        P_vec = np.real(P_s4[1:])
        ks_b = [np.real(p[1:]) for p in self.p4_b]
        poles = [-ks_b[0] / np.linalg.norm(ks_b[0]), -ks_b[1] / np.linalg.norm(ks_b[1]), ks_b[2] / np.linalg.norm(ks_b[2]), ks_b[3] / np.linalg.norm(ks_b[3])]
        n_c, W_c = rt.build_bump_collinear_s2(poles, 12, 24, 10, 8, 10, sigma2=0.06, s_mid=0.06, s_max=1.8, eps_s=max(1e-6, 0.02 * mv_cut * mv_cut))
        r_st = ref_amp.exact_threshold_radius(n_c, P_s4, mv_cut)
        p_par = n_c @ P_vec
        P2 = float(np.dot(P_vec, P_vec))
        m2 = mv_cut * mv_cut
        gp = (r_st / np.sqrt(r_st**2 + m2)) + ((r_st + p_par) / np.sqrt(r_st**2 + 2.0 * r_st * p_par + P2 + m2))
        h_c = 1e-6 * r_st
        def dpinch(rv): return Es - np.sqrt(rv**2 + m2) - np.sqrt(rv**2 + 2.0 * rv * p_par + P2 + m2)
        rp_v = mod.eval_adm_4d(self.p4_b, (-2, -2, +2, +2), torch.tensor((r_st + h_c)[:, None] * n_c, dtype=torch.float64), mu=mv_cut)["total"].numpy()
        rm_v = mod.eval_adm_4d(self.p4_b, (-2, -2, +2, +2), torch.tensor((r_st - h_c)[:, None] * n_c, dtype=torch.float64), mu=mv_cut)["total"].numpy()
        scut = np.sum(W_c * inv_2pi3 * (r_st**2 / np.abs(gp)) * (-1j * math.pi) * 0.5 * (dpinch(r_st + h_c) * rp_v + dpinch(r_st - h_c) * rm_v)) / tr_b
        dn_cut = ref_amp.continuum_mhv_dunbar_norridge_nonanalytic(*ref_amp.mandelstam_stu(self.p4_b), mv_cut)["im_ratio_exact_finite_m"]
        self.assertLess(abs(scut.imag - dn_cut) / dn_cut, 0.02)

        # Boosted Re slope intrinsic shortfall check (~86-88% short of Weinberg -0.010256)
        r_m08 = mod.eval_mmpp_covariant_amplitude(
            self.p4_b, 0.08, M_pv=2.5, device=self.dev, n_bg_th=6, n_bg_ph=12,
            n_cap_lo=4, n_cap_hi=4, n_cap_ph=4, sigma2=0.06, n_rad_ir=5, n_rad_uv=4,
        )["total_pv_ratio"][0]
        r_m012 = mod.eval_mmpp_covariant_amplitude(
            self.p4_b, 0.012, M_pv=2.5, device=self.dev, n_bg_th=6, n_bg_ph=12,
            n_cap_lo=4, n_cap_hi=4, n_cap_ph=4, sigma2=0.06, n_rad_ir=5, n_rad_uv=4,
        )["total_pv_ratio"][0]
        re_slope_adm = (r_m012 - r_m08) / (math.log(1.0 / 0.012**2) - math.log(1.0 / 0.08**2))
        s0, t0_m, u0 = ref_amp.mandelstam_stu(self.p4_b)
        dn08 = ref_amp.continuum_mhv_dunbar_norridge_nonanalytic(s0, t0_m, u0, 0.08)["ratio_nonanalytic_total"].real
        dn12 = ref_amp.continuum_mhv_dunbar_norridge_nonanalytic(s0, t0_m, u0, 0.012)["ratio_nonanalytic_total"].real
        re_slope_dn = (dn12 - dn08) / (math.log(1.0 / 0.012**2) - math.log(1.0 / 0.08**2))
        self.assertGreater(abs(re_slope_adm - re_slope_dn) / abs(re_slope_dn), 0.75)

    def test_07_route_c_gaunt_orthonormality_and_mmpp_ieps_pole(self) -> None:
        """Verify Route C Y_{lm} ortho (<1e-12), ++++ convergence, and --++ i_eps=0.0 pole vs i_eps=0.10."""
        s2_proj = mod.build_s2_ylm_projector_matrix(18, 36, 16)
        U, W = s2_proj["U"], s2_proj["W_ang"]
        G = (U * W[None, :]) @ U.conj().T
        self.assertLess(float(np.max(np.abs(G - np.eye(U.shape[0])))), 1e-12)

        rn = np.array([0.8, 2.2])
        drn = np.array([0.8, 1.5])
        conv = mod.eval_adm_4d_with_gaunt_split(
            self.p4_b, (+2, +2, +2, +2), rn, drn, s2_proj, [2, 8, 12, 16], mu=1.5, device=self.dev
        )["N_convergence"]
        errs_I = [c["integrand_L2_rel_err"] for c in conv]
        errs_B = [c["gaunt_bilinear_bub_rel_err"] for c in conv]
        self.assertGreater(errs_I[0], 0.05)
        self.assertGreater(errs_I[1], errs_I[2])
        self.assertGreater(errs_I[2], errs_I[3])
        self.assertGreater(errs_B[1], errs_B[2])
        self.assertGreater(errs_B[2], errs_B[3])
        self.assertLess(errs_I[-1], 2.5e-3)
        self.assertLess(errs_B[-1], 0.03)

        # --++ unregulated s-pole (i_eps=0.0) vs regularized (i_eps=0.10) on threshold-crossing radii
        s2_12 = mod.build_s2_ylm_projector_matrix(12, 24, 10)
        r_sl = np.array([0.95, 1.25, 1.55])
        dr_sl = np.array([0.3, 0.3, 0.3])
        out_ie0 = mod.eval_adm_4d_with_gaunt_split(
            self.p4_b, (-2, -2, +2, +2), r_sl, dr_sl, s2_12, [4, 8, 10], mu=0.05, device=self.dev, i_eps=0.0
        )
        out_ie1 = mod.eval_adm_4d_with_gaunt_split(
            self.p4_b, (-2, -2, +2, +2), r_sl, dr_sl, s2_12, [4, 8, 10], mu=0.05, device=self.dev, i_eps=0.10
        )
        self.assertGreater(out_ie0["max_abs_integrand"], 3e4)
        self.assertGreater(out_ie0["N_convergence"][-1]["integrand_L2_rel_err"], 0.75)
        self.assertGreater(out_ie0["max_abs_integrand"] / out_ie1["max_abs_integrand"], 15.0)
        self.assertLess(out_ie1["N_convergence"][-1]["integrand_L2_rel_err"], 0.60)
        self.assertLess(out_ie1["N_convergence"][-1]["integrand_L2_rel_err"], out_ie0["N_convergence"][-1]["integrand_L2_rel_err"])

        # On the radial grid [0.1, 2.5] + [2.5, 12.0] (n_rad=10), i_eps=0.10 yields monotonic bub_N convergence (< 2% at N=10)
        rn10, drn10 = mod._make_r_t4(10)
        out_r10 = mod.eval_adm_4d_with_gaunt_split(
            self.p4_b, (-2, -2, +2, +2), rn10, drn10, s2_12, [4, 8, 10], mu=0.05, device=self.dev, i_eps=0.10
        )
        b_r10 = [c["gaunt_bilinear_bub_rel_err"] for c in out_r10["N_convergence"]]
        self.assertGreater(b_r10[0], b_r10[1])
        self.assertGreater(b_r10[1], b_r10[2])
        self.assertLess(b_r10[-1], 0.02)


if __name__ == "__main__":
    unittest.main()
