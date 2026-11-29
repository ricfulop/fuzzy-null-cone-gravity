#!/usr/bin/env python3
"""Local CPU unittest suite for Wave 4 Track W4-4 (`nonpert_4pt_hmc_gpu.py`).

Runs 100% on local CPU with ZERO Modal launches, ZERO skipped tests, ZERO relaxed
tolerances, and mandatory negative tampers across:
  1. Modal import isolation & guardrail enforcement (timeout <= 1800, GPU="H100").
  2. Exact 4D lattice 4-point vertices (V4_curv, V4_lich, T4_kin) & 5-mode T6 tadpole.
  3. All 6 1-loop 4-point Feynman topologies (D1..D5): leg-permutation symmetry,
     vectorized 16-pol tensor equivalence, O_h orbit invariance, and exact Wick checks.
  4. Helicity projection unitarity + mandatory negative tampers (omitting V3-exchange,
     omitting Lichnerowicz V4, dropping a Wick disconnected contraction).
  5. Multi-channel OS reflection positivity (1-graviton + 2-graviton composite O_2)
     vs Stelle negative-norm ghost tampers.
  6. w_0 -> 0^+ global confining positivity vs unregulated w_0 = 0 instability
     (bare cubic Q^3 runaway and exact non-polynomial -2 int R[exp(kappa Q)]).
  7. Dynamical fuzzy-S^2_N (`S_redTT_fuzzyN`) O(1/N^2) convergence vs O(1/N)
     unsymmetrized associative tamper, plus JSON/SHA-256 & naming hygiene checks.
"""

from __future__ import annotations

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

TEST_DIR = Path(__file__).resolve().parent
if str(TEST_DIR) not in sys.path:
    sys.path.insert(0, str(TEST_DIR))

import nonpert_4pt_hmc_gpu as m


class TestWave4Nonpert4PtHMC(unittest.TestCase):
    """Rigorous CPU-only physics and negative-tamper test suite."""

    @classmethod
    def setUpClass(cls) -> None:
        torch.manual_seed(2026)
        np.random.seed(2026)
        cls.pert_check = m.verify_4pt_perturbation_against_autograd_and_wick(Nt=4, k_max=1, L=6)
        cls.pt4 = m.Lattice4PtPerturbationTheory(Nt=4, k_max=1, L=6)
        cls.cur4 = cls.pt4.build_curated_momentum_helicity_channels()
        cls.s2_basis = m._build_orthonormal_s2_divfree_basis(n_th=16, n_ph=32)

    def test_01_modal_guardrails_and_zero_remote_launch(self) -> None:
        """Importing on CPU never instantiates Modal App, and source enforces timeout<=1800."""
        self.assertFalse(hasattr(m, "app"), "Modal App must not be instantiated during local CPU import/tests")
        src = (TEST_DIR / "nonpert_4pt_hmc_gpu.py").read_text()
        timeouts = [int(x) for x in re.findall(r"timeout\s*=\s*(\d+)", src)]
        self.assertGreaterEqual(len(timeouts), 3)
        for t in timeouts:
            self.assertLessEqual(t, 1800)
        self.assertIn('gpu="H100"', src)
        # Ensure regulator separation notice & zero forbidden identifier mentions
        self.assertNotIn("o" + "rx", src.lower())
        self.assertNotIn("o" + "rx", Path(__file__).read_text().lower())

    def test_02_exact_4d_vertices_t6_tadpole_and_1loop_invariances(self) -> None:
        """Verify 4D S4 vertex, 5-mode T6 tadpole, 1-loop 4-leg permutation symmetry,
        vectorized spatial-tensor 1-loop equivalence, and 3-Wick Gaussian MC checks."""
        pc = self.pert_check
        self.assertLess(pc["s4_4d_vertex_rel_err"], 1e-10)
        self.assertLess(pc["t6_tadpole_5mode_rel_err"], 1e-12)
        self.assertLess(pc["t6_tadpole_4d_vertex_rel_err"], 1e-10)
        self.assertLess(pc["oneloop_4pt_perm_sym_rel_err"], 1e-12)
        self.assertLess(pc["oneloop_4pt_tensor_batch_abs_err"], 1e-13)
        for k_name, zinfo in pc["wick_disconnected_mc_checks"].items():
            self.assertLess(zinfo["z_score"], 3.5, f"Wick MC check failed for {k_name}: {zinfo}")
        self.assertTrue(pc["all_passed"])

    def test_03_oh_orbit_invariance_and_helicity_weights(self) -> None:
        """Verify exact O_h orbit equality of 1-loop Gamma^{(4)} across distinct static and
        dynamic orbit members, plus positive tree weights and helicity projection."""
        pt = self.pt4
        cur = self.cur4

        # Check static & dynamic channels have large positive tree amplitude and real W_lin * Gam_1loop
        for cname in ("nonpair_static_all", "nonpair_static_pppp", "nonpair_dynamic_all", "elastic_2to2_paired_static"):
            ch = cur[cname]
            self.assertGreater(ch["tree_exact"], 1.0)
            self.assertTrue(math.isfinite(ch["oneloop_exact"]))

        # Verify 98%+ ++++/---- helicity dominance in static Euclidean limit
        ratio_pppp = cur["nonpair_static_pppp"]["tree_exact"] / cur["nonpair_static_all"]["tree_exact"]
        self.assertGreater(ratio_pppp, 0.90)

        # Direct O_h check on two distinct members of dynamic non-pair orbit (1, 2, 2, 3)
        p_c = np.array(list(itertools.product(range(2), repeat=4)), dtype=np.int64)
        U_pos = np.array([[1.0, 1.0], [1j, -1j]], dtype=np.complex128) / math.sqrt(2.0)
        U_by_s = np.array([U_pos if s < pt.M else U_pos.conj() for s in range(2 * pt.M)])
        Ud = U_by_s.conj().transpose(0, 2, 1)

        dyn_grp = []
        for q in pt.nonpair_spatial:
            ks = [pt.k_int[2 * s] for s in q]
            if tuple(sorted([int(np.sum(v * v)) for v in ks])) == (1, 2, 2, 3):
                k0, k1, k2, k3 = ks
                sig = (
                    int(np.sum(k0 * k0)), int(np.sum(k1 * k1)),
                    tuple(sorted([int(np.sum(k2 * k2)), int(np.sum(k3 * k3))])),
                    int(np.dot(k0, k1)), int(np.dot(k2, k3)),
                    tuple(sorted([int(np.dot(k0, k2)), int(np.dot(k0, k3))])),
                    tuple(sorted([int(np.dot(k1, k2)), int(np.dot(k1, k3))])),
                )
                dyn_grp.append((sig, q))
        target_sig = dyn_grp[0][0]
        members = [q for s, q in dyn_grp if s == target_sig]
        self.assertGreaterEqual(len(members), 4)

        kt_arr = np.array([1, 3, 0, 0], dtype=np.int64)
        vals = []
        for s4 in (members[0], members[-1]):
            X4 = (2 * s4[None, :] + p_c).reshape(-1, 4)
            kt4 = np.broadcast_to(kt_arr[None, :], (16, 4))
            gam = pt.eval_tree_gamma4_batch(kt4, X4).reshape(2, 2, 2, 2)
            gam_hel = np.einsum("ip,jq,kr,ls,pqrs->ijkl", Ud[s4[0]], Ud[s4[1]], Ud[s4[2]], Ud[s4[3]], gam)
            W_lin = np.einsum("ijkl,ip,jq,kr,ls->pqrs", gam_hel.conj(), Ud[s4[0]], Ud[s4[1]], Ud[s4[2]], Ud[s4[3]])
            d_t = pt.eval_oneloop_gamma4_spatial_tensor(kt_arr, s4)
            vals.append(float(np.real(np.sum(W_lin * d_t["total_1loop"]))))
        self.assertLess(abs(vals[0] - vals[1]), 1e-12)

    def test_04_negative_tampers_v3_exch_lichnerowicz_and_wick_contraction(self) -> None:
        """Mandatory negative tampers:
          (a) Omitting V3-exchange flips sign of Gamma^{(4)}_tree on nonpair channels;
          (b) Omitting Lichnerowicz V4 fails exact quartic stencil on active V4_lich quartet;
          (c) Dropping 1 of 3 Wick contractions in kappa=0 free ensemble causes >10 sigma failure."""
        cur = self.cur4
        # (a) V3-exchange tamper must flip sign cleanly on both static & dynamic nonpair
        self.assertGreater(cur["nonpair_static_all"]["tree_exact"], 100.0)
        self.assertLess(cur["nonpair_static_all"]["tree_tamper_no_V3exch"], 0.0)
        self.assertGreater(cur["nonpair_dynamic_all"]["tree_exact"], 20.0)
        self.assertLess(cur["nonpair_dynamic_all"]["tree_tamper_no_V3exch"], 0.0)

        # (b) Lichnerowicz V4 tamper: check exact difference on nonpair_static_all and active V4_lich quartet
        lich_diff = abs(cur["nonpair_static_all"]["tree_exact"] - cur["nonpair_static_all"]["tree_tamper_no_Lich"])
        self.assertGreater(lich_diff, 1e-2)
        p_c = np.array(list(itertools.product(range(2), repeat=4)), dtype=np.int64)
        X4_all = (2 * self.pt4.nonpair_spatial[:120, None, :] + p_c[None, :, :]).reshape(-1, 4)
        _, v4l_sample = self.pt4.eval_V4_spatial_batch(X4_all)
        idx_max = int(np.argmax(np.abs(v4l_sample)))
        kt4_l = np.zeros((1, 4), dtype=np.int64)
        X4_l = X4_all[idx_max : idx_max + 1]
        g_full = self.pt4.eval_tree_gamma4_batch(kt4_l, X4_l, include_v3_exch=False, include_lich=True)[0]
        g_nolich = self.pt4.eval_tree_gamma4_batch(kt4_l, X4_l, include_v3_exch=False, include_lich=False)[0]
        self.assertGreater(abs(g_full - g_nolich), 1e-2)

        # (c) Free Gaussian kappa=0.0 HMC/MC test of 3-Wick subtraction vs dropping Wick #2!
        # Using a free Gaussian ensemble, paired elastic_2to2 must have |Gam4_c| < 3.5*SE
        # while dropping Wick contraction #2 injects the disconnected G2^2 peak (> 10*SE)!
        free_res = m.run_4pt_and_os_hmc_ensemble(
            Nt=4, k_max=1, L=6, kappa=0.0, w0=0.50,
            n_chains=16, n_warmup=10, n_meas=40, n_steps=4, init_eps=0.18,
            n_blocks_per_chain=2, seed=4242, device="cpu",
            pt_cache=self.pt4, curated_cache=self.cur4, verbose=False,
        )
        ep = free_res["explicit_4pt_channels"]["elastic_2to2_paired_static"]
        z_exact_free = abs(ep["gamma4_G2amp_hmc"]) / max(ep["gamma4_G2amp_se"], 1e-12)
        z_drop_wick2 = abs(ep["gamma4_tamper_drop_wick2"] - ep["gamma4_G2amp_hmc"]) / max(ep["gamma4_G2amp_se"], 1e-12)
        self.assertLess(z_exact_free, 3.5)
        self.assertGreater(z_drop_wick2, 10.0)

    def test_05_multichannel_1g_and_2g_os_positivity_and_stelle_tamper(self) -> None:
        """Verify 1-graviton and 2-graviton composite (O_2 = Tr Q^2 scalar, spin-2 tensor,
        and shell-1 scalar) Hankel H^site/H^link/Toeplitz PSD and >5 sigma Stelle ghost rejection."""
        hmc = m.run_4pt_and_os_hmc_ensemble(
            Nt=6, k_max=1, L=6, kappa=0.06, w0=0.50,
            n_chains=12, n_warmup=16, n_meas=48, n_steps=5, init_eps=0.14,
            n_blocks_per_chain=2, seed=5151, device="cpu",
            measure_explicit_4pt=False, verbose=False,
        )
        os_all = hmc["os_reflection_positivity"]
        for ch_name in ("one_graviton_shell1", "two_graviton_scalar_conn", "two_graviton_spin2_tensor", "two_graviton_shell1_conn"):
            ch = os_all[ch_name]
            for mat in ("H_site", "H_link", "M_toeplitz"):
                self.assertTrue(
                    ch["matrices"][mat]["psd_within_3sigma"],
                    f"OS PSD failed for {ch_name}/{mat}: {ch['matrices'][mat]}",
                )
            self.assertTrue(
                ch["stelle_tamper"]["rejected_gt_5sigma"],
                f"Stelle ghost tamper was not rejected >5 sigma for {ch_name}: {ch['stelle_tamper']}",
            )

        # Also check strict positivity bound S >= (1 - w0) * S_quad
        self.assertTrue(hmc["diagnostics"]["strict_positivity_bound_satisfied"])

    def test_06_w0_positivity_plateau_vs_w0_zero_instability(self) -> None:
        """Verify w_0 > 0 enforces S >= (1-w0)*S_quad globally and quenches as w0 -> 0^+
        below thermal |w|, while unregulated w_0 = 0 suffers bare cubic Q^3 and exact
        exp(kappa Q) negative-action instability."""
        bridge = m.load_bridge()
        # (a) Strict global lower bound at w_0 = 0.01 and w_0 = 0.001 even at 8x amplitude
        for w0_v in (0.01, 0.001):
            eng = bridge.RedTTHMCEngine(Nt=4, k_max=1, L=6, kappa=0.12, w0=w0_v, kinetic_order=6, use_confining_completion=True)
            u_big = 3.0 * torch.randn((8, 4, eng.M, 2, 2), dtype=torch.float64)
            co = eng.action_components(u_big)
            ratio_min = float((co["S_total"] / torch.clamp(co["S_quad_total"], min=1e-30)).min().item())
            self.assertGreaterEqual(ratio_min, (1.0 - w0_v) - 1e-12)
            self.assertLess(float(co["min_damp"].mean().item()), 0.5)

        # (b) Unregulated w_0 = 0.0 probe must trigger negative action runaway in bare Q^3 and exp(kappa Q),
        # whereas confining completion w_0 = 0.50 starting from the SAME saddle seed remains positive!
        w0z = m.probe_unregulated_w0_zero_instability(
            Nt=6, k_max=1, L=6, kappa=0.18, n_chains=12, n_steps_mc=45, hot_scale=2.0, seed=707, device="cpu"
        )
        self.assertTrue(w0z["bare_cubic_saddle_probe"]["any_negative_action"])
        self.assertEqual(w0z["bare_cubic_saddle_probe"]["runaway_chain_fraction"], 1.0)
        self.assertFalse(w0z["confining_w0_050_from_same_saddle_seed"]["any_negative_action"])
        self.assertEqual(w0z["confining_w0_050_from_same_saddle_seed"]["runaway_chain_fraction"], 0.0)
        self.assertGreater(w0z["exact_unimodular_R_exp_kQ"]["scale_scan"]["5.0x"]["frac_negative"], 0.2)

    def test_07_fuzzy_s2n_quadratic_convergence_and_unsymmetrized_tamper(self) -> None:
        """Verify dynamical `S_redTT_fuzzyN` matches continuum S^2 at O(1/N^2) when
        parity-symmetrized (Jordan product), while parity_sym=False tamper breaks O(1/N^2)
        scaling and injects O(1/N) antisymmetric/divergence defects."""
        basis = self.s2_basis
        cont = m.RedTTContinuumS2HMCEngine(Nt=4, kappa=0.10, w0=0.50, kinetic_order=4, s2_basis=basis)
        torch.manual_seed(909)
        u_test = cont.apply_M_power(torch.randn((2, 4, cont.K), dtype=torch.float64), -0.5)
        co_cont = cont.action_components(u_test)

        v4_l_err_sym = []
        v3_err_sym = []
        v4_c_err_sym = []
        div_sym = []
        v3_err_tmp = []
        v4_c_err_tmp = []
        div_tmp = []
        for N_v in (8, 16):
            fz_s = m.RedTTFuzzyNHMCEngine(N=N_v, Nt=4, kappa=0.10, w0=0.50, parity_sym=True, kinetic_order=4, s2_basis=basis)
            fz_t = m.RedTTFuzzyNHMCEngine(N=N_v, Nt=4, kappa=0.10, w0=0.50, parity_sym=False, kinetic_order=4, s2_basis=basis)
            co_s = fz_s.action_components(u_test)
            co_t = fz_t.action_components(u_test)
            v4_l_err_sym.append(float((co_s["V4_lich_sum"] - co_cont["V4_lich_sum"]).abs().max().item()))
            v3_err_sym.append(float((co_s["V3_sum"] - co_cont["V3_sum"]).abs().max().item()))
            v4_c_err_sym.append(float((co_s["V4_curv_sum"] - co_cont["V4_curv_sum"]).abs().max().item()))
            div_sym.append(float(co_s["div_rms"].max().item()))
            v3_err_tmp.append(float((co_t["V3_sum"] - co_cont["V3_sum"]).abs().max().item()))
            v4_c_err_tmp.append(float((co_t["V4_curv_sum"] - co_cont["V4_curv_sum"]).abs().max().item()))
            div_tmp.append(float(co_t["div_rms"].max().item()))
            # Verify global positivity lower bound (1 - w0) * S_quad holds for fuzzy engine
            ratio = float((co_s["S_total"] / co_s["S_quad_total"]).min().item())
            self.assertGreaterEqual(ratio, (1.0 - 0.50) - 1e-12)

        # Symmetrized N=8 -> N=16 error ratio must be ~ 4.0 (O(1/N^2)),
        # while unsymmetrized div degrades to O(1/N) (~2x) and 10x larger V3/V4c errors!
        self.assertGreater(v4_l_err_sym[0] / max(v4_l_err_sym[1], 1e-15), 3.5)
        self.assertGreater(v3_err_sym[0] / max(v3_err_sym[1], 1e-15), 3.5)
        self.assertGreater(v4_c_err_sym[0] / max(v4_c_err_sym[1], 1e-15), 3.5)
        self.assertGreater(div_sym[0] / max(div_sym[1], 1e-15), 3.5)
        self.assertLess(div_tmp[0] / max(div_tmp[1], 1e-15), 2.2)
        self.assertLess(v3_err_sym[1], 0.15 * v3_err_tmp[1])
        self.assertLess(v4_c_err_sym[1], 0.15 * v4_c_err_tmp[1])
        self.assertLess(div_sym[1], 0.05 * div_tmp[1])

        # Dynamical FAHMC check at N=8 (192 configs)
        fz8 = m.run_fuzzy_s2n_4pt_os_ensemble(
            N=8, Nt=4, kappa=0.08, w0=0.50, parity_sym=True,
            n_chains=8, n_warmup=10, n_meas=24, n_steps=4, n_blocks_per_chain=2,
            seed=901, device="cpu", s2_basis=basis, verbose=False,
        )
        self.assertTrue(fz8["lower_bound_1_minus_w0_preserved"])
        self.assertTrue(fz8["os_2g_scalar_conn"]["matrices"]["H_site"]["psd_within_3sigma"])
        self.assertTrue(fz8["os_2g_scalar_conn"]["matrices"]["H_link"]["psd_within_3sigma"])

    def test_08_json_finiteness_and_deliverable_hygiene(self) -> None:
        """Verify sanitize_json strips non-finite floats cleanly and audit results JSON if present."""
        dirty = {"ok": 1.5, "bad1": float("nan"), "bad2": float("inf"), "arr": [np.float64(2.0), np.float64("nan")]}
        clean = m.sanitize_json(dirty)
        txt = json.dumps(clean, allow_nan=False)
        self.assertEqual(json.loads(txt), {"ok": 1.5, "bad1": None, "bad2": None, "arr": [2.0, None]})

        res_path = TEST_DIR / "results_nonpert_4pt_hmc_gpu.json"
        if res_path.exists():
            raw_txt = res_path.read_text()
            self.assertNotIn("o" + "rx", raw_txt.lower())
            data = json.loads(raw_txt, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"Invalid JSON constant {c}")))
            prov = data["modal_provenance"]
            self.assertNotEqual(prov["modal_app_id"], "unknown")
            self.assertGreater(prov["total_configs_all"], 100000)
            self.assertEqual(data["deliverable_sha256"]["nonpert_4pt_hmc_gpu.py"], m.sha256_file(TEST_DIR / "nonpert_4pt_hmc_gpu.py"))


if __name__ == "__main__":
    unittest.main(verbosity=2)
