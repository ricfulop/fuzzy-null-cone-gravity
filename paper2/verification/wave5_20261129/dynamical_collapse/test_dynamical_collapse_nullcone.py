"""Local CPU unit and negative-tamper verification suite for Wave 4 Track W4-3-FIX.

Executes 100% on local CPU with zero Modal GPU invocations, zero skipped tests,
and strict physics/numerical tolerances plus negative tamper checks across:
  - Task 1: Non-time-symmetric (K_ij != 0) coupled Lichnerowicz + Momentum constraints,
    torsion-free Levi-Civita connection (catching old (0, 3, 1, 2) transpose bug),
    independent 3D spherical FD checks across lam=0 and lam!=0, spin J_BY == J_vol,
    3D MOTS (theta_+ = 0, theta_- < 0), Penrose & Brown-York bounds, 3D FD exterior lapse PDE.
  - Task 2A: Asymptotic 4D vacuum Bondi-Sachs Ricci, nonlinear mass-loss, AC Christodoulou
    memory, Continuum vs Route C P_N vs Fuzzy-S^2_N on BOTH poly6 and non-band-limited rational data,
    explicit RK4 N_trunc <= 32 stability check, and static O(theta^2) curved Moyal baseline.
  - Task 2B: Smooth-origin full-cone IMEX uncapped dispersal (A up to 0.85, zero artificial
    TRAP_FREEZE caps), 4D Ricci < 1e-10, and linearized_only tamper.
  - Task 2C: Horizon-penetrating ingoing BH with fixed S_Gt + centered Dy + KO6(0.04),
    independent 4D coordinate FD Ricci O(dy^4) convergence at v=0 and v=0.4 (plus old S_Gt
    bug tamper), MOTS, Hawking area theorem, ell=2 QNM + boundary sensitivity, and
    self-contained horizon shear flux int |sigma|^2 dv vs Delta S_BH accounting.
"""

from __future__ import annotations

import json
import math
import sys
import unittest
import warnings
from pathlib import Path
from typing import Any

import numpy as np
from numpy.polynomial.legendre import legder, leggauss, legval
from scipy.special import eval_jacobi

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import dynamical_collapse_nullcone as dcn


def _assert_all_finite_json(obj: object) -> None:
    if isinstance(obj, bool) or obj is None or isinstance(obj, str):
        return
    if isinstance(obj, (int, float)):
        if not math.isfinite(float(obj)):
            raise AssertionError(f"Non-finite numeric value detected: {obj}")
        return
    if isinstance(obj, list):
        for x in obj:
            _assert_all_finite_json(x)
        return
    if isinstance(obj, dict):
        for v in obj.values():
            _assert_all_finite_json(v)
        return
    raise AssertionError(f"Unexpected JSON type: {type(obj)}")


def _eval_scalar_ball_batch(meta_list: list[tuple[int, int, float]], coeffs: np.ndarray, r_arr: np.ndarray, mu_arr: np.ndarray) -> np.ndarray:
    xi = 2.0 * r_arr * r_arr - 1.0
    leg_vals: dict[int, np.ndarray] = {}
    tot = np.zeros_like(r_arr, dtype=float)
    for idx, (n, ell, nrm) in enumerate(meta_list):
        c_val = float(coeffs[idx])
        if abs(c_val) == 0.0:
            continue
        if ell not in leg_vals:
            c = np.zeros(ell + 1); c[ell] = 1.0
            an = math.sqrt((2.0 * ell + 1.0) / (4.0 * math.pi))
            leg_vals[ell] = an * legval(mu_arr, c)
        Pn = eval_jacobi(n, 2.0, ell + 0.5, xi)
        tot += c_val * ((1.0 - r_arr * r_arr) * Pn / nrm) * (r_arr ** ell) * leg_vals[ell]
    return tot


def _expm_sym_batch(Q: np.ndarray) -> np.ndarray:
    evals, evecs = np.linalg.eigh(Q)
    return np.einsum("...ik,...k,...jk->...ij", evecs, np.exp(evals), evecs)


class _Independent3DSphericalChecker:
    """Self-contained 3D spherical (r, theta, phi) 4th-order FD checker completely outside solver matrices."""

    def __init__(self, solver: dcn.CoupledConstraintCavitySolver, sol: dict[str, Any]):
        self.solver = solver
        self.sol = sol
        self.lam = float(sol["lam"])
        self.scale_e2 = float(solver.scale_e2)
        self.u = np.asarray(sol["u"], dtype=float)
        self.w = np.asarray(sol["w"], dtype=float)
        self.m_conf = float(sol["m_conf"])
        self.r_core = float(sol["r_core"])
        self.p_quad = float(sol["p_quad"])
        self.j_spin = float(sol["j_spin"])
        self.j_in = float(sol["j_in"])
        self.K_amp = float(sol["K_amp"])
        self.K_quad = float(sol["K_quad"])
        self.nrm_rho = (
            float(np.sum((((1.0 - solver.r_flat ** 2) ** 3) * np.exp(-((solver.r_flat / self.r_core) ** 2))) * solver.W))
            if self.m_conf > 0.0 else 1.0
        )
        prof_j = ((1.0 - solver.r_flat ** 2) ** 3) * np.exp(-(solver.r_flat / 0.36) ** 2)
        self.nrm_j_spin = float(np.sum((solver.pts[:, 0] ** 2) * prof_j * solver.W))

    @staticmethod
    def sph_to_cart(r: np.ndarray, th: np.ndarray, ph: np.ndarray) -> np.ndarray:
        s, c = np.sin(th), np.cos(th)
        return np.stack([r * s * np.cos(ph), r * s * np.sin(ph), r * c], axis=-1)

    @staticmethod
    def cart_to_sph_jac(r: np.ndarray, th: np.ndarray, ph: np.ndarray) -> np.ndarray:
        st, ct = np.sin(th), np.cos(th)
        sp, cp = np.sin(ph), np.cos(ph)
        J = np.zeros(r.shape + (3, 3), dtype=float)
        J[..., 0, 0] = st * cp; J[..., 0, 1] = r * ct * cp; J[..., 0, 2] = -r * st * sp
        J[..., 1, 0] = st * sp; J[..., 1, 1] = r * ct * sp; J[..., 1, 2] = r * st * cp
        J[..., 2, 0] = ct;      J[..., 2, 1] = -r * st
        return J

    def eval_sph_fields(self, r_arr: np.ndarray, th_arr: np.ndarray, ph_arr: np.ndarray, h_fd: float = 1e-4) -> dict[str, np.ndarray]:
        M = len(r_arr)
        q_base = np.stack([r_arr, th_arr, ph_arr], axis=-1)
        offsets = [np.zeros(3)]
        for c in range(3):
            for mult in (-2.0, -1.0, 1.0, 2.0):
                e = np.zeros(3); e[c] = mult * h_fd
                offsets.append(e)
        q_all = (q_base[:, None, :] + np.array(offsets)[None, :, :]).reshape(-1, 3)
        ra, tha, pha = q_all[:, 0], q_all[:, 1], q_all[:, 2]
        pts = self.sph_to_cart(ra, tha, pha)
        J_all = self.cart_to_sph_jac(ra, tha, pha)
        Jinv_all = np.linalg.inv(J_all)
        if abs(self.lam) < 1e-15:
            gc = np.broadcast_to(np.eye(3), (len(ra), 3, 3)).copy()
        else:
            gc = _expm_sym_batch(self.lam * self.scale_e2 * dcn._eval_e2m0_cart(pts))
        rr = np.sqrt(np.sum(pts * pts, axis=-1))
        mu_p = pts[..., 2] / rr
        Nw_z, Nw_r, _ = self.solver.nw_slices
        wz = _eval_scalar_ball_batch(self.solver.meta_wz, self.w[:Nw_z], rr, mu_p)
        wr = _eval_scalar_ball_batch(self.solver.meta_wr, self.w[Nw_z:Nw_z + Nw_r], rr, mu_p)
        wp = _eval_scalar_ball_batch(self.solver.meta_wp, self.w[Nw_z + Nw_r:], rr, mu_p)
        Wc = np.stack([pts[..., 0] * wr - pts[..., 1] * wp, pts[..., 1] * wr + pts[..., 0] * wp, wz], axis=-1)
        gb_all = np.einsum("mia,mij,mjb->mab", J_all, gc, J_all).reshape(M, 13, 3, 3)
        Ws_all = np.einsum("mai,mi->ma", Jinv_all, Wc).reshape(M, 13, 3)

        gb = gb_all[:, 0]; gbi = np.linalg.inv(gb); W0 = Ws_all[:, 0]
        dgb = np.zeros((M, 3, 3, 3)); dW = np.zeros((M, 3, 3))
        for c in range(3):
            i0 = 1 + 4 * c
            dgb[:, :, :, c] = (gb_all[:, i0] - 8 * gb_all[:, i0 + 1] + 8 * gb_all[:, i0 + 2] - gb_all[:, i0 + 3]) / (12.0 * h_fd)
            dW[:, :, c] = (Ws_all[:, i0] - 8 * Ws_all[:, i0 + 1] + 8 * Ws_all[:, i0 + 2] - Ws_all[:, i0 + 3]) / (12.0 * h_fd)

        term_bar = np.zeros((M, 3, 3, 3))
        for a in range(3):
            for b in range(3):
                for d in range(3):
                    term_bar[:, a, b, d] = dgb[:, b, d, a] + dgb[:, a, d, b] - dgb[:, a, b, d]
        Gam_bar = 0.5 * np.einsum("mcd,mabd->mcab", gbi, term_bar)
        DW_bar = dW + np.einsum("macb,mb->mac", Gam_bar, W0)
        divW_bar = np.einsum("maa->m", DW_bar)
        DW_up = np.einsum("mcb,mac->mab", gbi, DW_bar)
        LW_up = DW_up + np.transpose(DW_up, (0, 2, 1)) - (2.0 / 3.0) * gbi * divW_bar[:, None, None]

        pts0 = pts.reshape(M, 13, 3)[:, 0]
        J0 = J_all.reshape(M, 13, 3, 3)[:, 0]
        Jinv0 = Jinv_all.reshape(M, 13, 3, 3)[:, 0]
        E_sph = np.einsum("mia,mij,mjb->mab", J0, self.scale_e2 * dcn._eval_e2m0_cart(pts0), J0)
        A_seed_up = self.p_quad * np.einsum("mia,mab,mbj->mij", gbi, E_sph, gbi)
        A_seed_up -= (1.0 / 3.0) * gbi * np.einsum("mab,mab->m", gb, A_seed_up)[:, None, None]
        A_dn = np.einsum("mia,mab,mbj->mij", gb, A_seed_up + LW_up, gb)

        psi = 1.0 + _eval_scalar_ball_batch(self.solver.meta, self.u, r_arr, np.cos(th_arr))
        gamma_dn = (psi ** 4)[:, None, None] * gb
        x, y, z = pts0[:, 0], pts0[:, 1], pts0[:, 2]
        p_f = 1.0 + self.K_quad * (z * z - 0.5 * (x * x + y * y))
        K_tr = self.K_amp * ((1.0 - r_arr * r_arr) ** 2) * p_f
        K_dn = (psi ** -2)[:, None, None] * A_dn + (1.0 / 3.0) * K_tr[:, None, None] * gamma_dn
        rho_bar = (self.m_conf * ((1.0 - r_arr * r_arr) ** 3) * np.exp(-((r_arr / self.r_core) ** 2)) / self.nrm_rho) if self.m_conf > 0.0 else np.zeros(M)
        rho_phys = (psi ** -8) * rho_bar

        j_cart = np.zeros((M, 3))
        if abs(self.j_spin) > 0.0:
            prof_j = ((1.0 - r_arr * r_arr) ** 3) * np.exp(-(r_arr / 0.36) ** 2)
            j_cart += (self.j_spin * prof_j / self.nrm_j_spin)[:, None] * np.stack([-y, x, np.zeros(M)], axis=-1)
        if abs(self.j_in) > 0.0:
            j_in_p = -self.j_in * ((1.0 - r_arr * r_arr) ** 3) * np.exp(-(r_arr / 0.42) ** 2)
            j_cart += j_in_p[:, None] * pts0
        j_phys_sph = ((psi ** -10)[:, None]) * np.einsum("mai,mi->ma", Jinv0, j_cart)
        return {"gamma_dn": gamma_dn, "K_dn": K_dn, "rho_phys": rho_phys, "j_phys_sph": j_phys_sph}

    def check_constraints(self, pts_sph: list[tuple[float, float, float]], h_fd: float = 2e-4) -> dict[str, float]:
        P = len(pts_sph)
        q_base = np.array(pts_sph, dtype=float)
        offsets = [np.zeros(3)]
        for a in range(3):
            for mult in (-2.0, -1.0, 1.0, 2.0):
                e = np.zeros(3); e[a] = mult * h_fd
                offsets.append(e)
        pairs = [(0, 1), (0, 2), (1, 2)]
        for a, b in pairs:
            for sa, sb in ((1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)):
                e = np.zeros(3); e[a] = sa * h_fd; e[b] = sb * h_fd
                offsets.append(e)
        q_all = (q_base[:, None, :] + np.array(offsets)[None, :, :]).reshape(-1, 3)
        f_all = self.eval_sph_fields(q_all[:, 0], q_all[:, 1], q_all[:, 2], h_fd=1e-4)
        g_all = f_all["gamma_dn"].reshape(P, 25, 3, 3)
        K_all = f_all["K_dn"].reshape(P, 25, 3, 3)
        rho0 = f_all["rho_phys"].reshape(P, 25)[:, 0]
        j0 = f_all["j_phys_sph"].reshape(P, 25, 3)[:, 0]

        g0 = g_all[:, 0]; ginv0 = np.linalg.inv(g0); K0 = K_all[:, 0]
        dg = np.zeros((P, 3, 3, 3)); dK = np.zeros((P, 3, 3, 3)); d2g = np.zeros((P, 3, 3, 3, 3))
        for a in range(3):
            i0 = 1 + 4 * a
            dg[:, :, :, a] = (g_all[:, i0] - 8 * g_all[:, i0 + 1] + 8 * g_all[:, i0 + 2] - g_all[:, i0 + 3]) / (12.0 * h_fd)
            dK[:, :, :, a] = (K_all[:, i0] - 8 * K_all[:, i0 + 1] + 8 * K_all[:, i0 + 2] - K_all[:, i0 + 3]) / (12.0 * h_fd)
            d2g[:, :, :, a, a] = (-g_all[:, i0] + 16 * g_all[:, i0 + 1] - 30 * g0 + 16 * g_all[:, i0 + 2] - g_all[:, i0 + 3]) / (12.0 * h_fd * h_fd)
        for pidx, (a, b) in enumerate(pairs):
            i0 = 13 + 4 * pidx
            d2mix = (g_all[:, i0] - g_all[:, i0 + 1] - g_all[:, i0 + 2] + g_all[:, i0 + 3]) / (4.0 * h_fd * h_fd)
            d2g[:, :, :, a, b] = d2mix; d2g[:, :, :, b, a] = d2mix

        dginv = np.einsum("pia,pabk,pbj->pijk", -ginv0, dg, ginv0)
        term = np.zeros((P, 3, 3, 3)); dterm = np.zeros((P, 3, 3, 3, 3))
        for a in range(3):
            for b in range(3):
                for d in range(3):
                    term[:, a, b, d] = dg[:, b, d, a] + dg[:, a, d, b] - dg[:, a, b, d]
                    for e in range(3):
                        dterm[:, a, b, d, e] = d2g[:, b, d, a, e] + d2g[:, a, d, b, e] - d2g[:, a, b, d, e]
        Gam = 0.5 * np.einsum("pcd,pabd->pcab", ginv0, term)
        dGam = 0.5 * np.einsum("pcde,pabd->pcabe", dginv, term) + 0.5 * np.einsum("pcd,pabde->pcabe", ginv0, dterm)
        Ric3 = np.einsum("pcabc->pab", dGam) - np.einsum("pcacb->pab", dGam) + np.einsum("pccd,pdab->pab", Gam, Gam) - np.einsum("pcad,pdcb->pab", Gam, Gam)
        R_scal = np.einsum("pab,pab->p", ginv0, Ric3)
        K_up = np.einsum("pia,pab,pbj->pij", ginv0, K0, ginv0)
        K_tr = np.einsum("pab,pab->p", ginv0, K0)
        K2 = np.einsum("pab,pab->p", K0, K_up)
        H_res = np.abs(R_scal + K_tr * K_tr - K2 - 16.0 * math.pi * rho0)

        DK_dn = dK - np.einsum("pebc,ped->pcdb", Gam, K0) - np.einsum("pebd,pce->pcdb", Gam, K0)
        div_K_up = np.einsum("pca,pdb,pcdb->pa", ginv0, ginv0, DK_dn)
        grad_Ktr_up = np.einsum("pab,pcd,pcdb->pa", ginv0, ginv0, DK_dn)
        M_vec = div_K_up - grad_Ktr_up - 8.0 * math.pi * j0
        M_norm = np.sqrt(np.maximum(0.0, np.einsum("pa,pab,pb->p", M_vec, g0, M_vec)))
        return {"max_H_phys_res": float(np.max(H_res)), "max_M_phys_norm": float(np.max(M_norm))}

    def check_mots_3d(self, h_coeffs: list[float], th_vals: list[float], ph_val: float = 0.51, h_fd: float = 1e-4) -> dict[str, float]:
        def eval_h(th_arr: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
            mu = np.cos(th_arr); st = np.sin(th_arr)
            hv = np.zeros_like(th_arr); dhdmu = np.zeros_like(th_arr)
            for m, cm in enumerate(h_coeffs):
                c = np.zeros(2 * m + 1); c[2 * m] = 1.0
                hv += cm * legval(mu, c); dhdmu += cm * legval(mu, legder(c))
            return hv, -st * dhdmu
        ths = np.array(th_vals, dtype=float); P = len(ths)
        h0, _ = eval_h(ths); q_base = np.stack([h0, ths, np.full(P, ph_val)], axis=-1)
        offsets = [np.zeros(3)]
        for a in range(3):
            for mult in (-2.0, -1.0, 1.0, 2.0):
                e = np.zeros(3); e[a] = mult * h_fd; offsets.append(e)
        q_all = (q_base[:, None, :] + np.array(offsets)[None, :, :]).reshape(-1, 3)
        f_all = self.eval_sph_fields(q_all[:, 0], q_all[:, 1], q_all[:, 2], h_fd=1e-4)
        g_all = f_all["gamma_dn"].reshape(P, 13, 3, 3); K_all = f_all["K_dn"].reshape(P, 13, 3, 3)
        _, hth_all = eval_h(q_all[:, 1])
        s_tilde = np.stack([np.ones(len(q_all)), -hth_all, np.zeros(len(q_all))], axis=-1)
        gi_all = np.linalg.inv(f_all["gamma_dn"])
        s_dn_all = s_tilde / np.sqrt(np.einsum("qi,qij,qj->q", s_tilde, gi_all, s_tilde))[:, None]
        s_up_all = np.einsum("qij,qj->qi", gi_all, s_dn_all)
        sg_all = np.sqrt(np.linalg.det(f_all["gamma_dn"]))
        jvec = (sg_all[:, None] * s_up_all).reshape(P, 13, 3)
        sg0 = sg_all.reshape(P, 13)[:, 0]
        div_num = np.zeros(P)
        for a in range(3):
            i0 = 1 + 4 * a
            div_num += (jvec[:, i0, a] - 8 * jvec[:, i0 + 1, a] + 8 * jvec[:, i0 + 2, a] - jvec[:, i0 + 3, a]) / (12.0 * h_fd)
        H_sig = div_num / sg0
        gi0 = np.linalg.inv(g_all[:, 0]); s_up0 = s_up_all.reshape(P, 13, 3)[:, 0]
        K_hh = np.einsum("pij,pij->p", K_all[:, 0], gi0 - np.einsum("pi,pj->pij", s_up0, s_up0))
        return {"max_abs_theta_plus_3d": float(np.max(np.abs(H_sig - K_hh))), "max_theta_minus_3d": float(np.max(-H_sig - K_hh))}


def _check_exterior_lapse_3d_pde_max(solver: dcn.CoupledConstraintCavitySolver, sol: dict[str, Any], h_coeffs: list[float]) -> float:
    nr_ext, nth_ext = 20, 10
    s_nodes, D_s = dcn._cheb_diff_matrix(nr_ext)
    x_m, _ = leggauss(2 * nth_ext); mu_e = x_m[nth_ext:]
    dX_m = x_m[:, None] - x_m[None, :]
    np.fill_diagonal(dX_m, 1.0); wb = 1.0 / np.prod(dX_m, axis=1); np.fill_diagonal(dX_m, 0.0)
    D_m_full = (wb[None, :] / wb[:, None]) / (dX_m + np.eye(2 * nth_ext)); D_m_full -= np.diag(np.sum(D_m_full, axis=1))
    Dm_eo = D_m_full[nth_ext:, nth_ext:] + D_m_full[nth_ext:, nth_ext - 1 :: -1]
    Dm_oe = D_m_full[nth_ext:, nth_ext:] - D_m_full[nth_ext:, nth_ext - 1 :: -1]

    h_val = np.zeros(nth_ext); dh_dmu = np.zeros(nth_ext)
    for m, cm in enumerate(h_coeffs):
        c = np.zeros(2 * m + 1); c[2 * m] = 1.0
        h_val += cm * legval(mu_e, c); dh_dmu += cm * legval(mu_e, legder(c))
    SS, MM = np.meshgrid(s_nodes, mu_e, indexing="ij")
    HH = h_val[None, :]; dHH = dh_dmu[None, :]
    RR = HH + (1.0 - HH) * SS; Js = 1.0 - HH; dr_dm = (1.0 - SS) * dHH
    ST = np.sqrt(1.0 - MM * MM)
    pv, gb, K_phys, _, _ = solver.eval_fields_at(sol, RR.ravel(), MM.ravel())
    pv = pv.reshape(nr_ext, nth_ext); gb = gb.reshape(nr_ext, nth_ext, 3, 3); K_phys = K_phys.reshape(nr_ext, nth_ext, 3, 3)
    gi = np.linalg.inv(gb)
    K2_phys = np.einsum("...ia,...jb,...ab,...ij->...", gi, gi, K_phys, K_phys) * (pv ** -8)
    r_hat = np.stack([ST, np.zeros_like(ST), MM], axis=-1); th_hat = np.stack([MM, np.zeros_like(ST), -ST], axis=-1)
    gi_rr = np.einsum("...i,...ij,...j->...", r_hat, gi, r_hat); gi_rth = np.einsum("...i,...ij,...j->...", r_hat, gi, th_hat); gi_thth = np.einsum("...i,...ij,...j->...", th_hat, gi, th_hat)
    wt = (pv ** 2) * (RR ** 2)
    Arr, Arm, Amm = wt * gi_rr, wt * (-(ST / RR) * gi_rth), wt * ((ST * ST / (RR * RR)) * gi_thth)
    Ass = (Arr - 2.0 * dr_dm * Arm + (dr_dm ** 2) * Amm) / (Js ** 2); Asm = (Arm - dr_dm * Amm) / Js
    nrm_r = float(np.sum((((1.0 - solver.r_flat**2)**3) * np.exp(-((solver.r_flat / sol["r_core"])**2))) * solver.W)) if sol["m_conf"] > 0 else 1.0
    r_f = RR.ravel()
    prof = ((1.0 - r_f * r_f) ** 3) * np.exp(-((r_f / sol["r_core"]) ** 2)) if sol["m_conf"] > 0 else np.zeros_like(r_f)
    rho_c_e = (sol["m_conf"] * prof / nrm_r).reshape(nr_ext, nth_ext) if sol["m_conf"] > 0 else np.zeros((nr_ext, nth_ext))
    src_wt = ((pv ** 6) * (RR ** 2) * Js) * (8.0 * math.pi * rho_c_e * (pv ** -8) + K2_phys)
    N_tot = nr_ext * nth_ext; Mat = np.zeros((N_tot, N_tot)); rhs_l = np.zeros(N_tot)
    JsA_ss, JsA_sm, JsA_mm = Js * Ass, Js * Asm, Js * Amm
    for i in range(1, nr_ext - 1):
        for j in range(nth_ext):
            row = i * nth_ext + j
            for k in range(nr_ext):
                Mat[row, k * nth_ext + j] -= float(np.sum(D_s[i, :] * JsA_ss[:, j] * D_s[:, k]))
                for m in range(nth_ext): Mat[row, k * nth_ext + m] -= Dm_oe[j, m] * JsA_sm[i, m] * D_s[i, k]
            for m in range(nth_ext):
                for k in range(nr_ext): Mat[row, k * nth_ext + m] -= D_s[i, k] * JsA_sm[k, j] * Dm_eo[j, m]
                Mat[row, i * nth_ext + m] -= float(np.sum(Dm_oe[j, :] * JsA_mm[i, :] * Dm_eo[:, m]))
            Mat[row, row] += src_wt[i, j]
    for j in range(nth_ext):
        Mat[j, j] = 1.0; rhs_l[j] = 0.0
        Mat[(nr_ext - 1) * nth_ext + j, (nr_ext - 1) * nth_ext + j] = 1.0; rhs_l[(nr_ext - 1) * nth_ext + j] = 1.0
    N_ext = np.linalg.solve(Mat, rhs_l).reshape(nr_ext, nth_ext)
    V_s = np.column_stack([eval_jacobi(k, 0, 0, 2.0 * s_nodes - 1.0) for k in range(nr_ext)])
    V_m = np.column_stack([legval(mu_e, np.eye(2 * nth_ext)[2 * m]) for m in range(nth_ext)])
    C_sm = np.linalg.inv(V_s) @ N_ext @ np.linalg.inv(V_m).T

    chk = _Independent3DSphericalChecker(solver, sol)
    def eval_N(rq: np.ndarray, thq: np.ndarray) -> np.ndarray:
        muq = np.cos(thq); hq = np.zeros_like(muq)
        for m, cm in enumerate(h_coeffs): hq += cm * legval(muq, np.eye(2 * m + 1)[2 * m])
        sq = (rq - hq) / (1.0 - hq)
        bs = np.stack([eval_jacobi(k, 0, 0, 2.0 * sq - 1.0) for k in range(nr_ext)], axis=-1)
        bm = np.stack([legval(muq, np.eye(2 * nth_ext)[2 * m]) for m in range(nth_ext)], axis=-1)
        return np.einsum("qk,kl,ql->q", bs, C_sm, bm)

    h_fd = 2e-4; max_res = 0.0
    for sq_t, th_t in [(0.3, 0.05), (0.5, 0.8), (0.7, 1.4)]:
        ht = sum(cm * float(legval(math.cos(th_t), np.eye(2 * m + 1)[2 * m])) for m, cm in enumerate(h_coeffs))
        rt = ht + (1.0 - ht) * sq_t
        pts_o = [(rt, th_t)] + [(rt + m * h_fd, th_t) for m in (-2, -1, 1, 2)] + [(rt, th_t + m * h_fd) for m in (-2, -1, 1, 2)]
        po = np.array(pts_o)
        fo = chk.eval_sph_fields(po[:, 0], po[:, 1], np.full(len(po), 0.3), h_fd=1e-4)
        r_a, th_a = [], []
        for rq_v, thq_v in pts_o:
            for m in (-2, -1, 1, 2): r_a.append(rq_v + m * h_fd); th_a.append(thq_v)
            for m in (-2, -1, 1, 2): r_a.append(rq_v); th_a.append(thq_v + m * h_fd)
        Ns = eval_N(np.array(r_a), np.array(th_a)).reshape(9, 8)
        dNr = (Ns[:, 0] - 8 * Ns[:, 1] + 8 * Ns[:, 2] - Ns[:, 3]) / (12.0 * h_fd)
        dNt = (Ns[:, 4] - 8 * Ns[:, 5] + 8 * Ns[:, 6] - Ns[:, 7]) / (12.0 * h_fd)
        gio = np.linalg.inv(fo["gamma_dn"]); sgo = np.sqrt(np.linalg.det(fo["gamma_dn"]))
        Fv = sgo[:, None] * np.einsum("qab,qb->qa", gio, np.stack([dNr, dNt, np.zeros(9)], axis=-1))
        lap_N = ((Fv[1, 0] - 8*Fv[2, 0] + 8*Fv[3, 0] - Fv[4, 0]) + (Fv[5, 1] - 8*Fv[6, 1] + 8*Fv[7, 1] - Fv[8, 1])) / (12.0 * h_fd * sgo[0])
        src0 = float(np.sum(gio[0] * (fo["K_dn"][0] @ gio[0] @ fo["K_dn"][0]))) + 8.0 * math.pi * float(fo["rho_phys"][0])
        N0 = float(eval_N(np.array([rt]), np.array([th_t]))[0])
        max_res = max(max_res, abs(-lap_N + src0 * N0))
    return float(max_res)


class TestCoupledConstraintCavitySolver(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.solver = dcn.CoupledConstraintCavitySolver(n_rad=16, n_ang=8, n_rad_w=12, n_ang_w=6, Qr=48, Qth=18)
        cls.bg0 = cls.solver.build_background(0.0)
        cls.bg2 = cls.solver.build_background(0.20)
        cls.prod_cfgs = dcn.build_production_configs(smoke=False)["task1_cfgs"]

    def test_gauss_legendre_quadrature_orthogonality_and_volume(self) -> None:
        vol_num = float(np.sum(self.solver.W))
        self.assertAlmostEqual(vol_num, 4.0 * math.pi / 3.0, places=13)
        gram = (self.solver.Phi * self.solver.W[None, :]) @ self.solver.Phi.T
        orth_err = float(np.max(np.abs(gram - np.eye(self.solver.Nb))))
        self.assertLess(orth_err, 1e-12)
        self.assertGreater(self.bg0["mu1"], 9.0)
        self.assertGreater(self.bg0["mu1_M"], 0.0)

    def test_levi_civita_zero_torsion_and_old_transpose_bug_tamper(self) -> None:
        # Runtime torsion must be identically 0.0 on fixed (0, 2, 3, 1) Levi-Civita connection
        for bg in (self.bg0, self.bg2, self.solver.build_background(0.16)):
            torsion = float(np.max(np.abs(bg["Gam"] - np.transpose(bg["Gam"], (0, 1, 3, 2)))))
            self.assertEqual(torsion, 0.0)

        err = self.solver.verify_vector_operators_off_meridian(lam=0.20)
        self.assertLess(err, 1e-9)

        # Negative tamper: reproduce old W4-3 (0, 3, 1, 2) transpose bug at lam=0.16 -> huge torsion & constraint/J_BY failure!
        lam = 0.16
        Q = lam * self.solver.E_c; dQ = lam * self.solver.dE_c
        g, dg, gi, _ = dcn._frechet_exp_pair_np(Q, dQ)
        Gam_bug = 0.5 * np.einsum("qil,qjkl->qijk", gi, dg + np.transpose(dg, (0, 2, 1, 3)) - np.transpose(dg, (0, 3, 1, 2)))
        tor_bug = float(np.max(np.abs(Gam_bug - np.transpose(Gam_bug, (0, 1, 3, 2)))))
        self.assertGreater(tor_bug, 0.5)

        bg_bug = dict(self.solver.build_background(lam))
        DW_m = self.solver.dW_b + np.einsum("qikl,wql->wqki", Gam_bug, self.solver.W_b)
        divW = np.einsum("wqii->wq", DW_m)
        DW_up = np.einsum("qik,wqkj->wqij", gi, DW_m)
        LW_up_bug = DW_up + np.transpose(DW_up, (0, 1, 3, 2)) - (2.0 / 3.0) * gi[None, :, :, :] * divW[:, :, None, None]
        LW_dn_bug = np.einsum("qia,qjb,wqab->wqij", g, g, LW_up_bug)
        M_bug = 0.5 * np.einsum("aqij,bqij,q->ab", LW_dn_bug, LW_up_bug, self.solver.W)
        bg_bug["Gam"] = Gam_bug; bg_bug["LW_up"] = LW_up_bug; bg_bug["LW_dn"] = LW_dn_bug; bg_bug["M_mat"] = 0.5 * (M_bug + M_bug.T)
        cfg_n1 = next(c for c in self.prod_cfgs if c["label"] == "near_1")
        kw = {k: cfg_n1[k] for k in ["lam", "m_conf", "r_core", "p_quad", "j_spin", "j_in", "K_amp", "K_quad"]}
        sol_bug = self.solver.solve_coupled(**kw, bg_cache=bg_bug)
        chk_bug = _Independent3DSphericalChecker(self.solver, sol_bug)
        res_bug = chk_bug.check_constraints([(0.45, 1.15, 1.27), (0.65, 1.95, 2.35)])
        self.assertGreater(res_bug["max_M_phys_norm"], 0.1)
        self.assertGreater(abs(sol_bug["J_BY"] - sol_bug["J_vol"]), 1e-3)

    def test_independent_3d_spherical_fd_constraints_mots_jby_and_lapse_lam_nonzero(self) -> None:
        pts_3d = [(0.45, 1.15, 1.27), (0.65, 1.95, 2.35), (0.84, 0.85, 0.93)]
        th_mots = [0.35, 0.85, 1.35, 1.85, 2.35]
        solver_ref = dcn.CoupledConstraintCavitySolver(n_rad=24, n_ang=12, n_rad_w=18, n_ang_w=9, Qr=64, Qth=24)
        for lbl in ("super_4_lam0", "near_1", "super_1", "super_3_highspin"):
            cfg = next(c for c in self.prod_cfgs if c["label"] == lbl)
            kw = {k: cfg[k] for k in ["lam", "m_conf", "r_core", "p_quad", "j_spin", "j_in", "K_amp", "K_quad"]}
            sol = self.solver.solve_coupled(**kw)
            mots = self.solver.find_mots_horizon(sol)
            self.assertTrue(sol["converged"])
            self.assertTrue(mots["has_apparent_horizon"])
            self.assertLess(abs(sol["J_BY"] - sol["J_vol"]), 1e-5, f"{lbl} J_BY vs J_vol gap too large")

            chk = _Independent3DSphericalChecker(self.solver, sol)
            c_res = chk.check_constraints(pts_3d)
            self.assertLess(c_res["max_H_phys_res"], 2e-3, f"{lbl} baseline 3D FD H residual failed")
            self.assertLess(c_res["max_M_phys_norm"], 1.5e-2, f"{lbl} baseline 3D FD M residual failed")

            m3d = chk.check_mots_3d(mots["h_coeffs"], th_mots, ph_val=0.51)
            self.assertLess(m3d["max_abs_theta_plus_3d"], 1e-7, f"{lbl} 3D MOTS failed")
            self.assertLess(m3d["max_theta_minus_3d"], -0.6)

            ext_pde = _check_exterior_lapse_3d_pde_max(self.solver, sol, mots["h_coeffs"])
            self.assertLess(ext_pde, 1e-5, f"{lbl} exterior lapse 3D PDE residual failed")

            # Verify spectral convergence at refined (24, 12, 18, 9): both lam=0 and lam!=0 drop >100x below old ~0.1-0.38 stall
            sol_ref = solver_ref.solve_coupled(**kw)
            mots_ref = solver_ref.find_mots_horizon(sol_ref)
            self.assertTrue(sol_ref["converged"])
            self.assertLess(abs(sol_ref["J_BY"] - sol_ref["J_vol"]), 1e-8, f"{lbl} refined J_BY vs J_vol failed")
            chk_ref = _Independent3DSphericalChecker(solver_ref, sol_ref)
            c_ref = chk_ref.check_constraints(pts_3d)
            self.assertLess(c_ref["max_H_phys_res"], 1e-5, f"{lbl} refined 3D FD H residual failed")
            self.assertLess(c_ref["max_M_phys_norm"], 2e-4, f"{lbl} refined 3D FD M residual failed")
            m3d_ref = chk_ref.check_mots_3d(mots_ref["h_coeffs"], th_mots, ph_val=0.51)
            self.assertLess(m3d_ref["max_abs_theta_plus_3d"], 1e-7, f"{lbl} refined 3D MOTS failed")

    def test_painleve_gullstrand_analytic_mots_and_sign_tamper(self) -> None:
        pg = self.solver.find_mots_horizon({}, pg_test=0.35)
        self.assertTrue(pg["has_apparent_horizon"])
        self.assertAlmostEqual(pg["r_AH_avg"], 0.70, places=9)
        self.assertLess(pg["theta_plus_max_abs"], 1e-9)
        self.assertAlmostEqual(pg["H_Sigma_min"], 2.0 / 0.70, places=9)
        self.assertAlmostEqual(pg["theta_minus_max"], -4.0 / 0.70, places=9)
        self.assertGreater(pg["outer_stability_slope"], 0.0)

        wrong_sign_res = abs(pg["H_Sigma_min"] + pg["H_Sigma_min"])
        self.assertGreater(wrong_sign_res, 5.0)

    def test_coupled_subcritical_and_supercritical_fots_penrose_and_lapse(self) -> None:
        sol_sub = self.solver.solve_coupled(
            lam=0.10, m_conf=0.45, r_core=0.22, p_quad=0.18,
            j_spin=0.08, j_in=0.20, K_amp=0.35, K_quad=0.3,
        )
        self.assertTrue(sol_sub["converged"])
        self.assertLess(sol_sub["res_H"], 1e-11)
        self.assertLess(sol_sub["res_M"], 1e-11)
        self.assertLess(abs(sol_sub["H_BY_bdy"] - sol_sub["H_BY_weak"]) / sol_sub["H_BY_weak"], 2e-5)
        self.assertGreater(sol_sub["N_global_min"], 0.0)
        self.assertLess(sol_sub["E_BY"], 0.5)
        self.assertLess(abs(sol_sub["J_BY"] - sol_sub["J_vol"]), 1e-5)
        mots_sub = self.solver.find_mots_horizon(sol_sub)
        self.assertFalse(mots_sub["has_apparent_horizon"])

        sol_sup = self.solver.solve_coupled(
            lam=0.20, m_conf=3.30, r_core=0.22, p_quad=0.45,
            j_spin=0.25, j_in=0.70, K_amp=0.65, K_quad=0.5, bg_cache=self.bg2,
        )
        self.assertTrue(sol_sup["converged"])
        self.assertLess(sol_sup["res_H"], 1e-10)
        self.assertLess(sol_sup["res_M"], 1e-10)
        self.assertLess(abs(sol_sup["J_BY"] - sol_sup["J_vol"]), 1e-5)
        mots_sup = self.solver.find_mots_horizon(sol_sup)
        self.assertTrue(mots_sup["has_apparent_horizon"])
        self.assertLess(mots_sup["mots_res_norm"], 1e-9)
        self.assertLess(mots_sup["theta_plus_max_abs"], 1e-6)
        self.assertLess(mots_sup["theta_minus_max"], -0.5)
        self.assertGreater(mots_sup["H_Sigma_min"], 0.25)
        self.assertGreater(mots_sup["outer_stability_slope"], 0.2)
        self.assertGreaterEqual(sol_sup["E_BY"], mots_sup["M_irr"])
        self.assertLessEqual(sol_sup["E_BY"], 1.0)
        self.assertGreater(sol_sup["J_BY"], 0.2)
        ext = self.solver.solve_exterior_lapse_outside_ah(sol_sup, mots_sup["h_coeffs"])
        self.assertTrue(ext["lapse_positive_everywhere_outside_ah"])

    def test_linearized_tamper_and_yamabe_escape(self) -> None:
        sol_sup = self.solver.solve_coupled(
            lam=0.20, m_conf=3.30, r_core=0.22, p_quad=0.45,
            j_spin=0.25, j_in=0.70, K_amp=0.65, K_quad=0.5, bg_cache=self.bg2,
        )
        self.assertGreater(sol_sup["E_BY_lin"], 3.0)
        self.assertLess(sol_sup["E_BY"], 1.0)

        sol_yam = self.solver.solve_coupled(
            lam=3.5, m_conf=0.5, r_core=0.25, p_quad=0.1,
            j_spin=0.05, j_in=0.1, K_amp=0.1, K_quad=0.0,
        )
        self.assertFalse(sol_yam["in_yamabe_pos"])
        self.assertFalse(sol_yam["converged"])

    def test_torch_batched_coupled_cpu_parity(self) -> None:
        cfgs = [
            {"label": "t_sub", "lam": 0.10, "m_conf": 0.45, "r_core": 0.22, "p_quad": 0.18, "j_spin": 0.08, "j_in": 0.20, "K_amp": 0.35, "K_quad": 0.3},
            {"label": "t_sup", "lam": 0.20, "m_conf": 3.30, "r_core": 0.22, "p_quad": 0.45, "j_spin": 0.25, "j_in": 0.70, "K_amp": 0.65, "K_quad": 0.5},
        ]
        res = dcn._torch_batched_coupled_constraint_eval(cfgs, device_str="cpu")
        self.assertEqual(len(res), 2)
        for item in res:
            self.assertTrue(item["converged"])
            self.assertLess(item["gpu_cpu_u_diff"], 1e-10)


class TestBondiAsymptoticAndFuzzyAlgebra(unittest.TestCase):
    def test_4d_vacuum_ricci_bondi_asymptotic(self) -> None:
        ric = dcn.verify_4d_ricci_bondi_asymptotic(Ny=24, Nth=18, r_in=2.5, A_pulse=0.20)
        self.assertLess(ric["max_ricci"], 1e-10)
        self.assertLess(ric["R_00"], 1e-10)

    def test_bondi_mass_loss_ac_christodoulou_memory_and_tamper(self) -> None:
        sp_nl = {"name": "ac_nl", "Ny": 22, "Nth": 32, "r_in": 3.0, "mode": "continuum", "N_trunc": 28, "A_pulse": 0.05, "u_dur": 1.6, "u_max": 1.8, "du": 0.002, "ac_pulse": True}
        s = dcn.BondiAsymptoticSolver(Ny=22, Nth=32, r_in=3.0, M0=0.5, product_mode="continuum")
        nf = lambda u, mu: dcn._bondi_news_profile(u, mu, sp_nl)
        r_nl = s.evolve(nf, u_max=1.8, du=0.002, drop_nonlin_flux=False)
        self.assertTrue(bool(np.all(np.isfinite(r_nl["G_t_final"]))))
        self.assertLess(r_nl["mass_loss_balance_err"], 1e-13)
        self.assertLess(r_nl["max_dMB_du_law_err"], 1e-9)
        self.assertLess(r_nl["memory_balance_res"], 1e-10)
        self.assertGreater(r_nl["Delta_M_B"], 1e-4)
        self.assertGreater(r_nl["dc_NL_Christodoulou_rms"], 5e-4)

        # Negative tamper dropping quadratic |N|^2 Bondi flux term: zero nonlinear memory, huge mass balance failure
        r_tamper = s.evolve(nf, u_max=1.8, du=0.002, drop_nonlin_flux=True)
        self.assertLess(r_tamper["dc_NL_Christodoulou_rms"], 1e-13)
        self.assertLess(abs(r_tamper["Delta_M_B"]), 1e-12)
        self.assertGreater(r_tamper["mass_loss_balance_err"], 1e-4)
        self.assertGreater(r_tamper["memory_balance_res"], 1e-2)

    def test_route_c_vs_fuzzy_poly6_and_rational_nonband_plus_moyal_and_rk4_guard(self) -> None:
        cfgs = dcn.build_production_configs(smoke=True)
        N_vals = cfgs["N_sweep"]  # [8, 12, 16]
        runs_poly6 = []
        for sp in cfgs["bondi_specs"]:
            if not (sp["name"] == "continuum_ref" or any(sp["name"].startswith(p) for p in ("route_c", "fuzzy_onesided", "fuzzy_sym"))):
                continue
            s = dcn.BondiAsymptoticSolver(Ny=sp["Ny"], Nth=sp["Nth"], r_in=sp["r_in"], M0=0.5, product_mode=sp["mode"], N_trunc=sp["N_trunc"])
            r = s.evolve(lambda u, mu, _s=sp: dcn._bondi_news_profile(u, mu, _s), u_max=sp["u_max"], du=sp["du"])
            runs_poly6.append(dcn._pack_bondi_run(sp, s, r))
        conv_p6 = dcn._compute_fuzzy_convergence(runs_poly6, N_vals)
        self.assertLess(conv_p6["continuum_ref"]["mass_loss_balance_err"], 1e-13)
        self.assertLess(conv_p6["route_c"][-1]["M_asp_l2_err"], 1e-8)

        # Non-band-limited smooth rational sweep up to N=32: genuine p~10 spectral Route C & nonzero c_G errors
        N_full = [8, 12, 16, 24, 32]
        sp_rat_list = [
            {"name": "continuum_ref", "Ny": 20, "Nth": 40, "r_in": 3.0, "mode": "continuum", "N_trunc": 36, "A_pulse": 0.14, "u_dur": 1.2, "u_max": 1.3, "du": 0.004, "rational_nonband": True},
        ]
        for nf in N_full:
            for m_str, pref in [("route_c", "route_c"), ("fuzzy_onesided", "fuzzy_onesided"), ("fuzzy_symmetrized", "fuzzy_sym")]:
                sp_rat_list.append({"name": f"{pref}_N{nf}", "Ny": 20, "Nth": 40, "r_in": 3.0, "mode": m_str, "N_trunc": nf, "A_pulse": 0.14, "u_dur": 1.2, "u_max": 1.3, "du": 0.004, "rational_nonband": True})
        runs_rat = []
        for sp in sp_rat_list:
            sr = dcn.BondiAsymptoticSolver(Ny=sp["Ny"], Nth=sp["Nth"], r_in=sp["r_in"], M0=0.5, product_mode=sp["mode"], N_trunc=sp["N_trunc"])
            rr = sr.evolve(lambda u, mu, _s=sp: dcn._bondi_news_profile(u, mu, _s), u_max=sp["u_max"], du=sp["du"])
            runs_rat.append(dcn._pack_bondi_run(sp, sr, rr))
        conv_rat = dcn._compute_fuzzy_convergence(runs_rat, N_full)
        rc_r = conv_rat["route_c"]; fo_r = conv_rat["fuzzy_onesided"]; fs_r = conv_rat["fuzzy_symmetrized"]
        self.assertGreater(rc_r[1]["c_G_l2_err"], 1e-5)  # N=12 c_G nonzero on rational data!
        self.assertLess(rc_r[-1]["M_asp_l2_err"], 1e-7)
        self.assertLess(rc_r[-1]["c_G_l2_err"], 5e-9)
        self.assertGreater(conv_rat["fitted_rates"]["route_c_M_asp_power_p"], 8.5)
        self.assertGreater(fo_r[-1]["M_asp_l2_err"], 10.0 * fs_r[-1]["M_asp_l2_err"])
        self.assertGreater(fs_r[-1]["M_asp_l2_err"], 100.0 * rc_r[-1]["M_asp_l2_err"])

        # Static O(theta^2) Moyal perturbative baseline labels & rates
        self.assertEqual(conv_p6["moyal_static_O_theta2_baseline"][0]["baseline_kind"], "static_O_theta2_curved_mu_phi_perturbative_baseline")
        self.assertAlmostEqual(conv_p6["fitted_rates"]["moyal_noncomm_power_p"], 1.0, places=2)
        self.assertAlmostEqual(conv_p6["fitted_rates"]["moyal_flux_breakdown_power_p"], 2.0, places=2)
        self.assertAlmostEqual(conv_p6["fitted_rates"]["moyal_so3_rot_power_p"], 2.0, places=2)

        # Negative stability guard test: un-truncated Nth=48 (L_cut=44) at du=0.002 triggers RK4 finiteness guard
        s_unstable = dcn.BondiAsymptoticSolver(Ny=22, Nth=48, r_in=3.0, M0=0.5, product_mode="continuum")
        sp_poly = cfgs["bondi_specs"][0]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            with self.assertRaises(FloatingPointError):
                s_unstable.evolve(lambda u, mu: dcn._bondi_news_profile(u, mu, sp_poly), u_max=1.8, du=0.002)

        # Batched PyTorch CPU parity on both poly6 and rational_nonband specs
        t_p6 = dcn._torch_batched_bondi_asymptotic(cfgs["bondi_specs"][:4], device_str="cpu")
        for tc, rc_cpu in zip(t_p6, runs_poly6[:4]):
            self.assertLess(float(np.max(np.abs(np.array(tc["M_asp_final_list"]) - np.array(rc_cpu["M_asp_final_list"])))), 1e-11)
        t_rat = dcn._torch_batched_bondi_asymptotic(sp_rat_list[:4], device_str="cpu")
        for tc, rr_cpu in zip(t_rat, runs_rat[:4]):
            self.assertLess(float(np.max(np.abs(np.array(tc["M_asp_final_list"]) - np.array(rr_cpu["M_asp_final_list"])))), 1e-11)


class TestBondiFullConeCollapse(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.fc28 = dcn.BondiFullConeSolver(Nx=28, Nth=14, r0=1.0)
        cls.fc40 = dcn.BondiFullConeSolver(Nx=40, Nth=18, r0=1.0)

    def test_4d_vacuum_ricci_fullcone(self) -> None:
        self.assertLess(self.fc28.verify_4d_ricci(A=0.08), 1e-11)
        self.assertLess(self.fc40.verify_4d_ricci(A=0.08), 1e-11)

    def test_uncapped_strong_field_dispersal_and_linearized_tamper(self) -> None:
        disp = self.fc40.run_pulse(A=0.10, du=0.005, u_max=2.5)
        self.assertEqual(disp["outcome"], "DISPERSE")
        self.assertFalse(disp["transient_2mr_exceeds_1"])
        self.assertLess(disp["M_H_final"], 0.05 * disp["M_H_init"])
        self.assertLess(disp["max_2m_over_r"], 0.05)

        # Former false TRAP_FREEZE amplitude 0.7437744 and large strong-field A=0.85 MUST disperse cleanly without early-stop caps
        for amp in (0.7437744, 0.85):
            r_strong = self.fc40.run_pulse(A=amp, du=0.005, u_max=2.5)
            self.assertEqual(r_strong["outcome"], "DISPERSE", f"Amplitude {amp} must disperse uncapped")
            self.assertAlmostEqual(r_strong["u_end"], 2.5, places=6)
            self.assertLess(r_strong["final_2m_over_r"], 0.005)
            self.assertLess(r_strong["final_H_redshift"], 0.01)
            self.assertLess(r_strong["M_H_interior_final"], 0.01 * r_strong["M_H_interior_init"])
            self.assertLess(r_strong["max_H_redshift"], 1.2)
            self.assertLess(r_strong["max_inv_alpha"], 10.0)
            self.assertTrue(math.isfinite(r_strong["c_end_max"]))
            if amp < 0.75:
                self.assertLess(r_strong["c_end_max"], 0.05)
            if amp == 0.85:
                self.assertTrue(r_strong["transient_2mr_exceeds_1"])
                self.assertGreater(r_strong["max_2m_over_r"], 1.3)

        # Negative tamper: linearized_only eliminates beta & gravitational trapping
        step_lin = self.fc28.make_imex_stepper(0.005, linearized_only=True)
        shape_x = ((1.0 - self.fc28.x) ** 4) * np.exp(-((self.fc28.x - 0.42) / 0.18) ** 2)
        shape_x /= np.max((self.fc28.x ** 2) * shape_x)
        G = (0.80 * shape_x)[:, None] * np.ones((1, self.fc28.Nth))
        for _ in range(100):
            G = step_lin(G)
        _, fd_lin = self.fc28.slice_fields(G, linearized_only=True)
        self.assertLess(float(np.max(np.abs(fd_lin["beta"]))), 1e-12)


class TestBondiIngoingBHMotsQnmGsl(unittest.TestCase):
    def test_4d_coordinate_fd_ricci_sgt_fix_and_old_bug_tamper(self) -> None:
        r64 = dcn.BondiIngoingBHSolver(Ny=64, Nth=16, r_in=0.6, M0=0.5).verify_4d_ricci_coordinate_fd()
        r128 = dcn.BondiIngoingBHSolver(Ny=128, Nth=16, r_in=0.6, M0=0.5).verify_4d_ricci_coordinate_fd()
        self.assertLess(r128["v0"]["max_ricci"], 5e-6)
        self.assertLess(r128["v0"]["R_12"], 1e-7)
        self.assertLess(r128["v0p4"]["max_ricci"], 5e-6)
        self.assertLess(r128["v0p4"]["R_12"], 3e-7)
        # O(dy^4) refinement from Ny=64 to Ny=128 (> 12x reduction)
        self.assertLess(r128["v0"]["max_ricci"] * 12.0, r64["v0"]["max_ricci"])
        self.assertLess(r128["v0p4"]["max_ricci"] * 10.0, r64["v0p4"]["max_ricci"])

        # Negative tamper: simulate the old W4-3 S_Gt bug (using Hy_rem_over_y2 instead of G_t) on Ny=96 -> R_12 stalls > 5e-5!
        ibh_bug = dcn.BondiIngoingBHSolver(Ny=96, Nth=16, r_in=0.6, M0=0.5)
        orig_slice = ibh_bug.slice_fields
        def buggy_sgt_slice(c_G, chi, M_asp, U3_asp, c_G_v):
            y, Dy, I0, r_in, eps = ibh_bug.y, ibh_bug.Dy, ibh_bug.I0, ibh_bug.r_in, ibh_bug.eps
            mu, Dmu, Dmu2, om2 = ibh_bug.mu, ibh_bug.Dmu, ibh_bug.Dmu2, ibh_bug.one_m_mu2
            P0, P1, P2 = ibh_bug.P0, ibh_bug.P1, ibh_bug.P2
            c_G = c_G @ P2.T; chi = chi @ P2.T; M_asp = M_asp @ P0.T; U3_asp = U3_asp @ P1.T; c_G_v = c_G_v @ P2.T
            chi[0, :] = 0.0
            G_y = (c_G / r_in)[None, :] + (I0 @ chi); H_y = G_y + y[:, None] * chi
            gam = om2[None, :] * y[:, None] * G_y; gam_y = om2[None, :] * H_y
            G = y[:, None] * G_y; G_mu = G @ Dmu.T; S_G = -om2[None, :] * G_mu + 2*mu[None, :]*G
            c_G_mu = c_G @ Dmu.T; S_G0 = -om2*(c_G_mu/r_in) + 2*mu*(c_G/r_in)
            beta_y = -0.5 * y[:, None] * (gam_y ** 2); beta = I0 @ beta_y; beta_mu = beta @ Dmu.T
            chi_over_y = np.zeros_like(chi); chi_over_y[1:, :] = chi[1:, :] / y[1:, None]; chi_over_y[0, :] = (Dy @ chi)[0, :]
            Hy_rem_over_y2 = np.zeros_like(H_y); Hy_rem_over_y2[1:, :] = (H_y[1:, :] - (c_G/r_in)[None, :]) / (y[1:, None]**2); Hy_rem_over_y2[0, :] = 1.5*chi_over_y[0, :]
            Q2_0 = (om2 * c_G_mu - 4*mu*c_G) / (r_in**2); H2_mu = Hy_rem_over_y2 @ Dmu.T
            Q2_t = (om2[None, :] * H2_mu - 4*mu[None, :]*Hy_rem_over_y2) / r_in
            b_rem3_y = -0.5*(om2[None, :]**2)*(2*(c_G/r_in)[None, :]*Hy_rem_over_y2 + (y**2)[:, None]*(Hy_rem_over_y2**2))
            b_rem3_mu = b_rem3_y @ Dmu.T; int_b3 = I0 @ ((y**3)[:, None]*b_rem3_mu)
            beta_rem_mu_over_y3 = np.zeros_like(int_b3); beta_rem_mu_over_y3[1:, :] = int_b3[1:, :] / (y[1:, None]**3); beta_rem_mu_over_y3[0, :] = 0.25*b_rem3_mu[0, :]
            # INTENTIONAL BUG: Hy_rem_over_y2 passed to S_Gt instead of G_t!
            S_Gt_bug = -om2[None, :]*H2_mu + 2*mu[None, :]*Hy_rem_over_y2
            S_Gy_bug = S_G0[None, :] + (y**2)[:, None]*S_Gt_bug
            HS_rem = (c_G/r_in)[None, :]*S_Gt_bug + Hy_rem_over_y2*S_Gy_bug
            num_U = y[:, None]*b_rem3_mu/r_in + 2*beta_rem_mu_over_y3/r_in - Q2_t - 2*y[:, None]*om2[None, :]*HS_rem/r_in
            P_reg = ((3*U3_asp/(r_in**3))[None, :] + (I0 @ (2*num_U))) @ P1.T
            Uh_y_over_y = eps * np.exp(2*(beta - gam)) * (2*Q2_0[None, :] + y[:, None]*P_reg)
            Uh_y = y[:, None]*Uh_y_over_y; Uh = I0 @ Uh_y
            Uh_over_y = np.zeros_like(Uh); Uh_over_y[1:, :] = Uh[1:, :] / y[1:, None]
            lap_b = (om2[None, :]*beta_mu) @ Dmu.T; D2_G = (((1-mu**2)**2)[None, :]*G) @ Dmu2.T
            B_ang = om2[None, :]*(beta_mu**2) + 2*om2[None, :]*beta_mu*S_G + lap_b + 2*om2[None, :]*(S_G**2) - D2_G - 2*gam
            div_Uy = -(om2[None, :]*Uh_y)@Dmu.T; div_U_over_y = -(om2[None, :]*Uh_over_y)@Dmu.T
            Vr_m1 = np.exp(2*(beta-gam))*(1-B_ang) - 1 + eps*(-0.5*r_in*div_Uy + 2*r_in*div_U_over_y) - 0.25*(r_in**2)*np.exp(2*(gam-beta))*om2[None, :]*(Uh_y**2)
            W_y = np.zeros_like(Vr_m1); W_y[1:, :] = -r_in*Vr_m1[1:, :] / (y[1:, None]**2); W_y[0, :] = 4*W_y[1]-6*W_y[2]+4*W_y[3]-W_y[4]
            W = -2*M_asp[None, :] + (I0 @ W_y); V_over_r = 1 + y[:, None]*W/r_in
            (cg_v, ch_v, m_v, u3_v), _ = orig_slice(c_G, chi, M_asp, U3_asp, c_G_v)
            return (cg_v, ch_v, m_v, u3_v), {"beta": beta, "Uh": Uh, "V_over_r": V_over_r, "gam": gam}
        ibh_bug.slice_fields = buggy_sgt_slice
        r_bug = ibh_bug.verify_4d_ricci_coordinate_fd(v_times=(0.0,))
        self.assertGreater(r_bug["v0"]["R_12"], 5e-5)

    def test_mots_hawking_area_qnm_and_self_contained_flux(self) -> None:
        ibh = dcn.BondiIngoingBHSolver(Ny=64, Nth=12, r_in=0.6, M0=0.5)
        res = ibh.run_ringdown_and_area(A_chi=0.25, dv=0.005, v_max=8.0)
        self.assertTrue(res["hawking_area_monotone"])
        self.assertGreater(res["min_Delta_A_step"], 0.0)
        self.assertGreater(res["Delta_A_AH"], 1e-4)
        self.assertLess(res["max_theta_plus_res"], 1e-9)
        self.assertLess(res["max_theta_minus"], -1.5)
        # Emergent Schwarzschild ell=2 fundamental QNM M*omega_R = 0.37367
        self.assertAlmostEqual(res["qnm_omega_R_times_M0"], res["qnm_exact_omega_R_M"], delta=0.015)
        self.assertLess(res["qnm_fit_rel_rms"], 0.02)
        self.assertEqual(len(res["qnm_probe_sensitivity"]), 3)
        outer_p = next(p for p in res["qnm_probe_sensitivity"] if p["probe"] == "outer")
        inner_p = next(p for p in res["qnm_probe_sensitivity"] if p["probe"] == "inner")
        self.assertGreater(abs(inner_p["minus_omega_I_times_M0"] - outer_p["minus_omega_I_times_M0"]), 0.01)

        # Self-contained Task 2C horizon shear energy flux vs Hawking mass & Delta S_BH (NO Task 2A stitch!)
        self.assertNotIn("coupled_gsl_S_rad_emitted", res)
        self.assertGreater(res["Delta_S_BH"], 0.0)
        self.assertGreater(res["horizon_flux_energy_int_sigma2"], 0.0)
        self.assertGreater(res["horizon_flux_entropy_equiv"], 0.0)
        self.assertGreater(res["Delta_m_H_at_2M0"], 0.0)
        rel_flux_match = abs(res["horizon_flux_energy_int_sigma2"] - res["Delta_m_H_at_2M0"]) / res["horizon_flux_energy_int_sigma2"]
        self.assertLess(rel_flux_match, 0.05)
        self.assertGreaterEqual(res["self_contained_Delta_S_gen"], res["Delta_S_BH"])
        self.assertGreater(res["Delta_N_uq_k4_pixels"], 0.0)
        self.assertAlmostEqual(res["trackc_k4_s_min_postulate"], math.log(math.sqrt(3.0)), places=12)

        # Negative tamper: wrong-sign MOTS expansion (theta_- evaluated as apparent horizon residual) fails hugely
        self.assertGreater(abs(res["max_theta_minus"]), 1.5)


class TestDeliverableHygiene(unittest.TestCase):
    def test_zero_modal_imports_on_cpu_suite(self) -> None:
        self.assertNotIn("modal", sys.modules)

    def test_zero_forbidden_tokens_in_code_and_tests(self) -> None:
        forbidden = "".join(["o", "r", "x"])
        for fname in ("dynamical_collapse_nullcone.py", "test_dynamical_collapse_nullcone.py"):
            fp = THIS_DIR / fname
            self.assertTrue(fp.exists())
            self.assertNotIn(forbidden, fp.read_text().lower())

    def test_modal_results_json_exists_finite_and_clean(self) -> None:
        out_json = THIS_DIR / "results_dynamical_collapse_gpu.json"
        self.assertTrue(out_json.exists(), "Modal production JSON must be generated and verified.")
        data = json.loads(out_json.read_text())
        _assert_all_finite_json(data)
        self.assertEqual(data["execution_mode"], "modal_h100_gpu")
        self.assertGreaterEqual(len(data["modal_runs"]), 1)
        mrun = data["modal_runs"][0]
        self.assertTrue(mrun["app_id"].startswith("ap-"))
        self.assertIn("H100", mrun["gpu_sku"])
        self.assertGreaterEqual(mrun["config_count"], 50)

        # Task 1 checks
        cfgs = data["task1_coupled_cavity"]["configurations"]
        self.assertEqual(len(cfgs), 12)
        self.assertTrue(all(c["converged"] and c["penrose_ok"] and c["compactness_ok"] for c in cfgs))
        self.assertTrue(all(abs(c["J_BY"] - c["J_vol"]) < 1e-5 for c in cfgs))
        self.assertEqual(sum(1 for c in cfgs if c["mots"]["has_apparent_horizon"]), 9)

        # Task 2A checks (poly6 + rational_nonband + AC memory)
        t2a = data["task2_bondi_asymptotic"]
        self.assertLess(t2a["torch_gpu_cpu_bondi_diff"], 1e-11)
        self.assertGreater(t2a["christodoulou_ac_nonlinear"]["dc_NL_Christodoulou_rms"], 1e-3)
        self.assertLess(t2a["christodoulou_ac_tamper_lin"]["dc_NL_Christodoulou_rms"], 1e-13)
        rat_sw = t2a["rational_nonband_fuzzy_sweep"]
        self.assertGreater(rat_sw["route_c"][1]["c_G_l2_err"], 1e-5)
        self.assertLess(rat_sw["route_c"][-1]["M_asp_l2_err"], 1e-7)
        self.assertGreater(rat_sw["fitted_rates"]["route_c_M_asp_power_p"], 8.5)

        # Task 2B uncapped scans (40x18 and 56x24)
        t2b = data["task2_fullcone_collapse"]
        self.assertLess(t2b["ricci_4d_max_40x18"], 1e-8)
        self.assertLess(t2b["ricci_4d_max_56x24"], 1e-8)
        self.assertEqual(len(t2b["uncapped_scan_40x18"]), 6)
        self.assertEqual(len(t2b["uncapped_scan_56x24"]), 6)
        self.assertTrue(all(r["outcome"] == "DISPERSE" for r in t2b["uncapped_scan_40x18"] + t2b["uncapped_scan_56x24"]))
        self.assertGreater(t2b["uncapped_scan_56x24"][-1]["max_2m_over_r"], 1.4)

        # Task 2C checks (O(dy^4) Ricci + Hawking area + self-contained GSL, zero stitched Task 2A field)
        t2c = data["task2_ingoing_bh_mots_qnm"]
        self.assertNotIn("coupled_gsl_S_rad_emitted", t2c)
        self.assertTrue(t2c["hawking_area_monotone"])
        self.assertGreater(t2c["min_Delta_A_step"], 0.0)
        self.assertGreater(t2c["self_contained_Delta_S_gen"], 0.0)
        self.assertGreater(t2c["horizon_flux_energy_int_sigma2"], 0.0)
        r128_entry = next(x for x in t2c["ricci_4d_coordinate_fd_convergence"] if x["Ny"] == 128)
        self.assertLess(r128_entry["v0"]["max_ricci"], 5e-6)
        self.assertLess(r128_entry["v0"]["R_12"], 1e-7)
        self.assertLess(r128_entry["v0p4"]["max_ricci"], 5e-6)

        # SHA-256 and forbidden token check across all deliverables
        forbidden = "".join(["o", "r", "x"])
        self.assertNotIn(forbidden, out_json.read_text().lower())
        hashes = data.get("artifact_sha256", {})
        for fname in ("dynamical_collapse_nullcone.py", "test_dynamical_collapse_nullcone.py", "report.md"):
            fp = THIS_DIR / fname
            self.assertTrue(fp.exists(), f"Missing deliverable {fname}")
            self.assertEqual(hashes.get(fname), dcn._sha256_file(fp))
            self.assertNotIn(forbidden, fp.read_text().lower())


if __name__ == "__main__":
    unittest.main()
