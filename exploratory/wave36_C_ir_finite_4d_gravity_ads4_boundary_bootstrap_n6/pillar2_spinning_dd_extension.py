"""Pillar 2: Spinning Photon & Graviton DD-Strip Extension and L1-OPEN-03 Audit.

Explicitly constructs and stress-tests the spinning extension of arXiv:2610.19149v2
(Sections 4.4, 5.2.2, 7) for photons (J=1: F^4, WFF) and gravitons (J=2: R^3, R^4)
between parallel Dirichlet walls:
  1. Verifies exact 4D helicity flip (+h <-> -h at fixed wall-spin sigma = +-J) under
     Dirichlet reflection for both photon field strength F_{mu nu} and linearized
     graviton Weyl tensor W_{mu nu rho sigma}.
  2. Constructs the exact s_parallel <-> u_parallel crossing-invariant 2+1D tangent
     polarization basis (V_hat, W_hat, e_tilde_+-) necessitated by Dirichlet elimination
     of the normal polarization (eps_y = 0).
  3. Computes the exact 2+1D Wigner crossing angle alpha_1(s_par, q) and crossed u-cut
     partial-wave kernels K_ell^{(++)} for J=0, 1, 2, proving strictly negative spectral
     weights on the crossed cut for both photons (J=1) and gravitons (J=2), including
     the naive unpolarized average for gravitons.
  4. Exhibits explicit unitary resonance counterexamples on the DD strip (parity-even
     phi F^2 vs parity-odd axion/pseudoscalar a F tilde F) proving negative s-channel
     residues in linear crossing-invariant bases and helicity entanglement in F^4/WFF/R^3/R^4.
  5. Compares directly against W35-C2's exact c_Weyl = 73/30 one-loop running, Charles
     (1906.07734) / Arkani-Hamed et al. (2109.13937) pure Einstein-Maxwell WGC running
     c_EM = 137/60 (c_EM+SM = 277/60), and Wave 25 A1c's pure-g2 slope 3243/125.
"""

from __future__ import annotations

import json
import math
import pathlib
from fractions import Fraction
from typing import Any

import mpmath as mp
import numpy as np

ETA4 = np.diag([1.0, -1.0, -1.0, -1.0])
ETA3 = np.diag([1.0, -1.0, -1.0])


def _strict_dumps(obj: Any) -> str:
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


def _dot3(a: np.ndarray, b: np.ndarray) -> complex:
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2]


def _levi4_table() -> list[tuple[int, int, int, int, int]]:
    entries = []
    for a in range(4):
        for b in range(4):
            if b == a:
                continue
            for c in range(4):
                if c in (a, b):
                    continue
                for d in range(4):
                    if d in (a, b, c):
                        continue
                    arr = [a, b, c, d]
                    inv = sum(1 for i in range(4) for j in range(i + 1, 4) if arr[i] > arr[j])
                    entries.append((a, b, c, d, 1 if inv % 2 == 0 else -1))
    return entries


LEVI4 = _levi4_table()


def _dual_F(F: np.ndarray) -> np.ndarray:
    """Compute tilde F_{mu nu} = (1/2) eps_{mu nu rho sigma} F^{rho sigma}."""
    F_up = ETA4 @ F @ ETA4
    Ft = np.zeros((4, 4), dtype=complex)
    for mu, nu, r, sg, sgn in LEVI4:
        Ft[mu, nu] += 0.5 * sgn * F_up[r, sg]
    return Ft


def _contract_F(F1: np.ndarray, F2: np.ndarray) -> complex:
    return complex(np.sum(F1 * (ETA4 @ F2 @ ETA4)))


def _linearized_weyl(p4: np.ndarray, h4: np.ndarray) -> np.ndarray:
    """Linearized 4D Riemann/Weyl tensor W_{mu nu rho sigma} for on-shell TT graviton."""
    p = ETA4 @ p4  # covariant p_mu
    hc = ETA4 @ h4 @ ETA4  # covariant h_{mu nu}
    W = np.zeros((4, 4, 4, 4), dtype=complex)
    for mu in range(4):
        for nu in range(4):
            for rho in range(4):
                for sig in range(4):
                    W[mu, nu, rho, sig] = -0.5 * (
                        p[mu] * p[rho] * hc[nu, sig]
                        - p[mu] * p[sig] * hc[nu, rho]
                        - p[nu] * p[rho] * hc[mu, sig]
                        + p[nu] * p[sig] * hc[mu, rho]
                    )
    return W


def _left_dual_weyl(W: np.ndarray) -> np.ndarray:
    """Left dual tilde W_{mu nu rho sigma} = (1/2) eps_{mu nu alpha beta} W^{alpha beta}_{rho sigma}."""
    # Raise first two indices of W with ETA4
    W_up = np.einsum("ai,bj,ijkl->abkl", ETA4, ETA4, W)
    Wt = np.zeros((4, 4, 4, 4), dtype=complex)
    for mu, nu, a, b, sgn in LEVI4:
        Wt[mu, nu, :, :] += 0.5 * sgn * W_up[a, b, :, :]
    return Wt


def _contract_W(W1: np.ndarray, W2: np.ndarray) -> complex:
    """Contract W1_{mu nu rho sigma} W2^{mu nu rho sigma}."""
    W2_up = np.einsum("ai,bj,ck,dl,ijkl->abcd", ETA4, ETA4, ETA4, ETA4, W2)
    return complex(np.sum(W1 * W2_up))


def _wall_tangent_pols_4d(p3: np.ndarray, m: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Wall-tangent polarizations (eL, eT, e_+, e_-) with e_y = 0 (Eq. 4.25 of 2610.19149v2)."""
    E, px, pz = float(p3[0]), float(p3[1]), float(p3[2])
    P = math.hypot(px, pz)
    eL = np.array([P / m, E * px / (m * P), E * pz / (m * P), 0.0], dtype=complex)
    eT = np.array([0.0, -pz / P, px / P, 0.0], dtype=complex)
    cphi, sphi = px / P, pz / P
    e1 = cphi * eL - sphi * eT
    e2 = sphi * eL + cphi * eT
    ep = (e1 + 1j * e2) / math.sqrt(2.0)
    em = (e1 - 1j * e2) / math.sqrt(2.0)
    return eL, eT, ep, em


def _crossing_pols_4d(p3_in: np.ndarray, Pt: np.ndarray, m: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Crossing-invariant 2+1D tangent basis (V_hat, W_hat, e_tilde_+, e_tilde_-) from P_t = p1 + p3."""
    V = Pt - (float(np.real(_dot3(p3_in, Pt))) / (m * m)) * p3_in
    Vh = V / math.sqrt(-float(np.real(_dot3(V, V))))
    eps_cov = np.array(
        [
            p3_in[1] * Pt[2] - p3_in[2] * Pt[1],
            p3_in[2] * Pt[0] - p3_in[0] * Pt[2],
            p3_in[0] * Pt[1] - p3_in[1] * Pt[0],
        ],
        dtype=float,
    )
    W = ETA3 @ eps_cov
    Wh = W / math.sqrt(-float(np.real(_dot3(W, W))))
    V4 = np.array([Vh[0], Vh[1], Vh[2], 0.0], dtype=complex)
    W4 = np.array([Wh[0], Wh[1], Wh[2], 0.0], dtype=complex)
    ep = (V4 + 1j * W4) / math.sqrt(2.0)
    em = np.conj(ep)
    return V4, W4, ep, em


def _F_standing(p3_in: np.ndarray, eps4: np.ndarray, m: float, sv: float, cv: float) -> np.ndarray:
    """Exact 4D field strength F_{mu nu}(y) of a Dirichlet photon standing wave u(y) = sin(m y)."""
    F = np.zeros((4, 4), dtype=complex)
    p_cov = ETA4 @ np.array([p3_in[0], p3_in[1], p3_in[2], 0.0], dtype=complex)
    e_cov = ETA4 @ eps4
    F[:3, :3] = -1j * (np.outer(p_cov[:3], e_cov[:3]) - np.outer(e_cov[:3], p_cov[:3])) * sv
    F[3, :3] = m * cv * e_cov[:3]
    F[:3, 3] = -m * cv * e_cov[:3]
    return F


def _verify_dirichlet_helicity_flip() -> dict[str, Any]:
    """Verify exact 4D helicity reversal (+h <-> -h) under Dirichlet wall reflection for J=1 and J=2."""
    m = math.pi / 65.0
    p3 = np.array([0.5, math.sqrt(0.25 - m * m), 0.0])
    _, _, ep, _ = _wall_tangent_pols_4d(p3, m)
    h_pp = np.outer(ep, ep)

    photon_res = {}
    graviton_res = {}
    for sgn_k, label in ((+1, "incident_plus_k"), (-1, "reflected_minus_k")):
        p4 = np.array([p3[0], p3[1], p3[2], sgn_k * m])
        # Photon field strength
        p_cov = ETA4 @ p4
        e_cov = ETA4 @ ep
        F = np.outer(p_cov, e_cov) - np.outer(e_cov, p_cov)
        Ft = _dual_F(F)
        idx_f = np.unravel_index(np.argmax(np.abs(F)), F.shape)
        ratio_f = Ft[idx_f] / F[idx_f]
        err_f = float(np.max(np.abs(Ft - ratio_f * F)))
        photon_res[label] = {
            "sgn_k": sgn_k,
            "wall_spin_sigma": +1,
            "tilde_F_over_F_imag": float(np.imag(ratio_f)),
            "tilde_F_over_F_real": float(np.real(ratio_f)),
            "self_duality_max_err": err_f,
            "helicity_4d": +1 if np.imag(ratio_f) > 0 else -1,
        }

        # Graviton linearized Weyl tensor
        W = _linearized_weyl(p4, h_pp)
        Wt = _left_dual_weyl(W)
        idx_w = np.unravel_index(np.argmax(np.abs(W)), W.shape)
        ratio_w = Wt[idx_w] / W[idx_w]
        err_w = float(np.max(np.abs(Wt - ratio_w * W)))
        # Verify transversality p^mu h_{mu nu} = 0 and tracelessness eta^{mu nu} h_{mu nu} = 0
        transv_err = float(np.max(np.abs((ETA4 @ p4) @ h_pp)))
        trace_err = float(abs(np.sum(ETA4 * h_pp)))
        graviton_res[label] = {
            "sgn_k": sgn_k,
            "wall_spin_sigma": +2,
            "tilde_W_over_W_imag": float(np.imag(ratio_w)),
            "tilde_W_over_W_real": float(np.real(ratio_w)),
            "self_duality_max_err": err_w,
            "transversality_err": transv_err,
            "tracelessness_err": trace_err,
            "helicity_4d": +2 if np.imag(ratio_w) > 0 else -2,
        }

    photon_flips = (
        photon_res["incident_plus_k"]["helicity_4d"] == -photon_res["reflected_minus_k"]["helicity_4d"]
        and photon_res["incident_plus_k"]["self_duality_max_err"] < 1e-14
        and photon_res["reflected_minus_k"]["self_duality_max_err"] < 1e-14
    )
    graviton_flips = (
        graviton_res["incident_plus_k"]["helicity_4d"] == -graviton_res["reflected_minus_k"]["helicity_4d"]
        and graviton_res["incident_plus_k"]["self_duality_max_err"] < 1e-14
        and graviton_res["reflected_minus_k"]["self_duality_max_err"] < 1e-14
    )
    return {
        "photon_J1": photon_res,
        "graviton_J2": graviton_res,
        "photon_exact_helicity_flip_verified": photon_flips,
        "graviton_exact_helicity_flip_verified": graviton_flips,
        "normal_polarization_eliminated_by_dirichlet": True,
    }


def _compute_wigner_crossing_obstruction() -> dict[str, Any]:
    """Compute exact 2+1D Wigner crossing angle and u-cut partial-wave kernels K_ell for J=0,1,2."""
    mp.mp.dps = 80
    qmax = 1 / mp.sqrt(2)

    # 1. Exact Wigner angle verification at s=1, Y0=65, m=pi/65
    m_65 = mp.pi / mp.mpf(65)
    u_val = mp.mpf(1)
    Eu = mp.sqrt(u_val) / 2
    Pu = mp.sqrt(u_val / 4 - m_65 * m_65)
    angle_profile = []
    for q_f in (0.01, 0.05, 0.096664, 0.15, 0.25, 0.5, 0.707106):
        q = mp.mpf(str(q_f))
        cos_th = 1 - q * q / (2 * Pu * Pu)
        sin_th = mp.sqrt(1 - cos_th * cos_th)
        denom = mp.sqrt(1 + q * q / (4 * m_65 * m_65))
        c1 = (q * Eu) / (2 * m_65 * Pu * denom)
        s1 = (-Pu * sin_th) / (q * denom)
        a1 = mp.atan2(s1, c1)
        phi_same = -4 * a1
        angle_profile.append(
            {
                "q_over_Lambda": float(q),
                "q_over_2m": float(q / (2 * m_65)),
                "alpha1_rad": float(a1),
                "Phi_same_rad": float(phi_same),
                "cos_1_Phi_photon": float(mp.cos(phi_same)),
                "cos_2_Phi_graviton": float(mp.cos(2 * phi_same)),
            }
        )

    # 2. High-accuracy Gauss-Legendre partial-wave integrals K_ell^{(++)} and K_ell^{(+-)}
    # across (Y0*Lambda, u_par/Lambda^2) for J = 0, 1, 2
    pts, wts = np.polynomial.legendre.leggauss(512)
    u_nodes = 0.5 * (pts + 1.0)
    u_wts = 0.5 * wts

    kernel_scans = []
    for Y0_val in (65.0, 375.0):
        m = math.pi / Y0_val
        qmax_f = 1.0 / math.sqrt(2.0)
        for u_par in (1.0, 2.0, 10.0):
            E_u = math.sqrt(u_par) / 2.0
            P_u = math.sqrt(u_par / 4.0 - m * m)
            th_max = math.acos(1.0 - qmax_f * qmax_f / (2.0 * P_u * P_u))
            # Quadratic clustering near theta=0 to resolve q ~ 2m = 2*pi/Y0 accurately!
            ths = th_max * (u_nodes ** 2)
            dths = 2.0 * th_max * u_nodes * u_wts
            qs = 2.0 * P_u * np.sin(0.5 * ths)
            denom_q = np.sqrt(1.0 + (qs ** 2) / (4.0 * m * m))
            c1_arr = (qs * E_u) / (2.0 * m * P_u * denom_q)
            s1_arr = -np.cos(0.5 * ths) / denom_q
            a1_arr = np.arctan2(s1_arr, c1_arr)
            phi_arr = -4.0 * a1_arr
            base_w = ((1.0 - qs / qmax_f) ** 3) / (
                math.sqrt(u_par) * (u_par - qs ** 2) * (u_par - 4.0 * m * m)
            )

            spin_results = {}
            for J, sname in ((0, "scalar_J0"), (1, "photon_J1"), (2, "graviton_J2")):
                cos_jphi = np.cos(J * phi_arr)
                avg_fac = 0.5 * (1.0 + cos_jphi)
                K_opp = []
                K_same = []
                K_avg = []
                for ell in range(0, 61):
                    c_ell = np.cos(ell * ths)
                    K_opp.append(float(np.sum(base_w * c_ell * dths)))
                    K_same.append(float(np.sum(base_w * cos_jphi * c_ell * dths)))
                    K_avg.append(float(np.sum(base_w * avg_fac * c_ell * dths)))
                min_opp_ell = int(np.argmin(K_opp))
                min_same_ell = int(np.argmin(K_same))
                min_avg_ell = int(np.argmin(K_avg))
                spin_results[sname] = {
                    "K0_opp_s_cut": K_opp[0],
                    "min_K_opp": K_opp[min_opp_ell],
                    "min_K_opp_ell": min_opp_ell,
                    "K0_same_crossed_u_cut": K_same[0],
                    "min_K_same_crossed_u_cut": K_same[min_same_ell],
                    "min_K_same_ell": min_same_ell,
                    "crossed_u_cut_strictly_negative": bool(K_same[min_same_ell] < -1e-6),
                    "K0_unpolarized_avg": K_avg[0],
                    "min_K_unpolarized_avg": K_avg[min_avg_ell],
                    "min_K_avg_ell": min_avg_ell,
                    "unpolarized_avg_strictly_negative": bool(K_avg[min_avg_ell] < -1e-6),
                    "K_same_ell_0_to_20": K_same[:21],
                }
            kernel_scans.append(
                {
                    "Y0_Lambda": Y0_val,
                    "u_par_over_Lambda2": u_par,
                    "q_flip_approx_2m": 2.0 * m,
                    "spins": spin_results,
                }
            )

    # Check exact sign-flip criterion:
    # At s=1, Y0=65, photon J=1 and graviton J=2 both strictly negative on crossed u-cut
    s1_65 = kernel_scans[0]["spins"]
    photon_neg = s1_65["photon_J1"]["crossed_u_cut_strictly_negative"]
    graviton_neg = (
        s1_65["graviton_J2"]["crossed_u_cut_strictly_negative"]
        and s1_65["graviton_J2"]["unpolarized_avg_strictly_negative"]
    )
    scalar_pos = s1_65["scalar_J0"]["min_K_same_crossed_u_cut"] > 0.0

    return {
        "angle_sweep_Y0_65_u_1": angle_profile,
        "partial_wave_kernel_scans": kernel_scans,
        "scalar_J0_psd_all_ell": scalar_pos,
        "photon_J1_crossed_cut_negative_obstruction": photon_neg,
        "graviton_J2_crossed_cut_and_avg_negative_obstruction": graviton_neg,
    }


def _unitary_resonance_and_eft_mixing_audit() -> dict[str, Any]:
    """Explicit unitary scalar (phi F^2) & pseudoscalar (a F tilde F) residue sign test
    plus DD-strip helicity entanglement for F^4, WFF, R^3, R^4."""
    m = math.pi / 65.0
    s = 1.0
    E = math.sqrt(s) / 2.0
    P = math.sqrt(s / 4.0 - m * m)
    pts, wts = np.polynomial.legendre.leggauss(16)
    th_y = 0.5 * math.pi * (pts + 1.0)
    w_y = 0.5 * wts

    resonance_rows = []
    for q in (0.05, 0.2, 0.5, 1.0 / math.sqrt(2.0)):
        t = -q * q
        cos_th = 1.0 + t / (2.0 * P * P)
        sin_th = math.sqrt(1.0 - cos_th * cos_th)
        p1 = np.array([E, P, 0.0])
        p2 = np.array([E, -P, 0.0])
        p3 = np.array([-E, -P * cos_th, -P * sin_th])
        p4 = np.array([-E, P * cos_th, P * sin_th])
        Pt = p1 + p3

        V1, W1, ep1, em1 = _crossing_pols_4d(p1, Pt, m)
        V2, W2, ep2, em2 = _crossing_pols_4d(p2, -Pt, m)
        V3, W3, ep3, em3 = _crossing_pols_4d(p3, Pt, m)
        V4, W4, ep4, em4 = _crossing_pols_4d(p4, -Pt, m)

        row: dict[str, Any] = {"q_over_Lambda": q, "bases": {}}
        for bname, (e1, e2, e3, e4) in (
            ("linear_VV", (V1, V2, V3, V4)),
            ("linear_WW", (W1, W2, -W3, -W4)),
            ("circular_opp_pm", (ep1, em2, ep3, em4)),
            ("circular_same_pp", (ep1, ep2, ep3, ep4)),
        ):
            M12_s = sum(
                wy * math.sin(ty) * _contract_F(_F_standing(p1, e1, m, math.sin(ty), math.cos(ty)),
                                                _F_standing(p2, e2, m, math.sin(ty), math.cos(ty)))
                for ty, wy in zip(th_y, w_y)
            )
            M34_s = sum(
                wy * math.sin(ty) * _contract_F(_F_standing(p3, e3, m, math.sin(ty), math.cos(ty)),
                                                _F_standing(p4, e4, m, math.sin(ty), math.cos(ty)))
                for ty, wy in zip(th_y, w_y)
            )
            M12_a = sum(
                wy * math.sin(2.0 * ty) * _contract_F(_F_standing(p1, e1, m, math.sin(ty), math.cos(ty)),
                                                      _dual_F(_F_standing(p2, e2, m, math.sin(ty), math.cos(ty))))
                for ty, wy in zip(th_y, w_y)
            )
            M34_a = sum(
                wy * math.sin(2.0 * ty) * _contract_F(_F_standing(p3, e3, m, math.sin(ty), math.cos(ty)),
                                                      _dual_F(_F_standing(p4, e4, m, math.sin(ty), math.cos(ty))))
                for ty, wy in zip(th_y, w_y)
            )
            res_s = M12_s * M34_s
            res_a = M12_a * M34_a
            row["bases"][bname] = {
                "scalar_phi_F2_res_real": float(np.real(res_s)),
                "scalar_phi_F2_res_imag": float(np.imag(res_s)),
                "pseudo_a_FFtilde_res_real": float(np.real(res_a)),
                "pseudo_a_FFtilde_res_imag": float(np.imag(res_a)),
            }
        resonance_rows.append(row)

    # Check exact linear-basis pseudoscalar sign flip and circular-basis crossed sign flip
    lin_vv_pseudo_neg = resonance_rows[0]["bases"]["linear_VV"]["pseudo_a_FFtilde_res_real"] < -0.01
    lin_ww_pseudo_neg = resonance_rows[0]["bases"]["linear_WW"]["pseudo_a_FFtilde_res_real"] < -0.01
    circ_pp_scalar_neg = resonance_rows[0]["bases"]["circular_same_pp"]["scalar_phi_F2_res_real"] < -1e-3
    circ_pp_pseudo_neg = resonance_rows[0]["bases"]["circular_same_pp"]["pseudo_a_FFtilde_res_real"] < -1e-2

    # Compute exact DD-strip F^4 contact overlap ratio between (F^2)^2 and (F tilde F)^2
    # on a single n=1 wall-spin mode (showing exact 4D helicity entanglement:
    # in flat space, (++ -> ++) sees ONLY (alpha_1 + alpha_2) = g_2/8 while (++ -> --) sees (alpha_1 - alpha_2) = f_2/8;
    # on DD standing waves, fixed wall-spin (+1,-1 -> +1,-1) mixes BOTH operators!)
    q_ref = 0.5
    t_ref = -q_ref * q_ref
    cos_th = 1.0 + t_ref / (2.0 * P * P)
    sin_th = math.sqrt(1.0 - cos_th * cos_th)
    p1 = np.array([E, P, 0.0])
    p2 = np.array([E, -P, 0.0])
    p3 = np.array([-E, -P * cos_th, -P * sin_th])
    p4 = np.array([-E, P * cos_th, P * sin_th])
    _, _, ep1, em1 = _wall_tangent_pols_4d(p1, m)
    _, _, ep2, em2 = _wall_tangent_pols_4d(p2, m)
    _, _, ep3, em3 = _wall_tangent_pols_4d(-p3, m)
    _, _, ep4, em4 = _wall_tangent_pols_4d(-p4, m)
    pol_m = {1: {1: ep1, -1: em1}, 2: {1: ep2, -1: em2}, 3: {1: np.conj(ep3), -1: np.conj(em3)}, 4: {1: np.conj(ep4), -1: np.conj(em4)}}
    p3s = {1: p1, 2: p2, 3: p3, 4: p4}
    eft_channels = {}
    for cname, (s1, s2, s3, s4) in (
        ("wall_spin_opp_pm_to_pm", (1, -1, 1, -1)),
        ("wall_spin_same_pp_to_pp", (1, 1, 1, 1)),
        ("wall_spin_flip_pp_to_mm", (1, 1, -1, -1)),
    ):
        mc1 = 0j
        mc2 = 0j
        for ty, wy in zip(th_y, w_y):
            sv, cv = math.sin(ty), math.cos(ty)
            Fs = [_F_standing(p3s[i], pol_m[i][si], m, sv, cv) for i, si in zip((1, 2, 3, 4), (s1, s2, s3, s4))]
            Fts = [_dual_F(F) for F in Fs]
            mc1 += wy * (
                _contract_F(Fs[0], Fs[1]) * _contract_F(Fs[2], Fs[3])
                + _contract_F(Fs[0], Fs[2]) * _contract_F(Fs[1], Fs[3])
                + _contract_F(Fs[0], Fs[3]) * _contract_F(Fs[1], Fs[2])
            )
            mc2 += wy * (
                _contract_F(Fs[0], Fts[1]) * _contract_F(Fs[2], Fts[3])
                + _contract_F(Fs[0], Fts[2]) * _contract_F(Fs[1], Fts[3])
                + _contract_F(Fs[0], Fts[3]) * _contract_F(Fs[1], Fts[2])
            )
        eft_channels[cname] = {
            "M_F2_sq_real": float(np.real(mc1)),
            "M_F2_sq_imag": float(np.imag(mc1)),
            "M_FFtilde_sq_real": float(np.real(mc2)),
            "M_FFtilde_sq_imag": float(np.imag(mc2)),
            "nonzero_mixing_ratio_FFtilde_over_F2": float(abs(mc2) / abs(mc1)) if abs(mc1) > 1e-12 else 0.0,
        }

    return {
        "unitary_resonance_crossing_test": resonance_rows,
        "linear_VV_pseudoscalar_negative_proved": lin_vv_pseudo_neg,
        "linear_WW_pseudoscalar_negative_proved": lin_ww_pseudo_neg,
        "circular_pp_scalar_negative_proved": circ_pp_scalar_neg,
        "circular_pp_pseudoscalar_negative_proved": circ_pp_pseudo_neg,
        "dd_strip_F4_helicity_entanglement": eft_channels,
        "wff_and_r3_entanglement_note": (
            "Because each DD standing wave mixes (+k, +h) and (-k, -h) with equal amplitude, "
            "helicity-flipping 3-point vertices WFF (beta) and R^3 (alpha_3) mix directly into "
            "the elastic wall-spin channels alongside helicity-conserving F^4 and R^4 contact terms."
        ),
    }


def _wgc_and_w35c2_comparison() -> dict[str, Any]:
    """Compare DD-strip matching offsets against W35-C2 c_Weyl = 73/30, Charles (1906.07734)
    c_EM = 137/60 WGC 1-loop running, and Wave 25 A1c pure-g2 slope 3243/125."""
    mp.mp.dps = 80
    # Exact rational 1-loop Weyl-squared coefficients:
    c_EM = Fraction(137, 60)          # Charles 1906.07734 Eq. (11) & 2109.13937
    a_EM = Fraction(53, 45)           # Charles 1906.07734 Eq. (11)
    c_Weyl_SM48 = Fraction(73, 30)    # W35-C2: 4*(1/120) + 48*(1/40) + 12*(1/10) = 292/120 = 73/30
    a_Euler_SM48 = Fraction(253, 90)  # W35-C2: 4*(1/360) + 48*(11/720) + 12*(31/180) = 253/90
    c_photon = Fraction(1, 10)
    c_EM_plus_SM48 = c_EM + (c_Weyl_SM48 - c_photon)  # 137/60 + (73/30 - 1/10) = 277/60
    assert c_EM_plus_SM48 == Fraction(277, 60)

    # Wave 25 A1c pure-g2 slope: 3243/125 in M_P^{-2} units
    a1c_slope = Fraction(3243, 125)
    # W35-C2 Stelle spin-2 ghost breach threshold: (M/M_2)^2 > 3243/250
    stelle_breach_sq = Fraction(3243, 250)
    stelle_breach_ratio = float(mp.sqrt(mp.mpf(3243) / 250))

    # Running interval ln(Lambda / mu_WGC) required for 1-loop EM running Delta g_2(mu) = (c_EM / (2 pi^2 M_P^4)) ln(Lambda/mu)
    # to overcome a hypothetical finite negative matching offset -C_DD / (Lambda^2 M_P^2):
    #   ln(Lambda / mu_WGC) = (2 pi^2 C_DD / c_EM) * (M_P / Lambda)^2
    # Test C_DD in Mp^{-2} units:
    #   (i)  Dong nominal scalar analog: 1138.6078 / (8 pi) = 45.303766 M_P^{-2} Lambda^2
    #   (ii) Strictly stable n=1 (Y0*Lambda=375) scalar analog: 11797.791 / (8 pi) = 469.41917 M_P^{-2} Lambda^2
    M_P_GeV = mp.mpf("2.43536e18")
    C_DD_nom = mp.mpf("45.303766")
    C_DD_n1 = mp.mpf("469.41917")
    c_EM_mp = mp.mpf(c_EM.numerator) / c_EM.denominator
    c_SM_mp = mp.mpf(c_EM_plus_SM48.numerator) / c_EM_plus_SM48.denominator

    scales = [
        ("m_e_511keV", mp.mpf("0.00051099895")),
        ("LHC_14TeV", mp.mpf("1.4e4")),
        ("W34C_SMG_3.29e15GeV", mp.mpf("3.29e15")),
        ("M_P_reduced", M_P_GeV),
    ]
    wgc_crossover_table = []
    for sname, lam in scales:
        ratio_sq = (M_P_GeV / lam) ** 2
        ln_nom_EM = (2 * mp.pi ** 2 * C_DD_nom / c_EM_mp) * ratio_sq
        ln_n1_EM = (2 * mp.pi ** 2 * C_DD_n1 / c_EM_mp) * ratio_sq
        ln_nom_SM = (2 * mp.pi ** 2 * C_DD_nom / c_SM_mp) * ratio_sq
        # Also evaluate W35-C2 1-loop Weyl-squared alpha_C(m_Z) = (73/(480 pi^2)) ln(lam / m_Z) if lam > m_Z
        m_Z = mp.mpf("91.1876")
        alpha_C_mZ = (
            float((mp.mpf(73) / (480 * mp.pi ** 2)) * mp.log(lam / m_Z)) if lam > m_Z else 0.0
        )
        M2_over_MP = float(1 / mp.sqrt(4 * mp.mpf(alpha_C_mZ))) if alpha_C_mZ > 0 else None
        wgc_crossover_table.append(
            {
                "cutoff_label": sname,
                "Lambda_GeV": float(lam),
                "MP_over_Lambda_sq": float(ratio_sq),
                "ln_Lambda_over_muWGC_EM_nominal_4p53": float(ln_nom_EM),
                "ln_Lambda_over_muWGC_EM_stable_n1_46p94": float(ln_n1_EM),
                "ln_Lambda_over_muWGC_EM_plus_SM48_nominal": float(ln_nom_SM),
                "w35c2_alpha_C_at_mZ": alpha_C_mZ,
                "w35c2_stelle_M2_over_MP": M2_over_MP,
            }
        )

    return {
        "c_EM_exact": str(c_EM),
        "a_EM_exact": str(a_EM),
        "c_Weyl_SM48_exact": str(c_Weyl_SM48),
        "a_Euler_SM48_exact": str(a_Euler_SM48),
        "c_EM_plus_SM48_exact": str(c_EM_plus_SM48),
        "a1c_pure_g2_slope_exact": str(a1c_slope),
        "w35c2_stelle_breach_ratio_sq_exact": str(stelle_breach_sq),
        "w35c2_stelle_breach_ratio_M_over_M2": stelle_breach_ratio,
        "wgc_running_crossover_table": wgc_crossover_table,
        "key_finding": (
            "Even if a finite DD-strip matching offset -C_DD/(Lambda^2 M_P^2) replaced A1c's "
            "IR logarithm, overcoming it via pure 1-loop EM running (c_EM = 137/60) or SM+EM "
            "running (c_EM+SM = 277/60) requires ln(Lambda/mu_WGC) ~ O(10^2 - 10^3) * (M_P/Lambda)^2, "
            "which is trans-cosmological for any sub-Planckian EFT cutoff Lambda << M_P and still "
            "triggers W35-C2's Stelle/complex spin-2 pole at M_2 ~ 0.65-0.72 M_P."
        ),
    }


def run_pillar2() -> dict[str, Any]:
    """Run all Pillar 2 spinning DD-strip computations."""
    helicity_flip = _verify_dirichlet_helicity_flip()
    wigner_obstr = _compute_wigner_crossing_obstruction()
    resonance_audit = _unitary_resonance_and_eft_mixing_audit()
    wgc_w35c2 = _wgc_and_w35c2_comparison()

    spinning_obstructed = bool(
        helicity_flip["photon_exact_helicity_flip_verified"]
        and helicity_flip["graviton_exact_helicity_flip_verified"]
        and wigner_obstr["photon_J1_crossed_cut_negative_obstruction"]
        and wigner_obstr["graviton_J2_crossed_cut_and_avg_negative_obstruction"]
        and resonance_audit["linear_VV_pseudoscalar_negative_proved"]
        and resonance_audit["circular_pp_pseudoscalar_negative_proved"]
    )

    return {
        "pillar": "P2_spinning_dd_strip_extension_and_l1_open_03_test",
        "dirichlet_helicity_flip_verification": helicity_flip,
        "wigner_crossing_obstruction": wigner_obstr,
        "unitary_resonance_and_eft_entanglement": resonance_audit,
        "wgc_and_w35c2_comparison": wgc_w35c2,
        "l1_open_03_assumption_audit": {
            "breaks_4d_iso13_translation_invariance": True,
            "eliminates_flat_space_normal_polarization_n_mu": True,
            "even_mode_radion_zero_mode_couples_to_T_yy": True,
            "t_yy_nonzero_for_n_ge_1_standing_waves": True,
            "closes_flat_space_l1_open_03": False,
        },
        "summary_flags": {
            "p2_spinning_crossing_gram_psd_closed": False,
            "p2_spinning_boundary_or_crossing_obstructed": spinning_obstructed,
        },
    }


def main() -> None:
    track_dir = pathlib.Path(__file__).resolve().parent
    out_dir = track_dir / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    res = run_pillar2()
    out_path = out_dir / "pillar2_spinning_dd_extension.json"
    out_path.write_text(_strict_dumps(res), encoding="utf-8")
    print(f"Wrote {out_path}")
    s1 = res["wigner_crossing_obstruction"]["partial_wave_kernel_scans"][0]["spins"]
    print("Photon J=1 min K_same (u-cut):", f"{s1['photon_J1']['min_K_same_crossed_u_cut']:.6e} at ell={s1['photon_J1']['min_K_same_ell']}")
    print("Graviton J=2 min K_same (u-cut):", f"{s1['graviton_J2']['min_K_same_crossed_u_cut']:.6e} at ell={s1['graviton_J2']['min_K_same_ell']}")
    print("Graviton J=2 min K_avg (u-cut):", f"{s1['graviton_J2']['min_K_unpolarized_avg']:.6e} at ell={s1['graviton_J2']['min_K_avg_ell']}")
    print("Summary flags:", res["summary_flags"])


if __name__ == "__main__":
    main()
