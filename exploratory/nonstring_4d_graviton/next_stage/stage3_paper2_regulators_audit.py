#!/usr/bin/env python3
"""Stage 3: Direct Physical Audit of Paper II UV Regulators (Moyal vs. Route C Band-Limited Gaunt).

Strictly read-only against paper2/ (imports paper2/verification/bondi_sachs_4pt_scattering.py
without modifying any file inside paper1/ or paper2/).

Experiments:
  - Unit Tests (--smoke):
      1) Exact KLT Einstein reproduction (mmpp < 1e-11, pppp < 1e-12).
      2) Moyal parity-symmetrized theta=0.05 reproduction (rotation spread ~7.17e-3, ratio ~0.677).
      3) Exact GR eikonal phase shift delta_GR(s, b) vs analytic s/(16*pi)*K_0(q_ir*b) & exact truncated 1D Bessel (< 1e-4).
  - Exp 3A: Moyal (sym & 1-sided) vs Route C Hard Band-Limited Gaunt vs Route C Smooth Super-Gaussian
            on Bondi-Sachs 4-graviton scattering (helicity ratios, foliation invariance, channel breakdown).
  - Exp 3B: Macroscopic causality via 2D impact-parameter eikonal phase & 2x2 polarization Shapiro
            time delay delta_+(b), delta_-(b) at aligned (alpha=0) and tilted (alpha=pi/6, pi/4, pi/3)
            foliation orientations across b in [0.2, 20.0].
  - Exp 3C: Partial-wave unitarity growth |a_J(s)| (s-channel P_J and t-channel d^J_{4,4}) across
            E/M_UV in [0.1, 2.5] for GR, Moyal, Route C Hard, and Route C Smooth.
  - Exp 3D: 1-Loop UV divergence & UV/IR mixing audit comparing Continuum GR, Moyal (planar vs
            non-planar UV/IR mixing), Route C transverse-only band-limit (diverges in Lambda_parallel),
            and combined Route C + causal-diamond occupation budget omega <= B.

Outputs:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/nonstring-4d-graviton-stage1-stage3-2026-11-29/stage3_paper2_regulators_results.json
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.special import eval_jacobi, eval_legendre, j0, jv, k0, roots_legendre

THIS_DIR = Path(__file__).resolve().parent
REPO_ROOT = THIS_DIR.parent.parent.parent
PAPER2_VER = REPO_ROOT / "paper2" / "verification"
if str(PAPER2_VER) not in sys.path:
    sys.path.insert(0, str(PAPER2_VER))

import bondi_sachs_4pt_scattering as bs4  # noqa: E402

ART_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/nonstring-4d-graviton-stage1-stage3-2026-11-29"
)
OUT_JSON = ART_DIR / "stage3_paper2_regulators_results.json"


# ---------------------------------------------------------------------------
# 1. Regulator Phase Functions & Little-Group-Covariant Kinematics Helpers
# ---------------------------------------------------------------------------


def _wedge_xy(ka: np.ndarray, kb: np.ndarray) -> float:
    return float(np.real(ka[2] * kb[3] - ka[3] * kb[2]))


def _kperp_norm(k: np.ndarray) -> float:
    return float(math.hypot(float(np.real(k[2])), float(np.real(k[3]))))


def make_moyal_sym_phases(theta: float) -> Tuple[Callable, Callable]:
    def p3(ka, kb, kc):
        return math.cos(0.5 * theta * _wedge_xy(ka, kb))

    def p4(ka, kb, kc, kd):
        return math.cos(0.5 * theta * (_wedge_xy(ka, kb) + _wedge_xy(kc, kd)))

    return p3, p4


def make_moyal_onesided_phases(theta: float) -> Tuple[Callable, Callable]:
    def p3(ka, kb, kc):
        return complex(np.exp(0.5j * theta * _wedge_xy(ka, kb)))

    def p4(ka, kb, kc, kd):
        return complex(np.exp(0.5j * theta * (_wedge_xy(ka, kb) + _wedge_xy(kc, kd))))

    return p3, p4


def make_gaunt_hard_phases(lam_perp: float) -> Tuple[Callable, Callable]:
    """Route C hard band-limited commutative product P_Lambda(f * g) on transverse k_perp."""
    def W(k: np.ndarray) -> float:
        return 1.0 if _kperp_norm(k) <= lam_perp + 1e-12 else 0.0

    def p3(ka, kb, kc):
        return W(ka) * W(kb) * W(kc)

    def p4(ka, kb, kc, kd):
        w_ext = W(ka) * W(kb) * W(kc) * W(kd)
        if w_ext == 0.0:
            return 0.0
        # Binary-projected quartic P_Lam(P_Lam(f1 f2) P_Lam(f3 f4)) symmetrized over 3 pairings
        return w_ext * (W(ka + kb) + W(ka + kc) + W(ka + kd)) / 3.0

    return p3, p4


def make_gaunt_smooth_phases(lam_perp: float, power: int = 2) -> Tuple[Callable, Callable]:
    """Route C smooth super-Gaussian band-limiter exp(-(|k_perp|/Lambda)^(2*power))."""
    def W(k: np.ndarray) -> float:
        r = _kperp_norm(k) / lam_perp
        return math.exp(-(r ** (2 * power)))

    def p3(ka, kb, kc):
        return W(ka) * W(kb) * W(kc)

    def p4(ka, kb, kc, kd):
        w_ext = W(ka) * W(kb) * W(kc) * W(kd)
        return w_ext * (W(ka + kb) + W(ka + kc) + W(ka + kd)) / 3.0

    return p3, p4


def make_tilted_4pt_kinematics(E: float, theta: float, phi: float, tilt_alpha: float) -> List[np.ndarray]:
    """All-outgoing 4D massless momenta in CM frame tilted by angle tilt_alpha in the (x,z) plane.

    When tilt_alpha = 0, incoming beam lies along +-z (p_1,perp = p_2,perp = 0).
    When tilt_alpha != 0, incoming beam has nonzero transverse component in the Bondi-Sachs (x,y) plane.
    """
    n_hat = np.array([math.sin(tilt_alpha), 0.0, math.cos(tilt_alpha)], dtype=float)
    e1 = np.array([math.cos(tilt_alpha), 0.0, -math.sin(tilt_alpha)], dtype=float)
    e2 = np.array([0.0, 1.0, 0.0], dtype=float)

    ct, st = math.cos(theta), math.sin(theta)
    cp, sp_ = math.cos(phi), math.sin(phi)
    dir_out = ct * n_hat + st * (cp * e1 + sp_ * e2)

    p1 = np.array([-E, -E * n_hat[0], -E * n_hat[1], -E * n_hat[2]], dtype=complex)
    p2 = np.array([-E, +E * n_hat[0], +E * n_hat[1], +E * n_hat[2]], dtype=complex)
    p3 = np.array([+E, +E * dir_out[0], +E * dir_out[1], +E * dir_out[2]], dtype=complex)
    p4 = np.array([+E, -E * dir_out[0], -E * dir_out[1], -E * dir_out[2]], dtype=complex)
    return [p1, p2, p3, p4]


def _little_group_phase_mmpp(p4: List[np.ndarray]) -> complex:
    m_klt = bs4.klt_einstein_m4_mhv(p4, (0, 1))
    return m_klt / max(abs(m_klt), 1e-30)


def _little_group_phase_pppp(p4: List[np.ndarray]) -> complex:
    ls, lts = zip(*(bs4.spinor_helicity(p) for p in p4))
    phi_p = (bs4.sq_br(lts[0], lts[1]) * bs4.sq_br(lts[2], lts[3])) / (
        bs4.ang_br(ls[0], ls[1]) * bs4.ang_br(ls[2], ls[3])
    )
    ph = phi_p ** 2
    return ph / max(abs(ph), 1e-30)


def _eval_compact_k_set(
    compiler: bs4.PolynomialVertexCompiler,
    K_set: List[Dict[str, Any]],
    p3: Optional[Callable],
    p4: Optional[Callable],
    E_scale: float = 1.0,
) -> Dict[str, Any]:
    """Evaluate paper2's exact compact kinematic set K (rescaled by E_scale) across helicities + foliation."""
    E_ref = E_scale
    errs_mmpp, errs_pppp, errs_mppp = [], [], []
    frac_spin2, frac_bare4, frac_prop1 = [], [], []

    for cfg in K_set:
        p_vec = bs4.make_cm_4pt_kinematics(cfg["E"] * E_scale, cfg["theta"], cfg["phi"], cfg["euler"])
        r_mmpp = bs4.compute_m4_bondi_sachs(compiler, p_vec, (-2, -2, +2, +2), phase_fn_3=p3, phase_fn_4=p4)
        klt = bs4.klt_einstein_m4_mhv(p_vec, (0, 1))
        den = max(abs(klt), E_ref ** 2)
        e_mmpp = min(abs(r_mmpp["total"] - klt), abs(r_mmpp["total"] + klt)) / den
        errs_mmpp.append(float(e_mmpp))

        tot_abs = max(abs(r_mmpp["total"]), 1e-30)
        frac_spin2.append(float(abs(r_mmpp["spin2_exchange"]) / tot_abs))
        frac_bare4.append(float(abs(r_mmpp["bare_quartic"]) / tot_abs))
        frac_prop1.append(float(abs(r_mmpp["prop1_constraint"]) / tot_abs))

        r_pppp = bs4.compute_m4_bondi_sachs(compiler, p_vec, (+2, +2, +2, +2), phase_fn_3=p3, phase_fn_4=p4)
        r_mppp = bs4.compute_m4_bondi_sachs(compiler, p_vec, (-2, +2, +2, +2), phase_fn_3=p3, phase_fn_4=p4)
        errs_pppp.append(float(abs(r_pppp["total"]) / (E_ref ** 2)))
        errs_mppp.append(float(abs(r_mppp["total"]) / (E_ref ** 2)))

    eps_mmpp = float(max(errs_mmpp))
    eps_pppp = float(max(errs_pppp))
    eps_mppp = float(max(errs_mppp))
    ratio = float(eps_pppp / eps_mmpp) if eps_mmpp > 1e-12 else 0.0

    # 8-frame SO(3) foliation spread at (E=1.5*E_scale, theta=1.1, phi=0.4)
    rng = np.random.default_rng(77)
    orientations = [tuple(rng.uniform(-math.pi, math.pi, size=3)) for _ in range(8)]
    fol_vals = []
    for eu in orientations:
        p_r = bs4.make_cm_4pt_kinematics(1.5 * E_scale, 1.1, 0.4, eu)
        rm = bs4.compute_m4_bondi_sachs(compiler, p_r, (-2, -2, +2, +2), phase_fn_3=p3, phase_fn_4=p4)
        fol_vals.append(float(abs(rm["total"])))
    mean_fol = float(np.mean(fol_vals))
    fol_spread = float((max(fol_vals) - min(fol_vals)) / mean_fol) if mean_fol > 1e-30 else None

    return {
        "eps_mmpp": eps_mmpp,
        "eps_pppp": eps_pppp,
        "eps_mppp": eps_mppp,
        "ratio_pppp_over_mmpp": ratio,
        "exceeds_local_half_cone": bool(ratio > 0.50),
        "foliation_rotation_spread": fol_spread,
        "mean_spin2_frac": float(np.mean(frac_spin2)),
        "mean_bare4_frac": float(np.mean(frac_bare4)),
        "mean_prop1_frac": float(np.mean(frac_prop1)),
    }


def _load_paper2_k_set() -> List[Dict[str, Any]]:
    rng = np.random.default_rng(137)
    K_set = []
    for idx in range(12):
        K_set.append({
            "id": idx,
            "E": float(rng.uniform(0.8, 2.5)),
            "theta": float(rng.uniform(0.45, math.pi - 0.45)),
            "phi": float(rng.uniform(0.0, 2.0 * math.pi)),
            "euler": tuple(float(x) for x in rng.uniform(-math.pi, math.pi, size=3)),
        })
    return K_set


# ---------------------------------------------------------------------------
# 2. Exp 3B: Macroscopic Eikonal Phase & 2x2 Polarization Shapiro Time Delay
# ---------------------------------------------------------------------------


def eval_m4_bs_robust(
    compiler: bs4.PolynomialVertexCompiler,
    p_cart_list: List[np.ndarray],
    hels: Tuple[int, int, int, int],
    phase_fn_3: Optional[Callable] = None,
    phase_fn_4: Optional[Callable] = None,
) -> complex:
    """Evaluate exact 4-graviton Bondi-Sachs tree amplitude M_4^{BS} across all phase space.

    Uses full 6x6 propagator M_P^{-1} directly (with 35-digit mpmath fallback when
    t/u-channel P_v is small) so elastic CM forward/azimuthal Bondi ray limits never trip
    float64 Schur-inversion assertions in read-only paper2 code.
    """
    F0 = compiler.F0
    ks = [bs4.minkowski_to_bs(p, F0) for p in p_cart_list]
    E_ext = []
    for k, p, h in zip(ks, p_cart_list, hels):
        M = compiler.eval_M2(k)
        C1 = -np.linalg.solve(M[2:, 2:], M[2:, :2])
        pol2, _ = bs4.helicity_polarization_2d(p, h)
        E_ext.append(np.concatenate([pol2, C1 @ pol2]))

    v4_bare = compiler.eval_V4_contracted(
        ks[0], ks[1], ks[2], ks[3],
        E_ext[0], E_ext[1], E_ext[2], E_ext[3],
        phase_fn=phase_fn_4,
    )
    amp_total = 1j * v4_bare
    for (i, j), (m, n) in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
        P = ks[i] + ks[j]
        V3_L = compiler.eval_V3(ks[i], ks[j], -P, phase_fn=phase_fn_3)
        V3_R = compiler.eval_V3(P, ks[m], ks[n], phase_fn=phase_fn_3)
        J_L = np.einsum("abc,a,b->c", V3_L, E_ext[i], E_ext[j])
        J_R = np.einsum("abc,b,c->a", V3_R, E_ext[m], E_ext[n])
        M_P = compiler.eval_M2(P)
        if np.linalg.cond(M_P) < 1e10:
            x = np.linalg.solve(M_P, J_L)
            amp_total += -1j * complex(J_R @ x)
        else:
            import mpmath as mp
            mp.mp.dps = 35
            M_mp = mp.matrix([[mp.mpc(M_P[a, b].real, M_P[a, b].imag) for b in range(6)] for a in range(6)])
            JL_mp = mp.matrix([mp.mpc(J_L[a].real, J_L[a].imag) for a in range(6)])
            x_mp = mp.lu_solve(M_mp, JL_mp)
            val = sum(mp.mpc(J_R[a].real, J_R[a].imag) * x_mp[a] for a in range(6))
            amp_total += -1j * complex(float(mp.re(val)), float(mp.im(val)))
    return amp_total


def compute_eikonal_profile(
    compiler: bs4.PolynomialVertexCompiler,
    p3: Optional[Callable],
    p4: Optional[Callable],
    E_beam: float = 4.0,
    tilt_alpha: float = 0.0,
    q_ir: float = 0.05,
    q_max: float = 3.5,
    n_q: int = 44,
    n_phi: int = 24,
    b_vals: Optional[Sequence[float]] = None,
) -> Dict[str, Any]:
    """Compute 2D Fourier transform of IR-regulated M_{--++}(s, q) and M_{++++}(s, q) to impact-parameter b."""
    if b_vals is None:
        b_vals = [0.2, 0.4, 0.7, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 7.0, 10.0, 14.0, 20.0]
    s = 4.0 * (E_beam ** 2)

    # Composite log-linear radial quadrature over q in [0, q_max] so 1/(q^2 + q_ir^2) and high-b J0(q*b) both resolve cleanly
    edges = [0.0, q_ir, 3.0 * q_ir, 0.4, 1.2, q_max]
    base_pts = [8, 8, 10, 14, 24]
    scale_n = max(1.0, float(n_q) / 64.0)
    pts_per = [max(4, int(round(p * scale_n))) for p in base_pts]
    q_list, wq_list = [], []
    for ae, be, ne in zip(edges[:-1], edges[1:], pts_per):
        xq, wq = roots_legendre(ne)
        q_list.append(0.5 * (be - ae) * xq + 0.5 * (be + ae))
        wq_list.append(0.5 * (be - ae) * wq)
    qs = np.concatenate(q_list)
    wqs = np.concatenate(wq_list)
    # Use shifted periodic midpoint grid so phi never lands on 0 or pi (where tilted out-states hit the Bondi k_v=0 ray)
    dphi = 2.0 * math.pi / n_phi
    phis = (np.arange(n_phi, dtype=float) + 0.5) * dphi

    # Evaluate little-group-stripped IR-regulated amplitudes M_hat(q, phi)
    m_mmpp_q = np.zeros((len(qs), len(phis)), dtype=complex)
    m_pppp_q = np.zeros((len(qs), len(phis)), dtype=complex)
    for iq, qv in enumerate(qs):
        th = 2.0 * math.asin(min(0.999, float(qv) / (2.0 * E_beam)))
        reg_fac = (qv * qv) / (qv * qv + q_ir * q_ir)
        for ip, phv in enumerate(phis):
            p4_k = make_tilted_4pt_kinematics(E_beam, th, float(phv), tilt_alpha)
            val_raw_mm = eval_m4_bs_robust(compiler, p4_k, (-2, -2, +2, +2), phase_fn_3=p3, phase_fn_4=p4)
            ph_klt = _little_group_phase_mmpp(p4_k)
            val_mm = (val_raw_mm / ph_klt) * reg_fac
            m_mmpp_q[iq, ip] = val_mm

            val_raw_pp = eval_m4_bs_robust(compiler, p4_k, (+2, +2, +2, +2), phase_fn_3=p3, phase_fn_4=p4)
            ph_pp = _little_group_phase_pppp(p4_k)
            m_pppp_q[iq, ip] = (val_raw_pp / ph_pp) * reg_fac

    # Fix global sign convention of BS relative to KLT (+1 or -1) from real GR sign at small q
    p_sign = make_tilted_4pt_kinematics(E_beam, 2.0 * math.asin(0.2 / (2.0 * E_beam)), 0.3, tilt_alpha)
    gr_sign_val = eval_m4_bs_robust(compiler, p_sign, (-2, -2, +2, +2))
    gr_ph = _little_group_phase_mmpp(p_sign)
    sgn_mm = 1.0 if float(np.real(gr_sign_val / gr_ph)) >= 0.0 else -1.0
    m_mmpp_q *= sgn_mm

    # Azimuthal integration via Jacobi-Anger harmonic expansion (exact for all impact parameters b <= 20):
    # (1/(2*pi)) int_0^{2*pi} dphi exp(i b q cos(phi)) f(q, phi) = sum_m c_m(q) * i^m * J_m(b * q)
    # where c_m(q) = (1/n_phi) sum_ip f(q, phi_ip) exp(-i m phi_ip) on midpoint phi_ip grid.
    m_max = max(4, (n_phi // 2) - 1)
    ms = np.arange(-m_max, m_max + 1, dtype=int)
    exp_m = np.exp(-1j * ms[:, None] * phis[None, :]) / float(n_phi)  # (2*m_max+1, n_phi)
    c_mm = m_mmpp_q @ exp_m.T  # (n_q, n_m)
    c_pp = m_pppp_q @ exp_m.T  # (n_q, n_m)
    im_pow = (1j) ** ms  # (n_m,)

    rows = []
    pref = 1.0 / (4.0 * math.pi * s)
    b_adv = None
    max_biref = 0.0
    qw = (qs * wqs)[:, None]
    for bv in b_vals:
        jm_bq = jv(ms[None, :], float(bv) * qs[:, None]) * im_pow[None, :]  # (n_q, n_m)
        del_mmpp = complex(pref * np.sum(qw * jm_bq * c_mm))
        del_pppp = complex(pref * np.sum(qw * jm_bq * c_pp))
        re_mm = float(np.real(del_mmpp))
        abs_pp = float(abs(del_pppp))
        del_plus = re_mm + abs_pp
        del_minus = re_mm - abs_pp
        an_gr = float((s / (16.0 * math.pi)) * k0(q_ir * float(bv)))
        m4_gr_q = (s ** 3) / (4.0 * (qs ** 2 + q_ir ** 2) * (s - qs ** 2))
        an_gr_trunc = float(pref * np.sum((qs * wqs) * m4_gr_q * j0(float(bv) * qs)))
        if del_minus < -1e-9 and b_adv is None:
            b_adv = float(bv)
        if abs(re_mm) > 1e-12:
            max_biref = max(max_biref, abs_pp / abs(re_mm))
        rows.append({
            "b": float(bv),
            "re_delta_mmpp": re_mm,
            "im_delta_mmpp": float(np.imag(del_mmpp)),
            "abs_delta_pppp": abs_pp,
            "delta_plus": del_plus,
            "delta_minus": del_minus,
            "delta_gr_analytic": an_gr,
            "delta_gr_exact_trunc": an_gr_trunc,
            "rel_vs_gr_analytic": float(abs(re_mm - an_gr) / max(an_gr, 1e-15)),
            "rel_vs_gr_exact_trunc": float(abs(re_mm - an_gr_trunc) / max(abs(an_gr_trunc), 1e-15)),
        })

    return {
        "E_beam": E_beam,
        "s": s,
        "tilt_alpha": tilt_alpha,
        "q_ir": q_ir,
        "q_max": q_max,
        "first_advancing_b": b_adv,
        "max_birefringence_ratio": max_biref,
        "b_profile": rows,
    }


# ---------------------------------------------------------------------------
# 3. Exp 3C: Partial-Wave Unitarity Growth |a_J(s)| Across E/M_UV
# ---------------------------------------------------------------------------


def compute_partial_waves_vs_energy(
    compiler: bs4.PolynomialVertexCompiler,
    p3: Optional[Callable],
    p4: Optional[Callable],
    energies: Sequence[float],
    tilt_alpha: float = math.pi / 4.0,
) -> List[Dict[str, Any]]:
    """Project M_{--++} and M_{++++} onto s-channel P_J (J=0,2,4,6) and t-channel d^J_{4,4} (J=4,5,6)
    over cos(theta) in [-0.95, +0.95] (excluding forward/backward Coulomb singularities)."""
    x_gl, w_gl = roots_legendre(48)
    z_max = 0.95
    zs = z_max * x_gl
    ws = z_max * w_gl
    thetas = [math.acos(float(z)) for z in zs]

    P_s = {J: eval_legendre(J, zs) for J in (0, 2, 4, 6)}
    d44_t = {J: (((1.0 + zs) * 0.5) ** 4) * eval_jacobi(J - 4, 0, 8, zs) for J in (4, 5, 6)}

    out = []
    for E in energies:
        s = 4.0 * (E ** 2)
        m_mm = np.zeros(len(zs), dtype=complex)
        m_pp = np.zeros(len(zs), dtype=complex)
        for i, th in enumerate(thetas):
            p4_k = make_tilted_4pt_kinematics(float(E), th, 0.37, tilt_alpha)
            val_mm = eval_m4_bs_robust(compiler, p4_k, (-2, -2, +2, +2), phase_fn_3=p3, phase_fn_4=p4)
            val_pp = eval_m4_bs_robust(compiler, p4_k, (+2, +2, +2, +2), phase_fn_3=p3, phase_fn_4=p4)
            m_mm[i] = val_mm / _little_group_phase_mmpp(p4_k)
            m_pp[i] = val_pp / _little_group_phase_pppp(p4_k)

        # In 4D massless elastic scattering, partial wave amplitude is a_J = 1/(32*pi) int_{-1}^1 dz P_J(z) M(s, z)
        norm_pw = 1.0 / (32.0 * math.pi)
        s_pw = {f"J{J}": float(norm_pw * abs(np.sum(ws * P_s[J] * m_mm))) for J in (0, 2, 4, 6)}
        t_pw = {f"J{J}": float(norm_pw * abs(np.sum(ws * d44_t[J] * m_mm))) for J in (4, 5, 6)}
        pp_pw = {f"J{J}": float(norm_pw * abs(np.sum(ws * P_s[J] * m_pp))) for J in (0, 2, 4)}
        out.append({
            "E": float(E),
            "s": float(s),
            "s_chan_mmpp": s_pw,
            "t_chan_mmpp": t_pw,
            "s_chan_pppp": pp_pw,
        })
    return out


# ---------------------------------------------------------------------------
# 4. Exp 3D: 1-Loop UV Divergence & UV/IR Mixing Audit
# ---------------------------------------------------------------------------


def compute_1loop_uv_audit() -> Dict[str, Any]:
    """Compare 1-loop 4D gravitational bubble (k^4 numerator -> Lambda^4) and box-type (k^4 / l^8 -> ln Lambda)
    integrals across:
      1) Continuum GR (isotropic Wick-rotated / light-front cutoff)
      2) Moyal noncommutative (planar vs non-planar cos(theta * p_perp * l_perp * sin(phi)) UV/IR mixing)
      3) Route C transverse-only band-limit (|l_perp| <= Lambda_perp, unconstrained |l_parallel| <= Lambda_par)
      4) Combined Route C + Paper II causal-diamond occupation budget omega(l_perp, l_v) = l_v + l_perp^2/(2*l_v) <= B.
    """
    # Part 1 & 2: Cylindrical 4D Wick-rotated 1-loop integral
    # I_bub(Lam) = int_{|l|<Lam} d^4l / (2pi)^4 * (l^4 / (l^2 + m_ir^2)^2) * phase(l)
    # I_box(Lam) = int_{|l|<Lam} d^4l / (2pi)^4 * (l^4 / (l^2 + m_ir^2)^4) * phase(l)
    # In cylindrical coords: d^4l = d^2 l_par * l_perp d l_perp d phi = (2*pi l_par d l_par) (l_perp d l_perp d phi)
    m_ir = 0.25
    lam_grid = [2.0, 4.0, 8.0, 16.0, 32.0, 64.0]
    gr_vs_moyal = []

    x_r, w_r = roots_legendre(48)
    x_p, w_p = roots_legendre(40)
    phis = math.pi * (x_p + 1.0)  # [0, 2*pi]
    w_phis = math.pi * w_p

    def eval_cyl(lam_par: float, lam_perp: float, theta_nc: float, p_ext_perp: float, is_box: bool) -> float:
        lp_nodes = 0.5 * lam_par * (x_r + 1.0)
        lp_w = 0.5 * lam_par * w_r
        lt_nodes = 0.5 * lam_perp * (x_r + 1.0)
        lt_w = 0.5 * lam_perp * w_r

        # Vectorize over (l_par, l_perp)
        L_par = lp_nodes[:, None]
        L_perp = lt_nodes[None, :]
        L2 = L_par ** 2 + L_perp ** 2
        meas_2d = (2.0 * math.pi * L_par * lp_w[:, None]) * (L_perp * lt_w[None, :]) / ((2.0 * math.pi) ** 4)
        denom = (L2 + m_ir ** 2) ** (4 if is_box else 2)
        ker = meas_2d * (L2 ** 2) / denom

        if theta_nc > 0.0 and p_ext_perp > 0.0:
            # Integral over phi of cos(theta * p_ext_perp * l_perp * sin(phi)) = 2*pi * J0(theta * p_ext_perp * l_perp)
            from scipy.special import j0
            ang_int = 2.0 * math.pi * j0(theta_nc * p_ext_perp * lt_nodes)[None, :]
        else:
            ang_int = 2.0 * math.pi
        return float(np.sum(ker * ang_int))

    for Lam in lam_grid:
        gr_bub = eval_cyl(Lam, Lam, 0.0, 0.0, is_box=False)
        gr_box = eval_cyl(Lam, Lam, 0.0, 0.0, is_box=True)
        np_bub = eval_cyl(Lam, Lam, 1.0, 0.5, is_box=False)
        np_box = eval_cyl(Lam, Lam, 1.0, 0.5, is_box=True)
        # Route C transverse-only: fix lam_perp = 4.0, vary lam_par = Lam!
        rc_t_bub = eval_cyl(Lam, 4.0, 0.0, 0.0, is_box=False)
        rc_t_box = eval_cyl(Lam, 4.0, 0.0, 0.0, is_box=True)
        gr_vs_moyal.append({
            "Lambda": Lam,
            "gr_bubble": gr_bub,
            "gr_box": gr_box,
            "moyal_nonplanar_bubble_p0p5": np_bub,
            "moyal_nonplanar_box_p0p5": np_box,
            "routec_transverse_only_bub_LamPerp4": rc_t_bub,
            "routec_transverse_only_box_LamPerp4": rc_t_box,
        })

    # Fit UV growth exponents on Lambda in [16, 32, 64]
    ls_hi = np.log(np.array([16.0, 32.0, 64.0]))
    p_gr_bub = float(np.polyfit(ls_hi, np.log([r["gr_bubble"] for r in gr_vs_moyal[-3:]]), 1)[0])
    p_rct_bub = float(np.polyfit(ls_hi, np.log([r["routec_transverse_only_bub_LamPerp4"] for r in gr_vs_moyal[-3:]]), 1)[0])

    # Moyal UV/IR mixing scan at fixed Lambda = 48.0, theta = 1.0, varying p_ext_perp -> 0
    moyal_uv_ir = []
    for p_ext in (1.0, 0.5, 0.25, 0.125, 0.06, 0.03, 0.015):
        moyal_uv_ir.append({
            "p_perp": p_ext,
            "nonplanar_bubble_Lam48": eval_cyl(48.0, 48.0, 1.0, p_ext, is_box=False),
            "nonplanar_box_Lam48": eval_cyl(48.0, 48.0, 1.0, p_ext, is_box=True),
        })

    # Part 4: Combined Route C (N_mode) + Paper II Causal-Diamond Occupation Budget:
    # Mode sum with omega_{k, j} = k + j*(j+1)/(2*k) <= B (and j < N_cut) matching projection_and_constraint_defects.py!
    budget_scan = []
    for B in (6.0, 10.0, 14.0, 18.0, 24.0, 32.0, 48.0):
        N_cut = int(max(8, B + 2))
        s_bub = 0.0
        s_box = 0.0
        n_modes = 0
        for k in range(1, int(B) + 1):
            for j in range(2, N_cut):
                om = k + 0.5 * (j - 1) * (j + 2) / float(k)
                if om <= B + 1e-12:
                    deg = 2 * j + 1
                    # Regulated 2-derivative graviton loop contribution ~ deg * (k^2 / om^4) (bubble) and deg * (k^2 / om^6) (box)
                    s_bub += deg * (float(k) ** 2) / (om ** 4)
                    s_box += deg * (float(k) ** 2) / (om ** 6)
                    n_modes += deg
        budget_scan.append({
            "B": B,
            "N_cut": N_cut,
            "n_states_in_budget": n_modes,
            "budget_bubble_sum": float(s_bub),
            "budget_box_sum": float(s_box),
        })

    return {
        "uv_scaling_grid": gr_vs_moyal,
        "uv_power_exponents_hi": {
            "gr_bubble_slope": p_gr_bub,
            "routec_transverse_only_bubble_slope": p_rct_bub,
        },
        "moyal_uv_ir_mixing": moyal_uv_ir,
        "causal_diamond_budget_1loop": budget_scan,
    }


# ---------------------------------------------------------------------------
# 5. Smoke Test & Main Entrypoint
# ---------------------------------------------------------------------------


def run_smoke_test(comp: bs4.PolynomialVertexCompiler) -> Dict[str, Any]:
    t0 = time.time()
    K_set = _load_paper2_k_set()

    # 1. Exact GR benchmark check + robust evaluator cross-check against bs4.compute_m4_bondi_sachs
    gr_res = _eval_compact_k_set(comp, K_set, None, None, E_scale=1.0)
    assert gr_res["eps_mmpp"] < 1e-11, f"GR KLT mmpp err too large: {gr_res}"
    assert gr_res["eps_pppp"] < 1e-12, f"GR pppp non-zero: {gr_res}"
    p_ref = bs4.make_cm_4pt_kinematics(K_set[0]["E"], K_set[0]["theta"], K_set[0]["phi"], K_set[0]["euler"])
    v_bs4 = bs4.compute_m4_bondi_sachs(comp, p_ref, (-2, -2, +2, +2))["total"]
    v_rob = eval_m4_bs_robust(comp, p_ref, (-2, -2, +2, +2))
    rob_diff = float(abs(v_bs4 - v_rob) / abs(v_bs4))
    assert rob_diff < 1e-13, f"eval_m4_bs_robust mismatch vs bs4: {rob_diff}"

    # 2. Moyal theta=0.05 reproduction check
    p3_m, p4_m = make_moyal_sym_phases(0.05)
    m05_res = _eval_compact_k_set(comp, K_set, p3_m, p4_m, E_scale=1.0)
    assert abs(m05_res["foliation_rotation_spread"] - 0.007167925) / 0.007167925 < 0.02, f"Moyal spread mismatch: {m05_res}"
    assert abs(m05_res["ratio_pppp_over_mmpp"] - 0.677) / 0.677 < 0.03, f"Moyal ratio mismatch: {m05_res}"

    # 3. Exact GR eikonal phase shift vs analytic s/(16*pi)*K_0(q_ir*b) & exact truncated 1D Bessel transform
    eik_gr = compute_eikonal_profile(
        comp, None, None, E_beam=4.0, tilt_alpha=0.05, q_ir=0.05, q_max=3.5, n_q=64, n_phi=32,
        b_vals=[1.0, 2.0, 4.0, 7.0, 10.0],
    )
    max_gr_eik_err = max(r["rel_vs_gr_analytic"] for r in eik_gr["b_profile"])
    max_gr_trunc_err = max(r["rel_vs_gr_exact_trunc"] for r in eik_gr["b_profile"])
    max_gr_pp = max(r["abs_delta_pppp"] / max(r["re_delta_mmpp"], 1e-15) for r in eik_gr["b_profile"])
    assert max_gr_trunc_err < 1e-4, f"GR 2D vs 1D truncated eikonal mismatch: {eik_gr}"
    assert max_gr_eik_err < 0.12, f"GR eikonal vs K0 mismatch: {eik_gr}"
    assert max_gr_pp < 1e-10, f"GR eikonal ++++ nonzero: {max_gr_pp}"

    info = {
        "pass": True,
        "robust_eval_rel_diff": rob_diff,
        "gr_eps_mmpp": gr_res["eps_mmpp"],
        "gr_eps_pppp": gr_res["eps_pppp"],
        "moyal_0p05_spread": m05_res["foliation_rotation_spread"],
        "moyal_0p05_ratio": m05_res["ratio_pppp_over_mmpp"],
        "gr_eikonal_max_rel_err_b1_10": max_gr_eik_err,
        "gr_eikonal_trunc_err_b1_10": max_gr_trunc_err,
        "gr_eikonal_pppp_ratio": max_gr_pp,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    print("[Stage 3 Smoke PASS]", json.dumps(info, indent=2), flush=True)
    return info


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true", help="Run Stage 3 smoke unit tests only.")
    args = ap.parse_args()

    t0 = time.time()
    ART_DIR.mkdir(parents=True, exist_ok=True)
    comp = bs4.PolynomialVertexCompiler(F0=0.0, drop_sl2_quartic=False)
    smoke_info = run_smoke_test(comp)
    if args.smoke:
        return 0

    K_set = _load_paper2_k_set()

    # Exp 3A: Moyal vs Route C Hard vs Route C Smooth on Compact K
    print("[Exp 3A] Running Moyal vs Route C Gaunt regulator sweeps...", flush=True)
    exp3a_moyal_sym = []
    exp3a_moyal_one = []
    for th in (0.0, 1e-4, 1e-3, 1e-2, 0.05, 0.1, 0.3, 1.0):
        p3s, p4s = make_moyal_sym_phases(th)
        p3o, p4o = make_moyal_onesided_phases(th)
        exp3a_moyal_sym.append({"theta_patch": th, **_eval_compact_k_set(comp, K_set, p3s, p4s, E_scale=1.0)})
        exp3a_moyal_one.append({"theta_patch": th, **_eval_compact_k_set(comp, K_set, p3o, p4o, E_scale=1.0)})

    exp3a_gaunt_hard = []
    exp3a_gaunt_smooth_p2 = []
    exp3a_gaunt_smooth_p4 = []
    p3_hc, p4_hc = make_gaunt_hard_phases(lam_perp=1.0)
    p3_s2, p4_s2 = make_gaunt_smooth_phases(lam_perp=1.0, power=2)
    p3_s4, p4_s4 = make_gaunt_smooth_phases(lam_perp=1.0, power=4)
    for esc in (0.10, 0.25, 0.40, 0.48, 0.52, 0.60, 0.75, 0.90, 1.05, 1.25):
        exp3a_gaunt_hard.append({"E_over_Lam": esc, **_eval_compact_k_set(comp, K_set, p3_hc, p4_hc, E_scale=esc)})
        exp3a_gaunt_smooth_p2.append({"E_over_Lam": esc, **_eval_compact_k_set(comp, K_set, p3_s2, p4_s2, E_scale=esc)})
        exp3a_gaunt_smooth_p4.append({"E_over_Lam": esc, **_eval_compact_k_set(comp, K_set, p3_s4, p4_s4, E_scale=esc)})

    # Exp 3B: Macroscopic Eikonal & 2x2 Shapiro Delay (near-aligned alpha=0.05 and tilted alpha=pi/6, pi/4, pi/3)
    print("[Exp 3B] Computing 2x2 Shapiro time-delay profiles across near-aligned & tilted frames...", flush=True)
    b_grid = [0.2, 0.4, 0.7, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 7.0, 10.0, 14.0, 20.0]
    p3_ms1, p4_ms1 = make_moyal_sym_phases(1.0)
    p3_mo1, p4_mo1 = make_moyal_onesided_phases(1.0)
    exp3b: Dict[str, Any] = {}
    for reg_name, p_pair in (
        ("gr_exact", (None, None)),
        ("moyal_sym_theta1", (p3_ms1, p4_ms1)),
        ("moyal_1sided_theta1", (p3_mo1, p4_mo1)),
        ("routec_hard_lam1", (p3_hc, p4_hc)),
        ("routec_smooth_p2_lam1", (p3_s2, p4_s2)),
    ):
        exp3b[reg_name] = {}
        for alb, aval in (("alpha_0p05", 0.05), ("alpha_pi6", math.pi / 6.0), ("alpha_pi4", math.pi / 4.0), ("alpha_pi3", math.pi / 3.0)):
            if reg_name == "gr_exact" and alb not in ("alpha_0p05", "alpha_pi4"):
                continue
            exp3b[reg_name][alb] = compute_eikonal_profile(
                comp, p_pair[0], p_pair[1], E_beam=4.0, tilt_alpha=aval, q_ir=0.05, q_max=3.5, n_q=64, n_phi=32, b_vals=b_grid
            )

    # Exp 3C: Partial-wave unitarity growth across E in [0.1, 2.5]
    print("[Exp 3C] Computing partial-wave unitarity scaling |a_J(E)|...", flush=True)
    e_grid = [0.10, 0.25, 0.45, 0.70, 1.00, 1.35, 1.75, 2.15, 2.50]
    exp3c = {}
    for reg_name, p_pair in (
        ("gr_exact", (None, None)),
        ("moyal_sym_theta1", (p3_ms1, p4_ms1)),
        ("routec_hard_lam1", (p3_hc, p4_hc)),
        ("routec_smooth_p2_lam1", (p3_s2, p4_s2)),
    ):
        rows_pw = compute_partial_waves_vs_energy(comp, p_pair[0], p_pair[1], e_grid, tilt_alpha=math.pi / 4.0)
        # Fit slope of log(|a_0(--++)|) on upper half E >= 1.0
        es_hi = np.log(np.array([r["E"] for r in rows_pw if r["E"] >= 1.0]))
        a0_hi = [max(1e-18, r["s_chan_mmpp"]["J0"]) for r in rows_pw if r["E"] >= 1.0]
        slope_mm = float(np.polyfit(es_hi, np.log(a0_hi), 1)[0])
        exp3c[reg_name] = {"rows": rows_pw, "high_E_slope_J0_mmpp": slope_mm}

    # Exp 3D: 1-Loop UV & UV/IR mixing audit
    print("[Exp 3D] Running 1-loop UV convergence & causal-diamond budget audit...", flush=True)
    exp3d = compute_1loop_uv_audit()

    out = {
        "unit_test_smoke": smoke_info,
        "exp3a_compact_k": {
            "moyal_sym": exp3a_moyal_sym,
            "moyal_onesided": exp3a_moyal_one,
            "routec_hard_gaunt": exp3a_gaunt_hard,
            "routec_smooth_p2": exp3a_gaunt_smooth_p2,
            "routec_smooth_p4": exp3a_gaunt_smooth_p4,
        },
        "exp3b_shapiro_eikonal": exp3b,
        "exp3c_partial_wave_unitarity": exp3c,
        "exp3d_1loop_uv_audit": exp3d,
        "elapsed_sec": round(time.time() - t0, 2),
    }

    OUT_JSON.write_text(json.dumps(out, indent=2, allow_nan=False))
    raw_txt = OUT_JSON.read_text()
    assert "NaN" not in raw_txt and "Infinity" not in raw_txt, "NaN/Inf in Stage 3 JSON!"
    print(f"\n=== Stage 3 Complete ({out['elapsed_sec']:.1f}s) -> {OUT_JSON} ===", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
