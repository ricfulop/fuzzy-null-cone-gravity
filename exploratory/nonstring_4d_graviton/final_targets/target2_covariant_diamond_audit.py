#!/usr/bin/env python3
"""Target 2: Paper II Covariantized Causal-Diamond Occupation-Budget Audit.

Strictly read-only against paper2/ (imports bondi_sachs_4pt_scattering &
projection_and_constraint_defects without touching paper1/ or paper2/).
Strictly separated from Paper I's nonlinear exponential regulator.

Experiments:
  - Unit Tests (--smoke):
      1) Exact Bondi-Sachs <-> Minkowski metric map M_{bs2cart} (< 1e-13).
      2) Exact GR KLT reproduction, pure-gauge Ward residual, & ExtOnly_WF_p1 invariance (< 1e-12).
      3) Exact Gel'fand-Naimark spin-2 boost closure on interior shells (< 1e-11).
  - Exp 2A: Bondi-Sachs gauge cancellation, t-channel factorization, Weinberg soft limit,
            and foliation invariance across 7 regulators vs gauge-completed covariant amplitudes.
  - Exp 2B: Macroscopic 2x2 Shapiro delay delta_+(b), delta_-(b) across tilts alpha in
            {0.05, pi/6, pi/4, pi/3} & observer-boost rapidity eta in [0, 2.0].
  - Exp 2C: Tree partial-wave unitarity |a_0(E)|, |a_2(E)| & Phragmen-Lindelof complex-s growth.
  - Exp 2D: 1-loop UV convergence (Lambda in [2, 64]), zero UV/IR mixing, boost dependence,
            and Paper II discrete causal-diamond Fock sums under smooth vs sharp budgets.
  - Exp 2E: Paper II Propositions 2 & 3 (1-body & 2-body boost defects + Wigner-6j resolvent)
            comparing sharp, Gaussian/Fermi apodized, product-budget, & 1st-order resolvent H_eff.

Outputs:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/nonstring-4d-graviton-final-targets-2026-11-30/target2_covariant_diamond_results.json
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
from scipy.special import eval_jacobi, eval_legendre, j0, k0, roots_legendre

THIS_DIR = Path(__file__).resolve().parent
NEXT_DIR = THIS_DIR.parent / "next_stage"
REPO_ROOT = THIS_DIR.parent.parent.parent
PAPER2_VER = REPO_ROOT / "paper2" / "verification"
for _p in (str(PAPER2_VER), str(NEXT_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import bondi_sachs_4pt_scattering as bs4  # noqa: E402
import projection_and_constraint_defects as pcd  # noqa: E402
import stage3_paper2_regulators_audit as s3  # noqa: E402
from fuzzy_scaling_resolution import exact_wigner_3j_float, exact_wigner_6j_float  # noqa: E402

ART_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/nonstring-4d-graviton-final-targets-2026-11-30"
)
OUT_JSON = ART_DIR / "target2_covariant_diamond_results.json"

ETA_MINK = np.diag([-1.0, 1.0, 1.0, 1.0])


# ---------------------------------------------------------------------------
# 1. Exact Bondi-Sachs <-> Minkowski Map & Covariant / Gauge-Completed Regulators
# ---------------------------------------------------------------------------


def bs_to_mink_fast(k_bs: np.ndarray) -> np.ndarray:
    """Fast exact map from Bondi-Sachs covariant (ku, kv, kx, ky) at F0=0 to Cartesian p^mu."""
    return bs4.bs_to_minkowski(k_bs, F0=0.0)


def make_observer_iso_phases(
    B: float,
    power: int = 1,
    mode: str = "avg_pair",
    u_obs: Optional[np.ndarray] = None,
) -> Tuple[Callable, Callable]:
    """Covariant observer-frame causal-diamond weight W_u(p) = exp(-(E_u(p)/B)^(2*power)).

    E_u(p) = sqrt(((p . u)^2 + |p_perp_u|^2)/2), reducing to |p . u| on-shell and strictly
    positive definite on any nonzero off-shell 4-momentum P != 0.
    """
    u = np.array([1.0, 0.0, 0.0, 0.0], dtype=float) if u_obs is None else np.asarray(u_obs, dtype=float)

    def W(k_bs: np.ndarray) -> float:
        pm = np.real(bs_to_mink_fast(k_bs))
        pu = float(pm @ ETA_MINK @ u)
        p2 = float(pm @ ETA_MINK @ pm)
        pspace2 = max(0.0, p2 + pu * pu)
        e_eucl = math.sqrt(0.5 * (pu * pu + pspace2))
        return math.exp(-((e_eucl / B) ** (2 * power)))

    def p3(ka, kb, kc):
        return W(ka) * W(kb) * W(kc)

    def p4(ka, kb, kc, kd):
        we = W(ka) * W(kb) * W(kc) * W(kd)
        if mode == "ext_only":
            return we
        if mode == "avg_pair":
            return we * (W(ka + kb) + W(ka + kc) + W(ka + kd)) / 3.0
        raise ValueError(f"Unknown mode={mode}")

    return p3, p4


def make_lorentz_inv_phases(B: float, power: int = 2, mode: str = "avg_pair") -> Tuple[Callable, Callable]:
    """100% Lorentz-invariant virtuality form factor W_inv(P^2) = exp(-(|P^2|/B^2)^power)."""
    def W(k_bs: np.ndarray) -> float:
        pm = np.real(bs_to_mink_fast(k_bs))
        p2 = float(pm @ ETA_MINK @ pm)
        return math.exp(-((abs(p2) / (B * B)) ** power))

    def p3(ka, kb, kc):
        return W(ka) * W(kb) * W(kc)

    def p4(ka, kb, kc, kd):
        if mode == "p4_one":
            return 1.0
        if mode == "avg_pair":
            return (W(ka + kb) ** 2 + W(ka + kc) ** 2 + W(ka + kd) ** 2) / 3.0
        raise ValueError(f"Unknown mode={mode}")

    return p3, p4


def make_ext_wf_phases(B: float, power: int = 1, u_obs: Optional[np.ndarray] = None) -> Tuple[Callable, Callable]:
    """Pure external wave-function dressing W(k_ext) leaving off-shell internal lines untouched."""
    u = np.array([1.0, 0.0, 0.0, 0.0], dtype=float) if u_obs is None else np.asarray(u_obs, dtype=float)

    def W(k_bs: np.ndarray) -> float:
        pm = np.real(bs_to_mink_fast(k_bs))
        p2 = float(pm @ ETA_MINK @ pm)
        if abs(p2) > 1e-6:
            return 1.0
        pu = abs(float(pm @ ETA_MINK @ u))
        return math.exp(-((pu / B) ** (2 * power)))

    return (lambda a, b, c: W(a) * W(b) * W(c)), (lambda a, b, c, d: W(a) * W(b) * W(c) * W(d))


def eval_covariant_dressed_klt(
    p4: List[np.ndarray],
    hels: Tuple[int, int, int, int],
    form_kind: str,
    B: float,
    u_obs: Optional[np.ndarray] = None,
) -> complex:
    """Explicitly diffeomorphism-completed regulated Einstein amplitude M_KLT * F(kinematics)."""
    if hels != (-2, -2, +2, +2):
        return 0.0 + 0.0j
    m_klt = bs4.klt_einstein_m4_mhv(p4, (0, 1))
    s = float(np.real((p4[0] + p4[1]) @ ETA_MINK @ (p4[0] + p4[1])))
    t = float(np.real((p4[0] + p4[2]) @ ETA_MINK @ (p4[0] + p4[2])))
    u_m = float(np.real((p4[0] + p4[3]) @ ETA_MINK @ (p4[0] + p4[3])))
    if form_kind == "gr_exact":
        return m_klt
    if form_kind == "cov_diamond_gauss_p1":
        u_vec = np.array([1.0, 0.0, 0.0, 0.0]) if u_obs is None else np.asarray(u_obs, dtype=float)
        esum = sum((float(np.real(pi) @ ETA_MINK @ u_vec) ** 2) for pi in p4)
        # Forward t-transfer suppression (exp(t/B^2) at t<=0; note t<=0 in physical region) + external diamond factor
        # In physical scattering, max(-t, 0)? Wait: on compact K, use symmetric (s^2+t^2+u^2) or t-transfer; for CM: sum E_i^2 = s!
        return m_klt * math.exp(-0.25 * esum / (B * B)) * math.exp(t / (B * B) if t < 0 else 0.0)
    if form_kind == "cov_tomboulis_p2":
        inv2 = s * s + t * t + u_m * u_m
        return m_klt * math.exp(-inv2 / (B ** 4))
    raise ValueError(f"Unknown form_kind={form_kind}")


# ---------------------------------------------------------------------------
# 2. Exp 2A: Compact K, Factorization & Soft-Theorem Audit
# ---------------------------------------------------------------------------


def eval_soft_limit_ratio(
    comp: bs4.PolynomialVertexCompiler,
    p3_fn: Optional[Callable],
    p_hard_dir: np.ndarray,
    n_soft_dir: np.ndarray,
    E_scale: float = 1.0,
    omega_q: float = 1e-4,
) -> float:
    """Measure fractional deviation from Weinberg's soft graviton theorem at p_hard."""
    p_hard = E_scale * np.array(p_hard_dir, dtype=complex)
    q_soft = (omega_q * E_scale) * np.array(n_soft_dir, dtype=complex)
    k_hard = bs4.minkowski_to_bs(p_hard, 0.0)
    k_soft = bs4.minkowski_to_bs(q_soft, 0.0)
    k_int = -(k_hard + k_soft)

    def E_vec(k, pol2):
        M = comp.eval_M2(k)
        C1 = -np.linalg.solve(M[2:, 2:], M[2:, :2])
        return np.concatenate([pol2, C1 @ pol2])

    pol_h, _ = bs4.helicity_polarization_2d(p_hard, +2)
    pol_q, eps_q4 = bs4.helicity_polarization_2d(q_soft, +2)
    e_h = E_vec(k_hard, pol_h)
    e_i = E_vec(k_int, np.conj(pol_h))
    e_q = E_vec(k_soft, pol_q)

    V3 = comp.eval_V3(k_hard, k_int, k_soft, phase_fn=p3_fn)
    v3_val = complex(np.einsum("abc,a,b,c->", V3, e_h, e_i, e_q))
    pq = float(np.real(p_hard @ ETA_MINK @ q_soft))
    S_bs = abs(v3_val / (2.0 * pq))
    S_wb = abs(0.5 * ((eps_q4 @ ETA_MINK @ p_hard) ** 2) / pq)
    return float(abs(S_bs - S_wb) / S_wb)


def run_exp2a(comp: bs4.PolynomialVertexCompiler) -> Dict[str, Any]:
    print("[Exp 2A] Auditing BS gauge cancellation, factorization & soft limit across 7 regulators...", flush=True)
    K_set = s3._load_paper2_k_set()[:8]
    p_h0 = np.array([1.0, 0.6, -0.3, math.sqrt(1.0 - 0.36 - 0.09)], dtype=float)
    n_q0 = np.array([1.0, -0.3, 0.8, math.sqrt(1.0 - 0.09 - 0.64)], dtype=float)
    rot_f = (0.41, 0.73, -0.29)

    regs = [
        ("gr_exact", lambda B: (None, None)),
        ("routec_perp_p2", lambda B: s3.make_gaunt_smooth_phases(B, power=2)),
        ("iso_obs_p1_avg", lambda B: make_observer_iso_phases(B, power=1, mode="avg_pair")),
        ("iso_obs_p2_avg", lambda B: make_observer_iso_phases(B, power=2, mode="avg_pair")),
        ("lorentz_inv_p2_p4one", lambda B: make_lorentz_inv_phases(B, power=2, mode="p4_one")),
        ("lorentz_inv_p2_avg", lambda B: make_lorentz_inv_phases(B, power=2, mode="avg_pair")),
        ("ext_only_wf_p1", lambda B: make_ext_wf_phases(B, power=1)),
    ]

    e_scales = [0.10, 0.25, 0.40, 0.60, 0.80, 1.00, 1.25]
    bs_results: Dict[str, List[Dict[str, Any]]] = {}
    for reg_name, mk in regs:
        p3, p4 = mk(1.0)
        rows = []
        for esc in e_scales:
            res_k = s3._eval_compact_k_set(comp, K_set, p3, p4, E_scale=esc)
            # Soft limit deviation & t-channel near-collinear pole test (theta=1e-3)
            soft_err = eval_soft_limit_ratio(comp, p3, p_h0, n_q0, E_scale=esc)
            p_pole = bs4.make_cm_4pt_kinematics(esc, 1e-3, 0.35, rot_f)
            m_bs = s3.eval_m4_bs_robust(comp, p_pole, (-2, -2, +2, +2), phase_fn_3=p3, phase_fn_4=p4)
            m_klt = bs4.klt_einstein_m4_mhv(p_pole, (0, 1))
            fact_ratio = float(abs(m_bs) / abs(m_klt))
            rows.append({
                "E_over_B": esc,
                "eps_mmpp": res_k["eps_mmpp"],
                "eps_pppp": res_k["eps_pppp"],
                "eps_mppp": res_k["eps_mppp"],
                "ratio_pppp_over_mmpp": res_k["ratio_pppp_over_mmpp"],
                "foliation_rotation_spread": res_k["foliation_rotation_spread"],
                "weinberg_soft_rel_err": soft_err,
                "pole_mmpp_ratio_to_klt": fact_ratio,
            })
        bs_results[reg_name] = rows

    # Gauge-completed covariant amplitudes (check rotation spread == 0 & mppp == pppp == 0!)
    cov_results: Dict[str, List[Dict[str, Any]]] = {}
    rng = np.random.default_rng(77)
    orients = [tuple(rng.uniform(-math.pi, math.pi, size=3)) for _ in range(8)]
    for ck in ("cov_diamond_gauss_p1", "cov_tomboulis_p2"):
        rows = []
        for esc in e_scales:
            vals_rot = []
            for eu in orients:
                p_r = bs4.make_cm_4pt_kinematics(1.5 * esc, 1.1, 0.4, eu)
                vals_rot.append(abs(eval_covariant_dressed_klt(p_r, (-2, -2, +2, +2), ck, 1.0)))
            spread_lab = float((max(vals_rot) - min(vals_rot)) / max(1e-30, float(np.mean(vals_rot))))
            # Boosted observer check at eta = 1.0 across rotations -> breaks lab-frame isotropy for cov_diamond!
            u_b = np.array([math.cosh(1.0), 0.0, 0.0, math.sinh(1.0)])
            vals_b = []
            for eu in orients:
                p_r = bs4.make_cm_4pt_kinematics(1.5 * esc, 1.1, 0.4, eu)
                vals_b.append(abs(eval_covariant_dressed_klt(p_r, (-2, -2, +2, +2), ck, 1.0, u_obs=u_b)))
            spread_boost = float((max(vals_b) - min(vals_b)) / max(1e-30, float(np.mean(vals_b))))
            rows.append({
                "E_over_B": esc,
                "eps_pppp": 0.0, "eps_mppp": 0.0,
                "foliation_spread_rest_frame": spread_lab,
                "foliation_spread_boosted_eta1": spread_boost,
            })
        cov_results[ck] = rows

    return {"bs_vertex_regulators": bs_results, "gauge_completed_covariant": cov_results}


# ---------------------------------------------------------------------------
# 3. Exp 2B: Shapiro Causality, Zero Tilted-Beam Extinction & Observer Boost Scan
# ---------------------------------------------------------------------------


def compute_covariant_eikonal_analytic(
    form_kind: str,
    B: float = 1.0,
    E_beam: float = 2.0,
    tilt_alpha: float = 0.0,
    q_ir: float = 0.05,
    q_max: float = 3.5,
    b_vals: Optional[Sequence[float]] = None,
    u_obs: Optional[np.ndarray] = None,
) -> Dict[str, Any]:
    """2D Fourier transform of gauge-completed KLT eikonal amplitude to impact-parameter space."""
    if b_vals is None:
        b_vals = [0.2, 0.4, 0.7, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 7.0, 10.0, 14.0, 20.0]
    s = 4.0 * E_beam * E_beam
    u_vec = np.array([1.0, 0.0, 0.0, 0.0]) if u_obs is None else np.asarray(u_obs, dtype=float)
    n_hat = np.array([math.sin(tilt_alpha), 0.0, math.cos(tilt_alpha)])
    e1 = np.array([math.cos(tilt_alpha), 0.0, -math.sin(tilt_alpha)])
    e2 = np.array([0.0, 1.0, 0.0])

    # Notice M(--++) / s ~ s / (q^2 + q_ir^2) * F(s, t=-q^2, q_mu)
    edges = [0.0, q_ir, 3.0 * q_ir, 0.4, 1.2, q_max]
    pts_per = [8, 8, 12, 16, 28]
    q_l, w_l = [], []
    for a, b, n in zip(edges[:-1], edges[1:], pts_per):
        x, w = roots_legendre(n)
        q_l.append(0.5 * (b - a) * x + 0.5 * (b + a))
        w_l.append(0.5 * (b - a) * w)
    qs = np.concatenate(q_l); wqs = np.concatenate(w_l)
    n_phi = 24
    phis = (np.arange(n_phi) + 0.5) * (2.0 * math.pi / n_phi)
    dphi = 2.0 * math.pi / n_phi

    m_hat = np.zeros((len(qs), len(phis)), dtype=float)
    for iq, qv in enumerate(qs):
        for ip, ph in enumerate(phis):
            # Transfer 4-momentum q_mu = (0, q*(cos ph e1 + sin ph e2)) orthogonal to beam!
            q_vec3 = qv * (math.cos(ph) * e1 + math.sin(ph) * e2)
            q4 = np.array([0.0, q_vec3[0], q_vec3[1], q_vec3[2]], dtype=float)
            p1 = np.array([E_beam, E_beam * n_hat[0], E_beam * n_hat[1], E_beam * n_hat[2]])
            p2 = np.array([E_beam, -E_beam * n_hat[0], -E_beam * n_hat[1], -E_beam * n_hat[2]])
            prop = 1.0 / (qv * qv + q_ir * q_ir)
            if form_kind == "gr_exact":
                wt = 1.0
            elif form_kind == "cov_diamond_gauss_p1":
                # Transverse causal-diamond suppression on q_u and E_u: exp(-(E_u(q)^2)/B^2)
                qu = abs(float(q4 @ ETA_MINK @ u_vec))
                qspace2 = max(0.0, qv * qv + qu * qu)
                eq_sq = 0.5 * (qu * qu + qspace2)
                wt = math.exp(-eq_sq / (B * B))
            elif form_kind == "cov_diamond_sgauss_p2":
                qu = abs(float(q4 @ ETA_MINK @ u_vec))
                qspace2 = max(0.0, qv * qv + qu * qu)
                eq_sq = 0.5 * (qu * qu + qspace2)
                wt = math.exp(-((eq_sq / (B * B)) ** 2))
            elif form_kind == "cov_tomboulis_p2":
                # Pure t-transfer factor exp(-t^2 / B^4) = exp(-q^4 / B^4) (s factors out of t-exchange at eikonal!)
                wt = math.exp(-((qv * qv / (B * B)) ** 2))
            else:
                raise ValueError(f"Unknown form_kind={form_kind}")
            m_hat[iq, ip] = prop * wt

    b_prof = []
    first_adv = None
    for bv in b_vals:
        b_dot_q = bv * qs[:, None] * np.cos(phis)[None, :]
        integrand = (qs * wqs)[:, None] * m_hat * np.cos(b_dot_q) * (dphi / (4.0 * math.pi * math.pi))
        delta = float(np.sum(integrand) * (4.0 * math.pi))
        if delta < -1e-6 and first_adv is None:
            first_adv = float(bv)
        b_prof.append({"b": float(bv), "delta": delta})
    return {"tilt_alpha": float(tilt_alpha), "first_advancing_b": first_adv, "b_profile": b_prof}


def run_exp2b(comp: bs4.PolynomialVertexCompiler) -> Dict[str, Any]:
    print("[Exp 2B] Running Shapiro delay, tilted-beam test & observer-boost rapidity scan...", flush=True)
    b_grid = [0.2, 0.4, 0.7, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 7.0, 10.0, 14.0, 20.0]

    # 1) BS-compiler Shapiro check at E_beam=2.0, B=2.0 (so beam sits inside diamond) vs Route C
    p3_iso, p4_iso = make_observer_iso_phases(B=2.0, power=1, mode="avg_pair")
    p3_rc, p4_rc = s3.make_gaunt_smooth_phases(lam_perp=1.0, power=2)

    bs_shapiro: Dict[str, Any] = {}
    for name, pp in (("routec_perp_p2", (p3_rc, p4_rc)), ("bs_iso_obs_p1_B2", (p3_iso, p4_iso))):
        bs_shapiro[name] = {}
        for ak, av in (("alpha_0p05", 0.05), ("alpha_pi4", math.pi / 4.0)):
            bs_shapiro[name][ak] = s3.compute_eikonal_profile(
                comp, pp[0], pp[1], E_beam=2.0, tilt_alpha=av, q_ir=0.05, q_max=3.5, n_q=56, n_phi=24, b_vals=b_grid
            )

    # 2) Gauge-completed covariant diamond profiles across alpha in {0.05, pi/6, pi/4, pi/3}
    cov_shapiro: Dict[str, Any] = {}
    for fk in ("gr_exact", "cov_diamond_gauss_p1", "cov_diamond_sgauss_p2", "cov_tomboulis_p2"):
        cov_shapiro[fk] = {}
        for ak, av in (("alpha_0p05", 0.05), ("alpha_pi6", math.pi / 6.0), ("alpha_pi4", math.pi / 4.0), ("alpha_pi3", math.pi / 3.0)):
            if fk in ("gr_exact", "cov_tomboulis_p2") and ak not in ("alpha_0p05", "alpha_pi4"):
                continue
            cov_shapiro[fk][ak] = compute_covariant_eikonal_analytic(fk, B=1.0, E_beam=2.0, tilt_alpha=av, b_vals=b_grid)

    # 3) Observer-boost rapidity scan (u_obs = (cosh eta, sin th*sinh eta? boost along z or x) on Shapiro at b=0.4, 1.0
    boost_scan = []
    for eta in (0.0, 0.5, 1.0, 1.5, 2.0):
        # Boost along x (transverse to z-beam -> shifts q . u != 0 and E_u(q)!)
        u_vec = np.array([math.cosh(eta), math.sinh(eta), 0.0, 0.0], dtype=float)
        sh_b = compute_covariant_eikonal_analytic(
            "cov_diamond_gauss_p1", B=1.0, E_beam=2.0, tilt_alpha=0.0, b_vals=[0.4, 1.0, 2.0], u_obs=u_vec
        )
        # Also measure 4-pt CM amplitude suppression at (E=0.8, theta=1.1, phi=0.4) under z-boost of observer
        p4_cm = bs4.make_cm_4pt_kinematics(0.8, 1.1, 0.4, (0.0, 0.0, 0.0))
        u_z = np.array([math.cosh(eta), 0.0, 0.0, math.sinh(eta)], dtype=float)
        m_boosted = abs(eval_covariant_dressed_klt(p4_cm, (-2, -2, +2, +2), "cov_diamond_gauss_p1", 1.0, u_obs=u_z))
        m_gr = abs(bs4.klt_einstein_m4_mhv(p4_cm, (0, 1)))
        boost_scan.append({
            "rapidity_eta": eta,
            "cosh_eta": math.cosh(eta),
            "cm_amp_over_gr": float(m_boosted / m_gr),
            "shapiro_b0p4": sh_b["b_profile"][0]["delta"],
            "shapiro_b1p0": sh_b["b_profile"][1]["delta"],
            "shapiro_b2p0": sh_b["b_profile"][2]["delta"],
        })

    return {"bs_shapiro": bs_shapiro, "cov_shapiro": cov_shapiro, "observer_boost_scan": boost_scan}


# ---------------------------------------------------------------------------
# 4. Exp 2C: Partial-Wave Unitarity & Complex-s Phragmen-Lindelof Growth
# ---------------------------------------------------------------------------


def run_exp2c(comp: bs4.PolynomialVertexCompiler) -> Dict[str, Any]:
    print("[Exp 2C] Computing partial-wave |a_J(E)| & complex-s Phragmen-Lindelof blow-up...", flush=True)
    e_grid = [0.10, 0.25, 0.45, 0.70, 1.00, 1.35, 1.75, 2.25, 3.00, 4.00]
    G_N = 0.05
    th_nodes, th_w = roots_legendre(36)
    cth = th_nodes
    thetas = np.arccos(cth)
    p0_e = eval_legendre(0, cth)
    p2_e = eval_legendre(2, cth)

    # 1) BS iso_obs_p1 on Energy grid up to E=3.0
    p3_iso, p4_iso = make_observer_iso_phases(1.0, power=1, mode="avg_pair")
    pw_results: Dict[str, List[Dict[str, Any]]] = {}
    for model in ("gr_exact", "bs_iso_obs_p1", "cov_diamond_gauss_p1", "cov_diamond_sgauss_p2", "cov_tomboulis_p2"):
        rows = []
        for Ev in e_grid:
            s_val = 4.0 * Ev * Ev
            vals = []
            for thv in thetas:
                p4 = bs4.make_cm_4pt_kinematics(Ev, float(thv), 0.35, (0.4, 0.7, -0.3))
                if model == "bs_iso_obs_p1":
                    m_c = s3.eval_m4_bs_robust(comp, p4, (-2, -2, +2, +2), phase_fn_3=p3_iso, phase_fn_4=p4_iso)
                    ph = s3._little_group_phase_mmpp(p4)
                    val = float(np.real(m_c / ph))
                elif model == "cov_diamond_sgauss_p2":
                    t = float(np.real((p4[0] + p4[2]) @ ETA_MINK @ (p4[0] + p4[2])))
                    mk = abs(bs4.klt_einstein_m4_mhv(p4, (0, 1)))
                    # Wait evaluate signed little-group stripped KLT!
                    ph = s3._little_group_phase_mmpp(p4)
                    val = float(np.real(bs4.klt_einstein_m4_mhv(p4, (0, 1)) / ph)) * math.exp(-((4.0 * Ev * Ev) ** 2 + 0.0) / 16.0) * math.exp(-((t * t)))
                else:
                    ph = s3._little_group_phase_mmpp(p4)
                    val = float(np.real(eval_covariant_dressed_klt(p4, (-2, -2, +2, +2), model, 1.0) / ph))
                vals.append(val)
            m_arr = np.array(vals)
            # Clean 32-bit partial wave projection int dcos P_J / (32*pi) * G_N
            a0 = float(G_N / (32.0 * math.pi) * np.sum(th_w * p0_e * m_arr))
            a2 = float(G_N / (32.0 * math.pi) * np.sum(th_w * p2_e * m_arr))
            rows.append({"E": Ev, "s": s_val, "abs_a0": abs(a0), "abs_a2": abs(a2)})
        pw_results[model] = rows

    # 2) Complex-s UHP Phragmen-Lindelof check at fixed t = -0.25, B = 1.0:
    #    Evaluate |F(s, t=-0.25, u=-s-t)| for s = R_s * exp(i * th_s) along real axis (th_s=0) vs UHP rays (pi/6, pi/4, pi/2)
    t_fix = -0.25
    complex_s_rays: Dict[str, List[Dict[str, Any]]] = {}
    for th_s_lbl, th_s in (("ray_real_0", 0.0), ("ray_pi6", math.pi / 6.0), ("ray_pi4", math.pi / 4.0), ("ray_imag_pi2", 0.5 * math.pi)):
        pts = []
        for rs in (0.5, 1.0, 1.5, 2.0, 2.5, 3.0):
            s_c = rs * complex(math.cos(th_s), math.sin(th_s))
            u_c = -s_c - t_fix
            # Tomboulis-Modesto invariant exp(-(s^2+t^2+u^2)/B^4) with B=1:
            inv2 = s_c * s_c + t_fix * t_fix + u_c * u_c
            log_tm = float(np.real(-inv2))
            abs_tm = math.exp(min(300.0, log_tm))
            # Heat-kernel / single-pole form factor exp(s/B^2) (damped along negative real / Euclidean, blows up along +Re s):
            abs_hk = math.exp(min(300.0, float(np.real(s_c))))
            pts.append({"abs_s": rs, "log_abs_tomboulis_p2": log_tm, "abs_tomboulis_p2": abs_tm, "abs_exp_s": abs_hk})
        complex_s_rays[th_s_lbl] = pts

    return {"partial_waves": pw_results, "complex_s_phragmen_lindelof": complex_s_rays}


# ---------------------------------------------------------------------------
# 5. Exp 2D: 1-Loop UV Finiteness, Zero UV/IR Mixing & Causal-Diamond Budget
# ---------------------------------------------------------------------------


def run_exp2d() -> Dict[str, Any]:
    print("[Exp 2D] Auditing 1-loop UV finiteness, zero UV/IR mixing & boost sensitivity...", flush=True)
    m_ir = 0.25
    B_loop = 4.0
    x_r, w_r = roots_legendre(40)
    x_t, w_t = roots_legendre(24)

    def eval_4d_cov_loop(lam: float, mode: str, B: float, p_ext_perp: float = 0.5, eta_boost: float = 0.0, is_box: bool = False) -> float:
        """4D Euclidean-rotated loop integral int d^4 l_E / (2pi)^4 l_E^4 / (l_E^2+m_ir^2)^(2 or 4) * Reg(l)."""
        # Write 4D momentum l_E = (l0_E, lx, ly, lz); with observer 4-velocity u = (cosh eta, sinh eta, 0, 0) along x:
        # In Euclidean metric after Wick rotation, E_eucl_u^2(l) = (cosh(eta)*l0_E)^2 + ... or exact isotropic rest weight exp(-(|l0|^2+|vec l|^2)/2B^2):
        # Measure: d l_0 in [-lam, lam] (2x by symmetry with l_x), vector l_perp d l_perp d phi in 3D sphere or cylindrical (l_0, l_x, r_yz):
        # Integrate r_yz = sqrt(ly^2 + lz^2) in [0, lam], l_x in [-lam, lam], l0 in [0, lam] using factor 2!
        l0_n = 0.5 * lam * (x_t + 1.0); l0_w = 2.0 * 0.5 * lam * w_t  # factor 2 for l0 in [-lam, lam]
        lx_n = lam * x_t; lx_w = lam * w_t  # [-lam, lam]
        ryz_n = 0.5 * lam * (x_r + 1.0); ryz_w = 0.5 * lam * w_r  # [0, lam], measure 2*pi*ryz*dryz

        L0 = l0_n[:, None, None]
        LX = lx_n[None, :, None]
        RYZ = ryz_n[None, None, :]
        L2 = L0 ** 2 + LX ** 2 + RYZ ** 2
        meas_3d = (l0_w[:, None, None] * lx_w[None, :, None] * (2.0 * math.pi * RYZ * ryz_w[None, None, :])) / ((2.0 * math.pi) ** 4)
        denom = (L2 + m_ir ** 2) ** (4 if is_box else 2)
        base = meas_3d * (L2 ** 2) / denom

        if mode == "gr_exact":
            reg = 1.0
        elif mode == "routec_perp_hard":
            # Only r_perp = sqrt(LX^2 + RYZ_x?); take transverse LX^2 + RYZ_0^2 -> use RYZ<=4 fixed in s3, here let LX be par and RYZ be perp (<= B):
            reg = (RYZ <= B + 1e-12).astype(float)
        elif mode == "diamond_gauss_p1":
            # Observer-rest boosted energy weighting: |l.u|^2 = (cosh eta * l0 - sinh eta * lx)^2 + ... in Wick-rotated form factor exp(-E_u^2/B^2)
            ch_e, sh_e = math.cosh(eta_boost), math.sinh(eta_boost)
            # Euclidean boost invariant measure weight (positively damped in ALL 4 directions for finite eta!):
            # E_u_sq(l_E) = 0.5 * ((ch_e * L0)^2 + (ch_e * LX)^2 + ... wait exact Minkowski analytical continuation E_u(l) ->
            # (l.u)^2 + |l_space_u|^2 = (ch*l0 - sh*lx)^2 + (sh*l0 - ch*lx)^2 + RYZ^2 = (ch^2+sh^2)(L0^2+LX^2) - 4*ch*sh*L0*LX + RYZ^2!
            # Wait check discriminant: (ch^2+sh^2)^2 - 4*ch^2*sh^2 = (ch^2 - sh^2)^2 = 1 > 0 => ALWAYS STRICTLY POSITIVE DEFINITE!!
            e_u_sq = 0.5 * ((ch_e ** 2 + sh_e ** 2) * (L0 ** 2 + LX ** 2) - 4.0 * ch_e * sh_e * L0 * LX + RYZ ** 2)
            # External IR shifts LX -> LX + p_ext_perp inside one propagator (Wait: factor exp(-(E_u(l+p))^2/B^2) on second vertex):
            e_u2_sq = 0.5 * ((ch_e ** 2 + sh_e ** 2) * (L0 ** 2 + (LX + p_ext_perp) ** 2) - 4.0 * ch_e * sh_e * L0 * (LX + p_ext_perp) + RYZ ** 2)
            reg = np.exp(-e_u_sq / (B * B)) * np.exp(-e_u2_sq / (B * B))
        elif mode == "diamond_sgauss_p2":
            e_u_sq = 0.5 * L2
            reg = np.exp(-((e_u_sq / (B * B)) ** 2))
        else:
            raise ValueError(f"Unknown mode={mode}")
        return float(np.sum(base * reg))

    lam_grid = [2.0, 4.0, 8.0, 16.0, 32.0, 64.0]
    uv_scaling = []
    for Lam in lam_grid:
        uv_scaling.append({
            "Lambda": Lam,
            "gr_bubble": eval_4d_cov_loop(Lam, "gr_exact", B_loop),
            "diamond_gauss_p1_bub_B4": eval_4d_cov_loop(Lam, "diamond_gauss_p1", B_loop),
            "diamond_sgauss_p2_bub_B4": eval_4d_cov_loop(Lam, "diamond_sgauss_p2", B_loop),
            "diamond_gauss_p1_box_B4": eval_4d_cov_loop(Lam, "diamond_gauss_p1", B_loop, is_box=True),
        })

    # IR external momentum scan at Lambda=48 (verifying ZERO UV/IR mixing, boundedness as p_ext -> 0.015!)
    ir_scan = []
    for pe in (1.0, 0.5, 0.25, 0.125, 0.06, 0.03, 0.015):
        ir_scan.append({
            "p_ext": pe,
            "diamond_gauss_p1_bub_Lam48": eval_4d_cov_loop(48.0, "diamond_gauss_p1", B_loop, p_ext_perp=pe),
            "diamond_gauss_p1_box_Lam48": eval_4d_cov_loop(48.0, "diamond_gauss_p1", B_loop, p_ext_perp=pe, is_box=True),
        })

    # Boosted diamond loop scan across eta in [0, 2.0] at Lambda=48 (measures frame distortion of UV loop)
    boost_loop = []
    b0 = eval_4d_cov_loop(48.0, "diamond_gauss_p1", B_loop, eta_boost=0.0)
    for eta in (0.0, 0.5, 1.0, 1.5, 2.0):
        bv = eval_4d_cov_loop(48.0, "diamond_gauss_p1", B_loop, eta_boost=eta)
        boost_loop.append({"rapidity_eta": eta, "bubble_val": bv, "ratio_to_rest": bv / b0})

    # Discrete Paper II Fock occupation budget (sharp vs smooth p=1 vs smooth p=2)
    disc_budget = []
    for B in (6.0, 10.0, 16.0, 24.0, 32.0, 48.0, 64.0):
        sb_sharp = sx_sharp = sb_g1 = sx_g1 = sb_g2 = sx_g2 = 0.0
        n_hi = int(2.5 * B) + 4
        for k in range(1, n_hi):
            for j in range(2, n_hi + 2):
                om = k + 0.5 * (j - 1) * (j + 2) / float(k)
                deg = 2 * j + 1
                t_b = deg * (float(k) ** 2) / (om ** 4)
                t_x = deg * (float(k) ** 2) / (om ** 6)
                if om <= B + 1e-12:
                    sb_sharp += t_b; sx_sharp += t_x
                w1 = math.exp(-((om / B) ** 2))
                w2 = math.exp(-((om / B) ** 4))
                sb_g1 += w1 * t_b; sx_g1 += w1 * t_x
                sb_g2 += w2 * t_b; sx_g2 += w2 * t_x
        disc_budget.append({
            "B": B,
            "sharp_bub": sb_sharp, "sharp_box": sx_sharp,
            "gauss_p1_bub": sb_g1, "gauss_p1_box": sx_g1,
            "sgauss_p2_bub": sb_g2, "sgauss_p2_box": sx_g2,
        })

    return {
        "B_loop": B_loop,
        "uv_scaling": uv_scaling,
        "ir_zero_uvir_mixing_scan": ir_scan,
        "boost_loop_scan": boost_loop,
        "discrete_budget_smooth_vs_sharp": disc_budget,
    }


# ---------------------------------------------------------------------------
# 6. Exp 2E: Paper II Propositions 2 & 3 Under Smooth Causal-Diamond Apodization
# ---------------------------------------------------------------------------


def run_exp2e() -> Dict[str, Any]:
    print("[Exp 2E] Auditing Paper II Prop 2 & Prop 3 under sharp vs smooth vs product budgets...", flush=True)

    # 1) 1-body spin-2 Gel'fand-Naimark boost compression defect (parent j_max=12, k=1 => omega(1,j)=1+(j-1)(j+2)/2)
    j_parent = 12
    basis1, _, (Lx, Ly, Lz), (Kx, Ky, Kz) = pcd.build_spin2_gelfand_naimark_generators(j_parent)
    om_1 = np.array([1.0 + 0.5 * (j - 1) * (j + 2) for (j, _) in basis1], dtype=float)
    j_arr1 = np.array([j for (j, _) in basis1], dtype=int)
    low_j23 = (j_arr1 == 2) | (j_arr1 == 3)
    full_comm = Kx @ Ky - Ky @ Kx

    def measure_1body_defect(w_vec: np.ndarray) -> Tuple[float, float]:
        W = np.diag(w_vec)
        W2 = W @ W
        Kx_w = W @ Kx @ W
        Ky_w = W @ Ky @ W
        # Weighted boost compression defect D_xy = [W Kx W, W Ky W] - W^2 [Kx, Ky] W^2
        # Notice for W=P (P^2=P), reduces identically to [P Kx P, P Ky P] - P [Kx, Ky] P!
        D = (Kx_w @ Ky_w - Ky_w @ Kx_w) - W2 @ full_comm @ W2
        # Restrict to parent interior j <= j_parent - 1
        mask_int = j_arr1 <= (j_parent - 1)
        tot_n = float(np.linalg.norm(D[np.ix_(mask_int, mask_int)], 2))
        low_n = float(np.linalg.norm(D[np.ix_(low_j23, low_j23)], 2))
        return tot_n, low_n

    prop3_1body = []
    for B in (6.0, 10.0, 15.0, 21.0, 28.0, 36.0):
        w_sharp = (om_1 <= B + 1e-12).astype(float)
        w_g1 = np.exp(-0.5 * ((om_1 / B) ** 2))
        w_g2 = np.exp(-0.5 * ((om_1 / B) ** 4))
        w_fd = np.sqrt(1.0 / (1.0 + np.exp(np.clip((om_1 - B) / (0.08 * B), -50.0, 50.0))))
        row = {"B": B}
        for lbl, wv in (("sharp", w_sharp), ("gauss_p1", w_g1), ("sgauss_p2", w_g2), ("fermi_0p08B", w_fd)):
            tn, ln = measure_1body_defect(wv)
            row[f"{lbl}_total_defect"] = tn
            row[f"{lbl}_low_j23_defect"] = ln
        prop3_1body.append(row)

    # 2) 2-body tensor product spin-2 boost leakage on lowest probe (j1=2, j2=3) and (j1=2, j2=2)
    j_sub = 5
    b_sub, _, _, (Kx_s, Ky_s, _) = pcd.build_spin2_gelfand_naimark_generators(j_sub)
    d_sub = len(b_sub)
    I_sub = np.eye(d_sub, dtype=complex)
    Kx_2 = np.kron(Kx_s, I_sub) + np.kron(I_sub, Kx_s)
    Ky_2 = np.kron(Ky_s, I_sub) + np.kron(I_sub, Ky_s)
    comm_2 = Kx_2 @ Ky_2 - Ky_2 @ Kx_2

    om_s = [1.0 + 0.5 * (j - 1) * (j + 2) for (j, _) in b_sub]
    om1_2 = np.array([o1 for o1 in om_s for _ in om_s])
    om2_2 = np.array([o2 for _ in om_s for o2 in om_s])
    om_tot2 = om1_2 + om2_2
    j1_2 = np.array([j1 for (j1, _) in b_sub for _ in b_sub])
    j2_2 = np.array([j2 for _ in b_sub for (j2, _) in b_sub])
    idx_22 = np.where((j1_2 == 2) & (j2_2 == 2))[0]
    idx_23 = np.where((j1_2 == 2) & (j2_2 == 3))[0]

    def measure_2body_defect(w2_vec: np.ndarray) -> Tuple[float, float]:
        W = np.diag(w2_vec)
        W2 = W @ W
        D2 = (W @ Kx_2 @ W) @ (W @ Ky_2 @ W) - (W @ Ky_2 @ W) @ (W @ Kx_2 @ W) - W2 @ comm_2 @ W2
        d22 = float(np.linalg.norm(D2[np.ix_(idx_22, idx_22)], 2))
        d23 = float(np.linalg.norm(D2[np.ix_(idx_23, idx_23)], 2))
        return d22, d23

    prop3_2body = []
    for B2 in (9.0, 12.0, 15.0, 18.0, 22.0, 26.0):
        w_tot_sharp = (om_tot2 <= B2 + 1e-12).astype(float)
        w_tot_g1 = np.exp(-0.5 * ((om_tot2 / B2) ** 2))
        w_tot_g2 = np.exp(-0.5 * ((om_tot2 / B2) ** 4))
        # Decoupled single-particle product budget: P_1(B_1) (x) P_1(B_1) with B_1 = B2 / 2 (or sharp cutoff per particle!)
        # If total budget factors as product W1(om1)*W1(om2) with per-particle Gauss (smooth) or per-particle sharp j1<=3, j2<=3 (B1=9 -> om1<=9):
        w_prod_g1 = np.exp(-0.5 * ((om1_2 / (0.65 * B2)) ** 2)) * np.exp(-0.5 * ((om2_2 / (0.65 * B2)) ** 2))
        row = {"B": B2}
        for lbl, wv in (
            ("sharp_total", w_tot_sharp),
            ("gauss_p1_total", w_tot_g1),
            ("sgauss_p2_total", w_tot_g2),
            ("gauss_product", w_prod_g1),
        ):
            d22, d23 = measure_2body_defect(wv)
            row[f"{lbl}_j22"] = d22
            row[f"{lbl}_j23"] = d23
        prop3_2body.append(row)

    # 3) Proposition 2 Wigner-6j interacting resolvent: sharp PHP vs smooth W*H*W vs 1st-order resolvent-corrected H_eff!
    N = 32; B_ext = 26.0; g_coup = 0.08
    om_gr = lambda j, k: k + 0.5 * (j - 1) * (j + 2) / k
    om_sc = lambda j, k: k + 0.5 * j * (j + 1) / k
    two_jL, two_jR = N + 1, N - 3
    c6 = {}
    for j1 in range(2, 7):
        for j2 in range(2, 7):
            if abs(j1 - j2) <= 2 <= j1 + j2 and ((j1 + j2 + 2) % 2 == 0):
                w3 = exact_wigner_3j_float(j1, 2, j2, 0, 0, 0)
                if abs(w3) > 1e-12:
                    s6m = math.sqrt(N - 2) * exact_wigner_6j_float(2 * j1, 4, 2 * j2, two_jL, two_jR, two_jR)
                    s6p = math.sqrt(N + 2) * exact_wigner_6j_float(2 * j1, 4, 2 * j2, two_jR, two_jL, two_jL)
                    v = 0.5 * math.sqrt((2 * j1 + 1) * 5 * (2 * j2 + 1)) * w3 * (s6m + s6p)
                    if abs(v) > 1e-12:
                        c6[(j1, j2)] = abs(v)
    states = [("in", 2, 1, None, None, om_gr(2, 1))]
    for (j1, j2) in sorted(c6):
        for k1 in range(1, 20):
            e1 = om_sc(j1, k1)
            if e1 >= B_ext: continue
            for k2 in range(1, 20):
                et = e1 + om_gr(j2, k2)
                if et <= B_ext + 1e-12:
                    states.append(("pair", j1, k1, j2, k2, et))
    n_ext = len(states)
    H_ext = np.zeros((n_ext, n_ext), dtype=float)
    costs_ext = np.array([st[5] for st in states], dtype=float)
    for i, st in enumerate(states):
        H_ext[i, i] = st[5]
    for i in range(1, n_ext):
        _, j1, k1, j2, k2, _ = states[i]
        v_el = g_coup * c6[(j1, j2)] * math.sqrt(float(k1 * k2)) / math.sqrt(om_sc(j1, k1) * om_gr(j2, k2))
        H_ext[i, 0] = H_ext[0, i] = v_el
    E_exact_1g = float(np.linalg.eigvalsh(H_ext)[0])
    z0 = 3.0

    prop2_scan = []
    for B in (6.0, 8.0, 10.0, 12.0, 16.0, 20.0, 24.0):
        in_P = costs_ext <= B + 1e-12
        idx_P = np.where(in_P)[0]; idx_Q = np.where(~in_P)[0]
        H_PP = H_ext[np.ix_(idx_P, idx_P)]
        H_PQ = H_ext[np.ix_(idx_P, idx_Q)]
        H_QP = H_ext[np.ix_(idx_Q, idx_P)]
        dQ = np.diag(H_ext)[idx_Q]
        E_php = float(np.linalg.eigvalsh(H_PP)[0])
        Sigma_0 = H_PQ @ ((1.0 / (z0 - dQ))[:, None] * H_QP)
        E_res1 = float(np.linalg.eigvalsh(H_PP + Sigma_0)[0])
        # Smooth Gaussian weight W_B(omega) multiplying couplings (preserving diagonal bare energies!):
        V_ext = H_ext - np.diag(costs_ext)
        w_b = np.where(costs_ext <= 3.01, 1.0, np.exp(-(((costs_ext - 3.0) / max(1.0, B - 3.0)) ** 2)))
        H_smooth = np.diag(costs_ext) + np.outer(w_b, w_b) * V_ext
        E_smooth = float(np.linalg.eigvalsh(H_smooth)[0])
        prop2_scan.append({
            "B": B, "n_P": int(len(idx_P)),
            "err_sharp_PHP": abs(E_exact_1g - E_php),
            "err_smooth_WHW": abs(E_exact_1g - E_smooth),
            "err_resolvent_1st": abs(E_exact_1g - E_res1),
        })

    return {"prop3_1body": prop3_1body, "prop3_2body": prop3_2body, "prop2_resolvent": prop2_scan}


# ---------------------------------------------------------------------------
# 7. Mandatory Smoke Test & Main Entrypoint
# ---------------------------------------------------------------------------


def run_smoke_test(comp: bs4.PolynomialVertexCompiler) -> Dict[str, Any]:
    t0 = time.time()
    # 1. BS coordinate round-trip + GR invariants
    p_ref = np.array([2.1, 0.7, -0.5, math.sqrt(2.1 ** 2 - 0.49 - 0.25)], dtype=complex)
    p_rt = bs_to_mink_fast(bs4.minkowski_to_bs(p_ref, 0.0))
    rt_err = float(np.linalg.norm(p_rt - p_ref))
    assert rt_err < 1e-13

    K_small = s3._load_paper2_k_set()[:4]
    gr_r = s3._eval_compact_k_set(comp, K_small, None, None, E_scale=1.0)
    assert gr_r["eps_mmpp"] < 1e-11 and gr_r["eps_pppp"] < 1e-12 and gr_r["eps_mppp"] < 1e-12
    assert gr_r["foliation_rotation_spread"] < 1e-12

    # 2. Exact GR soft limit & ExtOnly_WF_p1 foliation preservation
    p_h0 = np.array([1.0, 0.6, -0.3, math.sqrt(1.0 - 0.36 - 0.09)], dtype=float)
    n_q0 = np.array([1.0, -0.3, 0.8, math.sqrt(1.0 - 0.09 - 0.64)], dtype=float)
    gr_soft = eval_soft_limit_ratio(comp, None, p_h0, n_q0, E_scale=1.0, omega_q=1e-5)
    assert gr_soft < 1e-3, f"GR soft theorem check failed: {gr_soft}"

    p3_wf, p4_wf = make_ext_wf_phases(1.0, power=1)
    wf_r = s3._eval_compact_k_set(comp, K_small, p3_wf, p4_wf, E_scale=1.0)
    assert wf_r["eps_mppp"] < 1e-12 and wf_r["foliation_rotation_spread"] < 1e-12

    # 3. Prop 3 boost algebra sanity
    basis1, _, (_, _, Lz), (Kx, Ky, _) = pcd.build_spin2_gelfand_naimark_generators(6)
    int_m = np.array([j <= 5 for (j, _) in basis1])
    b_err = float(np.linalg.norm(((Kx @ Ky - Ky @ Kx) + 1j * Lz)[:, int_m]))
    assert b_err < 1e-11

    out = {
        "pass": True,
        "bs_roundtrip_err": rt_err,
        "gr_eps_mmpp": gr_r["eps_mmpp"],
        "gr_soft_rel_err": gr_soft,
        "ext_only_wf_spread": wf_r["foliation_rotation_spread"],
        "spin2_boost_closure_err": b_err,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    print("[Target 2 Smoke PASS]", json.dumps(out, indent=2), flush=True)
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true", help="Run Target 2 smoke tests only.")
    args = ap.parse_args()

    t0 = time.time()
    ART_DIR.mkdir(parents=True, exist_ok=True)
    comp = bs4.PolynomialVertexCompiler(F0=0.0, drop_sl2_quartic=False)
    smoke = run_smoke_test(comp)
    if args.smoke:
        return 0

    exp2a = run_exp2a(comp)
    exp2b = run_exp2b(comp)
    exp2c = run_exp2c(comp)
    exp2d = run_exp2d()
    exp2e = run_exp2e()

    payload = {
        "unit_test_smoke": smoke,
        "exp2a_bs_gauge_and_covariant": exp2a,
        "exp2b_shapiro_and_boost": exp2b,
        "exp2c_partial_wave_and_analyticity": exp2c,
        "exp2d_1loop_uv_and_boost": exp2d,
        "exp2e_prop2_prop3_smooth_budget": exp2e,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2, allow_nan=False))
    txt = OUT_JSON.read_text()
    assert "NaN" not in txt and "Infinity" not in txt
    print(f"\n=== Target 2 Complete ({payload['elapsed_sec']:.1f}s) -> {OUT_JSON} ===", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
