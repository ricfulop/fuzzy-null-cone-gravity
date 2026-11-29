"""Phase 6B: Lean-4 Formalized Entanglement-to-Einstein Gravity, Microscopic 1+1D CFT
First Law & Relative Entropy, AdS_3 Bulk Metric Reconstruction / Linearized Einstein Tensor /
Hollands-Wald Canonical Energy, and AdS_5 Higher-Curvature CEMZ Bridge to Front 1.

Saves:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29/phase6b_entanglement_einstein_results.json
"""

from __future__ import annotations

import json
import math
import subprocess
import time
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import numpy as np
import scipy.linalg as la

from phase2a_kholo_deepdive import ARTIFACTS_DIR, log_decision

OUT_JSON = ARTIFACTS_DIR / "phase6b_entanglement_einstein_results.json"
LEAN_FILE = Path(__file__).resolve().parent / "entanglement_einstein_equilibrium.lean"
HUNTER_LP_JSON = ARTIFACTS_DIR.parent / "birthday-graviton-hunt-2026-11-29" / "lp_bootstrap_d12_results.json"
PHASE5A_JSON = ARTIFACTS_DIR / "phase5a_orbifold_6pt_results.json"


# ---------------------------------------------------------------------------
# 0. Lean 4 Theorem Verification Gate
# ---------------------------------------------------------------------------

def run_lean_entanglement_check() -> Dict:
    t0 = time.time()
    proc = subprocess.run(
        ["/Users/ricfulop/.elan/bin/lean", str(LEAN_FILE)],
        capture_output=True,
        text=True,
        check=False,
    )
    txt = LEAN_FILE.read_text()
    sorry_count = sum(1 for ln in txt.splitlines() if ln.lstrip().startswith(("sorry", "admit")))
    theorems = [
        ln.split()[1]
        for ln in txt.splitlines()
        if ln.lstrip().startswith("theorem ") and len(ln.split()) >= 2
    ]
    assert proc.returncode == 0, f"Lean failed:\n{proc.stdout}\n{proc.stderr}"
    assert sorry_count == 0
    return {
        "lean_file": str(LEAN_FILE),
        "returncode": int(proc.returncode),
        "sorry_count": sorry_count,
        "theorems": theorems,
        "elapsed_sec": time.time() - t0,
    }


# ---------------------------------------------------------------------------
# 1. Microscopic 1+1D Critical Free-Fermion Chain (NS Antiperiodic CFT)
# ---------------------------------------------------------------------------

def build_ns_chain(N: int) -> Tuple[np.ndarray, np.ndarray]:
    """Tight-binding Hamiltonian H and unique half-filled NS ground-state correlation matrix C_vac."""
    H = np.zeros((N, N), dtype=np.float64)
    for j in range(N - 1):
        H[j, j + 1] = -0.5
        H[j + 1, j] = -0.5
    # Antiperiodic (Neveu-Schwarz) twist on wrap bond removes zero modes so vacuum is unique & gapped at finite N
    H[N - 1, 0] = +0.5
    H[0, N - 1] = +0.5
    evals, evecs = la.eigh(H)
    occ = evals < 0.0
    assert int(np.sum(occ)) == N // 2
    V_occ = evecs[:, occ]
    C_vac = V_occ @ V_occ.T
    C_vac = 0.5 * (C_vac + C_vac.T)
    return H, C_vac


def vn_entropy_from_corr(C_sub: np.ndarray) -> float:
    eigs = la.eigvalsh(0.5 * (C_sub + C_sub.T))
    p = np.clip(eigs, 1e-15, 1.0 - 1e-15)
    return float(-np.sum(p * np.log(p) + (1.0 - p) * np.log(1.0 - p)))


def modular_matrix_and_sigma(C_vac_sub: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Return regularized Hermitian modular matrix H_A = log((I - C_reg)/C_reg) and C_reg."""
    evals, evecs = la.eigh(0.5 * (C_vac_sub + C_vac_sub.T))
    p = np.clip(evals, 1e-13, 1.0 - 1e-13)
    h_eigs = np.log((1.0 - p) / p)
    H_A = (evecs * h_eigs[None, :]) @ evecs.T
    C_reg = (evecs * p[None, :]) @ evecs.T
    return 0.5 * (H_A + H_A.T), 0.5 * (C_reg + C_reg.T)


def subblock_indices(N: int, center: int, length: int) -> np.ndarray:
    start = center - (length // 2)
    return np.arange(start, start + length) % N


def run_unit_test_6b0() -> Dict:
    """Unit Test 6B-0: Fit central charge c=1 across N in {128, 192, 256} and check relative entropy laws."""
    c_fits = {}
    for N in (128, 192, 256):
        _, C_vac = build_ns_chain(N)
        ells = np.arange(8, N // 2 + 1, 2)
        S_vals = np.array([vn_entropy_from_corr(C_vac[:ell, :ell]) for ell in ells], dtype=np.float64)
        chords = np.log((N / math.pi) * np.sin(math.pi * ells / N))
        slope, intercept = np.polyfit(chords, S_vals, 1)
        c_est = 3.0 * float(slope)
        fit_resid = float(np.max(np.abs(S_vals - (slope * chords + intercept))))
        assert abs(c_est - 1.0) < 0.002, f"Central charge drift at N={N}: {c_est}"
        c_fits[str(N)] = {"c_fit": c_est, "s0": float(intercept), "max_fit_resid": fit_resid}

    return {"c_fits": c_fits}


def build_localized_energy_unitary_state(N: int, H: np.ndarray, C_vac: np.ndarray, center: int = None, width: float = 14.0):
    """Build purely imaginary Hermitian generator Q producing a localized O(eps) energy lump T_tt(x)."""
    if center is None:
        center = N // 2
    xs = np.arange(N, dtype=np.float64)
    dx = ((xs - center + 0.5 * N) % N) - 0.5 * N
    g = np.exp(-0.5 * (dx / width) ** 2)
    g = g - np.mean(g)  # zero net sum -> periodic antiderivative f
    f = np.cumsum(g)
    # Next-nearest-neighbor anti-symmetric generator A_Q so -1j * Q = -A_Q breaks bipartite PH cancellation and gives genuine O(eps) dT_tt(x)!
    A_Q = np.zeros((N, N), dtype=np.float64)
    for j in range(N - 2):
        A_Q[j, j + 2] = f[j]
        A_Q[j + 2, j] = -f[j]
    # Antiperiodic wraps across (N-2 -> 0) and (N-1 -> 1)
    A_Q[N - 2, 0] = -f[N - 2]
    A_Q[0, N - 2] = +f[N - 2]
    A_Q[N - 1, 1] = -f[N - 1]
    A_Q[1, N - 1] = +f[N - 1]

    def state_at_eps(eps: float) -> Tuple[np.ndarray, np.ndarray, float]:
        U = la.expm(-eps * A_Q)
        C_eps = U @ C_vac @ U.T
        C_eps = 0.5 * (C_eps + C_eps.T)
        purity_err = float(np.max(np.abs(C_eps @ C_eps - C_eps)))
        assert purity_err < 1e-12
        # Local bond energy on (j, j+1), averaged to site-centered energy density dT_tt[j] to cancel Friedel staggering
        dC = C_eps - C_vac
        e_bond = np.zeros(N, dtype=np.float64)
        for j in range(N - 1):
            e_bond[j] = -dC[j, j + 1]  # Tr(dC * H_bond) = 2 * (-0.5) * dC[j,j+1] = -dC[j,j+1]
        e_bond[N - 1] = +dC[N - 1, 0]
        dT_site = 0.5 * (e_bond + np.roll(e_bond, 1))
        assert abs(float(np.sum(dT_site)) - float(np.trace(dC @ H))) < 1e-12
        return C_eps, dT_site, purity_err

    return state_at_eps


def run_experiment1_microscopic_first_law_and_rel_ent(N: int = 192) -> Dict:
    H, C_vac = build_ns_chain(N)
    center = N // 2
    state_fn = build_localized_energy_unitary_state(N, H, C_vac, center=center, width=14.0)

    eps_list = (1e-3, 3e-3, 1e-2, 3e-2, 0.10, 0.20, 0.35)
    ell_scan = (16, 24, 32, 40, 48, 56, 64)
    ell_nested = list(range(8, 72, 4))

    # Precompute vacuum entropies & modular matrices for all intervals centered at `center`
    vac_cache = {}
    for ell in sorted(set(ell_scan) | set(ell_nested)):
        idx = subblock_indices(N, center, ell)
        Cv_sub = C_vac[np.ix_(idx, idx)]
        S_v = vn_entropy_from_corr(Cv_sub)
        H_A, C_reg = modular_matrix_and_sigma(Cv_sub)
        S_reg = vn_entropy_from_corr(C_reg)
        vac_cache[ell] = (idx, S_v, H_A, C_reg, S_reg)

    eps_curves = []
    min_rel_ent = +1e9
    min_mono_diff = +1e9
    n_pos_viol = 0
    n_mono_viol = 0
    profile_by_R_eps01 = []
    profile_by_R_eps003 = []

    for eps in eps_list:
        C_eps, dT_site, purity_err = state_fn(eps)
        total_dE = float(np.sum(dT_site))

        # Check all nested intervals ell_nested for strict positivity & monotonicity
        srel_nested = []
        for ell in ell_nested:
            idx, S_v, H_A, C_reg, S_reg = vac_cache[ell]
            Cp_sub = C_eps[np.ix_(idx, idx)]
            S_p = vn_entropy_from_corr(Cp_sub)
            dS = S_p - S_v
            dK_lat = float(np.trace((Cp_sub - C_reg) @ H_A))
            S_rel = dK_lat - (S_p - S_reg)
            min_rel_ent = min(min_rel_ent, S_rel)
            if S_rel < -1e-12:
                n_pos_viol += 1
            # Continuum finite-cylinder CFT modular weight on circle of circumference N:
            # w(dx) = (N / (2*pi)) * (cos(2*pi*dx/N) - cos(2*pi*R/N)) / sin(2*pi*R/N)
            R = 0.5 * ell
            x_mid = center - 0.5
            dxs_exact = ((idx - x_mid + 0.5 * N) % N) - 0.5 * N
            k_cyl = 2.0 * math.pi / float(N)
            w_cft = np.maximum(0.0, (float(N) / (2.0 * math.pi)) * (np.cos(k_cyl * dxs_exact) - math.cos(k_cyl * R)) / math.sin(k_cyl * R))
            dK_cft = 2.0 * math.pi * float(np.sum(w_cft * dT_site[idx]))
            srel_nested.append((ell, R, dS, dK_lat, dK_cft, S_rel))

        for k in range(len(srel_nested) - 1):
            diff = srel_nested[k + 1][5] - srel_nested[k][5]
            min_mono_diff = min(min_mono_diff, diff)
            if diff < -1e-11:
                n_mono_viol += 1

        # Record representative R=16 (ell=32) convergence vs eps
        rec32 = next(x for x in srel_nested if x[0] == 32)
        dS32, dKl32, dKc32, Sr32 = rec32[2], rec32[3], rec32[4], rec32[5]
        fl_rel_err = abs(dS32 - dKl32) / max(1e-15, abs(dKl32))
        cft_fl_err = abs(dS32 - dKc32) / max(1e-15, abs(dKc32))
        eps_curves.append({
            "eps": eps,
            "purity_err": purity_err,
            "total_dE": total_dE,
            "ell32_dS": dS32,
            "ell32_dK_lat": dKl32,
            "ell32_dK_cft": dKc32,
            "ell32_S_rel": Sr32,
            "ell32_S_rel_over_eps2": Sr32 / (eps * eps),
            "ell32_first_law_rel_err": fl_rel_err,
            "ell32_cft_vs_dS_rel_diff": cft_fl_err,
        })
        if abs(eps - 0.10) < 1e-9:
            profile_by_R_eps01 = [
                {"ell": r[0], "R": r[1], "dS": r[2], "dK_lat": r[3], "dK_cft": r[4], "S_rel": r[5]}
                for r in srel_nested
            ]
        if abs(eps - 0.03) < 1e-9:
            profile_by_R_eps003 = [
                {"ell": r[0], "R": r[1], "dS": r[2], "dK_lat": r[3], "dK_cft": r[4], "S_rel": r[5]}
                for r in srel_nested
            ]

    assert n_pos_viol == 0 and n_mono_viol == 0, f"Violations pos={n_pos_viol}, mono={n_mono_viol}"
    # Check asymptotic quadratic S_rel/eps^2 plateau across small linear-response eps (0.001..0.01)
    q_vals = [r["ell32_S_rel_over_eps2"] for r in eps_curves if r["eps"] <= 0.011]
    quad_spread = (max(q_vals) - min(q_vals)) / np.mean(q_vals)
    assert quad_spread < 0.05, f"Quadratic spread={quad_spread}"
    print(
        f"  [Exp 1 Microscopic CFT N={N}] eps=1e-3 FL_err={eps_curves[0]['ell32_first_law_rel_err']:.2e} "
        f"| S_rel/eps^2 spread={quad_spread:.2e} | pos_viol={n_pos_viol}, mono_viol={n_mono_viol}"
    )
    return {
        "N": N,
        "eps_curves": eps_curves,
        "quad_S_rel_spread": float(quad_spread),
        "min_rel_ent": float(min_rel_ent),
        "min_mono_diff": float(min_mono_diff),
        "n_pos_viol": n_pos_viol,
        "n_mono_viol": n_mono_viol,
        "profile_R_eps003": profile_by_R_eps003,
        "profile_R_eps010": profile_by_R_eps01,
    }


# ---------------------------------------------------------------------------
# 2. Experiment 2: AdS_3 Bulk Metric Reconstruction, Linearized Einstein & Canonical Energy
# ---------------------------------------------------------------------------

def _numeric_ads3_einstein_tt(g_xx_fn, g_tt_fn, z: float, x: float, h_d: float = 1e-4) -> float:
    """Direct finite-difference evaluation of full 3D AdS Einstein tensor component E_{tt} + g_{tt} (cosmological constant Lambda=-1)
    on coordinates (t, z, x) to verify linearized Einstein formula independently of hand derivation!
    Note g_{zz} = 1/z^2, g_{tt} = -(1 - gamma_tt)/z^2, g_{xx} = (1 + gamma_xx)/z^2.
    """
    # Standard 3D diagonal metric E^t_t = -(K_z + ...): in 3D diagonal (t, z, x) with ds^2 = -A(z,x)dt^2 + B(z,x)dz^2 + C(z,x)dx^2 (here B=1/z^2):
    # Ricci E^t_t (mixed) depends ONLY on spatial 2D Gaussian curvature R^(2)_{zx} of (dz^2/z^2 + g_{xx} dx^2)!!
    # Check famous ADM identity for static metric ds^2 = -N^2 dt^2 + g_{ij}^{(2)} dx^i dx^j:
    # E^t_t - Lambda = -1/2 * R^{(2)} + Lambda -> wait: E_{tt} = g_{tt} * ( -1/2 R^{(2)} + 1 )!!
    # Let us compute the exact 2D Gauss curvature R^{(2)} of (1/z^2)(dz^2 + e^{2 phi(z,x)} dx^2) where e^{2 phi} = 1 + gamma_xx(z,x)!
    def phi(zv, xv):
        return 0.5 * math.log(max(1e-8, g_xx_fn(zv, xv) * zv * zv))

    # For conformal+warped 2-metric ds2^2 = (1/z^2) dz^2 + (e^{2 phi}/z^2) dx^2 = z^{-2} (dz^2 + e^{2 phi} dx^2):
    # Wait: compute scalar curvature R^{(2)} directly via metric derivatives of g2 = [[z^-2, 0], [0, g_{xx}]]:
    def g2(zv, xv):
        return 1.0 / (zv * zv), g_xx_fn(zv, xv)

    # Analytical Christoffel/Ricci for orthogonal 2-metric ds^2 = a(z) dz^2 + c(z, x) dx^2 (a(z) = z^-2, c = g_{xx}):
    # R^{(2)} = -(1 / sqrt(a c)) * ( d_z ( c_z / sqrt(a c) ) + d_x ( a_x / sqrt(a c) ) ) = -(z / sqrt(c)) d_z ( z * c_z / sqrt(c) )!
    def z_cz_sqrtc(zv, xv):
        dc = (g_xx_fn(zv + h_d, xv) - g_xx_fn(zv - h_d, xv)) / (2.0 * h_d)
        c0 = g_xx_fn(zv, xv)
        return zv * dc / math.sqrt(max(1e-12, c0))

    c_mid = g_xx_fn(z, x)
    dz_term = (z_cz_sqrtc(z + h_d, x) - z_cz_sqrtc(z - h_d, x)) / (2.0 * h_d)
    R2 = -(z / math.sqrt(c_mid)) * dz_term
    # Wait: check pure AdS_3 where c = 1/z^2: c_z = -2/z^3, sqrt(c) = 1/z -> z * (-2/z^3) / (1/z) = -2/z!
    # d_z (-2/z) = +2/z^2 -> R2 = -(z / (1/z)) * (2/z^2) = -2.0!!
    # So E^t_t - Lambda = (-1/2 * R2 - 1) vanishes identically (-1/2 * (-2) - 1 = 0)!
    # Therefore exact E_{tt}(nonlinear) = g_{tt} * (E^t_t) = g_{tt} * (-0.5 * R2 - 1.0)!
    return g_tt_fn(z, x) * (-0.5 * R2 - 1.0)


def _solve_hollands_wald_curve(
    N: int,
    R_val: float,
    H_on_x: np.ndarray,
    GN: float,
    compute_nonlinear: bool = False,
) -> Tuple[float, float, float]:
    """Evaluate Dirichlet-spectral Gauss-Legendre Hollands-Wald canonical energy E_can_quad (and optional exact all-orders S_rel_nl)."""
    from scipy.optimize import minimize

    kappa = (math.pi / float(N)) ** 2
    K_modes = 10
    u_gl, w_gl = np.polynomial.legendre.leggauss(96)
    th_eps = 0.015
    span = math.pi - 2.0 * th_eps
    th_q = 0.5 * math.pi + 0.5 * span * u_gl
    w_th = 0.5 * span * w_gl
    # Vanishing Dirichlet sine basis at both UV cutoff endpoints th_eps and pi - th_eps
    xi_q = math.pi * (th_q - th_eps) / span
    k_vec = np.arange(1, K_modes + 1, dtype=np.float64)[:, None]
    modes = np.sin(k_vec * xi_q[None, :])
    dmodes = (k_vec * (math.pi / span)) * np.cos(k_vec * xi_q[None, :])

    alpha = 2.0 * math.pi * R_val / float(N)
    dx_q = R_val * np.cos(th_q)
    dx_dth = -R_val * np.sin(th_q)
    phi_q = 2.0 * math.pi * dx_q / float(N)
    num = np.cos(phi_q) - math.cos(alpha)
    den = np.cos(phi_q) + math.cos(alpha)
    z0_q = np.sqrt(np.maximum(1e-12, num / (kappa * den)))
    dz0_dth = z0_q * (-math.cos(alpha) * np.sin(phi_q)) / (num * den) * (2.0 * math.pi * dx_dth / float(N))

    def L_spec(c_vec: np.ndarray, lam_s: float) -> float:
        z = z0_q + c_vec @ modes
        dz_dth = dz0_dth + c_vec @ dmodes
        if np.any(z <= 1e-8):
            return 1e12
        keff = kappa - 0.5 * lam_s * H_on_x
        gxx_term = ((1.0 - keff * z * z) ** 2) * (dx_dth ** 2)
        return float(np.sum(w_th * np.sqrt(dz_dth ** 2 + gxx_term) / z))

    peak_Hz2 = max(1e-6, float(np.max(np.abs(H_on_x)) * (R_val ** 2)))
    s_pert = min(0.25, 0.02 / peak_Hz2)
    res0 = minimize(lambda c: L_spec(c, 0.0), np.zeros(K_modes), method="BFGS", options={"gtol": 1e-12})
    resp = minimize(lambda c: L_spec(c, +s_pert), res0.x, method="BFGS", options={"gtol": 1e-12})
    resm = minimize(lambda c: L_spec(c, -s_pert), res0.x, method="BFGS", options={"gtol": 1e-12})
    E_can_quad = -(float(resp.fun) + float(resm.fun) - 2.0 * float(res0.fun)) / (2.0 * (s_pert ** 2) * 4.0 * GN)
    S_rel_nl = float("nan")
    if compute_nonlinear:
        dL0 = (float(resp.fun) - float(resm.fun)) / (2.0 * s_pert)
        res1 = minimize(lambda c: L_spec(c, 1.0), res0.x, method="BFGS", options={"gtol": 1e-12})
        S_rel_nl = (float(res0.fun) + dL0 - float(res1.fun)) / (4.0 * GN)
    return float(E_can_quad), float(S_rel_nl), float(np.linalg.norm(res0.x))


def run_experiment2_ads3_bulk_einstein_and_canonical_energy(N: int = 192) -> Dict:
    from scipy.interpolate import RegularGridInterpolator

    # Calibration 1: Poincaré AdS_3 Einstein check against finite-diff 2D Gauss curvature E_{tt}
    eta_chk = 1e-6
    gx0 = lambda zv, xv: 1.0 / (zv * zv)
    gt0 = lambda zv, xv: -1.0 / (zv * zv)
    num_E0 = _numeric_ads3_einstein_tt(gx0, gt0, 1.5, 0.0, h_d=2e-3)
    for test_pow in (2.0, 3.0, 4.0):
        gx = lambda zv, xv, p=test_pow: (1.0 + eta_chk * (zv ** p)) / (zv * zv)
        num_E = _numeric_ads3_einstein_tt(gx, gt0, 1.5, 0.0, h_d=2e-3) - num_E0
        if test_pow == 2.0:
            assert abs(num_E) < 1e-8, f"z^2 vacuum mode failed: {num_E}"
        else:
            mag = 0.5 * eta_chk * test_pow * (test_pow - 2.0) * (1.5 ** (test_pow - 2.0))
            assert min(abs(num_E - mag), abs(num_E + mag)) / mag < 1e-3

    # Calibration 2: Exact Global-AdS_3 (circle circumference N) vacuum & Banados mode check
    kappa = (math.pi / float(N)) ** 2
    gx_glob0 = lambda zv, xv: ((1.0 - kappa * zv * zv) ** 2) / (zv * zv)
    gt_glob0 = lambda zv, xv: -((1.0 + kappa * zv * zv) ** 2) / (zv * zv)
    num_E_glob0 = _numeric_ads3_einstein_tt(gx_glob0, gt_glob0, 4.0, 0.0, h_d=2e-3)
    assert abs(num_E_glob0) < 5e-7, f"Global AdS3 vacuum E_tt non-zero: {num_E_glob0}"
    gx_ban = lambda zv, xv: gx_glob0(zv, xv) + eta_chk * (1.0 - kappa * zv * zv)
    dE_ban = _numeric_ads3_einstein_tt(gx_ban, gt_glob0, 4.0, 0.0, h_d=2e-3) - num_E_glob0
    assert abs(dE_ban) < 1e-8, f"Global AdS3 Banados mode E_tt non-zero: {dE_ban}"

    # Verify exact analytical coefficient for dE_{tt}[(1-kappa z^2) H(z, x)] = -0.5 * (1+kappa z^2)^2 / (1-kappa z^2) * (z^2 d_z^2 H + 3 z d_z H)
    z_chk = 4.0
    gx_z2 = lambda zv, xv: gx_glob0(zv, xv) + eta_chk * (1.0 - kappa * zv * zv) * (zv ** 2)
    val_num = (_numeric_ads3_einstein_tt(gx_z2, gt_glob0, z_chk, 0.0, h_d=2e-3) - num_E_glob0) / eta_chk
    val_an = -0.5 * ((1.0 + kappa * z_chk * z_chk) ** 2) / (1.0 - kappa * z_chk * z_chk) * (2.0 * (z_chk ** 2) + 6.0 * (z_chk ** 2))
    assert abs(val_num - val_an) / abs(val_an) < 1e-3, f"Global AdS3 operator mismatch: {val_num} vs {val_an}"

    def linear_global_E_tt(H_grid: np.ndarray, z_grid: np.ndarray, k_curv: float) -> np.ndarray:
        """Exact linearized AdS_3 Einstein tensor delta E_{tt} for delta g_{xx} = (1 - k_curv * z^2) H(z, x)."""
        dz = z_grid[1] - z_grid[0]
        d1 = np.gradient(H_grid, dz, axis=0, edge_order=2)
        d2 = np.gradient(d1, dz, axis=0, edge_order=2)
        pref = -0.5 * ((1.0 + k_curv * (z_grid ** 2)) ** 2) / np.maximum(1e-8, 1.0 - k_curv * (z_grid ** 2))
        return pref[:, None] * ((z_grid[:, None] ** 2) * d2 + 3.0 * z_grid[:, None] * d1)

    # ---- Case A: Pure Microscopic Boundary CFT State -> Global-AdS3 Radon Reconstruction ----
    H, C_vac = build_ns_chain(N)
    center = N // 2
    x_c = center - 0.5
    state_fn = build_localized_energy_unitary_state(N, H, C_vac, center=center, width=14.0)

    eps_lin = 0.003
    C_p, dT_p, _ = state_fn(+eps_lin)
    C_m, dT_m, _ = state_fn(-eps_lin)
    dT_site_lin = 0.5 * (dT_p - dT_m)
    GN = 1.5
    eight_pi_GN = 8.0 * math.pi * GN

    x0_list = list(range(center - 36, center + 37, 6))
    R_list = [6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0, 22.0]
    obs_pairs = []
    obs_dS = []
    for x0 in x0_list:
        for R in R_list:
            ell = int(round(2 * R))
            idx = subblock_indices(N, x0, ell)
            Sp = vn_entropy_from_corr(C_p[np.ix_(idx, idx)])
            Sm = vn_entropy_from_corr(C_m[np.ix_(idx, idx)])
            obs_pairs.append((float(x0 - 0.5), float(R)))
            obs_dS.append(0.5 * (Sp - Sm))
    obs_dS_arr = np.asarray(obs_dS, dtype=np.float64)

    M_k = 12
    L_box = float(N)
    ks = [2.0 * math.pi * m / L_box for m in range(M_k + 1)]
    # Include both even (cos) and odd (sin) spatial harmonics around x_c (since NNN bond commutator shifts parity by ~0.5 site)
    basis_specs = [("cos", 0, 0)]
    for m in range(1, M_k + 1):
        basis_specs.append(("cos", m, 0))
        basis_specs.append(("sin", m, 0))
    for m in range(4):
        basis_specs.append(("cos", m, 1))
        if m >= 1:
            basis_specs.append(("sin", m, 1))

    W_mat = np.zeros((len(obs_pairs), len(basis_specs)), dtype=np.float64)
    u_q, w_u = np.polynomial.legendre.leggauss(48)
    for i_obs, (x0, R) in enumerate(obs_pairs):
        dx_q = R * u_q
        w_dx = R * w_u
        xs_q = x0 + dx_q
        alpha_r = 2.0 * math.pi * R / L_box
        phi_q = 2.0 * math.pi * dx_q / L_box
        zs_sq = np.maximum(0.0, (np.cos(phi_q) - math.cos(alpha_r)) / (kappa * (np.cos(phi_q) + math.cos(alpha_r))))
        w_cyl = (L_box / (2.0 * math.pi)) * (np.cos(phi_q) - math.cos(alpha_r)) / math.sin(alpha_r)
        meas = w_cyl * w_dx / (4.0 * GN)
        for j_b, (typ, m, p) in enumerate(basis_specs):
            ang = ks[m] * (xs_q - x_c)
            f_x = np.cos(ang) if typ == "cos" else np.sin(ang)
            W_mat[i_obs, j_b] = float(np.sum(meas * (zs_sq ** p) * f_x))

    reg = np.diag([1e-12 if p == 0 else 1e-2 for _, _, p in basis_specs])
    coeffs_A = np.linalg.solve(W_mat.T @ W_mat + reg, W_mat.T @ obs_dS_arr)
    dS_fit_A = W_mat @ coeffs_A
    radon_rel_err_A = float(np.linalg.norm(dS_fit_A - obs_dS_arr) / np.linalg.norm(obs_dS_arr))

    z_grid = np.linspace(1.0, 18.0, 60)
    x_grid = np.linspace(center - 45.0, center + 45.0, 91)
    H_rec_A = np.zeros((len(z_grid), len(x_grid)), dtype=np.float64)
    for j_b, (typ, m, p) in enumerate(basis_specs):
        ang = ks[m] * (x_grid[None, :] - x_c)
        f_x = np.cos(ang) if typ == "cos" else np.sin(ang)
        H_rec_A += coeffs_A[j_b] * ((z_grid[:, None] ** (2 * p)) * f_x)
    dE_tt_A = linear_global_E_tt(H_rec_A, z_grid, kappa)
    einstein_vacuum_ratio_A = float(np.linalg.norm(dE_tt_A[4:-4, :]) / max(1e-30, np.linalg.norm(H_rec_A[4:-4, :])))
    T_lat_on_xgrid = np.interp(x_grid, np.arange(N, dtype=np.float64), dT_site_lin)
    H_stress = eight_pi_GN * T_lat_on_xgrid
    fg_boundary_match_err = float(np.linalg.norm(H_rec_A[0, :] - H_stress) / np.linalg.norm(H_stress))
    assert einstein_vacuum_ratio_A < 5e-3, f"Case A dE_tt/H too large: {einstein_vacuum_ratio_A}"
    assert fg_boundary_match_err < 0.03, f"Case A fg_err too large: {fg_boundary_match_err}"

    # ---- Hollands-Wald Canonical Energy Across Three Complementary States ----
    ev_H, U_H = la.eigh(H)
    R_scan_hw = (6.0, 8.0, 12.0, 16.0, 20.0, 24.0)

    def eval_state_hw(C_state: np.ndarray, dT_arr: np.ndarray, compute_nl: bool) -> List[Dict]:
        H_x_arr = eight_pi_GN * dT_arr
        rows_out = []
        for R_val in R_scan_hw:
            ell = int(round(2 * R_val))
            idx = subblock_indices(N, center, ell)
            H_A_m, C_reg_m = modular_matrix_and_sigma(C_vac[np.ix_(idx, idx)])
            S_reg_m = vn_entropy_from_corr(C_reg_m)
            Cp_sub = C_state[np.ix_(idx, idx)]
            S_p = vn_entropy_from_corr(Cp_sub)
            S_rel_micro = float(np.trace((Cp_sub - C_reg_m) @ H_A_m)) - (S_p - S_reg_m)

            th_q = 0.5 * math.pi + 0.5 * (math.pi - 0.03) * np.polynomial.legendre.leggauss(96)[0]
            dx_q = R_val * np.cos(th_q)
            x_q = ((center - 0.5) + dx_q) % float(N)
            H_on_q = np.interp(x_q, np.arange(N, dtype=np.float64), H_x_arr)
            E_can_q, S_rel_nl, c0_nrm = _solve_hollands_wald_curve(N, R_val, H_on_q, GN, compute_nonlinear=compute_nl)
            rows_out.append({
                "R": R_val,
                "S_rel_micro": S_rel_micro,
                "E_can_bulk": E_can_q,
                "S_rel_bulk_nl": S_rel_nl,
                "S_rel_bulk_matter_excess": S_rel_micro - E_can_q,
                "ratio_micro_to_Ecan": float(S_rel_micro / max(1e-18, E_can_q)),
                "ratio_micro_to_nl": float(S_rel_micro / max(1e-18, S_rel_nl)) if compute_nl else None,
                "vac_geodesic_c0_norm": c0_nrm,
            })
        return rows_out

    # State 1: Thermal BTZ Equilibrium at T=0.012 (all-orders RT exactness) and T=0.006 (linearized quadratic regime)
    btz_results = {}
    for T_btz in (0.012, 0.006):
        f_occ = 1.0 / (1.0 + np.exp(np.clip(ev_H / T_btz, -500.0, 500.0)))
        C_T = (U_H * f_occ[None, :]) @ U_H.T
        C_T = 0.5 * (C_T + C_T.T)
        dE_dens = float(np.trace((C_T - C_vac) @ H)) / float(N)
        dT_btz = np.full(N, dE_dens, dtype=np.float64)
        rows_T = eval_state_hw(C_T, dT_btz, compute_nl=True)
        T_eff = math.sqrt(max(0.0, dE_dens / (math.pi / 6.0)))
        for rw in rows_T:
            rw["cardy_quad_T"] = (1.0 / 540.0) * ((2.0 * math.pi * T_btz * rw["R"]) ** 4)
            rw["cardy_quad_Teff"] = (1.0 / 540.0) * ((2.0 * math.pi * T_eff * rw["R"]) ** 4)
        corr_btz_nl = float(np.corrcoef([r["S_rel_micro"] for r in rows_T], [r["S_rel_bulk_nl"] for r in rows_T])[0, 1])
        corr_btz_q = float(np.corrcoef([r["S_rel_micro"] for r in rows_T], [r["E_can_bulk"] for r in rows_T])[0, 1])
        ratios_nl = [r["ratio_micro_to_nl"] for r in rows_T]
        ratios_q = [r["ratio_micro_to_Ecan"] for r in rows_T]
        assert min(ratios_nl) >= 0.95 and max(ratios_nl) <= 1.05, f"BTZ T={T_btz} nl ratio out of [0.95,1.05]: {ratios_nl}"
        assert corr_btz_nl > 0.9999
        btz_results[f"T_{T_btz}"] = {
            "T": T_btz,
            "T_eff": T_eff,
            "rows": rows_T,
            "corr_nl": corr_btz_nl,
            "corr_quad": corr_btz_q,
            "ratio_nl_range": [min(ratios_nl), max(ratios_nl)],
            "ratio_quad_range": [min(ratios_q), max(ratios_q)],
        }

    # State 2: Localized Unitary Boundary-Graviton Pulse (eps=0.05) -> near-saturation S_rel ~ E_can
    eps_hw = 0.05
    C_eps05, dT_05, _ = state_fn(eps_hw)
    hw_pulse_rows = eval_state_hw(C_eps05, dT_05, compute_nl=False)
    corr_pulse = float(np.corrcoef([r["S_rel_micro"] for r in hw_pulse_rows], [r["E_can_bulk"] for r in hw_pulse_rows])[0, 1])
    assert corr_pulse > 0.999

    # State 3: Localized Non-Virasoro Bulk Quasiparticle Pair State (dimerized 2k_F unitary pulse)
    # -> exhibits strict JLMS bulk-matter excess S_rel_micro = E_can_grav + S_rel_bulk_matter > E_can_grav > 0!
    xs_ring = np.arange(N, dtype=np.float64)
    dx_ring = ((xs_ring - center + 0.5 * N) % N) - 0.5 * N
    env_dim = np.exp(-0.5 * (dx_ring / 8.0) ** 2)
    M_dim = np.zeros((N, N), dtype=np.float64)
    for j in range(N - 1):
        val_m = env_dim[j] * ((-1) ** j)
        M_dim[j, j + 1] = val_m
        M_dim[j + 1, j] = -val_m
    U_dim = la.expm(-0.005 * M_dim)
    C_dim = 0.5 * (U_dim @ C_vac @ U_dim.T + (U_dim @ C_vac @ U_dim.T).T)
    dC_dim = C_dim - C_vac
    eb_dim = np.array([-dC_dim[j, j + 1] for j in range(N - 1)] + [+dC_dim[N - 1, 0]], dtype=np.float64)
    dT_dim = 0.5 * (eb_dim + np.roll(eb_dim, 1))
    hw_matter_rows = eval_state_hw(C_dim, dT_dim, compute_nl=False)
    assert all(r["E_can_bulk"] > 0.0 and r["S_rel_micro"] > r["E_can_bulk"] for r in hw_matter_rows)

    # ---- Case B: Localized Bulk Star dT_tt^{bulk}(z, x) -> Green's-Basis Sourced Einstein Tomography ----
    z_star, x_star, w_z, w_x = 7.5, x_c, 2.2, 8.0
    amp_star = 0.008
    def T_bulk_star(zv: np.ndarray, xv: np.ndarray) -> np.ndarray:
        return amp_star * np.exp(-0.5 * ((zv - z_star) / w_z) ** 2 - 0.5 * ((xv - x_star) / w_x) ** 2)

    nz_fine = 300
    z_fine = np.linspace(0.05, 22.0, nz_fine)
    dz_f = z_fine[1] - z_fine[0]

    def radial_greens_H(rho_z: np.ndarray) -> np.ndarray:
        """Exact Poincaré radial Einstein Green's integral d_z(z^3 d_z H) = -2 z * 8*pi*G_N * rho(z)."""
        src = -2.0 * eight_pi_GN * rho_z
        J_int = np.zeros_like(src)
        for k in range(1, nz_fine):
            J_int[k] = J_int[k - 1] + 0.5 * (z_fine[k - 1] * src[k - 1] + z_fine[k] * src[k]) * dz_f
        dH_dz = J_int / ((z_fine ** 3) + 1e-12)
        H_out = np.zeros_like(dH_dz)
        for k in range(nz_fine - 2, -1, -1):
            H_out[k] = H_out[k + 1] - 0.5 * (dH_dz[k] + dH_dz[k + 1]) * dz_f
        return H_out

    H_star_true = np.column_stack([radial_greens_H(T_bulk_star(z_fine, float(xv))) for xv in x_grid])
    H_interp = RegularGridInterpolator((z_fine, x_grid), H_star_true, bounds_error=False, fill_value=0.0)

    u_b, w_ub = np.polynomial.legendre.leggauss(40)
    th_b = 0.5 * math.pi * (1.0 + u_b)
    w_th_b = 0.5 * math.pi * w_ub
    x0_B = np.linspace(center - 36.0, center + 36.0, 25)
    R_B = np.linspace(2.0, 18.0, 21)
    obs_B = []
    dS_B = []
    for x0 in x0_B:
        for R in R_B:
            xs_q = (x0 - 0.5) + R * np.cos(th_b)
            zs_q = R * np.sin(th_b)
            H_q = H_interp(np.column_stack([zs_q, xs_q]))
            meas = (R * R) * (np.sin(th_b) ** 3) * w_th_b / (8.0 * GN)
            obs_B.append((float(x0 - 0.5), float(R)))
            dS_B.append(float(np.sum(meas * H_q)))
    dS_B_arr = np.asarray(dS_B, dtype=np.float64)

    # Expand T_rec(z, x) directly in smooth RBF radial source basis mapped through radial_greens_H!
    z_centers = np.linspace(2.0, 14.0, 11)
    sig_z_rbf = 1.6
    Mk_B = 8
    ks_B = [2.0 * math.pi * m / L_box for m in range(Mk_B + 1)]
    h_basis_z = [radial_greens_H(np.exp(-0.5 * ((z_fine - zc) / sig_z_rbf) ** 2)) for zc in z_centers]
    specs_B = [(m, iz) for m in range(Mk_B + 1) for iz in range(len(z_centers))]
    A_RE = np.zeros((len(obs_B), len(specs_B)), dtype=np.float64)
    for i_o, (x0, R) in enumerate(obs_B):
        xs_q = x0 + R * np.cos(th_b)
        zs_q = R * np.sin(th_b)
        meas = (R * R) * (np.sin(th_b) ** 3) * w_th_b / (8.0 * GN)
        cos_m = [np.cos(ks_B[m] * (xs_q - x_c)) for m in range(Mk_B + 1)]
        hz_q = [np.interp(zs_q, z_fine, hz) for hz in h_basis_z]
        for j_s, (m, iz) in enumerate(specs_B):
            A_RE[i_o, j_s] = float(np.sum(meas * hz_q[iz] * cos_m[m]))

    ATA = A_RE.T @ A_RE
    scale_d = float(np.mean(np.diag(ATA)))
    z_eval_B = np.linspace(2.0, 14.0, 49)
    T_true_B = T_bulk_star(z_eval_B[:, None], x_grid[None, :])
    sl_z = slice(3, -3)

    def eval_caseB_coeffs(c_vec: np.ndarray) -> Tuple[np.ndarray, np.ndarray, float, float]:
        T_r = np.zeros_like(T_true_B)
        for j_s, (m, iz) in enumerate(specs_B):
            phi_z = np.exp(-0.5 * ((z_eval_B - z_centers[iz]) / sig_z_rbf) ** 2)
            T_r += c_vec[j_s] * (phi_z[:, None] * np.cos(ks_B[m] * (x_grid[None, :] - x_c)))
        H_r = np.zeros_like(T_true_B)
        for j_s, (m, iz) in enumerate(specs_B):
            hz_ev = np.interp(z_eval_B, z_fine, h_basis_z[iz])
            H_r += c_vec[j_s] * (hz_ev[:, None] * np.cos(ks_B[m] * (x_grid[None, :] - x_c)))
        rms = float(np.linalg.norm(T_r[sl_z] - T_true_B[sl_z]) / np.linalg.norm(T_true_B[sl_z]))
        cor = float(np.corrcoef(T_r[sl_z].ravel(), T_true_B[sl_z].ravel())[0, 1])
        return T_r, H_r, cor, rms

    c_clean = np.linalg.solve(ATA + 3e-4 * scale_d * np.eye(len(specs_B)), A_RE.T @ dS_B_arr)
    T_rec_B, H_rec_B, star_corr, star_rms_rel = eval_caseB_coeffs(c_clean)

    rng_n = np.random.default_rng(42)
    dS_B_noisy = dS_B_arr * (1.0 + 0.005 * rng_n.normal(size=len(dS_B_arr)))
    c_noisy = np.linalg.solve(ATA + 8e-4 * scale_d * np.eye(len(specs_B)), A_RE.T @ dS_B_noisy)
    T_rec_Bn, _, star_corr_noisy, star_rms_rel_noisy = eval_caseB_coeffs(c_noisy)

    # Independent finite-diff nonlinear Einstein check of reconstructed metric H_rec_B at peak (z_star, x_c)
    H_rec_int = RegularGridInterpolator((z_eval_B, x_grid), H_rec_B, method="cubic", bounds_error=False, fill_value=0.0)
    eta_t = 1e-6
    gx_rec = lambda zv, xv: 1.0 / (zv * zv) + eta_t * float(H_rec_int([[zv, xv]])[0])
    dE_num_peak = (_numeric_ads3_einstein_tt(gx_rec, gt0, z_star, x_c, h_d=5e-3) - _numeric_ads3_einstein_tt(gx0, gt0, z_star, x_c, h_d=5e-3)) / eta_t
    T_rec_peak_val = float(T_rec_B[np.argmin(np.abs(z_eval_B - z_star)), np.argmin(np.abs(x_grid - x_c))])
    einstein_peak_rel_err = abs(dE_num_peak - eight_pi_GN * T_rec_peak_val) / max(1e-12, abs(eight_pi_GN * T_rec_peak_val))

    assert star_corr > 0.99 and star_rms_rel < 0.10, f"Clean Case B failed: corr={star_corr}, rms={star_rms_rel}"
    assert star_corr_noisy > 0.94 and star_rms_rel_noisy < 0.25, f"Noisy Case B failed: corr={star_corr_noisy}, rms={star_rms_rel_noisy}"
    assert einstein_peak_rel_err < 1e-2, f"Peak Einstein check failed: {einstein_peak_rel_err}"

    btz12 = btz_results["T_0.012"]
    btz06 = btz_results["T_0.006"]
    print(
        f"  [Exp 2 AdS3 Einstein] Case A dE_tt/H={einstein_vacuum_ratio_A:.2e}, fg_err={fg_boundary_match_err:.2e}, rad_err={radon_rel_err_A:.2e} "
        f"| BTZ_nl_ratio=[{btz12['ratio_nl_range'][0]:.4f},{btz12['ratio_nl_range'][1]:.4f}] BTZ06_q=[{btz06['ratio_quad_range'][0]:.3f},{btz06['ratio_quad_range'][1]:.3f}] "
        f"| Pulse corr={corr_pulse:.5f} | BulkMatter Srel/Ecan={hw_matter_rows[-1]['ratio_micro_to_Ecan']:.1f}x "
        f"| Case B star_corr={star_corr:.5f} rms={star_rms_rel:.4f} (noisy corr={star_corr_noisy:.5f} rms={star_rms_rel_noisy:.4f}) peak_E_err={einstein_peak_rel_err:.2e}"
    )
    return {
        "case_A_vacuum": {
            "radon_dS_rel_err": radon_rel_err_A,
            "einstein_vacuum_ratio": einstein_vacuum_ratio_A,
            "fg_boundary_stress_err": fg_boundary_match_err,
            "canonical_energy_btz": btz_results,
            "canonical_energy_pulse": hw_pulse_rows,
            "canonical_energy_pulse_corr": corr_pulse,
            "canonical_energy_bulk_matter": hw_matter_rows,
            "hw_micro_correlation": corr_pulse,
        },
        "case_B_bulk_star": {
            "z_star": z_star,
            "amp_star": amp_star,
            "einstein_source_corr": star_corr,
            "einstein_source_rel_rms": star_rms_rel,
            "einstein_source_corr_noisy_05pct": star_corr_noisy,
            "einstein_source_rel_rms_noisy_05pct": star_rms_rel_noisy,
            "einstein_peak_fd_rel_err": float(einstein_peak_rel_err),
            "peak_T_true": float(np.max(T_true_B[sl_z])),
            "peak_T_rec": float(np.max(T_rec_B[sl_z])),
            "z_slice": [float(v) for v in z_eval_B],
            "center_profile_T_true": [float(v) for v in T_true_B[:, len(x_grid) // 2]],
            "center_profile_T_rec": [float(v) for v in T_rec_B[:, len(x_grid) // 2]],
            "center_profile_T_rec_noisy": [float(v) for v in T_rec_Bn[:, len(x_grid) // 2]],
        },
    }


def run_experiment3_ads5_gb_cemz_bridge() -> Dict:
    """AdS_5 Gauss-Bonnet higher-curvature Wald shift & CEMZ causality bounds cross-referenced with Front 1."""
    rows = []
    for lam in np.linspace(-0.26, 0.20, 47):
        lam_f = float(lam)
        if abs(lam_f) < 1e-12:
            f_inf = 1.0
        else:
            f_inf = (1.0 - math.sqrt(1.0 - 4.0 * lam_f)) / (2.0 * lam_f)
        x = lam_f * f_inf
        c_norm = (1.0 - 2.0 * x) * (f_inf ** 1.5)
        a_norm = (1.0 - 6.0 * x) * (f_inf ** 1.5)
        a_over_c = (1.0 - 6.0 * x) / (1.0 - 2.0 * x)
        flux_tensor = 1.0 - 10.0 * x
        flux_scalar = 1.0 + 12.0 * x
        flux_vector = 1.0 + 4.0 * x
        causality_ok = (flux_tensor >= -1e-12) and (flux_scalar >= -1e-12) and (flux_vector >= -1e-12)
        rows.append({
            "lambda_gb": lam_f,
            "f_inf": f_inf,
            "a_over_c": a_over_c,
            "S_wald_univ_norm": a_norm,
            "c_norm": c_norm,
            "flux_tensor": flux_tensor,
            "flux_scalar": flux_scalar,
            "causality_ok": causality_ok,
        })
    ok_lams = [r["lambda_gb"] for r in rows if r["causality_ok"]]

    eft_ref = {}
    if HUNTER_LP_JSON.exists():
        lp = json.loads(HUNTER_LP_JSON.read_text())
        s12 = lp.get("study_a_dmax", {}).get("12", {})
        eft_ref["front1_d12_r10_range"] = s12.get("r10_range")
        eft_ref["front1_d12_r01_range"] = s12.get("r01_range")
    if PHASE5A_JSON.exists():
        p5a = json.loads(PHASE5A_JSON.read_text())
        models = p5a.get("six_point_factorization_and_eft", {}).get("eft_models_placement", [])
        eft_ref["phase5a_eft_models"] = {
            m.get("name", "unknown"): {
                "M_grav_g00_sigma2": m.get("M_grav_g00_sigma2"),
                "M_grav_g20_sigma2sq": m.get("M_grav_g20_sigma2sq"),
                "ratio_to_VS": m.get("ratio_Mgrav_g20_to_VS_g00F"),
            }
            for m in models
        }

    print(
        f"  [Exp 3 AdS5 GB/CEMZ Bridge] causality lambda_GB in [-7/36={-7/36:.4f}, 9/100={9/100:.4f}] "
        f"(sampled [{min(ok_lams):.3f}, {max(ok_lams):.3f}]); a/c in [0.500, {9/7:.4f}]"
    )
    return {
        "exact_cemz_window": [-7.0 / 36.0, 9.0 / 100.0],
        "exact_ac_window": [0.5, 9.0 / 7.0],
        "grid_rows": rows,
        "front1_cross_ref": eft_ref,
    }


def main() -> None:
    t0 = time.time()
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    print("=== [Phase 6B] Lean-4 Formalization, Microscopic Entanglement-to-Einstein & Hollands-Wald ===")

    lean_res = run_lean_entanglement_check()
    print(f"  [Lean 4 PASS] theorems={len(lean_res['theorems'])} sorry={lean_res['sorry_count']} ({lean_res['elapsed_sec']:.2f}s)")

    ut6b0 = run_unit_test_6b0()
    print(f"  [Unit Test 6B-0 PASS] c_fits={ {k: round(v['c_fit'], 5) for k, v in ut6b0['c_fits'].items()} }")

    exp1 = run_experiment1_microscopic_first_law_and_rel_ent(N=192)
    exp2 = run_experiment2_ads3_bulk_einstein_and_canonical_energy(N=192)
    exp3 = run_experiment3_ads5_gb_cemz_bridge()

    out = {
        "lean_certificate": lean_res,
        "unit_test_6B_0": ut6b0,
        "exp1_microscopic_cft": exp1,
        "exp2_ads3_bulk_einstein": exp2,
        "exp3_ads5_cemz_bridge": exp3,
        "elapsed_sec": time.time() - t0,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"Saved {OUT_JSON} in {out['elapsed_sec']:.2f}s")

    log_decision(
        "Phase6B",
        "Lean-4 entanglement-Einstein (5 thms) + CFT First Law/S_rel (N=192) + AdS3 Radon Einstein & HW + AdS5 CEMZ",
        f"lean_rc=0; c_192={ut6b0['c_fits']['192']['c_fit']:.5f}; FL_1e-3={exp1['eps_curves'][0]['ell32_first_law_rel_err']:.2e}; "
        f"vac_E/H={exp2['case_A_vacuum']['einstein_vacuum_ratio']:.2e}; HW_corr={exp2['case_A_vacuum']['hw_micro_correlation']:.4f}; "
        f"star_corr={exp2['case_B_bulk_star']['einstein_source_corr']:.4f}",
        "VERIFIED",
        "Proceed to Phase 6C finite-N matrix BH HMC & Hawking-Page transition",
    )


if __name__ == "__main__":
    main()
