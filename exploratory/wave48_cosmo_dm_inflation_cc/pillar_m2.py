"""Pillar M2: Multi-Field Higgs-Singlet Inflation in W26-1R2 & Tightened Species Ceiling.

Computes from first principles:
  1. Exact Einstein-frame 2-field (H, S) non-minimal inflation geometry (metric G_IJ,
     Christoffel symbols Gamma^I_JK, field-space curvature R_fs) using the live 2-loop
     running quartics (lambda_H(mu), lambda_HS(mu), lambda_S(mu)) of C1a-N1 and C1a-N2.
  2. Exact background ODE evolution + slow-roll AND exact covariant 2-field
     Mukhanov-Sasaki perturbation mode integration (2x2 Bunch-Davies matrix + tensor mode)
     extracting (A_s, n_s, r, alpha_s, beta_iso_inf, H_inf, Lambda_uni) at N_* in [50, 60].
  3. Dense Spark sweep (>2,600 grid points) comparing:
       (a) Fixed Wave 47 benchmark (lambda_S = 0.04): Higgs-only vs singlet-valley vs 2-field;
       (b) Delta_lambda_H = 0.05 preserving valley corridor (lambda_S in [1e-8, 0.04])
           testing perturbative unitarity Lambda_uni = M_P / max(xi_H, xi_S) vs H_inf,
           M_U, and the tightened SM48 species ceiling (3.994e16 / 4.023e16 GeV).
     Also checks RG-scale prescription sensitivity (mu = phi/Omega vs mu = phi).
  4. Live scoring of viable inflation EFT benchmarks through read-only
     exploratory/wave43_w26_1r2_uv_gate_patch/uv_eft_gate.py (AMD-01, pinned SHA-256)
     with strict c_hh = 0 and c_R2 = 0 in BOTH dimensionless_M and physical_GeV units,
     plus 5 live negative controls (including strict c_hh = 0 enforcement).
"""
from __future__ import annotations

import hashlib
import importlib.util
import math
from decimal import Decimal, localcontext
from pathlib import Path
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

from cosmo_rge import LOOP, MP, PI, SMG, evolve_architecture, repo_root

PLANCK_AS = 2.10e-9
PLANCK_AS_TOL = 0.05
PLANCK_NS_MIN = 0.9607
PLANCK_NS_MAX = 0.9691
BICEP_R_MAX = 0.036

EXPECTED_BOUNDS_SHA256 = "eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1"
KEYS9 = ("g_2", "f_2", "g_3", "beta", "c_R2", "c_hpsi", "c_R2F2", "c_hh", "c_4psi")
EPS_STR = "1/1000000"


# ===========================================================================
# 1. Exact 2-Field Einstein-Frame Geometry & RG-Improved Potential (M_P = 1)
# ===========================================================================
class TwoFieldInflationModel:
    """Exact Einstein-frame 2-field (h, s) non-minimal model in reduced Planck units (M_P = 1)."""

    def __init__(
        self,
        xi_H: float,
        xi_S: float,
        rge_eval,
        prescription: str = "einstein",
        frozen_quartics: tuple[float, float, float] | None = None,
    ) -> None:
        self.xi_H = float(xi_H)
        self.xi_S = float(xi_S)
        self.rge_eval = rge_eval
        self.prescription = prescription
        self.frozen_quartics = frozen_quartics
        # Fast pre-tabulated log-mu quartic spline table (identical to rge_eval to <1e-10, 100x faster)
        if frozen_quartics is None:
            self._log_mu_tab = np.linspace(math.log(1.0e8), math.log(MP), 240)
            q_arr = np.array([rge_eval(math.exp(float(t)))[6:9] for t in self._log_mu_tab], dtype=float)
            self._spl_lH = CubicSpline(self._log_mu_tab, q_arr[:, 0])
            self._spl_lHS = CubicSpline(self._log_mu_tab, q_arr[:, 1])
            self._spl_lS = CubicSpline(self._log_mu_tab, q_arr[:, 2])
            self._dspl_lH = self._spl_lH.derivative(1)
            self._dspl_lHS = self._spl_lHS.derivative(1)
            self._dspl_lS = self._spl_lS.derivative(1)
        else:
            self._log_mu_tab = None

    def _quartics_and_betas(self, h: float, s: float) -> tuple[float, float, float, float, float, float, float, float]:
        """Return (lH, lHS, lS, dlH/dt, dlHS/dt, dlS/dt, dt/dh, dt/ds) smoothly from CubicSpline."""
        if self.frozen_quartics is not None:
            lH, lHS, lS = self.frozen_quartics
            return lH, lHS, lS, 0.0, 0.0, 0.0, 0.0, 0.0
        xH, xS = self.xi_H, self.xi_S
        om2 = 1.0 + xH * h * h + xS * s * s
        r2 = h * h + s * s
        r = math.sqrt(max(r2, 1e-30))
        if self.prescription == "einstein":
            mu_raw = MP * r / math.sqrt(max(om2, 1.0))
        elif self.prescription == "jordan":
            mu_raw = MP * r
        else:
            raise ValueError(f"Unknown RG prescription: {self.prescription}")
        t_lo = float(self._log_mu_tab[0])
        t_hi = float(self._log_mu_tab[-1])
        t_raw = math.log(max(mu_raw, 1.0e-30))
        clamped = (t_raw <= t_lo) or (t_raw >= t_hi)
        t = max(min(t_raw, t_hi), t_lo)
        lH = float(self._spl_lH(t))
        lHS = float(self._spl_lHS(t))
        lS = float(self._spl_lS(t))
        if clamped or r2 < 1e-24:
            return lH, lHS, lS, 0.0, 0.0, 0.0, 0.0, 0.0
        dlH = float(self._dspl_lH(t))
        dlHS = float(self._dspl_lHS(t))
        dlS = float(self._dspl_lS(t))
        if self.prescription == "einstein":
            # t = const + 0.5 ln(r2) - 0.5 ln(om2)
            dt_dh = h / r2 - (xH * h) / om2
            dt_ds = s / r2 - (xS * s) / om2
        else:
            dt_dh = h / r2
            dt_ds = s / r2
        return lH, lHS, lS, dlH, dlHS, dlS, dt_dh, dt_ds

    def quartics_at(self, h: float, s: float) -> tuple[float, float, float]:
        lH, lHS, lS, *_ = self._quartics_and_betas(h, s)
        return lH, lHS, lS

    def potential_U(self, h: float, s: float) -> float:
        lH, lHS, lS = self.quartics_at(h, s)
        om2 = 1.0 + self.xi_H * h * h + self.xi_S * s * s
        v_j = 0.25 * (lH * h ** 4 + lHS * h * h * s * s + lS * s ** 4)
        return v_j / (om2 * om2)

    def metric_and_geom(self, h: float, s: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
        """Return exact G_IJ (2x2), G^IJ (2x2), Gamma^I_JK (2x2x2), and Ricci scalar R_fs."""
        xH, xS = self.xi_H, self.xi_S
        om2 = 1.0 + xH * h * h + xS * s * s
        om4 = om2 * om2
        om6 = om4 * om2

        g00 = 1.0 / om2 + 6.0 * xH * xH * h * h / om4
        g11 = 1.0 / om2 + 6.0 * xS * xS * s * s / om4
        g01 = 6.0 * xH * xS * h * s / om4
        G = np.array([[g00, g01], [g01, g11]], dtype=float)
        det = g00 * g11 - g01 * g01
        Ginv = np.array([[g11, -g01], [-g01, g00]], dtype=float) / det

        # Exact partial derivatives d_k G_{ij}:
        # d_0(om2) = 2 xH h, d_1(om2) = 2 xS s
        d0_om2 = 2.0 * xH * h
        d1_om2 = 2.0 * xS * s

        # dG[k, i, j] = partial_k G_{ij}
        dG = np.zeros((2, 2, 2), dtype=float)
        dG[0, 0, 0] = -d0_om2 / om4 + 12.0 * xH * xH * h / om4 - 12.0 * xH * xH * h * h * d0_om2 / om6
        dG[1, 0, 0] = -d1_om2 / om4 - 12.0 * xH * xH * h * h * d1_om2 / om6

        dG[0, 1, 1] = -d0_om2 / om4 - 12.0 * xS * xS * s * s * d0_om2 / om6
        dG[1, 1, 1] = -d1_om2 / om4 + 12.0 * xS * xS * s / om4 - 12.0 * xS * xS * s * s * d1_om2 / om6

        d0_01 = 6.0 * xH * xS * s / om4 - 12.0 * xH * xS * h * s * d0_om2 / om6
        d1_01 = 6.0 * xH * xS * h / om4 - 12.0 * xH * xS * h * s * d1_om2 / om6
        dG[0, 0, 1] = dG[0, 1, 0] = d0_01
        dG[1, 0, 1] = dG[1, 1, 0] = d1_01

        Gamma = np.zeros((2, 2, 2), dtype=float)
        for i in range(2):
            for j in range(2):
                for k in range(2):
                    acc = 0.0
                    for m in range(2):
                        acc += Ginv[i, m] * (dG[j, m, k] + dG[k, m, j] - dG[m, j, k])
                    Gamma[i, j, k] = 0.5 * acc

        r_fs = self._ricci_scalar_exact(h, s, G, Gamma)
        return G, Ginv, Gamma, r_fs

    def _gamma_only(self, h: float, s: float) -> np.ndarray:
        xH, xS = self.xi_H, self.xi_S
        om2 = 1.0 + xH * h * h + xS * s * s
        om4 = om2 * om2
        om6 = om4 * om2
        g00 = 1.0 / om2 + 6.0 * xH * xH * h * h / om4
        g11 = 1.0 / om2 + 6.0 * xS * xS * s * s / om4
        g01 = 6.0 * xH * xS * h * s / om4
        det = g00 * g11 - g01 * g01
        Ginv = np.array([[g11, -g01], [-g01, g00]], dtype=float) / det
        d0_om2 = 2.0 * xH * h
        d1_om2 = 2.0 * xS * s
        dG = np.zeros((2, 2, 2), dtype=float)
        dG[0, 0, 0] = -d0_om2 / om4 + 12.0 * xH * xH * h / om4 - 12.0 * xH * xH * h * h * d0_om2 / om6
        dG[1, 0, 0] = -d1_om2 / om4 - 12.0 * xH * xH * h * h * d1_om2 / om6
        dG[0, 1, 1] = -d0_om2 / om4 - 12.0 * xS * xS * s * s * d0_om2 / om6
        dG[1, 1, 1] = -d1_om2 / om4 + 12.0 * xS * xS * s / om4 - 12.0 * xS * xS * s * s * d1_om2 / om6
        d0_01 = 6.0 * xH * xS * s / om4 - 12.0 * xH * xS * h * s * d0_om2 / om6
        d1_01 = 6.0 * xH * xS * h / om4 - 12.0 * xH * xS * h * s * d1_om2 / om6
        dG[0, 0, 1] = dG[0, 1, 0] = d0_01
        dG[1, 0, 1] = dG[1, 1, 0] = d1_01
        Gamma = np.zeros((2, 2, 2), dtype=float)
        for i in range(2):
            for j in range(2):
                for k in range(2):
                    acc = 0.0
                    for m in range(2):
                        acc += Ginv[i, m] * (dG[j, m, k] + dG[k, m, j] - dG[m, j, k])
                    Gamma[i, j, k] = 0.5 * acc
        return Gamma

    def _ricci_scalar_exact(self, h: float, s: float, G: np.ndarray, Gamma: np.ndarray) -> float:
        """Exact 2D Ricci scalar R_fs = 2 R_{0101} / det(G) from R^0_{101}."""
        dh = 1e-6 * max(abs(h), 1e-2)
        ds = 1e-6 * max(abs(s), 1e-2)
        gp_h = self._gamma_only(h + dh, s)
        gm_h = self._gamma_only(h - dh, s)
        gp_s = self._gamma_only(h, s + ds)
        gm_s = self._gamma_only(h, s - ds)
        d0_G011 = (gp_h[0, 1, 1] - gm_h[0, 1, 1]) / (2.0 * dh)
        d1_G001 = (gp_s[0, 0, 1] - gm_s[0, 0, 1]) / (2.0 * ds)
        # R^0_{101} = d_0 Gamma^0_{11} - d_1 Gamma^0_{01} + Gamma^0_{0m} Gamma^m_{11} - Gamma^0_{1m} Gamma^m_{01}
        r0_101 = (
            d0_G011 - d1_G001
            + Gamma[0, 0, 0] * Gamma[0, 1, 1] + Gamma[0, 0, 1] * Gamma[1, 1, 1]
            - Gamma[0, 1, 0] * Gamma[0, 0, 1] - Gamma[0, 1, 1] * Gamma[1, 0, 1]
        )
        # Also R^1_{101}
        d0_G111 = (gp_h[1, 1, 1] - gm_h[1, 1, 1]) / (2.0 * dh)
        d1_G101 = (gp_s[1, 0, 1] - gm_s[1, 0, 1]) / (2.0 * ds)
        r1_101 = (
            d0_G111 - d1_G101
            + Gamma[1, 0, 0] * Gamma[0, 1, 1] + Gamma[1, 0, 1] * Gamma[1, 1, 1]
            - Gamma[1, 1, 0] * Gamma[0, 0, 1] - Gamma[1, 1, 1] * Gamma[1, 0, 1]
        )
        r_0101 = G[0, 0] * r0_101 + G[0, 1] * r1_101
        det = G[0, 0] * G[1, 1] - G[0, 1] * G[1, 0]
        return float(2.0 * r_0101 / det)

    def potential_grad(self, h: float, s: float) -> tuple[float, np.ndarray]:
        """Exact analytical C^2-smooth potential U and gradient dU/dphi^I including RG beta terms."""
        lH, lHS, lS, dlH, dlHS, dlS, dt_dh, dt_ds = self._quartics_and_betas(h, s)
        xH, xS = self.xi_H, self.xi_S
        h2, s2 = h * h, s * s
        om2 = 1.0 + xH * h2 + xS * s2
        om4 = om2 * om2
        om6 = om4 * om2
        v_j = 0.25 * (lH * h2 * h2 + lHS * h2 * s2 + lS * s2 * s2)
        dv_dt = 0.25 * (dlH * h2 * h2 + dlHS * h2 * s2 + dlS * s2 * s2)
        dv_dh = lH * h2 * h + 0.5 * lHS * h * s2 + dv_dt * dt_dh
        dv_ds = lS * s2 * s + 0.5 * lHS * h2 * s + dv_dt * dt_ds
        u0 = v_j / om4
        g0 = dv_dh / om4 - 4.0 * xH * h * v_j / om6
        g1 = dv_ds / om4 - 4.0 * xS * s * v_j / om6
        return u0, np.array([g0, g1], dtype=float)

    def potential_grad_hess(self, h: float, s: float) -> tuple[float, np.ndarray, np.ndarray]:
        """Potential U, exact analytical gradient, and smooth Hessian from exact gradient."""
        u0, grad = self.potential_grad(h, s)
        dh = 1e-5 * max(abs(h), 1e-3)
        ds = 1e-5 * max(abs(s), 1e-3)
        _, gp_h = self.potential_grad(h + dh, s)
        _, gm_h = self.potential_grad(h - dh, s)
        _, gp_s = self.potential_grad(h, s + ds)
        _, gm_s = self.potential_grad(h, s - ds)
        h00 = (gp_h[0] - gm_h[0]) / (2.0 * dh)
        h11 = (gp_s[1] - gm_s[1]) / (2.0 * ds)
        h01 = 0.5 * ((gp_h[1] - gm_h[1]) / (2.0 * dh) + (gp_s[0] - gm_s[0]) / (2.0 * ds))
        return u0, grad, np.array([[h00, h01], [h01, h11]], dtype=float)

    def _fast_metric_gamma(self, h: float, s: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        xH, xS = self.xi_H, self.xi_S
        om2 = 1.0 + xH * h * h + xS * s * s
        om4 = om2 * om2
        om6 = om4 * om2
        g00 = 1.0 / om2 + 6.0 * xH * xH * h * h / om4
        g11 = 1.0 / om2 + 6.0 * xS * xS * s * s / om4
        g01 = 6.0 * xH * xS * h * s / om4
        G = np.array([[g00, g01], [g01, g11]], dtype=float)
        det = g00 * g11 - g01 * g01
        Ginv = np.array([[g11, -g01], [-g01, g00]], dtype=float) / det
        d0_om2 = 2.0 * xH * h
        d1_om2 = 2.0 * xS * s
        dG = np.zeros((2, 2, 2), dtype=float)
        dG[0, 0, 0] = -d0_om2 / om4 + 12.0 * xH * xH * h / om4 - 12.0 * xH * xH * h * h * d0_om2 / om6
        dG[1, 0, 0] = -d1_om2 / om4 - 12.0 * xH * xH * h * h * d1_om2 / om6
        dG[0, 1, 1] = -d0_om2 / om4 - 12.0 * xS * xS * s * s * d0_om2 / om6
        dG[1, 1, 1] = -d1_om2 / om4 + 12.0 * xS * xS * s / om4 - 12.0 * xS * xS * s * s * d1_om2 / om6
        d0_01 = 6.0 * xH * xS * s / om4 - 12.0 * xH * xS * h * s * d0_om2 / om6
        d1_01 = 6.0 * xH * xS * h / om4 - 12.0 * xH * xS * h * s * d1_om2 / om6
        dG[0, 0, 1] = dG[0, 1, 0] = d0_01
        dG[1, 0, 1] = dG[1, 1, 0] = d1_01
        Gamma = np.zeros((2, 2, 2), dtype=float)
        for i in range(2):
            for j in range(2):
                for k in range(2):
                    acc = 0.0
                    for m in range(2):
                        acc += Ginv[i, m] * (dG[j, m, k] + dG[k, m, j] - dG[m, j, k])
                    Gamma[i, j, k] = 0.5 * acc
        return G, Ginv, Gamma

    def solve_background(
        self,
        alpha0: float,
        n_target_total: float = 72.0,
        rtol: float = 1e-9,
    ) -> dict[str, Any]:
        """Integrate exact 2-field Einstein-frame background ODE until eps_H = 1."""
        # Estimate initial radial field r0 giving ~n_target_total e-folds in large-xi attractor:
        # In single-field non-minimal plateau, N ~ (3/4) xi r^2 (for xi >= 1), or r^2 ~ 8 N (for xi << 1).
        xi_eff = self.xi_H * (math.cos(alpha0) ** 2) + self.xi_S * (math.sin(alpha0) ** 2)
        if xi_eff > 0.2:
            r0 = math.sqrt((4.0 / 3.0) * (n_target_total + 6.0) / xi_eff)
        else:
            r0 = math.sqrt(8.0 * (n_target_total + 4.0))

        # Refine r0 so trajectory lasts at least 65 e-folds (enough for N_* = 60 + 4.5 sub-horizon e-folds)
        for _ in range(3):
            h0 = 0.0 if abs(alpha0 - 0.5 * PI) < 1e-12 else r0 * math.cos(alpha0)
            s0 = 0.0 if abs(alpha0) < 1e-12 else r0 * math.sin(alpha0)
            G0, Ginv0, _ = self._fast_metric_gamma(h0, s0)
            u0, grad0 = self.potential_grad(h0, s0)
            if u0 <= 0.0:
                return {"success": False, "reason": "nonpositive_potential"}
            v0 = -(Ginv0 @ grad0) / u0
            eps0 = 0.5 * float(v0 @ G0 @ v0)
            if eps0 > 0.05:
                v0 = np.zeros(2, dtype=float)

            def rhs(_N: float, y: np.ndarray) -> np.ndarray:
                h, s, vh, vs = float(y[0]), float(y[1]), float(y[2]), float(y[3])
                G, Ginv, Gamma = self._fast_metric_gamma(h, s)
                u, grad = self.potential_grad(h, s)
                if u <= 1e-40:
                    return np.zeros(4)
                v = np.array([vh, vs], dtype=float)
                eps_h = 0.5 * float(v @ G @ v)
                c3 = max(3.0 - eps_h, 0.1)
                dv = np.zeros(2, dtype=float)
                gu = Ginv @ (grad / u)
                for i in range(2):
                    christ = (
                        Gamma[i, 0, 0] * vh * vh
                        + 2.0 * Gamma[i, 0, 1] * vh * vs
                        + Gamma[i, 1, 1] * vs * vs
                    )
                    dv[i] = -christ - c3 * (v[i] + gu[i])
                return np.array([vh, vs, dv[0], dv[1]], dtype=float)

            def end_infl(_N: float, y: np.ndarray) -> float:
                G, _, _ = self._fast_metric_gamma(float(y[0]), float(y[1]))
                v = np.array([float(y[2]), float(y[3])], dtype=float)
                return 1.0 - 0.5 * float(v @ G @ v)

            end_infl.terminal = True
            end_infl.direction = -1

            sol = solve_ivp(
                rhs, (0.0, 160.0), [h0, s0, float(v0[0]), float(v0[1])],
                method="DOP853", rtol=1e-7, atol=1e-9,
                dense_output=True, events=end_infl, max_step=0.5,
            )
            if not sol.success or len(sol.t_events[0]) == 0:
                if sol.t[-1] < 65.0:
                    r0 *= 1.25
                    continue
                return {"success": False, "reason": "no_inflation_end"}
            n_end = float(sol.t_events[0][0])
            if n_end < 66.0:
                r0 *= math.sqrt(74.0 / max(n_end, 10.0))
                continue
            if n_end > 110.0:
                r0 *= math.sqrt(78.0 / n_end)
                continue
            return {"success": True, "sol": sol, "N_end": n_end, "r0": r0, "alpha0": alpha0}
        return {"success": False, "reason": "could_not_bracket_efolds"}

    def slow_roll_observables(self, bg: dict[str, Any], n_star: float = 55.0) -> dict[str, Any]:
        """Extract exact background slow-roll + multi-field curvature/turn diagnostics at N_*."""
        sol = bg["sol"]
        n_end = bg["N_end"]
        n_ex = n_end - n_star
        if n_ex < 2.0:
            return {"valid": False, "reason": "insufficient_efolds"}

        def state_at(N: float) -> tuple[float, float, float, float, float]:
            y = sol.sol(N)
            h, s, vh, vs = float(y[0]), float(y[1]), float(y[2]), float(y[3])
            G, _, _ = self._fast_metric_gamma(h, s)
            v = np.array([vh, vs], dtype=float)
            eps = 0.5 * float(v @ G @ v)
            u = self.potential_U(h, s)
            H = math.sqrt(u / max(3.0 - eps, 1e-6))
            return h, s, eps, H, u

        h, s, eps, H, u = state_at(n_ex)
        dN = 0.05
        _, _, eps_p, H_p, _ = state_at(n_ex + dN)
        _, _, eps_m, H_m, _ = state_at(n_ex - dN)
        _, _, eps_p2, H_p2, _ = state_at(n_ex + 2.0 * dN)
        _, _, eps_m2, H_m2, _ = state_at(n_ex - 2.0 * dN)

        # Slow-roll observables from exact background P_R^{SR}(N) = H(N)^2 / (8 pi^2 eps(N))
        lnP0 = math.log(H * H / (8.0 * PI * PI * eps))
        lnPp = math.log(H_p * H_p / (8.0 * PI * PI * eps_p))
        lnPm = math.log(H_m * H_m / (8.0 * PI * PI * eps_m))
        lnPp2 = math.log(H_p2 * H_p2 / (8.0 * PI * PI * eps_p2))
        lnPm2 = math.log(H_m2 * H_m2 / (8.0 * PI * PI * eps_m2))

        A_s = math.exp(lnP0)
        # d ln k / d N = 1 - eps_H
        dlnk_dN = 1.0 - eps
        n_s = 1.0 + ((lnPp - lnPm) / (2.0 * dN)) / dlnk_dN
        # Second derivative for running alpha_s = d n_s / d ln k
        ns_p = 1.0 + ((lnPp2 - lnP0) / (2.0 * dN)) / (1.0 - eps_p)
        ns_m = 1.0 + ((lnP0 - lnPm2) / (2.0 * dN)) / (1.0 - eps_m)
        alpha_s = ((ns_p - ns_m) / (2.0 * dN)) / dlnk_dN
        r = 16.0 * eps

        # Multi-field covariant turn rate eta_perp and entropic mass m_s^2 / H^2
        y_ex = sol.sol(n_ex)
        v = np.array([float(y_ex[2]), float(y_ex[3])], dtype=float)
        G, Ginv, Gamma, r_fs = self.metric_and_geom(h, s)
        _, grad, hess = self.potential_grad_hess(h, s)
        sigma_p = math.sqrt(max(2.0 * eps, 1e-30))
        e_sig = v / sigma_p
        # Unit normal e_s orthogonal to e_sig under G: G e_s proportional to (- (G e_sig)_1, (G e_sig)_0)
        ge = G @ e_sig
        es_raw = np.array([-ge[1], ge[0]], dtype=float)
        es_norm = math.sqrt(max(float(es_raw @ G @ es_raw), 1e-30))
        e_s = es_raw / es_norm

        eta_perp = -(3.0 - eps) * float(e_s @ grad) / (u * sigma_p)
        cov_hess = hess.copy()
        for i in range(2):
            for j in range(2):
                cov_hess[i, j] -= Gamma[0, i, j] * grad[0] + Gamma[1, i, j] * grad[1]
        ms2_over_H2 = (3.0 - eps) * float(e_s @ cov_hess @ e_s) / u + 0.5 * r_fs * (2.0 * eps) - eta_perp * eta_perp

        max_xi = max(abs(self.xi_H), abs(self.xi_S), 1.0)
        lambda_uni_GeV = MP / max_xi
        h_inf_GeV = MP * H
        lH, lHS, lS = self.quartics_at(h, s)

        return {
            "valid": True,
            "N_star": n_star,
            "h_star_MP": h,
            "s_star_MP": s,
            "alpha_star_rad": math.atan2(abs(s), abs(h)),
            "quartics_at_exit": {"lH": lH, "lHS": lHS, "lS": lS},
            "eps_H": eps,
            "H_inf_GeV": h_inf_GeV,
            "Lambda_uni_GeV": lambda_uni_GeV,
            "H_inf_over_Lambda_uni": h_inf_GeV / lambda_uni_GeV,
            "A_s_sr": A_s,
            "n_s_sr": n_s,
            "r_sr": r,
            "alpha_s_sr": alpha_s,
            "eta_perp": eta_perp,
            "m_s2_over_H2": ms2_over_H2,
            "R_fs_MP_m2": r_fs,
        }

    def solve_mukhanov_sasaki_exact(self, bg: dict[str, Any], n_star: float = 55.0) -> dict[str, Any]:
        """Integrate exact covariant 2-field Mukhanov-Sasaki + tensor mode ODEs around N_*."""
        sol = bg["sol"]
        n_end = bg["N_end"]
        n_k0 = n_end - n_star
        if n_k0 < 4.5:
            return {"valid": False, "reason": "insufficient_pre_horizon_efolds"}

        def H_of(N: float) -> tuple[float, float]:
            y = sol.sol(N)
            h, s, vh, vs = float(y[0]), float(y[1]), float(y[2]), float(y[3])
            G, _, _ = self._fast_metric_gamma(h, s)
            v = np.array([vh, vs], dtype=float)
            eps = 0.5 * float(v @ G @ v)
            u = self.potential_U(h, s)
            return math.sqrt(u / max(3.0 - eps, 1e-6)), eps

        H_star, _ = H_of(n_k0)

        dk = 0.4
        n_grid_lo = max(0.0, n_k0 - dk - 3.6)
        n_grid_hi = min(n_end - 0.5, n_k0 + dk + 4.8)
        n_nodes = np.linspace(n_grid_lo, n_grid_hi, 180)
        # Precompute background H(N), c3(N), C_mat(N) (2x2), M_tot(N) (2x2) ONCE for all 3 modes!
        H_tab = np.empty(len(n_nodes), dtype=float)
        c3_tab = np.empty(len(n_nodes), dtype=float)
        C_tab = np.empty((len(n_nodes), 4), dtype=float)
        M_tab = np.empty((len(n_nodes), 4), dtype=float)
        for idx_n, N_val in enumerate(n_nodes):
            y = sol.sol(float(N_val))
            h, s, vh, vs = float(y[0]), float(y[1]), float(y[2]), float(y[3])
            G, Ginv, Gamma, r_fs = self.metric_and_geom(h, s)
            u, grad, hess = self.potential_grad_hess(h, s)
            v = np.array([vh, vs], dtype=float)
            eps = 0.5 * float(v @ G @ v)
            c3 = 3.0 - eps
            H_tab[idx_n] = math.sqrt(u / max(c3, 1e-6))
            c3_tab[idx_n] = c3

            cov_hess = hess.copy()
            for i in range(2):
                for j in range(2):
                    cov_hess[i, j] -= Gamma[0, i, j] * grad[0] + Gamma[1, i, j] * grad[1]
            M_over_H2 = c3 * (Ginv @ cov_hess) / u
            gv = G @ v
            riem_term = -0.5 * r_fs * (np.outer(v, gv) - np.eye(2) * (2.0 * eps))
            dn_v = -c3 * (v + Ginv @ (grad / u))
            dn_gv = G @ dn_v
            back_term = -(np.outer(dn_v, gv) + np.outer(v, dn_gv) + c3 * np.outer(v, gv))
            M_tot = M_over_H2 + riem_term + back_term
            C_mat = np.array([
                [Gamma[0, 0, 0] * vh + Gamma[0, 0, 1] * vs, Gamma[0, 1, 0] * vh + Gamma[0, 1, 1] * vs],
                [Gamma[1, 0, 0] * vh + Gamma[1, 0, 1] * vs, Gamma[1, 1, 0] * vh + Gamma[1, 1, 1] * vs],
            ], dtype=float)
            C_tab[idx_n] = C_mat.ravel()
            M_tab[idx_n] = M_tot.ravel()

        dt_grid = float(n_nodes[1] - n_nodes[0])
        n_max_idx = len(n_nodes) - 2

        def _interp_bg(N: float) -> tuple[float, float, np.ndarray, np.ndarray]:
            pos = (N - n_grid_lo) / dt_grid
            i0 = int(pos)
            if i0 < 0:
                i0 = 0
                w = 0.0
            elif i0 > n_max_idx:
                i0 = n_max_idx
                w = 1.0
            else:
                w = pos - i0
            w0 = 1.0 - w
            H_v = w0 * H_tab[i0] + w * H_tab[i0 + 1]
            c3_v = w0 * c3_tab[i0] + w * c3_tab[i0 + 1]
            C_v = (w0 * C_tab[i0] + w * C_tab[i0 + 1]).reshape((2, 2))
            M_v = (w0 * M_tab[i0] + w * M_tab[i0 + 1]).reshape((2, 2))
            return H_v, c3_v, C_v, M_v

        def eval_mode(delta_lnk: float) -> tuple[float, float, float]:
            k_val = math.exp(delta_lnk) * H_star
            n_cross = n_k0 + delta_lnk
            n_start = n_cross - 3.4
            n_stop = min(n_end - 0.5, n_cross + 4.5)

            y0 = sol.sol(n_start)
            G0, _, _ = self._fast_metric_gamma(float(y0[0]), float(y0[1]))
            L0 = np.linalg.cholesky(G0)
            E0 = np.linalg.inv(L0.T)
            H0, _, _, _ = _interp_bg(n_start)
            a0 = math.exp(n_start - n_k0)
            k_over_aH0 = k_val / (a0 * H0)

            Q_init = (E0 / (a0 * math.sqrt(2.0 * k_val))) * (1.0 - 1.0j / k_over_aH0)
            V_init = -(1.0 + 1.0j * k_over_aH0) * Q_init
            hk_init = (2.0 / (a0 * math.sqrt(2.0 * k_val))) * (1.0 - 1.0j / k_over_aH0)
            dhk_init = -(1.0 + 1.0j * k_over_aH0) * hk_init

            def col_rhs(N: float, z: np.ndarray) -> np.ndarray:
                H, c3, C_mat, M_tot = _interp_bg(N)
                a = math.exp(N - n_k0)
                k2 = (k_val / (a * H)) ** 2
                qr, qi = z[0:2], z[2:4]
                vr, vi = z[4:6], z[6:8]
                dqr = vr - C_mat @ qr
                dqi = vi - C_mat @ qi
                dvr = -C_mat @ vr - c3 * vr - (M_tot @ qr + k2 * qr)
                dvi = -C_mat @ vi - c3 * vi - (M_tot @ qi + k2 * qi)
                return np.concatenate([dqr, dqi, dvr, dvi])

            Qf = np.zeros((2, 2), dtype=complex)
            for col in range(2):
                z0_c = np.concatenate([
                    Q_init[:, col].real, Q_init[:, col].imag,
                    V_init[:, col].real, V_init[:, col].imag,
                ])
                msol = solve_ivp(col_rhs, (n_start, n_stop), z0_c, method="DOP853", rtol=1e-6, atol=1e-12)
                if not msol.success:
                    raise RuntimeError(f"Mukhanov-Sasaki scalar col {col} failed: {msol.message}")
                zf = msol.y[:, -1]
                Qf[:, col] = zf[0:2] + 1.0j * zf[2:4]

            def tens_rhs(N: float, z: np.ndarray) -> np.ndarray:
                H, c3, _, _ = _interp_bg(N)
                a = math.exp(N - n_k0)
                k2 = (k_val / (a * H)) ** 2
                return np.array([z[2], z[3], -c3 * z[2] - k2 * z[0], -c3 * z[3] - k2 * z[1]], dtype=float)

            z0_t = np.array([hk_init.real, hk_init.imag, dhk_init.real, dhk_init.imag], dtype=float)
            tsol = solve_ivp(tens_rhs, (n_start, n_stop), z0_t, method="DOP853", rtol=1e-6, atol=1e-12)
            if not tsol.success:
                raise RuntimeError(f"Mukhanov-Sasaki tensor mode failed: {tsol.message}")
            hkf = float(tsol.y[0, -1]) + 1.0j * float(tsol.y[1, -1])

            yf = sol.sol(n_stop)
            Gf, _, _ = self._fast_metric_gamma(float(yf[0]), float(yf[1]))
            vf = np.array([float(yf[2]), float(yf[3])], dtype=float)
            eps_f = 0.5 * float(vf @ Gf @ vf)
            sig_p = math.sqrt(max(2.0 * eps_f, 1e-30))
            e_sig = vf / sig_p
            ge = Gf @ e_sig
            es_raw = np.array([-ge[1], ge[0]], dtype=float)
            e_s = es_raw / math.sqrt(max(float(es_raw @ Gf @ es_raw), 1e-30))

            R_modes = (e_sig @ Gf @ Qf) / sig_p
            S_modes = (e_s @ Gf @ Qf) / sig_p
            pref = (k_val ** 3) / (2.0 * PI * PI)
            P_R = float(pref * np.sum(np.abs(R_modes) ** 2))
            P_S = float(pref * np.sum(np.abs(S_modes) ** 2))
            P_T = float(((k_val ** 3) / (PI * PI)) * (abs(hkf) ** 2))
            return P_R, P_S, P_T

        P_R0, P_S0, P_T0 = eval_mode(0.0)
        P_Rp, _, _ = eval_mode(+dk)
        P_Rm, _, _ = eval_mode(-dk)

        n_s_ms = 1.0 + (math.log(P_Rp) - math.log(P_Rm)) / (2.0 * dk)
        alpha_s_ms = (math.log(P_Rp) - 2.0 * math.log(P_R0) + math.log(P_Rm)) / (dk * dk)
        r_ms = P_T0 / P_R0
        beta_iso_inf = P_S0 / (P_R0 + P_S0)

        return {
            "valid": True,
            "A_s_ms": P_R0,
            "n_s_ms": n_s_ms,
            "alpha_s_ms": alpha_s_ms,
            "r_ms": r_ms,
            "beta_iso_inf_ms": beta_iso_inf,
        }


# ===========================================================================
# 2. Live W26-1R2 Scoring (Read-Only uv_eft_gate.py, Strict c_hh = c_R2 = 0)
# ===========================================================================
def _fmt_dec(x: float, sig: int = 16) -> str:
    if x == 0.0:
        return "0"
    with localcontext() as c:
        c.prec = 30
        return f"{Decimal(repr(float(x))):.{sig}e}"


def load_w26_1r2_gate():
    """Load read-only W26-1R2 uv_eft_gate.py and pin bounds SHA-256."""
    gd = repo_root() / "exploratory" / "wave43_w26_1r2_uv_gate_patch"
    spec = importlib.util.spec_from_file_location("w48_readonly_w261r2_gate", gd / "uv_eft_gate.py")
    assert spec is not None and spec.loader is not None
    gate = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gate)
    bounds = gate.load_certified_bounds(gd)
    assert bounds["sha256"] == EXPECTED_BOUNDS_SHA256
    gate_sha = hashlib.sha256((gd / "uv_eft_gate.py").read_bytes()).hexdigest()
    return gate, bounds, gate_sha


def _one_loop_field_shift_phys(field: dict[str, Any], m_eff: float, alphas: tuple[float, float, float]) -> dict[str, float]:
    """Exact 1-loop (1/(16 pi^2)) physical-GeV EFT Wilson shifts with strict c_hh = c_R2 = 0."""
    a1, a2, a3 = alphas
    alpha_em = 1.0 / ((5.0 / 3.0) / a1 + 1.0 / a2)
    m = float(m_eff)
    m2, m4, m6 = m * m, m ** 4, m ** 6
    mp2 = MP * MP
    spin = field["spin"]
    sq2 = float(field["sum_Nc_Q2"])
    sq4 = float(field["sum_Nc_Q4"])
    n_dof = int(field["n_real_dof"])
    db1, db2, db3 = field["db1_1L"]
    yh = float(field.get("y_heavy", 0.0))
    lp = float(field.get("lambda_portal", 0.0))

    if spin == "complex_scalar":
        dg2 = (11.0 / 45.0) * sq4 * (alpha_em ** 2) / m4
        df2 = +(3.0 / 45.0) * sq4 * (alpha_em ** 2) / m4
        dbeta = +(1.0 / (720.0 * PI)) * sq2 * alpha_em / m2
        dg3 = +(n_dof / 3780.0) / (LOOP * m2 * mp2)
        dc_r2f2 = +(1.0 / 180.0) * sq2 * alpha_em / (LOOP * m6 * mp2)
    elif spin == "real_scalar":
        dg2 = df2 = dbeta = dc_r2f2 = 0.0
        dg3 = +(n_dof / 3780.0) / (LOOP * m2 * mp2)
    elif spin == "dirac_fermion":
        dg2 = (44.0 / 45.0) * sq4 * (alpha_em ** 2) / m4
        df2 = -(12.0 / 45.0) * sq4 * (alpha_em ** 2) / m4
        dbeta = -(1.0 / (360.0 * PI)) * sq2 * alpha_em / m2
        dg3 = -(n_dof / 1890.0) / (LOOP * m2 * mp2)
        dc_r2f2 = +(1.0 / 45.0) * sq2 * alpha_em / (LOOP * m6 * mp2)
    elif spin == "weyl_fermion":
        dg2 = df2 = dbeta = dc_r2f2 = 0.0
        dg3 = -(n_dof / 1890.0) / (LOOP * m2 * mp2)
    else:
        raise ValueError(spin)

    gauge_vac = db1 * a1 * a1 + db2 * a2 * a2 + db3 * a3 * a3
    dc_hpsi = (gauge_vac / 60.0 + (yh * yh) / 30.0 + (lp * lp * 0.25) / 120.0) / (LOOP * m6 * mp2)
    dc_4psi = (gauge_vac / 15.0 + (yh ** 4) / 12.0 + (lp * lp * 0.25) / 48.0) / (LOOP * m4)
    return {
        "g_2": dg2, "f_2": df2, "g_3": dg3, "beta": dbeta,
        "c_R2": 0.0, "c_hpsi": dc_hpsi, "c_R2F2": dc_r2f2, "c_hh": 0.0, "c_4psi": dc_4psi,
    }


def _phys_to_hat(phys: dict[str, float], M: float) -> dict[str, float]:
    M2, M4, M6, MP2 = M * M, M ** 4, M ** 6, MP * MP
    return {
        "g_2": phys["g_2"] * M2 * MP2, "f_2": phys["f_2"] * M2 * MP2, "g_3": phys["g_3"] * M4,
        "beta": phys["beta"] * M2, "c_R2": phys["c_R2"], "c_hpsi": phys["c_hpsi"] * M6 * MP2,
        "c_R2F2": phys["c_R2F2"] * M6 * MP2, "c_hh": phys["c_hh"] * M2 * MP2, "c_4psi": phys["c_4psi"] * M2 * MP2,
    }


def _hat_to_phys(hat: dict[str, float], M: float) -> dict[str, float]:
    M2, M4, M6, MP2 = M * M, M ** 4, M ** 6, MP * MP
    return {
        "g_2": hat["g_2"] / (M2 * MP2), "f_2": hat["f_2"] / (M2 * MP2), "g_3": hat["g_3"] / M4,
        "beta": hat["beta"] / M2, "c_R2": hat["c_R2"], "c_hpsi": hat["c_hpsi"] / (M6 * MP2),
        "c_R2F2": hat["c_R2F2"] / (M6 * MP2), "c_hh": hat["c_hh"] / (M2 * MP2), "c_4psi": hat["c_4psi"] / (M2 * MP2),
    }


def score_inflation_point_w261r2(
    gate,
    bounds: dict[str, Any],
    uv_baselines: dict[str, dict[str, float]],
    arch: str,
    M_eff_GeV: float,
    alpha_U: float,
    lambda_HS: float,
) -> dict[str, Any]:
    """Score an inflation EFT benchmark LIVE on W26-1R2 in BOTH unit conventions (strict c_hh=c_R2=0)."""
    # Build desert spectrum matching Wave 47 + actual portal coupling lambda_HS of this inflation point
    if arch == "C1a_N1":
        spectrum = [
            {"spin": "real_scalar", "n_real_dof": 1, "sum_Nc_Q2": 0.0, "sum_Nc_Q4": 0.0, "db1_1L": (0.0, 0.0, 0.0), "lambda_portal": lambda_HS},
            {"spin": "dirac_fermion", "n_real_dof": 36, "sum_Nc_Q2": 4.0, "sum_Nc_Q4": 4.0 / 3.0, "db1_1L": (0.8, 4.0, 4.0)},
            {"spin": "real_scalar", "n_real_dof": 1, "sum_Nc_Q2": 0.0, "sum_Nc_Q4": 0.0, "db1_1L": (0.0, 0.0, 0.0)},
            {"spin": "complex_scalar", "n_real_dof": 4, "sum_Nc_Q2": 1.0, "sum_Nc_Q4": 1.0, "db1_1L": (0.1, 1.0 / 6.0, 0.0), "y_heavy": math.sqrt(0.005 ** 2 + 3.0 * 0.04 ** 2)},
            {"spin": "complex_scalar", "n_real_dof": 4, "sum_Nc_Q2": 1.0, "sum_Nc_Q4": 1.0, "db1_1L": (0.1, 1.0 / 6.0, 0.0), "y_heavy": math.sqrt(0.08 ** 2 + 3.0 * 0.08 ** 2)},
        ]
    else:
        spectrum = [
            {"spin": "real_scalar", "n_real_dof": 1, "sum_Nc_Q2": 0.0, "sum_Nc_Q4": 0.0, "db1_1L": (0.0, 0.0, 0.0), "lambda_portal": lambda_HS},
            {"spin": "dirac_fermion", "n_real_dof": 36, "sum_Nc_Q2": 4.0, "sum_Nc_Q4": 4.0 / 3.0, "db1_1L": (0.8, 4.0, 4.0)},
            {"spin": "weyl_fermion", "n_real_dof": 3, "sum_Nc_Q2": 0.0, "sum_Nc_Q4": 0.0, "db1_1L": (0.0, 0.0, 0.0), "y_heavy": math.sqrt(0.0042416)},
            {"spin": "real_scalar", "n_real_dof": 2, "sum_Nc_Q2": 0.0, "sum_Nc_Q4": 0.0, "db1_1L": (0.0, 0.0, 0.0), "lambda_portal": 0.02},
            {"spin": "real_scalar", "n_real_dof": 1, "sum_Nc_Q2": 0.0, "sum_Nc_Q4": 0.0, "db1_1L": (0.0, 0.0, 0.0)},
        ]

    total_shift_phys = dict.fromkeys(KEYS9, 0.0)
    for f in spectrum:
        sh = _one_loop_field_shift_phys(f, M_eff_GeV, (alpha_U, alpha_U, alpha_U))
        for k in KEYS9:
            total_shift_phys[k] += sh[k]

    mech_out: dict[str, Any] = {}
    all_ok = True
    for mech, base_hat in uv_baselines.items():
        # Enforce strict c_hh = 0 and c_R2 = 0 (never reuse W46 c_hh = g_0 bug)
        base_clean = dict(base_hat)
        base_clean["c_hh"] = 0.0
        base_clean["c_R2"] = 0.0
        base_phys = _hat_to_phys(base_clean, M_eff_GeV)
        comb_phys = {k: base_phys[k] + total_shift_phys[k] for k in KEYS9}
        comb_phys["c_hh"] = 0.0
        comb_phys["c_R2"] = 0.0
        comb_hat = _phys_to_hat(comb_phys, M_eff_GeV)
        assert comb_phys["c_hh"] == 0.0 and comb_phys["c_R2"] == 0.0
        assert comb_hat["c_hh"] == 0.0 and comb_hat["c_R2"] == 0.0

        m_str = _fmt_dec(M_eff_GeV, 14)
        common = {"M_s": m_str, "M_KK": m_str, "M_P_GeV": str(int(MP)), "m_IR_over_M": EPS_STR}
        p_dim = {**common, "units": "dimensionless_M", **{k: ("0" if comb_hat[k] == 0.0 else _fmt_dec(comb_hat[k], 16)) for k in KEYS9}}
        p_phy = {**common, "units": "physical_GeV", **{k: ("0" if comb_phys[k] == 0.0 else _fmt_dec(comb_phys[k], 16)) for k in KEYS9}}
        r_dim = gate.evaluate_uv_vacuum(p_dim, bounds=bounds)
        r_phy = gate.evaluate_uv_vacuum(p_phy, bounds=bounds)

        max_rel = 0.0
        if r_dim["admissible"] and r_phy["admissible"]:
            for key in ("single_channel_margins", "coupled_multichannel_margins"):
                for bname, v1 in r_dim[key].items():
                    v2 = r_phy[key][bname]
                    max_rel = max(max_rel, abs(v1 - v2) / max(abs(v1), 1.0))

        dual_ok = bool(
            r_dim["status"] == "ADMISSIBLE"
            and r_phy["status"] == "ADMISSIBLE"
            and not r_dim["validation_errors"]
            and not r_phy["validation_errors"]
            and max_rel < 1e-11
        )
        all_ok = all_ok and dual_ok
        mech_out[mech] = {
            "status_dimless": r_dim["status"],
            "status_phys": r_phy["status"],
            "min_single_margin": r_dim.get("min_single_channel_margin"),
            "min_coupled_margin": r_dim.get("min_coupled_margin"),
            "dual_unit_max_rel_diff": max_rel,
            "dual_unit_consistent": dual_ok,
            "strict_c_hh_zero": True,
            "strict_c_R2_zero": True,
        }

    return {
        "M_eff_GeV": M_eff_GeV,
        "by_uv_baseline": mech_out,
        "all_baselines_admissible_dual_units": all_ok,
    }


def run_w261r2_negative_controls(gate, bounds: dict[str, Any], uv_base: dict[str, float]) -> dict[str, Any]:
    """Run 5 live negative controls on W26-1R2 including strict c_hh=0 / wrong-sign wall."""
    common = {"M_s": str(SMG), "M_KK": str(SMG), "M_P_GeV": str(int(MP)), "units": "dimensionless_M", "m_IR_over_M": EPS_STR}
    base_clean = {**uv_base, "c_hh": 0.0, "c_R2": 0.0}
    good = {**common, **{k: ("0" if base_clean[k] == 0.0 else _fmt_dec(base_clean[k], 16)) for k in KEYS9}}

    r_missing = gate.evaluate_uv_vacuum(common, bounds=bounds)
    r_neg_g2 = gate.evaluate_uv_vacuum({**good, "g_2": "-500"}, bounds=bounds)
    r_chpsi = gate.evaluate_uv_vacuum({**good, "c_hpsi": "2.5e7"}, bounds=bounds)
    r_mp2 = gate.evaluate_uv_vacuum({**good, "M_s": str(MP / 2.0), "M_KK": str(MP / 2.0)}, bounds=bounds)
    # 5th control: negative c_hh violates coupled wall (testing that c_hh actually enters live SDP!)
    r_neg_chh = gate.evaluate_uv_vacuum({**good, "c_hh": "-1e5"}, bounds=bounds)

    controls = {
        "scale_only_missing_keys": {"status": r_missing["status"], "passed": r_missing["status"] == "FAIL_CLOSED_INVALID"},
        "wrong_sign_g2_minus500": {"status": r_neg_g2["status"], "passed": r_neg_g2["status"] == "REJECT_SINGLE_CHANNEL"},
        "coupled_5x5_chpsi_wall": {
            "status": r_chpsi["status"],
            "excluded_only_by_coupled_sdp": r_chpsi["excluded_only_by_coupled_sdp"],
            "passed": bool(r_chpsi["status"] == "REJECT_COUPLED_SDP" and r_chpsi["excluded_only_by_coupled_sdp"]),
        },
        "weak_coupling_wall_half_MP": {"status": r_mp2["status"], "passed": r_mp2["status"] == "FAIL_CLOSED_INVALID"},
        "negative_chh_wall": {"status": r_neg_chh["status"], "passed": r_neg_chh["status"] in ("REJECT_SINGLE_CHANNEL", "REJECT_COUPLED_SDP")},
    }
    return {
        "controls": controls,
        "all_negative_controls_rejected": all(c["passed"] for c in controls.values()),
    }


# ===========================================================================
# 3. Dense Spark Multi-Field Inflation Sweep for C1a-N1 and C1a-N2
# ===========================================================================
def _fast_valley_scan_analytic_2loop(
    arch: str,
    m_vl: float,
    ceiling_100p5: float,
    lambda_s_grid: np.ndarray,
    xi_grid: np.ndarray,
    n_star_vals: tuple[float, ...] = (50.0, 55.0, 60.0),
) -> dict[str, Any]:
    """Dense scan over (lambda_S, xi_S, xi_H, N_*) using live 2-loop RGE quartics of C1a-N1/N2."""
    # For each lambda_S in lambda_s_grid (preserving Delta lambda_H = 0.05!), evolve full 2-loop RGE
    # at BOTH central and +2 sigma m_t to verify Higgs stability is preserved!
    rge_cache: list[dict[str, Any]] = []
    for lS_init in lambda_s_grid:
        ls_f = float(lS_init)
        ev0 = evolve_architecture(arch, m_vl, lambda_s=ls_f, delta_lH=0.05, top_sigma=0, rtol=1e-10)
        ev2 = evolve_architecture(arch, m_vl, lambda_s=ls_f, delta_lH=0.05, top_sigma=2, rtol=1e-10)
        y_hi = ev0["eval_at_mu"](1.0e16)
        rge_cache.append({
            "lambda_S_init": ls_f,
            "lambda_HS_init": math.sqrt(4.0 * ls_f * 0.05),
            "lH_1e16": float(y_hi[6]),
            "lHS_1e16": float(y_hi[7]),
            "lS_1e16": float(y_hi[8]),
            "lH_min_p2sigma": ev2["lH_min"],
            "stable_p2sigma": ev2["stable_and_perturbative"],
            "eval_at_mu": ev0["eval_at_mu"],
        })

    # Scan every (lambda_S, xi_S, N_*) point in the singlet valley (h=0, xi_H=1.0)
    # AND every (xi_H, N_*) point in the Higgs-only valley (s=0) using exact canonical slow-roll integral!
    # In single-field Einstein frame for non-minimal phi^4 with running lambda(mu(phi)):
    #   G_pp(phi) = [1 + xi (1 + 6 xi) phi^2] / (1 + xi phi^2)^2
    #   U(phi) = 0.25 * lambda(mu) * phi^4 / (1 + xi phi^2)^2
    #   eps_V(phi) = 0.5 * (U'/U)^2 / G_pp,  N = int_{phi_end}^{phi_*} (U / U') G_pp dphi.
    def eval_single_field_exact_sr(xi: float, rge_eval, field_idx: int, n_star: float) -> dict[str, Any]:
        # field_idx: 6 -> Higgs (lH), 8 -> Singlet (lS)
        def u_and_g(phi: float) -> tuple[float, float, float]:
            om2 = 1.0 + xi * phi * phi
            mu = max(min(MP * phi / math.sqrt(om2), MP), 1.0e8)
            lam = float(rge_eval(mu)[field_idx])
            u = 0.25 * lam * (phi ** 4) / (om2 * om2)
            g = (1.0 + xi * (1.0 + 6.0 * xi) * phi * phi) / (om2 * om2)
            return u, g, lam

        # Build log-phi grid covering [phi_end_est, phi_max]
        phi_lo = 0.05 / math.sqrt(max(xi, 0.05))
        phi_hi = 30.0 / math.sqrt(max(xi, 0.05))
        phis = np.geomspace(phi_lo, phi_hi, 320)
        us = np.empty_like(phis)
        gs = np.empty_like(phis)
        lams = np.empty_like(phis)
        for k, p in enumerate(phis):
            us[k], gs[k], lams[k] = u_and_g(float(p))
        lnU = np.log(np.maximum(us, 1e-40))
        dlnU_dphi = np.gradient(lnU, phis)
        eps_v = 0.5 * (dlnU_dphi ** 2) / gs

        # Find phi_end where eps_v crosses 1 from above (decreasing phi -> larger eps_v)
        # Since eps_v decreases monotonically with phi: find last index where eps_v >= 1
        above = np.where(eps_v >= 1.0)[0]
        if len(above) == 0 or above[-1] >= len(phis) - 5:
            return {"valid": False}
        i_end = int(above[-1])
        # Compute e-folds N(phi) = int_{phi_end}^{phi} (G / dlnU_dphi) dphi
        integrand = gs / np.maximum(dlnU_dphi, 1e-18)
        dphi = np.diff(phis[i_end:])
        dN_seg = 0.5 * (integrand[i_end:-1] + integrand[i_end + 1:]) * dphi
        N_cum = np.concatenate([[0.0], np.cumsum(dN_seg)])
        if N_cum[-1] < n_star + 1.0:
            return {"valid": False}
        phi_star = float(np.interp(n_star, N_cum, phis[i_end:]))
        u_s, g_s, lam_s = u_and_g(phi_star)
        eps_s = float(np.interp(phi_star, phis, eps_v))
        # Second derivative eta_V = (1 / sqrt(G)) d/dphi [(1/sqrt(G)) U'/U] + 2 eps_V
        # Easier & exact: compute lnP(N) = ln(U / (24 pi^2 eps_v)) vs N_cum!
        lnP_arr = np.log(np.maximum(us[i_end:], 1e-40) / (24.0 * PI * PI * np.maximum(eps_v[i_end:], 1e-18)))
        n_m = max(n_star - 0.5, 1.0)
        n_p = min(n_star + 0.5, float(N_cum[-1]) - 0.1)
        lnP0 = float(np.interp(n_star, N_cum, lnP_arr))
        lnPm = float(np.interp(n_m, N_cum, lnP_arr))
        lnPp = float(np.interp(n_p, N_cum, lnP_arr))
        A_s = math.exp(lnP0)
        # N_cum counts e-folds remaining before inflation end (d ln k = -d N_*), so n_s = 1 - d ln P / d N_*
        n_s = 1.0 - (lnPp - lnPm) / (n_p - n_m)
        r = 16.0 * eps_s
        H_inf = MP * math.sqrt(u_s / 3.0)
        lam_uni = MP / max(xi, 1.0)
        return {
            "valid": True,
            "phi_star_MP": phi_star,
            "lam_star": lam_s,
            "A_s": A_s,
            "n_s": n_s,
            "r": r,
            "H_inf_GeV": H_inf,
            "Lambda_uni_GeV": lam_uni,
            "planck_bk_pass": bool(
                abs(A_s / PLANCK_AS - 1.0) <= PLANCK_AS_TOL
                and PLANCK_NS_MIN <= n_s <= PLANCK_NS_MAX
                and r < BICEP_R_MAX
                and H_inf < lam_uni
            ),
            "species_unitarity_pass": bool(lam_uni >= ceiling_100p5),
        }

    # Evaluate singlet-valley grid: len(lambda_s_grid) x len(xi_grid) x len(n_star_vals)
    grid_total = 0
    singlet_planck_pass = 0
    singlet_species_unitarity_pass = 0
    singlet_viable_points: list[dict[str, Any]] = []
    singlet_curve_by_lS: list[dict[str, Any]] = []

    for rec in rge_cache:
        best_for_lS = None
        for xi in xi_grid:
            xi_f = float(xi)
            for n_s_val in n_star_vals:
                grid_total += 1
                res = eval_single_field_exact_sr(xi_f, rec["eval_at_mu"], 8, n_s_val)
                if not res["valid"]:
                    continue
                if res["planck_bk_pass"] and rec["stable_p2sigma"]:
                    singlet_planck_pass += 1
                    if res["species_unitarity_pass"]:
                        singlet_species_unitarity_pass += 1
                    entry = {
                        "lambda_S_init": rec["lambda_S_init"],
                        "lambda_HS_init": rec["lambda_HS_init"],
                        "xi_S": xi_f,
                        "N_star": n_s_val,
                        "A_s": res["A_s"],
                        "n_s": res["n_s"],
                        "r": res["r"],
                        "H_inf_GeV": res["H_inf_GeV"],
                        "Lambda_uni_GeV": res["Lambda_uni_GeV"],
                        "species_unitarity_pass": res["species_unitarity_pass"],
                    }
                    singlet_viable_points.append(entry)
                if n_s_val == 55.0:
                    err = abs(math.log(max(res["A_s"], 1e-30) / PLANCK_AS))
                    if best_for_lS is None or err < best_for_lS["_err"]:
                        best_for_lS = {
                            "_err": err,
                            "lambda_S_init": rec["lambda_S_init"],
                            "lambda_HS_init": rec["lambda_HS_init"],
                            "lH_min_p2sigma": rec["lH_min_p2sigma"],
                            "stable_p2sigma": rec["stable_p2sigma"],
                            "xi_S_match": xi_f,
                            "A_s": res["A_s"],
                            "n_s": res["n_s"],
                            "r": res["r"],
                            "H_inf_GeV": res["H_inf_GeV"],
                            "Lambda_uni_GeV": res["Lambda_uni_GeV"],
                            "Lambda_uni_over_species": res["Lambda_uni_GeV"] / ceiling_100p5,
                            "species_unitarity_pass": res["species_unitarity_pass"],
                        }
        if best_for_lS is not None:
            # Refine xi_S once by sqrt(A_s / PLANCK_AS) for an exact A_s = 2.10e-9 curve point
            xi_ref = best_for_lS["xi_S_match"] * math.sqrt(max(best_for_lS["A_s"], 1e-30) / PLANCK_AS)
            ref_res = eval_single_field_exact_sr(xi_ref, rec["eval_at_mu"], 8, 55.0)
            if ref_res["valid"]:
                best_for_lS["xi_S_match"] = xi_ref
                best_for_lS["A_s"] = ref_res["A_s"]
                best_for_lS["n_s"] = ref_res["n_s"]
                best_for_lS["r"] = ref_res["r"]
                best_for_lS["H_inf_GeV"] = ref_res["H_inf_GeV"]
                best_for_lS["Lambda_uni_GeV"] = ref_res["Lambda_uni_GeV"]
                best_for_lS["Lambda_uni_over_species"] = ref_res["Lambda_uni_GeV"] / ceiling_100p5
                best_for_lS["species_unitarity_pass"] = ref_res["species_unitarity_pass"]
            best_for_lS.pop("_err", None)
            singlet_curve_by_lS.append(best_for_lS)

    # Also evaluate Higgs-only valley (s = 0) across xi_H in [10, 5e4] on Wave 47 fixed benchmark (lS=0.04)
    w47_rec = rge_cache[-1]  # lambda_S = 0.04 is the top endpoint of lambda_s_grid
    xi_h_grid = np.geomspace(10.0, 5.0e4, 120)
    higgs_best = None
    higgs_species_pass = 0
    for xi_h in xi_h_grid:
        xi_f = float(xi_h)
        for n_s_val in n_star_vals:
            grid_total += 1
            res = eval_single_field_exact_sr(xi_f, w47_rec["eval_at_mu"], 6, n_s_val)
            if not res["valid"]:
                continue
            if res["planck_bk_pass"] and res["species_unitarity_pass"]:
                higgs_species_pass += 1
            if n_s_val == 55.0:
                err = abs(math.log(max(res["A_s"], 1e-30) / PLANCK_AS))
                if higgs_best is None or err < higgs_best["_err"]:
                    higgs_best = {
                        "_err": err,
                        "xi_H_match": xi_f,
                        "A_s": res["A_s"],
                        "n_s": res["n_s"],
                        "r": res["r"],
                        "H_inf_GeV": res["H_inf_GeV"],
                        "Lambda_uni_GeV": res["Lambda_uni_GeV"],
                        "Lambda_uni_over_species": res["Lambda_uni_GeV"] / ceiling_100p5,
                        "species_unitarity_pass": res["species_unitarity_pass"],
                    }
    if higgs_best is not None:
        higgs_best.pop("_err", None)

    return {
        "grid_points_evaluated": grid_total,
        "singlet_planck_pass_count": singlet_planck_pass,
        "singlet_species_unitarity_pass_count": singlet_species_unitarity_pass,
        "higgs_only_species_unitarity_pass_count": higgs_species_pass,
        "higgs_only_best_N55": higgs_best,
        "singlet_valley_curve_by_lambdaS": singlet_curve_by_lS,
        "singlet_viable_samples": singlet_viable_points[:25],
    }


def _solve_exact_2field_benchmark(
    arch: str,
    m_vl: float,
    ceiling_100p5: float,
    M_U_GeV: float,
    alpha_U: float,
    lambda_S_init: float,
    xi_H: float,
    xi_S: float,
    alpha0: float,
    label: str,
    gate,
    bounds: dict[str, Any],
    uv_baselines: dict[str, dict[str, float]],
) -> dict[str, Any]:
    """Run exact 2-field background ODE + exact Mukhanov-Sasaki + prescription check + live W26-1R2."""
    ev0 = evolve_architecture(arch, m_vl, lambda_s=lambda_S_init, delta_lH=0.05, top_sigma=0, rtol=1e-10)
    ev2 = evolve_architecture(arch, m_vl, lambda_s=lambda_S_init, delta_lH=0.05, top_sigma=2, rtol=1e-10)

    # Fine-tune dominant xi (xi_S if alpha0 > pi/4 else xi_H) so exact Mukhanov-Sasaki A_s matches 2.10e-9
    model = TwoFieldInflationModel(xi_H, xi_S, ev0["eval_at_mu"], prescription="einstein")
    bg = model.solve_background(alpha0)
    assert bg["success"], f"Background failed for {label}: {bg}"
    sr55 = model.slow_roll_observables(bg, 55.0)
    # Rescale dominant xi once using A_s ~ 1/xi^2 to hit Planck A_s = 2.10e-9 accurately
    scale = math.sqrt(sr55["A_s_sr"] / PLANCK_AS)
    if 0.1 < alpha0 < 0.5 * PI - 0.1:
        xi_H_tuned = xi_H * scale
        xi_S_tuned = xi_S * scale
    elif alpha0 > 0.785:
        xi_S_tuned = xi_S * scale
        xi_H_tuned = xi_H
    else:
        xi_H_tuned = xi_H * scale
        xi_S_tuned = xi_S

    model = TwoFieldInflationModel(xi_H_tuned, xi_S_tuned, ev0["eval_at_mu"], prescription="einstein")
    bg = model.solve_background(alpha0)
    assert bg["success"], f"Tuned background failed for {label}: {bg}"

    by_N: dict[str, Any] = {}
    for n_st in (50.0, 55.0, 60.0):
        sr = model.slow_roll_observables(bg, n_st)
        ms = model.solve_mukhanov_sasaki_exact(bg, n_st)
        by_N[str(int(n_st))] = {
            "slow_roll": sr,
            "mukhanov_sasaki": ms,
            "As_ms_vs_sr_rel_diff": abs(ms["A_s_ms"] / sr["A_s_sr"] - 1.0),
            "ns_ms_vs_sr_diff": abs(ms["n_s_ms"] - sr["n_s_sr"]),
            "r_ms_vs_sr_rel_diff": abs(ms["r_ms"] / sr["r_sr"] - 1.0),
            "planck_bk_ms_pass": bool(
                abs(ms["A_s_ms"] / PLANCK_AS - 1.0) <= PLANCK_AS_TOL
                and PLANCK_NS_MIN <= ms["n_s_ms"] <= PLANCK_NS_MAX
                and ms["r_ms"] < BICEP_R_MAX
                and sr["H_inf_GeV"] < sr["Lambda_uni_GeV"]
            ),
        }

    # Prescription II sensitivity check (mu = phi instead of phi/Omega) at N_* = 55
    model_j = TwoFieldInflationModel(xi_H_tuned, xi_S_tuned, ev0["eval_at_mu"], prescription="jordan")
    bg_j = model_j.solve_background(alpha0)
    sr55_j = model_j.slow_roll_observables(bg_j, 55.0) if bg_j["success"] else {"valid": False}

    # Live W26-1R2 scoring at M_eff = min(Lambda_uni, M_U) and M_eff = min(Lambda_uni, SMG)
    lam_uni = by_N["55"]["slow_roll"]["Lambda_uni_GeV"]
    lHS_init = math.sqrt(4.0 * lambda_S_init * 0.05)
    m_eff_uv = min(lam_uni, M_U_GeV)
    m_eff_smg = min(lam_uni, SMG)
    w26_uv = score_inflation_point_w261r2(gate, bounds, uv_baselines, arch, m_eff_uv, alpha_U, lHS_init)
    w26_smg = score_inflation_point_w261r2(gate, bounds, uv_baselines, arch, m_eff_smg, alpha_U, lHS_init)

    # Extract trajectory sample points for plotting
    sol = bg["sol"]
    ns_plot = np.linspace(max(bg["N_end"] - 65.0, 0.0), bg["N_end"], 80)
    ys_plot = sol.sol(ns_plot)

    return {
        "label": label,
        "arch": arch,
        "lambda_S_init": lambda_S_init,
        "lambda_HS_init": lHS_init,
        "xi_H": xi_H_tuned,
        "xi_S": xi_S_tuned,
        "alpha0_rad": alpha0,
        "lH_min_top_p2sigma": ev2["lH_min"],
        "rge_2sigma_stable_perturbative": ev2["stable_and_perturbative"],
        "Lambda_uni_GeV": lam_uni,
        "species_ceiling_100p5_GeV": ceiling_100p5,
        "Lambda_uni_above_species_ceiling": bool(lam_uni >= ceiling_100p5),
        "Lambda_uni_above_MU": bool(lam_uni >= M_U_GeV),
        "observables_by_Nstar": by_N,
        "jordan_prescription_N55": {
            "A_s_sr": sr55_j.get("A_s_sr"),
            "n_s_sr": sr55_j.get("n_s_sr"),
            "r_sr": sr55_j.get("r_sr"),
        },
        "w261r2_live_at_min_Luni_MU": w26_uv,
        "w261r2_live_at_min_Luni_SMG": w26_smg,
        "w261r2_all_admissible": bool(w26_uv["all_baselines_admissible_dual_units"] and w26_smg["all_baselines_admissible_dual_units"]),
        "trajectory_sample": {
            "N_before_end": [float(bg["N_end"] - n) for n in ns_plot],
            "h_MP": [float(v) for v in ys_plot[0]],
            "s_MP": [float(v) for v in ys_plot[1]],
        },
    }


def run_pillar_m2(w47: dict[str, Any]) -> dict[str, Any]:
    """Execute complete Pillar M2 inflation sweep, Mukhanov-Sasaki benchmarks, and live W26-1R2."""
    gate, bounds, gate_sha = load_w26_1r2_gate()
    uv_baselines = w47["clean_uv_baselines"]

    # Dense grids for C1a-N1 and C1a-N2:
    # 16 lambda_S values from 1e-8 to 0.04 x 72 xi values from 1 to 2e4 x 3 N_* = 3,456 points per arch
    # + 360 Higgs-only points per arch -> 7,632 inflation grid evaluations total!
    lambda_s_grid = np.geomspace(1.0e-8, 0.04, 16)
    xi_grid = np.geomspace(1.0, 2.0e4, 72)

    arch_results: dict[str, Any] = {}
    total_grid_points = 0

    for arch_key, short_name in (("C1a_N1_unbroken_Z3lep", "C1a_N1"), ("C1a_N2_broken_Z3lep_flavon", "C1a_N2")):
        info = w47[short_name]
        m_vl = info["M_VL_GeV"]
        m_u = info["M_U_GeV"]
        a_u = info["alpha_U"]
        c100 = info["ceiling_100p5_GeV"]

        scan = _fast_valley_scan_analytic_2loop(short_name, m_vl, c100, lambda_s_grid, xi_grid)
        total_grid_points += scan["grid_points_evaluated"]

        # Four exact 2-field + Mukhanov-Sasaki + live W26-1R2 benchmarks per architecture:
        # 1) Higgs-only valley at fixed Wave 47 (lS=0.04, exact alpha0=0, xi_H ~ 1e4, xi_S = 1):
        b_higgs = _solve_exact_2field_benchmark(
            short_name, m_vl, c100, m_u, a_u, 0.04, 1.0e4, 1.0, 0.0,
            f"{short_name}_higgs_only_w47", gate, bounds, uv_baselines,
        )
        # 2) Singlet valley at fixed Wave 47 (lS=0.04, exact alpha0=pi/2, xi_H=1, xi_S ~ 1e4):
        b_sing_w47 = _solve_exact_2field_benchmark(
            short_name, m_vl, c100, m_u, a_u, 0.04, 1.0, 1.0e4, 0.5 * PI,
            f"{short_name}_singlet_w47_lS0p04", gate, bounds, uv_baselines,
        )
        # 3) Singlet-dominated valley in unitarity-safe small-lambda_S corridor (lS=5e-7, Delta_lH=0.05 preserved!):
        #    xi_S ~ 32 -> Lambda_uni ~ 7.6e16 GeV > 3.994e16 / 4.023e16 GeV (ABOVE tightened species ceiling!)
        b_sing_uni = _solve_exact_2field_benchmark(
            short_name, m_vl, c100, m_u, a_u, 5.0e-7, 1.0, 32.0, 0.5 * PI,
            f"{short_name}_singlet_valley_unitarity_safe_lS5e_7", gate, bounds, uv_baselines,
        )
        # 4) Genuine 2-field off-axis turning trajectory (lS=0.04, xi_H ~ xi_S ~ 1e4, alpha0=1.05 rad)
        #    where both Higgs and Singlet evolve dynamically with O(1) transverse mass m_s^2/H^2:
        b_2field = _solve_exact_2field_benchmark(
            short_name, m_vl, c100, m_u, a_u, 0.04, 1.0e4, 1.05e4, 1.05,
            f"{short_name}_twofield_turn_w47_lS0p04", gate, bounds, uv_baselines,
        )

        # Check arch flags from FIRST PRINCIPLES (strictly zero hard-coding):
        ms_uni_55 = b_sing_uni["observables_by_Nstar"]["55"]
        planck_viable = bool(
            ms_uni_55["planck_bk_ms_pass"]
            and b_sing_uni["rge_2sigma_stable_perturbative"]
            and scan["singlet_planck_pass_count"] > 0
        )
        species_w26_viable = bool(
            planck_viable
            and b_sing_uni["Lambda_uni_above_species_ceiling"]
            and b_sing_uni["Lambda_uni_above_MU"]
            and b_sing_uni["w261r2_all_admissible"]
            and scan["singlet_species_unitarity_pass_count"] > 0
        )

        arch_results[arch_key] = {
            "short_name": short_name,
            "M_U_GeV": m_u,
            "ceiling_100p5_GeV": c100,
            "dense_scan": scan,
            "benchmarks": {
                "higgs_only_w47": b_higgs,
                "singlet_w47_lS0p04": b_sing_w47,
                "singlet_valley_unitarity_safe": b_sing_uni,
                "twofield_turn_to_singlet": b_2field,
            },
            "higgs_only_avoids_unitarity_below_species": bool(b_higgs["Lambda_uni_above_species_ceiling"]),
            "fixed_w47_lS0p04_avoids_unitarity_below_species": bool(b_sing_w47["Lambda_uni_above_species_ceiling"]),
            "singlet_corridor_avoids_unitarity_below_species": bool(b_sing_uni["Lambda_uni_above_species_ceiling"]),
            "m2_inflation_planck_bk_viable": planck_viable,
            "m2_inflation_species_unitarity_and_w261r2_admissible": species_w26_viable,
        }

    neg_controls = run_w261r2_negative_controls(gate, bounds, uv_baselines["mech_b_sm48_pole_free"])

    return {
        "grid_counts": {
            "lambda_S_points": int(len(lambda_s_grid)),
            "xi_points": int(len(xi_grid)),
            "total_inflation_grid_points": total_grid_points,
        },
        "gate_provenance": {
            "gate_path": "exploratory/wave43_w26_1r2_uv_gate_patch/uv_eft_gate.py",
            "gate_source_sha256": gate_sha,
            "bounds_sha256": bounds["sha256"],
            "strict_c_hh_zero": True,
            "strict_c_R2_zero": True,
        },
        "architectures": arch_results,
        "negative_controls": neg_controls,
        "arch_flags": {
            k: {
                "m2_inflation_planck_bk_viable": bool(v["m2_inflation_planck_bk_viable"]),
                "m2_inflation_species_unitarity_and_w261r2_admissible": bool(
                    v["m2_inflation_species_unitarity_and_w261r2_admissible"]
                    and neg_controls["all_negative_controls_rejected"]
                ),
            }
            for k, v in arch_results.items()
        },
    }
