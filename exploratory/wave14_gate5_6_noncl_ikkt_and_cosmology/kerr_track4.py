"""Track 4 Kerr exterior, extracted without the separate scattering package."""

import math
from typing import Any, Dict, Optional, Tuple

import numpy as np
from scipy.signal import welch, windows
from scipy.special import eval_jacobi, roots_jacobi


def kerr_thermo(chi: float) -> Dict[str, float]:
    """Dimensionless M=1 Kerr horizon radius, surface gravity, Hawking T_H, and Omega_H."""
    s = math.sqrt(max(1.0e-30, 1.0 - chi * chi))
    r_plus = 1.0 + s
    r_minus = 1.0 - s
    kappa_h = s / (2.0 * r_plus)
    t_h = kappa_h / (2.0 * math.pi)
    omega_h = chi / (2.0 * r_plus)
    return {
        "chi": float(chi),
        "r_plus_M": float(r_plus),
        "r_minus_M": float(r_minus),
        "kappa_H_M": float(kappa_h),
        "T_H_M": float(t_h),
        "Omega_H_M": float(omega_h),
        "two_Omega_H_M": float(2.0 * omega_h),
    }


def r_from_rstar_kerr(rs: np.ndarray, a: float, mass_m: float = 1.0) -> np.ndarray:
    """Invert Boyer-Lindquist Kerr tortoise r_*(r) to machine precision on real arrays."""
    sr = math.sqrt(max(1.0e-30, mass_m * mass_m - a * a))
    rp = mass_m + sr
    rm = mass_m - sr
    span = rp - rm
    cp = 2.0 * mass_m * rp / span
    cm = 2.0 * mass_m * rm / span
    rs_arr = np.asarray(rs, dtype=np.float64)
    r_init = np.where(
        rs_arr < 0.0,
        rp + 2.0 * np.exp(np.clip((rs_arr - rp + cm * np.log(0.5 * span)) / cp, -700.0, 50.0)),
        np.maximum(rp + 0.1, rs_arr + mass_m),
    )
    rv = r_init.copy()
    for _ in range(45):
        dp = np.maximum(rv - rp, 1.0e-15)
        dm = np.maximum(rv - rm, 1.0e-15)
        fval = rv + cp * np.log(0.5 * dp) - cm * np.log(0.5 * dm) - rs_arr
        df = (rv * rv + a * a) / (dp * dm)
        step = fval / df
        rv = np.where(rv - step > rp, rv - step, rp + 0.5 * (rv - rp))
    return rv


def build_jacobi_angular_operator(nth: int, s: int, m: int) -> Dict[str, Any]:
    """Build exact pole-free Gauss-Jacobi spectral angular operator on x = cos(theta) in [-1, 1].

    Factoring out (1 - x)^{|m+s|/2} (1 + x)^{|m-s|/2} removes all 1/sin^2(theta) pole
    singularities identically; eigenfunctions are Jacobi polynomials P_n^{(|m+s|, |m-s|)}(x)
    with exact eigenvalues ell*(ell+1) - s*(s+1) for ell = n + max(|s|, |m|).
    """
    alpha = float(abs(m + s))
    beta = float(abs(m - s))
    x, wq = roots_jacobi(nth, alpha, beta)
    v_mat = np.zeros((nth, nth), dtype=np.float64)
    for n in range(nth):
        poly = eval_jacobi(n, alpha, beta, x)
        norm = math.sqrt(float(np.sum(wq * poly * poly)))
        v_mat[:, n] = poly / norm
    lmin = max(abs(s), abs(m))
    eigs = np.array([(n + lmin) * (n + lmin + 1) - s * (s + 1) for n in range(nth)], dtype=np.float64)
    ortho_err = float(np.max(np.abs(v_mat.T @ (wq[:, None] * v_mat) - np.eye(nth))))
    l_mat = (v_mat * eigs[None, :]) @ (v_mat.T * wq[None, :])
    return {
        "x": x,
        "wq": wq,
        "V": v_mat,
        "L_mat": l_mat,
        "eigs": eigs,
        "ortho_err": ortho_err,
        "proj_l2": v_mat[:, 0] * wq,
        "proj_l3": v_mat[:, 1] * wq if nth >= 2 else np.zeros(nth),
    }


def matrix_pencil_qnm(t: np.ndarray, y: np.ndarray, order: int = 6) -> complex:
    """Extract dominant damped complex frequency M*omega_220 from complex ringdown y(t) ~ e^{-i w t}."""
    dt = float(t[1] - t[0])
    n = len(y)
    l_pen = n // 3
    hankel = np.empty((n - l_pen, l_pen + 1), dtype=np.complex128)
    for j in range(l_pen + 1):
        hankel[:, j] = y[j : j + n - l_pen]
    u_svd, sv, vh = np.linalg.svd(hankel[:, :-1], full_matrices=False)
    r = min(order, len(sv))
    ur = u_svd[:, :r]
    sr = sv[:r]
    vhr = vh[:r, :]
    z_mat = (ur.conj().T @ hankel[:, 1:] @ vhr.conj().T) / sr[None, :]
    z_eigs = np.linalg.eigvals(z_mat)
    ws = 1j * np.log(z_eigs) / dt
    valid = [w for w in ws if (0.15 < w.real < 1.25) and (-0.25 < w.imag < -0.005)]
    if not valid:
        return complex(float("nan"), float("nan"))
    design = np.column_stack([np.exp(-1j * w * (t - t[0])) for w in valid])
    amps, *_ = np.linalg.lstsq(design, y, rcond=None)
    energies = [abs(amps[k]) ** 2 * float(np.sum(np.abs(design[:, k]) ** 2)) for k in range(len(valid))]
    return valid[int(np.argmax(energies))]


# =============================================================================
# 2. True (2+1)D Time-Domain Axisymmetric Kerr Teukolsky PDE Solver (s=-2 & s=0)
# =============================================================================


class KerrTeukolsky2Plus1D:
    """(2+1)D axisymmetric Kerr Teukolsky (m = 2) PDE engine in (t, r_*, theta).

    Supports:
      - s = -2: outgoing gravitational Weyl scalar rescaled via psi = (r^2 + a^2)^{3/2} u(t, r_*, x),
        so u is O(1) at I^+ (directly r*psi_4 ~ h_ddot_+ - i h_ddot_x) and O(1) outgoing at r_+.
      - s = 0: massless scalar rescaled via psi = (r^2 + a^2)^{-1/2} u(t, r_*, x) with exact
        self-adjoint radial operator, conserved Killing energy E(t), and exact flux balance.
    """

    def __init__(
        self,
        chi: float,
        s: int = -2,
        m: int = 2,
        rs_min: float = -36.0,
        rs_max: float = 96.0,
        drs_target: float = 0.20,
        nth: int = 10,
    ) -> None:
        self.chi = float(chi)
        self.a = float(chi)
        self.mass_m = 1.0
        self.s = int(s)
        self.m = int(m)
        self.rs_min = float(rs_min)
        self.rs_max = float(rs_max)
        self.nth = int(nth)

        self.thermo = kerr_thermo(self.chi)
        self.rp = self.thermo["r_plus_M"]
        self.om_h = self.thermo["Omega_H_M"]
        self.kap_h = self.thermo["kappa_H_M"]

        nrs = int(round((rs_max - rs_min) / drs_target)) + 1
        self.rs = np.linspace(rs_min, rs_max, nrs, dtype=np.float64)
        self.drs = float(self.rs[1] - self.rs[0])
        self.nrs = nrs

        ang = build_jacobi_angular_operator(nth, s=self.s, m=self.m)
        self.x = ang["x"]
        self.wq = ang["wq"]
        self.V_ang = ang["V"]
        self.L_mat = ang["L_mat"]
        self.eigs_ang = ang["eigs"]
        self.ang_ortho_err = ang["ortho_err"]
        self.proj_l2 = ang["proj_l2"]
        self.proj_l3 = ang["proj_l3"]

        self.r = r_from_rstar_kerr(self.rs, self.a, self.mass_m)
        self.delta = self.r * self.r - 2.0 * self.mass_m * self.r + self.a * self.a
        self.r2pa2 = self.r * self.r + self.a * self.a

        r_col = self.r[:, None]
        d_col = self.delta[:, None]
        r2_col = self.r2pa2[:, None]
        sin2 = (1.0 - self.x * self.x)[None, :]
        costh = self.x[None, :]

        self.sig = 1.0 - (self.a * self.a * d_col * sin2) / (r2_col * r2_col)
        self.inv_sig = 1.0 / self.sig
        self.c_t = (
            4j * self.mass_m * self.a * self.m * r_col
            - 2.0 * self.s * (self.mass_m * (r_col * r_col - self.a * self.a) - r_col * d_col - 1j * self.a * d_col * costh)
        ) / (r2_col * r2_col)

        if self.s == -2:
            ap_over_a = 2.0 * r_col * d_col / (r2_col * r2_col) + self.s * (2.0 * r_col - 2.0 * self.mass_m) / r2_col
            wp_over_w = 3.0 * r_col * d_col / (r2_col * r2_col)
            d_wp_dr = 3.0 * ((d_col + r_col * (2.0 * r_col - 2.0 * self.mass_m)) * r2_col - 4.0 * r_col * r_col * d_col) / (r2_col ** 3)
            wpp_over_w = (d_col / r2_col) * d_wp_dr + wp_over_w * wp_over_w
            self.c_rs = ap_over_a + 2.0 * wp_over_w
            v_rad_w = wpp_over_w + ap_over_a * wp_over_w
        elif self.s == 0:
            wp_over_w = r_col * d_col / (r2_col * r2_col)
            d_wp_dr = ((d_col + r_col * (2.0 * r_col - 2.0 * self.mass_m)) * r2_col - 4.0 * r_col * r_col * d_col) / (r2_col ** 3)
            wpp_over_w = (d_col / r2_col) * d_wp_dr + wp_over_w * wp_over_w
            self.c_rs = np.zeros_like(r_col)
            v_rad_w = -wpp_over_w  # so V_r = V_phi_r - v_rad_w = +wpp_over_w - m^2 a^2 / R2^2
        else:
            raise ValueError(f"Supported spins are s in {{-2, 0}}, got {self.s}")

        v_phi_r = (-self.m * self.m * self.a * self.a - 2j * self.s * self.m * self.a * (r_col - self.mass_m)) / (r2_col * r2_col)
        self.v_r = v_phi_r - v_rad_w
        self.ang_fac = d_col / (r2_col * r2_col)

        max_ang_freq = math.sqrt(float(np.max(self.ang_fac * self.inv_sig)) * float(self.eigs_ang[-1]))
        self.dt_cfl = min(0.40 * self.drs, 1.35 / max(max_ang_freq, 1.0e-6))

    def _rhs(
        self,
        u: np.ndarray,
        v: np.ndarray,
        inner_bc: str = "absorb",
        r_robin: float = 0.0,
        left_drive_u: Optional[np.ndarray] = None,
        left_drive_v: Optional[np.ndarray] = None,
    ) -> Tuple[np.ndarray, np.ndarray]:
        drs = self.drs
        du = np.zeros_like(u)
        d2u = np.zeros_like(u)

        # 4th-order radial derivatives in interior, 2nd-order at adjacent cells
        du[2:-2] = (-u[4:] + 8.0 * u[3:-1] - 8.0 * u[1:-3] + u[:-4]) / (12.0 * drs)
        d2u[2:-2] = (-u[4:] + 16.0 * u[3:-1] - 30.0 * u[2:-2] + 16.0 * u[1:-3] - u[:-4]) / (12.0 * drs * drs)
        du[1] = (u[2] - u[0]) / (2.0 * drs)
        d2u[1] = (u[2] - 2.0 * u[1] + u[0]) / (drs * drs)
        du[-2] = (u[-1] - u[-3]) / (2.0 * drs)
        d2u[-2] = (u[-1] - 2.0 * u[-2] + u[-3]) / (drs * drs)

        lu = u @ self.L_mat.T
        dv = self.inv_sig * (d2u + self.c_rs * du - self.ang_fac * lu - self.c_t * v - self.v_r * u)
        du_dt = v.copy()

        # Outer Sommerfeld absorbing BC at rs_max
        du_dt[-1] = -(3.0 * u[-1] - 4.0 * u[-2] + u[-3]) / (2.0 * drs)
        dv[-1] = -(3.0 * v[-1] - 4.0 * v[-2] + v[-3]) / (2.0 * drs)

        # Inner boundary at rs_min = -x_wall
        if inner_bc == "absorb":
            du_in = (-3.0 * u[0] + 4.0 * u[1] - u[2]) / (2.0 * drs)
            dv_in = (-3.0 * v[0] + 4.0 * v[1] - v[2]) / (2.0 * drs)
            damp = 1j * self.m * self.om_h + (-2.0 * self.s) * self.kap_h
            du_dt[0] = du_in - damp * u[0]
            dv[0] = dv_in - damp * v[0]
        elif inner_bc == "dirichlet":
            du_dt[0] = 0.0
            dv[0] = 0.0
        elif inner_bc == "robin_s0":
            # Well-posed SBP ghost-cell Robin BC for s=0:
            # (d_t + i m OmH - d_{r*}) u = r_robin * (d_t + i m OmH + d_{r*}) u
            # => d_{r*} u = alpha * (d_t + i m OmH) u where alpha = (1 - r_robin)/(1 + r_robin) >= 0 for |r_robin| <= 1!
            # Ghost elimination: d2u[0] = 2*(u[1]-u[0])/drs^2 - (2/drs)*alpha*(v[0] + i m OmH u[0])
            alpha_bc = (1.0 - r_robin) / (1.0 + r_robin)
            d2u_0 = 2.0 * (u[1] - u[0]) / (drs * drs) - (2.0 / drs) * alpha_bc * (v[0] + 1j * self.m * self.om_h * u[0])
            lu_0 = u[0] @ self.L_mat.T
            du_dt[0] = v[0]
            dv[0] = self.inv_sig[0] * (d2u_0 - self.ang_fac[0] * lu_0 - self.c_t[0] * v[0] - self.v_r[0] * u[0])
        elif inner_bc == "prescribed_dirichlet":
            assert left_drive_u is not None and left_drive_v is not None
            du_dt[0] = left_drive_v
            dv[0] = 0.0
        else:
            raise ValueError(f"Unknown inner_bc={inner_bc}")

        return du_dt, dv

    def killing_energy_and_flux_s0(self, u: np.ndarray, v: np.ndarray) -> Tuple[float, float, float]:
        """Exact Killing energy E and boundary fluxes (F_out, F_in) for s = 0 Kerr Teukolsky."""
        assert self.s == 0
        du = np.gradient(u, self.drs, axis=0)
        lu = u @ self.L_mat.T
        dens = (
            self.sig * (np.abs(v) ** 2)
            + np.abs(du) ** 2
            + self.ang_fac * np.real(np.conj(u) * lu)
            + self.v_r * (np.abs(u) ** 2)
        )
        e_r = np.sum(np.real(dens) * self.wq[None, :], axis=1)
        e_tot = float(np.trapezoid(e_r, self.rs))

        du_in = (-3.0 * u[0] + 4.0 * u[1] - u[2]) / (2.0 * self.drs)
        du_out = (3.0 * u[-1] - 4.0 * u[-2] + u[-3]) / (2.0 * self.drs)
        f_in = float(np.sum(2.0 * np.real(np.conj(v[0]) * du_in) * self.wq))
        f_out = float(np.sum(2.0 * np.real(np.conj(v[-1]) * du_out) * self.wq))
        return e_tot, f_out, f_in

    def evolve_primary(
        self,
        t_max: float = 120.0,
        rs_init: float = 14.0,
        sigma_init: float = 2.5,
        obs_rs: float = 42.0,
        inner_bc: str = "absorb",
        r_robin: float = 0.0,
        track_energy: bool = False,
    ) -> Dict[str, Any]:
        """Evolve a pure l=2 initial wavepacket in (2+1)D Kerr Teukolsky PDE."""
        n_steps = int(math.ceil(t_max / self.dt_cfl))
        dt = t_max / n_steps
        gauss = np.exp(-0.5 * ((self.rs - rs_init) / sigma_init) ** 2)
        dgauss = -((self.rs - rs_init) / (sigma_init ** 2)) * gauss
        u = (gauss[:, None] * np.ones((1, self.nth))).astype(np.complex128)
        # Ingoing initial wavepacket with mild complex carrier to excite positive-Re QNM cleanly
        v = (dgauss[:, None] * np.ones((1, self.nth)) - 0.35j * u).astype(np.complex128)
        if inner_bc == "dirichlet":
            u[0] = 0.0
            v[0] = 0.0

        # Exact 4-point Lagrange radial interpolation weights to obs_rs (zero grid-snapping error)
        i_obs = int(np.searchsorted(self.rs, obs_rs)) - 2
        i_obs = max(0, min(self.nrs - 4, i_obs))
        rs4 = self.rs[i_obs : i_obs + 4]
        lag_w = np.ones(4, dtype=np.float64)
        for a_i in range(4):
            for b_i in range(4):
                if a_i != b_i:
                    lag_w[a_i] *= (obs_rs - rs4[b_i]) / (rs4[a_i] - rs4[b_i])

        ts = np.zeros(n_steps + 1, dtype=np.float64)
        wf_l2 = np.zeros(n_steps + 1, dtype=np.complex128)
        wf_l3 = np.zeros(n_steps + 1, dtype=np.complex128)
        u_obs0 = lag_w @ u[i_obs : i_obs + 4]
        wf_l2[0] = np.sum(u_obs0 * self.proj_l2)
        wf_l3[0] = np.sum(u_obs0 * self.proj_l3)

        e0 = 0.0
        flux_int = 0.0
        if track_energy and self.s == 0:
            e0, f_out0, f_in0 = self.killing_energy_and_flux_s0(u, v)
            f_prev = f_out0 - f_in0

        for k in range(n_steps):
            k1u, k1v = self._rhs(u, v, inner_bc=inner_bc, r_robin=r_robin)
            k2u, k2v = self._rhs(u + 0.5 * dt * k1u, v + 0.5 * dt * k1v, inner_bc=inner_bc, r_robin=r_robin)
            k3u, k3v = self._rhs(u + 0.5 * dt * k2u, v + 0.5 * dt * k2v, inner_bc=inner_bc, r_robin=r_robin)
            k4u, k4v = self._rhs(u + dt * k3u, v + dt * k3v, inner_bc=inner_bc, r_robin=r_robin)
            u += (dt / 6.0) * (k1u + 2.0 * k2u + 2.0 * k3u + k4u)
            v += (dt / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)
            ts[k + 1] = (k + 1) * dt
            u_obs = lag_w @ u[i_obs : i_obs + 4]
            wf_l2[k + 1] = np.sum(u_obs * self.proj_l2)
            wf_l3[k + 1] = np.sum(u_obs * self.proj_l3)
            if track_energy and self.s == 0:
                _, fo, fi = self.killing_energy_and_flux_s0(u, v)
                f_cur = fo - fi
                flux_int += 0.5 * (f_prev + f_cur) * dt
                f_prev = f_cur

        out: Dict[str, Any] = {
            "t": ts,
            "dt": dt,
            "wf_l2": wf_l2,
            "wf_l3": wf_l3,
            "obs_rs": float(obs_rs),
            "finite": bool(np.all(np.isfinite(u)) and np.all(np.isfinite(wf_l2))),
            "max_abs_u": float(np.max(np.abs(u))),
        }
        if track_energy and self.s == 0:
            e1, _, _ = self.killing_energy_and_flux_s0(u, v)
            out["energy_balance"] = {
                "E0": float(e0),
                "E1": float(e1),
                "flux_integral": float(flux_int),
                "abs_residual": float(abs((e1 - e0) - flux_int)),
                "rel_residual": float(abs((e1 - e0) - flux_int) / max(abs(e0), 1.0e-30)),
            }
        return out

    def evolve_horizon_echo_injection(
        self,
        t_grid: np.ndarray,
        s_wall_t: np.ndarray,
        obs_rs: float = 42.0,
    ) -> Dict[str, Any]:
        """Inject a physical reflected outgoing wave S_wall(t) from the inner boundary r_* = rs_min
        into the (2+1)D s=-2 Kerr Teukolsky PDE and propagate through the full 2D Kerr barrier to I^+.

        Uses a smooth time-localized Dirichlet-characteristic injection at r_* = rs_min (strictly
        well-posed, zero feedback blowup) so the reflected gravitational pulse experiences full
        (2+1)D Kerr potential barrier transmission, QNM filtering, frame-dragging, and l=2<->l=3
        spheroidal mode mixing.
        """
        dt = float(t_grid[1] - t_grid[0])
        # Sub-step if t_grid dt exceeds dt_cfl
        sub = max(1, int(math.ceil(dt / self.dt_cfl)))
        dt_sub = dt / sub
        n_steps = len(t_grid) - 1

        # Precompute time derivative of boundary drive s_wall_t (pure l=2 angular profile at wall,
        # which then mixes into l=3, 4... inside the 2D Kerr exterior!)
        ds_wall = np.gradient(s_wall_t, dt)
        u = np.zeros((self.nrs, self.nth), dtype=np.complex128)
        v = np.zeros((self.nrs, self.nth), dtype=np.complex128)

        obs_idx = int(np.argmin(np.abs(self.rs - obs_rs)))
        wf_l2 = np.zeros(len(t_grid), dtype=np.complex128)
        wf_l3 = np.zeros(len(t_grid), dtype=np.complex128)
        ones_th = np.ones(self.nth, dtype=np.complex128)

        def drive_at(t_val: float) -> Tuple[np.ndarray, np.ndarray]:
            idx_f = t_val / dt
            i0 = min(max(int(idx_f), 0), n_steps - 1)
            frac = idx_f - i0
            s_val = (1.0 - frac) * s_wall_t[i0] + frac * s_wall_t[i0 + 1]
            ds_val = (1.0 - frac) * ds_wall[i0] + frac * ds_wall[i0 + 1]
            return s_val * ones_th, ds_val * ones_th

        for k in range(n_steps):
            t_base = float(t_grid[k])
            for j in range(sub):
                t0 = t_base + j * dt_sub
                tm = t0 + 0.5 * dt_sub
                t1 = t0 + dt_sub

                s0, ds0 = drive_at(t0)
                sm, dsm = drive_at(tm)
                s1, ds1 = drive_at(t1)

                u[0] = s0
                v[0] = ds0
                k1u, k1v = self._rhs(u, v, inner_bc="prescribed_dirichlet", left_drive_u=s0, left_drive_v=ds0)

                u1 = u + 0.5 * dt_sub * k1u
                v1 = v + 0.5 * dt_sub * k1v
                u1[0] = sm
                v1[0] = dsm
                k2u, k2v = self._rhs(u1, v1, inner_bc="prescribed_dirichlet", left_drive_u=sm, left_drive_v=dsm)

                u2 = u + 0.5 * dt_sub * k2u
                v2 = v + 0.5 * dt_sub * k2v
                u2[0] = sm
                v2[0] = dsm
                k3u, k3v = self._rhs(u2, v2, inner_bc="prescribed_dirichlet", left_drive_u=sm, left_drive_v=dsm)

                u3 = u + dt_sub * k3u
                v3 = v + dt_sub * k3v
                u3[0] = s1
                v3[0] = ds1
                k4u, k4v = self._rhs(u3, v3, inner_bc="prescribed_dirichlet", left_drive_u=s1, left_drive_v=ds1)

                u += (dt_sub / 6.0) * (k1u + 2.0 * k2u + 2.0 * k3u + k4u)
                v += (dt_sub / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)
                u[0] = s1
                v[0] = ds1

            wf_l2[k + 1] = np.sum(u[obs_idx] * self.proj_l2)
            wf_l3[k + 1] = np.sum(u[obs_idx] * self.proj_l3)

        return {
            "t": t_grid,
            "wf_l2": wf_l2,
            "wf_l3": wf_l3,
            "finite": bool(np.all(np.isfinite(u)) and np.all(np.isfinite(wf_l2))),
        }


def psi4_to_strain_fd(t: np.ndarray, psi4_t: np.ndarray, f_low_M: float = 0.12) -> np.ndarray:
    """Fixed-frequency integration (Reisswig & Pollney 2011) h_+ - i h_x = -int int psi_4 dt^2."""
    dt = float(t[1] - t[0])
    n = len(t)
    # Pad cleanly to avoid wrap-around
    n_pad = 1 << int(math.ceil(math.log2(2 * n)))
    freqs_w = 2.0 * math.pi * np.fft.fftfreq(n_pad, d=dt)
    # Note psi4 ~ e^{-i w t} => FFT(psi4) has peaks at NEGATIVE numpy freq; use effective |w| >= w_cut
    w_eff = np.where(np.abs(freqs_w) >= f_low_M, freqs_w, np.sign(freqs_w + 1.0e-30) * f_low_M)
    psi_f = np.fft.fft(psi4_t, n=n_pad)
    # Two integrations in time: divide by (-i w)^2 = -w^2; with h = -int int psi4 => +psi_f / w_eff^2
    # Apply smooth high-pass taper below f_low_M so DC drift is strictly zero
    hp = np.where(np.abs(freqs_w) >= 0.5 * f_low_M, 1.0 / (1.0 + (f_low_M / np.maximum(np.abs(freqs_w), 1.0e-12)) ** 6), 0.0)
    h_f = psi_f * hp / (w_eff * w_eff)
    return np.fft.ifft(h_f)[:n]


def estimate_offsource_psd(
    strain: np.ndarray,
    fs: float,
    t_merger_rel: float,
    excl_halfwidth: float = 2.0,
    nperseg_sec: float = 2.0,
) -> Tuple[np.ndarray, np.ndarray]:
    """Estimate one-sided Welch PSD strictly from off-source strain excluding merger/echo window."""
    n = len(strain)
    i_l0 = int(1.0 * fs)
    i_l1 = max(i_l0 + int(nperseg_sec * fs), int((t_merger_rel - excl_halfwidth) * fs))
    i_r0 = min(n - int(1.0 * fs) - int(nperseg_sec * fs), int((t_merger_rel + excl_halfwidth + 2.0) * fs))
    i_r1 = n - int(1.0 * fs)
    nperseg = int(nperseg_sec * fs)
    f1, p1 = welch(strain[i_l0:i_l1], fs=fs, nperseg=nperseg, window="hann")
    f2, p2 = welch(strain[i_r0:i_r1], fs=fs, nperseg=nperseg, window="hann")
    # Median-like robust average? Equal-length segments -> standard arithmetic average
    return f1, 0.5 * (p1 + p2)


def matched_filter_complex_snr(
    strain: np.ndarray,
    dt: float,
    f_psd: np.ndarray,
    p_psd: np.ndarray,
    template_complex: np.ndarray,
    f_low: float,
    f_high: float,
    tukey_alpha: float = 0.08,
) -> Tuple[np.ndarray, float]:
    """Exact properly normalized complex quadrature matched-filter SNR timeseries Z(t).

    Convention (standard LIGO FINDCHIRP):
      <a | b> = 4 Re int_{f_low}^{f_high} tilde{a}(f) tilde{b}^*(f) / S_n(f) df
    where continuous FT is tilde{a}(f) = dt * FFT(a).
    For analytic positive-frequency template h_+(t) - i h_x(t), the complex timeseries
      Z(t) = (4 / sigma) * int_{f_low}^{f_high} tilde{d}(f) tilde{h}^*(f) / S_n(f) * e^{2 pi i f t} df
    has Var(Re Z) = Var(Im Z) = 1 => E[|Z|^2] = 2 in stationary Gaussian noise,
    and phase-maximized log-likelihood ratio ln Lambda(t) = 0.5 * |Z(t)|^2 ~ Exp(1).
    Returns (Z(t), sigma_opt) where sigma_opt = sqrt(<h | h>).
    """
    n = len(strain)
    win = windows.tukey(n, alpha=tukey_alpha)
    df = 1.0 / (n * dt)
    ff = np.fft.fftfreq(n, d=dt)
    psd_full = np.interp(np.abs(ff), f_psd, p_psd)
    mask = (ff >= f_low) & (ff <= f_high)

    d_f = dt * np.fft.fft(strain * win)
    h_f = dt * np.fft.fft(template_complex)
    # Factor of 4 for one-sided PSD integrated over positive frequencies f in [f_low, f_high]
    # Note: for a complex analytic template whose energy lives strictly on f > 0 (factor 2 vs real cos),
    # use real-part normalization: h_plus = Re(template_complex) so sigma_opt matches physical h_+!
    hp_f = dt * np.fft.fft(template_complex.real)
    sigma2 = float(4.0 * np.sum((np.abs(hp_f[mask]) ** 2) / psd_full[mask]) * df)
    sigma = math.sqrt(max(sigma2, 1.0e-60))

    # Complex correlation using real-template positive-frequency projection:
    # 4 * int_0^inf d(f) hp^*(f) / Sn(f) e^{2 pi i f t} df = <d | h_+>(t) + i <d | h_x>(t)
    # Because Re(Z) = <d|h_+>/sigma has unit variance and Im(Z) = <d|h_x>/sigma (Hilbert quadrature) has unit variance!
    corr_f = np.zeros(n, dtype=np.complex128)
    corr_f[mask] = 4.0 * d_f[mask] * np.conj(hp_f[mask]) / psd_full[mask]
    # Note np.fft.ifft(X)[k] = (1/n) sum X[j] e^{+2 pi i j k / n}; multiply by (n * df) = 1/dt to get integral df!
    z_t = (np.fft.ifft(corr_f) * (n * df)) / sigma
    return z_t, sigma
