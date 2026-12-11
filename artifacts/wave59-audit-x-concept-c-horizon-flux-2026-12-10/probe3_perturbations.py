"""Probe 3: Independent Newtonian & synchronous coupled perturbation solvers, gauge invariance, doom control, RSD, ISW, and stress tests."""
import json
import math
import os
from pathlib import Path
import sys

for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[var] = "1"
sys.dont_write_bytecode = True

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.linalg import solve_triangular

from probe2_likelihood import (
    C_KM_S,
    OMEGA_GAMMA,
    OMEGA_RAD,
    SAMPLES,
    IndependentBackground,
    load_bao_rsd,
    subhorizon_growth_u,
)

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
TARGET_DIR = REPO / "exploratory/wave59_concept_c_horizon_flux_de"

K_GRID = np.array([0.0001, 0.00025, 0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2])
A_GRID = np.geomspace(0.0001, 1.0, 241)
RSD_Z_GRID = np.linspace(0.02, 1.5, 75)
ISW_Z_GRID = np.linspace(0.0, 2.0, 81)
F_NU = (OMEGA_RAD - OMEGA_GAMMA) / OMEGA_RAD


def _bg_scalars_and_jn(bg, n):
    """Evaluate background fields and finite-difference dJ/dN at N = ln(a)."""
    a = math.exp(n)
    rc, rb, rr, v, h2, q, j = bg.state_at_a(a)
    rc, rb, rr, v, h2, q, j = map(float, (rc, rb, rr, v, h2, q, j))
    dn = 1e-6
    _, _, _, _, _, _, jp = bg.state_at_a(math.exp(min(0.0, n + dn)))
    _, _, _, _, _, _, jm = bg.state_at_a(math.exp(n - dn))
    step = min(0.0, n + dn) - (n - dn)
    jn = float((jp - jm) / step)
    return rc, rb, rr, v, h2, q, j, jn


def solve_newtonian_independent(bg, modes=K_GRID, a_init=1e-7, output_a=A_GRID, alpha_mom=0.0):
    """Independent Newtonian-gauge ODE directly in (delta_c, delta_b, U_c, U_b, delta_r, U_r, Phi).

    When alpha_mom = 0 this solves the geodesic interacting vacuum system directly in
    standard Newtonian density contrasts (without PR 158's D_c variable change).
    When alpha_mom > 0 it injects non-geodesic momentum transfer Q^nu = Q[(1-a) u_c + a u_tot].
    """
    modes = np.asarray(modes, dtype=float)
    nm = len(modes)
    n0 = math.log(a_init)
    rc0, rb0, rr0, v0, h20, q0, j0, _ = _bg_scalars_and_jn(bg, n0)
    hub0 = (100.0 / C_KM_S) * a_init * math.sqrt(h20)
    k20 = (modes * bg.h / hub0) ** 2
    u0 = 2.0 * h20 / (3.0 * (rc0 + rb0) + 4.0 * rr0)
    d0 = -(2.0 / 3.0) * h20 * k20 / (rc0 + rb0 + (4.0 / 3.0) * rr0)

    # Initial conditions in standard Newtonian variables (delta_c, delta_b, U_c, U_b, delta_r, U_r, Phi).
    dc0 = d0 + (-3.0 + j0 / rc0) * u0
    db0 = d0 - 3.0 * u0
    dr0 = (4.0 / 3.0) * d0 - 4.0 * u0
    y0 = np.vstack([
        dc0,
        db0,
        np.full(nm, u0),
        np.full(nm, u0),
        dr0,
        np.full(nm, u0),
        np.ones(nm),
    ]).reshape(-1)

    def rhs(n, state):
        y = state.reshape(7, nm)
        dc, db, uc, ub, dr, ur, phi = y
        a = math.exp(n)
        rc, rb, rr, v, h2, q, j, jn = _bg_scalars_and_jn(bg, n)
        hub = (100.0 / C_KM_S) * a * math.sqrt(h2)
        k2 = (modes * bg.h / hub) ** 2

        phi_n = -phi + 1.5 * (rc * uc + rb * ub + (4.0 / 3.0) * rr * ur) / h2
        denom_tot = rc + rb + (4.0 / 3.0) * rr
        u_tot = (rc * uc + rb * ub + (4.0 / 3.0) * rr * ur) / denom_tot

        uc_n = phi - (1.0 + q) * uc + alpha_mom * (j / rc) * (u_tot - uc)
        ub_n = phi - (1.0 + q) * ub
        dr_n = -(4.0 / 3.0) * k2 * ur + 4.0 * phi_n
        ur_n = -q * ur + 0.25 * dr + phi

        if alpha_mom == 0.0:
            dc_n = -k2 * uc + 3.0 * phi_n + (j / rc) * (phi - dc + (-(1.0 + q) + (jn / j if abs(j) > 1e-300 else 0.0)) * uc)
        else:
            # Exact total-energy-conserving closure for delta_V = -J * u_eff.
            u_eff = (1.0 - alpha_mom) * uc + alpha_mom * u_tot
            rc_n = -3.0 * rc + j
            rb_n = -3.0 * rb
            rr_n = -4.0 * rr
            num_n = (
                rc_n * uc + rc * uc_n
                + rb_n * ub + rb * ub_n
                + (4.0 / 3.0) * (rr_n * ur + rr * ur_n)
            )
            den_n = rc_n + rb_n + (4.0 / 3.0) * rr_n
            utot_n = (num_n - u_tot * den_n) / denom_tot
            ueff_n = (1.0 - alpha_mom) * uc_n + alpha_mom * utot_n
            dc_n = -k2 * uc + 3.0 * phi_n + (jn * u_eff + j * ueff_n - j * dc) / rc

        db_n = -k2 * ub + 3.0 * phi_n
        return np.vstack([dc_n, db_n, uc_n, ub_n, dr_n, ur_n, phi_n]).reshape(-1)

    sol = solve_ivp(
        rhs,
        (n0, 0.0),
        y0,
        method="RK45",
        t_eval=np.log(output_a),
        rtol=1e-9,
        atol=1e-11,
        max_step=0.1,
    )
    if not sol.success:
        raise RuntimeError("independent Newtonian solver failed: " + sol.message)

    y = sol.y.reshape(7, nm, -1)
    dc, db, uc, ub, dr, ur, phi = y
    rc, rb, rr, v, h2, q, j = bg.state_at_a(output_a)
    hub = (100.0 / C_KM_S) * output_a * np.sqrt(h2)
    k2 = (modes[:, None] * bg.h / hub[None, :]) ** 2

    u_tot = (rc * uc + rb * ub + (4.0 / 3.0) * rr * ur) / (rc + rb + (4.0 / 3.0) * rr)
    u_eff = (1.0 - alpha_mom) * uc + alpha_mom * u_tot
    delta_v = -j * u_eff
    phi_n = -phi + 1.5 * (rc * uc + rb * ub + (4.0 / 3.0) * rr * ur) / h2
    momentum = rc * uc + rb * ub + (4.0 / 3.0) * rr * ur
    energy = rc * dc + rb * db + rr * dr + delta_v
    h00 = k2 * phi + 1.5 * (energy + 3.0 * momentum) / h2
    cons = float(np.max(np.abs(h00) / (1.0 + np.abs(k2 * phi) + 1.5 * (np.abs(energy) + 3.0 * np.abs(momentum)) / h2)))

    # CDM-rest-frame density contrasts.
    dc_rest = dc - (-3.0 + j / rc) * uc
    db_rest = db + 3.0 * ub
    dm_rest = (rc * dc_rest + rb * db_rest) / (rc + rb)
    vel_growth = -k2 * (rc * uc + rb * ub) / (rc + rb)
    isw = 2.0 * hub[None, :] * phi_n
    return {
        "delta_c": dc,
        "delta_b": db,
        "delta_r": dr,
        "delta_v": delta_v,
        "U_c": uc,
        "U_b": ub,
        "U_r": ur,
        "Phi": phi,
        "Psi": phi,
        "d_m": dm_rest,
        "vel_growth": vel_growth,
        "isw": isw,
        "constraint": cons,
    }


def solve_synchronous_independent(bg, modes=K_GRID, a_init=1e-7, output_a=A_GRID):
    """Independent CDM-comoving synchronous-gauge solver with exact gauge transformation back to Newtonian."""
    modes = np.asarray(modes, dtype=float)
    nm = len(modes)
    n0 = math.log(a_init)
    rc0, rb0, rr0, v0, h20, q0, j0, _ = _bg_scalars_and_jn(bg, n0)
    hub0 = (100.0 / C_KM_S) * a_init * math.sqrt(h20)
    k20 = (modes * bg.h / hub0) ** 2
    u0 = 2.0 * h20 / (3.0 * (rc0 + rb0) + 4.0 * rr0)
    d0 = -(2.0 / 3.0) * h20 * k20 / (rc0 + rb0 + (4.0 / 3.0) * rr0)

    # State: (delta_c_s, delta_b_s, W_b, delta_r_s, W_r, eta_s, h_N)
    y0 = np.vstack([
        d0,
        d0,
        np.zeros(nm),
        (4.0 / 3.0) * d0,
        np.zeros(nm),
        np.full(nm, 1.0 + u0),
        2.0 * k20 * u0,
    ]).reshape(-1)

    def rhs(n, state):
        y = state.reshape(7, nm)
        dcs, dbs, wb, drs, wr, etas, hn = y
        a = math.exp(n)
        rc, rb, rr, v, h2, q, j = (float(x) for x in bg.state_at_a(a))
        hub = (100.0 / C_KM_S) * a * math.sqrt(h2)
        k2 = (modes * bg.h / hub) ** 2

        etas_n = 1.5 * (rb * wb + (4.0 / 3.0) * rr * wr) / h2
        h_nn = -(1.0 - q) * hn - 3.0 * (rc * dcs + rb * dbs + 2.0 * rr * drs) / h2
        dcs_n = -0.5 * hn - (j / rc) * dcs
        dbs_n = -k2 * wb - 0.5 * hn
        wb_n = -(1.0 + q) * wb
        drs_n = -(4.0 / 3.0) * k2 * wr - (2.0 / 3.0) * hn
        wr_n = -q * wr + 0.25 * drs
        return np.vstack([dcs_n, dbs_n, wb_n, drs_n, wr_n, etas_n, h_nn]).reshape(-1)

    sol = solve_ivp(
        rhs,
        (n0, 0.0),
        y0,
        method="DOP853",
        t_eval=np.log(output_a),
        rtol=1e-11,
        atol=1e-13,
        max_step=0.08,
    )
    if not sol.success:
        raise RuntimeError("synchronous solver failed: " + sol.message)

    y = sol.y.reshape(7, nm, -1)
    dcs, dbs, wb, drs, wr, etas, hn = y
    rc, rb, rr, v, h2, q, j = bg.state_at_a(output_a)
    hub = (100.0 / C_KM_S) * output_a * np.sqrt(h2)
    k2 = (modes[:, None] * bg.h / hub[None, :]) ** 2

    # Independent synchronous 00 energy constraint check.
    c00 = k2 * etas - 0.5 * hn + 1.5 * (rc * dcs + rb * dbs + rr * drs) / h2
    scale = 1.0 + np.abs(k2 * etas) + 0.5 * np.abs(hn) + 1.5 * (np.abs(rc * dcs) + np.abs(rb * dbs) + np.abs(rr * drs)) / h2
    sync_cons = float(np.max(np.abs(c00) / scale))

    # Transform back to Newtonian gauge via Ma & Bertschinger gauge map.
    etas_n = 1.5 * (rb * wb + (4.0 / 3.0) * rr * wr) / h2
    uc_from_sync = (hn + 6.0 * etas_n) / (2.0 * k2)
    phi_from_sync = etas - uc_from_sync
    ub_from_sync = wb + uc_from_sync
    ur_from_sync = wr + uc_from_sync
    dc_from_sync = dcs + (-3.0 + j / rc) * uc_from_sync
    db_from_sync = dbs - 3.0 * uc_from_sync
    dv_from_sync = -j * uc_from_sync
    phi_n_from_sync = -phi_from_sync + 1.5 * (rc * uc_from_sync + rb * ub_from_sync + (4.0 / 3.0) * rr * ur_from_sync) / h2
    isw_from_sync = 2.0 * hub[None, :] * phi_n_from_sync
    dm_rest = (rc * dcs + rb * (dbs + 3.0 * wb)) / (rc + rb)
    return {
        "Phi": phi_from_sync,
        "delta_c": dc_from_sync,
        "delta_b": db_from_sync,
        "delta_v": dv_from_sync,
        "U_c": uc_from_sync,
        "d_m": dm_rest,
        "isw": isw_from_sync,
        "sync_constraint": sync_cons,
    }


def solve_neutrino_shear_and_rad_coupling(bg, modes=K_GRID, a_init=1e-7, output_a=A_GRID, eps_rad=0.0):
    """Newtonian solver including massless-neutrino free-streaming shear (Phi != Psi) and optional radiation coupling."""
    modes = np.asarray(modes, dtype=float)
    nm = len(modes)
    n0 = math.log(a_init)
    rc0, rb0, rr0, v0, h20, q0, j0, _ = _bg_scalars_and_jn(bg, n0)
    hub0 = (100.0 / C_KM_S) * a_init * math.sqrt(h20)
    k20 = (modes * bg.h / hub0) ** 2

    # Adiabatic superhorizon ICs with neutrino shear Phi0 = 1, Psi0 = 1 / (1 + 2/5 f_nu).
    psi0 = 1.0 / (1.0 + 0.4 * F_NU)
    u0 = 0.5 * psi0
    sig0 = (1.0 / 15.0) * k20 * psi0
    dc0 = -1.5 * psi0
    db0 = -1.5 * psi0
    dg0 = -2.0 * psi0
    dn0 = -2.0 * psi0

    # State (10 x nm): dc, db, uc, ub, dg, ug, dnu, unu, sig_nu, F3_nu, Phi (11 vars)
    y0 = np.vstack([
        np.full(nm, dc0),
        np.full(nm, db0),
        np.full(nm, u0),
        np.full(nm, u0),
        np.full(nm, dg0),
        np.full(nm, u0),
        np.full(nm, dn0),
        np.full(nm, u0),
        sig0,
        np.zeros(nm),
        np.ones(nm),
    ]).reshape(-1)

    def rhs(n, state):
        y = state.reshape(11, nm)
        dc, db, uc, ub, dg, ug, dnu, unu, sig, f3, phi = y
        a = math.exp(n)
        rc, rb, rr, v, h2, q, j, jn = _bg_scalars_and_jn(bg, n)
        rg = (1.0 - F_NU) * rr
        rnu = F_NU * rr
        hub = (100.0 / C_KM_S) * a * math.sqrt(h2)
        k_over_h = modes * bg.h / hub
        k2 = k_over_h ** 2

        psi = phi - 6.0 * (rnu / h2) * sig / k2
        phi_n = -psi + 1.5 * (rc * uc + rb * ub + (4.0 / 3.0) * (rg * ug + rnu * unu)) / h2

        jc = (1.0 - eps_rad) * j
        jr = eps_rad * j
        jcn = (1.0 - eps_rad) * jn
        jrn = eps_rad * jn

        uc_n = psi - (1.0 + q) * uc
        ub_n = psi - (1.0 + q) * ub
        dc_n = -k2 * uc + 3.0 * phi_n + (jc / rc) * (psi - dc + (-(1.0 + q) + (jcn / jc if abs(jc) > 1e-300 else 0.0)) * uc)
        db_n = -k2 * ub + 3.0 * phi_n

        # Photons (tight-coupled fluid proxy + optional vacuum-radiation coupling jr).
        dg_n = -(4.0 / 3.0) * k2 * ug + 4.0 * phi_n + (jr / rg) * (psi - dg + (-(1.0 + q) + (jrn / jr if abs(jr) > 1e-300 else 0.0)) * uc) if eps_rad > 0.0 else -(4.0 / 3.0) * k2 * ug + 4.0 * phi_n
        ug_n = -q * ug + 0.25 * dg + psi + (jr / ((4.0 / 3.0) * rg)) * (uc - ug) if eps_rad > 0.0 else -q * ug + 0.25 * dg + psi

        # Massless neutrino Boltzmann hierarchy truncated at l=3 (Ma & Bertschinger eq. 51).
        dnu_n = -(4.0 / 3.0) * k2 * unu + 4.0 * phi_n
        unu_n = -q * unu + 0.25 * dnu - sig + psi
        sig_n = (4.0 / 15.0) * k2 * unu - 0.3 * k_over_h * f3
        # Radiation-to-matter conformal time approximation: k*eta ~ k_over_h * (1 if rad else 2).
        k_eta = np.maximum(k_over_h, 1e-8) * (1.0 + 1.0 / (1.0 + rr / max(rc + rb, 1e-30)))
        f4_trunc = (7.0 / k_eta) * f3 - 2.0 * sig
        f3_n = (6.0 / 7.0) * k_over_h * sig - (4.0 / 7.0) * k_over_h * f4_trunc
        return np.vstack([dc_n, db_n, uc_n, ub_n, dg_n, ug_n, dnu_n, unu_n, sig_n, f3_n, phi_n]).reshape(-1)

    sol = solve_ivp(
        rhs,
        (n0, 0.0),
        y0,
        method="Radau",
        t_eval=np.log(output_a),
        rtol=1e-7,
        atol=1e-9,
        max_step=0.15,
    )
    if not sol.success:
        raise RuntimeError("neutrino-shear solver failed: " + sol.message)

    y = sol.y.reshape(11, nm, -1)
    dc, db, uc, ub, dg, ug, dnu, unu, sig, f3, phi = y
    rc, rb, rr, v, h2, q, j = bg.state_at_a(output_a)
    rg = (1.0 - F_NU) * rr
    rnu = F_NU * rr
    hub = (100.0 / C_KM_S) * output_a * np.sqrt(h2)
    k2 = (modes[:, None] * bg.h / hub[None, :]) ** 2
    psi = phi - 6.0 * (rnu[None, :] / h2[None, :]) * sig / k2
    phi_n = -psi + 1.5 * (rc * uc + rb * ub + (4.0 / 3.0) * (rg * ug + rnu * unu)) / h2
    # Compute d(Phi + Psi)/deta using spline derivative on output grid.
    n_out = np.log(output_a)
    weyl_n = CubicSpline(n_out, phi + psi, axis=1).derivative()(n_out)
    isw = hub[None, :] * weyl_n
    slip_early = float(np.max(np.abs((phi[:, 0] - psi[:, 0]) / psi[:, 0])))
    slip_late = float(np.max(np.abs((phi[:, -1] - psi[:, -1]) / np.maximum(np.abs(psi[:, -1]), 1e-12))))
    dc_rest = dc - (-3.0 + (1.0 - eps_rad) * j / rc) * uc
    db_rest = db + 3.0 * ub
    dm_rest = (rc * dc_rest + rb * db_rest) / (rc + rb)
    vel_growth = -k2 * (rc * uc + rb * ub) / (rc + rb)
    return {
        "Phi": phi,
        "Psi": psi,
        "isw": isw,
        "d_m": dm_rest,
        "vel_growth": vel_growth,
        "slip_early_a1e4": slip_early,
        "slip_late_z0": slip_late,
        "max_abs_Phi": float(np.max(np.abs(phi))),
    }


def independent_doom_verification():
    """Independently verify VMM (0804.0232) wrong-sign w=-0.99 doom instability using Radau."""
    w = -0.99
    eps = 1.0 + w
    ratio = 3.0 * w + 2.0
    doom_factor = -ratio / (3.0 * eps)
    # Exact quadratic eigenvalue of 2x2 leading VMM radiation-era entropy system + metric weight 3.
    M_grow = np.array([
        [-3.0 * (1.0 - w) - ratio, -9.0 * (1.0 - w * w) + 3.0 * ratio * (1.0 - w)],
        [1.0 / eps, 1.0 - 2.0 * ratio / eps],
    ])
    M_flip = np.array([
        [-3.0 * (1.0 - w) + ratio, -9.0 * (1.0 - w * w) - 3.0 * ratio * (1.0 - w)],
        [1.0 / eps, 1.0 + 2.0 * ratio / eps],
    ])
    eig_grow = float(np.max(np.real(np.linalg.eigvals(M_grow)))) + 3.0
    analytic_formula = (-(1.0 + 2.0 * w) + math.sqrt(3.0 * w * w - 2.0)) / eps

    n_grid = np.linspace(0.0, 0.5, 101)
    sol_flip = solve_ivp(lambda _, s: M_flip @ s, (0.0, 0.5), [1.0, 0.0], t_eval=n_grid, method="Radau", rtol=1e-11, atol=1e-13)
    flip_log_gain = float(math.log(np.linalg.norm(sol_flip.y[:, -1])) + 3.0 * 0.5)

    # Full finite-k Einstein-fluid integration with Radau (independent of PR 158 DOP853).
    gamma = -0.067
    k_val = 0.0001 * 0.67
    wc, wb = 0.120, 0.022
    x0 = gamma * wc / (math.sqrt(OMEGA_RAD) * ratio)
    n_fk = np.linspace(math.log(1e-6), math.log(1e-6) + 0.5, 101)

    def scalars(x, st):
        a = math.exp(x)
        c, b, r, v = st[0] / a ** 3, wb / a ** 3, OMEGA_RAD / a ** 4, st[1] / a
        h2 = c + b + r + v
        q = -1.0 + (1.5 * (c + b + eps * v) + 2.0 * r) / h2
        k2 = (k_val * C_KM_S / 100.0 / (a * math.sqrt(h2))) ** 2
        rate = gamma / math.sqrt(h2)
        return c, b, r, v, h2, q, k2, rate

    def rhs_fk(x, y):
        c, b, r, v, h2, q, k2, rate = scalars(x, y[:2])
        dc, db, uc, dr, ur, dv, uv, phi = y[2:]
        rat = rate * c / v
        phi_n = -phi + 1.5 * ((c + b) * uc + (4.0 / 3.0) * r * ur + eps * v * uv) / h2
        return [
            -rate * y[0],
            (1.0 - 3.0 * eps) * y[1] + math.exp(x) * rate * c,
            -k2 * uc + 3.0 * phi_n - rate * phi,
            -k2 * uc + 3.0 * phi_n,
            phi - (1.0 + q) * uc,
            -(4.0 / 3.0) * k2 * ur + 4.0 * phi_n,
            -q * ur + 0.25 * dr + phi,
            -3.0 * (1.0 - w) * dv - eps * k2 * uv - 9.0 * (1.0 - w * w) * uv + 3.0 * eps * phi_n
            + rat * (dc - dv + 3.0 * (1.0 - w) * uv + phi),
            (2.0 - q) * uv + dv / eps + phi + (rat / eps) * (uc - 2.0 * uv),
            phi_n,
        ]

    c0, _, _, v0, h20, _, k20, _ = scalars(n_fk[0], (wc, x0))
    y_init = [wc, x0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, -1.5 * v0 / (h20 * k20)]
    sol_fk = solve_ivp(rhs_fk, (n_fk[0], n_fk[-1]), y_init, t_eval=n_fk, method="Radau", rtol=1e-10, atol=1e-32)
    if not sol_fk.success:
        raise RuntimeError("finite-k doom solver failed")
    a_arr = np.exp(n_fk)
    c_a = sol_fk.y[0] / a_arr ** 3
    b_a = wb / a_arr ** 3
    r_a = OMEGA_RAD / a_arr ** 4
    v_a = sol_fk.y[1] / a_arr
    h2_a = c_a + b_a + r_a + v_a
    k2_a = (k_val * C_KM_S / 100.0 / (a_arr * np.sqrt(h2_a))) ** 2
    dc_a, db_a, uc_a, dr_a, ur_a, dv_a, uv_a, phi_a = sol_fk.y[2:]
    mom_a = (c_a + b_a) * uc_a + (4.0 / 3.0) * r_a * ur_a + eps * v_a * uv_a
    eng_a = c_a * dc_a + b_a * db_a + r_a * dr_a + v_a * dv_a
    terms_a = np.abs(k2_a * phi_a) + 1.5 * (np.abs(eng_a) + 3.0 * np.abs(mom_a)) / h2_a
    fk_cons = float(np.max(np.abs(k2_a * phi_a + 1.5 * (eng_a + 3.0 * mom_a) / h2_a) / terms_a))
    ent = np.log(np.hypot(dv_a, uv_a) * v_a / r_a)
    fk_exp = float((ent[-1] - ent[-11]) / (n_fk[-1] - n_fk[-11]))
    fk_log_gain = float(ent[-1] - ent[0])
    metric_log_gain = float(math.log(abs(phi_a[-1] / phi_a[0])))
    return {
        "w": w,
        "doom_factor": doom_factor,
        "analytic_exponent": analytic_formula,
        "matrix_eigenvalue_plus_3": eig_grow,
        "finite_k_exponent": fk_exp,
        "finite_k_log_gain": fk_log_gain,
        "metric_log_gain": metric_log_gain,
        "finite_k_constraint": fk_cons,
        "flipped_sign_log_gain": flip_log_gain,
    }


def run():
    target_ev = json.loads((TARGET_DIR / "results/evidence.json").read_text())
    target_pert = json.loads((TARGET_DIR / "results/perturbations.json").read_text())
    _, _, _, _, z_rsd, y_rsd, rsd_l = load_bao_rsd()

    n_grid = np.log(A_GRID)
    k005_idx = int(np.flatnonzero(K_GRID == 0.005)[0])
    k01_idx = int(np.flatnonzero(K_GRID == 0.1)[0])

    per_model = {}
    max_newt_cons = 0.0
    max_sync_cons = 0.0
    max_gauge_rel = 0.0
    max_phi_diff_vs_target = 0.0
    max_rsd_diff_vs_target = 0.0
    max_isw_ratio_diff_vs_target = 0.0
    all_fs8_vals = []
    all_rsd_chi2 = []
    all_isw_ratios = []
    tau_crits = []

    for sample in SAMPLES:
        per_model[sample] = {}
        lcdm_p = target_ev["panel"][sample]["joint"]["LCDM"]["parameters"]
        bg_lcdm = IndependentBackground("LCDM", lcdm_p, precise=True)
        newt_lcdm = solve_newtonian_independent(bg_lcdm)
        isw_lcdm_z0 = float(newt_lcdm["isw"][k005_idx, -1])

        for model in ("C-I", "C-II", "C-III"):
            p = target_ev["panel"][sample]["joint"][model]["parameters"]
            bg = IndependentBackground(model, p, precise=True)
            phys_bg = bg.physical_diagnostics()
            tau_crits.append(phys_bg["tau_crit"])

            newt = solve_newtonian_independent(bg)
            sync = solve_synchronous_independent(bg)

            max_newt_cons = max(max_newt_cons, newt["constraint"])
            max_sync_cons = max(max_sync_cons, sync["sync_constraint"])

            # Gauge invariance across all 11 modes and 241 scale factors.
            phi_gauge_rel = float(np.max(np.abs(newt["Phi"] - sync["Phi"])) / np.max(np.abs(newt["Phi"])))
            isw_gauge_rel = float(np.max(np.abs(newt["isw"] - sync["isw"])) / np.max(np.abs(newt["isw"])))
            dc_gauge_rel = float(np.max(np.abs(newt["delta_c"] - sync["delta_c"])) / np.max(np.abs(newt["delta_c"])))
            gauge_rel = max(phi_gauge_rel, isw_gauge_rel, dc_gauge_rel)
            max_gauge_rel = max(max_gauge_rel, gauge_rel)

            # Compare against PR 158 archived perturbations.json.
            tp = target_pert[sample][model]
            phi_target_diff = abs(float(np.max(np.abs(newt["Phi"]))) - tp["max_abs_Phi"]) / tp["max_abs_Phi"]
            max_phi_diff_vs_target = max(max_phi_diff_vs_target, phi_target_diff)

            # Full coupled RSD at k=0.1 and subhorizon RSD on grid & data redshifts.
            f_vel_grid, _ = subhorizon_growth_u(bg, RSD_Z_GRID)
            fs8_grid = p["sigma8"] * f_vel_grid
            all_fs8_vals.extend(fs8_grid.tolist())

            f_vel_data, _ = subhorizon_growth_u(bg, z_rsd)
            fs8_data = p["sigma8"] * f_vel_data
            fs8_coupled = p["sigma8"] * CubicSpline(n_grid, newt["vel_growth"][k01_idx])(-np.log1p(z_rsd)) / newt["d_m"][k01_idx, -1]
            rsd_white = solve_triangular(rsd_l, fs8_data - y_rsd, lower=True)
            rsd_chi2 = float(rsd_white @ rsd_white)
            all_rsd_chi2.append(rsd_chi2)

            rsd_diff = float(np.max(np.abs(fs8_coupled - np.asarray(tp["rsd_coupled_k_0p1"]))))
            max_rsd_diff_vs_target = max(max_rsd_diff_vs_target, rsd_diff)

            isw_z0_ratio = float(newt["isw"][k005_idx, -1] / isw_lcdm_z0)
            all_isw_ratios.append(isw_z0_ratio)
            isw_ratio_diff = abs(isw_z0_ratio - tp["isw_z0_ratio_vs_lcdm_by_k"][k005_idx])
            max_isw_ratio_diff_vs_target = max(max_isw_ratio_diff_vs_target, isw_ratio_diff)

            per_model[sample][model] = {
                "newtonian_constraint": newt["constraint"],
                "synchronous_constraint": sync["sync_constraint"],
                "gauge_rel_diff": {"Phi": phi_gauge_rel, "isw": isw_gauge_rel, "delta_c": dc_gauge_rel},
                "phi_max_rel_diff_vs_target": phi_target_diff,
                "rsd_chi2": rsd_chi2,
                "rsd_fs8_grid_min": float(np.min(fs8_grid)),
                "rsd_fs8_grid_max": float(np.max(fs8_grid)),
                "rsd_coupled_max_abs_diff_vs_target": rsd_diff,
                "isw_z0_k005": float(newt["isw"][k005_idx, -1]),
                "isw_z0_k005_ratio_vs_lcdm": isw_z0_ratio,
                "isw_ratio_abs_diff_vs_target": isw_ratio_diff,
                "tau_crit": phys_bg["tau_crit"],
            }

    # Stress Test 3a: Non-zero momentum transfer (alpha_mom = 0.25, 0.5, 1.0) on DESY5 C-I, C-II, C-III.
    mom_stress = {}
    max_mom_fs8_shift = 0.0
    for model in ("C-I", "C-II", "C-III"):
        p = target_ev["panel"]["DESY5"]["joint"][model]["parameters"]
        bg = IndependentBackground(model, p, precise=True)
        base = solve_newtonian_independent(bg, modes=np.array([0.005, 0.1]), alpha_mom=0.0)
        base_fs8 = p["sigma8"] * CubicSpline(n_grid, base["vel_growth"][1])(-np.log1p(z_rsd)) / base["d_m"][1, -1]
        base_isw = float(base["isw"][0, -1])
        mom_stress[model] = {}
        for alpha in (0.25, 0.5, 1.0):
            pert = solve_newtonian_independent(bg, modes=np.array([0.005, 0.1]), alpha_mom=alpha)
            fs8_p = p["sigma8"] * CubicSpline(n_grid, pert["vel_growth"][1])(-np.log1p(z_rsd)) / pert["d_m"][1, -1]
            rel_fs8 = float(np.max(np.abs(fs8_p - base_fs8) / np.abs(base_fs8)))
            rel_isw = abs(float(pert["isw"][0, -1]) - base_isw) / abs(base_isw)
            max_mom_fs8_shift = max(max_mom_fs8_shift, rel_fs8)
            mom_stress[model][f"alpha_{alpha:.2f}"] = {
                "constraint": pert["constraint"],
                "max_fs8_rel_shift": rel_fs8,
                "isw_z0_k005_rel_shift": rel_isw,
                "max_abs_Phi": float(np.max(np.abs(pert["Phi"]))),
            }

    # Stress Test 3b: Massless neutrino free-streaming shear (Phi != Psi) & radiation coupling.
    nu_stress = {}
    max_nu_isw_shift = 0.0
    bg_lcdm_d5 = IndependentBackground("LCDM", target_ev["panel"]["DESY5"]["joint"]["LCDM"]["parameters"], precise=True)
    lcdm_noshear = solve_newtonian_independent(bg_lcdm_d5, modes=np.array([0.005, 0.1]))
    lcdm_shear = solve_neutrino_shear_and_rad_coupling(bg_lcdm_d5, modes=np.array([0.005, 0.1]), eps_rad=0.0)

    for model in ("C-I", "C-II", "C-III"):
        p = target_ev["panel"]["DESY5"]["joint"][model]["parameters"]
        bg = IndependentBackground(model, p, precise=True)
        base = solve_newtonian_independent(bg, modes=np.array([0.005, 0.1]))
        sh = solve_neutrino_shear_and_rad_coupling(bg, modes=np.array([0.005, 0.1]), eps_rad=0.0)
        isw_abs_shift = abs(float(sh["isw"][0, -1]) - float(base["isw"][0, -1])) / abs(float(base["isw"][0, -1]))
        ratio_noshear = float(base["isw"][0, -1] / lcdm_noshear["isw"][0, -1])
        ratio_shear = float(sh["isw"][0, -1] / lcdm_shear["isw"][0, -1])
        ratio_shift = abs(ratio_shear - ratio_noshear) / ratio_noshear
        max_nu_isw_shift = max(max_nu_isw_shift, isw_abs_shift)
        nu_stress[model] = {
            "slip_early_a1e4": sh["slip_early_a1e4"],
            "slip_late_z0": sh["slip_late_z0"],
            "isw_z0_k005_abs_rel_shift": isw_abs_shift,
            "isw_ratio_noshear": ratio_noshear,
            "isw_ratio_with_shear": ratio_shear,
            "isw_ratio_rel_shift": ratio_shift,
            "max_abs_Phi": sh["max_abs_Phi"],
        }

    # Stress Test 3c: Small radiation-sector coupling (eps_rad = 1e-3, 1e-2, 1e-1) on DESY5 C-I.
    rad_stress = {}
    p_c1 = target_ev["panel"]["DESY5"]["joint"]["C-I"]["parameters"]
    bg_c1 = IndependentBackground("C-I", p_c1, precise=True)
    sh_c1_0 = solve_neutrino_shear_and_rad_coupling(bg_c1, modes=np.array([0.005, 0.1]), eps_rad=0.0)
    for eps_r in (0.001, 0.01, 0.1):
        sh_r = solve_neutrino_shear_and_rad_coupling(bg_c1, modes=np.array([0.005, 0.1]), eps_rad=eps_r)
        isw_shift_r = abs(float(sh_r["isw"][0, -1]) - float(sh_c1_0["isw"][0, -1])) / abs(float(sh_c1_0["isw"][0, -1]))
        rad_stress[f"eps_rad_{eps_r:g}"] = {
            "isw_z0_k005_rel_shift_vs_shear_base": isw_shift_r,
            "max_abs_Phi": sh_r["max_abs_Phi"],
            "slip_early_a1e4": sh_r["slip_early_a1e4"],
            "stable": bool(np.all(np.isfinite(sh_r["Phi"])) and sh_r["max_abs_Phi"] < 5.0),
        }

    # Stress Test 3d: Cold-interior entropy sweep tau in [0.1, 1.5].
    tau_grid = [0.1, 0.2, 0.3, 0.4, 0.5, 0.535, 0.6, 0.8, 1.0, 1.5]
    cold_sweep = {}
    for model in ("C-I", "C-II", "C-III"):
        p = target_ev["panel"]["DESY5"]["joint"][model]["parameters"]
        bg = IndependentBackground(model, p, precise=True)
        u_g = np.linspace(0.0, math.log(1101.0), 4401)
        q_g = bg.state_at_a(np.exp(-u_g))[5]
        cold_sweep[model] = {
            "tau_crit": float(-np.min(q_g)),
            "gsl_min_by_tau": {f"{tau:.3f}": float(np.min((1.0 + q_g) * (1.0 + q_g / tau))) for tau in tau_grid},
        }

    # Also verify coupled perturbation stability of C-2P best fit if probe2.json exists!
    c2p_pert = None
    probe2_path = ROOT / "results/probe2.json"
    if probe2_path.is_file():
        p2_data = json.loads(probe2_path.read_text())
        c2p_pert = {}
        for sample in SAMPLES:
            row = p2_data["stress_2b_covariant_c2p"][sample]["joint"]
            bg2 = IndependentBackground("C-2P", row["parameters"], precise=True)
            n2 = solve_newtonian_independent(bg2, modes=np.array([0.0001, 0.005, 0.05, 0.1]))
            s2 = solve_synchronous_independent(bg2, modes=np.array([0.0001, 0.005, 0.05, 0.1]))
            g2 = float(np.max(np.abs(n2["Phi"] - s2["Phi"])) / np.max(np.abs(n2["Phi"])))
            c2p_pert[sample] = {
                "newtonian_constraint": n2["constraint"],
                "synchronous_constraint": s2["sync_constraint"],
                "gauge_rel_diff_Phi": g2,
                "max_abs_Phi": float(np.max(np.abs(n2["Phi"]))),
                "stable": bool(n2["constraint"] < 1e-6 and g2 < 1e-4 and np.max(np.abs(n2["Phi"])) < 5.0),
            }

    doom = independent_doom_verification()
    return {
        "per_model": per_model,
        "doom": doom,
        "stress_momentum_transfer": mom_stress,
        "stress_neutrino_shear": nu_stress,
        "stress_radiation_coupling": rad_stress,
        "stress_cold_interior": cold_sweep,
        "c2p_perturbations": c2p_pert,
        "summary": {
            "independent_newtonian_max_constraint": max_newt_cons,
            "independent_synchronous_max_constraint": max_sync_cons,
            "synchronous_vs_newtonian_max_rel_diff": max_gauge_rel,
            "target_vs_independent_phi_max_rel_diff": max_phi_diff_vs_target,
            "doom_analytic_exponent": doom["analytic_exponent"],
            "doom_finite_k_exponent": doom["finite_k_exponent"],
            "doom_metric_log_gain": doom["metric_log_gain"],
            "doom_flipped_sign_log_gain": doom["flipped_sign_log_gain"],
            "rsd_fsigma8_min": float(min(all_fs8_vals)),
            "rsd_fsigma8_max": float(max(all_fs8_vals)),
            "rsd_chi2_min": float(min(all_rsd_chi2)),
            "rsd_chi2_max": float(max(all_rsd_chi2)),
            "rsd_max_abs_diff_vs_target": max_rsd_diff_vs_target,
            "isw_ratio_min": float(min(all_isw_ratios)),
            "isw_ratio_max": float(max(all_isw_ratios)),
            "isw_ratio_max_abs_diff_vs_target": max_isw_ratio_diff_vs_target,
            "momentum_transfer_tested": True,
            "neutrino_shear_tested": True,
            "radiation_coupling_tested": True,
            "neutrino_shear_max_isw_rel_shift": max_nu_isw_shift,
            "momentum_transfer_max_fs8_rel_shift": max_mom_fs8_shift,
            "cold_interior_tau_crit_max": float(max(tau_crits)),
            "nongeodesic_or_shear_scope_note": bool(max_nu_isw_shift >= 0.01 or max_mom_fs8_shift >= 0.01),
        },
    }


if __name__ == "__main__":
    out = run()
    results_dir = ROOT / "results"
    results_dir.mkdir(exist_ok=True)
    (results_dir / "probe3.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "summary": out["summary"],
        "c2p_perturbations": out["c2p_perturbations"],
        "stress_neutrino_shear": out["stress_neutrino_shear"],
        "stress_momentum_transfer": out["stress_momentum_transfer"],
    }, indent=2))
