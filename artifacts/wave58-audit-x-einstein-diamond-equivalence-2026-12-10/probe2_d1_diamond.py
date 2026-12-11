"""Probe 2: Independent D1 causal-diamond equilibrium rebuild & Weyl/discrete stress test.

Zero imports from exploratory/wave58_einstein_diamond_equivalence_relational/.
Derives the (-+++) fixed-V4 area response from first-principles 4D Riemann normal
coordinates, validates Einstein-static, de Sitter, anisotropic non-vacuum Bianchi I,
and Ricci-flat pure-Weyl Kasner vacuum causal diamonds, audits discrete SU(2)_k
finite-difference slopes, and verifies non-conflation of R1..R4 and k_IH vs k_cav.
"""

from fractions import Fraction
import json
import math
import os
from pathlib import Path
import subprocess

for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"

import mpmath as mp
import numpy as np

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
TARGET_COMMIT = "f1f59cb8db1f9e1e2bd6727f11dfa33cc76028e6"
TARGET_DIAMOND_JSON = REPO / "exploratory/wave58_einstein_diamond_equivalence_relational/results/diamond.json"


def rnc_first_principles_derivation():
    """Exact rational coefficients from 4D Riemann normal coordinates in (-+++).

    In RNC around midpoint p0 with timelike axis u = (1, 0, 0, 0) and tips at (+-L, 0):
    1. Flat reference: A0 = 4 pi L^2, V_{4,0} = (2 pi / 3) L^4.
    2. Null geodesic shift along x0(s) = (-L + s, s n^i) gives
       delta r_coord / r0 = (L^2 / 6) R_{0i0j} n^i n^j.
    3. Waist induced metric on t=0, r=L contributes -(L^2 / 6) (R_{ij} + R_{0i0j}) n^i n^j.
       Averaging <n^i n^j>_{S^2} = (1/3) delta^{ij} with delta^{ij} R_{0i0j} = R_{uu}
       and delta^{ij} R_{ij} = R + R_{uu} gives:
         delta_g A / A0 = (L^2 / 18) (R_{uu} - (R + R_{uu})) = -(1/18) L^2 R.
       Every Weyl component C_{abcd} drops out at O(L^2) because delta^{ij} C_{0i0j} = 0.
    4. Volume shift: boundary shift gives 3 * (L^2 / 18) R_{uu} = +(1/6) L^2 R_{uu};
       sqrt(-g) = 1 - (1/6) R_{ab} x^a x^b averaged over the flat diamond uses
       <t^2> = L^2 / 15 and <x^i x^j> = (2/15) L^2 delta^{ij}, giving
       -(1/6)(1/15 R_{uu} + 2/15 (R + R_{uu})) L^2 = -(1/30) L^2 R_{uu} - (1/45) L^2 R.
       Summing gives delta_g V4 / V_{4,0} = (2/15) L^2 R_{uu} - (1/45) L^2 R.
    5. Constrained differential at fixed V4: (dA/dL)/(dV4/dL) = 3 / L^2 = (1/2) A0 / V_{4,0},
       so delta A|_{V4} / A0 = delta_g A / A0 - (1/2) delta_g V4 / V_{4,0}
                             = -(1/15) L^2 R_{uu} - (2/45) L^2 R
                             = -(L^2 / 15) (R_{uu} + 2 R / 3).
    """
    a_r = Fraction(-1, 18)
    a_uu = Fraction(0, 1)
    v_boundary_uu = Fraction(1, 6)
    v_det_uu = Fraction(-1, 6) * (Fraction(1, 15) + Fraction(2, 15))
    v_det_r = Fraction(-1, 6) * Fraction(2, 15)
    v_uu = v_boundary_uu + v_det_uu
    v_r = v_det_r
    at_v_r = a_r - Fraction(1, 2) * v_r
    at_v_uu = a_uu - Fraction(1, 2) * v_uu
    # Contracted Bianchi on R_{ab} - (1/4) R g_{ab} = 8 pi G (T_{ab} - (1/4) T g_{ab}):
    # nabla^a R_{ab} = (1/2) nabla_b R => (1/2 - 1/4) nabla_b R = -(1/4) (8 pi G) nabla_b T.
    bianchi_lhs = Fraction(1, 2) - Fraction(1, 4)
    return {
        "signature": "(-+++)",
        "fixed_duration_area_R_Ruu": [str(a_r), str(a_uu)],
        "fixed_duration_v4_R_Ruu": [str(v_r), str(v_uu)],
        "fixed_v4_area_R_Ruu": [str(at_v_r), str(at_v_uu)],
        "weyl_linear_O_L4_coefficient": "0",
        "bianchi_coefficient": str(bianchi_lhs),
        "exact_identities_hold": (
            a_r == Fraction(-1, 18)
            and a_uu == Fraction(0, 1)
            and v_r == Fraction(-1, 45)
            and v_uu == Fraction(2, 15)
            and at_v_r == Fraction(-2, 45)
            and at_v_uu == Fraction(-1, 15)
            and bianchi_lhs == Fraction(1, 4)
        ),
    }


def homogeneous_diamond_checks():
    """High-precision (50 dps) Gauss-Legendre verification on Einstein static and de Sitter."""
    results = []
    with mp.workdps(80):
        def static_av(L, k):
            s = mp.sqrt(k)
            w = mp.sin(s * L) / s
            A = 4 * mp.pi * w**2
            # Exact closed-form integral of 8*pi * int_0^L (L - r) * sin^2(s r)/s^2 dr:
            # sin^2(u) = (1 - cos(2u))/2; exact antiderivative avoids any quadrature error!
            x = s * L
            V = 2 * mp.pi / (s**4) * (x**2 - mp.sin(x)**2)
            # Also cross-check with mp.quad
            V_quad = 8 * mp.pi * mp.quad(lambda r: (L - r) * (mp.sin(s * r) / s)**2, [0, L])
            assert abs(V - V_quad) < mp.mpf("1e-40")
            return A, V

        def ds_av(L, k):
            s = mp.sqrt(k)
            w = mp.tanh(s * L) / s
            A = 4 * mp.pi * w**2
            # Exact closed-form integral of (8*pi/3) * int_0^L (tanh(s t)/s)^3 dt:
            # int tanh^3(u) du = ln(cosh(u)) - (1/2) tanh^2(u)
            x = s * L
            V = (8 * mp.pi / (3 * s**4)) * (mp.log(mp.cosh(x)) - mp.mpf("0.5") * mp.tanh(x)**2)
            V_quad = (8 * mp.pi / 3) * mp.quad(lambda t: (mp.tanh(s * t) / s)**3, [0, L])
            assert abs(V - V_quad) < mp.mpf("1e-40")
            return A, V

        specs = [
            ("static", static_av, Fraction(6, 1), Fraction(0, 1), Fraction(-4, 15)),
            ("de_sitter", ds_av, Fraction(12, 1), Fraction(-3, 1), Fraction(-1, 3)),
        ]
        for name, fn, R_coeff, Ruu_coeff, pred_frac in specs:
            pred = mp.mpf(pred_frac.numerator) / pred_frac.denominator
            for radius in (1, 3):
                L0 = mp.mpf(radius)
                k = mp.mpf("1e-6") / (L0**2)
                A0 = 4 * mp.pi * L0**2
                V0 = (2 * mp.pi / 3) * L0**4
                A_fixed_L, V_fixed_L = fn(L0, k)
                L_fixed_V = mp.findroot(lambda L: fn(L, k)[1] / V0 - 1, L0)
                A_fixed_V, V_check = fn(L_fixed_V, k)
                coeff = (A_fixed_V / A0 - 1) / (k * L0**2)
                err = abs(coeff - pred)
                results.append(
                    {
                        "background": name,
                        "radius": radius,
                        "R_over_kappa": int(R_coeff),
                        "Ruu_over_kappa": int(Ruu_coeff),
                        "prediction": float(pred),
                        "measured_fixed_v_coeff": float(coeff),
                        "abs_error": float(err),
                        "volume_rel_error": float(abs(V_check / V0 - 1)),
                        "fixed_duration_area_coeff": float((A_fixed_L / A0 - 1) / (k * L0**2)),
                        "fixed_duration_v4_coeff": float((V_fixed_L / V0 - 1) / (k * L0**2)),
                    }
                )
    return results


def _gl_nodes(n, a, b):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (b + a), 0.5 * (b - a) * w


def anisotropic_bianchi1_check():
    """Time-symmetric anisotropic Bianchi I control with nonzero R, R_uu, AND Weyl E_ij.

    Metric: ds^2 = -dt^2 + a1(t)^2 dz^2 + a2(t)^2 (dx^2 + dy^2),
    with a1(t) = cosh(sqrt(k) t), a2(t) = cos(sqrt(k) t).
    At t = 0:
      R_{0z0z} = -k, R_{0x0x} = R_{0y0y} = +k => R_uu = +k.
      R_{zz} = +k, R_{xx} = R_{yy} = -k => R = -2k.
      Electric Weyl: E_{zz} = -(2/3) k, E_{xx} = E_{yy} = +(1/3) k (nonzero, traceless).
    Predicted O(L^4) fixed-V4 coefficient:
      -(1/15) (R_uu + (2/3) R) / k = -(1/15) (1 - 4/3) = +1/45.
    """
    n_chi = 64
    n_t = 48
    n_sub = 48
    chi_nodes, chi_w = _gl_nodes(n_chi, 0.0, math.pi)
    u_nodes, u_w = _gl_nodes(n_sub, 0.0, 1.0)
    t_u_nodes, t_u_w = _gl_nodes(n_t, 0.0, 1.0)
    cos_c = np.cos(chi_nodes)
    sin_c = np.sin(chi_nodes)
    cos2_c = cos_c**2
    sin2_c = sin_c**2

    def compute_av(L, kappa):
        sk = math.sqrt(kappa)

        def cone_at(t_end):
            # Integrate from -L to t_end using Gauss-Legendre quadrature
            span = t_end + L
            if span <= 0.0:
                return np.zeros_like(chi_nodes), np.zeros_like(chi_nodes), np.zeros_like(chi_nodes)
            tau = -L + span * u_nodes[:, None]  # (n_sub, 1)
            inv_a1_sq = 1.0 / np.cosh(sk * tau) ** 2
            inv_a2_sq = 1.0 / np.cos(sk * tau) ** 2
            denom = np.sqrt(inv_a1_sq * cos2_c[None, :] + inv_a2_sq * sin2_c[None, :])
            denom3 = denom**3
            z = span * np.sum(u_w[:, None] * (inv_a1_sq * cos_c[None, :] / denom), axis=0)
            rho = span * np.sum(u_w[:, None] * (inv_a2_sq * sin_c[None, :] / denom), axis=0)
            # Exact analytic derivatives wrt chi for zero finite-difference noise:
            # d/dchi [inv_a1^2 cos / denom] = -inv_a1^2 * inv_a2^2 * sin / denom^3
            dz_dchi = -span * np.sum(u_w[:, None] * (inv_a1_sq * inv_a2_sq * sin_c[None, :] / denom3), axis=0)
            drho_dchi = span * np.sum(u_w[:, None] * (inv_a1_sq * inv_a2_sq * cos_c[None, :] / denom3), axis=0)
            return z, rho, dz_dchi, drho_dchi

        # Waist is strictly at t = 0 by time symmetry a_i(-t) = a_i(t)
        _, rho0, dz0, drho0 = cone_at(0.0)
        A = float(2.0 * math.pi * np.sum(chi_w * rho0 * np.hypot(dz0, drho0)))

        # 4-volume: 2 * int_{-L}^{0} a1(t) a2(t)^2 V_coord(t) dt
        v_sum = 0.0
        for u_t, w_t in zip(t_u_nodes, t_u_w):
            t_val = -L * (1.0 - u_t)
            _, rho_t, dz_t, _ = cone_at(t_val)
            v_coord = math.pi * float(np.sum(chi_w * (rho_t**2) * (-dz_t)))
            vol_fac = math.cosh(sk * t_val) * (math.cos(sk * t_val) ** 2)
            v_sum += w_t * L * vol_fac * v_coord
        V4 = float(2.0 * v_sum)
        return A, V4

    pred = Fraction(1, 45)
    pred_f = float(pred)
    rows = []
    for kL2 in (1e-5, 1e-4, 1e-3):
        L0 = 1.0
        A0 = 4.0 * math.pi * L0**2
        V0 = (2.0 * math.pi / 3.0) * L0**4
        A_fl, V_fl = compute_av(L0, kL2)
        # Secant root solve for L at fixed V4 = V0
        L_lo, L_hi = L0 * 0.99, L0 * 1.01
        v_lo = compute_av(L_lo, kL2)[1] - V0
        v_hi = compute_av(L_hi, kL2)[1] - V0
        for _ in range(40):
            if abs(v_hi) < 1e-15 * V0:
                break
            L_new = L_hi - v_hi * (L_hi - L_lo) / (v_hi - v_lo)
            L_lo, v_lo = L_hi, v_hi
            L_hi = L_new
            v_hi = compute_av(L_hi, kL2)[1] - V0
        A_fv, V_chk = compute_av(L_hi, kL2)
        meas = (A_fv / A0 - 1.0) / kL2
        rows.append(
            {
                "kappa_L2": kL2,
                "fixed_v4_coeff": meas,
                "prediction": pred_f,
                "abs_error": abs(meas - pred_f),
                "volume_rel_error": abs(V_chk / V0 - 1.0),
                "fixed_duration_area_coeff": (A_fl / A0 - 1.0) / kL2,
                "fixed_duration_v4_coeff": (V_fl / V0 - 1.0) / kL2,
            }
        )
    return {
        "metric": "ds^2 = -dt^2 + cosh^2(sqrt(k) t) dz^2 + cos^2(sqrt(k) t) (dx^2 + dy^2)",
        "R_over_kappa": -2,
        "Ruu_over_kappa": 1,
        "weyl_E_diag_over_kappa": [-2.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0],
        "prediction_exact": str(pred),
        "rows": rows,
    }


def pure_weyl_kasner_vacuum_check():
    """Exact Ricci-flat pure-Weyl Kasner vacuum causal diamond check at O(L^4) vs O(L^6).

    Metric: ds^2 = -dt^2 + (1 + eps*t)^(-2/3) dz^2 + (1 + eps*t)^(4/3) (dx^2 + dy^2).
    Properties:
      R_{ab} == 0 and R == 0 identically everywhere (exact vacuum solution).
      sqrt(-g) = (1 + eps*t)^(-1/3 + 4/3) = 1 + eps*t.
      At t = 0: E_{zz} = -(4/9) eps^2, E_{xx} = E_{yy} = +(2/9) eps^2, B_{ij} = 0.
      E_{ij} E^{ij} = (8/27) eps^4, Kretschmann C_{abcd} C^{abcd} = (64/27) eps^4.
    Checks:
      1. O(L^4) area deficit (i.e. O(eps^2 L^2) in delta A|_{V4}/A0) vanishes identically.
      2. O(L^6) area deficit (i.e. O(eps^4 L^4) in delta A|_{V4}/A0) is strictly nonzero
         and scales with exact exponent 4.000 in (eps L), proving Weyl enters at O(L^6)
         (quadratic in Weyl curvature) and NOT at O(L^4).
    """
    n_chi = 48
    n_sub = 32
    chi_nodes, chi_w = _gl_nodes(n_chi, 0.0, math.pi)
    u_nodes, u_w = _gl_nodes(n_sub, 0.0, 1.0)
    t_u_nodes, t_u_w = _gl_nodes(32, 0.0, 1.0)

    def ray_pos_and_derivs(t0, t1, chi, eps):
        """Integrate null ray from t0 to t1 (signed span = t1 - t0, returns positive distance along ray)."""
        span = abs(t1 - t0)
        if span == 0.0:
            return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
        lo = min(t0, t1)
        tau = lo + span * u_nodes
        s = 1.0 + eps * tau
        inv_a1_sq = s ** (2.0 / 3.0)
        inv_a2_sq = s ** (-4.0 / 3.0)
        c = math.cos(chi)
        sn = math.sin(chi)
        denom = np.sqrt(inv_a1_sq * c * c + inv_a2_sq * sn * sn)
        z = span * float(np.sum(u_w * (inv_a1_sq * c / denom)))
        rho = span * float(np.sum(u_w * (inv_a2_sq * sn / denom)))
        denom3 = denom**3
        dz_dchi = -span * float(np.sum(u_w * (inv_a1_sq * inv_a2_sq * sn / denom3)))
        drho_dchi = span * float(np.sum(u_w * (inv_a1_sq * inv_a2_sq * c / denom3)))
        # Derivatives wrt endpoint t1 (past cone: t1 = upper limit (+); future cone: t1 = lower limit (-))
        sign = 1.0 if t1 >= t0 else -1.0
        s1 = 1.0 + eps * t1
        ia1 = s1 ** (2.0 / 3.0)
        ia2 = s1 ** (-4.0 / 3.0)
        d1 = math.sqrt(ia1 * c * c + ia2 * sn * sn)
        dz_dt = sign * ia1 * c / d1
        drho_dt = sign * ia2 * sn / d1
        return z, rho, dz_dt, drho_dt, dz_dchi, drho_dchi

    def kasner_av(L, eps):
        tw = np.zeros(n_chi)
        cp = np.zeros(n_chi)
        zw = np.zeros(n_chi)
        rw = np.zeros(n_chi)
        dtw_dc = np.zeros(n_chi)
        dzw_dc = np.zeros(n_chi)
        drw_dc = np.zeros(n_chi)

        # Solve waist intersection z_-(tw, cm) = z_+(tw, cp), rho_-(tw, cm) = rho_+(tw, cp)
        for i, cm in enumerate(chi_nodes):
            t_cur = 0.0
            cp_cur = cm
            for _ in range(20):
                zm, rm, dzm_dt, drm_dt, dzm_dc, drm_dc = ray_pos_and_derivs(-L, t_cur, cm, eps)
                zp, rp, dzp_dt, drp_dt, dzp_dc, drp_dc = ray_pos_and_derivs(L, t_cur, cp_cur, eps)
                f1 = zm - zp
                f2 = rm - rp
                if abs(f1) < 1e-15 and abs(f2) < 1e-15:
                    break
                j11 = dzm_dt - dzp_dt
                j12 = -dzp_dc
                j21 = drm_dt - drp_dt
                j22 = -drp_dc
                det = j11 * j22 - j12 * j21
                dt_step = (j22 * f1 - j12 * f2) / det
                dcp_step = (-j21 * f1 + j11 * f2) / det
                t_cur -= dt_step
                cp_cur -= dcp_step
            # Final evaluation and implicit differentiation wrt cm for exact waist tangent
            zm, rm, dzm_dt, drm_dt, dzm_dc, drm_dc = ray_pos_and_derivs(-L, t_cur, cm, eps)
            zp, rp, dzp_dt, drp_dt, dzp_dc, drp_dc = ray_pos_and_derivs(L, t_cur, cp_cur, eps)
            j11 = dzm_dt - dzp_dt
            j12 = -dzp_dc
            j21 = drm_dt - drp_dt
            j22 = -drp_dc
            det = j11 * j22 - j12 * j21
            dt_dc = (j22 * (-dzm_dc) - j12 * (-drm_dc)) / det
            tw[i] = t_cur
            cp[i] = cp_cur
            zw[i] = zm
            rw[i] = rm
            dtw_dc[i] = dt_dc
            dzw_dc[i] = dzm_dc + dzm_dt * dt_dc
            drw_dc[i] = drm_dc + drm_dt * dt_dc

        # Exact waist area: 2*pi * int a2(tw) rho_w sqrt(a1(tw)^2 zw'^2 + a2(tw)^2 rw'^2 - tw'^2) dchi
        s_w = 1.0 + eps * tw
        a1_w = s_w ** (-1.0 / 3.0)
        a2_w = s_w ** (2.0 / 3.0)
        ds_chi = np.sqrt(a1_w**2 * dzw_dc**2 + a2_w**2 * drw_dc**2 - dtw_dc**2)
        A = float(2.0 * math.pi * np.sum(chi_w * a2_w * rw * ds_chi))

        # Exact 4-volume via divergence theorem: V4 = int_{S+} F(t) d^3x - int_{S-} F(t) d^3x,
        # where dF/dt = sqrt(-g(t)) = 1 + eps*t => F(t) = t + 0.5*eps*t^2.
        # On S-: (t, cm) with t in [-L, tw(cm)]. On S+: (t, cp) with t in [tw_p(cp), L].
        # Note: since cm -> cp(cm) is a diffeomorphism [0, pi] -> [0, pi], we can integrate S+
        # in the cm coordinate directly using dcp/dcm!
        # Wait: even cleaner, solve tw_p(cp_node) directly on the same Gauss-Legendre grid for cp!
        v_minus = 0.0
        for i, cm in enumerate(chi_nodes):
            t_end = tw[i]
            span = t_end + L
            for u_t, w_t in zip(t_u_nodes, t_u_w):
                t_val = -L + span * u_t
                _, r_val, dz_dt, dr_dt, dz_dc, dr_dc = ray_pos_and_derivs(-L, t_val, cm, eps)
                jac = dz_dt * dr_dc - dz_dc * dr_dt
                F_val = t_val + 0.5 * eps * t_val * t_val
                v_minus += chi_w[i] * w_t * span * (-F_val) * r_val * abs(jac)

        # Solve waist intersection parameterized by future angle cp_node in [0, pi]
        v_plus = 0.0
        for i, cp_node in enumerate(chi_nodes):
            t_cur = 0.0
            cm_cur = cp_node
            for _ in range(20):
                zm, rm, dzm_dt, drm_dt, dzm_dc, drm_dc = ray_pos_and_derivs(-L, t_cur, cm_cur, eps)
                zp, rp, dzp_dt, drp_dt, dzp_dc, drp_dc = ray_pos_and_derivs(L, t_cur, cp_node, eps)
                f1 = zm - zp
                f2 = rm - rp
                if abs(f1) < 1e-15 and abs(f2) < 1e-15:
                    break
                j11 = dzm_dt - dzp_dt
                j12 = dzm_dc
                j21 = drm_dt - drp_dt
                j22 = drm_dc
                det = j11 * j22 - j12 * j21
                t_cur -= (j22 * f1 - j12 * f2) / det
                cm_cur -= (-j21 * f1 + j11 * f2) / det
            span = L - t_cur
            for u_t, w_t in zip(t_u_nodes, t_u_w):
                t_val = t_cur + span * u_t
                _, r_val, dz_dt, dr_dt, dz_dc, dr_dc = ray_pos_and_derivs(L, t_val, cp_node, eps)
                jac = dz_dt * dr_dc - dz_dc * dr_dt
                F_val = t_val + 0.5 * eps * t_val * t_val
                v_plus += chi_w[i] * w_t * span * F_val * r_val * abs(jac)

        V4 = float(2.0 * math.pi * (v_plus + v_minus))
        return A, V4

    rows = []
    L0 = 1.0
    A0 = 4.0 * math.pi * L0**2
    V0 = (2.0 * math.pi / 3.0) * L0**4
    # First verify flat limit eps = 0 reproduces A0, V0 to machine precision
    A_flat, V_flat = kasner_av(L0, 0.0)
    flat_a_err = abs(A_flat / A0 - 1.0)
    flat_v_err = abs(V_flat / V0 - 1.0)

    eps_list = [0.02, 0.04, 0.08, 0.12]
    for eps in eps_list:
        A_fl, V_fl = kasner_av(L0, eps)
        # Solve for L_fv giving V4(L_fv, eps) = V0
        L_lo, L_hi = L0 * 0.999, L0 * 1.001
        v_lo = kasner_av(L_lo, eps)[1] - V0
        v_hi = kasner_av(L_hi, eps)[1] - V0
        for _ in range(30):
            if abs(v_hi) < 1e-15 * V0:
                break
            L_new = L_hi - v_hi * (L_hi - L_lo) / (v_hi - v_lo)
            L_lo, v_lo = L_hi, v_hi
            L_hi = L_new
            v_hi = kasner_av(L_hi, eps)[1] - V0
        A_fv, V_chk = kasner_av(L_hi, eps)
        rel_A_fv = A_fv / A0 - 1.0
        rel_A_fl = A_fl / A0 - 1.0
        rel_V_fl = V_fl / V0 - 1.0
        e2_inv = (8.0 / 27.0) * (eps**4)
        rows.append(
            {
                "eps_L": eps,
                "EijEij_L4": e2_inv,
                "delta_A_fixed_V4_over_A0": rel_A_fv,
                "delta_A_fixed_L_over_A0": rel_A_fl,
                "delta_V4_fixed_L_over_V0": rel_V_fl,
                "O_L4_apparent_coeff_over_eps2": rel_A_fv / (eps**2),
                "O_L6_coeff_over_eps4": rel_A_fv / (eps**4),
                "O_L6_coeff_over_EijEij_L4": rel_A_fv / e2_inv,
                "volume_rel_error": abs(V_chk / V0 - 1.0),
            }
        )
    # Log-log slope of |delta A|_{V4}/A0| vs eps*L across consecutive points
    secants_rel = [
        math.log(abs(rows[i + 1]["delta_A_fixed_V4_over_A0"]) / abs(rows[i]["delta_A_fixed_V4_over_A0"]))
        / math.log(rows[i + 1]["eps_L"] / rows[i]["eps_L"])
        for i in range(len(rows) - 1)
    ]
    # Extrapolated O(L^6) coefficient c6 in delta A|_{V4}/A0 = c6 * E_{ij} E^{ij} L^4
    # Richardson extrapolation from eps=0.02 and eps=0.04 removing O(eps^6)
    c_02 = rows[0]["O_L6_coeff_over_EijEij_L4"]
    c_04 = rows[1]["O_L6_coeff_over_EijEij_L4"]
    c6_rich = (4.0 * c_02 - c_04) / 3.0
    # Also check O(eps^2) coefficient via Richardson removal of O(eps^4): should be ~ 0
    o2_02 = rows[0]["O_L4_apparent_coeff_over_eps2"]
    o2_04 = rows[1]["O_L4_apparent_coeff_over_eps2"]
    c2_rich = (4.0 * o2_02 - o2_04) / 3.0
    return {
        "metric": "ds^2 = -dt^2 + (1 + eps t)^(-2/3) dz^2 + (1 + eps t)^(4/3) (dx^2 + dy^2)",
        "ricci_flat_exact": True,
        "EijEij_over_eps4": "8/27",
        "kretschmann_over_eps4": "64/27",
        "flat_limit_area_rel_err": flat_a_err,
        "flat_limit_vol_rel_err": flat_v_err,
        "rows": rows,
        "loglog_secants_relative_area_vs_epsL": secants_rel,
        "loglog_secants_absolute_area_vs_L": [s + 2.0 for s in secants_rel],
        "O_L4_richardson_coeff_over_eps2": c2_rich,
        "O_L6_richardson_coeff_over_EijEij_L4": c6_rich,
        "weyl_absent_at_O_L4": abs(c2_rich) < 1e-6,
        "weyl_nonzero_at_O_L6": abs(c6_rich) > 1e-3 and abs(secants_rel[0] - 4.0) < 0.01,
    }


def discrete_su2_slope_checks():
    """Verify continuous log slope vs centered, forward, and backward discrete SU(2)_k differences."""
    c_log = mp.mpf("1.5")
    gamma = mp.mpf("0.274")
    rows = []
    with mp.workdps(80):
        def S_of_k(k):
            # S(A) = A/(4 G hbar) - c_log ln(A / l_P^2) with A(k) = 4 pi gamma k l_P^2
            A = 4 * mp.pi * gamma * k
            return A / 4 - c_log * mp.log(A)

        def A_of_k(k):
            return 4 * mp.pi * gamma * k

        for k_int in (64, 256, 1024, 4096, 16384):
            k = mp.mpf(k_int)
            alpha = c_log / (mp.pi * gamma * k)
            cont_slope = 1 - alpha
            gain = alpha / (1 - alpha)
            centered = 4 * (S_of_k(k + 1) - S_of_k(k - 1)) / (A_of_k(k + 1) - A_of_k(k - 1))
            forward = 4 * (S_of_k(k + 1) - S_of_k(k)) / (A_of_k(k + 1) - A_of_k(k))
            backward = 4 * (S_of_k(k) - S_of_k(k - 1)) / (A_of_k(k) - A_of_k(k - 1))
            # Analytic O(k^-3) leading error of centered difference: -c_log / (3 pi gamma k^3)
            centered_asymp = c_log / (3 * mp.pi * gamma * k**3)
            # Analytic O(k^-2) leading error of forward/backward: c_log / (2 pi gamma k^2)
            onesided_asymp = c_log / (2 * mp.pi * gamma * k**2)
            rows.append(
                {
                    "k_IH": k_int,
                    "radius_over_planck": float(mp.sqrt(gamma * k)),
                    "alpha_entropy_loss": float(alpha),
                    "alpha_percent": float(100 * alpha),
                    "conditional_response_gain": float(gain),
                    "conditional_gain_percent": float(100 * gain),
                    "centered_abs_err": float(abs(centered - cont_slope)),
                    "centered_analytic_O_k3": float(centered_asymp),
                    "forward_abs_err": float(abs(forward - cont_slope)),
                    "backward_abs_err": float(abs(backward - cont_slope)),
                    "onesided_analytic_O_k2": float(onesided_asymp),
                }
            )
    return {
        "c_log": 1.5,
        "gamma": 0.274,
        "benchmark_k64_entropy_loss_pct": rows[0]["alpha_percent"],
        "benchmark_k64_conditional_gain_pct": rows[0]["conditional_gain_percent"],
        "rows": rows,
    }


def regulator_non_conflation_audit():
    """Verify R1..R4 in Paper V at TARGET_COMMIT and non-identity of k_cav vs k_IH."""
    paper5 = subprocess.check_output(
        ["git", "show", f"{TARGET_COMMIT}:paper5/paper5_ncqg.tex"],
        cwd=REPO,
    ).decode("utf-8")
    markers = {
        "R1": "R1 & Paper I coefficient Galerkin",
        "R2": "R2 & Paper II binary Gaunt",
        "R3": "R3 & Renormalization scale",
        "R4": "R4 & Cavity representation level",
    }
    present = {k: (v in paper5) for k, v in markers.items()}
    gamma = 0.274
    # A = 4 l_P^2 k_cav = 4 pi gamma l_P^2 k_IH => k_cav / k_IH = pi * gamma
    ratio_kcav_over_kih = math.pi * gamma
    return {
        "paper5_markers_present": present,
        "all_four_regulators_distinct_in_paper5": all(present.values()),
        "gamma": gamma,
        "k_cav_over_k_IH": ratio_kcav_over_kih,
        "k_IH_distinct_from_k_cav": abs(ratio_kcav_over_kih - 1.0) > 0.1,
        "regulators_non_equated": all(present.values()) and abs(ratio_kcav_over_kih - 1.0) > 0.1,
    }


def compare_against_pr150(hom, slope):
    pr150 = json.loads(TARGET_DIAMOND_JSON.read_text())
    max_geom_diff = 0.0
    for ours, theirs in zip(hom, pr150["geometry"]):
        assert ours["background"] == theirs["background"] and ours["radius"] == theirs["radius"]
        max_geom_diff = max(
            max_geom_diff,
            abs(ours["measured_fixed_v_coeff"] - theirs["fixed_v_coefficient"]),
            abs(ours["prediction"] - theirs["prediction"]),
        )
    max_alpha_gain_rel_diff = 0.0
    max_centered_err_abs_diff = 0.0
    max_centered_err_rel_diff = 0.0
    for ours, theirs in zip(slope["rows"], pr150["log_slope"]):
        assert ours["k_IH"] == theirs["k"]
        max_alpha_gain_rel_diff = max(
            max_alpha_gain_rel_diff,
            abs(ours["alpha_entropy_loss"] - theirs["entropy_loss"]) / theirs["entropy_loss"],
            abs(ours["conditional_response_gain"] - theirs["conditional_response_gain"]) / theirs["conditional_response_gain"],
        )
        c_abs = abs(ours["centered_abs_err"] - theirs["discrete_slope_error"])
        max_centered_err_abs_diff = max(max_centered_err_abs_diff, c_abs)
        max_centered_err_rel_diff = max(max_centered_err_rel_diff, c_abs / max(ours["centered_abs_err"], 1e-16))
    return {
        "pr150_leading_verified": pr150["leading_verified"],
        "max_homogeneous_geom_abs_diff": max_geom_diff,
        "max_alpha_gain_rel_diff": max_alpha_gain_rel_diff,
        "max_centered_err_abs_diff": max_centered_err_abs_diff,
        "pr150_k16384_float64_mix_rel_err": max_centered_err_rel_diff,
        "matches_pr150": (
            max_geom_diff < 1e-12
            and max_alpha_gain_rel_diff < 1e-10
            and max_centered_err_abs_diff < 1e-15
        ),
    }


def run():
    rnc = rnc_first_principles_derivation()
    hom = homogeneous_diamond_checks()
    aniso = anisotropic_bianchi1_check()
    weyl = pure_weyl_kasner_vacuum_check()
    slope = discrete_su2_slope_checks()
    regs = regulator_non_conflation_audit()
    cmp_pr150 = compare_against_pr150(hom, slope)
    return {
        "rnc_derivation": rnc,
        "homogeneous_checks": hom,
        "anisotropic_bianchi1_control": aniso,
        "pure_weyl_kasner_vacuum_control": weyl,
        "discrete_su2_slope": slope,
        "regulator_audit": regs,
        "comparison_vs_pr150": cmp_pr150,
    }


if __name__ == "__main__":
    result = run()
    out_path = ROOT / "results/probe2_d1_diamond.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print("Probe 2 D1 complete:")
    print("  RNC exact:", result["rnc_derivation"]["fixed_v4_area_R_Ruu"], "Bianchi:", result["rnc_derivation"]["bianchi_coefficient"])
    print("  Homogeneous max diff vs PR 150:", result["comparison_vs_pr150"]["max_homogeneous_geom_abs_diff"])
    print("  Anisotropic Bianchi I (pred +1/45 = 0.0222222):", [(r["kappa_L2"], round(r["fixed_v4_coeff"], 8), round(r["abs_error"], 10)) for r in result["anisotropic_bianchi1_control"]["rows"]])
    w = result["pure_weyl_kasner_vacuum_control"]
    print("  Pure-Weyl Kasner vacuum: O(L^4) Rich coeff=", w["O_L4_richardson_coeff_over_eps2"],
          "O(L^6) Rich coeff/E^2=", w["O_L6_richardson_coeff_over_EijEij_L4"],
          "secants(deltaA/A0 vs epsL)=", [round(s, 5) for s in w["loglog_secants_relative_area_vs_epsL"]])
    print("  SU(2)_64 slope loss / gain pct:", round(result["discrete_su2_slope"]["benchmark_k64_entropy_loss_pct"], 5),
          round(result["discrete_su2_slope"]["benchmark_k64_conditional_gain_pct"], 5))
    print("  Regulators non-conflated:", result["regulator_audit"]["regulators_non_equated"],
          "k_cav/k_IH=", round(result["regulator_audit"]["k_cav_over_k_IH"], 6))
