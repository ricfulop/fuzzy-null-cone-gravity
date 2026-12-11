"""Probe 3: Massless 2-graviton 1-loop cut, higher-moment & UV-arc c2 bounds, Friedrichs arc."""
import json
import math
import os
from pathlib import Path

for _var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
             "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_var] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.special import eval_legendre, gammaln, rgamma, roots_legendre
import sympy as sp

ROOT = Path(__file__).resolve().parent
P_MAX = 0.6
G_N = 1.0 / (8.0 * math.pi)
MIR_GRID = (1e-2, 1e-4, 1e-6, 1e-8)


def gl_nodes(lo, hi, n):
    x, w = roots_legendre(n)
    return 0.5 * (lo + hi) + 0.5 * (hi - lo) * x, 0.5 * (hi - lo) * w


def w0_density(x):
    """Normalized smearing density w0(x) = 280 x^3 (1-x)^4 on [0, 1]."""
    return 280.0 * (x ** 3) * ((1.0 - x) ** 4)


def dn_abc(s, t, u):
    """Dunbar-Norridge pure-graviton 1-loop MHV remainder polynomials a, b, c."""
    a = (t + 2 * u) * (u + 2 * t) * (2 * t**4 + 2 * t**3 * u - t**2 * u**2 + 2 * t * u**3 + 2 * u**4) / (s**6)
    b = (t - u) * (341 * t**4 + 1609 * t**3 * u + 2566 * t**2 * u**2 + 1609 * t * u**3 + 341 * u**4) / (30 * s**5)
    c = (1922 * t**4 + 9143 * t**3 * u + 14622 * t**2 * u**2 + 9143 * t * u**3 + 1922 * u**4) / (180 * s**4)
    return a, b, c


def analytic_cuts(s, t, u, m_ir):
    """Direct s-channel cut Im_s A(s,t,u) and crossed u-channel cut Im_s A(u,t,s) at s > 0."""
    lt = math.log(-t / (m_ir * m_ir))
    lu = math.log(-u / (m_ir * m_ir))
    direct = -8.0 * math.pi * (G_N ** 2) * (s ** 3) * (lt / t + lu / u)
    crossed_univ = direct * ((u / s) ** 4)
    a_u, b_u, _ = dn_abc(u, t, s)
    crossed_nonuniv = 4.0 * math.pi * (G_N ** 2) * (u ** 2) * (2.0 * a_u * math.log(-t / s) + b_u)
    return direct, crossed_univ, crossed_nonuniv


def mp_full_amplitude_im(s, t, u, m_ir):
    """60-digit complex continuation of the full Dunbar-Norridge 1-loop MHV amplitude."""
    with mp.workdps(60):
        sv, tv, uv, mv = (mp.mpf(str(v)) for v in (s, t, u, m_ir))

        def log_branch(x):
            return mp.log(abs(x) / (mv * mv)) - (mp.j * mp.pi if x > 0 else 0)

        ls, lt, lu = log_branch(sv), log_branch(tv), log_branch(uv)
        box_sum = (sv * lt * lu + tv * ls * lu + uv * ls * lt) / (sv * tv * uv)
        a, b, c = dn_abc(sv, tv, uv)
        l_tu = lt - lu
        amp = (8 * sv**4 * box_sum + 4 * sv**2 * (a * (l_tu**2 + mp.pi**2) + b * l_tu + c)) / ((8 * mp.pi) ** 2)
        return float(mp.im(amp))


def massless_two_graviton_cut():
    """Rebuild regulated s+u massless 2-graviton 1-loop cut and optical J=0 identity."""
    rows = []
    rel_errors = []
    opt_errors = []

    def smear_gl(m_ir, n_panels=8, n_order=32):
        # Independent composite Gauss-Legendre in y = sqrt(x) over [0, 1]
        edges = np.linspace(0.0, 1.0, n_panels + 1)
        acc = np.zeros(3)
        for lo, hi in zip(edges[:-1], edges[1:]):
            yn, yw = gl_nodes(lo, hi, n_order)
            for y_val, w_val in zip(yn, yw):
                x_val = y_val * y_val
                q2 = (P_MAX * x_val) ** 2
                d, cu, cnu = analytic_cuts(1.0, -q2, -(1.0 - q2), m_ir)
                acc += (w_val * 2.0 * y_val * w0_density(x_val)) * np.array([d, cu, cnu])
        return acc

    def smear_quad_adaptive(m_ir):
        """Completely independent adaptive quad cross-check."""
        def f_tot(x):
            q2 = (P_MAX * x) ** 2
            d, cu, cnu = analytic_cuts(1.0, -q2, -(1.0 - q2), m_ir)
            return w0_density(x) * (d + cu + cnu)

        val, _ = quad(f_tot, 0.0, 1.0, epsabs=1e-13, epsrel=1e-13, limit=200)
        return val

    for m_ir in MIR_GRID:
        d, cu, cnu = smear_gl(m_ir, n_panels=8, n_order=32)
        tot = float(d + cu + cnu)
        tot_quad = float(smear_quad_adaptive(m_ir))
        rel_errors.append(abs(tot - tot_quad) / abs(tot))

        # Verify analytic formulas against 60-digit complex continuation at 9 kinematic points
        for s_val in (0.3, 0.7, 1.0):
            for z_ang in (0.005, 0.09, 0.28):
                t_val = -s_val * z_ang
                u_val = -s_val * (1.0 - z_ang)
                dd, ccu, ccnu = analytic_cuts(s_val, t_val, u_val, m_ir)
                ref_s = mp_full_amplitude_im(s_val, t_val, u_val, m_ir)
                ref_u = mp_full_amplitude_im(u_val, t_val, s_val, m_ir)
                rel_errors.append(abs(dd - ref_s) / abs(ref_s))
                rel_errors.append(abs((ccu + ccnu) - ref_u) / abs(ref_u))

        # Independent 60-digit optical J=0 partial-wave check on symmetric IR cap [r, 1-r]
        with mp.workdps(60):
            rr = mp.mpf(str(m_ir)) ** 2
            g_mp = mp.mpf(1) / (8 * mp.pi)
            born_j0 = (g_mp / 2) * mp.log((1 - rr) / rr)
            rhs = born_j0 ** 2
            lhs = mp.quad(
                lambda y: (g_mp ** 2 / 4) * (mp.log(y / rr) / y + mp.log((1 - y) / rr) / (1 - y)),
                [rr, mp.sqrt(rr), mp.mpf("0.5"), 1 - mp.sqrt(rr), 1 - rr],
            )
            opt_errors.append(float(abs(lhs / rhs - 1)))

        rows.append({
            "mIR": m_ir,
            "log_M_over_mIR": math.log(1.0 / m_ir),
            "s_cut": float(d),
            "u_universal_cut": float(cu),
            "u_nonuniversal_cut": float(cnu),
            "s_plus_u_cut": tot,
            "quad_crosscheck_rel_err": abs(tot - tot_quad) / abs(tot),
        })

    # Exact closed-form analytical integral for log coefficient in 60-digit mpmath:
    # Coeff of log(M/mIR) in (s + u) cut = 16 pi G_N^2 * int_0^1 w0(x) * (1 + (1 - q2)^4) * (1/q2 + 1/(1 - q2)) dx
    with mp.workdps(60):
        pm = mp.mpf("0.6")
        g_mp = mp.mpf(1) / (8 * mp.pi)

        def log_integrand(x):
            q2 = (pm * x) ** 2
            w0 = 280 * (x ** 3) * ((1 - x) ** 4)
            return 16 * mp.pi * (g_mp ** 2) * w0 * (1 + (1 - q2) ** 4) * (1 / q2 + 1 / (1 - q2))

        exact_log_coeff = float(mp.quad(log_integrand, [0, mp.mpf("0.5"), 1]))

    measured_slope = (rows[-1]["s_plus_u_cut"] - rows[0]["s_plus_u_cut"]) / (
        rows[-1]["log_M_over_mIR"] - rows[0]["log_M_over_mIR"]
    )
    rel_errors.append(abs(measured_slope - exact_log_coeff) / abs(exact_log_coeff))

    return {
        "log_coefficient": float(measured_slope),
        "exact_mp_log_coefficient": exact_log_coeff,
        "log_coefficient_over_GN_squared": float(measured_slope / (G_N ** 2)),
        "u_nonuniversal_cut": float(rows[0]["u_nonuniversal_cut"]),
        "cut_max_rel_error": float(max(rel_errors)),
        "cut_j0_optical_rel_error": float(max(opt_errors)),
        "rows": rows,
    }


def friedrichs_scale_density(v):
    """Normalized Friedrichs bump supported on v in (1, 2.5)."""
    x_n, w_n = gl_nodes(0.0, 1.0, 256)
    norm = 1.5 * float(w_n @ np.exp(-1.0 / (4.0 * x_n * (1.0 - x_n))))
    v_arr = np.asarray(v, dtype=float)
    x = (v_arr - 1.0) / 1.5
    inside = (x > 0.0) & (x < 1.0)
    safe = np.where(inside, x, 0.5)
    return np.where(inside, np.exp(-1.0 / (4.0 * safe * (1.0 - safe))) / norm, 0.0)


def heavy_tower_im(s, q2_arr):
    """Independent evaluation of the Friedrichs-averaged Virasoro-Shapiro absorptive density."""
    q2 = np.atleast_1d(np.asarray(q2_arr, dtype=float))
    n_lo = max(1, int(math.floor(s / 2.5)) + 1)
    n_hi = int(math.floor(s))
    if n_hi < n_lo:
        return np.zeros_like(q2)
    n_vals = np.arange(n_lo, n_hi + 1, dtype=float)
    scales = s / n_vals
    weights = friedrichs_scale_density(scales) / n_vals
    e_mat = q2[:, None] / scales[None, :]
    if float(np.max(q2)) <= 0.5 * s:
        r_mat = np.exp(gammaln(n_vals[None, :] - e_mat) - gammaln(n_vals[None, :])) * rgamma(1.0 - e_mat)
    else:
        r_cols = []
        for idx, n_float in enumerate(n_vals):
            n_int = int(n_float)
            if n_int <= 1:
                r_cols.append(np.ones(len(q2)))
            else:
                ks = np.arange(1, n_int, dtype=float)[None, :]
                r_cols.append(np.prod(1.0 - e_mat[:, idx:idx + 1] / ks, axis=1))
        r_mat = np.column_stack(r_cols)
    return math.pi * (s * s) * ((r_mat * r_mat) @ weights)


def friedrichs_and_heavy_arc():
    """Rebuild unmasked Friedrichs continuation weights, partial waves, and heavy-arc shift."""
    # 1. Unmasked fixed-transfer continuation at q2 = 1.5, s in {1.1, 1.25, 1.4}
    # Independent analytical identity: in 1 < s < q2 < 2.5 only n=1 contributes, giving pi * s^2 * rho(s)
    cont_rows = []
    for s_val in (1.1, 1.25, 1.4):
        w_tower = float(heavy_tower_im(s_val, 1.5)[0])
        w_closed = float(math.pi * (s_val ** 2) * friedrichs_scale_density(s_val))
        cont_rows.append({
            "s": s_val,
            "q2": 1.5,
            "continued_im": w_tower,
            "closed_form_pi_s2_rho": w_closed,
            "abs_diff": abs(w_tower - w_closed),
        })

    # 2. Raw partial wave a_0^{00} check at s = 128, 256 (unitarity overflow check)
    x_p, w_p = gl_nodes(0.0, 1.0, 256)
    pw_check = {}
    for s_val in (128.0, 256.0):
        amp = heavy_tower_im(s_val, np.minimum(x_p, 1.0 - x_p) * s_val)
        a0 = float((w_p * amp) @ eval_legendre(0, 1.0 - 2.0 * x_p) / (32.0 * math.pi))
        pw_check[str(int(s_val))] = a0

    # 3. Independent heavy-arc scan across cutoffs S in {64, 256, 2500, 6000, 12000, 24000}
    # Use independent panel grid and 48-pt x quadrature (different from PR 157's 40-pt!)
    x_s, w_s = gl_nodes(0.0, 1.0, 48)
    q2_fixed = np.array([1e-4, 0.01, 0.09, 0.25, 0.36])
    q2_all = np.r_[q2_fixed, (P_MAX * x_s) ** 2]
    v_n, w_v = gl_nodes(1.0, 2.5, 128)
    e_v = q2_all[:, None] / v_n[None, :]
    pref_v = friedrichs_scale_density(v_n)[None, :] * (rgamma(1.0 - e_v) ** 2) / q2_all[:, None]

    cutoffs = (64, 256, 2500, 6000, 12000, 24000)
    accum = np.zeros(len(q2_all))
    arc_rows = []
    prev_s = 1.0
    smear_w = w_s * w0_density(x_s)
    for S_cut in cutoffs:
        if prev_s == 1.0:
            edges = np.unique(np.r_[np.linspace(1.0, 4.0, 13), np.geomspace(4.0, S_cut, 19)])
        else:
            edges = np.geomspace(prev_s, S_cut, 13)
        for lo, hi in zip(edges[:-1], edges[1:]):
            ls, lws = gl_nodes(math.log(lo), math.log(hi), 14)
            for log_s, wt in zip(ls, lws):
                sp_val = math.exp(log_s)
                # (2/pi) int ds Im T(s, q2) / (s - q2/2)^3, with ds = s d(log s)
                accum += (2.0 / math.pi) * wt * sp_val * heavy_tower_im(sp_val, q2_all) / ((sp_val - 0.5 * q2_all) ** 3)
        tail = (pref_v * ((S_cut / v_n[None, :]) ** (-2.0 * e_v))) @ w_v
        arc_rows.append({
            "cutoff_S": S_cut,
            "finite_arc_q025": float(accum[3]),
            "leading_tail_q025": float(tail[3]),
            "smeared_arc": float(smear_w @ accum[5:]),
            "smeared_leading_tail": float(smear_w @ tail[5:]),
            "smeared_sum": float(smear_w @ (accum[5:] + tail[5:])),
        })
        prev_s = S_cut

    return {
        "continuation": cont_rows,
        "raw_a0_00_at_128_256": pw_check,
        "heavy_arc_rows": arc_rows,
    }


def c2_dispersion_and_arc_bounds(heavy_arc_rows):
    """Test cut invariance, higher-moment blindness (n=2,3,4), and UV-arc / finite-b bounds on c2(t)."""
    # 1. Exact symbolic cut invariance and higher-moment blindness of Delta c2(t) * nu^2
    nu, dc2 = sp.symbols("nu dc2", real=True)
    eps = sp.symbols("eps", positive=True)
    poly_shift = dc2 * nu**2
    disc_s = sp.simplify((poly_shift.subs(nu, nu + sp.I * eps) - poly_shift.subs(nu, nu - sp.I * eps)) / (2 * sp.I))
    disc_s_lim = sp.limit(disc_s, eps, 0)
    disc_u = sp.simplify((poly_shift.subs(nu, -nu - sp.I * eps) - poly_shift.subs(nu, -nu + sp.I * eps)) / (2 * sp.I))
    disc_u_lim = sp.limit(disc_u, eps, 0)
    higher_derivs = {f"n{n}": str(sp.diff(poly_shift, nu, 2 * n)) for n in (2, 3, 4)}

    # 2. Numerical Cauchy contour verification of higher-moment blindness (n=2, 3, 4) vs n=1 sensitivity
    # Take a test crossing-even model amplitude: F(nu) = c2 * nu^2 + sum_m (w_m / (m^2 - nu^2))
    # Extract c_{2n} = (1 / 2 pi i) oint_{|nu|=r} dnu / nu^(2n+1) F(nu)
    rad = 0.5
    n_pts = 64
    thetas = 2.0 * math.pi * np.arange(n_pts) / n_pts
    nu_circle = rad * np.exp(1j * thetas)

    def model_F(z, c2_val):
        return c2_val * (z ** 2) + 1.0 / (2.0 - z ** 2) + 0.35 / (5.0 - z ** 2)

    def extract_moment(n_order, c2_val):
        vals = model_F(nu_circle, c2_val) / (nu_circle ** (2 * n_order))
        return float(np.real(np.mean(vals)))

    moment_shifts = {}
    for n_ord in (1, 2, 3, 4):
        base = extract_moment(n_ord, 0.0)
        shift_100 = abs(extract_moment(n_ord, 100.0) - base)
        moment_shifts[f"c_{2 * n_ord}"] = {"base": base, "shift_for_delta_c2_100": shift_100}

    max_higher_moment_sens = max(
        moment_shifts[k]["shift_for_delta_c2_100"] for k in ("c_4", "c_6", "c_8")
    )

    # 3. Finite-energy Cauchy arc bounds on c2(t) at fixed q2 = 0.25 and smeared p in [0, 0.6]:
    # By Cauchy's theorem on |nu| <= Lambda:
    #   c2(t) = c2_cut(Lambda, t) + (1 / 2 pi i) oint_{|nu|=Lambda} F(nu, t) dnu / nu^3
    # Under complex UV envelope |F(nu, t)| <= C * |nu|^alpha on |nu| = Lambda:
    #   |c2(t) - c2_cut(Lambda, t)| <= C * Lambda^(alpha - 2)
    # Calibrate C directly from the Wave 58 heavy-tower modulus at q2 = 0.25, s = 64:
    # Im T(64, 0.25) / 64^alpha gives a natural dimensionless envelope scale C_ref.
    im_64_q025 = float(heavy_tower_im(64.0, 0.25)[0])
    im_128_q025 = float(heavy_tower_im(128.0, 0.25)[0])
    local_slope_q025 = math.log2(im_128_q025 / im_64_q025)
    exact_asymp_alpha_q025 = 2.0 - 2.0 * 0.25 / 2.5  # = 1.80 exactly!
    C_calib_180 = im_64_q025 / (64.0 ** exact_asymp_alpha_q025)

    arc_lookup = {r["cutoff_S"]: r for r in heavy_arc_rows}
    arc_bounds_table = []
    for alpha_val in (1.50, 1.80, 1.9391, 2.00):
        C_val = im_64_q025 / (64.0 ** alpha_val)
        for S_cut in (64, 256, 2500, 6000, 24000):
            c2_cut = arc_lookup[S_cut]["finite_arc_q025"]
            hw = C_val * (float(S_cut) ** (alpha_val - 2.0))
            arc_bounds_table.append({
                "alpha": alpha_val,
                "C_calibrated": float(C_val),
                "Lambda": S_cut,
                "c2_cut_q025": float(c2_cut),
                "arc_halfwidth": float(hw),
                "c2_min": float(c2_cut - hw),
                "c2_max": float(c2_cut + hw),
            })

    # Verify ML inequality directly via complex Cauchy contour on a subquadratic synthetic amplitude
    # F_sub(nu) = (2/pi) int_1^infty Im_model(s) nu^2 / (s (s^2 - nu^2)) ds with Im ~ s^1.8 -> c2_true exact
    # For a single Regge-like branch cut F_regge(nu) = -(1 - nu^2)^0.9 / (1) (analytic in cut plane, |F| ~ |nu|^1.8):
    # Taylor coeff of nu^2 at nu=0: -( -0.9 ) = +0.9!
    # Check finite-disk Cauchy integral at Lambda = 6000 matches c2_true = 0.9 within ML bound!
    alpha_regge = 1.8
    c2_true_regge = 0.9
    lam_test = 6000.0
    # Split circle cleanly at the branch cuts theta = 0, pi using composite Gauss-Legendre!
    arc_exact_val = 0.0
    ml_max_f = 0.0
    for th_lo, th_hi in ((0.0, math.pi), (math.pi, 2.0 * math.pi)):
        th_n, th_w = gl_nodes(th_lo, th_hi, 128)
        z_c = lam_test * np.exp(1j * th_n)
        f_regge_arc = -((1.0 - z_c ** 2) ** (0.5 * alpha_regge))
        arc_exact_val += float(np.real(th_w @ (f_regge_arc / (z_c ** 2))) / (2.0 * math.pi))
        ml_max_f = max(ml_max_f, float(np.max(np.abs(f_regge_arc))))
    cut_regge, _ = quad(
        lambda s: (2.0 / math.pi) * math.sin(0.9 * math.pi) * ((s * s - 1.0) ** 0.9) / (s ** 3),
        1.0, lam_test, epsabs=1e-13, epsrel=1e-13, limit=200,
    )
    cauchy_sum = cut_regge + arc_exact_val
    ml_bound = ml_max_f / (lam_test ** 2)

    # Pick the representative physical subquadratic half-width at q2=0.25, alpha=1.80, Lambda=6000
    rep_row = [r for r in arc_bounds_table if r["alpha"] == 1.80 and r["Lambda"] == 6000][0]

    return {
        "cut_shift_invariance_holds": bool(disc_s_lim == 0 and disc_u_lim == 0),
        "symbolic_s_cut_jump": str(disc_s_lim),
        "symbolic_u_cut_jump": str(disc_u_lim),
        "higher_moment_symbolic_derivs": higher_derivs,
        "higher_moment_contour_shifts": moment_shifts,
        "higher_moment_c2_sensitivity": float(max_higher_moment_sens),
        "q025_local_slope_64_128": float(local_slope_q025),
        "q025_asymptotic_alpha": float(exact_asymp_alpha_q025),
        "subquadratic_arc_c2_halfwidth": float(rep_row["arc_halfwidth"]),
        "subquadratic_arc_interval_q025_L6000": [rep_row["c2_min"], rep_row["c2_max"]],
        "arc_bounds_table": arc_bounds_table,
        "cauchy_regge_test": {
            "c2_true": c2_true_regge,
            "cut_integral_L6000": float(cut_regge),
            "arc_integral_L6000": float(arc_exact_val),
            "cauchy_sum": float(cauchy_sum),
            "cauchy_closure_error": abs(cauchy_sum - c2_true_regge),
            "ml_bound_halfwidth": float(ml_bound),
            "arc_within_ml_bound": bool(abs(arc_exact_val) <= ml_bound + 1e-12),
        },
        "c2_dispersion_arc_qualification": bool(
            max_higher_moment_sens < 1e-12
            and rep_row["arc_halfwidth"] < 1e4
            and abs(cauchy_sum - c2_true_regge) < 1e-10
        ),
    }


def run_probe3():
    cut = massless_two_graviton_cut()
    fr = friedrichs_and_heavy_arc()
    c2b = c2_dispersion_and_arc_bounds(fr["heavy_arc_rows"])
    return {
        "massless_1loop_cut": cut,
        "friedrichs_continuation": fr,
        "c2_higher_moment_and_arc_bounds": c2b,
    }


if __name__ == "__main__":
    out_dir = ROOT / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    result = run_probe3()
    (out_dir / "probe3_loop.json").write_text(
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )
    fr_rows = {r["cutoff_S"]: r["smeared_arc"] for r in result["friedrichs_continuation"]["heavy_arc_rows"]}
    print(
        f"Probe 3 complete: log_coeff={result['massless_1loop_cut']['log_coefficient']:.9f} "
        f"u_nonuniv={result['massless_1loop_cut']['u_nonuniversal_cut']:.9f} "
        f"arc_2500={fr_rows[2500]:.6f} arc_6000={fr_rows[6000]:.6f} "
        f"hm_sens={result['c2_higher_moment_and_arc_bounds']['higher_moment_c2_sensitivity']:.2e} "
        f"arc_hw_q025_L6000={result['c2_higher_moment_and_arc_bounds']['subquadratic_arc_c2_halfwidth']:.4f}"
    )
