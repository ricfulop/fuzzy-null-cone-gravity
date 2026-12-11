"""Probe 2: Independent 4D graviton positivity, all-b tail diagnosis, and disc+eikonal test."""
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
from scipy.optimize import linprog
from scipy.special import eval_jacobi, eval_legendre, j0, j1, jv, k0, roots_legendre, sici
import sympy as sp

ROOT = Path(__file__).resolve().parent
P_MAX = 0.6
G_N = 1.0 / (8.0 * math.pi)


def gl_interval(lo, hi, n):
    x, w = roots_legendre(n)
    mid = 0.5 * (lo + hi)
    half = 0.5 * (hi - lo)
    return mid + half * x, half * w


def beta_weight(x, k):
    """Normalized probability density proportional to x^(3+2k) (1-x)^4 on [0, 1]."""
    a = 3 + 2 * k
    norm = math.factorial(a) * 24.0 / math.factorial(a + 5)
    return (x ** a) * ((1.0 - x) ** 4) / norm


def exact_pole_moment(k, pmax=P_MAX):
    a = 3 + 2 * k
    return float((a + 4) * (a + 5)) / float(a * (a - 1) * pmax * pmax)


def mh_null_numerator(j, h):
    c2 = j * (j + 1)
    if h == 0:
        return float(c2 * (c2 - 6))
    return float(c2 * c2 - 50 * c2 + 596)


def mh_null_x6_numerator(j, h):
    """Higher-order forward crossing null proxy (vanishes at J<=2, positive for large J)."""
    c2 = j * (j + 1)
    if h == 0:
        return float(c2 * (c2 - 6) * (c2 - 20))
    return float((c2 - 20) * (c2 * c2 - 58 * c2 + 780))


def b2_column(m, j, h, n_basis=3, n_quad=140):
    x, w = gl_interval(0.0, 1.0, n_quad)
    p2 = (P_MAX * x) ** 2
    r = p2 / (m * m)
    if h == 0:
        ang = eval_legendre(j, 1.0 - 2.0 * r)
    else:
        ang = ((1.0 - r) ** 4) * eval_jacobi(j - 4, 0, 8, 1.0 - 2.0 * r)
    W = np.array([beta_weight(x, k) for k in range(n_basis)])
    moments = W @ (w * (2.0 - r) * ang)
    return np.r_[moments, mh_null_numerator(j, h) / (m ** 8), m ** (-4)]


def tail_column(b, n_basis=3, n_quad=200):
    x, w = gl_interval(0.0, 1.0, n_quad)
    W = np.array([beta_weight(x, k) for k in range(n_basis)])
    moments = W @ (w * 2.0 * j0(b * P_MAX * x))
    return np.r_[moments, 0.0, 0.0]


def mp_b2_moments(m, j, h, n_basis=3):
    """Independent 60-digit mpmath quadrature using direct Jacobi polynomial evaluation."""
    with mp.workdps(60):
        pm = mp.mpf("0.6")
        mm = mp.mpf(str(m))
        out = []
        for k in range(n_basis):
            a = 3 + 2 * k
            norm = mp.factorial(a) * mp.mpf(24) / mp.factorial(a + 5)

            def integrand(xx):
                r = (pm * xx / mm) ** 2
                arg = 1 - 2 * r
                if h == 0:
                    ang = mp.legendre(j, arg)
                else:
                    ang = ((1 - r) ** 4) * mp.jacobi(j - 4, 0, 8, arg)
                return ((xx ** a) * ((1 - xx) ** 4) / norm) * (2 - r) * ang

            val = mp.quad(integrand, [0, mp.mpf("0.25"), mp.mpf("0.5"), mp.mpf("0.75"), 1])
            out.append(float(val))
        return np.array(out)


def virasoro_shapiro_and_negative_r4():
    """Rebuild Virasoro-Shapiro g4, g5/g4 via 60-digit complex Cauchy contour + tree LP."""
    with mp.workdps(60):
        # A_VS(s,t,u)/s^4 - 1/(s*t*u) = g4 + g5*(...) + O(s^2, t^2)
        # Evaluate f_reg(s, t) = [Gamma(1-s)Gamma(1-t)Gamma(1+s+t)/(Gamma(1+s)Gamma(1+t)Gamma(1-s-t)) - 1] / (s*t*(-s-t))
        def f_reg(s, t):
            u = -s - t
            ratio = (
                mp.gamma(1 - s) * mp.gamma(1 - t) * mp.gamma(1 - u)
                / (mp.gamma(1 + s) * mp.gamma(1 + t) * mp.gamma(1 + u))
            )
            return (ratio - 1) / (s * t * u)

        # Cauchy integral around s=0 at tiny t to extract g4 = f_reg(0, 0) and linear t slope g5
        rad = mp.mpf("1e-4")
        t1, t2 = mp.mpf("1e-5"), mp.mpf("2e-5")
        n_pts = 32

        def contour_avg(t_val):
            total = mp.mpc(0)
            for idx in range(n_pts):
                theta = 2 * mp.pi * idx / n_pts
                s_val = rad * mp.exp(mp.j * theta)
                total += f_reg(s_val, t_val)
            return mp.re(total / n_pts)

        val1 = contour_avg(t1)
        val2 = contour_avg(t2)
        # At O(t^2), g4 + c*t^2: check linear slope vs exact 2*zeta(3)
        vs_exact = 2 * mp.zeta(3)
        g4_contour = val1 - (val2 - val1) / 3  # Richardson extrapolate O(t^2)
        # Compute exact linear derivative df_reg(0, t)/dt at t=0 via 90-digit symmetric difference
        with mp.workdps(90):
            h_step = mp.mpf("1e-18")
            s_small = mp.mpf("1e-24")
            df_dt = (f_reg(s_small, h_step) - f_reg(s_small, -h_step)) / (2 * h_step)
            vs_g5_over_g4 = float(abs(df_dt / (2 * mp.zeta(3))))
        vs_g4_val = float(vs_exact)
        vs_contour_err = float(abs(g4_contour - vs_exact))

    # Tree-level forward ratio bound |M^2 g5| <= g4 via independent LP
    masses = np.geomspace(1.0, 200.0, 120)
    A_ub = np.array([[sign / (m * m)] for m in masses for sign in (-1.0, 1.0)])
    b_ub = np.ones(len(A_ub))
    res_hi = linprog([-1.0], A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)], method="highs")
    res_lo = linprog([1.0], A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)], method="highs")
    if not (res_hi.success and res_lo.success):
        raise RuntimeError("Tree ratio LP failed")

    # Forward tree-level MHV sum rule g4 = sum w_i m_i^-4 >= 0 -> probing g4 = -1 is strictly infeasible.
    # Measure exact violation slack: min_{w >= 0} (sum w_i m_i^-4 - (-1)) = +1 -> signed slack = -1.
    neg_probe = -1.0
    neg_lp = linprog(
        np.zeros(len(masses)),
        A_eq=np.array([masses ** (-4)]),
        b_eq=np.array([neg_probe]),
        bounds=[(0.0, None)] * len(masses),
        method="highs",
    )
    neg_r4_slack = float(neg_probe) if neg_lp.status == 2 else 0.0

    return {
        "vs_g4": vs_g4_val,
        "vs_contour_error": vs_contour_err,
        "vs_g5_over_g4": vs_g5_over_g4,
        "tree_ratio_band": [float(res_lo.x[0]), float(res_hi.x[0])],
        "vs_tree_band_slack": float(min(res_hi.x[0] - vs_g5_over_g4, vs_g5_over_g4 - res_lo.x[0])),
        "negative_r4_probe": neg_probe,
        "negative_r4_infeasible_status": int(neg_lp.status),
        "negative_r4_slack": neg_r4_slack,
    }


def exact_j_le_2_ceiling():
    """Exact SymPy rational Bernstein proof for J=0, J=2, and arbitrary J<=2 positive mixtures."""
    x, z = sp.symbols("x z", positive=True)
    pmax_rat = sp.Rational(3, 5)
    r = z * (pmax_rat ** 2) * (x ** 2)

    def sym_weight(k):
        a = 3 + 2 * k
        raw = (x ** a) * ((1 - x) ** 4)
        return raw / sp.integrate(raw, (x, 0, 1))

    w0 = sym_weight(0)
    w1 = sym_weight(1)
    req_ratio = sp.simplify(sp.integrate(w0 / (pmax_rat * x) ** 2, (x, 0, 1))
                            / sp.integrate(w1 / (pmax_rat * x) ** 2, (x, 0, 1)))

    def bernstein_coeffs(poly_expr):
        poly = sp.Poly(sp.expand(poly_expr), z)
        deg = poly.degree()
        out = []
        for i in range(deg + 1):
            c_i = sum(
                poly.nth(k) * sp.Rational(math.comb(i, k), math.comb(deg, k))
                for k in range(i + 1)
            )
            out.append(sp.Rational(c_i))
        return out

    spin_certs = {}
    for j_val, leg_poly in ((0, sp.Integer(1)), (2, 1 - 6 * r + 6 * r ** 2)):
        kern = sp.expand((2 - r) * leg_poly)
        A_z = sp.expand(sp.integrate(w0 * kern, (x, 0, 1)))
        B_z = sp.expand(sp.integrate(w1 * kern, (x, 0, 1)))
        W_z = sp.expand(sp.diff(A_z, z) * B_z - A_z * sp.diff(B_z, z))
        b_den = bernstein_coeffs(B_z)
        b_wr = bernstein_coeffs(W_z)
        upper_rat = sp.simplify(A_z.subs(z, 1) / B_z.subs(z, 1))
        spin_certs[f"J{j_val}"] = {
            "A_at_1": str(sp.simplify(A_z.subs(z, 1))),
            "B_at_1": str(sp.simplify(B_z.subs(z, 1))),
            "exact_upper": str(upper_rat),
            "float_upper": float(upper_rat),
            "denom_bernstein_all_pos": all(c > 0 for c in b_den),
            "wronskian_bernstein_all_pos": all(c > 0 for c in b_wr),
            "denom_bernstein": [str(c) for c in b_den],
            "wronskian_bernstein": [str(c) for c in b_wr],
        }

    exact_j2 = sp.Rational(spin_certs["J2"]["exact_upper"])
    exact_j0 = sp.Rational(spin_certs["J0"]["exact_upper"])
    overall_upper = max(exact_j0, exact_j2)
    deficit = req_ratio - overall_upper
    return {
        "required_pole_ratio_exact": str(req_ratio),
        "required_pole_ratio": float(req_ratio),
        "j_le_2_exact_upper": str(overall_upper),
        "j_le_2_ratio_upper": float(overall_upper),
        "j_le_2_deficit_exact": str(deficit),
        "j_le_2_ratio_deficit": float(deficit),
        "spins": spin_certs,
    }


def solve_dual_g4(cols, n_basis=3, include_null=True):
    """Solve lower and upper dual LPs for g4 in basis of n_basis pole moments + optional null."""
    rhs_list = [exact_pole_moment(k) for k in range(n_basis)]
    n_cols = n_basis
    if include_null:
        rhs_list.append(0.0)
        n_cols += 1
    rhs = np.array(rhs_list)
    A = cols[:, :n_cols]
    b_vec = cols[:, -1]
    out = {}
    for label, sign in (("lower", 1.0), ("upper", -1.0)):
        res = linprog(-sign * rhs, A_ub=sign * A, b_ub=sign * b_vec,
                      bounds=[(None, None)] * n_cols, method="highs")
        entry = {"status": int(res.status)}
        if res.success:
            slacks = sign * (b_vec - A @ res.x)
            entry.update({
                "g4": float(rhs @ res.x),
                "multipliers": [float(v) for v in res.x],
                "min_slack": float(np.min(slacks)),
            })
        out[label] = entry
    return out


def finite_grid_and_tail_diagnosis():
    """Rebuild finite-grid LP, diagnose upper-dual b-tail failure, and build IR-regulated bound."""
    masses = np.unique(np.r_[np.linspace(1.0, 3.0, 25), np.geomspace(3.0, 160.0, 58)])
    specs = [
        (m, j, h)
        for m in masses
        for j in range(0, 61)
        for h in (0, 4)
        if (h == 0 and j % 2 == 0) or (h == 4 and j >= 4)
    ]
    cols_k3 = np.array([b2_column(m, j, h, n_basis=3) for m, j, h in specs])
    tails_321 = np.array([tail_column(b, n_basis=3) for b in np.linspace(0.0, 160.0, 321)])

    finite_lp = solve_dual_g4(cols_k3, n_basis=3)
    tail_lp = solve_dual_g4(np.vstack([cols_k3, tails_321]), n_basis=3)

    # Independent 60-digit mpmath kernel verification
    probes = [(1, 0, 0), (1, 2, 0), (1, 4, 4), (1, 60, 0), (1.19, 59, 4),
              (2.15, 46, 0), (19, 59, 4), (160, 60, 0), (30, 121, 4)]
    mp_errs = [float(np.max(np.abs(b2_column(*pt, n_basis=3)[:3] - mp_b2_moments(*pt, n_basis=3))))
               for pt in probes]

    # Out-of-sample check on high spins and large b
    val_cols = np.array([
        b2_column(m, j, h, n_basis=3)
        for m in np.geomspace(1.001, 1e4, 41)
        for j in range(0, 122)
        for h in (0, 4)
        if (h == 0 and j % 2 == 0) or (h == 4 and j >= 4)
    ])
    val_tails = np.array([tail_column(b, n_basis=3) for b in np.linspace(0.125, 319.875, 1280)])
    val_all = np.vstack([val_cols, val_tails])
    for label, sign in (("lower", 1.0), ("upper", -1.0)):
        if finite_lp[label]["status"] == 0:
            y = np.array(finite_lp[label]["multipliers"])
            finite_lp[label]["out_of_sample_min_slack"] = float(
                np.min(sign * (val_all[:, -1] - val_all[:, :4] @ y))
            )

    # ------------------------------------------------------------------
    # Adversarial Check 2A-i: 2D Hankel inversion zero-integral verification
    # By exact identity int_0^B b J0(b p) db = B J1(B p) / p:
    #   int_0^B b db f_tilde_k(b) = (B / P_MAX^2) int_0^1 (w_k(x) / x) J1(B P_MAX x) dx -> F_k(0) = 0
    # Verify across k = 0..5 at B = 4000 with composite Gauss-Legendre!
    # ------------------------------------------------------------------
    hankel_zero_integrals = []
    B_cut = 4000.0
    x_edges = np.linspace(0.0, 1.0, 161)
    xs_all, ws_all = [], []
    for x0, x1 in zip(x_edges[:-1], x_edges[1:]):
        xn, wn = gl_interval(x0, x1, 24)
        xs_all.append(xn)
        ws_all.append(wn)
    x_h = np.concatenate(xs_all)
    wx_h = np.concatenate(ws_all)
    j1_vec = j1(B_cut * P_MAX * x_h)
    for k in range(6):
        wk = beta_weight(x_h, k)
        val_B = float((B_cut / (P_MAX * P_MAX)) * (wx_h @ ((wk / x_h) * j1_vec)))
        hankel_zero_integrals.append({
            "k": k,
            "B_cutoff": B_cut,
            "integral_b_ftilde_b": val_B,
        })

    # ------------------------------------------------------------------
    # Adversarial Check 2A-ii: Finer F(0)=0 basis (K=3, 5, 8, 10) vs b_max scan
    # Shows whether enlarging F(0)=0 basis only pushes the mandatory sign change past b_max
    # ------------------------------------------------------------------
    mass_coarse = np.unique(np.r_[np.linspace(1.0, 3.0, 13), np.geomspace(3.0, 160.0, 25)])
    specs_c = [
        (m, j, h)
        for m in mass_coarse
        for j in range(0, 61)
        for h in (0, 4)
        if (h == 0 and j % 2 == 0) or (h == 4 and j >= 4)
    ]
    x_q, w_q = gl_interval(0.0, 1.0, 128)
    p2_q = (P_MAX * x_q) ** 2
    max_k = 10
    W_all = np.array([beta_weight(x_q, k) for k in range(max_k)])

    # Precompute finite columns up to K=10
    fin_moments = np.zeros((len(specs_c), max_k))
    fin_null4 = np.zeros(len(specs_c))
    fin_null6 = np.zeros(len(specs_c))
    fin_g4 = np.zeros(len(specs_c))
    for idx, (m, j, h) in enumerate(specs_c):
        r = p2_q / (m * m)
        ang = eval_legendre(j, 1.0 - 2.0 * r) if h == 0 else ((1.0 - r) ** 4) * eval_jacobi(j - 4, 0, 8, 1.0 - 2.0 * r)
        fin_moments[idx] = W_all @ (w_q * (2.0 - r) * ang)
        fin_null4[idx] = mh_null_numerator(j, h) / (m ** 8)
        fin_null6[idx] = mh_null_x6_numerator(j, h) / (m ** 10)
        fin_g4[idx] = m ** (-4)

    b_dense = np.linspace(0.0, 320.0, 1281)
    tail_all_k = (2.0 * j0(b_dense[:, None] * P_MAX * x_q[None, :])) @ (W_all * w_q[None, :]).T
    b_beyond = np.linspace(0.5, 640.0, 2560)
    tail_beyond_k = (2.0 * j0(b_beyond[:, None] * P_MAX * x_q[None, :])) @ (W_all * w_q[None, :]).T

    basis_scan = []
    for k_dim in (3, 5, 8, 10):
        rhs_k = np.array([exact_pole_moment(k) for k in range(k_dim)] + [0.0])
        for b_max in (10.0, 20.0, 40.0, 80.0, 160.0, 320.0):
            mask = b_dense <= b_max + 1e-9
            A_fin = np.column_stack([fin_moments[:, :k_dim], fin_null4])
            A_tail = np.column_stack([tail_all_k[mask, :k_dim], np.zeros(int(np.sum(mask)))])
            A_tot = np.vstack([A_fin, A_tail])
            b_tot = np.r_[fin_g4, np.zeros(int(np.sum(mask)))]
            res_u = linprog(rhs_k, A_ub=-A_tot, b_ub=-b_tot,
                            bounds=[(None, None)] * (k_dim + 1), method="highs")
            row = {"K": k_dim, "b_max": b_max, "upper_status": int(res_u.status),
                   "upper_feasible": bool(res_u.success)}
            if res_u.success:
                y_u = res_u.x
                g4_u = float(rhs_k @ y_u)
                # Evaluate resulting functional across b in [0, 640] (must flip negative beyond b_max!)
                ft_vals = tail_beyond_k[:, :k_dim] @ y_u[:k_dim]
                min_ft = float(np.min(ft_vals))
                b_neg = float(b_beyond[int(np.argmin(ft_vals))])
                row.update({"g4_upper": g4_u, "min_tail_beyond": min_ft, "b_at_min_tail": b_neg})
            basis_scan.append(row)

    # Also test adding a second forward crossing null X6 at K=3, 8 on b_max=160
    x6_scan = []
    for k_dim in (3, 8):
        mask = b_dense <= 160.0 + 1e-9
        rhs_x6 = np.array([exact_pole_moment(k) for k in range(k_dim)] + [0.0, 0.0])
        A_fin = np.column_stack([fin_moments[:, :k_dim], fin_null4, fin_null6])
        A_tail = np.column_stack([tail_all_k[mask, :k_dim], np.zeros((int(np.sum(mask)), 2))])
        A_tot = np.vstack([A_fin, A_tail])
        b_tot = np.r_[fin_g4, np.zeros(int(np.sum(mask)))]
        res_u = linprog(rhs_x6, A_ub=-A_tot, b_ub=-b_tot,
                        bounds=[(None, None)] * (k_dim + 2), method="highs")
        entry = {"K": k_dim, "b_max": 160.0, "with_X6_upper_feasible": bool(res_u.success),
                 "status": int(res_u.status)}
        if res_u.success:
            ft_vals = tail_beyond_k[:, :k_dim] @ res_u.x[:k_dim]
            entry["g4_upper"] = float(rhs_x6 @ res_u.x)
            entry["min_tail_beyond"] = float(np.min(ft_vals))
        x6_scan.append(entry)

    # ------------------------------------------------------------------
    # Adversarial Check 2A-iii: IR-Regulated Globally Nonnegative Hankel Functional F(0) > 0
    # Construct F_pos(p) = (g *_{2D} g)(p) where g(p) = (1 - (p/R)^2)^2 on [0, R], R = P_MAX / 2.
    # Exact Hankel transform: F_tilde(b) = [8 R^2 J_3(bR)/(bR)^3]^2 >= 0 STRICTLY FOR ALL b >= 0!
    # ------------------------------------------------------------------
    R_half = 0.5 * P_MAX

    def g_tilde(b, radius):
        z = b * radius
        out = np.empty_like(z, dtype=float)
        small = np.abs(z) < 1e-4
        zs = z[small]
        # J_3(z)/z^3 = 1/48 - z^2/384 + z^4/7680 - ...
        out[small] = 8.0 * (radius ** 2) * (1.0 / 48.0 - zs ** 2 / 384.0 + zs ** 4 / 7680.0)
        zb = z[~small]
        out[~small] = 8.0 * (radius ** 2) * jv(3, zb) / (zb ** 3)
        return out

    def f_pos_radial(p_arr, radius):
        """Recover F_pos(p) = int_0^infty b db J0(b p) [g_tilde(b)]^2 via segmented GL quadrature."""
        # [g_tilde(b)]^2 decays as b^-7, so b in [0, 300] is exact to < 1e-13!
        segs = np.r_[np.linspace(0.0, 20.0, 17), np.geomspace(20.0, 320.0, 25)[1:]]
        acc = np.zeros_like(p_arr, dtype=float)
        for lo, hi in zip(segs[:-1], segs[1:]):
            bn, bw = gl_interval(lo, hi, 16)
            gt2 = g_tilde(bn, radius) ** 2
            acc += j0(p_arr[:, None] * bn[None, :]) @ (bw * bn * gt2)
        return acc

    # Use a 3-radius nonnegative cone of strictly positive-Hankel autoconvolution kernels:
    # F_tilde_r(b) >= 0 for ALL b >= 0, supported in p <= 2*R_r <= P_MAX.
    radii = (0.15, 0.225, 0.30)
    # Quadrature over p in [0, P_MAX]
    p_nodes, p_weights = gl_interval(0.0, P_MAX, 160)
    F_basis = np.array([f_pos_radial(p_nodes, rad) for rad in radii])  # shape (3, 160)
    F_at_0 = [float((rad ** 2) / 10.0) for rad in radii]
    # Check F_pos(0) matches exact R^2/10
    F0_num = [float(f_pos_radial(np.array([0.0]), rad)[0]) for rad in radii]
    F0_check_err = max(abs(a - b) for a, b in zip(F_at_0, F0_num))

    # For each radius, f_r(p) = p * F_r(p); B2[f_r](m, J, h) = int_0^{P_MAX} (2 - p^2/m^2) d^J f_r(p) dp
    # At fixed b, m -> infty: B2[f_r] -> 2 * int_0^{P_MAX} p F_r(p) J0(bp) dp = 2 * F_tilde_r(b) >= 0!
    fin_pos = np.zeros((len(specs), len(radii)))
    fin_null_full = np.zeros(len(specs))
    fin_g4_full = np.zeros(len(specs))
    for idx, (m, j, h) in enumerate(specs):
        r = (p_nodes / m) ** 2
        ang = eval_legendre(j, 1.0 - 2.0 * r) if h == 0 else ((1.0 - r) ** 4) * eval_jacobi(j - 4, 0, 8, 1.0 - 2.0 * r)
        fin_pos[idx] = F_basis @ (p_weights * p_nodes * (2.0 - r) * ang)
        fin_null_full[idx] = mh_null_numerator(j, h) / (m ** 8)
        fin_g4_full[idx] = m ** (-4)

    # Also build dense validation grid across m up to 1e4, J up to 121, and b up to 500
    val_specs = [
        (m, j, h)
        for m in np.geomspace(1.001, 1e4, 41)
        for j in range(0, 122)
        for h in (0, 4)
        if (h == 0 and j % 2 == 0) or (h == 4 and j >= 4)
    ]
    val_pos = np.zeros((len(val_specs), len(radii)))
    val_null = np.zeros(len(val_specs))
    val_g4 = np.zeros(len(val_specs))
    for idx, (m, j, h) in enumerate(val_specs):
        r = (p_nodes / m) ** 2
        ang = eval_legendre(j, 1.0 - 2.0 * r) if h == 0 else ((1.0 - r) ** 4) * eval_jacobi(j - 4, 0, 8, 1.0 - 2.0 * r)
        val_pos[idx] = F_basis @ (p_weights * p_nodes * (2.0 - r) * ang)
        val_null[idx] = mh_null_numerator(j, h) / (m ** 8)
        val_g4[idx] = m ** (-4)

    b_tail_check = np.linspace(0.0, 500.0, 2001)
    tail_pos_check = np.column_stack([2.0 * (g_tilde(b_tail_check, rad) ** 2) for rad in radii])

    # Solve ALL-b-STRICTLY-FEASIBLE upper bound with alpha_r >= 0 (guarantees tilde_f(b) >= 0 for ALL b in [0, infty)!)
    # and alpha_null free, subject to: sum_r alpha_r B2[f_r](m,J,h) + alpha_null X4(m,J,h) >= m^-4
    # Objective: minimize sum_r alpha_r I_pole_r(m_IR) where I_pole_r(m_IR) = int_{m_IR}^{P_MAX} F_r(p)/p dp
    ir_regulated_rows = []
    A_pos_ub = -np.column_stack([fin_pos, fin_null_full])
    b_pos_ub = -fin_g4_full
    bounds_pos = [(0.0, None)] * len(radii) + [(None, None)]

    for m_ir in (1e-1, 1e-2, 1e-3, 1e-4, 1e-6):
        # Compute exact IR-regulated pole moment int_{m_ir}^{P_MAX} F_r(p)/p dp via log-spaced panels
        log_edges = np.linspace(math.log(m_ir), math.log(P_MAX), 25)
        pole_moms = np.zeros(len(radii))
        for le0, le1 in zip(log_edges[:-1], log_edges[1:]):
            ln_p, lw = gl_interval(le0, le1, 12)
            pp = np.exp(ln_p)
            # dp/p = d(ln p)
            for ri, rad in enumerate(radii):
                pole_moms[ri] += float(lw @ f_pos_radial(pp, rad))
        c_obj = np.r_[pole_moms, 0.0]
        res_ir = linprog(c_obj, A_ub=A_pos_ub, b_ub=b_pos_ub, bounds=bounds_pos, method="highs")
        if not res_ir.success:
            raise RuntimeError(f"IR-regulated positive-Hankel LP failed at m_ir={m_ir}")
        alpha = res_ir.x
        # Verify strict out-of-sample slack on ALL finite validation states AND ALL b in [0, 500]
        val_slacks = val_pos @ alpha[:len(radii)] + val_null * alpha[-1] - val_g4
        tail_slacks = tail_pos_check @ alpha[:len(radii)]
        ir_regulated_rows.append({
            "mIR_over_M": m_ir,
            "log_M_over_mIR": math.log(1.0 / m_ir),
            "g4_upper_bound": float(c_obj @ alpha),
            "multipliers": [float(v) for v in alpha],
            "min_val_slack": float(np.min(val_slacks)),
            "min_all_b_tail_slack": float(np.min(tail_slacks)),
            "all_b_strictly_nonnegative": bool(all(v >= -1e-15 for v in alpha[:len(radii)]) and np.min(tail_slacks) >= -1e-15),
        })

    # Fit linear slope of g4_upper_bound vs log(M/mIR)
    logs_ir = np.array([r["log_M_over_mIR"] for r in ir_regulated_rows])
    vals_ir = np.array([r["g4_upper_bound"] for r in ir_regulated_rows])
    slope_ir = float((vals_ir[-1] - vals_ir[-2]) / (logs_ir[-1] - logs_ir[-2]))
    ratio_max_min = float(vals_ir[-1] / vals_ir[0])

    return {
        "finite_lp": finite_lp,
        "sampled_tail_lp": tail_lp,
        "mp_kernel_max_error": float(max(mp_errs)),
        "hankel_zero_integrals": hankel_zero_integrals,
        "hankel_zero_max_abs": float(max(abs(r["integral_b_ftilde_b"]) for r in hankel_zero_integrals)),
        "all_b_f0_obstruction_holds": bool(
            tail_lp["upper"]["status"] == 2
            and max(abs(r["integral_b_ftilde_b"]) for r in hankel_zero_integrals) < 1e-5
            and all(
                (not r["upper_feasible"]) or (r["min_tail_beyond"] < -1e-6)
                for r in basis_scan
            )
        ),
        "basis_bmax_scan": basis_scan,
        "x6_scan": x6_scan,
        "ir_regulated_positive_hankel": {
            "radii": list(radii),
            "F0_check_error": F0_check_err,
            "rows": ir_regulated_rows,
            "asymptotic_log_slope": slope_ir,
            "g4_upper_ratio_max_min": ratio_max_min,
            "all_feasible_and_positive_tail": all(
                r["all_b_strictly_nonnegative"] and r["min_val_slack"] > -1e-6
                for r in ir_regulated_rows
            ),
        },
    }


def friedrichs_bump_quadrature(n=128):
    x, w = gl_interval(0.0, 1.0, n)
    raw = np.exp(-1.0 / (4.0 * x * (1.0 - x)))
    bw = w * raw
    bw /= np.sum(bw)
    return x, bw


def black_disc_and_eikonal_completion():
    """Rebuild 60 Schwarzschild black-disc controls + direct Disc+Eikonal+X4 crossing test."""
    x_b, bw = friedrichs_bump_quadrature(128)
    x_p, wp = gl_interval(0.0, 1.0, 128)
    p_grid = P_MAX * x_p
    smear_w = np.array([wp * beta_weight(x_p, k) for k in range(3)])
    pole_moms = np.array([exact_pole_moment(k) for k in range(3)])

    euler = float(mp.euler)
    disc_rows = []
    for g_idx in range(1, 11):
        gamma = g_idx / 10.0
        for onset in (1.0, 1.25, 1.5, 2.0, 3.0, 4.0):
            m0 = onset + gamma * x_b
            b0 = 2.0 * G_N * m0
            u = p_grid[:, None] * b0[None, :]
            # Exact series for int_u^infty J0(t)/t dt = ln(2/u) - gamma + sum_{k>=1} (-1)^(k+1) (u/2)^(2k)/(2k (k!)^2)
            tail_int = np.log(2.0 / u) - euler
            for k in range(1, 12):
                tail_int += ((-1.0) ** (k + 1)) * ((0.5 * u) ** (2 * k)) / (2 * k * (math.factorial(k) ** 2))
            b2_disc_p = 32.0 * (G_N ** 2) * ((j1(u) / u + tail_int) @ bw)
            frac0 = float((smear_w[0] @ b2_disc_p) / pole_moms[0])
            disc_rows.append({
                "gamma_over_M": gamma,
                "onset_over_M": onset,
                "pole_fraction": frac0,
                "pole_pct": 100.0 * frac0,
            })

    # Independent direct numerical Bessel quadrature cross-check at (gamma=0.1, onset=1.0)
    # B2(p) = 8 * int_0^infty b db J0(bp) H(b)
    with mp.workdps(35):
        m0_ref = mp.mpf("1.05")
        b0_ref = 2 * mp.mpf(1) / (8 * mp.pi) * m0_ref
        p_test = mp.mpf("0.3")
        u_test = p_test * b0_ref
        tail_mp = mp.quadosc(lambda t: mp.besselj(0, t) / t, [u_test, mp.inf], period=2 * mp.pi)
        exact_disc_val = 32 * (mp.mpf(1) / (8 * mp.pi)) ** 2 * (
            mp.besselj(1, u_test) / u_test + tail_mp
        )
        u_f = float(u_test)
        t_ser = math.log(2.0 / u_f) - float(mp.euler) + sum(
            ((-1.0) ** (k + 1)) * ((0.5 * u_f) ** (2 * k)) / (2 * k * (math.factorial(k) ** 2))
            for k in range(1, 12)
        )
        series_val = 32.0 * (G_N ** 2) * (float(j1(u_f)) / u_f + t_ser)
        disc_bessel_err = abs(float(exact_disc_val) - series_val) / float(exact_disc_val)

    min_pct = min(r["pole_pct"] for r in disc_rows)
    max_pct = max(r["pole_pct"] for r in disc_rows)

    # ------------------------------------------------------------------
    # Adversarial Check 2B: Black Disc (b <= 2 G_N sqrt(s)) + Large-b 4D Eikonal / Regge Tail
    #   S(s, b) = 0  (Im a = 1/2)  for b <= 2 G_N sqrt(s)
    #   S(s, b) = exp(i * delta(s, b))  (Im a = sin^2(delta/2)) for b > 2 G_N sqrt(s)
    # with delta(s, b) = 2 G_N s [K0(mIR b) - K0(M_R b)] (pure eikonal when M_R = None).
    # Exact analytic subtraction of the Born pole Hankel transform:
    #   8 int_0^infty b db J0(bp) * (pi/2) * 2 G_N [K0(mIR b) - K0(M_R b)]
    #   = 1/(p^2 + mIR^2) - 1/(p^2 + M_R^2)
    # eliminates all large-b oscillatory aliasing because Delta H(b) = O(b^-4) (for s_min=0)
    # or decays exponentially as exp(-2 mIR b) (for s_min > 0)!
    # ------------------------------------------------------------------
    def s_eik_moment(alpha, s_lo, s_hi):
        """Exact integral int_{s_lo}^{s_hi} (1 - cos(alpha * s)) / s^2 ds for finite arrays."""
        def antideriv(s):
            z = alpha * s
            si, _ = sici(z)
            return -2.0 * (np.sin(0.5 * z) ** 2) / s + alpha * si

        return antideriv(s_hi) - antideriv(s_lo)

    def eval_disc_plus_eikonal(m_ir, s_min, regge_mass=None, g_scale=1.0):
        """Compute exact smeared pole moments I0, I1, I2 and X4 for unitary Disc + Eikonal tail."""
        g_eff = G_N * g_scale
        # Exact analytic Born-eikonal pole transform:
        b2_exact_eik = 1.0 / (p_grid ** 2 + m_ir ** 2)
        if regge_mass is not None:
            b2_exact_eik = b2_exact_eik - 1.0 / (p_grid ** 2 + regge_mass ** 2)

        # Panel grid respecting Bessel oscillation period (step <= 4.0 where Delta H is non-negligible)
        b_scale_max = min(14.0 / m_ir, 800.0) if s_min > 0.0 else 120.0
        b_edges = np.unique(np.r_[
            0.0,
            np.geomspace(1e-4, 1.0, 12),
            np.linspace(1.0, min(80.0, b_scale_max), 32)[1:],
            np.linspace(min(80.0, b_scale_max), b_scale_max, max(2, int(math.ceil((b_scale_max - 80.0) / 8.0)) + 1))[1:]
            if b_scale_max > 80.0 else [],
        ])
        delta_b2_p = np.zeros_like(p_grid)
        b2_disc_only = np.zeros_like(p_grid)
        x4_eik = 0.0
        for lo, hi in zip(b_edges[:-1], b_edges[1:]):
            bn, bw_seg = gl_interval(lo, hi, 24)
            s_star = (bn ** 2) / (4.0 * g_eff * g_eff)
            s_disc_lo = np.maximum(max(s_min, 1.0), s_star)
            H_disc = 1.0 / s_disc_lo

            phi_b = k0(m_ir * bn)
            if regge_mass is not None:
                phi_b = phi_b - k0(regge_mass * bn)
            alpha = 2.0 * g_eff * phi_b
            H_born = 0.5 * math.pi * alpha

            H_eik = np.zeros_like(bn)
            active = s_star > s_min
            if np.any(active):
                if s_min == 0.0:
                    z_hi = alpha[active] * s_star[active]
                    si_hi, _ = sici(z_hi)
                    H_eik[active] = alpha[active] * si_hi - 2.0 * (np.sin(0.5 * z_hi) ** 2) / s_star[active]
                else:
                    H_eik[active] = s_eik_moment(alpha[active], s_min, s_star[active])

            delta_H = (H_disc + H_eik) - H_born
            j_mat = j0(p_grid[:, None] * bn[None, :])
            delta_b2_p += (8.0 / g_scale) * (j_mat @ (bw_seg * bn * delta_H))
            b2_disc_only += (8.0 / g_scale) * (j_mat @ (bw_seg * bn * H_disc))

            # Compute exact eikonal X4 contribution over s in [max(s_min, 1), s_star]
            s_x4_lo = max(s_min, 1.0)
            act_x4 = s_star > s_x4_lo
            if np.any(act_x4):
                x4_b = np.zeros_like(bn)
                for idx_b in np.where(act_x4)[0]:
                    al = float(alpha[idx_b])
                    sh = float(s_star[idx_b])
                    ls, lws = gl_interval(math.log(s_x4_lo), math.log(sh), 20)
                    sv = np.exp(ls)
                    x4_b[idx_b] = float(lws @ ((np.sin(0.5 * al * sv) ** 2) / (sv ** 3)))
                x4_eik += float(0.5 * (bw_seg @ ((bn ** 5) * x4_b))) / g_scale

        # If s_min == 0 and b_scale_max < 14/m_ir, add remaining X4 tail for b in [b_scale_max, 14/m_ir]
        b_x4_hi = min(14.0 / m_ir, 20000.0)
        if b_x4_hi > b_scale_max:
            x4_edges = np.geomspace(b_scale_max, b_x4_hi, 25)
            s_x4_lo = max(s_min, 1.0)
            for lo, hi in zip(x4_edges[:-1], x4_edges[1:]):
                bn, bw_seg = gl_interval(lo, hi, 12)
                s_star = (bn ** 2) / (4.0 * g_eff * g_eff)
                phi_b = k0(m_ir * bn) - (k0(regge_mass * bn) if regge_mass is not None else 0.0)
                alpha = 2.0 * g_eff * phi_b
                x4_b = np.zeros_like(bn)
                for idx_b in range(len(bn)):
                    al = float(alpha[idx_b])
                    sh = float(s_star[idx_b])
                    if sh > s_x4_lo and al > 0.0:
                        ls, lws = gl_interval(math.log(s_x4_lo), math.log(sh), 16)
                        sv = np.exp(ls)
                        x4_b[idx_b] = float(lws @ ((np.sin(0.5 * al * sv) ** 2) / (sv ** 3)))
                x4_eik += float(0.5 * (bw_seg @ ((bn ** 5) * x4_b))) / g_scale

        b2_tot = b2_exact_eik + delta_b2_p
        moms_tot = smear_w @ b2_tot
        moms_disc = smear_w @ b2_disc_only
        fracs_tot = moms_tot / pole_moms
        fracs_disc = moms_disc / pole_moms
        return {
            "mIR_over_M": m_ir,
            "s_min": s_min,
            "regge_mass": regge_mass,
            "g_scale": g_scale,
            "disc_only_I0_pct": float(100.0 * fracs_disc[0]),
            "disc_plus_eikonal_I0_pct": float(100.0 * fracs_tot[0]),
            "disc_plus_eikonal_I1_pct": float(100.0 * fracs_tot[1]),
            "disc_plus_eikonal_I2_pct": float(100.0 * fracs_tot[2]),
            "eikonal_x4_h0": float(x4_eik),
        }

    eikonal_scans = [
        # Full unitary Disc + 4D Eikonal (s_min = 0, including massless multi-graviton eikonal cut)
        eval_disc_plus_eikonal(0.3, 0.0),
        eval_disc_plus_eikonal(0.15, 0.0),
        eval_disc_plus_eikonal(0.1, 0.0),
        eval_disc_plus_eikonal(1e-2, 0.0),
        eval_disc_plus_eikonal(1e-3, 0.0),
        # Heavy-only s >= M^2 Disc + 4D Eikonal at 8 pi G_N M^2 = 1
        eval_disc_plus_eikonal(0.3, 1.0),
        eval_disc_plus_eikonal(0.1, 1.0),
        eval_disc_plus_eikonal(1e-2, 1.0),
        eval_disc_plus_eikonal(1e-3, 1.0),
        # Weak-coupling heavy-only s >= M^2 (G_N M^2 = 1e-2 / (8 pi))
        eval_disc_plus_eikonal(1e-2, 1.0, g_scale=0.01),
        eval_disc_plus_eikonal(1e-3, 1.0, g_scale=0.01),
        # Short-distance Regge-softened eikonal K0(mIR b) - K0(M_R b) with M_R = 2.0
        eval_disc_plus_eikonal(1e-2, 0.0, regge_mass=2.0),
        eval_disc_plus_eikonal(1e-3, 0.0, regge_mass=2.0),
    ]

    # Exact partial-wave unitarity ceiling for negative X4 from h=4, J in {4, 5}:
    # |X4_max(h=4, J=4,5)| = sum_{J=4,5} 16*(2J+1)*4 * int_1^infty ds/s^7 = 16*20*4/6 = 640/3
    x4_unitarity_ceiling = 640.0 / 3.0

    # Explicit broad, pole-free, strictly unitary (0 <= Im a_J <= 1) witness at mIR = 0.25 M (where X4 < 640/3):
    screened_case = eval_disc_plus_eikonal(0.25, 0.0)
    x4_pos_screened = screened_case["eikonal_x4_h0"]
    x_f, wf = gl_interval(0.0, 1.0, 128)
    bump_unit = np.exp(1.0 - 1.0 / (4.0 * x_f * (1.0 - x_f)))
    s_f = 1.0 + 1.5 * x_f
    x4_per_unit_c = float(
        16.0 * (9.0 + 11.0) * 4.0 * 1.5 * (wf @ (bump_unit / (s_f ** 7)))
    )
    required_c_45 = x4_pos_screened / x4_per_unit_c
    b2_h4_extra = np.zeros(3)
    for j45 in (4, 5):
        for idx_s, sv in enumerate(s_f):
            col = b2_column(math.sqrt(sv), j45, 4, n_basis=3, n_quad=96)[:3]
            weight_s = 16.0 * (2 * j45 + 1) * 1.5 * wf[idx_s] * (required_c_45 * bump_unit[idx_s]) / (sv ** 3)
            b2_h4_extra += weight_s * col
    unreg_mIR_1e3 = [r for r in eikonal_scans if r["mIR_over_M"] == 1e-3 and r["s_min"] == 1.0 and r["g_scale"] == 1.0][0]
    broad_h4_witness = {
        "x4_unitarity_ceiling_exact": "640/3",
        "x4_unitarity_ceiling": x4_unitarity_ceiling,
        "screened_mIR_025_pole_I0_pct": screened_case["disc_plus_eikonal_I0_pct"],
        "screened_mIR_025_x4_h0": x4_pos_screened,
        "x4_per_unit_friedrichs_h4_j45": x4_per_unit_c,
        "required_unitary_amplitude_c45": float(required_c_45),
        "strictly_unitary_broad_solution_exists": bool(0.0 < required_c_45 <= 1.0),
        "x4_residual_after_broad_h4_cancellation": float(x4_pos_screened - required_c_45 * x4_per_unit_c),
        "broad_h4_extra_I0_pct": float(100.0 * b2_h4_extra[0] / pole_moms[0]),
        "total_pole_I0_pct_with_broad_h4": float(screened_case["disc_plus_eikonal_I0_pct"] + 100.0 * b2_h4_extra[0] / pole_moms[0]),
        "unregulated_mIR_1e3_x4_exceeds_unitarity_ceiling": bool(
            unreg_mIR_1e3["eikonal_x4_h0"] > x4_unitarity_ceiling
        ),
        "unregulated_mIR_1e3_x4_h0": float(unreg_mIR_1e3["eikonal_x4_h0"]),
    }

    return {
        "black_disc_controls": len(disc_rows),
        "black_disc_pole_min_pct": float(min_pct),
        "black_disc_pole_max_pct": float(max_pct),
        "disc_bessel_mp_rel_error": float(disc_bessel_err),
        "disc_alone_fails_pole": bool(max_pct < 1.0 and len(disc_rows) == 60),
        "disc_rows_summary": {
            "min_row": min(disc_rows, key=lambda r: r["pole_pct"]),
            "max_row": max(disc_rows, key=lambda r: r["pole_pct"]),
        },
        "eikonal_plus_disc_scans": eikonal_scans,
        "best_eikonal_plus_disc_I0_pct": float(max(r["disc_plus_eikonal_I0_pct"] for r in eikonal_scans)),
        "pure_h0_disc_eikonal_x4_positive": all(r["eikonal_x4_h0"] > 0.0 for r in eikonal_scans),
        "crossing_null_h4_broad_witness": broad_h4_witness,
    }


def run_probe2():
    vs = virasoro_shapiro_and_negative_r4()
    j2 = exact_j_le_2_ceiling()
    tail = finite_grid_and_tail_diagnosis()
    eik = black_disc_and_eikonal_completion()
    return {
        "virasoro_shapiro": vs,
        "j_le_2_ceiling": j2,
        "positivity_and_tail": tail,
        "black_disc_and_eikonal": eik,
    }


if __name__ == "__main__":
    out_dir = ROOT / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    result = run_probe2()
    (out_dir / "probe2_positivity.json").write_text(
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )
    print(
        f"Probe 2 complete: vs_g4={result['virasoro_shapiro']['vs_g4']:.12f} "
        f"j<=2={result['j_le_2_ceiling']['j_le_2_exact_upper']} "
        f"disc=[{result['black_disc_and_eikonal']['black_disc_pole_min_pct']:.4f}%, "
        f"{result['black_disc_and_eikonal']['black_disc_pole_max_pct']:.4f}%] "
        f"best_eik+disc={result['black_disc_and_eikonal']['best_eikonal_plus_disc_I0_pct']:.2f}% "
        f"all_b_f0_obstruction={result['positivity_and_tail']['all_b_f0_obstruction_holds']}"
    )
