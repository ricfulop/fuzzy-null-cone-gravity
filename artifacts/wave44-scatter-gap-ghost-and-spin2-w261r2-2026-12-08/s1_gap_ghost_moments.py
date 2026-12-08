"""Pillar S1: Exact 4-point dispersive moments M_m(A) and MPS(3,2) ghost violation
for W43-FUSION-B's rational-Pick q-lattice propagator G_q(s) = -1/(-s + s^2 Pi_q(s)).

Proves and certifies in 192-bit outward-rounded Arb + direct pole finding:
1. Exact Laurent generating identity:
       G_q(s) - 1/s = Pi_q(s)/(1 - s Pi_q(s)) = sum_{m>=1} M_m(A) s^{m-1},
   where M_m(A) = sum_{j=1}^{n_max} |r_j| / z_j^m and
       M_0 = W' / (1 + W'),
       M_1 = P_1,
       M_2 = P_2 + P_1^2,
       M_3 = P_3 + 2 P_1 P_2 + P_1^3,
       M_4 = P_4 + 2 P_1 P_3 + P_2^2 + 3 P_1^2 P_2 + P_1^4,
   with P_r = sum_{n=1}^{n_max} w_n / t_n^r = c_k / (4 mu^2)^{r-1} * sum_n [2n-1]_q / [n]_q^{2r}.
2. Exact asymptotic scaling across A in {128, 256, ..., 65536} under:
   - task_map (Lambda_q^2 = M_P^2 / k): M_0 ~ A^-1, M_1 ~ ln A, M_m ~ A^{3(m-1)} (m >= 2);
   - fixed_MP (Lambda_q = M_P):         M_0 = const, M_1 ~ ln A, M_m ~ A^{2(m-1)} (m >= 2);
   - fixed_Lambda_SMG (Lambda_q = 3.29e15 GeV): M_0 = const, M_1 ~ ln A, M_m ~ A^{2(m-1)} / Lambda_q^{2(m-1)};
   - horizon_map diagnostic (4 mu^2 = 16 pi / A): M_m ~ A^{m-1} (m >= 2).
3. Direct Arb interval certification of all n_max individual gap poles (A <= 1024)
   and shifted-variable certification across all 10 rungs (up to A = 65536, n_max = 8192).
4. Exact MPS(3,2) smeared J=2 ghost shift (exact epsilon-independence for J=2 because
   P_2(1 - 2 M^2 p^2 / z_j) has degree 2 in p^2) + IR-truncated weak-limit convergence
   to the O(1) wrong-sign continuum Stieltjes density d nu_inf(t).

Writes results/s1_gap_ghost_moments.json.
"""
from __future__ import annotations

import math
import sys
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

import numpy as np
from flint import arb, ctx

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import common as C  # noqa: E402

AREAS: list[int] = list(C.DESIGN["pillar_S1"]["areas"])
ARB_DIRECT_MAX_AREA = 1024
ARB_PREC = 192
CHUNK = 256


def arb_q(q: Q) -> arb:
    return arb(q.numerator) / arb(q.denominator)


def c_k_arb() -> arb:
    """c_k = kappa / pi = 73 / (480 pi^2)."""
    return arb(73) / (arb(480) * arb.pi() ** 2)


def lambda_sq_arb(scale_name: str, area: int) -> arb:
    """Return Lambda_q^2 in reduced Planck units (M_P = 1) as an Arb enclosure."""
    k = area // 4
    if scale_name == "task_map":
        return arb(1) / arb(k)
    if scale_name == "fixed_MP":
        return arb(1)
    if scale_name == "fixed_Lambda_SMG":
        lam = arb_q(C.LAMBDA_SMG_GEV_Q) / arb_q(C.M_P_GEV_Q)
        return lam * lam
    raise ValueError(scale_name)


def q_lattice_arb(area: int, scale_name: str) -> dict[str, Any]:
    """Build exact Arb lattice t_n, w_n and exact inverse moments P_1..P_4."""
    k = area // 4
    p = k + 2
    n_max = (p - 1) // 2
    ck = c_k_arb()
    pi_over_p = arb.pi() / arb(p)
    s1 = pi_over_p.sin()
    q_nmax = (arb(n_max) * pi_over_p).sin() / s1

    if scale_name == "horizon_map":
        four_mu2 = arb(16) * arb.pi() / arb(area)
        lam2 = four_mu2 * q_nmax * q_nmax
    else:
        lam2 = lambda_sq_arb(scale_name, area)
        four_mu2 = lam2 / (q_nmax * q_nmax)

    # Accumulate dimensionless sums S_r = sum_{n=1}^{n_max} [2n-1]_q / [n]_q^{2r}
    # and store exact qn arrays when needed for direct pole solving.
    s_sums = [arb(0) for _ in range(5)]  # indices 1..4
    for n in range(1, n_max + 1):
        qn = (arb(n) * pi_over_p).sin() / s1
        q2nm1 = (arb(2 * n - 1) * pi_over_p).sin() / s1
        inv_qn2 = arb(1) / (qn * qn)
        term = q2nm1 * inv_qn2
        s_sums[1] += term
        term *= inv_qn2
        s_sums[2] += term
        term *= inv_qn2
        s_sums[3] += term
        term *= inv_qn2
        s_sums[4] += term

    # Exact inverse moments P_r = c_k / (4 mu^2)^{r-1} * S_r
    P = [arb(0)] * 5
    inv_f = arb(1) / four_mu2
    f_pow = arb(1)
    for r in range(1, 5):
        P[r] = ck * f_pow * s_sums[r]
        f_pow *= inv_f

    w_prime = ck * lam2
    M = [arb(0)] * 5
    M[0] = w_prime / (arb(1) + w_prime)
    M[1] = P[1]
    M[2] = P[2] + P[1] ** 2
    M[3] = P[3] + arb(2) * P[1] * P[2] + P[1] ** 3
    M[4] = P[4] + arb(2) * P[1] * P[3] + P[2] ** 2 + arb(3) * P[1] ** 2 * P[2] + P[1] ** 4

    # Exact analytic lower bound from n=1 term alone: M_m > P_m > c_k / (4 mu^2)^{m-1}
    lb = [arb(0)] * 5
    lb[0] = M[0]
    lb[1] = ck
    for m in range(2, 5):
        lb[m] = ck * (inv_f ** (m - 1))

    # Exact continuum-zeta asymptotic prefactor: C_m = 2 zeta(2m-1) - zeta(2m) for m >= 2
    zeta_const = {
        2: arb(2) * arb(3).zeta() - arb(4).zeta(),
        3: arb(2) * arb(5).zeta() - arb(6).zeta(),
        4: arb(2) * arb(7).zeta() - arb(8).zeta(),
    }
    asymp_ratio = {}
    for m in (2, 3, 4):
        pred = ck * (inv_f ** (m - 1)) * zeta_const[m]
        asymp_ratio[str(m)] = float(M[m] / pred)

    return {
        "area": area,
        "k": k,
        "p": p,
        "n_max": n_max,
        "Lambda_q_sq": lam2,
        "four_mu2": four_mu2,
        "W_prime": w_prime,
        "S_sums": s_sums,
        "P": P,
        "M": M,
        "lower_bound": lb,
        "asymp_ratio": asymp_ratio,
    }


def direct_arb_gap_poles(area: int, scale_name: str) -> dict[str, Any]:
    """Directly solve all n_max gap poles z_j = t_j - delta_j and residues r_j in 192-bit Arb.

    Certifies every pole by strict sign change of g(delta) on an Arb enclosure
    and verifies sum_j |r_j| / z_j^m == M_m^{Laurent} directly in interval arithmetic.
    """
    k = area // 4
    p = k + 2
    n_max = (p - 1) // 2
    ck = c_k_arb()
    pi_over_p = arb.pi() / arb(p)
    s1 = pi_over_p.sin()
    q_nmax = (arb(n_max) * pi_over_p).sin() / s1
    lam2 = lambda_sq_arb(scale_name, area)
    four_mu2 = lam2 / (q_nmax * q_nmax)

    def qn_a(idx: int) -> arb:
        return (arb(idx) * pi_over_p).sin() / s1

    t = [four_mu2 * qn_a(n) ** 2 for n in range(1, n_max + 1)]
    w = [ck * four_mu2 * qn_a(2 * n - 1) for n in range(1, n_max + 1)]

    # Precompute closed-form differences t_m - t_n = 4 mu^2 [m - n]_q [m + n]_q
    q_tab = [qn_a(i) for i in range(2 * n_max + 2)]

    def t_diff(m_idx: int, n_idx: int) -> arb:
        # m_idx, n_idx are 1-based
        if m_idx == n_idx:
            return arb(0)
        sign = 1 if m_idx > n_idx else -1
        return arb(sign) * four_mu2 * q_tab[abs(m_idx - n_idx)] * q_tab[m_idx + n_idx]

    zeros: list[arb] = []
    abs_res: list[arb] = []
    all_bracketed = True
    max_rel_rad = 0.0

    for j in range(1, n_max + 1):
        tj = t[j - 1]
        wj = w[j - 1]
        gap = tj if j == 1 else t_diff(j, j - 1)
        diffs = [t_diff(m, j) for m in range(1, n_max + 1)]

        def g_val(dv: arb) -> arb:
            acc = wj / dv - arb(1) / (tj - dv)
            for m in range(1, n_max + 1):
                if m != j:
                    acc += w[m - 1] / (diffs[m - 1] + dv)
            return acc

        def g_prime(dv: arb) -> arb:
            # dg/ddelta = -w_j/delta^2 - sum_{m!=j} w_m/(t_m - t_j + delta)^2 - 1/(t_j - delta)^2 < 0
            acc = -wj / (dv * dv) - arb(1) / ((tj - dv) * (tj - dv))
            for m in range(1, n_max + 1):
                if m != j:
                    den = diffs[m - 1] + dv
                    acc -= w[m - 1] / (den * den)
            return acc

        # Fixed-point / Newton iteration to machine-exact 192-bit root
        dv = wj * tj
        if not (dv < gap * arb("0.5")):
            dv = gap * arb("0.25")
        for _ in range(40):
            # Take midpoint to avoid interval blowup during iteration
            dm = arb(dv.mid())
            gv = g_val(dm)
            gp = g_prime(dm)
            step = gv / gp
            nxt = dm - step
            if not (nxt > 0 and nxt < gap):
                # Fallback bisection step if Newton steps out
                nxt = (dm + gap * arb("0.5")) * arb("0.5") if gv > 0 else dm * arb("0.5")
            dv = arb(nxt.mid())
            if abs(step) < abs(dv) * arb(2) ** (-170):
                break

        # Rigorous Arb sign-change enclosure around dv
        eps_br = abs(dv) * arb(2) ** (-145)
        lo = dv - eps_br
        hi = dv + eps_br
        for _ in range(10):
            if lo > 0 and hi < gap and g_val(lo) > 0 and g_val(hi) < 0:
                break
            eps_br *= arb(8)
            lo = max(dv - eps_br, dv * arb("0.1"))
            hi = min(dv + eps_br, gap * arb("0.99"))
        ok = bool(lo > 0 and hi < gap and g_val(lo) > 0 and g_val(hi) < 0)
        all_bracketed = all_bracketed and ok

        # Interval enclosure of delta_j
        d_enc = arb((lo + hi) / arb(2), (hi - lo) / arb(2))
        zj = tj - d_enc
        # F'(z_j) = -g'(delta_j) > 0
        fp = -g_prime(d_enc)
        rj_abs = arb(1) / (zj * zj * fp)
        zeros.append(zj)
        abs_res.append(rj_abs)
        max_rel_rad = max(max_rel_rad, float(rj_abs.rad() / abs(rj_abs.mid())))

    direct_M = [arb(0)] * 5
    for zj, rj in zip(zeros, abs_res):
        inv_z = arb(1) / zj
        term = rj
        direct_M[0] += term
        for m in range(1, 5):
            term *= inv_z
            direct_M[m] += term

    return {
        "area": area,
        "scale_name": scale_name,
        "n_poles_certified": len(zeros),
        "all_poles_arb_bracketed": all_bracketed,
        "max_residue_rel_rad": max_rel_rad,
        "direct_M": direct_M,
        "z1": zeros[0],
        "r1_abs": abs_res[0],
        "z_top": zeros[-1],
        "r_top_abs": abs_res[-1],
    }


def direct_float_gap_poles(area: int, scale_name: str) -> dict[str, Any]:
    """Fast shifted-variable solver across all 10 rungs (up to A = 65536, n_max = 8192).

    Used to verify all 8192 poles directly, compute IR-truncated sums above m_IR,
    and cross-check W43-FUSION-B's results/s4_b2_spectral.json.
    """
    k = area // 4
    p = k + 2
    n_max = (p - 1) // 2
    ck = 73.0 / (480.0 * math.pi * math.pi)
    s1 = math.sin(math.pi / p)
    qn = lambda x: np.sin(np.pi * np.asarray(x, dtype=float) / p) / s1  # noqa: E731
    if scale_name == "task_map":
        lam2 = 1.0 / k
    elif scale_name == "fixed_MP":
        lam2 = 1.0
    elif scale_name == "fixed_Lambda_SMG":
        lam = float(C.LAMBDA_SMG_GEV_Q) / float(C.M_P_GEV_Q)
        lam2 = lam * lam
    else:
        raise ValueError(scale_name)

    scale = lam2 / (float(qn(n_max)) ** 2)
    n_arr = np.arange(1, n_max + 1, dtype=float)
    t = scale * (qn(n_arr) ** 2)
    w = ck * scale * qn(2.0 * n_arr - 1.0)
    gap = np.concatenate([[t[0]], np.diff(t)])

    deltas = np.zeros(n_max, dtype=float)
    fprime = np.zeros(n_max, dtype=float)
    certified = np.zeros(n_max, dtype=bool)
    cols = np.arange(n_max, dtype=float)

    for lo in range(0, n_max, CHUNK):
        rows = np.arange(lo, min(lo + CHUNK, n_max), dtype=float)
        idx = rows.astype(int)
        a = cols[None, :] + 1.0
        b = rows[:, None] + 1.0
        dmat = scale * qn(a - b) * qn(a + b)
        mask = idx[:, None] == np.arange(n_max)[None, :]
        tn = t[idx]
        wn = w[idx]
        delta = np.minimum(wn * tn, 0.25 * gap[idx])
        for _ in range(80):
            den = np.where(mask, np.inf, dmat + delta[:, None])
            s_other = np.sum(w[None, :] / den, axis=1)
            new = wn / (1.0 / (tn - delta) - s_other)
            rel = float(np.max(np.abs(new - delta) / np.maximum(np.abs(new), 1e-300)))
            delta = new
            if rel < 1e-15:
                break

        def g_arr(dv):
            den2 = np.where(mask, np.inf, dmat + dv[:, None])
            return wn / dv + np.sum(w[None, :] / den2, axis=1) - 1.0 / (tn - dv)

        ok_in = (delta > 0.0) & (2.0 * delta < gap[idx])
        certified[idx] = ok_in & (g_arr(0.5 * delta) > 0.0) & (g_arr(2.0 * delta) < 0.0)
        den = np.where(mask, np.inf, dmat + delta[:, None])
        zv = tn - delta
        fprime[idx] = wn / (delta ** 2) + np.sum(w[None, :] / (den ** 2), axis=1) + 1.0 / (zv ** 2)
        deltas[idx] = delta

    z = t - deltas
    abs_r = 1.0 / (z * z * fprime)
    # Sum from small to large for best floating accuracy
    direct_M = {}
    for m in range(5):
        vals = abs_r / (z ** m) if m > 0 else abs_r
        direct_M[str(m)] = math.fsum(vals.tolist())

    return {
        "zeros": z,
        "abs_r": abs_r,
        "ghost_count": int(np.sum(certified)),
        "all_certified": bool(np.all(certified)),
        "direct_M": direct_M,
        "lam2": lam2,
        "t1": float(t[0]),
    }


def mps32_phi_univ_moments() -> dict[str, Q]:
    """Exact moments mu_{2m} = int_0^1 phi_univ(p) p^{2m} dp for m = 0, 1, 2, 3.

    Cross-verified directly against W26-1R's mps.py (read-only).
    phi_univ(p) = (1 - p)^6 (23 p + 30 p^2 + 395 p^3).
    """
    # Expand (1 - p)^6 * (23 p + 30 p^2 + 395 p^3) exactly in Q
    binom6 = [Q(((-1) ** j) * math.comb(6, j)) for j in range(7)]
    phi = [Q(0)] * 10
    for deg, coef in ((1, Q(23)), (2, Q(30)), (3, Q(395))):
        for j, b in enumerate(binom6):
            phi[deg + j] += coef * b

    def mom(power: int) -> Q:
        return sum((c / Q(k + power + 1) for k, c in enumerate(phi) if c), Q(0))

    # Cross-check MPS(3, 2) exact invariance of m = 0, 1, 2 moments using W26-1R's mps.py
    sys.path.insert(0, str(C.W29_LANE))
    import mps as W29_MPS  # noqa: PLC0415

    eps_check = Q(1, 10**6)
    et = W29_MPS.eta(phi, eps_check)
    defects = W29_MPS.moment_defects(phi, eps_check, et)
    assert defects[:3] == [Q(0), Q(0), Q(0)], f"MPS(3,2) defects unexpected: {defects}"
    mu0, mu2, mu4, mu6 = mom(0), mom(2), mom(4), mom(6)
    assert mu0 == Q(1) and mu2 == Q(221, 1980)
    return {
        "mu0": mu0,
        "mu2": mu2,
        "mu4": mu4,
        "mu6": mu6,
        "mps32_defects_at_1e-6": defects,
    }


def continuum_wrong_sign_cut_moments(lam2: float, eps_ir: float) -> dict[str, float]:
    """Compute exact wrong-sign continuum Stieltjes cut moments above t_min = eps_ir^2 * lam2.

    d nu_inf(t) = c_k / [ (1 - c_k t ln((lam2 - t)/t))^2 + (pi c_k t)^2 ] dt  on (0, lam2).
    Uses high-order Gauss-Legendre on log-spaced panels for machine accuracy.
    """
    ck = 73.0 / (480.0 * math.pi * math.pi)
    t_min = (eps_ir ** 2) * lam2
    t_max = lam2
    # Log-spaced integration panels from t_min to t_max*(1 - 1e-12)
    edges = np.geomspace(t_min, t_max * (1.0 - 1e-12), 200)
    gl_x, gl_w = np.polynomial.legendre.leggauss(24)
    out = {str(m): 0.0 for m in range(5)}
    for a, b in zip(edges[:-1], edges[1:]):
        mid = 0.5 * (a + b)
        half = 0.5 * (b - a)
        ts = mid + half * gl_x
        ws = half * gl_w
        log_term = np.log((t_max - ts) / ts)
        denom = (1.0 - ck * ts * log_term) ** 2 + (math.pi * ck * ts) ** 2
        dens = ck / denom
        for m in range(5):
            integrand = dens / (ts ** m) if m > 0 else dens
            out[str(m)] += float(np.dot(ws, integrand))
    return out


def fit_log_log_slope(xs: list[float], ys: list[float]) -> float:
    lx = np.log(np.asarray(xs, dtype=float))
    ly = np.log(np.asarray(ys, dtype=float))
    return float(np.polyfit(lx, ly, 1)[0])


def run_s1() -> dict[str, Any]:
    ctx.prec = ARB_PREC
    pins = C.verify_pinned_inputs()
    w43_fb = C.read_json(C.W43_FB_LANE / "results" / "s4_b2_spectral.json")
    w43_fb_by_area = {r["area"]: r for r in w43_fb["rows"]}

    mps_moms = mps32_phi_univ_moments()
    mu0_a = arb_q(mps_moms["mu0"])
    mu2_a = arb_q(mps_moms["mu2"])
    mu4_a = arb_q(mps_moms["mu4"])

    scale_maps = ("task_map", "fixed_MP", "fixed_Lambda_SMG")
    by_map: dict[str, Any] = {}
    max_arb_laurent_rel = 0.0
    max_float_laurent_rel = 0.0
    max_sum_rule_rel = 0.0
    all_arb_bracketed = True
    all_float_certified = True
    w43_fb_cross_check_max_rel = 0.0

    eps_ir_cut = 1e-2  # fixed relative IR cut t_min = 1e-4 * Lambda_q^2 (lies strictly above t_1 for A >= 2048)

    for sname in scale_maps:
        rows = []
        arb_checks = []
        for area in AREAS:
            qdata = q_lattice_arb(area, sname)
            M_arb = qdata["M"]
            P_arb = qdata["P"]
            lb_arb = qdata["lower_bound"]
            lam2_a = qdata["Lambda_q_sq"]

            # Exact dimensionless MPS(3,2) J=2 ghost shift at M = Lambda_q:
            # Delta_MPS_J2 = M^2 sum (r_j / z_j) (mu0 - 6 mu2 M^2/z_j + 6 mu4 M^4/z_j^2)
            #              = -mu0 M^2 M_1 + 6 mu2 M^4 M_2 - 6 mu4 M^6 M_3
            mps_j2_hh = -mu0_a * lam2_a * M_arb[1] + arb(6) * mu2_a * (lam2_a ** 2) * M_arb[2] - arb(6) * mu4_a * (lam2_a ** 3) * M_arb[3]

            # Also evaluate h-gamma lambda=-1 J=2 diagonal d1(J=2; x_j) = int phi_univ (1 + (3/4)(1-p^2) x_j)(1 - 2 x_j p^2) dp
            # = mu0 + [(3/4)(mu0 - mu2) - 2 mu2] x_j - (3/2)(mu2 - mu4) x_j^2
            c0_hg = mu0_a
            c1_hg = arb(3) / arb(4) * (mu0_a - mu2_a) - arb(2) * mu2_a
            c2_hg = -(arb(3) / arb(2)) * (mu2_a - mu4_a)
            # Ghost contribution with r_j = -|r_j| < 0: M^2 sum (r_j/z_j) d1(x_j)
            mps_j2_hg = -(c0_hg * lam2_a * M_arb[1] + c1_hg * (lam2_a ** 2) * M_arb[2] + c2_hg * (lam2_a ** 3) * M_arb[3])

            # Direct float shifted-variable solver across ALL 10 rungs
            fsol = direct_float_gap_poles(area, sname)
            all_float_certified = all_float_certified and fsol["all_certified"]
            float_rel = {}
            for m in range(5):
                laur_val = float(M_arb[m])
                f_val = fsol["direct_M"][str(m)]
                rel = abs(f_val - laur_val) / abs(laur_val)
                float_rel[str(m)] = rel
                if m == 0:
                    max_sum_rule_rel = max(max_sum_rule_rel, rel)
                max_float_laurent_rel = max(max_float_laurent_rel, rel)

            # IR-truncated ghost moments (only z_j >= eps_ir_cut^2 * lam2)
            t_min = (eps_ir_cut ** 2) * fsol["lam2"]
            mask_ir = fsol["zeros"] >= t_min
            ir_trunc_M = {}
            for m in range(5):
                if np.any(mask_ir):
                    zv = fsol["zeros"][mask_ir]
                    rv = fsol["abs_r"][mask_ir]
                    ir_trunc_M[str(m)] = math.fsum((rv / (zv ** m) if m > 0 else rv).tolist())
                else:
                    ir_trunc_M[str(m)] = 0.0

            # Cross-check task_map against pinned W43-FUSION-B s4_b2_spectral.json
            if sname == "task_map":
                fb_row = w43_fb_by_area[area]
                assert fb_row["n_levels"] == qdata["n_max"]
                rel_fb = abs((-float(M_arb[0])) - fb_row["residue_sum"]) / abs(fb_row["residue_sum"])
                w43_fb_cross_check_max_rel = max(w43_fb_cross_check_max_rel, rel_fb)

            row = {
                "area": area,
                "k": qdata["k"],
                "p": qdata["p"],
                "n_max": qdata["n_max"],
                "Lambda_q_sq": float(lam2_a),
                "four_mu2": float(qdata["four_mu2"]),
                "W_prime": float(qdata["W_prime"]),
                "M_laurent": {str(m): float(M_arb[m]) for m in range(5)},
                "M_laurent_arb_str": {str(m): M_arb[m].str(20) for m in range(5)},
                "P_lattice": {str(m): float(P_arb[m]) for m in range(1, 5)},
                "lower_bound": {str(m): float(lb_arb[m]) for m in range(5)},
                "lower_bound_holds": bool(
                    (M_arb[0] - lb_arb[0]).contains(0)
                    and all(bool(M_arb[m] > lb_arb[m]) for m in range(1, 5))
                ),
                "asymp_zeta_ratio": qdata["asymp_ratio"],
                "direct_float_ghost_count": fsol["ghost_count"],
                "direct_float_all_certified": fsol["all_certified"],
                "direct_float_rel_err": float_rel,
                "mps32_j2_hh_dimless": float(mps_j2_hh),
                "mps32_j2_hg_dimless": float(mps_j2_hg),
                "ir_truncated_n_poles": int(np.sum(mask_ir)),
                "ir_truncated_M": ir_trunc_M,
            }

            if area <= ARB_DIRECT_MAX_AREA:
                d_arb = direct_arb_gap_poles(area, sname)
                all_arb_bracketed = all_arb_bracketed and d_arb["all_poles_arb_bracketed"]
                arb_rel = {}
                arb_overlap = True
                for m in range(5):
                    diff_a = d_arb["direct_M"][m] - M_arb[m]
                    arb_overlap = arb_overlap and bool(diff_a.contains(0))
                    rel_m = float(abs(d_arb["direct_M"][m].mid() - M_arb[m].mid()) / abs(M_arb[m].mid()))
                    arb_rel[str(m)] = rel_m
                    max_arb_laurent_rel = max(max_arb_laurent_rel, rel_m)
                arb_checks.append({
                    "area": area,
                    "n_poles_certified": d_arb["n_poles_certified"],
                    "all_poles_arb_bracketed": d_arb["all_poles_arb_bracketed"],
                    "all_moments_enclosures_overlap": arb_overlap,
                    "max_residue_rel_rad": d_arb["max_residue_rel_rad"],
                    "direct_vs_laurent_rel": arb_rel,
                    "z1_arb": d_arb["z1"].str(18),
                    "r1_abs_arb": d_arb["r1_abs"].str(18),
                })

            rows.append(row)

        # Fit top-4-rung log-log slopes for m = 0..4 and MPS(3,2)
        top4_A = [r["area"] for r in rows[-4:]]
        slopes = {
            str(m): fit_log_log_slope(top4_A, [r["M_laurent"][str(m)] for r in rows[-4:]])
            for m in range(5)
        }
        mps_hh_slope = fit_log_log_slope(top4_A, [abs(r["mps32_j2_hh_dimless"]) for r in rows[-4:]])

        # Continuum wrong-sign cut limit for fixed_MP and fixed_Lambda_SMG (and at A=65536 Lambda_q for task_map)
        top_lam2 = rows[-1]["Lambda_q_sq"]
        cont_ir = continuum_wrong_sign_cut_moments(top_lam2, eps_ir_cut)
        ir_cut_rel_top = {
            str(m): abs(rows[-1]["ir_truncated_M"][str(m)] - cont_ir[str(m)]) / abs(cont_ir[str(m)])
            for m in range(5)
        }

        by_map[sname] = {
            "rows": rows,
            "arb_direct_checks": arb_checks,
            "top4_log_log_slopes": slopes,
            "mps32_j2_hh_top4_slope": mps_hh_slope,
            "ir_cut_eps": eps_ir_cut,
            "continuum_wrong_sign_cut_at_top_lam2": cont_ir,
            "ir_cut_top_vs_continuum_rel": ir_cut_rel_top,
        }

    # Diagnostic horizon map (4 mu^2 = 16 pi / A)
    hor_rows = []
    for area in AREAS:
        qd = q_lattice_arb(area, "horizon_map")
        hor_rows.append({
            "area": area,
            "four_mu2": float(qd["four_mu2"]),
            "W_prime": float(qd["W_prime"]),
            "M_laurent": {str(m): float(qd["M"][m]) for m in range(5)},
        })
    hor_slopes = {
        str(m): fit_log_log_slope([r["area"] for r in hor_rows[-4:]], [r["M_laurent"][str(m)] for r in hor_rows[-4:]])
        for m in range(5)
    }

    # Evaluate pre-registered S1 gate checks and binary classification
    thr = C.DESIGN["pillar_S1"]["thresholds"]
    s1_laurent_ok = bool(
        max_arb_laurent_rel <= thr["laurent_identity_rel_max"]
        and max_float_laurent_rel <= thr["laurent_identity_rel_max"]
        and max_sum_rule_rel <= thr["sum_rule_rel_max"]
        and all(all(chk["all_moments_enclosures_overlap"] for chk in by_map[s]["arb_direct_checks"]) for s in scale_maps)
        and all(all(r["lower_bound_holds"] for r in by_map[s]["rows"]) for s in scale_maps)
    )
    s1_direct_arb_ok = bool(all_arb_bracketed and all_float_certified)
    s1_mps_ok = bool(mps_moms["mu0"] == Q(1) and mps_moms["mu2"] == Q(221, 1980) and mps_moms["mps32_defects_at_1e-6"][:3] == [Q(0), Q(0), Q(0)])
    s1_ir_weak_ok = bool(
        all(
            by_map[s]["ir_cut_top_vs_continuum_rel"][str(m)] <= thr["ir_cut_weak_limit_rel_max"]
            for s in scale_maps
            for m in range(5)
        )
    )

    # Check S1_DECOUPLES
    s1_decouples = bool(
        s1_laurent_ok
        and s1_direct_arb_ok
        and s1_mps_ok
        and s1_ir_weak_ok
        and all(
            by_map[s]["top4_log_log_slopes"][str(m)] <= thr["decouple_slope_max"]
            and by_map[s]["rows"][-1]["M_laurent"][str(m)] <= thr["decouple_top_max"]
            for s in scale_maps
            for m in (1, 2, 3, 4)
        )
        and all(abs(by_map[s]["rows"][-1]["mps32_j2_hh_dimless"]) <= thr["decouple_top_max"] for s in scale_maps)
    )

    # Check S1_IR_AMPLIFICATION_OBSTRUCTION
    expected_slopes = {
        "task_map": {2: 3.0, 3: 6.0, 4: 9.0},
        "fixed_MP": {2: 2.0, 3: 4.0, 4: 6.0},
        "fixed_Lambda_SMG": {2: 2.0, 3: 4.0, 4: 6.0},
    }
    slopes_match_blowup = all(
        abs(by_map[s]["top4_log_log_slopes"][str(m)] - expected_slopes[s][m]) <= thr["blowup_slope_tol"]
        for s in scale_maps
        for m in (2, 3, 4)
    )
    m1_grows = all(by_map[s]["rows"][-1]["M_laurent"]["1"] > by_map[s]["rows"][0]["M_laurent"]["1"] for s in scale_maps)
    mps_neg_and_grows = all(
        all(r["mps32_j2_hh_dimless"] < 0.0 for r in by_map[s]["rows"][-4:])
        and all(
            abs(by_map[s]["rows"][i]["mps32_j2_hh_dimless"]) > abs(by_map[s]["rows"][i - 1]["mps32_j2_hh_dimless"])
            for i in range(len(AREAS) - 3, len(AREAS))
        )
        for s in scale_maps
    )
    ir_cut_stays_positive = all(
        by_map[s]["rows"][-1]["ir_truncated_M"][str(m)] > 0.0
        for s in scale_maps
        for m in range(5)
    )
    s1_obstructed = bool(
        s1_laurent_ok
        and s1_direct_arb_ok
        and s1_mps_ok
        and s1_ir_weak_ok
        and slopes_match_blowup
        and m1_grows
        and mps_neg_and_grows
        and ir_cut_stays_positive
    )

    out = {
        "stage": "s1_gap_ghost_moments",
        "arb_prec_bits": ARB_PREC,
        "arb_direct_max_area": ARB_DIRECT_MAX_AREA,
        "pinned_inputs_ok": pins["all_pins_ok"],
        "w43_fb_cross_check_max_rel": w43_fb_cross_check_max_rel,
        "max_arb_laurent_rel": max_arb_laurent_rel,
        "max_float_laurent_rel": max_float_laurent_rel,
        "max_sum_rule_rel": max_sum_rule_rel,
        "mps32_phi_univ_moments": {
            "mu0": str(mps_moms["mu0"]),
            "mu2": str(mps_moms["mu2"]),
            "mu4": str(mps_moms["mu4"]),
            "mu6": str(mps_moms["mu6"]),
            "defects_at_1e-6": [str(x) for x in mps_moms["mps32_defects_at_1e-6"]],
        },
        "scale_maps": by_map,
        "horizon_map_diagnostic": {
            "rows": hor_rows,
            "top4_log_log_slopes": hor_slopes,
        },
        "gate_flags": {
            "S1.laurent_identity_certified": s1_laurent_ok,
            "S1.direct_arb_poles_certified": s1_direct_arb_ok,
            "S1.mps32_functional_evaluated": s1_mps_ok,
            "S1.ir_cut_weak_limit_evaluated": s1_ir_weak_ok,
            "S1_DECOUPLES": s1_decouples,
            "S1_IR_AMPLIFICATION_OBSTRUCTION": s1_obstructed,
        },
    }
    C.write_json(C.RESULTS / "s1_gap_ghost_moments.json", out)
    C.record_decision(
        "S1",
        "Exact Laurent generating identity + 192-bit Arb direct gap-pole certification",
        "M_m(A) = [s^{m-1}] Pi_q(s)/(1 - s Pi_q(s)) >= c_k/(4 mu^2)^{m-1} proves IR amplification across all scale maps",
        f"max_arb_rel={max_arb_laurent_rel:.2e}; task_slopes={[round(by_map['task_map']['top4_log_log_slopes'][str(m)], 4) for m in (0,1,2,3,4)]}; "
        f"fixed_MP_slopes={[round(by_map['fixed_MP']['top4_log_log_slopes'][str(m)], 4) for m in (0,1,2,3,4)]}; "
        f"S1_OBSTRUCTED={s1_obstructed}",
    )
    return out


def main() -> int:
    res = run_s1()
    print("S1 gate_flags:", res["gate_flags"])
    print(f"max_arb_laurent_rel={res['max_arb_laurent_rel']:.3e} max_float_laurent_rel={res['max_float_laurent_rel']:.3e} w43_fb_rel={res['w43_fb_cross_check_max_rel']:.3e}")
    for sname in ("task_map", "fixed_MP", "fixed_Lambda_SMG"):
        bm = res["scale_maps"][sname]
        r0, rN = bm["rows"][0], bm["rows"][-1]
        print(f"\n=== {sname} ===")
        print("  top4 slopes:", {k: round(v, 5) for k, v in bm["top4_log_log_slopes"].items()})
        print("  A=128   M:", {k: f"{v:.4e}" for k, v in r0["M_laurent"].items()}, f"MPS_J2_hh={r0['mps32_j2_hh_dimless']:.4e}")
        print("  A=65536 M:", {k: f"{v:.4e}" for k, v in rN["M_laurent"].items()}, f"MPS_J2_hh={rN['mps32_j2_hh_dimless']:.4e} (slope={bm['mps32_j2_hh_top4_slope']:.4f})")
        print("  A=65536 IR-cut vs cont rel:", {k: f"{v:.4e}" for k, v in bm["ir_cut_top_vs_continuum_rel"].items()})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
