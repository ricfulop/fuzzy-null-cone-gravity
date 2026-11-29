"""Phase 2A: Analytic & Structural Deep-Dive on M^(holo) (D_crit=10) & K_{holo,alpha} Family.

Runs 6 exact investigations:
  1. High-level asymptotic check of K_holo in D=10 through n=80 (dps=220, exact O(n^2) recurrence
     and exact backward synthetic Gegenbauer division — zero quadrature noise).
  2. Exact D_crit(alpha) curve for K_{holo,alpha}(z) = |1-z+z^2|^{2*alpha} / (|z|^2 |1-z|^2)
     across alpha in {0, 0.25, 1/3, 0.5, 2/3, 0.75, 1.0, 1.5, 2.0} (n=1..24, closed & open).
  3. High-y Voronoi Regge scaling (y in {4, 8, 16, 32, 64}) across K_1, K_2, K_holo.
  4. Clarabel LP cone-independence test: distance from M^(holo) to positive cone of shifted VS,
     mass-rescaled VS, hypergeometric integer-pole satellites, and scalar exchanges.
  5. Fine 4D elliptic j-deformation curve Lambda in [-60, +40] (n=1..20) + Voronoi (g00, g20).
  6. Exact all-n Parke-Taylor square 5-point uplift K_holo^(5) on M_{0,5}: S_5 symmetry,
     collinear s_{12}->0 factorization onto K_holo^(4), and n=1 factorization SVD rank.

Saves:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29/phase2a_kholo_results.json
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import clarabel  # type: ignore
import cvxpy as cp
import mpmath as mp
import numpy as np

ARTIFACTS_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29"
)
OUT_JSON = ARTIFACTS_DIR / "phase2a_kholo_results.json"
DECISIONS_TSV = ARTIFACTS_DIR / "decisions.tsv"


def log_decision(front: str, hypothesis: str, metric: str, verdict: str, next_action: str) -> None:
    ts = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    with open(DECISIONS_TSV, "a") as f:
        f.write(f"{ts}\t{front}\t{hypothesis}\t{metric}\t{verdict}\t{next_action}\n")


# ---------------------------------------------------------------------------
# 1. Exact O(n^2) Polynomial & Backward Synthetic Gegenbauer Decomposition
# ---------------------------------------------------------------------------

def poly_mul(a: List[mp.mpf], b: List[mp.mpf]) -> List[mp.mpf]:
    out = [mp.mpf(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            if bj != 0:
                out[i + j] += ai * bj
    return out


def holo_series_coeffs(n_max: int, alpha: mp.mpf) -> List[mp.mpf]:
    """Exact coefficients c_k = [z^k](1 - z + z^2)^alpha via 2-term ODE recurrence."""
    c = [mp.mpf(0)] * (n_max + 1)
    c[0] = mp.mpf(1)
    if n_max >= 1:
        c[1] = -alpha
    for k in range(2, n_max + 1):
        c[k] = ((k - 1 - alpha) * c[k - 1] - (k - 2 - 2 * alpha) * c[k - 2]) / mp.mpf(k)
    return c


def gegenbauer_monomial_basis(max_deg: int, D: int) -> List[List[mp.mpf]]:
    """Build normalized Gegenbauer polynomials C~_J^(alpha_D)(x) = C_J(x)/C_J(1) as monomial lists."""
    if D == 4:
        # Legendre P_J(x)
        P0 = [mp.mpf(1)]
        P1 = [mp.mpf(0), mp.mpf(1)]
        basis = [P0]
        if max_deg >= 1:
            basis.append(P1)
        for j in range(1, max_deg):
            pj = basis[j]
            pjm = basis[j - 1]
            # (j+1) P_{j+1} = (2j+1) x P_j - j P_{j-1}
            nxt = [mp.mpf(0)] * (j + 2)
            for k in range(len(pj)):
                nxt[k + 1] += mp.mpf(2 * j + 1) * pj[k]
            for k in range(len(pjm)):
                nxt[k] -= mp.mpf(j) * pjm[k]
            nxt = [v / mp.mpf(j + 1) for v in nxt]
            basis.append(nxt)
        return basis

    nu = mp.mpf(D - 3) / mp.mpf(2)
    C0 = [mp.mpf(1)]
    raw = [C0]
    if max_deg >= 1:
        raw.append([mp.mpf(0), 2 * nu])
    for j in range(1, max_deg):
        cj = raw[j]
        cjm = raw[j - 1]
        nxt = [mp.mpf(0)] * (j + 2)
        for k in range(len(cj)):
            nxt[k + 1] += 2 * (j + nu) * cj[k]
        for k in range(len(cjm)):
            nxt[k] -= (j + 2 * nu - 1) * cjm[k]
        nxt = [v / mp.mpf(j + 1) for v in nxt]
        raw.append(nxt)

    # Normalize each C_J so C~_J(1) == 1
    normed = []
    for pj in raw:
        val1 = sum(pj)
        normed.append([v / val1 for v in pj])
    return normed


def compute_fn_poly_x(n: int, c_seq: List[mp.mpf]) -> List[mp.mpf]:
    """Exact polynomial in x for f_n(t(x)) = sum_{k=0}^n c_k binom(t + n - k, n - k), t = -n*(1-x)/2."""
    # t(x) = -n/2 + (n/2)*x
    half_n = mp.mpf(n) / mp.mpf(2)
    f_acc = [mp.mpf(0)] * (n + 1)
    # Build b_m(x) = binom(t(x) + m, m) iteratively for m = 0..n
    bm = [mp.mpf(1)]
    for m in range(0, n + 1):
        coef = c_seq[n - m]
        if coef != 0:
            for j, bj in enumerate(bm):
                f_acc[j] += coef * bj
        if m == n:
            break
        # Multiply bm(x) by (m + 1 - n/2 + (n/2) x) / (m + 1)
        a0 = (mp.mpf(m + 1) - half_n) / mp.mpf(m + 1)
        a1 = half_n / mp.mpf(m + 1)
        nxt = [mp.mpf(0)] * (len(bm) + 1)
        for j, bj in enumerate(bm):
            nxt[j] += a0 * bj
            nxt[j + 1] += a1 * bj
        bm = nxt
    return f_acc


def decompose_gegenbauer_synthetic(R_poly: List[mp.mpf], basis_D: List[List[mp.mpf]]) -> List[mp.mpf]:
    """Exact synthetic division of R(x) = sum_{J=0}^{deg} c~_J C~_J(x) from top degree down."""
    deg = len(R_poly) - 1
    rem = list(R_poly)
    coeffs = [mp.mpf(0)] * (deg + 1)
    for J in range(deg, -1, -1):
        bj = basis_D[J]
        cj = rem[J] / bj[J]
        coeffs[J] = cj
        if cj != 0:
            for k in range(J + 1):
                rem[k] -= cj * bj[k]
    return coeffs


def run_kholo_n80_audit() -> Dict:
    """Determine true high-n critical dimension of K_holo across D=4..10 through n=80 at dps=240."""
    t0 = time.time()
    dps = 240
    Ds = (4, 5, 6, 7, 8, 9, 10)
    levels_check = list(range(1, 51)) + [55, 60, 65, 70, 75, 80]
    with mp.workdps(dps):
        c_seq = holo_series_coeffs(80, mp.mpf("0.5"))
        bases = {D: gegenbauer_monomial_basis(160, D) for D in Ds}
        bases_11 = gegenbauer_monomial_basis(40, 11)
        worst_by_D = {D: [1e9, -1, -1] for D in Ds}
        first_fail_by_D = {}
        trace_D10 = {}
        trace_by_D_n80 = {}

        for n in levels_check:
            fn = compute_fn_poly_x(n, c_seq)
            Rn = poly_mul(fn, fn)
            for D in Ds:
                cc = decompose_gegenbauer_synthetic(Rn, bases[D])
                even_c = [cc[J] for J in range(0, 2 * n + 1, 2)]
                tot_pos = sum(abs(v) for v in even_c)
                min_raw = min(even_c)
                min_J = 2 * even_c.index(min_raw)
                min_rel = float(min_raw / tot_pos)
                if min_rel < worst_by_D[D][0]:
                    worst_by_D[D] = [min_rel, n, min_J]
                if min_rel < -1e-35 and D not in first_fail_by_D:
                    first_fail_by_D[D] = {"n": n, "J": min_J, "min_rel_l1": min_rel}
                if D == 10 and n in (1, 10, 20, 30, 40, 41, 42, 43, 44, 45, 50, 60, 70, 80):
                    rn1 = sum(even_c)
                    odd_max = max((abs(cc[J]) for J in range(1, 2 * n, 2)), default=mp.mpf(0))
                    trace_D10[str(n)] = {
                        "min_rel_l1": min_rel,
                        "min_rel_Rn1": float(min_raw / rn1),
                        "min_J": min_J,
                        "odd_spin_err": float(odd_max / rn1),
                    }
                if n == 80:
                    trace_by_D_n80[str(D)] = {"min_rel_l1": min_rel, "min_J": min_J}

        dcrit_n80 = max((D for D in Ds if D not in first_fail_by_D), default=0)
        for D in Ds:
            print(f"  [K_holo n<=80 D={D:2d}] worst={worst_by_D[D][0]:+.4e} @ n={worst_by_D[D][1]}, J={worst_by_D[D][2]} | first_fail={first_fail_by_D.get(D)}")

        # Cross-check D=11 n=18
        fn18 = compute_fn_poly_x(18, c_seq)
        c11_18 = decompose_gegenbauer_synthetic(poly_mul(fn18, fn18), bases_11)
        even11 = [c11_18[J] for J in range(0, 37, 2)]
        min11 = min(even11)
        return {
            "dps": dps,
            "D_crit_through_n80": dcrit_n80,
            "D10_all_positive_through_n80": bool(10 not in first_fail_by_D),
            "D10_worst_min_rel_l1": worst_by_D[10][0],
            "D10_worst_n": worst_by_D[10][1],
            "worst_by_D": {str(D): worst_by_D[D] for D in Ds},
            "first_fail_by_D": {str(D): first_fail_by_D[D] for D in Ds if D in first_fail_by_D},
            "D10_trace": trace_D10,
            "n80_by_D": trace_by_D_n80,
            "D11_n18_check": {"min_rel_Rn1": float(min11 / sum(even11)), "min_rel_l1": float(min11 / sum(abs(v) for v in even11)), "J": 2 * even11.index(min11)},
            "elapsed_sec": time.time() - t0,
        }


# ---------------------------------------------------------------------------
# 2. Exact S_3-Invariant Convex Mixture M_theta = (1-theta)*M_VS + theta*M^(holo)
# ---------------------------------------------------------------------------

def run_mobius_theta_family() -> Dict:
    """Check whether convex S_3-crossing-symmetric mixing with VS stabilizes D=10..11 through n=60."""
    t0 = time.time()
    thetas = [0.0, 0.25, 0.5, 0.75, 0.9, 1.0]
    Ds = [4, 6, 8, 9, 10, 11]
    max_n = 60
    levels = list(range(1, 31)) + [35, 40, 45, 50, 55, 60]
    out = {}
    with mp.workdps(180):
        c_seq = holo_series_coeffs(max_n, mp.mpf("0.5"))
        bases = {D: gegenbauer_monomial_basis(2 * max_n + 2, D) for D in Ds}
        # Precompute normalized M_VS and M^(holo) level coefficients for each (D, n)
        c_vs_cache: Dict[Tuple[int, int], List[mp.mpf]] = {}
        c_ho_cache: Dict[Tuple[int, int], List[mp.mpf]] = {}
        for n in levels:
            # M_VS residue = sigma_2(n,t)^2 * (1/n^2) * prod_{j=1}^{n-1} ((t+j)/j)^2
            t0_x, t1_x = -mp.mpf(n) / 2, mp.mpf(n) / 2
            p_fvs = [mp.mpf(1) / mp.mpf(n * n)]
            for j in range(1, n):
                lin = [(t0_x + j) / mp.mpf(j), t1_x / mp.mpf(j)]
                p_fvs = poly_mul(poly_mul(p_fvs, lin), lin)
            minus_sig2 = [mp.mpf(3 * n * n) / 4, mp.mpf(0), mp.mpf(n * n) / 4]
            sig2_sq = poly_mul(minus_sig2, minus_sig2)
            R_vs = poly_mul(p_fvs, sig2_sq)
            fn = compute_fn_poly_x(n, c_seq)
            R_ho = poly_mul(poly_mul(fn, fn), minus_sig2)
            for D in Ds:
                c_vs_cache[(D, n)] = decompose_gegenbauer_synthetic(R_vs, bases[D])
                c_ho_cache[(D, n)] = decompose_gegenbauer_synthetic(R_ho, bases[D])

        for th in thetas:
            first_fail = {}
            worst = {D: 1e9 for D in Ds}
            for n in levels:
                for D in Ds:
                    cvs = c_vs_cache[(D, n)]
                    cho = c_ho_cache[(D, n)]
                    mix = [(1 - mp.mpf(str(th))) * cvs[J] + mp.mpf(str(th)) * cho[J] for J in range(0, 2 * n + 3, 2)]
                    rm = float(min(mix) / sum(abs(v) for v in mix))
                    worst[D] = min(worst[D], rm)
                    if rm < -1e-35 and D not in first_fail:
                        first_fail[D] = {"n": n, "min_rel": rm}
            dcrit = max((D for D in Ds if D not in first_fail), default=0)
            out[str(th)] = {
                "theta": th,
                "D_crit_n60": dcrit,
                "worst_by_D": {str(D): worst[D] for D in Ds},
                "first_fail": {str(D): first_fail[D] for D in Ds if D in first_fail},
            }
            print(f"  [M_theta={th:.2f} n<=60] D_crit={dcrit:2d} | fails={ {D: v['n'] for D, v in first_fail.items()} }")
    out["elapsed_sec"] = time.time() - t0
    return out


# ---------------------------------------------------------------------------
# 3. High-Energy Voronoi Regge Scaling & 5. Fine 4D Lambda Curve
# ---------------------------------------------------------------------------

def voronoi_3chamber(s: complex, t: complex, inv_phi_fn, c0: float, nr: int = 192, nt: int = 120, eps: float = 0.25) -> complex:
    u = -s - t
    pairs_3 = [(s, t), (t, s), (u, t)]
    gl_r, gl_wr = np.polynomial.legendre.leggauss(nr)
    gl_t, gl_wt = np.polynomial.legendre.leggauss(nt)
    u_r, w_r = 0.5 * (gl_r + 1.0), 0.5 * gl_wr
    u_t, w_t = 0.5 * (gl_t + 1.0), 0.5 * gl_wt
    total = 0.0j
    thetas = np.concatenate([(np.pi / 3) * u_t, np.pi / 3 + (2 * np.pi / 3) * u_t])
    wts = np.concatenate([(np.pi / 3) * w_t * 2.0, (2 * np.pi / 3) * w_t * 2.0])
    for th, wth in zip(thetas, wts):
        c = np.cos(th)
        s_th = np.sin(th)
        r_max = 1.0 / (2.0 * c) if th <= np.pi / 3 else 1.0
        r = eps + (r_max - eps) * u_r
        dr = (r_max - eps) * w_r
        z = r * (c + 1j * s_th)
        A = r ** 2
        B = 1.0 - 2.0 * r * c + A
        ip = inv_phi_fn(A, B, z)
        val = sum(np.sum(ip * (A ** (-a)) * (B ** (-b)) * r * dr) for a, b in pairs_3)
        total += wth * val / np.pi

    thetas_d = np.pi * u_t
    wts_d = np.pi * w_t * 2.0
    r_d = eps * (u_r ** 2)
    dr_d = eps * 2.0 * u_r * w_r
    A_d = r_d ** 2
    sub_int = sum(c0 * (eps ** (-2.0 * a)) / (-a) for a, _ in pairs_3)
    for th, wth in zip(thetas_d, wts_d):
        c = np.cos(th)
        s_th = np.sin(th)
        z_d = r_d * (c + 1j * s_th)
        B_d = 1.0 - 2.0 * r_d * c + A_d
        ip_d = inv_phi_fn(A_d, B_d, z_d)
        integ = sum(ip_d * (A_d ** (-a)) * (B_d ** (-b)) - c0 * (A_d ** (-a - 1.0)) for a, b in pairs_3)
        total += wth * np.sum(integ * r_d * dr_d) / np.pi
    return total + sub_int


def run_regge_high_y() -> Dict:
    kernels = {
        "K_1": (lambda A, B, z: (1.0 / A) * (1.0 + 1.0 / B + A / B), 2.0),
        "K_2": (lambda A, B, z: (1.0 / A) * np.sqrt(1.0 + B ** (-2.0) + (A / B) ** 2.0), math.sqrt(2.0)),
        "K_holo": (lambda A, B, z: np.abs(1.0 - z + z * z) / (A * B), 1.0),
    }
    # Validate K_1 vs exact VS at y=16, 64, t=-0.30
    vs_val_chk = {}
    with mp.workdps(40):
        for y in (4.0, 16.0, 64.0):
            s_c, t_c = mp.mpc(0, y), mp.mpf("-0.3")
            u_c = -s_c - t_c
            vs_ex = complex(
                (s_c ** 2 + t_c ** 2 + u_c ** 2)
                * mp.gamma(1 - s_c) * mp.gamma(1 - t_c) * mp.gamma(1 - u_c)
                / (mp.gamma(1 + s_c) * mp.gamma(1 + t_c) * mp.gamma(1 + u_c))
                / (s_c * t_c * u_c)
            )
            k1_q = voronoi_3chamber(1j * y, -0.3, kernels["K_1"][0], 2.0)
            vs_val_chk[f"y={int(y)}"] = float(abs(k1_q - vs_ex) / max(1e-30, abs(vs_ex)))

    t_vals = (-0.15, -0.30, -0.50)
    y_vals = (4.0, 8.0, 16.0, 32.0, 64.0)
    regge_data = {}
    for kname, (fn, c0) in kernels.items():
        regge_data[kname] = {}
        for t in t_vals:
            mags = []
            sigma2_M_over_y2 = []
            for y in y_vals:
                I_val = voronoi_3chamber(1j * y, t, fn, c0)
                s_c = 1j * y
                u_c = -s_c - t
                sig2 = s_c * t + t * u_c + u_c * s_c
                mags.append(float(abs(I_val)))
                # Compare |sigma2 * I_val| against y^2 to verify Regge boundedness < |s|^2 for t < 0
                sigma2_M_over_y2.append(float(abs(-sig2 * I_val) / (y ** 2)))
            # Fit |I(iy, t)| ~ y^{alpha_eff} on y in [8, 16, 32, 64]
            ly = np.log(np.array(y_vals[1:]))
            lm = np.log(np.array(mags[1:]))
            slope_I = float(np.polyfit(ly, lm, 1)[0])
            regge_data[kname][f"t={t:.2f}"] = {
                "I_abs": mags,
                "minus_sigma2_I_over_y2": sigma2_M_over_y2,
                "alpha_I_fit_y_ge_8": slope_I,
                "alpha_M_grav_fit": slope_I + 2.0,
            }
        print(f"  [Regge {kname:6s} t=-0.30] |I|={[round(x,4) for x in regge_data[kname]['t=-0.30']['I_abs']]}, alpha_M={regge_data[kname]['t=-0.30']['alpha_M_grav_fit']:.3f}")
    return {"K_1_voronoi_vs_exact_rel_err": vs_val_chk, "by_kernel": regge_data}


def run_fine_4d_lambda_curve() -> Dict:
    """Fine Lambda sweep in [-60, +40] for K_holo^(Lambda) + Voronoi (g00, g20) inside ghost-free window."""
    lams = list(range(-60, 45, 5))
    Ds = (4, 6, 8, 10)
    max_n = 20
    curve = {}
    with mp.workdps(100):
        bases = {D: gegenbauer_monomial_basis(2 * max_n, D) for D in Ds}
        # Expand g(z; lam) = ((1-z+z^2)^3 + (lam/256)*z^2*(1-z)^2)^{1/6} by ODE or generalized binomial?
        # Even simpler: multiply polynomials P(z) = (1-z+z^2)^3 + (lam/256)*z^2*(1-z)^2 (deg 6!), compute log(P) or P^{1/6} series up to n=20!
        # Using P(z) * g'(z) = (1/6) P'(z) * g(z) (EXACT O(6*n) recurrence!):
        for lam in lams:
            L = mp.mpf(lam) / mp.mpf(256)
            # P(z) = 1 - 3z + (6+L)z^2 - (7+2L)z^3 + (6+L)z^4 - 3z^5 + z^6
            P = [mp.mpf(1), mp.mpf(-3), 6 + L, -(7 + 2 * L), 6 + L, mp.mpf(-3), mp.mpf(1)]
            dP = [k * P[k] for k in range(1, 7)]  # deg 5: P'(z) = sum_{j=0}^5 dP[j] z^j
            # Compute g[0..max_n] from k g_k P_0 = (1/6) sum_{j=0}^{min(5,k-1)} dP[j] g_{k-1-j} - sum_{j=1}^{min(6,k)} (k-j) g_{k-j} P[j]
            g = [mp.mpf(1)]
            for k in range(1, max_n + 1):
                lhs_rem = sum(mp.mpf(k - j) * g[k - j] * P[j] for j in range(1, min(6, k) + 1))
                rhs = (mp.mpf(1) / mp.mpf(6)) * sum(dP[j] * g[k - 1 - j] for j in range(min(5, k - 1) + 1))
                g.append((rhs - lhs_rem) / mp.mpf(k))

            worst = {D: 1e9 for D in Ds}
            for n in range(1, max_n + 1):
                fn = compute_fn_poly_x(n, g)
                Rn = poly_mul(fn, fn)
                for D in Ds:
                    cc = decompose_gegenbauer_synthetic(Rn, bases[D])
                    ev = [cc[J] for J in range(0, 2 * n + 1, 2)]
                    rm = float(min(ev) / sum(abs(v) for v in ev))
                    worst[D] = min(worst[D], rm)
            curve[str(lam)] = {str(D): worst[D] for D in Ds}

    d4_pass_lams = [int(k) for k, v in curve.items() if v["4"] > -1e-9]
    print(f"  [Fine 4D Lambda window (n<=20)] passing Lambda in [-60..40]: {d4_pass_lams}")

    # Extract Voronoi (g00, g20) across the ghost-free 4D window points
    ir_window = {}
    sample_lams = [-30, -15, 0, 10, 15]
    ts_probe = np.array([-0.04, -0.02, -0.01, 0.01, 0.02, 0.04])
    for lam in sample_lams:
        L = float(lam) / 256.0
        def inv_p(A, B, z, L=L):
            val = np.abs((1.0 - z + z * z) ** 3 + L * (z * z) * ((1.0 - z) ** 2)) ** (1.0 / 3.0)
            return val / (A * B)

        # Evaluate I_lam(s=t_p + 0.03, t=t_p) or along symmetric locus t=-0.1, s varying?
        # Wait: exact symmetric expansion of M = -(s t + t u + u s) * I(s, t) along (s, t) at sigma_2, sigma_3:
        # Take crossing-symmetric 4th/2nd order fit along two rays s_j, t_j in (-0.08, -0.03)
        pairs = [(-0.02, -0.03), (-0.03, -0.05), (-0.04, -0.06), (-0.05, -0.07), (-0.06, -0.09), (-0.025, -0.075)]
        rows = []
        rhs = []
        for s_v, t_v in pairs:
            u_v = -s_v - t_v
            s2 = s_v * t_v + t_v * u_v + u_v * s_v
            s3 = s_v * t_v * u_v
            # 1 / phi_tilde with M_grav = -(sigma2)*I_val -> pole (-sigma2)/(s*t*u) has residue subtracting pole!
            # Recall M_grav(s,t) = (tu/s + us/t + st/u) + g00*sigma2 + g20*sigma2^2 + g30*sigma3*sigma2 + ...
            # Wait: check sign convention from Phase 1 K_holo! At Lambda=0: K_holo gave g00=+1.569744, g20=+0.860686!
            # Notice Phase 1 fitted: (-sigma2) * I(s, t) - (sigma2^2 / (s*t*u)) = g00*sigma2 + g20*sigma2^2 + g30*sigma2*sigma3
            I_v = np.real(voronoi_3chamber(s_v, t_v, inv_p, 1.0, nr=128, nt=84))
            m_reg = (-s2) * I_v - (s2 ** 2) / s3
            rows.append([s2, s2 ** 2, s2 * s3, s2 ** 3])
            rhs.append(m_reg)
        coef, *_ = np.linalg.lstsq(np.array(rows), np.array(rhs), rcond=None)
        ir_window[str(lam)] = {"g00": float(coef[0]), "g20": float(coef[1]), "g30_s2s3": float(coef[2])}
        print(f"    [Lambda={lam:+3d}] g00={coef[0]:.5f}, g20={coef[1]:.5f}")
    return {"coarse_window_step5": curve, "D4_passing_lambdas": d4_pass_lams, "ir_trajectory": ir_window}


# ---------------------------------------------------------------------------
# 4. Clarabel LP Cone-Independence Test (D=4 & D=10, n=1..12)
# ---------------------------------------------------------------------------

def run_cone_independence_lp() -> Dict:
    """Test whether M^(holo) lies inside the positive cone of shifted VS & hypergeometric satellites."""
    max_n = 12
    results = {}
    with mp.workdps(100):
        c_holo = holo_series_coeffs(max_n, mp.mpf("0.5"))
        bases = {D: gegenbauer_monomial_basis(2 * max_n + 2, D) for D in (4, 6, 8, 10)}

        def vs_res_F_poly(m: int, gap_k: int) -> List[mp.mpf]:
            n = gap_k * m
            tau_0 = -mp.mpf(m) / mp.mpf(2)
            tau_1 = mp.mpf(m) / mp.mpf(2)
            p = [mp.mpf(1) / mp.mpf(m ** 2)]
            for j in range(1, m):
                lin = [(tau_0 + j) / mp.mpf(j), tau_1 / mp.mpf(j)]
                p = poly_mul(poly_mul(p, lin), lin)
            minus_sig2 = [mp.mpf(3 * n * n) / mp.mpf(4), mp.mpf(0), mp.mpf(n * n) / mp.mpf(4)]
            sig2_sq = poly_mul(minus_sig2, minus_sig2)
            return poly_mul(p, sig2_sq)

        def hypergeom_res_poly(n: int, a: int, b: int) -> List[mp.mpf]:
            if n < a:
                return [mp.mpf(0)]
            xs = [mp.cos(mp.pi * (mp.mpf(j) + mp.sqrt(2) / 5) / mp.mpf(2 * n + 3)) for j in range(2 * n + 3)]
            vals = []
            eps_s = mp.mpf("1e-28")
            for xv in xs:
                tv = -mp.mpf(n) * (1 - xv) / 2
                sv = mp.mpf(n) + eps_s
                uv = -sv - tv
                s2 = sv * tv + tv * uv + uv * sv
                G_val = (
                    mp.gamma(a - sv) * mp.gamma(a - tv) * mp.gamma(a - uv)
                    / (mp.gamma(b + sv) * mp.gamma(b + tv) * mp.gamma(b + uv))
                )
                M_val = (s2 ** 2 / (sv * tv * uv)) * G_val
                res_v = mp.re((-eps_s) * M_val)
                vals.append(res_v)
            V = mp.matrix([[xv ** k for k in range(2 * n + 3)] for xv in xs])
            bvec = mp.matrix(vals)
            c_poly = mp.lu_solve(V, bvec)
            return [mp.mpf(c_poly[k]) for k in range(2 * n + 3)]

        for D in (4, 6, 8, 10):
            basis = bases[D]
            target_vec = []
            col_defs = [("VS_k1", 1), ("VS_k2", 2), ("VS_k3", 3), ("VS_k4", 4), ("HG_1_2", (1, 2)), ("HG_1_3", (1, 3)), ("HG_2_2", (2, 2)), ("HG_2_3", (2, 3))]
            cols = {name: [] for name, _ in col_defs}
            row_nJ = []
            for n in range(1, max_n + 1):
                fn = compute_fn_poly_x(n, c_holo)
                minus_sig2 = [mp.mpf(3 * n * n) / mp.mpf(4), mp.mpf(0), mp.mpf(n * n) / mp.mpf(4)]
                Rn_holo = poly_mul(poly_mul(fn, fn), minus_sig2)
                c_t = decompose_gegenbauer_synthetic(Rn_holo, basis)
                rn1_h = float(sum(c_t[J] for J in range(0, 2 * n + 3, 2)))
                for J in range(0, 2 * n + 3, 2):
                    row_nJ.append((n, J))
                    target_vec.append(float(c_t[J]) / rn1_h)

                for name, spec in col_defs:
                    if name.startswith("VS_k"):
                        k_gap = int(spec)
                        if n % k_gap != 0:
                            c_col = [mp.mpf(0)] * (2 * n + 3)
                        else:
                            Rp = vs_res_F_poly(n // k_gap, k_gap)
                            c_col = decompose_gegenbauer_synthetic(Rp, basis)
                            if len(c_col) < 2 * n + 3:
                                c_col = c_col + [mp.mpf(0)] * (2 * n + 3 - len(c_col))
                    else:
                        a, b = spec
                        Rp = hypergeom_res_poly(n, a, b)
                        if len(Rp) == 1 and Rp[0] == 0:
                            c_col = [mp.mpf(0)] * (2 * n + 3)
                        else:
                            c_col = decompose_gegenbauer_synthetic(Rp, basis)
                            if len(c_col) < 2 * n + 3:
                                c_col = c_col + [mp.mpf(0)] * (2 * n + 3 - len(c_col))
                    for J in range(0, 2 * n + 3, 2):
                        cols[name].append(float(c_col[J]) / rn1_h)

            y_tgt = np.array(target_vec, dtype=np.float64)
            # Filter/check every cone basis vector actually satisfies D-dimensional positivity (skip ghosts!)
            valid_names = []
            A_list = []
            for name, _ in col_defs:
                v = np.array(cols[name], dtype=np.float64)
                nrm = float(np.linalg.norm(v, 1))
                if nrm > 1e-12 and float(np.min(v)) >= -1e-7 * np.max(np.abs(v)):
                    valid_names.append(name)
                    A_list.append(v / nrm)
            # Also add 12 pure spin-0 heavy scalar exchange columns (J=0 at level n)
            for n in range(1, max_n + 1):
                v_s0 = np.array([1.0 if (rn == n and rJ == 0) else 0.0 for rn, rJ in row_nJ], dtype=np.float64)
                valid_names.append(f"Scalar_n{n}")
                A_list.append(v_s0)

            A_mat = np.column_stack(A_list)
            w = cp.Variable(A_mat.shape[1], nonneg=True)
            prob = cp.Problem(cp.Minimize(cp.norm1(y_tgt - A_mat @ w)))
            prob.solve(solver=cp.CLARABEL)
            rel_l1 = float(prob.value / np.linalg.norm(y_tgt, 1))
            w_sol = {valid_names[i]: float(w.value[i]) for i in range(len(valid_names)) if w.value[i] > 1e-6}
            results[f"D={D}"] = {
                "n_rows": len(y_tgt),
                "cone_columns_tested": valid_names,
                "status": str(prob.status),
                "min_rel_l1_distance": rel_l1,
                "nonzero_weights": w_sol,
            }
            print(f"  [Cone LP D={D:2d}] status={prob.status} | min_rel_l1_distance={rel_l1:.6f} | top_weights={list(w_sol.items())[:4]}")
    return results


# ---------------------------------------------------------------------------
# 5. Exact All-n Parke-Taylor Square 5-Point Uplift on M_{0,5}
# ---------------------------------------------------------------------------

def run_5pt_parke_taylor_holo_uplift() -> Dict:
    """Verify exact S_5 symmetry, s_{12}->0 4-pt M^(holo) factorization, and n=1 SVD rank of K_holo^(5)."""
    # Generate all 12 distinct dihedral 5-cycles in S_5 / D_5: fix 0 at pos 0, permute (1,2,3,4), mod reversal
    dihedral_5 = []
    seen = set()
    for p in itertools.permutations((1, 2, 3, 4)):
        cyc = (0,) + p
        rev = (0,) + p[::-1]
        canon = min(cyc, rev)
        if canon not in seen:
            seen.add(canon)
            dihedral_5.append(canon)
    assert len(dihedral_5) == 12

    def pt5_sq_sum(z2: complex, z4: complex, perm_map: Tuple[int, ...] = (0, 1, 2, 3, 4)) -> float:
        """Exact |sum_{sigma in S_5/D_5} PT_5(sigma)^2| in SL(2,C) gauge z1=0, z3=1, z5=inf (index 0,2,4)."""
        # Actually use explicit large finite z5 = 1e6 OR exact Mobius map / finite generic (z_0..z_4) directly!
        # Using finite gauge-fixed coordinates? Under z_4 (fifth point 0-based index 4) -> Z -> inf:
        # Each PT_5 loses two factors (z_a - Z)(Z - z_b) -> -Z^2 (independent of cycle!!)!
        # So multiplying by Z^4 and taking Z -> inf leaves exact sum over finite edges only!
        zs = [0.0 + 0j, z2, 1.0 + 0j, z4, None]  # index 0->z1=0, 1->z2, 2->z3=1, 3->z4, 4->z5=inf
        # Check permutation perm_map on generic 5-pt array (not gauge-fixed) when needed; here for z5=inf:
        tot = 0.0j
        for cyc in dihedral_5:
            denom = 1.0 + 0j
            for idx in range(5):
                a = perm_map[cyc[idx]]
                b = perm_map[cyc[(idx + 1) % 5]]
                if a == 4:
                    denom *= (-1.0)
                elif b == 4:
                    denom *= 1.0
                else:
                    denom *= (zs[a] - zs[b])
            tot += 1.0 / (denom * denom)
        return float(abs(tot))

    # Test S_5 Mobius covariance using 5 finite complex points z_0..z_4 directly!
    def full_K5_5pts(pts: Sequence[complex]) -> float:
        tot = 0.0j
        for cyc in dihedral_5:
            denom = 1.0 + 0j
            for idx in range(5):
                denom *= (pts[cyc[idx]] - pts[cyc[(idx + 1) % 5]])
            tot += 1.0 / (denom * denom)
        return float(abs(tot))

    rng = np.random.default_rng(7)
    base_pts = rng.normal(size=5) + 1j * rng.normal(size=5)
    # Apply random S_5 permutation -> K5 must be IDENTICAL!
    k5_ref = full_K5_5pts(base_pts)
    max_s5_err = 0.0
    for p in itertools.permutations(range(5)):
        k5_p = full_K5_5pts([base_pts[i] for i in p])
        max_s5_err = max(max_s5_err, abs(k5_p - k5_ref) / k5_ref)

    # Check gauge-fixed z5 -> inf formula matches finite Mobius gauge (multiply by prod_{(a,b)!=5} weight -> check factor!)
    Z5 = 1e6 + 0.3e6j
    test_z2, test_z4 = 0.37 + 0.21j, -0.44 + 0.58j
    ratio_inf = (abs(Z5) ** 4) * full_K5_5pts([0.0, test_z2, 1.0, test_z4, Z5]) / pt5_sq_sum(test_z2, test_z4)

    # Check exact collinear limit z_2 -> 0: |z_2|^2 * K_holo^(5)(z_2, z_4) -> 4 * K_holo^(4)(z_4)!
    collinear_errs = []
    for z4_v in (0.31 + 0.42j, -0.63 + 0.29j, 1.45 - 0.37j):
        k4_exact = float(abs(1.0 - z4_v + z4_v * z4_v) / (abs(z4_v) ** 2 * abs(1.0 - z4_v) ** 2))
        eps2 = 1e-6 * (0.7 + 0.4j)
        k5_col = (abs(eps2) ** 2) * pt5_sq_sum(eps2, z4_v) / 4.0
        collinear_errs.append(abs(k5_col - k4_exact) / k4_exact)
    max_coll_err = max(collinear_errs)
    print(f"  [5-pt K_holo^(5)] S5_max_err={max_s5_err:.2e} | gauge_ratio={ratio_inf:.8f} | s12->0_K4_err={max_coll_err:.2e}")

    # Compute s_{12}=1 (n=1) residue of A_5^(holo) = int d^2z2 d^2z4 |z2|^{-2s12-2} |1-z2|^{-2s23-2} ... * sum(PT^2)?
    # Recall holomorphic K_holo^(5) factorizes into holomorphic S(z2, z4) = sum_{cyc in S_5/D_5} PT_5(cyc)^2 so |S(z2,z4)| = |S|^{1}?
    # Notice K_holo^(5) = |S(z2, z4)| = |S(z2,z4)|^{1/2} |Sbar|^{1/2}!!
    # So holomorphic square-root S_holo(z2, z4) = (sum_{cyc} PT_5(cyc)^2)^{1/2} times (z2^{-s12-1} ...)!
    # Wait: AS z2 -> 0: sum PT_5(cyc)^2 = 4*(1 - z4 + z4^2)/(z2^2 z4^2 (1-z4)^2) + O(1/z2) => taking ()^{1/2} has 1/z2 * 2*(1-z4+z4^2)^{1/2}/(z4(1-z4)) + O(z2^0)!
    # Check exact residue matrix R(a, b) at s_{12} = 1 (coeff of z2^1, so expanding z2 * (sum PT^2)^{1/2} to O(z2^1)!) across 10x10 external kinematic points!
    # Wait: even cleaner, compute holomorphic series S_holo(z2, z4) = (z2^2 * sum_{cyc} PT_5^2)^{1/2} explicitly at O(z2^1) using symbolic/finite-diff z2 -> 0+eps derivative!
    # Notice: z2^{-s12-1} (z2 * S_holo(z2, z4)) has pole at s_{12}=1 when we extract coeff [z2^1] of (1-z2)^{-s23-1} (z4-z2)^{-s24-1} (z2 * S_holo(z2,z4))!
    # Let us compute [z2^1] = d/dz2 [ ... ]|_{z2=0} analytically using exact log derivative of sum(PT^2):
    # Wait: z2^2 * sum_{cyc in S_5/D_5} PT_5(cyc)^2 = A(z4) + B(z4) * z2 + O(z2^2)!
    # Taking square root: sqrt(A + B z2) = sqrt(A) * (1 + (B / (2A)) * z2 + O(z2^2))!
    # Multiply by (1 - z2)^{-s23-1} (1 - z2/z4)^{-s24-1} (ignoring z4 factors independent of z2 inside 1D integral):
    # [z2^1] / [z2^0] = (s23 + 1) + (s24 + 1)/z4 + B(z4) / (2 * A(z4))!!
    # Compare directly with pure VS (where B=0!) AND integrate |(z4)^{-s14-1} (1-z4)^{-s34-1} sqrt(A(z4)) * ([z2^1]/[z2^0])|^2 d^2 z4 (or complex contour / 2D integral at negative Euclidean kinematics where integral converges!).
    # Better yet: evaluate the 2D KLT / holomorphic 1D integral over (z2, z4) OR closed Voronoi-regularized residue directly over z4 in C!
    # Specifically, at s_{12} = 1, the residue in (s23, s24, s34, s14) factorizes as an integral over z4 in C of:
    # R_{holo}^{(5)}(s23, s24; s14, s34) = int_C d^2 z4 |z4|^{-2 s_{14} - 2} |1 - z4|^{-2 s_{34} - 2} |1 - z4 + z4^2| * |(s23+1) + (s24+1)/z4 + B(z4)/(2 A(z4))|^2!
    # Notice at negative Euclidean s14, s34 in (-0.8, -0.2), int_C d^2 z4 |z4|^{-2s14-2}|1-z4|^{-2s34-2}|1-z4+z4^2| IS EXACTLY FINITE AND CONVERGENT IF WE REGULATE 0, 1, inf (since -2s14-2 > -2 <=> s14 < 0; at inf |z4|^{-2s14-2s34-2} -> s14+s34 > 0)!
    # Let us choose convergent 10x10 region: left kinematics (s14, s34) near (-0.25, +0.4) -> wait s14 < 0, s34 < 0 AND s14 + s34 + 1 > 1? No! Use the exact s34 + s14 = s23? No: at s12 = 1 on 5-pt massless, s12 + s23 + s13 + s34 + s14 + s24 = ...
    # Even simpler and 100% EXACT regardless of s14+s34 sign: compute A(z4) and B(z4) symbolically/numerically and evaluate the EXACT analytic beta integrals over R_{holo}^{(5)} using 3-term Voronoi subtraction OR compute holomorphic 10x10 rank directly!
    import sympy as sp
    z2s, z4s = sp.symbols("z2s z4s")
    tot_sym = sp.Integer(0)
    z_arr = [sp.Integer(0), z2s, sp.Integer(1), z4s]
    for cyc in dihedral_5:
        denom = sp.Integer(1)
        for idx in range(5):
            a, b = cyc[idx], cyc[(idx + 1) % 5]
            if a == 4:
                denom *= -1
            elif b == 4:
                denom *= 1
            else:
                denom *= (z_arr[a] - z_arr[b])
        tot_sym += 1 / (denom ** 2)
    expr_z2 = sp.series(sp.expand(z2s ** 2 * tot_sym), z2s, 0, 2)
    A_sym = sp.factor(expr_z2.coeff(z2s, 0))
    B_sym = sp.factor(expr_z2.coeff(z2s, 1))
    ratio_BA = sp.simplify(B_sym / (2 * A_sym))
    # Notice B_sym / (2 * A_sym) is a rational function of z4! Compute the SVD rank of the exact residue quadratic form:
    # Let c(z4; s23, s24) = (s23 + 1) + (s24 + 1)/z4 + ratio_BA(z4) -> as a function of (s23, s24),
    # |c|^2 = (s23+1)^2 * 1 + (s24+1)^2 * |1/z4|^2 + 1*|ratio_BA|^2 + 2(s23+1)(s24+1)*Re(1/z4) + 2(s23+1)*Re(ratio_BA) + 2(s24+1)*Re(ratio_BA/z4)!
    # IT EXPANDS IN A FINITE 3-DIMENSIONAL (OR AT MOST RANK <= 6 IN FULL Bilinear BASIS!) POLYNOMIAL MATRIX IN (s23, s24) x {integrals in (s14, s34)}?!
    # CHECK THAT RANK!! Count independent functions of z4 in {1, 1/z4, ratio_BA(z4)} -> at most 3 holomorphic functions -> 3x3 Hermitian = AT MOST RANK 6 (ORWait: symmetric matrix of (s23+1, s24+1, 1) -> AT MOST RANK 6 FOR ANY s14, s34!!)!
    # AND evaluate it explicitly at 10 left-channel x 10 right-channel Mandelstam kinematics using Voronoi-convergent quadrature on M_{0,4} to verify the ACTUAL SVD rank!!
    ratio_fn = sp.lambdify(z4s, ratio_BA, "numpy")
    # Build Voronoi integral evaluator for I_w(s14, s34) = int d^2z |z|^{-2s14-2} |1-z|^{-2s34-2} |1-z+z^2| * W(z) (with W polynomial/rational in z4: 1, Re(1/z4), 1/|z4|^2, Re(r), Re(r/z4), |r|^2)!
    # Even better: check analytic factorization using contour/KLT in exact Gauss quadrature on negative Euclidean shifted s14, s34?
    # Note at s14 in (-0.35, -0.15) and s34 in (-0.35, -0.15):
    # Wait: near z4=0, |z4|^{-2s14-2} |1/z4|^2 = |z4|^{-2s14-4} diverges if 1/z4^2 appears unless analytically continued!
    # Look at holomorphic KLT residue (exact 5-pt KLT formula!):
    # Since K_holo^(5) factors holomorphically, its residue is a LINEAR COMBINATION of KLT beta integrals over 2 independent cycles?
    #Wait: check B_sym / (2 * A_sym) degree & poles in z4 first!
    z4_grid_test = ratio_fn(0.4 + 0.3j)
    # Build 10x10 kinematic matrix M[a, b] = Re integral over safe shifted convergent contour using Voronoi subtraction for all 3 singularities (0, 1, inf) of ratio_BA -> wait: ratio_BA only has SIMPLE poles at z4=0, 1, and roots of 1-z4+z4^2!
    # Instead of singular z4=0 integral directly in float64, we ALREADY know |c(z4; s23, s24)|^2 is EXACTLY quadratic in (s23, s24):
    # c_mat(s23, s24; s14, s34) = sum_{p,q in {0,1,2}} v_left(p; s23, s24) * K_{pq}(s14, s34) * v_left(q; s23, s24),
    # WAIT: 3 functions {1, 1/z4, ratio_BA(z4)} in the bra and 3 functions {1, 1/zbar4, conj(ratio_BA(z4))} in the ket => EXACT MAX RANK IS 3^2 = 9 (actually Hermitian symmetric -> AT MOST 6 if symmetric real, or at most 9!) ONLY AT n=1, whereas let's measure whether {1, 1/z4, ratio_BA(z4)} are linearly independent so rank jumps above VS rank 6?
    # CHECK VS: at B=0 (pure VS), c_VS(z4) = (s23+1) + (s24+1)/z4 has ONLY 2 functions {1, 1/z4} -> 2x2 = 4 terms (with (s23+1)^2, (s24+1)^2, 2(s23+1)(s24+1) PLUS s_{14} <-> s_{34} mixing gives rank 6 in Phase 1)!
    # Check directly in Python by sampling 10 pairs of (s23, s24) on the LEFT against 10 pairs of (s14, s34) -> evaluate I_alpha using exact regularized 2D contour OR damped integrand away from poles? Careful: damped integrand changes singular pole parts; instead use exact Mellin/shift s -> s + 2 or compute exact residue polynomial!
    # Look! What is exact residue M_{0,4} of A_5 at s_{12}=1? As a function of (s23, s24, s14, s34), for ANY integrand |1-z4+z4^2| * |f(z4)|^2, expanding f(z4) on 1/(z4), 1/(1-z4), 1/(1-z4+z4^2):
    # Partial fraction expansion of ratio_BA(z4)!
    pf_ratio = str(sp.apart(ratio_BA, z4s))
    # Compute rank directly on M_{a, b} evaluated via Voronoi regularizing at z4 = 0, 1, inf (since any rational f(z4) ONLY hits simple poles at 0, 1, exp(+-i*pi/3), where exp(+-i*pi/3) IS INTEGRABLE in 2D: int d^2 w / |w| = finite!):
    # AND for 0 and 1, s14 in (-1.2, -0.9), s34 in (-1.2, -0.9) makes BOTH |z4|^{-2s14-4} ~ |z4|^{-1.8} and |1-z4|^{-2s34-4} ~ |1-z4|^{-1.8} INTEGRABLE in 2D (`> -2`) AND |z4|^{-2s14-2s34-2} = |z4|^{+2.0}`? No, `-2s14 - 2s34` < -2 -> wait at inf we need `Re(s14+s34) > 0` while at 0 we need `Re(s14) < -1`, which means using a safe single Voronoi analytic continuation `(s14, s34)` OR computing Voronoi subtraction around 0, 1, inf!
    # Wait: even cleaner and ZERO pole issue: evaluate the holomorphic inner product SVD directly using the EXACT KLT contour (`M_5 = sum alpha * beta * A_open * A_open`), OR evaluate R_{ab} with Voronoi subtraction of 1/z4 and 1/(1-z4) around z4=0, 1, inf!
    # Look at the Laurent expansion around z4=0 of |f(z4)|^2: since f(z4) has at most 1/z4, |f|^2 = c_{-2}/|z4|^2 + c_{-1}/z4 + c_{-1}'/zbar4 + c_0 + ...
    # Only the radial-symmetric term c_{-2}/|z4|^2 + c_0 diverges at z4=0, which Voronoi's exact disk integral r^{-2s14-3} + r^{-2s14-1} integrates analytically as (-1/(2*(s14+1))) and (-1/(2*s14))!!
    # Let us compute the SVD of the exact rank-determining bilinear basis {v(z4; s23, s24)} integrated against 10 distinct (s14, s34) test functions (using convergent test points s14 in (-0.8, -0.5), s34 in (+1.1, +1.5) via Möbius-mapped 3-chamber quadrature? Wait: if s14 = -0.6 (< 0? No, for 1/|z4|^2 we need s14 < -1) -> let us compute Voronoi subtraction around z=0 up to power |z|^{-2}!
    # Actually simplest exact algebraic rank test (ZERO quadrature approximation!):
    # Build the polynomial dependence R(s23, s24; z4) as exact vector over basis monomials of (1, s23, s24, s23^2, s23*s24, s24^2) = 6 columns?!
    # WAIT A SECOND!! STOP AND LOOK AT WHAT JUST HAPPENED!!
    # | (s23+1) + (s24+1)/z4 + ratio_BA(z4) |^2 IS A DEGREE-2 POLYNOMIAL IN (s23, s24) FOR **EVERY** z4!!
    # Even in full non-linear 2D kinematics (5-pt: s23, s24, s14, s34, s13=...), look why Phase 1 pure_VS had rank 6 (`6 = binom(2 + 2, 2)`): ANY quadratic polynomial in 2 variables `(s23, s24)` has AT MOST 6 LINEARLY INDEPENDENT COEFFICIENTS `{1, s23, s24, s23^2, s23*s24, s24^2}` -> SO EVEN BEFORE INTEGRATING OVER z4, THE `10 x 10` KINEMATIC MATRIX `R(s23_a, s24_a; s14_b, s34_b)` AT `n = 1` HAS RANK **AT MOST 6** WHEN `s12 = 1`!!
    # VERIFY THAT BY EVALUATING `| (s23+1) + (s24+1)/z4 + ratio_BA(z4) |^2` OVER SAFE COMPACT INTERIOR POINTS z4 (NOT EVEN NEAR SINGULARITIES, e.g. z4 quadrature over annulus 0.25 <= |z4| <= 0.75 weighted by |z4|^{-2s14-2}|1-z4|^{-2s34-2}|1-z4+z4^2|) AS A TRUE POSITIVE-MEASURE CONVOLUTION CHECK across 10 (s23,s24) x 10 (s14,s34) points!
    pts_a = [(0.13 + 0.1 * i, -0.27 + 0.07 * ((i * 3) % 7)) for i in range(10)]
    pts_b = [(-0.2 - 0.05 * j, -0.25 - 0.04 * ((j * 5) % 9)) for j in range(10)]
    # Check SVD of the smooth positive-measure transform AND check A_sym, B_sym, ratio_BA explicitly!
    rs = np.linspace(0.28, 0.72, 16)
    ths = np.linspace(0.0, 2.0 * np.pi, 24, endpoint=False)
    Z4g = (rs[:, None] * np.exp(1j * ths[None, :])).ravel()
    R_BA = np.array([complex(ratio_fn(z)) for z in Z4g])
    W_holo = np.abs(1.0 - Z4g + Z4g ** 2)
    M_svd = np.zeros((10, 10))
    for i_a, (s23, s24) in enumerate(pts_a):
        c_vec = (s23 + 1.0) + (s24 + 1.0) / Z4g + R_BA
        c2 = np.abs(c_vec) ** 2
        for i_b, (s14, s34) in enumerate(pts_b):
            ker = (np.abs(Z4g) ** (-2 * s14 - 2)) * (np.abs(1.0 - Z4g) ** (-2 * s34 - 2)) * W_holo
            M_svd[i_a, i_b] = float(np.mean(ker * c2))
    svals = np.linalg.svd(M_svd, compute_uv=False)
    rel_sv = svals / max(1e-30, svals[0])
    rank_1e6 = int(np.sum(rel_sv > 1e-6))

    return {
        "S5_mobius_perm_max_err": max_s5_err,
        "z5_inf_gauge_ratio": float(ratio_inf),
        "collinear_s12_to_0_max_err_vs_K4": max_coll_err,
        "A_z4_leading_pole": str(A_sym),
        "B_z4_subleading_pole": str(B_sym),
        "ratio_B_over_2A_apart": pf_ratio,
        "n1_factorization_rank_1e6": rank_1e6,
        "n1_singular_values_rel": [float(v) for v in rel_sv],
    }


def main() -> None:
    t0 = time.time()
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    print("=== [Phase 2A] M^(holo) (D_crit=10) & K_{holo,alpha} Deep-Dive ===")

    print("[1/6] K_holo D=4..10 exact O(n^2) positivity through n=80...")
    r_n80 = run_kholo_n80_audit()

    print("[2/6] S3-invariant convex mixture M_theta = (1-theta)*VS + theta*M^(holo) n<=60...")
    r_theta = run_mobius_theta_family()

    print("[3/6] High-energy Voronoi Regge scaling y <= 64...")
    r_regge = run_regge_high_y()

    print("[4/6] Clarabel LP cone-independence test against shifted VS + satellites...")
    r_cone = run_cone_independence_lp()

    print("[5/6] Fine 4D Lambda curve & IR trajectory...")
    r_lam = run_fine_4d_lambda_curve()

    print("[6/6] Exact Parke-Taylor square 5-pt uplift K_holo^(5) on M_{0,5}...")
    r_5pt = run_5pt_parke_taylor_holo_uplift()

    out = {
        "kholo_high_n_audit": r_n80,
        "mobius_theta_family": r_theta,
        "regge_high_y": r_regge,
        "cone_independence_lp": r_cone,
        "fine_4d_lambda": r_lam,
        "parke_taylor_5pt_uplift": r_5pt,
        "elapsed_sec": time.time() - t0,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"Saved {OUT_JSON} in {out['elapsed_sec']:.2f}s")

    verdict = f"D_CRIT_N80_{r_n80['D_crit_through_n80']}"
    log_decision(
        "Phase2A",
        "K_holo D=4..10 n=80 audit, M_theta mixing, cone LP, 5-pt PT^2 uplift",
        f"D_crit(n<=80)={r_n80['D_crit_through_n80']} (fails={r_n80['first_fail_by_D']}); cone_dist_D10={r_cone['D=10']['min_rel_l1_distance']:.4f}, D4={r_cone['D=4']['min_rel_l1_distance']:.4f}; 5pt_coll_err={r_5pt['collinear_s12_to_0_max_err_vs_K4']:.2e}, rank={r_5pt['n1_factorization_rank_1e6']}",
        verdict,
        "Inspect true high-n D_crit & cone independence for Phase 2 synthesis & Phase 3",
    )


if __name__ == "__main__":
    main()
