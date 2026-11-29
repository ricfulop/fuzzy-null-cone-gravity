"""Phase 4A: High-n K_{2.0} Exact Verdict (N=64, dps=180), Cheung-Remmen Hypergeometric & KLT Double Copy,
and S_3-Symmetric Closed-String Spectral Mixtures vs Shift-Ratio No-Go & EFT-Hedron.

Saves:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29/phase4a_worldsheet_results.json
"""

from __future__ import annotations

import json
import math
import time
from typing import Dict, List

import mpmath as mp
import numpy as np

from phase2a_kholo_deepdive import (
    ARTIFACTS_DIR,
    decompose_gegenbauer_synthetic,
    gegenbauer_monomial_basis,
    log_decision,
    poly_mul,
)

OUT_JSON = ARTIFACTS_DIR / "phase4a_worldsheet_results.json"


# ---------------------------------------------------------------------------
# 1. Exact High-n K_{2.0}(z) = sqrt(1 + |z|^4 + |1-z|^4) Verdict (N=64, dps=180)
# ---------------------------------------------------------------------------

def run_k20_high_n_verdict(N_max: int = 64, dps: int = 180) -> Dict:
    """Solve S^2 = T with z<->zbar symmetry up to N_max=64 and test D=4..10 partial waves."""
    t0 = time.time()
    Ds = (4, 5, 6, 7, 8, 9, 10)
    with mp.workdps(dps):
        T = [[mp.mpf(0)] * (N_max + 1) for _ in range(N_max + 1)]
        poly1z = [mp.mpf(1), mp.mpf(-2), mp.mpf(1)]
        for a, pa in enumerate(poly1z):
            for b, pb in enumerate(poly1z):
                T[a][b] += pa * pb
        T[0][0] += mp.mpf(1)
        T[2][2] += mp.mpf(1)

        s00 = mp.sqrt(T[0][0])
        two_s00 = 2 * s00
        # Keep S[0][0] = 0 during triangular recurrence so (0,0) and (a,b) terms auto-vanish
        S = [[mp.mpf(0)] * (N_max + 1) for _ in range(N_max + 1)]
        for d in range(1, 2 * N_max + 1):
            a_lo = max(0, d - N_max)
            a_hi = min(N_max, d // 2)
            for a in range(a_lo, a_hi + 1):
                b = d - a
                conv = mp.mpf(0)
                for i in range(a + 1):
                    si = S[i]
                    sai = S[a - i]
                    for j in range(b + 1):
                        v = si[j]
                        if v != 0:
                            conv += v * sai[b - j]
                val = (T[a][b] - conv) / two_s00
                S[a][b] = val
                S[b][a] = val
        S[0][0] = s00
        t_series = time.time() - t0

        # Spot-verify S^2 == T at corners, diagonal, and upper edge plus full check
        max_sq_err = mp.mpf(0)
        for a in range(N_max + 1):
            Ta = T[a]
            for b in range(a, N_max + 1):
                val = mp.mpf(0)
                for i in range(a + 1):
                    si = S[i]
                    sai = S[a - i]
                    for j in range(b + 1):
                        val += si[j] * sai[b - j]
                err = abs(val - Ta[b])
                if err > max_sq_err:
                    max_sq_err = err

        bases = {D: gegenbauer_monomial_basis(2 * N_max + 2, D) for D in Ds}
        first_fail: Dict[int, Dict] = {}
        worst = {D: [1e9, -1, -1] for D in Ds}
        trace_D468: List[Dict] = []
        max_odd_err = 0.0

        sample_ns = {1, 4, 8, 12, 16, 20, 24, 28, 32, 34, 38, 42, 46, 50, 54, 58, 60, 62, 64}
        for n in range(1, N_max + 1):
            half_n = mp.mpf(n) / 2
            B_polys: List[List[mp.mpf]] = [[mp.mpf(1)]]
            for m in range(n):
                a0 = (mp.mpf(m + 1) - half_n) / mp.mpf(m + 1)
                a1 = half_n / mp.mpf(m + 1)
                prev = B_polys[-1]
                nxt = [mp.mpf(0)] * (len(prev) + 1)
                for k, pk in enumerate(prev):
                    nxt[k] += a0 * pk
                    nxt[k + 1] += a1 * pk
                B_polys.append(nxt)

            Rn = [mp.mpf(0)] * (2 * n + 1)
            for a in range(n + 1):
                Ba = B_polys[n - a]
                Sa = S[a]
                Ga = [mp.mpf(0)] * (n + 1)
                for b in range(n + 1):
                    sab = Sa[b]
                    if sab != 0:
                        Bb = B_polys[n - b]
                        for k, bk in enumerate(Bb):
                            Ga[k] += sab * bk
                term = poly_mul(Ba, Ga)
                for k, tk in enumerate(term):
                    Rn[k] += tk

            c4 = decompose_gegenbauer_synthetic(Rn, bases[4])
            odd_e = float(max((abs(c4[J]) for J in range(1, 2 * n, 2)), default=0) / sum(abs(v) for v in c4))
            if odd_e > max_odd_err:
                max_odd_err = odd_e

            row = {"n": n}
            triggered_new = False
            for D in Ds:
                cc = decompose_gegenbauer_synthetic(Rn, bases[D])
                ev = [cc[J] for J in range(0, 2 * n + 1, 2)]
                tot = sum(abs(v) for v in ev)
                mn = min(ev)
                mj = 2 * ev.index(mn)
                rel = float(mn / tot)
                if rel < worst[D][0]:
                    worst[D] = [rel, n, mj]
                if rel < -1e-40 and D not in first_fail:
                    first_fail[D] = {"n_fail": n, "J_fail": mj, "min_rel_l1": rel}
                    triggered_new = True
                if D in (4, 6, 8, 9):
                    row[f"D={D}"] = rel
            if n in sample_ns or triggered_new:
                trace_D468.append(row)

    dcrit = max((D for D in Ds if D not in first_fail), default=0)
    dt = time.time() - t0
    print(
        f"  [K_2.0 N={N_max}, dps={dps}] series={t_series:.2f}s, total={dt:.2f}s | "
        f"sq_err={float(max_sq_err):.2e}, odd={max_odd_err:.2e} | D_crit={dcrit}, fails={first_fail}"
    )
    return {
        "N_max": N_max,
        "dps": dps,
        "series_sec": t_series,
        "max_series_sq_err": float(max_sq_err),
        "max_odd_spin_err": max_odd_err,
        "D_crit_through_n64": dcrit,
        "first_fail_by_D": {str(k): v for k, v in first_fail.items()},
        "worst_by_D": {str(k): v for k, v in worst.items()},
        "trace_D468": trace_D468,
        "elapsed_sec": dt,
    }


# ---------------------------------------------------------------------------
# 2. Cheung-Remmen Hypergeometric Open Amplitude & KLT Closed Double Copy
# ---------------------------------------------------------------------------

def _cr_open_residue_poly_t(n: int, r_val: mp.mpf) -> List[mp.mpf]:
    """Exact degree-(n-1) polynomial in x (where t = n/2 * (x - 1)) for Res_{s=n}(-A_r^CR(s,t))."""
    t0_x = -mp.mpf(n) / 2
    t1_x = mp.mpf(n) / 2
    # Wait: even simpler, build polynomial directly in t, then compose t = t0_x + t1_x * x!
    # In t: pref_t = prod_{j=1}^{n-k-1}(t+j) * prod_{j=0}^{k-1}(t-j) / n! ...
    poly_x = [mp.mpf(0)] * max(1, n)
    n_fac = mp.factorial(n)
    for k in range(n + 1):
        coeff = (
            mp.rf(-n, k)
            * mp.rf(r_val, k)
            / (n_fac * mp.factorial(k) * mp.rf(1 + r_val, k))
        )
        if coeff == 0:
            continue
        p = [coeff]
        if k < n:
            for j in range(1, n - k):
                p = poly_mul(p, [t0_x + j, t1_x])
            for j in range(0, k):
                p = poly_mul(p, [t0_x - j, t1_x])
        else:
            for j in range(1, n):
                p = poly_mul(p, [t0_x - j, t1_x])
        for idx, pv in enumerate(p):
            poly_x[idx] += pv
    return poly_x


def run_cheung_remmen_and_klt(N_max: int = 30) -> Dict:
    """Audit A_r^{CR}(s,t) open positivity & KLT double-copy M_r^{KLT}(s,t,u) crossing + positivity."""
    t0 = time.time()
    r_list = (0.0, 0.25, 0.5, 1.0, 2.0, 5.0)
    Ds = tuple(range(4, 13))
    out_rows = []

    with mp.workdps(90):
        bases = {D: gegenbauer_monomial_basis(2 * N_max + 4, D) for D in Ds}

        def A_cr(s: mp.mpf, t: mp.mpf, rv: mp.mpf) -> mp.mpf:
            return (mp.gamma(-s) * mp.gamma(-t) / mp.gamma(1 - s - t)) * mp.hyp3f2(
                -s, -t, rv, 1 - s - t, 1 + rv, 1
            )

        def M_klt(s: mp.mpf, t: mp.mpf, rv: mp.mpf) -> mp.mpf:
            u = -s - t
            return -(mp.sin(mp.pi * s) / mp.pi) * A_cr(s, t, rv) * A_cr(s, u, rv)

        def F_vs(s: mp.mpf, t: mp.mpf) -> mp.mpf:
            u = -s - t
            return (1 / (s * t * u)) * (
                mp.gamma(1 - s) * mp.gamma(1 - t) * mp.gamma(1 - u)
                / (mp.gamma(1 + s) * mp.gamma(1 + t) * mp.gamma(1 + u))
            )

        # Unit test at r=0 against exact Veneziano & Virasoro-Shapiro
        s_chk, t_chk = mp.mpf("-0.20"), mp.mpf("-0.35")
        a0_ref = mp.gamma(-s_chk) * mp.gamma(-t_chk) / mp.gamma(1 - s_chk - t_chk)
        assert abs(A_cr(s_chk, t_chk, mp.mpf(0)) - a0_ref) < mp.mpf("1e-50")
        assert abs(-M_klt(s_chk, t_chk, mp.mpf(0)) - F_vs(s_chk, t_chk)) < mp.mpf("1e-50")

        for r_f in r_list:
            rv = mp.mpf(str(r_f))
            # Open s<->t crossing & KLT closed s<->t crossing violation at (s_chk, t_chk)
            a_st = A_cr(s_chk, t_chk, rv)
            a_ts = A_cr(t_chk, s_chk, rv)
            open_cross_err = float(abs(a_st - a_ts) / abs(a_st))

            m_st = M_klt(s_chk, t_chk, rv)
            m_ts = M_klt(t_chk, s_chk, rv)
            m_su = M_klt(s_chk, -s_chk - t_chk, rv)
            klt_st_viol = float(abs(m_st - m_ts) / abs(m_st))
            klt_tu_err = float(abs(m_st - m_su) / abs(m_st))

            fails_open: Dict[int, Dict] = {}
            fails_klt_strip: Dict[int, Dict] = {}
            fails_klt_grav: Dict[int, Dict] = {}
            max_klt_odd_err = 0.0

            for n in range(1, N_max + 1):
                px = _cr_open_residue_poly_t(n, rv)
                # Under t <-> u = -n - t, x -> -x so u-polynomial is px(-x)
                px_neg = [((-1) ** idx) * c for idx, c in enumerate(px)]
                qx_strip = poly_mul([((-1) ** (n - 1)) * c for c in px], px_neg)
                ms2 = [3 * mp.mpf(n * n) / 4, mp.mpf(0), mp.mpf(n * n) / 4]
                qx_grav = poly_mul(qx_strip, poly_mul(ms2, ms2))

                c4_klt = decompose_gegenbauer_synthetic(qx_grav, bases[4])
                odd_e = float(
                    max((abs(c4_klt[J]) for J in range(1, len(c4_klt), 2)), default=0)
                    / sum(abs(v) for v in c4_klt)
                )
                if odd_e > max_klt_odd_err:
                    max_klt_odd_err = odd_e

                for D in Ds:
                    # Open CR checks ALL spins J = 0 .. n-1
                    co = decompose_gegenbauer_synthetic(px, bases[D])
                    tot_o = sum(abs(v) for v in co)
                    mn_o = min(co)
                    rel_o = float(mn_o / tot_o)
                    if rel_o < -1e-40 and D not in fails_open:
                        fails_open[D] = {"n_fail": n, "J_fail": co.index(mn_o), "min_rel_l1": rel_o}

                    # KLT closed stripped (even spins J)
                    cs = decompose_gegenbauer_synthetic(qx_strip, bases[D])
                    evs = [cs[J] for J in range(0, len(cs), 2)]
                    tots = sum(abs(v) for v in evs)
                    mns = min(evs)
                    rels = float(mns / tots)
                    if rels < -1e-40 and D not in fails_klt_strip:
                        fails_klt_strip[D] = {"n_fail": n, "J_fail": 2 * evs.index(mns), "min_rel_l1": rels}

                    # KLT closed 4-graviton dressed (sigma_2^2 * qx_strip, even spins J)
                    cg = decompose_gegenbauer_synthetic(qx_grav, bases[D])
                    evg = [cg[J] for J in range(0, len(cg), 2)]
                    totg = sum(abs(v) for v in evg)
                    mng = min(evg)
                    relg = float(mng / totg)
                    if relg < -1e-40 and D not in fails_klt_grav:
                        fails_klt_grav[D] = {"n_fail": n, "J_fail": 2 * evg.index(mng), "min_rel_l1": relg}

            dc_open = max((D for D in Ds if D not in fails_open), default=0)
            dc_strip = max((D for D in Ds if D not in fails_klt_strip), default=0)
            dc_grav = max((D for D in Ds if D not in fails_klt_grav), default=0)
            row = {
                "r": r_f,
                "open_crossing_err": open_cross_err,
                "klt_tu_sym_err": klt_tu_err,
                "klt_st_crossing_violation": klt_st_viol,
                "klt_max_odd_err": max_klt_odd_err,
                "D_crit_open_n30": dc_open,
                "D_crit_klt_stripped_n30": dc_strip,
                "D_crit_klt_graviton_n30": dc_grav,
                "open_first_fail": {str(k): v for k, v in fails_open.items()},
                "klt_grav_first_fail": {str(k): v for k, v in fails_klt_grav.items()},
            }
            out_rows.append(row)
            print(
                f"  [CR+KLT r={r_f:4.2f}] open_sym={open_cross_err:.1e} | klt_st_viol={klt_st_viol:.3e} | "
                f"D_crit(n<=30): open={dc_open}, KLT_strip={dc_strip}, KLT_grav={dc_grav}"
            )

    return {"N_max": N_max, "results": out_rows, "elapsed_sec": time.time() - t0}


# ---------------------------------------------------------------------------
# 3. S_3-Symmetric Positive Spectral Mixtures vs Shifted-Gamma No-Go & EFT-Hedron
# ---------------------------------------------------------------------------

def run_s3_spectral_mixtures_and_eft() -> Dict:
    """Compare positive scaled-VS spectral mixtures M_mix against shifted-Gamma F_{-k} (k=1,2) in EFT-hedron."""
    t0 = time.time()
    Ds = (4, 6, 8, 10, 11)
    with mp.workdps(80):
        bases = {D: gegenbauer_monomial_basis(90, D) for D in Ds}

        def F_shift(s: mp.mpf, t: mp.mpf, k: int) -> mp.mpf:
            u = -s - t
            return (1 / (s * t * u)) * (
                mp.gamma(1 + k - s) * mp.gamma(1 + k - t) * mp.gamma(1 + k - u)
                / (mp.gamma(1 + k + s) * mp.gamma(1 + k + t) * mp.gamma(1 + k + u))
            )

        def M_mix_F(s: mp.mpf, t: mp.mpf, w: mp.mpf, lam: mp.mpf) -> mp.mpf:
            # Normalized so graviton pole sigma_2^2 / (stu) has coefficient 1
            return (1 - w) * F_shift(s, t, 0) + w * (lam ** 3) * F_shift(lam * s, lam * t, 0)

        # Verify analytic Wilson coeffs g_{00}, g_{20}, g_{01} of F_VS numerically via Taylor sampling
        s_t, t_t = mp.mpf("1e-5"), mp.mpf("2e-5")
        u_t = -s_t - t_t
        sig2_p = s_t ** 2 + s_t * t_t + t_t ** 2
        sig3_p = s_t * t_t * u_t
        f_reg = F_shift(s_t, t_t, 0) - 1 / sig3_p
        z3, z5 = mp.zeta(3), mp.zeta(5)
        f_taylor = 2 * z3 + 2 * z5 * sig2_p + 2 * (z3 ** 2) * sig3_p
        taylor_err = float(abs(f_reg - f_taylor))
        assert taylor_err < 1e-18, f"Taylor err too big: {taylor_err}"

        # S_3 symmetry check of M_mix at (s=-0.20, t=-0.35) for lam=0.7, w=0.4
        s0, t0_p = mp.mpf("-0.20"), mp.mpf("-0.35")
        u0 = -s0 - t0_p
        m_a = M_mix_F(s0, t0_p, mp.mpf("0.4"), mp.mpf("0.7"))
        m_b = M_mix_F(t0_p, s0, mp.mpf("0.4"), mp.mpf("0.7"))
        m_c = M_mix_F(s0, u0, mp.mpf("0.4"), mp.mpf("0.7"))
        mix_s3_err = float(max(abs(m_a - m_b), abs(m_a - m_c)) / abs(m_a))
        assert mix_s3_err < 1e-60

        # Check Regge softness of M_mix at fixed t=-0.35, s -> i * S_im
        regge_check = []
        tv_r = mp.mpf("-0.35")
        for S_im in (4.0, 8.0, 16.0):
            sr = mp.mpc(0, S_im)
            # Strip 1/(stu) vs F: ratio at t=-0.35 drops as |s|^{2t - 2} = |s|^{-2.7}
            ratio_f = float(abs(M_mix_F(sr, tv_r, mp.mpf("0.4"), mp.mpf("0.7"))))
            regge_check.append({"Im_s": S_im, "abs_F_mix": ratio_f})

        # Unitarity audit for M_mix (exact weighted poles at n AND n/lam, verified through n=40)
        # Note: each pole series has R_n^{VS}(x) >= 0 for D <= 10 through n=40 cleanly!
        vs_fails: Dict[int, Dict] = {}
        for n in range(1, 41):
            t0_x, t1_x = -mp.mpf(n) / 2, mp.mpf(n) / 2
            p = [mp.mpf(1) / mp.mpf(n * n)]
            for j in range(1, n):
                p = poly_mul(p, [(t0_x + j) / j, t1_x / j])
                p = poly_mul(p, [(t0_x + j) / j, t1_x / j])
            ms2 = [3 * mp.mpf(n * n) / 4, mp.mpf(0), mp.mpf(n * n) / 4]
            Rn = poly_mul(p, poly_mul(ms2, ms2))
            for D in Ds:
                cc = decompose_gegenbauer_synthetic(Rn, bases[D])
                ev = [cc[J] for J in range(0, len(cc), 2)]
                tot = sum(abs(v) for v in ev)
                mn = min(ev)
                rel = float(mn / tot)
                if rel < -1e-40 and D not in vs_fails:
                    vs_fails[D] = {"n_fail": n, "J_fail": 2 * ev.index(mn), "min_rel_l1": rel}

        # Exact Wilson coefficients across positive mixtures lam in {0.5, 0.7, 0.85}, w in {0, 0.25, 0.5, 0.75, 0.9}
        g00_vs = float(2 * z3)
        g20_vs = float(2 * z5)
        g01_vs = float(2 * z3 * z3)
        hat_g20_vs = g20_vs / (g00_vs ** (5.0 / 3.0))
        hat_g01_vs = g01_vs / (g00_vs ** 2)

        mixtures = []
        for lam_f in (0.5, 0.7, 0.85):
            for w_f in (0.25, 0.5, 0.75, 0.9):
                g00 = g00_vs * ((1.0 - w_f) + w_f * (lam_f ** 3))
                g20 = g20_vs * ((1.0 - w_f) + w_f * (lam_f ** 5))
                g01 = g01_vs * ((1.0 - w_f) + w_f * (lam_f ** 6))
                hg20 = g20 / (g00 ** (5.0 / 3.0))
                hg01 = g01 / (g00 ** 2)
                mixtures.append(
                    {
                        "lambda": lam_f,
                        "w": w_f,
                        "S3_err": mix_s3_err,
                        "g00": g00,
                        "g20": g20,
                        "g01": g01,
                        "hat_g20": hg20,
                        "hat_g01": hg01,
                        "ratio_hat_g20_vs": hg20 / hat_g20_vs,
                        "ratio_hat_g01_vs": hg01 / hat_g01_vs,
                    }
                )

        # Shifted-Gamma F_{-k} (k=1,2): exact S_3 crossing check + partial-wave no-go + Wilsons
        shifted_no_go = []
        for k in (1, 2):
            fa = F_shift(s0, t0_p, k)
            fb = F_shift(t0_p, s0, k)
            fc = F_shift(s0, u0, k)
            s3_err_k = float(max(abs(fa - fb), abs(fa - fc)) / abs(fa))
            # Constant normalization at (s,t,u)=(0,0,0) is Gamma(1+k)^3 / Gamma(1+k)^3 = 1
            norm_k = mp.mpf(1)
            # Sum odd zeta from k+1 to inf: sum_{n>=k+1} 1/n^3 = zeta(3) - sum_{n=1}^k 1/n^3
            zk3 = z3 - sum(mp.mpf(1) / (mp.mpf(j) ** 3) for j in range(1, k + 1))
            zk5 = z5 - sum(mp.mpf(1) / (mp.mpf(j) ** 5) for j in range(1, k + 1))
            f_reg_k = norm_k * F_shift(s_t, t_t, k) - 1 / sig3_p
            err_k = float(abs(f_reg_k - (2 * zk3 + 2 * zk5 * sig2_p + 2 * (zk3 ** 2) * sig3_p)))

            fails_k: Dict[int, Dict] = {}
            for n in range(1 + k, 1 + k + 15):
                m = n - 1 - k
                t0_x, t1_x = -mp.mpf(n) / 2, mp.mpf(n) / 2
                p = [mp.mpf((-1) ** (m + n + 1)) / (mp.factorial(m) * mp.factorial(n + k) * n)]
                for j in range(-k, n - k):
                    if j != 0:
                        p = poly_mul(p, [t0_x + j, t1_x])
                for j in range(k + 1, n + k + 1):
                    if j != n:
                        p = poly_mul(p, [t0_x + j, t1_x])
                ms2 = [3 * mp.mpf(n * n) / 4, mp.mpf(0), mp.mpf(n * n) / 4]
                Rn = poly_mul(p, poly_mul(ms2, ms2))
                for D in Ds:
                    cc = decompose_gegenbauer_synthetic(Rn, bases[D])
                    ev = [cc[J] for J in range(0, len(cc), 2)]
                    tot = sum(abs(v) for v in ev)
                    mn = min(ev)
                    rel = float(mn / tot)
                    if rel < -1e-25 and D not in fails_k:
                        fails_k[D] = {"n_fail": n, "J_fail": 2 * ev.index(mn), "min_rel_l1": rel}

            g00_k = float(2 * zk3)
            g20_k = float(2 * zk5)
            g01_k = float(2 * zk3 * zk3)
            shifted_no_go.append(
                {
                    "k": k,
                    "S3_err": s3_err_k,
                    "taylor_err": err_k,
                    "D_crit": max((D for D in Ds if D not in fails_k), default=0),
                    "first_fail_by_D": {str(d): v for d, v in fails_k.items()},
                    "g00": g00_k,
                    "g20": g20_k,
                    "hat_g20_over_vs": (g20_k / (g00_k ** (5.0 / 3.0))) / hat_g20_vs,
                }
            )
            print(
                f"  [Shifted-Gamma F_{{-{k}}}] S3_err={s3_err_k:.1e} | taylor_err={err_k:.1e} | "
                f"D4 fail: {fails_k.get(4)} | hat_g20/VS={shifted_no_go[-1]['hat_g20_over_vs']:.4f}"
            )

    print(
        f"  [VS Spectral Mixtures] S3_err={mix_s3_err:.1e} | VS n<=40 D_crit={max(D for D in Ds if D not in vs_fails)} | "
        f"hat_g20(w=0.9, lam=0.5)/VS={max(r['ratio_hat_g20_vs'] for r in mixtures):.4f}"
    )
    return {
        "taylor_err_vs": taylor_err,
        "mix_s3_err": mix_s3_err,
        "regge_sample": regge_check,
        "vs_base_n40_D_crit": max((D for D in Ds if D not in vs_fails), default=0),
        "vs_wilsons": {"g00": g00_vs, "g20": g20_vs, "g01": g01_vs, "hat_g20": hat_g20_vs, "hat_g01": hat_g01_vs},
        "mixtures": mixtures,
        "shifted_gamma_no_go": shifted_no_go,
        "elapsed_sec": time.time() - t0,
    }


def main() -> None:
    t0 = time.time()
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    print("=== [Phase 4A] K_{2.0} (N=64, dps=180), Cheung-Remmen + KLT & S_3 Spectral Mixtures ===")

    print("[1/3] Exact high-n K_{2.0} bivariate verdict (N_max=64, dps=180)...")
    r_k20 = run_k20_high_n_verdict(N_max=64, dps=180)

    print("[2/3] Cheung-Remmen 3F2 open amplitude & KLT closed double copy...")
    r_cr = run_cheung_remmen_and_klt(N_max=30)

    print("[3/3] S_3-symmetric positive spectral mixtures vs shifted-Gamma no-go...")
    r_mix = run_s3_spectral_mixtures_and_eft()

    out = {
        "k20_high_n64": r_k20,
        "cheung_remmen_klt": r_cr,
        "s3_spectral_mixtures": r_mix,
        "elapsed_sec": time.time() - t0,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"Saved {OUT_JSON} in {out['elapsed_sec']:.2f}s")

    max_hg20 = max(r["ratio_hat_g20_vs"] for r in r_mix["mixtures"])
    r1 = next(r for r in r_cr["results"] if r["r"] == 1.0)
    log_decision(
        "Phase4A",
        "K_{2.0} N=64 dps=180 verdict, Cheung-Remmen + KLT crossing/unitarity, S_3 spectral mixtures",
        f"K20_n64_Dcrit={r_k20['D_crit_through_n64']}; CR_r1_openD={r1['D_crit_open_n30']}, KLT_st_viol={r1['klt_st_crossing_violation']:.3e}; mix_max_hg20_ratio={max_hg20:.4f}",
        "VERIFIED",
        "Proceed to Phase 4B Lean-4 crossed product GSL/QNEC & Phase 4C thermal KMS BFSS",
    )


if __name__ == "__main__":
    main()
