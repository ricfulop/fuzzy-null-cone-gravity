"""Phase 5A: Universal Orbifold-Singularity Ghost Theorem (K_{2.0} N=115 dps=300, K_{3.0}, K_{rat,c})
and 6-Point Single-Graviton Factorization Obstruction + EFT-Hedron Placement.

Saves:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29/phase5a_orbifold_6pt_results.json
"""

from __future__ import annotations

import concurrent.futures
import json
import math
import os
import time
from typing import Dict, List, Sequence, Tuple

import mpmath as mp
import numpy as np

from phase2a_kholo_deepdive import (
    ARTIFACTS_DIR,
    decompose_gegenbauer_synthetic,
    gegenbauer_monomial_basis,
    log_decision,
    poly_mul,
)

OUT_JSON = ARTIFACTS_DIR / "phase5a_orbifold_6pt_results.json"
FRONT1_JSON = ARTIFACTS_DIR / "front1_worldsheet_5pt_results.json"
FRONT1B_JSON = ARTIFACTS_DIR / "front1b_smeared_sdp_results.json"


# ---------------------------------------------------------------------------
# 1. Parallel Worker for Exact Gegenbauer Positivity of Bivariate S(z, zbar)
# ---------------------------------------------------------------------------

def _eval_S_levels_chunk(args: Tuple[List[int], List[List[str]], Tuple[int, ...], int]) -> List[Dict]:
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    levels, S_strs, Ds, dps = args
    N_max = len(S_strs) - 1
    out_rows: List[Dict] = []

    with mp.workdps(dps):
        S = [[mp.mpf(s) for s in row] for row in S_strs]
        max_n_loc = max(levels)
        bases = {D: gegenbauer_monomial_basis(2 * max_n_loc + 2, D) for D in Ds}

        for n in levels:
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

            # Use z <-> zbar symmetry S[a][b] == S[b][a]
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
            sum_abs4 = sum(abs(v) for v in c4)
            odd_err = float(
                max((abs(c4[J]) for J in range(1, 2 * n, 2)), default=0)
                / max(mp.mpf("1e-300"), sum_abs4)
            )

            by_D: Dict[str, Dict] = {}
            profiles: Dict[str, List[float]] = {}
            for D in Ds:
                cc = c4 if D == 4 else decompose_gegenbauer_synthetic(Rn, bases[D])
                ev = [cc[J] for J in range(0, 2 * n + 1, 2)]
                tot = max(mp.mpf("1e-300"), sum(abs(v) for v in ev))
                mn = min(ev)
                mj = 2 * ev.index(mn)
                rel = float(mn / tot)

                j_floor = max(4, n // 2)
                mid_pairs = [(2 * idx, val) for idx, val in enumerate(ev) if 2 * idx >= j_floor]
                if mid_pairs:
                    mid_j, mid_mn = min(mid_pairs, key=lambda kv: kv[1])
                    mid_rel = float(mid_mn / tot)
                else:
                    mid_j, mid_rel = mj, rel

                by_D[str(D)] = {
                    "min_rel": rel,
                    "min_J": mj,
                    "mid_min_rel": mid_rel,
                    "mid_min_J": mid_j,
                }
                if n in (64, 90, 115) and D in (4, 6, 8, 9):
                    profiles[str(D)] = [float(v / tot) for v in ev]

            out_rows.append(
                {
                    "n": n,
                    "odd_err": odd_err,
                    "by_D": by_D,
                    "profiles": profiles,
                }
            )
    return out_rows


def _eval_S_levels_local(S: List[List[mp.mpf]], N_max: int, Ds: Tuple[int, ...], dps: int) -> List[Dict]:
    """Single-process evaluation for N_max=64 families (fast inside family-level pool)."""
    with mp.workdps(dps):
        bases = {D: gegenbauer_monomial_basis(2 * N_max + 2, D) for D in Ds}
        rows: List[Dict] = []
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

            by_D: Dict[str, Dict] = {}
            max_odd = 0.0
            for D in Ds:
                cc = decompose_gegenbauer_synthetic(Rn, bases[D])
                if D == 4:
                    tot4 = max(mp.mpf("1e-300"), sum(abs(v) for v in cc))
                    max_odd = float(max((abs(cc[J]) for J in range(1, 2 * n, 2)), default=0) / tot4)
                ev = [cc[J] for J in range(0, 2 * n + 1, 2)]
                tot = max(mp.mpf("1e-300"), sum(abs(v) for v in ev))
                mn = min(ev)
                mj = 2 * ev.index(mn)
                rel = float(mn / tot)
                j_floor = max(4, n // 2)
                mid_pairs = [(2 * idx, val) for idx, val in enumerate(ev) if 2 * idx >= j_floor]
                if mid_pairs:
                    mid_j, mid_mn = min(mid_pairs, key=lambda kv: kv[1])
                    mid_rel = float(mid_mn / tot)
                else:
                    mid_j, mid_rel = mj, rel
                by_D[str(D)] = {"min_rel": rel, "min_J": mj, "mid_min_rel": mid_rel, "mid_min_J": mid_j}
            rows.append({"n": n, "odd_err": max_odd, "by_D": by_D})
        return rows


def _summarize_level_rows(rows: List[Dict], Ds: Sequence[int]) -> Dict:
    rows.sort(key=lambda r: r["n"])
    first_fail: Dict[int, Dict] = {}
    mid_first_fail: Dict[int, Dict] = {}
    worst: Dict[int, List] = {D: [1e9, -1, -1] for D in Ds}
    max_odd = 0.0

    for r in rows:
        n = r["n"]
        if r["odd_err"] > max_odd:
            max_odd = r["odd_err"]
        for D in Ds:
            drow = r["by_D"][str(D)]
            rel = drow["min_rel"]
            mj = drow["min_J"]
            mid_rel = drow["mid_min_rel"]
            mid_j = drow["mid_min_J"]
            if rel < worst[D][0]:
                worst[D] = [rel, n, mj]
            if rel < -1e-40 and D not in first_fail:
                first_fail[D] = {"n_fail": n, "J_fail": mj, "min_rel_l1": rel}
            if mid_rel < -1e-40 and D not in mid_first_fail:
                mid_first_fail[D] = {"n_fail": n, "J_fail": mid_j, "min_rel_l1": mid_rel}

    dcrit = max((D for D in Ds if D not in first_fail), default=0)
    return {
        "D_crit": dcrit,
        "max_odd_spin_err": max_odd,
        "first_fail_by_D": {str(k): v for k, v in first_fail.items()},
        "mid_spin_first_fail_by_D": {str(k): v for k, v in mid_first_fail.items()},
        "worst_by_D": {str(k): v for k, v in worst.items()},
    }


# ---------------------------------------------------------------------------
# 2. K_{2.0}(z) N_max=115, dps=300 Exact O(N^2) Verdict & Conical Singularity
# ---------------------------------------------------------------------------

def run_k20_n115_orbifold_verdict(N_max: int = 115, dps: int = 300) -> Dict:
    """Exact O(N^2) PDE recurrence for sqrt(1+|z|^4+|1-z|^4) to N=115 at dps=300."""
    t0 = time.time()
    Ds = (4, 5, 6, 7, 8, 9, 10)
    with mp.workdps(dps):
        T = [[mp.mpf(0)] * 3 for _ in range(3)]
        p1z = [mp.mpf(1), mp.mpf(-2), mp.mpf(1)]
        for a in range(3):
            for b in range(3):
                T[a][b] += p1z[a] * p1z[b]
        T[0][0] += mp.mpf(1)
        T[2][2] += mp.mpf(1)

        S = [[mp.mpf(0)] * (N_max + 1) for _ in range(N_max + 1)]
        S[0][0] = mp.sqrt(T[0][0])
        for d in range(1, 2 * N_max + 1):
            for a in range(max(1, d - N_max), min(N_max, d) + 1):
                b = d - a
                acc = mp.mpf(0)
                for i in range(3):
                    if a - i < 0:
                        continue
                    for j in range(3):
                        if (i == 0 and j == 0) or b - j < 0:
                            continue
                        acc += T[i][j] * (3 * i - 2 * a) * S[a - i][b - j]
                val = acc / (4 * a)
                S[a][b] = val
                S[b][a] = val
        t_series = time.time() - t0

        # Unit Test 1a: Exact S^2 == T spot verification
        spot_pts = ((0, 0), (1, 0), (2, 2), (32, 32), (64, 64), (115, 0), (115, 115))
        spot_errs: Dict[str, float] = {}
        max_sq_err = mp.mpf(0)
        for a, b in spot_pts:
            conv = mp.mpf(0)
            for i in range(a + 1):
                si = S[i]
                sai = S[a - i]
                for j in range(b + 1):
                    v = si[j]
                    if v != 0:
                        conv += v * sai[b - j]
            targ = T[a][b] if (a <= 2 and b <= 2) else mp.mpf(0)
            err = abs(conv - targ)
            spot_errs[f"({a},{b})"] = float(err)
            if err > max_sq_err:
                max_sq_err = err
        assert max_sq_err < mp.mpf("1e-285"), f"K_2.0 S^2!=T check failed: {spot_errs}"

        # Conical orbifold singularity verification at w0 = exp(i*pi/3) = (1 + i*sqrt(3))/2
        w0 = mp.exp(1j * mp.pi / 3)
        def eval_T(z, zb):
            return 1 + (z ** 2) * (zb ** 2) + ((1 - z) ** 2) * ((1 - zb) ** 2)
        T_w0 = abs(eval_T(w0, w0))
        dT_dz = abs(2 * w0 * (w0 ** 2) - 2 * (1 - w0) * ((1 - w0) ** 2))
        dT_dzb = abs(2 * (w0 ** 2) * w0 - 2 * ((1 - w0) ** 2) * (1 - w0))
        T_zz = 2 * (w0 ** 2) + 2 * ((1 - w0) ** 2)
        T_zbzb = T_zz
        T_zzb = 4 * w0 * w0 + 4 * (1 - w0) * (1 - w0)
        hess_det = T_zz * T_zbzb - T_zzb * T_zzb
        w_test = mp.mpc("0.37", "0.41")
        diag_poly_err = abs(eval_T(w_test, w_test) - 2 * ((1 - w_test + w_test ** 2) ** 2))
        assert T_w0 < mp.mpf("1e-290") and dT_dz < mp.mpf("1e-290") and abs(hess_det + 12) < mp.mpf("1e-290")
        assert diag_poly_err < mp.mpf("1e-290")

        decay_rows = [
            {
                "k": k,
                "abs_S_kk": float(abs(S[k][k])),
                "abs_S_k0": float(abs(S[k][0])),
            }
            for k in (4, 8, 16, 32, 64, 96, 115)
        ]
        S_strs = [[mp.nstr(S[a][b], dps + 15) for b in range(N_max + 1)] for a in range(N_max + 1)]

    # Striped 6-worker parallel evaluation over n = 1..115
    chunks = [list(range(1 + r, N_max + 1, 6)) for r in range(6)]
    all_rows: List[Dict] = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=6) as pool:
        futs = [pool.submit(_eval_S_levels_chunk, (ch, S_strs, Ds, dps)) for ch in chunks if ch]
        for fut in concurrent.futures.as_completed(futs):
            all_rows.extend(fut.result())

    summary = _summarize_level_rows(all_rows, Ds)
    assert summary["max_odd_spin_err"] < 1e-100, f"Precision loss odd_err={summary['max_odd_spin_err']}"

    profiles = {}
    sample_ns = {1, 4, 8, 16, 24, 32, 40, 48, 56, 64, 72, 80, 90, 100, 110, 115}
    fail_ns = {v["n_fail"] for v in summary["first_fail_by_D"].values()} | {
        v["n_fail"] for v in summary["mid_spin_first_fail_by_D"].values()
    }
    trace_by_n = []
    for r in all_rows:
        n = r["n"]
        if n in (64, 90, 115):
            profiles[f"n={n}"] = r["profiles"]
        if n in sample_ns or n in fail_ns:
            trace_by_n.append(
                {
                    "n": n,
                    **{f"D={D}": r["by_D"][str(D)]["min_rel"] for D in (4, 6, 8, 9)},
                    "D=9_mid": r["by_D"]["9"]["mid_min_rel"],
                    "D=8_mid": r["by_D"]["8"]["mid_min_rel"],
                }
            )

    dt = time.time() - t0
    print(
        f"  [K_2.0 N={N_max}, dps={dps}] series={t_series:.2f}s, total={dt:.2f}s | "
        f"sq_err={float(max_sq_err):.2e}, odd={summary['max_odd_spin_err']:.2e} | "
        f"D_crit={summary['D_crit']} | fails={summary['first_fail_by_D']} | mid_fails={summary['mid_spin_first_fail_by_D']}"
    )
    return {
        "N_max": N_max,
        "dps": dps,
        "series_sec": t_series,
        "elapsed_sec": dt,
        "spot_sq_errors": spot_errs,
        "max_spot_sq_err": float(max_sq_err),
        "orbifold_singularity_w0": {
            "T_w0_abs": float(T_w0),
            "grad_abs": float(max(dT_dz, dT_dzb)),
            "hessian_det": float(mp.re(hess_det)),
            "diagonal_poly_identity_err": float(diag_poly_err),
        },
        "series_decay": decay_rows,
        "D_crit_through_n115": summary["D_crit"],
        "max_odd_spin_err": summary["max_odd_spin_err"],
        "first_fail_by_D": summary["first_fail_by_D"],
        "mid_spin_first_fail_by_D": summary["mid_spin_first_fail_by_D"],
        "worst_by_D": summary["worst_by_D"],
        "profiles_n64_90_115": profiles,
        "trace_by_n": trace_by_n,
    }


# ---------------------------------------------------------------------------
# 3. K_{3.0} & Meromorphic Rational Family K_{rat, c}
# ---------------------------------------------------------------------------

def _run_single_krat_c(args: Tuple[float, int, int]) -> Dict:
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    c_val, N_max, dps = args
    Ds_all = tuple(range(4, 26)) if abs(c_val - 2.0) < 1e-12 else tuple(range(4, 11))

    with mp.workdps(dps):
        P4 = [[mp.mpf(0)] * 3 for _ in range(3)]
        p1z = [mp.mpf(1), mp.mpf(-2), mp.mpf(1)]
        for a in range(3):
            for b in range(3):
                P4[a][b] += p1z[a] * p1z[b]
        P4[0][0] += 1
        P4[2][2] += 1
        cv = mp.mpf(str(c_val))
        Cmat = [[1, -1, 0], [-1, 3, -1], [0, -1, 1]]
        for a in range(3):
            for b in range(3):
                P4[a][b] += cv * Cmat[a][b]

        S = [[mp.mpf(0)] * (N_max + 1) for _ in range(N_max + 1)]
        for a in range(N_max + 1):
            for b in range(N_max + 1):
                rhs = P4[a][b] if (a <= 2 and b <= 2) else mp.mpf(0)
                if a >= 1:
                    rhs += S[a - 1][b]
                if b >= 1:
                    rhs += S[a][b - 1]
                if a >= 1 and b >= 1:
                    rhs -= 2 * S[a - 1][b - 1]
                S[a][b] = rhs / 2

        # Verify P_2 * S == P_4^{(c)}
        chk_pts = ((0, 0), (1, 1), (2, 2), (32, 32), (N_max, N_max))
        max_rat_err = mp.mpf(0)
        for a, b in chk_pts:
            lhs = 2 * S[a][b]
            if a >= 1:
                lhs -= S[a - 1][b]
            if b >= 1:
                lhs -= S[a][b - 1]
            if a >= 1 and b >= 1:
                lhs += 2 * S[a - 1][b - 1]
            targ = P4[a][b] if (a <= 2 and b <= 2) else mp.mpf(0)
            err = abs(lhs - targ)
            if err > max_rat_err:
                max_rat_err = err
        assert max_rat_err < mp.mpf("1e-185"), f"K_{{rat,{c_val}}} eq err={max_rat_err}"

        rem_high = 0.0
        if abs(c_val - 2.0) < 1e-12:
            rem_high = float(
                max(abs(S[a][b]) for a in range(N_max + 1) for b in range(N_max + 1) if (a > 1 or b > 1))
            )
            assert rem_high < 1e-190, f"c=2.0 should truncate at degree 1, got {rem_high}"

        S_diag = [{"k": k, "abs_S_kk": float(abs(S[k][k]))} for k in (1, 4, 8, 16, 32, 48, 64) if k <= N_max]
        rows = _eval_S_levels_local(S, N_max, Ds_all, dps)

    sum10 = _summarize_level_rows(rows, tuple(range(4, 11)))
    if abs(c_val - 2.0) < 1e-12:
        assert sum10["D_crit"] == 10, f"Expected D_crit(<=10)==10 at c=2.0, got {sum10['D_crit']}"
        sum_full = _summarize_level_rows(rows, Ds_all)
        dcrit_full = sum_full["D_crit"]
        first_fail_full = sum_full["first_fail_by_D"]
    else:
        dcrit_full = sum10["D_crit"]
        first_fail_full = sum10["first_fail_by_D"]

    return {
        "c": float(c_val),
        "N_max": N_max,
        "dps": dps,
        "max_rational_eq_err": float(max_rat_err),
        "c2_higher_deg_remainder": rem_high,
        "D_crit_D4_10": sum10["D_crit"],
        "D_crit_full": dcrit_full,
        "first_fail_by_D": sum10["first_fail_by_D"],
        "first_fail_full": first_fail_full,
        "mid_spin_first_fail_by_D": sum10["mid_spin_first_fail_by_D"],
        "worst_by_D": sum10["worst_by_D"],
        "S_diag_growth": S_diag,
    }


def run_orbifold_singularity_family_audit(N_max: int = 64, dps: int = 200) -> Dict:
    """Audit K_{3.0}(z) = (1+|z|^6+|1-z|^6)^{1/3} and meromorphic K_{rat,c}(z)."""
    t0 = time.time()
    Ds = (4, 5, 6, 7, 8, 9, 10)

    # 1. K_{3.0}(z)
    with mp.workdps(dps):
        T3 = [[mp.mpf(0)] * 4 for _ in range(4)]
        p1z3 = [mp.mpf(1), mp.mpf(-3), mp.mpf(3), mp.mpf(-1)]
        for a in range(4):
            for b in range(4):
                T3[a][b] += p1z3[a] * p1z3[b]
        T3[0][0] += mp.mpf(1)
        T3[3][3] += mp.mpf(1)

        S3 = [[mp.mpf(0)] * (N_max + 1) for _ in range(N_max + 1)]
        S3[0][0] = mp.cbrt(T3[0][0])
        denom0 = 3 * T3[0][0]
        for d in range(1, 2 * N_max + 1):
            for a in range(max(1, d - N_max), min(N_max, d) + 1):
                b = d - a
                acc = mp.mpf(0)
                for i in range(4):
                    if a - i < 0:
                        continue
                    for j in range(4):
                        if (i == 0 and j == 0) or b - j < 0:
                            continue
                        acc += T3[i][j] * (4 * i - 3 * a) * S3[a - i][b - j]
                val = acc / (denom0 * a)
                S3[a][b] = val
                S3[b][a] = val

        # Verify S3^3 == T3 at (0,0), (3,3), (12,12), (24,24)
        cube_errs: Dict[str, float] = {}
        max_cube_err = mp.mpf(0)
        for a, b in ((0, 0), (3, 3), (12, 12), (24, 24)):
            # Compute (S^2)[p][q] for p<=a, q<=b then (S^2 * S)[a][b]
            S2 = [[mp.mpf(0)] * (b + 1) for _ in range(a + 1)]
            for p in range(a + 1):
                for q in range(b + 1):
                    cv = mp.mpf(0)
                    for i in range(p + 1):
                        si = S3[i]
                        spi = S3[p - i]
                        for j in range(q + 1):
                            cv += si[j] * spi[q - j]
                    S2[p][q] = cv
            c3v = sum(S2[p][q] * S3[a - p][b - q] for p in range(a + 1) for q in range(b + 1))
            targ = T3[a][b] if (a <= 3 and b <= 3) else mp.mpf(0)
            err = abs(c3v - targ)
            cube_errs[f"({a},{b})"] = float(err)
            if err > max_cube_err:
                max_cube_err = err
        assert max_cube_err < mp.mpf("1e-180"), f"K_3.0 S^3!=T failed: {cube_errs}"

        S3_decay = [{"k": k, "abs_S_kk": float(abs(S3[k][k])), "abs_S_k0": float(abs(S3[k][0]))} for k in (1, 4, 8, 16, 32, 48, 64)]
        rows_k3 = _eval_S_levels_local(S3, N_max, Ds, dps)

    sum_k3 = _summarize_level_rows(rows_k3, Ds)
    roots_k3 = np.roots([2.0, -6.0, 15.0, -20.0, 15.0, -6.0, 2.0])
    r_min_k3 = float(np.min(np.abs(roots_k3)))
    roots_list = [[float(np.real(z)), float(np.imag(z)), float(abs(z))] for z in sorted(roots_k3, key=lambda x: (abs(x), np.angle(x)))]
    print(
        f"  [K_3.0 N={N_max}] cube_err={float(max_cube_err):.2e} | r_min_root={r_min_k3:.5f} | "
        f"|S_64,64|={S3_decay[-1]['abs_S_kk']:.2e} | D_crit={sum_k3['D_crit']} | fails={sum_k3['first_fail_by_D']}"
    )

    # 2. K_{rat, c} in parallel across c in (0, 0.5, 1, 1.5, 1.8, 2, 2.2, 2.5, 3, 4)
    c_grid = (0.0, 0.5, 1.0, 1.5, 1.8, 2.0, 2.2, 2.5, 3.0, 4.0)
    krat_rows: List[Dict] = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=6) as pool:
        futs = [pool.submit(_run_single_krat_c, (cv, N_max, dps)) for cv in c_grid]
        for fut in concurrent.futures.as_completed(futs):
            krat_rows.append(fut.result())
    krat_rows.sort(key=lambda r: r["c"])
    for kr in krat_rows:
        print(
            f"  [K_{{rat,c={kr['c']:.1f}}} N={N_max}] eq_err={kr['max_rational_eq_err']:.1e} | "
            f"D_crit(<=10)={kr['D_crit_D4_10']:2d} | |S_64,64|={kr['S_diag_growth'][-1]['abs_S_kk']:.3f} | "
            f"fails={kr['first_fail_by_D']}"
        )

    return {
        "K_3.0": {
            "N_max": N_max,
            "dps": dps,
            "spot_cube_errors": cube_errs,
            "max_cube_err": float(max_cube_err),
            "roots_1_plus_w6_plus_1mw6": roots_list,
            "r_min_root": r_min_k3,
            "S_diag_growth": S3_decay,
            **sum_k3,
        },
        "K_rat_c": krat_rows,
        "elapsed_sec": time.time() - t0,
    }


# ---------------------------------------------------------------------------
# 4. 6-Point Single-Graviton Factorization Obstruction & EFT-Hedron Placement
# ---------------------------------------------------------------------------

def _voronoi_eval_rat_or_k2(s: complex, t: complex, kind: str, c_rat: float = 0.0, nr: int = 96, nt: int = 72, eps: float = 0.25) -> complex:
    """3-chamber Voronoï worldsheet integral matching front1_worldsheet_and_5pt conventions."""
    u = -s - t
    pairs_3 = [(s, t), (t, s), (u, t)]
    if kind == "K_2":
        c0 = math.sqrt(2.0)
        invp = lambda A, B: (1.0 / A) * np.sqrt(1.0 + B ** (-2.0) + (A / B) ** 2.0)
    elif kind == "K_rat":
        c0 = (2.0 + c_rat) / 2.0
        invp = lambda A, B: ((1.0 + A ** 2 + B ** 2) + c_rat * (A + B + A * B)) / (A * (1.0 + A + B))
    else:
        raise ValueError(kind)

    gl_r, gl_wr = np.polynomial.legendre.leggauss(nr)
    gl_t, gl_wt = np.polynomial.legendre.leggauss(nt)
    u_r, w_r = 0.5 * (gl_r + 1.0), 0.5 * gl_wr
    u_t, w_t = 0.5 * (gl_t + 1.0), 0.5 * gl_wt
    total = 0.0j
    thetas = np.concatenate([(np.pi / 3) * u_t, np.pi / 3 + (2 * np.pi / 3) * u_t])
    wts = np.concatenate([(np.pi / 3) * w_t * 2.0, (2 * np.pi / 3) * w_t * 2.0])
    for th, wth in zip(thetas, wts):
        c = np.cos(th)
        r_max = 1.0 / (2.0 * c) if th <= np.pi / 3 else 1.0
        r = eps + (r_max - eps) * u_r
        dr = (r_max - eps) * w_r
        A = r ** 2
        B = 1.0 - 2.0 * r * c + A
        ip = invp(A, B)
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
        B_d = 1.0 - 2.0 * r_d * c + A_d
        ip_d = invp(A_d, B_d)
        integ = sum(ip_d * (A_d ** (-a)) * (B_d ** (-b)) - c0 * (A_d ** (-a - 1.0)) for a, b in pairs_3)
        total += wth * np.sum(integ * r_d * dr_d) / np.pi
    return total + sub_int


def _extract_ir_wilsons_voronoi(kind: str, c_rat: float = 0.0) -> Dict:
    c0 = math.sqrt(2.0) if kind == "K_2" else (2.0 + c_rat) / 2.0
    rng_ir = np.random.default_rng(123)
    pts = [(0.08 * np.exp(1j * a), 0.07 * np.exp(1j * b)) for a, b in rng_ir.uniform(0, 2 * np.pi, size=(12, 2))]
    rows_A, rhs_b = [], []
    for sv, tv in pts:
        uv = -sv - tv
        sig2 = sv * tv + tv * uv + uv * sv
        sig3 = sv * tv * uv
        rows_A.append([1.0, sig2, sig3, sig2 ** 2, sig2 * sig3])
        kv = _voronoi_eval_rat_or_k2(sv, tv, kind, c_rat=c_rat, nr=96, nt=72)
        pole = c0 * (-1.0 / sv - 1.0 / tv - 1.0 / uv)
        rhs_b.append(kv - pole)
    sol_c, _, _, _ = np.linalg.lstsq(np.array(rows_A), np.array(rhs_b), rcond=None)
    sol_real = [float(np.real(x)) for x in sol_c]
    # Exact mapping for M_scalar = (-sigma_2 / c0) K:
    # g00_sigma2 = -k0/c0, g20_sigma2sq = -k2/c0, g01_sigma3?
    # Note: sigma_2 * sigma_3 vanishes at lowest O(sig2^2) when defining 4-scalar M = (-sig2/c0)*K:
    # M = 2*sigma_2^2/(stu) + g00*sig2 + g20*sig2^2 + g30*sig2*sig3 + g40*sig2^3
    return {
        "c0_pole": float(c0),
        "kappa_0": sol_real[0],
        "kappa_2_sigma2": sol_real[1],
        "kappa_3_sigma3": sol_real[2],
        "kappa_4_sigma2sq": sol_real[3],
        "M_grav_g00_sigma2": float(-sol_real[0] / c0),
        "M_grav_g20_sigma2sq": float(-sol_real[1] / c0),
        "M_grav_g30_sigma2sig3": float(-sol_real[2] / c0),
    }


def _gen_4pt_with_fixed_leg4(P_mat: np.ndarray, lam_P: np.ndarray, tlam_P: np.ndarray, seed: int, sign_P: float) -> Tuple[np.ndarray, np.ndarray]:
    """Generate 3 complex massless momenta (l1, l2, l3) whose sum equals sign_P * P_mat, all |s_ij| in [0.15, 0.30]."""
    rng = np.random.default_rng(seed)
    targ_P = sign_P * P_mat
    for _ in range(5000):
        lams = (rng.normal(size=(3, 2)) + 1j * rng.normal(size=(3, 2))) * 0.72
        tl3 = (rng.normal(size=2) + 1j * rng.normal(size=2)) * 0.72
        L12 = np.column_stack([lams[0], lams[1]])
        if abs(np.linalg.det(L12)) < 0.05:
            continue
        rhs = targ_P - np.outer(lams[2], tl3)
        sol = np.linalg.solve(L12, rhs)
        tlams = np.array([sol[0], sol[1], tl3], dtype=np.complex128)
        S4 = np.zeros((3, 3), dtype=np.complex128)
        for i in range(3):
            for j in range(i + 1, 3):
                ang = lams[i, 0] * lams[j, 1] - lams[i, 1] * lams[j, 0]
                sqb = tlams[j, 0] * tlams[i, 1] - tlams[j, 1] * tlams[i, 0]
                S4[i, j] = S4[j, i] = ang * sqb
        off = [abs(S4[0, 1]), abs(S4[1, 2]), abs(S4[0, 2])]
        mom_sum = sum(np.outer(lams[i], tlams[i]) for i in range(3))
        if np.linalg.norm(mom_sum - targ_P) < 1e-13 and max(off) <= 0.30 and min(off) >= 0.15:
            s_sum = S4[0, 1] + S4[1, 2] + S4[0, 2]
            if abs(s_sum) < 1e-13:
                return S4, mom_sum
    raise RuntimeError(f"Failed to sample bounded 4-pt kinematics for seed={seed}")


def run_6pt_single_graviton_factorization_and_eft() -> Dict:
    """6-point massless s_{123}=0 factorization SVD test + EFT-hedron placement."""
    t0 = time.time()

    lam_P = np.array([1.0, 0.35 + 0.25j], dtype=np.complex128) * 0.25
    tlam_P = np.array([1.0, 0.35 - 0.25j], dtype=np.complex128) * 0.25
    P_mat = np.outer(lam_P, tlam_P)
    assert abs(np.linalg.det(P_mat)) < 1e-15

    left_kin, right_kin = [], []
    max_mom_err = 0.0
    max_s123_err = 0.0
    max_sij = 0.0
    for a in range(10):
        SL, momL = _gen_4pt_with_fixed_leg4(P_mat, lam_P, tlam_P, seed=500 + a, sign_P=+1.0)
        left_kin.append((SL, momL))
    for b in range(10):
        SR, momR = _gen_4pt_with_fixed_leg4(P_mat, lam_P, tlam_P, seed=700 + b, sign_P=-1.0)
        right_kin.append((SR, momR))

    for SL, momL in left_kin:
        for SR, momR in right_kin:
            max_mom_err = max(max_mom_err, float(np.linalg.norm(momL + momR)))
            P_tot = momL
            s123 = complex(P_tot[0, 0] * P_tot[1, 1] - P_tot[0, 1] * P_tot[1, 0])
            max_s123_err = max(max_s123_err, abs(s123))
            max_sij = max(max_sij, float(np.max(np.abs(SL))), float(np.max(np.abs(SR))))
    assert max_mom_err < 1e-14 and max_s123_err < 1e-14 and max_sij <= 0.30

    with mp.workdps(40):
        def F_vs(s_c: complex, t_c: complex) -> complex:
            sm, tm = mp.mpc(s_c), mp.mpc(t_c)
            um = -sm - tm
            val = (mp.gamma(1 - sm) * mp.gamma(1 - tm) * mp.gamma(1 - um)) / (
                mp.gamma(1 + sm) * mp.gamma(1 + tm) * mp.gamma(1 + um)
            ) / (sm * tm * um)
            return complex(val)

        F_L_1 = np.array([F_vs(SL[0, 1], SL[1, 2]) for SL, _ in left_kin], dtype=np.complex128)
        F_R_1 = np.array([F_vs(SR[0, 1], SR[1, 2]) for SR, _ in right_kin], dtype=np.complex128)

        def eval_mix(w_val: float, lam_val: float) -> Dict:
            F_L_l = np.array([F_vs(lam_val * SL[0, 1], lam_val * SL[1, 2]) for SL, _ in left_kin], dtype=np.complex128)
            F_R_l = np.array([F_vs(lam_val * SR[0, 1], lam_val * SR[1, 2]) for SR, _ in right_kin], dtype=np.complex128)

            R_naive = (1.0 - w_val) * np.outer(F_L_1, F_R_1) + w_val * (lam_val ** 6) * np.outer(F_L_l, F_R_l)
            sv_n = np.linalg.svd(R_naive, compute_uv=False)
            rel_n = sv_n / sv_n[0]
            rank_n_1e6 = int(np.sum(rel_n > 1e-6))
            assert rank_n_1e6 == 2, f"Expected rank=2 naive mixture, got {rel_n}"

            F_mix_L = (1.0 - w_val) * F_L_1 + w_val * (lam_val ** 3) * F_L_l
            F_mix_R = (1.0 - w_val) * F_R_1 + w_val * (lam_val ** 3) * F_R_l
            R_rank1 = np.outer(F_mix_L, F_mix_R)
            sv_r1 = np.linalg.svd(R_rank1, compute_uv=False)
            rel_r1 = sv_r1 / sv_r1[0]
            rank_r1_1e10 = int(np.sum(rel_r1 > 1e-10))
            assert rank_r1_1e10 == 1

            # Cross-sector pole component (s_{12}=n, s_{45}=m/lam) required to cancel decoupled tensor structure
            R_cross = R_rank1 - (
                ((1.0 - w_val) ** 2) * np.outer(F_L_1, F_R_1)
                + (w_val ** 2) * (lam_val ** 6) * np.outer(F_L_l, F_R_l)
            )
            cross_frac = float(np.linalg.norm(R_cross, "fro") / np.linalg.norm(R_rank1, "fro"))
            return {
                "w": w_val,
                "lambda": lam_val,
                "naive_sigma2_over_sigma1": float(rel_n[1]),
                "naive_sigma3_over_sigma1": float(rel_n[2]),
                "naive_rank_1e6": rank_n_1e6,
                "rank1_sigma2_over_sigma1": float(rel_r1[1]),
                "rank1_rank_1e10": rank_r1_1e10,
                "cross_sector_frobenius_frac": cross_frac,
            }

        R_pure = np.outer(F_L_1, F_R_1)
        sv_pure = np.linalg.svd(R_pure, compute_uv=False)
        rel_pure = sv_pure / sv_pure[0]
        assert rel_pure[1] < 1e-13 and int(np.sum(rel_pure > 1e-10)) == 1

        mix_scans = [eval_mix(w, lam) for w, lam in ((0.5, 0.5), (0.5, 0.7), (0.9, 0.5), (0.25, 0.5))]

    # EFT-Hedron Placement for K_{2.0} and K_{rat, c} (c=0, 1, 2, 3) vs Front1 & Front1B
    f1_ir = json.loads(FRONT1_JSON.read_text())["track_1c_worldsheet"]["ir_wilson"]
    f1b = json.loads(FRONT1B_JSON.read_text())
    bounds_g00 = {
        "D=10": f1b["scalar_gravity_D5_to_D10"]["D=10"]["B2_B4"]["g00_upper"],
        "D=8": f1b["scalar_gravity_D5_to_D10"]["D=8"]["B2_B4"]["g00_upper"],
        "D=6": f1b["scalar_gravity_D5_to_D10"]["D=6"]["B2_B4"]["g00_upper"],
        "D=5": f1b["scalar_gravity_D5_to_D10"]["D=5"]["B2_B4"]["g00_upper"],
        "D=4_pir_1e-2": next(r["g00_upper"] for r in f1b["scalar_gravity_D4_ir_sweep"] if abs(r["p_ir_cut"] - 0.01) < 1e-9),
    }

    z3 = float(mp.zeta(3))
    z5 = float(mp.zeta(5))
    vs_g00 = 2.0 * z3
    vs_g20 = 2.0 * z5
    vs_hat_g20 = vs_g20 / (vs_g00 ** (5.0 / 3.0))

    eft_models = []
    # Cross-check K_2 vs Front1 ir_wilson and also evaluate K_{rat, c}
    k2_w = _extract_ir_wilsons_voronoi("K_2")
    k2_f1_diff = abs(k2_w["M_grav_g00_sigma2"] - f1_ir["K_2"]["M_grav_g00_sigma2"])
    assert k2_f1_diff < 1e-4, f"K_2 Voronoï mismatch vs Front1: {k2_f1_diff}"

    for name, kind, c_rat in (
        ("K_2.0", "K_2", 0.0),
        ("K_rat_c=0", "K_rat", 0.0),
        ("K_rat_c=1", "K_rat", 1.0),
        ("K_rat_c=2 (K_1)", "K_rat", 2.0),
        ("K_rat_c=3", "K_rat", 3.0),
    ):
        w = k2_w if kind == "K_2" else _extract_ir_wilsons_voronoi("K_rat", c_rat=c_rat)
        # Convert scalar-gravity normalized F_hat = g20 / g00 ? Note for K_1, g00_sigma2 ~ 0, g20_sigma2sq = 2*zeta(3)
        # Record BOTH scalar-gravity M_grav (g00, g20, g30) and Voronoï F_scalar ratio vs bounds_g00!
        inside = {bk: bool(w["M_grav_g00_sigma2"] <= bval) for bk, bval in bounds_g00.items()}
        eft_models.append(
            {
                "name": name,
                **w,
                "ratio_Mgrav_g20_to_VS_g00F": w["M_grav_g20_sigma2sq"] / vs_g00,
                "inside_4scalar_g00_bounds": inside,
            }
        )

    print(
        f"  [6pt Factorization] mom_err={max_mom_err:.2e}, s123_err={max_s123_err:.2e} | "
        f"pure_VS s2/s1={rel_pure[1]:.2e} (rank={int(np.sum(rel_pure > 1e-10))}) | "
        f"mix(0.5,0.5): naive s2/s1={mix_scans[0]['naive_sigma2_over_sigma1']:.4f} (rank=2), "
        f"cross_frac={mix_scans[0]['cross_sector_frobenius_frac']:.4f}"
    )

    return {
        "kinematics_checks": {
            "max_6pt_mom_conservation_err": max_mom_err,
            "max_s123_on_shell_err": max_s123_err,
            "max_sub_sij": max_sij,
        },
        "pure_VS_factorization": {
            "sigma2_over_sigma1": float(rel_pure[1]),
            "rank_1e10": int(np.sum(rel_pure > 1e-10)),
        },
        "mixture_6pt_scans": mix_scans,
        "eft_hedron_bounds": bounds_g00,
        "eft_models_placement": eft_models,
        "K2_vs_front1_diff": k2_f1_diff,
        "elapsed_sec": time.time() - t0,
    }


def main() -> None:
    t0 = time.time()
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    print("=== [Phase 5A] Orbifold-Singularity Ghost Theorem & 6-Point Single-Graviton Obstruction ===")

    print("[1/3] Exact O(N^2) K_{2.0} verdict through N_max=115 at dps=300...")
    r_k20 = run_k20_n115_orbifold_verdict(N_max=115, dps=300)

    print("[2/3] Universal orbifold family audit (K_{3.0} & meromorphic K_{rat,c}) through N=64...")
    r_fam = run_orbifold_singularity_family_audit(N_max=64, dps=200)

    print("[3/3] 6-point massless single-graviton factorization SVD test & EFT-hedron placement...")
    r_6pt = run_6pt_single_graviton_factorization_and_eft()

    out = {
        "k20_n115_verdict": r_k20,
        "orbifold_family_audit": r_fam,
        "six_point_factorization_and_eft": r_6pt,
        "elapsed_sec": time.time() - t0,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"Saved {OUT_JSON} in {out['elapsed_sec']:.2f}s")

    krat_c0 = next(r for r in r_fam["K_rat_c"] if r["c"] == 0.0)
    krat_c2 = next(r for r in r_fam["K_rat_c"] if r["c"] == 2.0)
    m0 = r_6pt["mixture_6pt_scans"][0]
    log_decision(
        "Phase5A",
        "K_{2.0} N=115 dps=300 orbifold verdict, K_{3.0} & K_{rat,c}, 6-pt massless graviton SVD",
        f"K20_n115_Dcrit={r_k20['D_crit_through_n115']}_mid9_fail={r_k20['mid_spin_first_fail_by_D'].get('9', {}).get('n_fail')}; "
        f"K30_Dcrit={r_fam['K_3.0']['D_crit']}; Krat_c0_D={krat_c0['D_crit_D4_10']},c2_D={krat_c2['D_crit_D4_10']}; "
        f"6pt_naive_s2={m0['naive_sigma2_over_sigma1']:.4f}_rank2",
        "VERIFIED",
        "Proceed to Phase 5B Lean-4 QES/Page-curve islands & Hayden-Preskill",
    )


if __name__ == "__main__":
    main()
