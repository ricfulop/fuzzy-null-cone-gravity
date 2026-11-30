"""Route 1 (Wave 2): 110-Digit Coon/Signed-VS Resolution & High-d_max=24/28 512-bit SDPB Islands.

Experiments:
  - Task 1W-A (110-digit Gauss-Jacobi exact resolution, zero float64 quadrature noise):
      1) Resolve Coon q-deformation at q in {0.50, 0.70, 0.85, 0.90, 0.92, 0.95, 0.98, 0.99}
         up to level n=45, locating exact physical t-channel violations (e.g. (16,25) at q=0.95
         and (35,65) at q=0.99, resolving Wave 1's -1.52e-14 float64 roots_jacobi floor).
      2) Verify signed Virasoro-Shapiro mixtures lam in {2,3,4} up to km=25 (n=100), check
         2-satellite signed mixtures (c2 < 0, c3 < 0) up to n=40, and record exact WCs.
  - Task 1W-B (512-bit SDPB continuum islands at d_max = 24 and d_max = 28):
      Full 11-slice 2D (g10/g00, g01/g00) island at d_max=24 + d_max=28 convergence anchor
      + EFM minima extraction at Virasoro-Shapiro and signed-VS (lam=2) slices.

Run via:
  modal run exploratory/nonstring_4d_graviton/finish_line/modal_route1_wave2.py
"""

from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import modal

THIS_DIR = Path(__file__).resolve().parent
for _p in (str(THIS_DIR), "/root"):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from sdpb_utils import (  # noqa: E402
    ART_DIR,
    run_sdpb_pmp,
    sdpb_image,
    select_indep_cols_modp,
    vol,
)

app = modal.App("nonstring-4d-graviton-route1-wave2")


# ---------------------------------------------------------------------------
# 1. Exact D=4 Polynomial Crossing Kernels & 110-Digit Quadrature Helpers
# ---------------------------------------------------------------------------


def _geg_d4_r_frac(J: int, r: int) -> Fraction:
    if r < 0 or r > J:
        return Fraction(0)
    acc = Fraction(1)
    for k in range(r):
        acc *= Fraction((J + 1 + k) * (J - k), (k + 1) ** 2)
    return acc


def _k_num_frac(p: int, q: int, J: int) -> Fraction:
    d = p + q
    acc = Fraction(0)
    for r in range(min(q, J) + 1):
        djr = _geg_d4_r_frac(J, r)
        mult = Fraction(1) if r == q else Fraction(0)
        k_st = d - r
        if k_st >= p:
            sgn = -1 if (k_st % 2 == 1) else 1
            mult += sgn * Fraction(math.comb(k_st, p))
        acc += mult * djr
    return acc


def build_null_pairs(d_max: int, d_min: int = 3, q_min: int = 0) -> List[Tuple[int, int]]:
    return [
        (p, q)
        for d in range(d_min, d_max + 1)
        for p in range(d // 2 + 1, d + 1)
        for q in (d - p,)
        if p > q and q >= q_min
    ]


def _one_plus_x_pow(deg: int) -> List[Fraction]:
    return [Fraction(math.comb(deg, k)) for k in range(deg + 1)]


def _poly_scale(poly: Sequence[Fraction], scale: Fraction) -> List[Fraction]:
    return [c * scale for c in poly]


def _poly_add(a: Sequence[Fraction], b: Sequence[Fraction]) -> List[Fraction]:
    n = max(len(a), len(b))
    out = [Fraction(0)] * n
    for i, v in enumerate(a):
        out[i] += v
    for i, v in enumerate(b):
        out[i] += v
    return out


def _poly_eval_mp(coeffs: Sequence[Any], x: Any) -> Any:
    import mpmath as mp
    acc = mp.mpf(0)
    for c in reversed(coeffs):
        acc = acc * x + (mp.mpf(c.numerator) / mp.mpf(c.denominator) if isinstance(c, Fraction) else mp.mpf(c))
    return acc


def _gauss_jacobi_mp(nq: int, b: int, dps: int = 110) -> Tuple[List[Any], List[Any]]:
    """Newton-polished nq-point Gauss-Jacobi nodes & weights for (0, b) at full mp.dps precision."""
    import mpmath as mp
    from scipy.special import roots_jacobi

    xs0, _ = roots_jacobi(nq, 0, b)
    xs_mp: List[Any] = []
    ws_mp: List[Any] = []
    with mp.workdps(dps):
        fac_w = mp.power(2, b + 1)
        bm = mp.mpf(b)
        dp_fac = mp.mpf(nq + b + 1) / 2
        for xf in xs0:
            x = mp.mpf(repr(float(xf)))
            for _ in range(4):
                p = mp.jacobi(nq, 0, bm, x)
                dp = dp_fac * mp.jacobi(nq - 1, 1, bm + 1, x)
                x = x - p / dp
            dp = dp_fac * mp.jacobi(nq - 1, 1, bm + 1, x)
            w = fac_w / ((1 - x * x) * dp * dp)
            xs_mp.append(x)
            ws_mp.append(w)
    return xs_mp, ws_mp


def _jacobi_table_mp(n_max: int, alpha: int, beta: int, xs: List[Any]) -> List[List[Any]]:
    import mpmath as mp
    one = mp.mpf(1)
    a = mp.mpf(alpha)
    b = mp.mpf(beta)
    rows: List[List[Any]] = [[one for _ in xs]]
    if n_max == 0:
        return rows
    c0 = (a - b) / 2
    c1 = (a + b + 2) / 2
    rows.append([c0 + c1 * x for x in xs])
    for n in range(1, n_max):
        nn = mp.mpf(n)
        d = 2 * (nn + 1) * (nn + a + b + 1) * (2 * nn + a + b)
        cA = (2 * nn + a + b + 1) * (a * a - b * b)
        cB = (2 * nn + a + b) * (2 * nn + a + b + 1) * (2 * nn + a + b + 2)
        cC = 2 * (nn + a) * (nn + b) * (2 * nn + a + b + 2)
        p2, p1 = rows[-2], rows[-1]
        rows.append([((cA + cB * x) * p1[i] - cC * p2[i]) / d for i, x in enumerate(xs)])
    return rows


def build_continuum_poly_dict(d_max: int, J_list: Sequence[int], pairs: Sequence[Tuple[int, int]]) -> Dict[str, Any]:
    pows = [_one_plus_x_pow(k) for k in range(d_max + 1)]
    blocks: Dict[int, Dict[str, List[Fraction]]] = {}
    for J in J_list:
        poly_g00 = pows[d_max]
        poly_g10 = pows[d_max - 2]
        k21 = _k_num_frac(2, 1, J)
        poly_g01 = _poly_scale(pows[d_max - 3], -Fraction(1, 2) * k21)
        nulls: List[List[Fraction]] = []
        for p, q in pairs:
            d = p + q
            diff = Fraction(1, 2) * (_k_num_frac(p, q, J) - _k_num_frac(q, p, J))
            nulls.append(_poly_scale(pows[d_max - d], diff))
        blocks[J] = {"g00": poly_g00, "g10": poly_g10, "g01": poly_g01, "nulls": nulls}

    max_p_imp = max((p for p, q in pairs if q == 0), default=3)
    b_nulls: List[List[Fraction]] = []
    for p, q in pairs:
        if q == 0:
            vec = [Fraction(0)] * (p + 1)
            vec[p] = -Fraction(1, math.factorial(p) ** 2)
            b_nulls.append(vec)
        else:
            b_nulls.append([Fraction(0)])
    impact_block = {
        "max_deg": max_p_imp,
        "g00": [Fraction(1)],
        "g10": [Fraction(0)],
        "g01": [Fraction(0)],
        "nulls": b_nulls,
    }
    return {"blocks": blocks, "impact_block": impact_block, "d_max": d_max}


def _frac_list_to_str(coeffs: Sequence[Fraction], digits: int = 130) -> List[str]:
    import mpmath as mp
    out: List[str] = []
    with mp.workdps(digits + 20):
        for c in coeffs:
            if c == 0:
                out.append("0")
            elif c.denominator == 1:
                out.append(str(c.numerator))
            else:
                out.append(mp.nstr(mp.mpf(c.numerator) / mp.mpf(c.denominator), n=digits, strip_zeros=True))
    while len(out) > 1 and out[-1] == "0":
        out.pop()
    return out


# ---------------------------------------------------------------------------
# 2. Task 1W-A: 110-Digit Coon & Signed-VS Audit
# ---------------------------------------------------------------------------


@app.function(image=sdpb_image, cpu=16.0, memory=32768, timeout=3600)
def run_coon_and_signed_vs_exact_task() -> Dict[str, Any]:
    """Resolve Coon 4D unitarity up to n=45 and signed VS mixtures up to km=25 in 110-digit mpmath."""
    import mpmath as mp

    t0 = time.time()
    mp.mp.dps = 110
    gj_cache: Dict[Tuple[int, int], Tuple[List[Any], List[Any]]] = {}

    def get_gj(nq: int, b: int) -> Tuple[List[Any], List[Any]]:
        nq_q = ((nq + 7) // 8) * 8
        if (nq_q, b) not in gj_cache:
            gj_cache[(nq_q, b)] = _gauss_jacobi_mp(nq_q, b, dps=110)
        return gj_cache[(nq_q, b)]

    def project_poly_4d(val_fn_t, m2_val: Any, j_max: int) -> Tuple[List[Any], List[Any]]:
        nq = max(32, j_max + 10)
        zl, wl = get_gj(nq, 0)
        zj, wj = get_gj(nq, 8)
        nql, nqj = len(zl), len(zj)
        t_s = [-m2_val * (1 - z) / 2 for z in zl]
        t_t = [-m2_val * (1 + z) / 2 for z in zj]
        rs = [val_fn_t(tv) for tv in t_s]
        rt = [val_fn_t(tv) for tv in t_t]
        p00 = _jacobi_table_mp(j_max, 0, 0, zl)
        p08 = _jacobi_table_mp(max(0, j_max - 4), 0, 8, zj)

        s_vals: List[Tuple[int, Any]] = []
        for J in range(0, j_max + 1, 2):
            v = (mp.mpf(2 * J + 1) / 2) * sum(wl[i] * p00[J][i] * rs[i] for i in range(nql))
            s_vals.append((J, v))

        t_vals: List[Tuple[int, Any]] = []
        for J in range(4, j_max + 1):
            v = (mp.mpf(2 * J + 1) / 512) * sum(wj[i] * p08[J - 4][i] * rt[i] for i in range(nqj))
            t_vals.append((J, v))
        return s_vals, t_vals

    # 1. Exact 110-digit Coon 4D scan (n=1..45)
    coon_results: List[Dict[str, Any]] = []
    tol = mp.mpf("-1e-60")
    for q_val in [0.50, 0.70, 0.85, 0.90, 0.92, 0.95, 0.98, 0.99]:
        q = mp.mpf(repr(q_val))
        first_neg_s_sq = None
        first_neg_t_sq = None
        min_t_n12_sq = mp.mpf("1e9")
        first_neg_s_klt = None
        first_neg_t_klt = None

        for n in range(1, 46):
            m_n2 = (1 - q ** n) / (1 - q)
            q_pos_vals = [(1 - q ** k) / (1 - q) for k in range(1, n)]
            norm_sq = mp.mpf(1)
            for qp in q_pos_vals:
                norm_sq *= qp * qp

            def res_sq(t_arg: Any, qps=q_pos_vals, ns=norm_sq) -> Any:
                val = mp.mpf(1)
                for qp in qps:
                    val *= (t_arg + qp) ** 2
                return val / ns

            s_sq, t_sq = project_poly_4d(res_sq, m_n2, 2 * n)
            for J, v in s_sq:
                if v < tol and first_neg_s_sq is None:
                    first_neg_s_sq = {"n": n, "J": J, "val_rel": float(v)}
            for J, v in t_sq:
                if n <= 12 and v < min_t_n12_sq:
                    min_t_n12_sq = v
                if v < tol and first_neg_t_sq is None:
                    first_neg_t_sq = {"n": n, "J": J, "val_rel": float(v)}

            if first_neg_s_klt is None or first_neg_t_klt is None:
                q_inv_vals = [(q ** (-k) - 1) / (1 - q) for k in range(1, n)]
                def res_klt(t_arg: Any, mn=m_n2, qis=q_inv_vals) -> Any:
                    u_arg = -mn - t_arg
                    val = mp.mpf(1)
                    for zk in qis:
                        val *= (t_arg + zk) * (-u_arg - zk)
                    return val

                s_kl, t_kl = project_poly_4d(res_klt, m_n2, 2 * n)
                if len(s_kl) and s_kl[0][1] < 0:
                    s_kl = [(J, -v) for J, v in s_kl]
                    t_kl = [(J, -v) for J, v in t_kl]
                scale_kl = max(abs(s_kl[0][1]), mp.mpf("1e-50")) if s_kl else mp.mpf(1)
                for J, v in s_kl:
                    if v / scale_kl < tol and first_neg_s_klt is None:
                        first_neg_s_klt = {"n": n, "J": J, "val_rel": float(v / scale_kl)}
                for J, v in t_kl:
                    if v / scale_kl < tol and first_neg_t_klt is None:
                        first_neg_t_klt = {"n": n, "J": J, "val_rel": float(v / scale_kl)}

        pass_sq = (first_neg_s_sq is None) and (first_neg_t_sq is None)
        pass_klt = (first_neg_s_klt is None) and (first_neg_t_klt is None)
        coon_results.append({
            "q": q_val,
            "m_inf2": float(1 / (1 - q)),
            "coon_sq_pass_n45": pass_sq,
            "coon_sq_min_t_n12": float(min_t_n12_sq),
            "coon_sq_first_neg_s": first_neg_s_sq,
            "coon_sq_first_neg_t": first_neg_t_sq,
            "coon_klt_pass_n45": pass_klt,
            "coon_klt_first_neg_s": first_neg_s_klt,
            "coon_klt_first_neg_t": first_neg_t_klt,
        })

    # 2. Signed Virasoro-Shapiro mixtures up to km=25 (n <= 100) + 2-satellite mixture up to n=40
    def vs_res_at(n_lv: int, scale_lam: int, t_arg: Any) -> Any:
        # Residue of lam^{-3} F_VS(s/lam, t/lam, u/lam) at s = lam * n_lv
        val = mp.mpf(1) / ((mp.factorial(n_lv) * scale_lam) ** 2)
        for j in range(1, n_lv):
            val *= (t_arg / scale_lam + j) ** 2
        return val

    signed_1sat: List[Dict[str, Any]] = []
    for lam in (2, 3, 4):
        worst_floor = None
        for km in range(1, 26):
            n = lam * km
            m_n2 = mp.mpf(n)
            s_b, t_b = project_poly_4d(lambda tv, nn=n: vs_res_at(nn, 1, tv), m_n2, 2 * km + 2)
            s_sub, t_sub = project_poly_4d(lambda tv, kk=km, lm=lam: vs_res_at(kk, lm, tv), m_n2, 2 * km + 2)
            for (J, sb), (_, ss) in zip(s_b, s_sub):
                if ss > mp.mpf("1e-70"):
                    cand = float(-sb / ss)
                    if cand <= 0.0 and (worst_floor is None or cand > worst_floor[0]):
                        worst_floor = (cand, {"chan": "s", "km": km, "n": n, "J": J})
            for (J, tb), (_, ts) in zip(t_b, t_sub):
                if ts > mp.mpf("1e-70"):
                    cand = float(-tb / ts)
                    if cand <= 0.0 and (worst_floor is None or cand > worst_floor[0]):
                        worst_floor = (cand, {"chan": "t", "km": km, "n": n, "J": J})

        c2_floor = worst_floor[0]
        w1 = 1.0 / (1.0 + c2_floor)
        w2 = c2_floor / (1.0 + c2_floor)
        g00 = float(w1 * 2 * mp.zeta(3) + w2 * 2 * mp.zeta(3) / (lam ** 3))
        g10 = float(w1 * 2 * mp.zeta(5) + w2 * 2 * mp.zeta(5) / (lam ** 5))
        g01 = float(w1 * 2 * (mp.zeta(3) ** 2) + w2 * 2 * (mp.zeta(3) ** 2) / (lam ** 6))
        signed_1sat.append({
            "lam": lam,
            "c2_ratio_floor_km25": c2_floor,
            "binding_state": worst_floor[1],
            "w1": w1,
            "w2": w2,
            "g00": g00,
            "g10_over_g00": g10 / g00,
            "g01_over_g00": g01 / g00,
        })

    # 2-satellite mixture F_VS(s) + c2/8 F_VS(s/2) + c3/27 F_VS(s/3) up to n=40
    signed_2sat: List[Dict[str, Any]] = []
    for c2_val in (-0.25, -1.0 / 3.0):
        c2_mp = mp.mpf(repr(c2_val))
        best_c3_lb = None
        binding_3 = None
        for n in range(2, 41):
            m_n2 = mp.mpf(n)
            j_top = 2 * n
            has2 = (n % 2 == 0)
            has3 = (n % 3 == 0)
            if not has3:
                continue
            s_b, t_b = project_poly_4d(lambda tv, nn=n: vs_res_at(nn, 1, tv), m_n2, j_top)
            s_3, t_3 = project_poly_4d(lambda tv, nn=n // 3: vs_res_at(nn, 3, tv), m_n2, j_top)
            if has2:
                s_2, t_2 = project_poly_4d(lambda tv, nn=n // 2: vs_res_at(nn, 2, tv), m_n2, j_top)
            else:
                s_2 = [(J, mp.mpf(0)) for J, _ in s_b]
                t_2 = [(J, mp.mpf(0)) for J, _ in t_b]

            for (J, sb), (_, s2v), (_, s3v) in zip(s_b, s_2, s_3):
                if s3v > mp.mpf("1e-70"):
                    base_v = sb + c2_mp * s2v
                    cand = float(-base_v / s3v)
                    if best_c3_lb is None or cand > best_c3_lb:
                        best_c3_lb = cand
                        binding_3 = {"chan": "s", "n": n, "J": J}
            for (J, tb), (_, t2v), (_, t3v) in zip(t_b, t_2, t_3):
                if t3v > mp.mpf("1e-70"):
                    base_v = tb + c2_mp * t2v
                    cand = float(-base_v / t3v)
                    if best_c3_lb is None or cand > best_c3_lb:
                        best_c3_lb = cand
                        binding_3 = {"chan": "t", "n": n, "J": J}

        # Maximize g10/g00 across c3 in [c3_floor, 0.0]
        c3_fl = min(0.0, float(best_c3_lb or 0.0))
        best_pt = None
        for alpha in (0.0, 0.25, 0.5, 0.75, 1.0):
            c3_t = alpha * c3_fl
            den = 1.0 + c2_val + c3_t
            g00 = float((2 * mp.zeta(3) * (1 + c2_val / 8 + c3_t / 27)) / den)
            g10 = float((2 * mp.zeta(5) * (1 + c2_val / 32 + c3_t / 243)) / den)
            g01 = float((2 * (mp.zeta(3) ** 2) * (1 + c2_val / 64 + c3_t / 729)) / den)
            row = {"c3": c3_t, "g00": g00, "g10_over_g00": g10 / g00, "g01_over_g00": g01 / g00}
            if best_pt is None or row["g10_over_g00"] > best_pt["g10_over_g00"]:
                best_pt = row
        signed_2sat.append({
            "c2": c2_val,
            "c3_floor_n40": best_c3_lb,
            "binding_3": binding_3,
            "max_g10_point": best_pt,
        })

    return {
        "exp1a_coon_exact_110dps": coon_results,
        "exp1a_signed_vs_km25": signed_1sat,
        "exp1a_signed_2sat_n40": signed_2sat,
        "elapsed_sec": round(time.time() - t0, 2),
    }


# ---------------------------------------------------------------------------
# 3. Task 1W-B: High-d_max = 24 & 28 512-bit SDPB Islands + EFM Minima
# ---------------------------------------------------------------------------


@app.function(image=sdpb_image, cpu=16.0, memory=32768, max_containers=16, timeout=3600)
def solve_exp1b_high_dmax_task(args: Tuple[int, float | None, str, bool]) -> Dict[str, Any]:
    d_max, c_g10_float, obj_mode, extract_zeros = args
    j_max = 80 if d_max >= 28 else 60
    pairs = build_null_pairs(d_max=d_max, d_min=3, q_min=0)
    J_list = list(range(0, j_max + 1, 2))
    poly_sys = build_continuum_poly_dict(d_max=d_max, J_list=J_list, pairs=pairs)
    c_g10_fixed = Fraction(c_g10_float).limit_denominator(10 ** 9) if c_g10_float is not None else None

    imp = poly_sys["impact_block"]
    max_deg_imp = imp["max_deg"]

    def _flatten_col(get_blk_vec, get_imp_vec) -> List[Fraction]:
        rows: List[Fraction] = []
        for blk in poly_sys["blocks"].values():
            v = get_blk_vec(blk)
            rows.extend(list(v) + [Fraction(0)] * (d_max + 1 - len(v)))
        vi = get_imp_vec(imp)
        rows.extend(list(vi) + [Fraction(0)] * (max_deg_imp + 1 - len(vi)))
        return rows

    cols_for_rank: List[List[Fraction]] = [
        _flatten_col(lambda b: _poly_scale(b["g00"], Fraction(-1)), lambda im: _poly_scale(im["g00"], Fraction(-1)))
    ]
    if c_g10_fixed is not None:
        cols_for_rank.append(_flatten_col(
            lambda b: _poly_add(b["g10"], _poly_scale(b["g00"], -c_g10_fixed)),
            lambda im: _poly_add(im["g10"], _poly_scale(im["g00"], -c_g10_fixed)),
        ))
    n_fixed = len(cols_for_rank)
    for i_n in range(len(pairs)):
        cols_for_rank.append(_flatten_col(lambda b, ix=i_n: b["nulls"][ix], lambda im, ix=i_n: im["nulls"][ix]))

    kept_col_idxs = select_indep_cols_modp(cols_for_rank, n_fixed=n_fixed)
    kept_null_idxs = [idx - n_fixed for idx in kept_col_idxs]

    extra_eq = 1 if c_g10_fixed is not None else 0
    dim_z = 2 + extra_eq + len(kept_null_idxs)
    norm = ["0"] * dim_z
    norm[0] = "1"
    obj = ["0"] * dim_z
    obj[1] = "1"

    sign_obs = Fraction(1) if obj_mode.startswith("min_") else Fraction(-1)
    obs_key = "g10" if obj_mode.endswith("g10") else "g01"

    pmp_blocks = []
    for J, blk in poly_sys["blocks"].items():
        vecs: List[List[Fraction]] = [_poly_scale(blk[obs_key], sign_obs), _poly_scale(blk["g00"], Fraction(-1))]
        if c_g10_fixed is not None:
            vecs.append(_poly_add(blk["g10"], _poly_scale(blk["g00"], -c_g10_fixed)))
        for ix in kept_null_idxs:
            vecs.append(list(blk["nulls"][ix]))
        pmp_blocks.append({
            "prefactor": {"base": "0.5", "constant": "1", "poles": []},
            "polynomials": [[[_frac_list_to_str(v, digits=130) for v in vecs]]],
        })

    vecs_imp: List[List[Fraction]] = [_poly_scale(imp[obs_key], sign_obs), _poly_scale(imp["g00"], Fraction(-1))]
    if c_g10_fixed is not None:
        vecs_imp.append(_poly_add(imp["g10"], _poly_scale(imp["g00"], -c_g10_fixed)))
    for ix in kept_null_idxs:
        vecs_imp.append(list(imp["nulls"][ix]))
    pmp_blocks.append({
        "prefactor": {"base": "0.5", "constant": "1", "poles": []},
        "polynomials": [[[_frac_list_to_str(v, digits=130) for v in vecs_imp]]],
    })

    pmp = {"objective": obj, "normalization": norm, "PositiveMatrixWithPrefactorArray": pmp_blocks}
    res = run_sdpb_pmp(
        pmp,
        precision=512,
        n_procs=16,
        max_iterations=1000,
        duality_gap_tol="1e-25",
        primal_err_tol="1e-25",
        dual_err_tol="1e-25",
        detect_dual_jump=False,
        tag=f"r1w2_d{d_max}_{obj_mode}",
    )
    term = res.get("terminateReason", "")
    opt_ok = bool(res["ok"] and ("optimal" in term.lower()) and res["dualObjective_float"] is not None)
    val = (float(res["dualObjective_float"]) if sign_obs > 0 else -float(res["dualObjective_float"])) if opt_ok else None

    zeros_summary: Dict[str, Any] = {}
    if extract_zeros and val is not None and len(res.get("z", [])) == dim_z:
        import mpmath as mp
        mp.mp.dps = 90
        zv = res["z"]
        for J_k, blk in list(poly_sys["blocks"].items())[:8]:
            basis_v = [_poly_scale(blk[obs_key], sign_obs), _poly_scale(blk["g00"], Fraction(-1))]
            if c_g10_fixed is not None:
                basis_v.append(_poly_add(blk["g10"], _poly_scale(blk["g00"], -c_g10_fixed)))
            basis_v.extend(list(blk["nulls"][ix]) for ix in kept_null_idxs)
            xs = [mp.mpf(i) / 4 for i in range(0, 121)]
            vals_x = [float(sum(zv[idx] * _poly_eval_mp(basis_v[idx], xv) for idx in range(dim_z))) for xv in xs]
            minima = []
            if abs(vals_x[0]) < 1e-4:
                minima.append({"m2_approx": 1.0, "val": vals_x[0]})
            for idx in range(1, len(vals_x) - 1):
                if vals_x[idx] <= vals_x[idx - 1] and vals_x[idx] <= vals_x[idx + 1] and vals_x[idx] < 1e-3:
                    minima.append({"m2_approx": round(1.0 + float(xs[idx]), 3), "val": vals_x[idx]})
            zeros_summary[f"J={J_k}"] = minima[:6]

    return {
        "d_max": d_max,
        "c_g10": c_g10_float,
        "obj_mode": obj_mode,
        "feasible": opt_ok and val is not None,
        "bound": val,
        "terminateReason": term,
        "dualityGap": res.get("dualityGap_float"),
        "elapsed_sec": res.get("elapsed_sec"),
        "efm_minima": zeros_summary if extract_zeros else None,
    }


@app.function(image=sdpb_image, cpu=4.0, memory=8192, timeout=600, volumes={"/results": vol})
def save_route1_w2_volume(payload: Dict[str, Any]) -> str:
    path = "/results/route1_wave2_results.json"
    with open(path, "w") as f:
        json.dump(payload, f, indent=2)
    vol.commit()
    return path


def _poly_area(pts_lo: List[Tuple[float, float]], pts_hi: List[Tuple[float, float]]) -> float:
    poly = pts_lo + list(reversed(pts_hi))
    if len(poly) < 3:
        return 0.0
    xs = [p[0] for p in poly]
    ys = [p[1] for p in poly]
    return 0.5 * abs(sum(xs[i] * ys[(i + 1) % len(poly)] - xs[(i + 1) % len(poly)] * ys[i] for i in range(len(poly))))


@app.local_entrypoint()
def main():
    t0 = time.time()
    ART_DIR.mkdir(parents=True, exist_ok=True)

    vs_g10 = 1.0369277551433699 / 1.2020569031595942  # ~0.862627844
    vs_g01 = 1.2020569031595942
    signed_vs_g10 = 0.890757
    signed_vs_g01 = 1.247787

    d24_slices = [0.05, 0.15, 0.30, 0.50, 0.70, 0.80, round(vs_g10, 6), signed_vs_g10, 0.93, 0.96, 0.985]
    d28_slices = [0.50, round(vs_g10, 6), signed_vs_g10]

    tasks: List[Tuple[int, float | None, str, bool]] = []
    for d in (24, 28):
        for om in ("min_g10", "max_g10", "min_g01", "max_g01"):
            tasks.append((d, None, om, False))
    for g10c in d24_slices:
        do_efm = (abs(g10c - 0.50) < 1e-4 or abs(g10c - round(vs_g10, 6)) < 1e-4 or abs(g10c - signed_vs_g10) < 1e-4)
        tasks.append((24, g10c, "min_g01", do_efm))
        tasks.append((24, g10c, "max_g01", do_efm))
    for g10c in d28_slices:
        tasks.append((28, g10c, "min_g01", abs(g10c - round(vs_g10, 6)) < 1e-4))
        tasks.append((28, g10c, "max_g01", abs(g10c - round(vs_g10, 6)) < 1e-4))

    print(f"Dispatching Route 1 Wave 2: Exp 1A (110-digit) + {len(tasks)} 512-bit SDPB jobs...", flush=True)
    h1a = run_coon_and_signed_vs_exact_task.spawn()
    h_sdpb = [solve_exp1b_high_dmax_task.spawn(j) for j in tasks]

    res1a = h1a.get()
    slice_results = [h.get() for h in h_sdpb]

    islands: Dict[str, Any] = {}
    for d, sl_list in ((24, d24_slices), (28, d28_slices)):
        sub = [r for r in slice_results if r["d_max"] == d]
        g_bnds = {r["obj_mode"]: r for r in sub if r["c_g10"] is None}
        rows, plo, phi = [], [], []
        for g10c in sl_list:
            rlo = next(r for r in sub if r["c_g10"] == g10c and r["obj_mode"] == "min_g01")
            rhi = next(r for r in sub if r["c_g10"] == g10c and r["obj_mode"] == "max_g01")
            feas = bool(rlo["feasible"] and rhi["feasible"] and rlo["bound"] is not None and rhi["bound"] is not None)
            rows.append({
                "g10_over_g00": g10c,
                "feasible": feas,
                "g01_min": rlo["bound"] if feas else None,
                "g01_max": rhi["bound"] if feas else None,
                "width": (rhi["bound"] - rlo["bound"]) if feas else None,
                "term_lo": rlo["terminateReason"],
                "term_hi": rhi["terminateReason"],
                "efm_minima_lo": rlo.get("efm_minima"),
                "efm_minima_hi": rhi.get("efm_minima"),
            })
            if feas:
                plo.append((g10c, rlo["bound"]))
                phi.append((g10c, rhi["bound"]))

        vs_row = next(r for r in rows if abs(r["g10_over_g00"] - round(vs_g10, 6)) < 1e-4)
        svs_row = next(r for r in rows if abs(r["g10_over_g00"] - signed_vs_g10) < 1e-4)
        vs_in = bool(vs_row["feasible"] and vs_row["g01_min"] - 1e-8 <= vs_g01 <= vs_row["g01_max"] + 1e-8)
        svs_in = bool(svs_row["feasible"] and svs_row["g01_min"] - 1e-8 <= signed_vs_g01 <= svs_row["g01_max"] + 1e-8)
        islands[str(d)] = {
            "d_max": d,
            "global_g10": [g_bnds["min_g10"]["bound"], g_bnds["max_g10"]["bound"]],
            "global_g01": [g_bnds["min_g01"]["bound"], g_bnds["max_g01"]["bound"]],
            "slices": rows,
            "island_area_g10_g01": _poly_area(plo, phi),
            "vs_strictly_inside": vs_in,
            "vs_slice_width": vs_row["width"],
            "signed_vs_lam2_strictly_inside": svs_in,
            "signed_vs_lam2_slice_width": svs_row["width"],
        }
        assert vs_in, f"VS failed inside check at d_max={d}: {vs_row}"
        assert svs_in, f"Signed-VS lam=2 failed inside check at d_max={d}: {svs_row}"

    out = {
        "benchmark_vs": {"g10_over_g00": vs_g10, "g01_over_g00": vs_g01},
        "benchmark_signed_vs_lam2": {"g10_over_g00": signed_vs_g10, "g01_over_g00": signed_vs_g01},
        "exp1a_110dps": res1a,
        "exp1b_high_dmax_512bit": islands,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    save_route1_w2_volume.remote(out)
    out_path = ART_DIR / "route1_wave2_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    raw_txt = out_path.read_text()
    assert "NaN" not in raw_txt and "Infinity" not in raw_txt, "NaN/Inf in route1 wave2 JSON!"

    print(f"\n=== Route 1 Wave 2 Complete ({out['elapsed_sec']:.1f}s) -> {out_path} ===", flush=True)
    for cr in res1a["exp1a_coon_exact_110dps"]:
        print(f"  [110dps Coon q={cr['q']:.2f}] sq_pass={cr['coon_sq_pass_n45']} first_t={cr['coon_sq_first_neg_t']} | klt_first_t={cr['coon_klt_first_neg_t']}")
    for ds, dd in islands.items():
        print(f"  [d_max={ds}] global_g10={dd['global_g10']} area={dd['island_area_g10_g01']:.4f} vs_w={dd['vs_slice_width']:.4f} svs_w={dd['signed_vs_lam2_slice_width']:.4f}")
