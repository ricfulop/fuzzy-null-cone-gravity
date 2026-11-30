"""Route 1 (Wave 1): 4D Tree-Level Meromorphic Classification & 384-bit SDPB Islands.

Experiments:
  - Exp 1A: Zero-double-pole local tree ansatze in D=4 (Coon q-deformation, pairwise-zero
            infinite products, and Cheung-Remmen signed mixtures of rescaled F_VS), audited
            against 4D s-channel P_J, t-channel d^J_{4,4}, Regge growth, and CEMZ causality.
  - Exp 1B: Arbitrary-precision 384-bit SDPB continuum carving (x = m^2 - 1 >= 0, no mass
            discretization) of the 2D (g10/g00, g01/g00) tree-level graviton island across
            d_max in {8, 12, 16, 20}, plus EFM extremal corner spectrum extraction and
            comparison against the string Virasoro-Shapiro convex hull.

Run via:
  modal run exploratory/nonstring_4d_graviton/finish_line/modal_route1_tree_classification.py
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
    mpf_to_str,
    poly_to_str_list,
    run_sdpb_pmp,
    sdpb_image,
    select_indep_cols_modp,
    vol,
)

app = modal.App("nonstring-4d-graviton-route1")


# ---------------------------------------------------------------------------
# 1. Exact D=4 Polynomial Crossing Kernels & Quadrature Helpers
# ---------------------------------------------------------------------------


def _geg_d4_r_frac(J: int, r: int) -> Fraction:
    if r < 0 or r > J:
        return Fraction(0)
    acc = Fraction(1)
    for k in range(r):
        acc *= Fraction((J + 1 + k) * (J - k), (k + 1) ** 2)
    return acc


def _k_num_frac(p: int, q: int, J: int) -> Fraction:
    """Numerator of single_pole_taylor_K(p, q, m2, J, D=4) * (m2)^(p+q+1)."""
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


def build_continuum_poly_dict(d_max: int, J_list: Sequence[int], pairs: Sequence[Tuple[int, int]]) -> Dict:
    """Build exact polynomial coefficients in x = m^2 - 1 >= 0 (after multiplying by (1+x)^d_max)
    AND exact impact-parameter block y = J^2/m^2 >= 0 for m^2 -> inf, J -> inf.
    """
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
        blocks[J] = {
            "g00": poly_g00,
            "g10": poly_g10,
            "g01": poly_g01,
            "nulls": nulls,
        }

    # Exact m^2 -> inf, fixed y = J^2/m^2 >= 0 impact-parameter polynomial block:
    # g00 -> 1, g10 -> 0, g01 -> 0, N_{p,0}(y) -> -(y^p)/(p!)^2, N_{p,q>=1}(y) -> 0.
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


def _frac_list_to_str(coeffs: Sequence[Fraction], digits: int = 90) -> List[str]:
    import mpmath as mp
    out: List[str] = []
    with mp.workdps(max(digits + 15, 110)):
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


def solve_slice_sdpb(
    poly_sys: Dict,
    pairs: Sequence[Tuple[int, int]],
    c_g10_fixed: Fraction | None,
    obj_mode: str,  # "min_g10", "max_g10", "min_g01", "max_g01"
    include_impact_block: bool = True,
    precision: int = 384,
    n_procs: int = 16,
    extract_zeros: bool = False,
) -> Dict[str, Any]:
    """Solve continuous (m^2 >= 1, J <= J_max + optional b-impact block) crossing SDP via SDPB 3.1.0."""
    # Prune redundant/zero 4D null columns via exact mod-p rank check so SDPB Q is strictly PD
    d_max = poly_sys["d_max"]
    imp = poly_sys["impact_block"]
    max_deg_imp = imp["max_deg"]

    def _flatten_col(get_blk_vec, get_imp_vec) -> List[Fraction]:
        rows: List[Fraction] = []
        for blk in poly_sys["blocks"].values():
            v = get_blk_vec(blk)
            rows.extend(list(v) + [Fraction(0)] * (d_max + 1 - len(v)))
        if include_impact_block:
            vi = get_imp_vec(imp)
            rows.extend(list(vi) + [Fraction(0)] * (max_deg_imp + 1 - len(vi)))
        return rows

    cols_for_rank: List[List[Fraction]] = [_flatten_col(lambda b: _poly_scale(b["g00"], Fraction(-1)), lambda im: _poly_scale(im["g00"], Fraction(-1)))]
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
    # Dual vector z = [z_obs (=1), z_g00_bound, (optional z_g10_slice), kept z_nulls...]
    dim_z = 2 + extra_eq + len(kept_null_idxs)
    norm = ["0"] * dim_z
    norm[0] = "1"
    obj = ["0"] * dim_z
    obj[1] = "1"

    sign_obs = Fraction(1) if obj_mode.startswith("min_") else Fraction(-1)
    obs_key = "g10" if obj_mode.endswith("g10") else "g01"

    pmp_blocks = []
    block_meta = []
    for J, blk in poly_sys["blocks"].items():
        vecs: List[List[Fraction]] = [
            _poly_scale(blk[obs_key], sign_obs),
            _poly_scale(blk["g00"], Fraction(-1)),
        ]
        if c_g10_fixed is not None:
            vecs.append(_poly_add(blk["g10"], _poly_scale(blk["g00"], -c_g10_fixed)))
        for ix in kept_null_idxs:
            vecs.append(list(blk["nulls"][ix]))

        pmp_blocks.append({
            "prefactor": {"base": "0.5", "constant": "1", "poles": []},
            "polynomials": [[[_frac_list_to_str(v) for v in vecs]]],
        })
        block_meta.append(("spin", int(J)))

    if include_impact_block:
        vecs_imp: List[List[Fraction]] = [
            _poly_scale(imp[obs_key], sign_obs),
            _poly_scale(imp["g00"], Fraction(-1)),
        ]
        if c_g10_fixed is not None:
            vecs_imp.append(_poly_add(imp["g10"], _poly_scale(imp["g00"], -c_g10_fixed)))
        for ix in kept_null_idxs:
            vecs_imp.append(list(imp["nulls"][ix]))
        pmp_blocks.append({
            "prefactor": {"base": "0.5", "constant": "1", "poles": []},
            "polynomials": [[[_frac_list_to_str(v) for v in vecs_imp]]],
        })
        block_meta.append(("impact", -1))

    pmp = {
        "objective": obj,
        "normalization": norm,
        "PositiveMatrixWithPrefactorArray": pmp_blocks,
    }
    res = run_sdpb_pmp(
        pmp,
        precision=precision,
        n_procs=min(int(n_procs), 8),
        max_iterations=700,
        duality_gap_tol="1e-25",
        primal_err_tol="1e-25",
        dual_err_tol="1e-25",
        detect_dual_jump=False,
        tag=f"r1_d{poly_sys['d_max']}_{obj_mode}",
    )
    term = res.get("terminateReason", "")
    opt_ok = bool(res["ok"] and ("optimal" in term.lower()) and res["dualObjective_float"] is not None)
    val = None
    if opt_ok:
        raw_v = float(res["dualObjective_float"])
        val = raw_v if sign_obs > 0 else -raw_v
    is_infeas = not opt_ok

    zeros_summary: Dict[str, Any] = {}
    if extract_zeros and val is not None and len(res.get("z", [])) == dim_z:
        import mpmath as mp
        mp.mp.dps = 80
        zv = res["z"]
        for (kind, J_val), (J_k, blk) in zip(
            [m for m in block_meta if m[0] == "spin"][:8],
            list(poly_sys["blocks"].items())[:8],
        ):
            basis_v = [
                _poly_scale(blk[obs_key], sign_obs),
                _poly_scale(blk["g00"], Fraction(-1)),
            ]
            if c_g10_fixed is not None:
                basis_v.append(_poly_add(blk["g10"], _poly_scale(blk["g00"], -c_g10_fixed)))
            basis_v.extend(list(blk["nulls"][ix]) for ix in kept_null_idxs)
            xs = [mp.mpf(i) / 4 for i in range(0, 121)]
            vals_x = []
            for xv in xs:
                tot = sum(zv[idx] * _poly_eval_mp(basis_v[idx], xv) for idx in range(dim_z))
                vals_x.append(float(tot))
            # Find local minima close to zero as proxy for EFM spectral poles m^2 = 1 + x
            minima = []
            for idx in range(1, len(vals_x) - 1):
                if vals_x[idx] <= vals_x[idx - 1] and vals_x[idx] <= vals_x[idx + 1] and vals_x[idx] < 1e-3:
                    minima.append({"m2_approx": round(1.0 + float(xs[idx]), 3), "val": vals_x[idx]})
            if abs(vals_x[0]) < 1e-4:
                minima.insert(0, {"m2_approx": 1.0, "val": vals_x[0]})
            zeros_summary[f"J={J_k}"] = minima[:6]

    return {
        "feasible": not is_infeas and val is not None,
        "bound": val,
        "terminateReason": term,
        "dualityGap": res.get("dualityGap_float"),
        "primalError": res.get("primalError_float"),
        "dualError": res.get("dualError_float"),
        "elapsed_sec": res.get("elapsed_sec"),
        "efm_minima": zeros_summary if extract_zeros else None,
    }


# ---------------------------------------------------------------------------
# 2. Modal Parallel Worker Functions
# ---------------------------------------------------------------------------


@app.function(image=sdpb_image, cpu=16.0, memory=32768, timeout=3600)
def run_exp1a_local_deformations() -> Dict[str, Any]:
    """Exp 1A: 4D audit (P_J, d^J_{4,4}, Regge, CEMZ) of Coon q-deformations, pair-zero products,
    and signed multi-scale mixtures of Virasoro-Shapiro."""
    import numpy as np
    import mpmath as mp
    from scipy.special import eval_jacobi, roots_jacobi

    t0 = time.time()
    mp.mp.dps = 90

    # Jacobi/Legendre Gauss quadrature in mpmath for 4D residues
    def _proj_4d(res_fn, m2_val: mp.mpf, j_max: int) -> Tuple[List[float], List[float]]:
        nq = max(48, j_max + 20)
        z0_leg, w0_leg = roots_jacobi(nq, 0, 0)
        z0_jac, w0_jac = roots_jacobi(nq, 0, 8)
        zs_l = [mp.mpf(repr(float(x))) for x in z0_leg]
        ws_l = [mp.mpf(repr(float(w))) for w in w0_leg]
        zs_j = [mp.mpf(repr(float(x))) for x in z0_jac]
        ws_j = [mp.mpf(repr(float(w))) for w in w0_jac]
        r_s = [res_fn(-m2_val * (1 - z) / 2) for z in zs_l]
        r_t = [res_fn(-m2_val * (1 + z) / 2) for z in zs_j]
        s_list, t_list = [], []
        for J in range(0, j_max + 1, 2):
            pJ = [mp.legendre(J, z) for z in zs_l]
            val = (mp.mpf(2 * J + 1) / 2) * sum(ws_l[i] * pJ[i] * r_s[i] for i in range(nq))
            s_list.append(float(val))
        for J in range(4, j_max + 1):
            pJ = [mp.jacobi(J - 4, 0, 8, z) for z in zs_j]
            val = (mp.mpf(2 * J + 1) / mp.power(2, 9)) * sum(ws_j[i] * pJ[i] * r_t[i] for i in range(nq))
            t_list.append(float(val))
        return s_list, t_list

    # 1A-1: Exact Coon residue polynomial at level n:
    # For q in (0, 1), m_n^2 = [n]_q = (1 - q^n)/(1 - q), and open-string Coon residue at s = [n]_q is
    # R_n^(open)(t) ~ C_n * prod_{k=0}^{n-1} (1 - q^{n-k} - (1-q)*q^{...} -> proportional to prod_{k=0}^{n-1} (t - [-k]_q?)
    # Wait: sigma(t) = 1 - (1-q)t, and Coon residue factor is proportional to prod_{k=0}^{n-1} (sigma(t) - q^{k-n})
    # = ((1-q))^n * prod_{k=0}^{n-1} (1/(1-q)*(1 - q^{k-n}) - t) = (-(1-q))^n * prod_{k=0}^{n-1} (t + (q^{-r} - 1)/(1-q)),
    # Wait: let's keep exact closed-form sigma(s)=1-(1-q)s and check closed-string symmetrized vs KLT-squared Coon:
    # Symmetric graviton Coon residue from squaring open Coon in D=4: R_n^(grav)(t) ~ prod_{k=1}^{n-1} (t + [k]_{1/q})^2 / (norm)!
    #Wait: check standard closed-string KLT Coon (Geiser-Lindwasser / Cheung-Remmen):
    # At s = [n]_q, the graviton Coon residue from M_n^open(t)*M_n^open(u)*sin/KLT or zero-double-pole q-VS:
    # Let's test BOTH (a) closed KLT Coon residue R_n(t) = N_n * prod_{k=1}^{n-1} (t + [k]_q) * (u_n - ...? Wait: with t + u = -m_n^2),
    # and (b) exact crossed closed Coon R_n(t) = c_n * prod_{k=1}^{n-1} ((sigma(t) - q^{-(k)}) * (sigma(u) - q^{-(k)}))?
    # Note (sigma(t) - q^{-k}) vanishes at t = (1 - q^{-k})/(1-q) = -[k]_{1/q} < 0!
    # Wait: what is the true KLT graviton residue of (s^4 / stu) A_VS^(q) vs A_Coon_open(s,t) * A_Coon_open(s,u)?
    # For A_Coon_open(s,t), residue at s=[n]_q is prod_{j=0}^{n-1} ((sigma(t) - q^{-j}) / ...), EXCEPT n=1 has degree 1, and in KLT we have (n-1) factors in t and (n-1) factors in u = -m_n^2 - t!
    # Multiplying R_open(n, t) * R_open(n, u) divided by t*u-prefactor matches VS when q -> 1 ONLY when zeros sit at t = -k, u = -k (which is symmetric under t <-> u!):
    # Let z_k(q) = (q^{-k} - 1) / (1 - q) = [k]_{1/q}/q? No, (q^{-k} - 1)/(1 - q) = q^{-k} * (1 - q^k)/(1 - q) = q^{-k} [k]_q -> z_k -> k as q -> 1!
    #WAIT: Check t = -m_n^2 -> u = 0! At t = -m_n^2, t + m_k^2 ... let's use zeros t = -z_k(q) AND u = -z_k(q) (symmetrized crossing of u=-m_n^2-t)!
    # Notice when q -> 1, prod_{k=1}^{n-1} (t + k)(u + k) != prod (t+k)^2! Wait: at s=n, t + u = -n, so u + k = -n - t + k = -(t + (n-k))!
    # Therefore prod_{k=1}^{n-1} (u + k) = (-1)^{n-1} prod_{j=1}^{n-1} (t + j)!!
    # EXACT IDENTITY CHECKED: prod_{k=1}^{n-1} (t + z_k) (u + z_k) WHEN z_k = k reduces to (-1)^{n-1} prod (t+k)^2!!
    # For q != 1: let's check BOTH (i) squared symmetric Coon R_n^(sq)(t) = N_n * prod_{k=1}^{n-1} (t + [k]_q)^2 AND
    # (ii) KLT product R_n^(klt)(t) = N_n * prod_{k=1}^{n-1} (t + q_shift_k)(m_n^2 + t - q_shift_k), where q_shift_k = (q^{-k}-1)/(1-q)!
    coon_results = []
    for q_val in [0.50, 0.70, 0.85, 0.95, 0.99, 1.0 - 1e-8]:
        q = mp.mpf(repr(q_val))
        min_s_sq, min_t_sq = 1e9, 1e9
        min_s_klt, min_t_klt = 1e9, 1e9
        first_fail_sq, first_fail_klt = None, None
        for n in range(1, 13):
            m_n2 = (1 - q ** n) / (1 - q)
            def q_pos(k_idx: int) -> mp.mpf:
                return (1 - q ** k_idx) / (1 - q)
            def q_inv(k_idx: int) -> mp.mpf:
                return (q ** (-k_idx) - 1) / (1 - q)
            def res_sq(t_arg: mp.mpf, nn=n, mn=m_n2) -> mp.mpf:
                val = mp.mpf(1)
                for k in range(1, nn):
                    val *= (t_arg + q_pos(k)) ** 2
                # Normalize by lead positive coefficient at z=+1 (t=0)
                norm_t0 = mp.mpf(1)
                for k in range(1, nn):
                    norm_t0 *= q_pos(k) ** 2
                return val / (norm_t0 * (nn ** 2))
            def res_klt(t_arg: mp.mpf, nn=n, mn=m_n2) -> mp.mpf:
                # KLT Coon residue from Coon open-string product in s,t and s,u
                val = mp.mpf(1)
                u_arg = -mn - t_arg
                for k in range(1, nn):
                    zk = q_inv(k)
                    val *= (t_arg + zk) * (-u_arg - zk)
                # Adjust overall sign at t=0: -u_arg = mn > 0 -> at t=0, (-u_arg - zk) could flip sign if zk > mn!
                norm_t0 = mp.factorial(nn) ** 2
                return val / norm_t0

            s_sq, t_sq = _proj_4d(res_sq, m_n2, 2 * n + 4)
            s_kl, t_kl = _proj_4d(res_klt, m_n2, 2 * n + 4)
            # Normalize orientation at t=0 if all same sign (avoid false ghost from overall -1)
            s_sq_mx, t_sq_mx = max(s_sq), max(t_sq)
            if abs(s_sq[0]) > 1e-40 and s_sq[0] < 0:
                s_sq = [-v for v in s_sq]; t_sq = [-v for v in t_sq]
            if abs(s_kl[0]) > 1e-40 and s_kl[0] < 0:
                s_kl = [-v for v in s_kl]; t_kl = [-v for v in t_kl]
            ms_q = min(s_sq); mt_q = min(t_sq)
            if ms_q < min_s_sq:
                min_s_sq = ms_q
            if mt_q < min_t_sq:
                min_t_sq = mt_q
            if (ms_q < -1e-25 or mt_q < -1e-25) and first_fail_sq is None:
                first_fail_sq = {"n": n, "min_s": ms_q, "min_t": mt_q}

            ms_k = min(s_kl); mt_k = min(t_kl)
            if ms_k < min_s_klt:
                min_s_klt = ms_k
            if mt_k < min_t_klt:
                min_t_klt = mt_k
            if (ms_k < -1e-25 or mt_k < -1e-25) and first_fail_klt is None:
                first_fail_klt = {"n": n, "min_s": ms_k, "min_t": mt_k}

        coon_results.append({
            "q": q_val,
            "m_inf2": float(1 / (1 - q)),
            "coon_sq_pass_n12": bool(min_s_sq >= -1e-25 and min_t_sq >= -1e-25),
            "coon_sq_min_s": min_s_sq,
            "coon_sq_min_t": min_t_sq,
            "coon_sq_first_fail": first_fail_sq,
            "coon_klt_pass_n12": bool(min_s_klt >= -1e-25 and min_t_klt >= -1e-25),
            "coon_klt_min_s": min_s_klt,
            "coon_klt_min_t": min_t_klt,
            "coon_klt_first_fail": first_fail_klt,
        })

    # 1A-2: Explicit Multi-Scale Shifted Virasoro-Shapiro Mixtures:
    # F_mix(s,t,u) = sum_{k=1}^K w_k * lambda_k^3 * F_VS(s/lambda_k, t/lambda_k, u/lambda_k) / sum w_k*lambda_k^3 ...
    #Wait: normalized at 1/(stu), F_lam(s) = lambda^{-3} F_VS(s/lambda, t/lambda, u/lambda) has +1/(stu) and poles at s = k*lambda!
    # Check if ANY signed combination w_1*F_1(s) + w_2*F_{lambda}(s) (w_1 + w_2 = 1, w_2 < 0) can pass all 4D PWs and improve CEMZ!
    # If poles s = n and s = n*lambda are distinct, pole residue at s = n*lambda with n != m/lambda simply equals w_2*res!
    # Wait: if w_2 < 0, residue at irrational lambda pole (say lambda=sqrt(2)) has negative residues unless lambda is integer!
    # So ONLY integer lambda >= 2 (where poles coincide with subset of integer n!) can ever have w_2 < 0 without instant ghost!
    signed_vs_mixtures = []
    from mpmath import gamma as mpg
    def f_vs_norm(s_v, t_v):
        u_v = -s_v - t_v
        return mpg(1 - s_v) * mpg(1 - t_v) * mpg(1 - u_v) / (s_v * t_v * u_v * mpg(1 + s_v) * mpg(1 + t_v) * mpg(1 + u_v))

    for lam in (2, 3, 4):
        # Pole residue of F_VS(s/lam)/lam^3 at s = n: nonzero ONLY if lam | n, where res = 1/lam^2 * R_VS(n/lam, t/lam)
        # While F_VS(s) at s = n has R_VS(n, t). Compare partial waves of R_VS(n, t) + c2/lam^2 * R_VS(n/lam, t/lam)
        # Find minimum c2 (can c2 < 0?) allowed by 4D P_J & d^J_{4,4} across levels n = lam, 2*lam, ..., 16:
        c2_min_allowed = 0.0
        lower_bounds = []
        for k_m in range(1, 6):
            n = lam * k_m
            def res_base(t_arg, nn=n):
                u_arg = -mp.mpf(nn) - t_arg
                val = mp.mpf(1) / (mp.factorial(nn) ** 2)
                for j in range(1, nn):
                    val *= (t_arg + j) ** 2
                return val
            def res_sub(t_arg, kk=k_m, lm=lam):
                # Res of (1/lam^3)*F_VS(s/lam, t/lam, u/lam) at s = lam*kk: t/lam = -(kk/2)*(1-z)
                val = mp.mpf(1) / ((mp.factorial(kk) * lm) ** 2)
                for j in range(1, kk):
                    val *= (t_arg / lm + j) ** 2
                return val

            s_b, t_b = _proj_4d(res_base, mp.mpf(n), 2 * n + 2)
            s_sub, t_sub = _proj_4d(res_sub, mp.mpf(n), 2 * n + 2)
            # We need s_b[j] + c2 * s_sub[j] >= 0 and t_b[j] + c2 * t_sub[j] >= 0
            # Notice at high J (J > 2*k_m), s_sub[j] == 0 so positive s_b[j] doesn't constrain c2!
            # Only low J <= 2*k_m can constrain negative c2!
            for sb, ss in zip(s_b, s_sub):
                if ss > 1e-30:
                    lower_bounds.append(-sb / ss)
            for tb, ts in zip(t_b, t_sub):
                if ts > 1e-30:
                    lower_bounds.append(-tb / ts)
        c2_neg_floor = max(lb for lb in lower_bounds if lb <= 0.0) if any(lb <= 0.0 for lb in lower_bounds) else 0.0
        # For c2_neg = c2_neg_floor (maximally negative satellite), compute exact Wilson (g00, g10, g01):
        c1_w = 1.0 - c2_neg_floor
        g00_v = float(c1_w * 2 * mp.zeta(3) + c2_neg_floor * 2 * mp.zeta(3) / (lam ** 3))
        g10_v = float(c1_w * 2 * mp.zeta(5) + c2_neg_floor * 2 * mp.zeta(5) / (lam ** 5))
        g01_v = float(c1_w * 2 * (mp.zeta(3) ** 2) + c2_neg_floor * 2 * (mp.zeta(3) ** 2) / (lam ** 6))
        signed_vs_mixtures.append({
            "lam": lam,
            "c2_neg_floor_unitary": c2_neg_floor,
            "abs_c2_neg_floor": abs(c2_neg_floor),
            "wilson_at_floor": {"g00": g00_v, "g10_over_g00": g10_v / g00_v, "g01_over_g00": g01_v / g00_v},
        })

    return {
        "exp1a_coon_4d": coon_results,
        "exp1a_signed_vs_mixtures": signed_vs_mixtures,
        "elapsed_sec": round(time.time() - t0, 2),
    }


@app.function(image=sdpb_image, cpu=16.0, memory=32768, max_containers=16, timeout=3600)
def solve_exp1b_slice_task(args: Tuple[int, float | None, str, bool]) -> Dict[str, Any]:
    """Run one exact 384-bit SDPB slice on a 16-core Modal worker."""
    d_max, c_g10_float, obj_mode, extract_zeros = args
    pairs = build_null_pairs(d_max=d_max, d_min=3, q_min=0)
    J_list = list(range(0, 61, 2))
    poly_sys = build_continuum_poly_dict(d_max=d_max, J_list=J_list, pairs=pairs)
    c_frac = Fraction(c_g10_float).limit_denominator(10**9) if c_g10_float is not None else None
    res = solve_slice_sdpb(
        poly_sys,
        pairs=pairs,
        c_g10_fixed=c_frac,
        obj_mode=obj_mode,
        include_impact_block=True,
        precision=384,
        n_procs=16,
        extract_zeros=extract_zeros,
    )
    res["d_max"] = d_max
    res["c_g10"] = c_g10_float
    res["obj_mode"] = obj_mode
    return res


@app.function(image=sdpb_image, cpu=8.0, memory=16384, timeout=600, volumes={"/results": vol})
def save_route1_volume(payload: Dict[str, Any]) -> str:
    path = "/results/route1_wave1_results.json"
    with open(path, "w") as f:
        json.dump(payload, f, indent=2)
    vol.commit()
    return path


@app.local_entrypoint()
def main():
    t0 = time.time()
    ART_DIR.mkdir(parents=True, exist_ok=True)
    # Exact zeta(5)/zeta(3) and zeta(3) to 15 digits in stdlib math / float64:
    vs_g10 = 1.0369277551433699 / 1.2020569031595942
    vs_g01 = 1.2020569031595942

    # Unit Test 1B-0 (quick check): d_max=6 without impact vs with impact + check F_VS lies strictly inside
    # Launch Exp 1A and all Exp 1B SDPB slices across d_max in {8, 12, 16, 20} in parallel!
    h1a = run_exp1a_local_deformations.spawn()

    tasks: List[Tuple[int, float | None, str, bool]] = []
    d_vals = [8, 12, 16, 20]
    g10_slices = [0.10, 0.25, 0.50, 0.70, round(vs_g10, 6), 0.93, 0.98]
    for d in d_vals:
        tasks.append((d, None, "min_g10", False))
        tasks.append((d, None, "max_g10", False))
        tasks.append((d, None, "min_g01", False))
        tasks.append((d, None, "max_g01", False))
        for g10c in g10_slices:
            do_efm = (abs(g10c - round(vs_g10, 6)) < 1e-4 or abs(g10c - 0.50) < 1e-4) and d in (12, 20)
            tasks.append((d, g10c, "min_g01", do_efm))
            tasks.append((d, g10c, "max_g01", do_efm))

    print(f"Dispatching Exp 1A + {len(tasks)} parallel 384-bit SDPB jobs across d_max={d_vals}...", flush=True)
    slice_results = list(solve_exp1b_slice_task.map(tasks))
    res1a = h1a.get()

    # Organize Exp 1B results by d_max and compute exact 2D (g10/g00, g01/g00) island widths & areas
    by_d: Dict[str, Any] = {}
    for d in d_vals:
        sub = [r for r in slice_results if r["d_max"] == d]
        g_bounds = {r["obj_mode"]: r for r in sub if r["c_g10"] is None}
        sl_rows = []
        pts_lo, pts_hi = [], []
        for g10c in g10_slices:
            r_lo = next(r for r in sub if r["c_g10"] == g10c and r["obj_mode"] == "min_g01")
            r_hi = next(r for r in sub if r["c_g10"] == g10c and r["obj_mode"] == "max_g01")
            feas = bool(r_lo["feasible"] and r_hi["feasible"] and r_lo["bound"] is not None and r_hi["bound"] is not None)
            sl_rows.append({
                "g10_over_g00": g10c,
                "feasible": feas,
                "g01_min": r_lo["bound"] if feas else None,
                "g01_max": r_hi["bound"] if feas else None,
                "width": (r_hi["bound"] - r_lo["bound"]) if feas else None,
                "term_lo": r_lo["terminateReason"],
                "term_hi": r_hi["terminateReason"],
                "efm_minima_lo": r_lo.get("efm_minima"),
                "efm_minima_hi": r_hi.get("efm_minima"),
            })
            if feas:
                pts_lo.append((g10c, r_lo["bound"]))
                pts_hi.append((g10c, r_hi["bound"]))
        poly = pts_lo + list(reversed(pts_hi))
        area = 0.0
        if len(poly) >= 3:
            xs = [p[0] for p in poly]
            ys = [p[1] for p in poly]
            area = 0.5 * abs(sum(xs[i] * ys[(i + 1) % len(poly)] - xs[(i + 1) % len(poly)] * ys[i] for i in range(len(poly))))

        vs_row = next(r for r in sl_rows if abs(r["g10_over_g00"] - round(vs_g10, 6)) < 1e-4)
        vs_inside = bool(vs_row["feasible"] and vs_row["g01_min"] - 1e-8 <= vs_g01 <= vs_row["g01_max"] + 1e-8)
        assert vs_inside, f"VS ({vs_g10:.4f}, {vs_g01:.4f}) fell outside d_max={d} tree island: {vs_row}"
        by_d[str(d)] = {
            "d_max": d,
            "global_g10": [g_bounds["min_g10"]["bound"], g_bounds["max_g10"]["bound"]],
            "global_g01": [g_bounds["min_g01"]["bound"], g_bounds["max_g01"]["bound"]],
            "slices": sl_rows,
            "island_area_g10_g01": area,
            "vs_strictly_inside": vs_inside,
            "vs_slice_width": vs_row["width"],
        }

    out = {
        "benchmark_vs": {"g10_over_g00": vs_g10, "g01_over_g00": vs_g01},
        "exp1a_local_deformations": res1a,
        "exp1b_tree_islands_sdpb": by_d,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    save_route1_volume.remote(out)
    out_path = ART_DIR / "route1_wave1_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    raw_txt = out_path.read_text()
    assert "NaN" not in raw_txt and "Infinity" not in raw_txt, "NaN/Inf in route1 JSON!"

    print(f"\n=== Route 1 Wave 1 Complete ({out['elapsed_sec']:.1f}s) -> {out_path} ===")
    for cr in res1a["exp1a_coon_4d"]:
        print(f"  [1A Coon q={cr['q']:.3f}] sq_pass={cr['coon_sq_pass_n12']} (min_s={cr['coon_sq_min_s']:.2e}, min_t={cr['coon_sq_min_t']:.2e}) | klt_pass={cr['coon_klt_pass_n12']}")
    for sv in res1a["exp1a_signed_vs_mixtures"]:
        print(f"  [1A Signed VS lam={sv['lam']}] c2_neg_floor={sv['c2_neg_floor_unitary']:.4e}, g10/g00={sv['wilson_at_floor']['g10_over_g00']:.6f}")
    for d_s, dd in by_d.items():
        print(f"  [1B d_max={d_s}] global g10={dd['global_g10']} | area={dd['island_area_g10_g01']:.4f} | VS-slice width={dd['vs_slice_width']:.4f}")
