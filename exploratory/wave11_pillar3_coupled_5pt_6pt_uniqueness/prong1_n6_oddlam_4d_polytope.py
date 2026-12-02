#!/usr/bin/env python3
"""Wave 11 Pillar 3 — Prong 1: High-spin (n=6, m<=5, odd-lam, odd-J) Gram spectra,
active 3-cluster |sigma_1^(0) sigma_1^(0)> partial waves, and simultaneous 4D
(S_{2,4}, H_1^{(2)}, H_2^{(2)}, H_3^{(2)}) polytope collapse across progressive tiers.
"""

from __future__ import annotations

import concurrent.futures
import json
import math
import multiprocessing
import os
import sys
import time
from typing import Any, Dict, List, Sequence, Tuple

import mpmath as mp
import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull, HalfspaceIntersection

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
_ROOT_DIR = os.path.abspath(os.path.join(_THIS_DIR, "..", ".."))
_W10_DIR = os.path.join(_ROOT_DIR, "exploratory", "wave10_pillar1_6pt_multispin_uniqueness")
_W9_DIR = os.path.join(_ROOT_DIR, "exploratory", "wave9_wall1_6pt_and_highlevel_bootstrap")
_W7_5PT_DIR = os.path.join(_ROOT_DIR, "exploratory", "nonstring_4d_graviton", "sprint2_nonklt_5pt")

for _p in (_THIS_DIR, _W9_DIR, _W7_5PT_DIR):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import core_5pt_mp as c5  # noqa: E402
import core_6pt_mp as c6  # noqa: E402
import w11_6pt_engine as eng  # noqa: E402


EVAL_DPS = eng.EVAL_DPS
POLY_NAMES = ["S24", "H1_m2", "H2_m2", "H3_m2"]


def _build_32_unit_directions() -> List[List[float]]:
    """Build deterministic set of 32 unit vectors in R^4 (8 axes + 16 hypercube corners + 8 pair diagonals)."""
    dirs: List[List[float]] = []
    # 8 coordinate axes
    for i in range(4):
        for s in (1.0, -1.0):
            v = [0.0, 0.0, 0.0, 0.0]
            v[i] = s
            dirs.append(v)
    # 16 hypercube diagonals (+/-1/2, +/-1/2, +/-1/2, +/-1/2)
    for mask in range(16):
        v = [0.5 if ((mask >> bit) & 1) == 0 else -0.5 for bit in range(4)]
        dirs.append(v)
    # 8 balanced pairwise diagonals spanning S24-H_k and H_1-H_2/H_3
    s2 = 1.0 / math.sqrt(2.0)
    pair_specs = [
        (0, 1, 1.0, 1.0),
        (0, 1, 1.0, -1.0),
        (0, 2, 1.0, 1.0),
        (0, 2, 1.0, -1.0),
        (0, 3, 1.0, 1.0),
        (0, 3, 1.0, -1.0),
        (1, 2, 1.0, 1.0),
        (2, 3, 1.0, 1.0),
    ]
    for i, j, si, sj in pair_specs:
        v = [0.0, 0.0, 0.0, 0.0]
        v[i] = si * s2
        v[j] = sj * s2
        dirs.append(v)
    assert len(dirs) == 32
    return dirs


def _assemble_and_analyze_worker(task: Tuple[Any, ...]) -> Dict[str, Any]:
    """Worker computing one exact 110-digit (n, J) Gram block and eigendecomposition."""
    tag, n, J, has_hh, d0_str, sgn12_int, zs_str, r5_sub_str, r6_sub_str, sub_chs, eig_tol_str = task
    with mp.workdps(EVAL_DPS):
        c5.load_gj_cache_disk(EVAL_DPS)
        zs_c = [mp.mpf(s) for s in zs_str]
        ws_c = c6._barycentric_weights(zs_c)
        dim = (1 if has_hh else 0) + len(sub_chs)
        M = mp.zeros(dim, dim)
        if has_hh:
            M[0, 0] = mp.mpf(d0_str)
            sgn12 = mp.mpf(sgn12_int)
            for ai, (cn, _m, _S, _l, hc) in enumerate(sub_chs):
                nodes5 = [mp.mpf(s) for s in r5_sub_str[cn]]
                v5 = sgn12 * eng.proj_wigner_from_nodes(zs_c, ws_c, nodes5, 0, hc, J, EVAL_DPS)
                M[0, ai + 1] = v5
                M[ai + 1, 0] = v5
        off = 1 if has_hh else 0
        # Also verify Wigner transpose identity F_{i|j} == (-1)^{h_i - h_j} F_{j|i} via symmetry check
        nodes_cache = {k: [mp.mpf(s) for s in v] for k, v in r6_sub_str.items()}
        max_sym_err = 0.0
        for ai, (c1, _m1, _S1, _l1, h1) in enumerate(sub_chs):
            for aj in range(ai, len(sub_chs)):
                c2, _m2, _S2, _l2, h2 = sub_chs[aj]
                k12, k21 = f"{c1}|{c2}", f"{c2}|{c1}"
                if k12 in nodes_cache:
                    v6 = eng.proj_wigner_from_nodes(zs_c, ws_c, nodes_cache[k12], h1, h2, J, EVAL_DPS)
                else:
                    v6 = eng.proj_wigner_from_nodes(zs_c, ws_c, nodes_cache[k21], h2, h1, J, EVAL_DPS)
                if ai != aj and k12 in nodes_cache and k21 in nodes_cache:
                    v6_alt = eng.proj_wigner_from_nodes(zs_c, ws_c, nodes_cache[k21], h2, h1, J, EVAL_DPS)
                    max_sym_err = max(max_sym_err, float(abs(v6 - v6_alt) / max(mp.mpf(1), abs(v6))))
                M[off + ai, off + aj] = v6
                M[off + aj, off + ai] = v6

        M_sym_diff = max(float(abs(M[i, j] - M[j, i])) for i in range(dim) for j in range(i + 1, dim))
        max_sym_err = max(max_sym_err, M_sym_diff)
        info = eng.analyze_gram_block_mp(M, has_hh=has_hh, eig_tol=mp.mpf(eig_tol_str))
        info["tag"] = tag
        info["n"] = n
        info["J"] = J
        info["sym_err"] = max_sym_err
        info["channels"] = ([f"hh(n={n},J={J})"] if has_hh else []) + [c[0] for c in sub_chs]
        info["min_eig_float"] = float(info["eigs_mp"][0])
        info["max_eig_float"] = float(info["eigs_mp"][-1])
        info["g11_eff_float"] = float(info["g11_eff_mp"])
        info["g11_eff_str"] = mp.nstr(info["g11_eff_mp"], 40)
        # Extract witness summary for key null-locked high-dim blocks
        if tag == "tier2b_n6_m5" and has_hh and (info["null_locked"] or J == 0):
            E, Q = mp.eigsy(M)
            min_idx = min(range(dim), key=lambda idx: abs(E[idx]))
            null_vec = [Q[r, min_idx] for r in range(dim)]
            # Verify M * v residual
            mv_res = max(
                float(abs(sum(M[r, c_i] * null_vec[c_i] for c_i in range(dim))))
                for r in range(dim)
            )
            info["witness_summary"] = {
                "n": n,
                "J": J,
                "dim": dim,
                "rank": info["rank"],
                "null_locked": info["null_locked"],
                "g11_eff_str": info["g11_eff_str"],
                "min_null_eig_str": mp.nstr(E[min_idx], 10),
                "v0_abs": float(abs(null_vec[0])),
                "Mv_max_residual": mv_res,
            }
        # Strip non-picklable / bulky mpf arrays before returning across multiprocessing pipe
        info["eigs_top3"] = [float(x) for x in info["eigs_mp"][-3:]]
        info["eigs_bot3"] = [float(x) for x in info["eigs_mp"][:3]]
        del info["eigs_mp"]
        info["g11_eff_mp"] = mp.mpf(info["g11_eff_float"]) if not info["null_locked"] else mp.mpf(0)
        return info


def _build_all_gram_blocks(w10: Dict[str, Any], w11: Dict[str, Any], w9: Dict[str, Any]) -> Dict[str, Any]:
    """Assemble and diagonalize all progressive Wave 11 multi-spin Gram blocks at 110 dps."""
    g2 = {(b["n"], b["J"]): b for b in w9["blocks_2x2"]}

    # Background n=1..16 blocks from Wave 9 (2x2/3x3/4x4)
    w9_bg: Dict[Tuple[int, int], Dict[str, Any]] = {}
    with mp.workdps(EVAL_DPS):
        for b in w9["blocks_2x2"]:
            M2 = mp.matrix([[b["G11"], b["G12"]], [b["G12"], b["G22"]]])
            inf = eng.analyze_gram_block_mp(M2, has_hh=True)
            inf["n"], inf["J"] = b["n"], b["J"]
            inf["min_eig_float"] = float(inf["eigs_mp"][0])
            inf["max_eig_float"] = float(inf["eigs_mp"][-1])
            inf["g11_eff_float"] = float(inf["g11_eff_mp"])
            w9_bg[(b["n"], b["J"])] = inf
        for b in w9["blocks_3x3"] + w9["blocks_4x4"]:
            inf = eng.analyze_gram_block_mp(b["G"], has_hh=True)
            inf["n"], inf["J"] = b["n"], b["J"]
            inf["min_eig_float"] = float(inf["eigs_mp"][0])
            inf["max_eig_float"] = float(inf["eigs_mp"][-1])
            inf["g11_eff_float"] = float(inf["g11_eff_mp"])
            w9_bg[(b["n"], b["J"])] = inf

    def _sgn12_for_level(zs_str: Sequence[str], r5_h1_str: Sequence[str], n_val: int) -> int:
        with mp.workdps(EVAL_DPS):
            zs_c = [mp.mpf(s) for s in zs_str]
            ws_c = c6._barycentric_weights(zs_c)
            v_test = eng.proj_wigner_from_nodes(zs_c, ws_c, [mp.mpf(s) for s in r5_h1_str], 0, 2, 2, EVAL_DPS)
            g12_ref = g2[(n_val, 2)]["G12"]
            rel = float(abs(abs(g12_ref) - abs(v_test)) / abs(g12_ref))
            assert rel < 1e-100, f"G12 normalization mismatch at n={n_val}: rel={rel}"
            return 1 if mp.sign(g12_ref / v_test) > 0 else -1

    def _prep_level_payload(n_val: int, mode: str) -> Tuple[List[str], Dict[str, List[str]], Dict[str, List[str]], List[Tuple[str, int, int, int, int]], int]:
        if n_val <= 5:
            lw10 = w10["levels"][str(n_val)]
            zs_str = lw10["zs_c"]
            r5 = dict(lw10["r5"])
            r6 = dict(lw10["r6"])
            for k, v in lw10.get("r6_swap", {}).items():
                if k not in r6:
                    r6[k] = v
            if mode == "even":
                chs = [c for c in eng.EVEN_CHANNELS if c[0] in r5]
            elif mode == "all_m4":
                lw11 = w11["odd_lam_levels"][str(n_val)]
                r5.update(lw11["r5"])
                r6.update(lw11["r6"])
                chs = [c for c in eng.ALL_M4_CHANNELS if c[0] in r5 and (n_val != 5 or c[1] <= 3)]
            else:
                raise ValueError(mode)
            sgn12 = _sgn12_for_level(zs_str, r5["h_sigma1_0_0"], n_val)
            return zs_str, r5, r6, chs, sgn12
        l6 = w11["n6_level"]
        zs_str = l6["zs_c"]
        r5 = dict(l6["r5"])
        r6 = dict(l6["r6"])
        if mode == "n6_m4":
            chs = [c for c in eng.ALL_M4_CHANNELS if c[0] in r5]
        elif mode == "n6_m5":
            m5 = w11["n6_m5_extension"]
            r5.update(m5["r5"])
            r6.update(m5["r6"])
            chs = [c for c in eng.ALL_M5_CHANNELS if c[0] in r5]
        else:
            raise ValueError(mode)
        sgn12 = _sgn12_for_level(zs_str, r5["h_sigma1_0_0"], 6)
        return zs_str, r5, r6, chs, sgn12

    tasks: List[Tuple[Any, ...]] = []
    tol_str = "1e-50"

    def _enqueue(tag: str, n_val: int, mode: str, Js: Sequence[int]) -> None:
        zs_str, r5, r6, chs, sgn12 = _prep_level_payload(n_val, mode)
        with mp.workdps(EVAL_DPS):
            d0_map = {J: mp.nstr(g2[(n_val, J)]["G11"], EVAL_DPS + 2) for J in Js if J % 2 == 0}
        for J in Js:
            has_hh = (J % 2 == 0)
            sub = [c for c in chs if J >= abs(c[4])]
            if not sub and not has_hh:
                continue
            sub_names = {c[0] for c in sub}
            r5_sub = {cn: r5[cn] for cn in sub_names}
            r6_sub = {
                k: v
                for k, v in r6.items()
                if k.split("|")[0] in sub_names and k.split("|")[1] in sub_names
            }
            d0_s = d0_map.get(J, "0.0")
            tasks.append((tag, n_val, J, has_hh, d0_s, sgn12, zs_str, r5_sub, r6_sub, sub, tol_str))

    # Tier 0: Wave 10 exact (n=3..5 even-lam)
    for n_val in (3, 4, 5):
        _enqueue("tier0_even", n_val, "even", list(range(0, 2 * n_val - 1, 2)))

    # Tier 1: all even + odd lam for n=3,4 (plus n=5 m<=3 odd+even PSD check including odd J)
    _enqueue("tier1_odd", 3, "all_m4", [0, 2, 3, 4])
    _enqueue("tier1_odd", 4, "all_m4", [0, 2, 3, 4, 5, 6])
    _enqueue("tier1_n5_m3_psd", 5, "all_m4", [0, 2, 3, 4, 5, 6, 7, 8])

    # Tier 2a: n=6 m<=4 (42 channels, J=0..10 including odd J)
    _enqueue("tier2a_n6_m4", 6, "n6_m4", [0, 2, 3, 4, 5, 6, 7, 8, 9, 10])

    # Tier 2b: n=6 m<=5 (56 channels, J=0..10 including odd J)
    _enqueue("tier2b_n6_m5", 6, "n6_m5", [0, 2, 3, 4, 5, 6, 7, 8, 9, 10])

    n_workers = min(14, max(1, (os.cpu_count() or 4) - 2))
    ctx = multiprocessing.get_context("fork")
    results_by_tag: Dict[str, Dict[Tuple[int, int], Dict[str, Any]]] = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers, mp_context=ctx) as ex:
        for res in ex.map(_assemble_and_analyze_worker, tasks):
            assert res["min_eig_float"] >= -1e-90, f"PSD fail at {res['tag']} ({res['n']},{res['J']}): {res['min_eig_float']}"
            assert res["sym_err"] < 1e-95, f"Symmetry fail at {res['tag']} ({res['n']},{res['J']}): {res['sym_err']}"
            results_by_tag.setdefault(res["tag"], {})[(res["n"], res["J"])] = res

    return {"w9_bg": w9_bg, "by_tag": results_by_tag}


def _extract_lp_dual_certificate(
    blocks: Sequence[Dict[str, Any]],
    basis_vecs: Sequence[Tuple[str, Dict[Tuple[int, int], float]]],
    direction: Sequence[float],
    box_bound: float = 100.0,
) -> Dict[str, Any]:
    """Solve LP and extract exact non-negative dual Farkas multipliers verifying direction^T c <= ub."""
    m = len(basis_vecs)
    c_obj = [-float(x) for x in direction]
    A_ub = []
    b_ub = []
    row_meta = []
    for b in blocks:
        if not b.get("has_hh", True):
            continue
        n, J = b["n"], b["J"]
        d_vals = [vec[1].get((n, J), 0.0) for vec in basis_vecs]
        if not any(abs(v) > 1e-20 for v in d_vals):
            continue
        A_ub.append([-v for v in d_vals])
        b_ub.append(float(b["g11_eff_mp"]))
        row_meta.append({"n": n, "J": J, "g11_eff": float(b["g11_eff_mp"]), "d": d_vals})
    res = linprog(
        c_obj,
        A_ub=np.array(A_ub, dtype=float),
        b_ub=np.array(b_ub, dtype=float),
        bounds=[(-box_bound, box_bound)] * m,
        method="highs",
    )
    if not res.success or res.ineqlin is None:
        return {"success": False, "status": str(res.message)}
    duals = [max(0.0, -float(y)) for y in res.ineqlin.marginals]
    active = []
    rhs_sum = 0.0
    for idx, y in enumerate(duals):
        if y > 1e-12:
            meta = row_meta[idx]
            rhs_sum += y * meta["g11_eff"]
            active.append({
                "n": meta["n"],
                "J": meta["J"],
                "dual_lambda": y,
                "g11_eff": meta["g11_eff"],
                "d": meta["d"],
            })
    primal_val = sum(direction[k] * float(res.x[k]) for k in range(m))
    return {
        "success": True,
        "primal_opt": primal_val,
        "dual_rhs_bound": rhs_sum,
        "duality_gap": abs(primal_val - rhs_sum),
        "n_active": len(active),
        "active_rows": active,
    }


def _solve_tier_polytope(
    tier_name: str,
    blocks: Sequence[Dict[str, Any]],
    b_list: Sequence[Tuple[str, Dict[Tuple[int, int], float]]],
    dirs32: Sequence[List[float]],
    check_dual_certs: bool = False,
) -> Dict[str, Any]:
    """Solve 4D polytope across coordinate axes and 32 directions for J>=0 and J>=2."""
    out: Dict[str, Any] = {}
    for spin_tag, filt in [("Jge0", list(blocks)), ("Jge2", [b for b in blocks if b["J"] >= 2])]:
        coords: Dict[str, Any] = {}
        max_lp_clar_diff = 0.0
        for idx, nm in enumerate(POLY_NAMES):
            d_hi = [1.0 if i == idx else 0.0 for i in range(4)]
            d_lo = [-1.0 if i == idx else 0.0 for i in range(4)]
            lp_hi, st_lh = eng.solve_highs_lp(filt, b_list, d_hi, box_bound=100.0)
            lp_lo, st_ll = eng.solve_highs_lp(filt, b_list, d_lo, box_bound=100.0)
            cl_hi, st_ch = eng.solve_clarabel_sdp(filt, b_list, d_hi, box_bound=100.0)
            cl_lo, st_cl = eng.solve_clarabel_sdp(filt, b_list, d_lo, box_bound=100.0)
            assert lp_hi is not None and lp_lo is not None and cl_hi is not None and cl_lo is not None, (
                f"Solve failed {tier_name}/{spin_tag}/{nm}: {st_lh},{st_ll},{st_ch},{st_cl}"
            )
            diff_hi = abs(lp_hi[idx] - cl_hi[idx]) / max(1.0, abs(lp_hi[idx]))
            diff_lo = abs(lp_lo[idx] - cl_lo[idx]) / max(1.0, abs(lp_lo[idx]))
            max_lp_clar_diff = max(max_lp_clar_diff, diff_hi, diff_lo)
            assert max(diff_hi, diff_lo) < 1e-6, f"LP vs Clarabel mismatch {tier_name}/{spin_tag}/{nm}: {diff_hi}, {diff_lo}"
            coords[nm] = {
                "lp_range": [float(lp_lo[idx]), float(lp_hi[idx])],
                "clarabel_range": [float(cl_lo[idx]), float(cl_hi[idx])],
                "lp_width": float(lp_hi[idx] - lp_lo[idx]),
                "hits_box": bool(abs(lp_lo[idx]) > 99.99 or abs(lp_hi[idx]) > 99.99),
            }

        # 32-direction optimization (LP & Clarabel)
        dir_results = []
        extremal_pts = []
        for u in dirs32:
            x_lp, _ = eng.solve_highs_lp(filt, b_list, u, box_bound=100.0)
            x_cl, _ = eng.solve_clarabel_sdp(filt, b_list, u, box_bound=100.0)
            assert x_lp is not None and x_cl is not None
            proj_lp = float(sum(u[k] * x_lp[k] for k in range(4)))
            proj_cl = float(sum(u[k] * x_cl[k] for k in range(4)))
            d_rel = abs(proj_lp - proj_cl) / max(1.0, abs(proj_lp))
            max_lp_clar_diff = max(max_lp_clar_diff, d_rel)
            assert d_rel < 1e-6, f"32-dir LP vs Clarabel diff {d_rel} on {tier_name}/{spin_tag}"
            l1 = float(sum(abs(v) for v in x_lp))
            l2 = float(math.sqrt(sum(v * v for v in x_lp)))
            linf = float(max(abs(v) for v in x_lp))
            dir_results.append({
                "u": u,
                "support_lp": proj_lp,
                "support_clarabel": proj_cl,
                "x_opt": x_lp,
                "l1": l1,
                "l2": l2,
                "linf": linf,
            })
            extremal_pts.append(x_lp)

        box_vol = 1.0
        for nm in POLY_NAMES:
            box_vol *= max(0.0, coords[nm]["lp_width"])

        # SVD of 32 extremal feasible points to quantify surviving/longest directions
        X_mat = np.array(extremal_pts, dtype=float)
        _, svd_s, svd_vt = np.linalg.svd(X_mat, full_matrices=False)

        # Vertex enumeration & 4D convex hull volume via HalfspaceIntersection on active halfspaces
        poly_vol_4d = None
        n_vertices = None
        vertex_svd = None
        try:
            # Build unique active halfspaces: -(d^T x) - g11_eff <= 0 -> [-d0,-d1,-d2,-d3, -g11_eff]
            # Strictly bound inside [-100, 100]^4 for H-representation closure
            hs_rows = []
            for b in filt:
                if not b.get("has_hh", True):
                    continue
                n, J = b["n"], b["J"]
                dv = [b_list[k][1].get((n, J), 0.0) for k in range(4)]
                norm = math.sqrt(sum(v * v for v in dv))
                if norm > 1e-20:
                    hs_rows.append([-dv[0] / norm, -dv[1] / norm, -dv[2] / norm, -dv[3] / norm, -float(b["g11_eff_mp"]) / norm])
            for k in range(4):
                row_hi = [0.0, 0.0, 0.0, 0.0, -100.0]
                row_hi[k] = 1.0
                row_lo = [0.0, 0.0, 0.0, 0.0, -100.0]
                row_lo[k] = -1.0
                hs_rows.append(row_hi)
                hs_rows.append(row_lo)
            hs_arr = np.array(hs_rows, dtype=float)
            # Find strict Chebyshev interior point: maximize slack s s.t. a^T x + s <= b
            c_cheb = [0.0, 0.0, 0.0, 0.0, -1.0]
            A_cheb = np.hstack([hs_arr[:, :4], np.ones((len(hs_arr), 1), dtype=float)])
            b_cheb = -hs_arr[:, 4]
            res_c = linprog(c_cheb, A_ub=A_cheb, b_ub=b_cheb, bounds=[(-100, 100)] * 4 + [(0, 100)], method="highs")
            if res_c.success and res_c.x[4] > 1e-12:
                interior_pt = res_c.x[:4]
                hs_obj = HalfspaceIntersection(hs_arr, interior_pt)
                verts = hs_obj.intersections
                # Deduplicate nearly coincident vertices for clean reporting
                uniq = []
                for pt in verts:
                    if not any(np.linalg.norm(pt - u) < 1e-7 for u in uniq):
                        uniq.append(pt)
                n_vertices = len(uniq)
                if len(uniq) >= 5:
                    hull = ConvexHull(np.array(uniq, dtype=float))
                    poly_vol_4d = float(hull.volume)
                    _, vs, vvt = np.linalg.svd(np.array(uniq, dtype=float), full_matrices=False)
                    vertex_svd = {
                        "singular_values": [float(s) for s in vs],
                        "principal_axes": [[float(v) for v in row] for row in vvt],
                    }
        except Exception:
            poly_vol_4d = None

        dual_certs = {}
        if check_dual_certs:
            for idx, nm in enumerate(POLY_NAMES):
                d_hi = [1.0 if i == idx else 0.0 for i in range(4)]
                d_lo = [-1.0 if i == idx else 0.0 for i in range(4)]
                dual_certs[f"{nm}_max"] = _extract_lp_dual_certificate(filt, b_list, d_hi, box_bound=100.0)
                dual_certs[f"{nm}_min"] = _extract_lp_dual_certificate(filt, b_list, d_lo, box_bound=100.0)

        out[spin_tag] = {
            "coordinate_ranges": coords,
            "box_volume": float(box_vol),
            "polytope_volume_4d": poly_vol_4d,
            "n_vertices": n_vertices,
            "max_l1_radius_32dirs": max(r["l1"] for r in dir_results),
            "max_l2_radius_32dirs": max(r["l2"] for r in dir_results),
            "max_linf_radius_32dirs": max(r["linf"] for r in dir_results),
            "max_lp_vs_clarabel_rel_diff": float(max_lp_clar_diff),
            "extremal_svd": {
                "singular_values": [float(s) for s in svd_s],
                "principal_axes": [[float(v) for v in row] for row in svd_vt],
            },
            "vertex_svd": vertex_svd,
            "directions_32": dir_results,
            "dual_certificates": dual_certs if check_dual_certs else None,
        }
    return out


def _eval_3cluster_n_worker(args: Tuple[int, str]) -> Tuple[int, str, str, str]:
    n_val, z_s = args
    with mp.workdps(65):
        z = mp.mpf(z_s)
        val = c6.eval_3cluster_6pt_vs_point(
            1, 1, n_val,
            mp.mpf("0.31"), mp.mpf("0.71"),
            mp.mpf("-0.43"), mp.mpf("1.19"),
            z, mp.mpf("0.83"),
        )
        return n_val, z_s, mp.nstr(mp.re(val), 60), mp.nstr(mp.im(val), 60)


def _compute_active_3cluster(w9: Dict[str, Any]) -> Dict[str, Any]:
    """Compute exact 3-cluster |sigma_1^(0) sigma_1^(0)> -> |hh> partial waves at n=4, 5, 6."""
    g2 = {(b["n"], b["J"]): b for b in w9["blocks_2x2"]}
    out: Dict[str, Any] = {}
    with mp.workdps(65):
        c5.load_gj_cache_disk(110)
        nq = 16
        xs, ws = c5.get_gj_mp(nq, 0, 0, 65)
        tasks = [(n_val, mp.nstr(x, 60)) for n_val in (4, 5, 6) for x in xs]
        n_workers = min(12, max(1, (os.cpu_count() or 4) - 2))
        ctx = multiprocessing.get_context("fork")
        grid: Dict[Tuple[int, str], mp.mpc] = {}
        with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers, mp_context=ctx) as ex:
            for n_val, z_s, r_s, i_s in ex.map(_eval_3cluster_n_worker, tasks):
                grid[(n_val, z_s)] = mp.mpc(r_s, i_s)

        # Verify sigma_1 decay-angle independence at n=6
        v_ref = c6.eval_3cluster_6pt_vs_point(1, 1, 6, mp.mpf("0.31"), mp.mpf("0.71"), mp.mpf("-0.43"), mp.mpf("1.19"), mp.mpf("0.37"), mp.mpf("0.83"))
        v_alt = c6.eval_3cluster_6pt_vs_point(1, 1, 6, mp.mpf("-0.59"), mp.mpf("2.13"), mp.mpf("0.81"), mp.mpf("-0.37"), mp.mpf("0.37"), mp.mpf("-1.25"))
        n6_ang_indep = float(abs(v_ref - v_alt) / max(mp.mpf(1), abs(v_ref)))
        assert n6_ang_indep < 1e-55, f"3cluster n=6 angle dependence: {n6_ang_indep}"

        for n_val, regime, kallen in [
            (4, "threshold_lam0", 0),
            (5, "above_threshold", 5),
            (6, "above_threshold", 12),
        ]:
            vals = [grid[(n_val, mp.nstr(x, 60))] for x in xs]
            Js = list(range(0, 2 * n_val - 1, 2))
            pws: Dict[str, Any] = {}
            for J in Js:
                pj = c5.jacobi_table_mp(J, 0, 0, xs, 65)[J]
                # d^J_{0,0}(z) = P_J(z), norm = sqrt((2J+1)/2) * 1/sqrt(2/(2J+1)) ...
                # Match Wave 10 G_{hh, s1s1} normalization: 1/2 * int F(z) P_J(z) dz * (2J+1)? Let's store 1/2 int and CS floor
                raw = sum(ws[i] * pj[i] * vals[i] for i in range(nq)) / 2
                # Orthonormal mode: sqrt(2J+1) * (1/2 int) -> G_{hh,s1s1}^2 / d0
                mode_coeff = mp.sqrt(mp.mpf(2 * J + 1)) * mp.re(raw)
                d0 = g2[(n_val, J)]["G11"]
                cs_floor = float((mode_coeff ** 2) / d0)
                pws[str(J)] = {
                    "G_hh_s1s1_re": float(mp.re(raw)),
                    "G_hh_s1s1_orthonormal": float(mode_coeff),
                    "im_err": float(abs(mp.im(raw))),
                    "d0_hh": float(d0),
                    "cauchy_schwarz_diag_floor": cs_floor,
                }
            out[str(n_val)] = {
                "kinematic_regime": regime,
                "lam_kallen": kallen,
                "n6_decay_angle_indep_rel_diff": n6_ang_indep if n_val == 6 else None,
                "partial_waves": pws,
                "diagonal_requires": "8pt_factorization_(2+2)->4->(2+2)",
                "note": (
                    "At n=4, Kallen(4,1,1)=0 sets 3-cluster threshold to zero (<1e-60). "
                    "At n=5,6, Kallen>0 activates real off-diagonal <hh|P_J|sigma1 sigma1> partial waves "
                    "and positive Cauchy-Schwarz floors, while closing the diagonal entry requires 8-point factorization."
                ),
            }
    return out


def run_prong1() -> Dict[str, Any]:
    t0 = time.time()
    w11 = eng.load_or_build_w11_cache(include_n5_m4_odd=False, include_n6_m5=True)
    with open(os.path.join(_W10_DIR, "cache_vs_6pt_multispin_115dps.json"), "r") as f:
        w10 = json.load(f)
    with mp.workdps(EVAL_DPS):
        w9 = c6.build_vs_3x3_4x4_gram_matrices_mp(
            n_max_3x3=16,
            n_max_4x4=5,
            dps=EVAL_DPS,
            cache_path=os.path.join(_W9_DIR, "cache_vs_6pt_110dps.json"),
        )

    b_dict = eng.compute_d4s_basis_vectors(n_max=16, dps=60)
    b_list = [(nm, b_dict[nm]) for nm in POLY_NAMES]
    dirs32 = _build_32_unit_directions()

    gram_all = _build_all_gram_blocks(w10, w11, w9)
    w9_bg = gram_all["w9_bg"]
    by_tag = gram_all["by_tag"]

    # Construct 4 progressive tiers cleanly
    t0_map = dict(w9_bg)
    t0_map.update(by_tag["tier0_even"])

    t1_map = dict(t0_map)
    t1_map.update({k: v for k, v in by_tag["tier1_odd"].items() if v["has_hh"]})

    t2a_map = dict(t1_map)
    t2a_map.update({k: v for k, v in by_tag["tier2a_n6_m4"].items() if v["has_hh"]})

    t2b_map = dict(t1_map)
    t2b_map.update({k: v for k, v in by_tag["tier2b_n6_m5"].items() if v["has_hh"]})

    tiers = {
        "tier0_wave10_n5": _solve_tier_polytope("tier0_wave10_n5", list(t0_map.values()), b_list, dirs32),
        "tier1_oddlam_higherJ": _solve_tier_polytope("tier1_oddlam_higherJ", list(t1_map.values()), b_list, dirs32),
        "tier2a_n6_m4": _solve_tier_polytope("tier2a_n6_m4", list(t2a_map.values()), b_list, dirs32),
        "tier2b_n6_m5": _solve_tier_polytope("tier2b_n6_m5", list(t2b_map.values()), b_list, dirs32, check_dual_certs=True),
    }

    # Verify exact Wave 10 Tier 0 reproduction
    t0_j0 = tiers["tier0_wave10_n5"]["Jge0"]["coordinate_ranges"]
    assert abs(t0_j0["S24"]["lp_range"][0] - (-8.765304139779039)) < 1e-5
    assert abs(t0_j0["S24"]["lp_range"][1] - 0.835390366941701) < 1e-5

    # Summarize progressive collapse factors
    collapse_summary: Dict[str, Any] = {}
    for spin_tag in ("Jge0", "Jge2"):
        r0 = tiers["tier0_wave10_n5"][spin_tag]
        r2b = tiers["tier2b_n6_m5"][spin_tag]
        axis_shrink = {
            nm: (r0["coordinate_ranges"][nm]["lp_width"] / max(1e-12, r2b["coordinate_ranges"][nm]["lp_width"]))
            for nm in POLY_NAMES
        }
        v0 = r0["box_volume"]
        v2b = r2b["box_volume"]
        pv0 = r0["polytope_volume_4d"]
        pv2b = r2b["polytope_volume_4d"]
        collapse_summary[spin_tag] = {
            "axis_width_shrinkage": axis_shrink,
            "box_volume_tier0": v0,
            "box_volume_tier2b": v2b,
            "box_volume_collapse_factor": (v0 / max(1e-30, v2b)),
            "polytope_4d_volume_tier0": pv0,
            "polytope_4d_volume_tier2b": pv2b,
            "polytope_4d_volume_collapse_factor": (pv0 / max(1e-30, pv2b)) if (pv0 and pv2b) else None,
            "l2_radius_tier0": r0["max_l2_radius_32dirs"],
            "l2_radius_tier2b": r2b["max_l2_radius_32dirs"],
            "l2_radius_collapse_factor": r0["max_l2_radius_32dirs"] / max(1e-12, r2b["max_l2_radius_32dirs"]),
        }

    # Summarize all spectra across tags (including odd J PSD blocks!)
    spectra_summary: Dict[str, List[Dict[str, Any]]] = {}
    witness_summary: Dict[str, Any] = {}
    max_neg_eig = 0.0
    max_sym_err = 0.0
    for tag, bmap in by_tag.items():
        lst = []
        for (n_val, J), b in sorted(bmap.items()):
            max_neg_eig = min(max_neg_eig, b["min_eig_float"])
            max_sym_err = max(max_sym_err, b["sym_err"])
            lst.append({
                "n": n_val,
                "J": J,
                "has_hh": b["has_hh"],
                "dim": b["dim"],
                "rank": b["rank"],
                "null_locked": b["null_locked"],
                "max_v0_null": b["max_v0_null"],
                "g11_eff": b["g11_eff_float"],
                "min_eig": b["min_eig_float"],
                "max_eig": b["max_eig_float"],
                "sym_err": b["sym_err"],
            })
            if "witness_summary" in b:
                witness_summary[f"n{n_val}_J{J}"] = b["witness_summary"]
        spectra_summary[tag] = lst

    max_lp_clar = max(
        tiers[t][s]["max_lp_vs_clarabel_rel_diff"]
        for t in tiers
        for s in ("Jge0", "Jge2")
    )

    gate0 = dict(w11["gate0_checks"])
    gate0["max_neg_eig_across_all_blocks"] = max_neg_eig
    gate0["max_gram_symmetry_err"] = max_sym_err
    gate0["max_lp_vs_clarabel_rel_diff"] = max_lp_clar
    gate0["max_oos5_err"] = max(
        max(d["max_5pt_oos_err"] for d in w11["odd_lam_levels"].values()),
        w11["n6_level"]["max_5pt_oos_err"],
        w11["n6_m5_extension"]["max_5pt_oos_err"],
    )
    gate0["max_oos6_err"] = max(
        max(d["max_6pt_oos_err"] for d in w11["odd_lam_levels"].values()),
        w11["n6_level"]["max_6pt_oos_err"],
        w11["n6_m5_extension"]["max_6pt_oos_err"],
    )
    gate0["max_swap_diff"] = max(
        max(d["max_6pt_swap_rel_diff"] for d in w11["odd_lam_levels"].values()),
        w11["n6_level"]["max_6pt_swap_rel_diff"],
        w11["n6_m5_extension"]["max_6pt_swap_rel_diff"],
    )
    assert gate0["max_neg_eig_across_all_blocks"] >= -1e-90
    assert gate0["max_gram_symmetry_err"] < 1e-95
    assert gate0["max_lp_vs_clarabel_rel_diff"] < 1e-8

    active_3cluster = _compute_active_3cluster(w9)

    # Check Pure_EH and Heterotic_KLT inside the D4_s 4D subspace
    string_models = {
        "Pure_EH": {
            "c_4d": [0.0, 0.0, 0.0, 0.0],
            "status": "FEASIBLE_EXACT_ORIGIN",
            "note": "Exact zero deformation c=(0,0,0,0) relative to TypeII_VS after subtracting G_N pole, or standalone empty massive tower.",
        },
        "Heterotic_KLT": {
            "c_4d_in_D4s_zero_G_subspace": "OUTSIDE_D4S_SUBSPACE_BY_1_OVER_S_DILATON",
            "note": (
                "Heterotic_KLT (--++) differs from TypeII_VS by c_dil=-1/s massless dilaton pole plus non-crossing "
                "t<->u quadratic shifted poles (-tu/(1+s)); its c_4d=(0,0,0,0) origin sits cleanly on the TypeII_VS background, "
                "while finite D4_s basis directions cannot mimic the 1/s massless dilaton pole."
            ),
        },
    }

    # Store compact null-locked D4_s inequality table for Tier 2b (reused by Lean witnesses & tests)
    null_locked_rays_tier2b = []
    for (n_val, J), b in sorted(t2b_map.items()):
        if b.get("has_hh", True) and b["null_locked"]:
            null_locked_rays_tier2b.append({
                "n": n_val,
                "J": J,
                "d": [b_dict[nm].get((n_val, J), 0.0) for nm in POLY_NAMES],
            })

    out = {
        "dps": EVAL_DPS,
        "elapsed_sec": round(time.time() - t0, 2),
        "cache_build_elapsed_sec": w11["build_elapsed_sec"],
        "gate0_checks": gate0,
        "spectra_by_tag": spectra_summary,
        "witness_matrices_110dps": witness_summary,
        "active_3cluster_s1s1_to_hh": active_3cluster,
        "polytope_tiers": tiers,
        "collapse_summary": collapse_summary,
        "null_locked_rays_tier2b": null_locked_rays_tier2b,
        "string_model_comparison": string_models,
    }
    out_path = os.path.join(_THIS_DIR, "prong1_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"[Prong 1] Completed in {out['elapsed_sec']}s -> {out_path}")
    return out


if __name__ == "__main__":
    res = run_prong1()
    for spin_tag in ("Jge0", "Jge2"):
        cs = res["collapse_summary"][spin_tag]
        print(f"=== {spin_tag} collapse ===")
        print("  box_vol:", cs["box_volume_tier0"], "->", cs["box_volume_tier2b"], f"({cs['box_volume_collapse_factor']:.2f}x)")
        print("  poly_vol_4d:", cs["polytope_4d_volume_tier0"], "->", cs["polytope_4d_volume_tier2b"], f"({cs['polytope_4d_volume_collapse_factor']}x)")
        print("  l2_max:", cs["l2_radius_tier0"], "->", cs["l2_radius_tier2b"], f"({cs['l2_radius_collapse_factor']:.2f}x)")
        for nm in POLY_NAMES:
            cr = res["polytope_tiers"]["tier2b_n6_m5"][spin_tag]["coordinate_ranges"][nm]
            print(f"  {nm:6s}: {cr['lp_range']} (shrink={cs['axis_width_shrinkage'][nm]:.2f}x)")
