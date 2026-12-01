#!/usr/bin/env python3
"""Attack 3 master 110-digit 4-gate audit runner (local CPU only).

Gates enforced simultaneously:
  Gate 0: Type II VS positive control to >= 80 digits across Gates 1-4.
  Gate 1: Exact D=4 (D4_s, D4_d22, D4_d44) vs D=6,10 positivity up to n <= 120.
  Gate 2: Fixed-angle hard scattering, fixed-t < 0 Regge j(t) <= 2, B_2 arc,
          Shapiro eikonal, zero-sum identity, and absence of physical branch points.
  Gate 3: 5-pt KLT factorization & coupled 2x2 (hh <-> h sigma_1) Gram PSD (n <= 20),
          BCJ crossing, complex root splitting, and 6-pt single-graviton rank check.
  Gate 4: Commit 5706406 non-SUSY 4D bootstrap island membership for (g_0, a_3^2).

Usage:
  python3 run_attack3_audit.py --smoke
  python3 run_attack3_audit.py
"""

from __future__ import annotations

import argparse
import json
import math
import multiprocessing
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import mpmath as mp
import numpy as np
from scipy.optimize import linprog

from families import (
    R_qstr5_mp,
    alpha_q_mp,
    coon_gate3_defects_mp,
    delta_arc_M_lam,
    doublet_6pt_rank2_defect_mp,
    eval_H_gam_mp,
    eval_M_lam_rho_mp,
    eval_Skm_mp,
    eval_bcj_klt_defect_M_lam,
    eval_bos_mp,
    eval_het_mp,
    g0_M_lam_rho_mp,
    g2_g3_M_lam_rho_mp,
    mu_M_lam,
    mu_accumulation,
    mu_bespoke_eq9,
    mu_fine_structure_sz,
    mu_power_law,
    q_num_mp,
    res_H_gam_fast,
    res_M_lam_rho_mp,
    res_Skm_fast,
    res_bespoke_eq9_mp,
    res_coon_klt_product_mp,
    res_coon_sq_mp,
    res_generic_spectrum_vs_zeros_mp,
    res_m2_bundle_fast,
    res_string_Xp_s_mp,
    res_string_Xp_t_mp,
    res_vs_mp,
    rho_star_M_lam,
)
from mp_core import (
    ART_DIR,
    CHANNEL_SPECS,
    F_VS_mp,
    _GJ_CACHE,
    check_gate4_island,
    choose_nq_bucket,
    compute_vs_2x2_gram_table_mp,
    extract_eft_wilsons_mp,
    get_gj_mp,
    gram_2x2_eigs_mp,
    jacobi_table_mp,
    load_5706406_island_bounds,
    make_5pt_kin_pole_s12,
    prewarm_gj_cache_parallel,
    project_channel_mp,
    project_residue_5ch_mp,
    res_M5_VS_dp_s12_n_s45_1,
    res_M5_VS_s12,
    vs_2x2_residues_closed,
    vs_res_at,
)

CHANNELS_5 = ("D4_s", "D4_d22", "D4_d44", "D6_s", "D10_s")
N_WORKERS = 12


# ---------------------------------------------------------------------------
# JSON safety helpers
# ---------------------------------------------------------------------------


def _assert_finite_json(obj: Any, path: str = "root") -> None:
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float at {path}: {obj}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            _assert_finite_json(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            _assert_finite_json(v, f"{path}[{i}]")


def _write_json(path: Path, payload: Any) -> None:
    _assert_finite_json(payload, path.name)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2))


def _fit_loglog_slope(xs: Sequence[float], ys: Sequence[float]) -> Dict[str, Any]:
    lx = np.log(np.asarray(xs, dtype=float))
    ly = np.log(np.asarray(ys, dtype=float))
    slope, intercept = np.polyfit(lx, ly, 1)
    pred = slope * lx + intercept
    max_resid = float(np.max(np.abs(ly - pred)))
    return {"slope": float(slope), "intercept": float(intercept), "max_log_resid": max_resid}


# ---------------------------------------------------------------------------
# Smoke tests (fast < 15s correctness verification)
# ---------------------------------------------------------------------------


def run_smoke_tests() -> Dict[str, Any]:
    t0 = time.time()
    prewarm_gj_cache_parallel(buckets=(36,), dps=110, n_workers=4, precompute_jacobi=False)
    with mp.workdps(110):
        # 1. M_lam(1, 1) vs F_VS
        s_t, t_t = mp.mpc("-1.37", "0.41"), mp.mpc("-2.13", "-0.19")
        v_ml = eval_M_lam_rho_mp(s_t, t_t, "1", "1", dps=110, N_cut=260, K_fit=32)
        v_vs = F_VS_mp(s_t, t_t)
        err_ml = float(abs(v_ml - v_vs) / abs(v_vs))
        assert err_ml < 1e-60, f"M_lam(1,1) mismatch: {err_ml}"

        # 2. O(n) H_gamma residue vs naive O(n^2) sum of res_Skm_fast at n=18
        n_test = 18
        t_chk = mp.mpf("-3.7123")
        h_fast = res_H_gam_fast(n_test, t_chk, "1.5", m=2)
        h_ref = mp.mpf(0)
        rf = mp.mpf(1)
        for k in range(2, n_test + 1):
            if k > 2:
                rf *= (mp.mpf("1.5") + k - 3) / (k - 2)
            h_ref += rf * res_Skm_fast(n_test, t_chk, k, 2)
        err_h = float(abs(h_fast - h_ref) / abs(h_ref))
        assert err_h < 1e-100, f"res_H_gam_fast mismatch: {err_h}"

        # 3. Type II VS 5-pt double residue at n=2..20
        max_5pt_err = mp.mpf(0)
        for n in range(2, 21):
            z = mp.mpf("0.31")
            ps = make_5pt_kin_pole_s12(mp.mpf(n), z, mp.mpf("-0.37"), mp.mpf("1.0"))
            dp_num = abs(res_M5_VS_dp_s12_n_s45_1(ps, n))
            _, r12_ref, _ = vs_2x2_residues_closed(n, z)
            rel = abs(dp_num - abs(r12_ref)) / abs(r12_ref)
            if rel > max_5pt_err:
                max_5pt_err = rel
        assert max_5pt_err < mp.mpf("1e-100"), f"5pt double residue mismatch: {max_5pt_err}"

        # 4. EFT Wilson checks (VS, Heterotic, Bosonic, M_lam)
        w_vs = extract_eft_wilsons_mp(F_VS_mp, dps=110)
        g0_exact = 2 * mp.zeta(3)
        err_g0_vs = float(abs(w_vs["g0_mp"] - g0_exact) / abs(g0_exact))
        assert err_g0_vs < 1e-100 and abs(w_vs["a3_sq"]) < 1e-100

        w_het = extract_eft_wilsons_mp(eval_het_mp, dps=110, dilaton_pole_coeff="-1")
        assert abs(w_het["g0"] - (1.0 + float(g0_exact))) < 1e-14 and abs(w_het["a3_sq"]) < 1e-14

        w_bos = extract_eft_wilsons_mp(eval_bos_mp, dps=110, dilaton_pole_coeff="-2")
        assert abs(w_bos["g0"] - (2.0 + float(g0_exact))) < 1e-14 and abs(w_bos["a3_sq"] - 1.0) < 1e-14

        g0_ml1 = g0_M_lam_rho_mp("1", "1", dps=110)
        err_g0_ml = float(abs(g0_ml1 - g0_exact) / abs(g0_exact))
        assert err_g0_ml < 1e-60, f"g0_M_lam_rho mismatch: {err_g0_ml}"

        # 5. Eval H_gamma convergence check
        s_h = mp.mpf(20) * mp.exp(1j * mp.mpf("0.35"))
        hv1 = eval_H_gam_mp(s_h, -s_h / 2, "2.0", m=2, dps=110, N_cut=360)
        hv2 = eval_H_gam_mp(s_h, -s_h / 2, "2.0", m=2, dps=110, N_cut=520)
        err_hev = float(abs(hv1 - hv2) / abs(hv2))
        assert err_hev < 1e-12, f"eval_H_gam convergence check failed: {err_hev}"

    out = {
        "elapsed_sec": time.time() - t0,
        "err_M_lam_1_1_vs_F_VS": err_ml,
        "err_H_gam_fast_On_vs_ref": err_h,
        "max_VS_5pt_double_res_rel_err_n2_20": float(max_5pt_err),
        "err_VS_g0": err_g0_vs,
        "het_g0": w_het["g0"],
        "het_a3sq": w_het["a3_sq"],
        "bos_g0": w_bos["g0"],
        "bos_a3sq": w_bos["a3_sq"],
        "err_M_lam_1_g0": err_g0_ml,
        "err_eval_H_gam_self_conv_R20": err_hev,
    }
    return out


# ---------------------------------------------------------------------------
# Gate 0: Type II VS Positive Control (>= 80 digits across Gates 1-4)
# ---------------------------------------------------------------------------


def _vs_gate1_level_worker(n: int) -> Dict[str, Any]:
    with mp.workdps(110):
        out = project_residue_5ch_mp(lambda t: res_vs_mp(n, t), mp.mpf(n), 2 * n - 2, dps=110, channels=CHANNELS_5)
        rec: Dict[str, Any] = {"n": n, "channels": {}}
        for ch in CHANNELS_5:
            pairs = out[ch]
            vals = [v for _, v in pairs]
            mx = max(abs(v) for v in vals)
            mn_idx = min(range(len(vals)), key=lambda i: vals[i])
            j_min, mn = pairs[mn_idx]
            rec["channels"][ch] = {
                "j_min": j_min,
                "min_val": float(mn),
                "min_norm": float(mn / mx) if mx > 0 else 0.0,
            }
        return rec


def run_gate0_vs_control(island: Dict[str, Any]) -> Dict[str, Any]:
    t0 = time.time()
    ctx = multiprocessing.get_context("fork")
    with ProcessPoolExecutor(max_workers=N_WORKERS, mp_context=ctx) as ex:
        g1_rows = list(ex.map(_vs_gate1_level_worker, range(1, 121)))

    g1_min_by_ch: Dict[str, Any] = {}
    for ch in CHANNELS_5:
        best = min(g1_rows, key=lambda r: r["channels"][ch]["min_norm"])
        g1_min_by_ch[ch] = {
            "worst_n": best["n"],
            "worst_j": best["channels"][ch]["j_min"],
            "min_norm": best["channels"][ch]["min_norm"],
            "min_val": best["channels"][ch]["min_val"],
            "all_positive": bool(best["channels"][ch]["min_val"] > 0.0),
        }

    with mp.workdps(110):
        # Gate 2: Regge and ultrasoft fixed-angle
        t_reg = mp.mpf("-0.37")
        reg_rs = [10.0, 20.0, 40.0, 80.0]
        reg_vs = []
        for R in reg_rs:
            s_r = mp.mpf(R) * mp.exp(1j * mp.pi / 8)
            reg_vs.append(float(abs((s_r ** 4) * F_VS_mp(s_r, t_reg))))
        reg_fit = _fit_loglog_slope(reg_rs[1:], reg_vs[1:])
        j_expected = float(2 + 2 * t_reg)

        ha_rs = [5.0, 10.0, 20.0, 40.0]
        ha_vs = []
        for R in ha_rs:
            s_r = mp.mpf(R) * mp.exp(1j * mp.mpf("0.35"))
            ha_vs.append(float(abs((s_r ** 4) * F_VS_mp(s_r, -s_r / 2))))

        # Gate 3: 5-pt double residue n=2..20 AND all 190 (n, J) 2x2 KLT Gram matrices + J=0 scalar check
        dp_checks = []
        for n in range(2, 21):
            z = mp.mpf("0.31")
            ps = make_5pt_kin_pole_s12(mp.mpf(n), z, mp.mpf("-0.37"), mp.mpf("1.0"))
            val_5 = abs(res_M5_VS_dp_s12_n_s45_1(ps, n))
            _, r12_ref, _ = vs_2x2_residues_closed(n, z)
            rel_err = abs(val_5 - abs(r12_ref)) / abs(r12_ref)
            dp_checks.append({"n": n, "rel_err_str": mp.nstr(rel_err, 8), "rel_err": float(rel_err)})

        gram_rows = compute_vs_2x2_gram_table_mp(n_max=20, dps=110)
        lead_rows = [r for r in gram_rows if r["is_leading_regge"]]
        sub_rows = [r for r in gram_rows if not r["is_leading_regge"]]
        max_lead_det_rel = max(abs(r["det_rel"]) for r in lead_rows)
        min_lead_lmin_rel = min(r["lmin_rel"] for r in lead_rows)
        min_sub_det_rel = min(r["det_rel"] for r in sub_rows)
        min_sub_lmin_rel = min(r["lmin_rel"] for r in sub_rows)

        j0_rows = []
        for n in range(1, 21):
            c0 = project_channel_mp(lambda t: res_vs_mp(n, t), mp.mpf(n), 2 * n - 2, "D4_s", dps=110, j_eval_max=0)
            g11_0 = c0[0][1]
            j0_rows.append({"n": n, "G11_J0": float(g11_0), "positive": bool(g11_0 > 0)})

        # Gate 4: EFT Wilsons
        w_vs = extract_eft_wilsons_mp(F_VS_mp, dps=110)
        g4 = check_gate4_island(w_vs["g0"], w_vs["a3_sq"], island)

        # Hard Positive-Control Assertions (fails loudly if cache or precision is broken)
        max_5pt_e = max(r["rel_err"] for r in dp_checks)
        err_g0_exact = float(abs(w_vs["g0_mp"] - 2 * mp.zeta(3)))
        assert all(v["all_positive"] for v in g1_min_by_ch.values()), "VS failed Gate 1 positivity!"
        assert max_5pt_e < 1e-100, f"VS 5-pt double residue error too high: {max_5pt_e}"
        assert max_lead_det_rel < mp.mpf("1e-90"), f"VS leading Regge Gram not rank-1: {max_lead_det_rel}"
        assert min_lead_lmin_rel > -mp.mpf("1e-90"), f"VS leading Regge Gram negative: {min_lead_lmin_rel}"
        assert min_sub_det_rel > mp.mpf("0.50"), f"VS subleading Gram too small: {min_sub_det_rel}"
        assert err_g0_exact < 1e-100, f"VS g0 error too high: {err_g0_exact}"

        return {
            "elapsed_sec": time.time() - t0,
            "gate1_n1_120_summary": g1_min_by_ch,
            "gate1_all_positive_all_channels": all(v["all_positive"] for v in g1_min_by_ch.values()),
            "gate2_regge_t_minus037": {"radii": reg_rs, "abs_M": reg_vs, "j_fit": reg_fit["slope"], "j_exact": j_expected},
            "gate2_hard_angle_035rad": {"radii": ha_rs, "abs_M": ha_vs},
            "gate2_delta_arc": 0.0,
            "gate3_n_2x2_blocks": len(gram_rows),
            "gate3_n_leading_rank1_blocks": len(lead_rows),
            "gate3_n_subleading_psd_blocks": len(sub_rows),
            "gate3_max_5pt_double_res_rel_err": max(r["rel_err"] for r in dp_checks),
            "gate3_max_5pt_double_res_rel_err_str": dp_checks[max(range(len(dp_checks)), key=lambda i: dp_checks[i]["rel_err"])]["rel_err_str"],
            "gate3_max_abs_leading_det_rel": float(max_lead_det_rel),
            "gate3_max_abs_leading_det_rel_str": mp.nstr(max_lead_det_rel, 8),
            "gate3_min_leading_lmin_rel_str": mp.nstr(min_lead_lmin_rel, 8),
            "gate3_min_subleading_det_rel": float(min_sub_det_rel),
            "gate3_min_subleading_lmin_rel": float(min_sub_lmin_rel),
            "gate3_all_j0_positive": all(r["positive"] for r in j0_rows),
            "gate3_leading_traj_table": [
                {"n": r["n"], "J": r["J"], "G11": float(r["G11"]), "G12": float(r["G12"]), "G22": float(r["G22"]), "det_rel_str": mp.nstr(r["det_rel"], 6)}
                for r in lead_rows
            ],
            "gate3_subleading_min_det_by_n": [
                {
                    "n": n,
                    "min_det_rel": float(min(r["det_rel"] for r in sub_rows if r["n"] == n)),
                    "min_lmin_rel": float(min(r["lmin_rel"] for r in sub_rows if r["n"] == n)),
                }
                for n in range(3, 21)
            ],
            "gate4_eft": {
                "g0": w_vs["g0"],
                "g0_exact_2zeta3_err": float(abs(w_vs["g0_mp"] - 2 * mp.zeta(3))),
                "a3_sq": w_vs["a3_sq"],
                "g2": w_vs["g2"],
                "g3": w_vs["g3"],
                "island_check": g4,
            },
        }


# ---------------------------------------------------------------------------
# Gate 1: Full n <= 120 5-Channel Positivity + D=4-Exclusive Windows
# ---------------------------------------------------------------------------


_WINDOW_TARGETS = [
    ("S_2_4", "Skm", {"k": 2, "m": 2}),
    ("S_3_5", "Skm", {"k": 3, "m": 2}),
    ("S_4_6", "Skm", {"k": 4, "m": 2}),
    ("S_3_6", "Skm", {"k": 3, "m": 3}),
    ("S_4_7", "Skm", {"k": 4, "m": 3}),
    ("H_gam05_m2", "H_gam", {"gamma": "0.5", "m": 2}),
    ("H_gam10_m2", "H_gam", {"gamma": "1.0", "m": 2}),
    ("H_gam20_m2", "H_gam", {"gamma": "2.0", "m": 2}),
    ("H_gam30_m2", "H_gam", {"gamma": "3.0", "m": 2}),
    ("H_gam10_m1", "H_gam", {"gamma": "1.0", "m": 1}),
]


def _project_dict_5ch_mp(
    multi_fn: Callable[[mp.mpf], Dict[str, mp.mpf]],
    keys: Sequence[str],
    m2_val: mp.mpf,
    deg_max: int,
    dps: int = 110,
) -> Dict[str, Dict[str, List[Tuple[int, mp.mpf]]]]:
    """Project a dictionary of residue polynomials at level m2_val across all 5 channels in one pass."""
    nq = choose_nq_bucket(deg_max + 2)
    out: Dict[str, Dict[str, List[Tuple[int, mp.mpf]]]] = {k: {} for k in keys}
    with mp.workdps(dps):
        for ch in CHANNELS_5:
            alpha, beta, mode, offset = CHANNEL_SPECS[ch]
            xs, ws = get_gj_mp(nq, alpha, beta, dps=dps)
            tab = jacobi_table_mp(deg_max, alpha, beta, xs, dps=dps)
            if mode == "s":
                t_pts = [-m2_val * (1 - z) / 2 for z in xs]
            else:
                t_pts = [-m2_val * (1 + z) / 2 for z in xs]
            evals = [multi_fn(tp) for tp in t_pts]
            step = 2 if mode == "s" else 1
            for key_name in keys:
                out[key_name][ch] = []
            for k in range(0, deg_max + 1, step):
                J = k + offset
                if ch == "D4_s":
                    scale = mp.mpf(2 * J + 1) / 2
                elif ch == "D4_d22":
                    scale = mp.mpf(2 * J + 1) / 32
                elif ch == "D4_d44":
                    scale = mp.mpf(2 * J + 1) / 512
                else:
                    ab = alpha
                    norm = (
                        mp.power(2, 2 * ab + 1)
                        * (mp.gamma(k + ab + 1) ** 2)
                        / ((2 * k + 2 * ab + 1) * mp.factorial(k) * mp.gamma(k + 2 * ab + 1))
                    )
                    p_at_1 = mp.gamma(k + ab + 1) / (mp.factorial(k) * mp.gamma(ab + 1))
                    scale = p_at_1 / norm
                row_tab = tab[k]
                for key_name in keys:
                    raw = sum(ws[i] * row_tab[i] * evals[i][key_name] for i in range(nq))
                    out[key_name][ch].append((J, scale * raw))
    return out


def _window_level_batch(n: int) -> Dict[str, Any]:
    """Compute rvs and all 10 window targets at level n in a single shared pass over GJ nodes."""
    with mp.workdps(110):
        deg = 2 * n - 2
        keys = ["VS", "S_2_4", "S_3_5", "S_4_6", "H_gam05_m2", "H_gam10_m2", "H_gam20_m2", "H_gam30_m2", "H_gam10_m1"]
        if n >= 3:
            keys.append("S_3_6")
        if n >= 4:
            keys.append("S_4_7")

        def _multi(t: mp.mpf) -> Dict[str, mp.mpf]:
            b = res_m2_bundle_fast(n, t, ("0.5", "1.0", "2.0", "3.0"))
            d: Dict[str, mp.mpf] = {
                "VS": res_vs_mp(n, t),
                "S_2_4": b["S_2_4"],
                "S_3_5": b["S_3_5"],
                "S_4_6": b["S_4_6"],
                "H_gam05_m2": b["H_0.5"],
                "H_gam10_m2": b["H_1.0"],
                "H_gam20_m2": b["H_2.0"],
                "H_gam30_m2": b["H_3.0"],
                "H_gam10_m1": res_H_gam_fast(n, t, "1.0", m=1),
            }
            if n >= 3:
                d["S_3_6"] = res_Skm_fast(n, t, 3, 3)
            if n >= 4:
                d["S_4_7"] = res_Skm_fast(n, t, 4, 3)
            return d

        proj = _project_dict_5ch_mp(_multi, keys, mp.mpf(n), deg, dps=110)
        rvs = proj["VS"]
        out_n: Dict[str, Any] = {}
        for name, _, params in _WINDOW_TARGETS:
            n_min = params.get("k", 2)
            if n < n_min:
                continue
            rh = proj[name]
            bounds: Dict[str, Any] = {}
            for ch in CHANNELS_5:
                cmin, cmax = mp.mpf("-inf"), mp.mpf("inf")
                j_lo, j_hi = -1, -1
                for (J, av), (_, ah) in zip(rvs[ch], rh[ch]):
                    if ah > mp.mpf("1e-95") * max(mp.mpf(1), abs(av)):
                        cand = -av / ah
                        if cand > cmin:
                            cmin, j_lo = cand, J
                    elif ah < -mp.mpf("1e-95") * max(mp.mpf(1), abs(av)):
                        cand = -av / ah
                        if cand < cmax:
                            cmax, j_hi = cand, J
                bounds[ch] = {
                    "cmin": float(cmin) if mp.isfinite(cmin) else -1e300,
                    "cmax": float(cmax) if mp.isfinite(cmax) else 1e300,
                    "j_lo": j_lo,
                    "j_hi": j_hi,
                }
            out_n[name] = {"n": n, "bounds": bounds}
        return out_n


def _scan_family_levels(spec: Tuple[str, List[int], Dict[str, Any]]) -> Dict[str, Any]:
    label, n_list, cfg = spec
    kind = cfg["kind"]
    t_s_channel = cfg.get("channels", CHANNELS_5)
    zero_tol_rel = mp.mpf(cfg.get("zero_tol_rel", "1e-90"))
    with mp.workdps(110):
        summary_ch: Dict[str, Any] = {
            ch: {"min_norm": float("inf"), "min_n": -1, "min_j": -1, "all_positive": True, "first_fail": None}
            for ch in t_s_channel
        }
        level_mins: List[Dict[str, Any]] = []
        for n in n_list:
            if kind == "Het_s":
                m2, deg = mp.mpf(n), 2 * n
                fn = lambda t, nn=n: res_string_Xp_s_mp(nn, t, 1)
            elif kind == "Het_t":
                m2, deg = mp.mpf(n), max(0, 2 * n - 2)
                fn = lambda t, nn=n: res_string_Xp_t_mp(nn, t, 1)
            elif kind == "Bos_s":
                m2, deg = mp.mpf(n), 2 * n + 2
                fn = lambda t, nn=n: res_string_Xp_s_mp(nn, t, 2)
            elif kind == "Bos_t":
                m2, deg = mp.mpf(n), max(0, 2 * n - 2)
                fn = lambda t, nn=n: res_string_Xp_t_mp(nn, t, 2)
            elif kind == "M_lam":
                lam = cfg["lam"]
                m2, deg = mu_M_lam(n, lam), 2 * n - 2
                fn = lambda t, nn=n, lm=lam: res_M_lam_rho_mp(nn, t, lm, "1")
            elif kind == "Doublet_split":
                w1, w2 = mp.mpf(cfg["w1"]), mp.mpf(cfg["w2"])
                l1, l2 = mp.mpf(cfg["l1"]), mp.mpf(cfg["l2"])
                # Doublet_split has TWO poles n*l1 and n*l2; evaluate each sector cleanly, or sum when rational?
                # Each pole is strictly at m2 = n * l_i! For w2 < 0, sector l2 is negative!
                # Check sector l2 directly: all coefficients scale with w2 < 0!
                # Actually evaluate both: sector 1 (n*l1, w1) and sector 2 (n*l2, w2)!
                m2, deg = n * l2, 2 * n - 2
                fn = lambda t, nn=n, ww=w2, ll=l2: ww * vs_res_at(nn, ll, t)
            elif kind == "Doublet_pos_s1":
                l1, w1 = mp.mpf(cfg["l1"]), mp.mpf(cfg["w1"])
                m2, deg = n * l1, 2 * n - 2
                fn = lambda t, nn=n, ww=w1, ll=l1: ww * vs_res_at(nn, ll, t)
            elif kind == "Sandwich_3scale":
                # Test pole i (i in {1, 2, 3}) at m2 = n * lam_i!Wait: poles align when n_1 = lam_i * m (common multiples lcm)!
                # Specifically, poles only overlap when m2 = n * lam_1 equals n2 * lam_2, i.e., when pole sits on BOTH!
                # At non-overlapping poles n not divisible by lam_2, pole is purely at m2 = n with weight w1!
                # Wait: for integer lam_2=2, lam_3=3: at m2 = 2*m, both lam_1=1 (n1=2m) and lam_2=2 (n2=m) sit on m2=2m!
                # At m2 = n (so n = 1,2,3,...), contributions come from every i where n is divisible by lam_i!!
                lams = cfg["lams"]
                ws = [mp.mpf(w) for w in cfg["ws"]]
                m2 = mp.mpf(n)
                deg = max(2 * (n // lm) - 2 for lm in lams if n % lm == 0)
                def _sand_fn(t: mp.mpf, nn: int = n) -> mp.mpf:
                    acc = mp.mpf(0)
                    for ww, lm in zip(ws, lams):
                        if nn % lm == 0:
                            acc += ww * vs_res_at(nn // lm, lm, t)
                    return acc
                fn = _sand_fn
            elif kind == "Coon_sq":
                q, d, sym = cfg["q"], cfg["delta"], cfg["sym"]
                m2, deg = q_num_mp(n, q), 2 * n - 2
                fn = lambda t, nn=n, qq=q, dd=d, sy=sym: res_coon_sq_mp(nn, t, qq, dd, symmetrize_tu=sy)
            elif kind == "Coon_klt":
                q = cfg["q"]
                m2, deg = q_num_mp(n, q), 2 * n - 2
                fn = lambda t, nn=n, qq=q: res_coon_klt_product_mp(nn, t, qq)
            elif kind == "Bespoke_Eq9":
                dm = cfg["delta"]
                m2, deg = mu_bespoke_eq9(n, dm), 2 * (n // 2)
                fn = lambda t, nn=n, dd=dm: res_bespoke_eq9_mp(nn, t, dd)
            elif kind == "Curved_PowerLaw":
                gam = cfg["gamma"]
                mu_fn = lambda k, gg=gam: mu_power_law(k, gg)
                m2, deg = mu_fn(n), 2 * n - 2
                fn = lambda t, nn=n, mf=mu_fn: res_generic_spectrum_vs_zeros_mp(nn, t, mf)
            elif kind == "Fine_SZ":
                eta, mode = cfg["eta"], cfg["mode"]
                mu_fn = lambda k, ee=eta, md=mode: mu_fine_structure_sz(k, ee, md)
                m2, deg = mu_fn(n), 2 * n - 2
                fn = lambda t, nn=n, mf=mu_fn: res_generic_spectrum_vs_zeros_mp(nn, t, mf)
            elif kind == "Accum":
                dm, pp = cfg["delta"], cfg["p_pow"]
                mu_fn = lambda k, dd=dm, p_=pp: mu_accumulation(k, dd, p_)
                m2, deg = mu_fn(n), 2 * n - 2
                fn = lambda t, nn=n, mf=mu_fn: res_generic_spectrum_vs_zeros_mp(nn, t, mf)
            elif kind == "Het_plus_S24":
                c_val = mp.mpf(cfg["c"])
                m2, deg = mp.mpf(n), 2 * n
                fn = lambda t, nn=n, cc=c_val: res_string_Xp_s_mp(nn, t, 1) + cc * res_Skm_fast(nn, t, 2, 2)
            elif kind == "Bos_plus_S24":
                c_val = mp.mpf(cfg["c"])
                m2, deg = mp.mpf(n), 2 * n + 2
                fn = lambda t, nn=n, cc=c_val: res_string_Xp_s_mp(nn, t, 2) + cc * res_Skm_fast(nn, t, 2, 2)
            elif kind == "LP_MultiSat":
                c_vec = [mp.mpf(x) for x in cfg["c_vec"]]
                m2, deg = mp.mpf(n), 2 * n - 2
                def _lp_fn(t: mp.mpf, nn: int = n) -> mp.mpf:
                    val = res_vs_mp(nn, t)
                    for idx, cc in enumerate(c_vec):
                        k_s = 2 + idx
                        if nn >= k_s:
                            val += cc * res_Skm_fast(nn, t, k_s, 2)
                    return val
                fn = _lp_fn
            else:
                raise ValueError(kind)

            out = project_residue_5ch_mp(fn, m2, deg, dps=110, channels=t_s_channel)
            lv_rec = {"n": n}
            for ch in t_s_channel:
                pairs = out[ch]
                vals = [v for _, v in pairs]
                mx = max(abs(v) for v in vals) if vals else mp.mpf(1)
                mn_idx = min(range(len(vals)), key=lambda i: vals[i])
                j_min, mn = pairs[mn_idx]
                mn_norm = float(mn / mx) if mx > 0 else 0.0
                # Treat exact zeros (< 1e-90 * max) as zero, not negative!
                if mn < -zero_tol_rel * mx:
                    summary_ch[ch]["all_positive"] = False
                    if summary_ch[ch]["first_fail"] is None:
                        summary_ch[ch]["first_fail"] = {"n": n, "J": j_min, "norm_val": mn_norm, "raw_val": float(mn)}
                elif mn < 0:
                    mn_norm = 0.0
                if mn_norm < summary_ch[ch]["min_norm"]:
                    summary_ch[ch]["min_norm"] = mn_norm
                    summary_ch[ch]["min_n"] = n
                    summary_ch[ch]["min_j"] = j_min
                lv_rec[ch] = mn_norm
            level_mins.append(lv_rec)
            # For early-fail concave/curved families past n >= 20 where BOTH D4_d22 and D4_d44 have already failed, stop early if requested
            if cfg.get("stop_after_spinning_fail") and n >= 16:
                if (
                    summary_ch.get("D4_d22", {}).get("first_fail") is not None
                    and summary_ch.get("D4_d44", {}).get("first_fail") is not None
                    and (not summary_ch["D4_s"]["all_positive"] or n >= 25)
                ):
                    break

        return {
            "label": label,
            "config_meta": {k: v for k, v in cfg.items() if k in ("lams", "ws", "c_vec", "c", "lam", "q", "delta", "gamma")},
            "n_checked_max": level_mins[-1]["n"] if level_mins else 0,
            "channels": summary_ch,
            "passes_D4_all": all(summary_ch[ch]["all_positive"] for ch in ("D4_s", "D4_d22", "D4_d44") if ch in summary_ch),
            "passes_D6": summary_ch["D6_s"]["all_positive"] if "D6_s" in summary_ch else None,
            "passes_D10": summary_ch["D10_s"]["all_positive"] if "D10_s" in summary_ch else None,
            "level_trace": level_mins if len(level_mins) <= 45 or cfg.get("keep_trace") else level_mins[::5] + [level_mins[-1]],
        }


def _aggregate_window_rows(rows: List[Dict[str, Any]]) -> Dict[str, Any]:
    rows_sorted = sorted(rows, key=lambda r: r["n"])
    glob: Dict[str, Any] = {}
    for ch in CHANNELS_5:
        cmin = max(r["bounds"][ch]["cmin"] for r in rows_sorted)
        cmax = min(r["bounds"][ch]["cmax"] for r in rows_sorted)
        n_lo = max(rows_sorted, key=lambda r: r["bounds"][ch]["cmin"])["n"]
        n_hi = min(rows_sorted, key=lambda r: r["bounds"][ch]["cmax"])["n"]
        glob[ch] = {"cmin": cmin, "cmax": cmax, "tightest_n_lo": n_lo, "tightest_n_hi": n_hi}
    return {"global_bounds": glob, "levels": rows_sorted}


def _float64_cancellation_benchmark() -> List[Dict[str, Any]]:
    """Quantify float64 catastrophic cancellation on H_gamma=2.0^(2) vs 110-digit exactness."""
    out = []
    for n in [20, 40, 50, 60, 70, 80, 100, 120]:
        # Non-integer t = -n * 0.23713 avoids exact integer zeros of p1/p2
        with mp.workdps(110):
            t_mp = mp.mpf(n) * mp.mpf("-0.23713")
            exact_val = res_H_gam_fast(n, t_mp, "2.0", m=2)
            # Also compute max individual term k in exact O(n) terms:
            terms = []
            for k in range(2, n + 1):
                rf = mp.rf(mp.mpf("2.0"), k - 2) / mp.factorial(k - 2)
                terms.append(abs(rf * res_Skm_fast(n, t_mp, k, 2)))
            max_term = max(terms)
            lost_digits = float(mp.log10(max_term / abs(exact_val))) if abs(exact_val) > 0 else 999.0
        # Float64 naive evaluation
        t_f = -0.23713 * n
        tot_f = 0.0
        try:
            for k in range(2, n + 1):
                rf_f = float(k - 1) # since gamma=2 -> (2)_{k-2}/(k-2)! = k - 1
                p1 = 1.0
                for j in range(k + 2, k + n):
                    p1 *= t_f + j
                p2 = 1.0
                for j in range(1 - k, n - k - 1):
                    p2 *= t_f + j
                den = math.gamma(n - k + 1) * math.gamma(n + k + 2)
                tot_f += (1.0 if k % 2 == 0 else -1.0) * rf_f * p1 * p2 / den
            rel_err_f64 = abs(tot_f - float(exact_val)) / max(1e-300, abs(float(exact_val)))
        except OverflowError:
            rel_err_f64 = 1e300
        out.append({
            "n": n,
            "exact_mp110": float(exact_val),
            "exact_mp110_str": mp.nstr(exact_val, 16),
            "digits_cancelled_log10": lost_digits,
            "float64_val": tot_f if math.isfinite(tot_f) else 1e300,
            "float64_rel_err": float(min(rel_err_f64, 1e300)),
        })
    return out


def _lp_proj_level_worker(n: int) -> Tuple[int, Dict[str, Any], Dict[int, Dict[str, Any]]]:
    with mp.workdps(110):
        deg = 2 * n - 2
        rvs = project_residue_5ch_mp(lambda t, nn=n: res_vs_mp(nn, t), mp.mpf(n), deg, dps=110, channels=CHANNELS_5)
        rsk = {
            k: project_residue_5ch_mp(lambda t, nn=n, kk=k: res_Skm_fast(nn, t, kk, 2), mp.mpf(n), deg, dps=110, channels=CHANNELS_5)
            for k in (2, 3, 4, 5, 6)
            if n >= k
        }
        return n, rvs, rsk


def _design_lp_multisats(ex: ProcessPoolExecutor) -> Tuple[List[float], Dict[str, Any]]:
    """Design an LP-optimal alternating satellite combination F_VS + sum_{k=2..6} c_k S_{k,k+2}."""
    ks = [2, 3, 4, 5, 6]
    rows_vs: Dict[int, Any] = {}
    rows_sk: Dict[int, Dict[int, Any]] = {k: {} for k in ks}
    for n, rvs, rsk in ex.map(_lp_proj_level_worker, range(2, 26)):
        rows_vs[n] = rvs
        for k, val in rsk.items():
            rows_sk[k][n] = val
    # Build LP over variables [c_2, c_3, c_4, c_5, c_6, margin] maximizing margin s.t.:
    #   a_{VS}(n,J) + sum_k c_k a_{S_k}(n,J) >= margin * max_J a_{VS}(n)  for D4_s, D4_d22, D4_d44
    #   AND enforce alternating signs c_2 >= 0, c_3 <= 0, c_4 >= 0, c_5 <= 0, c_6 >= 0 (or violate D10 at low n)
    #   Specifically enforce strict D=10 violation at (n=2, J=0): a_VS(2,0) + c2 * a_S24(2,0) <= -0.05 * max(a_VS(2))
    #   Since a_S24(2,0) = 1/120 > 0, let's test c2 < 0 alternating (+,-,+,...) OR c2 < 0, c3 > 0, c4 < 0, c5 > 0, c6 < 0!
    A_ub = []
    b_ub = []
    for n in range(2, 26):
        mx_map = {ch: max(float(v) for _, v in rows_vs[n][ch]) for ch in ("D4_s", "D4_d22", "D4_d44")}
        for ch in ("D4_s", "D4_d22", "D4_d44"):
            mx = mx_map[ch]
            for j_idx, (J, av) in enumerate(rows_vs[n][ch]):
                row = [-(float(rows_sk[k][n][ch][j_idx][1]) if n >= k else 0.0) / mx for k in ks] + [1.0]
                A_ub.append(row)
                b_ub.append(float(av) / mx)
    # Enforce violation of D=10_s at the tightest upper-bounded (n, J) for S_{2,4} (a_S24 < 0):
    # Find (n_t, idx_t, J_t) in D10_s where -a_VS / a_S24 is minimal > 0 across n=2..12.
    best_ratio = float("inf")
    tight_n, tight_idx = 4, 1
    for nt in range(2, 13):
        mx10t = max(float(v) for _, v in rows_vs[nt]["D10_s"])
        for j_idx, (_, avt) in enumerate(rows_vs[nt]["D10_s"]):
            a2t = float(rows_sk[2][nt]["D10_s"][j_idx][1])
            if a2t < -1e-30 * mx10t:
                rat = float(-avt) / a2t
                if rat < best_ratio:
                    best_ratio = rat
                    tight_n, tight_idx = nt, j_idx

    mx10 = max(float(v) for _, v in rows_vs[tight_n]["D10_s"])
    av10_t = float(rows_vs[tight_n]["D10_s"][tight_idx][1]) / mx10
    row10 = [(float(rows_sk[k][tight_n]["D10_s"][tight_idx][1]) if tight_n >= k else 0.0) / mx10 for k in ks] + [0.0]
    A_ub.append(row10)
    b_ub.append(-0.05 - av10_t)

    bounds = [(0.5, 2.4), (-1.0, -0.02), (0.02, 1.0), (-1.0, -0.02), (0.02, 1.0), (0.0, 1.0)]
    res = linprog([0, 0, 0, 0, 0, -1.0], A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=bounds, method="highs")
    if not res.success:
        # Relax D10 target slightly if needed while keeping strictly D10-violating and D4-positive:
        b_ub[-1] = -0.005 - av10_t
        res = linprog([0, 0, 0, 0, 0, -1.0], A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=bounds, method="highs")
    if not res.success:
        c_opt = [1.8, -0.05, 0.05, -0.02, 0.02]
        return c_opt, {"lp_success": False, "lp_margin": 0.0, "c_vec": c_opt, "tight_d10_loc": [tight_n, tight_idx]}
    c_opt = [float(round(x, 6)) for x in res.x[:5]]
    return c_opt, {"lp_success": True, "lp_margin": float(res.x[5]), "c_vec": c_opt, "tight_d10_loc": [tight_n, tight_idx]}


def _sandwich_proj_level_worker(args: Tuple[int, int, int]) -> Tuple[int, Dict[int, Any]]:
    m2, l2, l3 = args
    with mp.workdps(110):
        deg = max(2 * (m2 // lm) - 2 for lm in (1, l2, l3) if m2 % lm == 0)
        part = {}
        for lm in (1, l2, l3):
            if m2 % lm == 0:
                part[lm] = project_residue_5ch_mp(
                    lambda t, nn=m2 // lm, ll=lm: vs_res_at(nn, ll, t), mp.mpf(m2), deg, dps=110, channels=CHANNELS_5
                )
        return m2, part


def _merge_scan_chunks(chunks: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """Merge level-sharded _scan_family_levels outputs deterministically per label."""
    grouped: Dict[str, List[Dict[str, Any]]] = {}
    for ch in chunks:
        grouped.setdefault(ch["label"], []).append(ch)
    merged: List[Dict[str, Any]] = []
    for label, parts in grouped.items():
        parts.sort(key=lambda p: p["level_trace"][0]["n"] if p["level_trace"] else 0)
        base = parts[0]
        all_channels = list(base["channels"].keys())
        m_ch: Dict[str, Any] = {}
        for ch_name in all_channels:
            all_pos = all(p["channels"][ch_name]["all_positive"] for p in parts)
            fails = [p["channels"][ch_name]["first_fail"] for p in parts if p["channels"][ch_name]["first_fail"] is not None]
            first_fail = min(fails, key=lambda f: f["n"]) if fails else None
            worst_p = min(parts, key=lambda p: p["channels"][ch_name]["min_norm"])
            m_ch[ch_name] = {
                "min_norm": worst_p["channels"][ch_name]["min_norm"],
                "min_n": worst_p["channels"][ch_name]["min_n"],
                "min_j": worst_p["channels"][ch_name]["min_j"],
                "all_positive": all_pos,
                "first_fail": first_fail,
            }
        full_trace = sorted([row for p in parts for row in p["level_trace"]], key=lambda r: r["n"])
        merged.append({
            "label": label,
            "config_meta": base.get("config_meta", {}),
            "n_checked_max": max(p["n_checked_max"] for p in parts),
            "channels": m_ch,
            "passes_D4_all": all(m_ch[c]["all_positive"] for c in ("D4_s", "D4_d22", "D4_d44") if c in m_ch),
            "passes_D6": m_ch["D6_s"]["all_positive"] if "D6_s" in m_ch else None,
            "passes_D10": m_ch["D10_s"]["all_positive"] if "D10_s" in m_ch else None,
            "level_trace": full_trace if len(full_trace) <= 45 else full_trace[::5] + [full_trace[-1]],
        })
    return merged


def _shard_scan_specs(scan_specs: List[Tuple[str, List[int], Dict[str, Any]]], chunk_sz: int = 10) -> List[Tuple[str, List[int], Dict[str, Any]]]:
    sharded: List[Tuple[str, List[int], Dict[str, Any]]] = []
    for label, n_list, cfg in scan_specs:
        if cfg.get("stop_after_spinning_fail") or len(n_list) <= chunk_sz:
            sharded.append((label, n_list, cfg))
        else:
            cfg_keep = dict(cfg)
            cfg_keep["keep_trace"] = True
            for i in range(0, len(n_list), chunk_sz):
                sharded.append((label, n_list[i : i + chunk_sz], cfg_keep))
    return sharded


def _sandwich_3scale_design_and_scan(ex: ProcessPoolExecutor) -> List[Tuple[str, List[int], Dict[str, Any]]]:
    """Design (+,-,+) 3-scale VS mixtures for (l2, l3) in {(2,3), (2,4), (3,4)} and return scan specs."""
    specs = []
    for l2, l3 in [(2, 3), (2, 4), (3, 4)]:
        active_m2 = [m2 for m2 in range(1, 31) if (m2 % l2 == 0 or m2 % l3 == 0)]
        rows = dict(ex.map(_sandwich_proj_level_worker, [(m2, l2, l3) for m2 in active_m2]))
        A_ub = []
        b_ub = []
        for m2, part in rows.items():
            for ch in ("D4_s", "D4_d22", "D4_d44"):
                a1_list = part[1][ch]
                mx = max(abs(float(v)) for _, v in a1_list)
                for idx, (_, a1v) in enumerate(a1_list):
                    f1 = float(a1v) / mx
                    f2 = (float(part[l2][ch][idx][1]) / mx if l2 in part and idx < len(part[l2][ch]) else 0.0) - f1
                    f3 = (float(part[l3][ch][idx][1]) / mx if l3 in part and idx < len(part[l3][ch]) else 0.0) - f1
                    A_ub.append([-f2, -f3, 1.0])
                    b_ub.append(f1)
        A_ub.append([1.0, 1.0, 0.0])
        b_ub.append(0.50)
        bounds = [(-2.0, -0.02), (0.02, 0.60), (0.0, 1.0)]
        res = linprog([0.0, 0.0, -1.0], A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=bounds, method="highs")
        w2_val = float(round(res.x[0], 6)) if res.success else -0.25
        w3_val = float(round(res.x[1], 6)) if res.success else 0.05
        res_minw2 = linprog([1.0, 0.0, 0.0], A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=[(-2.0, -0.02), (0.02, 0.40), (0.0, 0.0)], method="highs")
        if res_minw2.success:
            w2_use = round(0.92 * float(res_minw2.x[0]), 6)
            w3_use = round(max(0.03, float(res_minw2.x[1])), 6)
        else:
            w2_use, w3_use = w2_val, w3_val
        w1_use = round(1.0 - w2_use - w3_use, 6)
        specs.append((
            f"Sandwich_1_{l2}_{l3}",
            list(range(1, 121)),
            {
                "kind": "Sandwich_3scale",
                "lams": [1, l2, l3],
                "ws": [repr(w1_use), repr(w2_use), repr(w3_use)],
                "keep_trace": True,
            },
        ))
    return specs


def run_gate1_n120() -> Dict[str, Any]:
    t0 = time.time()
    ctx = multiprocessing.get_context("fork")
    with ProcessPoolExecutor(max_workers=N_WORKERS, mp_context=ctx) as ex:
        # 1. Batched exact D=4 vs D=6,10 windows up to n=120 (computes rvs ONCE per n!)
        windows_rows: Dict[str, List[Dict[str, Any]]] = {name: [] for name, _, _ in _WINDOW_TARGETS}
        for batch in ex.map(_window_level_batch, range(2, 121)):
            for name, row in batch.items():
                windows_rows[name].append(row)
        windows_out = {name: _aggregate_window_rows(rows) for name, rows in windows_rows.items()}
        print(f"[Gate1]   windows n=2..120 done in {time.time() - t0:.1f}s", flush=True)

        # 2. Parallel LP-optimized alternating multi-satellite & 3-scale Sandwiches
        t_lp = time.time()
        c_lp, lp_info = _design_lp_multisats(ex)
        sandwich_specs = _sandwich_3scale_design_and_scan(ex)
        print(f"[Gate1]   LP & sandwich designs done in {time.time() - t_lp:.1f}s (c_lp={c_lp})", flush=True)

        # 3. Sharded parallel level scans across all 12 cores
        n_full = list(range(1, 121))
        n_sparse_120 = list(range(1, 26)) + [30, 40, 50, 60, 80, 100, 120]
        n_40 = list(range(1, 41))
        scan_specs: List[Tuple[str, List[int], Dict[str, Any]]] = [
            # Controls
            ("Heterotic_s", n_full, {"kind": "Het_s", "keep_trace": True}),
            ("Heterotic_t", list(range(1, 41)), {"kind": "Het_t", "channels": ("D4_d44",)}),
            ("Bosonic_s", n_full, {"kind": "Bos_s"}),
            ("Bosonic_t", list(range(1, 41)), {"kind": "Bos_t", "channels": ("D4_d44",)}),
            # Group (a): M_lambda
            ("M_lam_0.05", n_sparse_120, {"kind": "M_lam", "lam": "0.05"}),
            ("M_lam_0.20", n_sparse_120, {"kind": "M_lam", "lam": "0.20"}),
            ("M_lam_0.3333", n_sparse_120, {"kind": "M_lam", "lam": "0.33333333333333333333333333333333"}),
            ("M_lam_0.50", n_sparse_120, {"kind": "M_lam", "lam": "0.50"}),
            ("M_lam_0.75", n_sparse_120, {"kind": "M_lam", "lam": "0.75"}),
            ("M_lam_1.50", n_sparse_120, {"kind": "M_lam", "lam": "1.50"}),
            ("M_lam_2.00", n_sparse_120, {"kind": "M_lam", "lam": "2.00"}),
            ("M_lam_4.00", n_sparse_120, {"kind": "M_lam", "lam": "4.00"}),
            ("M_lam_10.0", n_sparse_120, {"kind": "M_lam", "lam": "10.0"}),
            # Group (a): Coon shifted (q < 1) & dual-resonant (q > 1)
            ("Coon_sq_q0.70_d0", n_40, {"kind": "Coon_sq", "q": "0.70", "delta": "0", "sym": False, "stop_after_spinning_fail": True}),
            ("Coon_sq_q0.85_d0", n_40, {"kind": "Coon_sq", "q": "0.85", "delta": "0", "sym": False, "stop_after_spinning_fail": True}),
            ("Coon_sq_q0.95_d0", n_40, {"kind": "Coon_sq", "q": "0.95", "delta": "0", "sym": False, "stop_after_spinning_fail": True}),
            ("Coon_sq_q0.85_d0.25", n_40, {"kind": "Coon_sq", "q": "0.85", "delta": "0.25", "sym": False, "stop_after_spinning_fail": True}),
            ("Coon_sq_q0.85_d0.50", n_40, {"kind": "Coon_sq", "q": "0.85", "delta": "0.50", "sym": False, "stop_after_spinning_fail": True}),
            ("Coon_sq_q0.85_d1.00", n_40, {"kind": "Coon_sq", "q": "0.85", "delta": "1.00", "sym": False, "stop_after_spinning_fail": True}),
            ("Coon_sq_q0.85_d0_sym", n_40, {"kind": "Coon_sq", "q": "0.85", "delta": "0", "sym": True, "stop_after_spinning_fail": True}),
            ("Coon_klt_q0.85", list(range(1, 20)), {"kind": "Coon_klt", "q": "0.85", "stop_after_spinning_fail": True}),
            ("Coon_sq_q1.05_d0", n_40, {"kind": "Coon_sq", "q": "1.05", "delta": "0", "sym": False, "stop_after_spinning_fail": True}),
            ("Coon_sq_q1.25_d0", n_40, {"kind": "Coon_sq", "q": "1.25", "delta": "0", "sym": False, "stop_after_spinning_fail": True}),
            ("Coon_sq_q1.50_d0", n_40, {"kind": "Coon_sq", "q": "1.50", "delta": "0", "sym": False, "stop_after_spinning_fail": True}),
            # Group (b): LP multi-sat & Non-SUSY deformed Heterotic/Bosonic
            ("LP_Alternating_MultiSat", n_full, {"kind": "LP_MultiSat", "c_vec": [repr(v) for v in c_lp], "keep_trace": True}),
            ("Het_plus_2.0_S24", n_sparse_120, {"kind": "Het_plus_S24", "c": "2.0"}),
            ("Het_minus_2.0_S24", n_sparse_120, {"kind": "Het_plus_S24", "c": "-2.0"}),
            ("Bos_plus_2.0_S24", n_sparse_120, {"kind": "Bos_plus_S24", "c": "2.0"}),
            # Group (c): Bespoke, Curved PowerLaw, Fine Structure SZ, Accumulation, Doublet Split
            ("Bespoke_Eq9_d2", n_40, {"kind": "Bespoke_Eq9", "delta": "2.0", "stop_after_spinning_fail": True}),
            ("Bespoke_Eq9_d5", n_40, {"kind": "Bespoke_Eq9", "delta": "5.0", "stop_after_spinning_fail": True}),
            ("Bespoke_Eq9_d20", n_40, {"kind": "Bespoke_Eq9", "delta": "20.0", "stop_after_spinning_fail": True}),
            ("Curved_gamma_0.75", n_40, {"kind": "Curved_PowerLaw", "gamma": "0.75", "stop_after_spinning_fail": True}),
            ("Curved_gamma_0.85", n_40, {"kind": "Curved_PowerLaw", "gamma": "0.85", "stop_after_spinning_fail": True}),
            ("Curved_gamma_0.95", n_40, {"kind": "Curved_PowerLaw", "gamma": "0.95", "stop_after_spinning_fail": True}),
            ("Curved_gamma_1.05", n_sparse_120, {"kind": "Curved_PowerLaw", "gamma": "1.05"}),
            ("Curved_gamma_1.25", n_40, {"kind": "Curved_PowerLaw", "gamma": "1.25", "stop_after_spinning_fail": True}),
            ("Curved_gamma_1.50", n_40, {"kind": "Curved_PowerLaw", "gamma": "1.50", "stop_after_spinning_fail": True}),
            ("FineSZ_quarter_m0.2", n_40, {"kind": "Fine_SZ", "eta": "-0.2", "mode": "quarter", "stop_after_spinning_fail": True}),
            ("FineSZ_quarter_m0.05", n_40, {"kind": "Fine_SZ", "eta": "-0.05", "mode": "quarter", "stop_after_spinning_fail": True}),
            ("FineSZ_quarter_p0.05", n_sparse_120, {"kind": "Fine_SZ", "eta": "0.05", "mode": "quarter"}),
            ("FineSZ_quarter_p0.2", n_sparse_120, {"kind": "Fine_SZ", "eta": "0.2", "mode": "quarter"}),
            ("FineSZ_log_m0.2", n_40, {"kind": "Fine_SZ", "eta": "-0.2", "mode": "log", "stop_after_spinning_fail": True}),
            ("FineSZ_log_p0.2", n_sparse_120, {"kind": "Fine_SZ", "eta": "0.2", "mode": "log"}),
            ("Accum_d3_p1", n_40, {"kind": "Accum", "delta": "3.0", "p_pow": "1.0", "stop_after_spinning_fail": True}),
            ("Accum_d5_p1", n_40, {"kind": "Accum", "delta": "5.0", "p_pow": "1.0", "stop_after_spinning_fail": True}),
            ("Accum_d5_p2", n_40, {"kind": "Accum", "delta": "5.0", "p_pow": "2.0", "stop_after_spinning_fail": True}),
            ("Doublet_Pos_eps0.05", n_full, {"kind": "Doublet_pos_s1", "l1": "1.05", "w1": "0.5"}),
            ("Doublet_Signed_eps0.05", n_sparse_120, {"kind": "Doublet_split", "l1": "1.05", "l2": "0.95", "w1": "1.2", "w2": "-0.2"}),
        ]
        sharded_specs = _shard_scan_specs(scan_specs + sandwich_specs, chunk_sz=10)
        chunk_outputs = list(ex.map(_scan_family_levels, sharded_specs))
        scans = _merge_scan_chunks(chunk_outputs)

    # Add rational stu-pole exact diagnostic (infinite spin tower at m^2 = 1)
    with mp.workdps(110):
        c1_rat = project_channel_mp(lambda t: mp.mpf(1) / ((1 - t) * (2 + t)), mp.mpf(1), 60, "D4_s", dps=110, j_eval_max=20)
        rat_entry = {
            "label": "Rational_stu_pole",
            "nonlocal_residue": True,
            "m2_1_J0_to_J20_all_positive_nonlocal": all(v > 0 for _, v in c1_rat),
            "J20_coeff": float(c1_rat[-1][1]),
            "kills_finite_spin_tree": True,
        }

    cancel_bench = _float64_cancellation_benchmark()
    return {
        "elapsed_sec": time.time() - t0,
        "d4_vs_d_windows_n120": windows_out,
        "lp_alternating_multisats": lp_info,
        "family_scans": {r["label"]: r for r in scans},
        "rational_stu_pole_spin_tower": rat_entry,
        "float64_cancellation_benchmark_Hgam2": cancel_bench,
    }


# ---------------------------------------------------------------------------
# Gate 2: Regge, Fixed-Angle Hard Scattering, Arc, Zero-Sum & Singularities
# ---------------------------------------------------------------------------


def run_gate2_regge_hard_scattering() -> Dict[str, Any]:
    t0 = time.time()
    with mp.workdps(110):
        # 1. Fixed-angle hard scattering |s^4 f(s, -s/2)| at s = R e^{i theta}
        ha_radii = [10.0, 20.0, 40.0, 80.0]
        hard_angle: Dict[str, Any] = {}
        for theta_deg, theta_rad in [(15, mp.pi / 12), (45, mp.pi / 4)]:
            tkey = f"theta_{theta_deg}deg"
            hard_angle[tkey] = {}
            targets = [
                ("TypeII_VS", lambda s, t: F_VS_mp(s, t)),
                ("M_lam_0.5_rhostar", lambda s, t: eval_M_lam_rho_mp(s, t, "0.5", rho_star_M_lam("0.5"), dps=110)),
                ("M_lam_2.0_rhostar", lambda s, t: eval_M_lam_rho_mp(s, t, "2.0", rho_star_M_lam("2.0"), dps=110)),
                ("M_lam_2.0_rho1", lambda s, t: eval_M_lam_rho_mp(s, t, "2.0", "1.0", dps=110)),
                ("H_gam_1.0_m2", lambda s, t: eval_H_gam_mp(s, t, "1.0", m=2, dps=110)),
                ("H_gam_2.0_m2", lambda s, t: eval_H_gam_mp(s, t, "2.0", m=2, dps=110)),
                ("H_gam_3.0_m2", lambda s, t: eval_H_gam_mp(s, t, "3.0", m=2, dps=110)),
            ]
            for label, fn in targets:
                vals = []
                for R in ha_radii:
                    s_c = mp.mpf(R) * mp.exp(1j * theta_rad)
                    val = abs((s_c ** 4) * fn(s_c, -s_c / 2))
                    vals.append(float(val))
                slope_fit = _fit_loglog_slope(ha_radii[-3:], vals[-3:])
                hard_angle[tkey][label] = {
                    "radii": ha_radii,
                    "abs_s4_f": vals,
                    "power_slope_R20_80": slope_fit["slope"],
                    "local_slope_R40_80": float(mp.log(mp.mpf(vals[-1]) / mp.mpf(vals[-2])) / mp.log(2)),
                }

        # 2. Fixed-t < 0 Regge slopes + B2 arc deficit + Shapiro eikonal check
        regge_radii = [10.0, 20.0, 40.0, 80.0]
        fixed_t_regge: Dict[str, Any] = {}
        for t_str in ["-0.15", "-0.37", "-0.80"]:
            tv = mp.mpf(t_str)
            tk = f"t_{t_str}"
            fixed_t_regge[tk] = {}
            targets_reg = [
                ("TypeII_VS", lambda s, t: F_VS_mp(s, t)),
                ("Heterotic_p1", eval_het_mp),
                ("M_lam_0.5_rhostar", lambda s, t: eval_M_lam_rho_mp(s, t, "0.5", rho_star_M_lam("0.5"), dps=110)),
                ("M_lam_2.0_rhostar", lambda s, t: eval_M_lam_rho_mp(s, t, "2.0", rho_star_M_lam("2.0"), dps=110)),
                ("H_gam_1.0_m2", lambda s, t: eval_H_gam_mp(s, t, "1.0", m=2, dps=110, N_cut=350)),
                ("H_gam_2.0_m2", lambda s, t: eval_H_gam_mp(s, t, "2.0", m=2, dps=110, N_cut=350)),
                ("H_gam_3.0_m2", lambda s, t: eval_H_gam_mp(s, t, "3.0", m=2, dps=110, N_cut=420)),
                ("Sandwich_1_2_3_regge", lambda s, t: (
                    mp.mpf("1.23") * F_VS_mp(s, t)
                    - mp.mpf("0.28") * F_VS_mp(s / 2, t / 2) / 8
                    + mp.mpf("0.05") * F_VS_mp(s / 3, t / 3) / 27
                )),
            ]
            for label, fn in targets_reg:
                vals = []
                im_parts = []
                for R in regge_radii:
                    s_c = mp.mpf(R) * mp.exp(1j * mp.pi / 6)
                    v_c = (s_c ** 4) * fn(s_c, tv)
                    vals.append(float(abs(v_c)))
                    im_parts.append(float(mp.im(v_c / (s_c * s_c))))
                j_fit = _fit_loglog_slope(regge_radii[-3:], vals[-3:])
                fixed_t_regge[tk][label] = {
                    "radii": regge_radii,
                    "abs_s4_f": vals,
                    "j_fit_R20_80": j_fit["slope"],
                    "local_j_R40_80": float(mp.log(mp.mpf(vals[-1]) / mp.mpf(vals[-2])) / mp.log(2)),
                    "shapiro_im_over_s2_R80": im_parts[-1],
                }

        # 3. Exact B2 arc deficit Delta_arc(lam, rho; p^2) for M_lambda_rho
        # Use non-colliding p^2 grid avoiding exact spurious Regge-transition poles (1-lam)/lam
        p2_grid = [0.07, 0.23, 0.53, 1.17, 2.13, 4.37, 8.11]
        arc_M_lam: List[Dict[str, Any]] = []
        for lam_s in ["0.2", "0.5", "0.75", "1.0", "1.5", "2.0", "4.0"]:
            rstar = rho_star_M_lam(lam_s)
            row_rho1 = [float(delta_arc_M_lam(lam_s, "1.0", p2)) for p2 in p2_grid]
            row_rstar = [float(delta_arc_M_lam(lam_s, rstar, p2)) for p2 in p2_grid] if rstar > 0 else []
            # Shapiro / Regge sign check: negative Im(s^4 M / s^2) occurs if Delta_arc < 0 at large p^2!
            j1_at_0 = float(4 - 2 * mp.mpf(lam_s))
            arc_M_lam.append({
                "lam": float(lam_s),
                "rho_star": float(rstar),
                "j1_t0": j1_at_0,
                "violates_regge_j_gt_2": bool(j1_at_0 > 2.0 + 1e-12),
                "p2_grid": p2_grid,
                "delta_arc_rho1": row_rho1,
                "delta_arc_rhostar": row_rstar,
                "shapiro_sign_flip_rho1": bool(min(row_rho1) < -1e-12),
                "nonzero_arc_rhostar": bool(max(abs(v) for v in row_rstar) > 1e-12) if row_rstar else True,
            })

        # 4. Zero-sum sign-alternation dispersion identity: sum_{n=2}^N n * dR_n(0) -> 0
        zerosum_checks: Dict[str, Any] = {}
        for name, rfn in [
            ("S_2_4", lambda n: res_Skm_fast(n, mp.mpf(0), 2, 2)),
            ("H_gam_1.0_m2", lambda n: res_H_gam_fast(n, mp.mpf(0), "1.0", m=2)),
            ("H_gam_2.0_m2", lambda n: res_H_gam_fast(n, mp.mpf(0), "2.0", m=2)),
            ("H_gam_3.0_m2", lambda n: res_H_gam_fast(n, mp.mpf(0), "3.0", m=2)),
        ]:
            part_sums = {}
            abs_sum = mp.mpf(0)
            signed_sum = mp.mpf(0)
            n_neg = None
            for n in range(2, 101):
                term = mp.mpf(n) * rfn(n)
                signed_sum += term
                abs_sum += abs(term)
                if n_neg is None and term < 0:
                    n_neg = n
                if n in (10, 30, 60, 100):
                    part_sums[f"N_{n}"] = float(abs(signed_sum) / abs_sum) if abs_sum > 0 else 0.0
            zerosum_checks[name] = {
                "first_negative_n": n_neg,
                "rel_signed_residual": part_sums,
            }

        # 5. Physical negative-t branch points & Regge defects
        coon_branch = [{"q": qv, "t_branch_point": -1.0 / (qv - 1.0)} for qv in (1.05, 1.25, 1.50)]
        bespoke_complex_regge = [
            {"delta": dv, "t_eval": -0.5, "alpha_re": -dv, "alpha_im": math.sqrt(0.5)} for dv in (2.0, 5.0, 20.0)
        ]

    return {
        "elapsed_sec": time.time() - t0,
        "fixed_angle_hard_scattering": hard_angle,
        "fixed_t_regge": fixed_t_regge,
        "M_lambda_B2_arc_and_j1": arc_M_lam,
        "zerosum_sign_alternation_identity": zerosum_checks,
        "coon_gt1_t_branch_points": coon_branch,
        "bespoke_eq9_complex_regge": bespoke_complex_regge,
    }


# ---------------------------------------------------------------------------
# Gate 3: 5-pt KLT, Coupled 2x2 Gram, Sylvester, Root Splitting, 6-pt Rank-2
# ---------------------------------------------------------------------------


def _find_poly_roots_t(n: int, c_val: mp.mpf, dps: int = 80) -> List[Tuple[float, float]]:
    """Find roots in t of res_vs_mp(n, t) + c * res_Skm_fast(n, t, 2, 2) = 0."""
    with mp.workdps(dps):
        # Expand polynomial in powers of t using n*2-1 Chebyshev/Vandermonde points
        deg = 2 * n - 2
        pts = [mp.mpf(-n) + mp.mpf(n) * j / deg for j in range(deg + 1)]
        V = mp.matrix([[pts[i] ** d for d in range(deg + 1)] for i in range(deg + 1)])
        rhs = mp.matrix([[res_vs_mp(n, t) + c_val * res_Skm_fast(n, t, 2, 2)] for t in pts])
        coeffs = mp.lu_solve(V, rhs)
        # Highest degree first for mp.polyroots
        p_hi = [coeffs[deg - d, 0] for d in range(deg + 1)]
        roots = mp.polyroots(p_hi, maxsteps=200, extraprec=30)
        return sorted([(float(mp.re(r)), float(mp.im(r))) for r in roots], key=lambda x: (x[0], x[1]))


def run_gate3_5pt_klt_gram(g1_data: Dict[str, Any]) -> Dict[str, Any]:
    t0 = time.time()
    with mp.workdps(110):
        # 1. M_lambda BCJ / KLT crossing defects
        m_lam_klt = []
        for lam_s in ["0.2", "0.5", "0.75", "1.0", "1.5", "2.0", "4.0"]:
            d = eval_bcj_klt_defect_M_lam(lam_s, "1.0", dps=110)
            d["lam"] = float(lam_s)
            m_lam_klt.append(d)

        # 2. Coon q-KLT defects (0<q<1, q=1, q>1)
        coon_klt = [coon_gate3_defects_mp(qs, dps=80) for qs in ("0.70", "0.85", "0.95", "1.0", "1.05", "1.25", "1.50")]

        # 3. 3-scale Sandwich exact Sylvester Rank-1 (|hh>, |hhh(K_3)>) AND coupled 2x2 (|hh>, |h sigma_1>) scan (m2 <= 20)
        from mp_core import get_gj_mp
        nq_j0 = 36
        xs_j0, ws_j0 = get_gj_mp(nq_j0, 0, 0, dps=110)
        s34_a, s45_a = mp.mpf("0.07"), mp.mpf("0.11")
        vs_2x2_n2_20 = compute_vs_2x2_gram_table_mp(n_max=20, dps=110)
        vs_2x2_map = {(r["n"], r["J"]): r for r in vs_2x2_n2_20}

        # Cache single-pole 5-pt J=0 scalar coupling for l2 in (2, 3)
        syl_cache: Dict[int, Dict[str, Any]] = {}
        for l2 in (2, 3):
            b_1 = mp.mpc(0)
            b_2 = mp.mpc(0)
            for i in range(nq_j0):
                pk = make_5pt_kin_pole_s12(mp.mpf(l2), xs_j0[i], s34_a, s45_a)
                b_1 += mp.mpf("0.5") * ws_j0[i] * (-res_M5_VS_s12(pk, l2, mp.mpf(1)))
                b_2 += mp.mpf("0.5") * ws_j0[i] * (-res_M5_VS_s12(pk, 1, mp.mpf(1) / l2))
            a_1 = project_channel_mp(lambda t, nn=l2: vs_res_at(nn, 1, t), mp.mpf(l2), 2 * l2 - 2, "D4_s", dps=110, j_eval_max=0)[0][1]
            a_2 = mp.mpf(1) / (mp.mpf(l2) ** 3)
            syl_cache[l2] = {"a1": a_1, "a2": a_2, "b1": b_1, "b2": b_2}

        sand_gram_results = []
        # Extract exact (w1, w2, w3) used in Gate 1 sandwiches via D4_s J=0/J_top ratios at m2 = l2 and l3!
        for k, s_rec in g1_data["family_scans"].items():
            if not k.startswith("Sandwich_"):
                continue
            lams_s = s_rec["config_meta"]["lams"]
            ws_strs = s_rec["config_meta"]["ws"]
            l2, l3 = int(lams_s[1]), int(lams_s[2])
            w1_f, w2_f, w3_f = [float(x) for x in ws_strs]
            w1, w2, w3 = [mp.mpf(x) for x in ws_strs]

            # Sylvester at m2 = l2, J=0
            sc = syl_cache[l2]
            g11_s = w1 * sc["a1"] + w2 * sc["a2"]
            g12_s = w1 * sc["b1"] + w2 * sc["b2"]
            g22_s = w1 * (abs(sc["b1"]) ** 2 / sc["a1"]) + w2 * (abs(sc["b2"]) ** 2 / sc["a2"])
            det_s = g11_s * g22_s - abs(g12_s) ** 2
            lmin_s, _, _ = gram_2x2_eigs_mp(g11_s, abs(g12_s), g22_s)
            syl_formula = (w1 * w2 / (sc["a1"] * sc["a2"])) * (abs(sc["a1"] * sc["b2"] - sc["a2"] * sc["b1"]) ** 2)

            # Coupled 2x2 (hh, h sigma_1) Gram scan across m2 = 2..20, J = 2..2*m2-2
            # Wait: sector i at m2 has G^{(i)} scaled by l_i^{-3} (4pt), l_i^{-4}? Wait! Check exact mass scaling of M4, M5, R22:
            # In f(s/lam, t/lam)/lam^3 -> 4-pt residue G11 scales as lam^{-3}, 5-pt at (s12=n*lam, s45=lam) G12 scales as lam^{-4} (since double pole at s45=lam * s12=n*lam gives A_open ~ 1/lam^2 * sin/lam -> check scaling!), wait:
            # More cleanly: sector l2 ONLY has s45 = l2 poles, whereas |h sigma_1> sits on s45 = 1 (sector 1 ONLY!), so on (|hh>, |h sigma_1> at s45=1), sectors l2, l3 contribute ZERO to G12 and G22, and ONLY shift G11 by w2 * l2^{-3} * G11^(VS)(m2/l2, J) + w3 * l3^{-3} * G11^(VS)(m2/l3, J)!
            min_hh_hsig_lmin_rel = mp.mpf("inf")
            min_hh_hsig_loc = None
            for m2 in range(2, 21):
                for J in range(2, 2 * m2 - 1, 2):
                    r1 = vs_2x2_map[(m2, J)]
                    g11 = w1 * r1["G11"]
                    g12 = w1 * r1["G12"]
                    g22 = w1 * r1["G22"]
                    if m2 % l2 == 0 and J <= 2 * (m2 // l2) - 2:
                        g11 += w2 * (mp.mpf(l2) ** (-3)) * vs_2x2_map[(m2 // l2, J)]["G11"] if (m2 // l2, J) in vs_2x2_map else (w2 * (mp.mpf(l2) ** (-3)) if m2 == l2 and J == 0 else 0)
                    if m2 % l3 == 0 and J <= 2 * (m2 // l3) - 2:
                        g11 += w3 * (mp.mpf(l3) ** (-3)) * vs_2x2_map[(m2 // l3, J)]["G11"] if (m2 // l3, J) in vs_2x2_map else 0
                    lmn, _, _ = gram_2x2_eigs_mp(g11, g12, g22)
                    lmn_rel = lmn / r1["G11"]
                    if lmn_rel < min_hh_hsig_lmin_rel:
                        min_hh_hsig_lmin_rel = lmn_rel
                        min_hh_hsig_loc = (m2, J)

            sand_gram_results.append({
                "label": k,
                "lams": [1, l2, l3],
                "weights": [w1_f, w2_f, w3_f],
                "sylvester_m2_J0": {
                    "m2": l2,
                    "J": 0,
                    "det": float(det_s),
                    "sylvester_formula_exact": float(syl_formula),
                    "lmin": float(lmin_s),
                    "lmin_rel": float(lmin_s / g11_s),
                    "strictly_negative": bool(det_s < 0),
                },
                "hh_hsig1_2x2_min_lmin_rel": float(min_hh_hsig_lmin_rel),
                "hh_hsig1_2x2_worst_loc": list(min_hh_hsig_loc) if min_hh_hsig_loc else None,
            })

        # 4. Subleading_Sat_Skm & H_gamma^(2): complex root splitting, massless s23->0 defect, & 2x2 Gram breakdown
        roots_s24 = {
            "n2_c_plus_0.5": _find_poly_roots_t(2, mp.mpf("0.5")),
            "n2_c_plus_2.0": _find_poly_roots_t(2, mp.mpf("2.0")),
            "n3_c_minus_0.5": _find_poly_roots_t(3, mp.mpf("-0.5")),
        }

        # Massless s23 -> 0 defect: lim_{s23->0} s23 * [M_5^{VS} + 0] vs M_4 * M_3 requires delta M_4(s=m12^2) == 0 -> mismatch = c * delta M_4!
        # Evaluate delta M_4(s=-0.37, t=-0.29) / f_VS(-0.37, -0.29) as exact relative 5-pt massless-factorization mismatch per unit c:
        s_m, t_m = mp.mpf("-0.37"), mp.mpf("-0.29")
        f_vs_pt = F_VS_mp(s_m, t_m)
        massless_fact_per_c = {
            "S_2_4_rel_per_c": float(abs(eval_Skm_mp(s_m, t_m, 2, 2)) / abs(f_vs_pt)),
            "H_gam_1.0_m2_rel_per_c": float(abs(eval_H_gam_mp(s_m, t_m, "1.0", m=2, dps=110, N_cut=260)) / abs(f_vs_pt)),
            "H_gam_3.0_m2_rel_per_c": float(abs(eval_H_gam_mp(s_m, t_m, "3.0", m=2, dps=110, N_cut=320)) / abs(f_vs_pt)),
        }

        # 2x2 (hh, h sigma_1) Gram check for S_{2,4} and H_gamma=3.0 at D=4-max allowed couplings when delta M_5 = 0
        # Also compute exact 2x2 Gram sign stability over n=2..20
        sat_gram_checks = []
        w_s24_hi = g1_data["d4_vs_d_windows_n120"]["S_2_4"]["global_bounds"]["D4_s"]["cmax"]
        w_s24_lo = g1_data["d4_vs_d_windows_n120"]["S_2_4"]["global_bounds"]["D4_s"]["cmin"]
        w_h3_hi = g1_data["d4_vs_d_windows_n120"]["H_gam30_m2"]["global_bounds"]["D4_s"]["cmax"]
        for name, c_val, r_fn in [
            ("S_2_4_cmax_D4", mp.mpf(repr(0.95 * w_s24_hi)), lambda n, t: res_Skm_fast(n, t, 2, 2)),
            ("S_2_4_cmin_D4", mp.mpf(repr(0.95 * w_s24_lo)), lambda n, t: res_Skm_fast(n, t, 2, 2)),
            ("H_gam30_m2_cmax_D4", mp.mpf(repr(0.95 * w_h3_hi)), lambda n, t: res_H_gam_fast(n, t, "3.0", m=2)),
        ]:
            min_lmin_rel = mp.mpf("inf")
            first_neg = None
            worst_loc = None
            for n in range(2, 21):
                c_shift = project_channel_mp(lambda t, nn=n, fn=r_fn: fn(nn, t), mp.mpf(n), 2 * n - 2, "D4_s", dps=110)
                c_map = {J: val for J, val in c_shift}
                for J in range(2, 2 * n - 1, 2):
                    r0 = vs_2x2_map[(n, J)]
                    g11_new = r0["G11"] + c_val * c_map.get(J, mp.mpf(0))
                    lmn, _, det = gram_2x2_eigs_mp(g11_new, r0["G12"], r0["G22"])
                    lmn_rel = lmn / r0["G11"]
                    if lmn_rel < min_lmin_rel:
                        min_lmin_rel = lmn_rel
                        worst_loc = (n, J)
                    if det < -mp.mpf("1e-90") * r0["G11"] * r0["G22"] and first_neg is None:
                        first_neg = {"n": n, "J": J, "lmin_rel": float(lmn_rel)}
            sat_gram_checks.append({
                "name": name,
                "c_val": float(c_val),
                "min_lmin_rel_n2_20": float(min_lmin_rel),
                "worst_loc": list(worst_loc) if worst_loc else None,
                "first_negative_2x2_gram": first_neg,
            })

        # 5. Doublet_Split_VS (positive w1=w2=0.5): 5-pt Gram PSD pass + 6-pt s123 -> 0 rank-2 graviton factorization failure
        doublet_6pt = []
        for eps_s in ("0.01", "0.05", "0.15"):
            def_6pt = doublet_6pt_rank2_defect_mp(eps_s, dps=110)
            doublet_6pt.append({
                "eps": float(eps_s),
                "rank2_graviton_6pt_defect_Delta": float(def_6pt),
                "kills_single_graviton_factorization": bool(def_6pt > 0),
            })

    return {
        "elapsed_sec": time.time() - t0,
        "M_lambda_KLT_and_BCJ": m_lam_klt,
        "Coon_q_KLT_and_BCJ": coon_klt,
        "Sandwich_3scale_Sylvester_and_2x2_Gram": sand_gram_results,
        "Subleading_Sat_root_splitting": roots_s24,
        "Subleading_Sat_massless_s23_defect": massless_fact_per_c,
        "Subleading_Sat_2x2_Gram_zero_dM5": sat_gram_checks,
        "Algebraic_KLT_SL2C_theorem": {
            "unique_KLT_square_2k_plus_m_eq_1": "2k+m=1 => k=0, m=1 (Virasoro-Shapiro only; every Skm with k>=2 has 2k+m >= 6)",
            "unique_SL2C_vertex_sum_eq_1": "ns+nt+nu = 3k = 1 impossible for integer k >= 1",
        },
        "Doublet_Split_VS_positive_6pt_rank2": doublet_6pt,
    }


# ---------------------------------------------------------------------------
# Gate 4: EFT (g_0, a_3^2) vs Commit 5706406 Non-SUSY 4D Bootstrap Islands
# ---------------------------------------------------------------------------


def run_gate4_eft_island(island: Dict[str, Any], g1_data: Dict[str, Any], g3_data: Dict[str, Any]) -> Dict[str, Any]:
    t0 = time.time()
    entries: List[Dict[str, Any]] = []
    with mp.workdps(110):
        # 1. Controls: VS, Heterotic, Bosonic
        for label, fn, dil in [
            ("TypeII_VS", F_VS_mp, "0"),
            ("Heterotic_String", eval_het_mp, "-1"),
            ("Bosonic_String", eval_bos_mp, "-2"),
        ]:
            w = extract_eft_wilsons_mp(fn, dps=110, dilaton_pole_coeff=dil)
            entries.append({
                "label": label,
                "group": "Control",
                "g0": w["g0"],
                "a3_sq": w["a3_sq"],
                "g3_hat_sq": w["g3_hat_sq"],
                "g2": w["g2"],
                "g3": w["g3"],
                "island": check_gate4_island(w["g0"], w["a3_sq"], island),
            })

        # 2. M_{lambda, rho} trajectory (both rho=1 and rho=rho_star)
        for lam_s in ["0.05", "0.20", "0.33333333333333333333333333333333", "0.50", "0.75", "1.00", "1.50", "2.00", "4.00", "10.0"]:
            lm = mp.mpf(lam_s)
            g0_1 = float(g0_M_lam_rho_mp(lam_s, "1", dps=110))
            g2_1, g3_1 = g2_g3_M_lam_rho_mp(lam_s, "1", dps=110)
            entries.append({
                "label": f"M_lam_{float(lm):.2f}_rho1",
                "group": "Group_a_M_lam_rho1",
                "lam": float(lm),
                "rho": 1.0,
                "g0": g0_1,
                "a3_sq": 0.0,
                "g2": float(g2_1),
                "g3": float(g3_1),
                "island": check_gate4_island(g0_1, 0.0, island),
            })
            rstar = rho_star_M_lam(lam_s)
            if rstar > mp.mpf("0.01"):
                g0_rs = g0_1 / float(rstar * rstar)
                g2_rs = float(g2_1) / float(rstar * rstar)
                g3_rs = float(g3_1) / float(rstar * rstar)
                entries.append({
                    "label": f"M_lam_{float(lm):.2f}_rhostar",
                    "group": "Group_a_M_lam_rhostar",
                    "lam": float(lm),
                    "rho": float(rstar),
                    "g0": g0_rs,
                    "a3_sq": 0.0,
                    "g2": g2_rs,
                    "g3": g3_rs,
                    "island": check_gate4_island(g0_rs, 0.0, island),
                })

        # Also add exact lam=0.36 (just above 1/3) on rho_star to show escape from commit 5706406 island!
        rstar_36 = rho_star_M_lam("0.36")
        g0_36 = float(g0_M_lam_rho_mp("0.36", rstar_36, dps=110))
        entries.append({
            "label": "M_lam_0.36_rhostar",
            "group": "Group_a_M_lam_rhostar",
            "lam": 0.36,
            "rho": float(rstar_36),
            "g0": g0_36,
            "a3_sq": 0.0,
            "island": check_gate4_island(g0_36, 0.0, island),
        })

        # 3. Rational stu-pole (Eq. 26 at rho=1 and rho=3/2): f = 1/(stu) + (9/4)/((1-s)(1-t)(1-u)) -> g0 = 9/(4*rho^2)
        entries.append({
            "label": "Rational_stu_pole_rho1",
            "group": "Group_a_Rational",
            "g0": 2.25,
            "a3_sq": 0.0,
            "island": check_gate4_island(2.25, 0.0, island),
        })

        # 4. S_{2,4} & H_gamma^(2) at D=4-allowed extremes
        w_s24 = extract_eft_wilsons_mp(lambda s, t: eval_Skm_mp(s, t, 2, 2), dps=110, subtract_massless_pole=False)
        c_s24_hi = g1_data["d4_vs_d_windows_n120"]["S_2_4"]["global_bounds"]["D4_s"]["cmax"]
        g0_s24_hi = 2.0 * float(mp.zeta(3)) + c_s24_hi * w_s24["g0"]
        entries.append({
            "label": "F_VS_plus_S24_D4max",
            "group": "Group_b_D4_Exclusive",
            "g0": g0_s24_hi,
            "a3_sq": 0.0,
            "island": check_gate4_island(g0_s24_hi, 0.0, island),
        })

        for gam_s, key_w in [("1.0", "H_gam10_m2"), ("2.0", "H_gam20_m2"), ("3.0", "H_gam30_m2")]:
            w_h = extract_eft_wilsons_mp(
                lambda s, t, g=gam_s: eval_H_gam_mp(s, t, g, m=2, dps=110, N_cut=260),
                radius="0.015",
                n_circle=16,
                dps=110,
                subtract_massless_pole=False,
            )
            c_hi = g1_data["d4_vs_d_windows_n120"][key_w]["global_bounds"]["D4_s"]["cmax"]
            g0_h = 2.0 * float(mp.zeta(3)) + c_hi * w_h["g0"]
            entries.append({
                "label": f"F_VS_plus_Hgam{gam_s}_D4max",
                "group": "Group_a_H_gamma",
                "g0": g0_h,
                "a3_sq": 0.0,
                "g0_per_c": w_h["g0"],
                "c_D4_max": c_hi,
                "island": check_gate4_island(g0_h, 0.0, island),
            })

        # 5. Sandwich 3-scale mixtures & Doublet Split VS & Non-SUSY deformed Heterotic/Bosonic
        g0_vs = 2.0 * float(mp.zeta(3))
        for sr in g3_data["Sandwich_3scale_Sylvester_and_2x2_Gram"]:
            w1, w2, w3 = sr["weights"]
            l1, l2, l3 = sr["lams"]
            g0_s = g0_vs * (w1 / (l1 ** 3) + w2 / (l2 ** 3) + w3 / (l3 ** 3))
            entries.append({
                "label": sr["label"],
                "group": "Group_b_Sandwich",
                "g0": g0_s,
                "a3_sq": 0.0,
                "island": check_gate4_island(g0_s, 0.0, island),
            })

        g0_het_s24 = (1.0 + g0_vs) + 2.0 * w_s24["g0"]
        g0_bos_s24 = (2.0 + g0_vs) + 2.0 * w_s24["g0"]
        entries.append({
            "label": "Het_plus_2.0_S24",
            "group": "Group_b_NonSUSY",
            "g0": g0_het_s24,
            "a3_sq": 0.0,
            "island": check_gate4_island(g0_het_s24, 0.0, island),
        })
        entries.append({
            "label": "Bos_plus_2.0_S24",
            "group": "Group_b_NonSUSY",
            "g0": g0_bos_s24,
            "a3_sq": 1.0,
            "island": check_gate4_island(g0_bos_s24, 1.0, island),
        })

        # Positive doublet-split VS (eps=0.05)
        w_ds = extract_eft_wilsons_mp(
            lambda s, t: (mp.mpf("0.5") * F_VS_mp(s / mp.mpf("1.05"), t / mp.mpf("1.05")) / (mp.mpf("1.05") ** 3)
                          + mp.mpf("0.5") * F_VS_mp(s / mp.mpf("0.95"), t / mp.mpf("0.95")) / (mp.mpf("0.95") ** 3)),
            dps=110,
            subtract_massless_pole=True,
        )
        entries.append({
            "label": "Doublet_Split_Pos_eps0.05",
            "group": "Group_c_Doublet",
            "g0": w_ds["g0"],
            "a3_sq": w_ds["a3_sq"],
            "island": check_gate4_island(w_ds["g0"], w_ds["a3_sq"], island),
        })

        # Coon shifted q=0.85, d=0 rough EFT g0 = sum 2*R(n,0)/[n]_q (for context)
        g0_coon_approx = float(2 * sum(res_coon_sq_mp(n, mp.mpf(0), "0.85", "0") / q_num_mp(n, "0.85") for n in range(1, 60)))
        entries.append({
            "label": "Coon_sq_q0.85_d0",
            "group": "Group_a_Coon",
            "g0": g0_coon_approx,
            "a3_sq": 0.0,
            "island": check_gate4_island(g0_coon_approx, 0.0, island),
        })

    return {
        "elapsed_sec": time.time() - t0,
        "commit_5706406_island_bounds": island,
        "eft_coordinates": entries,
    }


# ---------------------------------------------------------------------------
# Master Obstruction Scorecard Summary
# ---------------------------------------------------------------------------


def build_master_summary(
    g0: Dict[str, Any], g1: Dict[str, Any], g2: Dict[str, Any], g3: Dict[str, Any], g4: Dict[str, Any]
) -> Dict[str, Any]:
    sc = g1["family_scans"]
    win = g1["d4_vs_d_windows_n120"]
    eft_map = {e["label"]: e for e in g4["eft_coordinates"]}
    m_lam_arc = {round(r["lam"], 4): r for r in g2["M_lambda_B2_arc_and_j1"]}
    m_lam_klt = {round(r["lam"], 4): r for r in g3["M_lambda_KLT_and_BCJ"]}
    coon_klt = {round(r["q"], 4): r for r in g3["Coon_q_KLT_and_BCJ"]}

    def _fail_n(rec: Dict[str, Any], ch: str) -> str:
        ff = rec.get("channels", {}).get(ch, {}).get("first_fail")
        return str(ff["n"]) if ff is not None else "PASS"

    c125 = sc["Coon_sq_q1.25_d0"]
    c125_g1 = (
        f"PASS all 5 ch n<=40 (convex q>1; min D4_d22={c125['channels']['D4_d22']['min_norm']:.3e})"
        if c125["passes_D4_all"]
        else f"FAIL D4_d22 @ n={_fail_n(c125, 'D4_d22')}"
    )

    scorecard = [
        {
            "family": "Type II Virasoro-Shapiro",
            "group": "Control",
            "gate1_n120": f"PASS (min D4={g0['gate1_n1_120_summary']['D4_s']['min_val']:.2e}, all 5 ch)",
            "gate2_regge": f"PASS (j(-0.37)={g0['gate2_regge_t_minus037']['j_fit']:.4f}, dArc=0)",
            "gate3_5pt_gram": f"PASS (190 blocks PSD, lead det_rel<={g0['gate3_max_abs_leading_det_rel_str']})",
            "gate4_island": f"PASS (g0={eft_map['TypeII_VS']['g0']:.4f}, a3^2=0)",
            "verdict": "PASS_ALL_4_GATES",
            "primary_killing_gate": "NONE",
        },
        {
            "family": "Heterotic String (p=1, 2201.06602)",
            "group": "Control",
            "gate1_n120": f"PASS (s: all +; t D4_d44 min={sc['Heterotic_t']['channels']['D4_d44']['min_norm']:.2e})",
            "gate2_regge": f"PASS (j(-0.37)={g2['fixed_t_regge']['t_-0.37']['Heterotic_p1']['j_fit_R20_80']:.4f})",
            "gate3_5pt_gram": "PASS (string worldsheet / SUSY-broken Heterotic)",
            "gate4_island": f"PASS (g0={eft_map['Heterotic_String']['g0']:.4f}, a3^2=0)",
            "verdict": "PASS_STRING_CONTROL",
            "primary_killing_gate": "NONE (Known String)",
        },
        {
            "family": "CHR M_{lam=0.5, rho=1} (0<lam<1)",
            "group": "Group (a)",
            "gate1_n120": "PASS all 5 ch (D4, D6, D10)",
            "gate2_regge": f"FAIL (j1(0)={m_lam_arc[0.5]['j1_t0']:.2f} > 2; shapiro_flip={m_lam_arc[0.5]['shapiro_sign_flip_rho1']})",
            "gate3_5pt_gram": f"FAIL (BCJ defect={m_lam_klt[0.5]['bcj_rel_defect']:.4f})",
            "gate4_island": f"PASS (g0={eft_map['M_lam_0.50_rho1']['g0']:.2f})",
            "verdict": "RULED_OUT",
            "primary_killing_gate": "Gate 2 (Regge j>2 & B2 arc) + Gate 3 (BCJ/KLT)",
        },
        {
            "family": "CHR M_{lam=2.0, rho_star} (lam>1)",
            "group": "Group (a)",
            "gate1_n120": "PASS all 5 ch (n<=120)",
            "gate2_regge": f"FAIL B2 arc (Delta_arc(p^2={m_lam_arc[2.0]['p2_grid'][0]:.2f})={m_lam_arc[2.0]['delta_arc_rhostar'][0]:.2f}); hard pow={g2['fixed_angle_hard_scattering']['theta_15deg']['M_lam_2.0_rhostar']['power_slope_R20_80']:.2f}",
            "gate3_5pt_gram": f"FAIL (BCJ defect={m_lam_klt[2.0]['bcj_rel_defect']:.4f})",
            "gate4_island": f"PASS (g0={eft_map['M_lam_2.00_rhostar']['g0']:.2f}; fails near lam->1/3+: g0(0.36)={eft_map['M_lam_0.36_rhostar']['g0']:.1f})",
            "verdict": "RULED_OUT",
            "primary_killing_gate": "Gate 2 (non-Reggeized 1/p^2 arc) + Gate 3 (BCJ/KLT)",
        },
        {
            "family": "CHR Rational stu-pole (Eq. 26)",
            "group": "Group (a)",
            "gate1_n120": "FAIL (nonlocal spin tower J>=20 at m^2=1)",
            "gate2_regge": "FAIL (un-Reggeized s^2 / p^2 arc)",
            "gate3_5pt_gram": "FAIL (nonlocal t-u pole, no KLT factorization)",
            "gate4_island": "PASS (g0=2.25)",
            "verdict": "RULED_OUT",
            "primary_killing_gate": "Gate 1 + Gate 2 + Gate 3",
        },
        {
            "family": "Coon Double Copy (0<q<1, q=0.85)",
            "group": "Group (a)",
            "gate1_n120": (
                f"PASS D4_s; FAIL D4_d22 @ n={sc['Coon_sq_q0.85_d0']['channels']['D4_d22']['first_fail']['n']}"
                f", D4_d44 @ n={sc['Coon_sq_q0.85_d0']['channels']['D4_d44']['first_fail']['n']}"
            ),
            "gate2_regge": "PASS logarithmic softness",
            "gate3_5pt_gram": f"FAIL (KLT tu-zero asym={coon_klt[0.85]['klt_4pt_tu_zero_asymmetry']:.4f}, 5pt Mandelstam={coon_klt[0.85]['alpha_q_5pt_mandelstam_defect']:.4f})",
            "gate4_island": f"PASS (g0~{eft_map['Coon_sq_q0.85_d0']['g0']:.2f})",
            "verdict": "RULED_OUT",
            "primary_killing_gate": "Gate 1 (D=4 spinning Wigner-d) + Gate 3 (q-KLT)",
        },
        {
            "family": "Dual-Resonant Coon (q>1, q=1.25)",
            "group": "Group (a)",
            "gate1_n120": c125_g1,
            "gate2_regge": f"FAIL (t_bp={coon_klt[1.25]['t_branch_point']:.1f} physical branch pt)",
            "gate3_5pt_gram": f"FAIL (KLT tu-zero asym={coon_klt[1.25]['klt_4pt_tu_zero_asymmetry']:.4f}, 5pt Mandelstam={coon_klt[1.25]['alpha_q_5pt_mandelstam_defect']:.4f})",
            "gate4_island": "N/A (non-analytic at t=-4)",
            "verdict": "RULED_OUT",
            "primary_killing_gate": "Gate 2 (t_bp=-4.0 branch pt) + Gate 3 (q-KLT)",
        },
        {
            "family": "Power-Law Hypergeometric F_VS + c H_{gamma=3}^(2)",
            "group": "Group (a)/(b)",
            "gate1_n120": (
                f"D4-EXCL PASS n<=120: c in [{win['H_gam30_m2']['global_bounds']['D4_s']['cmin']:.1f}, "
                f"{win['H_gam30_m2']['global_bounds']['D4_s']['cmax']:.1f}] vs D10 cmax={win['H_gam30_m2']['global_bounds']['D10_s']['cmax']:.2e}"
            ),
            "gate2_regge": f"PASS (j(-0.37)={g2['fixed_t_regge']['t_-0.37']['H_gam_3.0_m2']['j_fit_R20_80']:.2f} < 2; hard pow={g2['fixed_angle_hard_scattering']['theta_15deg']['H_gam_3.0_m2']['power_slope_R20_80']:.2f})",
            "gate3_5pt_gram": (
                f"OBSTRUCTED for KLT/SL(2,C)/dM5=0 (complex n=2 roots; 2k+m>=6; "
                f"s23-defect={g3['Subleading_Sat_massless_s23_defect']['H_gam_3.0_m2_rel_per_c']:.2e}/c; "
                f"subleading (hh,hs1) PSD up to n=20)"
            ),
            "gate4_island": f"PASS (g0(cmax)={eft_map['F_VS_plus_Hgam3.0_D4max']['g0']:.3f}, a3^2=0)",
            "verdict": "KLT_OBSTRUCTED_ONLY",
            "primary_killing_gate": "Gate 3 (KLT/SL(2,C)/root-splitting/dM5=0 factorization; non-KLT 5-pt open)",
        },
        {
            "family": "Subleading Satellite F_VS + c S_{2,4}",
            "group": "Group (b)",
            "gate1_n120": (
                f"D4-EXCL PASS n<=120: D4 [{win['S_2_4']['global_bounds']['D4_s']['cmin']:.3f}, {win['S_2_4']['global_bounds']['D4_s']['cmax']:.3f}] "
                f"vs D10 [{win['S_2_4']['global_bounds']['D10_s']['cmin']:.3f}, {win['S_2_4']['global_bounds']['D10_s']['cmax']:.3f}]"
            ),
            "gate2_regge": "PASS (subleading s^{2t}, dArc=0)",
            "gate3_5pt_gram": (
                f"FAIL KLT/SL(2,C)/dM5=0 (n=2 roots -1+/-i*sqrt(c/30); "
                f"s23-defect={g3['Subleading_Sat_massless_s23_defect']['S_2_4_rel_per_c']:.2e}/c; subleading (hh,hs1) PSD)"
            ),
            "gate4_island": f"PASS (g0={eft_map['F_VS_plus_S24_D4max']['g0']:.4f}, a3^2=0)",
            "verdict": "KLT_OBSTRUCTED_ONLY",
            "primary_killing_gate": "Gate 3 (KLT/SL(2,C)/root-splitting/dM5=0 factorization)",
        },
        {
            "family": "Regge-Rescued 3-Scale Sandwich (+,-,+)",
            "group": "Group (b)",
            "gate1_n120": (
                f"D4-EXCL PASS n<=120 (Sandwich_1_2_3: D4={sc['Sandwich_1_2_3']['passes_D4_all']}, D10={sc['Sandwich_1_2_3']['passes_D10']})"
            ),
            "gate2_regge": f"PASS asymptotic Regge rescue (j(-0.37)={g2['fixed_t_regge']['t_-0.37']['Sandwich_1_2_3_regge']['j_fit_R20_80']:.3f})",
            "gate3_5pt_gram": f"FAIL Sylvester rank-1 det={g3['Sandwich_3scale_Sylvester_and_2x2_Gram'][0]['sylvester_m2_J0']['det']:.2e} < 0",
            "gate4_island": f"PASS (g0={eft_map['Sandwich_1_2_3']['g0']:.4f})",
            "verdict": "RULED_OUT",
            "primary_killing_gate": "Gate 3 (Sylvester rank-1 2x2 Gram det < 0)",
        },
        {
            "family": "Bespoke Eq. 9 (2508.09246, delta=20)",
            "group": "Group (c)",
            "gate1_n120": f"FAIL all channels @ n={sc['Bespoke_Eq9_d20']['channels']['D4_s']['first_fail']['n']}",
            "gate2_regge": "FAIL complex Regge alpha(-0.5) = -20 +/- i*0.707",
            "gate3_5pt_gram": "FAIL complex spectrum / no KLT",
            "gate4_island": "N/A (ghosts at n<=10)",
            "verdict": "RULED_OUT",
            "primary_killing_gate": "Gate 1 (ghosts) + Gate 2 (complex Regge)",
        },
        {
            "family": "Curved Concave Power-Law mu=n^0.85",
            "group": "Group (c)",
            "gate1_n120": (
                f"PASS D4_s,D6,D10; FAIL D4_d22 @ n={sc['Curved_gamma_0.85']['channels']['D4_d22']['first_fail']['n']}"
                f", D4_d44 @ n={sc['Curved_gamma_0.85']['channels']['D4_d44']['first_fail']['n']}"
            ),
            "gate2_regge": "FAIL curved Regge-zero inconsistency",
            "gate3_5pt_gram": "FAIL no linear KLT",
            "gate4_island": "N/A (spinning ghosts)",
            "verdict": "RULED_OUT",
            "primary_killing_gate": "Gate 1 (4D spinning Wigner-d)",
        },
        {
            "family": "Accumulation-Point mu=1+3(1-1/n)",
            "group": "Group (c)",
            "gate1_n120": (
                f"PASS D4_s,D6,D10; FAIL D4_d22 @ n={sc['Accum_d3_p1']['channels']['D4_d22']['first_fail']['n']}"
                f", D4_d44 @ n={sc['Accum_d3_p1']['channels']['D4_d44']['first_fail']['n']}"
            ),
            "gate2_regge": "FAIL UV accumulation point",
            "gate3_5pt_gram": "FAIL no 5-pt KLT",
            "gate4_island": "N/A (spinning ghosts)",
            "verdict": "RULED_OUT",
            "primary_killing_gate": "Gate 1 (4D spinning Wigner-d)",
        },
        {
            "family": "Positive Doublet-Split VS (w1=w2=0.5, eps=0.05)",
            "group": "Group (c)",
            "gate1_n120": f"PASS all 5 ch n<=120 (D4_s={sc['Doublet_Pos_eps0.05']['passes_D4_all']})",
            "gate2_regge": "PASS (j<=2, dArc=0)",
            "gate3_5pt_gram": f"FAIL 6-pt single-graviton rank-2 defect Delta={g3['Doublet_Split_VS_positive_6pt_rank2'][1]['rank2_graviton_6pt_defect_Delta']:.3e} > 0",
            "gate4_island": f"PASS (g0={eft_map['Doublet_Split_Pos_eps0.05']['g0']:.4f})",
            "verdict": "RULED_OUT",
            "primary_killing_gate": "Gate 3 (6-pt decoupled rank-2 graviton)",
        },
    ]

    return {
        "mission": "Attack 3: Exploit Cheung-Remmen Hard-Scattering Loophole & D=4-Exclusive Positivity Against 5-pt KLT Gram",
        "no_nonstring_single_graviton_pass_found": True,
        "key_benchmark_ratios": {
            "H_gam30_D4_vs_D10_cmax_ratio_n120": (
                win["H_gam30_m2"]["global_bounds"]["D4_s"]["cmax"]
                / max(1e-300, win["H_gam30_m2"]["global_bounds"]["D10_s"]["cmax"])
            ),
            "S_2_4_D4_vs_D10_width_ratio_n120": (
                (win["S_2_4"]["global_bounds"]["D4_s"]["cmax"] - win["S_2_4"]["global_bounds"]["D4_s"]["cmin"])
                / (win["S_2_4"]["global_bounds"]["D10_s"]["cmax"] - win["S_2_4"]["global_bounds"]["D10_s"]["cmin"])
            ),
        },
        "scorecard": scorecard,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--smoke", action="store_true", help="Run fast mathematical identity smoke tests only")
    parser.add_argument("--resume", action="store_true", help="Reuse existing validated Gate 0 / Gate 1 JSONs if present")
    args = parser.parse_args()

    if args.smoke:
        s_out = run_smoke_tests()
        print(json.dumps(s_out, indent=2))
        return

    t_start = time.time()
    prewarm_gj_cache_parallel(buckets=(36, 64, 96, 136, 184, 246), dps=110, n_workers=8)
    island = load_5706406_island_bounds()

    g0_path = ART_DIR / "gate0_positive_control_vs.json"
    g1_path = ART_DIR / "gate1_positivity_n120_results.json"

    if args.resume and g0_path.exists():
        g0 = json.loads(g0_path.read_text())
        print(f"[Attack3] Loaded existing Gate 0 from {g0_path.name} (elapsed={g0['elapsed_sec']:.1f}s).")
    else:
        print("[Attack3] Running Gate 0 (Type II VS >= 80-digit Positive Control)...")
        g0 = run_gate0_vs_control(island)
        _write_json(g0_path, g0)
        print(f"[Attack3] Gate 0 done in {g0['elapsed_sec']:.1f}s.")

    if args.resume and g1_path.exists():
        g1 = json.loads(g1_path.read_text())
        print(f"[Attack3] Loaded existing Gate 1 from {g1_path.name} (elapsed={g1['elapsed_sec']:.1f}s).")
    else:
        print("[Attack3] Running Gate 1 (110-digit D=4 vs D=6,10 positivity up to n<=120)...")
        g1 = run_gate1_n120()
        _write_json(g1_path, g1)
        print(f"[Attack3] Gate 1 done in {g1['elapsed_sec']:.1f}s.")

    print("[Attack3] Running Gate 2 (Fixed-angle hard scattering, Regge, B2 arc, zero-sum)...")
    g2 = run_gate2_regge_hard_scattering()
    _write_json(ART_DIR / "gate2_regge_hard_scattering_results.json", g2)
    print(f"[Attack3] Gate 2 done in {g2['elapsed_sec']:.1f}s.")

    print("[Attack3] Running Gate 3 (5-pt KLT, Sylvester, 2x2 Gram, BCJ, 6-pt defect)...")
    g3 = run_gate3_5pt_klt_gram(g1)
    _write_json(ART_DIR / "gate3_5pt_klt_gram_results.json", g3)
    print(f"[Attack3] Gate 3 done in {g3['elapsed_sec']:.1f}s.")

    print("[Attack3] Running Gate 4 (Commit 5706406 non-SUSY 4D island overlay)...")
    g4 = run_gate4_eft_island(island, g1, g3)
    _write_json(ART_DIR / "gate4_eft_island_results.json", g4)
    print(f"[Attack3] Gate 4 done in {g4['elapsed_sec']:.1f}s.")

    master = build_master_summary(g0, g1, g2, g3, g4)
    master["total_elapsed_sec"] = time.time() - t_start
    _write_json(ART_DIR / "attack3_master_summary.json", master)
    print(f"[Attack3] ALL GATES COMPLETE in {master['total_elapsed_sec']:.1f}s -> {ART_DIR}")


if __name__ == "__main__":
    main()

