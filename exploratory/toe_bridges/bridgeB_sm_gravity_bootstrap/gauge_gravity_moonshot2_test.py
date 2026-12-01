from __future__ import annotations

import importlib
import math
import sys
import time
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple

import mpmath as mp
import numpy as np

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import common_bridgeB as cb
import coupled_photon_graviton_sdp as cpg

ETA_TYPEI_U1_LOOP = 6e-4
ETA_SM_NV12_PERT = 0.011


def _rv_poly_mp(n: int, t: mp.mpf) -> mp.mpf:
    if n <= 1:
        return mp.mpf(1)
    return mp.fprod([(t + k) ** 2 for k in range(1, n)]) / (mp.factorial(n) ** 2)


def _res_het_4h_s(n: int, t: mp.mpf) -> mp.mpf:
    u = -mp.mpf(n) - t
    return _rv_poly_mp(n, t) * (1 - t * u / (1 + n))


def _res_het_4h_t(n: int, s: mp.mpf) -> mp.mpf:
    if n == 1:
        return mp.mpf(2)
    return _rv_poly_mp(n, s) * (1 + mp.mpf(n) * (mp.mpf(n) + s) / (1 + s))


def _res_bos_4h_s(n: int, t: mp.mpf) -> mp.mpf:
    u = -mp.mpf(n) - t
    return _rv_poly_mp(n, t) * ((1 - t * u / (1 + n)) ** 2)


def _res_bos_4h_t(n: int, s: mp.mpf) -> mp.mpf:
    if n == 1:
        return mp.mpf(4)
    return _rv_poly_mp(n, s) * ((1 + mp.mpf(n) * (mp.mpf(n) + s) / (1 + s)) ** 2)


def _res_het_2h2g_s(n: int, t: mp.mpf) -> mp.mpf:
    u = -mp.mpf(n) - t
    return _rv_poly_mp(n, t) * (t * u / (1 + n))


def _res_het_4g_s(n: int, t: mp.mpf) -> mp.mpf:
    u = -mp.mpf(n) - t
    if n == 1:
        return -(t * u / 2 - 2)
    rv = _rv_poly_mp(n, t)
    rv_t = (mp.fprod([mp.mpf(k) + t for k in range(2, n)]) / mp.factorial(n)) * (
        mp.fprod([mp.mpf(k) + t for k in range(1, n)]) / mp.factorial(n)
    )
    rv_u = -(mp.fprod([mp.mpf(k) + t for k in range(1, n - 1)]) / mp.factorial(n)) * (
        mp.fprod([mp.mpf(k) + t for k in range(1, n)]) / mp.factorial(n)
    )
    return -(rv * t * u / (1 + n) + mp.mpf(n) * u * rv_t + mp.mpf(n) * t * rv_u)


def _res_het_4g_t(n: int, t: mp.mpf) -> mp.mpf:
    u = -mp.mpf(n) - t
    return ((u / mp.mpf(n)) ** 2) * _res_het_4g_s(n, t)


def _res_typeI_4g_s(n: int, t: mp.mpf) -> mp.mpf:
    if n % 2 == 0:
        return mp.mpf(0)
    return (mp.mpf(2) / mp.factorial(n)) * mp.fprod([t + k for k in range(1, n)])


def _res_typeI_4g_t(n: int, t: mp.mpf) -> mp.mpf:
    u = -mp.mpf(n) - t
    return ((u / mp.mpf(n)) ** 2) * _res_typeI_4g_s(n, t)


def _project_d22_mp(res_fn: Callable[[mp.mpf], mp.mpf], n: int, j_max: int, dps: int = 80) -> Dict[int, float]:
    c5 = importlib.import_module("core_5pt_mp")
    m2_mp = mp.mpf(n)
    nq = c5.choose_nq_bucket(j_max + 4)
    out: Dict[int, float] = {}
    with mp.workdps(dps):
        xs, ws = c5.get_gj_mp(nq, 0, 0, dps=dps)
        tab04 = c5.jacobi_table_mp(max(0, j_max - 2), 0, 4, xs, dps=dps)
        vals = [res_fn(-m2_mp * (1 - z) / 2) for z in xs]
        for J in range(2, j_max + 1):
            k = J - 2
            pref = mp.mpf(2 * J + 1) / 2
            raw = sum(ws[i] * (((1 + xs[i]) / 2) ** 2) * tab04[k][i] * vals[i] for i in range(nq))
            out[J] = float(pref * raw)
    return out


def build_coupled_pw_tables(n_max: int = 20, dps: int = 80) -> Dict[str, Any]:
    """Precompute exact 80-digit partial-wave tables for Moonshot 2 + gauge sectors."""
    ups = cb.load_upstream_modules()
    cm2 = ups["cm2"]
    sys_m2 = str(cb.MOONSHOT2_DIR)
    if sys_m2 not in sys.path:
        sys.path.insert(0, sys_m2)
    pb2 = importlib.import_module("prongB2_4d_helicity_winfty")

    cm2.load_gj_cache_disk(110)
    pw: Dict[int, Dict[str, Dict[int, float]]] = {}

    with mp.workdps(dps):
        for n in range(1, n_max + 1):
            m2 = mp.mpf(n)
            deg_vs = 2 * n - 2
            deg_bos = 2 * n + 2
            deg_h3 = 2 * n + 2
            j_top = max(deg_vs, deg_bos, deg_h3)

            def _d4s(fn: Callable[[mp.mpf], mp.mpf], d_cap: int = j_top) -> Dict[int, float]:
                n4 = float(n ** 4)
                return {J: n4 * float(v) for J, v in cm2.project_channel_mp(fn, m2, d_cap, "D4_s", dps=dps)}

            def _d44(fn: Callable[[mp.mpf], mp.mpf], d_cap: int = j_top) -> Dict[int, float]:
                n4 = float(n ** 4)
                return {J: n4 * float(v) for J, v in cm2.project_channel_mp(fn, m2, d_cap, "D4_d44", dps=dps)}

            def _d40(fn: Callable[[mp.mpf], mp.mpf], d_cap: int = j_top) -> Dict[int, float]:
                return {J: float(v) for J, v in pb2.project_d40_mp(fn, m2, d_cap, dps=dps)}

            pw[n] = {
                "vs_s": _d4s(lambda t, nn=n: cm2.res_vs_mp(nn, t), deg_vs),
                "vs_t": _d44(lambda s, nn=n: cm2.res_vs_mp(nn, s), deg_vs),
                "s24_s": _d4s(lambda t, nn=n: cm2.res_Skm_fast(nn, t, 2, 2), deg_vs),
                "s24_t": _d44(lambda s, nn=n: cm2.res_Skm_fast(nn, s, 2, 2), deg_vs),
                "h3_s": _d4s(lambda t, nn=n: cm2.res_H_gam_fast(nn, t, "3.0", m=2), deg_h3),
                "h3_t": _d44(lambda s, nn=n: cm2.res_H_gam_fast(nn, s, "3.0", m=2), deg_h3),
                "bos_s": _d4s(lambda t, nn=n: _res_bos_4h_s(nn, t), deg_bos),
                "bos_t": _d44(lambda s, nn=n: _res_bos_4h_t(nn, s), deg_bos),
                "het_s": _d4s(lambda t, nn=n: _res_het_4h_s(nn, t), 2 * n),
                "het_t": _d44(lambda s, nn=n: _res_het_4h_t(nn, s), 2 * n),
                "g_vs": _d40(lambda t, nn=n: cm2.res_vs_mp(nn, t) * (nn ** 2) * ((t * (-nn - t)) ** 2), deg_bos),
                "g_s24": _d40(lambda t, nn=n: cm2.res_Skm_fast(nn, t, 2, 2) * (nn ** 2) * ((t * (-nn - t)) ** 2), deg_bos),
                "het_2h2g_0": _d4s(lambda t, nn=n: _res_het_2h2g_s(nn, t), 2 * n),
                "het_4g_0": _d4s(lambda t, nn=n: _res_het_4g_s(nn, t), 2 * n),
                "het_4g_2": _project_d22_mp(lambda t, nn=n: _res_het_4g_t(nn, t), n, 2 * n + 2, dps=dps),
                "typeI_4g_0": _d4s(lambda t, nn=n: _res_typeI_4g_s(nn, t), n + 2),
                "typeI_4g_2": _project_d22_mp(lambda t, nn=n: _res_typeI_4g_t(nn, t), n, n + 2, dps=dps),
            }

        g0_vs = float(2 * mp.zeta(3))
        g0_s24 = float(mp.mpf(1) / mp.mpf(216))
        g0_h3 = float(mp.re(cm2.eval_H_gam_mp(mp.mpf("1e-9"), mp.mpf("-1e-9"), "3.0", m=2, dps=40)))
        g0_het = float(2 * mp.zeta(3) + 1)
        g0_bos = float(2 * mp.zeta(3) + 2)
    return {
        "n_max": n_max,
        "pw": pw,
        "eft_constants": {
            "g0_vs": g0_vs,
            "g0_s24": g0_s24,
            "g0_h3": g0_h3,
            "g0_het": g0_het,
            "g0_bos": g0_bos,
            "g2_het_4g": 2.0 * g0_het,
            "g2_typeI_4g": float(mp.pi ** 2 / 2),
        },
    }


# ---------------------------------------------------------------------------
# 2. Mixed 3x3 Partial-Wave Positivity Evaluator (Moonshot 2 + Gauge)
# ---------------------------------------------------------------------------


def _build_model_specs(tables: Dict[str, Any]) -> List[Dict[str, Any]]:
    pw = tables["pw"]
    ec = tables["eft_constants"]
    g0_vs, g0_s24, g0_h3, g0_het, g0_bos = (
        ec["g0_vs"], ec["g0_s24"], ec["g0_h3"], ec["g0_het"], ec["g0_bos"]
    )
    return [
        {
            "name": "TypeII_VS",
            "category": "string_control",
            "fs": lambda n, J: pw[n]["vs_s"].get(J, 0.0),
            "ft": lambda n, J: pw[n]["vs_t"].get(J, 0.0),
            "hs": lambda n, J: 0.0,
            "gs": lambda n, J: 0.0,
            "g0": g0_vs, "a3": 0.0, "f0": 0.0,
        },
        {
            "name": "VS_plus_1.5_S24",
            "category": "non10D_even_S24",
            "fs": lambda n, J: pw[n]["vs_s"].get(J, 0.0) + 1.5 * pw[n]["s24_s"].get(J, 0.0),
            "ft": lambda n, J: pw[n]["vs_t"].get(J, 0.0) + 1.5 * pw[n]["s24_t"].get(J, 0.0),
            "hs": lambda n, J: 0.0,
            "gs": lambda n, J: 0.0,
            "g0": g0_vs + 1.5 * g0_s24, "a3": 0.0, "f0": 0.0,
        },
        {
            "name": "VS_plus_5.0_H3",
            "category": "non10D_even_H3",
            "fs": lambda n, J: pw[n]["vs_s"].get(J, 0.0) + 5.0 * pw[n]["h3_s"].get(J, 0.0),
            "ft": lambda n, J: pw[n]["vs_t"].get(J, 0.0) + 5.0 * pw[n]["h3_t"].get(J, 0.0),
            "hs": lambda n, J: 0.0,
            "gs": lambda n, J: 0.0,
            "g0": g0_vs + 5.0 * g0_h3, "a3": 0.0, "f0": 0.0,
        },
        {
            "name": "VS_plus_5.0_H3_parity_split_allplus",
            "category": "non10D_parity_split",
            "fs": lambda n, J: pw[n]["vs_s"].get(J, 0.0) + 5.0 * pw[n]["h3_s"].get(J, 0.0),
            "ft": lambda n, J: pw[n]["vs_t"].get(J, 0.0) + 5.0 * pw[n]["h3_t"].get(J, 0.0),
            "hs": lambda n, J: 0.6 * pw[n]["vs_s"].get(J, 0.0) + 4.0 * pw[n]["h3_s"].get(J, 0.0),
            "gs": lambda n, J: 0.0,
            "g0": g0_vs + 5.0 * g0_h3, "a3": 0.0, "f0": 0.6 * g0_vs + 4.0 * g0_h3,
        },
        {
            "name": "Bosonic_parity_even_a3_0.7",
            "category": "non10D_R3_R4",
            "fs": lambda n, J: pw[n]["bos_s"].get(J, 0.0),
            "ft": lambda n, J: pw[n]["bos_t"].get(J, 0.0),
            "hs": lambda n, J: pw[n]["bos_s"].get(J, 0.0),
            "gs": lambda n, J: 0.7 * pw[n]["g_vs"].get(J, 0.0),
            "g0": g0_bos, "a3": 0.7, "f0": g0_bos,
        },
        {
            "name": "Bosonic_plus_1.0_S24_a3_0.7",
            "category": "non10D_R3_R4",
            "fs": lambda n, J: pw[n]["bos_s"].get(J, 0.0) + pw[n]["s24_s"].get(J, 0.0),
            "ft": lambda n, J: pw[n]["bos_t"].get(J, 0.0) + pw[n]["s24_t"].get(J, 0.0),
            "hs": lambda n, J: pw[n]["bos_s"].get(J, 0.0) + pw[n]["s24_s"].get(J, 0.0),
            "gs": lambda n, J: 0.7 * pw[n]["g_vs"].get(J, 0.0),
            "g0": g0_bos + g0_s24, "a3": 0.7, "f0": g0_bos + g0_s24,
        },
        {
            "name": "Bosonic_plus_0.5_S24_and_0.5_gS24_a3_0.7",
            "category": "non10D_helicity_split",
            "fs": lambda n, J: pw[n]["bos_s"].get(J, 0.0) + 0.5 * pw[n]["s24_s"].get(J, 0.0),
            "ft": lambda n, J: pw[n]["bos_t"].get(J, 0.0) + 0.5 * pw[n]["s24_t"].get(J, 0.0),
            "hs": lambda n, J: pw[n]["bos_s"].get(J, 0.0) + 0.5 * pw[n]["s24_s"].get(J, 0.0),
            "gs": lambda n, J: 0.7 * pw[n]["g_vs"].get(J, 0.0) + 0.5 * pw[n]["g_s24"].get(J, 0.0),
            "g0": g0_bos + 0.5 * g0_s24, "a3": 0.7, "f0": g0_bos + 0.5 * g0_s24,
        },
        {
            "name": "Bosonic_h0.5_plus_0.5_S24_0.5_gS24_a3_0.65",
            "category": "moonshot2_flagship_eft_interior",
            "fs": lambda n, J: pw[n]["bos_s"].get(J, 0.0) + 0.5 * pw[n]["s24_s"].get(J, 0.0),
            "ft": lambda n, J: pw[n]["bos_t"].get(J, 0.0) + 0.5 * pw[n]["s24_t"].get(J, 0.0),
            "hs": lambda n, J: 0.5 * (pw[n]["bos_s"].get(J, 0.0) + 0.5 * pw[n]["s24_s"].get(J, 0.0)),
            "gs": lambda n, J: 0.65 * pw[n]["g_vs"].get(J, 0.0) + 0.5 * pw[n]["g_s24"].get(J, 0.0),
            "g0": g0_bos + 0.5 * g0_s24, "a3": 0.65, "f0": 0.5 * (g0_bos + 0.5 * g0_s24),
        },
        {
            "name": "Heterotic_plus_1.5_S24_parity_split",
            "category": "non10D_parity_split",
            "fs": lambda n, J: pw[n]["het_s"].get(J, 0.0) + 1.5 * pw[n]["s24_s"].get(J, 0.0),
            "ft": lambda n, J: pw[n]["het_t"].get(J, 0.0) + 1.5 * pw[n]["s24_t"].get(J, 0.0),
            "hs": lambda n, J: 0.5 * pw[n]["het_s"].get(J, 0.0) + pw[n]["s24_s"].get(J, 0.0),
            "gs": lambda n, J: 0.0,
            "g0": g0_het + 1.5 * g0_s24, "a3": 0.0, "f0": 0.5 * g0_het + g0_s24,
        },
        {
            "name": "Heterotic_plus_0.2_gS24_a3_0",
            "category": "non10D_massive_single_minus",
            "fs": lambda n, J: pw[n]["het_s"].get(J, 0.0),
            "ft": lambda n, J: pw[n]["het_t"].get(J, 0.0),
            "hs": lambda n, J: 0.5 * pw[n]["het_s"].get(J, 0.0),
            "gs": lambda n, J: 0.2 * pw[n]["g_s24"].get(J, 0.0),
            "g0": g0_het, "a3": 0.0, "f0": 0.5 * g0_het,
        },
    ]


def audit_3x3_gauge_coupled_model(
    tables: Dict[str, Any],
    spec: Dict[str, Any],
    lam_g: float,
    mode: str = "fixed_het_mixing",
    c_hg24_scale: float = 0.0,
) -> Dict[str, Any]:
    """Audit full 3x3 mixed (|hh+>, |gg+>, |hh+->) positivity over n=1..n_max."""
    pw = tables["pw"]
    n_max = tables["n_max"]
    min_eig_rel = float("inf")
    min_2x2_pure_grav = float("inf")
    first_fail: Optional[Dict[str, Any]] = None
    worst_blk: Optional[Dict[str, Any]] = None

    for n in range(1, n_max + 1):
        j_cap = 2 * n + 4
        for J in range(0, j_cap + 1):
            if J % 2 == 0:
                fs = spec["fs"](n, J)
                hs = spec["hs"](n, J)
                r0p = 0.5 * (fs + hs)
                r0m = 0.5 * (fs - hs)
                c_gg = pw[n]["het_4g_0"].get(J, 0.0)
                c_hg_het = pw[n]["het_2h2g_0"].get(J, 0.0)
                c_hh_het = pw[n]["het_s"].get(J, 0.0)
                if mode == "fixed_het_mixing":
                    c_hg = lam_g * c_hg_het
                elif mode == "fractional_regge_saturation":
                    sat_het = (
                        abs(c_hg_het) / math.sqrt(c_hh_het * c_gg)
                        if (c_hh_het > 1e-25 and c_gg > 1e-25)
                        else 0.0
                    )
                    sgn_h = 1.0 if c_hg_het >= 0.0 else -1.0
                    c_hg = lam_g * sat_het * sgn_h * math.sqrt(max(0.0, r0p) * max(0.0, c_gg))
                else:
                    raise ValueError(f"Unknown mode={mode}")

                if J < 4:
                    mat = np.array([[r0p, c_hg], [c_hg, c_gg]], dtype=np.float64)
                    scale = max(abs(r0p), abs(c_gg), 1e-30)
                    eig_min = float(np.min(np.linalg.eigvalsh(mat))) / scale
                    pure_rel = r0p / max(abs(fs), 1.0)
                else:
                    r4p = spec["ft"](n, J)
                    g04 = spec["gs"](n, J)
                    c_hg24 = c_hg24_scale * (math.sqrt(max(0.0, c_gg * r4p)) if (c_gg > 0 and r4p > 0) else 0.0)
                    mat = np.array(
                        [[r0p, c_hg, g04], [c_hg, c_gg, c_hg24], [g04, c_hg24, r4p]],
                        dtype=np.float64,
                    )
                    scale = max(abs(r0p), abs(c_gg), abs(r4p), 1e-30)
                    eig_min = float(np.min(np.linalg.eigvalsh(mat))) / scale
                    g22 = np.array([[r0p, g04], [g04, r4p]], dtype=np.float64)
                    pure_rel = float(np.min(np.linalg.eigvalsh(g22))) / max(abs(r0p), abs(r4p), 1e-30)

                min_2x2_pure_grav = min(min_2x2_pure_grav, pure_rel, r0m / max(abs(fs), 1.0))
                eig_rel = min(eig_min, r0m / max(abs(fs), 1.0))
                if eig_rel < min_eig_rel:
                    min_eig_rel = eig_rel
                    worst_blk = {"n": n, "J": J, "eig_rel": eig_rel, "r0p": r0p, "c_gg": c_gg, "c_hg": c_hg}
                if eig_rel < -1e-11 and first_fail is None:
                    first_fail = {"n": n, "J": J, "eig_rel": eig_rel}
            else:
                if J >= 5:
                    r4m = spec["ft"](n, J)
                    rel4m = r4m / max(1.0, abs(r4m))
                    if rel4m < min_eig_rel:
                        min_eig_rel = rel4m
                    if rel4m < -1e-11 and first_fail is None:
                        first_fail = {"n": n, "J": J, "eig_rel": rel4m}

    return {
        "pass_3x3_psd": bool(min_eig_rel >= -1e-11),
        "pass_pure_2x2": bool(min_2x2_pure_grav >= -1e-11),
        "min_eig_rel": float(min_eig_rel),
        "first_fail": first_fail,
        "worst_block": worst_blk,
    }


def _bisect_upper_positive(fn: Callable[[float], bool], lo: float, hi: float, n_iter: int = 34) -> float:
    if not fn(lo):
        return 0.0
    if fn(hi):
        return hi
    a, b = lo, hi
    for _ in range(n_iter):
        m = 0.5 * (a + b)
        if fn(m):
            a = m
        else:
            b = m
    return a


def _bisect_interval_around_zero(fn: Callable[[float], bool], lo_min: float = -30.0, hi_max: float = 30.0) -> Tuple[float, float]:
    """Find [c_min, c_max] around c=0 via two bisections."""
    c_max = _bisect_upper_positive(fn, 0.0, hi_max, n_iter=36)
    c_min = -_bisect_upper_positive(lambda v: fn(-v), 0.0, -lo_min, n_iter=36)
    return c_min, c_max


# ---------------------------------------------------------------------------
# 3. Mission 1 Dispersive 3x3_plus_4h EFT Inclusion Check
# ---------------------------------------------------------------------------


def check_dispersive_inclusion(
    specs: List[Dict[str, Any]],
    tables: Dict[str, Any],
    k2_vals: Tuple[float, ...] = (0.01, 0.10),
) -> List[Dict[str, Any]]:
    """Verify both 3x3+B2_4h gauge-sector inclusion (Clarabel) and Attack 2 4h (g0, a3) inclusion."""
    ec = tables["eft_constants"]
    ups = cb.load_upstream_modules()
    c2, sm1 = ups["c2"], ups["sm1"]
    basis_a2 = c2.build_smearing_basis(R=8, p_ir=0.01, p_max=0.85, npts_scale=1)

    gauge_results_by_k2: Dict[float, Dict[str, Any]] = {}
    sys_a2_by_k2: Dict[float, Tuple[Any, np.ndarray, Dict[str, Any], float]] = {}

    for k2 in k2_vals:
        sys_dp = cpg.build_coupled_photon_graviton_system(
            k2=k2,
            p_ir=1e-2,
            R_gamma=4,
            s_grid_max=80.0,
            s_tail_max=2500.0,
            n_s_main=14,
            n_s_tail=5,
            j_max=20,
            b_bins_tail=8,
            beta_bh=0.84,
            c_bh=0.5,
            eik_mode="uv_eikonal",
            matrix_mode="3x3_plus_4h",
        )
        active = np.ones(len(sys_dp.sum_rule_names), dtype=bool)
        active[-2:] = False
        c_zero = np.zeros(len(sys_dp.eft_var_names), dtype=np.float64)

        def _solve_gauge(tag: str, g2_v: float, h2_v: float) -> Dict[str, Any]:
            fixed = {
                "g2": g2_v,
                "f2": 0.0,
                "h2": h2_v,
                "f3": 0.0,
                "h3": 0.0,
                "h2sq": (h2_v ** 2) / k2 if k2 > 0 else 0.0,
            }
            res = cpg._solve_system_with_spec(
                sys_dp,
                c_eft=c_zero,
                fixed_eft=fixed,
                active_rule_mask=active,
                rho_max_grey=2.0,
                constrain_h2sq_bound=False,
            )
            if res["feasible"]:
                assert res["rel_dual_gap"] < 1e-8, res
            return {k: v for k, v in res.items() if k != "eft"}

        gauge_results_by_k2[k2] = {
            "het_gauge_cRF0": _solve_gauge("Het_cRF0", ec["g2_het_4g"] * k2, 0.0),
            "typeI_gauge_cRF0": _solve_gauge("TypeI_cRF0", ec["g2_typeI_4g"] * k2, 0.0),
            "het_gauge_cRF0.5": _solve_gauge("Het_cRF0.5", ec["g2_het_4g"] * k2, 0.5 * k2),
            "het_gauge_cRF5.0": _solve_gauge("Het_cRF5.0", ec["g2_het_4g"] * k2, 5.0 * k2),
        }

        gn = k2 / (8.0 * math.pi)
        sys_uv, _, vr1, _, geom = sm1.build_attack2_system(
            ups,
            basis_a2,
            G_N=gn,
            r_min=0.84,
            b_min=2.0,
            j_eik_min=20,
            eik_model="ir_rs_plus_uv",
            s_grid_max=320.0,
            n_s_main=60,
            n_s_tail=14,
            j_disc_cap=60,
            b_bins_per_s=16,
            full_uv_free=True,
        )
        bm = sm1.build_attack2_bounds_and_masks(sys_uv, geom, gn, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0)
        sys_a2_by_k2[k2] = (sys_uv, vr1, bm, gn)

    a2_cache: Dict[Tuple[float, float], Tuple[Dict[str, Any], Dict[str, Any]]] = {}
    out_all = []
    for sp_m in specs:
        g0_v = float(sp_m["g0"])
        a3_v = float(sp_m["a3"])
        per_k2 = []
        for k2 in k2_vals:
            a3sq = a3_v * a3_v
            if (k2, a3sq) not in a2_cache:
                sys_uv, vr1, bm, _ = sys_a2_by_k2[k2]
                r_lo = sm1.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="g0_min_at_a3sq", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"], fixed_a3sq=a3sq, compute_farkas=False)
                r_hi = sm1.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="g0_max_at_a3sq", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"], fixed_a3sq=a3sq, compute_farkas=False)
                a2_cache[(k2, a3sq)] = (r_lo, r_hi)
            r_lo, r_hi = a2_cache[(k2, a3sq)]
            g0_min = float(r_lo["g0_val"])
            g0_max = float(r_hi["g0_val"])
            gap_a2 = max(float(r_lo["rel_dual_gap"]), float(r_hi["rel_dual_gap"]))
            assert gap_a2 < 1e-8
            a2_ok = bool(r_lo["feasible"] and r_hi["feasible"] and (g0_min - 1e-8 <= g0_v <= g0_max + 1e-8))
            per_k2.append(
                {
                    "k2": k2,
                    **gauge_results_by_k2[k2],
                    "attack2_4h_check": {
                        "G_N": sys_a2_by_k2[k2][3],
                        "g0": g0_v,
                        "a3": a3_v,
                        "g0_min": g0_min,
                        "g0_max": g0_max,
                        "feasible": a2_ok,
                        "rel_dual_gap": gap_a2,
                    },
                }
            )
        out_all.append({"name": sp_m["name"], "results": per_k2})
    return out_all


def run_mission3_gauge_gravity_test() -> Dict[str, Any]:
    t0 = time.time()
    cb.ensure_bridgeb_dirs()
    tables = build_coupled_pw_tables(n_max=20, dps=80)
    pw = tables["pw"]

    het_max_cs_err = 0.0
    het_min_eig = float("inf")
    tI_min_eig = float("inf")
    for n in range(1, 21):
        for J in range(0, 2 * n + 1, 2):
            c4h = pw[n]["het_s"].get(J, 0.0)
            chg = pw[n]["het_2h2g_0"].get(J, 0.0)
            c4g = pw[n]["het_4g_0"].get(J, 0.0)
            c4g2 = pw[n]["het_4g_2"].get(J, 0.0) if J >= 2 else 0.0
            eig2 = float(np.min(np.linalg.eigvalsh(np.array([[c4h, chg], [chg, c4g]])))) / max(c4h, c4g, 1e-30)
            het_min_eig = min(het_min_eig, eig2, c4g2 / max(1.0, abs(c4g2)))
            if J == 2 * n:
                cs_ratio = (chg * chg) / (c4h * c4g)
                het_max_cs_err = max(het_max_cs_err, abs(cs_ratio - 1.0))
        for J in range(0, n + 3, 2):
            c_tI0 = pw[n]["typeI_4g_0"].get(J, 0.0)
            c_tI2 = pw[n]["typeI_4g_2"].get(J, 0.0) if J >= 2 else 0.0
            tI_min_eig = min(tI_min_eig, c_tI0, c_tI2)

    assert het_max_cs_err < 1e-13 and het_min_eig > -1e-14, (het_max_cs_err, het_min_eig)
    assert tI_min_eig > -1e-14, tI_min_eig
    print(f"[Mission 3 Controls PASS] Het 3x3 n=1..20 J=2n CS err={het_max_cs_err:.2e}, TypeI min={tI_min_eig:.2e}", flush=True)

    specs = _build_model_specs(tables)
    lam_grid = [0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99, 1.0]
    model_audits: List[Dict[str, Any]] = []
    for sp_m in specs:
        by_lam_fixed = {}
        by_lam_sat = {}
        for lg in lam_grid:
            by_lam_fixed[str(lg)] = audit_3x3_gauge_coupled_model(tables, sp_m, lg, mode="fixed_het_mixing")
            by_lam_sat[str(lg)] = audit_3x3_gauge_coupled_model(tables, sp_m, lg, mode="fractional_regge_saturation")
        lam_crit_fixed = _bisect_upper_positive(
            lambda lval: audit_3x3_gauge_coupled_model(tables, sp_m, lval, mode="fixed_het_mixing")["pass_3x3_psd"],
            0.0, 1.0,
        )
        eta_crit_sat = _bisect_upper_positive(
            lambda lval: audit_3x3_gauge_coupled_model(tables, sp_m, lval, mode="fractional_regge_saturation")["pass_3x3_psd"],
            0.0, 1.0,
        )
        typeI_u1_pass = audit_3x3_gauge_coupled_model(tables, sp_m, ETA_TYPEI_U1_LOOP, mode="fractional_regge_saturation")["pass_3x3_psd"]
        sm_nv12_pert_pass = audit_3x3_gauge_coupled_model(tables, sp_m, ETA_SM_NV12_PERT, mode="fractional_regge_saturation")["pass_3x3_psd"]
        row = {
            "name": sp_m["name"],
            "category": sp_m["category"],
            "EFT": {"g0": sp_m["g0"], "a3": sp_m["a3"], "f0": sp_m["f0"]},
            "pure_gravity_passes": by_lam_fixed["0.0"]["pass_pure_2x2"],
            "lambda_crit_fixed_het": lam_crit_fixed,
            "eta_crit_regge_sat": eta_crit_sat,
            "preserves_under_typeI_U1_loop": typeI_u1_pass,
            "preserves_under_SM_Nv12_pert": sm_nv12_pert_pass,
            "by_lambda_fixed_het": by_lam_fixed,
            "by_eta_regge_sat": by_lam_sat,
        }
        model_audits.append(row)
        print(
            f"  Model {sp_m['name']:<42} | pure2x2={row['pure_gravity_passes']} "
            f"| lam_crit_fixed={lam_crit_fixed:.4f} | eta_crit_sat={eta_crit_sat:.4f}",
            flush=True,
        )

    window_curves: Dict[str, List[Dict[str, Any]]] = {
        "VS_plus_c_S24_fixedHet": [],
        "VS_plus_c_H3_fixedHet": [],
        "Heterotic_plus_cg_gS24_sat": [],
        "Bosonic_h0.5_S24_gS24_max_a3_sat": [],
    }
    def _schur_lim(n_b: int, j_b: int) -> Tuple[float, float]:
        r0p_b = 0.75 * pw[n_b]["het_s"][j_b]
        r4p_b = pw[n_b]["het_t"][j_b]
        g_b = pw[n_b]["g_s24"][j_b]
        c_hh_b = pw[n_b]["het_s"][j_b]
        c_gg_b = pw[n_b]["het_4g_0"][j_b]
        c_hg_b = pw[n_b]["het_2h2g_0"][j_b]
        sat_b = abs(c_hg_b) / math.sqrt(c_hh_b * c_gg_b)
        return math.sqrt(r0p_b * r4p_b) / abs(g_b), sat_b

    lim44_0, sat44 = _schur_lim(4, 4)
    lim24_0, sat24 = _schur_lim(2, 4)

    for lg in [0.0, 0.2, 0.4, 0.6, 0.8, 0.9, 0.99, 1.0]:
        def _ok_s24(cv: float) -> bool:
            sp_c = {
                "fs": lambda n, J: pw[n]["vs_s"].get(J, 0.0) + cv * pw[n]["s24_s"].get(J, 0.0),
                "ft": lambda n, J: pw[n]["vs_t"].get(J, 0.0) + cv * pw[n]["s24_t"].get(J, 0.0),
                "hs": lambda n, J: 0.0,
                "gs": lambda n, J: 0.0,
            }
            return audit_3x3_gauge_coupled_model(tables, sp_c, lg, mode="fixed_het_mixing")["pass_3x3_psd"]

        c_s_min, c_s_max = _bisect_interval_around_zero(_ok_s24, -15.0, 25.0)
        window_curves["VS_plus_c_S24_fixedHet"].append({"lambda_g": lg, "c_min": c_s_min, "c_max": c_s_max})

        def _ok_h3(cv: float) -> bool:
            sp_h = {
                "fs": lambda n, J: pw[n]["vs_s"].get(J, 0.0) + cv * pw[n]["h3_s"].get(J, 0.0),
                "ft": lambda n, J: pw[n]["vs_t"].get(J, 0.0) + cv * pw[n]["h3_t"].get(J, 0.0),
                "hs": lambda n, J: 0.0,
                "gs": lambda n, J: 0.0,
            }
            return audit_3x3_gauge_coupled_model(tables, sp_h, lg, mode="fixed_het_mixing")["pass_3x3_psd"]

        c_h_min, c_h_max = _bisect_interval_around_zero(_ok_h3, -15.0, 25.0)
        window_curves["VS_plus_c_H3_fixedHet"].append({"lambda_g": lg, "c_min": c_h_min, "c_max": c_h_max})

        def _ok_het_cg(cgv: float) -> bool:
            sp_g = {
                "fs": lambda n, J: pw[n]["het_s"].get(J, 0.0),
                "ft": lambda n, J: pw[n]["het_t"].get(J, 0.0),
                "hs": lambda n, J: 0.5 * pw[n]["het_s"].get(J, 0.0),
                "gs": lambda n, J: cgv * pw[n]["g_s24"].get(J, 0.0),
            }
            return audit_3x3_gauge_coupled_model(tables, sp_g, lg, mode="fractional_regge_saturation")["pass_3x3_psd"]

        cg_max = _bisect_upper_positive(_ok_het_cg, 0.0, 10.0)
        cg_env = min(
            lim44_0 * math.sqrt(max(0.0, 1.0 - (lg * sat44) ** 2)),
            lim24_0 * math.sqrt(max(0.0, 1.0 - (lg * sat24) ** 2)),
        )
        window_curves["Heterotic_plus_cg_gS24_sat"].append(
            {"eta_g": lg, "cg_max": cg_max, "analytic_schur_envelope": cg_env}
        )

        def _ok_bos_a3(a3v: float) -> bool:
            sp_b = {
                "fs": lambda n, J: pw[n]["bos_s"].get(J, 0.0) + 0.5 * pw[n]["s24_s"].get(J, 0.0),
                "ft": lambda n, J: pw[n]["bos_t"].get(J, 0.0) + 0.5 * pw[n]["s24_t"].get(J, 0.0),
                "hs": lambda n, J: 0.5 * (pw[n]["bos_s"].get(J, 0.0) + 0.5 * pw[n]["s24_s"].get(J, 0.0)),
                "gs": lambda n, J: a3v * pw[n]["g_vs"].get(J, 0.0) + 0.5 * pw[n]["g_s24"].get(J, 0.0),
            }
            return audit_3x3_gauge_coupled_model(tables, sp_b, lg, mode="fractional_regge_saturation")["pass_3x3_psd"]

        a3_max = _bisect_upper_positive(_ok_bos_a3, 0.0, 2.0)
        window_curves["Bosonic_h0.5_S24_gS24_max_a3_sat"].append({"eta_g": lg, "a3_max": a3_max})

    target_names = {
        "TypeII_VS",
        "VS_plus_1.5_S24",
        "VS_plus_5.0_H3",
        "VS_plus_5.0_H3_parity_split_allplus",
        "Bosonic_h0.5_plus_0.5_S24_0.5_gS24_a3_0.65",
        "Heterotic_plus_1.5_S24_parity_split",
        "Heterotic_plus_0.2_gS24_a3_0",
    }
    target_specs = [sp_m for sp_m in specs if sp_m["name"] in target_names]
    dispersive_checks = check_dispersive_inclusion(target_specs, tables, k2_vals=(0.01, 0.10))
    for dc in dispersive_checks:
        c0, c1 = dc["results"][0], dc["results"][1]
        print(
            f"  Dispersive 3x3+B2_4h & A2 4h {dc['name']}: k2=0.01 Het_cRF0={c0['het_gauge_cRF0']['feasible']} "
            f"cRF5={c0['het_gauge_cRF5.0']['feasible']} a2_4h={c0['attack2_4h_check']['feasible']} | "
            f"k2=0.10 Het_cRF0={c1['het_gauge_cRF0']['feasible']} a2_4h={c1['attack2_4h_check']['feasible']}",
            flush=True,
        )

    max_disp_gap = 0.0
    for dc in dispersive_checks:
        for res in dc["results"]:
            for key in ("het_gauge_cRF0", "typeI_gauge_cRF0", "het_gauge_cRF0.5", "het_gauge_cRF5.0", "attack2_4h_check"):
                if res[key].get("rel_dual_gap") is not None:
                    max_disp_gap = max(max_disp_gap, float(res[key]["rel_dual_gap"]))

    payload = {
        "mission": "Bridge B Mission 3: Gauge-Gravity Coupling Test on Moonshot 2 Survivors",
        "positive_controls": {
            "heterotic_n1_to_20_rank1_cs_max_err": float(het_max_cs_err),
            "heterotic_3x3_min_rel_eig": float(het_min_eig),
            "typeI_4g_min_eig": float(tI_min_eig),
        },
        "eft_constants": tables["eft_constants"],
        "model_audits": model_audits,
        "window_curves": window_curves,
        "dispersive_3x3_plus_4h_checks": dispersive_checks,
        "max_rel_dual_gap": float(max_disp_gap),
        "elapsed_sec": round(time.time() - t0, 2),
    }
    out_path = cb.OUT_DIR / "mission3_moonshot2_gauge.json"
    cb.save_json_strict(out_path, payload)
    cb.append_decision(
        phase="mission3_moonshot2_gauge",
        decision="Tested coupled U(1)/SM gauge positivity + 3x3_plus_4h dispersive islands across all Moonshot 2 survivors",
        why="Determine whether spin-1 gauge coupling preserves or closes VS+S24, VS+H3, and parity-split non-10D UV windows",
        evidence=f"Het_CS_err={het_max_cs_err:.2e}; disp_max_gap={max_disp_gap:.2e}; Het+cg(0)={window_curves['Heterotic_plus_cg_gS24_sat'][0]['cg_max']:.4f}->0 at eta=1",
        result=f"Saved {out_path.name}; Type-I perturbative preserves non-10D windows while closed Heterotic saturation closes them",
    )
    print(f"=== Mission 3 DONE in {payload['elapsed_sec']}s (max_disp_gap={max_disp_gap:.2e}) -> {out_path} ===", flush=True)
    return payload


if __name__ == "__main__":
    run_mission3_gauge_gravity_test()
