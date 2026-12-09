"""Portable pure NumPy+SciPy+stdlib 2-loop RGE engine for Wave 48 Track 3.

Synchronized identically with Wave 47 Track 3 (rge_core.py / pillar_c1.py)
without requiring python-flint so the exact same code runs identically on
DGX Spark (aarch64, Python 3.12 + NumPy 1.26 + SciPy 1.11) and locally.
"""
from __future__ import annotations

import json
import math
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, root

PI = math.pi
LOOP = 16.0 * PI * PI
MZ = 91.1876
MP = 2.43536e18
SMG = 3.29e15
TOP = 172.57
TOP_SIGMA = 0.29
HIGGS = 125.20
HIGGS_SIGMA = 0.11
ALPHAS = 0.1180
AE_INV = 127.95
SIN2 = 0.23122
V_EW = 246.22

RTOL = 1e-10
TIGHT = 1e-12

BASE_WEIGHT = 292
ANCHOR_20P5 = Q("3.92231443625155e17")
ANCHOR_100P5 = Q("4.732563972775e16")

SM_B = np.array([41.0 / 10.0, -19.0 / 6.0, -7.0])
SM_B2 = np.array([
    [199.0 / 50.0, 27.0 / 10.0, 44.0 / 5.0],
    [9.0 / 10.0, 35.0 / 6.0, 12.0],
    [11.0 / 10.0, 9.0 / 2.0, -26.0],
])
GAUGE_Y = np.array([
    [17.0 / 10.0, 1.0 / 2.0, 3.0 / 2.0],
    [3.0 / 2.0, 3.0 / 2.0, 1.0 / 2.0],
    [2.0, 2.0, 0.0],
])
Y_G = np.array([
    [17.0 / 20.0, 9.0 / 4.0, 8.0],
    [1.0 / 4.0, 9.0 / 4.0, 8.0],
    [9.0 / 4.0, 9.0 / 4.0, 0.0],
])
SM_ADJOINT = np.array([0.0, 2.0, 3.0])

YUK_SF = np.array([
    [29.0 / 90.0, 1.0 / 2.0, 40.0 / 9.0],
    [-1.0 / 90.0, 1.0 / 2.0, 40.0 / 9.0],
    [11.0 / 10.0, 1.0 / 2.0, 0.0],
])
YUK_SS = np.array([
    [2.0 / 9.0, 1.0 / 2.0, 22.0 / 9.0],
    [7.0 / 180.0, 1.0 / 2.0, 22.0 / 9.0],
    [13.0 / 20.0, 1.0 / 2.0, 0.0],
])

VL_SPECS: dict[str, tuple[int, int, Q, int]] = {
    "Q": (3, 2, Q(1, 6), 36),
    "D": (3, 1, Q(-1, 3), 18),
    "U": (3, 1, Q(2, 3), 18),
    "L": (1, 2, Q(-1, 2), 12),
    "E": (1, 1, Q(-1), 6),
}

# Pinned Wave 47 benchmark parameters (cross-checked against results.json)
S_BENCH = {"M_S_GeV": 1.0e7, "lambda_S": 0.04, "delta_lambda_H": 0.05}
AXION_FA_BENCH = 1.0e12

N1_PHI_BENCH = {
    "M_Phi1_GeV": 1.0e12,
    "M_Phi2_GeV": 3.0e12,
    "y_nu1": 0.005,
    "y_u1": 0.040,
    "y_nu2": 0.080,
    "y_u2": 0.080,
}

N2_FLAVON_BENCH = {
    "M_sigma_GeV": 3.0e11,
    "lambda_sigma": 0.04,
    "lambda_Hsigma": 0.02,
    "M_N_GeV": [2.0e11, 8.0e11, 3.0e12],
    "Tr_Ynu_sq_total": 0.0042416,
}


def repo_root() -> Path:
    here = Path(__file__).resolve().parent
    for parent in (here, *here.parents):
        if (parent / "exploratory" / "wave47_desert_complete_stability_unification_neutrinos").is_dir():
            return parent
    raise RuntimeError("Repository root with Wave 47 read-only lane not found")


def load_w47_baselines() -> dict[str, Any]:
    """Read exact C1a-N1 and C1a-N2 baseline records from Wave 47 results.json."""
    path = repo_root() / "exploratory" / "wave47_desert_complete_stability_unification_neutrinos" / "results.json"
    doc = json.loads(path.read_text(encoding="utf-8"))
    n1 = doc["C1"]["C1a_N1_benchmark"]
    n2 = doc["C1"]["C1a_N2_benchmark"]
    return {
        "w47_verdict": doc["verdict"],
        "C1a_N1": {
            "W": int(n1["species"]["W"]),
            "M_VL_GeV": float(n1["unification"]["M_VL_GeV"]),
            "M_U_GeV": float(n1["unification"]["M_U_GeV"]),
            "alpha_U": float(n1["unification"]["alpha_U"]),
            "ceiling_100p5_GeV": float(n1["species"]["ceiling_alpha100p5_GeV"]),
            "ceiling_20p5_GeV": float(n1["species"]["ceiling_alpha20p5_GeV"]),
            "lH_min_central": float(n1["unification"]["lH_min_central"]),
            "lH_min_top_p2sigma": float(n1["stress_tests"]["top_sigma_rows"]["2"]["lH_min"]),
            "lH_at_MU": float(n1["unification"]["lH_at_MU"]),
            "lH_at_MP": float(n1["unification"]["lH_at_MP"]),
            "lHS_at_MP": float(n1["unification"]["lHS_at_MP"]),
            "lS_at_MP": float(n1["unification"]["lS_at_MP"]),
            "M_S_GeV": float(n1["portal_params"]["M_S_GeV"]),
            "lambda_S_init": float(n1["portal_params"]["lambda_S"]),
            "delta_lambda_H": float(n1["portal_params"]["delta_lambda_H"]),
            "M_Phi1_GeV": float(n1["phi_params"]["M_Phi1_GeV"]),
            "M_Phi2_GeV": float(n1["phi_params"]["M_Phi2_GeV"]),
        },
        "C1a_N2": {
            "W": int(n2["species"]["W"]),
            "M_VL_GeV": float(n2["unification"]["M_VL_GeV"]),
            "M_U_GeV": float(n2["unification"]["M_U_GeV"]),
            "alpha_U": float(n2["unification"]["alpha_U"]),
            "ceiling_100p5_GeV": float(n2["species"]["ceiling_alpha100p5_GeV"]),
            "ceiling_20p5_GeV": float(n2["species"]["ceiling_alpha20p5_GeV"]),
            "lH_min_central": float(n2["unification"]["lH_min_central"]),
            "lH_min_top_p2sigma": float(n2["stress_tests"]["top_sigma_rows"]["2"]["lH_min"]),
            "lH_at_MU": float(n2["unification"]["lH_at_MU"]),
            "lH_at_MP": float(n2["unification"]["lH_at_MP"]),
            "lHS_at_MP": float(n2["unification"]["lHS_at_MP"]),
            "lS_at_MP": float(n2["unification"]["lS_at_MP"]),
            "M_S_GeV": float(n2["portal_params"]["M_S_GeV"]),
            "lambda_S_init": float(n2["portal_params"]["lambda_S"]),
            "delta_lambda_H": float(n2["portal_params"]["delta_lambda_H"]),
            "M_sigma_GeV": float(n2["flavon_params"]["M_sigma_GeV"]),
            "M_N_GeV": [float(v) for v in n2["flavon_params"]["M_N_GeV"]],
        },
        "clean_uv_baselines": doc["C3"]["clean_uv_baselines_strict_chh0_cR20"],
        "w43_bounds_sha256": doc["C3"]["gate_provenance"]["bounds_sha256"],
    }


def species_ceiling_exact_dec(weight: int, anchor: Q = ANCHOR_100P5) -> tuple[float, str]:
    """Compute anchor * sqrt(292 / weight) to 80 decimal digits using stdlib Decimal."""
    with localcontext() as c:
        c.prec = 80
        a_dec = Decimal(anchor.numerator) / Decimal(anchor.denominator)
        ratio = Decimal(BASE_WEIGHT) / Decimal(weight)
        val = a_dec * ratio.sqrt()
        return float(val), f"{val:.18e}"


def matter_shift(
    ferm_list: tuple[tuple[int, int, Q, int], ...] = (),
    scalar_list: tuple[tuple[int, int, Q, int], ...] = (),
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Exact 1-loop & 2-loop gauge + vacuum-polarization matter shifts."""
    db = np.zeros(3)
    db2 = np.zeros((3, 3))
    sf = np.zeros(3)
    ss = np.zeros(3)
    for col, wk, yf, nd in ferm_list:
        if nd == 0:
            continue
        cas = np.array([float(Q(3, 5) * yf * yf), 0.75 * (wk == 2), (4.0 / 3.0) * (col == 3)])
        dyn = np.array([cas[0] * col * wk, col * 0.5 * (wk == 2), wk * 0.5 * (col == 3)]) * (2 * nd)
        db += (2.0 / 3.0) * dyn
        db2 += np.diag((10.0 / 3.0) * SM_ADJOINT * dyn) + 2.0 * np.outer(dyn, cas)
        sf += dyn
    for col, wk, yf, nc in scalar_list:
        if nc == 0:
            continue
        cas = np.array([float(Q(3, 5) * yf * yf), 0.75 * (wk == 2), (4.0 / 3.0) * (col == 3)])
        dyn = np.array([cas[0] * col * wk, col * 0.5 * (wk == 2), wk * 0.5 * (col == 3)]) * (2 * nc)
        db += (1.0 / 6.0) * dyn
        db2 += np.diag((1.0 / 3.0) * SM_ADJOINT * dyn) + 2.0 * np.outer(dyn, cas)
        ss += dyn
    return db, db2, sf, ss


def add_shifts(
    s1: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None,
    s2: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None:
    if s1 is None:
        return s2
    if s2 is None:
        return s1
    return (s1[0] + s2[0], s1[1] + s2[1], s1[2] + s2[2], s1[3] + s2[3])


def full_2loop_rhs(
    _t: float,
    x: np.ndarray,
    shift: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None = None,
    portal_active: bool = True,
    extra_yuk_sq: tuple[float, float] = (0.0, 0.0),
    n_active_nu_seesaw: int = 0,
    flavon_active: bool = False,
    vl_mix_yuk_sq: float = 0.0,
) -> np.ndarray:
    """Full 2-loop MS-bar RGEs matching Wave 47 plus optional 2(Q+D) decay-mixing Yukawa."""
    gauge = x[:3]
    yuk = x[3:6]
    lH = x[6]
    lHS = x[7] if portal_active else 0.0
    lS = x[8] if portal_active else 0.0
    ynu = x[9] if n_active_nu_seesaw > 0 else 0.0
    lsig = x[10] if flavon_active else 0.0
    lHsig = x[11] if flavon_active else 0.0

    a, b, c = gs = gauge * gauge
    u, d, e = ys = yuk * yuk
    yn2 = ynu * ynu
    yn4 = (yn2 * yn2) / max(n_active_nu_seesaw, 1) if n_active_nu_seesaw > 0 else 0.0

    # Optional vector-like quark decay Yukawa y_mix * qbar H D (N_c = 3 colors, 2 copies -> 6*y_mix^2)
    # Represented conservatively as 2 copies of (Q, D) mixing with SM quarks via H:
    # sum_copy Tr(Y_mix^dag Y_mix) = 6 * y_mix^2, Tr((Y_mix^dag Y_mix)^2) = 6 * y_mix^4.
    ym2 = 6.0 * vl_mix_yuk_sq
    ym4 = 6.0 * (vl_mix_yuk_sq ** 2)

    y2 = 3.0 * u + 3.0 * d + e + yn2 + ym2
    h_tr = 3.0 * u * u + 3.0 * d * d + e * e + yn4 + ym4
    y4 = (
        (Y_G[0] @ gs) * u
        + (Y_G[1] @ gs) * d
        + 0.75 * (a + b) * e
        + (3.0 / 20.0 * a + 3.0 / 4.0 * b) * yn2
        + (Y_G[1] @ gs) * (ym2 / 3.0)
    )
    chi = 2.25 * (h_tr - (2.0 / 3.0) * u * d - (2.0 / 3.0) * e * yn2)

    g1_b = SM_B.copy()
    g2_b = SM_B2 @ gs - GAUGE_Y @ ys - np.array([3.0 / 10.0, 1.0 / 2.0, 0.0]) * yn2
    if vl_mix_yuk_sq > 0.0:
        g2_b = g2_b - np.array([1.0 / 2.0, 3.0 / 2.0, 2.0]) * (2.0 * vl_mix_yuk_sq)
    yn_phi_sq, yu_phi_sq = extra_yuk_sq
    if yn_phi_sq > 0.0 or yu_phi_sq > 0.0:
        g2_b = g2_b - np.array([3.0 / 10.0, 1.0 / 2.0, 0.0]) * yn_phi_sq
        g2_b = g2_b - np.array([17.0 / 10.0, 3.0 / 2.0, 2.0]) * yu_phi_sq

    y1 = 1.5 * np.array([u - d, d - u, e - yn2]) + y2 - Y_G @ gs
    y_common = -chi + 6.0 * lH * lH + 0.25 * lHS * lHS + 0.5 * lHsig * lHsig + 2.5 * y4
    y2t = (
        1.5 * u * u - 1.25 * u * d + 2.75 * d * d + y2 * (1.25 * d - 2.25 * u) - 12.0 * lH * u
        + (223.0 / 80.0 * a + 135.0 / 16.0 * b + 16.0 * c) * u
        - (43.0 / 80.0 * a - 9.0 / 16.0 * b + 16.0 * c) * d
        + (9.0 / 200.0 + 29.0 / 15.0) * a * a - 9.0 / 20.0 * a * b + 19.0 / 15.0 * a * c
        - 23.0 / 4.0 * b * b + 9.0 * b * c - 108.0 * c * c
    )
    y2b = (
        1.5 * d * d - 1.25 * u * d + 2.75 * u * u + y2 * (1.25 * u - 2.25 * d) - 12.0 * lH * d
        + (187.0 / 80.0 * a + 135.0 / 16.0 * b + 16.0 * c) * d
        - (79.0 / 80.0 * a - 9.0 / 16.0 * b + 16.0 * c) * u
        - (29.0 / 200.0 + 1.0 / 15.0) * a * a - 27.0 / 20.0 * a * b + 31.0 / 15.0 * a * c
        - 23.0 / 4.0 * b * b + 9.0 * b * c - 108.0 * c * c
    )
    y2e = (
        1.5 * e * e - 1.25 * e * yn2 + 2.75 * yn4 + y2 * (1.25 * yn2 - 2.25 * e) - 12.0 * lH * e
        + (387.0 / 80.0 * a + 135.0 / 16.0 * b) * e
        - (111.0 / 80.0 * a - 9.0 / 16.0 * b) * yn2
        + (51.0 / 200.0 + 33.0 / 5.0) * a * a + 27.0 / 20.0 * a * b - 23.0 / 4.0 * b * b
    )
    yuk2 = y_common + np.array([y2t, y2b, y2e])

    lH1 = (
        24.0 * lH * lH + 0.5 * lHS * lHS + lHsig * lHsig
        + (4.0 * y2 - 9.0 / 5.0 * a - 9.0 * b) * lH
        - 2.0 * h_tr + 27.0 / 200.0 * a * a + 9.0 / 20.0 * a * b + 9.0 / 8.0 * b * b
    )
    lH2 = (
        -312.0 * lH ** 3 - 5.0 * lH * lHS * lHS - 2.0 * lHS ** 3
        - 10.0 * lH * lHsig * lHsig - 4.0 * lHsig ** 3
        + (108.0 * b + 108.0 / 5.0 * a - 48.0 * y2) * lH * lH
        + (
            -73.0 / 8.0 * b * b + 117.0 / 20.0 * a * b + 1887.0 / 200.0 * a * a
            + 10.0 * y4 - h_tr - 42.0 * u * d - 14.0 * e * yn2
        ) * lH
        + (
            (497.0 / 8.0 - 24.0) * b ** 3
            - (97.0 / 40.0 + 24.0 / 5.0) * b * b * a
            - (717.0 / 200.0 + 24.0 / 5.0) * b * a * a
            - (531.0 / 1000.0 + 72.0 / 25.0) * a ** 3
        ) / 2.0
        - 32.0 * c * (u * u + d * d + 2.0 * vl_mix_yuk_sq ** 2)
        - 4.0 / 5.0 * a * (2.0 * u * u - d * d + 3.0 * e * e - 2.0 * vl_mix_yuk_sq ** 2)
        - 3.0 / 4.0 * b * b * y2
        + a / 2.0 * (
            (63.0 / 5.0 * b - 171.0 / 50.0 * a) * u
            + (27.0 / 5.0 * b + 9.0 / 10.0 * a) * (d + 2.0 * vl_mix_yuk_sq)
            + (33.0 / 5.0 * b - 9.0 / 2.0 * a) * e
            + (3.0 / 5.0 * b - 9.0 / 10.0 * a) * yn2
        )
        + 10.0 * (3.0 * u ** 3 + 3.0 * d ** 3 + e ** 3 + yn4 * yn2 + 6.0 * vl_mix_yuk_sq ** 3)
        - 6.0 * u * d * (u + d) - 2.0 * e * yn2 * (e + yn2)
    )

    if portal_active:
        lHS1 = lHS * (12.0 * lH + 4.0 * lHS + 6.0 * lS + 2.0 * y2 - 9.0 / 10.0 * a - 9.0 / 2.0 * b)
        lHS2 = lHS * (
            1671.0 / 400.0 * a * a + 9.0 / 8.0 * a * b - 145.0 / 16.0 * b * b
            + (72.0 / 5.0 * a + 72.0 * b - 24.0 * y2) * lH
            + (3.0 / 5.0 * a + 3.0 * b - 4.0 * y2) * lHS
            + 5.0 * y4 - 9.0 / 2.0 * h_tr - 21.0 * u * d - 7.0 * e * yn2
            - 60.0 * lH * lH - 72.0 * lH * lHS - 21.0 / 2.0 * lHS * lHS
            - 36.0 * lHS * lS - 30.0 * lS * lS - lHsig * lHsig
        )
        lS1 = 18.0 * lS * lS + 2.0 * lHS * lHS
        lS2 = (
            -204.0 * lS ** 3 - 20.0 * lHS * lHS * lS - 8.0 * lHS ** 3
            + (12.0 / 5.0 * a + 12.0 * b - 4.0 * y2) * lHS * lHS
        )
    else:
        lHS1 = lHS2 = lS1 = lS2 = 0.0

    if n_active_nu_seesaw > 0:
        yn_mode_sq = yn2 / n_active_nu_seesaw
        dy_nu1 = 1.5 * (yn_mode_sq - e) + y2 - (9.0 / 20.0 * a + 9.0 / 4.0 * b)
        dy_nu2 = (
            y_common + 1.5 * yn_mode_sq ** 2 - 1.25 * yn_mode_sq * e + 2.75 * e * e
            + y2 * (1.25 * e - 2.25 * yn_mode_sq) - 12.0 * lH * yn_mode_sq
            + (93.0 / 80.0 * a + 135.0 / 16.0 * b) * yn_mode_sq
            - (183.0 / 80.0 * a - 9.0 / 16.0 * b) * e
            + (35.0 / 200.0 + 3.0 / 10.0) * a * a - 27.0 / 20.0 * a * b - 23.0 / 4.0 * b * b
        )
        dynu_dt = ynu * (dy_nu1 + dy_nu2 / LOOP)
    else:
        dynu_dt = 0.0

    if flavon_active:
        lsig1 = 20.0 * lsig * lsig + 2.0 * lHsig * lHsig
        lsig2 = (
            -240.0 * lsig ** 3 - 20.0 * lHsig * lHsig * lsig - 8.0 * lHsig ** 3
            + (12.0 / 5.0 * a + 12.0 * b - 4.0 * y2) * lHsig * lHsig
        )
        lHsig1 = lHsig * (12.0 * lH + 4.0 * lHsig + 8.0 * lsig + 2.0 * y2 - 9.0 / 10.0 * a - 9.0 / 2.0 * b)
        lHsig2 = lHsig * (
            1671.0 / 400.0 * a * a + 9.0 / 8.0 * a * b - 145.0 / 16.0 * b * b
            + (72.0 / 5.0 * a + 72.0 * b - 24.0 * y2) * lH
            + (3.0 / 5.0 * a + 3.0 * b - 4.0 * y2) * lHsig
            + 5.0 * y4 - 9.0 / 2.0 * h_tr - 21.0 * u * d
            - 60.0 * lH * lH - 72.0 * lH * lHsig - 11.0 * lHsig * lHsig
            - 48.0 * lHsig * lsig - 40.0 * lsig * lsig - 0.5 * lHS * lHS
        )
    else:
        lsig1 = lsig2 = lHsig1 = lHsig2 = 0.0

    if shift is not None:
        db, db2, sf, ss = shift
        g1_b = g1_b + db
        g2_b = g2_b + db2 @ gs
        yuk2 = yuk2 + YUK_SF @ (sf * gs * gs) + YUK_SS @ (ss * gs * gs)
        s1f, s2f, _ = sf
        s1s, s2s, _ = ss
        lH2 += ((s1f + 11.0 / 20.0 * s1s) * a * a + (5.0 * s2f + 11.0 / 4.0 * s2s) * b * b) * lH
        lH2 -= (
            (6.0 / 25.0 * a ** 3 + 2.0 / 5.0 * a * a * b) * s1f
            + (2.0 * b ** 3 + 2.0 / 5.0 * a * b * b) * s2f
            + (21.0 / 200.0 * a ** 3 + 7.0 / 40.0 * a * a * b) * s1s
            + (7.0 / 8.0 * b ** 3 + 7.0 / 40.0 * a * b * b) * s2s
        )
        if portal_active:
            lHS2 += ((0.5 * s1f + 11.0 / 40.0 * s1s) * a * a + (2.5 * s2f + 11.0 / 8.0 * s2s) * b * b) * lHS
        if flavon_active:
            lHsig2 += ((0.5 * s1f + 11.0 / 40.0 * s1s) * a * a + (2.5 * s2f + 11.0 / 8.0 * s2s) * b * b) * lHsig

    return np.array([
        gauge[0] * a * (g1_b[0] + g2_b[0] / LOOP),
        gauge[1] * b * (g1_b[1] + g2_b[1] / LOOP),
        gauge[2] * c * (g1_b[2] + g2_b[2] / LOOP),
        yuk[0] * (y1[0] + yuk2[0] / LOOP),
        yuk[1] * (y1[1] + yuk2[1] / LOOP),
        yuk[2] * (y1[2] + yuk2[2] / LOOP),
        lH1 + lH2 / LOOP,
        lHS1 + lHS2 / LOOP,
        lS1 + lS2 / LOOP,
        dynu_dt,
        lsig1 + lsig2 / LOOP,
        lHsig1 + lHsig2 / LOOP,
    ]) / LOOP


def integrate_stage(rhs, t_lo: float, t_hi: float, y0: np.ndarray, rtol: float = RTOL, stop: bool = True):
    def cutoff(_t, v):
        max_alpha = float(np.max(v[:3] ** 2)) / (4.0 * PI)
        max_yuk2 = float(max(np.max(v[3:6] ** 2), v[9] ** 2))
        max_quart = float(max(np.max(np.abs(v[6:9])), np.max(np.abs(v[10:12]))))
        return min(1.0 - max_alpha, 4.0 * PI - max_yuk2, 4.0 * PI - max_quart)

    cutoff.terminal = True
    cutoff.direction = -1
    sol = solve_ivp(
        rhs, (t_lo, t_hi), y0, method="DOP853",
        rtol=rtol, atol=rtol / 100.0, max_step=0.5, dense_output=True,
        events=cutoff if stop else None,
    )
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol


def initial_sm(sigma: int = 0, higgs_sigma: int = 0, rtol: float = RTOL) -> tuple[float, np.ndarray]:
    mt = TOP + TOP_SIGMA * sigma
    mh = HIGGS + HIGGS_SIGMA * higgs_sigma
    das = (ALPHAS - 0.1184) / 0.0007
    yt = 0.93690 + 0.00556 * (mt - 173.34) - 0.00042 * das
    lam = 0.12604 + 0.00206 * (mh - 125.15) - 0.00004 * (mt - 173.34)
    g3 = 1.1666 + 0.00314 * das - 0.00046 * (mt - 173.34)
    target = np.sqrt(4.0 * PI / AE_INV * np.array([5.0 / (3.0 * (1.0 - SIN2)), 1.0 / SIN2]))
    tail = np.array([g3, yt, 0.0156, 0.0100, lam, 0.0, 0.0, 0.0, 0.0, 0.0])

    def residual(g12: np.ndarray) -> np.ndarray:
        sol = integrate_stage(
            lambda t, y: full_2loop_rhs(t, y, None, False),
            math.log(mt), math.log(MZ), np.r_[g12, tail], rtol=rtol, stop=False,
        )
        return sol.y[:2, -1] - target

    fit = root(residual, target, tol=1e-12)
    if np.max(np.abs(residual(fit.x))) > 1e-12:
        raise RuntimeError(f"SM matching failed: {fit.message}")
    return mt, np.r_[fit.x, tail]


def evolve_architecture(
    arch: str,
    m_vl: float,
    lambda_s: float = 0.04,
    delta_lH: float = 0.05,
    m_s: float = 1.0e7,
    vl_mix_yuk: float = 0.0,
    top_sigma: int = 0,
    rtol: float = RTOL,
) -> dict[str, Any]:
    """Evolve full 2-loop RGEs for C1a_N1 or C1a_N2 from m_t to M_P with dense trajectory."""
    mt, x0 = initial_sm(sigma=top_sigma, rtol=rtol)
    sh_vl = matter_shift((
        (VL_SPECS["Q"][0], VL_SPECS["Q"][1], VL_SPECS["Q"][2], 2),
        (VL_SPECS["D"][0], VL_SPECS["D"][1], VL_SPECS["D"][2], 2),
    ))
    events: list[tuple[float, str, dict[str, Any]]] = [
        (math.log(m_s), "S", {"lambda_S": lambda_s, "delta_lambda_H": delta_lH}),
        (math.log(m_vl), "VL", {"shift": sh_vl, "vl_mix_yuk_sq": vl_mix_yuk * vl_mix_yuk}),
    ]
    if arch == "C1a_N1":
        sh_phi1 = matter_shift((), ((1, 2, Q(1, 2), 1),))
        sh_phi2 = matter_shift((), ((1, 2, Q(1, 2), 1),))
        events.extend([
            (math.log(N1_PHI_BENCH["M_Phi1_GeV"]), "SHIFT", {
                "shift": sh_phi1,
                "add_extra_yuk_sq": (N1_PHI_BENCH["y_nu1"] ** 2, N1_PHI_BENCH["y_u1"] ** 2),
            }),
            (math.log(N1_PHI_BENCH["M_Phi2_GeV"]), "SHIFT", {
                "shift": sh_phi2,
                "add_extra_yuk_sq": (N1_PHI_BENCH["y_nu2"] ** 2, N1_PHI_BENCH["y_u2"] ** 2),
            }),
        ])
    elif arch == "C1a_N2":
        events.extend([
            (math.log(N2_FLAVON_BENCH["M_N_GeV"][0]), "SEESAW", {"n_active": 1, "tr_ynu_sq": N2_FLAVON_BENCH["Tr_Ynu_sq_total"] * 0.05}),
            (math.log(N2_FLAVON_BENCH["M_sigma_GeV"]), "FLAVON", N2_FLAVON_BENCH),
            (math.log(N2_FLAVON_BENCH["M_N_GeV"][1]), "SEESAW", {"n_active": 2, "tr_ynu_sq": N2_FLAVON_BENCH["Tr_Ynu_sq_total"] * 0.25}),
            (math.log(N2_FLAVON_BENCH["M_N_GeV"][2]), "SEESAW", {"n_active": 3, "tr_ynu_sq": N2_FLAVON_BENCH["Tr_Ynu_sq_total"]}),
        ])
    else:
        raise ValueError(f"Unknown architecture: {arch}")

    ordered = sorted(events, key=lambda e: e[0])
    t_cur = math.log(mt)
    t_end = math.log(MP)
    y_cur = x0.copy()
    portal_on = False
    flavon_on = False
    n_nu = 0
    extra_yk = (0.0, 0.0)
    shift = None
    ymix2 = 0.0
    perturbative = True
    segments: list[tuple[float, float, Any]] = []

    lH_min = float(y_cur[6])
    lS_min = float("inf")
    stab_margin_min = float("inf")
    max_alpha = float(np.max(y_cur[:3] ** 2)) / (4.0 * PI)
    max_quart = float(abs(y_cur[6]))

    def _record(sol, pon: bool, fon: bool) -> None:
        nonlocal lH_min, lS_min, stab_margin_min, max_alpha, max_quart, perturbative
        ts = np.linspace(sol.t[0], sol.t[-1], 80)
        ys = sol.sol(ts)
        lH_min = min(lH_min, float(np.min(ys[6])))
        max_alpha = max(max_alpha, float(np.max(ys[:3] ** 2)) / (4.0 * PI))
        max_quart = max(max_quart, float(max(np.max(np.abs(ys[6:9])), np.max(np.abs(ys[10:12])))))
        if pon:
            lS_min = min(lS_min, float(np.min(ys[8])))
            marg = ys[7] + 2.0 * np.sqrt(np.maximum(ys[6], 0.0) * np.maximum(ys[8], 0.0))
            stab_margin_min = min(stab_margin_min, float(np.min(marg)))
        if fon:
            lS_min = min(lS_min, float(np.min(ys[10])))
            marg_f = ys[11] + 2.0 * np.sqrt(np.maximum(ys[6], 0.0) * np.maximum(ys[10], 0.0))
            stab_margin_min = min(stab_margin_min, float(np.min(marg_f)))
        if sol.status != 0:
            perturbative = False

    for te, kind, payload in ordered:
        if te > t_end:
            break
        if te > t_cur + 1e-12:
            sol = integrate_stage(
                lambda t, v, sh=shift, po=portal_on, ek=extra_yk, nn=n_nu, fo=flavon_on, ym=ymix2: full_2loop_rhs(
                    t, v, sh, po, ek, nn, fo, ym
                ),
                t_cur, te, y_cur, rtol=rtol, stop=True,
            )
            _record(sol, portal_on, flavon_on)
            segments.append((float(sol.t[0]), float(sol.t[-1]), sol))
            y_cur = sol.y[:, -1].copy()
            t_cur = float(sol.t[-1])
            if not perturbative:
                break
        if kind == "S":
            dlam = payload["delta_lambda_H"]
            lS0 = payload["lambda_S"]
            y_cur[6] += dlam
            y_cur[7] = math.sqrt(4.0 * lS0 * dlam) if dlam > 0.0 else 0.0
            y_cur[8] = lS0
            portal_on = True
        elif kind == "VL":
            shift = add_shifts(shift, payload["shift"])
            ymix2 = payload["vl_mix_yuk_sq"]
        elif kind == "SHIFT":
            shift = add_shifts(shift, payload["shift"])
            if "add_extra_yuk_sq" in payload:
                extra_yk = (
                    extra_yk[0] + payload["add_extra_yuk_sq"][0],
                    extra_yk[1] + payload["add_extra_yuk_sq"][1],
                )
        elif kind == "FLAVON":
            l_sig = payload["lambda_sigma"]
            l_Hsig = payload["lambda_Hsigma"]
            y_cur[6] += (l_Hsig * l_Hsig) / (4.0 * l_sig)
            y_cur[10] = l_sig
            y_cur[11] = l_Hsig
            flavon_on = True
        elif kind == "SEESAW":
            n_nu = payload["n_active"]
            y_cur[9] = math.sqrt(payload["tr_ynu_sq"])

    if perturbative and t_end > t_cur + 1e-12:
        sol = integrate_stage(
            lambda t, v, sh=shift, po=portal_on, ek=extra_yk, nn=n_nu, fo=flavon_on, ym=ymix2: full_2loop_rhs(
                t, v, sh, po, ek, nn, fo, ym
            ),
            t_cur, t_end, y_cur, rtol=rtol, stop=True,
        )
        _record(sol, portal_on, flavon_on)
        segments.append((float(sol.t[0]), float(sol.t[-1]), sol))
        y_cur = sol.y[:, -1].copy()
        t_cur = float(sol.t[-1])

    def eval_at_mu(mu: float) -> np.ndarray:
        t = math.log(max(min(mu, MP), mt))
        for t0, t1, sol in segments:
            if t0 - 1e-9 <= t <= t1 + 1e-9:
                return sol.sol(min(max(t, t0), t1))
        return segments[-1][2].y[:, -1]

    return {
        "arch": arch,
        "mt": mt,
        "y_end_MP": y_cur,
        "perturbative": bool(perturbative and abs(t_cur - t_end) < 1e-9),
        "lH_min": lH_min,
        "lS_min": lS_min if math.isfinite(lS_min) else None,
        "portal_stability_margin_min": stab_margin_min if math.isfinite(stab_margin_min) else None,
        "max_alpha": max_alpha,
        "max_quart": max_quart,
        "stable_and_perturbative": bool(
            perturbative
            and abs(t_cur - t_end) < 1e-9
            and lH_min > 0.0
            and (lS_min is None or lS_min > 0.0)
            and (stab_margin_min is None or stab_margin_min > 0.0)
            and max_alpha < 1.0
            and max_quart < 4.0 * PI
        ),
        "segments": segments,
        "eval_at_mu": eval_at_mu,
    }
