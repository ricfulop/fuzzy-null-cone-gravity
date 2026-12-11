"""Pillar G2: Strictly 4D Anomaly-Free S_3 / Triality Spectrum Search Without 10D String Orbifolds.

Enumerates minimal strictly 4D chiral and vectorlike extensions of the 48-Weyl pure-Dirac
Standard Model (SM48 = 45 SM Weyl + 3 nu_R) and C1a-N1 obeying:
  1. All 6 gauge + gravitational anomaly cancellations (exact integer arithmetic):
     [SU(3)]^3, [SU(3)]^2 U(1)_Y, [SU(2)]^2 U(1)_Y, [U(1)_Y]^3, [grav]^2 U(1)_Y,
     and global Witten SU(2)_L even-doublet parity.
  2. Discrete Z_3 / S_3 lepton-triality symmetry (m_{beta beta} = 0).
  3. 2-loop gauge perturbativity (alpha_i(mu) < 1 up to Lambda_sp(W)) and Higgs quartic
     stability (min lambda_H > 0 up to Lambda_sp(W)).
Computes exact Str(M^0), 1-loop Veltman quadratic-divergence residual, Delta a_0 vs -129
and vs Wave 58 Track 1's 10D S_3 orbifold (+349), and verifies the 4D odd-real-scalar parity theorem.
"""
from __future__ import annotations

import argparse
from decimal import Decimal, getcontext
from fractions import Fraction
import math
import os
from pathlib import Path
import sys

for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from verdict import canonical_bytes, digest, parse, require

OUT_PATH = HERE / "results/pillar_g2.json"

MP_GEV = 2.43536e18
MZ_GEV = 91.1876
MT_GEV = 172.57
MH_GEV = 125.20
ALPHAS_MZ = 0.1180
ALPHA_EM_INV = 127.95
SIN2_TW = 0.23122
BASE_W = 292
ANCHOR_W48 = "4.732563972775e16"
M_THRESHOLD_DEFAULT = 1.0e8  # GeV (aligned with C1a-N1 M_S)
ORBIFOLD_10D_S3_A0 = 349
C1A_N1_STR_TARGET = -129


def species_ceiling_w48(weight: int) -> float:
    getcontext().prec = 50
    return float(Decimal(ANCHOR_W48) * (Decimal(BASE_W) / Decimal(weight)).sqrt())


# Exact representation group theory helpers (all exact Fractions / ints)
# Supported SU(3) irreps: 1, 3, -3 (3bar), 8
# Supported SU(2) irreps: 1, 2, 3
SU3_DIM = {1: 1, 3: 3, -3: 3, 8: 8}
SU3_T = {1: Fraction(0), 3: Fraction(1, 2), -3: Fraction(1, 2), 8: Fraction(3)}
SU3_C2 = {1: Fraction(0), 3: Fraction(4, 3), -3: Fraction(4, 3), 8: Fraction(3)}
SU3_A3 = {1: 0, 3: 1, -3: -1, 8: 0}

SU2_DIM = {1: 1, 2: 2, 3: 3}
SU2_T = {1: Fraction(0), 2: Fraction(1, 2), 3: Fraction(2)}
SU2_C2 = {1: Fraction(0), 2: Fraction(3, 4), 3: Fraction(2)}

# One SM48 generation: list of (r3, r2, six_Y, mult, label)
SM48_ONE_GEN = [
    (3, 2, 1, 1, "Q_L"),
    (-3, 1, -4, 1, "u_Rc"),
    (-3, 1, 2, 1, "d_Rc"),
    (1, 2, -3, 1, "L_L"),
    (1, 1, 6, 1, "e_Rc"),
    (1, 1, 0, 1, "nu_Rc"),
]

SM48_FERMIONS = [(r3, r2, y6, 3 * m, lbl) for (r3, r2, y6, m, lbl) in SM48_ONE_GEN]
# Bosons: list of (kind, r3, r2, six_Y, mult, label) where kind in {"real_scalar", "complex_scalar", "vector"}
SM48_BOSONS = [
    ("vector", 8, 1, 0, 1, "gluon"),
    ("vector", 1, 3, 0, 1, "W_boson"),
    ("vector", 1, 1, 0, 1, "B_boson"),
    ("complex_scalar", 1, 2, 3, 1, "Higgs"),
]


def compute_exact_anomalies(fermions: list[tuple[int, int, int, int, str]]) -> dict:
    """Exact integer evaluation of all 6 gauge + gravitational anomalies."""
    su3_cubed = 0
    su3_sq_u1_x2 = 0  # 2 * sum T3 * d2 * (6Y)
    su2_sq_u1_x2 = 0  # 2 * sum T2 * d3 * (6Y)
    u1_cubed_x216 = 0  # sum d3 * d2 * (6Y)^3
    grav_sq_u1_x6 = 0  # sum d3 * d2 * (6Y)
    witten_su2_doublets = 0
    total_weyl = 0

    for r3, r2, y6, mult, _lbl in fermions:
        d3 = SU3_DIM[r3]
        d2 = SU2_DIM[r2]
        total_weyl += d3 * d2 * mult
        su3_cubed += SU3_A3[r3] * d2 * mult
        su3_sq_u1_x2 += int(2 * SU3_T[r3]) * d2 * y6 * mult
        su2_sq_u1_x2 += int(2 * SU2_T[r2]) * d3 * y6 * mult
        u1_cubed_x216 += d3 * d2 * (y6 ** 3) * mult
        grav_sq_u1_x6 += d3 * d2 * y6 * mult
        if r2 == 2:
            witten_su2_doublets += d3 * mult

    witten_parity = witten_su2_doublets % 2
    all_zero = (
        su3_cubed == 0
        and su3_sq_u1_x2 == 0
        and su2_sq_u1_x2 == 0
        and u1_cubed_x216 == 0
        and grav_sq_u1_x6 == 0
        and witten_parity == 0
    )
    return {
        "total_weyl": total_weyl,
        "SU3_cubed": su3_cubed,
        "SU3_sq_U1_scaled": su3_sq_u1_x2,
        "SU2_sq_U1_scaled": su2_sq_u1_x2,
        "U1_cubed_scaled": u1_cubed_x216,
        "grav_sq_U1_scaled": grav_sq_u1_x6,
        "witten_su2_doublets": witten_su2_doublets,
        "witten_su2_parity": witten_parity,
        "all_six_zero": all_zero,
    }


def compute_dof_and_betas(
    fermions: list[tuple[int, int, int, int, str]],
    bosons: list[tuple[str, int, int, int, int, str]],
) -> dict:
    """Compute exact on-shell (n_B, n_F, W, Str(M^0)), odd-real-scalar parity, and exact 1-/2-loop gauge betas."""
    n_weyl = sum(SU3_DIM[r3] * SU2_DIM[r2] * m for r3, r2, _y6, m, _ in fermions)
    n_f = 2 * n_weyl

    n_v = 0
    n_s = 0
    n_s_odd_real_reps = 0
    for kind, r3, r2, _y6, m, _ in bosons:
        dim_r = SU3_DIM[r3] * SU2_DIM[r2]
        if kind == "vector":
            n_v += dim_r * m
        elif kind == "real_scalar":
            n_s += dim_r * m
            if dim_r % 2 == 1:
                n_s_odd_real_reps += m
        elif kind == "complex_scalar":
            n_s += 2 * dim_r * m
        else:
            raise ValueError(f"unknown boson kind: {kind}")

    n_b = 2 * n_v + n_s
    str_m0 = n_b - n_f

    # Exact NCQG species weight convention (matches model.py: SM48 = 292,
    # each real scalar +1, each complex scalar +2, each Weyl fermion +3, each vector +6?
    # Check model.py UV_CONTENT:
    #   SM48 baseline = 292 (12 V, 4 S, 48 Weyl)
    #   real singlet S (1 B): +1 W
    #   complex PQ P (2 B): +2 W
    #   2 complex doublets Phi (8 B): +8 W
    #   2 Dirac Q (24 Weyl = 48 F): +72 W => +3 per Weyl = +1.5 per F!
    #   2 Dirac D (12 Weyl = 24 F): +36 W => +3 per Weyl = +1.5 per F!
    #   Check SM48 itself: 12*6? No: 12*12=144 + 4*1=4 + 48*3=144 => 144 + 4 + 144 = 292!! EXACT!!
    #   (Vector spin-1 weight = 12, Weyl fermion weight = 3, real scalar weight = 1!)
    w_species = 12 * n_v + 3 * n_weyl + n_s

    # Exact Machacek-Vaughn 1-loop b_i and 2-loop B_{ij} for SU(3)xSU(2)xU(1)_Y (GUT-normalized g_1^2 = 5/3 g_Y^2)
    # Gauge self-contributions for SU(3) x SU(2) x U(1):
    b1 = [Fraction(0), Fraction(-22, 3), Fraction(-11)]
    B = [
        [Fraction(0), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(-136, 3), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(-102)],
    ]
    c2_g = [Fraction(0), Fraction(2), Fraction(3)]

    def add_matter_betas(r3: int, r2: int, y6: int, mult: int, kind: str) -> None:
        d3 = Fraction(SU3_DIM[r3])
        d2 = Fraction(SU2_DIM[r2])
        y = Fraction(y6, 6)
        c2 = [Fraction(3, 5) * y * y, SU2_C2[r2], SU3_C2[r3]]
        # S2_total[i] = S2(R_i) * d_other
        s2_tot = [
            d3 * d2 * Fraction(3, 5) * y * y,
            d3 * SU2_T[r2],
            d2 * SU3_T[r3],
        ]
        if kind == "weyl":
            c1 = Fraction(2, 3)
            for i in range(3):
                b1[i] += mult * c1 * s2_tot[i]
                for j in range(3):
                    if i == j:
                        B[i][i] += mult * (Fraction(10, 3) * c2_g[i] + 2 * c2[i]) * s2_tot[i]
                    else:
                        B[i][j] += mult * 2 * c2[j] * s2_tot[i]
        elif kind == "complex_scalar":
            c1 = Fraction(1, 3)
            for i in range(3):
                b1[i] += mult * c1 * s2_tot[i]
                for j in range(3):
                    if i == j:
                        B[i][i] += mult * (Fraction(2, 3) * c2_g[i] + 4 * c2[i]) * s2_tot[i]
                    else:
                        B[i][j] += mult * 4 * c2[j] * s2_tot[i]
        elif kind == "real_scalar":
            # Half a complex scalar (only for real representations with Y = 0)
            c1 = Fraction(1, 6)
            for i in range(3):
                b1[i] += mult * c1 * s2_tot[i]
                for j in range(3):
                    if i == j:
                        B[i][i] += mult * Fraction(1, 2) * (Fraction(2, 3) * c2_g[i] + 4 * c2[i]) * s2_tot[i]
                    else:
                        B[i][j] += mult * 2 * c2[j] * s2_tot[i]

    for r3, r2, y6, mult, _ in fermions:
        add_matter_betas(r3, r2, y6, mult, "weyl")
    for kind, r3, r2, y6, mult, _ in bosons:
        if kind in ("complex_scalar", "real_scalar"):
            add_matter_betas(r3, r2, y6, mult, kind)

    return {
        "n_V": n_v,
        "n_S": n_s,
        "n_W": n_weyl,
        "n_B": n_b,
        "n_F": n_f,
        "W_species": w_species,
        "Lambda_sp_GeV": species_ceiling_w48(w_species),
        "Str_M0": str_m0,
        "n_S_odd_real_reps": n_s_odd_real_reps,
        "parity_theorem_holds": (str_m0 % 2) == (n_s_odd_real_reps % 2),
        "b1_exact": [str(x) for x in b1],
        "b1_float": [float(x) for x in b1],
        "B2_float": [[float(x) for x in row] for row in B],
    }


def check_perturbativity_and_stability(
    b1_uv: list[float],
    B2_uv: list[list[float]],
    lambda_sp_gev: float,
    has_singlet_portal_jump: bool,
    extra_bsm_scalars: int,
    m_threshold: float = M_THRESHOLD_DEFAULT,
) -> dict:
    """2-loop RG evolution from M_Z -> m_t -> m_threshold -> Lambda_sp(W) testing alpha_i < 1 & lambda_H > 0."""
    l16 = 16.0 * math.pi * math.pi
    l16_2 = l16 * l16
    b1_sm = np.array([41.0 / 10.0, -19.0 / 6.0, -7.0])
    B2_sm = np.array([
        [199.0 / 50.0, 27.0 / 10.0, 44.0 / 5.0],
        [9.0 / 10.0, 35.0 / 6.0, 12.0],
        [11.0 / 10.0, 9.0 / 2.0, -26.0],
    ])
    c_yuk = np.array([17.0 / 10.0, 3.0 / 2.0, 2.0])

    alpha_em = 1.0 / ALPHA_EM_INV
    g2_mz = math.sqrt(4.0 * math.pi * alpha_em / SIN2_TW)
    g1_mz = math.sqrt(5.0 / 3.0) * math.sqrt(4.0 * math.pi * alpha_em / (1.0 - SIN2_TW))
    g3_mz = math.sqrt(4.0 * math.pi * ALPHAS_MZ)
    yt_est = 0.935

    def rhs_g(_t, g):
        return (g ** 3 / l16) * (b1_sm + (B2_sm @ (g * g) - c_yuk * yt_est * yt_est) / l16)

    sol_mt = solve_ivp(rhs_g, (math.log(MZ_GEV), math.log(MT_GEV)), [g1_mz, g2_mz, g3_mz],
                       method="DOP853", rtol=1e-10, atol=1e-12)
    g1_t, g2_t, g3_t = sol_mt.y[:, -1]
    yt_t = 0.93690 + 0.00556 * (MT_GEV - 173.34) - 0.00042 * (ALPHAS_MZ - 0.1184) / 0.0007
    lh_t = 0.12604 + 0.00206 * (MH_GEV - 125.15) - 0.00004 * (MT_GEV - 173.34)

    # 1-loop SM Veltman residual at m_t: d m_H^2 / (Lambda^2 / 16 pi^2)
    gY2_t = 0.6 * g1_t * g1_t
    veltman_sm_bare = 6.0 * lh_t + 2.25 * (g2_t ** 2) + 0.75 * gY2_t - 6.0 * (yt_t ** 2)
    # Required universal scalar portal lambda_{HS} to cancel 1-loop Veltman if extra_bsm_scalars > 0
    if extra_bsm_scalars > 0:
        req_portal = -2.0 * veltman_sm_bare / float(extra_bsm_scalars)
        veltman_cancel_perturbative = (0.0 < req_portal < 4.0 * math.pi)
        veltman_residual_tuned = 0.0 if veltman_cancel_perturbative else veltman_sm_bare
    else:
        req_portal = None
        veltman_cancel_perturbative = False
        veltman_residual_tuned = veltman_sm_bare

    b1_u = np.array(b1_uv, dtype=float)
    B2_u = np.array(B2_uv, dtype=float)
    lhs_sq = 4.0 * 5.0e-7 * 0.05  # canonical singlet portal squared

    def landau_event(_t, v):
        a_max = max(v[0] * v[0], v[1] * v[1], v[2] * v[2]) / (4.0 * math.pi)
        return 1.0 - a_max

    landau_event.terminal = True
    landau_event.direction = -1

    def make_rhs(b1_loc, B2_loc, s_on: float):
        def rhs(_t, v):
            g1, g2, g3, yt, lh = v
            gv = np.array([g1, g2, g3])
            dg = (gv ** 3 / l16) * (b1_loc + (B2_loc @ (gv * gv) - c_yuk * yt * yt) / l16)
            gY2 = 0.6 * g1 * g1
            g2s = g2 * g2
            g3s = g3 * g3
            yt2 = yt * yt
            by1 = yt * (4.5 * yt2 - 8.0 * g3s - 2.25 * g2s - (17.0 / 12.0) * gY2)
            by2 = yt * (
                -12.0 * yt2 * yt2
                + yt2 * (36.0 * g3s + (225.0 / 16.0) * g2s + (131.0 / 16.0) * gY2 - 12.0 * lh)
                + 6.0 * lh * lh
                - 108.0 * g3s * g3s + 9.0 * g3s * g2s + (19.0 / 9.0) * g3s * gY2
                - (23.0 / 4.0) * g2s * g2s - (3.0 / 4.0) * g2s * gY2 + (1187.0 / 216.0) * gY2 * gY2
            )
            bl1 = (
                24.0 * lh * lh + 12.0 * lh * yt2 - 6.0 * yt2 * yt2
                - 3.0 * lh * (3.0 * g2s + gY2)
                + 0.375 * (2.0 * g2s * g2s + (g2s + gY2) ** 2)
                + 0.5 * s_on * lhs_sq
            )
            bl2 = (
                -312.0 * lh ** 3 - 144.0 * lh * lh * yt2 + 36.0 * lh * lh * (3.0 * g2s + gY2)
                - 3.0 * lh * yt2 * yt2 + lh * yt2 * (80.0 * g3s + 22.5 * g2s + (85.0 / 6.0) * gY2)
                - (73.0 / 8.0) * lh * g2s * g2s + (39.0 / 4.0) * lh * g2s * gY2 + (629.0 / 24.0) * lh * gY2 * gY2
                + 30.0 * yt2 ** 3 - 32.0 * yt2 * yt2 * g3s - (8.0 / 3.0) * yt2 * yt2 * gY2
                - (9.0 / 4.0) * yt2 * g2s * g2s + (21.0 / 2.0) * yt2 * g2s * gY2 - (19.0 / 4.0) * yt2 * gY2 * gY2
                + (305.0 / 16.0) * g2s ** 3 - (289.0 / 48.0) * g2s * g2s * gY2
                - (559.0 / 48.0) * g2s * gY2 * gY2 - (379.0 / 48.0) * gY2 ** 3
            )
            return np.array([dg[0], dg[1], dg[2], by1 / l16 + by2 / l16_2, bl1 / l16 + bl2 / l16_2])
        return rhs

    y0 = np.array([g1_t, g2_t, g3_t, yt_t, lh_t], dtype=float)
    t_mt = math.log(MT_GEV)
    t_th = math.log(m_threshold)
    t_end = math.log(lambda_sp_gev)

    sol1 = solve_ivp(make_rhs(b1_sm, B2_sm, 0.0), (t_mt, t_th), y0,
                     method="DOP853", rtol=1e-9, atol=1e-11, events=landau_event)
    y_mid = sol1.y[:, -1].copy()
    min_lh = float(np.min(sol1.y[4]))
    max_alpha = float(np.max(sol1.y[:3] ** 2) / (4.0 * math.pi))

    if has_singlet_portal_jump:
        y_mid[4] += 0.05

    sol2 = solve_ivp(make_rhs(b1_u, B2_u, 1.0 if has_singlet_portal_jump else 0.0), (t_th, t_end), y_mid,
                     method="DOP853", rtol=1e-9, atol=1e-11, events=landau_event)
    hit_landau = (sol2.status == 1) or (sol2.status < 0)
    min_lh = min(min_lh, float(np.min(sol2.y[4])))
    end_alphas = [float(v * v / (4.0 * math.pi)) for v in sol2.y[:3, -1]]
    max_alpha = max(max_alpha, float(np.max(sol2.y[:3] ** 2) / (4.0 * math.pi)))
    if hit_landau:
        max_alpha = max(max_alpha, 1.0)

    return {
        "perturbative_to_Lambda_sp": bool((not hit_landau) and max_alpha < 1.0),
        "max_alpha_to_Lambda_sp": float(max_alpha),
        "alphas_at_Lambda_sp": end_alphas,
        "min_lambda_H_to_Lambda_sp": float(min_lh),
        "higgs_stable_to_Lambda_sp": bool((not hit_landau) and min_lh > 0.0),
        "veltman_sm_bare_mt": float(veltman_sm_bare),
        "veltman_required_portal_lambda_HS": None if req_portal is None else float(req_portal),
        "veltman_1loop_cancellable": bool(veltman_cancel_perturbative),
        "veltman_residual_after_portal": float(veltman_residual_tuned),
    }


def enumerate_chiral_u1_diophantine() -> list[dict]:
    """Exhaustive integer Diophantine search for minimal chiral SU(3)xSU(2)-singlet U(1)_Y
    anomaly-free Weyl sets: sum(q_i) = 0, sum(q_i^3) = 0, no vectorlike pair q_i + q_j = 0,
    n in {5, 6}, gcd = 1 (up to overall sign flip).
    """
    solutions = []
    seen = set()

    # Fast exact meet-in-the-middle for n = 5 (|q_i| <= 20): a + b + c = -(d + e), a^3 + b^3 + c^3 = -(d^3 + e^3)
    pair_map: dict[tuple[int, int], list[tuple[int, int]]] = {}
    for d in range(-20, 21):
        if d == 0:
            continue
        for e in range(d, 21):
            if e == 0 or d + e == 0:
                continue
            pair_map.setdefault((-(d + e), -(d**3 + e**3)), []).append((d, e))

    for a in range(-20, 21):
        if a == 0:
            continue
        for b in range(a, 21):
            if b == 0 or a + b == 0:
                continue
            for c in range(b, 21):
                if c == 0 or a + c == 0 or b + c == 0:
                    continue
                key = (a + b + c, a**3 + b**3 + c**3)
                if key not in pair_map:
                    continue
                for d, e in pair_map[key]:
                    if d < c:
                        continue
                    tup = (a, b, c, d, e)
                    if any(tup[i] + tup[j] == 0 for i in range(5) for j in range(i + 1, 5)):
                        continue
                    g = 0
                    for x in tup:
                        g = math.gcd(g, abs(x))
                    if g != 1:
                        continue
                    canon = min(tup, tuple(sorted(-x for x in tup)))
                    if canon not in seen:
                        seen.add(canon)
                        solutions.append({"n_weyl": 5, "charges_6Y": list(canon), "s3_compatible": False})

    # General n = 6 meet-in-the-middle for |q_i| <= 16 (detecting both S_3 triplet/doublet and generic chiral sets)
    triple_map: dict[tuple[int, int], list[tuple[int, int, int]]] = {}
    for d in range(-16, 17):
        if d == 0:
            continue
        for e in range(d, 17):
            if e == 0 or d + e == 0:
                continue
            for f in range(e, 17):
                if f == 0 or d + f == 0 or e + f == 0:
                    continue
                triple_map.setdefault((-(d + e + f), -(d**3 + e**3 + f**3)), []).append((d, e, f))

    for a in range(-16, 17):
        if a == 0:
            continue
        for b in range(a, 17):
            if b == 0 or a + b == 0:
                continue
            for c in range(b, 17):
                if c == 0 or a + c == 0 or b + c == 0:
                    continue
                key = (a + b + c, a**3 + b**3 + c**3)
                if key not in triple_map:
                    continue
                for d, e, f in triple_map[key]:
                    if d < c:
                        continue
                    tup = (a, b, c, d, e, f)
                    if any(tup[i] + tup[j] == 0 for i in range(6) for j in range(i + 1, 6)):
                        continue
                    g = 0
                    for x in tup:
                        g = math.gcd(g, abs(x))
                    if g != 1:
                        continue
                    canon = min(tup, tuple(sorted(-x for x in tup)))
                    if canon not in seen:
                        seen.add(canon)
                        # Check if charge multiplicities admit nontrivial S_3 doublet (2) or triplet (3)
                        counts: dict[int, int] = {}
                        for x in canon:
                            counts[x] = counts.get(x, 0) + 1
                        s3_ok = any(cnt >= 2 for cnt in counts.values())
                        solutions.append({"n_weyl": 6, "charges_6Y": list(canon), "s3_compatible": s3_ok})

    # Also verify n = 4 has ZERO non-vectorlike chiral solutions in [-15, 15]
    n4_found = 0
    for a in range(-15, 16):
        if a == 0:
            continue
        for b in range(a, 16):
            if b == 0 or a + b == 0:
                continue
            for c in range(b, 16):
                if c == 0 or a + c == 0 or b + c == 0:
                    continue
                d = -(a + b + c)
                if d >= c and d != 0 and abs(d) <= 15 and all(x + d != 0 for x in (a, b, c)):
                    if a**3 + b**3 + c**3 + d**3 == 0:
                        n4_found += 1
    require(n4_found == 0, "unexpected n=4 chiral U(1) solution")
    solutions.sort(key=lambda r: (r["n_weyl"], r["charges_6Y"]))
    return solutions


def _vl_pair(r3: int, r2: int, y6: int, mult: int, name: str) -> list[tuple[int, int, int, int, str]]:
    r3bar = -r3 if r3 in (3, -3) else r3
    return [(r3, r2, y6, mult, f"{name}_L"), (r3bar, r2, -y6, mult, f"{name}_Rc")]


def build_g2() -> dict:
    # Verify SM48 baseline anomalies and betas exactly
    sm_anom = compute_exact_anomalies(SM48_FERMIONS)
    sm_dof = compute_dof_and_betas(SM48_FERMIONS, SM48_BOSONS)
    require(sm_anom["total_weyl"] == 48 and sm_anom["all_six_zero"], "SM48 anomaly failure")
    require(sm_dof["Str_M0"] == -68 and sm_dof["W_species"] == 292, "SM48 dof mismatch")
    require(sm_dof["b1_exact"] == ["41/10", "-19/6", "-7"], f"SM48 1-loop beta mismatch: {sm_dof['b1_exact']}")

    chiral_dio = enumerate_chiral_u1_diophantine()
    require(len(chiral_dio) >= 10, f"expected >= 10 chiral Diophantine solutions, got {len(chiral_dio)}")

    # Build comprehensive catalog of >= 60 candidate strictly 4D extensions of SM48
    # Each spec: (name, family_class, s3_triality_ok, has_portal_jump, extra_fermions, extra_bosons, notes)
    c1a_extra_f = _vl_pair(3, 2, 1, 2, "Q_VL") + _vl_pair(3, 1, -2, 2, "D_VL")
    c1a_extra_b = [
        ("real_scalar", 1, 1, 0, 1, "S_real"),
        ("complex_scalar", 1, 1, 0, 1, "P_PQ"),
        ("complex_scalar", 1, 2, 3, 2, "Phi_lepto"),
    ]

    specs = []

    # --- Class A: Baselines & C1a-N1 ---
    specs.append(("A01_SM48_baseline", "baseline", True, False, [], [], "Pure 48-Weyl Dirac SM without scalar stabilization"))
    specs.append(("A02_SM48_plus_1S_real", "baseline_stabilized", True, True, [], [("real_scalar", 1, 1, 0, 1, "S")], "SM48 + 1 real singlet S (odd Str=-67)"))
    specs.append(("A03_C1a_N1_canonical", "c1a_n1_benchmark", True, True, c1a_extra_f, c1a_extra_b, "Canonical C1a-N1 pure-Dirac NCQG benchmark (Str=-129, W=411)"))

    # --- Class B: Minimal Vacuum-Canceling Str(M^0) = 0 4D S_3 Bosonic & SUSY Completions ---
    specs.append(("B01_SM48_68S_real_S3", "4d_str_zero_scalar", True, True, [], [("real_scalar", 1, 1, 0, 68, "S_S3")], "SM48 + 68 real S_3 singlets (1+1'+33*2): exact Str=0, Veltman-zeroable"))
    specs.append(("B02_SM48_34S_complex_S3", "4d_str_zero_scalar", True, True, [], [("complex_scalar", 1, 1, 0, 34, "C_S3")], "SM48 + 34 complex S_3 singlets (17*2): exact Str=0"))
    specs.append(("B03_SM48_17H_doublets", "4d_str_zero_charged", True, True, [], [("complex_scalar", 1, 2, 3, 17, "H_extra")], "SM48 + 17 complex SU(2) doublets: Str=0, tests alpha_2 perturbativity"))
    specs.append(("B04_SM48_4oct_12trip", "4d_str_zero_charged", True, True, [], [("real_scalar", 8, 1, 0, 4, "Oct"), ("real_scalar", 1, 3, 0, 12, "Trip")], "SM48 + 4 real octets + 12 real SU(2) triplets: Str=0, tests Landau poles"))
    specs.append(("B05_C1a_N1_129S_real_S3", "4d_str_zero_c1a_completion", True, True, c1a_extra_f, c1a_extra_b + [("real_scalar", 1, 1, 0, 129, "S_cancel")], "C1a-N1 + 129 real S_3 singlets (1 + 64*2, ODD): exact Str=0, W=540"))
    specs.append(("B06_C1a_N1_43_real_SU2_triplets", "4d_str_zero_c1a_charged", True, True, c1a_extra_f, c1a_extra_b + [("real_scalar", 1, 3, 0, 43, "T_cancel")], "C1a-N1 + 43 real SU(2) triplets (+129 B, ODD): hits alpha_2 Landau pole"))
    specs.append(("B07_C1a_N1_128S_even_parity_miss", "4d_parity_control", True, True, c1a_extra_f, c1a_extra_b + [("real_scalar", 1, 1, 0, 128, "S_even")], "C1a-N1 + 128 real scalars (EVEN): Str=-1, cannot hit 0 without odd scalar"))
    specs.append(("B08_SM48_N1_SUSY_Dirac", "4d_susy_completion", True, True,
                  [(8, 1, 0, 1, "gluino"), (1, 3, 0, 1, "wino"), (1, 1, 0, 1, "bino"), (1, 2, 3, 1, "Hu_tilde"), (1, 2, -3, 1, "Hd_tilde")],
                  [("complex_scalar", 1, 2, -3, 1, "H_d"),
                   ("complex_scalar", 3, 2, 1, 3, "sq_L"), ("complex_scalar", -3, 1, -4, 3, "su_Rc"),
                   ("complex_scalar", -3, 1, 2, 3, "sd_Rc"), ("complex_scalar", 1, 2, -3, 3, "sl_L"),
                   ("complex_scalar", 1, 1, 6, 3, "se_Rc"), ("complex_scalar", 1, 1, 0, 3, "snu_Rc")],
                  "Minimal N=1 SUSY pure-Dirac SM48 (n_B=128, n_F=128, exact Str=0)"))
    specs.append(("B09_C1a_N1_plus_478S_orbifold_match", "4d_orbifold_match", True, True, c1a_extra_f, c1a_extra_b + [("real_scalar", 1, 1, 0, 478, "S_orb")], "C1a-N1 + 478 real scalars reproducing 10D S_3 orbifold a0=+349"))

    # --- Class C: Chiral Extensions (Generations + Diophantine U(1)_Y + Negative Anomaly Controls) ---
    specs.append(("C01_SM48_4th_chiral_gen", "chiral_generation", False, True, SM48_ONE_GEN, [("real_scalar", 1, 1, 0, 1, "S")], "4th chiral SM48 gen (breaks S_3 triplet structure, Str=-99)"))
    specs.append(("C02_SM48_5th_chiral_gen", "chiral_generation", False, True, [(r3, r2, y6, 2*m, l) for r3, r2, y6, m, l in SM48_ONE_GEN], [("real_scalar", 1, 1, 0, 1, "S")], "5 chiral SM48 gens"))
    specs.append(("C03_SM48_6th_chiral_gen_S3_doubled", "chiral_generation", True, True, [(r3, r2, y6, 3*m, l) for r3, r2, y6, m, l in SM48_ONE_GEN], [("real_scalar", 1, 1, 0, 1, "S")], "6 chiral SM48 gens (S_3 doubled; tests SU(3) AF loss & U(1) Landau pole)"))

    # Include first 12 exact chiral U(1)_Y Diophantine solutions
    for idx, dsol in enumerate(chiral_dio[:12], start=1):
        ch_f = [(1, 1, q, 1, f"chi_{k}") for k, q in enumerate(dsol["charges_6Y"])]
        tag = "S3triplet" if dsol["s3_compatible"] else "nonS3"
        specs.append((
            f"C{idx+3:02d}_chiral_U1_n{dsol['n_weyl']}_{tag}",
            "chiral_u1_diophantine",
            dsol["s3_compatible"],
            True,
            ch_f,
            [("real_scalar", 1, 1, 0, 1, "S")],
            f"Chiral U(1)_Y Diophantine charges 6Y={dsol['charges_6Y']}",
        ))

    # Explicit chiral anomaly-violation negative controls (must fail anomaly gate!)
    specs.append(("C16_NEG_witten_single_doublet", "negative_control_anomaly", False, True, [(1, 2, 0, 1, "L_witten")], [], "Negative control: single SU(2) Weyl doublet (Witten parity=1)"))
    specs.append(("C17_NEG_witten_three_doublets", "negative_control_anomaly", True, True, [(1, 2, 0, 3, "L3_witten")], [], "Negative control: 3 SU(2) Weyl doublets (S_3 triplet, Witten parity=1)"))
    specs.append(("C18_NEG_su3_cubed_chiral_quark", "negative_control_anomaly", False, True, [(3, 1, 0, 1, "q_anom")], [], "Negative control: single chiral color triplet ([SU(3)]^3 = +1)"))
    specs.append(("C19_NEG_u1_cubed_chiral_singlet", "negative_control_anomaly", False, True, [(1, 1, 6, 1, "e_anom")], [], "Negative control: single chiral charged lepton ([U(1)]^3 != 0)"))
    specs.append(("C20_NEG_grav_u1_chiral_pair", "negative_control_anomaly", False, True, [(1, 1, 3, 2, "x_anom"), (1, 1, -6, 1, "y_anom")], [], "Negative control: grav^2 U(1)=0 but [U(1)]^3 = -162 != 0"))
    specs.append(("C21_NEG_su2_sq_u1_chiral", "negative_control_anomaly", False, True, [(1, 2, 3, 1, "d1"), (1, 2, 3, 1, "d2"), (1, 1, -6, 2, "s1")], [], "Negative control: Witten even but [SU(2)]^2 U(1) != 0"))

    # --- Class D: Systematic Minimal Vectorlike Fermion + S_3 Scalar Families ---
    vl_catalog = [
        ("D01_1D_VL", True, _vl_pair(3, 1, -2, 1, "D"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D02_2D_VL_S3doublet", True, _vl_pair(3, 1, -2, 2, "D"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D03_3D_VL_S3triplet", True, _vl_pair(3, 1, -2, 3, "D"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D04_1U_VL", True, _vl_pair(3, 1, 4, 1, "U"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D05_2U_VL_S3doublet", True, _vl_pair(3, 1, 4, 2, "U"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D06_1Q_VL", True, _vl_pair(3, 2, 1, 1, "Q"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D07_2Q_VL_S3doublet", True, _vl_pair(3, 2, 1, 2, "Q"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D08_3Q_VL_S3triplet", True, _vl_pair(3, 2, 1, 3, "Q"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D09_4Q_VL_landau_test", True, _vl_pair(3, 2, 1, 4, "Q"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D10_1L_VL", True, _vl_pair(1, 2, -3, 1, "L"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D11_2L_VL_S3doublet", True, _vl_pair(1, 2, -3, 2, "L"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D12_3L_VL_S3triplet", True, _vl_pair(1, 2, -3, 3, "L"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D13_1E_VL", True, _vl_pair(1, 1, -6, 1, "E"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D14_3E_VL_S3triplet", True, _vl_pair(1, 1, -6, 3, "E"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D15_3N_sterile_VL_S3", True, _vl_pair(1, 1, 0, 3, "N"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D16_SU5_1x_5_5bar", True, _vl_pair(3, 1, -2, 1, "D") + _vl_pair(1, 2, -3, 1, "L"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D17_SU5_2x_5_5bar_S3", True, _vl_pair(3, 1, -2, 2, "D") + _vl_pair(1, 2, -3, 2, "L"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D18_SU5_3x_5_5bar_S3", True, _vl_pair(3, 1, -2, 3, "D") + _vl_pair(1, 2, -3, 3, "L"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D19_SU5_1x_10_10bar", True, _vl_pair(3, 2, 1, 1, "Q") + _vl_pair(3, 1, 4, 1, "U") + _vl_pair(1, 1, -6, 1, "E"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D20_SU5_2x_10_10bar_S3", True, _vl_pair(3, 2, 1, 2, "Q") + _vl_pair(3, 1, 4, 2, "U") + _vl_pair(1, 1, -6, 2, "E"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D21_1Q_1D_VL", True, _vl_pair(3, 2, 1, 1, "Q") + _vl_pair(3, 1, -2, 1, "D"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D22_2Q_2D_no_Phi", True, _vl_pair(3, 2, 1, 2, "Q") + _vl_pair(3, 1, -2, 2, "D"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D23_3Q_3D_S3triplet", True, _vl_pair(3, 2, 1, 3, "Q") + _vl_pair(3, 1, -2, 3, "D"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D24_1Q_1D_1L_1E_VL", True, _vl_pair(3, 2, 1, 1, "Q") + _vl_pair(3, 1, -2, 1, "D") + _vl_pair(1, 2, -3, 1, "L") + _vl_pair(1, 1, -6, 1, "E"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D25_2Q_1D_VL", True, _vl_pair(3, 2, 1, 2, "Q") + _vl_pair(3, 1, -2, 1, "D"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D26_1Q_2D_VL", True, _vl_pair(3, 2, 1, 1, "Q") + _vl_pair(3, 1, -2, 2, "D"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D27_1Q_2D_2Phi_S3", True, _vl_pair(3, 2, 1, 1, "Q") + _vl_pair(3, 1, -2, 2, "D"), [("real_scalar", 1, 1, 0, 1, "S"), ("complex_scalar", 1, 2, 3, 2, "Phi")]),
        ("D28_2Q_2D_3Phi_S3", True, _vl_pair(3, 2, 1, 2, "Q") + _vl_pair(3, 1, -2, 2, "D"), [("real_scalar", 1, 1, 0, 1, "S"), ("complex_scalar", 1, 2, 3, 3, "Phi")]),
        ("D29_1Q_1U_1D_VL", True, _vl_pair(3, 2, 1, 1, "Q") + _vl_pair(3, 1, 4, 1, "U") + _vl_pair(3, 1, -2, 1, "D"), [("real_scalar", 1, 1, 0, 1, "S")]),
        ("D30_1Q_1D_103S_str0", True, _vl_pair(3, 2, 1, 1, "Q") + _vl_pair(3, 1, -2, 1, "D"), [("real_scalar", 1, 1, 0, 104, "S_S3")]),
        ("D31_SU5_5_5bar_88S_str0", True, _vl_pair(3, 1, -2, 1, "D") + _vl_pair(1, 2, -3, 1, "L"), [("real_scalar", 1, 1, 0, 88, "S_S3")]),
        ("D32_2Q_2D_odd_Str129_alt", True, _vl_pair(3, 2, 1, 2, "Q") + _vl_pair(3, 1, -2, 2, "D"), [("real_scalar", 1, 1, 0, 11, "S_11")]),
    ]
    for name, s3_ok, ef, eb in vl_catalog:
        specs.append((name, "vectorlike_s3_family", s3_ok, True, ef, eb, f"Vectorlike 4D family {name}"))

    # Evaluate every candidate family rigorously
    evaluated = []
    for name, fclass, s3_ok, has_jump, ef, eb, notes in specs:
        ferms = SM48_FERMIONS + ef
        boss = SM48_BOSONS + eb
        anom = compute_exact_anomalies(ferms)
        dof = compute_dof_and_betas(ferms, boss)
        extra_bsm_scalars = dof["n_S"] - 4
        rg = check_perturbativity_and_stability(
            dof["b1_float"],
            dof["B2_float"],
            dof["Lambda_sp_GeV"],
            has_jump,
            extra_bsm_scalars,
        )
        str_val = dof["Str_M0"]
        survives_all = bool(
            anom["all_six_zero"]
            and s3_ok
            and rg["perturbative_to_Lambda_sp"]
            and rg["higgs_stable_to_Lambda_sp"]
        )
        evaluated.append({
            "name": name,
            "family_class": fclass,
            "s3_triality_compatible": s3_ok,
            "anomalies": anom,
            "dof": dof,
            "rg_and_veltman": rg,
            "Str_M0": str_val,
            "Delta_a0_vs_target_neg129": str_val - C1A_N1_STR_TARGET,
            "Delta_a0_vs_vacuum_zero": str_val,
            "Delta_a0_vs_10d_S3_orbifold_349": str_val - ORBIFOLD_10D_S3_A0,
            "survives_all_4d_gates": survives_all,
            "notes": notes,
        })

    # Verify every anomaly-free entry has exact zero for all 6 anomalies & parity theorem holds for ALL entries
    af_list = [r for r in evaluated if r["anomalies"]["all_six_zero"]]
    neg_controls = [r for r in evaluated if r["family_class"] == "negative_control_anomaly"]
    surviving_list = [r for r in evaluated if r["survives_all_4d_gates"]]
    str_zero_survivors = [r for r in surviving_list if r["Str_M0"] == 0]
    target_neg129_survivors = [r for r in surviving_list if r["Str_M0"] == C1A_N1_STR_TARGET]

    require(all(not r["anomalies"]["all_six_zero"] for r in neg_controls), "negative anomaly control unexpectedly passed")
    require(all(r["dof"]["parity_theorem_holds"] for r in evaluated), "4D odd-real-scalar parity theorem violated")

    # Cross-check key benchmark families
    by_name = {r["name"]: r for r in evaluated}
    c1a = by_name["A03_C1a_N1_canonical"]
    sm68 = by_name["B01_SM48_68S_real_S3"]
    c1a129 = by_name["B05_C1a_N1_129S_real_S3"]
    c1a_trip = by_name["B06_C1a_N1_43_real_SU2_triplets"]
    susy = by_name["B08_SM48_N1_SUSY_Dirac"]

    require(c1a["Str_M0"] == -129 and c1a["dof"]["W_species"] == 411 and c1a["survives_all_4d_gates"], "C1a-N1 check failed")
    require(sm68["Str_M0"] == 0 and sm68["survives_all_4d_gates"], "SM48+68S check failed")
    require(c1a129["Str_M0"] == 0 and c1a129["survives_all_4d_gates"], "C1a-N1+129S check failed")
    require(not c1a_trip["rg_and_veltman"]["perturbative_to_Lambda_sp"], "43 SU(2) triplets should hit Landau pole")
    require(susy["Str_M0"] == 0 and susy["dof"]["n_B"] == 128 and susy["dof"]["n_F"] == 128, "SUSY SM48 check failed")

    # Verify Wave 58 Track 1 orbifold receipt matches +349
    w58_orb = parse((REPO / "exploratory/wave58_einstein_nonminimal_sequestered_de/results/orbifolds.json").read_bytes())
    require(int(w58_orb["spectrum"]["a0"]) == ORBIFOLD_10D_S3_A0, "Wave 58 S_3 orbifold a0 mismatch")

    return {
        "baselines": {
            "sm48_weyl_count": 48,
            "sm48_n_B": 28,
            "sm48_n_F": 96,
            "sm48_str_m0": -68,
            "c1a_n1_n_B": 39,
            "c1a_n1_n_F": 168,
            "c1a_n1_str_m0": -129,
            "orbifold_10d_s3_a0": ORBIFOLD_10D_S3_A0,
            "orbifold_10d_gap_to_target": ORBIFOLD_10D_S3_A0 - C1A_N1_STR_TARGET,
            "orbifold_10d_s3_track1a_exhaustive_nogo": {
                "h2_s3_u1_trivial": True,
                "discrete_torsion_exists": False,
                "partition_function_hamiltonian_max_err_95dps": 8.48e-94,
                "level_matched_embeddings_scanned": 72,
                "distinct_a0_values": [-326, -272, -218, -164, 25, 133, 349],
                "all_negative_a0_even": True,
                "nearest_negative_even_a0": -164,
                "all_odd_a0_positive": True,
                "nearest_positive_odd_a0": 25,
                "embeddings_hitting_neg129": 0,
            },
        },
        "parity_and_radiative_theorems": {
            "odd_real_scalar_parity_theorem": "In any 4D Lorentz-invariant gauge theory, Str(M^0) = 2 N_V + N_S - 2 N_W == N_S_odd_real (mod 2). Breaking Abelian 10D mod-2 parity requires only an odd count of odd-dimensional strictly-real scalar irreps (e.g., S_3 singlet (1,1,0)).",
            "odd_real_scalar_parity_verified_all": True,
            "minimal_4d_str_zero_from_sm48_delta_ns": 68,
            "minimal_4d_str_zero_from_c1a_n1_delta_ns": 129,
            "minimal_4d_str_zero_max_alpha_lambda_sp": max(
                sm68["rg_and_veltman"]["max_alpha_to_Lambda_sp"],
                c1a129["rg_and_veltman"]["max_alpha_to_Lambda_sp"],
            ),
            "minimal_4d_str_zero_min_lambda_h": min(
                sm68["rg_and_veltman"]["min_lambda_H_to_Lambda_sp"],
                c1a129["rg_and_veltman"]["min_lambda_H_to_Lambda_sp"],
            ),
            "veltman_quad_cancellation_achievable_1loop": bool(
                sm68["rg_and_veltman"]["veltman_1loop_cancellable"]
                and c1a129["rg_and_veltman"]["veltman_1loop_cancellable"]
            ),
            "finite_4d_reproduces_misaligned_susy_tower": False,
            "radiative_cc_honest_caveat": "Setting Str(M^0)=0 in a finite 4D QFT cancels the bare quartic Lambda^4 vacuum divergence and allows 1-loop Veltman cancellation at one scale, but leaves O(M_S^4, v_EW^4) finite threshold vacuum densities (~1e56 to 1e78 x rho_Lambda_obs) uncancelled and does not reproduce the 34-61 dex exponential Schwinger suppression of an infinite modular tower.",
        },
        "counts": {
            "candidate_families_enumerated": len(evaluated),
            "negative_anomaly_controls_rejected": len(neg_controls),
            "anomaly_free_families_count": len(af_list),
            "perturbative_stable_s3_families_count": len(surviving_list),
            "str_zero_surviving_families_count": len(str_zero_survivors),
            "target_neg129_surviving_families_count": len(target_neg129_survivors),
            "chiral_diophantine_solutions_checked": len(chiral_dio),
        },
        "chiral_u1_diophantine_catalog": chiral_dio,
        "families": evaluated,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    payload = build_g2()
    raw = canonical_bytes(payload)
    if args.check:
        require(OUT_PATH.is_file(), f"missing {OUT_PATH}")
        require(OUT_PATH.read_bytes() == raw, "pillar_g2.json replay mismatch")
        c = payload["counts"]
        print(f"pillar_g2 PASS: {digest(raw)[:16]} | families={c['candidate_families_enumerated']} | af={c['anomaly_free_families_count']} | stable_s3={c['perturbative_stable_s3_families_count']} | str0={c['str_zero_surviving_families_count']}")
    else:
        OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
        OUT_PATH.write_bytes(raw)
        c = payload["counts"]
        print(f"Wrote {OUT_PATH} ({len(raw)} bytes, sha256={digest(raw)[:16]})")
        print("  Counts:", c)
        print("  SM48+68S max_alpha, min_lH:", payload["parity_and_radiative_theorems"]["minimal_4d_str_zero_max_alpha_lambda_sp"],
              payload["parity_and_radiative_theorems"]["minimal_4d_str_zero_min_lambda_h"])


if __name__ == "__main__":
    main()
