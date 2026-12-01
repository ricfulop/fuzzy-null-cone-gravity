#!/usr/bin/env python3
"""Exact zero-truncation 3-helicity 4D graviton dispersive sum-rule engine.

Implements all three 4D graviton helicity amplitudes (f=M(--++), g=M(-+++), h=M(++++))
with zero higher-t contact truncation across all six smeared curves and three exact forward
sum rules (units: 8*pi*G = 1, UV gap M = 1, Yukawa IR pole regulator 1/(p^2 + p_ir^2)):

  Curve 1: (1/2) B_2^{(1)}(p^2)    = 1/(p^2 + p_ir^2) + (1/2) a_3^2 p^6
  Curve 2: B_2^{(2),imp}(p^2)      = a_3^2 / (p^2 + p_ir^2)                [2201.06602 Eq. 3.11a]
  Curve 3: B_2^{(3)}(p^2)          = a_3 / (p^2 + p_ir^2)                  [2201.06602 Eq. 2.27]
  Curve 4: B_2^{(4),imp}(p^2)      = 10 a_3 p^2                            [2201.06602 Eq. 3.11b]
  Curve 5: F_2(p^2) = -B_3^{(1)}   = a_3^2 p^4
  Curve 6: Btilde_{4,imp}(p^2)     = g_0 + a_3^2 p^2                       [exact non-SUSY g_0]
  Scalars: c_fwd3 = g_0, c_fwd4 = 2 f_0, dB3_0 = a_3^2.

Coupling dictionary vs Caron-Huot et al. (arXiv:2201.06602):
  g_0 = g_4,   a_3 = hat{g}_3 / 2 (WLOG real via little-group phase),
  a_3^2 = |hat{g}_3|^2 / 4,   f_0 = Re(hat{g}_4) with |f_0| <= g_0.

Positivity structure (m^4-rescaled partial-wave weights):
  - Even J >= 4: 2x2 PSD matrix [[rho_{0+}, rho_{04}], [rho_{04}, rho_{4+}]] >> 0,
                 plus scalar parity-odd rho_{0-} >= 0.
  - J in {0, 2}: scalar parity-even rho_{0+} >= 0 and parity-odd rho_{0-} >= 0.
  - Odd J >= 5:  scalar rho_{4-} >= 0.

Run verification:
  uv run --isolated --no-project --with cvxpy --with clarabel --with numpy --with scipy \
    --with mpmath --with matplotlib --with sympy python3 \
    exploratory/nonstring_4d_graviton/attack1_extremal_spectrum/exact_sum_rules_4d.py --verify-models
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import eval_jacobi, j0 as sp_j0, jv as sp_jv

ART_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack1-4d-nonsusy-extremal-2026-11-30"
)
DECISIONS_TSV = ART_DIR / "decisions.tsv"

MODE_SUSY = "susy_baseline"
MODE_MHV = "nonsusy_mhv_exact"
MODE_COUPLED = "nonsusy_coupled_2x2_exact"

ALL_MODES = (MODE_SUSY, MODE_MHV, MODE_COUPLED)


def append_decision(
    stage: str, choice: str, rationale: str, evidence: str, status: str = "verified"
) -> None:
    """Append a structured row to ART_DIR/decisions.tsv."""
    ART_DIR.mkdir(parents=True, exist_ok=True)
    header = "timestamp\tstage\tchoice\trationale\tevidence\tstatus\n"
    if not DECISIONS_TSV.exists() or DECISIONS_TSV.stat().st_size == 0:
        DECISIONS_TSV.write_text(header)
    ts = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    with open(DECISIONS_TSV, "a") as fh:
        fh.write(f"{ts}\t{stage}\t{choice}\t{rationale}\t{evidence}\t{status}\n")


def _quad_grid_spec(p_max_str: str) -> Tuple[List[str], List[int]]:
    if float(p_max_str) <= 0.86:
        return (["0", "0.05", "0.25", "0.45", "0.65", p_max_str], [24, 36, 36, 36, 44])
    return (
        ["0", "0.05", "0.20", "0.40", "0.60", "0.80", "0.92", "0.975", p_max_str],
        [24, 28, 28, 28, 32, 36, 40, 48],
    )


def _legendre_nodes_weights_mp(
    edges_str: Sequence[str], npts: Sequence[int]
) -> Tuple[List[Any], List[Any]]:
    cache: Dict[int, Tuple[List[Any], List[Any]]] = {}
    ps_mp: List[Any] = []
    ws_mp: List[Any] = []
    one = mp.mpf(1)
    two = mp.mpf(2)
    for ae_s, be_s, ne in zip(edges_str[:-1], edges_str[1:], npts):
        if ne not in cache:
            xs_init, _ = leggauss(ne)
            nn = mp.mpf(ne)
            xp_l: List[Any] = []
            wp_l: List[Any] = []
            for xf in xs_init:
                x = mp.mpf(repr(float(xf)))
                for _ in range(5):
                    p0, p1 = one, x
                    for k in range(1, ne):
                        p2 = ((2 * k + 1) * x * p1 - k * p0) / (k + 1)
                        p0, p1 = p1, p2
                    dp = nn * (p0 - x * p1) / (one - x * x)
                    x = x - p1 / dp
                p0, p1 = one, x
                for k in range(1, ne):
                    p2 = ((2 * k + 1) * x * p1 - k * p0) / (k + 1)
                    p0, p1 = p1, p2
                dp = nn * (p0 - x * p1) / (one - x * x)
                xp_l.append(x)
                wp_l.append(two / ((one - x * x) * dp * dp))
            cache[ne] = (xp_l, wp_l)
        a_m, b_m = mp.mpf(ae_s), mp.mpf(be_s)
        hl, hs = (b_m - a_m) / two, (b_m + a_m) / two
        for x, w in zip(*cache[ne]):
            ps_mp.append(hl * x + hs)
            ws_mp.append(hl * w)
    return ps_mp, ws_mp


def _jacobi_table_mp(
    n_max: int, alpha: int, beta: int, xs: Sequence[Any]
) -> List[List[Any]]:
    one = mp.mpf(1)
    a, b = mp.mpf(alpha), mp.mpf(beta)
    m_pts = len(xs)
    rows: List[List[Any]] = [[one] * m_pts]
    if n_max <= 0:
        return rows
    c0, c1 = (a - b) / 2, (a + b + 2) / 2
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


def _pt44_prefactor_mp(J: int) -> Any:
    """Return exact sqrt((J+4)!(J-4)!)/J! without intermediate overflow."""
    acc = mp.mpf(1)
    for k in range(1, 5):
        acc *= mp.mpf(J + k) / mp.mpf(J - k + 1)
    return mp.sqrt(acc) * mp.mpf(1) if J == 4 else _pt44_ratio_mp(J)


def _pt44_ratio_mp(J: int) -> Any:
    num = mp.mpf(1)
    den = mp.mpf(1)
    for k in range(1, 5):
        num *= mp.mpf(J + k)
        den *= mp.mpf(J - k + 1)
    return mp.sqrt(num / den)


def _pt44_prefactor_f(J: int) -> float:
    return math.sqrt(math.prod(J + k for k in range(1, 5)) / math.prod(J - k + 1 for k in range(1, 5)))


def _qr_orthonormalize_basis_mp(
    Phi_raw: List[List[Any]], meas: List[Any]
) -> Tuple[List[List[Any]], List[List[Any]]]:
    """Modified Gram-Schmidt w.r.t. weighted measure inner product <u, v> = sum_i u_i v_i meas_i.

    Returns (Phi_ortho, T) where Phi_ortho[r] = sum_k T[r][k] * Phi_raw[k].
    """
    n_basis = len(Phi_raw)
    nq = len(meas)
    zero, one = mp.mpf(0), mp.mpf(1)
    Phi_orth: List[List[Any]] = []
    T_mat: List[List[Any]] = []

    for r in range(n_basis):
        v = list(Phi_raw[r])
        t_row = [zero] * n_basis
        t_row[r] = one
        for j in range(r):
            q = Phi_orth[j]
            proj = sum(v[i] * q[i] * meas[i] for i in range(nq))
            v = [v[i] - proj * q[i] for i in range(nq)]
            for k in range(n_basis):
                t_row[k] -= proj * T_mat[j][k]
        # Second re-orthogonalization pass for full working precision
        for j in range(r):
            q = Phi_orth[j]
            proj = sum(v[i] * q[i] * meas[i] for i in range(nq))
            v = [v[i] - proj * q[i] for i in range(nq)]
            for k in range(n_basis):
                t_row[k] -= proj * T_mat[j][k]
        norm = mp.sqrt(sum(v[i] * v[i] * meas[i] for i in range(nq)))
        Phi_orth.append([vi / norm for vi in v])
        T_mat.append([tk / norm for tk in t_row])
    return Phi_orth, T_mat


def _apply_T_mp(T_mat: List[List[Any]], vec: List[Any]) -> List[Any]:
    n = len(T_mat)
    return [sum(T_mat[r][k] * vec[k] for k in range(n)) for r in range(n)]


def _qr_orthonormalize_reverse_mp(
    Phi_raw: List[List[Any]], meas: List[Any]
) -> Tuple[List[List[Any]], List[List[Any]]]:
    """Orthonormalize Phi_raw in reverse order (r=R..0), returning upper-triangular T_mat.

    Because high powers are orthogonalized first, the (p^0, p^1) 1/b^3 binf support is
    isolated in r=0 (and r=1 for dp0), dramatically improving dual/primal conditioning.
    """
    n = len(Phi_raw)
    Phi_orth_rev, T_rev = _qr_orthonormalize_basis_mp(list(reversed(Phi_raw)), meas)
    Phi_orth = list(reversed(Phi_orth_rev))
    T_mat = [[T_rev[n - 1 - r][n - 1 - k] for k in range(n)] for r in range(n)]
    return Phi_orth, T_mat


def _fine_bessel_grid_spec(p_max_str: str, n_panels: int = 32, n_per_panel: int = 24) -> Tuple[List[str], List[int]]:
    """Uniform composite Gauss-Legendre grid resolving Bessel oscillations up to b=500."""
    mp.mp.dps = 60
    p_m = mp.mpf(p_max_str)
    edges = [mp.nstr(p_m * mp.mpf(k) / mp.mpf(n_panels), 40) for k in range(n_panels + 1)]
    edges[0] = "0"
    edges[-1] = p_max_str
    return edges, [n_per_panel] * n_panels


def _eval_poly_on_grid_mp(
    T_mat: List[List[Any]], Phi_raw_grid: List[List[Any]]
) -> List[List[Any]]:
    nr = len(T_mat)
    nq = len(Phi_raw_grid[0])
    return [
        [sum(T_mat[r][k] * Phi_raw_grid[k][i] for k in range(r, nr)) for i in range(nq)]
        for r in range(nr)
    ]


def build_context(
    mode: str = MODE_COUPLED,
    R: int = 10,
    p_max_f: float = 0.995,
    p_ir_f: float = 0.01,
    min_j0_m2: float = 0.0,
    n_m2: int = 100,
    n_b: int = 160,
    dps: int = 60,
    j_max_discrete: int = 40,
) -> Dict[str, Any]:
    """Assemble QR-orthonormalized float64 + arbitrary-precision mpmath dispersive context."""
    assert mode in ALL_MODES, f"Unknown mode={mode}"
    mp.mp.dps = dps
    zero, one, two = mp.mpf(0), mp.mpf(1), mp.mpf(2)
    p_max_str = repr(float(p_max_f)) if p_max_f not in (0.85, 0.995) else ("0.85" if p_max_f == 0.85 else "0.995")
    p_max = mp.mpf(p_max_str)
    p_ir = mp.mpf(repr(float(p_ir_f)))

    edges_str, npts = _quad_grid_spec(p_max_str)
    ps_mp, ws_mp = _legendre_nodes_weights_mp(edges_str, npts)
    nq = len(ps_mp)
    meas_mp = [ps_mp[i] * ws_mp[i] for i in range(nq)]
    p2_mp = [ps_mp[i] * ps_mp[i] for i in range(nq)]
    p4_mp = [p2_mp[i] * p2_mp[i] for i in range(nq)]
    p5_mp = [p4_mp[i] * ps_mp[i] for i in range(nq)]
    p6_mp = [p4_mp[i] * p2_mp[i] for i in range(nq)]
    p9_mp = [p5_mp[i] * p4_mp[i] for i in range(nq)]

    pm4_mp = [(p_max - ps_mp[i]) ** 4 for i in range(nq)]
    p_pow_mp: List[List[Any]] = [[one] * nq]
    for _ in range(1, R + 10):
        prev = p_pow_mp[-1]
        p_pow_mp.append([prev[i] * ps_mp[i] for i in range(nq)])

    Phi_base_raw = [[pm4_mp[i] * p_pow_mp[r][i] for i in range(nq)] for r in range(R + 1)]
    Phi_base_mp, T_base_mp = _qr_orthonormalize_reverse_mp(Phi_base_raw, meas_mp)

    Phi_p9_raw = [[pm4_mp[i] * p_pow_mp[9 + r][i] for i in range(nq)] for r in range(R + 1)]
    Phi_p9_mp, T_p9_mp = _qr_orthonormalize_reverse_mp(Phi_p9_raw, meas_mp)

    Phi_p5_raw = [[pm4_mp[i] * p_pow_mp[5 + r][i] for i in range(nq)] for r in range(R + 1)]
    Phi_p5_mp, T_p5_mp = _qr_orthonormalize_reverse_mp(Phi_p5_raw, meas_mp)

    # Exact 1/b^3 vectors in monomial raw basis -> sparse reverse-QR coordinates:
    #   phi_base[0]'(0) = -4*p_max^3, phi_base[1]'(0) = +p_max^4, phi_base[r>=2]'(0) = 0
    #   (Recall _eval_row_mp negates dp0_base to evaluate -phi'(0).)
    dp0_raw = [zero] * (R + 1)
    dp0_raw[0] = -mp.mpf(4) * (p_max ** 3)
    if R >= 1:
        dp0_raw[1] = p_max ** 4
    c2_raw = [zero] * (R + 1)
    c2_raw[0] = mp.mpf(126) * (p_max ** 4)
    c3_raw = [zero] * (R + 1)
    c3_raw[0] = mp.mpf(30) * (p_max ** 4)
    dp0_base_mp = _apply_T_mp(T_base_mp, dp0_raw)
    c2_binf_mp = _apply_T_mp(T_p9_mp, c2_raw)
    c3_binf_mp = _apply_T_mp(T_p5_mp, c3_raw)

    # Dedicated fine uniform oscillatory grid (32 panels x 24 nodes = 768) for Bessel b <= 500
    fine_edges, fine_npts = _fine_bessel_grid_spec(p_max_str, n_panels=32, n_per_panel=24)
    ps_fine_mp, ws_fine_mp = _legendre_nodes_weights_mp(fine_edges, fine_npts)
    nq_fine = len(ps_fine_mp)
    meas_fine_mp = [ps_fine_mp[i] * ws_fine_mp[i] for i in range(nq_fine)]
    p2_fine_mp = [ps_fine_mp[i] * ps_fine_mp[i] for i in range(nq_fine)]
    p4_fine_mp = [p2_fine_mp[i] * p2_fine_mp[i] for i in range(nq_fine)]
    p6_fine_mp = [p4_fine_mp[i] * p2_fine_mp[i] for i in range(nq_fine)]
    pm4_fine_mp = [(p_max - ps_fine_mp[i]) ** 4 for i in range(nq_fine)]
    p_pow_fine_mp: List[List[Any]] = [[one] * nq_fine]
    for _ in range(1, R + 10):
        prev = p_pow_fine_mp[-1]
        p_pow_fine_mp.append([prev[i] * ps_fine_mp[i] for i in range(nq_fine)])

    Phi_base_fine_raw = [[pm4_fine_mp[i] * p_pow_fine_mp[r][i] for i in range(nq_fine)] for r in range(R + 1)]
    Phi_p9_fine_raw = [[pm4_fine_mp[i] * p_pow_fine_mp[9 + r][i] for i in range(nq_fine)] for r in range(R + 1)]
    Phi_p5_fine_raw = [[pm4_fine_mp[i] * p_pow_fine_mp[5 + r][i] for i in range(nq_fine)] for r in range(R + 1)]
    Phi_base_fine_mp = _eval_poly_on_grid_mp(T_base_mp, Phi_base_fine_raw)
    Phi_p9_fine_mp = _eval_poly_on_grid_mp(T_p9_mp, Phi_p9_fine_raw)
    Phi_p5_fine_mp = _eval_poly_on_grid_mp(T_p5_mp, Phi_p5_fine_raw)

    # Float64 arrays for fast vectorized LP/SDP matrix construction
    p_f = np.array([float(x) for x in ps_mp], dtype=np.float64)
    w_f = np.array([float(x) for x in ws_mp], dtype=np.float64)
    meas_f = p_f * w_f
    p2_f = p_f * p_f
    p4_f = p2_f * p2_f
    p6_f = p4_f * p2_f
    Phi_base_f = np.array([[float(Phi_base_mp[r][i]) for i in range(nq)] for r in range(R + 1)], dtype=np.float64)
    Phi_p9_f = np.array([[float(Phi_p9_mp[r][i]) for i in range(nq)] for r in range(R + 1)], dtype=np.float64)
    Phi_p5_f = np.array([[float(Phi_p5_mp[r][i]) for i in range(nq)] for r in range(R + 1)], dtype=np.float64)

    p_fine_f = np.array([float(x) for x in ps_fine_mp], dtype=np.float64)
    w_fine_f = np.array([float(x) for x in ws_fine_mp], dtype=np.float64)
    meas_fine_f = p_fine_f * w_fine_f
    p2_fine_f = p_fine_f * p_fine_f
    p4_fine_f = p2_fine_f * p2_fine_f
    p6_fine_f = p4_fine_f * p2_fine_f
    Phi_base_fine_f = np.array([[float(Phi_base_fine_mp[r][i]) for i in range(nq_fine)] for r in range(R + 1)], dtype=np.float64)
    Phi_p9_fine_f = np.array([[float(Phi_p9_fine_mp[r][i]) for i in range(nq_fine)] for r in range(R + 1)], dtype=np.float64)
    Phi_p5_fine_f = np.array([[float(Phi_p5_fine_mp[r][i]) for i in range(nq_fine)] for r in range(R + 1)], dtype=np.float64)

    dp0_base_f = np.array([float(x) for x in dp0_base_mp], dtype=np.float64)
    c2_binf_f = np.array([float(x) for x in c2_binf_mp], dtype=np.float64)
    c3_binf_f = np.array([float(x) for x in c3_binf_mp], dtype=np.float64)

    def _dot_q_mp(row: List[Any], vec: List[Any]) -> Any:
        return sum(row[i] * vec[i] for i in range(nq))

    def integrate_curve_mp(curve_idx: int, fn_vals: List[Any]) -> List[Any]:
        phi = Phi_p9_mp if curve_idx == 2 else (Phi_p5_mp if curve_idx == 3 else Phi_base_mp)
        return [_dot_q_mp(phi[r], [fn_vals[i] * meas_mp[i] for i in range(nq)]) for r in range(R + 1)]

    def integrate_fine_mp(curve_idx: int, fn_vals: List[Any]) -> List[Any]:
        phi = Phi_p9_fine_mp if curve_idx == 2 else (Phi_p5_fine_mp if curve_idx == 3 else Phi_base_fine_mp)
        wvals = [fn_vals[i] * meas_fine_mp[i] for i in range(nq_fine)]
        return [sum(phi[r][i] * wvals[i] for i in range(nq_fine)) for r in range(R + 1)]

    # Define variable layout per mode:
    #   susy_baseline:   [B2_imp(R+1), F2(R+1), B3_imp(R+1), cfwd3(1)] -> nvar = 3*(R+1) + 1
    #   nonsusy_mhv:     [C1=B2^(1)/2(R+1), C2=B2^(2),imp(R+1), C5=F2(R+1), C6=Btilde4(R+1), cfwd3, cfwd4, dB3_0]
    #   nonsusy_coupled: [C1, C2, C3, C4, C5, C6 (each R+1), cfwd3, cfwd4, dB3_0] -> nvar = 6*(R+1) + 3
    nr = R + 1
    if mode == MODE_SUSY:
        nvar = 3 * nr + 1
        sl = {"b2imp": slice(0, nr), "f2": slice(nr, 2 * nr), "b3imp": slice(2 * nr, 3 * nr), "cf3": 3 * nr}
    elif mode == MODE_MHV:
        nvar = 4 * nr + 3
        sl = {
            "c1": slice(0, nr), "c2": slice(nr, 2 * nr), "c5": slice(2 * nr, 3 * nr), "c6": slice(3 * nr, 4 * nr),
            "cf3": 4 * nr, "cf4": 4 * nr + 1, "db3": 4 * nr + 2,
        }
    else:
        nvar = 6 * nr + 3
        sl = {
            "c1": slice(0, nr), "c2": slice(nr, 2 * nr), "c3": slice(2 * nr, 3 * nr),
            "c4": slice(3 * nr, 4 * nr), "c5": slice(4 * nr, 5 * nr), "c6": slice(5 * nr, 6 * nr),
            "cf3": 6 * nr, "cf4": 6 * nr + 1, "db3": 6 * nr + 2,
        }

    # Exact EFT target vectors in mpmath & float64:
    #   sum_i rho_i v_i = v_pole + g_0 * v_g0 + a_3 * v_a3 + a_3^2 * v_a3sq + f_0 * v_f0
    v_pole_mp = [zero] * nvar
    v_g0_mp = [zero] * nvar
    v_a3_mp = [zero] * nvar
    v_a3sq_mp = [zero] * nvar
    v_f0_mp = [zero] * nvar

    w_pole_mp = [one / (p2_mp[i] + p_ir * p_ir) for i in range(nq)]
    if mode == MODE_SUSY:
        p_b2 = integrate_curve_mp(1, w_pole_mp)
        g_b2 = integrate_curve_mp(1, p4_mp)
        g_b3 = integrate_curve_mp(1, [one] * nq)
        for r in range(nr):
            v_pole_mp[sl["b2imp"].start + r] = p_b2[r]
            v_g0_mp[sl["b2imp"].start + r] = g_b2[r]
            v_g0_mp[sl["b3imp"].start + r] = g_b3[r]
        v_g0_mp[sl["cf3"]] = one
    elif mode == MODE_MHV:
        p_c1 = integrate_curve_mp(1, w_pole_mp)
        p_c2 = integrate_curve_mp(2, w_pole_mp)
        g_c6 = integrate_curve_mp(6, [one] * nq)
        a_c1 = integrate_curve_mp(1, [p6_mp[i] / two for i in range(nq)])
        a_c5 = integrate_curve_mp(5, p4_mp)
        a_c6 = integrate_curve_mp(6, p2_mp)
        for r in range(nr):
            v_pole_mp[sl["c1"].start + r] = p_c1[r]
            v_g0_mp[sl["c6"].start + r] = g_c6[r]
            v_a3sq_mp[sl["c1"].start + r] = a_c1[r]
            v_a3sq_mp[sl["c2"].start + r] = p_c2[r]
            v_a3sq_mp[sl["c5"].start + r] = a_c5[r]
            v_a3sq_mp[sl["c6"].start + r] = a_c6[r]
        v_g0_mp[sl["cf3"]] = one
        v_f0_mp[sl["cf4"]] = two
        v_a3sq_mp[sl["db3"]] = one
    else:
        p_c1 = integrate_curve_mp(1, w_pole_mp)
        p_c2 = integrate_curve_mp(2, w_pole_mp)
        p_c3 = integrate_curve_mp(3, w_pole_mp)
        a3_c4 = integrate_curve_mp(4, [mp.mpf(10) * p2_mp[i] for i in range(nq)])
        g_c6 = integrate_curve_mp(6, [one] * nq)
        a_c1 = integrate_curve_mp(1, [p6_mp[i] / two for i in range(nq)])
        a_c5 = integrate_curve_mp(5, p4_mp)
        a_c6 = integrate_curve_mp(6, p2_mp)
        for r in range(nr):
            v_pole_mp[sl["c1"].start + r] = p_c1[r]
            v_g0_mp[sl["c6"].start + r] = g_c6[r]
            v_a3_mp[sl["c3"].start + r] = p_c3[r]
            v_a3_mp[sl["c4"].start + r] = a3_c4[r]
            v_a3sq_mp[sl["c1"].start + r] = a_c1[r]
            v_a3sq_mp[sl["c2"].start + r] = p_c2[r]
            v_a3sq_mp[sl["c5"].start + r] = a_c5[r]
            v_a3sq_mp[sl["c6"].start + r] = a_c6[r]
        v_g0_mp[sl["cf3"]] = one
        v_f0_mp[sl["cf4"]] = two
        v_a3sq_mp[sl["db3"]] = one

    v_pole_f = np.array([float(x) for x in v_pole_mp], dtype=np.float64)
    v_g0_f = np.array([float(x) for x in v_g0_mp], dtype=np.float64)
    v_a3_f = np.array([float(x) for x in v_a3_mp], dtype=np.float64)
    v_a3sq_f = np.array([float(x) for x in v_a3sq_mp], dtype=np.float64)
    v_f0_f = np.array([float(x) for x in v_f0_mp], dtype=np.float64)

    # Dense composite mass & spin grids (covering threshold m^2 in [1, 1.5] and continuum [1, 4000])
    m2_thresh = np.geomspace(1.0, 1.35, max(20, n_m2 // 4), endpoint=False)
    m2_mid = np.geomspace(1.35, 30.0, max(35, n_m2 // 2), endpoint=False)
    m2_hi = np.geomspace(30.0, 4000.0, max(25, n_m2 - len(m2_thresh) - len(m2_mid)))
    m2_grid = np.unique(np.concatenate([m2_thresh, m2_mid, m2_hi, np.array([4.0, 9.0, 16.0])]))
    j_even = list(range(0, j_max_discrete + 1, 2)) + [48, 60, 80]
    j_odd = list(range(5, j_max_discrete, 2)) + [49, 61, 81]
    b_grid = np.unique(
        np.concatenate(
            [
                np.linspace(0.0, 15.0, max(30, n_b // 4)),
                np.linspace(15.0, 60.0, max(45, n_b // 3)),
                np.geomspace(60.0, 500.0, max(45, n_b - n_b // 4 - n_b // 3)),
            ]
        )
    )

    def _eval_row_mp(meta: Tuple[Any, ...]) -> Any:
        """Exact 60-digit mpmath evaluation of any state row (or 3-tuple for 2x2 PSD blocks)."""
        kind = meta[0]
        if kind in ("h0+", "h0-", "h4+", "h4-", "2x2"):
            m2_f = float(meta[1])
            J = int(meta[2])
            m2 = mp.mpf(repr(m2_f))
            m2sq = m2 * m2
            m2cu = m2sq * m2
            kf = one / m2sq
            dmp = [m2 - p2_mp[i] for i in range(nq)]
            dpp = [m2 + p2_mp[i] for i in range(nq)]
            z = [one - two * p2_mp[i] / m2 for i in range(nq)]

            def _make_h0(sgn_f0: Any) -> List[Any]:
                pj = _jacobi_table_mp(J, 0, 0, z)[J]
                rw = [zero] * nvar
                if mode == MODE_SUSY:
                    c1 = integrate_curve_mp(1, [pj[i] * (m2 / dmp[i]) - p6_mp[i] / (m2sq * dmp[i]) for i in range(nq)])
                    c5 = integrate_curve_mp(5, [pj[i] * (-one / m2) for i in range(nq)])
                    c6 = integrate_curve_mp(6, [pj[i] * kf - p2_mp[i] / (m2sq * dmp[i]) for i in range(nq)])
                    for r in range(nr):
                        rw[sl["b2imp"].start + r] = c1[r]
                        rw[sl["f2"].start + r] = c5[r]
                        rw[sl["b3imp"].start + r] = c6[r]
                    rw[sl["cf3"]] = kf
                    return rw

                c1 = integrate_curve_mp(1, [pj[i] * (two * m2 - p2_mp[i]) / (two * m2) for i in range(nq)])
                c2 = integrate_curve_mp(2, [-mp.mpf(J * (J + 1)) / (m2cu * dpp[i]) for i in range(nq)])
                c5 = integrate_curve_mp(5, [pj[i] * (-one / m2) for i in range(nq)])
                c6 = integrate_curve_mp(6, [pj[i] / (m2 * dmp[i]) - p2_mp[i] / (m2sq * dmp[i]) for i in range(nq)])
                for r in range(nr):
                    rw[sl["c1"].start + r] = c1[r]
                    rw[sl["c2"].start + r] = c2[r]
                    rw[sl["c5"].start + r] = c5[r]
                    rw[sl["c6"].start + r] = c6[r]
                if mode == MODE_COUPLED:
                    jj1 = mp.mpf(J * (J + 1))
                    w4 = [
                        sgn_f0 * (
                            m2 * (two * m2 - p2_mp[i]) / (dmp[i] ** 2) * pj[i]
                            + p4_mp[i]
                            * (two * jj1 * p2_mp[i] * dmp[i] - (4 * m2sq + m2 * p2_mp[i] - 3 * p4_mp[i]))
                            / (m2 * (dmp[i] ** 2) * dpp[i])
                        )
                        for i in range(nq)
                    ]
                    c4 = integrate_curve_mp(4, w4)
                    for r in range(nr):
                        rw[sl["c4"].start + r] = c4[r]
                rw[sl["cf3"]] = kf
                rw[sl["cf4"]] = sgn_f0 * kf
                rw[sl["db3"]] = -mp.mpf(J * (J + 1)) / m2cu
                return rw

            def _make_h4() -> List[Any]:
                p08 = _jacobi_table_mp(J - 4, 0, 8, z)[J - 4]
                rw = [zero] * nvar
                if mode == MODE_SUSY:
                    c1 = integrate_curve_mp(1, [p08[i] * (dmp[i] ** 2) / m2sq + p6_mp[i] / (m2sq * dpp[i]) for i in range(nq)])
                    c5 = integrate_curve_mp(5, [p08[i] / m2 for i in range(nq)])
                    c6 = integrate_curve_mp(6, [p08[i] / (m2 * dmp[i]) + p2_mp[i] / (m2sq * dpp[i]) for i in range(nq)])
                    for r in range(nr):
                        rw[sl["b2imp"].start + r] = c1[r]
                        rw[sl["f2"].start + r] = c5[r]
                        rw[sl["b3imp"].start + r] = c6[r]
                    rw[sl["cf3"]] = kf
                    return rw

                p80 = _jacobi_table_mp(J - 4, 8, 0, z)[J - 4]
                sgnJ = one if (J % 2 == 0) else -one
                jj_m21 = mp.mpf(J * (J + 1) - 21)
                c1 = integrate_curve_mp(1, [p08[i] * (two * m2 - p2_mp[i]) / (two * m2) for i in range(nq)])
                c2 = integrate_curve_mp(
                    2,
                    [
                        ((two * m2 - p2_mp[i]) * sgnJ * p80[i] + jj_m21 * dmp[i] - m2)
                        / (m2cu * (dmp[i] ** 2))
                        for i in range(nq)
                    ],
                )
                c5 = integrate_curve_mp(5, [p08[i] / m2 for i in range(nq)])
                c6 = integrate_curve_mp(6, [p08[i] * kf + p2_mp[i] / (m2sq * dpp[i]) for i in range(nq)])
                for r in range(nr):
                    rw[sl["c1"].start + r] = c1[r]
                    rw[sl["c2"].start + r] = c2[r]
                    rw[sl["c5"].start + r] = c5[r]
                    rw[sl["c6"].start + r] = c6[r]
                rw[sl["cf3"]] = kf
                rw[sl["db3"]] = mp.mpf(1 - (J - 4) * (J + 5)) / m2cu
                return rw

            def _make_h04() -> List[Any]:
                p44 = _jacobi_table_mp(J - 4, 4, 4, z)[J - 4]
                fac = _pt44_ratio_mp(J)
                rw = [zero] * nvar
                c3 = integrate_curve_mp(3, [fac * p44[i] * (two * m2 - p2_mp[i]) / m2cu for i in range(nq)])
                for r in range(nr):
                    rw[sl["c3"].start + r] = c3[r]
                return rw

            if kind == "h0+":
                return _make_h0(one)
            if kind == "h0-":
                return _make_h0(-one)
            if kind in ("h4+", "h4-"):
                return _make_h4()
            return (_make_h0(one), _make_h4(), _make_h04())

        if kind in ("r2_h0+", "r2_h0-", "r2_h4+", "r2_h4-", "r2_2x2"):
            m2_f = float(meta[1])
            b_f = float(meta[2])
            m2 = mp.mpf(repr(m2_f))
            bv = mp.mpf(repr(b_f))
            m_mp = mp.sqrt(m2)
            m2sq = m2 * m2
            m2cu = m2sq * m2
            kf = one / m2sq
            je_mp = bv * m_mp / two
            th = [two * mp.asin(ps_fine_mp[i] / m_mp) for i in range(nq_fine)]
            sq_f = [mp.sqrt(th[i] / mp.sin(th[i])) if th[i] > mp.mpf("1e-12") else one for i in range(nq_fine)]
            J0_v = [mp.besselj(0, je_mp * th[i]) * sq_f[i] for i in range(nq_fine)]
            dmp = [m2 - p2_fine_mp[i] for i in range(nq_fine)]
            dpp = [m2 + p2_fine_mp[i] for i in range(nq_fine)]
            ch2 = [one - p2_fine_mp[i] / m2 for i in range(nq_fine)]
            P08_v = [J0_v[i] / (ch2[i] ** 4) for i in range(nq_fine)]
            jj_approx = (bv * bv * m2) / mp.mpf(4)

            def _r2_h0(sgn_f0: Any) -> List[Any]:
                rw = [zero] * nvar
                if mode == MODE_SUSY:
                    c1 = integrate_fine_mp(1, [J0_v[i] * (m2 / dmp[i]) - p6_fine_mp[i] / (m2sq * dmp[i]) for i in range(nq_fine)])
                    c5 = integrate_fine_mp(5, [J0_v[i] * (-one / m2) for i in range(nq_fine)])
                    c6 = integrate_fine_mp(6, [J0_v[i] * kf - p2_fine_mp[i] / (m2sq * dmp[i]) for i in range(nq_fine)])
                    for r in range(nr):
                        rw[sl["b2imp"].start + r] = c1[r]
                        rw[sl["f2"].start + r] = c5[r]
                        rw[sl["b3imp"].start + r] = c6[r]
                    rw[sl["cf3"]] = kf
                    return rw
                c1 = integrate_fine_mp(1, [J0_v[i] * (two * m2 - p2_fine_mp[i]) / (two * m2) for i in range(nq_fine)])
                c2 = integrate_fine_mp(2, [-jj_approx / (m2cu * dpp[i]) for i in range(nq_fine)])
                c5 = integrate_fine_mp(5, [J0_v[i] * (-one / m2) for i in range(nq_fine)])
                c6 = integrate_fine_mp(6, [J0_v[i] / (m2 * dmp[i]) - p2_fine_mp[i] / (m2sq * dmp[i]) for i in range(nq_fine)])
                for r in range(nr):
                    rw[sl["c1"].start + r] = c1[r]
                    rw[sl["c2"].start + r] = c2[r]
                    rw[sl["c5"].start + r] = c5[r]
                    rw[sl["c6"].start + r] = c6[r]
                if mode == MODE_COUPLED:
                    c4 = integrate_fine_mp(
                        4,
                        [
                            sgn_f0 * (
                                m2 * (two * m2 - p2_fine_mp[i]) / (dmp[i] ** 2) * J0_v[i]
                                + p4_fine_mp[i]
                                * (two * jj_approx * p2_fine_mp[i] * dmp[i] - (4 * m2sq + m2 * p2_fine_mp[i] - 3 * p4_fine_mp[i]))
                                / (m2 * (dmp[i] ** 2) * dpp[i])
                            )
                            for i in range(nq_fine)
                        ],
                    )
                    for r in range(nr):
                        rw[sl["c4"].start + r] = c4[r]
                rw[sl["cf3"]] = kf
                rw[sl["cf4"]] = sgn_f0 * kf
                rw[sl["db3"]] = -jj_approx / m2cu
                return rw

            def _r2_h4(sgnJ: Any) -> List[Any]:
                J8_v = [mp.besselj(8, je_mp * th[i]) * sq_f[i] for i in range(nq_fine)]
                s2 = [mp.sin(th[i] / two) for i in range(nq_fine)]
                P80_v = [sgnJ * J8_v[i] / (s2[i] ** 8) for i in range(nq_fine)]
                rw = [zero] * nvar
                if mode == MODE_SUSY:
                    c1 = integrate_fine_mp(1, [P08_v[i] * (dmp[i] ** 2) / m2sq + p6_fine_mp[i] / (m2sq * dpp[i]) for i in range(nq_fine)])
                    c5 = integrate_fine_mp(5, [P08_v[i] / m2 for i in range(nq_fine)])
                    c6 = integrate_fine_mp(6, [P08_v[i] / (m2 * dmp[i]) + p2_fine_mp[i] / (m2sq * dpp[i]) for i in range(nq_fine)])
                    for r in range(nr):
                        rw[sl["b2imp"].start + r] = c1[r]
                        rw[sl["f2"].start + r] = c5[r]
                        rw[sl["b3imp"].start + r] = c6[r]
                    rw[sl["cf3"]] = kf
                    return rw
                c1 = integrate_fine_mp(1, [P08_v[i] * (two * m2 - p2_fine_mp[i]) / (two * m2) for i in range(nq_fine)])
                c2 = integrate_fine_mp(
                    2,
                    [
                        ((two * m2 - p2_fine_mp[i]) * P80_v[i] + (jj_approx - mp.mpf(21)) * dmp[i] - m2)
                        / (m2cu * (dmp[i] ** 2))
                        for i in range(nq_fine)
                    ],
                )
                c5 = integrate_fine_mp(5, [P08_v[i] / m2 for i in range(nq_fine)])
                c6 = integrate_fine_mp(6, [P08_v[i] * kf + p2_fine_mp[i] / (m2sq * dpp[i]) for i in range(nq_fine)])
                for r in range(nr):
                    rw[sl["c1"].start + r] = c1[r]
                    rw[sl["c2"].start + r] = c2[r]
                    rw[sl["c5"].start + r] = c5[r]
                    rw[sl["c6"].start + r] = c6[r]
                rw[sl["cf3"]] = kf
                rw[sl["db3"]] = (mp.mpf(21) - jj_approx) / m2cu
                return rw

            def _r2_h04() -> List[Any]:
                J4_v = [mp.besselj(4, je_mp * th[i]) * sq_f[i] for i in range(nq_fine)]
                rw = [zero] * nvar
                c3 = integrate_fine_mp(3, [(two * m2 - p2_fine_mp[i]) / m2cu * J4_v[i] / ((mp.sin(th[i]) / two) ** 4) for i in range(nq_fine)])
                for r in range(nr):
                    rw[sl["c3"].start + r] = c3[r]
                return rw

            if kind == "r2_h0+":
                return _r2_h0(one)
            if kind == "r2_h0-":
                return _r2_h0(-one)
            if kind == "r2_h4+":
                return _r2_h4(one)
            if kind == "r2_h4-":
                return _r2_h4(-one)
            return (_r2_h0(one), _r2_h4(one), _r2_h04())

        if kind in ("b_0+", "b_0-", "b_4+", "b_4-", "b_2x2"):
            bv = mp.mpf(repr(float(meta[1])))
            j0_v = [mp.besselj(0, bv * ps_fine_mp[i]) for i in range(nq_fine)]
            b1 = integrate_fine_mp(1, j0_v)
            if mode == MODE_SUSY:
                rw = [zero] * nvar
                for r in range(nr):
                    rw[sl["b2imp"].start + r] = b1[r]
                return rw
            if mode == MODE_MHV:
                rw = [zero] * nvar
                for r in range(nr):
                    rw[sl["c1"].start + r] = b1[r]
                return rw
            b4 = integrate_fine_mp(4, [two * j0_v[i] for i in range(nq_fine)])
            j8_v = [mp.besselj(8, bv * ps_fine_mp[i]) for i in range(nq_fine)]
            b2 = integrate_fine_mp(2, [two * j8_v[i] / (p2_fine_mp[i] ** 4) for i in range(nq_fine)])
            j4_v = [mp.besselj(4, bv * ps_fine_mp[i]) for i in range(nq_fine)]
            b3 = integrate_fine_mp(3, [two * j4_v[i] / p4_fine_mp[i] for i in range(nq_fine)])

            def _b0(sgn_f0: Any) -> List[Any]:
                rw = [zero] * nvar
                for r in range(nr):
                    rw[sl["c1"].start + r] = b1[r]
                    rw[sl["c4"].start + r] = sgn_f0 * b4[r]
                return rw

            def _b4(sgnJ: Any) -> List[Any]:
                rw = [zero] * nvar
                for r in range(nr):
                    rw[sl["c1"].start + r] = b1[r]
                    rw[sl["c2"].start + r] = sgnJ * b2[r]
                return rw

            def _b04() -> List[Any]:
                rw = [zero] * nvar
                for r in range(nr):
                    rw[sl["c3"].start + r] = b3[r]
                return rw

            if kind == "b_0+":
                return _b0(one)
            if kind == "b_0-":
                return _b0(-one)
            if kind == "b_4+":
                return _b4(one)
            if kind == "b_4-":
                return _b4(-one)
            return (_b0(one), _b4(one), _b04())

        # Regime 4 asymptotics: b->inf, J->inf rays, forward m^2->inf rays
        if kind.startswith("binf"):
            if mode == MODE_SUSY:
                rw = [zero] * nvar
                for r in range(nr):
                    rw[sl["b2imp"].start + r] = -dp0_base_mp[r]
                return rw
            if mode == MODE_MHV:
                rw = [zero] * nvar
                for r in range(nr):
                    rw[sl["c1"].start + r] = -dp0_base_mp[r]
                return rw
            def _bi0(sgn_f0: Any) -> List[Any]:
                rw = [zero] * nvar
                for r in range(nr):
                    rw[sl["c1"].start + r] = -dp0_base_mp[r]
                    rw[sl["c4"].start + r] = -two * sgn_f0 * dp0_base_mp[r]
                return rw
            def _bi4(sgnJ: Any) -> List[Any]:
                rw = [zero] * nvar
                for r in range(nr):
                    rw[sl["c1"].start + r] = -dp0_base_mp[r]
                    rw[sl["c2"].start + r] = sgnJ * c2_binf_mp[r]
                return rw
            def _bi04() -> List[Any]:
                rw = [zero] * nvar
                for r in range(nr):
                    rw[sl["c3"].start + r] = c3_binf_mp[r]
                return rw
            if kind == "binf_0+":
                return _bi0(one)
            if kind == "binf_0-":
                return _bi0(-one)
            if kind == "binf_4+":
                return _bi4(one)
            if kind == "binf_4-":
                return _bi4(-one)
            return (_bi0(one), _bi4(one), _bi04())

        if kind == "fwd_0+":
            rw = [zero] * nvar
            rw[sl["cf3"]] = one
            if "cf4" in sl:
                rw[sl["cf4"]] = one
            return rw
        if kind == "fwd_0-":
            rw = [zero] * nvar
            rw[sl["cf3"]] = one
            if "cf4" in sl:
                rw[sl["cf4"]] = -one
            return rw
        if kind == "fwd_4":
            rw = [zero] * nvar
            rw[sl["cf3"]] = one
            return rw

        if kind == "ray_Jinf_0+" or kind == "ray_Jinf_0-" or kind == "ray_Jinf_4":
            m2 = mp.mpf(repr(float(meta[1])))
            m2sq = m2 * m2
            rw = [zero] * nvar
            if mode == MODE_SUSY:
                return rw
            dmp = [m2 - p2_mp[i] for i in range(nq)]
            dpp = [m2 + p2_mp[i] for i in range(nq)]
            if kind in ("ray_Jinf_0+", "ray_Jinf_0-"):
                sgn_f0 = one if kind == "ray_Jinf_0+" else -one
                c2 = integrate_curve_mp(2, [-one / (m2sq * m2 * dpp[i]) for i in range(nq)])
                for r in range(nr):
                    rw[sl["c2"].start + r] = c2[r]
                if mode == MODE_COUPLED:
                    c4 = integrate_curve_mp(4, [sgn_f0 * two * p6_mp[i] / (m2 * (m2sq - p4_mp[i])) for i in range(nq)])
                    for r in range(nr):
                        rw[sl["c4"].start + r] = c4[r]
                rw[sl["db3"]] = -one / (m2sq * m2)
                return rw
            else:
                c2 = integrate_curve_mp(2, [one / (m2sq * m2 * dmp[i]) for i in range(nq)])
                for r in range(nr):
                    rw[sl["c2"].start + r] = c2[r]
                rw[sl["db3"]] = -one / (m2sq * m2)
                return rw

        if kind == "ray_dB3_pure":
            rw = [zero] * nvar
            if "db3" in sl:
                rw[sl["db3"]] = -one
            return rw

        raise ValueError(f"Unknown block meta={meta}")

    # Fast vectorized float64 assembly of all discrete + b-space + asymptotic states
    sc_rows_list: List[np.ndarray] = []
    sc_metas: List[Tuple[Any, ...]] = []
    psd_0p_list: List[np.ndarray] = []
    psd_4p_list: List[np.ndarray] = []
    psd_04_list: List[np.ndarray] = []
    psd_metas: List[Tuple[Any, ...]] = []

    def _add_sc(meta: Tuple[Any, ...], row: np.ndarray) -> None:
        sc_rows_list.append(row)
        sc_metas.append(meta)

    def _add_psd(meta: Tuple[Any, ...], r0p: np.ndarray, r4p: np.ndarray, r04: np.ndarray) -> None:
        psd_0p_list.append(r0p)
        psd_4p_list.append(r4p)
        psd_04_list.append(r04)
        psd_metas.append(meta)

    def eval_batch_f64(
        m2_vals: Sequence[float],
        j_even_vals: Sequence[int],
        j_odd_vals: Sequence[int],
        apply_j0_gap: bool = True,
    ) -> Tuple[np.ndarray, List[Tuple[Any, ...]], np.ndarray, np.ndarray, np.ndarray, List[Tuple[Any, ...]]]:
        """Vectorized float64 evaluation of discrete massive partial-wave blocks."""
        b_sc_rows: List[np.ndarray] = []
        b_sc_metas: List[Tuple[Any, ...]] = []
        b_0p: List[np.ndarray] = []
        b_4p: List[np.ndarray] = []
        b_04: List[np.ndarray] = []
        b_psd_metas: List[Tuple[Any, ...]] = []

        je_list = [int(J) for J in j_even_vals]
        je_4 = [J for J in je_list if J >= 4]
        jo_list = [int(J) for J in j_odd_vals if J >= 5]
        pt44_e = [_pt44_prefactor_f(J) for J in je_4] if (mode == MODE_COUPLED and je_4) else []

        for m2_raw in m2_vals:
            m2v = float(m2_raw)
            m2sq = m2v * m2v
            m2cu = m2sq * m2v
            kf = 1.0 / m2sq
            zf = 1.0 - 2.0 * p2_f / m2v
            dmp = m2v - p2_f
            dpp = m2v + p2_f
            if np.min(np.abs(dmp)) < 1e-12:
                continue

            Pe = np.vstack([eval_jacobi(J, 0, 0, zf) for J in je_list]) if je_list else np.zeros((0, nq))
            P08_e = np.vstack([eval_jacobi(J - 4, 0, 8, zf) for J in je_4]) if je_4 else np.zeros((0, nq))
            P08_o = np.vstack([eval_jacobi(J - 4, 0, 8, zf) for J in jo_list]) if jo_list else np.zeros((0, nq))
            P80_e = np.vstack([eval_jacobi(J - 4, 8, 0, zf) for J in je_4]) if (mode != MODE_SUSY and je_4) else np.zeros((0, nq))
            P80_o = np.vstack([eval_jacobi(J - 4, 8, 0, zf) for J in jo_list]) if (mode != MODE_SUSY and jo_list) else np.zeros((0, nq))
            P44_e = (
                np.vstack([pt44_e[idx] * eval_jacobi(J - 4, 4, 4, zf) for idx, J in enumerate(je_4)])
                if (mode == MODE_COUPLED and je_4)
                else np.zeros((0, nq))
            )

            if mode == MODE_SUSY:
                s2_0 = (p6_f / (m2sq * dmp) * meas_f) @ Phi_base_f.T
                s3_0 = (p2_f / (m2sq * dmp) * meas_f) @ Phi_base_f.T
                s2_4 = (p6_f / (m2sq * dpp) * meas_f) @ Phi_base_f.T
                s3_4 = (p2_f / (m2sq * dpp) * meas_f) @ Phi_base_f.T

                k1_0 = (Pe * (m2v / dmp * meas_f)[None, :]) @ Phi_base_f.T - s2_0[None, :]
                k5_0 = (Pe * ((-1.0 / m2v) * meas_f)[None, :]) @ Phi_base_f.T
                k6_0 = (Pe * (kf * meas_f)[None, :]) @ Phi_base_f.T - s3_0[None, :]
                for idx_j, J in enumerate(je_list):
                    if apply_j0_gap and J == 0 and min_j0_m2 > 1.0 and m2v < min_j0_m2 - 1e-9:
                        continue
                    rw = np.zeros(nvar)
                    rw[sl["b2imp"]] = k1_0[idx_j]
                    rw[sl["f2"]] = k5_0[idx_j]
                    rw[sl["b3imp"]] = k6_0[idx_j]
                    rw[sl["cf3"]] = kf
                    b_sc_rows.append(rw)
                    b_sc_metas.append(("h0+", m2v, J))

                for ch, Jlist, Pmat in (("h4+", je_4, P08_e), ("h4-", jo_list, P08_o)):
                    if not Jlist:
                        continue
                    k1_4 = (Pmat * ((dmp ** 2) / m2sq * meas_f)[None, :]) @ Phi_base_f.T + s2_4[None, :]
                    k5_4 = (Pmat * ((1.0 / m2v) * meas_f)[None, :]) @ Phi_base_f.T
                    k6_4 = (Pmat * ((1.0 / (m2v * dmp)) * meas_f)[None, :]) @ Phi_base_f.T + s3_4[None, :]
                    for idx_j, J in enumerate(Jlist):
                        rw = np.zeros(nvar)
                        rw[sl["b2imp"]] = k1_4[idx_j]
                        rw[sl["f2"]] = k5_4[idx_j]
                        rw[sl["b3imp"]] = k6_4[idx_j]
                        rw[sl["cf3"]] = kf
                        b_sc_rows.append(rw)
                        b_sc_metas.append((ch, m2v, J))
                continue

            c1_fac = (2.0 * m2v - p2_f) / (2.0 * m2v)
            s3_0 = (p2_f / (m2sq * dmp) * meas_f) @ Phi_base_f.T
            s3_4 = (p2_f / (m2sq * dpp) * meas_f) @ Phi_base_f.T

            if je_list:
                k1_0 = (Pe * (c1_fac * meas_f)[None, :]) @ Phi_base_f.T
                c2_base0 = ((1.0 / (m2cu * dpp)) * meas_f) @ Phi_p9_f.T
                k5_0 = (Pe * ((-1.0 / m2v) * meas_f)[None, :]) @ Phi_base_f.T
                k6_0 = (Pe * ((1.0 / (m2v * dmp)) * meas_f)[None, :]) @ Phi_base_f.T - s3_0[None, :]
                if mode == MODE_COUPLED:
                    k4_0_a = (Pe * ((m2v * (2.0 * m2v - p2_f) / (dmp ** 2)) * meas_f)[None, :]) @ Phi_base_f.T
                    k4_0_b = (p4_f * (2.0 * p2_f * dmp) / (m2v * (dmp ** 2) * dpp) * meas_f) @ Phi_base_f.T
                    k4_0_c = (p4_f * (-(4.0 * m2sq + m2v * p2_f - 3.0 * p4_f)) / (m2v * (dmp ** 2) * dpp) * meas_f) @ Phi_base_f.T
            rows_0p_blk: Dict[int, np.ndarray] = {}
            for idx_j, J in enumerate(je_list):
                if apply_j0_gap and J == 0 and min_j0_m2 > 1.0 and m2v < min_j0_m2 - 1e-9:
                    continue
                jj1 = float(J * (J + 1))
                for sgn_f0, ch in ((1.0, "h0+"), (-1.0, "h0-")):
                    rw = np.zeros(nvar)
                    rw[sl["c1"]] = k1_0[idx_j]
                    rw[sl["c2"]] = -jj1 * c2_base0
                    rw[sl["c5"]] = k5_0[idx_j]
                    rw[sl["c6"]] = k6_0[idx_j]
                    if mode == MODE_COUPLED:
                        rw[sl["c4"]] = sgn_f0 * (k4_0_a[idx_j] + jj1 * k4_0_b + k4_0_c)
                    rw[sl["cf3"]] = kf
                    rw[sl["cf4"]] = sgn_f0 * kf
                    rw[sl["db3"]] = -jj1 / m2cu
                    if mode == MODE_MHV or ch == "h0-" or J < 4:
                        b_sc_rows.append(rw)
                        b_sc_metas.append((ch, m2v, J))
                    else:
                        rows_0p_blk[J] = rw

            for is_even, ch, Jlist, P08m, P80m in (
                (True, "h4+", je_4, P08_e, P80_e),
                (False, "h4-", jo_list, P08_o, P80_o),
            ):
                if not Jlist:
                    continue
                sgnJ = 1.0 if is_even else -1.0
                k1_4 = (P08m * (c1_fac * meas_f)[None, :]) @ Phi_base_f.T
                c2_p1 = (P80m * (sgnJ * (2.0 * m2v - p2_f) / (m2cu * (dmp ** 2)) * meas_f)[None, :]) @ Phi_p9_f.T
                c2_p2 = (dmp / (m2cu * (dmp ** 2)) * meas_f) @ Phi_p9_f.T
                c2_p3 = (-m2v / (m2cu * (dmp ** 2)) * meas_f) @ Phi_p9_f.T
                k5_4 = (P08m * ((1.0 / m2v) * meas_f)[None, :]) @ Phi_base_f.T
                k6_4 = (P08m * (kf * meas_f)[None, :]) @ Phi_base_f.T + s3_4[None, :]
                if mode == MODE_COUPLED and is_even:
                    k3_04 = (P44_e * (((2.0 * m2v - p2_f) / m2cu) * meas_f)[None, :]) @ Phi_p5_f.T
                for idx_j, J in enumerate(Jlist):
                    jj_m21 = float(J * (J + 1) - 21)
                    rw4 = np.zeros(nvar)
                    rw4[sl["c1"]] = k1_4[idx_j]
                    rw4[sl["c2"]] = c2_p1[idx_j] + jj_m21 * c2_p2 + c2_p3
                    rw4[sl["c5"]] = k5_4[idx_j]
                    rw4[sl["c6"]] = k6_4[idx_j]
                    rw4[sl["cf3"]] = kf
                    rw4[sl["db3"]] = float(1 - (J - 4) * (J + 5)) / m2cu
                    if mode == MODE_MHV or not is_even or J not in rows_0p_blk:
                        b_sc_rows.append(rw4)
                        b_sc_metas.append((ch, m2v, J))
                    else:
                        rw04 = np.zeros(nvar)
                        rw04[sl["c3"]] = k3_04[idx_j]
                        b_0p.append(rows_0p_blk[J])
                        b_4p.append(rw4)
                        b_04.append(rw04)
                        b_psd_metas.append(("2x2", m2v, J))

        return (
            np.vstack(b_sc_rows) if b_sc_rows else np.zeros((0, nvar)),
            b_sc_metas,
            np.vstack(b_0p) if b_0p else np.zeros((0, nvar)),
            np.vstack(b_4p) if b_4p else np.zeros((0, nvar)),
            np.vstack(b_04) if b_04 else np.zeros((0, nvar)),
            b_psd_metas,
        )

    b_sc0, b_scm0, b_0p0, b_4p0, b_040, b_psdm0 = eval_batch_f64(m2_grid, j_even, j_odd, apply_j0_gap=True)
    for idx_r in range(len(b_scm0)):
        _add_sc(b_scm0[idx_r], b_sc0[idx_r])
    for idx_r in range(len(b_psdm0)):
        _add_psd(b_psdm0[idx_r], b_0p0[idx_r], b_4p0[idx_r], b_040[idx_r])

    # Regime 2: Fixed-m^2, large-J (fixed b = 2J/m) on fine oscillatory quadrature
    m2_r2_grid = np.geomspace(4.0, 1e6, 10)
    b_r2_grid = np.concatenate([np.linspace(2.0, 40.0, 10), np.geomspace(40.0, 450.0, 10)])
    for m2v in m2_r2_grid:
        m_sq = math.sqrt(float(m2v))
        m2sq = float(m2v * m2v)
        m2cu = m2sq * float(m2v)
        kf = 1.0 / m2sq
        dmp = float(m2v) - p2_fine_f
        dpp = float(m2v) + p2_fine_f
        ch2 = 1.0 - p2_fine_f / float(m2v)
        th = 2.0 * np.arcsin(p_fine_f / m_sq)
        sq = np.sqrt(np.where(th > 1e-12, th / np.sin(th), 1.0))
        s2_th = np.sin(th / 2.0)
        sc_th = np.sin(th) / 2.0
        b_min = (170.0 / m_sq) if m2v <= 4000.0 else 0.0
        b_nyq = 480.0 * float(p_max_f) / max(1e-12, 0.5 * m_sq * float(th[-1]))
        bs = [float(bv) for bv in b_r2_grid if b_min <= bv <= min(480.0, b_nyq)]
        if not bs:
            continue
        b_arr = np.array(bs)
        arg = (0.5 * b_arr * m_sq)[:, None] * th[None, :]
        J0_mat = sp_j0(arg) * sq[None, :]
        P08_mat = J0_mat / (ch2 ** 4)[None, :]
        if mode == MODE_SUSY:
            s2_0 = (p6_fine_f / (m2sq * dmp) * meas_fine_f) @ Phi_base_fine_f.T
            s3_0 = (p2_fine_f / (m2sq * dmp) * meas_fine_f) @ Phi_base_fine_f.T
            s2_4 = (p6_fine_f / (m2sq * dpp) * meas_fine_f) @ Phi_base_fine_f.T
            s3_4 = (p2_fine_f / (m2sq * dpp) * meas_fine_f) @ Phi_base_fine_f.T
            k1_0 = (J0_mat * ((m2v / dmp) * meas_fine_f)[None, :]) @ Phi_base_fine_f.T - s2_0[None, :]
            k5_0 = (J0_mat * ((-1.0 / m2v) * meas_fine_f)[None, :]) @ Phi_base_fine_f.T
            k6_0 = (J0_mat * (kf * meas_fine_f)[None, :]) @ Phi_base_fine_f.T - s3_0[None, :]
            k1_4 = (P08_mat * (((dmp ** 2) / m2sq) * meas_fine_f)[None, :]) @ Phi_base_fine_f.T + s2_4[None, :]
            k5_4 = (P08_mat * ((1.0 / m2v) * meas_fine_f)[None, :]) @ Phi_base_fine_f.T
            k6_4 = (P08_mat * ((1.0 / (m2v * dmp)) * meas_fine_f)[None, :]) @ Phi_base_fine_f.T + s3_4[None, :]
            for ib, bv in enumerate(bs):
                rw0 = np.zeros(nvar); rw0[sl["b2imp"]] = k1_0[ib]; rw0[sl["f2"]] = k5_0[ib]; rw0[sl["b3imp"]] = k6_0[ib]; rw0[sl["cf3"]] = kf
                rw4 = np.zeros(nvar); rw4[sl["b2imp"]] = k1_4[ib]; rw4[sl["f2"]] = k5_4[ib]; rw4[sl["b3imp"]] = k6_4[ib]; rw4[sl["cf3"]] = kf
                _add_sc(("r2_h0+", float(m2v), bv), rw0)
                _add_sc(("r2_h4+", float(m2v), bv), rw4)
            continue

        c1_fac = (2.0 * m2v - p2_fine_f) / (2.0 * m2v)
        s3_0 = (p2_fine_f / (m2sq * dmp) * meas_fine_f) @ Phi_base_fine_f.T
        s3_4 = (p2_fine_f / (m2sq * dpp) * meas_fine_f) @ Phi_base_fine_f.T
        J8_mat = sp_jv(8, arg) * sq[None, :]
        P80_mat = J8_mat / (s2_th ** 8)[None, :]
        J4_mat = sp_jv(4, arg) * sq[None, :]

        k1_0 = (J0_mat * (c1_fac * meas_fine_f)[None, :]) @ Phi_base_fine_f.T
        c2_b0 = ((1.0 / (m2cu * dpp)) * meas_fine_f) @ Phi_p9_fine_f.T
        k5_0 = (J0_mat * ((-1.0 / m2v) * meas_fine_f)[None, :]) @ Phi_base_fine_f.T
        k6_0 = (J0_mat * ((1.0 / (m2v * dmp)) * meas_fine_f)[None, :]) @ Phi_base_fine_f.T - s3_0[None, :]
        k1_4 = (P08_mat * (c1_fac * meas_fine_f)[None, :]) @ Phi_base_fine_f.T
        k2_4p = (P80_mat * (((2.0 * m2v - p2_fine_f) / (m2cu * (dmp ** 2))) * meas_fine_f)[None, :]) @ Phi_p9_fine_f.T
        c2_p2 = (dmp / (m2cu * (dmp ** 2)) * meas_fine_f) @ Phi_p9_fine_f.T
        c2_p3 = (-m2v / (m2cu * (dmp ** 2)) * meas_fine_f) @ Phi_p9_fine_f.T
        k5_4 = (P08_mat * ((1.0 / m2v) * meas_fine_f)[None, :]) @ Phi_base_fine_f.T
        k6_4 = (P08_mat * (kf * meas_fine_f)[None, :]) @ Phi_base_fine_f.T + s3_4[None, :]
        if mode == MODE_COUPLED:
            k4_0_a = (J0_mat * ((m2v * (2.0 * m2v - p2_fine_f) / (dmp ** 2)) * meas_fine_f)[None, :]) @ Phi_base_fine_f.T
            k4_0_b = (p4_fine_f * (2.0 * p2_fine_f * dmp) / (m2v * (dmp ** 2) * dpp) * meas_fine_f) @ Phi_base_fine_f.T
            k4_0_c = (p4_fine_f * (-(4.0 * m2sq + m2v * p2_fine_f - 3.0 * p4_fine_f)) / (m2v * (dmp ** 2) * dpp) * meas_fine_f) @ Phi_base_fine_f.T
            k3_04 = (J4_mat * (((2.0 * m2v - p2_fine_f) / m2cu / (sc_th ** 4)) * meas_fine_f)[None, :]) @ Phi_p5_fine_f.T

        for ib, bv in enumerate(bs):
            jj_ap = 0.25 * (bv * bv) * float(m2v)
            r0p = np.zeros(nvar); r0m = np.zeros(nvar)
            for rr, sgn_f0 in ((r0p, 1.0), (r0m, -1.0)):
                rr[sl["c1"]] = k1_0[ib]
                rr[sl["c2"]] = -jj_ap * c2_b0
                rr[sl["c5"]] = k5_0[ib]
                rr[sl["c6"]] = k6_0[ib]
                if mode == MODE_COUPLED:
                    rr[sl["c4"]] = sgn_f0 * (k4_0_a[ib] + jj_ap * k4_0_b + k4_0_c)
                rr[sl["cf3"]] = kf
                rr[sl["cf4"]] = sgn_f0 * kf
                rr[sl["db3"]] = -jj_ap / m2cu

            r4p = np.zeros(nvar); r4m = np.zeros(nvar)
            for rr, sgnJ in ((r4p, 1.0), (r4m, -1.0)):
                rr[sl["c1"]] = k1_4[ib]
                rr[sl["c2"]] = sgnJ * k2_4p[ib] + (jj_ap - 21.0) * c2_p2 + c2_p3
                rr[sl["c5"]] = k5_4[ib]
                rr[sl["c6"]] = k6_4[ib]
                rr[sl["cf3"]] = kf
                rr[sl["db3"]] = (21.0 - jj_ap) / m2cu

            if mode == MODE_MHV:
                _add_sc(("r2_h0+", float(m2v), bv), r0p)
                _add_sc(("r2_h0-", float(m2v), bv), r0m)
                _add_sc(("r2_h4+", float(m2v), bv), r4p)
                _add_sc(("r2_h4-", float(m2v), bv), r4m)
            else:
                r04 = np.zeros(nvar)
                r04[sl["c3"]] = k3_04[ib]
                _add_sc(("r2_h0-", float(m2v), bv), r0m)
                _add_sc(("r2_h4-", float(m2v), bv), r4m)
                _add_psd(("r2_2x2", float(m2v), bv), r0p, r4p, r04)

    # Regime 3: Impact-parameter scaling limit m -> inf, fixed b = 2J/m <= 500 on fine oscillatory grid
    J0_b = sp_j0(b_grid[:, None] * p_fine_f[None, :])
    Mb1 = (J0_b * meas_fine_f[None, :]) @ Phi_base_fine_f.T
    if mode == MODE_SUSY:
        for ib, bv in enumerate(b_grid):
            rw = np.zeros(nvar); rw[sl["b2imp"]] = Mb1[ib]
            _add_sc(("b_0+", float(bv)), rw)
    elif mode == MODE_MHV:
        for ib, bv in enumerate(b_grid):
            rw = np.zeros(nvar); rw[sl["c1"]] = Mb1[ib]
            _add_sc(("b_0+", float(bv)), rw)
    else:
        J8_b = sp_jv(8, b_grid[:, None] * p_fine_f[None, :])
        J4_b = sp_jv(4, b_grid[:, None] * p_fine_f[None, :])
        Mb2 = (J8_b * (2.0 / (p4_fine_f * p4_fine_f))[None, :] * meas_fine_f[None, :]) @ Phi_p9_fine_f.T
        Mb3 = (J4_b * (2.0 / p4_fine_f)[None, :] * meas_fine_f[None, :]) @ Phi_p5_fine_f.T
        Mb4 = 2.0 * Mb1
        for ib, bv in enumerate(b_grid):
            r0p = np.zeros(nvar); r0p[sl["c1"]] = Mb1[ib]; r0p[sl["c4"]] = Mb4[ib]
            r0m = np.zeros(nvar); r0m[sl["c1"]] = Mb1[ib]; r0m[sl["c4"]] = -Mb4[ib]
            r4p = np.zeros(nvar); r4p[sl["c1"]] = Mb1[ib]; r4p[sl["c2"]] = Mb2[ib]
            r4m = np.zeros(nvar); r4m[sl["c1"]] = Mb1[ib]; r4m[sl["c2"]] = -Mb2[ib]
            r04 = np.zeros(nvar); r04[sl["c3"]] = Mb3[ib]
            _add_sc(("b_0-", float(bv)), r0m)
            _add_sc(("b_4-", float(bv)), r4m)
            _add_psd(("b_2x2", float(bv)), r0p, r4p, r04)

    # Regime 4: b -> inf (1/b^3), forward m^2 -> inf rays, J -> inf O(J^2) rays
    if mode == MODE_SUSY:
        rw_b = np.zeros(nvar); rw_b[sl["b2imp"]] = -dp0_base_f
        _add_sc(("binf",), rw_b)
        rw_f = np.zeros(nvar); rw_f[sl["cf3"]] = 1.0
        _add_sc(("fwd_0+",), rw_f)
    elif mode == MODE_MHV:
        rw_b = np.zeros(nvar); rw_b[sl["c1"]] = -dp0_base_f
        _add_sc(("binf",), rw_b)
        for tag, sgn_f0 in (("fwd_0+", 1.0), ("fwd_0-", -1.0), ("fwd_4", 0.0)):
            rw_f = np.zeros(nvar); rw_f[sl["cf3"]] = 1.0; rw_f[sl["cf4"]] = sgn_f0
            _add_sc((tag,), rw_f)
        rw_db = np.zeros(nvar); rw_db[sl["db3"]] = -1.0
        _add_sc(("ray_dB3_pure",), rw_db)
        for m2v in np.geomspace(1.0, 200.0, 16):
            m2cu = float(m2v ** 3)
            dmp = float(m2v) - p2_f; dpp = float(m2v) + p2_f
            rw0 = np.zeros(nvar); rw0[sl["c2"]] = ((-1.0 / (m2cu * dpp)) * meas_f) @ Phi_p9_f.T; rw0[sl["db3"]] = -1.0 / m2cu
            rw4 = np.zeros(nvar); rw4[sl["c2"]] = ((1.0 / (m2cu * dmp)) * meas_f) @ Phi_p9_f.T; rw4[sl["db3"]] = -1.0 / m2cu
            _add_sc(("ray_Jinf_0+", float(m2v)), rw0)
            _add_sc(("ray_Jinf_4", float(m2v)), rw4)
    else:
        rbi_0p = np.zeros(nvar); rbi_0p[sl["c1"]] = -dp0_base_f; rbi_0p[sl["c4"]] = -2.0 * dp0_base_f
        rbi_0m = np.zeros(nvar); rbi_0m[sl["c1"]] = -dp0_base_f; rbi_0m[sl["c4"]] = 2.0 * dp0_base_f
        rbi_4p = np.zeros(nvar); rbi_4p[sl["c1"]] = -dp0_base_f; rbi_4p[sl["c2"]] = c2_binf_f
        rbi_4m = np.zeros(nvar); rbi_4m[sl["c1"]] = -dp0_base_f; rbi_4m[sl["c2"]] = -c2_binf_f
        rbi_04 = np.zeros(nvar); rbi_04[sl["c3"]] = c3_binf_f
        _add_sc(("binf_0-",), rbi_0m)
        _add_sc(("binf_4-",), rbi_4m)
        _add_psd(("binf_2x2",), rbi_0p, r4p := rbi_4p, rbi_04)
        for tag, sgn_f0 in (("fwd_0+", 1.0), ("fwd_0-", -1.0), ("fwd_4", 0.0)):
            rw_f = np.zeros(nvar); rw_f[sl["cf3"]] = 1.0; rw_f[sl["cf4"]] = sgn_f0
            _add_sc((tag,), rw_f)
        rw_db = np.zeros(nvar); rw_db[sl["db3"]] = -1.0
        _add_sc(("ray_dB3_pure",), rw_db)
        for m2v in np.geomspace(1.0, 200.0, 16):
            m2sq = float(m2v ** 2); m2cu = float(m2v ** 3)
            dmp = float(m2v) - p2_f; dpp = float(m2v) + p2_f
            c2_0 = ((-1.0 / (m2cu * dpp)) * meas_f) @ Phi_p9_f.T
            c4_0 = ((2.0 * p6_f / (float(m2v) * (m2sq - p4_f))) * meas_f) @ Phi_base_f.T
            c2_4 = ((1.0 / (m2cu * dmp)) * meas_f) @ Phi_p9_f.T
            for sgn_f0, tag in ((1.0, "ray_Jinf_0+"), (-1.0, "ray_Jinf_0-")):
                rw0 = np.zeros(nvar); rw0[sl["c2"]] = c2_0; rw0[sl["c4"]] = sgn_f0 * c4_0; rw0[sl["db3"]] = -1.0 / m2cu
                _add_sc((tag, float(m2v)), rw0)
            rw4 = np.zeros(nvar); rw4[sl["c2"]] = c2_4; rw4[sl["db3"]] = -1.0 / m2cu
            _add_sc(("ray_Jinf_4", float(m2v)), rw4)

    M_sc_raw = np.vstack(sc_rows_list)
    sc_norms = np.maximum(np.linalg.norm(M_sc_raw, axis=1), 1e-12)
    M_sc = M_sc_raw / sc_norms[:, None]

    if psd_0p_list:
        M_0p_raw = np.vstack(psd_0p_list)
        M_4p_raw = np.vstack(psd_4p_list)
        M_04_raw = np.vstack(psd_04_list)
        psd_norms = np.maximum(
            np.maximum(np.linalg.norm(M_0p_raw, axis=1), np.linalg.norm(M_4p_raw, axis=1)),
            np.maximum(np.linalg.norm(M_04_raw, axis=1), 1e-12),
        )
        M_0p = M_0p_raw / psd_norms[:, None]
        M_4p = M_4p_raw / psd_norms[:, None]
        M_04 = M_04_raw / psd_norms[:, None]
    else:
        M_0p_raw = M_4p_raw = M_04_raw = np.zeros((0, nvar))
        M_0p = M_4p = M_04 = np.zeros((0, nvar))
        psd_norms = np.zeros(0)

    def eval_functional_mp(
        c_f: Sequence[float],
        m2_scan: Sequence[float] = (),
        J_even_scan: Sequence[int] = (),
        J_odd_scan: Sequence[int] = (),
    ) -> Dict[str, Any]:
        """Fast vectorized float64 scan + cached 60-digit mpmath audit of critical/violation rows."""
        c_np = np.asarray(c_f, dtype=np.float64)
        sc_vals_f = M_sc @ c_np if len(M_sc) else np.zeros(0)
        if len(M_0p):
            A_f = M_0p @ c_np
            B_f = M_4p @ c_np
            C2_f = M_04 @ c_np
            psd_vals_f = 0.5 * (A_f + B_f - np.sqrt((A_f - B_f) ** 2 + C2_f * C2_f))
        else:
            psd_vals_f = np.zeros(0)

        # Select critical indices for exact mpmath audit (limiting heavy Bessel evaluations to worst 2 per type)
        is_disc_sc = np.array([not (m[0].startswith("b_") or m[0].startswith("r2_")) for m in sc_metas]) if sc_metas else np.zeros(0, dtype=bool)
        sc_crit_set = set()
        if len(sc_vals_f):
            # Worst discrete / asymptotic + worst overall
            sc_crit_set.update(np.argsort(sc_vals_f)[:8].tolist())
            disc_idx = np.where(is_disc_sc)[0]
            if len(disc_idx):
                sc_crit_set.update(disc_idx[np.argsort(sc_vals_f[disc_idx])[:30]].tolist())
                near_d = disc_idx[np.abs(sc_vals_f[disc_idx]) < 1e-4]
                if len(near_d) > 25:
                    near_d = near_d[np.argsort(np.abs(sc_vals_f[near_d]))[:25]]
                sc_crit_set.update(near_d.tolist())
            for pfx in ("b_", "r2_"):
                p_idx = [i for i, m in enumerate(sc_metas) if m[0].startswith(pfx)]
                if p_idx:
                    sc_crit_set.update(sorted(p_idx, key=lambda idx: sc_vals_f[idx])[:2])
        for idx, meta in enumerate(sc_metas):
            if meta[0] in ("binf", "binf_0+", "binf_0-", "binf_4+", "binf_4-", "fwd_0+", "fwd_0-", "fwd_4", "ray_dB3_pure") or meta[0].startswith("ray_Jinf"):
                sc_crit_set.add(idx)
            elif len(meta) >= 2 and isinstance(meta[1], (int, float)) and not meta[0].startswith("r2_") and abs(float(meta[1]) - 1.0) < 1e-12:
                sc_crit_set.add(idx)

        is_disc_psd = np.array([not (m[0].startswith("b_") or m[0].startswith("r2_")) for m in psd_metas]) if psd_metas else np.zeros(0, dtype=bool)
        psd_crit_set = set()
        if len(psd_vals_f):
            psd_crit_set.update(np.argsort(psd_vals_f)[:6].tolist())
            disc_p = np.where(is_disc_psd)[0]
            if len(disc_p):
                psd_crit_set.update(disc_p[np.argsort(psd_vals_f[disc_p])[:25]].tolist())
                near_p = disc_p[np.abs(psd_vals_f[disc_p]) < 1e-4]
                if len(near_p) > 25:
                    near_p = near_p[np.argsort(np.abs(psd_vals_f[near_p]))[:25]]
                psd_crit_set.update(near_p.tolist())
            for pfx in ("b_2x2", "r2_2x2"):
                p_idx = [i for i, m in enumerate(psd_metas) if m[0] == pfx]
                if p_idx:
                    psd_crit_set.update(sorted(p_idx, key=lambda idx: psd_vals_f[idx])[:2])
        for idx, meta in enumerate(psd_metas):
            if meta[0] == "binf_2x2":
                psd_crit_set.add(idx)
            elif len(meta) >= 2 and isinstance(meta[1], (int, float)) and not meta[0].startswith("r2_") and abs(float(meta[1]) - 1.0) < 1e-12:
                psd_crit_set.add(idx)

        mp.mp.dps = dps
        c_mp = [mp.mpf(repr(float(x))) for x in c_np]

        def _dot_c(rw: List[Any]) -> Any:
            return sum(rw[i] * c_mp[i] for i in range(nvar))

        # Shared caches for Jacobi tables per m2_f and Bessel vectors per b_f
        jacobi_cache_mp: Dict[Tuple[float, int, int, int], List[List[Any]]] = {}
        disc_geom_cache: Dict[float, Tuple[Any, List[Any], List[Any], List[Any]]] = {}
        bessel_b_cache: Dict[Tuple[float, int], List[Any]] = {}

        def _get_disc_geom(m2_f: float) -> Tuple[Any, List[Any], List[Any], List[Any]]:
            if m2_f not in disc_geom_cache:
                m2 = mp.mpf(repr(m2_f))
                dmp = [m2 - p2_mp[i] for i in range(nq)]
                dpp = [m2 + p2_mp[i] for i in range(nq)]
                z = [one - two * p2_mp[i] / m2 for i in range(nq)]
                disc_geom_cache[m2_f] = (m2, dmp, dpp, z)
            return disc_geom_cache[m2_f]

        def _warm_jacobi(m2_f: float, a: int, b: int, max_n: int) -> List[List[Any]]:
            key = (m2_f, a, b)
            existing = None
            for (km2, ka, kb, kn), tbl in jacobi_cache_mp.items():
                if (km2, ka, kb) == key and kn >= max_n:
                    return tbl
            _, _, _, z = _get_disc_geom(m2_f)
            tbl = _jacobi_table_mp(max_n, a, b, z)
            jacobi_cache_mp[(m2_f, a, b, max_n)] = tbl
            return tbl

        # Pre-warm max-J Jacobi tables per m^2 present in discrete audit set
        disc_maxJ: Dict[float, int] = {}
        for idx in sc_crit_set:
            m = sc_metas[idx]
            if m[0] in ("h0+", "h0-", "h4+", "h4-"):
                disc_maxJ[float(m[1])] = max(disc_maxJ.get(float(m[1]), 0), int(m[2]))
        for idx in psd_crit_set:
            m = psd_metas[idx]
            if m[0] == "2x2":
                disc_maxJ[float(m[1])] = max(disc_maxJ.get(float(m[1]), 0), int(m[2]))
        for m2_f, maxJ in disc_maxJ.items():
            _warm_jacobi(m2_f, 0, 0, maxJ)
            if maxJ >= 4:
                _warm_jacobi(m2_f, 0, 8, maxJ - 4)
                if mode != MODE_SUSY:
                    _warm_jacobi(m2_f, 8, 0, maxJ - 4)
                if mode == MODE_COUPLED:
                    _warm_jacobi(m2_f, 4, 4, maxJ - 4)

        def _eval_row_cached_mp(meta: Tuple[Any, ...]) -> Any:
            kind = meta[0]
            if kind in ("h0+", "h0-", "h4+", "h4-", "2x2"):
                m2_f = float(meta[1])
                J = int(meta[2])
                m2, dmp, dpp, _ = _get_disc_geom(m2_f)
                m2sq = m2 * m2
                m2cu = m2sq * m2
                kf = one / m2sq

                def _h0(sgn_f0: Any) -> List[Any]:
                    pj = _warm_jacobi(m2_f, 0, 0, J)[J]
                    rw = [zero] * nvar
                    if mode == MODE_SUSY:
                        c1 = integrate_curve_mp(1, [pj[i] * (m2 / dmp[i]) - p6_mp[i] / (m2sq * dmp[i]) for i in range(nq)])
                        c5 = integrate_curve_mp(5, [pj[i] * (-one / m2) for i in range(nq)])
                        c6 = integrate_curve_mp(6, [pj[i] * kf - p2_mp[i] / (m2sq * dmp[i]) for i in range(nq)])
                        for r in range(nr):
                            rw[sl["b2imp"].start + r] = c1[r]; rw[sl["f2"].start + r] = c5[r]; rw[sl["b3imp"].start + r] = c6[r]
                        rw[sl["cf3"]] = kf
                        return rw
                    c1 = integrate_curve_mp(1, [pj[i] * (two * m2 - p2_mp[i]) / (two * m2) for i in range(nq)])
                    c2 = integrate_curve_mp(2, [-mp.mpf(J * (J + 1)) / (m2cu * dpp[i]) for i in range(nq)])
                    c5 = integrate_curve_mp(5, [pj[i] * (-one / m2) for i in range(nq)])
                    c6 = integrate_curve_mp(6, [pj[i] / (m2 * dmp[i]) - p2_mp[i] / (m2sq * dmp[i]) for i in range(nq)])
                    for r in range(nr):
                        rw[sl["c1"].start + r] = c1[r]; rw[sl["c2"].start + r] = c2[r]; rw[sl["c5"].start + r] = c5[r]; rw[sl["c6"].start + r] = c6[r]
                    if mode == MODE_COUPLED:
                        jj1 = mp.mpf(J * (J + 1))
                        c4 = integrate_curve_mp(4, [
                            sgn_f0 * (
                                m2 * (two * m2 - p2_mp[i]) / (dmp[i] ** 2) * pj[i]
                                + p4_mp[i] * (two * jj1 * p2_mp[i] * dmp[i] - (4 * m2sq + m2 * p2_mp[i] - 3 * p4_mp[i])) / (m2 * (dmp[i] ** 2) * dpp[i])
                            ) for i in range(nq)
                        ])
                        for r in range(nr):
                            rw[sl["c4"].start + r] = c4[r]
                    rw[sl["cf3"]] = kf; rw[sl["cf4"]] = sgn_f0 * kf; rw[sl["db3"]] = -mp.mpf(J * (J + 1)) / m2cu
                    return rw

                def _h4() -> List[Any]:
                    p08 = _warm_jacobi(m2_f, 0, 8, J - 4)[J - 4]
                    rw = [zero] * nvar
                    if mode == MODE_SUSY:
                        c1 = integrate_curve_mp(1, [p08[i] * (dmp[i] ** 2) / m2sq + p6_mp[i] / (m2sq * dpp[i]) for i in range(nq)])
                        c5 = integrate_curve_mp(5, [p08[i] / m2 for i in range(nq)])
                        c6 = integrate_curve_mp(6, [p08[i] / (m2 * dmp[i]) + p2_mp[i] / (m2sq * dpp[i]) for i in range(nq)])
                        for r in range(nr):
                            rw[sl["b2imp"].start + r] = c1[r]; rw[sl["f2"].start + r] = c5[r]; rw[sl["b3imp"].start + r] = c6[r]
                        rw[sl["cf3"]] = kf
                        return rw
                    p80 = _warm_jacobi(m2_f, 8, 0, J - 4)[J - 4]
                    sgnJ = one if (J % 2 == 0) else -one
                    jj_m21 = mp.mpf(J * (J + 1) - 21)
                    c1 = integrate_curve_mp(1, [p08[i] * (two * m2 - p2_mp[i]) / (two * m2) for i in range(nq)])
                    c2 = integrate_curve_mp(2, [((two * m2 - p2_mp[i]) * sgnJ * p80[i] + jj_m21 * dmp[i] - m2) / (m2cu * (dmp[i] ** 2)) for i in range(nq)])
                    c5 = integrate_curve_mp(5, [p08[i] / m2 for i in range(nq)])
                    c6 = integrate_curve_mp(6, [p08[i] * kf + p2_mp[i] / (m2sq * dpp[i]) for i in range(nq)])
                    for r in range(nr):
                        rw[sl["c1"].start + r] = c1[r]; rw[sl["c2"].start + r] = c2[r]; rw[sl["c5"].start + r] = c5[r]; rw[sl["c6"].start + r] = c6[r]
                    rw[sl["cf3"]] = kf; rw[sl["db3"]] = mp.mpf(1 - (J - 4) * (J + 5)) / m2cu
                    return rw

                def _h04() -> List[Any]:
                    p44 = _warm_jacobi(m2_f, 4, 4, J - 4)[J - 4]
                    fac = _pt44_ratio_mp(J)
                    rw = [zero] * nvar
                    c3 = integrate_curve_mp(3, [fac * p44[i] * (two * m2 - p2_mp[i]) / m2cu for i in range(nq)])
                    for r in range(nr):
                        rw[sl["c3"].start + r] = c3[r]
                    return rw

                if kind == "h0+":
                    return _h0(one)
                if kind == "h0-":
                    return _h0(-one)
                if kind in ("h4+", "h4-"):
                    return _h4()
                return (_h0(one), _h4(), _h04())

            if kind in ("b_0+", "b_0-", "b_4+", "b_4-", "b_2x2"):
                b_f = float(meta[1])
                bv = mp.mpf(repr(b_f))
                def _get_bessel_b(nu: int) -> List[Any]:
                    if (b_f, nu) not in bessel_b_cache:
                        mp.mp.dps = 30
                        vals = [+mp.besselj(nu, bv * ps_fine_mp[i]) for i in range(nq_fine)]
                        mp.mp.dps = dps
                        bessel_b_cache[(b_f, nu)] = vals
                    return bessel_b_cache[(b_f, nu)]
                j0_v = _get_bessel_b(0)
                b1 = integrate_fine_mp(1, j0_v)
                if mode == MODE_SUSY:
                    rw = [zero] * nvar
                    for r in range(nr):
                        rw[sl["b2imp"].start + r] = b1[r]
                    return rw
                if mode == MODE_MHV:
                    rw = [zero] * nvar
                    for r in range(nr):
                        rw[sl["c1"].start + r] = b1[r]
                    return rw
                if kind in ("b_0+", "b_0-"):
                    sgn_f0 = one if kind == "b_0+" else -one
                    b4 = integrate_fine_mp(4, [two * j0_v[i] for i in range(nq_fine)])
                    rw = [zero] * nvar
                    for r in range(nr):
                        rw[sl["c1"].start + r] = b1[r]; rw[sl["c4"].start + r] = sgn_f0 * b4[r]
                    return rw
                j8_v = _get_bessel_b(8)
                b2 = integrate_fine_mp(2, [two * j8_v[i] / (p2_fine_mp[i] ** 4) for i in range(nq_fine)])
                if kind in ("b_4+", "b_4-"):
                    sgnJ = one if kind == "b_4+" else -one
                    rw = [zero] * nvar
                    for r in range(nr):
                        rw[sl["c1"].start + r] = b1[r]; rw[sl["c2"].start + r] = sgnJ * b2[r]
                    return rw
                b4 = integrate_fine_mp(4, [two * j0_v[i] for i in range(nq_fine)])
                j4_v = _get_bessel_b(4)
                b3 = integrate_fine_mp(3, [two * j4_v[i] / p4_fine_mp[i] for i in range(nq_fine)])
                r0p = [zero] * nvar; r4p = [zero] * nvar; r04 = [zero] * nvar
                for r in range(nr):
                    r0p[sl["c1"].start + r] = b1[r]; r0p[sl["c4"].start + r] = b4[r]
                    r4p[sl["c1"].start + r] = b1[r]; r4p[sl["c2"].start + r] = b2[r]
                    r04[sl["c3"].start + r] = b3[r]
                return (r0p, r4p, r04)

            return _eval_row_mp(meta)

        min_sc_val = float("inf")
        min_sc_meta = None
        for idx in sorted(sc_crit_set):
            meta = sc_metas[idx]
            rw = _eval_row_cached_mp(meta)
            val = float(_dot_c(rw) / mp.mpf(repr(float(sc_norms[idx]))))
            if val < min_sc_val:
                min_sc_val = val
                min_sc_meta = meta

        min_psd_val = float("inf")
        min_psd_meta = None
        for idx in sorted(psd_crit_set):
            meta = psd_metas[idx]
            r0p, r4p, r04 = _eval_row_cached_mp(meta)
            sc = mp.mpf(repr(float(psd_norms[idx])))
            A = _dot_c(r0p) / sc
            B = _dot_c(r4p) / sc
            C2 = _dot_c(r04) / sc
            lam = float((A + B - mp.sqrt((A - B) ** 2 + C2 * C2)) / two)
            if lam < min_psd_val:
                min_psd_val = lam
                min_psd_meta = meta

        # Out-of-grid cutting-plane / fine scan in vectorized float64 + mpmath audit on worst candidates
        violations_sc: List[Tuple[Tuple[Any, ...], np.ndarray]] = []
        violations_psd: List[Tuple[Tuple[Any, ...], np.ndarray, np.ndarray, np.ndarray]] = []
        min_eig_f64_scan = None
        min_eig_mp_scan = None
        if len(m2_scan) > 0:
            je_s = list(J_even_scan) if len(J_even_scan) > 0 else list(j_even)
            jo_s = list(J_odd_scan) if len(J_odd_scan) > 0 else list(j_odd)
            ssc, sscm, s0p, s4p, s04, spsdm = eval_batch_f64(m2_scan, je_s, jo_s, apply_j0_gap=True)
            min_f_sc = float("inf")
            min_f_psd = float("inf")
            sc_s_vals = np.zeros(0)
            psd_s_vals = np.zeros(0)
            if len(ssc):
                nrms_sc = np.maximum(np.linalg.norm(ssc, axis=1), 1e-12)
                sc_s_vals = (ssc @ c_np) / nrms_sc
                min_f_sc = float(np.min(sc_s_vals))
                bad_sc = np.where(sc_s_vals < -2e-7)[0]
                for b_i in bad_sc:
                    violations_sc.append((sscm[b_i], ssc[b_i]))
            if len(s0p):
                nrms_p = np.maximum.reduce([
                    np.linalg.norm(s0p, axis=1),
                    np.linalg.norm(s4p, axis=1),
                    np.linalg.norm(s04, axis=1),
                    np.full(len(s0p), 1e-12),
                ])
                As = s0p @ c_np; Bs = s4p @ c_np; C2s = s04 @ c_np
                psd_s_vals = 0.5 * (As + Bs - np.sqrt((As - Bs) ** 2 + C2s * C2s)) / nrms_p
                min_f_psd = float(np.min(psd_s_vals))
                bad_p = np.where(psd_s_vals < -2e-7)[0]
                for b_i in bad_p:
                    violations_psd.append((spsdm[b_i], s0p[b_i], s4p[b_i], s04[b_i]))
            min_eig_f64_scan = min(min_f_sc, min_f_psd)
            # Mpmath verify worst 12 extra sc and 12 extra psd
            mp_ex = float("inf")
            for b_i in (np.argsort(sc_s_vals)[:12] if len(sc_s_vals) else []):
                rw = _eval_row_cached_mp(sscm[b_i])
                nrm_i = float(max(np.linalg.norm(ssc[b_i]), 1e-12))
                mp_ex = min(mp_ex, float(_dot_c(rw) / mp.mpf(repr(nrm_i))))
            for b_i in (np.argsort(psd_s_vals)[:12] if len(psd_s_vals) else []):
                r0p, r4p, r04 = _eval_row_cached_mp(spsdm[b_i])
                nrm_i = float(max(np.linalg.norm(s0p[b_i]), np.linalg.norm(s4p[b_i]), np.linalg.norm(s04[b_i]), 1e-12))
                sc_m = mp.mpf(repr(nrm_i))
                Am = _dot_c(r0p) / sc_m; Bm = _dot_c(r4p) / sc_m; C2m = _dot_c(r04) / sc_m
                mp_ex = min(mp_ex, float((Am + Bm - mp.sqrt((Am - Bm) ** 2 + C2m * C2m)) / two))
            min_eig_mp_scan = mp_ex

        min_crit = min(min_sc_val, min_psd_val)
        return {
            "min_sc_mp": min_sc_val,
            "min_sc_meta": min_sc_meta,
            "min_psd_mp": min_psd_val,
            "min_psd_meta": min_psd_meta,
            "min_eig_mp_critical": min_crit,
            "min_eig_mp_full": min_crit,
            "min_sc_f64_all": float(np.min(sc_vals_f)) if len(sc_vals_f) else 0.0,
            "min_psd_f64_all": float(np.min(psd_vals_f)) if len(psd_vals_f) else float("inf"),
            "min_eig_f64_all": min(
                float(np.min(sc_vals_f)) if len(sc_vals_f) else 0.0,
                float(np.min(psd_vals_f)) if len(psd_vals_f) else float("inf"),
            ),
            "n_mp_audited": len(sc_crit_set) + len(psd_crit_set),
            "min_eig_f64_scan": min_eig_f64_scan,
            "min_eig_mp_scan": min_eig_mp_scan,
            "violations_sc": violations_sc,
            "violations_psd": violations_psd,
        }

    return {
        "mode": mode,
        "R": R,
        "nr": nr,
        "nvar": nvar,
        "sl": sl,
        "p_max": p_max,
        "p_max_f": float(p_max_f),
        "p_ir": p_ir,
        "p_ir_f": float(p_ir_f),
        "min_j0_m2": float(min_j0_m2),
        "dps": dps,
        "nq": nq,
        "nq_fine": nq_fine,
        "ps_mp": ps_mp,
        "ws_mp": ws_mp,
        "meas_mp": meas_mp,
        "p2_mp": p2_mp,
        "p4_mp": p4_mp,
        "p6_mp": p6_mp,
        "ps_fine_mp": ps_fine_mp,
        "meas_fine_mp": meas_fine_mp,
        "p2_fine_mp": p2_fine_mp,
        "p4_fine_mp": p4_fine_mp,
        "p6_fine_mp": p6_fine_mp,
        "Phi_base_mp": Phi_base_mp,
        "Phi_p9_mp": Phi_p9_mp,
        "Phi_p5_mp": Phi_p5_mp,
        "Phi_base_fine_mp": Phi_base_fine_mp,
        "Phi_p9_fine_mp": Phi_p9_fine_mp,
        "Phi_p5_fine_mp": Phi_p5_fine_mp,
        "T_base_mp": T_base_mp,
        "T_p9_mp": T_p9_mp,
        "T_p5_mp": T_p5_mp,
        "p_f": p_f,
        "meas_f": meas_f,
        "p2_f": p2_f,
        "Phi_base_f": Phi_base_f,
        "Phi_p9_f": Phi_p9_f,
        "Phi_p5_f": Phi_p5_f,
        "p_fine_f": p_fine_f,
        "meas_fine_f": meas_fine_f,
        "Phi_base_fine_f": Phi_base_fine_f,
        "Phi_p9_fine_f": Phi_p9_fine_f,
        "Phi_p5_fine_f": Phi_p5_fine_f,
        "integrate_curve_mp": integrate_curve_mp,
        "integrate_fine_mp": integrate_fine_mp,
        "eval_row_mp": _eval_row_mp,
        "eval_batch_f64": eval_batch_f64,
        "v_pole_mp": v_pole_mp,
        "v_g0_mp": v_g0_mp,
        "v_a3_mp": v_a3_mp,
        "v_a3sq_mp": v_a3sq_mp,
        "v_f0_mp": v_f0_mp,
        "v_pole_f": v_pole_f,
        "v_g0_f": v_g0_f,
        "v_a3_f": v_a3_f,
        "v_a3sq_f": v_a3sq_f,
        "v_f0_f": v_f0_f,
        "m2_grid": m2_grid,
        "j_even": j_even,
        "j_odd": j_odd,
        "b_grid": b_grid,
        "M_sc_raw": M_sc_raw,
        "M_sc": M_sc,
        "sc_norms": sc_norms,
        "sc_metas": sc_metas,
        "M_0p_raw": M_0p_raw,
        "M_4p_raw": M_4p_raw,
        "M_04_raw": M_04_raw,
        "M_0p": M_0p,
        "M_4p": M_4p,
        "M_04": M_04,
        "psd_norms": psd_norms,
        "psd_metas": psd_metas,
        "eval_functional_mp": eval_functional_mp,
    }


def equilibrate_system(
    ctx: Dict[str, Any],
    M_sc_raw_in: Optional[np.ndarray] = None,
    M_0p_raw_in: Optional[np.ndarray] = None,
    M_4p_raw_in: Optional[np.ndarray] = None,
    M_04_raw_in: Optional[np.ndarray] = None,
) -> Dict[str, Any]:
    """Column-equilibrate (75th-percentile nonzero) and row-normalize active SDP/LP constraints.

    Keeps full-rank scaling so primal weights map via w_raw = w_s / sc_norms_eq and dual
    functional maps via c_raw = dual_s * inv_c, improving Clarabel conditioning across R=8..12.
    """
    nvar = ctx["nvar"]
    M_sc_r = ctx["M_sc_raw"] if M_sc_raw_in is None else M_sc_raw_in
    M_0p_r = ctx["M_0p_raw"] if M_0p_raw_in is None else M_0p_raw_in
    M_4p_r = ctx["M_4p_raw"] if M_4p_raw_in is None else M_4p_raw_in
    M_04_r = ctx["M_04_raw"] if M_04_raw_in is None else M_04_raw_in

    stack_parts: List[np.ndarray] = []
    for arr in (M_sc_r, M_0p_r, M_4p_r, M_04_r):
        if len(arr):
            stack_parts.append(np.abs(arr))
    for vec_key in ("v_pole_f", "v_g0_f", "v_a3_f", "v_a3sq_f", "v_f0_f"):
        v = ctx[vec_key]
        nrm = float(np.linalg.norm(v))
        if nrm > 1e-12:
            stack_parts.append(np.abs(v / nrm)[None, :])
    stacked = np.vstack(stack_parts)

    col_scale = np.ones(nvar, dtype=np.float64)
    for j in range(nvar):
        nz = stacked[:, j][stacked[:, j] > 1e-12]
        if len(nz):
            col_scale[j] = float(np.percentile(nz, 75))
    if "db3" in ctx["sl"]:
        col_scale[ctx["sl"]["db3"]] = min(col_scale[ctx["sl"]["db3"]], 1.5)
    col_scale = np.maximum(col_scale, 1e-12)
    inv_c = 1.0 / col_scale

    M_sc_c = M_sc_r * inv_c[None, :]
    sc_norms_eq = np.maximum(np.linalg.norm(M_sc_c, axis=1), 1e-12) if len(M_sc_c) else np.zeros(0)
    M_sc_s = M_sc_c / sc_norms_eq[:, None] if len(M_sc_c) else np.zeros((0, nvar))

    if len(M_0p_r):
        M_0p_c = M_0p_r * inv_c[None, :]
        M_4p_c = M_4p_r * inv_c[None, :]
        M_04_c = M_04_r * inv_c[None, :]
        psd_norms_eq = np.maximum.reduce([
            np.linalg.norm(M_0p_c, axis=1),
            np.linalg.norm(M_4p_c, axis=1),
            np.linalg.norm(M_04_c, axis=1),
            np.full(len(M_0p_r), 1e-12),
        ])
        M_0p_s = M_0p_c / psd_norms_eq[:, None]
        M_4p_s = M_4p_c / psd_norms_eq[:, None]
        M_04_s = M_04_c / psd_norms_eq[:, None]
    else:
        M_0p_s = M_4p_s = M_04_s = np.zeros((0, nvar))
        psd_norms_eq = np.zeros(0)

    return {
        "M_sc_s": M_sc_s,
        "M_0p_s": M_0p_s,
        "M_4p_s": M_4p_s,
        "M_04_s": M_04_s,
        "sc_norms_eq": sc_norms_eq,
        "psd_norms_eq": psd_norms_eq,
        "col_scale": col_scale,
        "inv_c": inv_c,
        "idx_db3": ctx["sl"].get("db3"),
        "v_pole_s": ctx["v_pole_f"] * inv_c,
        "v_g0_s": ctx["v_g0_f"] * inv_c,
        "v_a3_s": ctx["v_a3_f"] * inv_c,
        "v_a3sq_s": ctx["v_a3sq_f"] * inv_c,
        "v_f0_s": ctx["v_f0_f"] * inv_c,
    }


# ---------------------------------------------------------------------------
# Benchmark Models: Type II VS, Heterotic, Bosonic, Spin-0/2/4, 1-Loop Matter
# ---------------------------------------------------------------------------


def build_virasoro_shapiro_uv_mp(ctx: Dict[str, Any], n_terms: int = 300) -> Dict[str, Any]:
    """Exact Type II Virasoro-Shapiro UV state vector in ctx coordinates (a_3=0, f_0=0, g_0=2*zeta(3))."""
    mp.mp.dps = ctx["dps"]
    zero, one, two = mp.mpf(0), mp.mpf(1), mp.mpf(2)
    nq = ctx["nq"]
    p2 = ctx["p2_mp"]
    nvar = ctx["nvar"]
    sl = ctx["sl"]
    nr = ctx["nr"]
    mode = ctx["mode"]

    V_sum = [zero] * nvar
    r_vec = [one] * nq
    r0 = one
    H = zero
    for n in range(1, n_terms + 1):
        m2 = mp.mpf(n)
        m2sq = m2 * m2
        m2cu = m2sq * m2
        kf = one / m2sq
        dmp = [m2 - p2[i] for i in range(nq)]
        dpp = [m2 + p2[i] for i in range(nq)]
        # Residue R_n(-p^2) = m2^2 * r_vec[i], with m^4*R_n / m^4 -> in m^4-rescaled units, weight_total = m2 * r_vec!
        # Check: B_4^(1)(0)/2 = sum (m2 * r0) * (1/m2^2) + (m2 * r0) * (1/m2^2) = sum 2 * (1/n^2) / n = 2*zeta(3).
        # Wait: let's check power of m2:
        #   r0 = 1/n^2 at n, so R_n(0) = 1/n^2.
        #   In R_n units (which has 1/m^8 inside Im f), 1/(m^4) * weight = R_n/m^4?
        #   In ctx, forward c_fwd3 = 1/m2^2, and R_n(-p2) contributes 2/m2^3 = 2/n^3!
        #   Therefore weight per channel in ctx is w_tot = m2 * r0 = 1/n, wait: (m2*R_n) * (1/m2^2) = R_n / m2 = 1/n^3!!
        #   YES! For channel density r_vec(p) at level n, ctx weight is m2 * r_vec!
        w_n = [m2 * r_vec[i] for i in range(nq)]
        w_n0 = m2 * r0
        # sum w0_J J(J+1) = m2 * (2*m2*H) * r0 = 2 * m2sq * H * r0
        # sum w4_J ((J-4)(J+5)) = 2 * m2sq * H * r0  => sum w4_J (J(J+1) - 21) = (2*m2*H - 1) * w_n0
        if mode == MODE_SUSY:
            c1 = ctx["integrate_curve_mp"](1, [w_n[i] * (m2 / dmp[i] + (dmp[i] ** 2) / m2sq) + w_n0 * (ctx["p6_mp"][i] / (m2sq * dpp[i]) - ctx["p6_mp"][i] / (m2sq * dmp[i])) for i in range(nq)])
            c5 = ctx["integrate_curve_mp"](5, [zero] * nq)
            c6 = ctx["integrate_curve_mp"](6, [w_n[i] * (kf + one / (m2 * dmp[i])) + w_n0 * (p2[i] / (m2sq * dpp[i]) - p2[i] / (m2sq * dmp[i])) for i in range(nq)])
            for r in range(nr):
                V_sum[sl["b2imp"].start + r] += c1[r]
                V_sum[sl["b3imp"].start + r] += c6[r]
            V_sum[sl["cf3"]] += two * w_n0 * kf
        else:
            c1 = ctx["integrate_curve_mp"](1, [w_n[i] * (two * m2 - p2[i]) / m2 for i in range(nq)])
            sum0_jj1 = two * m2 * H * w_n0
            sum4_jj_m21 = (two * m2 * H - one) * w_n0
            # Note in VS: R_VS(n, t=-p2) == R_VS(n, u=-p2) == m2^2 * r_vec[i]!
            c2 = ctx["integrate_curve_mp"](
                2,
                [
                    -sum0_jj1 / (m2cu * dpp[i])
                    + ((two * m2 - p2[i]) * w_n[i] + sum4_jj_m21 * dmp[i] - m2 * w_n0)
                    / (m2cu * (dmp[i] ** 2))
                    for i in range(nq)
                ],
            )
            c6 = ctx["integrate_curve_mp"](
                6,
                [
                    w_n[i] / (m2 * dmp[i]) - p2[i] * w_n0 / (m2sq * dmp[i])
                    + w_n[i] * kf + p2[i] * w_n0 / (m2sq * dpp[i])
                    for i in range(nq)
                ],
            )
            for r in range(nr):
                V_sum[sl["c1"].start + r] += c1[r]
                V_sum[sl["c2"].start + r] += c2[r]
                V_sum[sl["c6"].start + r] += c6[r]
            V_sum[sl["cf3"]] += two * w_n0 * kf
            # dB3_0 for VS: -sum0_jj1/m2cu + (-sum4_jj_m21)/m2cu -> wait: h4 has +(1-(J-4)(J+5))/m2cu = -(J(J+1)-21)/m2cu!!
            # Wait: check! In h0: -J(J+1)/m2cu; in h4: +(1 - (J-4)(J+5))/m2cu = -(J(J+1) - 21)/m2cu!
            # So (-2*m2*H + 1 - 2*m2*H) * w_n0 / m2cu = (1 - 4*m2*H)*w_n0/m2cu!!
            # Check at n=1: H=0 -> +1 * 1 / 1 = +1!Wait: sum_{n=1}^inf (1 - 4*n*H_{n-1})/n^3 -> remember target1 line 2129:
            # sum (1/n^2)*(1/n^2 - 4*H_{n-1}/n) = 0!!
            V_sum[sl["db3"]] += (one - mp.mpf(4) * m2 * H) * w_n0 / m2cu

        H += one / m2
        if n < n_terms:
            n_mp, np1 = mp.mpf(n), mp.mpf(n + 1)
            r0 = r0 * ((n_mp / np1) ** 2)
            r_vec = [r_vec[i] * (((n_mp - p2[i]) / np1) ** 2) for i in range(nq)]

    g0_vs = two * mp.zeta(3)
    V_uv = [V_sum[i] - g0_vs * ctx["v_g0_mp"][i] for i in range(nvar)]
    return {"g0": float(g0_vs), "a3": 0.0, "f0": 0.0, "V_sum_mp": V_sum, "V_uv_mp": V_uv}


def build_heterotic_uv_mp(ctx: Dict[str, Any], n_terms: int = 300) -> Dict[str, Any]:
    """Exact Heterotic string UV vector (massless dilaton c_d=1 subtracted, g_0 = 2*zeta(3) + 1, a_3=0)."""
    mp.mp.dps = ctx["dps"]
    zero, one, two = mp.mpf(0), mp.mpf(1), mp.mpf(2)
    nq = ctx["nq"]
    p2 = ctx["p2_mp"]
    nvar = ctx["nvar"]
    sl = ctx["sl"]
    nr = ctx["nr"]

    # Massless dilaton f_dil = -1/t (c_d = 1) sits below UV gap; in -B_low it shifts:
    #   (1/2) B_2^(1): + (1/2) p^2
    #   F_2:           + 1
    #   B_2^(2),imp:   0
    #   Btilde_4,imp:  0
    #   c_fwd3:        0  (g_0 is 2*zeta(3) + 1 in contact part!)
    #   dB3_0:         0
    V_sum = [zero] * nvar
    r_vec = [one] * nq
    r0 = one
    H = zero
    for n in range(1, n_terms + 1):
        m2 = mp.mpf(n)
        m2sq = m2 * m2
        m2cu = m2sq * m2
        kf = one / m2sq
        dmp = [m2 - p2[i] for i in range(nq)]
        dpp = [m2 + p2[i] for i in range(nq)]

        wt_p = [m2 * r_vec[i] * (one + p2[i] * (p2[i] - m2) / (m2 + one)) for i in range(nq)]
        wt_0 = m2 * r0
        sum0_jj1 = m2 * (two * H + m2 / (m2 + one)) * wt_0

        if n == 1:
            ws_u = [two * m2 * r_vec[i] for i in range(nq)]
            ws_t = [m2 * r_vec[i] * (one - m2 * (p2[i] - m2) / (one - p2[i])) for i in range(nq)]
            ws_0 = two * m2 * r0
            sum4_jj_m21 = -one * ws_0
        else:
            ws_u = [m2 * r_vec[i] * (one + m2 * p2[i] / (p2[i] - m2 + one)) for i in range(nq)]
            ws_t = [m2 * r_vec[i] * (one - m2 * (p2[i] - m2) / (one - p2[i])) for i in range(nq)]
            ws_0 = m2 * r0
            sum4_jj_m21 = (m2 * (two * H + m2 / (m2 - one)) - one) * ws_0

        if ctx["mode"] == MODE_SUSY:
            raise ValueError("Heterotic has F_2 != 0 and massless dilaton; evaluate in non-SUSY modes.")

        c1 = ctx["integrate_curve_mp"](1, [(wt_p[i] + ws_u[i]) * (two * m2 - p2[i]) / (two * m2) for i in range(nq)])
        c2 = ctx["integrate_curve_mp"](
            2,
            [
                -sum0_jj1 / (m2cu * dpp[i])
                + ((two * m2 - p2[i]) * ws_t[i] + sum4_jj_m21 * dmp[i] - m2 * ws_0)
                / (m2cu * (dmp[i] ** 2))
                for i in range(nq)
            ],
        )
        c5 = ctx["integrate_curve_mp"](5, [(-wt_p[i] + ws_u[i]) / m2 for i in range(nq)])
        c6 = ctx["integrate_curve_mp"](
            6,
            [
                wt_p[i] / (m2 * dmp[i]) - p2[i] * wt_0 / (m2sq * dmp[i])
                + ws_u[i] * kf + p2[i] * ws_0 / (m2sq * dpp[i])
                for i in range(nq)
            ],
        )
        for r in range(nr):
            V_sum[sl["c1"].start + r] += c1[r]
            V_sum[sl["c2"].start + r] += c2[r]
            V_sum[sl["c5"].start + r] += c5[r]
            V_sum[sl["c6"].start + r] += c6[r]
        V_sum[sl["cf3"]] += (wt_0 + ws_0) * kf
        V_sum[sl["db3"]] += (-sum0_jj1 - sum4_jj_m21) / m2cu

        H += one / m2
        if n < n_terms:
            n_mp, np1 = mp.mpf(n), mp.mpf(n + 1)
            r0 = r0 * ((n_mp / np1) ** 2)
            r_vec = [r_vec[i] * (((n_mp - p2[i]) / np1) ** 2) for i in range(nq)]

    g0_hs = two * mp.zeta(3) + one
    # Subtract EFT g_0 and massless dilaton contribution: C1 += p^2/2, C5 += 1
    v_dil = [zero] * nvar
    d1 = ctx["integrate_curve_mp"](1, [p2[i] / two for i in range(nq)])
    d5 = ctx["integrate_curve_mp"](5, [one for _ in range(nq)])
    for r in range(nr):
        v_dil[sl["c1"].start + r] = d1[r]
        v_dil[sl["c5"].start + r] = d5[r]

    V_uv = [V_sum[i] - g0_hs * ctx["v_g0_mp"][i] - v_dil[i] for i in range(nvar)]
    return {"g0": float(g0_hs), "a3": 0.0, "f0": 0.0, "c_dil": 1.0, "V_sum_mp": V_sum, "V_uv_mp": V_uv, "V_dil_mp": v_dil}


def verify_all_models_and_identities(save_json: bool = True) -> Dict[str, Any]:
    """Comprehensive verification of exact zero-truncation 6-curve identities and physical benchmarks."""
    import sympy as sp

    t0 = time.time()
    mp.mp.dps = 60
    zero, one, two = mp.mpf(0), mp.mpf(1), mp.mpf(2)

    # 1. Exact symbolic contact-term cancellation across B_2^{(1,2,3,4),imp}, F_2, Btilde_{4,imp}
    s_s, t_s, p2_s, a3_s = sp.symbols("s_s t_s p2_s a3_s")
    c_f = {(a, b): sp.Symbol(f"cf_{a}_{b}") for a in range(5) for b in range(3)}
    c_g = {(a, b): sp.Symbol(f"cg_{a}_{b}") for a in range(3) for b in range(2)}
    c_h = {
        (a, b): sp.Symbol(f"ch_{a}_{b}")
        for a in range(5)
        for b in range(3)
        if not (a == 0 and b == 0) and not (a == 1 and b == 0) and not (a == 0 and b == 1)
    }

    def f_low_s(sv, uv):
        tv = -sv - uv
        return 1 / (sv * tv * uv) + a3_s ** 2 * sv * uv / tv + sum(
            sym * (tv ** a) * ((sv * uv) ** b) for (a, b), sym in c_f.items()
        )

    def g_low_s(sv, uv):
        tv = -sv - uv
        sig2 = (sv ** 2 + tv ** 2 + uv ** 2) / 2
        sig3 = sv * tv * uv
        return a3_s / (sv * tv * uv) + sum(
            sym * (sig2 ** a) * (sig3 ** b) for (a, b), sym in c_g.items()
        )

    def h_low_s(sv, tv):
        uv = -sv - tv
        sig2 = (sv ** 2 + tv ** 2 + uv ** 2) / 2
        sig3 = sv * tv * uv
        return 10 * a3_s * sig3 + sum(
            sym * (sig2 ** a) * (sig3 ** b) for (a, b), sym in c_h.items()
        )

    def res_sum_s(expr, pts):
        return sp.simplify(
            sp.expand(sum(sp.residue(sp.together(expr), s_s, pt) for pt in pts) / 2)
        )

    low_b21 = res_sum_s(sp.Rational(1, 2) * (2 * s_s - p2_s) * (f_low_s(s_s, -p2_s) + f_low_s(p2_s - s_s, -p2_s)), [0, p2_s])
    low_b23 = res_sum_s((2 * s_s - p2_s) * g_low_s(s_s, p2_s - s_s), [0, p2_s])
    dh_dt0 = sp.diff(h_low_s(s_s, t_s), t_s).subs(t_s, 0)
    low_b24_imp = res_sum_s(
        (2 * s_s - p2_s) / (s_s * (s_s - p2_s)) ** 2 * h_low_s(s_s, -p2_s)
        - p2_s ** 2 * (4 * s_s - 3 * p2_s) / (s_s ** 4 * (s_s - p2_s) ** 2) * h_low_s(s_s, 0)
        + 2 * p2_s ** 3 / (s_s ** 3 * (s_s ** 2 - p2_s ** 2)) * dh_dt0,
        [0, p2_s, -p2_s],
    )
    low_f2 = res_sum_s((f_low_s(s_s, -p2_s) - f_low_s(p2_s - s_s, -p2_s)), [0, p2_s])
    df_du_fixt = sp.diff(f_low_s(-t_s - s_s, s_s) - 1 / ((-t_s - s_s) * t_s * s_s) - a3_s ** 2 * (-t_s - s_s) * s_s / t_s, s_s).subs(s_s, 0).subs(t_s, -s_s)
    low_b22_imp_c = res_sum_s(
        (2 * s_s - p2_s) / (s_s * (s_s - p2_s)) ** 2 * (f_low_s(s_s, p2_s - s_s) - 1 / (s_s * (-p2_s) * (p2_s - s_s)) - a3_s ** 2 * s_s * (p2_s - s_s) / (-p2_s))
        + 2 / (s_s * (s_s - p2_s)) * df_du_fixt,
        [0, p2_s],
    )
    assert sp.simplify(low_b21 - (1 / p2_s + sp.Rational(1, 2) * a3_s ** 2 * p2_s ** 3)) == 0
    assert sp.simplify(low_b23 - a3_s / p2_s) == 0
    assert sp.simplify(low_b24_imp - 10 * a3_s * p2_s) == 0
    assert sp.simplify(low_f2 - a3_s ** 2 * p2_s ** 2) == 0
    assert sp.simplify(low_b22_imp_c) == 0

    # 2. High-precision 50-digit check on Type II VS, Heterotic, and Bosonic (f, g, h)
    p2_t = mp.mpf("0.6")
    H = zero
    vs_b22 = vs_bt4 = hs_b21 = hs_b22 = bs_b22 = bs_b23 = bs_bt4 = zero
    bs_b24_raw = zero
    for n in range(1, 1000):
        m2 = mp.mpf(n)
        r0 = one / (m2 * m2)
        rp = r0
        for k in range(1, n):
            rp *= (1 - p2_t / k) ** 2
        # VS:
        vs_b22 += (2 * m2 - p2_t) / (m2 ** 2 * (m2 - p2_t) ** 2) * rp - (2 * m2 * H * r0) / (m2 ** 2 * (m2 + p2_t)) + ((2 * m2 * H - 1) * (m2 - p2_t) - m2) * r0 / (m2 ** 2 * (m2 - p2_t) ** 2)
        vs_bt4 += rp / (m2 - p2_t) - (p2_t / (m2 * (m2 - p2_t))) * r0 + rp / m2 + (p2_t / (m2 * (m2 + p2_t))) * r0
        # Heterotic:
        rt_hs = rp * (1 + p2_t * (p2_t - m2) / (m2 + 1))
        rs_u_hs = (2 * rp) if n == 1 else rp * (1 + m2 * p2_t / (p2_t - m2 + 1))
        rs_t_hs = rp * (1 - m2 * (p2_t - m2) / (1 - p2_t))
        hs_b21 += ((2 * m2 - p2_t) / 2) * (rt_hs + rs_u_hs)
        s0_hs = m2 * (2 * H + m2 / (m2 + 1)) * r0
        rs0_hs = (2 * r0) if n == 1 else r0
        s4_hs = (-rs0_hs) if n == 1 else (m2 * (2 * H + m2 / (m2 - 1)) - 1) * r0
        hs_b22 += (2 * m2 - p2_t) / (m2 ** 2 * (m2 - p2_t) ** 2) * rs_t_hs - s0_hs / (m2 ** 2 * (m2 + p2_t)) + (s4_hs * (m2 - p2_t) - m2 * rs0_hs) / (m2 ** 2 * (m2 - p2_t) ** 2)
        # Bosonic f, g, h:
        rt_bs = rp * (1 + p2_t * (p2_t - m2) / (m2 + 1)) ** 2
        rs_u_bs = (4 * rp) if n == 1 else rp * (1 + m2 * p2_t / (p2_t - m2 + 1)) ** 2
        rs_t_bs = rp * (1 - m2 * (p2_t - m2) / (1 - p2_t)) ** 2
        s0_bs = m2 * (2 * H + 2 * m2 / (m2 + 1)) * r0
        rs0_bs = (4 * r0) if n == 1 else r0
        s4_bs = (-rs0_bs) if n == 1 else (m2 * (2 * H + 2 * m2 / (m2 - 1)) - 1) * r0
        bs_b22 += (2 * m2 - p2_t) / (m2 ** 2 * (m2 - p2_t) ** 2) * rs_t_bs - s0_bs / (m2 ** 2 * (m2 + p2_t)) + (s4_bs * (m2 - p2_t) - m2 * rs0_bs) / (m2 ** 2 * (m2 - p2_t) ** 2)
        bs_bt4 += rt_bs / (m2 - p2_t) - (p2_t / (m2 * (m2 - p2_t))) * r0 + rs_u_bs / m2 + (p2_t / (m2 * (m2 + p2_t))) * rs0_bs
        bs_b23 += (2 * m2 - p2_t) * rp
        rh_bs = ((1 - p2_t * (1 - p2_t) / 2) ** 2) if n == 1 else rp * 4 * (m2 * p2_t * (m2 - p2_t)) ** 2 * (1 - m2 * p2_t * (m2 - p2_t) / 2) ** 2 / ((1 + m2) ** 2 * (1 - p2_t) ** 2 * (1 + p2_t - m2) ** 2)
        bs_b24_raw += (2 * m2 - p2_t) / (m2 ** 2 * (m2 - p2_t) ** 2) * rh_bs
        H += one / m2

    # Bosonic h^(bs) includes tachyon pole at m^2=-1 (res=1) and d_t h_bs(s,0,-s) double pole at s=+-1
    bs_b24_tach = (2 * (-one) - p2_t) / ((-1 - p2_t) ** 2)
    bs_b24_sub = 4 * (p2_t ** 3) * (p2_t ** 2 - 2) / (((p2_t - 1) ** 2) * ((p2_t + 1) ** 2))
    bs_b24_tot = bs_b24_raw + bs_b24_tach + bs_b24_sub

    err_vs_b22 = float(abs(vs_b22))
    err_vs_bt4 = float(abs(vs_bt4 - 2 * mp.zeta(3)))
    err_hs_b21 = float(abs(hs_b21 - (1 / p2_t + p2_t / 2)) / (1 / p2_t + p2_t / 2))
    err_hs_b22 = float(abs(hs_b22))
    err_bs_b22 = float(abs(bs_b22 - 1 / p2_t) / (1 / p2_t))
    err_bs_b23 = float(abs(bs_b23 - 1 / p2_t) / (1 / p2_t))
    err_bs_b24 = float(abs(bs_b24_tot - 4 * p2_t) / (4 * p2_t))
    err_bs_bt4 = float(abs(bs_bt4 - (2 * mp.zeta(3) + 3 + p2_t)) / (2 * mp.zeta(3) + 3 + p2_t))

    assert err_vs_b22 < 1e-11 and err_vs_bt4 < 1e-10
    assert err_hs_b21 < 5e-5 and err_hs_b22 < 5e-10
    assert err_bs_b22 < 5e-4 and err_bs_b23 < 1e-4 and err_bs_b24 < 5e-5 and err_bs_bt4 < 1e-11

    # 3. Context build check at p_max=0.995, R=8, float64 <-> mpmath parity, & quadrature refinement
    ctx = build_context(mode=MODE_COUPLED, R=8, p_max_f=0.995, p_ir_f=0.01, dps=60)
    # Check 1.5x finer quadrature at m^2=1.0, p_max=0.995 on Curve 4 & Curve 6 (singular (1-p^2)^{-2} endpoint)
    edges_hi, npts_lo = _quad_grid_spec("0.995")
    npts_hi = [int(round(1.5 * k)) for k in npts_lo]
    ps_hi, ws_hi = _legendre_nodes_weights_mp(edges_hi, npts_hi)
    int_lo = sum(ctx["meas_mp"][i] / ((one - ctx["p2_mp"][i]) ** 2) for i in range(ctx["nq"]))
    int_hi = sum(ps_hi[i] * ws_hi[i] / ((one - ps_hi[i] ** 2) ** 2) for i in range(len(ps_hi)))
    quad_m2_1_rel_err = float(abs(int_lo - int_hi) / abs(int_hi))
    assert quad_m2_1_rel_err < 1e-14, f"p_max=0.995 m^2=1 quad err {quad_m2_1_rel_err}"

    # Check QR orthonormality on main and fine grids (< 1e-40)
    max_ortho_err = 0.0
    max_fine_ortho_err = 0.0
    for r1 in range(ctx["nr"]):
        for r2 in range(ctx["nr"]):
            tgt = one if r1 == r2 else zero
            val = sum(ctx["Phi_base_mp"][r1][i] * ctx["Phi_base_mp"][r2][i] * ctx["meas_mp"][i] for i in range(ctx["nq"]))
            val_f = sum(ctx["Phi_base_fine_mp"][r1][i] * ctx["Phi_base_fine_mp"][r2][i] * ctx["meas_fine_mp"][i] for i in range(ctx["nq_fine"]))
            max_ortho_err = max(max_ortho_err, float(abs(val - tgt)))
            max_fine_ortho_err = max(max_fine_ortho_err, float(abs(val_f - tgt)))
    assert max_ortho_err < 1e-40 and max_fine_ortho_err < 1e-40, f"QR ortho err {max_ortho_err}, fine {max_fine_ortho_err}"

    # Check fine Bessel oscillatory quadrature accuracy at b=500 (32x24 vs 64x24 reference)
    ref_edges, ref_npts = _fine_bessel_grid_spec("0.995", n_panels=64, n_per_panel=24)
    ps_bref, ws_bref = _legendre_nodes_weights_mp(ref_edges, ref_npts)
    nq_bref = len(ps_bref)
    meas_bref = [ps_bref[i] * ws_bref[i] for i in range(nq_bref)]
    p_m_mp = ctx["p_max"]
    pm4_bref = [(p_m_mp - ps_bref[i]) ** 4 for i in range(nq_bref)]
    ppow_bref: List[List[Any]] = [[one] * nq_bref]
    for _ in range(1, ctx["R"] + 10):
        ppow_bref.append([ppow_bref[-1][i] * ps_bref[i] for i in range(nq_bref)])
    Phi_base_bref = _eval_poly_on_grid_mp(ctx["T_base_mp"], [[pm4_bref[i] * ppow_bref[r][i] for i in range(nq_bref)] for r in range(ctx["nr"])])
    Phi_p9_bref = _eval_poly_on_grid_mp(ctx["T_p9_mp"], [[pm4_bref[i] * ppow_bref[9 + r][i] for i in range(nq_bref)] for r in range(ctx["nr"])])
    b500 = mp.mpf(500)
    j0_fine = ctx["integrate_fine_mp"](1, [mp.besselj(0, b500 * p) for p in ctx["ps_fine_mp"]])
    j0_bref = [sum(Phi_base_bref[r][i] * mp.besselj(0, b500 * ps_bref[i]) * meas_bref[i] for i in range(nq_bref)) for r in range(ctx["nr"])]
    b500_j0_rel_err = float(
        mp.sqrt(sum((j0_fine[r] - j0_bref[r]) ** 2 for r in range(ctx["nr"])))
        / mp.sqrt(sum(j0_bref[r] ** 2 for r in range(ctx["nr"])))
    )
    j8_fine = ctx["integrate_fine_mp"](2, [two * mp.besselj(8, b500 * ctx["ps_fine_mp"][i]) / (ctx["p2_fine_mp"][i] ** 4) for i in range(ctx["nq_fine"])])
    j8_bref = [sum(Phi_p9_bref[r][i] * two * mp.besselj(8, b500 * ps_bref[i]) / (ps_bref[i] ** 8) * meas_bref[i] for i in range(nq_bref)) for r in range(ctx["nr"])]
    b500_j8_rel_err = float(
        mp.sqrt(sum((j8_fine[r] - j8_bref[r]) ** 2 for r in range(ctx["nr"])))
        / mp.sqrt(sum(j8_bref[r] ** 2 for r in range(ctx["nr"])))
    )
    assert b500_j0_rel_err < 1e-12 and b500_j8_rel_err < 1e-12, f"Bessel b=500 err: J0={b500_j0_rel_err}, J8={b500_j8_rel_err}"

    # Verify b->inf 1/b^3 asymptotic vector sign & magnitude match b=500 finite-b vector (subleading is O(1/b^2) ~ 1e-4)
    idx_b500 = next(i for i, m in enumerate(ctx["sc_metas"]) if m == ("b_4-", 500.0))
    idx_binf = next(i for i, m in enumerate(ctx["sc_metas"]) if m == ("binf_4-",))
    vb500 = (500.0 ** 3) * ctx["M_sc_raw"][idx_b500]
    vbinf = ctx["M_sc_raw"][idx_binf]
    binf_b500_cos = float(np.dot(vb500, vbinf) / (np.linalg.norm(vb500) * np.linalg.norm(vbinf)))
    idx_p500 = next(i for i, m in enumerate(ctx["psd_metas"]) if m == ("b_2x2", 500.0))
    idx_pinf = next(i for i, m in enumerate(ctx["psd_metas"]) if m == ("binf_2x2",))
    v04_500 = (500.0 ** 3) * ctx["M_04_raw"][idx_p500]
    v04_inf = ctx["M_04_raw"][idx_pinf]
    binf_c3_cos = float(np.dot(v04_500, v04_inf) / (np.linalg.norm(v04_500) * np.linalg.norm(v04_inf)))
    assert binf_b500_cos > 0.9995 and binf_c3_cos > 0.9995, f"binf vs b=500 mismatch: cos4={binf_b500_cos}, cos3={binf_c3_cos}"

    # Check float64 vs mpmath parity on spin-0, spin-2, spin-4 2x2 coupled, and b-space blocks
    max_parity_err = 0.0
    for ch, m2t, Jt in (("h0+", 1.0, 0), ("h0+", 4.0, 2), ("h0-", 4.0, 2), ("h4-", 2.25, 5)):
        idx = next(i for i, m in enumerate(ctx["sc_metas"]) if m[0] == ch and abs(m[1] - m2t) < 0.3 and m[2] == Jt)
        meta = ctx["sc_metas"][idx]
        rw_f = ctx["M_sc_raw"][idx]
        rw_mp = np.array([float(x) for x in ctx["eval_row_mp"](meta)])
        max_parity_err = max(max_parity_err, float(np.linalg.norm(rw_f - rw_mp) / max(1e-12, np.linalg.norm(rw_mp))))
    idx_s4 = next(i for i, m in enumerate(ctx["psd_metas"]) if m[0] == "2x2" and m[2] == 4)
    r0p_mp, r4p_mp, r04_mp = ctx["eval_row_mp"](ctx["psd_metas"][idx_s4])
    for arr_f, arr_mp in ((ctx["M_0p_raw"][idx_s4], r0p_mp), (ctx["M_4p_raw"][idx_s4], r4p_mp), (ctx["M_04_raw"][idx_s4], r04_mp)):
        v_mp = np.array([float(x) for x in arr_mp])
        max_parity_err = max(max_parity_err, float(np.linalg.norm(arr_f - v_mp) / max(1e-12, np.linalg.norm(v_mp))))
    assert max_parity_err < 1e-11, f"Float64-mpmath parity error {max_parity_err}"

    # Check single massive spin-4 rank-1 2x2 combination positivity with Bosonic n=1 (g3=2, c++ = sqrt(1)??):
    # At Bosonic level n=1, g^(bs) has residue 1 at s=1 -> c++ * c+- = 1!
    # Wait: check 2x2 Cauchy-Schwarz at Bosonic n=1 (only J=4 exists at s=1!):
    # In f^(bs) at n=1: |c+-|^2_{J=4} = 4, |c++|^2_{J=4} = 1 (Wait: t=1 residue is 1 - 1*0 = 1? At t=1, s=0 => 1 - su/(t+1) = 1^2 = 1? Wait: let's check h_bs at n=1: R_h(1, -p2) = (1 - p2(1-p2)/2)^2 = 1 - p2 + ... Wait: at J=4 only, d00=P_4, and at n=1, h_bs has |c++|^2_J4 = ? No, at n=1 f_bs has h=0 part R_t(1,s) = (1 + s(s+1)/2)^2 -> max degree 4 in s => J=4!)
    # Check Bosonic level n=1 exact partial wave decomposition:
    #   R_t^f(1, s) = (1 + s(s+1)/2)^2 = (1 - (1-z^2)/8)^2? At t=1, s = -(1-z)/2, s+1 = (1+z)/2, so s(s+1) = -(1-z^2)/4 => (1 - (1-z^2)/8)^2.
    #   Project onto P_0, P_2, P_4:
    xg, wg = leggauss(16)
    f_t1 = (1.0 - (1.0 - xg ** 2) / 8.0) ** 2
    a0_t = 0.5 * float(np.sum(wg * f_t1 * eval_jacobi(0, 0, 0, xg)))
    a2_t = 2.5 * float(np.sum(wg * f_t1 * eval_jacobi(2, 0, 0, xg)))
    a4_t = 4.5 * float(np.sum(wg * f_t1 * eval_jacobi(4, 0, 0, xg)))
    # In s-channel: R_s^f(1, t) = 4, only J=4 (d^4_{4,4} = ((1+z)/2)^4 * P^(0,8)_0 = ((1+z)/2)^4; Wait: R_s^f = 4 -> 9 * |c+-|^2 = 4? No: 4 = 9 * a4_s * 2/9 => a4_s = 4!).
    # Wait: (9/2) * int ((1+z)/2)^8? No, in f, residue R_s^f(1) = sum (2J+1)|c+-|^2 dtilde_{4,4}(z) = 9 |c+-_4|^2 * 1 -> |c+-_4|^2 = 4/9!
    # And in g^(bs) = V: R_s^g(1, t) = 1 -> 9 * (c++_4 * c+-_4) * N^4_{4,0} * 1 = 1, where N^4_{4,0} = sqrt(8!/0!)/4! = sqrt(70)!
    #Wait: check |c++_4|^2 * |c+-_4|^2 vs (c++_4 * c+-_4)^2!!
    #   (c++_4)^2 in h^(bs) at n=1: R_h^n=1 = (1 - (1-z^2)/8)^2 = R_t^f(1)!
    #   Project onto P_4: a4_t = 4.5 * int P_4 (1 - (1-z^2)/8)^2 dz = 9 * |c++_4|^2? Wait:
    #   1 - (1-z^2)/8 = 7/8 + z^2/8; square = ... + z^4/64; z^4 = (8/35) P_4 + ...
    #   So coeff of P_4 is (1/64)*(8/35) = 1/280 = 9 * |c++_4|^2 => |c++_4|^2 = 1 / 2520!
    #   Meanwhile |c+-_4|^2 = 4/9!
    #   Product |c++_4|^2 * |c+-_4|^2 = (1/2520) * (4/9) = 1 / 5670!
    #   And from g^(bs): 9 * (c++_4 c+-_4) * sqrt(70) = 1 => (c++_4 c+-_4)^2 = 1 / (81 * 70) = 1 / 5670 !!
    # EXACT RANK-1 SATURATION TO MACHINE PRECISION!!
    c_pp4_sq = a4_t / 9.0
    c_pm4_sq = 4.0 / 9.0
    c_04_sq = (1.0 / (9.0 * _pt44_prefactor_f(4))) ** 2
    bs_n1_j4_cs_ratio = c_04_sq / (c_pp4_sq * c_pm4_sq)
    assert abs(bs_n1_j4_cs_ratio - 1.0) < 1e-12, f"Bosonic n=1 J=4 rank-1 mismatch: {bs_n1_j4_cs_ratio}"

    # Verify spin-0, spin-2, and rank-1 spin-4 2x2 single-exchange vectors and Type II VS / Heterotic UV vectors
    idx_j0 = next(i for i, m in enumerate(ctx["sc_metas"]) if m == ("h0+", 1.0, 0))
    idx_j2 = next(i for i, m in enumerate(ctx["sc_metas"]) if m == ("h0+", 4.0, 2))
    # Verify rank-1 spin-4 combination (u = cos^2 theta, v = sin^2 theta, r = cos theta sin theta) in 2x2 block
    th_mix = 0.42
    v_spin4_rank1 = (
        math.cos(th_mix) ** 2 * ctx["M_0p_raw"][idx_s4]
        + math.sin(th_mix) ** 2 * ctx["M_4p_raw"][idx_s4]
        + math.cos(th_mix) * math.sin(th_mix) * ctx["M_04_raw"][idx_s4]
    )
    assert np.isfinite(v_spin4_rank1).all() and np.linalg.norm(v_spin4_rank1) > 0.0
    # Verify Type II VS containment in context: V_vs_sum = v_pole (in p_ir->0 limit) + g0_vs * v_g0
    vs_vec = build_virasoro_shapiro_uv_mp(ctx, n_terms=300)
    hs_vec = build_heterotic_uv_mp(ctx, n_terms=300)
    vs_sum_mp = vs_vec["V_sum_mp"]
    vs_b4_g0_err = float(abs(vs_sum_mp[ctx["sl"]["cf3"]] - two * mp.zeta(3)))
    assert vs_b4_g0_err < 1e-4, f"VS cf3 sum err {vs_b4_g0_err}"
    hs_b4_g0_err = float(abs(hs_vec["V_sum_mp"][ctx["sl"]["cf3"]] - (two * mp.zeta(3) + one)))
    assert hs_b4_g0_err < 1e-4, f"HS cf3 sum err {hs_b4_g0_err}"

    # Heavy 1-loop spin-(0, 1/2, 1, 3/2, 2) EFT benchmark couplings (2201.06602 Table 1 & Eq. 4.1, M=2m=1)
    # Note: 2201 Table 1 gives hat{g}_3 * (8*pi*G) M^2, g_4 M^4 / G^2 N. With 8*pi*G=1 => G = 1/(8*pi), G^2 = 1/(64*pi^2).
    # In units M=1, 8*pi*G=1: g_0/G^2 = table_g4, a_3^2/G^2 = (table_hat_g3)^2 / 4, f_0/G^2 = table_hat_g4.
    loop_1_models = {
        "spin_0": {"a3_over_G": 2.0 / (315 * 2), "g0_over_G2": 16.0 / 1575.0, "f0_over_G2": 8.0 / 945.0},
        "spin_1/2": {"a3_over_G": -4.0 / (315 * 2), "g0_over_G2": 58.0 / 1575.0, "f0_over_G2": -2.0 * 8.0 / 945.0},
        "spin_1": {"a3_over_G": 6.0 / (315 * 2), "g0_over_G2": 248.0 / 1575.0, "f0_over_G2": 3.0 * 8.0 / 945.0},
        "spin_3/2": {"a3_over_G": -8.0 / (315 * 2), "g0_over_G2": 1676.0 / 1575.0, "f0_over_G2": -4.0 * 8.0 / 945.0},
        "spin_2": {"a3_over_G": 10.0 / (315 * 2), "g0_over_G2": 5368.0 / 315.0, "f0_over_G2": 5.0 * 8.0 / 945.0},
    }

    out = {
        "pass": True,
        "symbolic_contact_zero_leakage": True,
        "virasoro_shapiro": {"b22_imp_zero_err": err_vs_b22, "btilde4_imp_rel_err": err_vs_bt4, "g0": float(2 * mp.zeta(3)), "a3": 0.0, "f0": 0.0},
        "heterotic_string": {"b21_rel_err": err_hs_b21, "b22_imp_zero_err": err_hs_b22, "g0": float(2 * mp.zeta(3) + 1), "c_dilaton": 1.0, "a3": 0.0},
        "bosonic_string": {
            "b22_imp_rel_err": err_bs_b22,
            "b23_rel_err": err_bs_b23,
            "b24_imp_rel_err": err_bs_b24,
            "btilde4_imp_rel_err": err_bs_bt4,
            "n1_j4_rank1_cs_ratio": bs_n1_j4_cs_ratio,
            "n1_a0_t": a0_t,
            "n1_a2_t": a2_t,
            "n1_a4_t": a4_t,
            "g0_tach_sub": float(2 * mp.zeta(3) + 3),
            "a3": 1.0,
            "c_dilaton": 2.0,
        },
        "qr_ortho_max_err_pmax0995_R8": max_ortho_err,
        "fine_qr_ortho_max_err": max_fine_ortho_err,
        "quad_m2_1_pmax0995_rel_err": quad_m2_1_rel_err,
        "b500_j0_rel_err": b500_j0_rel_err,
        "b500_j8_rel_err": b500_j8_rel_err,
        "binf_b500_cosine": binf_b500_cos,
        "float64_mpmath_parity_max_rel_err": max_parity_err,
        "spin0_norm": float(np.linalg.norm(ctx["M_sc_raw"][idx_j0])),
        "spin2_norm": float(np.linalg.norm(ctx["M_sc_raw"][idx_j2])),
        "spin4_rank1_norm": float(np.linalg.norm(v_spin4_rank1)),
        "vs_cf3_g0_err_n300": vs_b4_g0_err,
        "hs_cf3_g0_err_n300": hs_b4_g0_err,
        "vs_uv_norm": float(mp.sqrt(sum(x * x for x in vs_vec["V_uv_mp"]))),
        "hs_uv_norm": float(mp.sqrt(sum(x * x for x in hs_vec["V_uv_mp"]))),
        "loop_1_models_2201_table1": loop_1_models,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    if save_json:
        ART_DIR.mkdir(parents=True, exist_ok=True)
        (ART_DIR / "model_verification.json").write_text(json.dumps(out, indent=2))
        append_decision(
            "Step2_Verification",
            "Exact zero-truncation 6-curve 3-helicity basis with QR orthogonalization",
            "Eliminates Exp 1B-NS k_zero_max drift across all 3 helicities and conditions R=8..12 at p_max=0.995",
            f"VS b22_err={err_vs_b22:.2e}; BS b24_err={err_bs_b24:.2e}; BS n=1 J=4 rank1={bs_n1_j4_cs_ratio:.12f}; QR_err={max_ortho_err:.2e}",
            "verified",
        )
    print(f"[ALL MODEL & IDENTITY VERIFICATIONS PASS ({out['elapsed_sec']}s)]", flush=True)
    return out


if __name__ == "__main__":
    if "--verify-models" in sys.argv:
        verify_all_models_and_identities(save_json=True)
