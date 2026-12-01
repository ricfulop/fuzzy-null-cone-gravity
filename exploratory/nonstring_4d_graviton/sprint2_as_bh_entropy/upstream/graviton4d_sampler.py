#!/usr/bin/env python3
"""Core 4D spinning graviton crossing-symmetric sampling LP & coupled SOCP solver.

Combines:
  - Pasiecznik (arXiv:2506.09884) 4D MHV crossing-symmetric dispersion relations
    M^(1), M^(2), M^(3) plus coupled helicity amplitudes g(s, u) and h(s, u).
  - Peng, Rodina, Tokareva, Xu (arXiv:2604.15235) finite-resolution Chebyshev
    a-sampling on a in (-1/3, 0) with exact partial-wave unitarity caps
    0 <= rho_J^{++}(s), rho_J^{+-}(s) <= 2 (and coupled 2x2 PSD parity-even blocks).
"""

from __future__ import annotations

import math
import time
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy import sparse
from scipy.optimize import linprog
from scipy.special import eval_jacobi, eval_legendre


@dataclass
class SamplingConfig:
    """Configuration for 4D spinning graviton fixed-a primal bootstrap."""

    Jmax: int
    Na_low: int
    Na_mid: int
    Nmu: int = 200
    Na_high: int = 0
    Na_coupled: Optional[int] = None
    min_j0_m2: float = 1.0
    rules: Tuple[str, ...] = ("B1_2", "B3_2", "B2_3", "B3_4", "B1_4")
    mode: str = "mhv_lp"  # "mhv_lp" or "coupled_socp"
    nonproj: bool = True
    weight_mode: str = "riemann"  # "riemann" (Peng Eq 3.7) or "trapezoidal"


def chebyshev_a_grid(N: int) -> np.ndarray:
    """Chebyshev nodes on a in (-1/3, 0), avoiding singular endpoint a = 0."""
    if N <= 0:
        return np.array([], dtype=np.float64)
    idx = np.arange(1, N + 1, dtype=np.float64)
    return -1.0 / 6.0 + (1.0 / 6.0) * np.cos((2.0 * idx - 1.0) * math.pi / (2.0 * N))


def wigner_d44_pos_neg(J: int, xs: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Return (d^J_{4,4}(+x), d^J_{4,4}(-x)) matching 2201.06602 Eq. (A.1)-(A.5)."""
    p_pos = ((0.5 * (1.0 + xs)) ** 4) * eval_jacobi(J - 4, 0, 8, xs)
    p_neg = ((-1.0) ** J) * ((0.5 * (1.0 - xs)) ** 4) * eval_jacobi(J - 4, 8, 0, xs)
    return p_pos, p_neg


def wigner_d40_pos(J: int, xs: np.ndarray) -> np.ndarray:
    """Return d^J_{4,0}(+x) matching 2506.09884 Eq. (5.14)-(5.16)."""
    c40 = math.sqrt(((J + 4) * (J + 3) * (J + 2) * (J + 1)) / (J * (J - 1) * (J - 2) * (J - 3)))
    return (((1.0 - xs * xs) / 4.0) ** 2) * c40 * eval_jacobi(J - 4, 4, 4, xs)


def _m3_linear_coeffs(s: np.ndarray, t: np.ndarray, u: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Linear coefficients (c3_tu, c3_st, c3_su) of (fbar_tu, fbar_st, fbar_su) in M^(3)."""
    c3_st = (1.0 / (t - u) - 1.0 / (s - u)) / (s - t) - 1.0 / ((u - s) * (t - u)) + 1.0 / ((u - t) * (u - s))
    c3_tu = 1.0 / ((s - u) * (s - t)) + (1.0 / (u - s) - 1.0 / (t - s)) / (t - u) - 1.0 / ((s - t) * (u - s))
    c3_su = -1.0 / ((t - u) * (s - t)) + 1.0 / ((t - s) * (t - u)) + (1.0 / (s - t) - 1.0 / (u - t)) / (u - s)
    return c3_tu, c3_st, c3_su


def _quadrature_mus_and_weights(Nmu: int, weight_mode: str) -> Tuple[np.ndarray, np.ndarray]:
    """Return (mus, dmu_over_pi_times_pi) where dmu = mu^2 / Nmu * quad_weight."""
    zs = np.arange(1, Nmu + 1, dtype=np.float64)
    mus = Nmu / zs
    q_w = np.ones(Nmu, dtype=np.float64)
    if weight_mode == "trapezoidal":
        q_w[0] = 0.5
        q_w[-1] = 0.5
    elif weight_mode != "riemann":
        raise ValueError(f"Unknown weight_mode: {weight_mode}")
    dmu = (mus * mus / float(Nmu)) * q_w
    return mus, dmu


@dataclass
class AssembledSystem:
    """Assembled equality constraints and index maps for 4D spinning bootstrap."""

    cfg: SamplingConfig
    mus: np.ndarray
    dmu: np.ndarray
    eft_names: List[str]
    n_eft: int
    n_var: int
    A_eq_scaled: np.ndarray
    A_eq_raw: np.ndarray
    row_scales: np.ndarray
    rule_labels: List[str]
    j_pp: List[int]
    j_pm: List[int]
    # Variable slice metadata for fast spectral extraction
    pp_pairs: List[Tuple[int, int]] = field(default_factory=list)
    pm_pairs: List[Tuple[int, int]] = field(default_factory=list)
    # Coupled SOCP metadata (only populated in coupled_socp mode)
    socp_meta: Dict[str, Any] = field(default_factory=dict)


def build_4d_system(cfg: SamplingConfig) -> AssembledSystem:
    """Build exact equality matrix A_eq (for A_eq @ x == 0) in mhv_lp or coupled_socp mode."""
    mus, dmu = _quadrature_mus_and_weights(cfg.Nmu, cfg.weight_mode)
    j_pp = list(range(0, cfg.Jmax + 1, 2))
    j_pm = list(range(4, cfg.Jmax + 1))

    has_b25 = "B2_5" in cfg.rules
    has_b54 = "B5_4" in cfg.rules
    if cfg.mode == "mhv_lp":
        eft_names = ["k2", "g4", "g5", "q3", "dg6"]
        if has_b25:
            eft_names.extend(["dg6_2", "dg7"])
    elif cfg.mode == "coupled_socp":
        eft_names = ["k2", "g4", "g5", "q3", "dg6", "c3"]
        if has_b25:
            eft_names.extend(["dg6_2", "dg7"])
        if has_b54:
            eft_names.extend(["g4hat", "g5hat", "g6phat"])
    else:
        raise ValueError(f"Unknown mode: {cfg.mode}")
    n_eft = len(eft_names)
    eft_idx = {name: i for i, name in enumerate(eft_names)}

    # Active (J, iz) pairs respecting min_j0_m2 scalar gap
    pp_pairs: List[Tuple[int, int]] = []
    for J in j_pp:
        for iz in range(cfg.Nmu):
            if J == 0 and mus[iz] < cfg.min_j0_m2 - 1e-12:
                continue
            pp_pairs.append((J, iz))
    pm_pairs: List[Tuple[int, int]] = [(J, iz) for J in j_pm for iz in range(cfg.Nmu)]

    pp_J = np.array([p[0] for p in pp_pairs], dtype=int)
    pp_iz = np.array([p[1] for p in pp_pairs], dtype=int)
    pm_J = np.array([p[0] for p in pm_pairs], dtype=int)
    pm_iz = np.array([p[1] for p in pm_pairs], dtype=int)
    pp_by_J = {J: np.where(pp_J == J)[0] for J in j_pp}
    pm_by_J = {J: np.where(pm_J == J)[0] for J in j_pm}

    socp_meta: Dict[str, Any] = {}
    if cfg.mode == "mhv_lp":
        n_pp = len(pp_pairs)
        n_pm = len(pm_pairs)
        n_var = n_eft + n_pp + n_pm
        w_pp = 16.0 * (2.0 * pp_J + 1.0) * dmu[pp_iz]
        w_pm = 8.0 * (2.0 * pm_J + 1.0) * dmu[pm_iz]
    else:
        # Coupled SOCP variable layout:
        #   - Even J >= 4 (all iz): 3 vars per block -> rho_pp_even, rho_pm, rho_off
        #   - Even J >= 0 (active iz): 1 var -> rho_pp_odd
        #   - J in {0, 2} (active iz): 1 var -> rho_pp_even_low
        #   - Odd J >= 5 (all iz): 1 var -> rho_pm_odd
        even_ge4_pairs = [(J, iz) for J in j_pp if J >= 4 for iz in range(cfg.Nmu)]
        low_pp_pairs = [(J, iz) for J, iz in pp_pairs if J in (0, 2)]
        odd_pm_pairs = [(J, iz) for J in j_pm if J % 2 == 1 for iz in range(cfg.Nmu)]

        n_blk = len(even_ge4_pairs)
        n_pp_odd = len(pp_pairs)
        n_low_pp = len(low_pp_pairs)
        n_odd_pm = len(odd_pm_pairs)

        off_blk_ppe = n_eft
        off_blk_pm = off_blk_ppe + n_blk
        off_blk_off = off_blk_pm + n_blk
        off_pp_odd = off_blk_off + n_blk
        off_low_pp = off_pp_odd + n_pp_odd
        off_odd_pm = off_low_pp + n_low_pp
        n_var = off_odd_pm + n_odd_pm

        # Map each (J, iz) to indices for fast row filling
        blk_J = np.array([p[0] for p in even_ge4_pairs], dtype=int)
        blk_iz = np.array([p[1] for p in even_ge4_pairs], dtype=int)
        low_J = np.array([p[0] for p in low_pp_pairs], dtype=int)
        low_iz = np.array([p[1] for p in low_pp_pairs], dtype=int)
        opm_J = np.array([p[0] for p in odd_pm_pairs], dtype=int)
        opm_iz = np.array([p[1] for p in odd_pm_pairs], dtype=int)

        blk_by_J = {J: np.where(blk_J == J)[0] for J in j_pp if J >= 4}
        low_by_J = {J: np.where(low_J == J)[0] for J in (0, 2)}
        opm_by_J = {J: np.where(opm_J == J)[0] for J in j_pm if J % 2 == 1}

        w_blk = 8.0 * (2.0 * blk_J + 1.0) * dmu[blk_iz]
        w_pp_odd = 8.0 * (2.0 * pp_J + 1.0) * dmu[pp_iz]
        w_low_pp = 8.0 * (2.0 * low_J + 1.0) * dmu[low_iz]
        w_opm = 8.0 * (2.0 * opm_J + 1.0) * dmu[opm_iz]

        socp_meta = {
            "even_ge4_pairs": even_ge4_pairs,
            "low_pp_pairs": low_pp_pairs,
            "odd_pm_pairs": odd_pm_pairs,
            "n_blk": n_blk,
            "n_pp_odd": n_pp_odd,
            "n_low_pp": n_low_pp,
            "n_odd_pm": n_odd_pm,
            "off_blk_ppe": off_blk_ppe,
            "off_blk_pm": off_blk_pm,
            "off_blk_off": off_blk_off,
            "off_pp_odd": off_pp_odd,
            "off_low_pp": off_low_pp,
            "off_odd_pm": off_odd_pm,
            "blk_J": blk_J,
            "blk_iz": blk_iz,
            "low_J": low_J,
            "low_iz": low_iz,
            "opm_J": opm_J,
            "opm_iz": opm_iz,
        }

    # Build a-grids per rule
    a_low = chebyshev_a_grid(cfg.Na_low)
    a_mid = chebyshev_a_grid(cfg.Na_mid)
    a_high = chebyshev_a_grid(cfg.Na_high) if cfg.Na_high > 0 else np.array([], dtype=np.float64)
    na_coup = cfg.Na_coupled if cfg.Na_coupled is not None else cfg.Na_low
    a_coup = chebyshev_a_grid(na_coup)

    # Precompute Legendre & Wigner-d caches per unique ai across rules
    unique_a = np.unique(np.concatenate([a_low, a_mid, a_high, a_coup]))
    kin_cache: Dict[float, Dict[str, Any]] = {}
    for ai_f in unique_a:
        ai = float(ai_f)
        xs = np.sqrt((mus + 3.0 * ai) / (mus - ai))
        s = mus
        t = -0.5 * mus * (1.0 + xs)
        u = -0.5 * mus * (1.0 - xs)
        c2_tu = 1.0 / (u - s) - 1.0 / (s - t)
        c2_st = 1.0 / (t - u) - 1.0 / (u - s)
        c2_su = -1.0 / (t - u) + 1.0 / (s - t)
        c3_tu, c3_st, c3_su = _m3_linear_coeffs(s, t, u)
        pj = {J: eval_legendre(J, xs) for J in j_pp}
        d44 = {J: wigner_d44_pos_neg(J, xs) for J in j_pm}
        d40 = {J: wigner_d40_pos(J, xs) for J in j_pp if J >= 4} if cfg.mode == "coupled_socp" else {}
        kin_cache[ai] = {
            "xs": xs,
            "s": s,
            "c2": (c2_tu, c2_st, c2_su),
            "c3": (c3_tu, c3_st, c3_su),
            "pj": pj,
            "d44": d44,
            "d40": d40,
        }

    raw_rows: List[np.ndarray] = []
    scaled_rows: List[np.ndarray] = []
    row_scales: List[float] = []
    rule_labels: List[str] = []

    def add_mhv_or_coupled_row(
        rule: str,
        ai: float,
        eft_coeffs: Dict[str, float],
        pp_kernel: Optional[np.ndarray],
        pm_su_kernel: Optional[np.ndarray],
        pm_st_kernel: Optional[np.ndarray],
        h_pp_kernel: Optional[np.ndarray] = None,
        g_off_kernel: Optional[np.ndarray] = None,
    ) -> None:
        kc = kin_cache[ai]
        row = np.zeros(n_var, dtype=np.float64)
        for kname, coeff in eft_coeffs.items():
            row[eft_idx[kname]] = coeff

        if cfg.mode == "mhv_lp":
            if pp_kernel is not None:
                for J, idx in pp_by_J.items():
                    if len(idx) == 0:
                        continue
                    iz = pp_iz[idx]
                    row[n_eft + idx] = w_pp[idx] * pp_kernel[iz] * kc["pj"][J][iz]
            if pm_su_kernel is not None and pm_st_kernel is not None:
                n_pp_loc = len(pp_pairs)
                for J, idx in pm_by_J.items():
                    iz = pm_iz[idx]
                    dp, dn = kc["d44"][J]
                    row[n_eft + n_pp_loc + idx] = w_pm[idx] * (pm_su_kernel[iz] * dp[iz] + pm_st_kernel[iz] * dn[iz])
        else:
            # Coupled SOCP mode:
            # ++ enters f via 0.5*(ppe + pp_odd) and h via 0.5*(ppe - pp_odd)
            if pp_kernel is not None:
                for J, idx in low_by_J.items():
                    if len(idx) == 0:
                        continue
                    iz = low_iz[idx]
                    row[off_low_pp + idx] += w_low_pp[idx] * pp_kernel[iz] * kc["pj"][J][iz]
                for J, idx in blk_by_J.items():
                    iz = blk_iz[idx]
                    row[off_blk_ppe + idx] += w_blk[idx] * pp_kernel[iz] * kc["pj"][J][iz]
                for J, idx in pp_by_J.items():
                    if len(idx) == 0:
                        continue
                    iz = pp_iz[idx]
                    row[off_pp_odd + idx] += w_pp_odd[idx] * pp_kernel[iz] * kc["pj"][J][iz]

            if pm_su_kernel is not None and pm_st_kernel is not None:
                for J, idx in blk_by_J.items():
                    iz = blk_iz[idx]
                    dp, dn = kc["d44"][J]
                    row[off_blk_pm + idx] += w_blk[idx] * (pm_su_kernel[iz] * dp[iz] + pm_st_kernel[iz] * dn[iz])
                for J, idx in opm_by_J.items():
                    iz = opm_iz[idx]
                    dp, dn = kc["d44"][J]
                    row[off_odd_pm + idx] += w_opm[idx] * (pm_su_kernel[iz] * dp[iz] + pm_st_kernel[iz] * dn[iz])

            if h_pp_kernel is not None:
                # (c++)^2 = 0.5*(ppe - pp_odd)
                for J, idx in low_by_J.items():
                    if len(idx) == 0:
                        continue
                    iz = low_iz[idx]
                    row[off_low_pp + idx] += w_low_pp[idx] * h_pp_kernel[iz] * kc["pj"][J][iz]
                for J, idx in blk_by_J.items():
                    iz = blk_iz[idx]
                    row[off_blk_ppe + idx] += w_blk[idx] * h_pp_kernel[iz] * kc["pj"][J][iz]
                for J, idx in pp_by_J.items():
                    if len(idx) == 0:
                        continue
                    iz = pp_iz[idx]
                    row[off_pp_odd + idx] -= w_pp_odd[idx] * h_pp_kernel[iz] * kc["pj"][J][iz]

            if g_off_kernel is not None:
                # c++ * c+- = 0.5 * rho_off; weight is 16*(2J+1)*dmu * 0.5 = w_blk
                for J, idx in blk_by_J.items():
                    iz = blk_iz[idx]
                    row[off_blk_off + idx] += w_blk[idx] * g_off_kernel[iz] * kc["d40"][J][iz]

        rscale = max(float(np.max(np.abs(row))), 1e-15)
        raw_rows.append(row)
        scaled_rows.append(row / rscale)
        row_scales.append(rscale)
        rule_labels.append(rule)

    for rule in cfg.rules:
        if rule == "B1_2":
            for ai_f in a_low:
                ai = float(ai_f)
                s = kin_cache[ai]["s"]
                K = (2.0 * s - 3.0 * ai) / (s ** 4)
                add_mhv_or_coupled_row(rule, ai, {"k2": 2.0 / ai}, K, K, K)
        elif rule == "B3_2":
            for ai_f in a_low:
                ai = float(ai_f)
                s = kin_cache[ai]["s"]
                c3_tu, c3_st, c3_su = kin_cache[ai]["c3"]
                K = (2.0 * s - 3.0 * ai) / (s * (s - ai))
                add_mhv_or_coupled_row(rule, ai, {"k2": 3.0 / ai}, K * c3_tu, K * c3_su, K * c3_st)
        elif rule == "B2_3":
            for ai_f in a_low:
                ai = float(ai_f)
                s = kin_cache[ai]["s"]
                c2_tu, c2_st, c2_su = kin_cache[ai]["c2"]
                K = (2.0 * s - 3.0 * ai) / (s ** 4)
                add_mhv_or_coupled_row(rule, ai, {"g4": -3.0 * ai}, K * c2_tu, K * c2_su, K * c2_st)
        elif rule == "B3_4":
            for ai_f in a_mid:
                ai = float(ai_f)
                s = kin_cache[ai]["s"]
                c3_tu, c3_st, c3_su = kin_cache[ai]["c3"]
                K = (2.0 * s - 3.0 * ai) / (s ** 4)
                add_mhv_or_coupled_row(
                    rule, ai, {"g4": -3.0, "g5": 3.0 * ai, "q3": 0.75 * ai}, K * c3_tu, K * c3_su, K * c3_st
                )
        elif rule == "B1_4":
            for ai_f in a_mid:
                ai = float(ai_f)
                s = kin_cache[ai]["s"]
                K = (2.0 * s - 3.0 * ai) * (s - ai) / (s ** 7)
                add_mhv_or_coupled_row(
                    rule,
                    ai,
                    {"g4": -2.0, "g5": 5.0 * ai, "q3": 0.5 * ai, "dg6": -3.0 * ai * ai},
                    K,
                    K,
                    K,
                )
        elif rule == "B2_5":
            for ai_f in a_high:
                ai = float(ai_f)
                s = kin_cache[ai]["s"]
                c2_tu, c2_st, c2_su = kin_cache[ai]["c2"]
                K = (2.0 * s - 3.0 * ai) * (s - ai) / (s ** 7)
                add_mhv_or_coupled_row(
                    rule,
                    ai,
                    {"g5": 3.0, "dg6_2": -3.0 * ai, "dg7": 3.0 * ai * ai},
                    K * c2_tu,
                    K * c2_su,
                    K * c2_st,
                )
        elif rule == "B4_2":
            if cfg.mode != "coupled_socp":
                raise ValueError("B4_2 requires mode='coupled_socp'")
            for ai_f in a_coup:
                ai = float(ai_f)
                s = kin_cache[ai]["s"]
                # a^2 * K_{-1} * d~^J_{4,0}/mu^6 = (2*mu - 3*a)/mu^4 * d^J_{4,0}; LHS + a*c3 = 0
                K_g = (2.0 * s - 3.0 * ai) / (s ** 4)
                add_mhv_or_coupled_row(rule, ai, {"c3": ai}, None, None, None, g_off_kernel=K_g)
        elif rule == "B5_2":
            if cfg.mode != "coupled_socp":
                raise ValueError("B5_2 requires mode='coupled_socp'")
            for ai_f in a_coup:
                ai = float(ai_f)
                s = kin_cache[ai]["s"]
                # K_1 * Im~ h = (2*mu - 3*a)/mu^4 * 16 (c++)^2 P_J; LHS + 10*a*c3 = 0
                K_h = (2.0 * s - 3.0 * ai) / (s ** 4)
                add_mhv_or_coupled_row(rule, ai, {"c3": 10.0 * ai}, None, None, None, h_pp_kernel=K_h)
        elif rule == "B5_4":
            if cfg.mode != "coupled_socp":
                raise ValueError("B5_4 requires mode='coupled_socp'")
            for ai_f in a_mid:
                ai = float(ai_f)
                s = kin_cache[ai]["s"]
                K_h2 = (2.0 * s - 3.0 * ai) * (s - ai) / (s ** 7)
                add_mhv_or_coupled_row(
                    rule,
                    ai,
                    {"g4hat": -2.0, "g5hat": 4.0 * ai, "g6phat": -ai * ai},
                    None,
                    None,
                    None,
                    h_pp_kernel=K_h2,
                )
        else:
            raise ValueError(f"Unknown rule: {rule}")

    A_raw = np.vstack(raw_rows)
    A_pre = A_raw.copy()
    # Exact sparse pole-subtraction B3_2(a) -> B3_2(a) - 1.5 * B1_2(a) eliminates O(1/a) collinearity
    # as a -> 0 (cond drops from ~4e7 to ~3e2) while preserving 100% sparsity and exact solution space.
    if "B1_2" in cfg.rules and "B3_2" in cfg.rules:
        b1_indices = [i for i, lbl in enumerate(rule_labels) if lbl == "B1_2"]
        b3_indices = [i for i, lbl in enumerate(rule_labels) if lbl == "B3_2"]
        for i1, i3 in zip(b1_indices, b3_indices):
            A_pre[i3] = A_pre[i3] - 1.5 * A_pre[i1]
    pre_scales = np.maximum(np.max(np.abs(A_pre), axis=1), 1e-15)
    A_scaled = A_pre / pre_scales[:, None]

    return AssembledSystem(
        cfg=cfg,
        mus=mus,
        dmu=dmu,
        eft_names=eft_names,
        n_eft=n_eft,
        n_var=n_var,
        A_eq_scaled=A_scaled,
        A_eq_raw=A_raw,
        row_scales=pre_scales,
        rule_labels=rule_labels,
        j_pp=j_pp,
        j_pm=j_pm,
        pp_pairs=pp_pairs,
        pm_pairs=pm_pairs,
        socp_meta=socp_meta,
    )


def _build_lp_objective_and_extras(
    sys_obj: AssembledSystem,
    objective: str,
    fixed_eft: Optional[Dict[str, float]] = None,
    extra_eqs: Optional[List[Tuple[Dict[str, float], float]]] = None,
    l2_tiebreak: float = 0.0,
) -> Tuple[np.ndarray, float, Dict[str, int], Dict[str, float], List[Tuple[Dict[str, float], float]]]:
    """Shared objective vector and equality-spec builder for HiGHS and Clarabel LPs."""
    n_var = sys_obj.n_var
    n_eft = sys_obj.n_eft
    eft_idx = {name: i for i, name in enumerate(sys_obj.eft_names)}
    fixed = dict(fixed_eft or {})
    if not sys_obj.cfg.nonproj and "k2" not in fixed:
        fixed["k2"] = 1.0

    c = np.zeros(n_var, dtype=np.float64)
    sign_mult = 1.0
    if objective == "k2_max":
        c[eft_idx["k2"]] = -1.0
        sign_mult = -1.0
    elif objective == "k2_min":
        c[eft_idx["k2"]] = 1.0
    elif objective == "g4_max":
        c[eft_idx["g4"]] = -1.0
        sign_mult = -1.0
    elif objective == "g4_min":
        c[eft_idx["g4"]] = 1.0
    elif objective == "q3_max":
        c[eft_idx["q3"]] = -1.0
        sign_mult = -1.0
    elif objective == "g5_max":
        c[eft_idx["g5"]] = -1.0
        sign_mult = -1.0
    elif objective == "g5_min":
        c[eft_idx["g5"]] = 1.0
    else:
        raise ValueError(f"Unknown LP objective: {objective}")

    if l2_tiebreak != 0.0:
        c[n_eft:] += l2_tiebreak

    return c, sign_mult, eft_idx, fixed, list(extra_eqs or [])


def _format_lp_result(
    sys_obj: AssembledSystem,
    x: np.ndarray,
    objective: str,
    obj_val: float,
    status: Any,
    backend: str,
    dt: float,
) -> Dict[str, Any]:
    """Package primal solution and residual metrics uniformly across LP backends."""
    eft_idx = {name: i for i, name in enumerate(sys_obj.eft_names)}
    raw_res = sys_obj.A_eq_raw @ x
    rel_eq_res = float(
        np.linalg.norm(raw_res)
        / max(1.0, np.linalg.norm(sys_obj.A_eq_raw, ord=np.inf) * np.linalg.norm(x, ord=np.inf))
    )
    eft = {name: float(x[eft_idx[name]]) for name in sys_obj.eft_names}
    k2 = eft["k2"]
    g3_abs = math.sqrt(max(0.0, eft["q3"]) / k2) if k2 > 1e-14 else 0.0
    return {
        "success": True,
        "status": status,
        "backend": backend,
        "objective": objective,
        "obj_val": float(obj_val),
        "eft": eft,
        "M_over_MPl": math.sqrt(max(0.0, k2)),
        "lambda_Pl": k2 / (8.0 * math.pi),
        "g3_abs": g3_abs,
        "rel_eq_res": rel_eq_res,
        "max_raw_res": float(np.max(np.abs(raw_res))),
        "elapsed_sec": round(dt, 3),
        "x": x,
    }


def _solve_mhv_lp_clarabel(
    sys_obj: AssembledSystem,
    objective: str,
    fixed_eft: Optional[Dict[str, float]] = None,
    extra_eqs: Optional[List[Tuple[Dict[str, float], float]]] = None,
    l2_tiebreak: float = 0.0,
) -> Dict[str, Any]:
    """Solve MHV-only LP directly via Clarabel IPM on sparse CSC ZeroConeT + NonnegativeConeT."""
    import clarabel

    t0 = time.time()
    n_var = sys_obj.n_var
    n_eft = sys_obj.n_eft
    c, sign_mult, eft_idx, fixed, extra_list = _build_lp_objective_and_extras(
        sys_obj, objective, fixed_eft=fixed_eft, extra_eqs=extra_eqs, l2_tiebreak=l2_tiebreak
    )

    A_sp = sparse.coo_matrix(sys_obj.A_eq_scaled)
    n_sum = sys_obj.A_eq_scaled.shape[0]
    rows_l = [A_sp.row]
    cols_l = [A_sp.col]
    vals_l = [A_sp.data]
    b_l = [np.zeros(n_sum, dtype=np.float64)]
    row_cursor = n_sum

    for name, val in fixed.items():
        rows_l.append(np.array([row_cursor], dtype=int))
        cols_l.append(np.array([eft_idx[name]], dtype=int))
        vals_l.append(np.array([1.0], dtype=np.float64))
        b_l.append(np.array([float(val)], dtype=np.float64))
        row_cursor += 1

    for coeffs, rhs_val in extra_list:
        c_idx = np.array([eft_idx[kn] for kn in coeffs.keys()], dtype=int)
        v_arr = np.array([float(kv) for kv in coeffs.values()], dtype=np.float64)
        rows_l.append(np.full(len(c_idx), row_cursor, dtype=int))
        cols_l.append(c_idx)
        vals_l.append(v_arr)
        b_l.append(np.array([float(rhs_val)], dtype=np.float64))
        row_cursor += 1

    n_zero = row_cursor

    lb_cols_list = [eft_idx[name] for name in ("k2", "g4", "q3") if name in eft_idx and name not in fixed]
    lb_cols = np.concatenate([np.array(lb_cols_list, dtype=int), np.arange(n_eft, n_var, dtype=int)])
    n_lb = len(lb_cols)
    rows_l.append(row_cursor + np.arange(n_lb, dtype=int))
    cols_l.append(lb_cols)
    vals_l.append(-np.ones(n_lb, dtype=np.float64))
    b_l.append(np.zeros(n_lb, dtype=np.float64))
    row_cursor += n_lb
    n_nonneg = n_lb

    if sys_obj.cfg.nonproj:
        ub_cols = np.arange(n_eft, n_var, dtype=int)
        n_ub = len(ub_cols)
        rows_l.append(row_cursor + np.arange(n_ub, dtype=int))
        cols_l.append(ub_cols)
        vals_l.append(np.ones(n_ub, dtype=np.float64))
        b_l.append(np.full(n_ub, 2.0, dtype=np.float64))
        row_cursor += n_ub
        n_nonneg += n_ub

    A_mat = sparse.csc_matrix(
        (np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))),
        shape=(row_cursor, n_var),
    )
    P_zero = sparse.csc_matrix((n_var, n_var), dtype=np.float64)
    b_vec = np.concatenate(b_l)
    cones = [clarabel.ZeroConeT(n_zero), clarabel.NonnegativeConeT(n_nonneg)]

    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-9
    settings.tol_gap_rel = 1e-9
    settings.tol_feas = 1e-9
    settings.reduced_tol_gap_abs = 1e-7
    settings.reduced_tol_gap_rel = 1e-7
    settings.reduced_tol_feas = 1e-7
    settings.max_iter = 200

    sol = clarabel.DefaultSolver(P_zero, c, A_mat, b_vec, cones, settings).solve()
    dt = time.time() - t0
    ok = sol.status in (clarabel.SolverStatus.Solved, clarabel.SolverStatus.AlmostSolved)
    if not ok:
        return {
            "success": False,
            "status": str(sol.status),
            "backend": "clarabel_lp",
            "objective": objective,
            "elapsed_sec": round(dt, 3),
        }

    x = np.array(sol.x, dtype=np.float64)
    return _format_lp_result(sys_obj, x, objective, sign_mult * sol.obj_val, str(sol.status), "clarabel_lp", dt)


def _solve_mhv_lp(
    sys_obj: AssembledSystem,
    objective: str,
    fixed_eft: Optional[Dict[str, float]] = None,
    extra_eqs: Optional[List[Tuple[Dict[str, float], float]]] = None,
    l2_tiebreak: float = 0.0,
    lp_backend: str = "auto",
    return_dual: bool = False,
) -> Dict[str, Any]:
    """Solve MHV-only LP with automatic HiGHS / Clarabel backend selection and HiGHS fallback."""
    use_clarabel = (
        (lp_backend == "clarabel")
        or (lp_backend == "auto" and sys_obj.n_var > 7500 and sys_obj.cfg.nonproj and not return_dual)
    )
    if use_clarabel:
        res_cl = _solve_mhv_lp_clarabel(
            sys_obj, objective, fixed_eft=fixed_eft, extra_eqs=extra_eqs, l2_tiebreak=l2_tiebreak
        )
        if res_cl["success"] and res_cl["rel_eq_res"] <= 1e-6:
            return res_cl
        if lp_backend == "clarabel":
            return res_cl

    t0 = time.time()
    n_var = sys_obj.n_var
    n_eft = sys_obj.n_eft
    c, sign_mult, eft_idx, fixed, extra_list = _build_lp_objective_and_extras(
        sys_obj, objective, fixed_eft=fixed_eft, extra_eqs=extra_eqs, l2_tiebreak=l2_tiebreak
    )

    bounds: List[Tuple[Optional[float], Optional[float]]] = [(None, None)] * n_eft
    for name in sys_obj.eft_names:
        i = eft_idx[name]
        if name in fixed:
            v = float(fixed[name])
            bounds[i] = (v, v)
        elif name in ("k2", "g4", "q3"):
            bounds[i] = (0.0, None)
        else:
            bounds[i] = (None, None)

    ub_rho = 2.0 if sys_obj.cfg.nonproj else None
    bounds.extend([(0.0, ub_rho)] * (n_var - n_eft))

    A_eq_use = sys_obj.A_eq_scaled
    b_eq = np.zeros(A_eq_use.shape[0], dtype=np.float64)
    if extra_list:
        ex_rows = []
        ex_rhs = []
        for coeffs, rhs_val in extra_list:
            rw = np.zeros(n_var, dtype=np.float64)
            for kn, kv in coeffs.items():
                rw[eft_idx[kn]] = float(kv)
            ex_rows.append(rw)
            ex_rhs.append(float(rhs_val))
        A_eq_use = np.vstack([A_eq_use, np.vstack(ex_rows)])
        b_eq = np.concatenate([b_eq, np.array(ex_rhs, dtype=np.float64)])

    res = linprog(
        c,
        A_eq=A_eq_use,
        b_eq=b_eq,
        bounds=bounds,
        method="highs",
        options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9},
    )
    dt = time.time() - t0
    if not res.success:
        return {
            "success": False,
            "status": int(res.status),
            "backend": "highs",
            "message": res.message,
            "objective": objective,
            "elapsed_sec": round(dt, 3),
        }

    out = _format_lp_result(sys_obj, res.x, objective, sign_mult * res.fun, int(res.status), "highs", dt)
    if return_dual:
        n_sum = sys_obj.A_eq_scaled.shape[0]
        y_sum = res.eqlin.marginals[:n_sum]
        out["dual_marginals"] = y_sum
        out["k2_dual_contrib"] = -y_sum * sys_obj.A_eq_scaled[:, eft_idx["k2"]]
    return out


def _solve_coupled_socp(
    sys_obj: AssembledSystem,
    objective: str,
    fixed_eft: Optional[Dict[str, float]] = None,
    extra_eqs: Optional[List[Tuple[Dict[str, float], float]]] = None,
    c3_q3_cone: bool = False,
) -> Dict[str, Any]:
    """Solve coupled (f, g, h) 2x2 PSD SOCP directly using Clarabel."""
    import clarabel

    t0 = time.time()
    n_var = sys_obj.n_var
    eft_idx = {name: i for i, name in enumerate(sys_obj.eft_names)}
    fixed = fixed_eft or {}
    m = sys_obj.socp_meta

    # Objective vector P = 0, q = c
    q_obj = np.zeros(n_var, dtype=np.float64)
    sign_mult = 1.0
    if objective == "k2_max":
        q_obj[eft_idx["k2"]] = -1.0
        sign_mult = -1.0
    elif objective == "k2_min":
        q_obj[eft_idx["k2"]] = 1.0
    elif objective == "g4_max":
        q_obj[eft_idx["g4"]] = -1.0
        sign_mult = -1.0
    elif objective == "g4_min":
        q_obj[eft_idx["g4"]] = 1.0
    elif objective == "q3_max":
        q_obj[eft_idx["q3"]] = -1.0
        sign_mult = -1.0
    elif objective == "c3_max":
        q_obj[eft_idx["c3"]] = -1.0
        sign_mult = -1.0
    else:
        raise ValueError(f"Unknown SOCP objective: {objective}")

    rows_list: List[np.ndarray] = []
    cols_list: List[np.ndarray] = []
    vals_list: List[np.ndarray] = []
    b_chunks: List[np.ndarray] = []
    cones: List[Any] = []
    row_cursor = 0

    def add_coo(r: np.ndarray, c: np.ndarray, v: np.ndarray, b_vec: np.ndarray) -> None:
        nonlocal row_cursor
        rows_list.append(r + row_cursor)
        cols_list.append(c)
        vals_list.append(v)
        b_chunks.append(b_vec)
        row_cursor += len(b_vec)

    # 1. ZeroConeT: scaled sum rules A_eq_scaled @ x = 0
    A_sp = sparse.coo_matrix(sys_obj.A_eq_scaled)
    n_sum_eq = sys_obj.A_eq_scaled.shape[0]
    add_coo(A_sp.row, A_sp.col, A_sp.data, np.zeros(n_sum_eq, dtype=np.float64))
    n_zero = n_sum_eq

    # Fixed EFT variables as ZeroConeT: x[i] - v = 0 => -x[i] + s = -v => s=0 gives x[i]=v
    # Wait Clarabel standard form: A x + s = b, s in K.
    # For equality x[i] = v: A_row * x = v => x[i] = v (with s = 0).
    for name, val in fixed.items():
        idx = eft_idx[name]
        add_coo(np.array([0]), np.array([idx]), np.array([1.0]), np.array([float(val)]))
        n_zero += 1
    if not sys_obj.cfg.nonproj and "k2" not in fixed:
        add_coo(np.array([0]), np.array([eft_idx["k2"]]), np.array([1.0]), np.array([1.0]))
        n_zero += 1
    if extra_eqs:
        for coeffs, rhs_val in extra_eqs:
            c_idx = np.array([eft_idx[kn] for kn in coeffs.keys()], dtype=int)
            v_arr = np.array([float(kv) for kv in coeffs.values()], dtype=np.float64)
            add_coo(np.zeros(len(c_idx), dtype=int), c_idx, v_arr, np.array([float(rhs_val)], dtype=np.float64))
            n_zero += 1
    cones.append(clarabel.ZeroConeT(n_zero))

    # 2. NonnegativeConeT: A x + s = b, s >= 0  <=>  A x <= b
    n_nonneg = 0

    def add_lb(col_idx: np.ndarray, lb: float) -> None:
        nonlocal n_nonneg
        k = len(col_idx)
        if k == 0:
            return
        # -x[col] <= -lb
        add_coo(np.arange(k), col_idx, -np.ones(k), np.full(k, -lb, dtype=np.float64))
        n_nonneg += k

    def add_ub(col_idx: np.ndarray, ub: float) -> None:
        nonlocal n_nonneg
        k = len(col_idx)
        if k == 0:
            return
        # +x[col] <= ub
        add_coo(np.arange(k), col_idx, np.ones(k), np.full(k, ub, dtype=np.float64))
        n_nonneg += k

    # EFT lower bounds
    for name in ("k2", "g4", "q3"):
        if name not in fixed:
            add_lb(np.array([eft_idx[name]]), 0.0)
    if "c3" not in fixed and objective == "c3_max":
        add_lb(np.array([eft_idx["c3"]]), 0.0)

    # Box constraints on scalar spectral densities
    ub_rho = 2.0 if sys_obj.cfg.nonproj else None
    for off, cnt in [
        (m["off_pp_odd"], m["n_pp_odd"]),
        (m["off_low_pp"], m["n_low_pp"]),
        (m["off_odd_pm"], m["n_odd_pm"]),
    ]:
        idxs = np.arange(off, off + cnt)
        add_lb(idxs, 0.0)
        if ub_rho is not None:
            add_ub(idxs, ub_rho)

    # Even J >= 4 block diagonal entries also >= 0 (and <= 2 if nonproj)
    blk_ppe = np.arange(m["off_blk_ppe"], m["off_blk_ppe"] + m["n_blk"])
    blk_pm = np.arange(m["off_blk_pm"], m["off_blk_pm"] + m["n_blk"])
    blk_off = np.arange(m["off_blk_off"], m["off_blk_off"] + m["n_blk"])
    add_lb(blk_ppe, 0.0)
    add_lb(blk_pm, 0.0)
    if ub_rho is not None:
        add_ub(blk_ppe, ub_rho)
        add_ub(blk_pm, ub_rho)
    cones.append(clarabel.NonnegativeConeT(n_nonneg))

    # 3. Vectorized SecondOrderConeT(3) blocks: A_soc x + s = b_soc, s in Q^3
    # Cone 1 (P_J >= 0): s = [ppe + pm, 2*off, ppe - pm] => b = [0,0,0], A = -M_1
    n_blk = m["n_blk"]
    if n_blk > 0:
        b_idx = np.arange(n_blk, dtype=int)
        r_c1 = np.concatenate([3 * b_idx, 3 * b_idx, 3 * b_idx + 1, 3 * b_idx + 2, 3 * b_idx + 2])
        c_c1 = np.concatenate([blk_ppe, blk_pm, blk_off, blk_ppe, blk_pm])
        v_c1 = np.concatenate([
            np.full(n_blk, -1.0),
            np.full(n_blk, -1.0),
            np.full(n_blk, -2.0),
            np.full(n_blk, -1.0),
            np.full(n_blk, 1.0),
        ])
        add_coo(r_c1, c_c1, v_c1, np.zeros(3 * n_blk, dtype=np.float64))
        cones.extend([clarabel.SecondOrderConeT(3)] * n_blk)

        if sys_obj.cfg.nonproj:
            # Cone 2 (2*I - P_J >= 0): s = [4 - ppe - pm, -2*off, pm - ppe] => b = [4,0,0], A = M_2
            b_c2 = np.zeros(3 * n_blk, dtype=np.float64)
            b_c2[0::3] = 4.0
            v_c2 = np.concatenate([
                np.full(n_blk, 1.0),
                np.full(n_blk, 1.0),
                np.full(n_blk, 2.0),
                np.full(n_blk, 1.0),
                np.full(n_blk, -1.0),
            ])
            add_coo(r_c1, c_c1, v_c2, b_c2)
            cones.extend([clarabel.SecondOrderConeT(3)] * n_blk)

    # Optional rotated cone 4*c3^2 <= k2*q3: s = [k2 + q3, 4*c3, k2 - q3] in Q^3 => b=[0,0,0]
    if c3_q3_cone and ("c3" not in fixed or "q3" not in fixed):
        ik, iq, ic = eft_idx["k2"], eft_idx["q3"], eft_idx["c3"]
        add_coo(
            np.array([0, 0, 1, 2, 2]),
            np.array([ik, iq, ic, ik, iq]),
            np.array([-1.0, -1.0, -4.0, -1.0, 1.0]),
            np.zeros(3, dtype=np.float64),
        )
        cones.append(clarabel.SecondOrderConeT(3))

    all_r = np.concatenate(rows_list)
    all_c = np.concatenate(cols_list)
    all_v = np.concatenate(vals_list)
    b_vec = np.concatenate(b_chunks)
    A_mat = sparse.csc_matrix((all_v, (all_r, all_c)), shape=(row_cursor, n_var))
    P_zero = sparse.csc_matrix((n_var, n_var), dtype=np.float64)

    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-8
    settings.tol_gap_rel = 1e-8
    settings.tol_feas = 1e-8
    settings.reduced_tol_gap_abs = 1e-6
    settings.reduced_tol_gap_rel = 1e-6
    settings.reduced_tol_feas = 1e-6
    settings.max_iter = 200

    solver = clarabel.DefaultSolver(P_zero, q_obj, A_mat, b_vec, cones, settings)
    sol = solver.solve()
    dt = time.time() - t0
    ok = sol.status in (clarabel.SolverStatus.Solved, clarabel.SolverStatus.AlmostSolved)
    if not ok:
        return {
            "success": False,
            "status": str(sol.status),
            "objective": objective,
            "elapsed_sec": round(dt, 3),
        }

    x = np.array(sol.x, dtype=np.float64)
    raw_res = sys_obj.A_eq_raw @ x
    rel_eq_res = float(np.linalg.norm(raw_res) / max(1.0, np.linalg.norm(sys_obj.A_eq_raw, ord=np.inf) * np.linalg.norm(x, ord=np.inf)))
    eft = {name: float(x[eft_idx[name]]) for name in sys_obj.eft_names}
    k2 = eft["k2"]
    g3_abs = math.sqrt(max(0.0, eft["q3"]) / k2) if k2 > 1e-14 else 0.0
    g3_re = (2.0 * eft["c3"] / k2) if k2 > 1e-14 else 0.0
    return {
        "success": True,
        "status": str(sol.status),
        "objective": objective,
        "obj_val": float(sign_mult * sol.obj_val),
        "eft": eft,
        "M_over_MPl": math.sqrt(max(0.0, k2)),
        "lambda_Pl": k2 / (8.0 * math.pi),
        "g3_abs": g3_abs,
        "g3_re": g3_re,
        "rel_eq_res": rel_eq_res,
        "max_raw_res": float(np.max(np.abs(raw_res))),
        "elapsed_sec": round(dt, 3),
        "x": x,
    }


def solve_system(
    sys_obj: AssembledSystem,
    objective: str,
    fixed_eft: Optional[Dict[str, float]] = None,
    extra_eqs: Optional[List[Tuple[Dict[str, float], float]]] = None,
    c3_q3_cone: bool = False,
    lp_backend: str = "auto",
    return_dual: bool = False,
) -> Dict[str, Any]:
    """Dispatch solver according to sys_obj.cfg.mode."""
    if sys_obj.cfg.mode == "mhv_lp":
        return _solve_mhv_lp(
            sys_obj,
            objective,
            fixed_eft=fixed_eft,
            extra_eqs=extra_eqs,
            lp_backend=lp_backend,
            return_dual=return_dual,
        )
    return _solve_coupled_socp(sys_obj, objective, fixed_eft=fixed_eft, extra_eqs=extra_eqs, c3_q3_cone=c3_q3_cone)


def extract_spectral_grids(sys_obj: AssembledSystem, x: np.ndarray) -> Dict[str, Any]:
    """Extract 2D (J, iz) spectral grids rho_pp(J, mu) and rho_pm(J, mu) from primal vector."""
    Nmu = sys_obj.cfg.Nmu
    j_pp = sys_obj.j_pp
    j_pm = sys_obj.j_pm
    rho_pp = np.full((len(j_pp), Nmu), np.nan, dtype=np.float64)
    rho_pm = np.full((len(j_pm), Nmu), np.nan, dtype=np.float64)
    pp_map = {J: idx for idx, J in enumerate(j_pp)}
    pm_map = {J: idx for idx, J in enumerate(j_pm)}

    if sys_obj.cfg.mode == "mhv_lp":
        n_eft = sys_obj.n_eft
        n_pp = len(sys_obj.pp_pairs)
        for k, (J, iz) in enumerate(sys_obj.pp_pairs):
            rho_pp[pp_map[J], iz] = float(x[n_eft + k])
        for k, (J, iz) in enumerate(sys_obj.pm_pairs):
            rho_pm[pm_map[J], iz] = float(x[n_eft + n_pp + k])
        return {
            "mus": sys_obj.mus,
            "j_pp": np.array(j_pp, dtype=int),
            "j_pm": np.array(j_pm, dtype=int),
            "rho_pp": rho_pp,
            "rho_pm": rho_pm,
        }

    m = sys_obj.socp_meta
    rho_off = np.full((len(j_pp), Nmu), np.nan, dtype=np.float64)
    # Build combined |c++|^2 = 0.5*(ppe + pp_odd) and |c+-|^2 = 0.5*pm (times 2 -> rho_pm in [0, 2])
    ppe_arr = np.zeros((len(j_pp), Nmu), dtype=np.float64)
    ppo_arr = np.zeros((len(j_pp), Nmu), dtype=np.float64)
    for k, (J, iz) in enumerate(m["even_ge4_pairs"]):
        ji = pp_map[J]
        ppe_arr[ji, iz] = float(x[m["off_blk_ppe"] + k])
        rho_pm[pm_map[J], iz] = float(x[m["off_blk_pm"] + k])
        rho_off[ji, iz] = float(x[m["off_blk_off"] + k])
    for k, (J, iz) in enumerate(m["low_pp_pairs"]):
        ppe_arr[pp_map[J], iz] = float(x[m["off_low_pp"] + k])
    for k, (J, iz) in enumerate(sys_obj.pp_pairs):
        ppo_arr[pp_map[J], iz] = float(x[m["off_pp_odd"] + k])
    for k, (J, iz) in enumerate(m["odd_pm_pairs"]):
        rho_pm[pm_map[J], iz] = float(x[m["off_odd_pm"] + k])
    for k, (J, iz) in enumerate(sys_obj.pp_pairs):
        ji = pp_map[J]
        rho_pp[ji, iz] = 0.5 * (ppe_arr[ji, iz] + ppo_arr[ji, iz])

    return {
        "mus": sys_obj.mus,
        "j_pp": np.array(j_pp, dtype=int),
        "j_pm": np.array(j_pm, dtype=int),
        "rho_pp": rho_pp,
        "rho_pm": rho_pm,
        "rho_off": rho_off,
    }


def _self_test() -> None:
    print("=== Running graviton4d_sampler.py self-tests ===")
    # 0. Verify _m3_linear_coeffs against direct M^(3) difference formula (< 1e-14)
    s_t = np.array([1.7, 3.5, 11.2])
    t_t = np.array([-1.2, -2.4, -7.8])
    u_t = -s_t - t_t
    c3_tu, c3_st, c3_su = _m3_linear_coeffs(s_t, t_t, u_t)

    def m3_direct(fst: float, ftu: float, fsu: float) -> np.ndarray:
        def m3t(a: np.ndarray, b: np.ndarray, c: np.ndarray, fab: float, fac: float, fbc: float) -> np.ndarray:
            return ((fab - fac) / (b - c) - (fab - fbc) / (a - c)) / (a - b)
        return m3t(s_t, t_t, u_t, fst, fsu, ftu) + m3t(t_t, u_t, s_t, ftu, fst, fsu) + m3t(u_t, s_t, t_t, fsu, ftu, fst)

    err_tu = float(np.max(np.abs(c3_tu - m3_direct(0.0, 1.0, 0.0))))
    err_st = float(np.max(np.abs(c3_st - m3_direct(1.0, 0.0, 0.0))))
    err_su = float(np.max(np.abs(c3_su - m3_direct(0.0, 0.0, 1.0))))
    assert max(err_tu, err_st, err_su) < 1e-14, (err_tu, err_st, err_su)
    print(f"  [PASS] _m3_linear_coeffs exact match: max_err={max(err_tu, err_st, err_su):.2e}")

    # 1. Verify MHV LP vs Coupled SOCP equivalence at Jmax=16, Na_low=5, Na_mid=2 (g3=0)
    cfg_lp = SamplingConfig(Jmax=16, Na_low=5, Na_mid=2, Nmu=100, mode="mhv_lp", nonproj=True)
    cfg_sc = SamplingConfig(Jmax=16, Na_low=5, Na_mid=2, Nmu=100, mode="coupled_socp", nonproj=True, rules=("B1_2", "B3_2", "B2_3", "B3_4", "B1_4", "B4_2", "B5_2"))

    sys_lp = build_4d_system(cfg_lp)
    sys_sc = build_4d_system(cfg_sc)
    r_lp = solve_system(sys_lp, "k2_max", fixed_eft={"q3": 0.0})
    r_sc = solve_system(sys_sc, "k2_max", fixed_eft={"q3": 0.0, "c3": 0.0})
    assert r_lp["success"] and r_sc["success"], (r_lp, r_sc)
    diff_k2 = abs(r_lp["eft"]["k2"] - r_sc["eft"]["k2"]) / r_lp["eft"]["k2"]
    assert diff_k2 < 1e-5, f"LP vs SOCP parity mismatch at q3=0: {r_lp['eft']['k2']} vs {r_sc['eft']['k2']}"
    assert r_lp["rel_eq_res"] < 1e-8 and r_sc["rel_eq_res"] < 1e-7
    print(f"  [PASS] LP vs Coupled SOCP at Jmax=16 (g3=0): LP={r_lp['eft']['k2']:.6f} ({r_lp['elapsed_sec']}s), SOCP={r_sc['eft']['k2']:.6f} ({r_sc['elapsed_sec']}s), rel_diff={diff_k2:.2e}")

    # 1b. Verify HiGHS vs Clarabel LP parity at Jmax=32, Nmu=150 (< 1e-6) and return_dual
    cfg_lp32 = SamplingConfig(Jmax=32, Na_low=11, Na_mid=4, Nmu=150, mode="mhv_lp", nonproj=True)
    sys_lp32 = build_4d_system(cfg_lp32)
    r_hi = solve_system(sys_lp32, "k2_max", lp_backend="highs", return_dual=True)
    r_cl = solve_system(sys_lp32, "k2_max", lp_backend="clarabel")
    assert r_hi["success"] and r_cl["success"], (r_hi, r_cl)
    rel_lp_diff = abs(r_hi["eft"]["k2"] - r_cl["eft"]["k2"]) / r_hi["eft"]["k2"]
    assert rel_lp_diff < 1e-6, (r_hi["eft"]["k2"], r_cl["eft"]["k2"])
    dual_sum = float(np.sum(r_hi["k2_dual_contrib"]))
    assert abs(dual_sum - 1.0) < 1e-8, dual_sum
    print(f"  [PASS] HiGHS vs Clarabel LP Jmax=32 Nmu=150: HiGHS={r_hi['eft']['k2']:.6f} ({r_hi['elapsed_sec']}s), Clarabel={r_cl['eft']['k2']:.6f} ({r_cl['elapsed_sec']}s), rel_diff={rel_lp_diff:.2e}, dual_norm={dual_sum:.6f}")

    # 2. Verify spectral extraction and unitarity caps on coupled SOCP
    grids = extract_spectral_grids(sys_sc, r_sc["x"])
    assert np.nanmax(grids["rho_pp"]) <= 2.0 + 1e-7 and np.nanmin(grids["rho_pp"]) >= -1e-7
    assert np.nanmax(grids["rho_pm"]) <= 2.0 + 1e-7 and np.nanmin(grids["rho_pm"]) >= -1e-7
    print(f"  [PASS] Spectral grid extraction & unitarity caps [0, 2] verified (shape pp={grids['rho_pp'].shape}, pm={grids['rho_pm'].shape})")

    # 3. Benchmark Clarabel SOCP speed & accuracy at Jmax=32, 48
    for Jm, Nm in [(32, 150), (48, 150)]:
        cfg_b = SamplingConfig(
            Jmax=Jm, Na_low=round(Jm / 3.0), Na_mid=Jm // 8, Nmu=Nm,
            mode="coupled_socp", nonproj=True,
            rules=("B1_2", "B3_2", "B2_3", "B3_4", "B1_4", "B4_2", "B5_2"),
        )
        sys_b = build_4d_system(cfg_b)
        r_b = solve_system(sys_b, "k2_max", fixed_eft={"q3": 0.0, "c3": 0.0})
        assert r_b["success"] and r_b["rel_eq_res"] < 1e-6, r_b
        print(f"  [BENCH] Coupled SOCP Jmax={Jm}, Nmu={Nm}: k2_max={r_b['eft']['k2']:.4f}, M/MPl={r_b['M_over_MPl']:.4f}, rel_eq_res={r_b['rel_eq_res']:.2e} ({r_b['elapsed_sec']}s)")


if __name__ == "__main__":
    _self_test()
