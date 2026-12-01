#!/usr/bin/env python3
"""Prong 1A: Hardened Multi-Level (n = 2, 3, 4, 5) Regime-II Cauchy Bootstrap.

Eliminates Moonshot 2's tail ambiguity by:
  1. Enforcing exact simultaneous double-pole symmetry D_{n,m} = D_{m,n} across
     all exact levels n, m <= n_exact in all 3 double-pole orbits (D_mm_pp,
     D_mp_pp, D_mp_mp) with exact subtracted dispersive kernels 1/(s_{cd}-m)+1/m.
  2. Exact 9 non-(12) holomorphic massless factorization boundaries
     (delta C_even - delta C_odd / tr5_hol = stu * delta F).
  3. High-m (m > n_exact) dispersive subchannel tail blocks inside R^{(n)} with
     O_pp / O_mp subchannel orbit splitting + safe complex 2-hop Cauchy crossing.
  4. SpinCap (J <= 2n-4: deg(Ce)=2n-2, deg(Co)=2n-1 for n >= 2) vs FullDegen
     (deg(Ce)=2n, deg(Co)=2n+1) and NoN1 vs AllowN1 across all 4 regimes.
  5. Mandatory Positive Control Gate FIRST: pass VS - EH to < 1e-3 on both
     in-sample and held-out boundary, crossing, and level n=4, 5 residues in
     FullDegen_AllowN1 before judging Regime-II candidates and arbitrary linear
     combinations span{S_{2,4}, H_1^{(2)}, H_2^{(2)}, H_3^{(2)}}.
"""

from __future__ import annotations

import argparse
import sys
import time
from typing import Any, Dict, List, Sequence, Tuple

import mpmath as mp
import numpy as np
import scipy.linalg

import common_bridgeC as cb

if str(cb.MS2_DIR) not in sys.path:
    sys.path.insert(0, str(cb.MS2_DIR))
if str(cb.SPRINT2_5PT_DIR) not in sys.path:
    sys.path.insert(0, str(cb.SPRINT2_5PT_DIR))

from core_5pt_mp import (  # noqa: E402
    F_VS_mp,
    eval_H_gam_mp,
    eval_Skm_mp,
    res_H_gam_fast,
)
from core_moonshot2 import all_s10_from_cyclic, perm_sign, tr5_hol_exact  # noqa: E402
from prongA_global_cauchy_bootstrap import (  # noqa: E402
    ORBIT_CANONICAL_PAIR,
    ORBIT_STABILIZERS,
    SUB_PAIRS,
    apply_perm_smap,
    build_pf_specs,
    channel_orbit_and_perm,
    orbit_coords,
)


PAIRS10: List[Tuple[int, int]] = [(i, j) for i in range(5) for j in range(i + 1, 5)]
PAIR_IDX: Dict[Tuple[int, int], int] = {p: i for i, p in enumerate(PAIRS10)}
LINES: Tuple[str, ...] = ("L12", "L23", "L34", "L45", "L51")
ALL_REGIMES: Tuple[str, ...] = (
    "FullDegen_AllowN1",
    "FullDegen_NoN1",
    "SpinCap_AllowN1",
    "SpinCap_NoN1",
)
CANDIDATE_FAMILIES: Tuple[str, ...] = ("S_2_4", "H_1_m2", "H_2_m2", "H_3_m2")
NEG_FAMILIES: Tuple[str, ...] = (
    "NEG_DoublePole_n2",
    "NEG_Spin2_n2_viol",
    "NEG_SinglePole_n2",
    "NEG_DoublePole_n4",
)
ALL_FAMILIES: Tuple[str, ...] = ("VS_minus_EH",) + CANDIDATE_FAMILIES + NEG_FAMILIES


def p_idx(i: int, j: int) -> int:
    return PAIR_IDX[(i, j) if i < j else (j, i)]


def _build_c2s_and_lines():
    c2s = np.zeros((10, 5), dtype=np.float64)
    for col in range(5):
        v = [0.0] * 5
        v[col] = 1.0
        sm = all_s10_from_cyclic(*v)
        for row, pair in enumerate(PAIRS10):
            c2s[row, col] = float(sm[pair])
    line_spec = {}
    for line_name, vi in (("L12", 0), ("L23", 1), ("L34", 2), ("L45", 3), ("L51", 4)):
        ch_specs = []
        for k, (a, b) in enumerate(PAIRS10):
            sl = c2s[k, vi]
            if abs(sl) > 0.5:
                sgn = 1 if sl > 0 else -1
                coeff = c2s[k].copy()
                coeff[vi] = 0.0
                ch_specs.append((a, b, sgn, -coeff / sgn))
        line_spec[line_name] = (vi, ch_specs)
    return c2s, line_spec


C2S, LINE_SPEC = _build_c2s_and_lines()


def mono_powers(x: np.ndarray, max_deg: int) -> List[np.ndarray]:
    pows = [np.ones_like(x)]
    for _ in range(max_deg):
        pows.append(pows[-1] * x)
    return pows


def res_H_gam_complex(n: int, t: mp.mpf | mp.mpc, gamma: str, m: int = 2) -> mp.mpc:
    """Complex-safe -Res_{s=n} H_gamma^(m)(s, t, -n-t) avoiding mp.nint on complex args."""
    if n < max(2, m):
        return mp.mpc(0)
    tv = mp.mpc(t)
    if abs(mp.im(tv)) < mp.mpf("1e-20") and abs(mp.re(tv) - mp.nint(mp.re(tv))) < mp.mpf("1e-20"):
        return mp.mpc(res_H_gam_fast(n, mp.re(tv), gamma, m=m))
    gam = mp.mpf(gamma)
    p1 = mp.mpc(1)
    for j in range(2 + m, 2 + n):
        p1 *= tv + j
    p2 = mp.mpc(1)
    for j in range(-1, n - 2 - m + 1):
        p2 *= tv + j
    inv_denom = mp.mpf(1) / (mp.factorial(n - 2) * mp.factorial(n + m + 1))
    rf_g = mp.mpf(1)
    tot = rf_g * p1 * p2 * inv_denom
    if n == max(2, m):
        return tot
    sgn = 1
    for k in range(3, n + 1):
        sgn = -sgn
        rf_g *= (gam + k - 3) / (k - 2)
        inv_denom *= mp.mpf(n - k + 1) / (n + k + m - 1)
        p1 *= (tv + k + n - 1) / (tv + k + m - 1)
        p2 *= (tv + 1 - k) / (tv + n - k - m + 1)
        tot += sgn * rf_g * p1 * p2 * inv_denom
    return tot


def eval_4pt_target_stu_dF_c(family: str, s: complex, t: complex) -> complex:
    sv, tv = complex(s), complex(t)
    uv = -sv - tv
    stu = sv * tv * uv
    if family == "NEG_DoublePole_n2":
        return stu * (1.0 / ((2.0 - sv) ** 2) + 1.0 / ((2.0 - tv) ** 2) + 1.0 / ((2.0 - uv) ** 2))
    if family == "NEG_DoublePole_n4":
        return stu * (1.0 / ((4.0 - sv) ** 2) + 1.0 / ((4.0 - tv) ** 2) + 1.0 / ((4.0 - uv) ** 2))
    if family == "NEG_Spin2_n2_viol":
        return (sv * sv + tv * tv + uv * uv) * eval_4pt_target_stu_dF_c("S_2_4", sv, tv)
    if family == "NEG_SinglePole_n2":
        return stu * (1.0 / (2.0 - sv) + 1.0 / (2.0 - tv) + 1.0 / (2.0 - uv))
    with mp.workdps(30):
        ms, mt = mp.mpc(sv), mp.mpc(tv)
        mu = -ms - mt
        mstu = ms * mt * mu
        if family == "VS_minus_EH":
            val = mstu * F_VS_mp(ms, mt) - 1
        elif family == "S_2_4":
            val = mstu * eval_Skm_mp(ms, mt, 2, 2)
        elif family in ("H_1_m2", "H_2_m2", "H_3_m2"):
            gam = {"H_1_m2": "1.0", "H_2_m2": "2.0", "H_3_m2": "3.0"}[family]
            abs_max = max(abs(sv), abs(tv), abs(uv), 1.0)
            n_cut = max(130, int(2.4 * (abs_max ** 1.5)) + 95)
            val = mstu * eval_H_gam_mp(ms, mt, gam, m=2, dps=30, N_cut=n_cut, K_fit=16)
        else:
            raise ValueError(family)
        return complex(val)


def eval_4pt_target_res_n_c(family: str, n: int, t: complex) -> complex:
    tv = complex(t)
    if family in ("NEG_DoublePole_n2", "NEG_DoublePole_n4"):
        return 0.0j
    if family == "NEG_SinglePole_n2":
        return complex(1.0) if n == 2 else 0.0j
    if family == "NEG_Spin2_n2_viol":
        u = -float(n) - tv
        return (float(n) ** 2 + tv * tv + u * u) * eval_4pt_target_res_n_c("S_2_4", n, tv)
    with mp.workdps(32):
        mt = mp.mpc(tv)
        if family == "VS_minus_EH":
            val = mp.mpc(1) / (mp.factorial(n) ** 2)
            for j in range(1, n):
                val *= (mt + j) ** 2
        elif family == "S_2_4":
            if n < 2:
                val = mp.mpc(0)
            else:
                p1 = mp.mpc(1)
                for j in range(4, 2 + n):
                    p1 *= mt + j
                p2 = mp.mpc(1)
                for j in range(-1, n - 3):
                    p2 *= mt + j
                val = p1 * p2 / (mp.factorial(n - 2) * mp.factorial(n + 3))
        elif family in ("H_1_m2", "H_2_m2", "H_3_m2"):
            gam = {"H_1_m2": "1.0", "H_2_m2": "2.0", "H_3_m2": "3.0"}[family]
            val = res_H_gam_complex(n, mt, gam, m=2)
        else:
            raise ValueError(family)
        return complex(val)


def classify_ordered_pair_with_levels(ab, n_ab: int, cd, m_cd: int):
    ab_s = tuple(sorted(ab))
    cd_s = tuple(sorted(cd))
    e = [k for k in range(5) if k not in ab_s and k not in cd_s][0]

    def is_mp(p):
        return (p[0] in (0, 1)) and (p[1] in (2, 3, 4))

    def is_pp(p):
        return (p[0] in (2, 3, 4)) and (p[1] in (2, 3, 4))

    if ab_s == (0, 1):
        g = (0, 1, cd_s[0], cd_s[1], e)
        return "D_mm_pp", n_ab, m_cd, g[0], g[1], g[2], g[3], g[4], perm_sign(g), False
    if cd_s == (0, 1):
        g = (0, 1, ab_s[0], ab_s[1], e)
        return "D_mm_pp", m_cd, n_ab, g[0], g[1], g[2], g[3], g[4], perm_sign(g), False
    if is_mp(ab_s) and is_pp(cd_s):
        o01 = 1 - ab_s[0]
        g = (ab_s[0], o01, ab_s[1], cd_s[0], cd_s[1])
        return "D_mp_pp", n_ab, m_cd, g[0], g[2], g[3], g[4], g[1], perm_sign(g), False
    if is_pp(ab_s) and is_mp(cd_s):
        o01 = 1 - cd_s[0]
        g = (cd_s[0], o01, cd_s[1], ab_s[0], ab_s[1])
        return "D_mp_pp", m_cd, n_ab, g[0], g[2], g[3], g[4], g[1], perm_sign(g), False
    assert is_mp(ab_s) and is_mp(cd_s)
    if n_ab <= m_cd:
        g = (0, 1, ab_s[1], cd_s[1], e) if ab_s[0] == 0 else (1, 0, ab_s[1], cd_s[1], e)
        return "D_mp_mp", n_ab, m_cd, g[0], g[2], g[1], g[3], g[4], perm_sign(g), False
    g = (0, 1, cd_s[1], ab_s[1], e) if cd_s[0] == 0 else (1, 0, cd_s[1], ab_s[1], e)
    return "D_mp_mp", m_cd, n_ab, g[0], g[2], g[1], g[3], g[4], perm_sign(g), False


def tr5_hol_complex(sm: Dict[Tuple[int, int], complex], a: int, b: int) -> complex:
    return complex(tr5_hol_exact({k: complex(v) for k, v in sm.items()}, a, b))


class HardenedMultiLevelCauchyModel:
    """Symmetric D_{n,m}=D_{m,n} + O_pp/O_mp split high-m subchannel tails."""

    def __init__(
        self,
        regime: str,
        n_exact: int = 4,
        n_max_cauchy: int = 56,
        sub_dp: bool = True,
        dp_deg_poly: int = 1,
        dt_e: int = 2,
        dt_o: int = 2,
    ) -> None:
        self.regime = regime
        self.n_exact = n_exact
        self.n_max_cauchy = n_max_cauchy
        self.sub_dp = sub_dp
        self.dt_e = dt_e
        self.dt_o = dt_o
        self.allow_n1 = regime in ("FullDegen_AllowN1", "SpinCap_AllowN1")
        self.spincap = regime.startswith("SpinCap")
        self.m0 = 1 if self.allow_n1 else 2

        self.dp_map_e: Dict[Tuple[Any, ...], int] = {}
        self.dp_map_o: Dict[Tuple[Any, ...], int] = {}
        self.dp_list_e: List[Tuple[Any, ...]] = []
        self.dp_list_o: List[Tuple[Any, ...]] = []

        for orb in ("D_mm_pp", "D_mp_pp", "D_mp_mp"):
            for n in range(self.m0, n_exact + 1):
                for m in range(self.m0, n_exact + 1):
                    if orb == "D_mp_mp" and n > m:
                        continue
                    dn_e = 2 if (self.spincap and n == 1) else ((2 * n - 2) if self.spincap else (2 * n))
                    dm_e = 2 if (self.spincap and m == 1) else ((2 * m - 2) if self.spincap else (2 * m))
                    dn_o = 3 if (self.spincap and n == 1) else ((2 * n - 1) if self.spincap else (2 * n + 1))
                    dm_o = 3 if (self.spincap and m == 1) else ((2 * m - 1) if self.spincap else (2 * m + 1))
                    pa_e = 0 if orb == "D_mm_pp" else None
                    pb_e = 0 if orb in ("D_mm_pp", "D_mp_pp") else None
                    pa_o = 1 if orb == "D_mm_pp" else None
                    pb_o = 1 if orb in ("D_mm_pp", "D_mp_pp") else None
                    sym_eq = orb == "D_mp_mp" and n == m

                    for p in range(dn_e + 1):
                        for r in range(min(dn_e - p, dm_e) + 1):
                            if pa_e is not None and (p + r) % 2 != pa_e:
                                continue
                            for q in range(dm_e - r + 1):
                                if pb_e is not None and (q + r) % 2 != pb_e:
                                    continue
                                if sym_eq and p < q:
                                    continue
                                key = (orb, n, m, p, q, r)
                                self.dp_map_e[key] = len(self.dp_list_e)
                                self.dp_list_e.append(key)

                    for p in range(dn_o + 1):
                        for r in range(min(dn_o - p, dm_o) + 1):
                            if pa_o is not None and (p + r) % 2 != pa_o:
                                continue
                            for q in range(dm_o - r + 1):
                                if pb_o is not None and (q + r) % 2 != pb_o:
                                    continue
                                if sym_eq and p < q:
                                    continue
                                key = (orb, n, m, p, q, r)
                                self.dp_map_o[key] = len(self.dp_list_o)
                                self.dp_list_o.append(key)

        ei, oi = len(self.dp_list_e), len(self.dp_list_o)
        self.n_dp_e, self.n_dp_o = ei, oi

        self.loc_blocks = {}
        for orb3 in ("O_mm", "O_pp", "O_mp"):
            for n in range(self.m0, n_exact + 1):
                de = 2 if (self.spincap and n == 1) else ((2 * n - 2) if self.spincap else (2 * n))
                do = 3 if (self.spincap and n == 1) else ((2 * n - 1) if self.spincap else (2 * n + 1))
                se = build_pf_specs(orb3, n, de, [], dp_deg_poly, "even")
                so = build_pf_specs(orb3, n, do, [], dp_deg_poly, "odd")
                self.loc_blocks[(orb3, n, "even")] = (ei, se)
                ei += len(se)
                self.loc_blocks[(orb3, n, "odd")] = (oi, so)
                oi += len(so)

        self.tail_blocks = {}
        for orb3 in ("O_mm", "O_pp", "O_mp"):
            de_t = 2 if self.spincap else 4
            do_t = 1 if self.spincap else 3
            te = build_pf_specs(orb3, n_exact + 1, de_t, [("mn", 2)], 1, "even")
            to = build_pf_specs(orb3, n_exact + 1, do_t, [("mn", 3)], 0, "odd")
            betas_e = (-0.5, 0.2)
            betas_o = (0.3, 0.85)
            self.tail_blocks[(orb3, "even")] = (ei, te, betas_e)
            ei += len(te) * len(betas_e)
            self.tail_blocks[(orb3, "odd")] = (oi, to, betas_o)
            oi += len(to) * len(betas_o)

        self.betas_e = (-0.5, 0.2)
        self.betas_o = (-0.1, 0.5)
        self.ms_tail = np.arange(n_exact + 1, max(28, n_exact + 24), dtype=np.float64)
        self.rn_tail_e = {}
        self.rn_tail_o = {}
        for orb3 in ("O_mm", "O_pp", "O_mp"):
            n_grps = 1 if orb3 == "O_mm" else 2
            for n in range(self.m0, n_exact + 1):
                dn_e = 2 if (self.spincap and n == 1) else ((2 * n - 2) if self.spincap else (2 * n))
                dn_o = 3 if (self.spincap and n == 1) else ((2 * n - 1) if self.spincap else (2 * n + 1))
                se = [
                    (bi, p, q, r)
                    for bi in range(len(self.betas_e))
                    for p in range(dn_e + 1)
                    for r in range(min(dn_e - p, dt_e) + 1)
                    if not (orb3 == "O_mm" and (p + r) % 2 != 0)
                    for q in range(dt_e - r + 1)
                    if not (orb3 == "O_mm" and (q + r) % 2 != 0)
                ]
                so = [
                    (bi, p, q, r)
                    for bi in range(len(self.betas_o))
                    for p in range(dn_o + 1)
                    for r in range(min(dn_o - p, dt_o) + 1)
                    if not (orb3 == "O_mm" and (p + r) % 2 != 1)
                    for q in range(dt_o - r + 1)
                    if not (orb3 == "O_mm" and (q + r) % 2 != 1)
                ]
                self.rn_tail_e[(orb3, n)] = (
                    ei,
                    len(se),
                    np.array([x[0] for x in se], dtype=np.int64),
                    np.array([x[1] for x in se], dtype=np.int64),
                    np.array([x[2] for x in se], dtype=np.int64),
                    np.array([x[3] for x in se], dtype=np.int64),
                )
                ei += len(se) * n_grps
                self.rn_tail_o[(orb3, n)] = (
                    oi,
                    len(so),
                    np.array([x[0] for x in so], dtype=np.int64),
                    np.array([x[1] for x in so], dtype=np.int64),
                    np.array([x[2] for x in so], dtype=np.int64),
                    np.array([x[3] for x in so], dtype=np.int64),
                )
                oi += len(so) * n_grps

        self.n_even = ei
        self.n_odd = oi

        self.can_sub_tails = {}
        for orb3, (can_a, can_b) in ORBIT_CANONICAL_PAIR.items():
            rem = [k for k in range(5) if k not in (can_a, can_b)]
            entries = []
            for c, d in ((rem[0], rem[1]), (rem[0], rem[2]), (rem[1], rem[2])):
                e = [k for k in rem if k not in (c, d)][0]
                if orb3 == "O_mm":
                    grp, sg_c = 0, perm_sign((0, 1, c, d, e))
                elif orb3 == "O_pp":
                    grp, sg_c = (0, 1) if (c, d) == (0, 1) else (1, 1 if c == 0 else -1)
                else:
                    grp, sg_c = (0, 1) if (c, d) == (3, 4) else (1, 1 if d == 3 else -1)
                entries.append(
                    (
                        grp,
                        sg_c,
                        p_idx(c, d),
                        p_idx(can_a, e),
                        p_idx(can_b, e),
                        p_idx(c, e),
                        p_idx(d, e),
                        p_idx(can_a, c),
                        p_idx(can_a, d),
                        p_idx(can_b, c),
                        p_idx(can_b, d),
                    )
                )
            self.can_sub_tails[orb3] = entries

        self.orb_tables = {}
        for orb3 in ("O_mm", "O_pp", "O_mp"):
            stab = ORBIT_STABILIZERS[orb3]
            can_a, can_b = ORBIT_CANONICAL_PAIR[orb3]
            sub_pairs = SUB_PAIRS[orb3]
            tabs = []
            for h in stab:
                vecs: Dict[str, Any] = {
                    "xs1": np.zeros(10),
                    "xs2": np.zeros(10),
                    "uk": [],
                    "Xab": [],
                    "Xcd": [],
                    "Z": [],
                }
                for basis_k in range(10):
                    sm_b = {p: (1.0 if i == basis_k else 0.0) for i, p in enumerate(PAIRS10)}
                    sm_h = apply_perm_smap(sm_b, h)
                    _, _, _, x1, x2 = orbit_coords(orb3, sm_h)
                    vecs["xs1"][basis_k] = x1
                    vecs["xs2"][basis_k] = x2
                for (c, d), e in sub_pairs:
                    v_u = np.zeros(10)
                    v_xa = np.zeros(10)
                    v_xc = np.zeros(10)
                    v_z = np.zeros(10)
                    for basis_k in range(10):
                        sm_b = {p: (1.0 if i == basis_k else 0.0) for i, p in enumerate(PAIRS10)}
                        sm_h = apply_perm_smap(sm_b, h)

                        def g(ii, jj):
                            return sm_h[(ii, jj)] if ii < jj else sm_h[(jj, ii)]

                        v_u[basis_k] = g(c, d)
                        v_xa[basis_k] = g(can_a, e) - g(can_b, e)
                        v_xc[basis_k] = g(c, e) - g(d, e)
                        v_z[basis_k] = g(can_a, c) - g(can_a, d) - g(can_b, c) + g(can_b, d)
                    vecs["uk"].append(v_u)
                    vecs["Xab"].append(v_xa)
                    vecs["Xcd"].append(v_xc)
                    vecs["Z"].append(v_z)
                tabs.append(vecs)
            W_xs1 = np.stack([t["xs1"] for t in tabs], axis=1)
            W_xs2 = np.stack([t["xs2"] for t in tabs], axis=1)
            W_uk = np.stack([np.stack([t["uk"][k] for t in tabs], axis=1) for k in range(3)], axis=0)
            W_xa = np.stack([np.stack([t["Xab"][k] for t in tabs], axis=1) for k in range(3)], axis=0)
            W_xc = np.stack([np.stack([t["Xcd"][k] for t in tabs], axis=1) for k in range(3)], axis=0)
            W_z = np.stack([np.stack([t["Z"][k] for t in tabs], axis=1) for k in range(3)], axis=0)
            sgns_e = np.ones(len(stab), dtype=np.float64) / len(stab)
            sgns_o = np.array([float(perm_sign(h)) for h in stab], dtype=np.float64) / len(stab)
            self.orb_tables[orb3] = (W_xs1, W_xs2, W_uk, W_xa, W_xc, W_z, sgns_e, sgns_o)

        self.ch_perm_mat = {}
        for a in range(5):
            for b in range(a + 1, 5):
                orb3, perm3, sgn_p3 = channel_orbit_and_perm(a, b)
                P = np.zeros((10, 10), dtype=np.float64)
                for basis_k in range(10):
                    sm_b = {p: (1.0 if i == basis_k else 0.0) for i, p in enumerate(PAIRS10)}
                    sm_p = apply_perm_smap(sm_b, perm3)
                    for row, p in enumerate(PAIRS10):
                        P[basis_k, row] = sm_p[p]
                self.ch_perm_mat[(a, b)] = (orb3, P, sgn_p3)

        self.dp_dispatch = {}
        for a in range(5):
            for b in range(a + 1, 5):
                rem = [k for k in range(5) if k not in (a, b)]
                cds = ((rem[0], rem[1]), (rem[0], rem[2]), (rem[1], rem[2]))
                for n_p in range(self.m0, self.n_exact + 1):
                    items = []
                    for c, d in cds:
                        i_cd = p_idx(c, d)
                        for m_p in range(self.m0, self.n_exact + 1):
                            orb, nc, mc, a0, b0, c0, d0, e0, sg, _ = classify_ordered_pair_with_levels(
                                (a, b), n_p, (c, d), m_p
                            )
                            dn_e = 2 if (self.spincap and nc == 1) else ((2 * nc - 2) if self.spincap else (2 * nc))
                            dm_e = 2 if (self.spincap and mc == 1) else ((2 * mc - 2) if self.spincap else (2 * mc))
                            dn_o = 3 if (self.spincap and nc == 1) else ((2 * nc - 1) if self.spincap else (2 * nc + 1))
                            dm_o = 3 if (self.spincap and mc == 1) else ((2 * mc - 1) if self.spincap else (2 * mc + 1))
                            pa_e = 0 if orb == "D_mm_pp" else None
                            pb_e = 0 if orb in ("D_mm_pp", "D_mp_pp") else None
                            pa_o = 1 if orb == "D_mm_pp" else None
                            pb_o = 1 if orb in ("D_mm_pp", "D_mp_pp") else None
                            sym_eq = orb == "D_mp_mp" and nc == mc
                            e_idx, e_p, e_q, e_r, e_sw = [], [], [], [], []
                            for p in range(dn_e + 1):
                                for r in range(min(dn_e - p, dm_e) + 1):
                                    if pa_e is not None and (p + r) % 2 != pa_e:
                                        continue
                                    for q in range(dm_e - r + 1):
                                        if pb_e is not None and (q + r) % 2 != pb_e:
                                            continue
                                        if sym_eq and p < q:
                                            continue
                                        e_idx.append(self.dp_map_e[(orb, nc, mc, p, q, r)])
                                        e_p.append(p)
                                        e_q.append(q)
                                        e_r.append(r)
                                        e_sw.append(sym_eq and p != q)
                            o_idx, o_p, o_q, o_r, o_sw = [], [], [], [], []
                            for p in range(dn_o + 1):
                                for r in range(min(dn_o - p, dm_o) + 1):
                                    if pa_o is not None and (p + r) % 2 != pa_o:
                                        continue
                                    for q in range(dm_o - r + 1):
                                        if pb_o is not None and (q + r) % 2 != pb_o:
                                            continue
                                        if sym_eq and p < q:
                                            continue
                                        o_idx.append(self.dp_map_o[(orb, nc, mc, p, q, r)])
                                        o_p.append(p)
                                        o_q.append(q)
                                        o_r.append(r)
                                        o_sw.append(sym_eq and p != q)
                            items.append(
                                (
                                    i_cd,
                                    float(m_p),
                                    1.0 / (nc + 1.0),
                                    1.0 / (mc + 1.0),
                                    1.0 / min(nc + 1.0, mc + 1.0),
                                    p_idx(a0, e0),
                                    p_idx(b0, e0),
                                    p_idx(c0, e0),
                                    p_idx(d0, e0),
                                    p_idx(a0, c0),
                                    p_idx(a0, d0),
                                    p_idx(b0, c0),
                                    p_idx(b0, d0),
                                    float(sg),
                                    max(dn_e, dn_o),
                                    max(dm_e, dm_o),
                                    min(max(dn_e, dn_o), max(dm_e, dm_o)),
                                    np.array(e_idx, dtype=np.int64),
                                    np.array(e_p, dtype=np.int64),
                                    np.array(e_q, dtype=np.int64),
                                    np.array(e_r, dtype=np.int64),
                                    np.array(e_sw, dtype=bool),
                                    np.array(o_idx, dtype=np.int64),
                                    np.array(o_p, dtype=np.int64),
                                    np.array(o_q, dtype=np.int64),
                                    np.array(o_r, dtype=np.int64),
                                    np.array(o_sw, dtype=bool),
                                )
                            )
                    self.dp_dispatch[(a, b, n_p)] = items

    def _eval_pf_s10(self, orb3: str, n_level: int, S10_can: np.ndarray, specs, parity: str) -> np.ndarray:
        n_pts = len(S10_can)
        dt = S10_can.dtype
        out = np.empty((n_pts, len(specs)), dtype=dt)
        if not specs or not n_pts:
            return out
        W_xs1, W_xs2, W_uk, W_xa, W_xc, W_z, sgns_e, sgns_o = self.orb_tables[orb3]
        sgns = sgns_e if parity == "even" else sgns_o
        inv_n = 1.0 / (float(n_level) + 1.0)
        xs1 = (S10_can @ W_xs1) * inv_n
        xs2 = (S10_can @ W_xs2) * inv_n
        uk = np.einsum("ni,kij->knj", S10_can, W_uk)
        xa = np.einsum("ni,kij->knj", S10_can, W_xa) * inv_n
        xc = np.einsum("ni,kij->knj", S10_can, W_xc) * inv_n
        zz = np.einsum("ni,kij->knj", S10_can, W_z) * inv_n
        n_f = float(n_level)
        for ci, sp in enumerate(specs):
            if sp[0] == "pole":
                _, m_tag, k_u, pa, pb, pc = sp
                mv = (
                    1.0
                    if m_tag == "m1"
                    else (
                        2.0
                        if m_tag == "m2"
                        else (n_f if m_tag == "mn" else (n_f + 1.0 if m_tag == "mnp1" else n_f - 1.0))
                    )
                )
                if mv < 1.0:
                    out[:, ci] = 0.0
                    continue
                val = (xa[k_u] ** pa) * (xc[k_u] ** pb) * (zz[k_u] ** pc) / (uk[k_u] - mv)
            else:
                _, p, q, a, b = sp
                val = (xs1 ** p) * (xs2 ** q) * ((uk[0] * inv_n) ** a) * ((uk[1] * inv_n) ** b)
            out[:, ci] = val @ sgns
        return out

    def eval_tail_slice_s10(
        self, S10: np.ndarray, a: int, b: int, n_pole: int, parity: str
    ) -> Tuple[int, np.ndarray]:
        """Sparse evaluation of n_pole > n_exact tail columns only (avoids full-width zero allocation)."""
        orb3, P3, sgn_p3 = self.ch_perm_mat[(a, b)]
        S10_can = S10 @ P3
        cs, sp, betas = self.tail_blocks[(orb3, parity)]
        if not sp or len(S10) == 0:
            return cs, np.zeros((len(S10), 0), dtype=S10.dtype)
        base = self._eval_pf_s10(orb3, n_pole, S10_can, sp, parity)
        if parity == "odd":
            base = sgn_p3 * base
        cols = [((float(n_pole) / float(self.n_exact + 1)) ** beta) * base for beta in betas]
        return cs, np.hstack(cols)

    def eval_res_parity_s10(self, S10: np.ndarray, a: int, b: int, n_pole: int, parity: str) -> np.ndarray:
        """Vectorized evaluation of exact residue block for a single parity sector."""
        n_pts = len(S10)
        dt = S10.dtype
        width = self.n_even if parity == "even" else self.n_odd
        M = np.zeros((n_pts, width), dtype=dt)
        if n_pole < self.m0 or n_pts == 0:
            return M
        orb3, P3, sgn_p3 = self.ch_perm_mat[(a, b)]
        S10_can = S10 @ P3
        if n_pole <= self.n_exact:
            for item in self.dp_dispatch[(a, b, n_pole)]:
                (
                    i_cd, mp_f, inv_na, inv_mc, inv_min,
                    iae, ibe, ice, ide, iac, iad, ibc, ibd,
                    sg, mx_dn, mx_dm, mx_r,
                    ei, ep, eq, er, esw, oi, op, oq, orr, osw,
                ) = item
                idx_a = ei if parity == "even" else oi
                if not len(idx_a):
                    continue
                p_a = ep if parity == "even" else op
                q_a = eq if parity == "even" else oq
                r_a = er if parity == "even" else orr
                sw_a = esw if parity == "even" else osw
                ker = (1.0 / (S10[:, i_cd] - mp_f)) + ((1.0 / mp_f) if self.sub_dp else 0.0)
                Xab = (S10[:, iae] - S10[:, ibe]) * inv_na
                Xcd = (S10[:, ice] - S10[:, ide]) * inv_mc
                Z = (S10[:, iac] - S10[:, iad] - S10[:, ibc] + S10[:, ibd]) * inv_min
                Xp_a = np.stack(mono_powers(Xab, int(p_a.max()) if parity == "even" else mx_dn), axis=0)
                Yp_a = np.stack(mono_powers(Xcd, int(q_a.max()) if parity == "even" else mx_dm), axis=0)
                Zp_a = np.stack(mono_powers(Z, int(r_a.max())), axis=0)
                terms = Xp_a[p_a] * Yp_a[q_a]
                if np.any(sw_a):
                    terms[sw_a] += Xp_a[q_a[sw_a]] * Yp_a[p_a[sw_a]]
                scale_ker = ker if parity == "even" else (sg * ker)
                terms *= Zp_a[r_a] * scale_ker[None, :]
                np.add.at(M.T, idx_a, terms)

            cs, sp = self.loc_blocks[(orb3, n_pole, parity)]
            if sp:
                val = self._eval_pf_s10(orb3, n_pole, S10_can, sp, parity)
                M[:, cs : cs + len(sp)] = val if parity == "even" else (sgn_p3 * val)

            ms = self.ms_tail
            inv_na = 1.0 / (n_pole + 1.0)
            inv_m_top = 1.0 / (self.n_exact + 2.0)
            inv_ms = 1.0 / (ms + 1.0)
            sub_ker_0 = (1.0 / ms) if self.sub_dp else 0.0
            rt_info = self.rn_tail_e[(orb3, n_pole)] if parity == "even" else self.rn_tail_o[(orb3, n_pole)]
            cs_rt, n_rt, rt_bi, rt_p, rt_q, rt_r = rt_info
            if n_rt:
                dt_par = self.dt_e if parity == "even" else self.dt_o
                betas = self.betas_e if parity == "even" else self.betas_o
                w_mat = np.stack([(ms / float(self.n_exact + 1)) ** b_exp for b_exp in betas], axis=0)
                max_p_rt = int(rt_p.max())
                max_r_rt = int(rt_r.max())
                for grp, sg_c, icd, iae, ibe, ice, ide, iac, iad, ibc, ibd in self.can_sub_tails[orb3]:
                    scd = S10_can[:, icd]
                    ker = (1.0 / (scd[:, None] - ms[None, :])) + sub_ker_0
                    Xab = (S10_can[:, iae] - S10_can[:, ibe]) * inv_na
                    Xcd_m = (S10_can[:, ice] - S10_can[:, ide])[:, None] * inv_ms[None, :]
                    Z = (S10_can[:, iac] - S10_can[:, iad] - S10_can[:, ibc] + S10_can[:, ibd]) * inv_m_top
                    Xp_a = np.stack(mono_powers(Xab, max_p_rt), axis=0)
                    Zp_a = np.stack(mono_powers(Z, max_r_rt), axis=0)
                    Yq = [ker]
                    for _ in range(dt_par):
                        Yq.append(Yq[-1] * Xcd_m)
                    C_grid = np.stack(
                        [np.stack([(Yq[q] * w_mat[bi][None, :]).sum(axis=1) for q in range(dt_par + 1)], axis=0) for bi in range(2)],
                        axis=0,
                    )
                    off = cs_rt + grp * n_rt
                    blk = (Xp_a[rt_p] * Zp_a[rt_r] * C_grid[rt_bi, rt_q]).T
                    if parity == "odd":
                        blk = (sgn_p3 * sg_c) * blk
                    M[:, off : off + n_rt] += blk
        else:
            cs, blk = self.eval_tail_slice_s10(S10, a, b, n_pole, parity)
            if blk.shape[1]:
                M[:, cs : cs + blk.shape[1]] = blk
        return M

    def eval_res_batch_s10(self, S10: np.ndarray, a: int, b: int, n_pole: int) -> Tuple[np.ndarray, np.ndarray]:
        return (
            self.eval_res_parity_s10(S10, a, b, n_pole, "even"),
            self.eval_res_parity_s10(S10, a, b, n_pole, "odd"),
        )


def fast_c_step_even(mod: HardenedMultiLevelCauchyModel, line_name: str, cyc_bases, S_froms, S_tos) -> np.ndarray:
    cyc_arr = np.asarray(cyc_bases)
    sf, st = np.asarray(S_froms), np.asarray(S_tos)
    dt = np.complex128 if (np.iscomplexobj(cyc_arr) or np.iscomplexobj(sf) or np.iscomplexobj(st)) else np.float64
    acc = np.zeros((len(cyc_arr), mod.n_even), dtype=dt)
    vi, ch_specs = LINE_SPEC[line_name]
    for a, b, sgn, coeff in ch_specs:
        sh = cyc_arr @ coeff
        for N in range(mod.m0, min(mod.n_exact, mod.n_max_cauchy) + 1):
            pv = sh + sgn * N
            cp = cyc_arr.astype(dt).copy()
            cp[:, vi] = pv
            S10 = cp @ C2S.T
            ker = sgn * (1.0 / (st - pv) - 1.0 / (sf - pv))
            Me = mod.eval_res_parity_s10(S10, a, b, N, "even")
            acc += ker[:, None] * Me
        for N in range(mod.n_exact + 1, mod.n_max_cauchy + 1):
            pv = sh + sgn * N
            cp = cyc_arr.astype(dt).copy()
            cp[:, vi] = pv
            S10 = cp @ C2S.T
            ker = sgn * (1.0 / (st - pv) - 1.0 / (sf - pv))
            cs, blk = mod.eval_tail_slice_s10(S10, a, b, N, "even")
            if blk.shape[1]:
                acc[:, cs : cs + blk.shape[1]] += ker[:, None] * blk
    return acc


def fast_c_step_odd(mod: HardenedMultiLevelCauchyModel, line_name: str, cyc_bases, S_as, S_bs, S_tos) -> np.ndarray:
    cyc_arr = np.asarray(cyc_bases)
    sa, sb, st = np.asarray(S_as), np.asarray(S_bs), np.asarray(S_tos)
    dt = np.complex128 if (np.iscomplexobj(cyc_arr) or np.iscomplexobj(st)) else np.float64
    acc = np.zeros((len(cyc_arr), mod.n_odd), dtype=dt)
    vi, ch_specs = LINE_SPEC[line_name]
    for a, b, sgn, coeff in ch_specs:
        sh = cyc_arr @ coeff
        for N in range(mod.m0, min(mod.n_exact, mod.n_max_cauchy) + 1):
            pv = sh + sgn * N
            cp = cyc_arr.astype(dt).copy()
            cp[:, vi] = pv
            S10 = cp @ C2S.T
            ker = sgn * ((st - sa) * (st - sb)) / ((st - pv) * (sa - pv) * (sb - pv))
            Mo = mod.eval_res_parity_s10(S10, a, b, N, "odd")
            acc += ker[:, None] * Mo
        for N in range(mod.n_exact + 1, mod.n_max_cauchy + 1):
            pv = sh + sgn * N
            cp = cyc_arr.astype(dt).copy()
            cp[:, vi] = pv
            S10 = cp @ C2S.T
            ker = sgn * ((st - sa) * (st - sb)) / ((st - pv) * (sa - pv) * (sb - pv))
            cs, blk = mod.eval_tail_slice_s10(S10, a, b, N, "odd")
            if blk.shape[1]:
                acc[:, cs : cs + blk.shape[1]] += ker[:, None] * blk
    return acc


def safe_c(v: complex) -> bool:
    if abs(complex(v).imag) > 0.03:
        return True
    vr = float(complex(v).real)
    return abs(vr) > 0.05 if vr < 0.7 else abs(vr - round(vr)) > 0.08


def regge_safe_line(Y_base: np.ndarray, k_line: int, max_fixed_re: float = 0.45) -> bool:
    s10 = Y_base @ C2S.T
    return not any(abs(C2S[idx_c, k_line]) < 0.5 and float(complex(v).real) > max_fixed_re for idx_c, v in enumerate(s10))


def line_hop_safe(Y_base: np.ndarray, k_line: int, S_target: complex, min_pole_dist: float = 0.04, max_fixed_re: float = 0.45) -> bool:
    if not regge_safe_line(Y_base, k_line, max_fixed_re=max_fixed_re):
        return False
    vi, ch_specs = LINE_SPEC[LINES[k_line]]
    for a, b, sgn, coeff in ch_specs:
        sh = complex(Y_base @ coeff)
        for n_t in range(1, 35):
            pv = sh + sgn * n_t
            if abs(S_target - pv) < min_pole_dist or abs(pv - Y_base[k_line]) < 0.04:
                return False
            cp = Y_base.copy()
            cp[vi] = pv
            s10 = cp @ C2S.T
            for idx_c, v in enumerate(s10):
                if PAIRS10[idx_c] == (a, b):
                    continue
                if (
                    abs(complex(v).imag) < 0.025
                    and float(complex(v).real) >= 0.7
                    and abs(float(complex(v).real) - round(float(complex(v).real))) < 0.045
                ):
                    return False
    return True


def _check_anchor(X: np.ndarray) -> bool:
    s10 = X @ C2S.T
    if any(v > 0.42 or abs(v - round(v)) < 0.06 for v in s10):
        return False
    for vi, cs in LINE_SPEC.values():
        for a, b, sgn, cf in cs:
            sh = float(X @ cf)
            for N in range(1, 16):
                pv = sh + sgn * N
                if abs(pv - X[vi]) < 0.055:
                    return False
                cp = X.copy()
                cp[vi] = pv
                for idx_c, v in enumerate(cp @ C2S.T):
                    if PAIRS10[idx_c] != (a, b) and v >= 0.7 and abs(v - round(v)) < 0.055:
                        return False
    return True


def build_anchors(n_anchors: int = 4) -> List[np.ndarray]:
    rng = np.random.default_rng(123)
    anchors = [np.array([-0.2713, -0.2071, -0.3137, -0.1683, -0.2491], dtype=np.float64)]
    for _ in range(6000):
        X = np.round(rng.uniform(-0.55, -0.06, 5), 4)
        if _check_anchor(X):
            anchors.append(X)
        if len(anchors) >= n_anchors:
            break
    return anchors


def generate_kinematic_dataset(n_exact: int, nw_low: int = 160, nw_top: int = 240, nw_ho_lvl: int = 180) -> Dict[str, Any]:
    """Deterministic multi-level kinematics shared across all 4 regimes for fixed n_exact."""
    anchors = build_anchors(4)
    smax = 2.6 + 0.65 * max(0, n_exact - 3)
    smax_res = 3.35 + 0.55 * max(0, n_exact - 3)

    bnd_tr: List[Tuple[int, int, complex, int, complex]] = []
    bnd_te: List[Tuple[int, int, complex, int, complex]] = []
    bnd_tr_meta: List[Tuple[complex, complex, complex]] = []
    bnd_te_meta: List[Tuple[complex, complex, complex]] = []

    crs_tr_l, crs_tr_r, crs_te_l, crs_te_r = [], [], [], []
    dvals = [
        -0.28, -0.18, -0.09, 0.05, 0.14, 0.23,
        -0.25 + 0.26j, -0.05 + 0.28j, 0.22 + 0.26j, 0.60 + 0.26j, 1.15 + 0.26j,
        -0.18 - 0.25j, 0.35 - 0.26j, 0.90 - 0.26j,
    ]
    if n_exact >= 4:
        dvals.extend([1.75 + 0.26j, 1.50 - 0.26j])
    if n_exact >= 5:
        dvals.extend([2.35 + 0.26j, 2.15 - 0.26j])

    for ai, X0 in enumerate(anchors):
        for ka in range(5):
            _, ch_a = LINE_SPEC[LINES[ka]]
            for a, b, _, coeff_a in ch_a:
                if (a, b) == (0, 1):
                    continue
                Sa = complex(X0 @ coeff_a)
                Y = X0.astype(np.complex128)
                Y[ka] = Sa
                if max(abs(v) for v in (Y @ C2S.T)) > 0.9 or not line_hop_safe(X0.astype(np.complex128), ka, Sa, 0.04):
                    continue
                p_ab = PAIRS10.index((a, b))
                for kb in range(5):
                    if kb == ka or abs(C2S[p_ab, kb]) > 0.5 or not regge_safe_line(Y, kb):
                        continue
                    _, ch_b = LINE_SPEC[LINES[kb]]
                    Sb_list: List[complex] = [X0[kb] + d for d in (-0.18, -0.09, 0.08, 0.17)]
                    for _, _, sgn_b, coeff_b in ch_b:
                        sh_ef = complex(Y @ coeff_b)
                        for nl in range(1, n_exact + 1):
                            for off in (0.09j, 0.22j, -0.25 + 0.12j, -0.5 + 0.18j):
                                Sb_list.append(sh_ef + sgn_b * (nl + off))
                    pts = []
                    seen: List[complex] = []
                    for Sb in Sb_list:
                        if abs(Sb) > smax or any(abs(Sb - p) < 1e-3 for p in seen):
                            continue
                        if not line_hop_safe(Y, kb, Sb, 0.04):
                            continue
                        seen.append(Sb)
                        cyc = Y.copy()
                        cyc[kb] = Sb
                        s10 = cyc @ C2S.T
                        sm = {p: s10[i] for i, p in enumerate(PAIRS10)}
                        if max(abs(v) for v in s10) > smax + 0.1 or not all(safe_c(v) for pk, v in sm.items() if pk != (a, b)):
                            continue
                        t5h = tr5_hol_complex(sm, a, b)
                        rem = [u for u in range(5) if u not in (a, b)]
                        s4, t4 = sm[(rem[0], rem[1])], sm[(rem[1], rem[2])]
                        if abs(t5h) < 0.05 or min(abs(s4), abs(t4), abs(s4 + t4)) < 0.05:
                            continue
                        pts.append(((ai, ka, Sa, kb, Sb), (t5h, s4, t4)))
                    for j_p, (req, meta) in enumerate(pts):
                        if len(pts) >= 4 and j_p % 4 == 1:
                            bnd_te.append(req)
                            bnd_te_meta.append(meta)
                        else:
                            bnd_tr.append(req)
                            bnd_tr_meta.append(meta)
        for ka, kb in PAIRS10:
            ptsc = []
            for da in dvals:
                for db in dvals:
                    Z = X0.astype(np.complex128)
                    Z[ka] += da
                    Z[kb] += db
                    Ya = X0.astype(np.complex128)
                    Ya[ka] += da
                    Yb = X0.astype(np.complex128)
                    Yb[kb] += db
                    s10_z = Z @ C2S.T
                    if (
                        max(abs(v) for v in s10_z) <= smax + 0.1
                        and all(safe_c(v) for v in s10_z)
                        and line_hop_safe(X0.astype(np.complex128), ka, Z[ka], 0.04)
                        and line_hop_safe(X0.astype(np.complex128), kb, Z[kb], 0.04)
                        and line_hop_safe(Ya, kb, Z[kb], 0.04)
                        and line_hop_safe(Yb, ka, Z[ka], 0.04)
                    ):
                        ptsc.append(((ai, ka, Z[ka], kb, Z[kb]), (ai, kb, Z[kb], ka, Z[ka])))
            for j_p, (pl, pr) in enumerate(ptsc):
                if len(ptsc) >= 4 and j_p % 4 == 1:
                    crs_te_l.append(pl)
                    crs_te_r.append(pr)
                else:
                    crs_tr_l.append(pl)
                    crs_tr_r.append(pr)

    def sample_level_residues(n: int, nw: int, seed: int) -> Dict[str, Any]:
        rng2 = np.random.default_rng(seed)
        smax_lvl = max(smax_res, float(n) + 2.2)
        tr_chunks, ho_chunks = [], []
        for orb_tag in ("O_mm", "O_pp", "O_mp_a", "O_mp_b"):
            cycs, t5s, prefs, t4s = [], [], [], []
            for k in range(nw * 24):
                a1, a3 = rng2.uniform(-0.45, -0.06, 2)
                a2 = rng2.uniform(0.3, 1.5) + (0.20j if k % 2 == 1 else -0.20j)
                if k % 3 == 0:
                    a3 = rng2.uniform(-1.35, 1.15) + 0.16j
                if orb_tag == "O_mm":
                    cyc = [float(n), a1, 0.0, a2, a3]
                    ab, ij = (0, 1), (2, 3)
                elif orb_tag == "O_pp":
                    cyc = [a1, a2, float(n), a3, 0.0]
                    ab, ij = (2, 3), (0, 4)
                elif orb_tag == "O_mp_a":
                    cyc = [-a1 - float(n), a1, a2, 0.0, a3]
                    ab, ij = (0, 2), (3, 4)
                else:
                    cyc = [a2 - a1 - float(n), a1, a3 - a1, a2, a3]
                    ab, ij = (0, 2), (1, 3)
                s10 = np.array(cyc, dtype=np.complex128) @ C2S.T
                sm = {p: s10[i] for i, p in enumerate(PAIRS10)}
                rem = [u for u in range(5) if u not in ab]
                rem_vals = [complex(sm[(rem[ii], rem[jj])]) for ii in range(3) for jj in range(ii + 1, 3)]
                if max(abs(v) for v in rem_vals) > smax_lvl:
                    continue
                if any(
                    abs(v.imag) < 0.04 and float(v.real) >= 0.7 and abs(float(v.real) - round(float(v.real))) < 0.06
                    for v in rem_vals
                ):
                    continue
                t5h = tr5_hol_complex(sm, ij[0], ij[1])
                if abs(t5h) < 0.03:
                    continue
                if orb_tag == "O_mm":
                    pref, t4 = -float(n) * sm[(0, 4)] * sm[(1, 4)], sm[(0, 4)]
                elif orb_tag == "O_pp":
                    pref, t4 = -float(n) * sm[(1, 2)] * sm[(1, 3)], sm[(1, 2)]
                elif orb_tag == "O_mp_a":
                    pref, t4 = -float(n) * sm[(0, 1)] * sm[(1, 2)], sm[(0, 1)]
                else:
                    pref, t4 = -float(n) * sm[(0, 4)] * sm[(2, 4)], sm[(0, 4)]
                if min(abs(t4), abs(-float(n) - t4)) > 1.85:
                    continue
                cycs.append(cyc)
                t5s.append(t5h)
                prefs.append(complex(pref))
                t4s.append(complex(t4))
                if len(cycs) >= nw:
                    break
            if not cycs:
                raise RuntimeError(f"No valid residue points generated for n={n}, orbit={orb_tag}")
            S10_b = np.array(cycs, dtype=np.complex128) @ C2S.T
            ho_mask = np.array([(i % 4 == 3) for i in range(len(cycs))], dtype=bool)
            tr_mask = ~ho_mask
            if np.any(tr_mask):
                tr_chunks.append((ab, S10_b[tr_mask], np.array(t5s)[tr_mask], np.array(prefs)[tr_mask], np.array(t4s)[tr_mask]))
            if np.any(ho_mask):
                ho_chunks.append((ab, S10_b[ho_mask], np.array(t5s)[ho_mask], np.array(prefs)[ho_mask], np.array(t4s)[ho_mask]))
        return {"n": n, "tr": tr_chunks, "ho": ho_chunks}

    res_levels: Dict[int, Dict[str, Any]] = {}
    for n in range(1, n_exact + 1):
        nw = nw_top if n >= 3 else nw_low
        if n_exact >= 5 and n == 5:
            nw = int(nw_top * 1.45)
        elif n_exact >= 5 and n == 4:
            nw = int(nw_top * 1.15)
        res_levels[n] = sample_level_residues(n, nw, seed=777 + 31 * n + n_exact)
    ho_extra_levels: Dict[int, Dict[str, Any]] = {}
    for n_ho in (4, 5):
        if n_ho > n_exact:
            ho_extra_levels[n_ho] = sample_level_residues(n_ho, nw_ho_lvl, seed=1777 + 41 * n_ho)

    return {
        "anchors": anchors,
        "bnd_tr": bnd_tr,
        "bnd_te": bnd_te,
        "bnd_tr_meta": bnd_tr_meta,
        "bnd_te_meta": bnd_te_meta,
        "crs_tr_l": crs_tr_l,
        "crs_tr_r": crs_tr_r,
        "crs_te_l": crs_te_l,
        "crs_te_r": crs_te_r,
        "res_levels": res_levels,
        "ho_extra_levels": ho_extra_levels,
    }


def compute_target_vectors(dataset: Dict[str, Any], families: Sequence[str]) -> Dict[str, Dict[str, Any]]:
    cache: Dict[str, Dict[str, Any]] = {}
    for fam in families:
        b_bnd = np.array(
            [t5h * eval_4pt_target_stu_dF_c(fam, s4, t4) for (t5h, s4, t4) in dataset["bnd_tr_meta"]],
            dtype=np.complex128,
        )
        b_ob = np.array(
            [t5h * eval_4pt_target_stu_dF_c(fam, s4, t4) for (t5h, s4, t4) in dataset["bnd_te_meta"]],
            dtype=np.complex128,
        )
        res_tr = {}
        res_ho = {}
        for n, blk in dataset["res_levels"].items():
            tr_vals = []
            for _, _, t5s, prefs, t4s in blk["tr"]:
                r4s = np.array([eval_4pt_target_res_n_c(fam, n, t4) for t4 in t4s], dtype=np.complex128)
                tr_vals.append(t5s * prefs * r4s)
            ho_vals = []
            for _, _, t5s, prefs, t4s in blk["ho"]:
                r4s = np.array([eval_4pt_target_res_n_c(fam, n, t4) for t4 in t4s], dtype=np.complex128)
                ho_vals.append(t5s * prefs * r4s)
            tv_tr = np.concatenate(tr_vals)
            tv_ho = np.concatenate(ho_vals)
            res_tr[n] = np.concatenate([tv_tr.real, tv_tr.imag])
            res_ho[n] = np.concatenate([tv_ho.real, tv_ho.imag])
        extra_ho = {}
        for n_ho, blk in dataset["ho_extra_levels"].items():
            all_vals = []
            for part in ("tr", "ho"):
                for _, _, t5s, prefs, t4s in blk[part]:
                    r4s = np.array([eval_4pt_target_res_n_c(fam, n_ho, t4) for t4 in t4s], dtype=np.complex128)
                    all_vals.append(t5s * prefs * r4s)
            tv_ex = np.concatenate(all_vals)
            extra_ho[n_ho] = np.concatenate([tv_ex.real, tv_ex.imag])

        cache[fam] = {
            "b_bnd": np.concatenate([b_bnd.real, b_bnd.imag]),
            "b_ob": np.concatenate([b_ob.real, b_ob.imag]),
            "res_tr": res_tr,
            "res_ho": res_ho,
            "extra_ho": extra_ho,
        }
    return cache


def assemble_regime_matrices(
    regime: str,
    n_exact: int,
    dataset: Dict[str, Any],
    n_max_cauchy: int = 56,
    dt_e: int = 2,
    dt_o: int = 2,
) -> Dict[str, Any]:
    ETA = 0.85
    anchors = dataset["anchors"]
    mod = HardenedMultiLevelCauchyModel(
        regime, n_exact=n_exact, n_max_cauchy=n_max_cauchy, sub_dp=True, dp_deg_poly=1, dt_e=dt_e, dt_o=dt_o
    )
    n_e, n_o = mod.n_even, mod.n_odd
    sc = 1 + 4 * len(PAIRS10)
    n_tot = n_e + n_o + len(anchors) * sc

    def eval_2h(reqs):
        n = len(reqs)
        Re = np.zeros((n, n_tot), dtype=np.complex128)
        Ro = np.zeros((n, n_tot), dtype=np.complex128)
        if n == 0:
            return Re, Ro
        ais = np.array([r[0] for r in reqs], dtype=np.int64)
        kas = np.array([r[1] for r in reqs], dtype=np.int64)
        sas = np.array([r[2] for r in reqs], dtype=np.complex128)
        kbs = np.array([r[3] for r in reqs], dtype=np.int64)
        sbs = np.array([r[4] for r in reqs], dtype=np.complex128)
        for i in range(n):
            Re[i, n_e + n_o + ais[i] * sc] = 1.0
        X_ka = np.array([anchors[ais[i]][kas[i]] for i in range(n)], dtype=np.complex128)
        X_kb = np.array([anchors[ais[i]][kbs[i]] for i in range(n)], dtype=np.complex128)
        spa, sma = X_ka + 1j * ETA, X_ka - 1j * ETA
        spb, smb = X_kb + 1j * ETA, X_kb - 1j * ETA
        la_p = (sas - sma) / (2j * ETA)
        la_m = (spa - sas) / (2j * ETA)
        lb_p = (sbs - smb) / (2j * ETA)
        lb_m = (spb - sbs) / (2j * ETA)

        for i in range(n):
            ka, kb = int(kas[i]), int(kbs[i])
            if ka < kb:
                pk = (ka, kb)
                l0p, l0m, l1p, l1m = la_p[i], la_m[i], lb_p[i], lb_m[i]
            else:
                pk = (kb, ka)
                l0p, l0m, l1p, l1m = lb_p[i], lb_m[i], la_p[i], la_m[i]
            c0 = n_e + n_o + int(ais[i]) * sc + 1 + 4 * PAIR_IDX[pk]
            Ro[i, c0 + 0] = l0p * l1p + l0m * l1m
            Ro[i, c0 + 1] = 1j * (l0p * l1p - l0m * l1m)
            Ro[i, c0 + 2] = l0m * l1p + l0p * l1m
            Ro[i, c0 + 3] = 1j * (l0m * l1p - l0p * l1m)

        Co_p = np.zeros((n, n_o), dtype=np.complex128)
        Co_m = np.zeros((n, n_o), dtype=np.complex128)
        for k in range(5):
            idx = np.where(kas == k)[0]
            if len(idx):
                b0 = np.array([anchors[ais[i]] for i in idx], dtype=np.complex128)
                Re[idx, :n_e] += fast_c_step_even(mod, LINES[k], b0, X_ka[idx], sas[idx])
                Yp = b0.copy()
                Yp[np.arange(len(idx)), kbs[idx]] = spb[idx]
                Ym = b0.copy()
                Ym[np.arange(len(idx)), kbs[idx]] = smb[idx]
                Co_p[idx] += fast_c_step_odd(mod, LINES[k], Yp, spa[idx], sma[idx], sas[idx])
                Co_m[idx] += fast_c_step_odd(mod, LINES[k], Ym, spa[idx], sma[idx], sas[idx])
        Ro[:, n_e : n_e + n_o] += lb_p[:, None] * Co_p + lb_m[:, None] * Co_m
        for k in range(5):
            idx = np.where(kbs == k)[0]
            if len(idx):
                Yas = np.array([anchors[ais[i]] for i in idx], dtype=np.complex128)
                Yas[np.arange(len(idx)), kas[idx]] = sas[idx]
                Re[idx, :n_e] += fast_c_step_even(mod, LINES[k], Yas, X_kb[idx], sbs[idx])
                Ro[idx, n_e : n_e + n_o] += fast_c_step_odd(mod, LINES[k], Yas, spb[idx], smb[idx], sbs[idx])
        return Re, Ro

    all_reqs = (
        list(dataset["bnd_tr"])
        + list(dataset["bnd_te"])
        + list(dataset["crs_tr_l"])
        + list(dataset["crs_tr_r"])
        + list(dataset["crs_te_l"])
        + list(dataset["crs_te_r"])
    )
    ce_all, co_all = eval_2h(all_reqs)
    i0 = len(dataset["bnd_tr"])
    i1 = i0 + len(dataset["bnd_te"])
    i2 = i1 + len(dataset["crs_tr_l"])
    i3 = i2 + len(dataset["crs_tr_r"])
    i4 = i3 + len(dataset["crs_te_l"])
    ce_b, co_b = ce_all[:i0], co_all[:i0]
    ce_bo, co_bo = ce_all[i0:i1], co_all[i0:i1]
    ce_cl, co_cl = ce_all[i1:i2], co_all[i1:i2]
    ce_cr, co_cr = ce_all[i2:i3], co_all[i2:i3]
    ce_col, co_col = ce_all[i3:i4], co_all[i3:i4]
    ce_cor, co_cor = ce_all[i4:], co_all[i4:]

    t5v = np.array([m[0] for m in dataset["bnd_tr_meta"]], dtype=np.complex128)[:, None]
    C_bnd = t5v * ce_b - co_b
    A_bnd = np.vstack([C_bnd.real, C_bnd.imag])

    t5vo = np.array([m[0] for m in dataset["bnd_te_meta"]], dtype=np.complex128)[:, None]
    C_ob = t5vo * ce_bo - co_bo
    A_ob = np.vstack([C_ob.real, C_ob.imag])

    A_crs = np.vstack([(ce_cl - ce_cr).real, (ce_cl - ce_cr).imag, (co_cl - co_cr).real, (co_cl - co_cr).imag])
    A_oc = np.vstack([(ce_col - ce_cor).real, (ce_col - ce_cor).imag, (co_col - co_cor).real, (co_col - co_cor).imag])

    def build_res_block(n: int, chunks) -> np.ndarray:
        rows_r, rows_i = [], []
        for ab, S10_b, t5s, _, _ in chunks:
            Me, Mo = mod.eval_res_batch_s10(S10_b, ab[0], ab[1], n)
            R = np.zeros((len(S10_b), n_tot), dtype=np.complex128)
            R[:, :n_e] = t5s[:, None] * Me
            R[:, n_e : n_e + n_o] = -Mo
            rows_r.append(R.real)
            rows_i.append(R.imag)
        return np.vstack(rows_r + rows_i)

    A_res_tr = {n: build_res_block(n, blk["tr"]) for n, blk in dataset["res_levels"].items()}
    A_res_ho = {n: build_res_block(n, blk["ho"]) for n, blk in dataset["res_levels"].items()}
    A_extra_ho = {
        n_ho: np.vstack([build_res_block(n_ho, blk["tr"]), build_res_block(n_ho, blk["ho"])])
        for n_ho, blk in dataset["ho_extra_levels"].items()
    }

    return {
        "mod": mod,
        "n_tot": n_tot,
        "A_bnd": A_bnd,
        "A_ob": A_ob,
        "A_crs": A_crs,
        "A_oc": A_oc,
        "A_res_tr": A_res_tr,
        "A_res_ho": A_res_ho,
        "A_extra_ho": A_extra_ho,
    }


def evaluate_regime(
    regime: str,
    n_exact: int,
    dataset: Dict[str, Any],
    targets: Dict[str, Dict[str, Any]],
    families: Sequence[str],
    n_max_cauchy: int = 56,
    dt_e: int = 2,
    dt_o: int = 2,
    rconds: Sequence[float] = (1e-8, 1e-10, 1e-12),
    run_combos: bool = True,
) -> Dict[str, Any]:
    t0 = time.time()
    mats = assemble_regime_matrices(
        regime, n_exact=n_exact, dataset=dataset, n_max_cauchy=n_max_cauchy, dt_e=dt_e, dt_o=dt_o
    )
    A_bnd, A_ob = mats["A_bnd"], mats["A_ob"]
    A_crs, A_oc = mats["A_crs"], mats["A_oc"]
    A_res_tr, A_res_ho = mats["A_res_tr"], mats["A_res_ho"]
    A_extra_ho = mats["A_extra_ho"]
    mod = mats["mod"]
    n_tot = mats["n_tot"]

    vs_tgt = targets["VS_minus_EH"]
    w_bnd = max(1e-12, float(np.max(np.abs(vs_tgt["b_bnd"]))))
    w_res = {n: max(1e-12, float(np.max(np.abs(vs_tgt["res_tr"][n])))) for n in range(1, n_exact + 1)}

    Aw = np.vstack(
        [A_bnd / w_bnd]
        + [A_res_tr[n] / w_res[n] for n in range(1, n_exact + 1)]
        + [A_crs / w_bnd]
    )
    t_fac = time.time()
    Q, R = scipy.linalg.qr(Aw, mode="economic", check_finite=False)
    Ur, S, Vt = np.linalg.svd(R, full_matrices=False)
    fac_sec = round(time.time() - t_fac, 2)
    Q_eff = Q @ Ur

    def _solve_from_bw(bw: np.ndarray, b_bnd, b_ob, res_tr, res_ho, extra_ho):
        Utb = Q_eff.T @ bw
        sb = max(1e-12, float(np.max(np.abs(b_bnd))))
        sbo = max(1e-12, float(np.max(np.abs(b_ob))))
        sr_tr = {n: max(1e-12, float(np.max(np.abs(res_tr[n])))) for n in range(1, n_exact + 1)}
        sr_ho = {n: max(1e-12, float(np.max(np.abs(res_ho[n])))) for n in range(1, n_exact + 1)}
        sr_ex = {n: max(1e-12, float(np.max(np.abs(extra_ho[n])))) for n in extra_ho}

        by_rc: Dict[str, Any] = {}
        for rc in rconds:
            mask = S > rc * S[0]
            th = Vt[mask].T @ (Utb[mask] / S[mask])
            e_bnd = float(np.max(np.abs(A_bnd @ th - b_bnd)) / sb)
            e_ob = float(np.max(np.abs(A_ob @ th - b_ob)) / sbo)
            e_crs = float(np.max(np.abs(A_crs @ th)) / sb)
            e_oc = float(np.max(np.abs(A_oc @ th)) / sb)
            e_res_tr = {
                str(n): float(np.max(np.abs(A_res_tr[n] @ th - res_tr[n])) / sr_tr[n])
                for n in range(1, n_exact + 1)
            }
            e_res_ho = {
                str(n): float(np.max(np.abs(A_res_ho[n] @ th - res_ho[n])) / sr_ho[n])
                for n in range(1, n_exact + 1)
            }
            e_extra_ho = {
                str(n): float(np.max(np.abs(A_extra_ho[n] @ th - extra_ho[n])) / sr_ex[n])
                for n in extra_ho
            }
            ho_all = [e_ob, e_oc] + list(e_res_ho.values())
            in_all = [e_bnd, e_crs] + list(e_res_tr.values())
            by_rc[f"rc_{rc:.0e}"] = {
                "rank": int(mask.sum()),
                "max_abs_theta": float(np.max(np.abs(th))),
                "in_bnd_rel": e_bnd,
                "in_crs_rel": e_crs,
                "in_res_rel": e_res_tr,
                "in_max_rel": float(max(in_all)),
                "ho_bnd_rel": e_ob,
                "ho_crs_rel": e_oc,
                "ho_res_rel": e_res_ho,
                "ho_extra_lvl_rel": e_extra_ho,
                "ho_max_rel": float(max(ho_all)),
                "overall_max_rel": float(max(in_all + ho_all)),
            }

        mask_d = S > 1e-13 * S[0]
        r_vec = bw - Q_eff[:, mask_d] @ Utb[mask_d]
        dual_orth = float(np.max(np.abs(Aw.T @ r_vec)) / max(1e-30, float(np.linalg.norm(r_vec))))
        dual_lb_w = float(abs(np.dot(r_vec, bw)) / max(1e-30, float(np.sum(np.abs(r_vec)))))
        return {"by_rcond": by_rc, "dual_Linf_LB_w": dual_lb_w, "dual_orthogonality_err": dual_orth}

    fam_out: Dict[str, Any] = {}
    for fam in families:
        t_d = targets[fam]
        bw = np.concatenate(
            [t_d["b_bnd"] / w_bnd]
            + [t_d["res_tr"][n] / w_res[n] for n in range(1, n_exact + 1)]
            + [np.zeros(len(A_crs), dtype=np.float64)]
        )
        res_f = _solve_from_bw(bw, t_d["b_bnd"], t_d["b_ob"], t_d["res_tr"], t_d["res_ho"], t_d["extra_ho"])
        fam_out[fam] = res_f
        rc10 = res_f["by_rcond"].get("rc_1e-10", next(iter(res_f["by_rcond"].values())))
        ho_top = rc10["ho_res_rel"].get(str(n_exact), -1.0)
        print(
            f"  [n_ex={n_exact} {regime:17s}] {fam:18s}: max|th|={rc10['max_abs_theta']:7.2e} | "
            f"bnd={rc10['in_bnd_rel']:.2e} crs={rc10['in_crs_rel']:.2e} "
            f"HO_bnd={rc10['ho_bnd_rel']:.2e} HO_res{n_exact}={ho_top:.2e} HO_max={rc10['ho_max_rel']:.2e} | dual_LB={res_f['dual_Linf_LB_w']:.2e}",
            flush=True,
        )

    combo_out: Dict[str, Any] = {}
    if run_combos and all(f in targets for f in CANDIDATE_FAMILIES):
        B_cols = []
        col_scales = []
        for fam in CANDIDATE_FAMILIES:
            t_d = targets[fam]
            raw_col = np.concatenate(
                [t_d["b_bnd"] / w_bnd]
                + [t_d["res_tr"][n] / w_res[n] for n in range(1, n_exact + 1)]
                + [np.zeros(len(A_crs), dtype=np.float64)]
            )
            nrm = max(1e-15, float(np.linalg.norm(raw_col)))
            col_scales.append(nrm)
            B_cols.append(raw_col / nrm)
        B_mat = np.column_stack(B_cols)
        mask_d = S > 1e-13 * S[0]
        Qd = Q_eff[:, mask_d]
        R_proj = B_mat - Qd @ (Qd.T @ B_mat)
        _, sv_c, Vt_c = np.linalg.svd(R_proj, full_matrices=False)
        for tag, c_vec in (("Combo_Opt_S24_H123", Vt_c[-1]), ("Combo_Worst_S24_H123", Vt_c[0])):
            b_bnd_c = sum((c_vec[i] / col_scales[i]) * targets[f]["b_bnd"] for i, f in enumerate(CANDIDATE_FAMILIES))
            b_ob_c = sum((c_vec[i] / col_scales[i]) * targets[f]["b_ob"] for i, f in enumerate(CANDIDATE_FAMILIES))
            res_tr_c = {
                n: sum((c_vec[i] / col_scales[i]) * targets[f]["res_tr"][n] for i, f in enumerate(CANDIDATE_FAMILIES))
                for n in range(1, n_exact + 1)
            }
            res_ho_c = {
                n: sum((c_vec[i] / col_scales[i]) * targets[f]["res_ho"][n] for i, f in enumerate(CANDIDATE_FAMILIES))
                for n in range(1, n_exact + 1)
            }
            extra_ho_c = {
                n: sum((c_vec[i] / col_scales[i]) * targets[f]["extra_ho"][n] for i, f in enumerate(CANDIDATE_FAMILIES))
                for n in A_extra_ho
            }
            bw_c = B_mat @ c_vec
            c_res = _solve_from_bw(bw_c, b_bnd_c, b_ob_c, res_tr_c, res_ho_c, extra_ho_c)
            c_res["weights_unit_L2"] = [float(x) for x in c_vec]
            c_res["sv_proj_all"] = [float(x) for x in sv_c]
            combo_out[tag] = c_res
            rc10 = c_res["by_rcond"].get("rc_1e-10", next(iter(c_res["by_rcond"].values())))
            ho4 = rc10["ho_res_rel"].get("4", rc10["ho_extra_lvl_rel"].get("4", -1.0))
            ho5 = rc10["ho_res_rel"].get("5", rc10["ho_extra_lvl_rel"].get("5", -1.0))
            print(
                f"  [n_ex={n_exact} {regime:17s}] {tag:18s}: sv_min={sv_c[-1]:.3e} | "
                f"HO_bnd={rc10['ho_bnd_rel']:.2e} HO_res4={ho4:.2e} HO_res5={ho5:.2e} | dual_LB={c_res['dual_Linf_LB_w']:.2e}",
                flush=True,
            )

    return {
        "regime": regime,
        "n_exact": n_exact,
        "n_max_cauchy": n_max_cauchy,
        "dt_e": dt_e,
        "dt_o": dt_o,
        "n_cols": int(n_tot),
        "n_even": int(mod.n_even),
        "n_odd": int(mod.n_odd),
        "n_dp_even": int(mod.n_dp_e),
        "n_dp_odd": int(mod.n_dp_o),
        "n_rows_train": int(len(Aw)),
        "row_breakdown": {
            "bnd": int(len(A_bnd)),
            "crs": int(len(A_crs)),
            "res_tr": {str(n): int(len(A_res_tr[n])) for n in A_res_tr},
            "ho_bnd": int(len(A_ob)),
            "ho_crs": int(len(A_oc)),
            "ho_res": {str(n): int(len(A_res_ho[n])) for n in A_res_ho},
            "ho_extra_lvl": {str(n): int(len(A_extra_ho[n])) for n in A_extra_ho},
        },
        "overdetermination_ratio": round(len(Aw) / max(1, n_tot), 3),
        "qr_svd_elapsed_sec": fac_sec,
        "total_elapsed_sec": round(time.time() - t0, 2),
        "families": fam_out,
        "combos": combo_out,
    }


def run_level_local(
    n_exact: int,
    regimes: Sequence[str] = ALL_REGIMES,
    families: Sequence[str] = ALL_FAMILIES,
    n_max_cauchy: int | None = None,
    dt_e: int | None = None,
    dt_o: int | None = None,
) -> Dict[str, Any]:
    if n_max_cauchy is None:
        n_max_cauchy = 44 if n_exact <= 3 else (56 if n_exact == 4 else 64)
    if dt_e is None:
        dt_e = 2 if n_exact <= 4 else 1
    if dt_o is None:
        dt_o = 2 if n_exact <= 4 else 1
    nw_low = 200 if n_exact <= 3 else 220
    nw_top = 240 if n_exact <= 3 else (300 if n_exact == 4 else 380)
    t0 = time.time()
    dataset = generate_kinematic_dataset(n_exact=n_exact, nw_low=nw_low, nw_top=nw_top, nw_ho_lvl=180)
    t_tgt = time.time()
    targets = compute_target_vectors(dataset, families)
    print(f"[n_exact={n_exact}] Built kinematics & {len(families)} targets in {time.time() - t_tgt:.2f}s", flush=True)
    reg_res = {}
    run_combos = all(f in families for f in CANDIDATE_FAMILIES)
    for reg in regimes:
        reg_res[reg] = evaluate_regime(
            reg,
            n_exact=n_exact,
            dataset=dataset,
            targets=targets,
            families=families,
            n_max_cauchy=n_max_cauchy,
            dt_e=dt_e,
            dt_o=dt_o,
            run_combos=run_combos,
        )
    return {
        "n_exact": n_exact,
        "n_max_cauchy": n_max_cauchy,
        "dt_e": dt_e,
        "dt_o": dt_o,
        "elapsed_sec": round(time.time() - t0, 2),
        "regimes": reg_res,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Prong 1A Hardened Multi-Level Cauchy Bootstrap")
    parser.add_argument("--smoke", action="store_true", help="Run Positive Control Gate ONLY (VS_minus_EH at n_exact=3,4)")
    parser.add_argument("--levels", type=str, default="3,4", help="Comma-separated n_exact levels to run locally")
    parser.add_argument("--out", type=str, default="prong1a_multilevel_cauchy_results.json")
    args = parser.parse_args()

    cb.ensure_out_dirs()
    levels = [int(x.strip()) for x in args.levels.split(",") if x.strip()]
    families = ("VS_minus_EH",) if args.smoke else ALL_FAMILIES
    regimes = ("FullDegen_AllowN1", "SpinCap_AllowN1") if args.smoke else ALL_REGIMES

    results: Dict[str, Any] = {"mode": "smoke" if args.smoke else "full", "levels": {}}
    for n_ex in levels:
        results["levels"][f"n_exact={n_ex}"] = run_level_local(n_ex, regimes=regimes, families=families)

    gate_passed = True
    for _, lvl_data in results["levels"].items():
        fd = lvl_data["regimes"].get("FullDegen_AllowN1", {}).get("families", {}).get("VS_minus_EH", {})
        if not fd:
            gate_passed = False
            continue
        rc10 = fd["by_rcond"].get("rc_1e-10", next(iter(fd["by_rcond"].values())))
        if rc10["overall_max_rel"] >= 1e-3:
            gate_passed = False
    results["positive_control_gate_lt_1e3"] = gate_passed

    if not args.smoke:
        cb.save_json(args.out, results)
        cb.append_decision(
            phase="Prong1A",
            decision="Executed hardened multi-level (n=2..5) Cauchy bootstrap with simultaneous D_{n,m}=D_{m,n} and SpinCap",
            why="Verify VS-EH positive control < 1e-3 on held-out levels first, then close candidate & combo Regime-II survival",
            evidence=str(cb.OUT_DIR / args.out),
            result=f"pos_gate={gate_passed}, levels={list(results['levels'].keys())}",
        )
    else:
        print(f"\n[SMOKE POSITIVE CONTROL GATE < 1e-3]: {gate_passed}", flush=True)
    return 0 if gate_passed else 2


if __name__ == "__main__":
    raise SystemExit(main())
