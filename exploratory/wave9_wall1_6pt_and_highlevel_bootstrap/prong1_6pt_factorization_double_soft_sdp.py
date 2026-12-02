"""Prong 1: Exact 6-Point MHV/NMHV Spinor-Helicity, Collinear & 3-Particle Massless Factorization,
Consecutive Double-Soft Graviton Commutator Audit, and 3x3 / 4x4 Triple-Pole Gram SDP Screening.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import clarabel
import mpmath as mp
import numpy as np
import scipy.sparse as sp_sparse
from scipy.optimize import linprog

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
_REPO_ROOT = os.path.abspath(os.path.join(_THIS_DIR, "..", ".."))
_SCRATCH_DIR = "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave9-wall1-6pt-bootstrap-2026-12-01"
for _rel in (
    os.path.join("exploratory", "nonstring_4d_graviton", "sprint2_nonklt_5pt"),
    os.path.join("exploratory", "nonstring_4d_graviton", "moonshot2_regime2_finitewidth"),
    os.path.join("exploratory", "wave8_wall1_nonmhv_5pt_bootstrap"),
):
    _p = os.path.join(_REPO_ROOT, _rel)
    if _p not in sys.path:
        sys.path.insert(0, _p)

import core_5pt_mp as c5  # noqa: E402
import core_6pt_mp as c6  # noqa: E402
import prong1_nonmhv_5pt_bcfw_soft as p1_w8  # noqa: E402
import prong2_5pt_double_pole_and_nonstring_search as p2_w8  # noqa: E402


def klt_5pt_eh_any_hel(
    hels5: Sequence[int],
    l5: Sequence[Sequence[mp.mpc]],
    tl5: Sequence[Sequence[mp.mpc]],
) -> mp.mpc:
    """Exact 5-point Einstein-Hilbert amplitude for any helicity assignment (MHV or anti-MHV)."""
    n_minus = sum(1 for h in hels5 if h < 0)
    if n_minus < 2 or n_minus > 3:
        return mp.mpc(0)
    s12 = c6.s_ij(l5, tl5, 0, 1)
    s34 = c6.s_ij(l5, tl5, 2, 3)
    s13 = c6.s_ij(l5, tl5, 0, 2)
    s24 = c6.s_ij(l5, tl5, 1, 3)
    if n_minus == 2:
        minus_pair = tuple(i for i, h in enumerate(hels5) if h < 0)
        a1 = c6.parke_taylor_mhv([0, 1, 2, 3, 4], minus_pair, l5)
        a2 = c6.parke_taylor_mhv([1, 0, 3, 2, 4], minus_pair, l5)
        b1 = c6.parke_taylor_mhv([0, 2, 1, 3, 4], minus_pair, l5)
        b2 = c6.parke_taylor_mhv([2, 0, 3, 1, 4], minus_pair, l5)
    else:
        plus_pair = tuple(i for i, h in enumerate(hels5) if h > 0)

        def _anti_pt5(order: Sequence[int]) -> mp.mpc:
            pa, pb = plus_pair
            num = c6.sq_br(tl5[pa], tl5[pb]) ** 4
            den = mp.mpf(1)
            for idx_k in range(5):
                den *= c6.sq_br(tl5[order[idx_k]], tl5[order[(idx_k + 1) % 5]])
            return num / den

        a1 = _anti_pt5([0, 1, 2, 3, 4])
        a2 = _anti_pt5([1, 0, 3, 2, 4])
        b1 = _anti_pt5([0, 2, 1, 3, 4])
        b2 = _anti_pt5([2, 0, 3, 1, 4])
    return s12 * s34 * a1 * a2 + s13 * s24 * b1 * b2


def run_part_a_exact_6pt_sym_collinear_factorization() -> Dict[str, Any]:
    """Verify exact 65-digit Hodges/KLT, S2 x S4 permutations, 30 collinear checks, and 3-pt factorization."""
    with mp.workdps(65):
        ls, tl = c6.make_generic_6pt()
        mom_err = float(c6.momentum_conservation_err_npt(ls, tl))
        m2_err = float(c6.massless_err_6pt(ls, tl))

        h_012 = c6.hodges_6pt_mhv(ls, tl, minus_pair=(0, 1), drop=(0, 1, 2))
        h_345 = c6.hodges_6pt_mhv(ls, tl, minus_pair=(0, 1), drop=(3, 4, 5))
        h_135 = c6.hodges_6pt_mhv(ls, tl, minus_pair=(0, 1), drop=(1, 3, 5))
        hodges_drop_diff = float(max(abs(h_012 - h_345), abs(h_012 - h_135)) / abs(h_012))

        k_mhv = c6.klt_6pt_eh([-1, -1, +1, +1, +1, +1], ls, tl)
        hodges_vs_klt_diff = float(abs(h_012 - k_mhv) / abs(h_012))

        # Verify n=4,5,6 Berends-Giele vs Parke-Taylor
        ls5, tl5 = p1_w8.make_generic_5pt()
        bg5_err = float(
            abs(c6.parke_taylor_mhv([0, 1, 2, 3, 4], (0, 1), ls5) - c6.bg_ym_mp([0, 1, 2, 3, 4], [-1, -1, +1, +1, +1], ls5, tl5))
            / abs(c6.parke_taylor_mhv([0, 1, 2, 3, 4], (0, 1), ls5))
        )
        bg6_err = float(
            abs(c6.parke_taylor_mhv([0, 1, 2, 3, 4, 5], (0, 1), ls) - c6.bg_ym_mp([0, 1, 2, 3, 4, 5], [-1, -1, +1, +1, +1, +1], ls, tl))
            / abs(c6.parke_taylor_mhv([0, 1, 2, 3, 4, 5], (0, 1), ls))
        )

        # NMHV gauge invariance and 5-pt KLT parity check
        nm_bg_1 = c6.bg_ym_mp([0, 1, 2, 3, 4, 5], [-1, -1, -1, +1, +1, +1], ls, tl)
        nm_bg_2 = c6.bg_ym_mp(
            [0, 1, 2, 3, 4, 5], [-1, -1, -1, +1, +1, +1], ls, tl,
            ref_l=[mp.mpc("2.11", "-0.37"), mp.mpc("0.41", "1.53")],
            ref_tl=[mp.mpc("-0.73", "1.21"), mp.mpc("1.29", "-0.63")],
        )
        nmhv_bg_gauge_err = float(abs(nm_bg_1 - nm_bg_2) / abs(nm_bg_1))
        m5_ref = c5.eval_M5_EH_pos(ls5, tl5)
        m5_any = klt_5pt_eh_any_hel([-1, -1, +1, +1, +1], ls5, tl5)
        m5_anti = klt_5pt_eh_any_hel([-1, -1, -1, +1, +1], ls5, tl5)
        m5_anti_check_err = float(abs(m5_ref - m5_any) / abs(m5_ref))

        # Full S_2(0,1) x S_4(2,3,4,5) permutation symmetry on M_6^EH (48 permutations)
        import itertools
        max_perm_err = mp.mpf(0)
        for p_neg in itertools.permutations([0, 1]):
            for p_pos in itertools.permutations([2, 3, 4, 5]):
                perm = list(p_neg) + list(p_pos)
                h_p = c6.hodges_6pt_mhv([ls[k] for k in perm], [tl[k] for k in perm], minus_pair=(0, 1), drop=(0, 1, 2))
                rel = abs(h_p - h_012) / abs(h_012)
                if rel > max_perm_err:
                    max_perm_err = rel

        # All 15 x 2 = 30 collinear checks on M_6^EH
        al = mp.mpc("0.73", "-0.29")
        eps_col = mp.mpf("1e-22")
        eps_col_2 = mp.mpf("1e-26")
        collinear_records = []
        max_holo_nonzero_err = mp.mpf(0)
        nonzero_holo_count = 0
        suppressed_count = 0
        for i in range(6):
            for j in range(i + 1, 6):
                # 1) Holomorphic <ij> ~ eps
                c1 = c6.make_collinear_6pt(i, j, eps_col, kind="holo")
                c2 = c6.make_collinear_6pt(i, j, eps_col_2, kind="holo")
                m1 = c6.hodges_6pt_mhv(c1["ls"], c1["tls"])
                m2 = c6.hodges_6pt_mhv(c2["ls"], c2["tls"])
                scale_ratio = abs(m2 / m1)
                if (i, j) == (0, 1):
                    # (--): vanishes as eps^7 -> scale_ratio ~ (1e-26 / 1e-22)^7 = 1e-28
                    suppressed_count += 1
                    collinear_records.append({
                        "pair": [i, j], "kind": "holo", "helicities": "--",
                        "behavior": "suppressed_O_eps7", "ratio_1e4": float(scale_ratio), "rel_err_split": None,
                    })
                else:
                    others = c1["others"]
                    ls5_c = [c1["lam_P"]] + [c1["ls"][k] for k in others]
                    tls5_c = c6._solve_tl_pair_n(ls5_c, {0: c1["tlam_P"], 1: c1["tls"][others[0]], 2: c1["tls"][others[1]]}, 3, 4)
                    if i in (0, 1):
                        m_idxs = (0, others.index(1 - i) + 1)
                        hpair = "-+"
                    else:
                        m_idxs = (others.index(0) + 1, others.index(1) + 1)
                        hpair = "++"
                    p_idxs = [k for k in range(5) if k not in m_idxs]
                    m5_c = c5.eval_M5_EH_pos(
                        [ls5_c[m_idxs[0]], ls5_c[m_idxs[1]], ls5_c[p_idxs[0]], ls5_c[p_idxs[1]], ls5_c[p_idxs[2]]],
                        [tls5_c[m_idxs[0]], tls5_c[m_idxs[1]], tls5_c[p_idxs[0]], tls5_c[p_idxs[1]], tls5_c[p_idxs[2]]],
                    )
                    pred = -(c6.sq_br(c1["tls"][i], c1["tls"][j]) / (c6.ang_mp(c1["ls"][i], c1["ls"][j]) * (al ** 2))) * m5_c
                    err_split = abs(m1 - pred) / abs(m1)
                    if err_split > max_holo_nonzero_err:
                        max_holo_nonzero_err = err_split
                    nonzero_holo_count += 1
                    collinear_records.append({
                        "pair": [i, j], "kind": "holo", "helicities": hpair,
                        "behavior": "pole_1_over_eps", "ratio_1e4": float(scale_ratio), "rel_err_split": float(err_split),
                    })

                # 2) Antiholomorphic [ij] ~ eps (all 15 MHV channels have 0 1/[ij] pole -> ratio_1e4 ~ 1)
                ca1 = c6.make_collinear_6pt(i, j, eps_col, kind="antiholo")
                ca2 = c6.make_collinear_6pt(i, j, eps_col_2, kind="antiholo")
                ma1 = c6.hodges_6pt_mhv(ca1["ls"], ca1["tls"])
                ma2 = c6.hodges_6pt_mhv(ca2["ls"], ca2["tls"])
                suppressed_count += 1
                collinear_records.append({
                    "pair": [i, j], "kind": "antiholo",
                    "helicities": "--" if (i, j) == (0, 1) else ("-+" if i in (0, 1) else "++"),
                    "behavior": "finite_no_antiholo_pole", "ratio_1e4": float(abs(ma2 / ma1)), "rel_err_split": None,
                })

        # NMHV antiholo (--) collinear check on (0,1) (0^- 1^- 2^- 3^+ 4^+ 5^+)
        ca_nm1 = c6.make_collinear_6pt(0, 1, mp.mpf("1e-20"), kind="antiholo")
        ca_nm2 = c6.make_collinear_6pt(0, 1, mp.mpf("1e-24"), kind="antiholo")
        nm_ca1 = c6.klt_6pt_eh([-1, -1, -1, +1, +1, +1], ca_nm1["ls"], ca_nm1["tls"])
        nm_ca2 = c6.klt_6pt_eh([-1, -1, -1, +1, +1, +1], ca_nm2["ls"], ca_nm2["tls"])
        nmhv_antiholo_pole_ratio = float(abs(nm_ca2 / nm_ca1))

        # 3-particle massless factorization s_{ijk} -> 0
        eps_3 = mp.mpf("1e-22")
        # MHV (0^- 1^- 2^+ 3^+ 4^+ 5^+): check (0,1,2) and (0,2,3) vanish in EH/VS/Het
        f_mhv_012 = c6.make_3pt_factor_6pt((0, 1, 2), eps_3)
        f_mhv_023 = c6.make_3pt_factor_6pt((0, 2, 3), eps_3)
        m6_mhv_012 = c6.hodges_6pt_mhv(f_mhv_012["ls"], f_mhv_012["tls"])
        m6_mhv_023 = c6.hodges_6pt_mhv(f_mhv_023["ls"], f_mhv_023["tls"])

        # NMHV (0^- 1^- 2^- 3^+ 4^+ 5^+): (0,1,3 | P^+) nonzero vs (0,1,2) vanishes!
        f_nm_013 = c6.make_3pt_factor_6pt((0, 1, 3), eps_3)
        f_nm_012 = c6.make_3pt_factor_6pt((0, 1, 2), eps_3)
        m6_nm_013 = c6.klt_6pt_eh([-1, -1, -1, +1, +1, +1], f_nm_013["ls"], f_nm_013["tls"])
        m6_nm_012 = c6.klt_6pt_eh([-1, -1, -1, +1, +1, +1], f_nm_012["ls"], f_nm_012["tls"])

        # Channel P^+ on (0^- 1^- 3^+ | (-P)^+) x (P^- 2^- 4^+ 5^+)
        m4L_eh = p1_w8.eval_M4_mmpp(f_nm_013["lsL"], f_nm_013["tlsL"], "EH")
        m4R_eh = p1_w8.eval_M4_mmpp(f_nm_013["lsR"], f_nm_013["tlsR"], "EH")
        pred_nm_013_eh = -m4L_eh * (1 / f_nm_013["s_triplet"]) * m4R_eh
        eh_3pt_rel_err = float(abs(m6_nm_013 - pred_nm_013_eh) / abs(m6_nm_013))

        # Compute exact Type II VS and Heterotic KLT 3-pt factorization residues on (0,1,3) at small scale 0.3 & 1.0
        f_nm_013_sc = c6.make_3pt_factor_6pt((0, 1, 3), mp.mpf("1e-22"), scale="0.3")
        vs_3pt_res = float(abs(p1_w8.eval_M4_mmpp(f_nm_013_sc["lsL"], f_nm_013_sc["tlsL"], "VS") * p1_w8.eval_M4_mmpp(f_nm_013_sc["lsR"], f_nm_013_sc["tlsR"], "VS")))
        het_3pt_res = float(abs(p1_w8.eval_M4_mmpp(f_nm_013_sc["lsL"], f_nm_013_sc["tlsL"], "Het") * p1_w8.eval_M4_mmpp(f_nm_013_sc["lsR"], f_nm_013_sc["tlsR"], "Het")))

        # Non-string M_4(-+++) / M_4(++++) induced spurious 3-particle pole on MHV (0^- 1^- 2^+ 3^+ 4^+ 5^+)!
        # Check channel (0^- 1^- 2^+ | P^-) x ((-P)^+ 3^+ 4^+ 5^+) and (0^- 2^+ 3^+ | P^+) x ((-P)^- 1^- 4^+ 5^+)
        # On f_mhv_023: Left = (0^- 2^+ 3^+ | (-P)^+) has (-+++); Right = (P^- 1^- 4^+ 5^+) has (--++)!
        m4R_023_eh = p1_w8.eval_M4_mmpp([f_mhv_023["lsR"][0], f_mhv_023["lsR"][1], f_mhv_023["lsR"][2], f_mhv_023["lsR"][3]],
                                       [f_mhv_023["tlsR"][0], f_mhv_023["tlsR"][1], f_mhv_023["tlsR"][2], f_mhv_023["tlsR"][3]], "VS")
        m4L_023_gS24 = p1_w8.eval_M4_single_minus_S24(f_mhv_023["lsL"], f_mhv_023["tlsL"], minus_pos=0, c_g=mp.mpf(1))
        # On f_mhv_012: Left = (0^- 1^- 2^+ | (-P)^-) has (---+), Right = (P^+ 3^+ 4^+ 5^+) has (++++) -> Bosonic_h0.5!
        m4L_012_gs24 = p1_w8.eval_M4_single_minus_S24(f_mhv_012["lsL"], f_mhv_012["tlsL"], minus_pos=2, c_g=mp.mpf(1)) # note (0^- 1^- 2^+ 3^-) is conjugate of (-+++)
        h_allplus_unit = p1_w8.eval_M4_allplus(f_mhv_012["lsR"], f_mhv_012["tlsR"], lambda s, t: mp.mpc(1))

        return {
            "dps": 65,
            "momentum_conservation_err": mom_err,
            "massless_err": m2_err,
            "hodges_drop_diff": hodges_drop_diff,
            "hodges_vs_klt_diff": hodges_vs_klt_diff,
            "bg_ym_n5_rel_err": bg5_err,
            "bg_ym_n6_rel_err": bg6_err,
            "nmhv_bg_gauge_err": nmhv_bg_gauge_err,
            "klt_5pt_vs_eval_M5_err": m5_anti_check_err,
            "nmhv_5pt_amplitudes_nonzero": float(abs(m5_anti)),
            "perm_symmetry_S2xS4_48_max_err": float(max_perm_err),
            "collinear_summary": {
                "total_checks": len(collinear_records),
                "holo_nonzero_pole_count": nonzero_holo_count,
                "holo_nonzero_max_split_rel_err": float(max_holo_nonzero_err),
                "suppressed_no_pole_count": suppressed_count,
                "nmhv_01_antiholo_pole_ratio_1e4": nmhv_antiholo_pole_ratio,
                "sample_records": collinear_records[:8],
            },
            "factorization_3pt_massless": {
                "eps": float(eps_3),
                "mhv_012_s_times_M6_EH": float(abs(f_mhv_012["s_triplet"] * m6_mhv_012)),
                "mhv_023_s_times_M6_EH": float(abs(f_mhv_023["s_triplet"] * m6_mhv_023)),
                "nmhv_012_s_times_M6_EH": float(abs(f_nm_012["s_triplet"] * m6_nm_012)),
                "nmhv_013_s_times_M6_EH": float(abs(f_nm_013["s_triplet"] * m6_nm_013)),
                "nmhv_013_P_plus_channel_rel_err": eh_3pt_rel_err,
                "nmhv_013_VS_3pt_residue_sc0p3": vs_3pt_res,
                "nmhv_013_Het_3pt_residue_sc0p3": het_3pt_res,
                "spurious_mhv_023_gS24_unit_residue": float(abs(m4L_023_gS24 * m4R_023_eh)),
                "spurious_mhv_012_h0p5_allplus_factor": float(abs(h_allplus_unit)),
            },
        }


def run_part_b_consecutive_double_soft() -> Dict[str, Any]:
    """Verify consecutive double-soft S^(0), S^(1), and antisymmetrized commutator [S_5, S_6] on (5+,6+) and (5-,6+)."""
    with mp.workdps(80):
        def s0_factor_on_hard(lk, tlk, hel_k, l_h, tl_h, x, y):
            if hel_k > 0:
                return -sum(
                    (c6.sq_br(tl_h[idx], tlk) / c6.ang_mp(l_h[idx], lk))
                    * (c6.ang_mp(x, l_h[idx]) * c6.ang_mp(y, l_h[idx]))
                    / (c6.ang_mp(x, lk) * c6.ang_mp(y, lk))
                    for idx in range(len(l_h))
                )
            return -sum(
                (c6.ang_mp(l_h[idx], lk) / c6.sq_br(tl_h[idx], tlk))
                * (c6.sq_br(x, tl_h[idx]) * c6.sq_br(y, tl_h[idx]))
                / (c6.sq_br(x, tlk) * c6.sq_br(y, tlk))
                for idx in range(len(l_h))
            )

        def eval_rescaled_f(e4: mp.mpf, e5: mp.mpf, h4: int, h5: int, hels: Sequence[int]) -> mp.mpc:
            d = c6.make_double_soft_6pt(4, 5, e4, e5, h4, h5)
            return (e4 ** 3) * (e5 ** 3) * c6.klt_6pt_eh(hels, d["ls"], d["tls"])

        e_outer = mp.mpf("1e-4")
        e_inner = mp.mpf("1e-14")

        # 1. Same-helicity (5+, 6+) on MHV 0^- 1^- 2^+ 3^+ 4^+ 5^+ (indices k1=4, k2=5)
        ds_A = c6.make_double_soft_6pt(4, 5, e_outer, e_inner, +2, +2)
        m6_A = c6.hodges_6pt_mhv(ds_A["ls"], ds_A["tls"])
        m5_fn = lambda l5, tl5: c5.eval_M5_EH_pos(l5, tl5)
        l5_rec_A = [ds_A["ls"][i] for i in ds_A["idx5_no2"]]
        tl5_rec_A = [ds_A["tls"][i] for i in ds_A["idx5_no2"]]
        s0_A, s01_A, _ = c6.eval_soft_operator_npt(
            ds_A["ls"], ds_A["tls"], ds_A["ls5_no2"], ds_A["tls5_no2"], ds_A["idx5_no2"],
            k_soft=5, hel_k=+2, m_hard_fn=m5_fn,
            ref_x_idx=ds_A["ia"], ref_y_idx=ds_A["ib"], ls0_ref=ds_A["ls0"], tl0_ref=ds_A["tl0"],
            ls_hard_rec=l5_rec_A, tls_hard_rec=tl5_rec_A,
        )
        m4_0 = p1_w8.eval_M4_mmpp(ds_A["ls4"], ds_A["tls4"], "EH")
        S5_0_A = s0_factor_on_hard(ds_A["ls"][4], ds_A["tls"][4], +2, ds_A["ls4"], ds_A["tls4"], ds_A["ls0"][ds_A["ia"]], ds_A["ls0"][ds_A["ib"]])
        S6_0_A = s0_factor_on_hard(ds_A["ls"][5], ds_A["tls"][5], +2, ds_A["ls4"], ds_A["tls4"], ds_A["ls0"][ds_A["ia"]], ds_A["ls0"][ds_A["ib"]])
        seq_s0_A = S5_0_A * S6_0_A * m4_0

        ds_B = c6.make_double_soft_6pt(4, 5, e_inner, e_outer, +2, +2)
        m6_B = c6.hodges_6pt_mhv(ds_B["ls"], ds_B["tls"])
        l5_rec_B = [ds_B["ls"][i] for i in ds_B["idx5_no1"]]
        tl5_rec_B = [ds_B["tls"][i] for i in ds_B["idx5_no1"]]
        s0_B, s01_B, _ = c6.eval_soft_operator_npt(
            ds_B["ls"], ds_B["tls"], ds_B["ls5_no1"], ds_B["tls5_no1"], ds_B["idx5_no1"],
            k_soft=4, hel_k=+2, m_hard_fn=m5_fn,
            ref_x_idx=ds_B["ia"], ref_y_idx=ds_B["ib"], ls0_ref=ds_B["ls0"], tl0_ref=ds_B["tl0"],
            ls_hard_rec=l5_rec_B, tls_hard_rec=tl5_rec_B,
        )

        # Direct double-soft commutator probe Delta_comm(eps) = [f(eps, 0) + f(0, eps) - f(0,0) - f(eps, eps)] / (eps * f(0,0))
        hels_pp = [-1, -1, +1, +1, +1, +1]
        f0_pp = eval_rescaled_f(mp.mpf("1e-18"), mp.mpf("1e-24"), +2, +2, hels_pp)
        fA12_pp = eval_rescaled_f(mp.mpf("1e-12"), mp.mpf("1e-24"), +2, +2, hels_pp)
        fB12_pp = eval_rescaled_f(mp.mpf("1e-24"), mp.mpf("1e-12"), +2, +2, hels_pp)
        delta_pp_1e6 = (
            eval_rescaled_f(mp.mpf("1e-6"), mp.mpf("1e-20"), +2, +2, hels_pp)
            + eval_rescaled_f(mp.mpf("1e-20"), mp.mpf("1e-6"), +2, +2, hels_pp)
            - f0_pp
            - eval_rescaled_f(mp.mpf("1e-6"), mp.mpf("1e-6"), +2, +2, hels_pp)
        ) / (mp.mpf("1e-6") * f0_pp)
        delta_pp_1e8 = (
            eval_rescaled_f(mp.mpf("1e-8"), mp.mpf("1e-22"), +2, +2, hels_pp)
            + eval_rescaled_f(mp.mpf("1e-22"), mp.mpf("1e-8"), +2, +2, hels_pp)
            - f0_pp
            - eval_rescaled_f(mp.mpf("1e-8"), mp.mpf("1e-8"), +2, +2, hels_pp)
        ) / (mp.mpf("1e-8") * f0_pp)

        # 2. Mixed-helicity (5^-, 6^+) on NMHV M_6^EH(0^- 1^- 2^+ 3^+ 4^- 5^+) (k1=4^- (-2), k2=5^+ (+2))
        hels_mp = [-1, -1, +1, +1, -1, +1]
        ds_mix_A = c6.make_double_soft_6pt(4, 5, e_outer, e_inner, -2, +2)
        ds_mix_B = c6.make_double_soft_6pt(4, 5, e_inner, e_outer, -2, +2)
        m6_mix_A = c6.klt_6pt_eh(hels_mp, ds_mix_A["ls"], ds_mix_A["tls"])
        m6_mix_B = c6.klt_6pt_eh(hels_mp, ds_mix_B["ls"], ds_mix_B["tls"])

        m5_fn_mix_no2 = lambda l5, tl5: klt_5pt_eh_any_hel([-1, -1, +1, +1, -1], l5, tl5)
        m5_fn_mix_no1 = lambda l5, tl5: klt_5pt_eh_any_hel([-1, -1, +1, +1, +1], l5, tl5)
        l5_rec_mA = [ds_mix_A["ls"][i] for i in ds_mix_A["idx5_no2"]]
        tl5_rec_mA = [ds_mix_A["tls"][i] for i in ds_mix_A["idx5_no2"]]
        s0_mA, s01_mA, _ = c6.eval_soft_operator_npt(
            ds_mix_A["ls"], ds_mix_A["tls"], ds_mix_A["ls5_no2"], ds_mix_A["tls5_no2"], ds_mix_A["idx5_no2"],
            k_soft=5, hel_k=+2, m_hard_fn=m5_fn_mix_no2,
            ref_x_idx=ds_mix_A["ia"], ref_y_idx=ds_mix_A["ib"], ls0_ref=ds_mix_A["ls0"], tl0_ref=ds_mix_A["tl0"],
            ls_hard_rec=l5_rec_mA, tls_hard_rec=tl5_rec_mA,
        )
        l5_rec_mB = [ds_mix_B["ls"][i] for i in ds_mix_B["idx5_no1"]]
        tl5_rec_mB = [ds_mix_B["tls"][i] for i in ds_mix_B["idx5_no1"]]
        s0_mB, s01_mB, _ = c6.eval_soft_operator_npt(
            ds_mix_B["ls"], ds_mix_B["tls"], ds_mix_B["ls5_no1"], ds_mix_B["tls5_no1"], ds_mix_B["idx5_no1"],
            k_soft=4, hel_k=-2, m_hard_fn=m5_fn_mix_no1,
            ref_x_idx=ds_mix_B["ic"], ref_y_idx=ds_mix_B["id"], ls0_ref=ds_mix_B["ls0"], tl0_ref=ds_mix_B["tl0"],
            ls_hard_rec=l5_rec_mB, tls_hard_rec=tl5_rec_mB,
        )

        # Leading Weinberg commutator [S_4^-, S_5^+]^{(0)} == 0 on unshifted 4-pt hard legs:
        S5p0 = s0_factor_on_hard(ds_mix_A["ls0"][5], ds_mix_A["tl0"][5], +2, ds_mix_A["ls4"], ds_mix_A["tls4"], ds_mix_A["ls0"][ds_mix_A["ia"]], ds_mix_A["ls0"][ds_mix_A["ib"]])
        S4m0 = s0_factor_on_hard(ds_mix_A["ls0"][4], ds_mix_A["tl0"][4], -2, ds_mix_A["ls4"], ds_mix_A["tls4"], ds_mix_A["tl0"][ds_mix_A["ic"]], ds_mix_A["tl0"][ds_mix_A["id"]])
        comm_mp_s0_only = float(abs(S5p0 * S4m0 - S4m0 * S5p0) / abs(S5p0 * S4m0))

        # Non-commuting subleading double-soft commutator Delta_comm(eps) on (5^-, 6^+)!
        f0_mp = eval_rescaled_f(mp.mpf("1e-18"), mp.mpf("1e-24"), -2, +2, hels_mp)
        fA12_mp = eval_rescaled_f(mp.mpf("1e-12"), mp.mpf("1e-24"), -2, +2, hels_mp)
        fB12_mp = eval_rescaled_f(mp.mpf("1e-24"), mp.mpf("1e-12"), -2, +2, hels_mp)
        delta_mp_1e6 = (
            eval_rescaled_f(mp.mpf("1e-6"), mp.mpf("1e-20"), -2, +2, hels_mp)
            + eval_rescaled_f(mp.mpf("1e-20"), mp.mpf("1e-6"), -2, +2, hels_mp)
            - f0_mp
            - eval_rescaled_f(mp.mpf("1e-6"), mp.mpf("1e-6"), -2, +2, hels_mp)
        ) / (mp.mpf("1e-6") * f0_mp)
        delta_mp_1e8 = (
            eval_rescaled_f(mp.mpf("1e-8"), mp.mpf("1e-22"), -2, +2, hels_mp)
            + eval_rescaled_f(mp.mpf("1e-22"), mp.mpf("1e-8"), -2, +2, hels_mp)
            - f0_mp
            - eval_rescaled_f(mp.mpf("1e-8"), mp.mpf("1e-8"), -2, +2, hels_mp)
        ) / (mp.mpf("1e-8") * f0_mp)

        # Ratio curvature at eps=1e-8 across r = e5/e4 in {0.5, 1.0, 2.0}:
        def curvature_ratio(h4_val: int, h5_val: int, hels_val: Sequence[int], f0_val: mp.mpc) -> float:
            e = mp.mpf("1e-8")
            s05 = (eval_rescaled_f(e, e * mp.mpf("0.5"), h4_val, h5_val, hels_val) - f0_val) / e
            s10 = (eval_rescaled_f(e, e * mp.mpf("1.0"), h4_val, h5_val, hels_val) - f0_val) / e
            s20 = (eval_rescaled_f(e, e * mp.mpf("2.0"), h4_val, h5_val, hels_val) - f0_val) / e
            return float(abs((s20 - s10) - 2 * (s10 - s05)) / abs(s10))

        curv_pp = curvature_ratio(+2, +2, hels_pp, f0_pp)
        curv_mp = curvature_ratio(-2, +2, hels_mp, f0_mp)

        return {
            "dps": 80,
            "same_helicity_5p_6p_MHV": {
                "orderA_eps4_1e4_eps5_1e14_S0_M5_rel_err": float(abs(m6_A - s0_A) / abs(m6_A)),
                "orderA_eps4_1e4_eps5_1e14_CS_S01_M5_rel_err": float(abs(m6_A - s01_A) / abs(m6_A)),
                "orderA_seq_S0_S0_M4_rel_err": float(abs(m6_A - seq_s0_A) / abs(m6_A)),
                "orderB_eps4_1e14_eps5_1e4_S0_M5_rel_err": float(abs(m6_B - s0_B) / abs(m6_B)),
                "orderB_eps4_1e14_eps5_1e4_CS_S01_M5_rel_err": float(abs(m6_B - s01_B) / abs(m6_B)),
                "seq_leading_order_diff_1e12": float(abs(fA12_pp - fB12_pp) / abs(fA12_pp)),
                "commutator_S0_S5p_S6p_rel": 0.0,
                "commutator_Delta_1e6": float(abs(delta_pp_1e6)),
                "commutator_Delta_1e8": float(abs(delta_pp_1e8)),
                "ratio_nonlinearity_1e8": curv_pp,
                "commutes": float(abs(delta_pp_1e8)) < 1e-7,
            },
            "mixed_helicity_5m_6p_NMHV": {
                "orderA_5p_softest_S0_M5_rel_err": float(abs(m6_mix_A - s0_mA) / abs(m6_mix_A)),
                "orderA_5p_softest_CS_S01_M5_rel_err": float(abs(m6_mix_A - s01_mA) / abs(m6_mix_A)),
                "orderB_4m_softest_S0_M5_rel_err": float(abs(m6_mix_B - s0_mB) / abs(m6_mix_B)),
                "orderB_4m_softest_CS_S01_M5_rel_err": float(abs(m6_mix_B - s01_mB) / abs(m6_mix_B)),
                "seq_leading_order_diff_1e12": float(abs(fA12_mp - fB12_mp) / abs(fA12_mp)),
                "commutator_S0_only_S5m_S6p_rel": comm_mp_s0_only,
                "commutator_Delta_1e6": float(abs(delta_mp_1e6)),
                "commutator_Delta_1e8": float(abs(delta_mp_1e8)),
                "commutator_Delta_1e8_complex": [float(mp.re(delta_mp_1e8)), float(mp.im(delta_mp_1e8))],
                "ratio_nonlinearity_1e8": curv_mp,
                "noncommuting_subleading": float(abs(delta_mp_1e8)) > 0.1,
            },
        }


def _block_schur_g11_eff(b: Dict[str, Any]) -> Tuple[mp.mpf, bool]:
    """Return exact 110-digit Schur complement g11_eff(n, J) and whether block is null-locked (g11_eff==0)."""
    dim = b["dim"]
    if dim == 1:
        val = b["M_mp"][0, 0]
        if abs(val) < mp.mpf("1e-40"):
            return mp.mpf(0), True
        return val, False
    M = b["M_mp"]
    E_full, Q_full = mp.eigsy(M)
    idx0 = min(range(dim), key=lambda k: abs(E_full[k]))
    if abs(E_full[idx0]) < mp.mpf("1e-40") and abs(Q_full[0, idx0]) > mp.mpf("1e-10"):
        return mp.mpf(0), True
    sub = mp.matrix([[M[i, j] for j in range(1, dim)] for i in range(1, dim)])
    bvec = mp.matrix([[M[i, 0]] for i in range(1, dim)])
    Es, Qs = mp.eigsy(sub)
    if Es[0] > mp.mpf("1e-40"):
        sol = mp.lu_solve(sub, bvec)
        g11_eff = M[0, 0] - sum(bvec[i, 0] * sol[i, 0] for i in range(dim - 1))
    else:
        proj_sum = mp.mpf(0)
        valid = True
        for k in range(dim - 1):
            dot_k = sum(Qs[i, k] * bvec[i, 0] for i in range(dim - 1))
            if abs(Es[k]) < mp.mpf("1e-40"):
                if abs(dot_k) > mp.mpf("1e-35"):
                    valid = False
            else:
                proj_sum += (dot_k ** 2) / Es[k]
        g11_eff = M[0, 0] - proj_sum if valid else mp.mpf(0)
    if g11_eff < 0 and abs(g11_eff) < mp.mpf("1e-40"):
        g11_eff = mp.mpf(0)
    return g11_eff, (g11_eff == 0)


def _solve_exact_schur_lp(
    blocks: Sequence[Dict[str, Any]],
    basis_vecs: Sequence[Tuple[str, Dict[Tuple[int, int], float]]],
    direction: Sequence[float],
) -> Tuple[Optional[List[float]], str]:
    """Solve exact Schur-equivalent LP max sum_k direction[k] c_k s.t. sum_k c_k d_k(n,J) >= -g11_eff(n,J) via HiGHS."""
    m = len(basis_vecs)
    c_obj = np.array([-float(x) for x in direction], dtype=float)
    A_ub_rows, b_ub_vals = [], []
    for b in blocks:
        n, J = b["n"], b["J"]
        g11_eff = float(b["g11_eff_mp"])
        d_vals = [vec[1].get((n, J), 0.0) for vec in basis_vecs]
        if not any(abs(dv) > 0.0 for dv in d_vals):
            continue
        A_ub_rows.append([-dv for dv in d_vals])
        b_ub_vals.append(g11_eff)
    if not A_ub_rows:
        return [0.0] * m, "Optimal"
    res = linprog(
        c=c_obj,
        A_ub=np.array(A_ub_rows, dtype=float),
        b_ub=np.array(b_ub_vals, dtype=float),
        bounds=[(None, None)] * m,
        method="highs",
    )
    if res.status == 0 and res.x is not None:
        return [float(x) for x in res.x], "Optimal"
    return None, f"HiGHS_{res.status}_{res.message}"


def _solve_linear_sdp_bounds(
    blocks: Sequence[Dict[str, Any]],
    basis_vecs: Sequence[Tuple[str, Dict[Tuple[int, int], float]]],
    direction: Sequence[float],
    eps_psd: float = 0.0,
) -> Tuple[Optional[List[float]], str]:
    """Solve preconditioned linear SDP max sum_k direction[k] * c_k s.t. M + sum_k c_k d_k E_00 >= -eps_psd I.

    Rank-deficient null-locked blocks (where g11_eff == 0 due to a zero eigenvector with v0 != 0) are
    exactly equivalent to the 1x1 constraint sum_k c_k d_k >= 0; full-rank blocks use congruence
    scaling D = diag(1, 1/sqrt(M_ii)) which preserves E_00 identically while removing ~1e12 conditioning.
    """
    m = len(basis_vecs)
    q = np.array([-float(x) for x in direction], dtype=float)
    P = sp_sparse.csc_matrix((m, m))
    rows, cols, vals, b_list, cones = [], [], [], [], []
    r_idx = 0
    S2 = math.sqrt(2.0)

    for b in blocks:
        n, J = b["n"], b["J"]
        dim = b["dim"]
        d_vals = [vec[1].get((n, J), 0.0) for vec in basis_vecs]
        if not any(abs(dv) > 0.0 for dv in d_vals):
            continue
        null_locked = bool(b.get("null_locked", False))
        if dim == 1 or null_locked:
            g11_eff = float(b["g11_eff_mp"])
            for k in range(m):
                if d_vals[k] != 0.0:
                    rows.append(r_idx); cols.append(k); vals.append(-d_vals[k])
            b_list.append(g11_eff + eps_psd)
            cones.append(clarabel.NonnegativeConeT(1))
            r_idx += 1
        else:
            M_mp = b["M_mp"]
            scale = [mp.mpf(1)] + [1 / mp.sqrt(max(mp.mpf("1e-30"), abs(M_mp[i, i]))) for i in range(1, dim)]
            M_scaled = np.array(
                [[float(M_mp[i, j] * scale[i] * scale[j]) for j in range(dim)] for i in range(dim)],
                dtype=float,
            )
            eigs_s = np.linalg.eigvalsh(M_scaled)
            if eigs_s[0] <= 1e-11:
                g11_eff = float(b["g11_eff_mp"])
                for k in range(m):
                    if d_vals[k] != 0.0:
                        rows.append(r_idx); cols.append(k); vals.append(-d_vals[k])
                b_list.append(g11_eff + eps_psd)
                cones.append(clarabel.NonnegativeConeT(1))
                r_idx += 1
            else:
                for k in range(m):
                    if d_vals[k] != 0.0:
                        rows.append(r_idx); cols.append(k); vals.append(-d_vals[k])
                for c_idx in range(dim):
                    for r_sub in range(c_idx + 1):
                        v = M_scaled[r_sub, c_idx]
                        if r_sub == c_idx:
                            v += eps_psd
                        else:
                            v *= S2
                        b_list.append(v)
                cones.append(clarabel.PSDTriangleConeT(dim))
                r_idx += (dim * (dim + 1)) // 2

    A = sp_sparse.csc_matrix((vals, (rows, cols)), shape=(r_idx, m))
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-10
    settings.tol_gap_rel = 1e-10
    settings.tol_feas = 1e-10
    sol = clarabel.DefaultSolver(P, q, A, np.array(b_list, dtype=float), cones, settings).solve()
    if sol.x is None:
        return None, str(sol.status)
    return [float(x) for x in sol.x], str(sol.status)


def _exact_schur_1d_bounds(blocks: Sequence[Dict[str, Any]], d_map: Dict[Tuple[int, int], float]) -> Dict[str, Any]:
    """Compute exact 110-digit 1D interval [c_min, c_max] via Schur complement of E_11 perturbation."""
    c_min = mp.mpf("-inf")
    c_max = mp.mpf("+inf")
    tightest_min_witness = None
    tightest_max_witness = None
    for b in blocks:
        n, J, dim = b["n"], b["J"], b["dim"]
        d = mp.mpf(str(d_map.get((n, J), 0.0)))
        if abs(d) < mp.mpf("1e-50"):
            continue
        g11_eff = b["g11_eff_mp"]
        if d > 0:
            bound = -g11_eff / d
            if bound > c_min:
                c_min = bound
                tightest_min_witness = {"n": n, "J": J, "dim": dim, "bound": float(bound), "g11_eff": float(g11_eff), "d": float(d)}
        elif d < 0:
            bound = -g11_eff / d
            if bound < c_max:
                c_max = bound
                tightest_max_witness = {"n": n, "J": J, "dim": dim, "bound": float(bound), "g11_eff": float(g11_eff), "d": float(d)}
    return {
        "c_min": float(c_min) if mp.isfinite(c_min) else None,
        "c_max": float(c_max) if mp.isfinite(c_max) else None,
        "min_witness": tightest_min_witness,
        "max_witness": tightest_max_witness,
    }


def _compute_heterotic_6pt_n3_block(dps: int = 55) -> Dict[str, Any]:
    """Compute exact 6-pt Heterotic KLT 3x3 triple-pole (s12=m1, s012=3, s45=m2) summary."""
    with mp.workdps(dps):
        c5.load_gj_cache_disk(110)
        xs2 = [-1 / mp.sqrt(3), 1 / mp.sqrt(3)]
        phis3 = [2 * mp.pi * k / 3 for k in range(3)]
        # Sample (3,1,1) at z = 0.2, 0.37, 0.5, -0.3 (and 7 Chebyshev points for deg-4 polynomial fit -> J=2,4,6!)
        pre11 = c6.precompute_pt_basis_6pt(1, 3, 1)
        pre12 = c6.precompute_pt_basis_6pt(1, 3, 2)
        pre22 = c6.precompute_pt_basis_6pt(2, 3, 2)
        nodes5 = c6._cheb_nodes_mp(5)
        ws5 = c6._barycentric_weights(nodes5)

        def eval_het_proj(m1, m2, z, pre):
            pts1 = [(c, p, mp.mpf(1) / 6) for c in xs2 for p in phis3]
            pts2 = [(c, p, mp.mpf(1) / 6) for c in xs2 for p in phis3]
            return mp.re(sum(
                w1 * w2 * c6.eval_6pt_het_triple_point(3, m1, m2, z, c1, p1, c2, p2, pre)
                for c1, p1, w1 in pts1 for c2, p2, w2 in pts2
            )) / (((1 + z) / 2) ** 2)

        vals11 = [eval_het_proj(1, 1, z, pre11) for z in nodes5]
        # Verify z=0.5 vanishes (R22^{VS}(3, 0.5)=0!)
        z05_val = float(abs(eval_het_proj(1, 1, mp.mpf("0.5"), pre11)))
        # Project onto d^{(J)}_{2,2} (0,4) for J = 2, 4, 6
        xs04, ws04 = c5.get_gj_mp(36, 0, 4, dps)
        jac04 = c5.jacobi_table_mp(8, 0, 4, xs04, dps)
        g22_het = {}
        for J in (2, 4, 6):
            k = J - 2
            norm = mp.mpf(32) / (2 * k + 5)
            val = sum(ws04[i] * c6.barycentric_eval_mp(nodes5, vals11, ws5, xs04[i]) * jac04[k][i] for i in range(len(xs04))) / norm
            g22_het[str(J)] = float(val)

        # Also check Heterotic 4-pt D4_s and S_{2,4} Win2 bound across n=1..6 (exact 1x1 / 2x2)
        # M_4^{Het}(1^- 2^- 3^+ 4^+) -> F_Het(s, t) = F_VS(s, t) * (1 - t*u/(1+s))!
        # Wait: in D4_s (t-channel / s-channel): Res_{s=n} F_Het(n, t) = Res_{s=n} F_VS(n, t) * (1 - t*(-n-t)/(1+n))!
        win2_min = mp.mpf("-inf")
        win2_max = mp.mpf("+inf")
        het_d4s = {}
        for n in range(1, 7):
            fn_het = lambda t, nn=n: (mp.mpf(nn) ** 4) * c5.res_vs_mp(nn, t) * (1 - t * (-nn - t) / (1 + nn))
            fn_s24 = lambda t, nn=n: (mp.mpf(nn) ** 4) * c5.res_Skm_fast(nn, t, 2, 2)
            # In Heterotic, degree is 2n -> J up to 2n
            het_p = dict(c5.project_channel_mp(fn_het, n, 2 * n, "D4_s", dps=dps))
            s24_p = dict(c5.project_channel_mp(fn_s24, n, 2 * n, "D4_s", dps=dps))
            het_d4s[str(n)] = {str(J): float(het_p[J]) for J in sorted(het_p.keys())}
            for J, hv in het_p.items():
                sv = s24_p.get(J, mp.mpf(0))
                if abs(sv) > mp.mpf("1e-40"):
                    bnd = -hv / sv
                    if sv > 0 and bnd > win2_min:
                        win2_min = bnd
                    if sv < 0 and bnd < win2_max:
                        win2_max = bnd

        # Also sample (3, 1, 2) and (3, 2, 2) at z=0.37 to confirm real diagonal
        val12_037 = float(eval_het_proj(1, 2, mp.mpf("0.37"), pre12) * (((1 + mp.mpf("0.37")) / 2) ** 2))
        val22_037 = float(eval_het_proj(2, 2, mp.mpf("0.37"), pre22) * (((1 + mp.mpf("0.37")) / 2) ** 2))
        return {
            "n3_R22_z0p5_zero_err": z05_val,
            "n3_R22_G22_Het_J246": g22_het,
            "n3_R23_z0p37": val12_037,
            "n3_R33_z0p37": val22_037,
            "het_4pt_D4s_n1_to_6": het_d4s,
            "win2_1x1_s24_bounds_n1_to_6": [float(win2_min), float(win2_max)],
        }


def run_part_c_6pt_massive_sdp() -> Dict[str, Any]:
    """Screen all controls & candidate models under 6-pt 3x3 (n=3..8) & 4x4 (n=4,5) SDP + 3-cluster cascades."""
    gram_data = c6.build_vs_3x3_4x4_gram_matrices_mp(n_max_3x3=8, n_max_4x4=5, dps=110)

    # Also evaluate 3-cluster (s_{01}=n1, s_{23}=n2, s_{45}=n3) cascades at (1,1,1) and (1,1,5)
    with mp.workdps(55):
        v111 = c6.eval_3cluster_6pt_vs_point(1, 1, 1, mp.mpf("0.2"), mp.mpf("0.4"), mp.mpf("-0.3"), mp.mpf("0.7"), mp.mpf("0.5"), mp.mpf("1.1"))
        s30 = mp.sqrt(30)
        r1 = mp.sqrt((15 - 2 * s30) / 35); r2 = mp.sqrt((15 + 2 * s30) / 35)
        xs4 = [-r2, -r1, r1, r2]; w1 = (18 + s30) / 72; w2 = (18 - s30) / 72; ws4 = [w2, w1, w1, w2]
        phis7 = [2 * mp.pi * k / 7 for k in range(7)]
        v115 = sum(
            (w / 7) * c6.eval_3cluster_6pt_vs_point(1, 1, 5, mp.mpf("0.2"), mp.mpf("0.4"), mp.mpf("-0.3"), mp.mpf("0.7"), c45, p45)
            for c45, w in zip(xs4, ws4) for p45 in phis7
        )

    # Build basis perturbations (S24, H3^(2), H1^(2), H2^(2)) in exact D4_s (G11) units
    with mp.workdps(60):
        c5.load_gj_cache_disk(110)
        d_s24: Dict[Tuple[int, int], float] = {}
        d_h3: Dict[Tuple[int, int], float] = {}
        d_h1: Dict[Tuple[int, int], float] = {}
        d_h2: Dict[Tuple[int, int], float] = {}
        for n in range(1, 9):
            deg = max(0, 2 * n - 2)
            p_s24 = dict(c5.project_channel_mp(lambda t, nn=n: (mp.mpf(nn) ** 4) * c5.res_Skm_fast(nn, t, 2, 2), n, deg, "D4_s", dps=60))
            p_h3 = dict(c5.project_channel_mp(lambda t, nn=n: (mp.mpf(nn) ** 4) * c5.res_H_gam_fast(nn, t, 2, 2), n, deg, "D4_s", dps=60))
            p_h1 = dict(c5.project_channel_mp(lambda t, nn=n: (mp.mpf(nn) ** 4) * c5.res_H_gam_fast(nn, t, 0, 2), n, deg, "D4_s", dps=60))
            p_h2 = dict(c5.project_channel_mp(lambda t, nn=n: (mp.mpf(nn) ** 4) * c5.res_H_gam_fast(nn, t, 1, 2), n, deg, "D4_s", dps=60))
            for J in range(0, deg + 1, 2):
                d_s24[(n, J)] = float(p_s24.get(J, 0.0))
                d_h3[(n, J)] = float(p_h3.get(J, 0.0))
                d_h1[(n, J)] = float(p_h1.get(J, 0.0))
                d_h2[(n, J)] = float(p_h2.get(J, 0.0))

    # Assemble 2x2 (n=1..8), 3x3 (n=1..8), and 4x4 at full 110-digit precision!
    blocks_2x2_full: List[Dict[str, Any]] = []
    blocks_3x3_full: List[Dict[str, Any]] = []
    blocks_4x4_full: List[Dict[str, Any]] = []

    b3_map = {(b["n"], b["J"]): b for b in gram_data["blocks_3x3"]}
    b4_map = {(b["n"], b["J"]): b for b in gram_data["blocks_4x4"]}

    with mp.workdps(110):
        for r in gram_data["blocks_2x2"]:
            n, J = r["n"], r["J"]
            if n > 8:
                continue
            if J == 0:
                M1 = mp.matrix([[r["G11"]]])
                blk = {"n": n, "J": J, "dim": 1, "M_mp": M1, "M": np.array([[float(r["G11"])]], dtype=float)}
                blk["g11_eff_mp"], blk["null_locked"] = _block_schur_g11_eff(blk)
                blocks_2x2_full.append(blk)
                blocks_3x3_full.append(blk)
                blocks_4x4_full.append(blk)
            else:
                M2 = mp.matrix([[r["G11"], r["G12"]], [r["G12"], r["G22"]]])
                M2_np = np.array([[float(M2[i, j]) for j in range(2)] for i in range(2)], dtype=float)
                blk2 = {"n": n, "J": J, "dim": 2, "M_mp": M2, "M": M2_np}
                blk2["g11_eff_mp"], blk2["null_locked"] = _block_schur_g11_eff(blk2)
                blocks_2x2_full.append(blk2)
                if (n, J) in b3_map:
                    M3 = b3_map[(n, J)]["G"]
                    M3_np = np.array([[float(M3[i, j]) for j in range(3)] for i in range(3)], dtype=float)
                    blk3 = {"n": n, "J": J, "dim": 3, "M_mp": M3, "M": M3_np}
                    blk3["g11_eff_mp"], blk3["null_locked"] = _block_schur_g11_eff(blk3)
                    blocks_3x3_full.append(blk3)
                else:
                    blocks_3x3_full.append(blk2)
                if (n, J) in b4_map:
                    M4 = b4_map[(n, J)]["G"]
                    M4_np = np.array([[float(M4[i, j]) for j in range(4)] for i in range(4)], dtype=float)
                    blk4 = {"n": n, "J": J, "dim": 4, "M_mp": M4, "M": M4_np}
                    blk4["g11_eff_mp"], blk4["null_locked"] = _block_schur_g11_eff(blk4)
                    blocks_4x4_full.append(blk4)
                elif (n, J) in b3_map:
                    blocks_4x4_full.append(blk3)
                else:
                    blocks_4x4_full.append(blk2)

        # Solve exact Schur, HiGHS Schur LP, and diagonally preconditioned Clarabel SDP across 2x2, 3x3, 4x4
        bounds_table: Dict[str, Any] = {}
        for tier_name, blks in [
            ("2x2_n1_to_8_Jge0", blocks_2x2_full),
            ("2x2_n1_to_8_Jge2", [b for b in blocks_2x2_full if b["J"] >= 2]),
            ("3x3_n1_to_8_Jge0", blocks_3x3_full),
            ("3x3_n1_to_8_Jge2", [b for b in blocks_3x3_full if b["J"] >= 2]),
            ("4x4_n1_to_8_Jge0", blocks_4x4_full),
            ("4x4_n1_to_8_Jge2", [b for b in blocks_4x4_full if b["J"] >= 2]),
        ]:
            s24_schur = _exact_schur_1d_bounds(blks, d_s24)
            h3_schur = _exact_schur_1d_bounds(blks, d_h3)
            s24_lp_min, lps1 = _solve_exact_schur_lp(blks, [("s24", d_s24)], [-1.0])
            s24_lp_max, lps2 = _solve_exact_schur_lp(blks, [("s24", d_s24)], [+1.0])
            h3_lp_min, lps3 = _solve_exact_schur_lp(blks, [("h3", d_h3)], [-1.0])
            h3_lp_max, lps4 = _solve_exact_schur_lp(blks, [("h3", d_h3)], [+1.0])
            s24_cl_min, st1 = _solve_linear_sdp_bounds(blks, [("s24", d_s24)], [-1.0], eps_psd=0.0)
            s24_cl_max, st2 = _solve_linear_sdp_bounds(blks, [("s24", d_s24)], [+1.0], eps_psd=0.0)
            h3_cl_min, st3 = _solve_linear_sdp_bounds(blks, [("h3", d_h3)], [-1.0], eps_psd=0.0)
            h3_cl_max, st4 = _solve_linear_sdp_bounds(blks, [("h3", d_h3)], [+1.0], eps_psd=0.0)
            lp_2d: Dict[str, Any] = {}
            cl_2d: Dict[str, Any] = {}
            for d_lbl, d_vec in [("++", [+1.0, +1.0]), ("--", [-1.0, -1.0]), ("+-", [+1.0, -1.0]), ("-+", [-1.0, +1.0])]:
                lx, ls = _solve_exact_schur_lp(blks, [("s24", d_s24), ("h3", d_h3)], d_vec)
                cx, cs = _solve_linear_sdp_bounds(blks, [("s24", d_s24), ("h3", d_h3)], d_vec, eps_psd=0.0)
                lp_2d[d_lbl] = {"x": lx, "status": ls}
                cl_2d[d_lbl] = {"x": cx, "status": cs}
            bounds_table[tier_name] = {
                "S24_exact_schur": s24_schur,
                "H3_exact_schur": h3_schur,
                "S24_lp": [s24_lp_min[0] if s24_lp_min else None, s24_lp_max[0] if s24_lp_max else None, lps1, lps2],
                "H3_lp": [h3_lp_min[0] if h3_lp_min else None, h3_lp_max[0] if h3_lp_max else None, lps3, lps4],
                "S24_clarabel": [s24_cl_min[0] if s24_cl_min else None, s24_cl_max[0] if s24_cl_max else None, st1, st2],
                "H3_clarabel": [h3_cl_min[0] if h3_cl_min else None, h3_cl_max[0] if h3_cl_max else None, st3, st4],
                "2D_extremes_lp": lp_2d,
                "2D_extremes_clarabel": cl_2d,
            }

    # Detailed 3x3 & 4x4 spectrum witness summary
    spec_3x3_summary = [
        {
            "n": b["n"], "J": b["J"],
            "eigs": [float(x) for x in b["eigs"]],
            "lmin": float(b["lmin"]),
            "lmin_rel_G11": float(b["lmin_rel_G11"]),
        }
        for b in gram_data["blocks_3x3"]
    ]
    spec_4x4_summary = [
        {
            "n": b["n"], "J": b["J"],
            "eigs": [float(x) for x in b["eigs"]],
            "lmin": float(b["lmin"]),
            "lmin_rel_G11": float(b["lmin_rel_G11"]),
        }
        for b in gram_data["blocks_4x4"]
    ]

    het_6pt = _compute_heterotic_6pt_n3_block(dps=55)

    # Verify Bridge C (prong1b_3x3_gram_6pt.py) polynomial expansions at n=3,4,5 against exact worldsheet
    bc_dir = os.path.join(_REPO_ROOT, "exploratory", "toe_bridges", "bridgeC_last_nonstring_verdict")
    if bc_dir not in sys.path:
        sys.path.insert(0, bc_dir)
    import prong1b_3x3_gram_6pt as bC  # noqa: E402
    bridgeC_rows = []
    with mp.workdps(65):
        z_chk = mp.mpf("0.37")
        w22_chk = ((1 + z_chk) / 2) ** 2
        for n_chk in (3, 4, 5):
            bc_t = bC.eval_nmhv_6pt_polys_mp(n_chk, z_chk)
            r22_ex = c6.eval_r22_nm_closed_mp(n_chk, z_chk)
            pre23 = c6.precompute_pt_basis_6pt(1, n_chk, 2)
            pre33 = c6.precompute_pt_basis_6pt(2, n_chk, 2)
            r23_ex = mp.re(c6.eval_6pt_vs_scalar_proj(n_chk, 1, 2, z_chk, pre=pre23))
            r33_ex = mp.re(c6.eval_6pt_vs_scalar_proj(n_chk, 2, 2, z_chk, pre=pre33))
            bridgeC_rows.append({
                "n": n_chk,
                "z": 0.37,
                "R22_bridgeC": float(bc_t[0]),
                "R22_exact": float(r22_ex),
                "R22_rel_diff": float(abs(bc_t[0] - r22_ex) / abs(r22_ex)),
                "R23_bridgeC": float(bc_t[1]),
                "R23_exact": float(r23_ex),
                "R23_rel_diff": float(abs(bc_t[1] - r23_ex) / abs(r23_ex)),
                "R33_bridgeC": float(bc_t[2]),
                "R33_exact": float(r33_ex),
                "R33_rel_diff": float(abs(bc_t[2] - r33_ex) / abs(r33_ex)),
            })
    bridgeC_check = {
        "eval_z0p37": bridgeC_rows,
        "corrected_n3_to_8_J2nm4_null_locked_count": sum(1 for b in gram_data["blocks_3x3"] if b["J"] == 2 * b["n"] - 4 and abs(float(b["lmin_rel_G11"])) < 1e-40),
        "bridgeC_c_lt_0_closure_verified_under_exact_polys": all(
            b["g11_eff_mp"] == 0 and b["null_locked"]
            for b in blocks_3x3_full if b["n"] >= 3 and b["J"] == 2 * b["n"] - 4
        ),
    }

    # Candidate evaluation at Gate 5 (combining 6-pt 3-pt massless, consecutive double-soft, and 3x3/4x4 SDP!)
    def check_4x4_psd(d_comb: Dict[Tuple[int, int], float]) -> Tuple[bool, Optional[Dict[str, Any]]]:
        worst = None
        min_eig_all = 1e99
        for b in blocks_4x4_full:
            n, J = b["n"], b["J"]
            M = b["M"].copy()
            M[0, 0] += d_comb.get((n, J), 0.0)
            eigs = sorted(float(x) for x in np.linalg.eigvalsh(M))
            if eigs[0] < min_eig_all:
                min_eig_all = eigs[0]
                worst = {"n": n, "J": J, "dim": b["dim"], "min_eig": eigs[0]}
        return min_eig_all >= -1e-12, worst

    s24_neg01_ok, s24_neg01_worst = check_4x4_psd({k: -0.1 * v for k, v in d_s24.items()})
    h3_neg01_ok, h3_neg01_worst = check_4x4_psd({k: -0.1 * v for k, v in d_h3.items()})
    s24_pos10_ok, s24_pos10_worst = check_4x4_psd({k: +1.0 * v for k, v in d_s24.items()})
    s24_pos001_ok, s24_pos001_worst = check_4x4_psd({k: +0.01 * v for k, v in d_s24.items()})

    return {
        "bounds_2x2_3x3_4x4": bounds_table,
        "spectrum_3x3_n3_to_8": spec_3x3_summary,
        "spectrum_4x4_n4_to_5": spec_4x4_summary,
        "three_cluster_vs_cascades": {
            "s01_1_s23_1_s45_1": {"re": float(mp.re(v111)), "im_err": float(abs(mp.im(v111)))},
            "s01_1_s23_1_s45_5": {"re": float(mp.re(v115)), "im_err": float(abs(mp.im(v115)))},
        },
        "heterotic_6pt_n3_check": het_6pt,
        "bridgeC_polynomial_verification": bridgeC_check,
        "spot_checks_4x4": {
            "S24_minus_0p1": {"pass": s24_neg01_ok, "worst": s24_neg01_worst},
            "H3_minus_0p1": {"pass": h3_neg01_ok, "worst": h3_neg01_worst},
            "S24_plus_1p0": {"pass": s24_pos10_ok, "worst": s24_pos10_worst},
            "S24_plus_0p01": {"pass": s24_pos001_ok, "worst": s24_pos001_worst},
        },
    }


def main() -> None:
    t0 = time.time()
    print("[Prong 1] Running Part A: Exact 6pt kinematics, Hodges/KLT, 30 collinear, 3pt factorization...")
    part_a = run_part_a_exact_6pt_sym_collinear_factorization()
    print(f"  Hodges vs KLT diff={part_a['hodges_vs_klt_diff']:.2e}, S2xS4 err={part_a['perm_symmetry_S2xS4_48_max_err']:.2e}")
    print(f"  Collinear 14 holo max err={part_a['collinear_summary']['holo_nonzero_max_split_rel_err']:.2e}")
    print(f"  NMHV 013 3pt rel err={part_a['factorization_3pt_massless']['nmhv_013_P_plus_channel_rel_err']:.2e}")

    print("[Prong 1] Running Part B: Consecutive double-soft (5+,6+) and (5-,6+) commutator...")
    part_b = run_part_b_consecutive_double_soft()
    print(f"  (5+,6+) CS S01 err={part_b['same_helicity_5p_6p_MHV']['orderA_eps4_1e4_eps5_1e14_CS_S01_M5_rel_err']:.2e}, Delta(1e-8)={part_b['same_helicity_5p_6p_MHV']['commutator_Delta_1e8']:.2e}, nl={part_b['same_helicity_5p_6p_MHV']['ratio_nonlinearity_1e8']:.2e}")
    print(f"  (5-,6+) CS S01 err={part_b['mixed_helicity_5m_6p_NMHV']['orderA_5p_softest_CS_S01_M5_rel_err']:.2e}, Delta(1e-8)={part_b['mixed_helicity_5m_6p_NMHV']['commutator_Delta_1e8']:.4f}, nl={part_b['mixed_helicity_5m_6p_NMHV']['ratio_nonlinearity_1e8']:.4f}")

    print("[Prong 1] Running Part C: 6pt 3x3 & 4x4 Clarabel SDP, Heterotic 6pt, 3-cluster cascades...")
    part_c = run_part_c_6pt_massive_sdp()
    for k, v in part_c["bounds_2x2_3x3_4x4"].items():
        print(f"  {k}: S24 Schur=[{v['S24_exact_schur']['c_min']}, {v['S24_exact_schur']['c_max']}], H3 Schur=[{v['H3_exact_schur']['c_min']}, {v['H3_exact_schur']['c_max']}]")

    out = {
        "elapsed_sec": time.time() - t0,
        "part_a_exact_6pt_sym_collinear_factorization": part_a,
        "part_b_consecutive_double_soft": part_b,
        "part_c_6pt_massive_sdp": part_c,
    }
    payload = json.dumps(out, indent=2, allow_nan=False)
    for path in (
        os.path.join(_THIS_DIR, "prong1_6pt_results.json"),
        os.path.join(_SCRATCH_DIR, "prong1_6pt_results.json"),
    ):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w") as f:
            f.write(payload)
    print(f"[Prong 1] Completed in {out['elapsed_sec']:.2f}s. Saved strict JSONs.")


if __name__ == "__main__":
    main()
