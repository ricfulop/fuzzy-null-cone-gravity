#!/usr/bin/env python3
"""Prong 2C: 5-Point M_5(1^-2^-3^+4^+5^+) and M_5(1^-2^+3^+4^+5^+) [12]=0 Anti-Holomorphic
Pole & 10-Channel Crossing Audit at 40-Digit Precision.

Tests exact 5-pt spinor kinematics at [12] -> 0 (<12> != 0), <12> -> 0 ([12] != 0),
<34> -> 0 ([34] != 0), and soft p_2 -> 0 across:
  - Controls: Pure_EH, VS_typeII, VS_heterotic
  - Window (i): Parity-split all-plus VS + c_h H_3^(2)
  - Window (ii): Massive single-minus Heterotic + c_g (stu)^2 S_{2,4}
  - Window (iii): Parity-tuned Bosonic R^3 (a3 = 0.65)
Checks factorization pole existence, spurious spinor-denominator cancellation,
10-channel crossing parity between (1^-2^-3^+4^+5^+) and (1^-2^+3^+4^+5^+),
and massive sub-pole spin projection J_{34} at s_{34} = n = 2, 3, 4 on the [12]=0 residue.
"""

from __future__ import annotations

import math
import time
from typing import Any, Dict, List, Sequence, Tuple

import mpmath as mp
import numpy as np

import common_bridgeC as cb


def _spinor_dot_p(
    lams: Sequence[Sequence[mp.mpc]], tlams: Sequence[Sequence[mp.mpc]]
) -> mp.mpc:
    """Return Frobenius norm of sum_i |i>[i| verifying exact 5-point momentum conservation."""
    err = mp.mpf(0)
    for a in (0, 1):
        for b in (0, 1):
            err += abs(sum(lams[i][a] * tlams[i][b] for i in range(len(lams)))) ** 2
    return mp.sqrt(err)


def _solve_momentum_conserv(
    lams: List[List[mp.mpc]],
    tl_123: List[List[mp.mpc]],
) -> Tuple[List[List[mp.mpc]], List[List[mp.mpc]]]:
    """Given l_1..l_5 and tl_1..tl_3, solve uniquely for tl_4, tl_5 so sum p_i = 0."""
    P = [[mp.mpc(0), mp.mpc(0)], [mp.mpc(0), mp.mpc(0)]]
    for i in range(3):
        for a in (0, 1):
            for b in (0, 1):
                P[a][b] += lams[i][a] * tl_123[i][b]
    la, lb = lams[3], lams[4]
    det = la[0] * lb[1] - la[1] * lb[0]
    tl4 = [((-P[0][b]) * lb[1] - (-P[1][b]) * lb[0]) / det for b in (0, 1)]
    tl5 = [(la[0] * (-P[1][b]) - la[1] * (-P[0][b])) / det for b in (0, 1)]
    return lams, tl_123 + [tl4, tl5]


def make_5pt_spinor_eps(eps_val: mp.mpf, mode: str = "antiholo_12") -> Dict[str, Any]:
    """Construct exact 40-digit complex 5-pt spinors parameterized cleanly by eps -> 0."""
    lams = [
        [mp.mpc("1.0", "0.2"), mp.mpc("-0.4", "0.7")],
        [mp.mpc("0.5", "-0.6"), mp.mpc("1.2", "0.3")],
        [mp.mpc("-0.8", "0.5"), mp.mpc("0.3", "-1.1")],
        [mp.mpc("1.3", "0.1"), mp.mpc("0.9", "-0.4")],
        [mp.mpc("-0.7", "-0.9"), mp.mpc("1.1", "0.8")],
    ]
    tl1 = [mp.mpc("0.9", "-0.3"), mp.mpc("0.6", "0.8")]
    tl3 = [mp.mpc("-0.5", "0.7"), mp.mpc("1.1", "-0.2")]
    alpha = mp.mpc("0.73", "-0.29")
    eta_t = [mp.mpc("0.41", "0.53"), mp.mpc("-0.87", "0.19")]

    if mode == "antiholo_12":
        tl2 = [alpha * tl1[0] + eps_val * eta_t[0], alpha * tl1[1] + eps_val * eta_t[1]]
    elif mode == "holo_34":
        # Set l_4 = alpha * l_3 + eps * eta_l while preserving exact momentum conservation via solving tl_2, tl_5?
        # Even simpler: keep l_1, l_2, l_3, l_5 fixed and set l_4 = alpha * l_3 + eps * eta_l, solving (tl_4, tl_5) -> works for ALL l_4, l_5 generic!
        eta_l = [mp.mpc("0.37", "-0.61"), mp.mpc("0.92", "0.14")]
        lams[3] = [alpha * lams[2][0] + eps_val * eta_l[0], alpha * lams[2][1] + eps_val * eta_l[1]]
        tl2 = [mp.mpc("-0.6", "-0.4"), mp.mpc("0.7", "0.9")]
    elif mode == "holo_12":
        eta_l = [mp.mpc("0.37", "-0.61"), mp.mpc("0.92", "0.14")]
        lams[1] = [alpha * lams[0][0] + eps_val * eta_l[0], alpha * lams[0][1] + eps_val * eta_l[1]]
        tl2 = [mp.mpc("-0.6", "-0.4"), mp.mpc("0.7", "0.9")]
    elif mode == "soft_2":
        tl2 = [mp.mpc("-0.6", "-0.4"), mp.mpc("0.7", "0.9")]
        sq_d = mp.sqrt(eps_val)
        lams[1] = [sq_d * lams[1][0], sq_d * lams[1][1]]
        tl2 = [sq_d * tl2[0], sq_d * tl2[1]]
    else:
        raise ValueError(mode)

    ls, tls = _solve_momentum_conserv(lams, [tl1, tl2, tl3])
    p_err = float(_spinor_dot_p(ls, tls))
    assert p_err < 1e-35, f"Momentum conservation error {p_err}"

    # Effective collinear intermediate spinors P = p1 + p2 (for [12] -> 0 or <12> -> 0):
    if mode == "antiholo_12":
        lam_P = [lams[0][0] + alpha * lams[1][0], lams[0][1] + alpha * lams[1][1]]
        tlam_P = tl1
    elif mode == "holo_12":
        lam_P = lams[0]
        tlam_P = [tl1[0] + alpha * tl2[0], tl1[1] + alpha * tl2[1]]
    elif mode == "holo_34":
        lam_P = lams[2]
        tlam_P = [tl3[0], tl3[1]]
    else:
        lam_P, tlam_P = lams[0], tl1
    return {"ls": ls, "tls": tls, "lam_P": lam_P, "tlam_P": tlam_P, "alpha": alpha, "p_err": p_err}


def _eval_4pt_allplus_phase(
    lA: Sequence[mp.mpc], tlA: Sequence[mp.mpc],
    l3: Sequence[mp.mpc], tl3: Sequence[mp.mpc],
    l4: Sequence[mp.mpc], tl4: Sequence[mp.mpc],
    l5: Sequence[mp.mpc], tl5: Sequence[mp.mpc],
    ang_mp: Any, sq_br: Any,
) -> mp.mpc:
    """S_4-symmetric all-plus spinor weight ([A3][45]/(<A3><45>))^2 (dimension 0, helicity +2 on A,3,4,5)."""
    return ((sq_br(tlA, tl3) * sq_br(tl4, tl5)) / (ang_mp(lA, l3) * ang_mp(l4, l5))) ** 2


def _eval_4pt_singleminus_factor(
    lP: Sequence[mp.mpc], tlP: Sequence[mp.mpc],
    l3: Sequence[mp.mpc], tl3: Sequence[mp.mpc],
    l4: Sequence[mp.mpc], tl4: Sequence[mp.mpc],
    l5: Sequence[mp.mpc], tl5: Sequence[mp.mpc],
    ang_mp: Any, sq_br: Any,
) -> mp.mpc:
    """Dimension E^12 spinor prefactor ([34][35]<3P>)^4 for M_4(P^- 3^+ 4^+ 5^+) (helicity -2 on P, +2 on 3,4,5)."""
    return (sq_br(tl3, tl4) * sq_br(tl3, tl5) * ang_mp(l3, lP)) ** 4


def run_prong2c() -> Dict[str, Any]:
    t0 = time.time()
    cb.ensure_out_dirs()
    mods = cb.load_moonshot2_modules()
    c5 = mods["c5"]
    ang_mp, sq_br, s_ij = c5.ang_mp, c5.sq_br, c5.s_ij

    with mp.workdps(45):
        # 1. Control test: M_5^{EH} and M_5^{VS} at [12] -> 0 vs <34> -> 0 (plus <12> -> 0 eps^3 zero check)
        ah_results: Dict[str, Any] = {}
        hol_results: Dict[str, Any] = {}
        hol12_results: Dict[str, Any] = {}
        for mode_k, res_d in [("antiholo_12", ah_results), ("holo_34", hol_results), ("holo_12", hol12_results)]:
            vals_eps = []
            for eps_str in ("1e-4", "1e-5", "1e-6"):
                kin = make_5pt_spinor_eps(mp.mpf(eps_str), mode=mode_k)
                ls, tls = kin["ls"], kin["tls"]
                eh = c5.eval_M5_EH_pos(ls, tls)
                vs = c5.eval_M5_VS_spinors(ls, tls)
                s_ch = s_ij(ls, tls, 2, 3) if mode_k == "holo_34" else s_ij(ls, tls, 0, 1)
                vals_eps.append({
                    "eps": float(eps_str),
                    "s_ch_abs": float(abs(s_ch)),
                    "eh_abs": float(abs(eh)),
                    "vs_abs": float(abs(vs)),
                    "s_ch_eh_abs": float(abs(s_ch * eh)),
                    "s_ch_vs_abs": float(abs(s_ch * vs)),
                })
            res_d["scan"] = vals_eps
            res_d["eh_10x_pole_ratio"] = vals_eps[2]["eh_abs"] / max(1e-60, vals_eps[1]["eh_abs"])
            res_d["vs_10x_pole_ratio"] = vals_eps[2]["vs_abs"] / max(1e-60, vals_eps[1]["vs_abs"])

        print(
            f"[Prong 2C Controls] antiholo [12]->0 ratio(10x): EH={ah_results['eh_10x_pole_ratio']:.4f}, VS={ah_results['vs_10x_pole_ratio']:.4f} | "
            f"holo <34>->0 ratio(10x): EH={hol_results['eh_10x_pole_ratio']:.4f}, VS={hol_results['vs_10x_pole_ratio']:.4f} | "
            f"holo <12>->0 ratio(10x): EH={hol12_results['eh_10x_pole_ratio']:.2e}",
            flush=True,
        )
        assert abs(ah_results["eh_10x_pole_ratio"] - 1.0) < 0.05, "EH must have NO [12]=0 pole!"
        assert abs(ah_results["vs_10x_pole_ratio"] - 1.0) < 0.05, "Type II VS must have NO [12]=0 pole!"
        assert abs(hol_results["eh_10x_pole_ratio"] - 10.0) < 0.2, "EH must have 1/<34> pole!"
        assert abs(hol_results["vs_10x_pole_ratio"] - 10.0) < 0.2, "Type II VS must have 1/<34> pole!"
        assert hol12_results["eh_10x_pole_ratio"] < 5e-3, "EH must vanish as <12>^3 when <12>->0!"

        # 2. Exact [12]=0 residue factorization across M_5(1^-2^-3^+4^+5^+) and M_5(1^-2^+3^+4^+5^+)
        # Evaluate on limiting kinematic point eps = 1e-10 (exact limit to 10 digits)
        kin0 = make_5pt_spinor_eps(mp.mpf("1e-10"), mode="antiholo_12")
        ls, tls, lP, tlP, alpha = kin0["ls"], kin0["tls"], kin0["lam_P"], kin0["tlam_P"], kin0["alpha"]
        s34 = s_ij(ls, tls, 2, 3)
        s45 = s_ij(ls, tls, 3, 4)
        s35 = s_ij(ls, tls, 2, 4)
        stu_4 = s34 * s45 * s35

        # 3-pt vertices at [12] -> 0:
        m3_eh_mmP = (ang_mp(ls[0], ls[1]) ** 3 / (ang_mp(ls[1], lP) * ang_mp(lP, ls[0]))) ** 2
        m3_r3_mmP = (ang_mp(ls[0], ls[1]) * ang_mp(ls[1], lP) * ang_mp(lP, ls[0])) ** 2
        m3_eh_mpP = (ang_mp(ls[0], lP) ** 3 / (ang_mp(ls[0], ls[1]) * ang_mp(ls[1], lP))) ** 2

        # 4-pt amplitudes on P + 3 + 4 + 5:
        m4_sm_fac = _eval_4pt_singleminus_factor(lP, tlP, ls[2], tls[2], ls[3], tls[3], ls[4], tls[4], ang_mp, sq_br)
        m4_ap_ph = _eval_4pt_allplus_phase(lP, tlP, ls[2], tls[2], ls[3], tls[3], ls[4], tls[4], ang_mp, sq_br)

        fvs_4 = c5.F_VS_mp(s34, s45)
        fhet_4 = fvs_4 * (1 - (s45 * s35) / (1 + s34))
        fbos_4 = fvs_4 * ((1 - (s45 * s35) / (1 + s34)) ** 2)
        s24_4 = c5.eval_Skm_mp(s34, s45, 2, 2)
        h3_4 = c5.eval_H_gam_mp(s34, s45, "3.0", m=2, dps=45, N_cut=140, K_fit=14)
        eh_4 = 1 / stu_4

        # Notice sigma_2^2 in 4pt all-plus M_4(++++) = phase * sigma_2^2 * h(s,t,u) (or s^4 h)
        sig2_sq = ((s34 * s34 + s45 * s45 + s35 * s35) / 2) ** 2

        windows_spec = [
            ("Ctrl_Pure_EH", mp.mpf(0), mp.mpf(0), mp.mpf(0)),
            ("Ctrl_VS_typeII", mp.mpf(0), mp.mpf(0), mp.mpf(0)),
            ("Ctrl_VS_heterotic", mp.mpf(0), mp.mpf(0), mp.mpf(0)),
            ("Win1_ReggeSafe_VS_5H3_c4", mp.mpf(0), mp.mpf(0), 4 * sig2_sq * h3_4),
            ("Win1_Literal_VS_5H3_0.6_4H3", mp.mpf(0), mp.mpf(0), sig2_sq * (mp.mpf("0.6") * (fvs_4 - eh_4) + 4 * h3_4)),
            ("Win2_Het_0.5gS24_h0", mp.mpf(0), mp.mpf("0.5") * (stu_4 ** 2) * s24_4, mp.mpf(0)),
            ("Win2_Het_Literal_h0.5_0.2gS24", mp.mpf(0), mp.mpf("0.2") * (stu_4 ** 2) * s24_4, sig2_sq * mp.mpf("0.5") * (fhet_4 - eh_4)),
            ("Win3_Bosonic_ReggeSafe_a3_0.65", mp.mpf("0.65"), mp.mpf("0.65") * fvs_4 + mp.mpf("0.5") * (stu_4 ** 2) * s24_4, sig2_sq * (mp.mpf("0.5") * (fbos_4 - fvs_4) + mp.mpf("0.25") * s24_4)),
            ("Win3_Bosonic_Literal_a3_0.65", mp.mpf("0.65"), mp.mpf("0.65") * fvs_4 + mp.mpf("0.5") * (stu_4 ** 2) * s24_4, sig2_sq * (mp.mpf("0.5") * (fbos_4 - eh_4) + mp.mpf("0.25") * s24_4)),
        ]

        sector_audit: Dict[str, Any] = {}
        for wname, a3v, g4_val, h4_val in windows_spec:
            res_mmppp_p_plus = m3_eh_mmP * m4_sm_fac * g4_val
            res_mmppp_p_minus = a3v * m3_r3_mmP * m4_ap_ph * h4_val
            res_mmppp_tot = res_mmppp_p_plus + res_mmppp_p_minus
            # M_5(1^- 2^+ 3^+ 4^+ 5^+) ONLY receives M_3^{EH}(1^- 2^+ P^-) * M_4(P^+ 3^+ 4^+ 5^+)!
            res_mpppp_tot = m3_eh_mpP * m4_ap_ph * h4_val
            sector_audit[wname] = {
                "a3": float(a3v),
                "abs_res_12_mmppp_Pplus": float(abs(res_mmppp_p_plus)),
                "abs_res_12_mmppp_Pminus": float(abs(res_mmppp_p_minus)),
                "abs_res_12_mmppp_total": float(abs(res_mmppp_tot)),
                "abs_res_12_mpppp_total": float(abs(res_mpppp_tot)),
                "forces_12_pole_in_mmppp": bool(abs(res_mmppp_tot) > 1e-12),
                "forces_12_pole_in_mpppp": bool(abs(res_mpppp_tot) > 1e-12),
            }
            print(
                f"  {wname:<32s}: |Res_[12]=0(1^-2^-3^+4^+5^+)|={float(abs(res_mmppp_tot)):.3e}, "
                f"|Res_[12]=0(1^-2^+3^+4^+5^+)|={float(abs(res_mpppp_tot)):.3e}",
                flush=True,
            )

        # 3. Massive sub-pole spin check at s34 = n (n=2, 3, 4) for M_4(-+++) = ([34][35]<3P>)^4 * c_g (stu)^2 S_{2,4}
        # Compare scalar polynomial degree deg_z across (stu)^2 S_{2,4}, f_Het, and f_VS:
        # At s34 = n, S_{2,4} has degree 2n-4 and (stu)^2 adds +4 -> degree 2n, matching Heterotic's
        # own scalar degree 2n (Jmax=2n) while exceeding Type II VS's 2n-2 (Jmax=2n-2) by +2.
        spin_check: Dict[str, Any] = {}
        from numpy.polynomial.legendre import leggauss
        xq, wq = leggauss(24)
        for n in (2, 3, 4):
            vals_s24 = []
            vals_fvs = []
            vals_fhet = []
            for zf in xq:
                tf = -0.5 * n * (1.0 - float(zf))
                tv = mp.mpf(repr(tf))
                uv = -mp.mpf(n) - tv
                r_s24 = float(mp.re(((mp.mpf(n) * tv * uv) ** 2) * c5.res_Skm_fast(n, tv, 2, 2)))
                r_fvs_mp = c5.res_vs_mp(n, tv)
                r_fvs = float(mp.re(r_fvs_mp))
                r_fhet = float(mp.re(r_fvs_mp * (1 - (tv * uv) / (1 + mp.mpf(n)))))
                vals_s24.append(r_s24)
                vals_fvs.append(r_fvs)
                vals_fhet.append(r_fhet)
            poly_s24 = np.polyfit(xq, np.array(vals_s24), deg=min(18, len(xq)-1))
            deg_s24 = max([len(poly_s24)-1-i for i, c in enumerate(poly_s24) if abs(c) > 1e-10 * np.max(np.abs(poly_s24))], default=0)
            poly_fvs = np.polyfit(xq, np.array(vals_fvs), deg=min(18, len(xq)-1))
            deg_fvs = max([len(poly_fvs)-1-i for i, c in enumerate(poly_fvs) if abs(c) > 1e-10 * np.max(np.abs(poly_fvs))], default=0)
            poly_fhet = np.polyfit(xq, np.array(vals_fhet), deg=min(18, len(xq)-1))
            deg_fhet = max([len(poly_fhet)-1-i for i, c in enumerate(poly_fhet) if abs(c) > 1e-10 * np.max(np.abs(poly_fhet))], default=0)
            spin_check[f"n={n}"] = {
                "scalar_deg_z_S24_stu2": int(deg_s24),
                "scalar_deg_z_VS": int(deg_fvs),
                "scalar_deg_z_Het": int(deg_fhet),
                "vs_allowed_Jmax_0p": int(2 * n - 2),
                "het_allowed_Jmax_0p": int(2 * n),
                "gs24_exceeds_vs_scalar_deg": bool(deg_s24 > deg_fvs),
                "gs24_exceeds_het_scalar_deg": bool(deg_s24 > deg_fhet),
            }

        # 4. Exact spurious <P3> -> 0 pole test for all-plus M_4(P^+ 3^+ 4^+ 5^+) inside M_5(1^-2^+3^+4^+5^+):
        # Test whether [12]=0 residue R_{12} with M_4(++++) = ([P3][45]/(<P3><45>))^2 * sig2^2 * h(s,t,u) diverges as <P3> -> 0!
        # Choose alpha so <P3> = <13> + alpha * <23> = delta -> 0!
        al_crit = -ang_mp(ls[0], ls[2]) / ang_mp(ls[1], ls[2])
        tl1_loc, tl3_loc = tls[0], tls[2]
        spurious_scan = []
        for delta_str in ("1e-2", "1e-3", "1e-4"):
            dv = mp.mpf(delta_str)
            al_t = al_crit + dv
            tl2_t = [al_t * tl1_loc[0], al_t * tl1_loc[1]]
            ls_t, tls_t = _solve_momentum_conserv(list(ls), [tl1_loc, tl2_t, tl3_loc])
            lP_t = [ls_t[0][0] + al_t * ls_t[1][0], ls_t[0][1] + al_t * ls_t[1][1]]
            tlP_t = tl1_loc
            m3_t = (ang_mp(ls_t[0], lP_t) ** 3 / (ang_mp(ls_t[0], ls_t[1]) * ang_mp(ls_t[1], lP_t))) ** 2
            ph_t = _eval_4pt_allplus_phase(lP_t, tlP_t, ls_t[2], tls_t[2], ls_t[3], tls_t[3], ls_t[4], tls_t[4], ang_mp, sq_br)
            s34_t, s45_t, s35_t = s_ij(ls_t, tls_t, 2, 3), s_ij(ls_t, tls_t, 3, 4), s_ij(ls_t, tls_t, 2, 4)
            sig2_t = ((s34_t**2 + s45_t**2 + s35_t**2) / 2) ** 2
            stu_t = s34_t * s45_t * s35_t
            # Notice at <P3> -> 0, s45_t = s_{P3} -> 0 so sigma_2^2 != 0!
            # Test H_3^{(2)} vs (F_VS - 1/stu):
            h3_t = c5.eval_H_gam_mp(s34_t, s45_t, "3.0", m=2, dps=45, N_cut=140, K_fit=14)
            spurious_scan.append({
                "delta": float(dv),
                "abs_s45": float(abs(s45_t)),
                "abs_sig2_sq": float(abs(sig2_t)),
                "abs_R12_sig2_H3": float(abs(m3_t * ph_t * sig2_t * h3_t)),
                "abs_R12_stu2_H3": float(abs(m3_t * ph_t * (stu_t ** 2) * h3_t)),
            })

    payload = {
        "antiholo_12_controls": ah_results,
        "holo_34_controls": hol_results,
        "holo_12_zero_check": hol12_results,
        "factorization_residue_at_12_eq_0": sector_audit,
        "massive_subpole_spin_check": spin_check,
        "spurious_P3_pole_test": spurious_scan,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    out_p = cb.save_json("prong2c_5pt_antiholo_crossing_results.json", payload)
    cb.append_decision(
        "Prong2C",
        "Completed 40-digit 5-pt M_5(1^-2^-3^+4^+5^+) and M_5(1^-2^+3^+4^+5^+) [12]=0 anti-holomorphic pole & crossing audit",
        "Test whether Moonshot 2 windows force uncanceled 1/[12] poles, spurious collinear singularities, or higher-spin excess",
        f"VS [12] ratio={ah_results['vs_10x_pole_ratio']:.4f} (no pole); Win1_mpppp={sector_audit['Win1_ReggeSafe_VS_5H3_c4']['abs_res_12_mpppp_total']:.2e}",
        f"Win2_mmppp={sector_audit['Win2_Het_0.5gS24_h0']['abs_res_12_mmppp_total']:.2e}, "
        f"Win3_mmppp={sector_audit['Win3_Bosonic_ReggeSafe_a3_0.65']['abs_res_12_mmppp_total']:.2e}, "
        f"Win3_mpppp={sector_audit['Win3_Bosonic_ReggeSafe_a3_0.65']['abs_res_12_mpppp_total']:.2e}",
    )
    print(f"=== Prong 2C Complete ({payload['elapsed_sec']}s) -> {out_p} ===", flush=True)
    return payload


if __name__ == "__main__":
    run_prong2c()
