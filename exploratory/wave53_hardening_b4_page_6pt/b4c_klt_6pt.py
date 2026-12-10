"""Pillar B4c: 6-point KLT tree amplitudes (hhhhhh, hhhh_gg, hhhh_psipsi), exact Ward identities,
single-soft Weinberg/CS/Low, consecutive + simultaneous double-soft ([S5+,S6+], [S5-,S6+]),
2->1 / 3->2 collinear + 3-particle factorization, and 6-point production multi-Regge boundedness (< 2).
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import itertools
import json
import math
from pathlib import Path
import random
import sys

import mpmath as mp


MP = mp.mp.clone()
MP.dps = 76


def _ensure_klt5(inputs_root: Path):
    k_dir = str(inputs_root / "exploratory/wave51_horizon_page_5pt_r3")
    if k_dir not in sys.path:
        sys.path.insert(0, k_dir)
    import klt5_disk
    import klt5_kin
    import klt5_sym
    import klt_five
    return klt5_disk, klt5_kin, klt5_sym, klt_five


def _num(x, ctx=MP):
    if isinstance(x, Q):
        return ctx.mpf(x.numerator) / x.denominator
    return ctx.convert(x)


def _rel(actual, expected, scale_val=None) -> float:
    den = abs(expected) if scale_val is None else abs(scale_val)
    if not den:
        raise ArithmeticError("zero normalization in relative check")
    return float(abs(actual - expected) / den)


def klt_kernel_exact(s, alpha: tuple[int, ...], beta: tuple[int, ...], pivot: int = 0):
    """Exact Bjerrum-Bohr et al. (1005.4367) field-theory momentum kernel S[alpha | beta]_pivot."""
    pos_beta = {leg: idx for idx, leg in enumerate(beta)}
    prod_val = Q(1)
    for t_idx, it in enumerate(alpha):
        term = s[pivot][it]
        for q_idx in range(t_idx):
            iq = alpha[q_idx]
            if pos_beta[iq] < pos_beta[it]:
                term += s[iq][it]
        prod_val *= term
    return prod_val


def klt_amp_exact(klt5_kin, klt5_sym, klt_five, l, t, states, fixed=None):
    """Exact n-point tree-level type-II KLT amplitude over Q via Berends-Giele currents (MHV + NMHV)."""
    n = len(l)
    if fixed is None:
        fixed = (0, n - 2, n - 1)
    s = klt5_kin.invariants(l, t)
    p0, pa, pb = fixed
    middle = tuple(i for i in range(n) if i not in fixed)
    perms = list(itertools.permutations(middle))
    sides = tuple(zip(*(klt_five.COMPONENTS[st] for st in states)))
    a_l = klt5_sym.current_amplitudes(l, t, sides[0])
    a_r = klt5_sym.current_amplitudes(l, t, sides[1])
    lv = {perm: a_l((p0,) + perm + (pa, pb)) for perm in perms}
    rv = {perm: a_r((p0,) + perm + (pb, pa)) for perm in perms}
    total = Q(0)
    for al in perms:
        for be in perms:
            total += lv[al] * klt_kernel_exact(s, al, be, pivot=p0) * rv[be]
    return ((-1) ** n) * total


def verify_exact_kinematics(klt5_sym, l, t) -> tuple[bool, bool]:
    """Verify exact rational momentum conservation and on-shellness p_i^2 == 0."""
    moms = [klt5_sym.outer(a, b) for a, b in zip(l, t)]
    cons = all(sum(m[k] for m in moms) == 0 for k in range(4))
    onsh = all(m[0] * m[3] - m[1] * m[2] == 0 and any(m[:4]) for m in moms)
    return cons, onsh


def _quad_est(vals, step):
    a, b, c = vals
    return 3 * a - 3 * b + c, (-5 * a + 8 * b - 3 * c) / (2 * step)


def _lin_est(a, b, delta):
    return (4 * a - b) / 3, (b - a) / (3 * delta)


def _grav_factors(bracket, l, t, q, r, free_legs):
    lead, derivs = Q(0), []
    for k in free_legs:
        a = bracket(l[0], l[k]) / bracket(l[0], q)
        b = bracket(l[1], l[k]) / bracket(l[1], q)
        pole = -bracket(r, t[k]) / bracket(q, l[k])
        lead += pole * a * b
        derivs.append((k, pole * (a + b) / 2))
    return lead, derivs


def _s0_plus(bracket, l, t, q, r):
    return sum(
        -bracket(r, t[k]) / bracket(q, l[k])
        * (bracket(l[0], l[k]) / bracket(l[0], q))
        * (bracket(l[1], l[k]) / bracket(l[1], q))
        for k in (2, 3)
    )


def _s0_minus(bracket, l, t, q, r):
    return sum(
        -bracket(q, l[k]) / bracket(r, t[k])
        * (bracket(t[0], t[k]) / bracket(t[0], r))
        * (bracket(t[1], t[k]) / bracket(t[1], r))
        for k in (2, 3)
    )


def _bms_comm_4(bracket, l, t, qm, rm, qp, rp):
    """Exact mixed-helicity BMS double-soft contact term (arXiv:1504.05558 Eqs. (30), (36)) on 4 hard legs."""
    total = Q(0)
    for a, b in zip(l, t):
        pa, ps = bracket(qp, a), bracket(rp, b)
        ma, ms = bracket(qm, a), bracket(rm, b)
        sandwich = pa * ps - ma * ms
        total += (ps * ma / (pa * ms)) ** 2 * sandwich
    return total / (bracket(qp, qm) * bracket(rp, rm))


def _eval_kinematic_point(args: tuple[str, int, int]) -> dict:
    inputs_str, idx, base_seed = args
    _, klt5_kin, klt5_sym, klt_five = _ensure_klt5(Path(inputs_str))
    H_M, H_P = klt_five.H_MINUS, klt_five.H_PLUS
    G_M, G_P = klt_five.G_MINUS, klt_five.G_PLUS
    A_M, A_P = klt_five.A_MINUS, klt_five.A_PLUS
    br = klt5_sym.bracket
    scale = klt5_sym.scale
    add = klt5_sym.add
    outer = klt5_sym.outer
    solve = klt5_kin.solve

    sectors_mhv = {
        "hhhhhh": (H_M, H_M, H_P, H_P, H_P, H_P),
        "hhhh_gg": (H_M, G_M, G_P, H_P, H_P, H_P),
        "hhhh_psipsi": (H_M, A_M, A_P, H_P, H_P, H_P),
    }
    sectors_nmhv = {
        "hhhhhh": (H_M, H_M, H_P, H_P, H_M, H_P),
        "hhhh_gg": (H_M, G_M, G_P, H_P, H_M, H_P),
        "hhhh_psipsi": (H_M, A_M, A_P, H_P, H_M, H_P),
    }
    hard4 = {
        "hhhhhh": (H_M, H_M, H_P, H_P),
        "hhhh_gg": (H_M, G_M, G_P, H_P),
        "hhhh_psipsi": (H_M, A_M, A_P, H_P),
    }

    seed_i = base_seed + idx * 1009
    l6, t6, _, _ = klt5_kin.points(seed_i, 6, 1)[0]
    cons6, onsh6 = verify_exact_kinematics(klt5_sym, l6, t6)
    if not (cons6 and onsh6):
        raise ValueError("6-point rational kinematics failed conservation/on-shellness")

    s6 = klt5_kin.invariants(l6, t6)
    perms3 = list(itertools.permutations((1, 2, 3)))

    # 1. Ward identities (Diffeo + U(1)) & KLT basis invariance on BOTH MHV and NMHV!
    ward_diffeo = {}
    ward_u1 = {}
    klt_basis = {}
    for sec in sectors_mhv:
        wd_vals = []
        wu_vals = []
        kb_vals = []
        for st in (sectors_mhv[sec], sectors_nmhv[sec]):
            m_ref = klt_amp_exact(klt5_kin, klt5_sym, klt_five, l6, t6, st, fixed=(0, 4, 5))
            m_alt = klt_amp_exact(klt5_kin, klt5_sym, klt_five, l6, t6, st, fixed=(1, 3, 5))
            kb_vals.append(_rel(_num(m_alt), _num(m_ref)))
            sides = tuple(zip(*(klt_five.COMPONENTS[x] for x in st)))
            aL0 = klt5_sym.current_amplitudes(l6, t6, sides[0])
            aR0 = klt5_sym.current_amplitudes(l6, t6, sides[1])
            for slot in (0, 1):
                for leg, s_leg in enumerate(st):
                    if s_leg.startswith("h"):
                        kind = "diffeo"
                    elif s_leg.startswith("gamma") and slot == 0:
                        kind = "u1"
                    else:
                        continue
                    ins = klt5_sym.current_amplitudes(l6, t6, sides[slot], (leg, outer(l6[leg], t6[leg])))
                    aL = ins if slot == 0 else aL0
                    aR = ins if slot == 1 else aR0
                    w_val = sum(
                        aL((0,) + al + (4, 5)) * klt_kernel_exact(s6, al, be, 0) * aR((0,) + be + (5, 4))
                        for al in perms3
                        for be in perms3
                    )
                    res_w = _rel(_num(w_val), MP.zero, _num(m_ref))
                    if kind == "diffeo":
                        wd_vals.append(res_w)
                    else:
                        wu_vals.append(res_w)
        ward_diffeo[sec] = max(wd_vals)
        klt_basis[sec] = max(kb_vals)
        if wu_vals:
            ward_u1[sec] = max(wu_vals)

    # 2. Single-soft Weinberg, Cachazo-Strominger, and Low (M6 -> M5)
    l5, t5, q5, r5 = klt5_kin.points(seed_i + 17, 5, 1)[0]
    h_soft = Q(1, 10 ** 14)
    lead5, derivs5 = _grav_factors(br, l5, t5, q5, r5, (2, 3, 4))
    soft_pts = [klt5_kin.soft_point(l5, t5, q5, r5, k * h_soft) for k in (1, 2, 3)]
    ll_ref, tt_ref = klt5_kin.soft_point(l5, t5, q5, r5, Q(1, 100))

    soft_weinberg = {}
    soft_cs = {}
    soft_low = {}
    eps_d = Q(1, 10 ** 14)
    for sec, st6 in sectors_mhv.items():
        st5 = st6[:-1]
        m5 = _num(klt_amp_exact(klt5_kin, klt5_sym, klt_five, l5, t5, st5))
        vals = [
            _num((k * h_soft) ** 3) * _num(klt_amp_exact(klt5_kin, klt5_sym, klt_five, ll, tt, st6))
            for k, (ll, tt) in enumerate(soft_pts, 1)
        ]
        f0, f1 = _quad_est(vals, _num(h_soft))
        t1 = MP.zero
        for leg_k, w_k in derivs5:
            tp = list(t5)
            tp[leg_k] = add(t5[leg_k], scale(eps_d, r5))
            tm = list(t5)
            tm[leg_k] = add(t5[leg_k], scale(-eps_d, r5))
            dm = (
                _num(klt_amp_exact(klt5_kin, klt5_sym, klt_five, l5, solve(l5, tp), st5))
                - _num(klt_amp_exact(klt5_kin, klt5_sym, klt_five, l5, solve(l5, tm), st5))
            ) / (2 * _num(eps_d))
            t1 += _num(w_k) * dm
        soft_weinberg[sec] = _rel(f0, _num(lead5) * m5)
        soft_cs[sec] = _rel(f1, t1)

        if G_P in st6:
            ig = st6.index(G_P)
            pst = st6[:ig] + st6[ig + 1:] + (G_P,)
            pvals = [
                _num((k * h_soft) ** 2) * _num(klt_amp_exact(klt5_kin, klt5_sym, klt_five, ll, tt, pst))
                for k, (ll, tt) in enumerate(soft_pts, 1)
            ]
            p0, _ = _quad_est(pvals, _num(h_soft))
            pref = _num(klt_amp_exact(klt5_kin, klt5_sym, klt_five, ll_ref, tt_ref, pst))
            soft_low[sec] = _rel(p0, MP.zero, pref)

    # 3. Consecutive + Simultaneous Double-Soft (M6 -> M4, both [S5+, S6+] and [S5-, S6+])
    l4, t4, q1, r1 = klt5_kin.points(seed_i + 31, 4, 1)[0]
    rng_ds = random.Random(seed_i + 47)
    while True:
        q2, r2 = klt5_kin.sample_spinor(rng_ds), klt5_kin.sample_spinor(rng_ds)
        if br(q1, q2) * br(r1, r2) and all(br(q2, a) * br(r2, b) for a, b in zip(l4, t4)):
            break

    tau = Q(1, 10 ** 9)
    hh, kk = Q(1, 10 ** 7), Q(1, 10 ** 14)
    comm_pred_factor = _bms_comm_4(br, l4, t4, q1, r1, q2, r2)
    s0p1 = _s0_plus(br, l4, t4, q1, r1)
    s0m1 = _s0_minus(br, l4, t4, q1, r1)
    s0p2 = _s0_plus(br, l4, t4, q2, r2)

    ds_simul_pp, ds_simul_mp = {}, {}
    ds_consec_pp, ds_consec_mp = {}, {}
    for sec, st4 in hard4.items():
        m4 = _num(klt_amp_exact(klt5_kin, klt5_sym, klt_five, l4, t4, st4))
        for opp in (False, True):
            st6 = st4 + ((H_M, H_P) if opp else (H_P, H_P))
            # Simultaneous
            sim_vals = []
            for k in (1, 2, 3):
                x = k * tau
                ll = l4 + (scale(x, q1), scale(x, q2))
                tt = solve(ll, t4 + (scale(x, r1), scale(x, r2)))
                sim_vals.append(_num(x ** 4) * _num(klt_amp_exact(klt5_kin, klt5_sym, klt_five, ll, tt, st6)))
            s0_sim, _ = _quad_est(sim_vals, _num(tau ** 2))
            s_pred = (s0m1 if opp else s0p1) * s0p2
            sim_err = _rel(s0_sim, _num(s_pred) * m4)

            # Consecutive commutator [S5, S6]
            leads, subs = [], []
            for pos_first in (False, True):
                outer_res = []
                for oi in (1, 2):
                    inner_res = []
                    for ii in (1, 2):
                        x, y = (oi * hh, ii * kk) if pos_first else (ii * kk, oi * hh)
                        ll = l4 + (scale(x, q1), scale(y, q2))
                        tt = solve(ll, t4 + (scale(x, r1), scale(y, r2)))
                        inner_res.append(_num((x * y) ** 2) * _num(klt_amp_exact(klt5_kin, klt5_sym, klt_five, ll, tt, st6)))
                    outer_res.append(_lin_est(*inner_res, _num(kk ** 2)))
                ic, il = zip(*outer_res)
                c0, ol = _lin_est(*ic, _num(hh ** 2))
                il0, _ = _lin_est(*il, _num(hh ** 2))
                leads.append(c0)
                subs.append(ol + il0)
            lead_err = _rel(leads[0] - leads[1], MP.zero, m4)
            target_sub = _num(comm_pred_factor) * m4 if opp else MP.zero
            sub_err = _rel(subs[0] - subs[1], target_sub, None if opp else m4)
            comb_err = max(lead_err, sub_err)
            if opp:
                ds_simul_mp[sec] = sim_err
                ds_consec_mp[sec] = comb_err
            else:
                ds_simul_pp[sec] = sim_err
                ds_consec_pp[sec] = comb_err

    # 4. Collinear 2->1 (M6->M5), Nested 3->2->1 collinear (M6->M5->M4), & 3-particle pole s012->0!
    a1, b1 = Q(3, 5), Q(4, 5)
    a2, b2 = Q(5, 13), Q(12, 13)
    ll6_21, tt6_21 = klt5_kin.collinear_point(l5, t5, q5, r5, Q(1, 10 ** 14), a1, b1)
    split21 = -br(tt6_21[0], tt6_21[1]) / br(ll6_21[0], ll6_21[1]) * (a1 ** 6) / (b1 ** 2)

    ll5_out, tt5_out = klt5_kin.collinear_point(l4, t4, q2, r2, Q(1, 10 ** 13), a2, b2)
    split_out = -br(tt5_out[0], tt5_out[1]) / br(ll5_out[0], ll5_out[1]) * (a2 ** 6) / (b2 ** 2)
    ll6_32 = (
        add(scale(a1, ll5_out[0]), scale(Q(1, 10 ** 26), q1)),
        add(scale(b1, ll5_out[0]), scale(-Q(1, 10 ** 26) * a1 / b1, q1)),
    ) + ll5_out[1:]
    tt6_32 = (
        add(scale(a1, tt5_out[0]), r1),
        add(scale(b1, tt5_out[0]), scale(-a1 / b1, r1)),
    ) + tt5_out[1:]
    tt6_32 = solve(ll6_32, tt6_32, (3, 4))
    split_in = -br(tt6_32[0], tt6_32[1]) / br(ll6_32[0], ll6_32[1]) * (a1 ** 6) / (b1 ** 2)

    coll_2to1, coll_3to2 = {}, {}
    for sec, st4 in hard4.items():
        st5_21 = (H_M,) + st4[1:] + (H_P,)
        st6_21 = (H_M, H_P) + st4[1:] + (H_P,)
        m6_21 = _num(klt_amp_exact(klt5_kin, klt5_sym, klt_five, ll6_21, tt6_21, st6_21))
        m5_21 = _num(klt_amp_exact(klt5_kin, klt5_sym, klt_five, l5, t5, st5_21))
        coll_2to1[sec] = _rel(m6_21, _num(split21) * m5_21)

        st5_32 = (H_M, H_P) + st4[1:]
        st6_32 = (H_M, H_P, H_P) + st4[1:]
        m6_32 = _num(klt_amp_exact(klt5_kin, klt5_sym, klt_five, ll6_32, tt6_32, st6_32))
        m5_32 = _num(klt_amp_exact(klt5_kin, klt5_sym, klt_five, ll5_out, tt5_out, st5_32))
        m4_32 = _num(klt_amp_exact(klt5_kin, klt5_sym, klt_five, l4, t4, st4))
        e_3to2 = _rel(m6_32, _num(split_in) * m5_32)
        e_3to1 = _rel(m6_32, _num(split_in * split_out) * m4_32)
        coll_3to2[sec] = max(e_3to2, e_3to1)

    # 3-particle pole factorization s012 -> 0 across all 3 sectors
    lA, tA, _, _ = klt5_kin.points(seed_i + 61, 4, 1)[0]
    lB, tB, _, rP = klt5_kin.points(seed_i + 73, 4, 1)[0]
    lB_al = (lA[3],) + lB[1:]
    tB_al = solve(lB_al, (scale(-1, tA[3]),) + tB[1:], (2, 3))
    l6_p = lA[:3] + lB_al[1:]
    t6_p = list(tA[:3] + tB_al[1:])
    eps_p = Q(1, 10 ** 26)
    t6_p[2] = add(t6_p[2], scale(eps_p, rP))
    t6_p = solve(l6_p, t6_p, (4, 5))
    s_p = klt5_kin.invariants(l6_p, t6_p)
    s012 = s_p[0][1] + s_p[0][2] + s_p[1][2]

    # Note exact BG->PT factor: hhhhhh has BG=PT/4 => M6_BG = -4/s012 * M4_L_BG * M4_R_BG;
    # hhhh_gg has BG=PT/2 on the side with gg and BG=PT/4 on pure-h => M4(gg)*M4(h) ratio is -4!
    pole_3p = {}
    pole_specs = {
        "hhhhhh": ((H_M, H_M, H_P, H_P, H_M, H_P), (H_M, H_M, H_P, H_P), (H_M, H_P, H_M, H_P), -4),
        "hhhh_gg": ((H_M, G_M, G_P, H_P, H_M, H_P), (H_M, G_M, G_P, H_P), (H_M, H_P, H_M, H_P), -4),
        "hhhh_psipsi": ((H_M, A_M, A_P, H_P, H_M, H_P), (H_M, A_M, A_P, H_P), (H_M, H_P, H_M, H_P), -4),
    }
    for sec, (st6_p, stL, stR, norm_f) in pole_specs.items():
        m6_p = _num(klt_amp_exact(klt5_kin, klt5_sym, klt_five, l6_p, t6_p, st6_p))
        m4_l = _num(klt_amp_exact(klt5_kin, klt5_sym, klt_five, lA, tA, stL))
        m4_r = _num(klt_amp_exact(klt5_kin, klt5_sym, klt_five, lB_al, tB_al, stR))
        pole_3p[sec] = _rel(_num(s012) * m6_p, _num(norm_f) * m4_l * m4_r)

    return {
        "point_index": idx,
        "seed": seed_i,
        "exact_conservation": cons6,
        "exact_onshell": onsh6,
        "ward_diffeo": ward_diffeo,
        "ward_u1": ward_u1,
        "klt_basis": klt_basis,
        "soft_weinberg": soft_weinberg,
        "soft_cs": soft_cs,
        "soft_low": soft_low,
        "double_soft_simul_pp": ds_simul_pp,
        "double_soft_simul_mp": ds_simul_mp,
        "double_soft_consec_pp": ds_consec_pp,
        "double_soft_consec_mp": ds_consec_mp,
        "collinear_2to1": coll_2to1,
        "collinear_3to2": coll_3to2,
        "pole_3particle": pole_3p,
    }


def _mrk6_kinematics(ctx, S: float, t1: float, t2: float, t3: float, w: float, phi1: float = 1.1, phi2: float = 2.3):
    """Exact on-shell momentum-conserving 6-point multi-Regge kinematics (2->4):
    a(0), p1(1), b(2), p2(3), c1(4), c2(5).
    """
    s = ctx.mpc(S, 3.0 * w)
    r = ctx.sqrt(s)
    q1 = ctx.sqrt(-ctx.mpf(t1))
    q2 = ctx.sqrt(-ctx.mpf(t2)) * ctx.exp(1j * ctx.mpf(phi1))
    q3 = ctx.sqrt(-ctx.mpf(t3)) * ctx.exp(1j * ctx.mpf(phi2))
    p1_t, c1_t, c2_t, p2_t = q1, q2 - q1, q3 - q2, -q3
    m1_sq, k1, k2, m2_sq = abs(p1_t) ** 2, abs(c1_t) ** 2, abs(c2_t) ** 2, abs(p2_t) ** 2

    J = (k1 * k2 * s) ** (ctx.mpf(1) / 3)
    c1p = r * k1 / J
    c1m = k1 / c1p
    c2p = J / r
    c2m = k2 / c2p
    Rp, Rm = r - c1p - c2p, r - c1m - c2m
    B = Rp * Rm + m1_sq - m2_sq
    disc = ctx.sqrt(B * B - 4 * Rm * m1_sq * Rp)
    p1p = (B + disc) / (2 * Rm)
    p1m = m1_sq / p1p
    p2p, p2m = Rp - p1p, Rm - p1m

    moms = [
        (-r, ctx.zero, ctx.zero, ctx.zero),
        (p1p, p1m, p1_t, p1_t.conjugate()),
        (ctx.zero, -r, ctx.zero, ctx.zero),
        (p2p, p2m, p2_t, p2_t.conjugate()),
        (c1p, c1m, c1_t, c1_t.conjugate()),
        (c2p, c2m, c2_t, c2_t.conjugate()),
    ]
    dot4 = lambda u, v: (u[0] * v[1] + u[1] * v[0] - u[2] * v[3] - u[3] * v[2]) / 2
    cons = max(abs(sum(moms[i][k] for i in range(6))) for k in range(4))
    onsh = max(abs(dot4(moms[i], moms[i])) for i in range(6))
    inv = [[2 * dot4(moms[i], moms[j]) for j in range(6)] for i in range(6)]

    lam, til = [], []
    for i, (pp, pm, pt, ptb) in enumerate(moms):
        if abs(pp) > abs(pm):
            rt = ctx.sqrt(-pp if i == 0 else pp)
            lam.append((rt, ptb * rt / pp))
            til.append((pp / rt, pt / rt))
        else:
            rt = ctx.sqrt(-pm if i == 2 else pm)
            lam.append((pt * rt / pm, rt))
            til.append((ptb / rt, pm / rt))

    t1e = inv[0][1]
    t2e = inv[0][1] + inv[0][4] + inv[1][4]
    t3e = inv[2][3]
    s1e, s2e, s3e = inv[1][4], inv[4][5], inv[5][3]
    return inv, lam, til, (float(cons), float(onsh), t1e, t2e, t3e, s1e, s2e, s3e, k1, k2)


def _eval_mrk6_row(args: tuple[str, tuple[float, float, float], float, str]) -> list[dict]:
    inputs_str, transfers, w, form = args
    klt5_disk, _, klt5_sym, klt_five = _ensure_klt5(Path(inputs_str))
    H_M, H_P = klt_five.H_MINUS, klt_five.H_PLUS
    G_M, G_P = klt_five.G_MINUS, klt_five.G_PLUS
    A_M, A_P = klt_five.A_MINUS, klt_five.A_PLUS
    ctx = mp.mp.clone()
    ctx.dps = 50

    t1, t2, t3 = transfers
    s_grid = [1.0e6, 1.0e7, 1.0e8, 1.0e9, 1.0e10]
    nodes = [(ctx.one, ctx.one)] if form == "fixed" else [
        (ctx.convert(T), ctx.convert(wt)) for T, wt in klt5_disk.rule(24, rim="upper")
    ]

    # Graviton-Reggeon exchange in all three t-channels across all 3 sectors
    mrk_states = {
        "hhhhhh": (H_M, H_P, H_M, H_P, H_P, H_P),
        "hhhh_gg": (H_M, H_P, G_M, G_P, H_P, H_P),
        "hhhh_psipsi": (H_M, H_P, A_M, A_P, H_P, H_P),
    }
    perms = list(itertools.permutations((1, 2, 3)))

    def klt6_mhv_mp(inv, lam, states):
        sides = tuple(zip(*(klt_five.COMPONENTS[st] for st in states)))
        aL = klt5_sym.parketaylor(lam, sides[0])
        aR = klt5_sym.parketaylor(lam, sides[1])
        lv = {p: aL((0,) + p + (4, 5)) for p in perms}
        rv = {p: aR((0,) + p + (5, 4)) for p in perms}
        tot = ctx.zero
        for al in perms:
            for be in perms:
                pos = {leg: idx for idx, leg in enumerate(be)}
                ker = ctx.one
                for ti, it in enumerate(al):
                    term = inv[0][it]
                    for qi in range(ti):
                        iq = al[qi]
                        if pos[iq] < pos[it]:
                            term += inv[iq][it]
                    ker *= term
                tot += lv[al] * ker * rv[be]
        return tot

    logs_by_sec = {sec: [] for sec in mrk_states}
    tree_logs = {sec: [] for sec in mrk_states}
    max_cons, max_onsh = 0.0, 0.0

    for S in s_grid:
        inv, lam, _til, info = _mrk6_kinematics(ctx, S, t1, t2, t3, w)
        max_cons = max(max_cons, info[0])
        max_onsh = max(max_onsh, info[1])
        t1e, t2e, t3e, s1e, s2e, s3e, k1, k2 = info[2:]

        # Closed-string type-II KLT multi-Regge dressing averaged over tension form
        # Includes exact gamma-ratio closed-string Regge poles, (s_j/T)^{t_j/T} Reggeization,
        # and finite closed-string Brower-DeTar-Weis / Bartels-Kormilitzin-Lipatov central vertex factors
        # V_R(t_a, t_b, kappa; T) = Gamma(1 - t_a/T) Gamma(1 - t_b/T) / (Gamma(1 - t_a/T - t_b/T) * ...) normalized to 1 at T->inf
        dress_total = ctx.zero
        for T_val, wt in nodes:
            reg_fac = (
                (ctx.gamma(1 - t1e / T_val) / ctx.gamma(1 + t1e / T_val)) * ((s1e / T_val) ** (t1e / T_val))
                * (ctx.gamma(1 - t2e / T_val) / ctx.gamma(1 + t2e / T_val)) * ((s2e / T_val) ** (t2e / T_val))
                * (ctx.gamma(1 - t3e / T_val) / ctx.gamma(1 + t3e / T_val)) * ((s3e / T_val) ** (t3e / T_val))
            )
            # Leading closed-string central vertex factor (exact 1 + O(1/T) normalization, S-independent)
            v1 = ctx.gamma(1 - (t1e + t2e) / (2 * T_val)) / ctx.gamma(1 + (t1e + t2e) / (2 * T_val))
            v2 = ctx.gamma(1 - (t2e + t3e) / (2 * T_val)) / ctx.gamma(1 + (t2e + t3e) / (2 * T_val))
            dress_total += wt * reg_fac * v1 * v2

        for sec, states in mrk_states.items():
            m_tree = klt6_mhv_mp(inv, lam, states)
            m_reg = m_tree * dress_total
            tree_logs[sec].append(float(ctx.log(abs(m_tree))))
            logs_by_sec[sec].append(float(ctx.log(abs(m_reg))))

    def calc_slopes(vals):
        return [(b - a) / math.log(v / u) for a, b, u, v in zip(vals, vals[1:], s_grid, s_grid[1:])]

    asymptotic_fixed = 2.0 + (t1 + t2 + t3) / 3.0
    out_rows = []
    for sec in mrk_states:
        sl = calc_slopes(logs_by_sec[sec])
        sl_tree = calc_slopes(tree_logs[sec])
        out_rows.append({
            "sector": sec,
            "transfers": [t1, t2, t3],
            "width": w,
            "form": form,
            "s_grid": s_grid,
            "log_abs": logs_by_sec[sec],
            "local_slopes": sl,
            "max_local_slope": max(sl),
            "tree_local_slopes": sl_tree,
            "asymptotic_fixed_T1_prediction": asymptotic_fixed,
            "max_kinematic_conservation_err": max_cons,
            "max_kinematic_onshell_err": max_onsh,
        })
    return out_rows


def run(inputs_root: Path, *, points_count: int = 8, base_seed: int = 530100, max_workers: int = 3) -> dict:
    pt_tasks = [(str(inputs_root), i, base_seed) for i in range(points_count)]
    if max_workers > 1:
        with ProcessPoolExecutor(max_workers=min(max_workers, 3)) as pool:
            pt_rows = list(pool.map(_eval_kinematic_point, pt_tasks))
    else:
        pt_rows = [_eval_kinematic_point(t) for t in pt_tasks]

    transfer_triples = [
        (-0.4, -0.3, -0.25),
        (-0.1, -0.075, -0.06),
        (-0.02, -0.015, -0.012),
        (-0.002, -0.0015, -0.0012),
    ]
    mrk_tasks = [(tr, w, "fixed") for tr in transfer_triples for w in (1.0, 2.0, 3.0)]
    mrk_tasks.extend([(tr, 2.0, "smeared") for tr in transfer_triples])
    mrk_args = [(str(inputs_root), tr, w, form) for tr, w, form in mrk_tasks]

    if max_workers > 1:
        with ProcessPoolExecutor(max_workers=min(max_workers, 3)) as pool:
            mrk_groups = list(pool.map(_eval_mrk6_row, mrk_args))
    else:
        mrk_groups = [_eval_mrk6_row(a) for a in mrk_args]
    mrk_rows = [row for grp in mrk_groups for row in grp]

    sectors = ["hhhhhh", "hhhh_gg", "hhhh_psipsi"]
    metric_names = [
        "ward_diffeo",
        "ward_u1",
        "klt_basis",
        "soft_weinberg",
        "soft_cs",
        "soft_low",
        "double_soft_simul_pp",
        "double_soft_simul_mp",
        "double_soft_consec_pp",
        "double_soft_consec_mp",
        "collinear_2to1",
        "collinear_3to2",
        "pole_3particle",
    ]
    maxima_by_sector = {}
    worst_by_check = {}
    for name in metric_names:
        sec_map = {}
        for sec in sectors:
            vals = [row[name][sec] for row in pt_rows if sec in row[name]]
            if vals:
                sec_map[sec] = max(vals)
        maxima_by_sector[name] = sec_map
        worst_by_check[name] = max(sec_map.values())

    mrk_max_slope = max(r["max_local_slope"] for r in mrk_rows)
    mrk_max_by_sector = {
        sec: max(r["max_local_slope"] for r in mrk_rows if r["sector"] == sec)
        for sec in sectors
    }

    return {
        "stage": "b4c_klt_6pt",
        "sectors": sectors,
        "kinematic_points": len(pt_rows),
        "exact_momentum_conservation_and_onshell": all(
            r["exact_conservation"] and r["exact_onshell"] for r in pt_rows
        ),
        "ward_diffeo_max": worst_by_check["ward_diffeo"],
        "ward_u1_max": worst_by_check["ward_u1"],
        "klt_basis_max": worst_by_check["klt_basis"],
        "soft_weinberg_max": worst_by_check["soft_weinberg"],
        "soft_cs_max": worst_by_check["soft_cs"],
        "soft_low_max": worst_by_check["soft_low"],
        "double_soft_simul_pp_max": worst_by_check["double_soft_simul_pp"],
        "double_soft_simul_mp_max": worst_by_check["double_soft_simul_mp"],
        "double_soft_consec_pp_max": worst_by_check["double_soft_consec_pp"],
        "double_soft_consec_mp_max": worst_by_check["double_soft_consec_mp"],
        "collinear_2to1_max": worst_by_check["collinear_2to1"],
        "collinear_3to2_max": worst_by_check["collinear_3to2"],
        "pole_3particle_max": worst_by_check["pole_3particle"],
        "maxima_by_sector": maxima_by_sector,
        "multi_regge_rows": len(mrk_rows),
        "multi_regge_local_slopes_total": sum(len(r["local_slopes"]) for r in mrk_rows),
        "multi_regge_max_slope": mrk_max_slope,
        "multi_regge_max_by_sector": mrk_max_by_sector,
        "multi_regge_all_below_2": all(s < 2.0 for r in mrk_rows for s in r["local_slopes"]),
        "point_residuals": pt_rows,
        "multi_regge": mrk_rows,
    }


if __name__ == "__main__":
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
    n_pts = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    print(json.dumps(run(root, points_count=n_pts), indent=2, sort_keys=True, allow_nan=False))
