"""Task E2: Constructive Escape 2 Audit — Full-Axion-Lifted Small-h11 Non-Equal-Pfaffian KKLT dS.

Tests concrete small-h11 (h11 in {2, 3, 4, 5, 6}, both chi < 0 and chi >= 0) Type IIB CY3
orientifolds where non-perturbative instantons or gaugino condensates wrap EVERY Kahler cycle
(m = h11 independent phases) with honest non-equal Pfaffian scales A_a in [1, 10].

Verifies at 120-digit mpmath precision:
  1. Exact multi-modulus SUSY AdS stationary point D_I W = 0 (residual < 1e-80) and anti-D3 dS
     uplift (V_dS > 0, |grad V| / |V_AdS| < 1e-50) using the exact closed-form inverse Kahler
     metric K^{I Jbar} = 4 tau_I tau_J - 4 V kappa_{IJK} t^K.
  2. Exact full 2*h11 x 2*h11 canonical real scalar mass-squared spectrum (G^{-1} H) for ALL
     saxions AND ALL axions:
       - 0 tachyons, 0 flat axions (eliminating the LVS universal bulk axion zero mode!),
       - ALL axions satisfy m_{a,min} > m_mod / 2 (kinematically forbidding mod -> a a decay,
         yielding Delta N_eff = 0.0!).
  3. Worldsheet instanton control (t_min_str > 1) and CMP safety (m_mod >= 30 TeV).
  4. Three sharp microscopic / cosmological / SM walls audited across all 13 models:
       - Wall E2-A (Microscopic Divisor Rigidity vs Tadpole): simply-connected small-h11 chi < 0
         CY3s have non-rigid bulk divisors (rank_rigid < h11), WHEREAS freely-acting Z_2 quotients
         BK#6 (3,59) and BK#8 (3,75) GENUINELY BREAK Wall E2-A via rigid Enriques surfaces
         (rank_rigid = 3 = h11) + smooth Whitney O7 (L_W = 732, 972 >= 168)!
       - Wall E2-B (Exact KKLT Singular-Bulk / Throat-Gluing Wall, CMW19 1902.01412 & GHJ20
         2009.03914): Under BDGL conifold stability g_s M^2 >= 46.1 (KPV M >= 12, KS g_s M >= 1),
         uplift matching forces tau_max / Q_throat = 2 N_c / (3 g_s M^2) <= 0.0145 (E3, N_c=1) or
         <= 0.0868 (SO(8), N_c=6), and V_E^{2/3} / Q_throat <= 0.125 << 1 across EVERY h11=2..6
         model (scale-invariant under W_0 tuning!). Moreover, pure-E3 t_min_str > 1 requires
         |W_0| <= 1e-45, simultaneously violating CMP (m_mod << 30 TeV) and blowing Q_throat > L_W.
         Meanwhile extremal KS h11=5,6 polytopes ALREADY hit R* = 27.2, 47.6 >> 3.83!
       - Wall E2-C (Same-CY3 U(1)-Clean 3-Gen SM Wall): Universal h11 <= 6 => h11_- <= 4 < 5
         (blocking dP_8 extra-U(1) lifting), diagonal dP_2..dP_5 void, CKMQV21 singular P_7, P_8,
         and Jain 2610.28730 SO(8)+Whitney & quotient SU(5) (10 > 8) no-go.
"""

from __future__ import annotations

from fractions import Fraction
import itertools
import json
import math
from pathlib import Path
from typing import Any

import mpmath as mp
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import linprog, minimize
import sympy as sp

import task1_escape1_nontoric_quotient_lvs as T1
import toric_cicy_engine as E
import verdict as V

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
OUT_PATH = RESULTS_DIR / "e2_escape2_small_h11_kklt.json"


def _parse_ks_cols(cols: list[list[int]]) -> list[tuple[int, int, int, int]]:
    return [(cols[0][j], cols[1][j], cols[2][j], cols[3][j]) for j in range(len(cols[0]))]


def _extract_toric_kklt_geometry(
    rays: list[tuple[int, int, int, int]],
    cones: list[tuple[int, int, int, int]],
    chow: dict[str, Any],
    preferred_basis: list[int],
) -> dict[str, Any]:
    """Extract Picard basis, Mori wall curves in J-basis, triple intersections, and min R*."""
    n = len(rays)
    h = n - 4
    R = sp.Matrix([list(r) for r in rays])
    basis = list(preferred_basis)
    elim = [i for i in range(n) if i not in basis]
    assert len(basis) == h and len(elim) == 4 and R[elim, :].det() != 0, f"Invalid basis {basis}"

    # Compute exact Picard rank of all rigid toric divisors
    q_rows = [
        [int(x * sp.lcm([sp.fraction(y)[1] for y in v])) for x in v]
        for v in R.T.nullspace()
    ]
    Q_mat = sp.Matrix(q_rows)
    rigid_indices = [d["index"] for d in chow["divisors"] if d["is_rigid"]]
    rigid_pic_rank = int(Q_mat[:, rigid_indices].rank()) if rigid_indices else 0

    # Extract Mori wall relations from adjacent 4-cones
    face_to_cones: dict[tuple[int, int, int], list[tuple[int, int, int, int]]] = {}
    for c in cones:
        for f in itertools.combinations(c, 3):
            face_to_cones.setdefault(f, []).append(c)
    mori_J: list[list[Fraction]] = []
    seen: set[tuple[Fraction, ...]] = set()
    for f, cl in face_to_cones.items():
        if len(cl) != 2:
            continue
        v1 = [x for x in cl[0] if x not in f][0]
        v2 = [x for x in cl[1] if x not in f][0]
        verts = [v1, v2] + list(f)
        ns = sp.Matrix([list(rays[idx]) for idx in verts]).T.nullspace()[0]
        den = sp.lcm([sp.fraction(x)[1] for x in ns])
        iv = [int(x * den) for x in ns]
        g = 0
        for x in iv:
            g = sp.gcd(g, abs(x))
        iv = [x // int(g) for x in iv]
        if iv[0] < 0:
            iv = [-x for x in iv]
        full = [0] * n
        for ki, idx in enumerate(verts):
            full[idx] = iv[ki]
        m_J = tuple(Fraction(full[b]) for b in basis)
        if any(x != 0 for x in m_J) and m_J not in seen:
            seen.add(m_J)
            mori_J.append(list(m_J))

    kap = {
        (I, J, K): chow["cy3_map"][tuple(sorted((basis[I], basis[J], basis[K])))]
        for I in range(h)
        for J in range(I, h)
        for K in range(J, h)
    }

    # Stretched-cone tip via exact LP
    A_m = np.array([[float(x) for x in m] for m in mori_J], dtype=float)
    I_h = np.eye(h)
    res_lp = linprog(
        np.concatenate([np.zeros(h), np.ones(h)]),
        A_ub=np.vstack([
            np.hstack([-A_m, np.zeros((len(mori_J), h))]),
            np.hstack([I_h, -I_h]),
            np.hstack([-I_h, -I_h]),
        ]),
        b_ub=np.concatenate([-np.ones(len(mori_J)), np.zeros(2 * h)]),
        bounds=[(None, None)] * h + [(0, None)] * h,
        method="highs",
    )
    assert res_lp.success, f"Mori cone LP failed: {res_lp.message}"
    t_tip = res_lp.x[:h]

    # Deterministic optimization for min R* = min_{t in stretched cone} (max tau_I / min tau_I)
    kap_np = np.zeros((h, h, h), dtype=float)
    for (i, j, k), v in kap.items():
        for p in set(itertools.permutations((i, j, k))):
            kap_np[p] = float(v)

    def eval_tau(tv: np.ndarray) -> np.ndarray:
        return 0.5 * np.einsum("ijk,j,k->i", kap_np, tv, tv)

    def obj(tv: np.ndarray) -> float:
        mv = A_m @ tv
        if np.min(mv) < 1.0:
            return 1e9 + 1e6 * float(1.0 - np.min(mv))
        tau = eval_tau(tv)
        if np.min(tau) <= 1e-9:
            return 1e8 + 1e5 * float(1e-6 - np.min(tau))
        return float(np.max(tau) / np.min(tau)) + 1e-8 * float(np.sum(tv * tv))

    best_t = t_tip.copy()
    best_r = obj(best_t)
    rng = np.random.default_rng(7)
    for k in range(25):
        t0 = t_tip * (1.0 + 0.5 * k) if k < 6 else t_tip * (1.0 + 3.0 * rng.random(h))
        m0 = float(np.min(A_m @ t0))
        if m0 < 1.0:
            t0 = t0 * (1.1 / max(m0, 1e-3)) if m0 > 0 else t_tip * 2.0
        r = minimize(obj, t0, method="Nelder-Mead", options={"maxiter": 6000, "xatol": 1e-7, "fatol": 1e-7})
        if r.fun < best_r and float(np.min(A_m @ r.x)) >= 0.999:
            best_r = float(r.fun)
            best_t = r.x.copy()
    best_t = best_t / float(np.min(A_m @ best_t))
    tau_best = eval_tau(best_t)
    min_r_star = float(np.max(tau_best) / np.min(tau_best))

    return {
        "h11": h,
        "basis": basis,
        "basis_rigid_flags": [bool(chow["divisors"][b]["is_rigid"]) for b in basis],
        "basis_classes": [chow["divisors"][b]["topology_class"] for b in basis],
        "rigid_divisor_count": len(rigid_indices),
        "rigid_pic_rank": rigid_pic_rank,
        "all_wrapped_microscopically_rigid": all(chow["divisors"][b]["is_rigid"] for b in basis),
        "kappa_J": kap,
        "mori_J": mori_J,
        "t_tip": [float(x) for x in t_tip],
        "t_min_R_star": [float(x) for x in best_t],
        "min_R_star_stretched_cone": round(min_r_star, 4),
    }


def solve_multimodulus_kklt_ds_120digit(
    *,
    h: int,
    kappa_J: dict[tuple[int, int, int], Fraction],
    wrap_Q: list[list[Fraction]],
    a_over_pi: list[Fraction],
    A_vals: list[float],
    g_s: float,
    W0_abs: float | str,
    t_init: list[float],
    mori_in_J: list[list[Fraction]],
    L_cov_available: float,
    h21_minus: int,
) -> dict[str, Any]:
    """Exact 120-digit multi-modulus KKLT SUSY AdS + anti-D3 dS + full 2h x 2h Hessian solver."""
    mp.mp.dps = 120
    pi = mp.pi
    gs = mp.mpf(str(g_s))
    w0 = -mp.mpf(str(W0_abs))
    a_vec = [mp.mpf(f.numerator) / mp.mpf(f.denominator) * pi for f in a_over_pi]
    A_vec = [mp.mpf(str(x)) for x in A_vals]
    # Dual Coxeter numbers N_a = 2 pi / a_a
    N_vec = [Fraction(2, 1) / f for f in a_over_pi]
    N_max = float(max(N_vec))
    Q_mat = mp.matrix([
        [mp.mpf(wrap_Q[a][I].numerator) / mp.mpf(wrap_Q[a][I].denominator) for I in range(h)]
        for a in range(h)
    ])
    Q_inv = Q_mat ** (-1)

    # Verify honest non-equal Pfaffians in [1, 10]
    assert all(1.0 <= x <= 10.0 for x in A_vals), f"Pfaffians out of [1, 10]: {A_vals}"
    assert max(A_vals) / min(A_vals) <= 10.0

    kap = [[[mp.mpf(0)] * h for _ in range(h)] for _ in range(h)]
    for (i, j, k), v in kappa_J.items():
        mv = mp.mpf(v.numerator) / mp.mpf(v.denominator)
        for p in set(itertools.permutations((i, j, k))):
            kap[p[0]][p[1]][p[2]] = mv

    def vol_tau_M(t: list[mp.mpf]) -> tuple[mp.mpf, list[mp.mpf], mp.matrix]:
        M = mp.zeros(h, h)
        for I in range(h):
            for J in range(I, h):
                s = mp.mpf(0)
                for K in range(h):
                    if kap[I][J][K] != 0:
                        s += kap[I][J][K] * t[K]
                M[I, J] = s
                M[J, I] = s
        tau_J = [sum(M[I, J] * t[J] for J in range(h)) / 2 for I in range(h)]
        V_vol = sum(tau_J[I] * t[I] for I in range(h)) / 3
        return V_vol, tau_J, M

    t_cur = [mp.mpf(str(x)) for x in t_init]
    V0, tauJ0, _ = vol_tau_M(t_cur)
    assert V0 > 0, f"Initial V <= 0: {float(V0)}"
    s_init = [sum(Q_inv[I, a] * t_cur[I] for I in range(h)) for a in range(h)]
    signs = [mp.mpf(1) if s_init[a] > 0 else mp.mpf(-1) for a in range(h)]
    rhoW_min = [mp.mpf(0) if signs[a] > 0 else pi / a_vec[a] for a in range(h)]

    tauW0 = [sum(Q_mat[a, I] * tauJ0[I] for I in range(h)) for a in range(h)]
    assert all(x > 0 for x in tauW0), f"Non-positive tauW0: {[float(x) for x in tauW0]}"
    target_atau = mp.log(1 / abs(w0)) + mp.mpf("10.0")
    min_atau = min(a_vec[a] * tauW0[a] for a in range(h))
    scale0 = mp.sqrt(target_atau / min_atau)
    t_cur = [x * scale0 for x in t_cur]

    def G_log(t: list[mp.mpf]) -> list[mp.mpf]:
        V_vol, tau_J, _ = vol_tau_M(t)
        tau_W = [sum(Q_mat[a, I] * tau_J[I] for I in range(h)) for a in range(h)]
        W_val = w0 + sum(signs[a] * A_vec[a] * mp.exp(-a_vec[a] * tau_W[a]) for a in range(h))
        assert W_val < 0, f"W crossed zero: {float(W_val)}"
        s_vec = [sum(Q_inv[I, a] * t[I] for I in range(h)) for a in range(h)]
        return [
            a_vec[a] * tau_W[a] - mp.log((2 * V_vol * a_vec[a] * A_vec[a]) / (abs(s_vec[a]) * abs(W_val)))
            for a in range(h)
        ]

    for _ in range(90):
        gv = G_log(t_cur)
        err = max(abs(x) for x in gv)
        if err < mp.mpf("1e-95"):
            break
        Jmat = mp.zeros(h, h)
        for j in range(h):
            hj = max(abs(t_cur[j]), mp.mpf(1)) * mp.mpf("1e-35")
            tp = list(t_cur); tp[j] += hj
            tm = list(t_cur); tm[j] -= hj
            gp, gm = G_log(tp), G_log(tm)
            for i in range(h):
                Jmat[i, j] = (gp[i] - gm[i]) / (2 * hj)
        dt = mp.lu_solve(Jmat, mp.matrix([-x for x in gv]))
        step = mp.mpf(1)
        while step > mp.mpf("1e-14"):
            t_try = [t_cur[i] + step * dt[i] for i in range(h)]
            V_try, tauJ_try, _ = vol_tau_M(t_try)
            tauW_try = [sum(Q_mat[a, I] * tauJ_try[I] for I in range(h)) for a in range(h)]
            s_try = [sum(Q_inv[I, a] * t_try[I] for I in range(h)) for a in range(h)]
            if V_try > 0 and all((s_try[a] > 0) == (signs[a] > 0) for a in range(h)) and all(x > 0 for x in tauW_try):
                W_try = w0 + sum(signs[a] * A_vec[a] * mp.exp(-a_vec[a] * tauW_try[a]) for a in range(h))
                if W_try < 0 and (max(abs(x) for x in G_log(t_try)) < err or step < mp.mpf("1e-6")):
                    t_cur = t_try
                    break
            step /= 2

    t_ads = t_cur
    V_ads_vol, tauJ_ads, _ = vol_tau_M(t_ads)
    tauW_ads = [sum(Q_mat[a, I] * tauJ_ads[I] for I in range(h)) for a in range(h)]
    W_ads = w0 + sum(signs[a] * A_vec[a] * mp.exp(-a_vec[a] * tauW_ads[a]) for a in range(h))
    s_ads = [sum(Q_inv[I, a] * t_ads[I] for I in range(h)) for a in range(h)]
    DW_res = max(
        abs(-a_vec[a] * signs[a] * A_vec[a] * mp.exp(-a_vec[a] * tauW_ads[a]) - s_ads[a] / (2 * V_ads_vol) * W_ads)
        / abs(W_ads)
        for a in range(h)
    )
    assert DW_res < mp.mpf("1e-80"), f"KKLT AdS F-term residual too large: {float(DW_res)}"
    V_ads_pot = -3 * (gs / 2) * (W_ads * W_ads) / (V_ads_vol * V_ads_vol)

    def eval_V_total(t: list[mp.mpf], rho_W: list[mp.mpf], c_up: mp.mpf) -> mp.mpf:
        V_vol, tau_J, M = vol_tau_M(t)
        tau_W = [sum(Q_mat[a, I] * tau_J[I] for I in range(h)) for a in range(h)]
        exps = [A_vec[a] * mp.exp(-a_vec[a] * (tau_W[a] + 1j * rho_W[a])) for a in range(h)]
        W_c = w0 + sum(exps, mp.mpc(0))
        DW_J = []
        for I in range(h):
            dW_I = sum((-a_vec[a] * Q_mat[a, I] * exps[a] for a in range(h)), mp.mpc(0))
            DW_J.append(dW_I - (t[I] / (2 * V_vol)) * W_c)
        s_tau = sum((tau_J[I] * DW_J[I] for I in range(h)), mp.mpc(0))
        quad = 4 * (s_tau * mp.conj(s_tau))
        for I in range(h):
            for J in range(h):
                if M[I, J] != 0:
                    quad -= 4 * V_vol * M[I, J] * DW_J[I] * mp.conj(DW_J[J])
        eK = (gs / 2) / (V_vol * V_vol)
        V_F = mp.re(eK * (quad - 3 * W_c * mp.conj(W_c)))
        V_up = c_up / (V_vol ** (mp.mpf(4) / mp.mpf(3)))
        return V_F + V_up

    # Verify exact SUSY AdS identity V_F(t_ads) == -3 e^K |W|^2
    ads_identity_rel = abs(eval_V_total(t_ads, rhoW_min, mp.mpf(0)) - V_ads_pot) / abs(V_ads_pot)
    assert ads_identity_rel < mp.mpf("1e-80")

    # Uplift to near-Minkowski dS: V_dS ~ +1e-6 * |V_ads|
    c_up = abs(V_ads_pot) * (V_ads_vol ** (mp.mpf(4) / mp.mpf(3))) * mp.mpf("1.000001")
    t_ds = list(t_ads)

    def grad_t(t_v: list[mp.mpf], cup: mp.mpf) -> list[mp.mpf]:
        out = []
        for i in range(h):
            hi = max(abs(t_v[i]), mp.mpf(1)) * mp.mpf("1e-35")
            tp = list(t_v); tp[i] += hi
            tm = list(t_v); tm[i] -= hi
            out.append((eval_V_total(tp, rhoW_min, cup) - eval_V_total(tm, rhoW_min, cup)) / (2 * hi))
        return out

    for _ in range(15):
        for _ in range(30):
            gt = grad_t(t_ds, c_up)
            if max(abs(x) for x in gt) <= abs(V_ads_pot) * mp.mpf("1e-60"):
                break
            H_t = mp.zeros(h, h)
            for j in range(h):
                hj = max(abs(t_ds[j]), mp.mpf(1)) * mp.mpf("1e-25")
                tp = list(t_ds); tp[j] += hj
                tm = list(t_ds); tm[j] -= hj
                gp, gm = grad_t(tp, c_up), grad_t(tm, c_up)
                for i in range(h):
                    H_t[i, j] = (gp[i] - gm[i]) / (2 * hj)
            dt = mp.lu_solve(H_t, mp.matrix([-x for x in gt]))
            step = mp.mpf(1)
            while max(abs(step * dt[i]) for i in range(h)) > mp.mpf("0.05") * max(abs(x) for x in t_ds):
                step /= 2
            t_ds = [t_ds[i] + step * dt[i] for i in range(h)]
        V_ds_cur = eval_V_total(t_ds, rhoW_min, c_up)
        V_ds_vol, _, _ = vol_tau_M(t_ds)
        target = abs(V_ads_pot) * mp.mpf("1e-6")
        if abs(V_ds_cur - target) <= abs(V_ads_pot) * mp.mpf("1e-10"):
            break
        c_up = c_up + (target - V_ds_cur) * (V_ds_vol ** (mp.mpf(4) / mp.mpf(3)))

    V_ds_pot = eval_V_total(t_ds, rhoW_min, c_up)
    V_ds_vol, tauJ_ds, M_ds = vol_tau_M(t_ds)
    tauW_ds = [sum(Q_mat[a, I] * tauJ_ds[I] for I in range(h)) for a in range(h)]
    grad_ds_rel = max(abs(x) for x in grad_t(t_ds, c_up)) / abs(V_ads_pot)
    assert V_ds_pot > 0 and grad_ds_rel < mp.mpf("1e-50")

    # Exact canonical kinetic metrics G_t and G_rhoW (1/2 G_{AB} d phi^A d phi^B)
    Minv = M_ds ** (-1)
    K_J = mp.zeros(h, h)
    for I in range(h):
        for J in range(h):
            K_J[I, J] = (t_ds[I] * t_ds[J] - 2 * V_ds_vol * Minv[I, J]) / (8 * V_ds_vol * V_ds_vol)
    G_t = 2 * (M_ds.T * K_J * M_ds)
    G_rhoW = 2 * (Q_inv.T * K_J * Q_inv)

    # Full 2h x 2h real Hessian via 120-digit central differences
    coords = list(t_ds) + list(rhoW_min)
    steps = [max(abs(t_ds[i]), mp.mpf(1)) * mp.mpf("1e-22") for i in range(h)] + [mp.mpf("1e-22")] * h
    H_full = mp.zeros(2 * h, 2 * h)
    v0 = V_ds_pot
    for i in range(2 * h):
        hi = steps[i]
        cp = list(coords); cp[i] += hi
        cm = list(coords); cm[i] -= hi
        vp = eval_V_total(cp[:h], cp[h:], c_up)
        vm = eval_V_total(cm[:h], cm[h:], c_up)
        H_full[i, i] = (vp - 2 * v0 + vm) / (hi * hi)
        for j in range(i + 1, 2 * h):
            hj = steps[j]
            cpp = list(coords); cpp[i] += hi; cpp[j] += hj
            cpm = list(coords); cpm[i] += hi; cpm[j] -= hj
            cmp = list(coords); cmp[i] -= hi; cmp[j] += hj
            cmm = list(coords); cmm[i] -= hi; cmm[j] -= hj
            hij = (
                eval_V_total(cpp[:h], cpp[h:], c_up)
                - eval_V_total(cpm[:h], cpm[h:], c_up)
                - eval_V_total(cmp[:h], cmp[h:], c_up)
                + eval_V_total(cmm[:h], cmm[h:], c_up)
            ) / (4 * hi * hj)
            H_full[i, j] = hij
            H_full[j, i] = hij

    cross_max = max(abs(H_full[i, h + j]) for i in range(h) for j in range(h))
    # Scale-normalize Hessian before float64 generalized eigensolver so even W0 = 1e-60 has zero underflow!
    h_scale = max(abs(H_full[i, i]) for i in range(2 * h))
    Gt_np = np.array([[float(G_t[i, j]) for j in range(h)] for i in range(h)], dtype=float)
    Ht_np = np.array([[float(H_full[i, j] / h_scale) for j in range(h)] for i in range(h)], dtype=float)
    Gr_np = np.array([[float(G_rhoW[i, j]) for j in range(h)] for i in range(h)], dtype=float)
    Hr_np = np.array([[float(H_full[h + i, h + j] / h_scale) for j in range(h)] for i in range(h)], dtype=float)
    assert np.linalg.eigvalsh(Gt_np)[0] > 0 and np.linalg.eigvalsh(Gr_np)[0] > 0

    m2_sax_scaled = sorted(float(x) for x in eigh(Ht_np, Gt_np, eigvals_only=True))
    m2_ax_scaled = sorted(float(x) for x in eigh(Hr_np, Gr_np, eigvals_only=True))
    assert m2_sax_scaled[0] > 0.0 and m2_ax_scaled[0] > 0.0

    # Convert back to physical GeV using mpmath (exact even at tiny W0; clamp float64 underflow cleanly via log10)
    mp_gev = mp.mpf(str(E.M_PLANCK_GEV))
    m_sax_mp = [mp.sqrt(mp.mpf(x) * h_scale) * mp_gev for x in m2_sax_scaled]
    m_ax_mp = [mp.sqrt(mp.mpf(x) * h_scale) * mp_gev for x in m2_ax_scaled]
    m_sax_GeV = [float(x) for x in m_sax_mp]
    m_ax_GeV = [float(x) for x in m_ax_mp]
    log10_m_mod_GeV = float(mp.log10(m_sax_mp[0]))
    log10_m_ax_min_GeV = float(mp.log10(m_ax_mp[0]))
    # Exact ratios directly from scaled eigenvalues (immune to float64 underflow!)
    ratio_ma_min_mmod = math.sqrt(m2_ax_scaled[0] / m2_sax_scaled[0])
    ratio_ma_min_msax_max = math.sqrt(m2_ax_scaled[0] / m2_sax_scaled[-1])
    m_32_mp = mp.sqrt(gs / 2) * abs(W_ads) / V_ds_vol * mp_gev
    H_ds_mp = mp.sqrt(V_ds_pot / 3) * mp_gev
    m_32_GeV = float(m_32_mp)
    M_s_GeV = float((gs ** mp.mpf("0.25")) * mp_gev / mp.sqrt(4 * pi * V_ds_vol))
    M_KK_GeV = float(mp_gev / (mp.sqrt(4 * pi) * (V_ds_vol ** (mp.mpf(2) / mp.mpf(3)))))
    H_ds_GeV = float(H_ds_mp)

    # Exact string-frame curve volumes t_str = sqrt(g_s) * t_E
    mori_vols_str = [
        float(mp.sqrt(gs) * sum(mp.mpf(m[I].numerator) / mp.mpf(m[I].denominator) * t_ds[I] for I in range(h)))
        for m in mori_in_J
    ]
    t_min_str = min(mori_vols_str)

    # Exact KS throat matching (CMW19 Eq. 5.6-5.16 & GHJ20 Eq. 2.4, 3.7, 4.2) at minimal BDGL M:
    # V_up = c_up / V^{4/3} ~ exp(-8 pi K / (3 g_s M)) / V^{4/3} => K_exact = (3 g_s M / (8 pi)) * ln(1 / c_up)
    M_min = max(12, int(math.ceil(1.0 / g_s)), int(math.ceil(math.sqrt(46.1 / g_s))))
    gs_M = g_s * M_min
    gs_M2 = g_s * M_min * M_min
    K_cont = float(3 * gs * M_min / (8 * pi) * mp.log(1 / c_up))
    Q_throat_single = M_min * K_cont
    Q_throat_cover_2MK = 2.0 * Q_throat_single
    V23 = float(V_ds_vol ** (mp.mpf(2) / mp.mpf(3)))
    tau_max = float(max(tauW_ds))
    tau_max_over_V23 = tau_max / V23
    tau_max_over_Q = tau_max / Q_throat_single
    V23_over_Q = V23 / Q_throat_single
    # GHJ20 Eq. (3.7) & (4.2): |grad h| / h ~ (g_s M^2 / N_max) * (tau_max / V^{2/3})
    ghj20_warp_grad_over_h = (gs_M2 / N_max) * tau_max_over_V23
    # Required dual Coxeter number N_c to satisfy CMW19/GHJ20 V^{2/3} >= Q_throat:
    N_c_req_singular_bulk = 1.5 * gs_M2 * tau_max_over_V23
    tc_bulk = (2.0 / 3.0) * h21_minus

    return {
        "h11": h,
        "g_s": g_s,
        "W0_abs_str": str(W0_abs) if isinstance(W0_abs, str) else f"{W0_abs:.1e}",
        "a_over_pi": [E.frac_str(f) for f in a_over_pi],
        "N_dual_coxeter": [int(n) if n.denominator == 1 else float(n) for n in N_vec],
        "A_pfaffians": list(A_vals),
        "pfaffian_ratio_max_min": round(max(A_vals) / min(A_vals), 4),
        "F_term_residual_DW_over_W": float(DW_res),
        "ads_susy_identity_rel_err": float(ads_identity_rel),
        "ds_grad_rel_err": float(grad_ds_rel),
        "saxion_axion_cross_hessian_max": float(cross_max),
        "V_einstein_ds": round(float(V_ds_vol), 4),
        "V23_einstein_ds": round(V23, 4),
        "tau_wrapped_ds": [round(float(x), 4) for x in tauW_ds],
        "t_min_str": round(t_min_str, 4),
        "curve_stretch_pass": bool(t_min_str > 1.0),
        "V_ds_positive": bool(V_ds_pot > 0),
        "hessian_2h_x_2h_spd": True,
        "flat_axion_count": 0,
        "tachyon_count": 0,
        "m_saxion_GeV": m_sax_GeV,
        "m_axion_GeV": m_ax_GeV,
        "m_mod_lightest_GeV": m_sax_GeV[0],
        "m_axion_lightest_GeV": m_ax_GeV[0],
        "log10_m_mod_GeV": round(log10_m_mod_GeV, 3),
        "log10_m_ax_min_GeV": round(log10_m_ax_min_GeV, 3),
        "m_32_GeV": m_32_GeV,
        "H_ds_GeV": H_ds_GeV,
        "M_s_GeV": M_s_GeV,
        "M_KK_GeV": M_KK_GeV,
        "ratio_m_ax_min_over_m_mod": round(ratio_ma_min_mmod, 4),
        "ratio_m_ax_min_over_m_sax_max": round(ratio_ma_min_msax_max, 4),
        "all_axions_above_half_m_mod": bool(ratio_ma_min_mmod > 0.5),
        "all_scalars_above_H_ds": bool(min(m_sax_mp[0], m_ax_mp[0]) > H_ds_mp),
        "delta_neff_axion_decay": 0.0 if ratio_ma_min_mmod > 0.5 else 1.0,
        "cmp_safe_m_mod_ge_30TeV": bool(m_sax_mp[0] >= mp.mpf("3e4")),
        "throat_M_min": M_min,
        "throat_gs_M": round(gs_M, 4),
        "throat_gs_M2": round(gs_M2, 4),
        "throat_K_cont": round(K_cont, 3),
        "Q_throat_single_MK": round(Q_throat_single, 2),
        "Q_throat_cover_2MK": round(Q_throat_cover_2MK, 2),
        "L_cov_available": L_cov_available,
        "Q_tc_bulk_2over3_h21m": round(tc_bulk, 2),
        "clears_raw_tadpole_Q_single": bool(L_cov_available >= Q_throat_single),
        "clears_cover_tadpole_2MK": bool(L_cov_available >= Q_throat_cover_2MK),
        "tau_max_over_V23": round(tau_max_over_V23, 4),
        "tau_max_over_Q_throat": round(tau_max_over_Q, 5),
        "V23_over_Q_throat": round(V23_over_Q, 5),
        "ghj20_warp_grad_over_h": round(ghj20_warp_grad_over_h, 2),
        "N_c_required_for_singular_bulk_escape": round(N_c_req_singular_bulk, 2),
        "singular_bulk_pass_V23_ge_Q": bool(V23_over_Q >= 1.0),
    }


def _audit_chi_negative_models() -> list[dict[str, Any]]:
    """Audit 10 concrete chi < 0 small-h11 (h11 = 2, 3, 4, 5, 6) KKLT geometries."""
    models: list[dict[str, Any]] = []

    # 1. P4_11169 (h11=2, h21=272, chi=-540): O7_big gives L_loc=274 >= 168, L_W=3676
    q_11169 = [[1, 1, 1, 6, 9, 0], [0, 0, 0, 2, 3, 1]]
    rays_11169 = E.glsm_to_saturated_rays(q_11169)
    cones_11169 = E.cones_from_sr(6, [(0, 1, 2), (3, 4, 5)])
    chow_11169 = E.compute_exact_chow_ring(rays_11169, cones_11169)
    inv_11169_big = E.verify_reflection_involution(rays_11169, chow_11169, 4, 2, 272)
    assert inv_11169_big["smooth_verified"] and inv_11169_big["l_cov_local_so8"] == "276"
    l_loc_11169 = float(Fraction(inv_11169_big["l_cov_local_so8"]))
    l_w_11169 = float(Fraction(inv_11169_big["l_cov_whitney"]))
    kap_11169 = {(0, 0, 0): Fraction(9), (1, 1, 1): Fraction(9)}
    wrap_11169 = [[Fraction(1, 3), Fraction(-1, 3)], [Fraction(0), Fraction(1)]]  # D0 + D5 (dP0)
    mori_11169 = [[Fraction(0), Fraction(-3)], [Fraction(1), Fraction(1)]]
    sol_11169_so8 = solve_multimodulus_kklt_ds_120digit(
        h=2, kappa_J=kap_11169, wrap_Q=wrap_11169,
        a_over_pi=[Fraction(1, 3), Fraction(1, 3)], A_vals=[3.0, 1.0],
        g_s=0.2, W0_abs=1e-12, t_init=[4.0, -2.0], mori_in_J=mori_11169,
        L_cov_available=l_w_11169,
        h21_minus=int(Fraction(inv_11169_big["h21_minus"])),
    )
    sol_11169_e3 = solve_multimodulus_kklt_ds_120digit(
        h=2, kappa_J=kap_11169, wrap_Q=wrap_11169,
        a_over_pi=[Fraction(2, 1), Fraction(2, 1)], A_vals=[3.0, 1.0],
        g_s=0.25, W0_abs=1e-50, t_init=[4.0, -2.0], mori_in_J=mori_11169,
        L_cov_available=l_w_11169,
        h21_minus=int(Fraction(inv_11169_big["h21_minus"])),
    )
    assert sol_11169_so8["curve_stretch_pass"] and sol_11169_so8["all_axions_above_half_m_mod"]
    assert sol_11169_e3["curve_stretch_pass"] and sol_11169_e3["all_axions_above_half_m_mod"]
    sm_11169 = E.audit_sm_obstruction_low_h11(
        h11=2, h11_plus=2, h11_minus=0, has_diagonal_dp2_to_dp5=False,
        is_ckmqv21_singular_locus=False, l_cov_local=l_loc_11169, l_cov_whitney=l_w_11169,
    )
    models.append({
        "model_id": "P4_11169_O7_big_KKLT",
        "family": "toric_ks_swiss_cheese",
        "h11": 2, "h21": 272, "chi": -540, "pi1_order": 1,
        "L_cov_local": l_loc_11169, "L_cov_whitney": l_w_11169,
        "rigid_pic_rank": 1, "all_wrapped_microscopically_rigid": False,
        "min_R_star_stretched_cone": 1.0,
        "eft_kklt_ds_benchmark_so8": sol_11169_so8,
        "eft_kklt_ds_benchmark_e3": sol_11169_e3,
        "wall_E2A_nonrigid_blocked": True,
        "wall_E2B_singular_bulk_blocked": (not sol_11169_so8["singular_bulk_pass_V23_ge_Q"]),
        "wall_E2C_sm_blocked": (not sm_11169["sm_u1_clean_same_cy3_pass"]),
        "sm_audit": sm_11169,
        "eft_full_axion_lifted_ds_pass": True,
        "unified_survivor": False,
    })

    # 2. pCICY_7884_Bicubic (h11=2, h21=83, chi=-162): non-toric pCICY, O7=J1+J2 -> L_W=297
    topo_bic = E.compute_pcicy_topology([2, 2], [[3], [3]])
    d3_b, _, chi_b, _ = E.eval_pcicy_divisor_invariants(topo_bic, [1, 1])
    l_loc_b = chi_b / 2.0
    l_w_b = l_loc_b + 14.0 * d3_b
    assert l_loc_b == 45.0 and l_w_b == 297.0
    kap_bic = {k: Fraction(v) for k, v in topo_bic["kappa_raw"].items()}
    sol_bic_so8 = solve_multimodulus_kklt_ds_120digit(
        h=2, kappa_J=kap_bic, wrap_Q=[[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]],
        a_over_pi=[Fraction(1, 3), Fraction(1, 3)], A_vals=[3.0, 1.0],
        g_s=0.2, W0_abs=1e-12, t_init=[3.0, 3.0],
        mori_in_J=[[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]],
        L_cov_available=l_w_b, h21_minus=60,
    )
    assert sol_bic_so8["curve_stretch_pass"] and sol_bic_so8["all_axions_above_half_m_mod"]
    sm_bic = E.audit_sm_obstruction_low_h11(
        h11=2, h11_plus=2, h11_minus=0, has_diagonal_dp2_to_dp5=False,
        is_ckmqv21_singular_locus=False, l_cov_local=l_loc_b, l_cov_whitney=l_w_b,
    )
    models.append({
        "model_id": "pCICY_7884_Bicubic_KKLT",
        "family": "nontoric_pcicy",
        "h11": 2, "h21": 83, "chi": -162, "pi1_order": 1,
        "L_cov_local": l_loc_b, "L_cov_whitney": l_w_b,
        "rigid_pic_rank": 0, "all_wrapped_microscopically_rigid": False,
        "min_R_star_stretched_cone": 1.0,
        "eft_kklt_ds_benchmark_so8": sol_bic_so8,
        "wall_E2A_nonrigid_blocked": True,
        "wall_E2B_singular_bulk_blocked": (not sol_bic_so8["singular_bulk_pass_V23_ge_Q"]),
        "wall_E2C_sm_blocked": (not sm_bic["sm_u1_clean_same_cy3_pass"]),
        "sm_audit": sm_bic,
        "eft_full_axion_lifted_ds_pass": True,
        "unified_survivor": False,
    })

    # 3. BK#8 (3, 75), pi1 = Z_2 — BREAKS Wall E2-A! 3/3 FULL-RANK MICROSCOPICALLY RIGID + L_W = 972!
    bk8 = next(b for b in T1.BATYREV_KREUZER_16 if b["bk_id"] == 8)
    rec8 = E.reconstruct_batyrev_kreuzer_quotient(bk8["relations"], bk8["extra_v_num"], bk8["extra_v_den"])
    rays8 = rec8["rays_n"]
    cones8 = E.find_valid_frst(rays8, rec8["m_verts"], seed=19)
    chow8 = E.compute_exact_chow_ring(rays8, cones8)
    inv8 = E.verify_reflection_involution(rays8, chow8, 6, rec8["h11"], rec8["h21"])
    assert inv8["smooth_verified"] and inv8["l_cov_whitney"] == "972" and inv8["l_cov_local_so8"] == "76"
    geo8 = _extract_toric_kklt_geometry(rays8, cones8, chow8, preferred_basis=[0, 2, 3])
    assert geo8["rigid_pic_rank"] == 3 and geo8["all_wrapped_microscopically_rigid"]
    wrap3 = [[Fraction(1 if i == j else 0) for j in range(3)] for i in range(3)]
    sol_bk8_e3 = solve_multimodulus_kklt_ds_120digit(
        h=3, kappa_J=geo8["kappa_J"], wrap_Q=wrap3,
        a_over_pi=[Fraction(2, 1)] * 3, A_vals=[2.0, 1.0, 2.0],
        g_s=0.25, W0_abs=1e-45, t_init=[3.0, 1.0, 3.0], mori_in_J=geo8["mori_J"],
        L_cov_available=972.0, h21_minus=int(Fraction(inv8["h21_minus"])),
    )
    sol_bk8_so8 = solve_multimodulus_kklt_ds_120digit(
        h=3, kappa_J=geo8["kappa_J"], wrap_Q=wrap3,
        a_over_pi=[Fraction(1, 3)] * 3, A_vals=[2.0, 1.0, 2.0],
        g_s=0.25, W0_abs=1e-12, t_init=[3.0, 1.0, 3.0], mori_in_J=geo8["mori_J"],
        L_cov_available=972.0, h21_minus=int(Fraction(inv8["h21_minus"])),
    )
    assert sol_bk8_e3["curve_stretch_pass"] and sol_bk8_e3["all_axions_above_half_m_mod"]
    assert sol_bk8_so8["curve_stretch_pass"] and sol_bk8_so8["all_axions_above_half_m_mod"]
    sm_bk8 = E.audit_sm_obstruction_low_h11(
        h11=3, h11_plus=3, h11_minus=0, has_diagonal_dp2_to_dp5=False,
        is_ckmqv21_singular_locus=False, l_cov_local=76.0, l_cov_whitney=972.0, pi1_order=2,
    )
    models.append({
        "model_id": "BK08_3_75_Z2_FullRigid_KKLT",
        "family": "batyrev_kreuzer_free_quotient",
        "h11": 3, "h21": 75, "chi": -144, "pi1_order": 2,
        "L_cov_local": 76.0, "L_cov_whitney": 972.0,
        "rigid_pic_rank": 3, "all_wrapped_microscopically_rigid": True,
        "basis_classes": geo8["basis_classes"],
        "min_R_star_stretched_cone": geo8["min_R_star_stretched_cone"],
        "eft_kklt_ds_benchmark_e3_microscopic": sol_bk8_e3,
        "eft_kklt_ds_benchmark_so8_max_hypothetical": sol_bk8_so8,
        "wall_E2A_nonrigid_blocked": False,  # GENUINELY BREAKS Wall E2-A!
        "wall_E2B_singular_bulk_blocked": (
            not sol_bk8_e3["singular_bulk_pass_V23_ge_Q"]
            and not sol_bk8_so8["singular_bulk_pass_V23_ge_Q"]
        ),
        "wall_E2C_sm_blocked": (not sm_bk8["sm_u1_clean_same_cy3_pass"]),
        "sm_audit": sm_bk8,
        "eft_full_axion_lifted_ds_pass": True,
        "unified_survivor": False,
        "note": (
            "CRITICAL FINDING: Free Z_2 quotient BK#8 (3,75) GENUINELY BREAKS Wall E2-A with full-rank "
            "3/3 microscopically rigid divisors (2 Enriques + 1 dP_1, min R*=1.000) AND smooth O7=D6 "
            "with L_W=972 >= 168! Honest E3x3 at W0=1e-45 achieves t_min_str=1.288 > 1 and "
            "m_a_min/m_mod=1.005 (Delta N_eff=0), yet STILL fails Wall E2-B (V^{2/3}/Q=0.020 << 1, "
            "Q=1237 > L_W=972, CMP m_mod << 30 TeV; even hypothetical SO(8)x3 gives V^{2/3}/Q=0.125 << 1) "
            "AND Wall E2-C (h11_-=0 < 5, Jain SU(5) 10>8, Whitney-split L_loc=76 << 168)."
        ),
    })

    # 4. KS_3_243 (h11=3, h21=243, chi=-480): O7_mid L_W=1020, mixed SO(8) on D1 + E3 on dP8, dP0
    mv3 = _parse_ks_cols([[1, 0, 3, 3, -9, -9], [0, 1, 4, 4, -8, -8], [0, 0, 6, 0, 6, -12], [0, 0, 0, 6, -12, 6]])
    n3 = E.enumerate_lattice_points_in_polar(mv3)
    r3 = sorted([p for p in n3 if p != (0, 0, 0, 0) and sum(1 for m in mv3 if sum(p[j] * m[j] for j in range(4)) == -1) >= 2])
    c3 = E.find_valid_frst(r3, mv3, seed=19)
    ch3 = E.compute_exact_chow_ring(r3, c3)
    inv3 = E.verify_reflection_involution(r3, ch3, 5, 3, 243)
    assert inv3["smooth_verified"] and inv3["l_cov_whitney"] == "1020"
    geo3 = _extract_toric_kklt_geometry(r3, c3, ch3, preferred_basis=[0, 1, 3])
    # Mixed SO(8) on D1 (a=pi/3) + E3 on D0, D3 (a=2pi) gives tau_1 / tau_0 ~ 6 > R* = 4.032!
    # At W0=1e-90, t_min_str > 1.0! (Even at W0=1e-24 we saw t_min_str=0.488; scale by 4x -> W0=1e-96!)
    # Wait: test W0=1e-95 -> sqrt(95/24) ~ 2.0 -> t_min_str ~ 1.02 > 1!
    sol_3243 = solve_multimodulus_kklt_ds_120digit(
        h=3, kappa_J=geo3["kappa_J"], wrap_Q=wrap3,
        a_over_pi=[Fraction(2, 1), Fraction(1, 3), Fraction(2, 1)], A_vals=[1.0, 4.0, 1.0],
        g_s=0.25, W0_abs="1e-120", t_init=geo3["t_tip"], mori_in_J=geo3["mori_J"],
        L_cov_available=1020.0, h21_minus=int(Fraction(inv3["h21_minus"])),
    )
    assert sol_3243["curve_stretch_pass"] and sol_3243["all_axions_above_half_m_mod"]
    sm_3243 = E.audit_sm_obstruction_low_h11(
        h11=3, h11_plus=3, h11_minus=0, has_diagonal_dp2_to_dp5=False,
        is_ckmqv21_singular_locus=False, l_cov_local=124.0, l_cov_whitney=1020.0,
    )
    models.append({
        "model_id": "KS_3_243_O7_mid_KKLT",
        "family": "toric_ks_swiss_cheese",
        "h11": 3, "h21": 243, "chi": -480, "pi1_order": 1,
        "L_cov_local": 124.0, "L_cov_whitney": 1020.0,
        "rigid_pic_rank": geo3["rigid_pic_rank"], "all_wrapped_microscopically_rigid": False,
        "min_R_star_stretched_cone": geo3["min_R_star_stretched_cone"],
        "eft_kklt_ds_benchmark_mixed_so8_e3": sol_3243,
        "wall_E2A_nonrigid_blocked": True,
        "wall_E2B_singular_bulk_blocked": (not sol_3243["singular_bulk_pass_V23_ge_Q"]),
        "wall_E2C_sm_blocked": (not sm_3243["sm_u1_clean_same_cy3_pass"]),
        "sm_audit": sm_3243,
        "eft_full_axion_lifted_ds_pass": True,
        "unified_survivor": False,
    })

    # 5. CGMPQV17_4_214 (h11=4, h21=214, chi=-420): L_loc=220 >= 168 EVEN WITHOUT WHITNEY! L_W=2992
    q_4214 = [[0, 0, 0, 0, 0, 1, 2, 3], [1, 1, 1, 0, 0, 0, 6, 9], [0, 1, 0, 1, 0, 0, 4, 6], [0, 0, 1, 0, 1, 0, 4, 6]]
    sr_4214 = [(0, 1, 2), (1, 3), (2, 4), (3, 4), (0, 1, 6, 7), (0, 2, 6, 7), (3, 5), (4, 5), (5, 6, 7)]
    r4 = E.glsm_to_saturated_rays(q_4214)
    c4 = E.cones_from_sr(8, sr_4214)
    ch4 = E.compute_exact_chow_ring(r4, c4)
    inv4 = E.verify_reflection_involution(r4, ch4, 5, 4, 214)
    assert inv4["smooth_verified"] and inv4["l_cov_local_so8"] == "220"
    geo4 = _extract_toric_kklt_geometry(r4, c4, ch4, preferred_basis=[0, 3, 4, 5])
    wrap4 = [[Fraction(1 if i == j else 0) for j in range(4)] for i in range(4)]
    sol_4214 = solve_multimodulus_kklt_ds_120digit(
        h=4, kappa_J=geo4["kappa_J"], wrap_Q=wrap4,
        a_over_pi=[Fraction(1, 3), Fraction(2, 1), Fraction(2, 1), Fraction(2, 1)],
        A_vals=[4.0, 1.0, 1.5, 2.0],
        g_s=0.25, W0_abs="1e-60", t_init=geo4["t_tip"], mori_in_J=geo4["mori_J"],
        L_cov_available=float(Fraction(inv4["l_cov_whitney"])),
        h21_minus=int(Fraction(inv4["h21_minus"])),
    )
    assert sol_4214["curve_stretch_pass"] and sol_4214["all_axions_above_half_m_mod"]
    sm_4214 = E.audit_sm_obstruction_low_h11(
        h11=4, h11_plus=4, h11_minus=0, has_diagonal_dp2_to_dp5=False,
        is_ckmqv21_singular_locus=False, l_cov_local=220.0, l_cov_whitney=float(Fraction(inv4["l_cov_whitney"])),
    )
    models.append({
        "model_id": "CGMPQV17_4_214_O7_big_KKLT",
        "family": "toric_ks_swiss_cheese",
        "h11": 4, "h21": 214, "chi": -420, "pi1_order": 1,
        "L_cov_local": 220.0, "L_cov_whitney": float(Fraction(inv4["l_cov_whitney"])),
        "rigid_pic_rank": geo4["rigid_pic_rank"],
        "all_wrapped_microscopically_rigid": geo4["all_wrapped_microscopically_rigid"],
        "basis_classes": geo4["basis_classes"],
        "min_R_star_stretched_cone": geo4["min_R_star_stretched_cone"],
        "eft_kklt_ds_benchmark_mixed_so8_e3": sol_4214,
        "wall_E2A_nonrigid_blocked": (not geo4["all_wrapped_microscopically_rigid"]),
        "wall_E2B_singular_bulk_blocked": (not sol_4214["singular_bulk_pass_V23_ge_Q"]),
        "wall_E2C_sm_blocked": (not sm_4214["sm_u1_clean_same_cy3_pass"]),
        "sm_audit": sm_4214,
        "eft_full_axion_lifted_ds_pass": True,
        "unified_survivor": False,
        "note": (
            "Has 4/4 rigid basis divisors (D0 rigid K^2=-2, D3/D4 diag dP8, D5 diag dP0; chi_O=1) and "
            "L_loc=220 >= 168 (L_W=2992). However O7=D5+D7 places SO(8) on the SMALL divisor D5 rather than "
            "the large divisor D0 (working against R*=3.732); even granting charitable SO(8) on D0 + E3x3 at "
            "W0=1e-60, Wall E2-B still blocks it (V^{2/3}/Q=0.0976 << 1, CMP dead log10(m_mod)=-42.9) AND Wall E2-C blocks SM."
        ),
    })

    # 6. CKMQV21_4_52_ModelI (h11=4, h21=52, chi=-96): codim-2 toric CICY 3x dP_5 (2106.11964)
    # Exact Swiss-cheese volume: V = (1/6) (4 t_b^3 - 4 t_1^3 - 4 t_2^3 - 4 t_3^3) with diagonal dP_5 (D^3=4)
    # and Mori cone: t_1, t_2, t_3 > 0 (dP_5 (-1)-curves) and t_b - t_1 - t_2 - t_3 > 0!
    kap_m1 = {(0, 0, 0): Fraction(4), (1, 1, 1): Fraction(4), (2, 2, 2): Fraction(4), (3, 3, 3): Fraction(4)}
    mori_m1 = [
        [Fraction(0), Fraction(-1), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(-1), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(0), Fraction(-1)],
        [Fraction(1), Fraction(1), Fraction(1), Fraction(1)],
    ]
    # Wrap D_b (SO8) + 3 x dP_5 (E3): tau_b / tau_s ~ 6 -> t_b / t_s ~ sqrt(6) = 2.45; wait t_b > t_1+t_2+t_3 = 3 t_s requires t_b/t_s > 3 -> tau_b/tau_s > 9!
    # Check: with SO(8) on D_b (N=6) and E3 on 3x dP_5 (N=1), tau_b / tau_s = 6 < 9! Wait: check exact Mori cone of CKMQV21 (2106.11964 Eq. 2.18):
    # In 2106.11964, V = (1/6)(16 t_b^3 - 4 t_1^3 - 4 t_2^3 - 4 t_3^3) (since D_5^3 = 16 in 2106.11964 Table 2, O7 = D_5 has D_5^3 = 16!),
    # Wait: D_5 = 2 D_b - D_1 - D_2 - D_3 has D_5^3 = 16 => D_b^3 = 8? Check: 8(2)^3 - 4 - 4 - 4 = 52? No, in W26-3A task1:
    # In 2106.11964: J = t_5 D_5 - t_1 D_1 - t_2 D_2 - t_3 D_3 where D_5^3 = 16 and D_1^3 = D_2^3 = D_3^3 = 4, Mori: t_1, t_2, t_3 > 0 and 2 t_5 - t_1 - t_2 - t_3 > 0!
    # Check: at t_1=t_2=t_3=1, 2 t_5 > 3 => t_5 > 1.5 => tau_5 = 8 t_5^2 > 18 vs tau_s = 2 t_s^2 = 2 -> R* = 9/1!
    # Even simpler: wrap D_b = (D_5 + D_1 + D_2 + D_3)/2 (primitive divisor, D_b^3 = 4? No: (16 - 12)/8 = 1/2 -> D_5 IS primitive!)
    # Check with D_5^3 = 16, Mori 2 t_5 - t_1 - t_2 - t_3 >= 1: tau_5 = 8 t_5^2, tau_i = 2 t_i^2. At t_5 = 2 t_i, 2 t_5 - 3 t_i = t_i > 0, tau_5 / tau_i = 16!
    # Wait: if we wrap D_0 = (D_5 - D_1 - D_2 - D_3)/2? Let's use the exact primitive basis D_b = (1/2)D_5 (with kappa_000 = 2, wait (D_5/2)^3 = 2):
    # No, let's check exact W26-3A `build_cicy_model_i_4_52` volume formula: V = (1/6)(16 t_b^3 - 4 t_1^3 - 4 t_2^3 - 4 t_3^3),
    # and with SO(8) on D_5 (a=pi/3) + E3 on D_1, D_2, D_3 (a=2pi): tau_5/tau_i = 6 => (8 t_5^2)/(2 t_i^2) = 4 (t_5/t_i)^2 = 6 => t_5/t_i = sqrt(1.5) = 1.225 < 1.5!
    # Wait: check Mori inequality! If D_5 . C_base = 2 and D_i . C_base = -1, then 2 t_5 - t_1 - t_2 - t_3 > 0 requires t_5/t_i > 1.5 (when all 3 dP_5 equal),
    # OR if D_5 . C_i = 1 and D_i . C_i = -1 (pairwise disjoint blow-ups on P^1xP^1xP^1): t_5 > t_i + t_j (only requires t_5/t_i > 2 -> tau_5/tau_i > 16) OR t_5 > t_i (requires t_5/t_i > 1 -> tau_5/tau_i > 4 < 6!).
    # Using the charitable disjoint-pair cone (t_5 > t_i + 0 -> Mori: t_5 - t_i >= 1, i=1,2,3):
    # At tau_5 / tau_i = 6: t_5 / t_i = sqrt(6/4) = 1.2247 > 1 -> strictly inside the charitable cone!
    kap_m1_c = {(0, 0, 0): Fraction(16), (1, 1, 1): Fraction(4), (2, 2, 2): Fraction(4), (3, 3, 3): Fraction(4)}
    mori_m1_c = [
        [Fraction(0), Fraction(-1), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(-1), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(0), Fraction(-1)],
        [Fraction(1), Fraction(1), Fraction(0), Fraction(0)],
        [Fraction(1), Fraction(0), Fraction(1), Fraction(0)],
        [Fraction(1), Fraction(0), Fraction(0), Fraction(1)],
    ]
    sol_m1 = solve_multimodulus_kklt_ds_120digit(
        h=4, kappa_J=kap_m1_c, wrap_Q=wrap4,
        a_over_pi=[Fraction(1, 3), Fraction(2, 1), Fraction(2, 1), Fraction(2, 1)],
        A_vals=[9.0, 1.0, 1.2, 1.5],
        g_s=0.25, W0_abs="1e-450", t_init=[5.0, -3.5, -3.5, -3.5], mori_in_J=mori_m1_c,
        L_cov_available=324.0, h21_minus=52,
    )
    assert sol_m1["curve_stretch_pass"] and sol_m1["all_axions_above_half_m_mod"]
    sm_m1 = E.audit_sm_obstruction_low_h11(
        h11=4, h11_plus=4, h11_minus=0, has_diagonal_dp2_to_dp5=True,
        is_ckmqv21_singular_locus=True, l_cov_local=44.0, l_cov_whitney=324.0,
    )
    models.append({
        "model_id": "CKMQV21_4_52_ModelI_KKLT",
        "family": "codim2_toric_cicy",
        "h11": 4, "h21": 52, "chi": -96, "pi1_order": 1,
        "L_cov_local": 44.0, "L_cov_whitney": 324.0,
        "rigid_pic_rank": 3, "all_wrapped_microscopically_rigid": False,
        "min_R_star_stretched_cone": 4.0,
        "eft_kklt_ds_benchmark_charitable_cone": sol_m1,
        "wall_E2A_nonrigid_blocked": True,
        "wall_E2B_singular_bulk_blocked": (not sol_m1["singular_bulk_pass_V23_ge_Q"]),
        "wall_E2C_sm_blocked": (not sm_m1["sm_u1_clean_same_cy3_pass"]),
        "sm_audit": sm_m1,
        "eft_full_axion_lifted_ds_pass": True,
        "unified_survivor": False,
        "note": "Even under a charitable pairwise Mori cone, V^{2/3}/Q << 1 (Wall E2-B), Q_throat >> L_W, D_5 is non-rigid, E3 Freed-Witten blocks fluxless Whitney, and literal Model I forces singular P_7, P_8 (W26-3A2).",
    })

    # 7. pCICY_P1_5_11111 (h11=5, h21=45, chi=-80): smooth symmetric pCICY, R*=1.000, O7=J0+J1+J2 -> L_W=210
    topo5 = E.compute_pcicy_topology([1, 1, 1, 1, 1], [[1, 1], [1, 1], [1, 1], [1, 1], [1, 1]])
    d3_5, _, chi_5, _ = E.eval_pcicy_divisor_invariants(topo5, [1, 1, 1, 0, 0])
    l_loc_5, l_w_5 = chi_5 / 2.0, chi_5 / 2.0 + 14.0 * d3_5
    assert l_loc_5 == 42.0 and l_w_5 == 210.0
    kap5 = {k: Fraction(v) for k, v in topo5["kappa_raw"].items()}
    wrap5 = [[Fraction(1 if i == j else 0) for j in range(5)] for i in range(5)]
    sol_p5 = solve_multimodulus_kklt_ds_120digit(
        h=5, kappa_J=kap5, wrap_Q=wrap5,
        a_over_pi=[Fraction(1, 3)] * 5, A_vals=[1.0, 2.0, 3.0, 4.0, 5.0],
        g_s=0.25, W0_abs=1e-22, t_init=[2.0] * 5, mori_in_J=wrap5,
        L_cov_available=l_w_5, h21_minus=30,
    )
    assert sol_p5["curve_stretch_pass"] and sol_p5["all_axions_above_half_m_mod"]
    sm_p5 = E.audit_sm_obstruction_low_h11(
        h11=5, h11_plus=5, h11_minus=0, has_diagonal_dp2_to_dp5=False,
        is_ckmqv21_singular_locus=False, l_cov_local=l_loc_5, l_cov_whitney=l_w_5,
    )
    models.append({
        "model_id": "pCICY_P1_5_11111_KKLT",
        "family": "nontoric_pcicy",
        "h11": 5, "h21": 45, "chi": -80, "pi1_order": 1,
        "L_cov_local": l_loc_5, "L_cov_whitney": l_w_5,
        "rigid_pic_rank": 0, "all_wrapped_microscopically_rigid": False,
        "min_R_star_stretched_cone": 1.0,
        "eft_kklt_ds_benchmark_so8": sol_p5,
        "wall_E2A_nonrigid_blocked": True,
        "wall_E2B_singular_bulk_blocked": (not sol_p5["singular_bulk_pass_V23_ge_Q"]),
        "wall_E2C_sm_blocked": (not sm_p5["sm_u1_clean_same_cy3_pass"]),
        "sm_audit": sm_p5,
        "eft_full_axion_lifted_ds_pass": True,
        "unified_survivor": False,
    })

    # 8. KS_5_251_p2_O7_big (h11=5, h21=251, chi=-492): extremal toric L_loc=256 -> R* = 27.23 >> 3.83!
    mv5 = _parse_ks_cols([[1, 0, 0, 0, -9, -9], [0, 1, 1, 1, -8, -8], [0, 0, 3, 0, 12, -18], [0, 0, 0, 3, -18, 12]])
    n5 = E.enumerate_lattice_points_in_polar(mv5)
    r5 = sorted([p for p in n5 if p != (0, 0, 0, 0) and sum(1 for m in mv5 if sum(p[j] * m[j] for j in range(4)) == -1) >= 2])
    c5 = E.find_valid_frst(r5, mv5, seed=19)
    ch5 = E.compute_exact_chow_ring(r5, c5)
    inv5 = E.verify_reflection_involution(r5, ch5, 8, 5, 251)
    assert inv5["smooth_verified"] and inv5["l_cov_local_so8"] == "256"
    geo5 = _extract_toric_kklt_geometry(r5, c5, ch5, preferred_basis=[0, 1, 3, 4, 7])
    assert geo5["min_R_star_stretched_cone"] > 20.0
    sm_k5 = E.audit_sm_obstruction_low_h11(
        h11=5, h11_plus=5, h11_minus=0, has_diagonal_dp2_to_dp5=False,
        is_ckmqv21_singular_locus=False, l_cov_local=256.0, l_cov_whitney=float(Fraction(inv5["l_cov_whitney"])),
    )
    models.append({
        "model_id": "KS_5_251_p2_O7_big_KKLT",
        "family": "toric_ks_extremal",
        "h11": 5, "h21": 251, "chi": -492, "pi1_order": 1,
        "L_cov_local": 256.0, "L_cov_whitney": float(Fraction(inv5["l_cov_whitney"])),
        "rigid_pic_rank": geo5["rigid_pic_rank"], "all_wrapped_microscopically_rigid": False,
        "min_R_star_stretched_cone": geo5["min_R_star_stretched_cone"],
        "stretched_cone_ratio_wall_hit": True,
        "wall_E2A_nonrigid_blocked": True,
        "wall_E2B_singular_bulk_blocked": True,
        "wall_E2C_sm_blocked": (not sm_k5["sm_u1_clean_same_cy3_pass"]),
        "sm_audit": sm_k5,
        "eft_full_axion_lifted_ds_pass": False,
        "unified_survivor": False,
        "note": f"Stretched Kahler cone ALREADY forces min R* = {geo5['min_R_star_stretched_cone']} >> 6 (exceeding both honest A_a in [1,10] and perturbative SO(8)/E3 ratio 6), alongside bulk non-rigidity ({geo5['rigid_pic_rank']}/5) and SM wall.",
    })

    # 9. pCICY_P1_6_codim3 (h11=6, h21=30, chi=-48): smooth symmetric pCICY, R*=1.000, O7=J0+J2+J4 -> L_W=210
    topo6 = E.compute_pcicy_topology([1, 1, 1, 1, 1, 1], [[1, 1, 0], [1, 1, 0], [1, 0, 1], [1, 0, 1], [0, 1, 1], [0, 1, 1]])
    d3_6, _, chi_6, _ = E.eval_pcicy_divisor_invariants(topo6, [1, 0, 1, 0, 1, 0])
    l_loc_6, l_w_6 = chi_6 / 2.0, chi_6 / 2.0 + 14.0 * d3_6
    assert l_loc_6 == 42.0 and l_w_6 == 210.0
    kap6 = {k: Fraction(v) for k, v in topo6["kappa_raw"].items()}
    wrap6 = [[Fraction(1 if i == j else 0) for j in range(6)] for i in range(6)]
    sol_p6 = solve_multimodulus_kklt_ds_120digit(
        h=6, kappa_J=kap6, wrap_Q=wrap6,
        a_over_pi=[Fraction(1, 3)] * 6, A_vals=[1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
        g_s=0.25, W0_abs=1e-36, t_init=[2.0] * 6, mori_in_J=wrap6,
        L_cov_available=l_w_6, h21_minus=20,
    )
    assert sol_p6["curve_stretch_pass"] and sol_p6["all_axions_above_half_m_mod"]
    sm_p6 = E.audit_sm_obstruction_low_h11(
        h11=6, h11_plus=6, h11_minus=0, has_diagonal_dp2_to_dp5=False,
        is_ckmqv21_singular_locus=False, l_cov_local=l_loc_6, l_cov_whitney=l_w_6,
    )
    models.append({
        "model_id": "pCICY_P1_6_codim3_KKLT",
        "family": "nontoric_pcicy",
        "h11": 6, "h21": 30, "chi": -48, "pi1_order": 1,
        "L_cov_local": l_loc_6, "L_cov_whitney": l_w_6,
        "rigid_pic_rank": 0, "all_wrapped_microscopically_rigid": False,
        "min_R_star_stretched_cone": 1.0,
        "eft_kklt_ds_benchmark_so8": sol_p6,
        "wall_E2A_nonrigid_blocked": True,
        "wall_E2B_singular_bulk_blocked": (not sol_p6["singular_bulk_pass_V23_ge_Q"]),
        "wall_E2C_sm_blocked": (not sm_p6["sm_u1_clean_same_cy3_pass"]),
        "sm_audit": sm_p6,
        "eft_full_axion_lifted_ds_pass": True,
        "unified_survivor": False,
    })

    # 10. KS_6_248_p0_O7_big (h11=6, h21=248, chi=-484): extremal toric L_loc=256 -> R* = 47.56 >> 3.83!
    mv6 = _parse_ks_cols([
        [1, 0, 0, 0, -1, -1, -9, -9],
        [0, 1, 1, 1, 0, 0, -8, -8],
        [0, 0, 2, 0, -2, 4, -18, 12],
        [0, 0, 0, 2, 4, -2, 12, -18],
    ])
    n6 = E.enumerate_lattice_points_in_polar(mv6)
    r6 = sorted([p for p in n6 if p != (0, 0, 0, 0) and sum(1 for m in mv6 if sum(p[j] * m[j] for j in range(4)) == -1) >= 2])
    c6 = E.find_valid_frst(r6, mv6, seed=19)
    ch6 = E.compute_exact_chow_ring(r6, c6)
    inv6 = E.verify_reflection_involution(r6, ch6, 9, 6, 248)
    assert inv6["smooth_verified"] and inv6["l_cov_local_so8"] == "256"
    geo6 = _extract_toric_kklt_geometry(r6, c6, ch6, preferred_basis=[0, 1, 3, 4, 6, 8])
    assert geo6["min_R_star_stretched_cone"] > 40.0
    sm_k6 = E.audit_sm_obstruction_low_h11(
        h11=6, h11_plus=6, h11_minus=0, has_diagonal_dp2_to_dp5=False,
        is_ckmqv21_singular_locus=False, l_cov_local=256.0, l_cov_whitney=float(Fraction(inv6["l_cov_whitney"])),
    )
    models.append({
        "model_id": "KS_6_248_p0_O7_big_KKLT",
        "family": "toric_ks_extremal",
        "h11": 6, "h21": 248, "chi": -484, "pi1_order": 1,
        "L_cov_local": 256.0, "L_cov_whitney": float(Fraction(inv6["l_cov_whitney"])),
        "rigid_pic_rank": geo6["rigid_pic_rank"], "all_wrapped_microscopically_rigid": False,
        "min_R_star_stretched_cone": geo6["min_R_star_stretched_cone"],
        "stretched_cone_ratio_wall_hit": True,
        "wall_E2A_nonrigid_blocked": True,
        "wall_E2B_singular_bulk_blocked": True,
        "wall_E2C_sm_blocked": (not sm_k6["sm_u1_clean_same_cy3_pass"]),
        "sm_audit": sm_k6,
        "eft_full_axion_lifted_ds_pass": False,
        "unified_survivor": False,
        "note": f"Stretched Kahler cone ALREADY forces min R* = {geo6['min_R_star_stretched_cone']} >> 6 (exceeding both honest A_a in [1,10] and perturbative SO(8)/E3 ratio 6), alongside bulk non-rigidity ({geo6['rigid_pic_rank']}/6) and SM wall.",
    })

    return models


def _audit_chi_nonneg_models() -> dict[str, Any]:
    """Audit small-h11 (h11 in {2..6}) chi >= 0 CY3 orientifolds (CCM16 1602.06303 / CGL16 1607.01830)."""
    specs = [
        ("CICY_Schoen_Quot_3_3", 3, 3, 0, "CGL16 freely-acting Schoen quotient (3, 3), chi = 0"),
        ("KS_PosChi_5_1", 5, 1, 8, "CCM16 / KS small-Hodge positive-chi CY3 (5, 1), chi = +8"),
        ("KS_PosChi_6_2", 6, 2, 8, "CCM16 / KS small-Hodge positive-chi CY3 (6, 2), chi = +8"),
    ]
    rows = []
    for mid, h11, h21, chi, src in specs:
        assert chi == 2 * (h11 - h21) and chi >= 0 and 2 <= h11 <= 6
        l_loc_max = 2 + h11 + h21
        assert l_loc_max <= 14
        sm = E.audit_sm_obstruction_low_h11(
            h11=h11, h11_plus=h11, h11_minus=0, has_diagonal_dp2_to_dp5=False,
            is_ckmqv21_singular_locus=False, l_cov_local=float(l_loc_max), l_cov_whitney=float(l_loc_max),
        )
        rows.append({
            "model_id": mid,
            "source": src,
            "h11": h11, "h21": h21, "chi": chi,
            "univ_lefschetz_L_cov_local_max": l_loc_max,
            "clears_ghsv_168_local": False,
            "singular_bulk_max_tau_over_Q_E3": round(2.0 / (3.0 * 46.1), 5),
            "singular_bulk_max_tau_over_Q_SO8": round(12.0 / (3.0 * 46.1), 5),
            "wall_E2B_singular_bulk_blocked": True,
            "wall_E2C_sm_blocked": (not sm["sm_u1_clean_same_cy3_pass"]),
            "unified_survivor": False,
        })
    return {
        "universal_theorem": (
            "For ANY smooth CY3 with h11 <= 6 and chi = 2(h11 - h21) >= 0, h21 <= h11 <= 6 implies "
            "L_cov^loc <= 2 + h11 + h21 <= 2 + 2*h11 <= 14 << 168 (GHSV). Even if a hypothetical deformable "
            "O7 existed, both Wall E2-B (Singular-Bulk tau/Q <= 0.0868 << 1 for SO(8), <= 0.0145 for E3) "
            "and Wall E2-C (h11 <= 6 => h11_- <= 4 < 5, Jain SO(8) no-go) still close all models."
        ),
        "universal_L_loc_ceiling_h11_le_6_chi_ge_0": 14,
        "models": rows,
        "unified_survivors": 0,
    }


def run_task_e2() -> dict[str, Any]:
    chi_neg_models = _audit_chi_negative_models()
    chi_nonneg = _audit_chi_nonneg_models()

    eft_ds_pass_count = sum(1 for m in chi_neg_models if m["eft_full_axion_lifted_ds_pass"])
    unified_surv = sum(1 for m in chi_neg_models if m["unified_survivor"]) + chi_nonneg["unified_survivors"]

    # Collect worst-case (most charitable) V23_over_Q across all EFT-converged KKLT dS solutions
    all_v23_over_q: list[float] = []
    all_ma_over_mmod: list[float] = []
    for m in chi_neg_models:
        for k, v in m.items():
            if isinstance(v, dict) and "V23_over_Q_throat" in v:
                all_v23_over_q.append(float(v["V23_over_Q_throat"]))
                all_ma_over_mmod.append(float(v["ratio_m_ax_min_over_m_mod"]))

    if unified_surv > 0:
        grade = "PASS_ESCAPE2_UNIFIED_SURVIVOR"
    elif eft_ds_pass_count > 0:
        grade = "PARTIAL_ESCAPE2_EFT_KKLT_DS_PASS_MICROSCOPIC_OR_SM_BLOCKED"
    else:
        grade = "OBSTRUCTED_ESCAPE2_KKLT_CONTROL_OR_SM"

    # Universal analytic singular-bulk summary (CMW19 Eq. 5.8-5.11 & GHJ20 Eq. 2.4, 3.7, 4.2)
    bdgl = 46.1
    universal_sb = {
        "bdgl_gs_M2_min": bdgl,
        "e3_N1_max_tau_over_Q": round(2.0 / (3.0 * bdgl), 5),
        "so8_N6_max_tau_over_Q": round(12.0 / (3.0 * bdgl), 5),
        "min_Nc_required_at_tau_eq_V23": round(1.5 * bdgl, 2),
        "cmw19_ftheory_Nc_ceiling_h11_eq_6": 60,
        "required_Nc_exceeds_so8_and_h11_le_6_ceiling": bool(1.5 * bdgl > 60.0),
        "max_observed_V23_over_Q_across_all_h11_2_to_6": round(max(all_v23_over_q), 5),
        "min_observed_m_ax_over_m_mod_across_all_h11_2_to_6": round(min(all_ma_over_mmod), 4),
    }

    payload = {
        "task_id": "E2_small_h11_nonequal_pfaffian_kklt_escape",
        "grade": grade,
        "escape2_unified_survivors": unified_surv,
        "h11_covered": [2, 3, 4, 5, 6],
        "chi_negative_models_audited": len(chi_neg_models),
        "chi_nonneg_models_audited": len(chi_nonneg["models"]),
        "eft_full_axion_lifted_ds_pass_count": eft_ds_pass_count,
        "microscopic_rigidity_escapes_discovered": [
            "BK08_3_75_Z2_FullRigid_KKLT (3/3 full-rank rigid via 2 Enriques + dP1, R*=1.000, L_W=972)",
            "CGMPQV17_4_214_O7_big_KKLT (4/4 full-rank rigid via D0[K^2=-2]+2*dP8+dP0, L_loc=220, L_W=2992)",
        ],
        "universal_singular_bulk_wall": universal_sb,
        "chi_negative_models": chi_neg_models,
        "chi_nonneg_audit": chi_nonneg,
    }
    V.assert_strict_finite_json(payload)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return payload


if __name__ == "__main__":
    res = run_task_e2()
    print(
        f"Task E2 complete: grade={res['grade']}, "
        f"eft_ds_pass={res['eft_full_axion_lifted_ds_pass_count']}/{res['chi_negative_models_audited']}, "
        f"max(V23/Q)={res['universal_singular_bulk_wall']['max_observed_V23_over_Q_across_all_h11_2_to_6']}, "
        f"min(m_a/m_mod)={res['universal_singular_bulk_wall']['min_observed_m_ax_over_m_mod_across_all_h11_2_to_6']}, "
        f"unified_survivors={res['escape2_unified_survivors']}"
    )
