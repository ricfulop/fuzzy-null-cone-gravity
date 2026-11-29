"""Phase 5C: Exact SU(2) (N=2) Finite-N BFSS Exact Diagonalization,
Certified Thermodynamic Entropy/Free-Energy Bounds, and 3-Matrix SO(3) Planar Thermal KMS Black Holes.

Saves:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29/phase5c_3mat_su2_results.json
"""

from __future__ import annotations

import concurrent.futures
import itertools
import json
import math
import os
import time
from typing import Dict, List, Tuple

import numpy as np
import scipy.linalg as la
import scipy.special as sp_spec

from phase3c_planar_bfss_islands import (
    ARTIFACTS_DIR,
    build_block_sparse_F,
    log_decision,
    mul_len2_dicts,
)
from phase4c_thermal_kms_bfss_bootstrap import (
    build_B_sparse_F,
    build_thermal_kms_engine,
    trace_thermal_ridge,
)

OUT_JSON = ARTIFACTS_DIR / "phase5c_3mat_su2_results.json"
PHASE4C_JSON = ARTIFACTS_DIR / "phase4c_thermal_results.json"


# ---------------------------------------------------------------------------
# 1. Exact SU(2) (N=2) SO(3)-Singlet Exact Diagonalization (Gauss-Laguerre + Legendre)
# ---------------------------------------------------------------------------

def _orthonormal_laguerre_eval(n_max: int, alpha: float, y: np.ndarray) -> np.ndarray:
    """Evaluate orthonormal generalized Laguerre L~_n^(alpha)(y) for n=0..n_max via stable 3-term recurrence."""
    out = np.zeros((n_max + 1, len(y)), dtype=np.float64)
    out[0] = 1.0 / math.sqrt(math.gamma(alpha + 1.0))
    if n_max >= 1:
        out[1] = (1.0 + alpha - y) / math.sqrt(math.gamma(alpha + 2.0))
    for n in range(1, n_max):
        c_next = math.sqrt((n + 1.0) * (n + 1.0 + alpha))
        c_prev = math.sqrt(float(n) * (n + alpha))
        out[n + 1] = ((2.0 * n + 1.0 + alpha - y) * out[n] - c_prev * out[n - 1]) / c_next
    return out


def build_su2_singlet_operators(m: float, g: float, omega: float, N_cut: int = 28) -> Dict:
    """Build exact H_SU2, K_SU2, V2_SU2, V4_SU2, R2_1_SU2 on SO(3)-singlet Fock basis 2(n1+n2+l)<=N_cut."""
    states: List[Tuple[int, int, int]] = []
    max_n = N_cut // 2
    max_l = N_cut // 2
    for ell in range(max_l + 1):
        rem = max_n - ell
        for n1 in range(rem + 1):
            for n2 in range(rem - n1 + 1):
                states.append((n1, n2, ell))
    dim = len(states)
    by_ell: Dict[int, List[Tuple[int, int, int]]] = {}
    for idx, (n1, n2, ell) in enumerate(states):
        by_ell.setdefault(ell, []).append((idx, n1, n2))

    # Exact generalized Gauss-Laguerre quadrature (alpha=0.5) for radial matrix elements <n',l'|r^2|n,l>
    n_q = max(65, 2 * max_n + 26)
    y_q, w_q = sp_spec.roots_genlaguerre(n_q, 0.5)  # weight y^{1/2} e^{-y}

    Lhat_by_l: Dict[int, np.ndarray] = {}
    for ell in range(max_l + 1):
        n_lim = max_n - ell
        # u_{n,l}(r) has (y^{l/2 + 1/4}) factor aside from y^{1/2} e^{-y} in r^2 dr; pull y^{l/2} cleanly
        Lhat = _orthonormal_laguerre_eval(n_lim, ell + 0.5, y_q)
        # Orthonormality sanity check at ell=0, 1
        if ell <= 1 and n_lim >= 2:
            ov = (Lhat * (w_q * (y_q ** ell))[None, :]) @ Lhat.T
            assert float(np.max(np.abs(ov - np.eye(n_lim + 1)))) < 1e-12
        Lhat_by_l[ell] = Lhat

    R_mat: Dict[Tuple[int, int], np.ndarray] = {}
    for ell in range(max_l + 1):
        for ellp in (ell - 2, ell, ell + 2):
            if ellp < 0 or ellp > max_l:
                continue
            # Integral int_0^inf r^2 u_{n',l'}(r) u_{n,l}(r) dr = (1/omega) int y^{1/2} e^{-y} y^{(l+l'+2)/2} L~' L~ dy
            pow_int = (ell + ellp + 2) // 2
            wt = w_q * (y_q ** pow_int) / omega
            R_mat[(ellp, ell)] = (Lhat_by_l[ellp] * wt[None, :]) @ Lhat_by_l[ell].T

    # Exact Legendre quadrature on [-1, 1] for angular factor A_{l',l} = int (1 - u^2) P~_{l'} P~_l du
    u_leg, w_leg = np.polynomial.legendre.leggauss(max(45, max_l + 20))
    Ptilde = np.zeros((max_l + 1, len(u_leg)), dtype=np.float64)
    for ell in range(max_l + 1):
        Ptilde[ell] = math.sqrt(0.5 * (2 * ell + 1)) * sp_spec.eval_legendre(ell, u_leg)
    A_ang = (Ptilde * (w_leg * (1.0 - u_leg ** 2))[None, :]) @ Ptilde.T

    H_ho_diag = np.array([omega * (2 * (n1 + n2 + ell) + 3.0) for n1, n2, ell in states], dtype=np.float64)
    R2_1 = np.zeros((dim, dim), dtype=np.float64)
    R2_2 = np.zeros((dim, dim), dtype=np.float64)
    Cross2 = np.zeros((dim, dim), dtype=np.float64)

    for ell, items_R in by_ell.items():
        idxs_R = np.array([it[0] for it in items_R], dtype=np.int64)
        n1_R = np.array([it[1] for it in items_R], dtype=np.int64)
        n2_R = np.array([it[2] for it in items_R], dtype=np.int64)

        # Diagonal in ell: R2_1 and R2_2
        Rll = R_mat[(ell, ell)]
        R2_1[np.ix_(idxs_R, idxs_R)] = Rll[np.ix_(n1_R, n1_R)] * (n2_R[:, None] == n2_R[None, :])
        R2_2[np.ix_(idxs_R, idxs_R)] = (n1_R[:, None] == n1_R[None, :]) * Rll[np.ix_(n2_R, n2_R)]

        # |ell' - ell| in {0, 2}: |x_1 x x_2|^2
        for ellp in (ell - 2, ell, ell + 2):
            if ellp not in by_ell:
                continue
            items_L = by_ell[ellp]
            idxs_L = np.array([it[0] for it in items_L], dtype=np.int64)
            n1_L = np.array([it[1] for it in items_L], dtype=np.int64)
            n2_L = np.array([it[2] for it in items_L], dtype=np.int64)
            Rpl = R_mat[(ellp, ell)]
            ang = float(A_ang[ellp, ell])
            Cross2[np.ix_(idxs_L, idxs_R)] = ang * Rpl[np.ix_(n1_L, n1_R)] * Rpl[np.ix_(n2_L, n2_R)]

    R2_tot = R2_1 + R2_2
    K_mat = np.diag(H_ho_diag) - 0.5 * (omega ** 2) * R2_tot
    V2_mat = 0.5 * (m ** 2) * R2_tot
    V4_mat = 0.25 * (g ** 2) * Cross2
    H_mat = 0.5 * ((K_mat + V2_mat + V4_mat) + (K_mat + V2_mat + V4_mat).T)

    return {
        "dim": dim,
        "m": m,
        "g": g,
        "omega": omega,
        "N_cut": N_cut,
        "H": H_mat,
        "K": K_mat,
        "V2": V2_mat,
        "V4": V4_mat,
        "R2_1": R2_1,
        "Cross2": Cross2,
    }


def _su2_thermal_observables(evals: np.ndarray, evecs: np.ndarray, ops: Dict, T_val: float, m_val: float) -> Dict:
    """Compute exact U(2) and SU(2) thermodynamic expectation values at temperature T_val."""
    E0 = float(evals[0])
    w_raw = np.exp(-np.clip((evals - E0) / T_val, 0.0, 700.0))
    Z = float(np.sum(w_raw))
    p_n = w_raw / Z

    E_su2 = float(np.sum(p_n * evals))
    nz = p_n[p_n > 1e-16]
    S_su2 = float(-np.sum(nz * np.log(nz)))

    # Expectation values of R2_1 and Cross2 in energy eigenbasis
    exp_diag_R1 = np.sum(evecs * (ops["R2_1"] @ evecs), axis=0)
    exp_diag_Cr = np.sum(evecs * (ops["Cross2"] @ evecs), axis=0)
    r1_sq_su2 = float(np.sum(p_n * exp_diag_R1))
    cross2_su2 = float(np.sum(p_n * exp_diag_Cr))

    if m_val > 0.0:
        u = m_val / (2.0 * T_val)
        coth_u = 1.0 / math.tanh(u)
        E_u1_pair = m_val * coth_u
        x2_u1_pair = 0.5 * coth_u / m_val
        sh_u = math.sinh(min(u, 300.0))
        S_1ho = (u / math.tanh(u) - math.log(2.0 * sh_u)) if u < 200.0 else 0.0

        E_u2_perN2 = 0.25 * (E_su2 + E_u1_pair)
        x2_u2 = 0.25 * (r1_sq_su2 + x2_u1_pair)
        R_H_u2 = math.sqrt(max(0.0, x2_u2))
        comm_u2 = 0.25 * cross2_su2
        S_u2_perN2 = 0.25 * (S_su2 + 2.0 * S_1ho)
    else:
        E_u2_perN2 = 0.25 * E_su2
        x2_u2 = 0.25 * r1_sq_su2
        R_H_u2 = math.sqrt(max(0.0, x2_u2))
        comm_u2 = 0.25 * cross2_su2
        S_u2_perN2 = 0.25 * S_su2

    return {
        "T": float(T_val),
        "E_SU2": E_su2,
        "E_SU2_per_adj": E_su2 / 3.0,
        "E_U2_per_N2": E_u2_perN2,
        "S_SU2": S_su2,
        "S_U2_per_N2": S_u2_perN2,
        "x2_U2_per_N": x2_u2,
        "R_H_U2": R_H_u2,
        "comm_cond_U2": comm_u2,
    }


def run_su2_exact_diagonalization() -> Dict:
    """Run all mandatory SU(2) ED unit tests + convergence + finite-T thermodynamics."""
    t0 = time.time()

    # Unit Test 3a: Free m=1, g=0, omega=1.4 -> exact harmonic spectrum [3, 5, 5, 5, 7, 7, 7, 7, 7, 7]
    ops_ut1 = build_su2_singlet_operators(m=1.0, g=0.0, omega=1.4, N_cut=28)
    evals_ut1 = la.eigvalsh(ops_ut1["H"])
    exact_10 = np.array([3.0, 5.0, 5.0, 5.0, 7.0, 7.0, 7.0, 7.0, 7.0, 7.0])
    ut1_err = float(np.max(np.abs(evals_ut1[:10] - exact_10)))
    assert ut1_err < 1e-8, f"SU(2) g=0 w=1.4 Unit Test 3a failed: {evals_ut1[:10]} (err={ut1_err})"

    # Unit Test 3b: 1-loop perturbation at g=0.1, m=1, omega=1.0 vs 3.0 + 0.375*g^2
    ops_ut2 = build_su2_singlet_operators(m=1.0, g=0.1, omega=1.0, N_cut=28)
    e0_ut2 = float(la.eigvalsh(ops_ut2["H"])[0])
    e0_1l = 3.0 + 0.375 * (0.1 ** 2)
    ut2_diff = abs(e0_ut2 - e0_1l)
    assert ut2_diff < 5e-5, f"SU(2) 1-loop Unit Test 3b failed: {e0_ut2} vs {e0_1l}"
    print(f"  [SU(2) Unit Tests 3a/3b PASS] dim(N_cut=28)={ops_ut1['dim']} | g=0 w=1.4 err={ut1_err:.2e} | g=0.1 E0={e0_ut2:.6f} vs 1L={e0_1l:.6f}")

    T_pts = [0.1, 0.25, 0.5, 1.0, 2.0, 4.0]
    T_dense = [float(x) for x in np.unique(np.concatenate([T_pts, np.geomspace(0.1, 4.0, 25)]))]

    # Optimal harmonic basis frequency omega_opt per m at g=1.0
    cfg = [(1.0, 1.0, 1.35), (0.5, 1.0, 1.15), (0.0, 1.0, 1.15)]
    ed_models: List[Dict] = []

    for mv, gv, w_opt in cfg:
        ops36 = build_su2_singlet_operators(mv, gv, w_opt, N_cut=36)
        ev36, vec36 = la.eigh(ops36["H"])
        ops40 = build_su2_singlet_operators(mv, gv, w_opt, N_cut=40)
        ev40, vec40 = la.eigh(ops40["H"])

        # Virial theorem check on N_cut=40 ground state
        psi0 = vec40[:, 0]
        k0 = float(psi0 @ ops40["K"] @ psi0)
        v2_0 = float(psi0 @ ops40["V2"] @ psi0)
        v4_0 = float(psi0 @ ops40["V4"] @ psi0)
        virial_rel = abs(2.0 * k0 - 2.0 * v2_0 - 4.0 * v4_0) / abs(float(ev40[0]))
        conv_E0_rel = abs(float(ev40[0]) - float(ev36[0])) / abs(float(ev40[0]))
        assert virial_rel < 2e-3, f"SU(2) m={mv} virial failed: {virial_rel}"
        assert conv_E0_rel < 1e-3, f"SU(2) m={mv} E0 convergence failed: {conv_E0_rel}"

        # T=4.0 convergence check between N_cut=36 and N_cut=40
        obs_T4_36 = _su2_thermal_observables(ev36, vec36, ops36, 4.0, mv)
        obs_T4_40 = _su2_thermal_observables(ev40, vec40, ops40, 4.0, mv)
        t4_E_diff_rel = abs(obs_T4_40["E_U2_per_N2"] - obs_T4_36["E_U2_per_N2"]) / obs_T4_40["E_U2_per_N2"]
        t4_S_diff_rel = abs(obs_T4_40["S_U2_per_N2"] - obs_T4_36["S_U2_per_N2"]) / max(1e-6, obs_T4_40["S_U2_per_N2"])

        pts_6 = [_su2_thermal_observables(ev40, vec40, ops40, Tv, mv) for Tv in T_pts]
        dense = [_su2_thermal_observables(ev40, vec40, ops40, Tv, mv) for Tv in T_dense]

        # Compare N=2 vs N=inf planar thermal KMS bounds from Phase 4C
        p4c = json.loads(PHASE4C_JSON.read_text())
        m4c = next((x for x in p4c["thermal_2mat_bfss"]["models"] if abs(x["m"] - mv) < 1e-6), None)
        comp_1overN2 = []
        if m4c is not None:
            for r_su2 in pts_6:
                r_inf = next(y for y in m4c["temps"] if abs(y["T"] - r_su2["T"]) < 1e-6)
                e_mid = 0.5 * (r_inf["E_bounds"][0] + r_inf["E_bounds"][1])
                comp_1overN2.append(
                    {
                        "T": r_su2["T"],
                        "E_Ninf_bounds": r_inf["E_bounds"],
                        "E_N2_U2": r_su2["E_U2_per_N2"],
                        "delta_E_Ninf_mid_minus_N2": e_mid - r_su2["E_U2_per_N2"],
                        "delta_E_Ninf_min_minus_N2": r_inf["E_bounds"][0] - r_su2["E_U2_per_N2"],
                        "RH_Ninf_bounds": r_inf["R_H_bounds"],
                        "RH_N2_U2": r_su2["R_H_U2"],
                    }
                )

        print(
            f"  [SU(2) ED m={mv:.1f} g={gv:.1f}] dim40={ops40['dim']} | E0_SU2={ev40[0]:.5f} (U2/4={pts_6[0]['E_U2_per_N2']:.5f}) | "
            f"virial={virial_rel:.2e}, E0_conv={conv_E0_rel:.2e} | T=4 conv(E={t4_E_diff_rel:.2e}, S={t4_S_diff_rel:.2e})"
        )
        ed_models.append(
            {
                "m": mv,
                "g": gv,
                "omega": w_opt,
                "dim_36": ops36["dim"],
                "dim_40": ops40["dim"],
                "E0_SU2_Ncut36": float(ev36[0]),
                "E0_SU2_Ncut40": float(ev40[0]),
                "E0_U2_per_N2_T0": float((ev40[0] + mv) / 4.0),
                "virial_rel_err": virial_rel,
                "E0_conv_rel": conv_E0_rel,
                "T4_E_conv_rel_36_40": t4_E_diff_rel,
                "T4_S_conv_rel_36_40": t4_S_diff_rel,
                "temps_6": pts_6,
                "temps_dense": dense,
                "vs_Ninf_planar_phase4c": comp_1overN2,
            }
        )

    return {
        "unit_tests": {
            "g0_omega14_max_err_first10": ut1_err,
            "g01_1loop_E0_SU2": e0_ut2,
            "g01_1loop_exact": e0_1l,
            "g01_1loop_err": ut2_diff,
        },
        "models": ed_models,
        "elapsed_sec": time.time() - t0,
    }


# ---------------------------------------------------------------------------
# 2. Certified Thermodynamic Entropy & Free-Energy Integration-by-Parts Bounds
# ---------------------------------------------------------------------------

def integrate_monotone_entropy_bounds(rows: List[Dict]) -> List[Dict]:
    """Given sorted list of {T, E_bounds: [E_min, E_max]}, compute exact step-monotone
    (zero-discretization-error under C_V>=0) and trapezoid brackets for Delta S(T_0 -> T_k) and Delta(F/T).
    """
    rows_s = sorted(rows, key=lambda r: r["T"])
    Ts = [float(r["T"]) for r in rows_s]
    E_lo = [float(r["E_bounds"][0]) for r in rows_s]
    E_hi = [float(r["E_bounds"][1]) for r in rows_s]

    out = [
        {
            "T": Ts[0],
            "Delta_F_over_T_step": [0.0, 0.0],
            "Delta_S_step": [0.0, 0.0],
            "Delta_S_trap": [0.0, 0.0],
            "Delta_S_trap_mid": 0.0,
        }
    ]

    for K in range(1, len(rows_s)):
        # Exact telescoping supremum and infimum over all monotone non-decreasing curves E(T)
        # Delta(F/T) = -int_{T_0}^{T_K} E(T)/T^2 dT
        # Step upper bound on int E/T^2 dT: sum_{k=0}^{K-1} E_hi[k+1]*(1/T_k - 1/T_{k+1})
        int_step_lo = sum(E_lo[k] * (1.0 / Ts[k] - 1.0 / Ts[k + 1]) for k in range(K))
        int_step_hi = sum(E_hi[k + 1] * (1.0 / Ts[k] - 1.0 / Ts[k + 1]) for k in range(K))
        dFT_step = [-int_step_hi, -int_step_lo]

        # Exact LP bounds on Delta S(T_0 -> T_K) = E(T_K)/T_K - E(T_0)/T_0 + int E/T^2 dT:
        dS_step_lo = E_lo[K] / Ts[K] - E_hi[0] / Ts[1] + sum(
            E_lo[k] * (1.0 / Ts[k] - 1.0 / Ts[k + 1]) for k in range(1, K)
        )
        dS_step_hi = E_hi[K] / Ts[K - 1] - E_lo[0] / Ts[0] + sum(
            E_hi[k] * (1.0 / Ts[k - 1] - 1.0 / Ts[k]) for k in range(1, K)
        )

        # Trapezoid rule estimate on E/T^2 dT with pointwise E_min/E_max propagation
        int_trap_lo = sum(0.5 * (E_lo[k] / (Ts[k] ** 2) + E_lo[k + 1] / (Ts[k + 1] ** 2)) * (Ts[k + 1] - Ts[k]) for k in range(K))
        int_trap_hi = sum(0.5 * (E_hi[k] / (Ts[k] ** 2) + E_hi[k + 1] / (Ts[k + 1] ** 2)) * (Ts[k + 1] - Ts[k]) for k in range(K))
        dS_trap_lo = E_lo[K] / Ts[K] - E_hi[0] / Ts[0] + int_trap_lo
        dS_trap_hi = E_hi[K] / Ts[K] - E_lo[0] / Ts[0] + int_trap_hi
        E_mid = [0.5 * (E_lo[k] + E_hi[k]) for k in range(K + 1)]
        dS_trap_mid = (
            E_mid[K] / Ts[K]
            - E_mid[0] / Ts[0]
            + sum(0.5 * (E_mid[k] / (Ts[k] ** 2) + E_mid[k + 1] / (Ts[k + 1] ** 2)) * (Ts[k + 1] - Ts[k]) for k in range(K))
        )

        out.append(
            {
                "T": Ts[K],
                "Delta_F_over_T_step": dFT_step,
                "Delta_S_step": [dS_step_lo, dS_step_hi],
                "Delta_S_trap": [dS_trap_lo, dS_trap_hi],
                "Delta_S_trap_mid": dS_trap_mid,
            }
        )
    return out


# ---------------------------------------------------------------------------
# 3. 3-Matrix SO(3) Gauged Planar Mini-BFSS Thermal KMS Black-Hole Bootstrap
# ---------------------------------------------------------------------------

def build_3mat_thermal_engine(m: float, g: float) -> Dict:
    """Slater-clean S_3 x Z_2^3 x rev 3-matrix SO(3) planar thermal KMS bootstrap engine."""
    max_trace_len = 6
    var_words: List[Tuple[Tuple[int, ...], bool]] = []
    canon_map: Dict[Tuple[int, ...], Tuple[int, float]] = {}
    s3_perms = list(itertools.permutations((0, 1, 2)))

    def all_sym_forms(w):
        rsgn = -1 if (sum(1 for c in w if c >= 3) % 2 == 1) else 1
        forms = []
        for p in s3_perms:
            pm = {0: p[0], 1: p[1], 2: p[2], 3: p[0] + 3, 4: p[1] + 3, 5: p[2] + 3}
            wp = tuple(pm[c] for c in w)
            forms.append((wp, 1))
            forms.append((wp[::-1], rsgn))
        return forms

    def z2_even3(w):
        return (
            ((w.count(0) + w.count(3)) % 2 == 0)
            and ((w.count(1) + w.count(4)) % 2 == 0)
            and ((w.count(2) + w.count(5)) % 2 == 0)
        )

    for L in range(0, max_trace_len + 1, 2):
        for w in itertools.product((0, 1, 2, 3, 4, 5), repeat=L):
            if not z2_even3(w) or w in canon_map:
                continue
            is_imag = sum(1 for c in w if c >= 3) % 2 == 1
            seen = {}
            van = False
            for fw, sgn in all_sym_forms(w):
                if fw in seen and seen[fw] != sgn:
                    van = True
                    break
                seen[fw] = sgn
            if van:
                for fw in seen:
                    canon_map[fw] = (-1, 0.0)
                continue
            rep = min(seen.keys())
            rsg = seen[rep]
            vid = len(var_words)
            var_words.append((rep, is_imag))
            for fw, sgn in seen.items():
                canon_map[fw] = (vid, float(sgn * rsg))
    n_vars = len(var_words)

    def wc(w):
        if w not in canon_map:
            return (-1, 0.0j)
        vid, sgn = canon_map[w]
        return (-1, 0.0j) if vid < 0 else (vid, (1j if var_words[vid][1] else 1.0) * sgn)

    def ac(dst, w, fac):
        if fac == 0 or not z2_even3(w):
            return
        vid, val = wc(w)
        if vid >= 0:
            dst[vid] = dst.get(vid, 0.0j) + fac * val

    def len2_d(w2):
        if w2 in ((0, 0), (1, 1), (2, 2)):
            return {"x2": 1.0 + 0j}
        if w2 in ((3, 3), (4, 4), (5, 5)):
            return {"p2": 1.0 + 0j}
        if w2 in ((0, 3), (1, 4), (2, 5)):
            return {"1": 0.5j}
        if w2 in ((3, 0), (4, 1), (5, 2)):
            return {"1": -0.5j}
        return {}

    eqA, eqB = [], []

    def push(comb, br=None, bi=None):
        rr, ri = np.zeros(n_vars), np.zeros(n_vars)
        for vi, c in comb.items():
            rr[vi] += float(np.real(c))
            ri[vi] += float(np.imag(c))
        br = np.zeros(6) if br is None else br
        bi = np.zeros(6) if bi is None else bi
        if np.max(np.abs(rr)) > 1e-12 or np.max(np.abs(br)) > 1e-12:
            eqA.append(rr)
            eqB.append(br)
        if np.max(np.abs(ri)) > 1e-12 or np.max(np.abs(bi)) > 1e-12:
            eqA.append(ri)
            eqB.append(bi)

    for L_w in (1, 3, 5):
        for W in itertools.product((0, 1, 2, 3, 4, 5), repeat=L_w):
            pars = ((W.count(0) + W.count(3)) % 2, (W.count(1) + W.count(4)) % 2, (W.count(2) + W.count(5)) % 2)
            if sum(pars) != 1:
                continue
            a = pars.index(1)
            xa, pa = a, a + 3
            for m_ch, p_ch, si in ((pa, xa, -1j), (xa, pa, +1j)):
                comb = {}
                ac(comb, W + (m_ch,), 1.0)
                ac(comb, (m_ch,) + W, -1.0)
                br, bi = np.zeros(6), np.zeros(6)
                for pos in range(L_w):
                    if W[pos] == p_ch:
                        Lf, Rf = W[:pos], W[pos + 1 :]
                        if len(Lf) % 2 == 1:
                            continue
                        if len(Lf) == 0:
                            ac(comb, Rf, si)
                        elif len(Rf) == 0:
                            ac(comb, Lf, si)
                        elif len(Lf) == 2 and len(Rf) == 2:
                            dr, di = mul_len2_dicts(len2_d(Lf), len2_d(Rf), -si)
                            br += dr
                            bi += di
                push(comb, br, bi)

    for L_w in (0, 2, 4):
        for W in itertools.product((0, 1, 2, 3, 4, 5), repeat=L_w):
            if not z2_even3(W):
                continue
            for side in (0, 1):
                cg = {}
                for a in (0, 1, 2):
                    pa = a + 3
                    ac(cg, W + (a, pa) if side == 0 else (a, pa) + W, 1.0)
                    ac(cg, W + (pa, a) if side == 0 else (pa, a) + W, -1.0)
                ac(cg, W, -3j)
                push(cg)

    def aH3(word):
        terms = []
        g2 = 0.5 * (g ** 2)
        for pos, ch in enumerate(word):
            pr, sf = word[:pos], word[pos + 1 :]
            if ch <= 2:
                terms.append((-1j, pr + (ch + 3,) + sf))
            else:
                a = ch - 3
                if m != 0.0:
                    terms.append((1j * (m ** 2), pr + (a,) + sf))
                if g2 != 0.0:
                    for b in (0, 1, 2):
                        if b == a:
                            continue
                        terms.extend(
                            [(1j * g2, pr + (a, b, b) + sf), (1j * g2, pr + (b, b, a) + sf), (-2j * g2, pr + (b, a, b) + sf)]
                        )
        return terms

    for L_w in (2, 4):
        for W in itertools.product((0, 1, 2, 3, 4, 5), repeat=L_w):
            if not z2_even3(W):
                continue
            cH = {}
            for fac, nw in aH3(W):
                ac(cH, nw, fac)
            push(cH)

    for wf, ci in (((), 0), ((0, 0), 1), ((3, 3), 2)):
        r = np.zeros(n_vars)
        r[wc(wf)[0]] = float(np.real(wc(wf)[1]))
        b = np.zeros(6)
        b[ci] = 1.0
        eqA.append(r)
        eqB.append(b)

    blk_000_full = [(), (0, 0), (0, 3), (3, 3), (1, 1), (1, 4), (4, 4), (2, 2), (2, 5), (5, 5)]
    blk_000_kms = [(), (0, 0), (0, 3), (3, 3), (1, 1), (2, 2)]
    blk_100_L1 = [(0,), (3,)]
    blk_100_L3_clean = [
        (0,), (3,), (0, 0, 0), (3, 3, 3), (0, 1, 1), (1, 0, 1), (1, 1, 0),
        (0, 0, 3), (0, 3, 3), (0, 2, 2), (3, 1, 1), (3, 4, 4),
    ]
    blk_110_full = [(a, b) for a in (0, 3) for b in (1, 4)] + [(b, a) for a in (0, 3) for b in (1, 4)]
    blk_110_kms = [(0, 1), (1, 0), (0, 4), (3, 1)]

    FA_00f, n2_00f = build_block_sparse_F(blk_000_full, aH3, ac, n_vars, False)
    FB_00f, _ = build_B_sparse_F(blk_000_full, ac, n_vars)
    FA_00, n2_00 = build_block_sparse_F(blk_000_kms, aH3, ac, n_vars, False)
    FB_00, _ = build_B_sparse_F(blk_000_kms, ac, n_vars)
    FC_00, _ = build_block_sparse_F(blk_000_kms, aH3, ac, n_vars, True)
    FA_10, n2_10 = build_block_sparse_F(blk_100_L1, aH3, ac, n_vars, False)
    FB_10, _ = build_B_sparse_F(blk_100_L1, ac, n_vars)
    FC_10, _ = build_block_sparse_F(blk_100_L1, aH3, ac, n_vars, True)
    FA_11k, n2_11k = build_block_sparse_F(blk_110_kms, aH3, ac, n_vars, False)
    FB_11k, _ = build_B_sparse_F(blk_110_kms, ac, n_vars)
    FC_11k, _ = build_block_sparse_F(blk_110_kms, aH3, ac, n_vars, True)
    FA_11f, n2_11f = build_block_sparse_F(blk_110_full, aH3, ac, n_vars, False)
    FB_11f, _ = build_B_sparse_F(blk_110_full, ac, n_vars)
    FA_10_L3, n2_L3 = build_block_sparse_F(blk_100_L3_clean, aH3, ac, n_vars, False)

    return build_thermal_kms_engine(
        np.array(eqA),
        np.array(eqB),
        blocks_psd=[(FA_00f, n2_00f), (FB_00f, n2_00f), (FA_10_L3, n2_L3), (FA_11f, n2_11f), (FB_11f, n2_11f)],
        blocks_kms=[
            (FA_00, FB_00, FC_00, n2_00, 2),
            (FA_10, FB_10, FC_10, n2_10, 10),
            (FA_11k, FB_11k, FC_11k, n2_11k, 2),
        ],
        n_vars=n_vars,
    )


def _run_3mat_single_T(args: Tuple[float, float, float]) -> Tuple[float, float, int, int, Dict]:
    t_task0 = time.time()
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    mv, gv, Tv = args
    eng = build_3mat_thermal_engine(mv, gv)
    if mv == 1.0:
        bmap = {
            0.1: (0.34, 0.50, 0.58, 0.80),
            0.5: (0.38, 0.68, 0.65, 1.02),
            1.0: (0.50, 1.05, 1.00, 1.50),
            2.0: (0.90, 1.90, 1.92, 2.60),
            4.0: (1.55, 3.80, 3.80, 4.80),
        }
    else:
        bmap = {
            0.1: (0.45, 1.15, 0.35, 0.65),
            0.5: (0.60, 1.65, 0.52, 0.92),
            1.0: (0.85, 2.25, 0.94, 1.45),
            2.0: (1.30, 3.25, 1.90, 2.55),
            4.0: (1.85, 4.80, 3.80, 4.75),
        }
    x_lo, x_hi, p_lo, p_hi = bmap[Tv]
    p_min_fn = (lambda x, mv=mv: (mv ** 2) * x - 1e-4) if mv > 0.0 else None
    tr = trace_thermal_ridge(
        eng,
        Tv,
        np.linspace(x_lo, x_hi, 7),
        (p_lo, p_hi),
        energy_fn=lambda x, p, mv=mv: 2.25 * p + 0.75 * (mv ** 2) * x,
        cond_fn=lambda x, p, mv=mv, gv=gv: (p - (mv ** 2) * x) / (gv ** 2),
        label=f"3-Mat m={mv} g={gv}",
        maxiter_b=6,
        expand_bounds=True,
        x_cap=16.0 if mv > 0.0 else 10.0,
        p_min_fn=p_min_fn,
    )
    # 3-matrix R_H = sqrt(3 * x2) whereas trace_thermal_ridge reports sqrt(x2)
    tr["R_H_3mat_bounds"] = [math.sqrt(3.0 * tr["x2_bounds"][0]), math.sqrt(3.0 * tr["x2_bounds"][1])]
    tr["R_H_2mat_equiv_bounds"] = tr.pop("R_H_bounds")
    tr["R_H_bounds"] = tr["R_H_3mat_bounds"]
    tr["_task_sec"] = round(time.time() - t_task0, 2)
    return mv, gv, eng["n_vars"], eng["n_free"], tr


def run_3mat_thermal_blackhole() -> Dict:
    t0 = time.time()

    # Unit Test 3e: 3-Matrix Harmonic (m=1, g=0) at T=0.5, 2.0
    e0 = build_3mat_thermal_engine(1.0, 0.0)
    cal3 = []
    for Tv in (0.5, 2.0):
        ex = 1.5 / math.tanh(1.0 / (2.0 * Tv))
        x_ex = 0.5 / math.tanh(1.0 / (2.0 * Tv))
        r_ex = e0["eval_margin"](x_ex, x_ex, Tv, exact=True)
        assert r_ex["feasible"] and "optimal" in r_ex["status"], f"3-Mat g=0 T={Tv} failed: {r_ex}"
        grid = np.linspace(max(0.4, x_ex - 0.08), x_ex + 0.08, 13)
        ok = [float(xv) for xv in grid if e0["eval_margin"](float(xv), float(xv), Tv, exact=True)["feasible"]]
        lo_ok, hi_ok = min(ok), max(ok)
        dx = float(grid[1] - grid[0])
        lo_out = lo_ok - dx
        for _ in range(10):
            mid = 0.5 * (lo_out + lo_ok)
            if e0["eval_margin"](mid, mid, Tv, exact=True)["feasible"]:
                lo_ok = mid
            else:
                lo_out = mid
        hi_out = hi_ok + dx
        for _ in range(10):
            mid = 0.5 * (hi_ok + hi_out)
            if e0["eval_margin"](mid, mid, Tv, exact=True)["feasible"]:
                hi_ok = mid
            else:
                hi_out = mid
        E_min, E_max = 3.0 * lo_ok, 3.0 * hi_ok
        width = E_max - E_min
        assert E_min - 1e-3 <= ex <= E_max + 1e-3 and width < 0.02 * ex
        cal3.append({"T": Tv, "E_min": E_min, "E_max": E_max, "E_exact": ex, "width": width, "status": r_ex["status"]})
        print(f"  [Unit Test 3e 3-Mat g=0 T={Tv:3.1f}] E in [{E_min:.5f}, {E_max:.5f}] (exact={ex:.5f}, width={width:.2e}, {r_ex['status']})")

    # Unit Test 3f: 3-Mat Virial/Commutator Positivity Gate
    e_gate = build_3mat_thermal_engine(1.0, 1.0)
    r_gate = e_gate["eval_margin"](2.2, 2.04, 2.0, exact=True)
    assert (not r_gate["feasible"]) and r_gate["margin"] < -0.5, f"3-Mat virial gate failed: {r_gate}"
    vir_gate = {
        "m": 1.0, "g": 1.0, "T": 2.0, "x2": 2.2, "p2": 2.04,
        "feasible": bool(r_gate["feasible"]), "status": r_gate["status"], "margin": float(r_gate["margin"]),
    }
    print(f"  [Unit Test 3f 3-Mat Virial Gate] (2.2, 2.04) @ T=2.0: feas={vir_gate['feasible']}, status={vir_gate['status']}, margin={vir_gate['margin']:.3f}", flush=True)

    temps = [0.1, 0.5, 1.0, 2.0, 4.0]
    model_specs = [(1.0, 1.0), (0.0, 1.0)]
    tasks = [(mv, gv, Tv) for mv, gv in model_specs for Tv in temps]
    flat_res = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=6) as pool:
        futs = [pool.submit(_run_3mat_single_T, t) for t in tasks]
        for fut in concurrent.futures.as_completed(futs):
            mv, gv, nv, nf, tr = fut.result()
            dt_task = tr.pop("_task_sec", 0.0)
            tag = " [OPEN_UPPER]" if tr["x2_upper_open"] else ""
            print(
                f"  [live 3-Mat m={mv:.1f},g={gv:.0f} T={tr['T']:4.2f}] dt={dt_task:5.1f}s | "
                f"feas={tr['n_feasible_pts']}/{tr['n_ridge_pts']}{tag} | "
                f"E in [{tr['E_bounds'][0]:.4f}, {tr['E_bounds'][1]:.4f}] | "
                f"R_H in [{tr['R_H_bounds'][0]:.4f}, {tr['R_H_bounds'][1]:.4f}]",
                flush=True,
            )
            flat_res.append((mv, gv, nv, nf, tr))

    models = []
    for mv, gv in model_specs:
        sub = [item for item in flat_res if item[0] == mv and item[1] == gv]
        sub.sort(key=lambda item: item[4]["T"])
        nv, nf = sub[0][2], sub[0][3]
        rows = [item[4] for item in sub]
        n_open = sum(1 for r in rows if r["x2_upper_open"])
        if mv > 0.0:
            assert n_open == 0, f"Expected closed BMN 3-mat bounds at m={mv}, got open_upper={n_open}"

        hi_rows = [r for r in rows if r["T"] >= 1.0]
        Ts_hi = np.array([r["T"] for r in hi_rows])
        Es_mid = np.array([0.5 * (r["E_bounds"][0] + r["E_bounds"][1]) for r in hi_rows])
        Rs_mid = np.array([0.5 * (r["R_H_bounds"][0] + r["R_H_bounds"][1]) for r in hi_rows])
        Es_min = np.array([r["E_bounds"][0] for r in hi_rows])
        Rs_min = np.array([r["R_H_bounds"][0] for r in hi_rows])
        dE_dT = float(np.polyfit(Ts_hi, Es_mid, 1)[0])
        rh_pow = float(np.polyfit(np.log(Ts_hi), np.log(Rs_mid), 1)[0])
        dE_min_dT = float(np.polyfit(Ts_hi, Es_min, 1)[0])
        rh_min_pow = float(np.polyfit(np.log(Ts_hi), np.log(Rs_min), 1)[0])
        print(
            f"  [3-Mat Summary m={mv:.1f}] open={n_open}/{len(rows)} | "
            f"dE_mid/dT={dE_dT:.4f}, R_H~T^{rh_pow:.4f} | dE_min/dT={dE_min_dT:.4f}, R_H_min~T^{rh_min_pow:.4f}"
        )
        models.append(
            {
                "m": mv, "g": gv, "n_vars": nv, "n_free": nf, "n_open_upper": n_open,
                "temps": rows, "highT_dE_dT": dE_dT, "highT_RH_power": rh_pow,
                "highT_E_min_dE_dT": dE_min_dT, "highT_RH_min_power": rh_min_pow,
            }
        )
    return {"harmonic_g0_cal": cal3, "virial_gate": vir_gate, "models": models, "elapsed_sec": time.time() - t0}


def run_certified_entropy_audit(r_su2: Dict, r_3mat: Dict) -> Dict:
    """Unit Test 3d + Certified Delta S(T) & Delta(F/T) for 1-Mat, 2-Mat BFSS, 3-Mat BFSS vs SU(2)."""
    p4c = json.loads(PHASE4C_JSON.read_text())

    # Unit Test 3d: 1-Mat Harmonic g=0 exact entropy difference 0.2 -> 5.0
    cal_1m = p4c["thermal_1mat"]["harmonic_g0_cal"]
    rows_1m_g0 = [{"T": r["T"], "E_bounds": [r["E_min"], r["E_max"]]} for r in cal_1m]
    ent_1m_g0 = integrate_monotone_entropy_bounds(rows_1m_g0)

    def exact_1ho_S(T: float) -> float:
        u = 1.0 / (2.0 * T)
        return u / math.tanh(u) - math.log(2.0 * math.sinh(min(u, 300.0))) if u < 200.0 else 0.0

    dS_ex_1m = exact_1ho_S(5.0) - exact_1ho_S(0.2)
    step_last = ent_1m_g0[-1]["Delta_S_step"]
    assert step_last[0] <= dS_ex_1m <= step_last[1], f"1-Mat Harmonic Unit Test 3d failed: {dS_ex_1m} not in {step_last}"
    print(
        f"  [Unit Test 3d Certified Entropy 1-Mat g=0 T=0.2->5.0] "
        f"exact={dS_ex_1m:.5f} in step=[{step_last[0]:.5f}, {step_last[1]:.5f}] (trap_mid={ent_1m_g0[-1]['Delta_S_trap_mid']:.5f})"
    )

    out_therm: Dict = {
        "unit_test_1mat_g0": {
            "dS_exact_02_to_50": dS_ex_1m,
            "step_bounds": step_last,
            "trap_bounds": ent_1m_g0[-1]["Delta_S_trap"],
            "trap_mid": ent_1m_g0[-1]["Delta_S_trap_mid"],
            "by_T": ent_1m_g0,
        },
        "models": {},
    }

    # 2-Mat BMN m=1.0, m=0.5 (closed bounds) vs exact U(2) entropy curve
    for mv in (1.0, 0.5):
        m_p4c = next(x for x in p4c["thermal_2mat_bfss"]["models"] if abs(x["m"] - mv) < 1e-6)
        m_su2 = next(x for x in r_su2["models"] if abs(x["m"] - mv) < 1e-6)
        cert_rows = integrate_monotone_entropy_bounds(m_p4c["temps"])
        s0_u2 = m_su2["temps_6"][0]["S_U2_per_N2"]
        for cr, sr in zip(cert_rows, m_su2["temps_6"]):
            cr["Delta_S_U2_exact"] = sr["S_U2_per_N2"] - s0_u2
            cr["S_U2_abs_per_N2"] = sr["S_U2_per_N2"]
        out_therm["models"][f"2mat_m={mv:.1f}"] = cert_rows
        print(
            f"  [2-Mat m={mv:.1f} dS(0.1->4.0)] N=inf step={cert_rows[-1]['Delta_S_step']} | "
            f"trap_mid={cert_rows[-1]['Delta_S_trap_mid']:.4f} | exact_U2={cert_rows[-1]['Delta_S_U2_exact']:.4f}"
        )

    # 3-Mat BMN m=1.0
    m3_1 = next(x for x in r_3mat["models"] if x["m"] == 1.0)
    cert_3m = integrate_monotone_entropy_bounds(m3_1["temps"])
    out_therm["models"]["3mat_m=1.0"] = cert_3m
    print(
        f"  [3-Mat m=1.0 dS(0.1->4.0)] N=inf step={cert_3m[-1]['Delta_S_step']} | trap_mid={cert_3m[-1]['Delta_S_trap_mid']:.4f}"
    )
    return out_therm


def main() -> None:
    t0 = time.time()
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    print("=== [Phase 5C] Exact SU(2) ED, Certified Entropy Bounds & 3-Matrix SO(3) Thermal KMS ===")

    print("[1/3] Exact SU(2) (N=2) BFSS Exact Diagonalization across m in {1.0, 0.5, 0.0} (N_cut=36, 40)...")
    r_su2 = run_su2_exact_diagonalization()

    print("[2/3] 3-Matrix SO(3) Gauged Planar Mini-BFSS Thermal KMS Black Holes (m=1.0, 0.0)...")
    r_3mat = run_3mat_thermal_blackhole()

    print("[3/3] Certified Thermodynamic Entropy & Free-Energy Bounds via Integration by Parts...")
    r_ent = run_certified_entropy_audit(r_su2, r_3mat)

    out = {
        "su2_exact_diagonalization": r_su2,
        "thermal_3mat_bfss": r_3mat,
        "certified_entropy": r_ent,
        "elapsed_sec": time.time() - t0,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"Saved {OUT_JSON} in {out['elapsed_sec']:.2f}s")

    m3_1 = next(x for x in r_3mat["models"] if x["m"] == 1.0)
    m3_0 = next(x for x in r_3mat["models"] if x["m"] == 0.0)
    su2_m1 = next(x for x in r_su2["models"] if x["m"] == 1.0)
    log_decision(
        "Phase5C",
        "Exact SU(2) ED (N_cut=40), certified Delta S(T) & 3-Mat SO(3) thermal KMS BH",
        f"SU2_m1_E0={su2_m1['E0_U2_per_N2_T0']:.5f}_T4dS={r_ent['models']['2mat_m=1.0'][-1]['Delta_S_U2_exact']:.4f}; "
        f"3Mat_m1_open={m3_1['n_open_upper']}/5_dE={m3_1['highT_dE_dT']:.3f}_RH~T^{m3_1['highT_RH_power']:.3f}; "
        f"3Mat_m0_open={m3_0['n_open_upper']}/5_dEmin={m3_0['highT_E_min_dE_dT']:.3f}_RHmin~T^{m3_0['highT_RH_min_power']:.3f}",
        "VERIFIED",
        "Generate audited Phase 5 figures (fig14-fig16), update master_report.md & decisions.tsv, and commit Phase 5",
    )


if __name__ == "__main__":
    main()
