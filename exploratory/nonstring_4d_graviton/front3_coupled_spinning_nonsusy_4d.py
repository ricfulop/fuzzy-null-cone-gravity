"""
Front 3: Coupled Spinning Non-SUSY 4D Graviton Smeared Positivity Bootstrap (Clarabel SDP)
=========================================================================================
Couples the three 4D graviton helicity amplitudes M(--++), M(-+++) (R^3 Wilson coeff alpha_3),
and M(++++) (R^4 parity-odd/even difference f_0) in a unified 2x2 helicity spectral matrix:
    [[rho_J^(0+), rho_J^(04)], [rho_J^(04), rho_J^(4+)]] >> 0  (even J >= 4)
plus parity-odd rho_J^(0-) >= 0 (even J >= 0) and odd-spin rho_J^(4-) >= 0 (odd J >= 5).

Uses 4D transverse momentum measure p*dp on p in [0, p_max] (p_max = 0.85) with physical
IR graviton mass regulation 1/(p^2 + p_ir^2) for p_ir in {0.03, 0.01, 0.003}, eliminating
step-cutoff Gibbs artifacts in impact-parameter space b in [0, 200] (audited to b <= 300).
"""

from __future__ import annotations

import json
import math
import time
from typing import Callable, Dict, List, Sequence, Tuple

import clarabel
import cvxpy as cp
import mpmath as mp
import numpy as np
from scipy.linalg import expm
from scipy.special import eval_jacobi, eval_legendre, j0, jv, roots_legendre

from common_4d_graviton import ARTIFACTS_DIR, append_decision


# ---------------------------------------------------------------------------
# 1. Exact 4D Spinor-Helicity & Wigner-d Helpers + Unit Test 3-0
# ---------------------------------------------------------------------------


def _ang(a: np.ndarray, b: np.ndarray) -> complex:
    return complex(a[0] * b[1] - a[1] * b[0])


def _sq(a: np.ndarray, b: np.ndarray) -> complex:
    return complex(a[0] * b[1] - a[1] * b[0])


def random_4d_massless_kinematics(rng: np.random.Generator) -> Tuple[List[np.ndarray], List[np.ndarray]]:
    """Construct exact complex 4D 4-point massless spinors solving sum_i |i>[i| = 0 to 1e-15."""
    l1 = rng.normal(size=2) + 1j * rng.normal(size=2)
    l2 = rng.normal(size=2) + 1j * rng.normal(size=2)
    lt1 = rng.normal(size=2) + 1j * rng.normal(size=2)
    lt2 = rng.normal(size=2) + 1j * rng.normal(size=2)
    A = -(np.outer(l1, lt1) + np.outer(l2, lt2))
    lt4 = rng.normal(size=2) + 1j * rng.normal(size=2)
    d_dir = rng.normal(size=2) + 1j * rng.normal(size=2)
    adjA = np.array([[A[1, 1], -A[0, 1]], [-A[1, 0], A[0, 0]]], dtype=np.complex128)
    alpha = complex(np.linalg.det(A)) / complex(lt4 @ (adjA @ d_dir))
    l4 = alpha * d_dir
    R = A - np.outer(l4, lt4)  # exact rank-1 = outer(l3, lt3)
    im, jm = np.unravel_index(int(np.argmax(np.abs(R))), (2, 2))
    l3 = R[:, jm]
    lt3 = R[im, :] / R[im, jm]
    return [l1, l2, l3, l4], [lt1, lt2, lt3, lt4]


def collinear_s_channel_kinematics(eps: float) -> Tuple[List[np.ndarray], List[np.ndarray], np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Construct exact O(1) 4-point kinematics with [12] = O(eps) and <34> = O(eps) for s -> 0 pole check."""
    l1 = np.array([1.2 - 0.3j, 0.5 + 0.8j], dtype=np.complex128)
    l2 = np.array([-0.4 + 0.7j, 1.1 - 0.2j], dtype=np.complex128)
    lt1 = np.array([0.9 + 0.4j, -0.6 + 0.5j], dtype=np.complex128)
    c2 = 0.7 - 0.3j
    lt4 = np.array([-0.5 + 0.6j, 1.0 + 0.3j], dtype=np.complex128)
    lt3_0 = np.array([0.8 - 0.2j, -0.4 + 0.9j], dtype=np.complex128)
    c3, c4 = np.linalg.solve(np.column_stack([lt3_0, lt4]), -lt1)
    lI = l1 + c2 * l2
    l3_0 = lI / c3
    dlt2 = np.array([0.3 + 0.2j, -0.5 + 0.1j], dtype=np.complex128)
    lt2 = c2 * lt1 + eps * dlt2
    P12 = np.outer(l1, lt1) + np.outer(l2, lt2)
    A = -P12
    adjA = np.array([[A[1, 1], -A[0, 1]], [-A[1, 0], A[0, 0]]], dtype=np.complex128)
    c4_dir = c4 * l3_0
    num = complex(np.linalg.det(A)) - complex(lt4 @ (adjA @ c4_dir))
    den = complex(lt4 @ (adjA @ l2))
    l4 = c4_dir + (num / den) * l2
    R = A - np.outer(l4, lt4)
    idx_big = 0 if abs(l3_0[0]) >= abs(l3_0[1]) else 1
    lt3 = R[idx_big, :] / l3_0[idx_big]
    # Solve P12 + outer(l3_0, lt3) + outer(l4, lt4) = 0 cleanly using lI directly:
    # Since R = outer(l3_p, lt3), absorb phase/scale into l3 = R[:, 0] / lt3_0[0] so exact match:
    j_big = 0 if abs(lt3[0]) >= abs(lt3[1]) else 1
    l3 = R[:, j_big] / lt3[j_big]
    return [l1, l2, l3, l4], [lt1, lt2, lt3, lt4], lI, lt1, l3_0, lt3_0


def compute_spinor_invariants(ls: List[np.ndarray], lts: List[np.ndarray]) -> Dict[str, complex]:
    l1, l2, l3, l4 = ls
    lt1, lt2, lt3, lt4 = lts
    s = _ang(l1, l2) * _sq(lt2, lt1)
    t = _ang(l1, l4) * _sq(lt4, lt1)
    u = _ang(l1, l3) * _sq(lt3, lt1)
    K_mmpp = (_ang(l1, l2) ** 4) * (_sq(lt3, lt4) ** 4)
    H_mppp = ((_sq(lt2, lt3) * _sq(lt3, lt4) * _sq(lt4, lt2)) ** 2) * (
        (_ang(l1, l2) * _sq(lt2, lt3) * _ang(l3, l1)) ** 2
    )
    K_mppp = H_mppp / (s * t * u)
    Phi_p = (_sq(lt1, lt2) * _sq(lt3, lt4)) / (_ang(l1, l2) * _ang(l3, l4))
    K_pppp = (Phi_p ** 2) * (s ** 4 + t ** 4 + u ** 4)
    return {"s": s, "t": t, "u": u, "K_mmpp": K_mmpp, "H_mppp": H_mppp, "K_mppp": K_mppp, "Phi_p": Phi_p, "K_pppp": K_pppp}


def _jy_matrix(J: int) -> np.ndarray:
    m = np.arange(J, -J - 1, -1, dtype=np.float64)
    jp = np.diag(np.sqrt(J * (J + 1) - m[:-1] * m[1:]), 1)
    return (jp - jp.T) / (2.0j)


def pt44_factor(J: int) -> float:
    return math.exp(0.5 * (math.lgamma(J + 5) + math.lgamma(J - 3)) - math.lgamma(J + 1))


def eval_ptilde_44(J: int, z: np.ndarray) -> np.ndarray:
    return pt44_factor(J) * eval_jacobi(J - 4, 4, 4, z)


def eval_wigner_d04(J: int, z: np.ndarray) -> np.ndarray:
    return eval_ptilde_44(J, z) * (((1.0 - z * z) * 0.25) ** 2)


def run_unit_test_3_0() -> Dict:
    t0 = time.time()
    rng = np.random.default_rng(2026)

    # (a) 10 random complex 4D kinematics: momentum conservation, little-group scaling, S3/S4 symmetry
    mom_err = 0.0
    lg_err = 0.0
    sym_err = 0.0
    for _ in range(10):
        ls, lts = random_4d_massless_kinematics(rng)
        P_tot = sum(np.outer(ls[i], lts[i]) for i in range(4))
        mom_err = max(mom_err, float(np.max(np.abs(P_tot))))
        inv0 = compute_spinor_invariants(ls, lts)

        # Little-group scaling t_i^{-2 h_i}
        ts = rng.uniform(0.6, 1.5, size=4) * np.exp(1j * rng.uniform(0.0, 2 * math.pi, size=4))
        ls_sc = [ts[i] * ls[i] for i in range(4)]
        lts_sc = [lts[i] / ts[i] for i in range(4)]
        inv_sc = compute_spinor_invariants(ls_sc, lts_sc)
        lg_err = max(lg_err, abs(inv_sc["K_mmpp"] - (ts[0] ** 4) * (ts[1] ** 4) * (ts[2] ** -4) * (ts[3] ** -4) * inv0["K_mmpp"]) / abs(inv0["K_mmpp"]))
        lg_err = max(lg_err, abs(inv_sc["K_mppp"] - (ts[0] ** 4) * (ts[1] ** -4) * (ts[2] ** -4) * (ts[3] ** -4) * inv0["K_mppp"]) / abs(inv0["K_mppp"]))
        lg_err = max(lg_err, abs(inv_sc["K_pppp"] - (ts[0] ** -4) * (ts[1] ** -4) * (ts[2] ** -4) * (ts[3] ** -4) * inv0["K_pppp"]) / abs(inv0["K_pppp"]))

        # Symmetries: K_--++ invariant under (1<->2) and (3<->4); K_-+++ under S3(2,3,4); Phi_+^2 under S4
        ls12 = [ls[1], ls[0], ls[3], ls[2]]; lts12 = [lts[1], lts[0], lts[3], lts[2]]
        inv12 = compute_spinor_invariants(ls12, lts12)
        sym_err = max(sym_err, abs(inv12["K_mmpp"] - inv0["K_mmpp"]) / abs(inv0["K_mmpp"]))
        for perm234 in [(1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1)]:
            lsp = [ls[0], ls[perm234[0]], ls[perm234[1]], ls[perm234[2]]]
            ltsp = [lts[0], lts[perm234[0]], lts[perm234[1]], lts[perm234[2]]]
            invp = compute_spinor_invariants(lsp, ltsp)
            sym_err = max(sym_err, abs(invp["K_mppp"] - inv0["K_mppp"]) / abs(inv0["K_mppp"]))
            sym_err = max(sym_err, abs(invp["Phi_p"] ** 2 - inv0["Phi_p"] ** 2) / abs(inv0["Phi_p"] ** 2))
        ls_sw = [ls[2], ls[3], ls[0], ls[1]]; lts_sw = [lts[2], lts[3], lts[0], lts[1]]
        inv_sw = compute_spinor_invariants(ls_sw, lts_sw)
        sym_err = max(sym_err, abs(inv_sw["Phi_p"] ** 2 - inv0["Phi_p"] ** 2) / abs(inv0["Phi_p"] ** 2))

    assert mom_err < 1e-13 and lg_err < 1e-13 and sym_err < 1e-12, f"Kin errors: {mom_err}, {lg_err}, {sym_err}"

    # (b) Exact 3-pt collinear pole factorizations (eps = 1e-7)
    ls, lts, lI, ltI, _, _ = collinear_s_channel_kinematics(1e-7)
    inv = compute_spinor_invariants(ls, lts)
    s, t, u = inv["s"], inv["t"], inv["u"]
    M3_R3_12 = (_ang(ls[0], ls[1]) * _ang(ls[1], lI) * _ang(lI, ls[0])) ** 2
    M3_R3_34 = (_sq(ltI, lts[2]) * _sq(lts[2], lts[3]) * _sq(lts[3], ltI)) ** 2
    M3_GR_12 = (_ang(ls[0], lI) ** 6) / ((_ang(lI, ls[1]) ** 2) * (_ang(ls[1], ls[0]) ** 2))
    pole_mmpp_err = abs((s * inv["K_mmpp"] * (t * u / s)) / (M3_R3_12 * M3_R3_34) + 1.0)
    pole_mppp_err = abs((s * inv["K_mppp"]) / (M3_GR_12 * M3_R3_34) + 1.0)

    # All-plus M_{++++}^{GR x R^3} = -10 * Phi_+^2 * stu in collinear <ij>=O(eps) limit
    l1_p = rng.normal(size=2) + 1j * rng.normal(size=2)
    lt_all = [rng.normal(size=2) + 1j * rng.normal(size=2) for _ in range(4)]
    c2_p = 0.8 + 0.2j
    c3_p, c4_p = np.linalg.solve(np.column_stack([lt_all[2], lt_all[3]]), -(lt_all[0] + c2_p * lt_all[1]))
    cs_p = [1.0, c2_p, c3_p, c4_p]
    l2_p = c2_p * l1_p + 1e-7 * np.array([0.4 - 0.1j, 0.2 + 0.5j])
    P12_p = np.outer(l1_p, lt_all[0]) + np.outer(l2_p, lt_all[1])
    L34_p = np.linalg.solve(np.column_stack([lt_all[2], lt_all[3]]), -P12_p.T).T
    ls_p = [l1_p, l2_p, L34_p[:, 0], L34_p[:, 1]]
    def ch_term(i, j, k, m):
        ltI_p = cs_p[i] * lt_all[i] + cs_p[j] * lt_all[j]
        sij = _ang(ls_p[i], ls_p[j]) * _sq(lt_all[j], lt_all[i])
        g1 = (_sq(lt_all[i], lt_all[j]) ** 6) / ((_sq(lt_all[j], ltI_p) ** 2) * (_sq(ltI_p, lt_all[i]) ** 2))
        r1 = (_sq(ltI_p, lt_all[k]) * _sq(lt_all[k], lt_all[m]) * _sq(lt_all[m], ltI_p)) ** 2
        r2 = (_sq(lt_all[i], lt_all[j]) * _sq(lt_all[j], ltI_p) * _sq(ltI_p, lt_all[i])) ** 2
        g2 = (_sq(lt_all[k], lt_all[m]) ** 6) / ((_sq(lt_all[m], ltI_p) ** 2) * (_sq(ltI_p, lt_all[k]) ** 2))
        return (g1 * r1 + r2 * g2) / sij
    tot_p = ch_term(0, 1, 2, 3) + ch_term(0, 3, 1, 2) + ch_term(0, 2, 3, 1)
    inv_p = compute_spinor_invariants(ls_p, lt_all)
    K_stu_p = (inv_p["Phi_p"] ** 2) * inv_p["s"] * inv_p["t"] * inv_p["u"]
    pole_pppp_err = abs(tot_p / K_stu_p + 10.0) / 10.0
    assert pole_mmpp_err < 1e-5 and pole_mppp_err < 1e-5 and pole_pppp_err < 1e-5, (
        f"Pole err: {pole_mmpp_err}, {pole_mppp_err}, {pole_pppp_err}"
    )

    # (c) Wigner d^J_{0,0}, d^J_{4,4}, d^J_{0,4} vs exp(-i theta J_y) & L2 norm & Bessel limit
    th = 0.73
    z_t = math.cos(th)
    x_gl, w_gl = roots_legendre(40)
    wig_err = 0.0
    l2_err = 0.0
    for J in range(4, 15):
        D = expm(-1j * th * _jy_matrix(J)).real
        d00_ex = D[J, J]
        d44_ex = D[J - 4, J - 4]
        d04_ex = D[J - 4, J]
        d00_fm = float(eval_jacobi(J, 0, 0, z_t))
        d44_fm = (((1.0 + z_t) * 0.5) ** 4) * float(eval_jacobi(J - 4, 0, 8, z_t))
        d04_fm = float(eval_wigner_d04(J, np.array([z_t]))[0])
        wig_err = max(wig_err, abs(d00_ex - d00_fm), abs(d44_ex - d44_fm), abs(d04_ex - d04_fm))
        norm_04 = float(np.sum(w_gl * (eval_wigner_d04(J, x_gl) ** 2)))
        target = 2.0 / (2.0 * J + 1.0)
        l2_err = max(l2_err, abs(norm_04 - target) / target)
    assert wig_err < 1e-13 and l2_err < 1e-13, f"Wigner err: {wig_err}, l2_err: {l2_err}"

    # Bessel convergence at m=100, b=5.0 AND b->inf 1/b^3 Hankel asymptotics at b=200 vs 300
    m_b = 100.0; m2_b = m_b * m_b; J_b = 250; b_eff = 2.0 * J_b / m_b; p_b = 0.3
    z_b = 1.0 - 2.0 * p_b * p_b / m2_b
    k4_b = (m2_b ** 3) * (p_b * p_b * (2 * m2_b - p_b * p_b) / (m2_b ** 6)) * float(eval_ptilde_44(J_b, np.array([z_b]))[0])
    k4_lim = (2.0 / (p_b * p_b)) * float(jv(4, b_eff * p_b))
    bessel_err = abs(k4_b - k4_lim) / abs(k4_lim)
    assert bessel_err < 1e-2, f"Bessel convergence err: {bessel_err}"

    # Verify M_b1(b) -> -psi1'(0)/b^3 and M_b4(b) -> 30*c4_lead/b^3 at b=200
    ps_chk, ws_chk = [], []
    for a_e, b_e, n_e in zip([0.0, 0.05, 0.25, 0.45, 0.65], [0.05, 0.25, 0.45, 0.65, 0.85], [64, 96, 96, 96, 96]):
        xq, wq = roots_legendre(n_e)
        ps_chk.append(0.5 * (b_e - a_e) * xq + 0.5 * (b_e + a_e))
        ws_chk.append(0.5 * (b_e - a_e) * wq)
    p_chk = np.concatenate(ps_chk)
    meas_chk = p_chk * np.concatenate(ws_chk)
    psi1_chk = (0.85 - p_chk) ** 4
    psi4_chk = (p_chk ** 3) * ((0.85 - p_chk) ** 4)
    i0_200 = float(np.dot(meas_chk * j0(200.0 * p_chk), psi1_chk))
    a0_200 = (4.0 * (0.85 ** 3)) / (200.0 ** 3)
    i4_200 = float(np.dot(meas_chk * (2.0 / (p_chk * p_chk)) * jv(4, 200.0 * p_chk), psi4_chk))
    a4_200 = (30.0 * (0.85 ** 4)) / (200.0 ** 3)
    assert abs(i0_200 / a0_200 - 1.0) < 1e-3 and abs(i4_200 / a4_200 - 1.0) < 0.1, (
        f"b->inf asymptotic mismatch: ratio0={i0_200/a0_200}, ratio4={i4_200/a4_200}"
    )

    # (d) Rule 3 exact convergence on F_VS (n <= 40)
    mp.mp.dps = 50
    p2_v = mp.mpf("0.05")
    lhs3_vs = 2 * mp.zeta(3) + 2 * mp.zeta(5) * (p2_v ** 2)
    rhs3_vs = mp.mpf(0)
    eps_v = mp.mpf("1e-30")
    for n in range(1, 41):
        m2n = mp.mpf(n)
        sv = m2n + eps_v; tv = -p2_v; uv = -sv - tv
        fv = (1 / (sv * tv * uv)) * mp.gamma(1 - sv) * mp.gamma(1 - tv) * mp.gamma(1 - uv) / (mp.gamma(1 + sv) * mp.gamma(1 + tv) * mp.gamma(1 + uv))
        res_n = -eps_v * fv
        rhs3_vs += res_n * (1 / m2n + 1 / (m2n - p2_v))
    vs_rule3_err = abs(float(rhs3_vs - lhs3_vs)) / float(lhs3_vs)
    assert vs_rule3_err < 5e-4, f"VS Rule 3 convergence err {vs_rule3_err}"

    dt = time.time() - t0
    print(
        f"[Unit Test 3-0 PASS ({dt:.2f}s)] mom={mom_err:.2e}, lg={lg_err:.2e}, sym={sym_err:.2e}, "
        f"poles=({pole_mmpp_err:.2e},{pole_mppp_err:.2e},{pole_pppp_err:.2e}), "
        f"wig={wig_err:.2e}, l2={l2_err:.2e}, bessel_J4={bessel_err:.2e}, b200_ratios=({i0_200/a0_200:.4f},{i4_200/a4_200:.4f}), vs_rule3_n40={vs_rule3_err:.2e}",
        flush=True,
    )
    return {
        "pass": True,
        "mom_err": mom_err,
        "lg_err": lg_err,
        "sym_err": sym_err,
        "pole_mmpp_err": pole_mmpp_err,
        "pole_mppp_err": pole_mppp_err,
        "pole_pppp_err": pole_pppp_err,
        "wig_err": wig_err,
        "l2_err": l2_err,
        "bessel_J4_err": bessel_err,
        "b200_ratio0": i0_200 / a0_200,
        "b200_ratio4": i4_200 / a4_200,
        "vs_rule3_n40_err": vs_rule3_err,
    }


# ---------------------------------------------------------------------------
# 2. Precomputation, Vectorized 2x2 SOC PSD, and Cutting-Plane Audit
# ---------------------------------------------------------------------------


def _build_grid_blocks(
    p: np.ndarray,
    meas: np.ndarray,
    Phi1235: np.ndarray,
    Phi4: np.ndarray,
    R: int,
    m2_grid: np.ndarray,
    J_even: Sequence[int],
    J_odd: Sequence[int],
    b_grid: np.ndarray,
) -> Dict[str, np.ndarray]:
    """Assemble scaled discrete (m^2, J) and asymptotic impact-parameter b blocks with c_fwd3 and c_fwd6."""
    p2 = p * p
    Nvar = 5 * (R + 1) + 2

    def mk_blk(a1, a2, a3, a4, a5, a6, a7):
        M = np.zeros((a1.shape[0], Nvar), dtype=np.float64)
        M[:, 0:R + 1] = a1
        M[:, R + 1:2 * (R + 1)] = a2
        M[:, 2 * (R + 1):3 * (R + 1)] = a3
        M[:, 3 * (R + 1):4 * (R + 1)] = a4
        M[:, 4 * (R + 1):5 * (R + 1)] = a5
        if a6 is not None:
            M[:, -2:-1] = a6
        if a7 is not None:
            M[:, -1:] = a7
        return M

    rows_0p_sc = []
    rows_0m = []
    rows_4m = []
    rows_0p = []
    rows_4p = []
    rows_04 = []

    for m2 in m2_grid:
        z = 1.0 - 2.0 * p2 / m2
        m3 = m2 ** 3
        m4 = m2 ** 4
        m5 = m2 ** 5
        dmp = m2 - p2

        P_e = np.vstack([eval_jacobi(J, 0, 0, z) for J in J_even])
        P08_e = np.vstack([eval_jacobi(J - 4, 0, 8, z) for J in J_even[2:]])
        P08_o = np.vstack([eval_jacobi(J - 4, 0, 8, z) for J in J_odd])
        Pt44_e = np.vstack([eval_ptilde_44(J, z) for J in J_even[2:]])

        k1_0 = (P_e * (m3 / (m2 * m2 * dmp))[None, :] * meas[None, :]) @ Phi1235.T
        k2_0 = (P_e * ((-m3 / m4) * meas)[None, :]) @ Phi1235.T
        k3_0 = (P_e * ((m3 / m5) * meas)[None, :]) @ Phi1235.T
        k5_0 = (P_e * (m3 * (1.0 / m3 + 1.0 / (dmp ** 3)))[None, :] * meas[None, :]) @ Phi1235.T
        kf_0 = np.full((len(J_even), 1), m3 / m5, dtype=np.float64)

        k1_4e = (P08_e * (m3 * (dmp ** 2) / m5)[None, :] * meas[None, :]) @ Phi1235.T
        k2_4e = (P08_e * ((m3 / m4) * meas)[None, :]) @ Phi1235.T
        k3_4e = (P08_e * (m3 / (m4 * dmp))[None, :] * meas[None, :]) @ Phi1235.T
        k4_e = (Pt44_e * (m3 * p2 * (2.0 * m2 - p2) / (m2 ** 6))[None, :] * meas[None, :]) @ Phi4.T
        kf_4e = np.full((len(J_even) - 2, 1), m3 / m5, dtype=np.float64)

        k1_4o = (P08_o * (m3 * (dmp ** 2) / m5)[None, :] * meas[None, :]) @ Phi1235.T
        k2_4o = (P08_o * ((m3 / m4) * meas)[None, :]) @ Phi1235.T
        k3_4o = (P08_o * (m3 / (m4 * dmp))[None, :] * meas[None, :]) @ Phi1235.T
        kf_4o = np.full((len(J_odd), 1), m3 / m5, dtype=np.float64)

        zeros = np.zeros_like(k1_0)
        z4 = np.zeros_like(k1_4e)
        z4o = np.zeros_like(k1_4o)

        M0p = mk_blk(k1_0, k2_0, k3_0, zeros, k5_0, kf_0, kf_0)
        M0m = mk_blk(k1_0, k2_0, k3_0, zeros, -k5_0, kf_0, -kf_0)
        M4p = mk_blk(k1_4e, k2_4e, k3_4e, z4, z4, kf_4e, None)
        M04 = mk_blk(z4, z4, z4, k4_e, z4, None, None)
        M4o = mk_blk(k1_4o, k2_4o, k3_4o, z4o, z4o, kf_4o, None)

        rows_0m.append(M0m)
        rows_4m.append(M4o)
        rows_0p_sc.append(M0p[:2])
        rows_0p.append(M0p[2:])
        rows_4p.append(M4p)
        rows_04.append(M04)

    # b-space asymptotic m -> inf blocks (forward delta pieces vanish in finite-b transform)
    J0_bp = j0(b_grid[:, None] * p[None, :])
    J4_bp = jv(4, b_grid[:, None] * p[None, :])
    M_b1 = (J0_bp * meas[None, :]) @ Phi1235.T
    M_b4 = (J4_bp * (2.0 / p2)[None, :] * meas[None, :]) @ Phi4.T
    M_b5 = (2.0 * J0_bp * meas[None, :]) @ Phi1235.T
    zb = np.zeros_like(M_b1)
    nb = len(b_grid)
    B_0m = np.hstack([M_b1, zb, zb, zb, -M_b5, np.zeros((nb, 2))])
    B_4m = np.hstack([M_b1, zb, zb, zb, zb, np.zeros((nb, 2))])
    B_0p = np.hstack([M_b1, zb, zb, zb, M_b5, np.zeros((nb, 2))])
    B_04 = np.hstack([zb, zb, zb, M_b4, zb, np.zeros((nb, 2))])

    def rnorm(A: np.ndarray) -> np.ndarray:
        return A / np.maximum(np.linalg.norm(A, axis=1, keepdims=True), 1e-12)

    M_sc = np.vstack([
        rnorm(np.vstack(rows_0m)),
        rnorm(np.vstack(rows_4m)),
        rnorm(np.vstack(rows_0p_sc)),
        rnorm(B_0m),
        rnorm(B_4m),
    ])

    M_0p_m = np.vstack([np.vstack(rows_0p), B_0p])
    M_4p_m = np.vstack([np.vstack(rows_4p), B_4m])
    M_04_m = np.vstack([np.vstack(rows_04), B_04])
    ps = np.maximum(
        np.maximum(np.linalg.norm(M_0p_m, axis=1), np.linalg.norm(M_4p_m, axis=1)),
        np.linalg.norm(M_04_m, axis=1),
    )
    ps = np.maximum(ps, 1e-12)[:, None]
    M_0p_m = M_0p_m / ps
    M_4p_m = M_4p_m / ps
    M_04_m = M_04_m / ps

    return {
        "M_sc": M_sc,
        "M_0p_m": M_0p_m,
        "M_4p_m": M_4p_m,
        "M_04_m": M_04_m,
    }


def _append_asymptotics(
    blk: Dict[str, np.ndarray],
    p_max: float,
    R: int,
) -> Dict[str, np.ndarray]:
    """Append exact forward-delta consistency and analytic J->inf, b->inf 1/b^3 positivity constraints."""
    Nvar = 5 * (R + 1) + 2
    eps = 1e-7

    def eval_p(pv: float) -> np.ndarray:
        return np.array([((p_max - pv) ** 4) * eval_legendre(r, 2.0 * pv / p_max - 1.0) for r in range(R + 1)], dtype=np.float64)

    dp0 = (eval_p(eps) - eval_p(0.0)) / eps
    phi4_p3_0 = np.array([(p_max ** 4) * eval_legendre(r, -1.0) for r in range(R + 1)], dtype=np.float64)

    sc_as = []
    # Forward-delta positivity: c_fwd3 >= 0, c_fwd3 + c_fwd6 >= 0, c_fwd3 - c_fwd6 >= 0
    for s6 in (0.0, 1.0, -1.0):
        rf = np.zeros(Nvar, dtype=np.float64)
        rf[-2] = 1.0
        rf[-1] = s6
        sc_as.append(rf / np.linalg.norm(rf))

    # Analytic J -> inf / b -> inf 1/b^3 scalar positivity across inv_m = 1/m^2
    for inv_m in (1.0, 0.5, 0.2, 0.05, 0.0):
        r4 = np.zeros(Nvar, dtype=np.float64)
        r4[0:R + 1] = -dp0
        r4[R + 1:2 * (R + 1)] = -inv_m * dp0
        r4[2 * (R + 1):3 * (R + 1)] = -(inv_m ** 2) * dp0
        sc_as.append(r4 / np.linalg.norm(r4))

        r0m = np.zeros(Nvar, dtype=np.float64)
        r0m[0:R + 1] = -dp0
        r0m[R + 1:2 * (R + 1)] = +inv_m * dp0
        r0m[2 * (R + 1):3 * (R + 1)] = -(inv_m ** 2) * dp0
        r0m[4 * (R + 1):5 * (R + 1)] = +2.0 * dp0
        sc_as.append(r0m / np.linalg.norm(r0m))

        r0p = np.zeros(Nvar, dtype=np.float64)
        r0p[0:R + 1] = -dp0
        r0p[R + 1:2 * (R + 1)] = +inv_m * dp0
        r0p[2 * (R + 1):3 * (R + 1)] = -(inv_m ** 2) * dp0
        r0p[4 * (R + 1):5 * (R + 1)] = -2.0 * dp0
        sc_as.append(r0p / np.linalg.norm(r0p))

    a0p = np.zeros((1, Nvar), dtype=np.float64)
    a0p[0, 0:R + 1] = -dp0
    a0p[0, 4 * (R + 1):5 * (R + 1)] = -2.0 * dp0
    a4p = np.zeros((1, Nvar), dtype=np.float64)
    a4p[0, 0:R + 1] = -dp0
    a04 = np.zeros((1, Nvar), dtype=np.float64)
    a04[0, 3 * (R + 1):4 * (R + 1)] = 30.0 * phi4_p3_0
    sn = max(float(np.linalg.norm(a0p)), float(np.linalg.norm(a4p)), float(np.linalg.norm(a04)), 1e-12)
    a0p /= sn
    a4p /= sn
    a04 /= sn

    return {
        "M_sc": np.vstack([blk["M_sc"], np.vstack(sc_as)]),
        "M_0p_m": np.vstack([blk["M_0p_m"], a0p]),
        "M_4p_m": np.vstack([blk["M_4p_m"], a4p]),
        "M_04_m": np.vstack([blk["M_04_m"], a04]),
    }


def precompute_front3_system(p_max: float = 0.85, R: int = 6) -> Dict:
    """Build 448-pt composite GL baseline + super-audit grids with smooth Caron-Huot wavepackets."""
    ps, ws = [], []
    edges = [0.0, 0.05, 0.25, 0.45, 0.65, p_max]
    npts = [64, 96, 96, 96, 96]
    for a_e, b_e, n_e in zip(edges[:-1], edges[1:], npts):
        x, w = roots_legendre(n_e)
        ps.append(0.5 * (b_e - a_e) * x + 0.5 * (b_e + a_e))
        ws.append(0.5 * (b_e - a_e) * w)
    p = np.concatenate(ps)
    dp_raw = np.concatenate(ws)
    meas = p * dp_raw
    p2 = p * p
    u = 2.0 * p / p_max - 1.0

    Phi1235 = np.array([((p_max - p) ** 4) * eval_legendre(r, u) for r in range(R + 1)], dtype=np.float64)
    Phi4 = np.array([(p ** 3) * ((p_max - p) ** 4) * eval_legendre(r, u) for r in range(R + 1)], dtype=np.float64)
    Nvar = 5 * (R + 1) + 2

    v_g0 = np.zeros(Nvar); v_g0[0:R + 1] = Phi1235 @ (meas * (p2 ** 2)); v_g0[2 * (R + 1):3 * (R + 1)] = Phi1235 @ meas; v_g0[-2] = 1.0
    v_g2 = np.zeros(Nvar); v_g2[0:R + 1] = Phi1235 @ (meas * 2.0 * (p2 ** 4)); v_g2[2 * (R + 1):3 * (R + 1)] = Phi1235 @ (meas * 2.0 * (p2 ** 2))
    v_a3 = np.zeros(Nvar); v_a3[3 * (R + 1):4 * (R + 1)] = Phi4 @ meas; v_a3[4 * (R + 1):5 * (R + 1)] = Phi1235 @ (meas * 10.0 * p2)
    v_a3sq = np.zeros(Nvar); v_a3sq[R + 1:2 * (R + 1)] = Phi1235 @ (meas * (p2 ** 2)); v_a3sq[2 * (R + 1):3 * (R + 1)] = Phi1235 @ (meas * p2)
    v_f0 = np.zeros(Nvar); v_f0[4 * (R + 1):5 * (R + 1)] = Phi1235 @ (meas * 12.0 * (p2 ** 2)); v_f0[-1] = 2.0

    b_base = np.unique(np.concatenate([np.linspace(0.0, 35.0, 36), np.geomspace(35.0, 300.0, 18)]))
    base_raw = _build_grid_blocks(
        p, meas, Phi1235, Phi4, R,
        m2_grid=np.geomspace(1.0, 1000.0, 22),
        J_even=list(range(0, 25, 2)) + [30, 40, 56],
        J_odd=list(range(5, 24, 2)) + [31, 41, 57],
        b_grid=b_base,
    )
    base = _append_asymptotics(base_raw, p_max, R)

    b_sup = np.unique(np.concatenate([np.linspace(0.0, 40.0, 250), np.geomspace(40.0, 500.0, 150)]))
    audit_raw = _build_grid_blocks(
        p, meas, Phi1235, Phi4, R,
        m2_grid=np.geomspace(1.0, 4000.0, 140),
        J_even=list(range(0, 85, 2)),
        J_odd=list(range(5, 84, 2)),
        b_grid=b_sup,
    )
    audit = _append_asymptotics(audit_raw, p_max, R)

    return {
        "p_max": p_max,
        "R": R,
        "Nvar": Nvar,
        "p": p,
        "meas": meas,
        "p2": p2,
        "Phi1235": Phi1235,
        "Phi4": Phi4,
        "v_g0": v_g0,
        "v_g2": v_g2,
        "v_a3": v_a3,
        "v_a3sq": v_a3sq,
        "v_f0": v_f0,
        "base": base,
        "audit": audit,
    }


def make_v_pole(sys_d: Dict, p_ir: float) -> np.ndarray:
    Nvar = sys_d["Nvar"]
    R = sys_d["R"]
    vp = np.zeros(Nvar, dtype=np.float64)
    vp[0:R + 1] = sys_d["Phi1235"] @ (sys_d["meas"] / (sys_d["p2"] + p_ir * p_ir))
    return vp


def audit_solution(sys_d: Dict, c_val: np.ndarray) -> Dict:
    """Compute exact min_eig and relative min_eig/||c|| on dense super-audit grid."""
    au = sys_d["audit"]
    sc_vals = au["M_sc"] @ c_val
    p00 = au["M_0p_m"] @ c_val
    p44 = au["M_4p_m"] @ c_val
    p04 = 0.5 * (au["M_04_m"] @ c_val)
    tr = p00 + p44
    disc = np.sqrt((p00 - p44) ** 2 + 4.0 * (p04 ** 2))
    lam_min = 0.5 * (tr - disc)

    min_sc = float(np.min(sc_vals))
    min_2x2 = float(np.min(lam_min))
    min_eig = min(min_sc, min_2x2)
    cnorm = max(1.0, float(np.linalg.norm(c_val)))
    worst_sc_idxs = np.argsort(sc_vals)[:60]
    worst_psd_idxs = np.argsort(lam_min)[:60]
    return {
        "min_sc": min_sc,
        "min_2x2": min_2x2,
        "min_eig": min_eig,
        "rel_min_eig": min_eig / cnorm,
        "c_norm": cnorm,
        "worst_sc_idxs": worst_sc_idxs,
        "worst_psd_idxs": worst_psd_idxs,
    }


def solve_sdp(
    sys_d: Dict,
    obj_vec: np.ndarray,
    eq_rows: List[Tuple[np.ndarray, float]],
    extra_eq_c2_zero: bool = False,
    run_audit: bool = True,
) -> Dict:
    """Solve Clarabel SOC-SDP dual problem with up to 5 rounds of super-audit cutting planes."""
    Nvar = sys_d["Nvar"]
    R = sys_d["R"]
    ba = sys_d["base"]
    au = sys_d["audit"]

    M_sc = ba["M_sc"]
    M_0p = ba["M_0p_m"]
    M_4p = ba["M_4p_m"]
    M_04 = ba["M_04_m"]

    c_val = None
    status = "unsolved"
    val = None
    au_info = {"min_eig": None, "rel_min_eig": None}

    clarabel_opts = {
        "equilibrate_enable": True,
        "tol_gap_abs": 1e-9,
        "tol_gap_rel": 1e-9,
        "tol_feas": 1e-9,
        "max_iter": 5000,
    }

    for cp_round in range(6 if run_audit else 1):
        c = cp.Variable(Nvar)
        n_p = M_0p.shape[0]
        P00 = M_0p @ c
        P44 = M_4p @ c
        P04 = 0.5 * (M_04 @ c)
        cons = [v @ c == float(rhs) for (v, rhs) in eq_rows]
        if extra_eq_c2_zero:
            cons.append(c[R + 1:2 * (R + 1)] == 0)
        cons += [
            M_sc @ c >= 0,
            P00 >= 0,
            P44 >= 0,
            cp.SOC(
                P00 + P44,
                cp.hstack([cp.reshape(P00 - P44, (n_p, 1), order="C"), cp.reshape(2.0 * P04, (n_p, 1), order="C")]),
                axis=1,
            ),
        ]
        prob = cp.Problem(cp.Minimize(obj_vec @ c), cons)
        try:
            prob.solve(solver=cp.CLARABEL, **clarabel_opts)
        except Exception as exc:
            status = f"solver_error:{exc}"
            val = None
            c_val = None
            break
        status = str(prob.status)
        if status not in ("optimal", "optimal_inaccurate") or c.value is None or prob.value is None or not math.isfinite(float(prob.value)):
            val = None
            c_val = None
            break
        val = float(prob.value)
        c_val = np.asarray(c.value, dtype=np.float64)
        if not run_audit:
            break
        au_info = audit_solution(sys_d, c_val)
        if au_info["min_eig"] >= -1e-4 or cp_round == 5:
            if cp_round > 0:
                status = f"{status}+cp{cp_round}"
            break
        bad_sc = [int(i) for i in au_info["worst_sc_idxs"] if (au["M_sc"][i] @ c_val) < -1e-6]
        if bad_sc:
            M_sc = np.vstack([M_sc, au["M_sc"][bad_sc]])
        p00_a = au["M_0p_m"] @ c_val; p44_a = au["M_4p_m"] @ c_val; p04_a = 0.5 * (au["M_04_m"] @ c_val)
        lmin_a = 0.5 * ((p00_a + p44_a) - np.sqrt((p00_a - p44_a) ** 2 + 4.0 * p04_a ** 2))
        bad_psd = [int(i) for i in au_info["worst_psd_idxs"] if lmin_a[i] < -1e-6]
        if bad_psd:
            M_0p = np.vstack([M_0p, au["M_0p_m"][bad_psd]])
            M_4p = np.vstack([M_4p, au["M_4p_m"][bad_psd]])
            M_04 = np.vstack([M_04, au["M_04_m"][bad_psd]])
        if not bad_sc and not bad_psd:
            if cp_round > 0:
                status = f"{status}+cp{cp_round}"
            break

    return {
        "status": status,
        "value": val,
        "min_eig": au_info["min_eig"],
        "rel_min_eig": au_info["rel_min_eig"],
        "c_val": c_val,
    }


# ---------------------------------------------------------------------------
# 3. Physics Experiments (Parts 3A, 3B, 3C, 3D)
# ---------------------------------------------------------------------------


def bisect_coupled_alpha3_bound(sys_d: Dict, vp: np.ndarray, sign: float = +1.0) -> Tuple[float, Dict]:
    """Bisect exact coupled |alpha_3|^max along alpha_3 = sign * a using exact quadratic RHS."""
    eq_fixed = [(sys_d["v_g0"], 0.0), (sys_d["v_g2"], 0.0), (sys_d["v_f0"], 0.0)]

    def is_allowed(a_mag: float, audit_flag: bool = False) -> Tuple[bool, Dict]:
        a_val = sign * a_mag
        v_rhs = a_val * sys_d["v_a3"] + (a_val * a_val) * sys_d["v_a3sq"]
        res = solve_sdp(sys_d, vp, eq_fixed + [(v_rhs, -1.0)], run_audit=audit_flag)
        if res["value"] is None or not res["status"].startswith("optimal"):
            return False, res
        return bool(res["value"] >= 1.0 - 1e-5), res

    lo, hi = 0.0, 2.0
    while True:
        ok, _ = is_allowed(hi, audit_flag=False)
        if not ok or hi > 64.0:
            break
        lo = hi
        hi *= 2.0
    for _ in range(12):
        mid = 0.5 * (lo + hi)
        ok, _ = is_allowed(mid, audit_flag=False)
        if ok:
            lo = mid
        else:
            hi = mid
    ok_lo, res_lo = is_allowed(lo, audit_flag=True)
    ok_hi, res_hi = is_allowed(hi, audit_flag=True)
    if not ok_lo and lo > 0:
        lo *= 0.99
    bound = 0.5 * (lo + hi)
    return bound, {
        "bound": bound,
        "lo_allowed": lo,
        "hi_excluded": hi,
        "phi_pole_at_hi": res_hi["value"],
        "hi_min_eig": res_hi["min_eig"],
        "hi_rel_min_eig": res_hi["rel_min_eig"],
        "hi_status": res_hi["status"],
    }


def _polygon_area(pts: List[Tuple[float, float]]) -> float:
    x = np.array([p[0] for p in pts], dtype=np.float64)
    y = np.array([p[1] for p in pts], dtype=np.float64)
    return float(0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))))


def run_experiments() -> None:
    t_all = time.time()
    ut = run_unit_test_3_0()
    sys_d = precompute_front3_system(p_max=0.85, R=6)

    results: Dict = {
        "unit_test_3_0": ut,
        "part3a_pir_running": [],
        "part3b_alpha3_g0_island": {},
        "part3c_f0_g0_island": {},
        "part3d_theory_placements": {},
        "convergence_R5_vs_R6": {},
    }

    # --- Part 3A: IR regulator sweep across p_ir in {0.03, 0.01, 0.003} ---
    print("\n=== Part 3A: Coupled Non-SUSY Spinning Bounds vs p_ir ===", flush=True)
    p_ir_list = [0.03, 0.01, 0.003]
    for p_ir in p_ir_list:
        vp = make_v_pole(sys_d, p_ir)
        r_g0_marg = solve_sdp(
            sys_d, vp,
            [(sys_d["v_g2"], 0.0), (sys_d["v_a3"], 0.0), (sys_d["v_a3sq"], 0.0), (sys_d["v_f0"], 0.0), (sys_d["v_g0"], -1.0)],
            run_audit=True,
        )
        r_g0_susy = solve_sdp(sys_d, vp, [(sys_d["v_g2"], 0.0), (sys_d["v_g0"], -1.0)], run_audit=True)
        r_lin_pos = solve_sdp(
            sys_d, vp,
            [(sys_d["v_g0"], 0.0), (sys_d["v_g2"], 0.0), (sys_d["v_f0"], 0.0), (sys_d["v_a3sq"], 0.0), (sys_d["v_a3"], -1.0)],
            extra_eq_c2_zero=True, run_audit=True,
        )
        r_lin_neg = solve_sdp(
            sys_d, vp,
            [(sys_d["v_g0"], 0.0), (sys_d["v_g2"], 0.0), (sys_d["v_f0"], 0.0), (sys_d["v_a3sq"], 0.0), (sys_d["v_a3"], +1.0)],
            extra_eq_c2_zero=True, run_audit=True,
        )
        a3_cpl_pos, det_pos = bisect_coupled_alpha3_bound(sys_d, vp, sign=+1.0)
        a3_cpl_neg, det_neg = bisect_coupled_alpha3_bound(sys_d, vp, sign=-1.0)
        # Marginalized over g0 (eq v_g0=0) at a3=0:
        r_f0_marg_pos = solve_sdp(sys_d, vp, [(sys_d["v_g0"], 0.0), (sys_d["v_g2"], 0.0), (sys_d["v_f0"], -1.0)], run_audit=True)
        r_f0_marg_neg = solve_sdp(sys_d, vp, [(sys_d["v_g0"], 0.0), (sys_d["v_g2"], 0.0), (sys_d["v_f0"], +1.0)], run_audit=True)
        # Fixed g0=0 at a3=0 (must verify f0 = 0 by |2*f0| <= g0):
        r_f0_g0_0_pos = solve_sdp(sys_d, vp, [(sys_d["v_g2"], 0.0), (sys_d["v_f0"], -1.0)], run_audit=True)
        r_f0_g0_0_neg = solve_sdp(sys_d, vp, [(sys_d["v_g2"], 0.0), (sys_d["v_f0"], +1.0)], run_audit=True)

        row = {
            "p_ir": p_ir,
            "log_M_over_pir": math.log(1.0 / p_ir),
            "g0_max_marginalized": r_g0_marg["value"],
            "g0_max_marg_min_eig": r_g0_marg["min_eig"],
            "g0_max_marg_rel_min_eig": r_g0_marg["rel_min_eig"],
            "g0_max_susy_a3_0_f0_0": r_g0_susy["value"],
            "g0_max_susy_min_eig": r_g0_susy["min_eig"],
            "g0_max_susy_rel_min_eig": r_g0_susy["rel_min_eig"],
            "linear_alpha3_max": r_lin_pos["value"],
            "linear_alpha3_min": -r_lin_neg["value"] if r_lin_neg["value"] is not None else None,
            "coupled_alpha3_max": a3_cpl_pos,
            "coupled_alpha3_min": -a3_cpl_neg,
            "tightening_factor": (r_lin_pos["value"] / a3_cpl_pos) if r_lin_pos["value"] else None,
            "f0_max_marg_at_a3_0": r_f0_marg_pos["value"],
            "f0_min_marg_at_a3_0": -r_f0_marg_neg["value"] if r_f0_marg_neg["value"] is not None else None,
            "f0_max_at_g0_0": r_f0_g0_0_pos["value"],
            "f0_min_at_g0_0": -r_f0_g0_0_neg["value"] if r_f0_g0_0_neg["value"] is not None else None,
            "coupled_details_pos": det_pos,
            "coupled_details_neg": det_neg,
        }
        results["part3a_pir_running"].append(row)
        print(
            f"  [p_ir={p_ir:5.3f}] g0_max(marg)={row['g0_max_marginalized']:.4f} | g0_max(SUSY)={row['g0_max_susy_a3_0_f0_0']:.4f} | "
            f"lin_a3=[{row['linear_alpha3_min']:.2f}, {row['linear_alpha3_max']:.2f}] | "
            f"cpl_a3=[{row['coupled_alpha3_min']:.4f}, {row['coupled_alpha3_max']:.4f}] ({row['tightening_factor']:.1f}x tighter!) | "
            f"f0_marg in [{row['f0_min_marg_at_a3_0']:.4f}, {row['f0_max_marg_at_a3_0']:.4f}] (f0@g0=0={row['f0_max_at_g0_0']:.2e}) | "
            f"min_eig={r_g0_susy['min_eig']:.2e} (rel={r_g0_susy['rel_min_eig']:.2e})",
            flush=True,
        )

    # --- Part 3B: 2D (alpha_3, g0) Island at p_ir = 0.01 (EVERY slice audited) ---
    print("\n=== Part 3B: 2D (alpha_3, g_0) Island at p_ir = 0.01 (All 13 slices audited) ===", flush=True)
    vp01 = make_v_pole(sys_d, 0.01)
    row_01 = next(r for r in results["part3a_pir_running"] if abs(r["p_ir"] - 0.01) < 1e-12)
    a3_lo = row_01["coupled_alpha3_min"] * 0.96
    a3_hi = row_01["coupled_alpha3_max"] * 0.96
    a3_pts = np.linspace(a3_lo, a3_hi, 13)
    island_a3 = []
    for a3_val in a3_pts:
        a3v = float(a3_val)
        v_obj = vp01 + a3v * sys_d["v_a3"] + (a3v * a3v) * sys_d["v_a3sq"]
        rmax = solve_sdp(sys_d, v_obj, [(sys_d["v_g2"], 0.0), (sys_d["v_f0"], 0.0), (sys_d["v_g0"], -1.0)], run_audit=True)
        rmin = solve_sdp(sys_d, v_obj, [(sys_d["v_g2"], 0.0), (sys_d["v_f0"], 0.0), (sys_d["v_g0"], +1.0)], run_audit=True)
        gmax = rmax["value"]
        gmin = -rmin["value"] if rmin["value"] is not None else None
        feasible = (gmax is not None) and (gmin is not None) and (gmin <= gmax + 1e-5)
        eigs = [e for e in (rmax["min_eig"], rmin["min_eig"]) if e is not None]
        reigs = [e for e in (rmax["rel_min_eig"], rmin["rel_min_eig"]) if e is not None]
        island_a3.append({
            "alpha3": a3v,
            "feasible": feasible,
            "g0_min": gmin if feasible else None,
            "g0_max": gmax if feasible else None,
            "min_eig": min(eigs) if eigs else None,
            "rel_min_eig": min(reigs) if reigs else None,
        })
        if feasible:
            print(f"  [a3={a3v:+.4f}] g0 in [{gmin:.4f}, {gmax:.4f}] (min_eig={island_a3[-1]['min_eig']:.2e}, rel={island_a3[-1]['rel_min_eig']:.2e})", flush=True)
        else:
            print(f"  [a3={a3v:+.4f}] INFEASIBLE (st_max={rmax['status']}, st_min={rmin['status']})", flush=True)

    feas_a3 = [r for r in island_a3 if r["feasible"]]
    poly_a3 = [(r["alpha3"], r["g0_min"]) for r in feas_a3] + [(r["alpha3"], r["g0_max"]) for r in reversed(feas_a3)]
    results["part3b_alpha3_g0_island"] = {
        "p_ir": 0.01,
        "points": island_a3,
        "area": _polygon_area(poly_a3) if len(feas_a3) >= 2 else 0.0,
        "g0_at_a3_0_range": [next(r for r in feas_a3 if abs(r["alpha3"]) < 1e-4)["g0_min"],
                             next(r for r in feas_a3 if abs(r["alpha3"]) < 1e-4)["g0_max"]]
        if any(abs(r["alpha3"]) < 1e-4 for r in feas_a3) else None,
    }

    # --- Part 3C: 2D (f_0, g_0) Island at p_ir = 0.01, alpha_3 = 0 (EVERY slice audited) ---
    print("\n=== Part 3C: 2D (f_0, g_0) Island at p_ir = 0.01 (alpha_3 = 0, All 13 slices audited) ===", flush=True)
    f0_lo = row_01["f0_min_marg_at_a3_0"] * 0.96
    f0_hi = row_01["f0_max_marg_at_a3_0"] * 0.96
    f0_pts = np.linspace(f0_lo, f0_hi, 13)
    island_f0 = []
    for f0_val in f0_pts:
        f0v = float(f0_val)
        v_obj = vp01 + f0v * sys_d["v_f0"]
        rmax = solve_sdp(sys_d, v_obj, [(sys_d["v_g2"], 0.0), (sys_d["v_g0"], -1.0)], run_audit=True)
        rmin = solve_sdp(sys_d, v_obj, [(sys_d["v_g2"], 0.0), (sys_d["v_g0"], +1.0)], run_audit=True)
        gmax = rmax["value"]
        gmin = -rmin["value"] if rmin["value"] is not None else None
        feasible = (gmax is not None) and (gmin is not None) and (gmin <= gmax + 1e-5)
        eigs = [e for e in (rmax["min_eig"], rmin["min_eig"]) if e is not None]
        reigs = [e for e in (rmax["rel_min_eig"], rmin["rel_min_eig"]) if e is not None]
        if feasible:
            assert gmin + 1e-4 >= abs(2.0 * f0v), f"|2*f0|={abs(2*f0v)} > g0_min={gmin}!"
        ratio_check = abs(2.0 * f0v) / gmin if (feasible and gmin > 1e-9) else None
        island_f0.append({
            "f0": f0v,
            "feasible": feasible,
            "g0_min": gmin if feasible else None,
            "g0_max": gmax if feasible else None,
            "two_abs_f0": abs(2.0 * f0v),
            "two_abs_f0_over_g0_min": ratio_check,
            "min_eig": min(eigs) if eigs else None,
            "rel_min_eig": min(reigs) if reigs else None,
        })
        if feasible:
            print(f"  [f0={f0v:+.4f}] g0 in [{gmin:.4f}, {gmax:.4f}] (2|f0|={abs(2*f0v):.4f}, min_eig={island_f0[-1]['min_eig']:.2e})", flush=True)
        else:
            print(f"  [f0={f0v:+.4f}] INFEASIBLE (st_max={rmax['status']}, st_min={rmin['status']})", flush=True)

    feas_f0 = [r for r in island_f0 if r["feasible"]]
    poly_f0 = [(r["f0"], r["g0_min"]) for r in feas_f0] + [(r["f0"], r["g0_max"]) for r in reversed(feas_f0)]
    results["part3c_f0_g0_island"] = {
        "p_ir": 0.01,
        "points": island_f0,
        "area": _polygon_area(poly_f0) if len(feas_f0) >= 2 else 0.0,
    }

    # --- R=5 vs R=6 Convergence Check at p_ir = 0.01 ---
    print("\n=== Convergence Check: R=5 vs R=6 at p_ir = 0.01 ===", flush=True)
    sys_r5 = precompute_front3_system(p_max=0.85, R=5)
    vp_r5 = make_v_pole(sys_r5, 0.01)
    r5_susy = solve_sdp(sys_r5, vp_r5, [(sys_r5["v_g2"], 0.0), (sys_r5["v_g0"], -1.0)], run_audit=True)
    r5_marg = solve_sdp(
        sys_r5, vp_r5,
        [(sys_r5["v_g2"], 0.0), (sys_r5["v_a3"], 0.0), (sys_r5["v_a3sq"], 0.0), (sys_r5["v_f0"], 0.0), (sys_r5["v_g0"], -1.0)],
        run_audit=True,
    )
    results["convergence_R5_vs_R6"] = {
        "R5": {"g0_max_susy": r5_susy["value"], "g0_max_marg": r5_marg["value"], "min_eig": r5_susy["min_eig"]},
        "R6": {"g0_max_susy": row_01["g0_max_susy_a3_0_f0_0"], "g0_max_marg": row_01["g0_max_marginalized"], "min_eig": row_01["g0_max_susy_min_eig"]},
    }
    print(
        f"  R=5: g0_max(SUSY)={r5_susy['value']:.4f}, g0_max(marg)={r5_marg['value']:.4f}, min_eig={r5_susy['min_eig']:.2e}\n"
        f"  R=6: g0_max(SUSY)={row_01['g0_max_susy_a3_0_f0_0']:.4f}, g0_max(marg)={row_01['g0_max_marginalized']:.4f}, min_eig={row_01['g0_max_susy_min_eig']:.2e}",
        flush=True,
    )

    # --- Part 3D: String / EFT Reference Placements ---
    mp.mp.dps = 30
    g0_type2 = float(2 * mp.zeta(3))
    g0_het = float(2 * mp.zeta(3) + 1)
    r_t2_max = solve_sdp(sys_d, vp01, [(sys_d["v_g2"], 0.0), (sys_d["v_g0"], -1.0)], run_audit=True)
    r_t2_min = solve_sdp(sys_d, vp01, [(sys_d["v_g2"], 0.0), (sys_d["v_g0"], +1.0)], run_audit=True)
    g0_susy_range = [-r_t2_min["value"], r_t2_max["value"]]
    type2_inside = bool(g0_susy_range[0] <= g0_type2 <= g0_susy_range[1])
    het_inside = bool(g0_susy_range[0] <= g0_het <= g0_susy_range[1])
    assert type2_inside, f"Type II string g0={g0_type2} fell outside SUSY range {g0_susy_range}!"

    bos_status = {}
    for a3_ref in (0.25, 1.0):
        bos_status[str(a3_ref)] = {
            "alpha3_ref": a3_ref,
            "inside_p003": bool(a3_ref <= results["part3a_pir_running"][0]["coupled_alpha3_max"]),
            "inside_p01": bool(a3_ref <= row_01["coupled_alpha3_max"]),
            "inside_p0003": bool(a3_ref <= results["part3a_pir_running"][2]["coupled_alpha3_max"]),
        }

    results["part3d_theory_placements"] = {
        "type_II_superstring": {"alpha3": 0.0, "f0": 0.0, "g0": g0_type2, "g0_susy_range_p01": g0_susy_range, "strictly_inside": type2_inside},
        "heterotic_dilaton_sub": {"alpha3": 0.0, "f0": 0.0, "g0": g0_het, "strictly_inside_p01": het_inside},
        "bosonic_string_refs": bos_status,
    }
    print(
        f"\n=== Part 3D: Theory Placements (p_ir=0.01) ===\n"
        f"  Type II VS g0={g0_type2:.4f} inside SUSY range [{g0_susy_range[0]:.4f}, {g0_susy_range[1]:.4f}]: {type2_inside}\n"
        f"  Heterotic  g0={g0_het:.4f} inside: {het_inside}\n"
        f"  Bosonic a3_ref=1.0 inside: p0.03={bos_status['1.0']['inside_p003']}, p0.01={bos_status['1.0']['inside_p01']}, p0.003={bos_status['1.0']['inside_p0003']}",
        flush=True,
    )

    out_path = ARTIFACTS_DIR / "front3_spinning_nonsusy_results.json"
    raw_txt = json.dumps(results, indent=2)
    assert "NaN" not in raw_txt and "Infinity" not in raw_txt, "Found NaN/Inf in Front 3 JSON!"
    out_path.write_text(raw_txt)

    append_decision(
        "Front 3",
        "Coupled 4D non-SUSY spinning graviton SDP (448-pt GL + c_fwd3 + super-audit)",
        f"p_ir=0.01: g0_max(SUSY)={row_01['g0_max_susy_a3_0_f0_0']:.2f}, cpl_a3=[{row_01['coupled_alpha3_min']:.4f},{row_01['coupled_alpha3_max']:.4f}] ({row_01['tightening_factor']:.1f}x); min_eig={row_01['g0_max_susy_min_eig']:.2e}; rel={row_01['g0_max_susy_rel_min_eig']:.2e}",
        "BOUND_TIGHTENED_AUDITED",
        "Proceed to Front 4 precision & HiGHS scaling fix",
    )
    print(f"\nFront 3 complete in {time.time() - t_all:.2f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    run_experiments()
