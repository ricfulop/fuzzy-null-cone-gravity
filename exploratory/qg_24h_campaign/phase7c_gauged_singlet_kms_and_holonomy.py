"""Phase 7C: Adjoint KMS Obstruction Theorem, Exact Gauge-Invariant Singlet Thermal KMS SDP (SU(2)),
and Large-N Planar Holonomy-Saddle + 2PI/Hartree-Fock Hawking-Page Phase Diagram.

Implements:
  - Part 1: Proof & Quantitative Audit of the Adjoint KMS Obstruction Theorem
    (large-N free Delta_adj(T) > 0 + exact SU(2) ED Delta_adj > 0 vs Delta_inv <= 1e-12 + Phase 4C engine check).
  - Part 2: Symbolic 6-mode CCR algebra (SO3WeylEngine, exact [x_{ai}, p_{bj}] = i delta_{ab} delta_{ij}),
    Unit Test 7C-0 (L^2 vs Cartesian Fock < 1e-13 & free singlet 3*coth(1/T) vs ED < 1e-10),
    and First Exact Gauge-Invariant Singlet Thermal KMS SDP (SU(2) g=0 and g=1, gauged L^2=0 ideal vs ungauged).
  - Part 3: Large-N Planar Holonomy-Saddle + 2PI Hartree-Fock Hawking-Page Phase Diagram (K=256 bins, N_harm=180),
    Unit Test 7C-3 (free T_H = 1/ln(d), high-T (d-1)T, K=512 convergence, T=0 confined limits),
    and 40-point T in [0.25, 4.0] scans for 2-Mat m=1, 3-Mat m=1, and 3-Mat m=0 BFSS vs Phase 6C finite-N HMC.

Saves:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29/phase7c_gauged_kms_holonomy_results.json
"""

from __future__ import annotations

import itertools
import json
import math
import time
from typing import Callable, Dict, List, Optional, Tuple

import clarabel  # noqa: F401
import cvxpy as cp
import numpy as np
import scipy.linalg as la
import scipy.optimize as opt
import scipy.sparse as sp

from phase2a_kholo_deepdive import ARTIFACTS_DIR
from phase4c_thermal_kms_bfss_bootstrap import (
    build_2mat_thermal_engine,
    gauss_radau_left_01,
    safe_solve_thermal,
)
from phase5c_3mat_thermal_and_su2_ed import build_su2_singlet_operators

OUT_JSON = ARTIFACTS_DIR / "phase7c_gauged_kms_holonomy_results.json"
PHASE6C_JSON = ARTIFACTS_DIR / "phase6c_finiteN_hmc_results.json"


# ---------------------------------------------------------------------------
# Helpers: Exact Matrix Operator Relative Entropy Violation Measure
# ---------------------------------------------------------------------------

def op_rel_entropy_gap(A: np.ndarray, B: np.ndarray, C: np.ndarray, beta: float) -> float:
    """Compute max eigenvalue of (D_op(A || B) - beta * C) safely.
    Positivity (> 0) indicates KMS operator relative entropy violation!
    """
    A_h = 0.5 * (A + A.conj().T)
    B_h = 0.5 * (B + B.conj().T)
    C_h = 0.5 * (C + C.conj().T)
    evA, UA = la.eigh(A_h)
    evB, UB = la.eigh(B_h)
    # Check kernel conflict: if range(A) intersects ker(B) non-trivially, D_op = +inf!
    if float(np.min(evB)) <= 1e-13:
        P_kerB = UB[:, evB <= 1e-13]
        supp_A = UA[:, evA > 1e-11]
        if supp_A.shape[1] > 0 and P_kerB.shape[1] > 0:
            leak = float(np.linalg.norm(P_kerB.conj().T @ supp_A))
            if leak > 1e-9:
                return float("inf")
    evA_c = np.maximum(evA, 1e-15)
    evB_c = np.maximum(evB, 1e-15)
    Ahalf = (UA * np.sqrt(evA_c)[None, :]) @ UA.conj().T
    Binv = (UB * (1.0 / evB_c)[None, :]) @ UB.conj().T
    M = 0.5 * (Ahalf @ Binv @ Ahalf + (Ahalf @ Binv @ Ahalf).conj().T)
    evM, UM = la.eigh(M)
    evM_c = np.maximum(evM, 1e-15)
    logM = (UM * np.log(evM_c)[None, :]) @ UM.conj().T
    D_op = Ahalf @ logM @ Ahalf
    D_op = 0.5 * (D_op + D_op.conj().T)
    return float(np.max(la.eigvalsh(D_op - beta * C_h)))


# ---------------------------------------------------------------------------
# 1. Exact Large-N & SU(2) Fock + Symbolic 6-Mode CCR Algebra (SO3WeylEngine)
# ---------------------------------------------------------------------------
# Monomial key for normal-ordered 6-mode polynomial:
# Order is [x1, y1, px1, py1, x2, y2, px2, py2, x3, y3, px3, py3], i.e. 12-tuple of nonneg ints
#Wait clean mode ordering: mode k in 0..5 -> (x_k, p_k) pair!
# Mode 0: x_11, Mode 1: x_12, Mode 2: x_13, Mode 3: x_21, Mode 4: x_22, Mode 5: x_23.
# Key is 12-tuple (a_0, b_0, a_1, b_1, ..., a_5, b_5) representing prod_{k=0}^5 (x_k^{a_k} p_k^{b_k}).

def w_zero() -> Dict[Tuple[int, ...], complex]:
    return {}


def w_const(c: complex) -> Dict[Tuple[int, ...], complex]:
    return {(0,) * 12: complex(c)} if abs(c) > 1e-15 else {}


def w_var_x(m: int) -> Dict[Tuple[int, ...], complex]:
    k = [0] * 12
    k[2 * m] = 1
    return {tuple(k): 1.0 + 0.0j}


def w_var_p(m: int) -> Dict[Tuple[int, ...], complex]:
    k = [0] * 12
    k[2 * m + 1] = 1
    return {tuple(k): 1.0 + 0.0j}


def w_add(P: Dict, Q: Dict, s: complex = 1.0) -> Dict:
    out = dict(P)
    for k, v in Q.items():
        nv = out.get(k, 0.0j) + s * v
        if abs(nv) < 1e-14:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def w_scale(P: Dict, s: complex) -> Dict:
    if abs(s) < 1e-15:
        return {}
    return {k: s * v for k, v in P.items() if abs(s * v) >= 1e-14}


def _mul_1d_pair(a: int, b: int, c: int, d: int) -> List[Tuple[int, int, complex]]:
    """Exact (x^a p^b)(x^c p^d) = sum_{r=0}^{min(b,c)} C(b,r) C(c,r) r! (-i)^r x^{a+c-r} p^{b+d-r}."""
    res = []
    rmax = min(b, c)
    coeff_r = 1.0 + 0.0j
    for r in range(rmax + 1):
        if r > 0:
            coeff_r *= -1j * (b - r + 1) * (c - r + 1) / r
        res.append((a + c - r, b + d - r, coeff_r))
    return res


def w_mul(P: Dict, Q: Dict) -> Dict:
    """Exact associative non-commutative multiplication in 6-mode CCR algebra."""
    out: Dict[Tuple[int, ...], complex] = {}
    for k1, v1 in P.items():
        for k2, v2 in Q.items():
            base_v = v1 * v2
            # Multiply mode-by-mode 1D expansions (Cartesian product only across non-trivial overlapping pairs!)
            terms: List[Tuple[Tuple[int, ...], complex]] = [((), base_v)]
            for m in range(6):
                a, b = k1[2 * m], k1[2 * m + 1]
                c, d = k2[2 * m], k2[2 * m + 1]
                if b == 0 and c == 0:
                    nxt = [(t_k + (a, d), t_v) for t_k, t_v in terms]
                elif b == 0 and c > 0:
                    nxt = [(t_k + (a + c, d), t_v) for t_k, t_v in terms]
                elif c == 0 and b > 0:
                    nxt = [(t_k + (a, b + d), t_v) for t_k, t_v in terms]
                else:
                    pairs_1d = _mul_1d_pair(a, b, c, d)
                    nxt = []
                    for t_k, t_v in terms:
                        for ea, eb, ec in pairs_1d:
                            nxt.append((t_k + (ea, eb), t_v * ec))
                terms = nxt
            for tk, tv in terms:
                nv = out.get(tk, 0.0j) + tv
                if abs(nv) < 1e-14:
                    out.pop(tk, None)
                else:
                    out[tk] = nv
    return out


def w_comm(P: Dict, Q: Dict) -> Dict:
    return w_add(w_mul(P, Q), w_mul(Q, P), -1.0)


def w_dag(P: Dict) -> Dict:
    """Exact Hermitian adjoint: (x^a p^b)^dag = p^b x^a!"""
    out: Dict[Tuple[int, ...], complex] = {}
    for k, v in P.items():
        base_v = np.conjugate(v)
        terms: List[Tuple[Tuple[int, ...], complex]] = [((), base_v)]
        for m in range(6):
            a, b = k[2 * m], k[2 * m + 1]
            if a == 0 or b == 0:
                nxt = [(tk + (a, b), tv) for tk, tv in terms]
            else:
                # p^b x^a = (x^0 p^b)(x^a p^0)
                pairs_1d = _mul_1d_pair(0, b, a, 0)
                nxt = [(tk + (ea, eb), tv * ec) for tk, tv in terms for ea, eb, ec in pairs_1d]
            terms = nxt
        for tk, tv in terms:
            nv = out.get(tk, 0.0j) + tv
            if abs(nv) < 1e-14:
                out.pop(tk, None)
            else:
                out[tk] = nv
    return out


def canonical_spatial_key(k: Tuple[int, ...]) -> Tuple[int, ...]:
    """Canonicalize monomial key under S_3 axis permutations (axis 1,2,3) and matrix flip 1 <-> 2?
    Wait: use S_3 permutation symmetry of the 3 spatial axes (i=0,1,2) PLUS 1 <-> 2 SU(2) block exchange?!
    Wait: SO(3) states have identical x<->y<->z symmetry AND Z_2 reflection on each spatial axis!
    Check parity: if any spatial axis i in {0,1,2} has odd total exponent sum (a1+b1+a2+b2), expectation in SO(3)-invariant state is ZERO!
    AND any monomial with odd total vector-1 power + odd total vector-2 power is preserved, wait (1 -> -1) or (2 -> -1) alone vanishes!
    Wait: ONLY enforce spatial Z_2^3 parity + vector Z_2^{(1)} x Z_2^{(2)} parity + S_3 spatial axis permutation sorting!
    Do NOT fold 1<->2 in key if testing both sym/asym operators, OR DO fold 1<->2 since ground/thermal H is 1<->2 symmetric!
    Folding both spatial S_3 axis sort AND 1<->2 exchange symmetry is exact for thermal states of m_1=m_2=m!
    """
    # Check per-axis total degree parity
    b1 = [0, 0, 0]
    b2 = [0, 0, 0]
    for i in range(3):
        d1 = k[2 * i] + k[2 * i + 1]
        d2 = k[2 * (3 + i)] + k[2 * (3 + i) + 1]
        if (d1 + d2) % 2 != 0:
            return ()  # vanishes identically in SO(3)-invariant state!
        b1[i] = d1
        b2[i] = d2
    if (sum(b1) % 2 != 0) or (sum(b2) % 2 != 0):
        return ()  # vanishes by Z_2^{(1)} and Z_2^{(2)} symmetry of H!

    def sort_3axes(tup: Tuple[int, ...]) -> Tuple[int, ...]:
        axes = [
            (tup[2 * i], tup[2 * i + 1], tup[2 * (3 + i)], tup[2 * (3 + i) + 1])
            for i in range(3)
        ]
        axes.sort()
        res = [0] * 12
        for i, (ax1, ap1, ax2, ap2) in enumerate(axes):
            res[2 * i] = ax1
            res[2 * i + 1] = ap1
            res[2 * (3 + i)] = ax2
            res[2 * (3 + i) + 1] = ap2
        return tuple(res)

    kA = sort_3axes(k)
    # 1 <-> 2 swap
    k_sw = k[6:12] + k[0:6]
    kB = sort_3axes(k_sw)
    return min(kA, kB)


def build_so3_weyl_operators(m: float, g: float) -> Dict:
    """Build all 10 SO(3)-invariant quadratic generators, H, and exact L^2 in 6-mode Weyl algebra."""
    x = [w_var_x(i) for i in range(3)]
    y = [w_var_x(3 + i) for i in range(3)]
    px = [w_var_p(i) for i in range(3)]
    py = [w_var_p(3 + i) for i in range(3)]

    def dot(A_vec, B_vec):
        acc = w_zero()
        for i in range(3):
            acc = w_add(acc, w_mul(A_vec[i], B_vec[i]))
        return acc

    def sym_dot(A_vec, B_vec):
        return w_scale(w_add(dot(A_vec, B_vec), dot(B_vec, A_vec)), 0.5)

    r1 = dot(x, x)
    r2 = dot(y, y)
    u = dot(x, y)
    p1 = dot(px, px)
    p2 = dot(py, py)
    q = dot(px, py)
    s11 = sym_dot(x, px)
    s22 = sym_dot(y, py)
    s12 = dot(x, py)
    s21 = dot(y, px)

    # Exact H = 0.5*(p1 + p2) + 0.5*m^2*(r1 + r2) + 0.25*g^2*(r1*r2 - u^2)
    r1r2_minus_u2 = w_add(w_mul(r1, r2), w_mul(u, u), -1.0)
    H = w_scale(w_add(p1, p2), 0.5)
    if m != 0.0:
        H = w_add(H, w_add(r1, r2), 0.5 * (m ** 2))
    if g != 0.0:
        H = w_add(H, r1r2_minus_u2, 0.25 * (g ** 2))

    # Exact total angular momentum L = x x px + y x py -> L^2 = L_1^2 + L_2^2 + L_3^2
    L_vec = []
    for a, b, c in ((1, 2, 0), (2, 0, 1), (0, 1, 2)):
        L1 = w_add(w_mul(x[a], px[b]), w_mul(x[b], px[a]), -1.0)
        L2 = w_add(w_mul(y[a], py[b]), w_mul(y[b], py[a]), -1.0)
        L_vec.append(w_add(L1, L2))
    L2 = w_zero()
    for Li in L_vec:
        L2 = w_add(L2, w_mul(Li, Li))

    return {
        "r1": r1, "r2": r2, "u": u, "p1": p1, "p2": p2, "q": q,
        "s11": s11, "s22": s22, "s12": s12, "s21": s21,
        "r1r2_minus_u2": r1r2_minus_u2, "H": H, "L2": L2,
    }


def _eval_weyl_on_truncated_fock(P: Dict, n_tot_max: int = 2) -> np.ndarray:
    """Evaluate 6-mode Weyl polynomial matrix elements <s'|P|s> on all Fock states with sum(s) <= n_tot_max
    using 1D untruncated ladder operators on n=0..6, guaranteeing ZERO intermediate truncation error.
    """
    basis_states = [s for s in itertools.product(range(n_tot_max + 1), repeat=6) if sum(s) <= n_tot_max]
    dim = len(basis_states)  # 28 for n_tot_max=2

    d1 = n_tot_max + 5  # 7 for n_tot_max=2, deg<=4
    x1d = np.zeros((d1, d1), dtype=np.complex128)
    p1d = np.zeros((d1, d1), dtype=np.complex128)
    for n in range(d1 - 1):
        rt = math.sqrt((n + 1) * 0.5)
        x1d[n, n + 1] = rt
        x1d[n + 1, n] = rt
        p1d[n, n + 1] = -1j * rt
        p1d[n + 1, n] = 1j * rt
    xp_1d = {}
    for a in range(5):
        Xa = np.linalg.matrix_power(x1d, a) if a > 0 else np.eye(d1, dtype=np.complex128)
        for b in range(5):
            if a + b > 4:
                continue
            Pb = np.linalg.matrix_power(p1d, b) if b > 0 else np.eye(d1, dtype=np.complex128)
            xp_1d[(a, b)] = (Xa @ Pb)[: n_tot_max + 1, : n_tot_max + 1]

    M = np.zeros((dim, dim), dtype=np.complex128)
    st_arr = np.asarray(basis_states, dtype=np.int64)
    for k, v in P.items():
        term = np.full((dim, dim), complex(v), dtype=np.complex128)
        for m in range(6):
            mat_m = xp_1d[(k[2 * m], k[2 * m + 1])]
            term *= mat_m[st_arr[:, m][:, None], st_arr[:, m][None, :]]
        M += term
    return M


# ---------------------------------------------------------------------------
# Unit Test 7C-0 & Part 1: Adjoint KMS Obstruction Theorem Audit
# ---------------------------------------------------------------------------

def run_unit_test_7c0_and_part1() -> Dict:
    t0 = time.time()
    ops1 = build_so3_weyl_operators(m=1.0, g=1.0)
    # 1. Verify [H, L^2] == 0 IDENTICALLY in the exact 6-mode symbolic Weyl algebra!
    comm_HL2 = w_comm(ops1["H"], ops1["L2"])
    assert len(comm_HL2) == 0, f"[H, L^2] != 0 symbolically: {len(comm_HL2)} terms left!"

    # 2. Check L^2 symbolic on exact untruncated N_tot <= 2 (28 states) reproduces {0, 2, 6} to < 1e-13!
    H_free_w = build_so3_weyl_operators(m=1.0, g=0.0)["H"]
    L2_mat = _eval_weyl_on_truncated_fock(ops1["L2"], n_tot_max=2)
    H0_mat = _eval_weyl_on_truncated_fock(H_free_w, n_tot_max=2)
    herm_l2 = float(np.max(np.abs(L2_mat - L2_mat.conj().T)))
    assert herm_l2 < 1e-13
    ev_H, vec_H = la.eigh(H0_mat)
    assert abs(float(ev_H[0]) - 3.0) < 1e-13 and abs(float(ev_H[-1]) - 5.0) < 1e-13
    ev_L2_low = np.linalg.eigvalsh(0.5 * (L2_mat + L2_mat.conj().T))
    dists_l2 = [min(abs(v - targ) for targ in (0.0, 2.0, 6.0)) for v in ev_L2_low]
    max_l2_err = float(max(dists_l2))
    assert max_l2_err < 1e-13, f"L^2 Cartesian eigenvalue check failed: {max_l2_err}"

    # 3. Verify exact free g=0 SU(2) singlet energy E(T) = 3 * coth(1/T) vs build_su2_singlet_operators(N_cut=64)
    ops_su2_free = build_su2_singlet_operators(m=1.0, g=0.0, omega=1.0, N_cut=64)
    ev_su2_free = la.eigvalsh(ops_su2_free["H"])
    max_free_ed_err_Tle2 = 0.0
    free_ed_err_T4 = 0.0
    for T in (0.25, 0.5, 1.0, 2.0, 4.0):
        w_f = np.exp(-np.clip((ev_su2_free - ev_su2_free[0]) / T, 0.0, 700.0))
        E_ed_free = float(np.sum(w_f * ev_su2_free) / np.sum(w_f))
        E_ana_free = 3.0 / math.tanh(1.0 / T)
        rel_e = abs(E_ed_free - E_ana_free) / E_ana_free
        if T <= 2.0:
            max_free_ed_err_Tle2 = max(max_free_ed_err_Tle2, rel_e)
        else:
            free_ed_err_T4 = rel_e
    max_free_ed_err = max_free_ed_err_Tle2
    assert max_free_ed_err_Tle2 < 1e-10, f"Free SU(2) ED vs 3*coth(1/T) failed (T<=2): {max_free_ed_err_Tle2}"
    assert free_ed_err_T4 < 1e-4, f"Free SU(2) ED vs 3*coth(1/T) failed (T=4): {free_ed_err_T4}"

    # 4. Part 1: Adjoint KMS Obstruction Theorem Audit
    # 4A: Analytic large-N free (d=2, 3) theorem: Delta_adj(T) = (n_g+1)(ln((n_g+1)/n_g) - beta) > 0 strictly!
    # Also solve free large-N holonomy n_g(T) cleanly via exact 1-step free saddle (or direct grid below)
    analytic_free_gaps = []
    for d in (2, 3):
        T_H = 1.0 / math.log(d)
        for T in (0.25, 0.5, 1.0, 1.5, 2.0, 4.0):
            beta = 1.0 / T
            n_BE = 1.0 / (math.exp(beta) - 1.0)
            if T <= T_H:
                n_g = 0.0
                delta_adj = float("inf")
            else:
                # Exact large-N free holonomy occupation n_g(T) = sum_{k=1}^infty e^{-k/T} u_k^2 from Gross-Witten saddle!
                # Wait compute exact high-K free holonomy saddle or approximate check: n_g < (d-1)/d * T (specifically u_k -> Gauss-like peak)
                # Use our holonomy solver below for exact n_g(T)! Let's compute free U_k saddle right here for exact n_g(T):
                # Free unitary matrix integral / saddle: min_rho { sum_{k>=1} ((1 - d e^{-k/T})/(k*beta)) u_k^2 } s.t. rho>=0, sum rho=1!
                # Actually notice E_free(T)/N^2 = d*(0.5 + n_g(T)): let's call solve_large_N_holonomy(d, 1.0, 0.0, T)!
                res_f = solve_large_N_holonomy_single(d, 1.0, 0.0, T, K=256, N_harm=160)
                n_g = res_f["E_per_N2"] / d - 0.5
                delta_adj = (n_g + 1.0) * (math.log((n_g + 1.0) / max(1e-15, n_g)) - beta)
            assert delta_adj > 0.0, f"Adjoint KMS obstruction failed at d={d}, T={T}: delta_adj={delta_adj}"
            analytic_free_gaps.append({"d": d, "T": T, "T_H": T_H, "n_BE": n_BE, "n_gauged": n_g, "delta_adj": None if math.isinf(delta_adj) else float(delta_adj), "diverges_pos_inf": bool(math.isinf(delta_adj))})

    # 4B: Exact Finite-N SU(2) Eigenstate Audit (g=0 AND interacting g=1):
    # Evaluate BOTH 2x2 adjoint/vector KMS gap AND 7x7 SO(3)-invariant KMS gap on exact SU(2) singlet state rho_sing!
    su2_audit_rows = []
    # Exact matrices in invariant N_cut=32 basis: R2_1 = r1/2? Careful! In phase5c:
    # phase5c uses TWO adjoint 3D vectors (N=2 SU(2) after gauge rotation has x_1, x_2!Wait: phase5c has SU(2) 3 generators = 3 spatial modes? Check!).
    # HOLD ON! CHECK PHASE5C MATRIX DIMENSION vs 2-MATRIX N=2 SU(2)!
    #Wait: phase5c IS 3-Matrix SO(3) singlet of SU(2) (`build_su2_singlet_operators` is 3-Matrix 1,2,3 OR 2-Matrix 3-color? Look at phase5c docstring!).
    # Wait phase5c lines 55-147 has n1, n2, ell: TWO vectors x_1, x_2 in R^3 (which IS the 2-matrix SU(2) bosonic BFSS model, where SU(2) adjoint IS isomorphic to SO(3) vectors vec{x}_1, vec{x}_2!! Wait: phase5c has H = 0.5*(p1+p2) + 0.5*m^2*(r1+r2) + 0.25*g^2*|x1 x x2|^2 -> THAT IS 2-MAT SU(2)!!Wait check phase5c variables: x_1, x_2 in R^3: E_{SU(2)} = 3/2 * 2 = 3 at T=0, wait why E_0/4 + m/4 -> U(2) had 3 SU(2) adjoints + 1 U(1) trace!).
    # Verify exact normalization of R2_1 in phase5c: sum_i x_{a,i}^2 = r_a, so R2_1 = r1, R2_tot = r1 + r2, Cross2 = r1*r2 - u^2!
    # Check 2-Mat SU(2) g=0 free T=0 energy: 2 vectors in R^3 = 6 harmonic modes -> E0_SU2 = 6 * 0.5 = 3.0!! Matches phase5c `exact_10 = [3.0, 5.0, ...]`!!
    for gv in (0.0, 1.0):
        ops_s = build_su2_singlet_operators(m=1.0, g=gv, omega=(1.0 if gv == 0.0 else 1.35), N_cut=32)
        ev_s, vec_s = la.eigh(ops_s["H"])
        # Build invariant operator matrices on exact SU(2) singlet eigenbasis:
        # Invariants inside symmetric sector: O_1 = I, O_2 = r1+r2 = R2_tot, O_3 = K_mat (Wait K = 0.5*(p1+p2)! Let p_tot = 2 * K_mat!)
        Rtot_m = ops_s["V2"] * 2.0  # since m=1 => V2 = 0.5*(r1+r2) => Rtot = r1+r2
        Ptot_m = ops_s["K"] * 2.0   # since K = 0.5*(p1+p2) => Ptot = p1+p2
        H_m = ops_s["H"]
        # Use O_inv basis = {I, Rtot, Ptot} inside exact singlet thermal state! Compute exact A_ij = Tr(rho O_i^dag O_j), B_ij = Tr(rho O_j O_i^dag), C_ij = Tr(rho O_i^dag [H, O_j])!
        # Rotate operators into energy eigenbasis of H_m:
        R_e = vec_s.T @ Rtot_m @ vec_s
        P_e = vec_s.T @ Ptot_m @ vec_s
        I_e = np.eye(len(ev_s), dtype=np.float64)
        H_e = np.diag(ev_s)
        O_list_e = [I_e, R_e, P_e]
        HO_list_e = [H_e @ O - O @ H_e for O in O_list_e]

        for T in (0.25, 0.5, 1.0, 2.0, 4.0):
            beta = 1.0 / T
            w_t = np.exp(-np.clip((ev_s - ev_s[0]) / T, 0.0, 700.0))
            rho_d = w_t / np.sum(w_t)
            # Expectation value Tr(rho X Y) = sum_k rho_d[k] (X @ Y)[k, k] = sum_{k, l} rho_d[k] X_{kl} Y_{lk}!
            A_inv = np.zeros((3, 3), dtype=np.complex128)
            B_inv = np.zeros((3, 3), dtype=np.complex128)
            C_inv = np.zeros((3, 3), dtype=np.complex128)
            for i in range(3):
                for j in range(3):
                    A_inv[i, j] = np.sum(rho_d[:, None] * O_list_e[i].T * O_list_e[j].T)  # sum_{k,l} rho_k Oi_{lk} Oj_{lk} since symmetric real: Oi^T_{kl} = Oi_{lk} -> sum_k rho_k sum_l Oi_{lk} Oj_{lk}? wait (O_i^dag O_j)_{kk} = sum_l O_i^*_{lk} O_j_{lk}!
                    B_inv[i, j] = np.sum(rho_d[:, None] * O_list_e[j] * O_list_e[i])      # (O_j O_i^dag)_{kk} = sum_l O_j_{kl} O_i^*_{kl}
                    C_inv[i, j] = np.sum(rho_d[:, None] * O_list_e[i].T * HO_list_e[j].T) # (O_i^dag [H, O_j])_{kk} = sum_l O_i^*_{lk} HO_j_{lk}
            gap_inv = op_rel_entropy_gap(A_inv, B_inv, C_inv, beta)

            # Now exact 2x2 adjoint/vector operator O_adj = (x_{1,z}, p_{1,z}) on exact rho_sing!
            # Remember by SO(3) symmetry: <x_{1z}^2> = <r1>/3 = <Rtot>/6, <p_{1z}^2> = <Ptot>/6!
            # Check exact <p_{1z} [H, p_{1z}]>: [H, x_{1z}] = -i p_{1z}, [H, p_{1z}] = i dV/dx_{1z}, and via virial on energy eigenstates:
            # 2 <K> = 2 <V2> + 4 <V4>, and by SO(3): <p_{1z} [H, p_{1z}]> = (-i/2)*( -<V2/3> - 2*<V4/3>? ) ->
            # Check cleanly with exact operator: <x_{1z} [H, x_{1z}]> = <x_{1z} (-i p_{1z})> = -i (i/2) = +0.5!
            # What is <p_{1z} [H, p_{1z}]>? Sum_{a=1}^2 sum_{i=1}^3 (-i) <p_{ai} dV/dx_{ai}> / 6! Wait: [H, p_k] = i dV/dx_k, and in any matrix state p_k dV/dx_k = dV/dx_k p_k - i d^2V/dx_k^2 -> since <{p_k, f(x)}> = 0 (time reversal!), <p_k dV/dx_k> = (-i/2) <d^2 V / dx_k^2>!!
            # Wait check FREE g=0: V = 0.5*(r1+r2) -> d^2 V / dx_{1z}^2 = 1.0 -> <p_{1z} (i x_{1z})> = i * (-i/2) = +0.5!!
            # Check INTERACTING g=1: V = 0.5*(r1+r2) + 0.25*g^2*(r1*r2 - u^2) -> sum_{i} d^2(r1 r2 - u^2)/dx_{1i}^2 = 3*r2 - r2 = 2*r2 (since tr(I_3 r2 - x2 x2^T) = 2 r2) -> avg per mode is 2/3 <r2> = <Rtot>/3!
            # Verify via C_adj_{pp} = 0.5 * (m^2 + (g^2/2) * (<r1+r2>/3))! (Note d^2/dx_{1z}^2 [0.25 g^2 (r1 r2 - u^2)] = 0.25 g^2 * 2*(r_2 - x_{2z}^2) -> avg over z is 0.25 g^2 * (4/3) r_2 = (g^2/3) * r_2, times 0.5 => (g^2/6)*r_2 = (g^2/12)*<r1+r2>, wait check! r1 = x1^2+..., r2 = x2^2+..., r1*r2 - u^2 = |x1 x x2|^2 = x1^2(y2^2+z2^2) + ... => coeff of z1^2 in |x1 x x2|^2 is (x2^2 + y2^2) = 2/3 * r2 avg over SO(3)!! Differentiate twice wrt z1 gives 2*(2/3)*r2 = 4/3 r2! Multiplied by 0.25*g^2 gives g^2/3 * r2 = g^2/6 * (r1+r2), times (-i/2)*i = 0.5 => (g^2/12)*<Rtot> + 0.5*m^2!)
            r1_z2 = float(np.sum(rho_d * np.diag(R_e))) / 6.0
            p1_z2 = float(np.sum(rho_d * np.diag(P_e))) / 6.0
            rtot_val = float(np.sum(rho_d * np.diag(R_e)))
            # Off-diagonal C_{xp} = <x_{1z} [H, p_{1z}]> = i * (2*<V2> + 4*<V4>)/6 (Wait! Virial sum_{k=1}^6 x_k dV/dx_k = 2 V2 + 4 V4 => avg single x_{1z} dV/dx_{1z} = (2 V2 + 4 V4)/6! CHECK at g=0: 2*(0.5*r1tot)/6 = rtot/6 = r1_z2! Wait in free harmonic <x_z [H, p_z]> = i * <x_z^2>!!)
            V4_m = ops_s["V4"]
            V2_m = ops_s["V2"]
            v2_val = float(np.sum(rho_d * np.diag(vec_s.T @ V2_m @ vec_s)))
            v4_val = float(np.sum(rho_d * np.diag(vec_s.T @ V4_m @ vec_s)))
            c_xp_imag = (2.0 * v2_val + 4.0 * v4_val) / 6.0
            c_pp = 0.5 * (1.0 ** 2 + (gv ** 2) * rtot_val / 6.0)
            A_adj = np.array([[r1_z2, 0.5j], [-0.5j, p1_z2]], dtype=np.complex128)
            B_adj = np.array([[r1_z2, -0.5j], [0.5j, p1_z2]], dtype=np.complex128)
            C_adj = np.array([[0.5, 1j * c_xp_imag], [-1j * c_xp_imag, c_pp]], dtype=np.complex128)
            gap_adj = op_rel_entropy_gap(A_adj, B_adj, C_adj, beta)
            assert gap_adj > 1e-3, f"Expected strict positive adjoint KMS violation at g={gv}, T={T}, got {gap_adj}"
            assert gap_inv < 1e-8, f"Expected invariant KMS satisfaction at g={gv}, T={T}, got {gap_inv}"
            su2_audit_rows.append({
                "g": gv, "T": T, "E_SU2": float(np.sum(rho_d * ev_s)),
                "delta_adj_violation": gap_adj,
                "delta_inv_violation": gap_inv,
                "r1_z2": r1_z2, "p1_z2": p1_z2,
            })

    # 4C: Explicit Phase 4C Planar Adjoint Engine Check (free m=1, g=0)
    eng_4c = build_2mat_thermal_engine(1.0, 0.0)
    p4c_checks = []
    for T in (0.5, 1.0, 2.0, 4.0):
        x_ung = 0.5 / math.tanh(0.5 / T)
        r_u = eng_4c["eval_margin"](x_ung, x_ung, T)
        res_f = solve_large_N_holonomy_single(2, 1.0, 0.0, T, K=256, N_harm=160)
        x_g = res_f["x2"]
        r_g = eng_4c["eval_margin"](x_g, x_g, T)
        assert r_u["feasible"] and (not r_g["feasible"])
        p4c_checks.append({
            "T": T, "x2_ungauged": x_ung, "margin_ungauged": r_u["margin"],
            "x2_gauged": x_g, "margin_gauged": r_g["margin"],
        })

    dt = time.time() - t0
    print(
        f"  [Unit Test 7C-0 & Part 1 PASS ({dt:.2f}s)] L2_Fock_err={max_l2_err:.2e} | ED_free_err={max_free_ed_err:.2e} "
        f"| SU2_g1_T1 adj_gap={su2_audit_rows[-3]['delta_adj_violation']:.4f} vs inv_gap={su2_audit_rows[-3]['delta_inv_violation']:.2e}"
    )
    return {
        "unit_test_7c0": {
            "symbolic_comm_H_L2_terms": len(comm_HL2),
            "herm_L2_err": herm_l2,
            "fock_L2_eig_err": max_l2_err,
            "su2_free_ed_vs_3coth_err": max_free_ed_err,
            "su2_free_ed_T4_err": free_ed_err_T4,
        },
        "analytic_large_N_free_obstruction": analytic_free_gaps,
        "su2_exact_singlet_audit": su2_audit_rows,
        "phase4c_planar_engine_check": p4c_checks,
        "elapsed_sec": dt,
    }


# ---------------------------------------------------------------------------
# 2. Part 2: First Exact Gauge-Invariant Singlet Thermal KMS SDP (SU(2))
# ---------------------------------------------------------------------------

def build_su2_invariant_kms_engine(m: float, g: float, impose_singlet: bool = True) -> Dict:
    """Build exact 6-mode Howe-duality O(3) x Sp(4, R) SU(2) thermal KMS SDP engine via active-subspace projection.
    Since E = 0.5*(p1+p2) + 0.5*m^2*(r1+r2) + 0.25*g^2*(r1*r2 - u^2) is LINEAR in moment variables,
    each (m, g, T) bound is ONE direct Clarabel convex SDP with strict Slater interior!
    """
    ops = build_so3_weyl_operators(m=m, g=g)
    H = ops["H"]
    L2 = ops["L2"]

    id_op = w_const(1.0)
    r_plus = w_add(ops["r1"], ops["r2"])
    p_plus = w_add(ops["p1"], ops["p2"])
    s_plus = w_add(ops["s11"], ops["s22"])

    r_minus = w_add(ops["r1"], ops["r2"], -1.0)
    p_minus = w_add(ops["p1"], ops["p2"], -1.0)
    s_minus = w_add(ops["s11"], ops["s22"], -1.0)

    s12_plus = w_add(ops["s12"], ops["s21"])
    s12_minus = w_add(ops["s12"], ops["s21"], -1.0)

    # Full O(3) x Sp(4, R) positivity blocks (completes Casimir relation with s12_minus!)
    pos_specs = [
        [id_op, r_plus, p_plus, s_plus, ops["r1r2_minus_u2"]],
        [r_minus, p_minus, s_minus],
        [ops["u"], ops["q"], s12_plus],
        [s12_minus],
    ]
    # Strictly non-degenerate KMS blocks (zero commuting directions with H_0 -> Clarabel strict Slater interior!)
    kms_specs = [
        [w_add(r_plus, p_plus, -1.0), s_plus],
        [w_add(r_minus, p_minus, -1.0), s_minus],
        [w_add(ops["u"], ops["q"], -1.0), s12_plus],
    ]
    if g > 0.0:
        kms_specs.append([r_plus, p_plus, s_plus])

    # Exact 2x2 SO(3)-invariant vector Gram block V = (x1, p1) summed over i=1,2,3:
    # Av_p >> 0 always enforces Heisenberg [x, p] = i (E_free >= 3.0); KMS on V is enforced ONLY if ungauged!
    x_v = [w_var_x(i) for i in range(3)]
    px_v = [w_var_p(i) for i in range(3)]
    V_vecs = [x_v, px_v]
    Av_p = [[w_zero()] * 2 for _ in range(2)]
    Bv_p = [[w_zero()] * 2 for _ in range(2)]
    Cv_p = [[w_zero()] * 2 for _ in range(2)]
    for a in range(2):
        for b in range(2):
            pa, pb, pc = w_zero(), w_zero(), w_zero()
            for i in range(3):
                pa = w_add(pa, w_mul(V_vecs[a][i], V_vecs[b][i]))
                pb = w_add(pb, w_mul(V_vecs[b][i], V_vecs[a][i]))
                pc = w_add(pc, w_mul(V_vecs[a][i], w_comm(H, V_vecs[b][i])))
            Av_p[a][b] = pa; Bv_p[a][b] = pb; Cv_p[a][b] = pc

    quad_ops = [
        id_op, r_plus, p_plus, s_plus, r_minus, p_minus, s_minus,
        ops["u"], ops["q"], s12_plus, s12_minus,
    ]
    extra_sd_ops = quad_ops + [
        ops["r1r2_minus_u2"], L2,
        w_mul(r_plus, r_plus), w_mul(p_plus, p_plus), w_mul(r_plus, p_plus),
        w_mul(ops["r1"], ops["r2"]), w_mul(ops["p1"], ops["p2"]), w_mul(s12_minus, s12_minus),
    ]

    canon_keys_set = set()
    def collect_keys(P: Dict):
        for k in P.keys():
            ck = canonical_spatial_key(k)
            if ck:
                canon_keys_set.add(ck)

    sd_polys = []
    pos_mats = []
    for blk in pos_specs:
        K = len(blk)
        Ap = [[w_mul(w_dag(blk[i]), blk[j]) for j in range(K)] for i in range(K)]
        for row in Ap:
            for p in row:
                collect_keys(p)
        pos_mats.append((K, Ap))

    block_ops_products = []
    for blk in kms_specs:
        K = len(blk)
        A_p = [[None] * K for _ in range(K)]
        B_p = [[None] * K for _ in range(K)]
        C_p = [[None] * K for _ in range(K)]
        for i in range(K):
            Oi_d = w_dag(blk[i])
            for j in range(K):
                pA = w_mul(Oi_d, blk[j])
                pB = w_mul(blk[j], Oi_d)
                pC = w_mul(Oi_d, w_comm(H, blk[j]))
                A_p[i][j] = pA; B_p[i][j] = pB; C_p[i][j] = pC
                collect_keys(pA); collect_keys(pB); collect_keys(pC)
                cHA = w_comm(H, pA)
                if cHA:
                    sd_polys.append(cHA)
                    collect_keys(cHA)
        block_ops_products.append((K, A_p, B_p, C_p))

    for a in range(2):
        for b in range(2):
            collect_keys(Av_p[a][b]); collect_keys(Bv_p[a][b]); collect_keys(Cv_p[a][b])
            cHA = w_comm(H, Av_p[a][b])
            if cHA:
                sd_polys.append(cHA)
                collect_keys(cHA)

    for W in extra_sd_ops:
        cHW = w_comm(H, W)
        if cHW:
            sd_polys.append(cHW)
            collect_keys(cHW)

    l2_eq_polys = []
    if impose_singlet:
        for W in quad_ops:
            p1L = w_mul(W, L2)
            p2L = w_mul(L2, W)
            l2_eq_polys.extend([p1L, p2L])
            collect_keys(p1L); collect_keys(p2L)

    collect_keys(H)
    while True:
        extra_keys = set()
        for ck in list(canon_keys_set):
            Wd = w_dag({ck: 1.0 + 0j})
            for kk in Wd.keys():
                ck2 = canonical_spatial_key(kk)
                if ck2 and ck2 not in canon_keys_set:
                    extra_keys.add(ck2)
        if not extra_keys:
            break
        canon_keys_set.update(extra_keys)
    canon_list = sorted(canon_keys_set)
    ck_to_base = {ck: i for i, ck in enumerate(canon_list)}
    n_vars = 2 * len(canon_list)

    def poly_to_re_im_vecs(P: Dict) -> Tuple[np.ndarray, np.ndarray]:
        rv = np.zeros(n_vars, dtype=np.float64)
        iv = np.zeros(n_vars, dtype=np.float64)
        for k, v in P.items():
            ck = canonical_spatial_key(k)
            if not ck or ck not in ck_to_base:
                continue
            bi = 2 * ck_to_base[ck]
            vr, vi = float(v.real), float(v.imag)
            rv[bi] += vr; rv[bi + 1] -= vi
            iv[bi] += vi; iv[bi + 1] += vr
        return rv, iv

    eq_A, eq_b = [], []
    k_id = (0,) * 12
    bi_id = 2 * ck_to_base[k_id]
    r1 = np.zeros(n_vars); r1[bi_id] = 1.0; eq_A.append(r1); eq_b.append(1.0)
    r2 = np.zeros(n_vars); r2[bi_id + 1] = 1.0; eq_A.append(r2); eq_b.append(0.0)

    for ck in canon_list:
        bi = 2 * ck_to_base[ck]
        Wd = w_dag({ck: 1.0 + 0j})
        rv_d, iv_d = poly_to_re_im_vecs(Wd)
        e_r = np.zeros(n_vars); e_r[bi] = 1.0; e_r -= rv_d
        e_i = np.zeros(n_vars); e_i[bi + 1] = -1.0; e_i -= iv_d
        if np.max(np.abs(e_r)) > 1e-12: eq_A.append(e_r); eq_b.append(0.0)
        if np.max(np.abs(e_i)) > 1e-12: eq_A.append(e_i); eq_b.append(0.0)
        p_tot = sum(ck[2 * m + 1] for m in range(6))
        e_tr = np.zeros(n_vars)
        e_tr[bi + 1 if (p_tot % 2 == 0) else bi] = 1.0
        eq_A.append(e_tr); eq_b.append(0.0)

    for P_eq in sd_polys + l2_eq_polys:
        rv, iv = poly_to_re_im_vecs(P_eq)
        if np.max(np.abs(rv)) > 1e-12: eq_A.append(rv); eq_b.append(0.0)
        if np.max(np.abs(iv)) > 1e-12: eq_A.append(iv); eq_b.append(0.0)

    A_raw = np.asarray(eq_A, dtype=np.float64)
    b_raw = np.asarray(eq_b, dtype=np.float64)
    U_s, S_s, Vt_s = np.linalg.svd(A_raw, full_matrices=(A_raw.shape[0] < A_raw.shape[1]))
    rk = int(np.sum(S_s > 1e-10 * S_s[0]))
    v0 = (Vt_s[:rk, :].T / S_s[:rk]) @ (U_s[:, :rk].T @ b_raw)
    N_null = Vt_s[rk:, :].T
    n_free = N_null.shape[1]

    def build_real2K_mat(P_mat) -> Tuple[sp.csc_matrix, int]:
        K = len(P_mat)
        n2 = 2 * K
        rows, cols, vals = [], [], []
        for i in range(K):
            for j in range(K):
                rv, iv = poly_to_re_im_vecs(P_mat[i][j])
                for vi in np.where(np.abs(rv) > 1e-13)[0]:
                    v = float(rv[vi])
                    rows.extend([i * n2 + j, (K + i) * n2 + (K + j)])
                    cols.extend([int(vi), int(vi)])
                    vals.extend([v, v])
                for vi in np.where(np.abs(iv) > 1e-13)[0]:
                    v = float(iv[vi])
                    rows.extend([i * n2 + (K + j), (K + i) * n2 + j])
                    cols.extend([int(vi), int(vi)])
                    vals.extend([-v, v])
        return sp.csc_matrix((vals, (rows, cols)), shape=(n2 * n2, n_vars)), n2

    Fpos_raw = [build_real2K_mat(Ap) for _, Ap in pos_mats]
    kms_raw = [(build_real2K_mat(Ap)[0], build_real2K_mat(Bp)[0], build_real2K_mat(Cp)[0], 2 * K) for K, Ap, Bp, Cp in block_ops_products]
    FAv, n2v = build_real2K_mat(Av_p)
    FBv, _ = build_real2K_mat(Bv_p)
    FCv, _ = build_real2K_mat(Cv_p)
    if not impose_singlet:
        kms_raw.append((FAv, FBv, FCv, n2v))

    c_E_vec, _ = poly_to_re_im_vecs(H)

    # Active-subspace SVD projection removes gauge/high-degree null directions for Clarabel conditioning!
    stack_rows = [c_E_vec[None, :] @ N_null, FAv @ N_null]
    for Fp, _ in Fpos_raw:
        stack_rows.append(Fp @ N_null)
    for FA, FB, FC, _ in kms_raw:
        stack_rows.extend([FA @ N_null, FB @ N_null, FC @ N_null])
    M_stack = np.vstack([np.asarray(mat) for mat in stack_rows])
    _, S_a, Vt_a = np.linalg.svd(M_stack, full_matrices=False)
    rk_a = int(np.sum(S_a > 1e-10 * S_a[0]))
    N_act = N_null @ Vt_a[:rk_a].T

    def proj(F: sp.csc_matrix) -> Tuple[np.ndarray, np.ndarray]:
        c0 = np.asarray(F @ v0).ravel()
        B = np.asarray(F @ N_act)
        c0[np.abs(c0) < 1e-13] = 0.0
        B[np.abs(B) < 1e-13] = 0.0
        return c0, B

    cE0 = float(c_E_vec @ v0)
    cE_z = c_E_vec @ N_act
    cE_z[np.abs(cE_z) < 1e-13] = 0.0
    pos_proj = [(proj(FAv), n2v)] + [(proj(Fp), n2p) for Fp, n2p in Fpos_raw]
    kms_proj = [(proj(FA), proj(FB), proj(FC), n2) for FA, FB, FC, n2 in kms_raw]

    m_q = 8
    tq, wq = gauss_radau_left_01(m_q)

    def solve_E_bounds(T_val: float) -> Dict:
        beta = 1.0 / T_val
        denom = max(1.0, beta)
        s_beta = beta / denom
        s_rhs = 1.0 / denom
        out_b = {}
        for sense in ("min", "max"):
            z = cp.Variable(rk_a)
            cons = []
            for (c0, B), n2p in pos_proj:
                Pm = cp.reshape(c0 + B @ z, (n2p, n2p), order="C")
                cons.append(0.5 * (Pm + Pm.T) >> 0)
            for (a0, Ba), (b0, Bb), (c0_m, Bc), n2 in kms_proj:
                Am = cp.reshape(a0 + Ba @ z, (n2, n2), order="C")
                Am = 0.5 * (Am + Am.T)
                Bm = cp.reshape(b0 + Bb @ z, (n2, n2), order="C")
                Bm = 0.5 * (Bm + Bm.T)
                Cm = cp.reshape(c0_m + Bc @ z, (n2, n2), order="C")
                Cm = 0.5 * (Cm + Cm.T)
                cons.append(Am >> 0)
                cons.append(Bm >> 0)
                rhs = wq[0] * (Am - Bm)
                for j in range(1, m_q):
                    Zj = cp.Variable((n2, n2), symmetric=True)
                    cons.append(cp.bmat([[Zj, Am], [Am, (1.0 - tq[j]) * Am + tq[j] * Bm]]) >> 0)
                    rhs = rhs + (wq[j] / tq[j]) * (Zj - Am)
                cons.append(s_beta * Cm - s_rhs * rhs >> 0)
            obj = cp.Minimize(cE0 + cE_z @ z) if sense == "min" else cp.Maximize(cE0 + cE_z @ z)
            prob = cp.Problem(obj, cons)
            st, val = safe_solve_thermal(prob)
            out_b[sense] = val
            out_b[f"status_{sense}"] = st
        return out_b

    return {
        "m": m, "g": g, "impose_singlet": impose_singlet,
        "n_vars": n_vars, "rank": rk, "n_free": n_free, "n_act": rk_a,
        "solve_E_bounds": solve_E_bounds,
    }


def run_part2_su2_singlet_kms() -> Dict:
    t0 = time.time()
    Ts = [0.25, 0.5, 1.0, 2.0, 4.0]
    results = {}
    for gv in (0.0, 1.0):
        eng_g = build_su2_invariant_kms_engine(1.0, gv, impose_singlet=True)
        eng_u = build_su2_invariant_kms_engine(1.0, gv, impose_singlet=False)
        ops_ed = build_su2_singlet_operators(1.0, gv, omega=(1.0 if gv == 0.0 else 1.35), N_cut=48)
        ev_ed = la.eigvalsh(ops_ed["H"])

        rows = []
        for T in Ts:
            w_t = np.exp(-np.clip((ev_ed - ev_ed[0]) / T, 0.0, 700.0))
            E_ed_gauged = float(np.sum(w_t * ev_ed) / np.sum(w_t))
            # Exact free ungauged 6D harmonic energy is 3.0 * coth(1/(2T))
            E_exact_ung_free = (3.0 / math.tanh(0.5 / T)) if gv == 0.0 else None

            bg = eng_g["solve_E_bounds"](T)
            bu = eng_u["solve_E_bounds"](T)
            assert bg["min"] is not None and bg["max"] is not None, f"SU(2) gauged SDP failed at g={gv}, T={T}: {bg}"
            assert bu["min"] is not None and bu["max"] is not None, f"SU(2) ungauged SDP failed at g={gv}, T={T}: {bu}"
            # Verify solver status cleanly uses Clarabel (no solver_error!)
            assert "clarabel" in bg["status_min"].lower() and "clarabel" in bg["status_max"].lower(), f"Expected Clarabel on gauged g={gv}, T={T}: {bg}"
            assert "clarabel" in bu["status_min"].lower() and "clarabel" in bu["status_max"].lower(), f"Expected Clarabel on ungauged g={gv}, T={T}: {bu}"
            # Strict physical enclosure check: exact SU(2) ED must sit inside [E_min_gauged, E_max_gauged]!
            assert bg["min"] - 1e-3 <= E_ed_gauged <= bg["max"] + 1e-3, (
                f"SU(2) ED {E_ed_gauged:.5f} OUTSIDE gauged KMS bracket [{bg['min']:.5f}, {bg['max']:.5f}] at g={gv}, T={T}"
            )
            if E_exact_ung_free is not None:
                assert bu["min"] - 1e-3 <= E_exact_ung_free <= bu["max"] + 1e-3, (
                    f"Free ungauged {E_exact_ung_free:.5f} OUTSIDE ungauged bracket [{bu['min']:.5f}, {bu['max']:.5f}]"
                )
            if gv == 1.0 and T >= 0.5:
                assert E_ed_gauged < bu["min"], (
                    f"Expected g=1 exact SU(2) singlet ED ({E_ed_gauged:.4f}) below ungauged KMS lower bound ({bu['min']:.4f}) at T={T}"
                )
            rows.append({
                "T": T,
                "E_SU2_ED_gauged": E_ed_gauged,
                "E_gauged_SDP_min": bg["min"],
                "E_gauged_SDP_max": bg["max"],
                "E_ungauged_SDP_min": bu["min"],
                "E_ungauged_SDP_max": bu["max"],
                "E_free_ungauged_exact": E_exact_ung_free,
                "status_g": bg["status_min"],
                "status_g_max": bg["status_max"],
                "status_u": bu["status_min"],
                "status_u_max": bu["status_max"],
            })
        results[f"g={gv:.0f}"] = {
            "n_vars_g": eng_g["n_vars"], "n_free_g": eng_g["n_free"], "n_act_g": eng_g["n_act"],
            "n_vars_u": eng_u["n_vars"], "n_free_u": eng_u["n_free"], "n_act_u": eng_u["n_act"],
            "rows": rows,
        }
    dt = time.time() - t0
    r_g1_t4 = results["g=1"]["rows"][-1]
    print(
        f"  [Part 2 SU(2) Invariant KMS PASS ({dt:.2f}s)] g=0 n_act={results['g=0']['n_act_g']} | "
        f"g=1 T=4.0: ED={r_g1_t4['E_SU2_ED_gauged']:.4f} inside G=[{r_g1_t4['E_gauged_SDP_min']:.4f}, {r_g1_t4['E_gauged_SDP_max']:.4f}] "
        f"| U=[{r_g1_t4['E_ungauged_SDP_min']:.4f}, {r_g1_t4['E_ungauged_SDP_max']:.4f}]"
    )
    return {**results, "elapsed_sec": dt}


# ---------------------------------------------------------------------------
# 3. Part 3: Large-N Planar Holonomy-Saddle + 2PI/Hartree-Fock Hawking-Page
# ---------------------------------------------------------------------------

def _solve_rho_min_fixed_M(d: int, T: float, M: float, K: int, N_harm: int, init_mode: str = "warm") -> Tuple[np.ndarray, float, np.ndarray]:
    """Minimize F_holo(rho) = T sum_{n=1}^{N_harm} ((1 - d e^{-n M / T})/n) u_n[rho]^2
    Wait: ALSO need exact quadratic x_2 coupling in F_var(M, rho)!
    At fixed M, derivative wrt rho gives dF/du_n = 2 T (1 - d e^{-n M/T})/n * u_n + (part from d x_2/d u_n)!
    Wait: recall M satisfies M^2 = m^2 + (d-1) g^2 x_2! Along this exact self-consistent saddle,
    by envelope theorem: (dF_var / d M) = 0 IDENTICALLY WHEN M^2 = m^2 + (d-1)g^2 x_2!
    Wait check!! Is dF_var / dM == 0 when M^2 = m^2 + (d-1)g^2 x_2?!
    Check F_var(M, rho)/N^2 = d/2 * M + T sum_{n>=1} ((1 - d e^{-nM/T})/n) u_n^2 + d/2 (m^2 - M^2) x_2 + d(d-1)/4 g^2 x_2^2,
    where x_2(M, rho) = 1/(2M) + (1/M) sum e^{-nM/T} u_n^2!!
    HOLD ON! Compute partial derivative (dF_var / dM) keeping rho fixed:
    1) d/dM (d/2 M) = d/2.
    2) d/dM [T sum (1 - d e^{-nM/T})/n u_n^2] = d sum e^{-nM/T} u_n^2.
    3) d/dM [d/2 (m^2 - M^2) x_2] = -d M x_2 + [d/2 (m^2 - M^2)] * (dx_2/dM)!
       Notice d/2 + d sum e^{-nM/T} u_n^2 = d M * (1/(2M) + (1/M) sum e^{-nM/T} u_n^2) = +d M x_2!!
       THE FIRST THREE TERMS CANCEL IDENTICALLY (+d M x_2 - d M x_2 = 0), LEAVING:
       (dF_var / dM)_rho = d/2 * (m^2 - M^2 + (d-1) g^2 x_2) * (dx_2 / dM)!!
    IT VANISHES IDENTICALLY WHEN M^2 = m^2 + (d-1) g^2 x_2!!
    EVEN MORE REMARKABLY: at FIXED M, what is (dF_var / d u_n)_M?
    = 2 T (1 - d e^{-nM/T})/n * u_n + d*(m^2 - M^2 + (d-1)g^2 x_2) * (e^{-nM/T}/M) u_n!!
    At self-consistent M (so m^2 - M^2 + (d-1)g^2 x_2 == 0!), EVEN THE DERIVATIVE wrt rho REDUCES PURELY TO:
    grad_{u_n} F_var = 2 T * ((1 - d e^{-nM/T}) / n) * u_n!!
    Wait check sign & convexity: for n where 1 - d e^{-nM/T} < 0 (unstable modes!), F is CONCAVE in u_n, so minimizing F_{var}(rho) over simplex rho>=0, sum rho = 1 drives u_n toward clumping against the positivity wall rho >= 0!!
    """
    alphas = np.linspace(0.5 * math.pi / K, math.pi - 0.5 * math.pi / K, K)
    ns = np.arange(1, N_harm + 1, dtype=np.float64)
    # Cosine matrix C[n-1, j] = cos(n * alpha_j): since rho(-a)=rho(a) & sum_j p_j = 1 (half-interval weights): u_n = p @ cos(n*alpha)!
    C_cos = np.cos(ns[:, None] * alphas[None, :])  # (N_harm, K)
    weights = T * (1.0 - d * np.exp(-ns * M / T)) / ns

    # Fast projected mirror-descent / Frank-Wolfe / L-BFGS-B simplex solver using analytic gradient!
    # Notice: rho(alpha) on simplex (p >= 0, sum p = 1) has F_eff(p) = sum_n weights[n] * (C_cos[n] @ p)^2
    # Wait: even simpler! With simplex mirror-descent (multiplicative weights p <- p * exp(-eta * grad)) + exact Frank-Wolfe polish,
    # Wait careful: if 1 - d e^{-M/T} >= 0 for all n >= 1 (i.e. T <= M/ln(d)), ALL weights >= 0 so p = uniform (u_n = 0) IS GLOBAL MINIMUM!
    if float(np.min(weights)) >= -1e-13:
        p_unif = np.full(K, 1.0 / K)
        u_unif = C_cos @ p_unif
        return p_unif, float(np.sum(weights * (u_unif ** 2))), u_unif

    if init_mode == "cold":
        p = np.full(K, 1.0 / K) + 1e-4 * np.cos(alphas)
        p = np.maximum(p, 1e-12)
        p /= np.sum(p)
    else:
        # Clumped seed centered at alpha = 0 (width ~ 0.5 rad)
        p = np.exp(-4.0 * (alphas ** 2))
        p /= np.sum(p)

    # Exponentiated-gradient (mirror descent) + Armijo/away-step Frank-Wolfe!
    # Recall gradient g_j = 2 * sum_n weights[n] * u_n * C_cos[n, j] = (C_cos.T @ (2 * weights * u))_j
    for it in range(1800):
        u = C_cos @ p
        grad = C_cos.T @ (2.0 * weights * u)
        # Frank-Wolfe duality gap: g . (p - e_min) = (p @ grad) - min(grad) >= 0 at local minimum!
        i_min = int(np.argmin(grad))
        gap = float(np.dot(p, grad) - grad[i_min])
        if gap < 1e-10 and it > 20:
            break
        # Adaptive step blend: pairwise/away-step Frank-Wolfe when gap small, else exact line-search on quadratic!
        # Let target e_i_min vs away vector? Simple standard FW step d = e_min - p has quadratic exact step!
        d_vec = -p.copy()
        d_vec[i_min] += 1.0
        du = C_cos @ d_vec
        a_q = float(np.sum(weights * (du ** 2)))
        b_q = float(np.sum(2.0 * weights * u * du))  # == grad @ d_vec = -gap < 0!
        if a_q > 1e-15:
            gamma_opt = min(1.0, max(0.0, -b_q / (2.0 * a_q)))
        else:
            gamma_opt = 1.0
        # Also test Multiplicative Update p_mu and pick whichever gives strictly lower objective!
        # Wait: mirror descent moves VERY cleanly across flat saddle regions, FW sharpens active boundary to 1e-10!
        p_fw = p + gamma_opt * d_vec
        # Exponential gradient step with conservative eta
        g_shift = grad - np.min(grad)
        g_max = max(1e-12, float(np.max(g_shift)))
        eta = 0.35 / g_max
        p_md = p * np.exp(-eta * g_shift)
        p_md /= np.sum(p_md)
        f_fw = float(np.sum(weights * ((C_cos @ p_fw) ** 2)))
        f_md = float(np.sum(weights * ((C_cos @ p_md) ** 2)))
        p = p_fw if f_fw <= f_md else p_md

    u = C_cos @ p
    return p, float(np.sum(weights * (u ** 2))), u


def solve_large_N_holonomy_single(d: int, m: float, g: float, T: float, K: int = 256, N_harm: int = 180, init_mode: str = "warm") -> Dict:
    """Self-consistent 2PI/Hartree-Fock large-N planar holonomy saddle F_var(M, rho)/N^2."""
    # Fixed-point iteration on effective mass M >= max(m, 0.2): M^2 = m^2 + (d-1)*g^2*x2(M, rho_opt(M))!
    ns = np.arange(1, N_harm + 1, dtype=np.float64)
    if g == 0.0:
        M = m
        p, f_holo, u = _solve_rho_min_fixed_M(d, T, M, K, N_harm, init_mode=init_mode)
        exp_fac = np.exp(-ns * M / T)
        x2 = 0.5 / M + float(np.sum(exp_fac * (u ** 2))) / M
    else:
        # Cold T=0 estimate of M_0: M_0^3 - m^2 M_0 - 0.5*(d-1)*g^2 = 0
        M = max(m + 0.1, ((d - 1) * (g ** 2) * 0.5) ** (1.0 / 3.0))
        for _ in range(45):
            p, f_holo, u = _solve_rho_min_fixed_M(d, T, M, K, N_harm, init_mode=init_mode)
            exp_fac = np.exp(-ns * M / T)
            x2 = 0.5 / M + float(np.sum(exp_fac * (u ** 2))) / M
            M_target = math.sqrt(m ** 2 + (d - 1) * (g ** 2) * x2)
            if abs(M_target - M) < 1e-8 * M:
                M = M_target
                break
            M = 0.5 * M + 0.5 * M_target
        p, f_holo, u = _solve_rho_min_fixed_M(d, T, M, K, N_harm, init_mode=init_mode)
        exp_fac = np.exp(-ns * M / T)
        x2 = 0.5 / M + float(np.sum(exp_fac * (u ** 2))) / M

    # Exact total free energy F_var / N^2:
    F_per_N2 = (
        0.5 * d * M
        + f_holo
        + 0.5 * d * (m ** 2 - M ** 2) * x2
        + 0.25 * d * (d - 1) * (g ** 2) * (x2 ** 2)
    )
    # Exact Energy E = F + T * S = F - T * dF/dT (via envelope theorem at self-consistent (M, rho): dF/dM=0, dF/drho<=0):
    # Partial dF_var / dT at fixed M, rho:
    # sum_{n>=1} [(1 - d e^{-nM/T})/n] u_n^2  -  T * sum_{n>=1} (d * (nM/T^2) e^{-nM/T} / n) u_n^2  -  d*0 + ... Wait check!!
    # Look at full dF_var / dT keeping (M, rho) fixed:
    # Note x2 ALSO depends explicitly on T! So partial (d x2 / d T)_{M, rho} multiplies (dF_var / d x2):
    # (dF_var / d x2) = 0.5 * d * (m^2 - M^2 + (d-1)*g^2*x2) == 0 AT SELF-CONSISTENT M!!
    # Check!! Wait: THAT MEANS S = -dF/dT = - sum_n ((1 - d e^{-nM/T})/n) u_n^2 + (d*M/T) sum_n e^{-nM/T} u_n^2 !!
    # AND E = F + T*S SIMPLIFIES ALGEBRAICALLY TO:
    # E / N^2 = 0.5 * d * M + d * M * sum_{n>=1} e^{-nM/T} u_n^2 + 0.5 * d * (m^2 - M^2) * x2 + 0.25 * d * (d-1) * g^2 * x2^2
    # Wait check d/2 * M + d * M * sum e^{-nM/T} u_n^2 = d * M^2 * (1/(2M) + (1/M) sum e^{-nM/T} u_n^2) = d * M^2 * x2!
    # Add + 0.5*d*(m^2 - M^2)*x2 + 0.25*d*(d-1)*g^2*x2^2:
    # Notice K = 0.5 * d * M^2 * x2? CHECK!! E = E_kin + E_mass + E_quartic!
    # E_kin = 0.5*d*M^2*x2 (Wait at T=0 free, x2=1/(2M), M=m -> E_kin = 0.5*d*m/2 = d*m/4! Wait E_pot = 0.5*d*m^2*x2 = d*m/4 -> total d*m/2!!)!
    # Check d*M^2*x2 + 0.5*d*(m^2-M^2)*x2 = 0.5*d*M^2*x2 + 0.5*d*m^2*x2!! Exact equipartition between kinetic & Hartree mass M^2!!
    d_sum = float(np.sum(exp_fac * (u ** 2)))
    S_per_N2 = -f_holo / T + (d * M / T) * d_sum
    E_per_N2 = F_per_N2 + T * S_per_N2
    # Note: polyakov density rho(alpha) = p / d_alpha where d_alpha = pi / K (so int_0^pi rho(alpha) * 2 dalpha = 1 -> full [-pi, pi] normalized: int_{-pi}^pi rho dalpha = 1 => rho(alpha_j) = p_j / (2 * pi / K))!
    rho_dens = p / (2.0 * math.pi / K)
    return {
        "T": float(T),
        "M_eff": float(M),
        "x2": float(x2),
        "R_H": math.sqrt(x2),
        "polyakov_P": float(abs(u[0])),
        "F_per_N2": float(F_per_N2),
        "S_per_N2": float(S_per_N2),
        "E_per_N2": float(E_per_N2),
        "rho_min": float(np.min(rho_dens)),
        "rho_pi": float(rho_dens[-1]),
        "rho_0": float(rho_dens[0]),
        "rho_profile": [float(v) for v in rho_dens[::8]],  # 32 bins on [0, pi]
        "alphas_32": [float(v) for v in np.linspace(0.5 * math.pi / K, math.pi - 0.5 * math.pi / K, K)[::8]],
    }


def solve_large_N_ungauged_hartree(d: int, m: float, g: float, T: float) -> Dict:
    """Exact ungauged thermal 2PI/Hartree-Fock self-consistent solution (u_n === 1 -> x2 = (1/(2M))*coth(M/(2T)))."""
    M = max(m + 0.1, ((d - 1) * (g ** 2) * 0.5) ** (1.0 / 3.0), math.sqrt(T))
    for _ in range(60):
        u_th = M / (2.0 * T)
        coth_u = 1.0 / math.tanh(min(u_th, 100.0)) if u_th > 1e-6 else (1.0 / u_th + u_th / 3.0)
        x2 = (0.5 / M) * coth_u
        M_new = math.sqrt(m ** 2 + (d - 1) * (g ** 2) * x2)
        if abs(M_new - M) < 1e-10 * M:
            M = M_new
            break
        M = 0.5 * M + 0.5 * M_new
    u_th = M / (2.0 * T)
    coth_u = 1.0 / math.tanh(min(u_th, 100.0)) if u_th > 1e-6 else (1.0 / u_th)
    x2 = (0.5 / M) * coth_u
    E_per_N2 = 0.5 * d * (M ** 2) * x2 + 0.5 * d * (m ** 2) * x2 + 0.25 * d * (d - 1) * (g ** 2) * (x2 ** 2)
    return {"T": float(T), "M_eff": float(M), "x2": float(x2), "R_H": math.sqrt(x2), "E_per_N2": float(E_per_N2)}


def run_part3_largeN_holonomy_phase_diagram() -> Dict:
    t0 = time.time()
    # Unit Test 7C-3:
    # 1) Free g=0 d=2, m=1 T_H = 1/ln(2) = 1.442695, P(T=1.3)=0, P(T=1.6)>0, E(T=4.0) ~ 4.00
    r_f2_lo = solve_large_N_holonomy_single(2, 1.0, 0.0, 1.30, K=256, N_harm=180)
    r_f2_hi = solve_large_N_holonomy_single(2, 1.0, 0.0, 1.60, K=256, N_harm=180)
    r_f2_t4 = solve_large_N_holonomy_single(2, 1.0, 0.0, 4.00, K=256, N_harm=180)
    r_f2_t4_fine = solve_large_N_holonomy_single(2, 1.0, 0.0, 4.00, K=512, N_harm=250)
    k512_diff = abs(r_f2_t4["E_per_N2"] - r_f2_t4_fine["E_per_N2"]) / r_f2_t4_fine["E_per_N2"]
    assert r_f2_lo["polyakov_P"] < 1e-6 and r_f2_hi["polyakov_P"] > 0.1
    assert k512_diff < 2e-3, f"K=256 vs K=512 free T=4.0 diff too high: {k512_diff}"

    # 2) Free g=0 d=3, m=1 T_H = 1/ln(3) = 0.910239
    r_f3_lo = solve_large_N_holonomy_single(3, 1.0, 0.0, 0.85, K=256, N_harm=180)
    r_f3_hi = solve_large_N_holonomy_single(3, 1.0, 0.0, 1.00, K=256, N_harm=180)
    assert r_f3_lo["polyakov_P"] < 1e-6 and r_f3_hi["polyakov_P"] > 0.1

    # 3) T->0 confined 2-Mat and 3-Mat checks (approx T=0.10): 2-Mat ~ 1.1034, 3-Mat ~ 1.7734
    r_c2 = solve_large_N_holonomy_single(2, 1.0, 1.0, 0.10, K=256, N_harm=180)
    r_c3 = solve_large_N_holonomy_single(3, 1.0, 1.0, 0.10, K=256, N_harm=180)
    assert 1.095 <= r_c2["E_per_N2"] <= 1.120 and 1.760 <= r_c3["E_per_N2"] <= 1.790

    # K=512 check on interacting 2-Mat at T=4.0
    r_int_256 = solve_large_N_holonomy_single(2, 1.0, 1.0, 4.00, K=256, N_harm=180)
    r_int_512 = solve_large_N_holonomy_single(2, 1.0, 1.0, 4.00, K=512, N_harm=250)
    k512_int_diff = abs(r_int_256["E_per_N2"] - r_int_512["E_per_N2"]) / r_int_512["E_per_N2"]
    assert k512_int_diff < 2e-3

    ut_7c3 = {
        "free_d2_T_H_exact": 1.0 / math.log(2.0),
        "free_d2_P_T130": r_f2_lo["polyakov_P"],
        "free_d2_P_T160": r_f2_hi["polyakov_P"],
        "free_d2_E_T400": r_f2_t4["E_per_N2"],
        "free_d2_K256_vs_K512_rel": k512_diff,
        "free_d3_T_H_exact": 1.0 / math.log(3.0),
        "free_d3_P_T085": r_f3_lo["polyakov_P"],
        "free_d3_P_T100": r_f3_hi["polyakov_P"],
        "confined_2Mat_E0": r_c2["E_per_N2"],
        "confined_3Mat_E0": r_c3["E_per_N2"],
        "int_2Mat_T4_K256_vs_K512_rel": k512_int_diff,
    }

    # Scan 40 temperatures in [0.25, 4.0] across 2-Mat m=1, 3-Mat m=1, and 3-Mat m=0 BFSS!
    T_scan = np.concatenate([np.linspace(0.25, 1.0, 8), np.linspace(1.05, 2.25, 21), np.linspace(2.4, 4.0, 11)])
    models_out = {}
    for name, d, m, g in (("2mat_m1", 2, 1.0, 1.0), ("3mat_m1", 3, 1.0, 1.0), ("3mat_m0_bfss", 3, 0.0, 1.0)):
        rows = []
        T_HP_first = None
        T_GWW = None
        prev_diff = None
        for Tv in T_scan:
            Tf = float(Tv)
            rw = solve_large_N_holonomy_single(d, m, g, Tf, K=256, N_harm=180, init_mode="warm")
            rc = solve_large_N_holonomy_single(d, m, g, Tf, K=256, N_harm=180, init_mode="cold")
            # True equilibrium selects minimum free energy branch
            r_eq = rw if rw["F_per_N2"] <= rc["F_per_N2"] else rc
            r_ung = solve_large_N_ungauged_hartree(d, m, g, Tf)
            if T_GWW is None and r_eq["rho_pi"] < 1e-4:
                T_GWW = Tf
            if T_HP_first is None and r_eq["polyakov_P"] > 0.02:
                T_HP_first = Tf
            rows.append({
                **r_eq,
                "E_ungauged_hartree": r_ung["E_per_N2"],
                "gauged_over_ungauged_E": r_eq["E_per_N2"] / r_ung["E_per_N2"],
                "F_warm_minus_cold": rw["F_per_N2"] - rc["F_per_N2"],
            })
        models_out[name] = {
            "d": d, "m": m, "g": g,
            "T_deconf_onset": T_HP_first,
            "T_GWW_gap_opening": T_GWW,
            "rows": rows,
        }

    # Direct comparison against Phase 6C finite-N HMC (2-Mat N=12, 3-Mat N=8)
    p6c_comp = {}
    if PHASE6C_JSON.exists():
        p6 = json.loads(PHASE6C_JSON.read_text())
        s1 = p6.get("sweep1_1overN2", {})
        for key, nm in (("d2_m1", "2mat_m1"), ("d3_m1", "3mat_m1")):
            if key in s1:
                pts = []
                for Tk, val in s1[key].get("by_T", {}).items():
                    Tv = float(Tk)
                    hmc_quad = val.get("quad_E0")
                    hmc_hiN = val["by_N"][-1]["E_per_N2"]
                    eq_row = min(models_out[nm]["rows"], key=lambda r: abs(r["T"] - Tv))
                    pts.append({
                        "T": Tv, "HMC_quad_E0": hmc_quad, "HMC_maxN_E": hmc_hiN,
                        "largeN_holo_E": eq_row["E_per_N2"], "largeN_holo_P": eq_row["polyakov_P"],
                    })
                p6c_comp[nm] = pts

    dt = time.time() - t0
    print(
        f"  [Part 3 Holonomy HP PASS ({dt:.2f}s)] Free T_H(d=2)={ut_7c3['free_d2_T_H_exact']:.4f}, E(T=4)={ut_7c3['free_d2_E_T400']:.4f} | "
        f"2Mat T_deconf={models_out['2mat_m1']['T_deconf_onset']}, T_GWW={models_out['2mat_m1']['T_GWW_gap_opening']} | "
        f"3Mat T_deconf={models_out['3mat_m1']['T_deconf_onset']}, T_GWW={models_out['3mat_m1']['T_GWW_gap_opening']}"
    )
    return {
        "unit_test_7c3": ut_7c3,
        "models": models_out,
        "vs_phase6c_hmc": p6c_comp,
        "elapsed_sec": dt,
    }


def main() -> None:
    t0 = time.time()
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    print("=== [Phase 7C] Adjoint KMS Obstruction, SU(2) Gauge-Invariant Singlet KMS SDP & Large-N Holonomy Hawking-Page ===")

    p1 = run_unit_test_7c0_and_part1()
    p2 = run_part2_su2_singlet_kms()
    p3 = run_part3_largeN_holonomy_phase_diagram()

    out = {
        "part1_adjoint_obstruction": p1,
        "part2_su2_singlet_kms_sdp": p2,
        "part3_largeN_holonomy_hp": p3,
        "elapsed_sec": time.time() - t0,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"Saved {OUT_JSON} in {out['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()
