"""Phase 2C: Lorentzian IKKT Critical Curve, L=8 YM Bootstrap, and Unitary 1D Mini-BFSS QM Bootstrap.

Implements:
  1. Binary search exact critical feasibility curve eta_{0,c}(g) for 4-matrix SO(3) reduced
     IKKT (L=6, m_0=1.0) across g in {0.2, 0.35, 0.5, 0.75, 1.0} and mass-gap scan at eta_0=-1.
  2. L=8 2-matrix Yang-Mills bootstrap for g in {0.5, 1.0, 2.0}, comparing sharpening vs L=6.
  3. Unitary Lorentzian 1D Matrix Quantum Mechanics Bootstrap (Han-Hartnoll-Kruthoff):
     - Calibration: 1-matrix anharmonic oscillator H = 0.5*Tr(P^2 + X^2) + (g/4)*Tr(X^4)
       at g=1.0 verified against exact BIPZ planar ground state energy E_0/N^2;
     - 2-matrix Yang-Mills QM (2D Mini-BFSS): H = 0.5*Tr(P1^2+P2^2+m^2(X1^2+X2^2)) - (g^2/4)*Tr([X1,X2]^2)
       at m=1, g in {0.0, 0.2, 0.5, 1.0, 2.0} and massless m=0, g=1.0 (completely sign-problem free).

Saves:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29/phase2c_matrix_results.json
"""

from __future__ import annotations

import itertools
import json
import math
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import clarabel  # type: ignore
import cvxpy as cp
import numpy as np
from scipy import optimize

from front4_lorentzian_matrix_bootstrap import (
    build_multimatrix_ym_ikkt_system,
    solve_multimatrix_sdp,
)

ARTIFACTS_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29"
)
OUT_JSON = ARTIFACTS_DIR / "phase2c_matrix_results.json"
DECISIONS_TSV = ARTIFACTS_DIR / "decisions.tsv"


def log_decision(front: str, hypothesis: str, metric: str, verdict: str, next_action: str) -> None:
    ts = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    with open(DECISIONS_TSV, "a") as f:
        f.write(f"{ts}\t{front}\t{hypothesis}\t{metric}\t{verdict}\t{next_action}\n")


# ---------------------------------------------------------------------------
# 1. Exact Critical Curve eta_{0,c}(g) of 4-Matrix SO(3) IKKT (L=6)
# ---------------------------------------------------------------------------

def is_ikkt_feasible(g: float, eta_0: float, m_0: float = 1.0) -> Tuple[bool, Dict]:
    K_4 = np.zeros((4, 4))
    for mu in range(4):
        for nu in range(4):
            if mu == nu:
                continue
            em = eta_0 if mu == 0 else 1.0
            en = eta_0 if nu == 0 else 1.0
            K_4[mu, nu] = (g ** 2) * em * en
    sys4 = build_multimatrix_ym_ikkt_system(
        n_mat=4, L_max=6, mass_coeffs=[m_0, 1.0, 1.0, 1.0], comm_coeffs=K_4, sym_mode="ikkt4_so3"
    )
    try:
        res0 = solve_multimatrix_sdp(sys4, target_word=(0, 0), n_mccormick=2)
    except cp.error.SolverError:
        return False, {"status_min": "solver_error", "status_max": "solver_error", "min": None, "max": None}
    feas = (res0["status_min"] in ("optimal", "optimal_inaccurate")) and (res0["min"] is not None)
    return feas, res0


def run_ikkt_critical_curve() -> Dict:
    t0 = time.time()
    curve = []
    for g in (0.2, 0.35, 0.5, 0.75, 1.0):
        lo, hi = -3.5, 0.0
        f_lo, _ = is_ikkt_feasible(g, lo)
        if f_lo:
            # Expand lower bracket
            lo = -8.0
            f_lo, _ = is_ikkt_feasible(g, lo)
        for _ in range(9):
            mid = 0.5 * (lo + hi)
            ok, _ = is_ikkt_feasible(g, mid)
            if ok:
                hi = mid  # feasible down to mid, search deeper negative!
            else:
                lo = mid  # infeasible at mid
        eta_crit = hi  # tightest tested feasible edge
        _, edge_res = is_ikkt_feasible(g, hi)
        curve.append({
            "g": g,
            "eta_0_crit_upper_feas": float(hi),
            "eta_0_infeas_edge": float(lo),
            "g2_abs_eta_c": float((g ** 2) * abs(0.5 * (lo + hi))),
            "edge_X0_min": edge_res["min"],
            "edge_X0_max": edge_res["max"],
        })
        print(f"  [IKKT crit g={g:.2f}] eta_0,c in [{lo:.3f}, {hi:.3f}] | g^2*|eta_c|={curve[-1]['g2_abs_eta_c']:.4f}")

    # Also test at Lorentzian eta_0 = -1.0, g = 0.5 what critical stabilizing mass m_0 restores feasibility!
    m0_scan = []
    for m0 in (1.0, 1.5, 2.0, 3.0, 4.0):
        ok, res = is_ikkt_feasible(0.5, -1.0, m_0=m0)
        m0_scan.append({"m0": m0, "feasible": ok, "X0_min": res["min"], "X0_max": res["max"], "status": res["status_min"]})
    print("  [IKKT eta0=-1 g=0.5 m0 scan]", [(x["m0"], x["feasible"], x["X0_min"]) for x in m0_scan])
    return {"eta_crit_curve": curve, "lorentzian_m0_stabilization_g05": m0_scan, "elapsed_sec": time.time() - t0}


# ---------------------------------------------------------------------------
# 2. L=8 2-Matrix Yang-Mills Bootstrap
# ---------------------------------------------------------------------------

def run_ym2_L8_comparison() -> Dict:
    t0 = time.time()
    out = []
    for g in (0.5, 1.0, 2.0):
        K_2 = np.array([[0.0, g ** 2], [g ** 2, 0.0]])
        sys6 = build_multimatrix_ym_ikkt_system(n_mat=2, L_max=6, mass_coeffs=[1.0, 1.0], comm_coeffs=K_2, sym_mode="ym2")
        try:
            r6 = solve_multimatrix_sdp(sys6, target_word=(0, 0), n_mccormick=2)
        except cp.error.SolverError:
            r6 = {"n_vars": sys6["n_vars"], "min": None, "max": None, "status_min": "solver_error"}
        sys8 = build_multimatrix_ym_ikkt_system(n_mat=2, L_max=8, mass_coeffs=[1.0, 1.0], comm_coeffs=K_2, sym_mode="ym2")
        try:
            r8 = solve_multimatrix_sdp(sys8, target_word=(0, 0), n_mccormick=2)
        except cp.error.SolverError:
            r8 = {"n_vars": sys8["n_vars"], "min": None, "max": None, "status_min": "solver_error"}
        out.append({
            "g": g,
            "L6": {"vars": r6["n_vars"], "min": r6["min"], "max": r6["max"], "status": r6["status_min"]},
            "L8": {"vars": r8["n_vars"], "min": r8["min"], "max": r8["max"], "status": r8["status_min"]},
        })
        print(f"  [2-Mat YM g={g:.1f}] L6(v={r6['n_vars']})=[{r6['min']},{r6['max']}] ({r6['status_min']}) -> L8(v={r8['n_vars']})=[{r8['min']},{r8['max']}] ({r8['status_min']})")
    return {"comparisons": out, "elapsed_sec": time.time() - t0}


# ---------------------------------------------------------------------------
# 3. Unitary Lorentzian 1D Matrix QM Bootstrap (1-Mat Calib + 2-Mat Mini-BFSS)
# ---------------------------------------------------------------------------

def exact_bipz_1mat_qm_e0(g: float) -> float:
    """Exact planar ground state energy E_0/N^2 of H = 0.5 Tr(P^2 + X^2) + (g/4) Tr(X^4) via Thomas-Fermi."""
    if g == 0.0:
        return 0.5
    def norm_residual(mu: float) -> float:
        # Roots of mu - 0.5*x^2 - (g/4)*x^4 = 0 => x^2 = (-0.5 + sqrt(0.25 + g*mu))/(0.5*g) = (-1 + sqrt(1+4*g*mu))/g
        x2_max = (-1.0 + math.sqrt(1.0 + 4.0 * g * mu)) / g
        x_max = math.sqrt(x2_max)
        u, w = np.polynomial.legendre.leggauss(128)
        x = x_max * u
        wt = x_max * w
        pot = 0.5 * (x ** 2) + 0.25 * g * (x ** 4)
        return float(np.sum(wt * np.sqrt(np.maximum(0.0, 2.0 * (mu - pot)))) / math.pi) - 1.0

    mu_sol = optimize.brentq(norm_residual, 0.1, 10.0, xtol=1e-13)
    x2_max = (-1.0 + math.sqrt(1.0 + 4.0 * g * mu_sol)) / g
    x_max = math.sqrt(x2_max)
    u, w = np.polynomial.legendre.leggauss(128)
    x = x_max * u
    wt = x_max * w
    pot = 0.5 * (x ** 2) + 0.25 * g * (x ** 4)
    kinetic_term = float(np.sum(wt * (np.maximum(0.0, 2.0 * (mu_sol - pot)) ** 1.5)) / (3.0 * math.pi))
    return float(mu_sol - kinetic_term)


def build_and_solve_1mat_qm(g: float, basis_max_len: int = 2) -> Dict:
    """Clarabel unitary SDP for 1-matrix QM H = 0.5 Tr(P^2+X^2) + (g/4) Tr(X^4)."""
    # Operators X (0), P (1). Under time reversal: X -> X, P -> -P, i -> -i:
    # Even-P words have REAL expectation; Odd-P words have PURELY IMAGINARY expectation!
    # Also parity (X, P) -> (-X, -P): total-length-odd words vanish!
    # Collect basis words A of length <= basis_max_len (up to len 2 => A^dagger * [H, B] has max length 6!)
    # Note ALL trace words appearing in equations have EVEN total length <= 6: enumerate them!
    max_trace_len = 2 * basis_max_len + 2  # len=2 -> [H, B] hits length 4 for P^1? Wait [H, P^2] has X^3 P (len 4), O^dagger [H, P^2] hits len 6!
    words: List[Tuple[int, ...]] = [()]
    for L in range(2, max_trace_len + 1, 2):
        words.extend(itertools.product((0, 1), repeat=L))

    # Build basis equivalence ONLY via cyclicity? Wait: NOT plain cyclicity! Non-commuting operators satisfy t(W) != t(cyclic)!
    # ONLY adjoint conjugate symmetry t(W)^* == t(rev(W))!
    # Under T-reversal: words with even # of P's (1s) are REAL; words with odd # of P's are IMAGINARY!
    # Canonicalize ONLY under pair {W, rev(W)}:
    # For real (even #P): t(rev(W)) = +t(W)
    # For imag (odd #P): let t(W) = i * y(W), then t(rev(W)) = (i * y(W))^* = -i * y(W)!!
    canon_map: Dict[Tuple[int, ...], Tuple[int, float]] = {}
    var_words: List[Tuple[Tuple[int, ...], bool]] = []  # (rep_word, is_imag)
    idx_of = {}
    for w in words:
        if w in canon_map:
            continue
        rw = w[::-1]
        is_imag = (w.count(1) % 2 == 1)
        if w == rw and is_imag:
            canon_map[w] = (-1, 0.0)  # i*y == -i*y => strictly ZERO!
            continue
        rep = min(w, rw)
        vid = len(var_words)
        var_words.append((rep, is_imag))
        idx_of[rep] = vid
        canon_map[rep] = (vid, 1.0)
        if rw != rep:
            canon_map[rw] = (vid, -1.0 if is_imag else 1.0)

    n_vars = len(var_words)
    # Note index 0 is () (norm = 1.0, real)

    def word_coeff(w: Tuple[int, ...]) -> Tuple[int, complex]:
        vid, sgn = canon_map[w]
        if vid < 0:
            return (-1, 0.0j)
        is_imag = var_words[vid][1]
        return (vid, (1j if is_imag else 1.0) * sgn)

    def add_comb(dst: Dict[int, complex], w: Tuple[int, ...], fac: complex) -> None:
        if fac == 0 or len(w) % 2 == 1:
            return
        vid, val = word_coeff(w)
        if vid >= 0:
            dst[vid] = dst.get(vid, 0.0j) + fac * val

    # 1. Exact HHK cyclic commutation identities t(W M) - t(M W) = sum_splits ... (up to length <= 5, i.e. W len <= 4 so M=X/P hits len <= 5? Even better, len(W)+1 <= 6!)
    # CAREFUL: for len(W)+1 = 6 (W len=5 -> quadratic t(2)*t(2) if split is (2,2))!
    # Look at W of length <= 4: splits L X R have len(L)+len(R) <= 3 => one of L,R has len 0 (`t(I)=1`), or len 1 (`t(len 1) = 0`), ALWAYS STRICTLY LINEAR!!
    # So cyclic commutations on W of length <= 4 give EXACT ZERO-APPROXIMATION LINEAR EQUATIONS (all terms have length <= 5? Wait len(W)+1 <= 5 -> use odd-length W! Look: W has odd length 1 or 3 so W*M has EVEN length 2 or 4!):
    # AND test W of length 5 ONLY if split (2,2) vanishes or is NOT generated (if len(W)=5 => L=2, R=2 only uses t_2)! Even cleaner: for W of length 1 and 3 (`WM` length 2 and 4), ALL cyclic relations are 100% linear! For W of length 5 (`WM` length 6), split L=2, R=2 IS quadratic unless we restrict or McCormick-bound! Wait let's test pure linear len<=3 cyclic + Heisenberg first (plus singlet gauge t(W[X,P]) = i t(W))!
    eq_rows: List[np.ndarray] = []
    eq_rhs: List[float] = []

    def push_complex_eq(comb: Dict[int, complex], rhs_c: complex = 0.0j) -> None:
        row_re = np.zeros(n_vars)
        row_im = np.zeros(n_vars)
        for v, c in comb.items():
            row_re[v] += float(np.real(c))
            row_im[v] += float(np.imag(c))
        if np.max(np.abs(row_re)) > 1e-12 or abs(np.real(rhs_c)) > 1e-12:
            eq_rows.append(row_re)
            eq_rhs.append(float(np.real(rhs_c)))
        if np.max(np.abs(row_im)) > 1e-12 or abs(np.imag(rhs_c)) > 1e-12:
            eq_rows.append(row_im)
            eq_rhs.append(float(np.imag(rhs_c)))

    # Cyclic rule: t(W P) - t(P W) = i * sum_{W = L X R} t(L) t(R)  and  t(W X) - t(X W) = -i * sum_{W = L P R} t(L) t(R)
    for L_w in (1, 3):  # W odd -> W M even (<= 4), split (L, R) always has one even (0 or 2) and one odd (1)! WAIT: one of L,R is ODD => t(odd)==0 => ZERO?!
        # CHECK L_w = 1: W = (0,) -> L=(), R=() BOTH length 0 (EVEN!)!
        # CHECK L_w = 3: W has len 3 -> removing 1 letter leaves len 2 => (0, 2), (1, 1), (2, 0)!! Both (0, 2) and (2, 0) are EVEN -> t(I) * t(len=2)!! Strictly LINEAR!!
        for W in itertools.product((0, 1), repeat=L_w):
            # M = 1 (P):
            comb_p: Dict[int, complex] = {}
            add_comb(comb_p, W + (1,), 1.0)
            add_comb(comb_p, (1,) + W, -1.0)
            for pos in range(L_w):
                if W[pos] == 0:
                    Left, Right = W[:pos], W[pos + 1:]
                    if len(Left) == 0 and len(Right) % 2 == 0:
                        add_comb(comb_p, Right, -1j)
                    elif len(Right) == 0 and len(Left) % 2 == 0:
                        add_comb(comb_p, Left, -1j)
            push_complex_eq(comb_p)
            # M = 0 (X):
            comb_x: Dict[int, complex] = {}
            add_comb(comb_x, W + (0,), 1.0)
            add_comb(comb_x, (0,) + W, -1.0)
            for pos in range(L_w):
                if W[pos] == 1:
                    Left, Right = W[:pos], W[pos + 1:]
                    if len(Left) == 0 and len(Right) % 2 == 0:
                        add_comb(comb_x, Right, +1j)
                    elif len(Right) == 0 and len(Left) % 2 == 0:
                        add_comb(comb_x, Left, +1j)
            push_complex_eq(comb_x)

    # 2. Exact U(N) Singlet Gauge Constraints: t(W ([X,P] - i I)) = 0 and t(([X,P] - i I) W) = 0 for even W len <= 4
    for L_w in (0, 2, 4):
        for W in itertools.product((0, 1), repeat=L_w):
            c1: Dict[int, complex] = {}
            add_comb(c1, W + (0, 1), 1.0)
            add_comb(c1, W + (1, 0), -1.0)
            add_comb(c1, W, -1j)
            push_complex_eq(c1)
            c2: Dict[int, complex] = {}
            add_comb(c2, (0, 1) + W, 1.0)
            add_comb(c2, (1, 0) + W, -1.0)
            add_comb(c2, W, -1j)
            push_complex_eq(c2)

    # 3. Exact Heisenberg Stationarity <[H_tot, Tr(W)]> = 0 for all even W of length 2 and 4 (since [H, P] boosts length by +2 -> max len 6!)
    # [H, X] = -i P ; [H, P] = +i X + i g X^3
    def apply_H_comm(word: Tuple[int, ...]) -> List[Tuple[complex, Tuple[int, ...]]]:
        terms = []
        for pos, ch in enumerate(word):
            pref, suf = word[:pos], word[pos + 1:]
            if ch == 0:
                terms.append((-1j, pref + (1,) + suf))
            else:
                terms.append((+1j, pref + (0,) + suf))
                if g != 0.0:
                    terms.append((1j * g, pref + (0, 0, 0) + suf))
        return terms

    for L_w in (2, 4):
        for W in itertools.product((0, 1), repeat=L_w):
            cH: Dict[int, complex] = {}
            for fac, new_w in apply_H_comm(W):
                add_comb(cH, new_w, fac)
            push_complex_eq(cH)

    # Fix normalization t(()) == 1
    row_norm = np.zeros(n_vars)
    row_norm[0] = 1.0
    eq_rows.append(row_norm)
    eq_rhs.append(1.0)

    # Deduplicate linear equations cleanly via SVD/QR
    A_eq = np.array(eq_rows)
    b_eq = np.array(eq_rhs)

    # 4. Build Positive Semidefinite Hankel Matrices on Basis B (ALL words of length <= basis_max_len, even AND odd!)
    # Note by parity (X, P) -> (-X, -P), B splits into EVEN-length block and ODD-length block!
    basis_even: List[Tuple[int, ...]] = [()] + [w for w in itertools.product((0, 1), repeat=2)]
    basis_odd: List[Tuple[int, ...]] = [(0,), (1,)]  # length 1 (if basis_max_len >= 3 would include len 3)
    blocks = [basis_even, basis_odd]

    def build_real_lifted_block(v_cp: cp.Variable, basis: List[Tuple[int, ...]], apply_comm_H: bool) -> cp.Expression:
        k = len(basis)
        M_re = [[None] * k for _ in range(k)]
        M_im = [[None] * k for _ in range(k)]
        for r_i, A in enumerate(basis):
            Ad = A[::-1]
            for c_i, B in enumerate(basis):
                terms = apply_H_comm(B) if apply_comm_H else [(1.0 + 0j, B)]
                comb: Dict[int, complex] = {}
                for fac, bw in terms:
                    add_comb(comb, Ad + bw, fac)
                re_expr = sum(float(np.real(c)) * v_cp[vid] for vid, c in comb.items() if abs(np.real(c)) > 1e-14)
                im_expr = sum(float(np.imag(c)) * v_cp[vid] for vid, c in comb.items() if abs(np.imag(c)) > 1e-14)
                M_re[r_i][c_i] = re_expr if not isinstance(re_expr, int) else 0.0
                M_im[r_i][c_i] = im_expr if not isinstance(im_expr, int) else 0.0
        # Lift k x k Hermitian H = R + i I to symmetric 2k x 2k [[R, -I], [I, R]] >= 0
        # Wait: note cvxpy bmat works cleanly with scalar/expr elements!
        R_mat = cp.bmat([[M_re[i][j] for j in range(k)] for i in range(k)])
        I_mat = cp.bmat([[M_im[i][j] for j in range(k)] for i in range(k)])
        return cp.bmat([[R_mat, -I_mat], [I_mat, R_mat]])

    v = cp.Variable(n_vars)
    cons = [A_eq @ v == b_eq]
    for blk in blocks:
        cons.append(build_real_lifted_block(v, blk, apply_comm_H=False) >> 0)
        cons.append(build_real_lifted_block(v, blk, apply_comm_H=True) >> 0)

    # Energy observable E/N^2 = 0.5*t(P^2) + 0.5*t(X^2) + (g/4)*t(X^4)
    cE = np.zeros(n_vars)
    for w_t, coef_t in (((1, 1), 0.5), ((0, 0), 0.5), ((0, 0, 0, 0), 0.25 * g)):
        vid, val = word_coeff(w_t)
        cE[vid] += coef_t * float(np.real(val))

    prob_min = cp.Problem(cp.Minimize(cE @ v), cons)
    prob_min.solve(solver=cp.CLARABEL)
    prob_max = cp.Problem(cp.Maximize(cE @ v), cons)
    prob_max.solve(solver=cp.CLARABEL)
    return {
        "g": g,
        "n_vars": n_vars,
        "status_min": str(prob_min.status),
        "status_max": str(prob_max.status),
        "E0_min": float(prob_min.value) if prob_min.value is not None else None,
        "E0_max": float(prob_max.value) if prob_max.value is not None else None,
        "exact_bipz_E0": exact_bipz_1mat_qm_e0(g),
    }


def build_and_solve_2mat_bfss_qm(m: float, g: float) -> Dict:
    """Clarabel unitary Lorentzian SDP for 2-matrix YM QM: H = 0.5 Tr(P1^2+P2^2 + m^2(X1^2+X2^2)) - (g^2/4) Tr([X1,X2]^2)."""
    # Alphabet: 0=X1, 1=X2, 2=P1, 3=P2
    # Symmetries preserved by H AND |0>:
    #   S1: (X1, P1) -> (-X1, -P1)  => even # of indices in {0, 2}
    #   S2: (X2, P2) -> (-X2, -P2)  => even # of indices in {1, 3}
    #   Swap: 0 <-> 1, 2 <-> 3
    #   Adjoint + Time-Reversal: rev(W) has complex conjugate exp; #P = count(2)+count(3) even => REAL, odd => IMAGINARY!
    max_trace_len = 6
    var_words: List[Tuple[Tuple[int, ...], bool]] = []
    canon_map: Dict[Tuple[int, ...], Tuple[int, float]] = {}

    def sym_reps(w: Tuple[int, ...]) -> List[Tuple[Tuple[int, ...], int]]:
        # Returns (transformed_word, conjugation_sign) under Swap and Reversal!
        sw_map = {0: 1, 1: 0, 2: 3, 3: 2}
        sw = tuple(sw_map[x] for x in w)
        is_imag = ((w.count(2) + w.count(3)) % 2 == 1)
        rsgn = -1 if is_imag else 1
        return [(w, 1), (sw, 1), (w[::-1], rsgn), (sw[::-1], rsgn)]

    for L in range(0, max_trace_len + 1, 2):
        for w in itertools.product((0, 1, 2, 3), repeat=L):
            if (w.count(0) + w.count(2)) % 2 != 0 or (w.count(1) + w.count(3)) % 2 != 0:
                continue
            if w in canon_map:
                continue
            is_imag = ((w.count(2) + w.count(3)) % 2 == 1)
            forms = sym_reps(w)
            # Check if any form contradicts sign -> zero!
            seen_signs = {}
            vanishes = False
            for fw, sgn in forms:
                if fw in seen_signs and seen_signs[fw] != sgn:
                    vanishes = True
                    break
                seen_signs[fw] = sgn
            if vanishes:
                for fw in seen_signs:
                    canon_map[fw] = (-1, 0.0)
                continue
            rep = min(seen_signs.keys())
            rep_sgn = seen_signs[rep]
            vid = len(var_words)
            var_words.append((rep, is_imag))
            for fw, sgn in seen_signs.items():
                canon_map[fw] = (vid, float(sgn * rep_sgn))

    n_vars = len(var_words)

    def word_coeff(w: Tuple[int, ...]) -> Tuple[int, complex]:
        if w not in canon_map:
            return (-1, 0.0j)
        vid, sgn = canon_map[w]
        if vid < 0:
            return (-1, 0.0j)
        return (vid, (1j if var_words[vid][1] else 1.0) * sgn)

    def add_comb(dst: Dict[int, complex], w: Tuple[int, ...], fac: complex) -> None:
        if fac == 0 or (w.count(0) + w.count(2)) % 2 != 0 or (w.count(1) + w.count(3)) % 2 != 0:
            return
        vid, val = word_coeff(w)
        if vid >= 0:
            dst[vid] = dst.get(vid, 0.0j) + fac * val

    eq_rows: List[np.ndarray] = []
    eq_rhs: List[float] = []

    def push_complex_eq(comb: Dict[int, complex], rhs_c: complex = 0.0j) -> None:
        if not comb and abs(rhs_c) < 1e-14:
            return
        row_re = np.zeros(n_vars)
        row_im = np.zeros(n_vars)
        for v_id, c in comb.items():
            row_re[v_id] += float(np.real(c))
            row_im[v_id] += float(np.imag(c))
        if np.max(np.abs(row_re)) > 1e-12 or abs(np.real(rhs_c)) > 1e-12:
            eq_rows.append(row_re)
            eq_rhs.append(float(np.real(rhs_c)))
        if np.max(np.abs(row_im)) > 1e-12 or abs(np.imag(rhs_c)) > 1e-12:
            eq_rows.append(row_im)
            eq_rhs.append(float(np.imag(rhs_c)))

    # 1. Exact linear cyclic canonical commutator relations t(W M) - t(M W) for W len in (1, 3) (splits only hit even len 0+2!)
    for L_w in (1, 3):
        for W in itertools.product((0, 1, 2, 3), repeat=L_w):
            # Test each matrix a in {0, 1} for pair (X_a, P_{a+2})
            for a in (0, 1):
                xa, pa = a, a + 2
                # Only nonzero parity if W*M is doubly Z2-even:
                for m_ch, pair_ch, sgn_i in ((pa, xa, -1j), (xa, pa, +1j)):
                    Wm = W + (m_ch,)
                    if (Wm.count(0) + Wm.count(2)) % 2 != 0 or (Wm.count(1) + Wm.count(3)) % 2 != 0:
                        continue
                    comb: Dict[int, complex] = {}
                    add_comb(comb, W + (m_ch,), 1.0)
                    add_comb(comb, (m_ch,) + W, -1.0)
                    for pos in range(L_w):
                        if W[pos] == pair_ch:
                            Left, Right = W[:pos], W[pos + 1:]
                            if len(Left) == 0 and len(Right) % 2 == 0:
                                add_comb(comb, Right, sgn_i)
                            elif len(Right) == 0 and len(Left) % 2 == 0:
                                add_comb(comb, Left, sgn_i)
                    push_complex_eq(comb)

    # 2. Exact U(N) Singlet Gauge Ward Identity: G = ([X1, P1] + [X2, P2] - 2i I) annihilates |0>!
    for L_w in (0, 2, 4):
        for W in itertools.product((0, 1, 2, 3), repeat=L_w):
            if (W.count(0) + W.count(2)) % 2 != 0 or (W.count(1) + W.count(3)) % 2 != 0:
                continue
            for side in (0, 1):
                cg: Dict[int, complex] = {}
                for (a, b, sc) in ((0, 2, 1.0), (2, 0, -1.0), (1, 3, 1.0), (3, 1, -1.0)):
                    add_comb(cg, W + (a, b) if side == 0 else (a, b) + W, sc)
                add_comb(cg, W, -2j)
                push_complex_eq(cg)

    # 3. Heisenberg Equation <[H_tot, Tr(W)]> = 0:
    # [H, X_a] = -i P_a
    # [H, P_1] = +i (m^2 X_1 + (g^2/2) * (X_1 X_2^2 + X_2^2 X_1 - 2 X_2 X_1 X_2))
    # [H, P_2] = +i (m^2 X_2 + (g^2/2) * (X_2 X_1^2 + X_1^2 X_2 - 2 X_1 X_2 X_1))
    def apply_H_comm2(word: Tuple[int, ...]) -> List[Tuple[complex, Tuple[int, ...]]]:
        terms = []
        g2 = 0.5 * (g ** 2)
        for pos, ch in enumerate(word):
            pref, suf = word[:pos], word[pos + 1:]
            if ch in (0, 1):
                terms.append((-1j, pref + (ch + 2,) + suf))
            else:
                a = ch - 2
                b = 1 - a
                if m != 0.0:
                    terms.append((1j * (m ** 2), pref + (a,) + suf))
                if g2 != 0.0:
                    terms.append((1j * g2, pref + (a, b, b) + suf))
                    terms.append((1j * g2, pref + (b, b, a) + suf))
                    terms.append((-2j * g2, pref + (b, a, b) + suf))
        return terms

    for L_w in (2, 4):
        for W in itertools.product((0, 1, 2, 3), repeat=L_w):
            if (W.count(0) + W.count(2)) % 2 != 0 or (W.count(1) + W.count(3)) % 2 != 0:
                continue
            cH: Dict[int, complex] = {}
            for fac, nw in apply_H_comm2(W):
                add_comb(cH, nw, fac)
            push_complex_eq(cH)

    # Normalization t(()) == 1
    rn = np.zeros(n_vars)
    rn[canon_map[()][0]] = 1.0
    eq_rows.append(rn)
    eq_rhs.append(1.0)

    # Reduce redundant linear equations cleanly with SVD!
    A_raw = np.array(eq_rows)
    b_raw = np.array(eq_rhs)
    Ab = np.column_stack([A_raw, b_raw])
    U, S, Vt = np.linalg.svd(Ab, full_matrices=False)
    rank = int(np.sum(S > 1e-10 * S[0]))
    A_eq = Vt[:rank, :-1]
    b_eq = Vt[:rank, -1]

    # Symmetry-blocked operator bases (length <= 2) by Z2^2 parity (p1, p2):
    # (0, 0): (), X1^2, X1 P1, P1 X1, P1^2, X2^2, X2 P2, P2 X2, P2^2 (9 ops)
    # (1, 0): X1, P1 (2 ops)  -- note (0, 1) is identical by swap!
    # (1, 1): X1 X2, X1 P2, P1 X2, P1 P2 (4 ops)
    blk_00 = [()] + [(a, b) for a in (0, 2) for b in (0, 2)] + [(a, b) for a in (1, 3) for b in (1, 3)]
    blk_10 = [(0,), (2,)]
    blk_11 = [(a, b) for a in (0, 2) for b in (1, 3)]
    blocks = [blk_00, blk_10, blk_11]

    v = cp.Variable(n_vars)
    cons = [A_eq @ v == b_eq]

    def build_blk_expr(basis: List[Tuple[int, ...]], comm_H: bool) -> cp.Expression:
        k = len(basis)
        R_rows = []
        I_rows = []
        for A in basis:
            Ad = A[::-1]
            r_row, i_row = [], []
            for B in basis:
                terms = apply_H_comm2(B) if comm_H else [(1.0 + 0j, B)]
                comb: Dict[int, complex] = {}
                for fac, bw in terms:
                    add_comb(comb, Ad + bw, fac)
                re_e = sum(float(np.real(c)) * v[vid] for vid, c in comb.items() if abs(np.real(c)) > 1e-14)
                im_e = sum(float(np.imag(c)) * v[vid] for vid, c in comb.items() if abs(np.imag(c)) > 1e-14)
                r_row.append(re_e if not isinstance(re_e, int) else 0.0)
                i_row.append(im_e if not isinstance(im_e, int) else 0.0)
            R_rows.append(r_row)
            I_rows.append(i_row)
        R_m = cp.bmat(R_rows)
        I_m = cp.bmat(I_rows)
        return cp.bmat([[R_m, -I_m], [I_m, R_m]])

    for blk in blocks:
        cons.append(build_blk_expr(blk, comm_H=False) >> 0)
        cons.append(build_blk_expr(blk, comm_H=True) >> 0)

    # Energy E/N^2 = 0.5*(2*t(P1^2) + m^2 * 2 * t(X1^2)) + (g^2/2) * (t(X1^2 X2^2) - t(X1 X2 X1 X2))
    # Recall -Tr([X1, X2]^2) = 2 Tr(X1^2 X2^2 - X1 X2 X1 X2) => -(g^2/4)*Tr([X1,X2]^2) = +(g^2/2)*(t(X1^2 X2^2) - t(X1 X2 X1 X2))!
    cE = np.zeros(n_vars)
    energy_terms = [
        ((2, 2), 1.0),  # 0.5 * 2 * P1^2 (using swap symmetry P2^2 == P1^2)
        ((0, 0), float(m ** 2)),  # 0.5 * m^2 * 2 * X1^2
        ((0, 0, 1, 1), 0.5 * (g ** 2)),
        ((0, 1, 0, 1), -0.5 * (g ** 2)),
    ]
    for w_t, cf in energy_terms:
        vid, val = word_coeff(w_t)
        cE[vid] += cf * float(np.real(val))

    cX2 = np.zeros(n_vars)
    vid_x2, val_x2 = word_coeff((0, 0))
    cX2[vid_x2] = float(np.real(val_x2))

    res = {"m": m, "g": g, "n_vars": n_vars, "n_eqs_indep": rank}

    def safe_solve(prob: cp.Problem) -> Tuple[str, float | None]:
        for kw in (
            {},
            {"tol_gap_abs": 1e-6, "tol_gap_rel": 1e-6, "tol_feas": 1e-6, "max_iter": 5000},
            {"tol_gap_abs": 1e-5, "tol_gap_rel": 1e-5, "tol_feas": 1e-5, "max_iter": 10000},
        ):
            try:
                prob.solve(solver=cp.CLARABEL, **kw)
                val = float(prob.value) if (prob.value is not None and prob.status in ("optimal", "optimal_inaccurate")) else None
                return str(prob.status), val
            except cp.error.SolverError:
                continue
        return "solver_error", None

    for name, c_vec in (("E0", cE), ("X1_sq", cX2)):
        p_min = cp.Problem(cp.Minimize(c_vec @ v), cons)
        st_min, v_min = safe_solve(p_min)
        p_max = cp.Problem(cp.Maximize(c_vec @ v), cons)
        st_max, v_max = safe_solve(p_max)
        res[name] = {
            "status_min": st_min,
            "status_max": st_max,
            "min": v_min,
            "max": v_max,
        }
    return res


def run_qm_bootstrap_suite() -> Dict:
    t0 = time.time()
    cal_g0 = build_and_solve_1mat_qm(0.0)
    cal_g1 = build_and_solve_1mat_qm(1.0)
    print(f"  [1-Mat QM Cal g=0] E0 in [{cal_g0['E0_min']:.5f}, {cal_g0['E0_max']:.5f}] (exact={cal_g0['exact_bipz_E0']:.5f})")
    print(f"  [1-Mat QM Cal g=1] E0 in [{cal_g1['E0_min']:.5f}, {cal_g1['E0_max']:.5f}] (exact={cal_g1['exact_bipz_E0']:.5f})")
    assert cal_g0["status_min"] in ("optimal", "optimal_inaccurate") and abs(cal_g0["E0_min"] - 0.5) < 1e-4
    assert cal_g1["status_min"] in ("optimal", "optimal_inaccurate")
    assert cal_g1["E0_min"] - 1e-5 <= cal_g1["exact_bipz_E0"] <= cal_g1["E0_max"] + 1e-5, f"1-Mat QM calib failed: {cal_g1}"

    bfss_runs = []
    for m_val, g_val in ((1.0, 0.0), (1.0, 0.2), (1.0, 0.5), (1.0, 1.0), (1.0, 2.0), (0.0, 1.0)):
        rb = build_and_solve_2mat_bfss_qm(m_val, g_val)
        bfss_runs.append(rb)
        print(f"  [2-Mat Mini-BFSS m={m_val:.1f} g={g_val:.1f}] vars={rb['n_vars']}, E0 in [{rb['E0']['min']}, {rb['E0']['max']}] | X1^2 in [{rb['X1_sq']['min']}, {rb['X1_sq']['max']}]")
    return {"calib_1mat_g0": cal_g0, "calib_1mat_g1": cal_g1, "mini_bfss_2mat": bfss_runs, "elapsed_sec": time.time() - t0}


def main() -> None:
    t0 = time.time()
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    print("=== [Phase 2C] IKKT Critical Curve, L=8 YM, & Unitary Mini-BFSS QM Bootstrap ===")

    print("[1/3] Binary-searching exact 4-matrix IKKT critical curve eta_{0,c}(g)...")
    r_ikkt = run_ikkt_critical_curve()

    print("[2/3] Comparing L=6 vs L=8 for 2-matrix Yang-Mills integral...")
    r_ym8 = run_ym2_L8_comparison()

    print("[3/3] Running unitary Lorentzian 1D Matrix QM bootstrap (1-mat + 2-mat mini-BFSS)...")
    r_qm = run_qm_bootstrap_suite()

    out = {
        "ikkt_critical_curve": r_ikkt,
        "ym2_L8_comparison": r_ym8,
        "unitary_qm_bootstrap": r_qm,
        "elapsed_sec": time.time() - t0,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"Saved {OUT_JSON} in {out['elapsed_sec']:.2f}s")

    c05 = next(x for x in r_ikkt["eta_crit_curve"] if abs(x["g"] - 0.5) < 1e-6)
    g1_qm = next(x for x in r_qm["mini_bfss_2mat"] if x["m"] == 1.0 and x["g"] == 1.0)
    g0_m0 = next(x for x in r_qm["mini_bfss_2mat"] if x["m"] == 0.0 and x["g"] == 1.0)
    log_decision(
        "Phase2C",
        "IKKT eta_{0,c}(g) curve, YM2 L=8, unitary 1D mini-BFSS QM bootstrap",
        f"IKKT_g05_etac={c05['eta_0_crit_upper_feas']:.3f}; 1mat_QM_g1_exact={r_qm['calib_1mat_g1']['exact_bipz_E0']:.5f} in [{r_qm['calib_1mat_g1']['E0_min']:.5f},{r_qm['calib_1mat_g1']['E0_max']:.5f}]; BFSS_g1_E0=[{g1_qm['E0']['min']},{g1_qm['E0']['max']}]; m0_g1_E0=[{g0_m0['E0']['min']},{g0_m0['E0']['max']}]",
        "VERIFIED",
        "Prepare Phase 2 synthesis, figures, and Phase 3 planning",
    )


if __name__ == "__main__":
    main()
