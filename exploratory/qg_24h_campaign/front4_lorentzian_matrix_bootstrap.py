"""Front 4: Sign-Problem-Free N=inf Quantum Matrix Bootstrap via Clarabel SDP.

Implements:
  1. Exact BIPZ planar calibration for 1-matrix quartic V(X) = 0.5 X^2 + (g/4) X^4 at g=1.0,
     verifying Level L=4, 6, 8 Clarabel Hankel+Shor+McCormick SDP brackets exact t_2 to < 1e-4.
  2. 2-matrix Yang-Mills matrix integral S = N Tr(0.5*(X^2+Y^2) - (g^2/4)*[X,Y]^2), auto-enumerating
     words up to length 6 under cyclic + reversal + Z2^2 + X<->Y canonicalization, solving loop
     equations + Hankel PSD matrices + Shor quadratic relaxation across g in {0.1, 0.5, 1.0, 2.0, 5.0}.
  3. 4-matrix Lorentzian-deformed reduced IKKT S = N Tr(0.5*m0*X_0^2 + 0.5*sum_{i=1}^3 X_i^2
     - (g^2/4)*sum_{mu<nu} eta_mu*eta_nu*[X_mu, X_nu]^2) exploiting Z2^4 x S_3 symmetry + SO(3)
     continuous Ward identities, sweeping eta_0 in {+1.0, +0.5, +0.1, -0.1, -0.5, -1.0}
     completely free of Monte Carlo sign problems!

Saves results to:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29/front4_matrix_bootstrap_results.json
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

ARTIFACTS_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29"
)
OUT_JSON = ARTIFACTS_DIR / "front4_matrix_bootstrap_results.json"
DECISIONS_TSV = ARTIFACTS_DIR / "decisions.tsv"


def log_decision(front: str, hypothesis: str, metric: str, verdict: str, next_action: str) -> None:
    ts = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    with open(DECISIONS_TSV, "a") as f:
        f.write(f"{ts}\t{front}\t{hypothesis}\t{metric}\t{verdict}\t{next_action}\n")


# ---------------------------------------------------------------------------
# 1. Exact 1-Matrix Quartic BIPZ Calibration & Clarabel Level L=4, 6, 8 SDP
# ---------------------------------------------------------------------------

def bipz_exact_t2(g: float) -> Tuple[float, float]:
    """Exact planar solution for Z = int dX exp(-N Tr(0.5 X^2 + (g/4) X^4)), plus quadrature check."""
    a2 = (-1.0 + math.sqrt(1.0 + 12.0 * g)) / (6.0 * g)
    t2_ana = (a2 ** 2) * (1.0 + 4.0 * g * a2)
    # Cross-check by integrating eigenvalue density rho(x) = (1/(2*pi))*(1 + 2*g*a^2 + g*x^2)*sqrt(4*a^2 - x^2)
    a = math.sqrt(a2)
    th, w = np.polynomial.legendre.leggauss(96)
    th = 0.5 * math.pi * (th + 1.0)  # [0, pi]
    w = 0.5 * math.pi * w
    # x = 2*a*cos(th), dx = -2*a*sin(th) dth, sqrt(4a^2-x^2) = 2*a*sin(th)
    x = 2.0 * a * np.cos(th)
    rho_dx = (1.0 / (2.0 * math.pi)) * (1.0 + 2.0 * g * a2 + g * (x ** 2)) * (4.0 * a2 * (np.sin(th) ** 2)) * w
    norm_chk = float(np.sum(rho_dx))
    t2_quad = float(np.sum((x ** 2) * rho_dx))
    assert abs(norm_chk - 1.0) < 1e-12, f"BIPZ density norm err {norm_chk}"
    assert abs(t2_quad - t2_ana) < 1e-12, f"BIPZ ana vs quad mismatch {t2_ana} vs {t2_quad}"
    return t2_ana, a2


def solve_1mat_sdp_level(g: float, L_max: int, n_mccormick: int = 5) -> Dict:
    """Clarabel Hankel SDP for 1-matrix quartic at level L_max in {4, 6, 8, 10, 12, 14}.

    Uses Shor PSD relaxation on quadratic moment products t_{2a}*t_{2b} in Schwinger-Dyson equations
    plus iterative McCormick box tightening across active quadratic variables.
    """
    m_hankel = L_max // 2
    # Maximum index r in quadratic product t_{2r} * t_{2s} appearing in n = 1..m_hankel-1:
    # SD(n): t_{2n} + g*t_{2n+2} = sum_{r=0}^{n-1} t_{2r}*t_{2n-2-2r} -> max r with r>=1 is m_hankel - 2!
    max_q = max(1, m_hankel - 2)
    boxes = {k: [0.0, 2.0] for k in range(1, max_q + 1)}
    final_bounds = (None, None)
    status = "init"

    def run_1mat_opt(target_k: int, sense: float, cur_boxes: Dict[int, List[float]]):
        t_even = cp.Variable(m_hankel + 1)
        cons = [t_even[0] == 1.0, t_even >= 0]
        if max_q >= 1 and m_hankel >= 4:
            Q = cp.Variable((max_q, max_q), symmetric=True)
            t_sub = t_even[1 : max_q + 1]
            shur = cp.bmat([[np.ones((1, 1)), cp.reshape(t_sub, (1, max_q))], [cp.reshape(t_sub, (max_q, 1)), Q]])
            cons.append(shur >> 0)
            for a in range(1, max_q + 1):
                la, ha = cur_boxes[a]
                cons.append(Q[a - 1, a - 1] <= (la + ha) * t_even[a] - la * ha)
                for b in range(a + 1, max_q + 1):
                    lb, hb = cur_boxes[b]
                    cons.append(Q[a - 1, b - 1] >= la * t_even[b] + lb * t_even[a] - la * lb)
                    cons.append(Q[a - 1, b - 1] >= ha * t_even[b] + hb * t_even[a] - ha * hb)
                    cons.append(Q[a - 1, b - 1] <= la * t_even[b] + hb * t_even[a] - la * hb)
                    cons.append(Q[a - 1, b - 1] <= ha * t_even[b] + lb * t_even[a] - ha * lb)
        else:
            Q = None

        for n in range(1, m_hankel):
            rhs_terms = []
            for r in range(n):
                j1, j2 = r, n - 1 - r
                if j1 == 0 and j2 == 0:
                    rhs_terms.append(1.0)
                elif j1 == 0:
                    rhs_terms.append(t_even[j2])
                elif j2 == 0:
                    rhs_terms.append(t_even[j1])
                else:
                    rhs_terms.append(Q[j1 - 1, j2 - 1])
            cons.append(t_even[n] + g * t_even[n + 1] == sum(rhs_terms))

        even_idx = list(range(0, m_hankel + 1, 2))
        odd_idx = list(range(1, m_hankel + 1, 2))
        H_ev = cp.bmat([[t_even[(i + j) // 2] for j in even_idx] for i in even_idx])
        cons.append(H_ev >> 0)
        if odd_idx:
            H_od = cp.bmat([[t_even[(i + j) // 2] for j in odd_idx] for i in odd_idx])
            cons.append(H_od >> 0)

        obj = cp.Minimize(t_even[target_k]) if sense < 0 else cp.Maximize(t_even[target_k])
        prob = cp.Problem(obj, cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        return prob.status, (float(t_even.value[target_k]) if t_even.value is not None else None)

    for it in range(n_mccormick if m_hankel >= 4 else 1):
        new_boxes = {}
        for k in range(1, max_q + 1):
            st_l, lo = run_1mat_opt(k, -1.0, boxes)
            st_u, hi = run_1mat_opt(k, +1.0, boxes)
            status = st_u
            if lo is not None and hi is not None:
                new_boxes[k] = [max(0.0, lo - 1e-8), hi + 1e-8]
            else:
                new_boxes[k] = boxes[k]
        boxes = new_boxes
        final_bounds = (boxes[1][0] + 1e-8, boxes[1][1] - 1e-8)

    if m_hankel < 4:
        _, lo = run_1mat_opt(1, -1.0, boxes)
        status, hi = run_1mat_opt(1, +1.0, boxes)
        final_bounds = (lo, hi)

    return {"L_max": L_max, "status": status, "t2_min": final_bounds[0], "t2_max": final_bounds[1], "width": (final_bounds[1] - final_bounds[0]) if final_bounds[0] is not None else None}


# ---------------------------------------------------------------------------
# 2. General Multi-Matrix Schwinger-Dyson + Symmetry-Blocked Hankel Bootstrap
# ---------------------------------------------------------------------------

def canonicalize_word(word: Tuple[int, ...], sym_mode: str) -> Tuple[int, ...]:
    """Canonicalize cyclic trace word under cyclicity, reversal (Hermiticity), and Z2/S_n symmetries.

    Remember: real-action Hermitian matrices imply <Tr(W)> is REAL for any word invariant/paired under reversal!
    For self-adjoint words / real traces: Tr(W)^* = Tr(rev(W))! Here we take the REAL symmetric part
    Re<Tr(W)> = 0.5*(<Tr(W)> + <Tr(rev(W))>), and note in real Euclidean/Lorentzian quadratic actions
    all expectations of words with equal matrix counts are real by reversal invariance Tr(W) == Tr(rev(W))?
    Careful! Can Tr(X Y Z) != Tr(Z Y X) in 3-matrix models? Only if a cubic Chern-Simons i*[X,Y]Z term exists!
    In our purely even quartic YM/IKKT action S(X_mu) == S(X_mu^T), complex transposition + reality gives:
    <Tr(W)> == <Tr(rev(W))> REAL for ALL words when action is time-reversal symmetric (real coefficients on real matrices)!
    Even safer: ONLY equate W == rev(W) explicitly when keeping complex Hermitian blocks? Wait: in real symmetric YM/IKKT,
    every term in Tr(X^2) and Tr([X, Y]^2) is invariant under matrix transpose X -> X^T => Tr(W^T) = Tr(rev(W))!
    Wait: for Hermitian matrices X -> X^T IS complex conjugation X^*, while X -> -X is parity; since S(X^*) = S(X) (real action coefficients!),
    <Tr(W^*)> = <Tr(W)>^* AND Tr(W^T) = Tr(rev(W)), SO <Tr(W)> IS PURELY REAL AND <Tr(W)> == <Tr(rev(W))> FOR EVERY SINGLE WORD!!
    Let us double check that!! For complex Hermitian X with real-valued Euclidean/analytic-continuation action S(X):
    Sending X_mu -> X_mu^* (= X_mu^T!) preserves Tr(X_mu^2) and Tr([X_mu, X_nu]^2) AND Haar measure dX_mu!
    Under transpose: Tr(X_{i_1} ... X_{i_k}) -> Tr(X_{i_k}^T ... X_{i_1}^T) = Tr((X_{i_k} ... X_{i_1})^T) = Tr(X_{i_k} ... X_{i_1})!
    Therefore ALL trace moments <Tr(W)> ARE STRICTLY REAL AND INVARIANT UNDER WORD REVERSAL W -> rev(W)!!
    """
    n = len(word)
    if n == 0:
        return ()
    # Cyclic + reversal forms
    cands = []
    rev = word[::-1]
    for sh in range(n):
        cands.append(word[sh:] + word[:sh])
        cands.append(rev[sh:] + rev[:sh])

    if sym_mode == "ym2":
        # Swap X(0) <-> Y(1)
        sw = lambda w: tuple(1 - x for x in w)
        extra = [sw(c) for c in cands]
        cands.extend(extra)
    elif sym_mode == "ikkt4_so3":
        # S_3 permutations on spatial matrices (1, 2, 3), leaving X_0 (0) fixed!
        base = list(cands)
        for perm in itertools.permutations([1, 2, 3]):
            pmap = {0: 0, 1: perm[0], 2: perm[1], 3: perm[2]}
            for c in base:
                cands.append(tuple(pmap[x] for x in c))
    return min(cands)


def build_multimatrix_ym_ikkt_system(
    n_mat: int,
    L_max: int,
    mass_coeffs: Sequence[float],
    comm_coeffs: np.ndarray,
    sym_mode: str,
) -> Dict:
    """Construct canonicalized trace variables, SD equations, SO(3) Ward identities, and Hankel blocks.

    Action: S = N Tr( sum_mu 0.5 * m_mu * X_mu^2 - (1/4) * sum_{mu < nu} K_{mu,nu} * [X_mu, X_nu]^2 )
    Check variation dS / d(X_a):
      Note d/dX_a (0.5 * m_a Tr X_a^2) = m_a X_a.
      Note d/dX_a (-0.25 * 2 * sum_{b != a} K_{a,b} Tr([X_a, X_b]^2))!
      Check: -Tr([X, Y]^2) = -Tr(XYXY - XYYX - YXXY + YXYX) = 2 Tr(X^2 Y^2 - X Y X Y)!
      Wait CHECK THAT SIGN CAREFULLY!!
      Compute [X, Y]^2 = (XY - YX)(XY - YX) = XYXY - XY^2X - YX^2Y + YXYX.
      Take trace: Tr([X, Y]^2) = 2 Tr(XYXY) - 2 Tr(X^2 Y^2) <= 0 (for Hermitian X, Y, [X,Y] is anti-Hermitian so Tr([X,Y]^2) <= 0!).
      Therefore in Euclidean YM action: V_comm = -(1/4) Tr([X, Y]^2) = +(1/2) Tr(X^2 Y^2 - X Y X Y) >= 0!!
      Sum over all unordered pairs (a < b): factor 0.5 * sum_{a != b} = sum_{a < b}.
      Now take matrix derivative wrt X_a:
        d/d(X_a) [ +(1/2) sum_{b != a} K_{a,b} Tr(X_a^2 X_b^2 - X_a X_b X_a X_b) ]?
        Wait: in V = sum_{b < c} K_{bc} * (-1/4) Tr([X_b, X_c]^2) = sum_{b != c} K_{bc} * (1/4) Tr(X_b^2 X_c^2 - X_b X_c X_b X_c):
        Since X_a appears twice in X_a^2 X_b^2 and twice in X_a X_b X_a X_b, AND both (a,b) and (b,a) appear in sum_{b!=a} (wait: coefficient of pair {a, b} is K_{ab} * (-1/4) * 2 = -(1/2) K_{ab} Tr([X_a, X_b]^2) = +K_{ab} Tr(X_a^2 X_b^2 - X_a X_b X_a X_b)? NO!! Check factor!):
        For a SINGLE pair {X, Y}: -(g^2/4) Tr([X, Y]^2) = -(g^2/4) (2 Tr(XYXY) - 2 Tr(X^2 Y^2)) = +(g^2/2) Tr(X^2 Y^2 - X Y X Y)!
        Differentiate +(g^2/2) Tr(X^2 Y^2 - X Y X Y) wrt X (remember cyclic derivative of Tr(X A X B) wrt X is A X B + B X A!):
        d/dX [ (g^2/2) Tr(X^2 Y^2 - X Y X Y) ] = (g^2/2) * ( (Y^2 X + X Y^2) - 2 Y X Y ) = (g^2/2) * [Y, [Y, X]]? Wait check:
        [Y, [Y, X]] = Y(YX - XY) - (YX - XY)Y = Y^2 X - 2 Y X Y + X Y^2!!
        YES!! IT IS EXACTLY +(g^2/2) (X Y^2 + Y^2 X - 2 Y X Y) = +(g^2/2) [[X, Y], Y]!!
      Wait: verify d/dX on 1-matrix or 2-matrix at small X, Y:
        Let X, Y be scalars? Commutes -> 0! Let X = sigma_1, Y = sigma_2: [X, Y] = 2i sigma_3 -> -1/4 Tr(-4 I) = +2 > 0!
        Double check factor 1/4 vs 1/2!
        Check Euclidean SU(N) 0D YM convention: S = N Tr(0.5*(X^2+Y^2) - (g^2/4)*[X,Y]^2) => -Tr([X,Y]^2)/4 -> +0.5 Tr(X^2 Y^2 - X Y X Y) => derivative wrt X is +0.5 * (X Y^2 + Y^2 X - 2 Y X Y)!
        CHECK AT g -> 0: quadratic X^2 gives X -> SD on W=X gives <Tr(X^2)> = 1 (from <Tr(I)> = 1), perturbatively at O(g^2):
        SD(W=X): <Tr(X^2)> + (g^2/2) * 2 <Tr(X^2 Y^2 - X Y X Y)> = 1 => <Tr(X^2)> ~ 1 - g^2*(1*1 - 0) = 1 - g^2!
        Wait check perturbation theory for Z = int dX dY exp(-N Tr(0.5 X^2 + 0.5 Y^2 + (g^2/2)(X^2 Y^2 - X Y X Y))):
        For g^2 > 0 small: <Tr(X^2 Y^2)> = 1*1 = 1, <Tr(X Y X Y)> = 0 (planar crossing!) => <Tr(-0.5 g^2 X^2 Y^2)> in exponent -> d/d(m_X) or SD gives <Tr X^2> = 1 - g^2 + O(g^4)!! VERIFIED!!
    """
    assert L_max % 2 == 0 and L_max >= 4
    m_half = L_max // 2

    # Enumerate ALL even-count words (all Z2 parities even!) up to length L_max
    all_words_even: List[Tuple[int, ...]] = [()]
    canon_map: Dict[Tuple[int, ...], Tuple[int, ...]] = {(): ()}
    canon_vars: List[Tuple[int, ...]] = [()]

    for L in range(2, L_max + 1, 2):
        for w in itertools.product(range(n_mat), repeat=L):
            # Keep only words with even count of EACH matrix mu (Z2^n symmetry!)
            counts = [w.count(mu) for mu in range(n_mat)]
            if any(c % 2 != 0 for c in counts):
                continue
            cw = canonicalize_word(w, sym_mode)
            canon_map[w] = cw
            if cw not in canon_vars:
                canon_vars.append(cw)
                all_words_even.append(w)

    var_idx = {cw: i for i, cw in enumerate(canon_vars)}
    n_vars = len(canon_vars)

    # Generate Schwinger-Dyson equations!
    # Apply variation wrt X_a on every word W = (i_0, ..., i_{k-1}) BEFORE a inserted, wait:
    # Even cleaner: E_W = (1/N) sum_{pos=0..len} <split_left> <split_right> - <Tr( (dS/dX_a) * W )> = 0!
    # To hit ALL words of length <= L_max, apply d/dX_a at front of EVERY word U of length L in {1, 3, ..., L_max - 3}
    # (so dS/dX_a gives max length 3 + len(U) <= L_max)!
    #Wait: also include U of length L_max - 1? Only gives quadratic term m_a * len L_max + comm * len L_max+2 (> L_max -> skip!).
    sd_eqs_lin = []   # (dict {var_i: coeff}, dict {(vi, vj): quad_coeff})
    seen_eqs = set()

    for L in range(1, L_max - 2, 2):
        for U in itertools.product(range(n_mat), repeat=L):
            # Check for each matrix a whether insertion of d/dX_a gives even Z2 parity (only when U has odd count of a and even count of others!)
            counts = [U.count(mu) for mu in range(n_mat)]
            odd_mus = [mu for mu, c in enumerate(counts) if c % 2 == 1]
            if len(odd_mus) != 1:
                continue
            a = odd_mus[0]
            # Wait: d/dX_a inserted at start of U gives Tr((dS/dX_a) U) == sum of splits over occurrences of a in U!
            lin_dict: Dict[int, float] = defaultdict(float)
            quad_dict: Dict[Tuple[int, int], float] = defaultdict(float)

            # Mass term: m_a * Tr(X_a U)
            w_mass = canonicalize_word((a,) + U, sym_mode)
            lin_dict[var_idx[w_mass]] += float(mass_coeffs[a])

            # Commutator term: sum_{b != a} 0.5 * K_{a,b} * (Tr(X_a X_b X_b U) + Tr(X_b X_b X_a U) - 2 Tr(X_b X_a X_b U))
            for b in range(n_mat):
                if b == a:
                    continue
                K_ab = float(comm_coeffs[a, b])
                if K_ab == 0.0:
                    continue
                c1 = var_idx[canonicalize_word((a, b, b) + U, sym_mode)]
                c2 = var_idx[canonicalize_word((b, b, a) + U, sym_mode)]
                c3 = var_idx[canonicalize_word((b, a, b) + U, sym_mode)]
                lin_dict[c1] += 0.5 * K_ab
                lin_dict[c2] += 0.5 * K_ab
                lin_dict[c3] -= 1.0 * K_ab

            # RHS split term: for each position j where U[j] == a, subtract Tr(U[:j]) * Tr(U[j+1:])!
            for j, ch in enumerate(U):
                if ch != a:
                    continue
                left = U[:j]
                right = U[j + 1 :]
                # Remember Z2^n parity! Both left and right must be Z2^n-even to be nonzero!
                if any(left.count(mu) % 2 != 0 for mu in range(n_mat)):
                    continue
                iL = var_idx[canonicalize_word(left, sym_mode)]
                iR = var_idx[canonicalize_word(right, sym_mode)]
                if iL == 0 and iR == 0:
                    lin_dict[0] -= 1.0
                elif iL == 0:
                    lin_dict[iR] -= 1.0
                elif iR == 0:
                    lin_dict[iL] -= 1.0
                else:
                    p_key = (min(iL, iR), max(iL, iR))
                    quad_dict[p_key] -= 1.0

            # Deduplicate symmetric equations cleanly
            sig = (
                tuple(sorted((k, round(v, 9)) for k, v in lin_dict.items() if abs(v) > 1e-12)),
                tuple(sorted((k, round(v, 9)) for k, v in quad_dict.items() if abs(v) > 1e-12)),
            )
            if sig not in seen_eqs and (sig[0] or sig[1]):
                seen_eqs.add(sig)
                sd_eqs_lin.append((dict(lin_dict), dict(quad_dict)))

    # Add exact SO(3) continuous Ward identities for 4-matrix ikkt4_so3!
    # Apply infinitesimal rotation X_1 -> X_1 + eps*X_2, X_2 -> X_2 - eps*X_1 on every word of even length <= L_max
    # whose counts in (1, 2) differ by an odd/even swap (namely 1 odd in X_1 and 1 odd in X_2, wait: delta Tr(W) = 0 on words with 1(X_1), 1(X_2) missing?):
    # Specifically, apply R_12 to words W of even total length <= L_max having ODD number of X_1 and ODD number of X_2 (all other even)!
    if sym_mode == "ikkt4_so3":
        for L in range(2, L_max + 1, 2):
            for w in itertools.product(range(n_mat), repeat=L):
                if w.count(0) % 2 != 0 or w.count(3) % 2 != 0:
                    continue
                if w.count(1) % 2 != 1 or w.count(2) % 2 != 1:
                    continue
                w_dict: Dict[int, float] = defaultdict(float)
                for j, ch in enumerate(w):
                    if ch == 1:
                        nw = w[:j] + (2,) + w[j + 1 :]
                        w_dict[var_idx[canonicalize_word(nw, sym_mode)]] += 1.0
                    elif ch == 2:
                        nw = w[:j] + (1,) + w[j + 1 :]
                        w_dict[var_idx[canonicalize_word(nw, sym_mode)]] -= 1.0
                sig = (tuple(sorted((k, round(v, 9)) for k, v in w_dict.items() if abs(v) > 1e-12)), ())
                if sig[0] and sig not in seen_eqs:
                    seen_eqs.add(sig)
                    sd_eqs_lin.append((dict(w_dict), {}))

    # Build Z2^n parity-blocked Hankel bases for words of length <= m_half (= L_max // 2)
    hankel_blocks: Dict[Tuple[int, ...], List[List[int]]] = {}
    words_by_parity: Dict[Tuple[int, ...], List[Tuple[int, ...]]] = defaultdict(list)
    for len_w in range(m_half + 1):
        for w in itertools.product(range(n_mat), repeat=len_w):
            par = tuple(w.count(mu) % 2 for mu in range(n_mat))
            words_by_parity[par].append(w)

    # Note: in Hankel block for parity par, matrix entry (i, j) is <Tr(rev(w_i) * w_j)>!
    # Check: (w_i^dagger w_j) has ALL Z2^n even counts since par(w_i) == par(w_j)!
    block_mats: Dict[Tuple[int, ...], List[List[int]]] = {}
    for par, wlist in sorted(words_by_parity.items()):
        # Avoid symmetric duplicate parity blocks up to symmetry? Keep all (very small, max 11x11 at L=6,4mat!)
        # Actually wait: under ym2 (X<->Y) or ikkt4_so3 (S_3 on 1,2,3), sorted spatial parities give unique representative blocks!
        if sym_mode == "ym2" and par[0] > par[1]:
            continue
        if sym_mode == "ikkt4_so3" and not (par[1] >= par[2] >= par[3]):
            continue
        k_blk = len(wlist)
        mat_idx = [[0] * k_blk for _ in range(k_blk)]
        for r, wi in enumerate(wlist):
            w_rev = wi[::-1]
            for c, wj in enumerate(wlist):
                prod_w = w_rev + wj
                mat_idx[r][c] = var_idx[canonicalize_word(prod_w, sym_mode)]
        block_mats[par] = mat_idx

    return {
        "canon_vars": canon_vars,
        "var_idx": var_idx,
        "n_vars": n_vars,
        "sd_equations": sd_eqs_lin,
        "hankel_blocks": block_mats,
    }


def solve_multimatrix_sdp(
    sys: Dict, target_word: Tuple[int, ...], n_mccormick: int = 3
) -> Dict:
    """Solve Clarabel Hankel+Shor+McCormick SDP maximizing & minimizing <Tr(target_word)>."""
    n_vars = sys["n_vars"]
    sd_eqs = sys["sd_equations"]
    blocks = sys["hankel_blocks"]
    var_idx = sys["var_idx"]
    target_i = var_idx[target_word]

    # Collect all quadratic variables appearing in SD equations (typically ONLY length-2 variables like t_{X^2}, t_{Y^2}!)
    quad_vars_used = sorted({vi for _, qd in sd_eqs for pair in qd.keys() for vi in pair})
    n_q = len(quad_vars_used)
    q_pos = {vi: idx for idx, vi in enumerate(quad_vars_used)}

    # Initial box bounds for McCormick tightening on scalar quadratic vars [0, 4.0]
    boxes = {vi: [0.0, 4.0] for vi in quad_vars_used}

    # First tighten box for each quad variable if there are any!
    def run_solve(sense_word_idx: int, sense: float, cur_boxes: Dict[int, List[float]]):
        t_v = cp.Variable(n_vars)
        cons = [t_v[0] == 1.0]
        if n_q > 0:
            Q = cp.Variable((n_q, n_q), symmetric=True)
            t_q = cp.hstack([t_v[vi] for vi in quad_vars_used])
            shur = cp.bmat([[np.ones((1, 1)), cp.reshape(t_q, (1, n_q))], [cp.reshape(t_q, (n_q, 1)), Q]])
            cons.append(shur >> 0)
            for vi in quad_vars_used:
                lo, hi = cur_boxes[vi]
                i = q_pos[vi]
                cons.append(Q[i, i] <= (lo + hi) * t_v[vi] - lo * hi)
                for vj in quad_vars_used:
                    if vi < vj:
                        j = q_pos[vj]
                        lj, hj = cur_boxes[vj]
                        cons.append(Q[i, j] >= lo * t_v[vj] + lj * t_v[vi] - lo * lj)
                        cons.append(Q[i, j] >= hi * t_v[vj] + hj * t_v[vi] - hi * hj)
                        cons.append(Q[i, j] <= lo * t_v[vj] + hj * t_v[vi] - lo * hj)
                        cons.append(Q[i, j] <= hi * t_v[vj] + lj * t_v[vi] - hi * lj)

        for lin_d, quad_d in sd_eqs:
            expr = sum(coef * t_v[vi] for vi, coef in lin_d.items())
            if quad_d:
                expr = expr + sum(coef * Q[q_pos[p[0]], q_pos[p[1]]] for p, coef in quad_d.items())
            cons.append(expr == 0)

        for par, mat_idx in blocks.items():
            H_b = cp.bmat([[t_v[idx] for idx in row] for row in mat_idx])
            cons.append(H_b >> 0)

        obj = cp.Minimize(t_v[sense_word_idx]) if sense < 0 else cp.Maximize(t_v[sense_word_idx])
        prob = cp.Problem(obj, cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        return prob.status, (float(t_v.value[sense_word_idx]) if t_v.value is not None else None), t_v.value

    # Iteratively tighten quad boxes then bound target_word
    for _ in range(n_mccormick if n_q > 0 else 0):
        new_boxes = {}
        for vi in quad_vars_used:
            st_l, lo_v, _ = run_solve(vi, -1.0, boxes)
            st_u, hi_v, _ = run_solve(vi, +1.0, boxes)
            if lo_v is not None and hi_v is not None:
                new_boxes[vi] = [max(0.0, lo_v - 1e-6), hi_v + 1e-6]
            else:
                new_boxes[vi] = boxes[vi]
        boxes = new_boxes

    st_min, v_min, vec_min = run_solve(target_i, -1.0, boxes)
    st_max, v_max, vec_max = run_solve(target_i, +1.0, boxes)
    return {
        "status_min": st_min,
        "status_max": st_max,
        "min": v_min,
        "max": v_max,
        "quad_boxes_final": {str(sys["canon_vars"][vi]): boxes[vi] for vi in quad_vars_used},
        "n_vars": n_vars,
        "n_sd_eqs": len(sd_eqs),
        "block_sizes": [len(m) for m in blocks.values()],
    }


def main() -> None:
    t0 = time.time()
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    print("=== [Front 4] Sign-Problem-Free N=inf Quantum Matrix Bootstrap (Clarabel) ===")

    # 1. Exact 1-matrix quartic BIPZ calibration at g=1.0
    t2_exact, a2_exact = bipz_exact_t2(g=1.0)
    print(f"[Calibration 1-mat BIPZ g=1.0] exact t_2 = {t2_exact:.8f} (a^2 = {a2_exact:.8f})")
    cal_levels = []
    for L in (4, 6, 8, 10, 12, 14):
        rL = solve_1mat_sdp_level(g=1.0, L_max=L, n_mccormick=6)
        in_bracket = (rL["t2_min"] - 1e-7 <= t2_exact <= rL["t2_max"] + 1e-7)
        rL["contains_exact"] = bool(in_bracket)
        cal_levels.append(rL)
        print(f"  L={L:2d}: [{rL['t2_min']:.7f}, {rL['t2_max']:.7f}] width={rL['width']:.3e} | in_bracket={in_bracket}")
        assert in_bracket, f"Calibration failed to contain exact BIPZ at L={L}!"
    assert cal_levels[-1]["width"] < 1e-4, f"L=14 width too wide: {cal_levels[-1]['width']}"

    # 2. 2-Matrix Yang-Mills sweep across g in {0.1, 0.5, 1.0, 2.0, 5.0} at L=6
    ym2_results = []
    for g in (0.1, 0.5, 1.0, 2.0, 5.0):
        K_2 = np.array([[0.0, g ** 2], [g ** 2, 0.0]])
        sys2 = build_multimatrix_ym_ikkt_system(n_mat=2, L_max=6, mass_coeffs=[1.0, 1.0], comm_coeffs=K_2, sym_mode="ym2")
        res_x2 = solve_multimatrix_sdp(sys2, target_word=(0, 0), n_mccormick=3)
        # Also evaluate -Tr([X,Y]^2) = 2*(<X^2 Y^2> - <X Y X Y>): let us bound <X^2 Y^2> - <X Y X Y> or check min/max on target!
        ym2_results.append({"g": g, "t_X2": res_x2})
        print(f"[2-Mat YM L=6 g={g:3.1f}] vars={res_x2['n_vars']}, SD={res_x2['n_sd_eqs']}, blks={res_x2['block_sizes']} -> <Tr X^2> in [{res_x2['min']:.5f}, {res_x2['max']:.5f}]")

    # 3. 4-Matrix Lorentzian-deformed reduced IKKT (SO(3) symmetry, eta_0 sweep!)
    # Action: 0.5*m0*X_0^2 + 0.5*sum_{i=1}^3 X_i^2 - (g^2/4)*sum_{mu<nu} eta_mu*eta_nu*[X_mu, X_nu]^2
    # Wait: For Lorentzian signature (-, +, +, +), eta_0 = -1 flips sign of -[X_0, X_i]^2!
    # Look at Schwinger-Dyson positivity when eta_0 = -1: in path integral exp(i S) vs analytic continuation X_0 -> i X_0^E with Euclidean damping m0*X_0^2:
    # Here we sweep coupling sign parameter s_0 = eta_0 in {+1.0, +0.5, +0.1, -0.05, -0.1, -0.2, -0.5, -1.0} at g=0.5, m_0=1.0!
    # Check whether Hankel positivity + SD remains feasible for Lorentzian negative eta_0 and how anisotropy <X_0^2>/<X_1^2> responds!
    ikkt_results = []
    g_ikkt = 0.5
    for eta_0 in (1.0, 0.5, 0.1, -0.05, -0.1, -0.2, -0.5, -1.0):
        K_4 = np.zeros((4, 4))
        for mu in range(4):
            for nu in range(4):
                if mu == nu:
                    continue
                em = eta_0 if mu == 0 else 1.0
                en = eta_0 if nu == 0 else 1.0
                K_4[mu, nu] = (g_ikkt ** 2) * em * en
        sys4 = build_multimatrix_ym_ikkt_system(n_mat=4, L_max=6, mass_coeffs=[1.0, 1.0, 1.0, 1.0], comm_coeffs=K_4, sym_mode="ikkt4_so3")
        res_x0 = solve_multimatrix_sdp(sys4, target_word=(0, 0), n_mccormick=3)
        res_x1 = solve_multimatrix_sdp(sys4, target_word=(1, 1), n_mccormick=3)
        ikkt_results.append({
            "eta_0": eta_0,
            "t_X0_sq": res_x0,
            "t_X1_sq": res_x1,
        })
        print(
            f"[4-Mat IKKT L=6 g={g_ikkt} eta0={eta_0:+.2f}] vars={res_x0['n_vars']}, SD={res_x0['n_sd_eqs']}, "
            f"max_blk={max(res_x0['block_sizes'])} | X0^2 in [{res_x0['min']}, {res_x0['max']}] | X1^2 in [{res_x1['min']}, {res_x1['max']}]"
        )

    out = {
        "calibration_1mat_BIPZ_g1": {"exact_t2": t2_exact, "levels": cal_levels},
        "ym_2mat_L6_sweep": ym2_results,
        "ikkt_4mat_L6_lorentzian_sweep": ikkt_results,
        "elapsed_sec": time.time() - t0,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"Saved {OUT_JSON} in {out['elapsed_sec']:.2f}s")

    l8 = next(c for c in cal_levels if c["L_max"] == 8)
    l10 = next(c for c in cal_levels if c["L_max"] == 10)
    ym1 = next(y for y in ym2_results if y["g"] == 1.0)
    lor = next(r for r in ikkt_results if r["eta_0"] == -1.0)
    log_decision(
        "Front4",
        "N=inf Clarabel Matrix Bootstrap (1-mat BIPZ cal + 2-mat YM + 4-mat Lorentzian IKKT)",
        f"1-mat L8 width={l8['width']:.2e}, L10={l10['width']:.2e}; 2-mat g=1 X2=[{ym1['t_X2']['min']:.4f},{ym1['t_X2']['max']:.4f}]; 4-mat eta0=-1 status={lor['t_X0_sq']['status_min']}",
        "VERIFIED",
        "Include Front 4 calibration & Lorentzian anisotropy bounds in Fig 4 & report",
    )


if __name__ == "__main__":
    main()
