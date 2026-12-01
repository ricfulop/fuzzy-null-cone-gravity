"""Certified SO(3) x SU(N) 3-matrix Yang-Mills / BMN Thermal KMS SDP Engine.

Implements:
  - Discrete A_3 / S_3 octahedral + continuous SO(3) infinitesimal symmetry reduction
  - Time-reversal coordinate reality + Hermiticity exact equations
  - Schur-decoupled j=0 (scalar + Myers), j=1 (angular momentum + SU(3) d_{abc} cubics),
    and j=2 (symmetric traceless tensor + pseudotensor) positivity and KMS blocks
  - Exact normal-ordered linear matrix Gauss ideal Tr(W G_hat)=0 and G_hat^2=0
  - Finite-N Cayley-Hamilton (N=2 determinant-Myers + P_2; N=3 composite deg-2 CH3)
  - Exact 2x2 Myers-Yang-Mills LMIs: R^2 * Y4 >= 2 M_3^2 and finite-N M_3^4 <= kappa_N Y_4^3
  - Optional fixed-moment constraints (for SU(3) 2x2 + 1x1 block separation V_eff(r))
"""

from __future__ import annotations

import functools
import itertools
import math
import warnings
from typing import Dict, List, Optional, Sequence, Tuple

import clarabel  # noqa: F401
import cvxpy as cp
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp

from bmn3_algebra import SUN3MatrixAlgebra, gauss_radau_left_01


_A3_PERMS = ((0, 1, 2), (1, 2, 0), (2, 0, 1))
_S3_PERMS = tuple(itertools.permutations((0, 1, 2)))
_CH_CACHE: Dict[Tuple[int, bool], Tuple[List[Dict], List[Dict]]] = {}


@functools.lru_cache(maxsize=131072)
def canon_sym_3mat(st: Tuple[Tuple[int, ...], ...], parity_even_only: bool = True) -> Optional[Tuple]:
    """Canonicalize normal-ordered trace product under exact SO(3) sign-flip selection rules
    and A_3 (or S_3 when parity_even_only=True) spatial axis permutations.
    """
    counts = [0, 0, 0]
    for w in st:
        for tok in w:
            counts[tok % 3] += 1
    p0, p1, p2 = counts[0] % 2, counts[1] % 2, counts[2] % 2
    if not (p0 == p1 == p2):
        return None
    if parity_even_only and p0 != 0:
        return None

    perms = _S3_PERMS if p0 == 0 else _A3_PERMS
    best = None
    for perm in perms:
        cand = tuple(
            sorted(
                SUN3MatrixAlgebra._canon_trace(tuple(perm[tok % 3] + (3 if tok >= 3 else 0) for tok in w))
                for w in st
            )
        )
        if best is None or cand < best:
            best = cand
    return best


def safe_solve_thermal(prob: cp.Problem, max_clarabel_iter: int = 600) -> Tuple[str, Optional[float]]:
    """High-accuracy Clarabel + bounded SCS fallback cascade."""
    clarabel_attempts = (
        {
            "chordal_decomposition_enable": False,
            "static_regularization_constant": 1e-8,
            "tol_gap_abs": 1e-7,
            "tol_gap_rel": 1e-7,
            "tol_feas": 1e-7,
            "max_iter": max_clarabel_iter,
        },
        {
            "chordal_decomposition_enable": False,
            "static_regularization_constant": 1e-7,
            "tol_gap_abs": 1e-6,
            "tol_gap_rel": 1e-6,
            "tol_feas": 1e-6,
            "max_iter": max_clarabel_iter * 2,
        },
    )
    fallback_inacc: Optional[Tuple[str, float]] = None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        for kw in clarabel_attempts:
            try:
                prob.solve(solver=cp.CLARABEL, **kw)
                if prob.status == "optimal" and prob.value is not None:
                    return f"{cp.CLARABEL}:optimal", float(prob.value)
                if prob.status == "optimal_inaccurate" and prob.value is not None and fallback_inacc is None:
                    fallback_inacc = (f"{cp.CLARABEL}:optimal_inaccurate", float(prob.value))
                if prob.status in ("infeasible", "infeasible_inaccurate"):
                    return f"{cp.CLARABEL}:{prob.status}", None
                if prob.status == "unbounded":
                    return f"{cp.CLARABEL}:unbounded", None
            except BaseException as ex:
                if isinstance(ex, (KeyboardInterrupt, SystemExit)):
                    raise
                continue
        if fallback_inacc is not None:
            return fallback_inacc
        try:
            prob.solve(solver=cp.SCS, eps=1e-5, max_iters=2000, warm_start=True)
            if prob.status in ("optimal", "optimal_inaccurate") and prob.value is not None:
                return f"{cp.SCS}:{prob.status}", float(prob.value)
            if prob.status in ("infeasible", "infeasible_inaccurate", "unbounded"):
                return f"{cp.SCS}:{prob.status}", None
        except BaseException as ex:
            if isinstance(ex, (KeyboardInterrupt, SystemExit)):
                raise
    return "solver_error", None


def _contract_vec_pos(eng: SUN3MatrixAlgebra, ops_a: Sequence[List[Dict]]) -> List[List[Dict]]:
    """Build SO(3)-invariant j=1 Gram block (1/3) sum_k O_{a,k}^dag O_{b,k}."""
    K = len(ops_a)
    mat = [[{} for _ in range(K)] for _ in range(K)]
    for i in range(K):
        for j in range(K):
            acc: Dict = {}
            for k in range(3):
                acc = eng.add(acc, eng.mul(eng.dag(ops_a[i][k]), ops_a[j][k]), 1.0 / 3.0)
            mat[i][j] = acc
    return mat


def _contract_vec_kms(eng: SUN3MatrixAlgebra, ops_a: Sequence[List[Dict]], H: Dict):
    """Build SO(3)-invariant j=1 KMS triple (A, B, C) averaged over k=0..2."""
    K = len(ops_a)
    Ap = [[{} for _ in range(K)] for _ in range(K)]
    Bp = [[{} for _ in range(K)] for _ in range(K)]
    Cp = [[{} for _ in range(K)] for _ in range(K)]
    sd: List[Dict] = []
    for i in range(K):
        for j in range(K):
            pA, pB, pC = {}, {}, {}
            for k in range(3):
                Od = eng.dag(ops_a[i][k])
                O = ops_a[j][k]
                pA = eng.add(pA, eng.mul(Od, O), 1.0 / 3.0)
                pB = eng.add(pB, eng.mul(O, Od), 1.0 / 3.0)
                pC = eng.add(pC, eng.mul(Od, eng.comm(H, O)), 1.0 / 3.0)
            Ap[i][j], Bp[i][j], Cp[i][j] = pA, pB, pC
            cHA = eng.comm(H, pA)
            if cHA:
                sd.append(cHA)
    return Ap, Bp, Cp, sd


def _contract_ten2_pos(eng: SUN3MatrixAlgebra, ops_t: Sequence[List[List[Dict]]]) -> List[List[Dict]]:
    """Build SO(3)-invariant j=2 tensor Gram block (1/5) sum_{a,b} T_{i,ab}^dag T_{j,ab}."""
    K = len(ops_t)
    mat = [[{} for _ in range(K)] for _ in range(K)]
    for i in range(K):
        for j in range(K):
            acc: Dict = {}
            for a in range(3):
                for b in range(3):
                    acc = eng.add(acc, eng.mul(eng.dag(ops_t[i][a][b]), ops_t[j][a][b]), 0.2)
            mat[i][j] = acc
    return mat


def _contract_ten2_kms(eng: SUN3MatrixAlgebra, ops_t: Sequence[List[List[Dict]]], H: Dict):
    """Build SO(3)-invariant j=2 KMS triple (A, B, C)."""
    K = len(ops_t)
    Ap = [[{} for _ in range(K)] for _ in range(K)]
    Bp = [[{} for _ in range(K)] for _ in range(K)]
    Cp = [[{} for _ in range(K)] for _ in range(K)]
    sd: List[Dict] = []
    for i in range(K):
        for j in range(K):
            pA, pB, pC = {}, {}, {}
            for a in range(3):
                for b in range(3):
                    Od = eng.dag(ops_t[i][a][b])
                    O = ops_t[j][a][b]
                    pA = eng.add(pA, eng.mul(Od, O), 0.2)
                    pB = eng.add(pB, eng.mul(O, Od), 0.2)
                    pC = eng.add(pC, eng.mul(Od, eng.comm(H, O)), 0.2)
            Ap[i][j], Bp[i][j], Cp[i][j] = pA, pB, pC
            cHA = eng.comm(H, pA)
            if cHA:
                sd.append(cHA)
    return Ap, Bp, Cp, sd


def build_3mat_kms_engine(
    N: int,
    mu: float,
    g: float,
    alpha: float,
    mode: str = "closed_deg6",
    use_kappa_lmi: bool = False,
    extra_eq_polys: Optional[Sequence[Dict]] = None,
    compact_basis: bool = False,
) -> Dict:
    """Build SO(3)-reduced 3-matrix SU(N) thermal KMS SDP engine.

    Modes:
      - 'ungauged'     : No Gauss law, plus adjoint single-flavor KMS block
      - 'o_deg2'       : Gauged G^2=0 only, no j=1 cubics, no linear Gauss (exposes coset obstruction)
      - 'o_howe'       : Illegal C_2^{O(D)}=0 Howe projection (exposes undercutting)
      - 'closed_deg6'  : Full j=0,1,2 KMS + linear Gauss + finite-N CH + Myers LMIs (deg <= 6)
      - 'closed_deg8'  : Adds degree-4 scalar operators, M_loc(Y4), M_loc(H), and deg-8 filtered CH/Gauss
    """
    eng = SUN3MatrixAlgebra(N=N)
    ops = eng.build_bmn_ops(mu=mu, g=g, alpha=alpha)
    H = ops["H"]
    R2 = ops["R2"]
    P2 = ops["P2"]
    S0 = ops["S0"]
    Y4 = ops["Y4"]
    M3 = ops["M3"]
    G2 = ops["G2"]
    C2_OD = ops["C2_OD"]
    id_op = ops["id"]

    include_myers = (alpha != 0.0) or (mode in ("closed_deg6", "closed_deg8") and False)
    # Include Myers parity-odd sector whenever alpha != 0.0 (or explicitly requested via mode suffix)
    if mode.endswith("_myers"):
        include_myers = True
        base_mode = mode[:-6]
    else:
        base_mode = mode
    parity_even_only = not include_myers

    use_adj = base_mode == "ungauged"
    impose_singlet = base_mode != "ungauged"
    impose_oD = base_mode == "o_howe"
    use_cubics = base_mode in ("closed_deg6", "closed_deg8")
    use_deg8 = base_mode == "closed_deg8"

    # 1. Construct operator blocks (positivity, localizing, KMS)
    pos_mats: List[Tuple[int, List[List[Dict]], List[float]]] = []
    kms_mats: List[Tuple[int, List[List[Dict]], List[List[Dict]], List[List[Dict]], List[float]]] = []
    sd_polys: List[Dict] = []

    def add_scalar_pos(blk: List[Dict], degs: List[float]) -> None:
        K = len(blk)
        Ap = [[eng.mul(eng.dag(blk[i]), blk[j]) for j in range(K)] for i in range(K)]
        pos_mats.append((K, Ap, degs))

    def add_scalar_loc(blk: List[Dict], lo: Dict, degs: List[float]) -> None:
        K = len(blk)
        Ap = [[eng.mul(eng.mul(eng.dag(blk[i]), lo), blk[j]) for j in range(K)] for i in range(K)]
        pos_mats.append((K, Ap, degs))

    def add_scalar_kms(blk: List[Dict], degs: List[float]) -> None:
        K = len(blk)
        Ap, Bp, Cp = [[None] * K for _ in range(K)], [[None] * K for _ in range(K)], [[None] * K for _ in range(K)]
        for i in range(K):
            Od = eng.dag(blk[i])
            for j in range(K):
                pA = eng.mul(Od, blk[j])
                pB = eng.mul(blk[j], Od)
                pC = eng.mul(Od, eng.comm(H, blk[j]))
                Ap[i][j], Bp[i][j], Cp[i][j] = pA, pB, pC
                cHA = eng.comm(H, pA)
                if cHA:
                    sd_polys.append(cHA)
        kms_mats.append((K, Ap, Bp, Cp, degs))

    # j=0 scalars (unified without redundant principal subblocks when use_deg8=True)
    # Keep KMS operator degrees strictly closed: when g != 0, [Y4, P-op] raises degree by +2,
    # so deg-3 P-containing ops go into KMS only when g == 0 or use_deg8 (<= deg 8) in separate blocks.
    j0_pos_ops = [id_op, R2, P2, S0]
    j0_pos_degs = [0.0, 1.0, 1.0, 1.0]
    j0_kms_ops = [R2, P2, S0]
    j0_kms_degs = [1.0, 1.0, 1.0]
    myers_ops: List[Dict] = []
    if include_myers:
        myers_ops = [ops["M_XXX"], ops["M_XXP"], ops["M_XPP"], ops["M_PPP"]]
        j0_pos_ops = j0_pos_ops + myers_ops
        j0_pos_degs = j0_pos_degs + [1.5] * 4
        if g == 0.0:
            j0_kms_ops = j0_kms_ops + myers_ops
            j0_kms_degs = j0_kms_degs + [1.5] * 4
    if not use_deg8:
        add_scalar_pos(j0_pos_ops, j0_pos_degs)
        add_scalar_kms(j0_kms_ops, j0_kms_degs)

    # j=2 symmetric traceless tensors
    j2_pos_ops = [ops["T_XX"], ops["T_PP"], ops["T_XP"]]
    j2_pos_degs = [1.0, 1.0, 1.0]
    j2_kms_ops = [ops["T_XX"], ops["T_PP"], ops["T_XP"]]
    j2_kms_degs = [1.0, 1.0, 1.0]
    if include_myers:
        j2_pos_ops = j2_pos_ops + [ops["T_XXP_ps"], ops["T_XPP_ps"]]
        j2_pos_degs = j2_pos_degs + [1.5, 1.5]
        if g == 0.0:
            j2_kms_ops = j2_kms_ops + [ops["T_XXP_ps"], ops["T_XPP_ps"]]
            j2_kms_degs = j2_kms_degs + [1.5, 1.5]
    pos_mats.append((len(j2_pos_ops), _contract_ten2_pos(eng, j2_pos_ops), j2_pos_degs))
    A2, B2, C2, sd2 = _contract_ten2_kms(eng, j2_kms_ops, H)
    kms_mats.append((len(j2_kms_ops), A2, B2, C2, j2_kms_degs))
    sd_polys.extend(sd2)

    # j=1 angular momentum + SU(3) d_{abc} cubic vectors
    pos_mats.append((1, _contract_vec_pos(eng, [ops["J_vec"]]), [1.0]))
    if use_cubics:
        add_scalar_loc([id_op, R2, P2, S0], R2, [0.5, 1.5, 1.5, 1.5])
        add_scalar_loc([id_op, R2, P2, S0], P2, [0.5, 1.5, 1.5, 1.5])
        if N == 3:
            v_cubs = [
                ops["V_XXX"], ops["V_PPX"], ops["V_XXP"],
                ops["V_PPP"], ops["V_XPX"], ops["V_XPP"],
            ]
            v_degs = [1.5] * len(v_cubs)
            pos_mats.append((len(v_cubs), _contract_vec_pos(eng, v_cubs), v_degs))
            if g == 0.0:
                Av1, Bv1, Cv1, sd1 = _contract_vec_kms(eng, v_cubs, H)
                kms_mats.append((len(v_cubs), Av1, Bv1, Cv1, v_degs))
                sd_polys.extend(sd1)
        if not use_deg8:
            add_scalar_loc([id_op], Y4, [1.0])
            if mu > 0.0 and alpha == 0.0 and g == 0.0:
                E0_free = 4.5 if N == 2 else 12.0
                add_scalar_loc([id_op, R2, P2, S0], eng.add(H, id_op, -E0_free * mu), [0.5, 1.5, 1.5, 1.5])

    if use_deg8:
        deg8_ops = list(j0_pos_ops) + [
            eng.mul(R2, R2), eng.mul(P2, P2), eng.mul(R2, P2), eng.mul(S0, S0),
            Y4, ops["K_XP"], ops["G2_XP"], ops["W_Y4P"],
        ]
        deg8_degs = list(j0_pos_degs) + [2.0] * 8
        if N == 3:
            deg8_ops.append(ops["G2_XX"])
            deg8_degs.append(2.0)
        add_scalar_pos(deg8_ops, deg8_degs)
        add_scalar_loc([id_op, R2, P2, S0], Y4, [1.0, 2.0, 2.0, 2.0])
        if abs(alpha) <= g * mu + 1e-12:
            # For |alpha| <= g*mu, H >= 0 globally on all states!
            add_scalar_loc([id_op, R2, P2, S0], H, [1.0, 2.0, 2.0, 2.0])
        # Include Y4 in scalar KMS (its commutator [H, Y4] = -i W_Y4P stays degree <= 4, keeping Y4 * [H, Y4] <= deg 8)
        kms8_ops = [R2, P2, S0, Y4]
        kms8_degs = [1.0, 1.0, 1.0, 2.0]
        add_scalar_kms(kms8_ops, kms8_degs)
        if myers_ops and g != 0.0:
            # Separate deg-3 Myers scalar KMS block keeps max degree <= 8 (deg 3 + deg 5 = 8)
            add_scalar_kms(myers_ops, [1.5] * len(myers_ops))

    if use_adj:
        # Un-gauged single-flavor matrix block (X_0, P_0) summed over color trace (detects adjoint sector)
        xp0 = eng.qtr((0, 3))
        px0 = eng.qtr((3, 0))
        r0 = eng.tr((0, 0))
        p0 = eng.tr((3, 3))
        Av_p = [[r0, xp0], [px0, p0]]
        Bv_p = [[r0, px0], [xp0, p0]]
        # [H, X_0] = -i P_0; [H, P_0] = i mu^2 X_0 + i g^2 sum_{j!=0} [X_j, [X_j, X_0]] + 3*alpha*i*[X_1, X_2]
        comm_H_X0 = eng.scale(eng.qtr((3,)), -1j)  # placeholder replaced by direct comm!
        # Compute Tr(M^\dagger [H, X_0]) and Tr(M^\dagger [H, P_0]) using exact elementwise commutator:
        # Specifically for M_0 in {X_0, P_0}, use exact normal-ordered formula:
        # [H, (X_0)_{ab}] = -i (P_0)_{ab}
        # [H, (P_0)_{ab}] = i mu^2 (X_0)_{ab} + i g^2 sum_{j=1,2} [X_j, [X_j, X_0]]_{ab} - 3 alpha ([X_1, X_2])_{ab}
        # Wait: check sign of [i alpha M_3, P_0]!
        # M_3 = 3i Tr(X_0 [X_1, X_2]) => [M_3, (P_0)_{ba}] = 3i * i [X_1, X_2]_{ba} = -3 [X_1, X_2]_{ba}!
        def p0_comm_H_P0_left(left_tok: int) -> Dict:
            res = eng.scale(eng.qtr((left_tok, 0)), 1j * (mu ** 2))
            if g != 0.0:
                for j in (1, 2):
                    # Tr(L * (X_j X_j X_0 - 2 X_j X_0 X_j + X_0 X_j X_j))
                    t = eng.add(
                        eng.add(eng.qtr((left_tok, j, j, 0)), eng.qtr((left_tok, 0, j, j))),
                        eng.qtr((left_tok, j, 0, j)),
                        -2.0,
                    )
                    res = eng.add(res, t, 1j * (g ** 2))
            if alpha != 0.0:
                c12 = eng.add(eng.qtr((left_tok, 1, 2)), eng.qtr((left_tok, 2, 1)), -1.0)
                res = eng.add(res, c12, -3.0 * alpha)
            return res

        Cv_p = [
            [eng.scale(xp0, -1j), p0_comm_H_P0_left(0)],
            [eng.scale(p0, -1j), p0_comm_H_P0_left(3)],
        ]
        for a in range(2):
            for b in range(2):
                cHA = eng.comm(H, Av_p[a][b])
                if cHA:
                    sd_polys.append(cHA)
        kms_mats.append((2, Av_p, Bv_p, Cv_p, [1.0, 1.0]))

    # Extra Schwinger-Dyson [H, W] equations
    extra_sd_ops = [id_op, R2, P2, S0, Y4, M3, G2, C2_OD, ops["G2_XX"], ops["G2_PP"], eng.mul(R2, R2), eng.mul(P2, P2), eng.mul(R2, P2)]
    for W in extra_sd_ops:
        cHW = eng.comm(H, W)
        if cHW:
            sd_polys.append(cHW)

    # 2. Collect trace monomial keys appearing in operator matrices & SD
    keys_set = set()

    def collect(P: Dict) -> None:
        for k in P:
            ck = canon_sym_3mat(k, parity_even_only=parity_even_only)
            if ck is not None:
                keys_set.add(ck)

    for _, Ap, _ in pos_mats:
        for row in Ap:
            for p in row:
                collect(p)
    for _, Ap, Bp, Cp, _ in kms_mats:
        for M in (Ap, Bp, Cp):
            for row in M:
                for p in row:
                    collect(p)
    for p in sd_polys:
        collect(p)
    collect(H)
    collect(R2)
    collect(Y4)
    collect(M3)

    # 3. Equality constraints: Gauss law, Howe C2_OD, Cayley-Hamilton, extra_eq_polys
    eq_polys: List[Dict] = []
    deferred_eq_polys: List[Dict] = []
    if impose_singlet:
        for W in [id_op, R2, P2, S0, Y4, M3]:
            for p in (eng.mul(W, G2), eng.mul(G2, W)):
                eq_polys.append(p)
                collect(p)
        if use_cubics:
            # SO(3)-balanced linear matrix Gauss ideal Tr(W G_hat)=0 and Tr(G_hat W)=0 up to deg 6
            for Lw in (0, 1, 2, 3, 4):
                for W in itertools.product(range(6), repeat=Lw):
                    c = [sum(1 for t in W if t % 3 == f) for f in range(3)]
                    if not (c[0] % 2 == c[1] % 2 == c[2] % 2):
                        continue
                    if parity_even_only and (c[0] % 2 != 0):
                        continue
                    rg = eng.trace_right_G(W)
                    lg = eng.trace_left_G(W)
                    if (not compact_basis) or (Lw <= 2):
                        eq_polys.extend([rg, lg])
                        collect(rg)
                        collect(lg)
                    else:
                        deferred_eq_polys.extend([rg, lg])
            # Deg-2 trace * Deg-4 linear Gauss: Tr(a b) * Tr(c d G_hat)
            for a, b in itertools.combinations_with_replacement(range(6), 2):
                tr_ab = eng.tr((a, b))
                for c1, d1 in itertools.product(range(6), repeat=2):
                    cc = [0, 0, 0]
                    for t in (a, b, c1, d1):
                        cc[t % 3] += 1
                    if not (cc[0] % 2 == cc[1] % 2 == cc[2] % 2):
                        continue
                    if parity_even_only and (cc[0] % 2 != 0):
                        continue
                    p1 = eng.mul(tr_ab, eng.trace_right_G((c1, d1)))
                    if not compact_basis:
                        eq_polys.append(p1)
                        collect(p1)
                    else:
                        deferred_eq_polys.append(p1)

    if impose_oD:
        for W in [id_op, R2, P2, S0]:
            for p in (eng.mul(W, C2_OD), eng.mul(C2_OD, W)):
                eq_polys.append(p)
                collect(p)

    # Finite-N Cayley-Hamilton identities (cached + pre-filtered by SO(3)-admissible axis parity)
    ch_key = (N, parity_even_only)
    if ch_key not in _CH_CACHE:
        ch_all_raw = eng.build_su2_ch_polys(max_deg=6) if N == 2 else eng.build_su3_ch_polys_3mat(max_deg=6, include_composite_deg2=True)
        ch_filt = []
        ch_deg4_raw = []
        seen_ch = set()
        for P in ch_all_raw:
            if max((sum(len(w) for w in st) for st in P), default=0) <= 4:
                ch_deg4_raw.append(P)
            P_c: Dict = {}
            for k, v in P.items():
                ck = canon_sym_3mat(k, parity_even_only=parity_even_only)
                if ck is not None:
                    nv = P_c.get(ck, 0.0j) + v
                    if abs(nv) < 1e-13:
                        P_c.pop(ck, None)
                    else:
                        P_c[ck] = nv
            if not P_c:
                continue
            sig = tuple(sorted((k, round(v.real, 9), round(v.imag, 9)) for k, v in P_c.items()))
            if sig not in seen_ch:
                seen_ch.add(sig)
                ch_filt.append(P_c)
        _CH_CACHE[ch_key] = (ch_filt, ch_deg4_raw)
    ch_all, ch_deg4_raw = _CH_CACHE[ch_key]

    if not compact_basis:
        for P in ch_all:
            if use_cubics:
                eq_polys.append(P)
                collect(P)
            else:
                if all(k in keys_set for k in P):
                    eq_polys.append(P)
    else:
        # Collect pure-X and pure-P CH identities (preserves M_3^2 / Myers-YM exact syzygies)
        # plus 1-step connected CH identities sharing >=1 key with keys_set and adding <=1 key
        for P in ch_all:
            if all(all(tok < 3 for w in ck for tok in w) or all(tok >= 3 for w in ck for tok in w) for ck in P):
                eq_polys.append(P)
                collect(P)
            else:
                deferred_eq_polys.append(P)

    if extra_eq_polys is not None:
        for P in extra_eq_polys:
            eq_polys.append(P)
            collect(P)

    # Close keys_set under dagger and time-reversal word reversal!
    while True:
        extra = set()
        for ck in list(keys_set):
            for kk in eng.dag({ck: 1.0 + 0j}):
                ck2 = canon_sym_3mat(kk, parity_even_only=parity_even_only)
                if ck2 is not None and ck2 not in keys_set:
                    extra.add(ck2)
            rev_st = tuple(sorted(eng._canon_trace(w[::-1]) for w in ck))
            ck_rev = canon_sym_3mat(rev_st, parity_even_only=parity_even_only)
            if ck_rev is not None and ck_rev not in keys_set:
                extra.add(ck_rev)
        if not extra:
            break
        keys_set.update(extra)

    if compact_basis and deferred_eq_polys:
        for P in deferred_eq_polys:
            if all((canon_sym_3mat(k, parity_even_only=parity_even_only) in keys_set or canon_sym_3mat(k, parity_even_only=parity_even_only) is None) for k in P):
                eq_polys.append(P)

    # Zero-variable-bloat deg-8 CH & scalar*Gauss when use_deg8
    if use_deg8:
        uv_pairs = list(dict.fromkeys(
            eng._canon_trace((a, b))
            for a, b in itertools.combinations_with_replacement(range(6), 2)
            if (a % 3) == (b % 3)
        ))
        for P in ch_deg4_raw:
            for uv1 in uv_pairs:
                P_prod = {}
                keep = True
                for st, val in P.items():
                    new_st = tuple(sorted(st + (uv1,)))
                    ck = canon_sym_3mat(new_st, parity_even_only=parity_even_only)
                    if ck is not None and ck not in keys_set:
                        keep = False
                        break
                    P_prod[new_st] = P_prod.get(new_st, 0.0j) + val
                if keep and P_prod:
                    eq_polys.append(P_prod)

    # Continuous SO(3) infinitesimal invariance equations delta_{ab}(st) == 0 (when image inside keys_set)
    # Seed from all trace products in keys_set AND single-axis flips up to deg 4
    so3_polys: List[Dict] = []
    deg_max_so3 = max(sum(len(w) for w in ck) for ck in keys_set) if keys_set else 4
    # Generate all states with (c0+1, c1+1, c2) odd difference -> delta_{01} maps to keys_set!
    for ck in list(keys_set):
        for a, b in ((0, 1), (1, 2), (2, 0)):
            # Shift one token from a -> b inside ck to create candidate generator of delta_{ab}
            for ti, w in enumerate(ck):
                for pos, tok in enumerate(w):
                    if tok % 3 == a:
                        shift = 3 if tok >= 3 else 0
                        nw = w[:pos] + (b + shift,) + w[pos + 1:]
                        seed = tuple(sorted(ck[:ti] + (eng._canon_trace(nw),) + ck[ti + 1:]))
                        dP = eng.so3_deriv({seed: 1.0 + 0j}, a, b)
                        if dP and all(
                            (canon_sym_3mat(k, parity_even_only=parity_even_only) is None or
                             canon_sym_3mat(k, parity_even_only=parity_even_only) in keys_set)
                            for k in dP
                        ):
                            so3_polys.append(dP)

    canon_list = sorted(keys_set)
    ck_to_base = {ck: i for i, ck in enumerate(canon_list)}
    n_vars = 2 * len(canon_list)

    # Exact orthogonal Time-Reversal pre-reduction v = P_TR @ w (every row of P_TR has <= 1 nonzero!).
    # Reduces n_vars by ~2.5-3.5x with zero loss of information before QR/SVD.
    var_to_tr: List[Optional[Tuple[int, float]]] = [None] * n_vars
    tr_rows, tr_cols, tr_vals = [], [], []
    n_tr = 0
    inv_rt2 = 1.0 / math.sqrt(2.0)
    for idx, ck in enumerate(canon_list):
        bi = 2 * idx
        n_p = sum(1 for w in ck for tok in w if tok >= 3)
        sgn_tr = -1.0 if (n_p % 2 == 1) else 1.0
        rev_st = tuple(sorted(eng._canon_trace(w[::-1]) for w in ck))
        ck_rev = canon_sym_3mat(rev_st, parity_even_only=parity_even_only)
        idx_rev = ck_to_base[ck_rev]
        if idx_rev < idx:
            continue
        if idx_rev == idx:
            if sgn_tr > 0.0:
                var_to_tr[bi] = (n_tr, 1.0)
                tr_rows.append(bi); tr_cols.append(n_tr); tr_vals.append(1.0)
                n_tr += 1
            else:
                var_to_tr[bi + 1] = (n_tr, 1.0)
                tr_rows.append(bi + 1); tr_cols.append(n_tr); tr_vals.append(1.0)
                n_tr += 1
        else:
            bj = 2 * idx_rev
            var_to_tr[bi] = (n_tr, inv_rt2)
            var_to_tr[bj] = (n_tr, sgn_tr * inv_rt2)
            tr_rows.extend([bi, bj]); tr_cols.extend([n_tr, n_tr]); tr_vals.extend([inv_rt2, sgn_tr * inv_rt2])
            n_tr += 1
            var_to_tr[bi + 1] = (n_tr, inv_rt2)
            var_to_tr[bj + 1] = (n_tr, -sgn_tr * inv_rt2)
            tr_rows.extend([bi + 1, bj + 1]); tr_cols.extend([n_tr, n_tr]); tr_vals.extend([inv_rt2, -sgn_tr * inv_rt2])
            n_tr += 1
    P_TR = sp.csc_matrix((tr_vals, (tr_rows, tr_cols)), shape=(n_vars, n_tr))

    def poly_vecs_sparse(P: Dict) -> Tuple[Dict[int, float], Dict[int, float]]:
        rd: Dict[int, float] = {}
        id_: Dict[int, float] = {}
        for k, v in P.items():
            ck = canon_sym_3mat(k, parity_even_only=parity_even_only)
            if ck is None or ck not in ck_to_base:
                continue
            bi = 2 * ck_to_base[ck]
            vr, vi = float(v.real), float(v.imag)
            if vr != 0.0:
                rd[bi] = rd.get(bi, 0.0) + vr
                id_[bi + 1] = id_.get(bi + 1, 0.0) + vr
            if vi != 0.0:
                rd[bi + 1] = rd.get(bi + 1, 0.0) - vi
                id_[bi] = id_.get(bi, 0.0) + vi
        return {c: x for c, x in rd.items() if abs(x) > 1e-13}, {c: x for c, x in id_.items() if abs(x) > 1e-13}

    def poly_vecs(P: Dict) -> Tuple[np.ndarray, np.ndarray]:
        rv = np.zeros(n_vars, dtype=np.float64)
        iv = np.zeros(n_vars, dtype=np.float64)
        rd, id_ = poly_vecs_sparse(P)
        for c, x in rd.items():
            rv[c] = x
        for c, x in id_.items():
            iv[c] = x
        return rv, iv

    full_rows, full_cols, full_vals, full_b = [], [], [], []
    w_rows, w_cols, w_vals, w_b = [], [], [], []
    seen_w_sigs = set()
    n_full_eq = 0
    n_w_eq = 0

    def add_sparse_eq(d_row: Dict[int, float], rhs_val: float) -> None:
        nonlocal n_full_eq, n_w_eq
        if not d_row:
            return
        nrm = math.sqrt(sum(val * val for val in d_row.values()))
        if nrm <= 1e-13:
            return
        inv_nrm = 1.0 / nrm
        for col, val in d_row.items():
            full_rows.append(n_full_eq); full_cols.append(col); full_vals.append(val * inv_nrm)
        full_b.append(rhs_val * inv_nrm)
        n_full_eq += 1

        wd: Dict[int, float] = {}
        for col, val in d_row.items():
            mp = var_to_tr[col]
            if mp is not None:
                wc, ws = mp
                wd[wc] = wd.get(wc, 0.0) + val * ws
        wd = {wc: wx for wc, wx in wd.items() if abs(wx) > 1e-13}
        if not wd:
            return
        wnrm = math.sqrt(sum(val * val for val in wd.values()))
        if wnrm <= 1e-13:
            return
        inv_wn = 1.0 / wnrm
        # Canonicalize sign of leading entry for deduplication
        first_c = min(wd)
        sgn_sig = -1.0 if wd[first_c] < 0.0 else 1.0
        sig = tuple((wc, round(sgn_sig * wd[wc] * inv_wn, 9)) for wc in sorted(wd)) + (round(sgn_sig * rhs_val * inv_wn, 9),)
        if sig in seen_w_sigs:
            return
        seen_w_sigs.add(sig)
        for wc, wx in wd.items():
            w_rows.append(n_w_eq); w_cols.append(wc); w_vals.append(wx * inv_wn)
        w_b.append(rhs_val * inv_wn)
        n_w_eq += 1

    bi_id = 2 * ck_to_base[()]
    add_sparse_eq({bi_id: 1.0}, 1.0)
    add_sparse_eq({bi_id + 1: 1.0}, 0.0)

    for ck in canon_list:
        bi = 2 * ck_to_base[ck]
        # 1. Hermiticity <st>^* = <dag(st)>
        rdd, idd = poly_vecs_sparse(eng.dag({ck: 1.0 + 0j}))
        er = {c: -v for c, v in rdd.items()}
        er[bi] = er.get(bi, 0.0) + 1.0
        er = {c: v for c, v in er.items() if abs(v) > 1e-12}
        ei = {c: -v for c, v in idd.items()}
        ei[bi + 1] = ei.get(bi + 1, 0.0) - 1.0
        ei = {c: v for c, v in ei.items() if abs(v) > 1e-12}
        add_sparse_eq(er, 0.0)
        add_sparse_eq(ei, 0.0)
        # 2. Time-reversal reality <st>^* = (-1)^{n_P} <rev(st)> (for exact A_s verification)
        n_p = sum(1 for w in ck for tok in w if tok >= 3)
        sgn_tr = -1.0 if (n_p % 2 == 1) else 1.0
        rev_st = tuple(sorted(eng._canon_trace(w[::-1]) for w in ck))
        rd_tr, id_tr = poly_vecs_sparse({rev_st: sgn_tr + 0.0j})
        tr_r = {c: -v for c, v in rd_tr.items()}
        tr_r[bi] = tr_r.get(bi, 0.0) + 1.0
        tr_r = {c: v for c, v in tr_r.items() if abs(v) > 1e-12}
        tr_i = {c: -v for c, v in id_tr.items()}
        tr_i[bi + 1] = tr_i.get(bi + 1, 0.0) - 1.0
        tr_i = {c: v for c, v in tr_i.items() if abs(v) > 1e-12}
        add_sparse_eq(tr_r, 0.0)
        add_sparse_eq(tr_i, 0.0)

    for Peq in sd_polys + eq_polys + so3_polys:
        rd, id_ = poly_vecs_sparse(Peq)
        if rd:
            add_sparse_eq(rd, 0.0)
        if id_:
            add_sparse_eq(id_, 0.0)

    A_s = sp.csr_matrix((full_vals, (full_rows, full_cols)), shape=(n_full_eq, n_vars))
    b_s = np.asarray(full_b, dtype=np.float64)
    A_w = sp.coo_matrix((w_vals, (w_rows, w_cols)), shape=(n_w_eq, n_tr)).toarray()
    b_w = np.asarray(w_b, dtype=np.float64)
    if A_w.shape[0] > 2 * A_w.shape[1]:
        R_aug = np.linalg.qr(np.hstack([A_w, b_w[:, None]]), mode="r")
        A_svd, b_svd = R_aug[:, :-1], R_aug[:, -1]
    else:
        A_svd, b_svd = A_w, b_w
    U_s, S_s, Vt_s = la.svd(A_svd, full_matrices=(A_svd.shape[0] < A_svd.shape[1]), lapack_driver="gesdd")
    rk = int(np.sum(S_s > 1e-10 * S_s[0]))
    w0 = (Vt_s[:rk, :].T / S_s[:rk]) @ (U_s[:, :rk].T @ b_svd)
    v0 = P_TR @ w0
    res_eq = float(np.max(np.abs(A_s @ v0 - b_s)))
    assert res_eq < 1e-9, f"N={N} mode={mode} eq_res too large: {res_eq}"
    N_null = P_TR @ Vt_s[rk:, :].T

    def build_2K(Pmat) -> Tuple[sp.csc_matrix, int]:
        K = len(Pmat)
        n2 = 2 * K
        rows, cols, vals = [], [], []
        for i in range(K):
            for j in range(K):
                rv, iv = poly_vecs(Pmat[i][j])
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

    Fpos = [(build_2K(Ap), degs) for _, Ap, degs in pos_mats]
    Fkms = [(build_2K(Ap)[0], build_2K(Bp)[0], build_2K(Cp)[0], 2 * K, degs) for K, Ap, Bp, Cp, degs in kms_mats]

    cE, _ = poly_vecs(H)
    cR2, _ = poly_vecs(R2)
    cP2, _ = poly_vecs(P2)
    cS0, _ = poly_vecs(S0)
    cM3, _ = poly_vecs(M3)
    cY4, _ = poly_vecs(Y4)
    cM_XXP, _ = poly_vecs(ops["M_XXP"])

    stack = [
        cE[None, :] @ N_null,
        cR2[None, :] @ N_null,
        cP2[None, :] @ N_null,
        cS0[None, :] @ N_null,
        cM3[None, :] @ N_null,
        cY4[None, :] @ N_null,
        cM_XXP[None, :] @ N_null,
    ]
    for (Fp, _), _ in Fpos:
        stack.append(Fp @ N_null)
    for FA, FB, FC, _, _ in Fkms:
        stack.extend([FA @ N_null, FB @ N_null, FC @ N_null])
    normed = [np.asarray(b, dtype=np.float64) / np.linalg.norm(b) for b in stack if np.linalg.norm(b) > 1e-12]
    _, Sa, Vta = la.svd(np.vstack(normed), full_matrices=False, lapack_driver="gesdd")
    rka = int(np.sum(Sa > 1e-9 * Sa[0]))
    N_act = N_null @ Vta[:rka].T

    def obs_proj(c_vec: np.ndarray) -> Tuple[float, np.ndarray]:
        c0 = float(c_vec @ v0)
        cz = c_vec @ N_act
        cz[np.abs(cz) < 1e-13] = 0.0
        return c0, cz

    obs_vecs = {
        "H": obs_proj(cE),
        "R2": obs_proj(cR2),
        "P2": obs_proj(cP2),
        "S0": obs_proj(cS0),
        "M3": obs_proj(cM3),
        "Y4": obs_proj(cY4),
        "M_XXP": obs_proj(cM_XXP),
    }

    def proj(F: sp.csc_matrix) -> Tuple[np.ndarray, np.ndarray]:
        c0 = np.asarray(F @ v0).ravel()
        B = np.asarray(F @ N_act)
        c0[np.abs(c0) < 1e-12] = 0.0
        B[np.abs(B) < 1e-12] = 0.0
        return c0, B

    pos_proj = [(proj(Fp), n2p, degs) for (Fp, n2p), degs in Fpos]
    kms_proj = [(proj(FA), proj(FB), proj(FC), n2, degs) for FA, FB, FC, n2, degs in Fkms]
    kappa_N = float(N * (N * N - 1)) / 32.0

    def check_feasible_vector(v_cand: np.ndarray, T_val: float) -> Dict:
        eq_err = float(np.max(np.abs(A_s @ v_cand - b_s)))
        min_pos_eig = float("inf")
        for (Fp, n2p), _ in Fpos:
            M = np.asarray(Fp @ v_cand).reshape(n2p, n2p)
            M = 0.5 * (M + M.T)
            min_pos_eig = min(min_pos_eig, float(np.min(la.eigvalsh(M))))
        beta = 1.0 / float(T_val)
        max_rel = -float("inf")
        for FA, FB, FC, n2, _ in Fkms:
            Am = 0.5 * (np.asarray(FA @ v_cand).reshape(n2, n2) + np.asarray(FA @ v_cand).reshape(n2, n2).T)
            Bm = 0.5 * (np.asarray(FB @ v_cand).reshape(n2, n2) + np.asarray(FB @ v_cand).reshape(n2, n2).T)
            Cm = 0.5 * (np.asarray(FC @ v_cand).reshape(n2, n2) + np.asarray(FC @ v_cand).reshape(n2, n2).T)
            evA, UA = la.eigh(Am)
            evB, UB = la.eigh(Bm)
            Ah = (UA * np.sqrt(np.maximum(evA, 1e-14))[None, :]) @ UA.T
            Bi = (UB * (1.0 / np.maximum(evB, 1e-14))[None, :]) @ UB.T
            M = 0.5 * (Ah @ Bi @ Ah + (Ah @ Bi @ Ah).T)
            evM, UM = la.eigh(M)
            Dop = Ah @ ((UM * np.log(np.maximum(evM, 1e-14))[None, :]) @ UM.T) @ Ah
            Dop = 0.5 * (Dop + Dop.T)
            max_rel = max(max_rel, float(np.max(la.eigvalsh(Dop - beta * Cm))))
        # Check Myers LMIs on candidate vector
        r2_v = float(cR2 @ v_cand)
        m3_v = float(cM3 @ v_cand)
        y4_v = float(cY4 @ v_cand)
        myers_cs_gap = 0.5 * r2_v * y4_v - m3_v ** 2
        kappa_gap = kappa_N * (y4_v ** 3) - (m3_v ** 4)
        return {
            "E_from_v": float(cE @ v_cand),
            "R2_from_v": r2_v,
            "M3_from_v": m3_v,
            "Y4_from_v": y4_v,
            "max_eq_err": eq_err,
            "min_pos_eig": min_pos_eig,
            "max_D_op_minus_betaC": max_rel,
            "myers_cs_gap": myers_cs_gap,
            "kappa_gap": kappa_gap,
        }

    def solve_T(
        T_val: float,
        targets: Sequence[str] = ("H",),
        m_q: int = 8,
        max_clarabel_iter: int = 700,
        fixed_moments: Optional[Dict[str, float]] = None,
        enforce_gibbs_sign: bool = False,
    ) -> Dict:
        tq, wq = gauss_radau_left_01(m_q)
        sb = max(3.0, 2.5 * float(T_val), abs(alpha) * 1.5 + 1.0)
        beta = 1.0 / float(T_val)
        den = max(1.0, beta)
        s_beta = beta / den
        s_rhs = 1.0 / den

        z = cp.Variable(rka)
        cons = []
        for (c0, B), n2p, degs in pos_proj:
            D = np.diag([sb ** (-d) for d in degs] * 2)
            Pm = cp.reshape(c0 + B @ z, (n2p, n2p), order="C")
            Pm = D @ (0.5 * (Pm + Pm.T)) @ D
            cons.append(Pm >> 0)
        for (a0, Ba), (b0, Bb), (c0m, Bc), n2, degs in kms_proj:
            D = np.diag([sb ** (-d) for d in degs] * 2)
            Am = D @ (0.5 * (cp.reshape(a0 + Ba @ z, (n2, n2), order="C") + cp.reshape(a0 + Ba @ z, (n2, n2), order="C").T)) @ D
            Bm = D @ (0.5 * (cp.reshape(b0 + Bb @ z, (n2, n2), order="C") + cp.reshape(b0 + Bb @ z, (n2, n2), order="C").T)) @ D
            Cm = D @ (0.5 * (cp.reshape(c0m + Bc @ z, (n2, n2), order="C") + cp.reshape(c0m + Bc @ z, (n2, n2), order="C").T)) @ D
            cons.extend([Am >> 0, Bm >> 0])
            rhs = wq[0] * (Am - Bm)
            for j in range(1, m_q):
                Zj = cp.Variable((n2, n2), symmetric=True)
                cons.append(cp.bmat([[Zj, Am], [Am, (1.0 - tq[j]) * Am + tq[j] * Bm]]) >> 0)
                rhs = rhs + (wq[j] / tq[j]) * (Zj - Am)
            cons.append(s_beta * Cm - s_rhs * rhs >> 0)

        # Exact Heisenberg-Myers 3x3 Hermitian matrix-traced positivity sum_i <Tr(M_a^dag M_b)> >= 0
        # for M = [X_i, P_i, C_i] (encoded as 6x6 real PSD block)
        r2_expr = obs_vecs["R2"][0] + obs_vecs["R2"][1] @ z
        p2_expr = obs_vecs["P2"][0] + obs_vecs["P2"][1] @ z
        s0_expr = obs_vecs["S0"][0] + obs_vecs["S0"][1] @ z
        m3_expr = obs_vecs["M3"][0] + obs_vecs["M3"][1] @ z
        y4_expr = obs_vecs["Y4"][0] + obs_vecs["Y4"][1] @ z
        mxxp_expr = obs_vecs["M_XXP"][0] + obs_vecs["M_XXP"][1] @ z
        if not use_adj:
            if use_cubics:
                # 6x6 real block for Hermitian [X_i, P_i, C_i]:
                # A = [[R2, S0, M3], [S0, P2, M_XXP], [M3, M_XXP, 0.5*Y4]]
                # B = [[0, ccr, 0], [-ccr, 0, 0], [0, 0, 0]] with ccr = 1.5*(N^2-1)
                ccr = 1.5 * float(N * N - 1)
                d1 = 1.0 / math.sqrt(sb)
                d2 = 1.0 / sb
                A_hm = cp.bmat([
                    [d1 * d1 * r2_expr, d1 * d1 * s0_expr, d1 * d2 * m3_expr],
                    [d1 * d1 * s0_expr, d1 * d1 * p2_expr, d1 * d2 * mxxp_expr],
                    [d1 * d2 * m3_expr, d1 * d2 * mxxp_expr, 0.5 * d2 * d2 * y4_expr],
                ])
                B_hm = np.array([
                    [0.0, d1 * d1 * ccr, 0.0],
                    [-d1 * d1 * ccr, 0.0, 0.0],
                    [0.0, 0.0, 0.0],
                ])
                cons.append(cp.bmat([[A_hm, -B_hm], [B_hm, A_hm]]) >> 0)
            else:
                cons.append(cp.bmat([[r2_expr / sb, m3_expr / (sb ** 1.5)], [m3_expr / (sb ** 1.5), 0.5 * y4_expr / (sb ** 2)]]) >> 0)
        if use_kappa_lmi:
            u_aux = cp.Variable(nonneg=True)
            # u^2 <= kappa_N * Y4 and M3^2 <= u * Y4  =>  |M3| <= kappa_N^(1/4) * Y4^(3/4)
            s_y = sb ** 2
            s_m = sb ** 1.5
            s_u = math.sqrt(kappa_N * s_y)
            cons.append(cp.bmat([[u_aux / s_u, m3_expr / s_m], [m3_expr / s_m, (s_u / (s_m ** 2)) * y4_expr]]) >> 0)
            cons.append(cp.bmat([[kappa_N / s_u, u_aux / s_u], [u_aux / s_u, y4_expr / s_u]]) >> 0)
        if enforce_gibbs_sign and alpha != 0.0:
            if alpha > 0.0:
                cons.append(m3_expr <= 0.0)
            else:
                cons.append(m3_expr >= 0.0)
        if fixed_moments is not None:
            for oname, oval in fixed_moments.items():
                o0, oz = obs_vecs[oname]
                cons.append(o0 + oz @ z == float(oval))

        out: Dict = {}
        for tgt in targets:
            c0_t, cz_t = obs_vecs[tgt]
            out[tgt] = {}
            for sense in ("min", "max"):
                obj = cp.Minimize(c0_t + cz_t @ z) if sense == "min" else cp.Maximize(c0_t + cz_t @ z)
                prob = cp.Problem(obj, cons)
                st, val = safe_solve_thermal(prob, max_clarabel_iter=max_clarabel_iter)
                out[tgt][sense] = val
                out[tgt][f"status_{sense}"] = st
        return out

    return {
        "N": N,
        "mu": mu,
        "g": g,
        "alpha": alpha,
        "mode": mode,
        "n_vars": n_vars,
        "rank": rk,
        "n_free": int(N_null.shape[1]),
        "n_act": rka,
        "eq_res": res_eq,
        "canon_list": canon_list,
        "check_feasible_vector": check_feasible_vector,
        "solve_T": solve_T,
        "obs_vecs": obs_vecs,
    }
