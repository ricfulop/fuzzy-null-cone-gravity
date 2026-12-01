"""Certified Finite-N (N=2, 3) 4-Matrix Mini-IKKT / 4D Yang-Mills Thermal KMS SDP Engine.

Supports:
  1. Full isotropic SO(4) x SU(N) symmetry reduction (mu0 == mus, alpha == 0),
     with S_4 signed permutations, continuous SO(4) derivations, and Schur-decoupled
     scalar, 2-form J_{mn}, spin-2 traceless symmetric tensor T4, and N=3 cubic vector blocks.
  2. Anisotropic / Myers-deformed SO(3) x Z_2 x SU(N) symmetry reduction (mu0 != mus
     and/or spatial Myers flux alpha != 0), separating temporal (R0_2, P0_2, Y0s) and
     spatial (Rs_2, Ps_2, Yss, M3, spin-2 Ts, temporal-spatial vector V_0i) sectors.
  3. Exact normal-ordered linear Gauss ideal, finite-N Cayley-Hamilton syzygies,
     exact orthogonal time-reversal pre-reduction P_TR, and Gauss-Radau KMS matrix-log LMIs.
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

from ikkt4_algebra import SUN4MatrixAlgebra, gauss_radau_left_01

_S4_PERMS = tuple(itertools.permutations((0, 1, 2, 3)))
_S3_SPAT = tuple((0,) + p for p in itertools.permutations((1, 2, 3)))
_A3_SPAT = ((0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
_CH4_CACHE: Dict[Tuple[int, str, bool], Tuple[List[Dict], List[Dict]]] = {}


@functools.lru_cache(maxsize=262144)
def canon_sym_4mat_so4(st: Tuple[Tuple[int, ...], ...]) -> Optional[Tuple]:
    """Canonicalize normal-ordered 4-matrix trace product under S_4 signed axis symmetry."""
    counts = [0, 0, 0, 0]
    for w in st:
        for tok in w:
            counts[tok % 4] += 1
    if (counts[0] | counts[1] | counts[2] | counts[3]) & 1:
        return None
    best = None
    for perm in _S4_PERMS:
        cand = tuple(
            sorted(
                SUN4MatrixAlgebra._canon_trace(tuple(perm[tok % 4] + (4 if tok >= 4 else 0) for tok in w))
                for w in st
            )
        )
        if best is None or cand < best:
            best = cand
    return best


@functools.lru_cache(maxsize=262144)
def canon_sym_4mat_so3z2(st: Tuple[Tuple[int, ...], ...], parity_even_only: bool = True) -> Optional[Tuple]:
    """Canonicalize normal-ordered 4-matrix trace product under Z_2 (axis 0) x SO(3) (axes 1,2,3)."""
    counts = [0, 0, 0, 0]
    for w in st:
        for tok in w:
            counts[tok % 4] += 1
    if counts[0] % 2 != 0:
        return None
    p1, p2, p3 = counts[1] % 2, counts[2] % 2, counts[3] % 2
    if not (p1 == p2 == p3):
        return None
    if parity_even_only and p1 != 0:
        return None
    perms = _S3_SPAT if p1 == 0 else _A3_SPAT
    best = None
    for perm in perms:
        cand = tuple(
            sorted(
                SUN4MatrixAlgebra._canon_trace(tuple(perm[tok % 4] + (4 if tok >= 4 else 0) for tok in w))
                for w in st
            )
        )
        if best is None or cand < best:
            best = cand
    return best


def safe_solve_thermal(prob: cp.Problem, max_clarabel_iter: int = 700) -> Tuple[str, Optional[float]]:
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
            prob.solve(solver=cp.SCS, eps=1e-5, max_iters=2500, warm_start=True)
            if prob.status in ("optimal", "optimal_inaccurate") and prob.value is not None:
                return f"{cp.SCS}:{prob.status}", float(prob.value)
            if prob.status in ("infeasible", "infeasible_inaccurate", "unbounded"):
                return f"{cp.SCS}:{prob.status}", None
        except BaseException as ex:
            if isinstance(ex, (KeyboardInterrupt, SystemExit)):
                raise
    return "solver_error", None


def _contract_list_pos(eng: SUN4MatrixAlgebra, ops_list: Sequence[List[Dict]], norm: float) -> List[List[Dict]]:
    K = len(ops_list)
    M = len(ops_list[0])
    mat = [[{} for _ in range(K)] for _ in range(K)]
    for i in range(K):
        for j in range(K):
            acc: Dict = {}
            for k in range(M):
                acc = eng.add(acc, eng.mul(eng.dag(ops_list[i][k]), ops_list[j][k]), norm)
            mat[i][j] = acc
    return mat


def _contract_list_kms(eng: SUN4MatrixAlgebra, ops_list: Sequence[List[Dict]], H: Dict, norm: float):
    K = len(ops_list)
    M = len(ops_list[0])
    Ap = [[{} for _ in range(K)] for _ in range(K)]
    Bp = [[{} for _ in range(K)] for _ in range(K)]
    Cp = [[{} for _ in range(K)] for _ in range(K)]
    sd: List[Dict] = []
    for i in range(K):
        for j in range(K):
            pA, pB, pC = {}, {}, {}
            for k in range(M):
                Od = eng.dag(ops_list[i][k])
                O = ops_list[j][k]
                pA = eng.add(pA, eng.mul(Od, O), norm)
                pB = eng.add(pB, eng.mul(O, Od), norm)
                pC = eng.add(pC, eng.mul(Od, eng.comm(H, O)), norm)
            Ap[i][j], Bp[i][j], Cp[i][j] = pA, pB, pC
            cHA = eng.comm(H, pA)
            if cHA:
                sd.append(cHA)
    return Ap, Bp, Cp, sd


def _flatten_tensor(tmat: List[List[Dict]]) -> List[Dict]:
    return [cell for row in tmat for cell in row]


def build_4mat_kms_engine(
    N: int,
    mu0: float = 1.0,
    mus: float = 1.0,
    g: float = 1.0,
    alpha: float = 0.0,
    mode: str = "closed_deg6",
    symmetry: Optional[str] = None,
    use_kappa_lmi: bool = False,
    compact_basis: bool = True,
) -> Dict:
    """Build certified SO(4) or SO(3)xZ_2 reduced 4-matrix SU(N) thermal KMS SDP engine.

    Modes:
      - 'closed_deg6' : Gauged singlet KMS + linear Gauss + finite-N CH (deg <= 6)
      - 'closed_deg8' : Adds deg-4 scalars (R4^2, P4^2, Y4, K_XP4, G2_XP4, W_Y4P) & deg-8 filtered CH/loc
    """
    if symmetry is None:
        symmetry = "so4" if (abs(mu0 - mus) < 1e-13 and abs(alpha) < 1e-13) else "so3_z2"
    assert symmetry in ("so4", "so3_z2")
    if symmetry == "so4":
        assert abs(mu0 - mus) < 1e-13 and abs(alpha) < 1e-13, "so4 requires isotropic mu0==mus and alpha==0"

    include_myers = (abs(alpha) > 1e-13)
    parity_even_only = not include_myers
    use_deg8 = (mode == "closed_deg8")

    if symmetry == "so4":
        canon_fn = canon_sym_4mat_so4
    else:
        canon_fn = lambda st: canon_sym_4mat_so3z2(st, parity_even_only=parity_even_only)

    eng = SUN4MatrixAlgebra(N=N)
    ops = eng.build_ikkt4_ops(mu0=mu0, mus=mus, g=g, alpha=alpha)
    H = ops["H"]
    id_op = ops["id"]
    G2 = ops["G2"]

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

    if symmetry == "so4":
        R4, P4, S0, Y4 = ops["R4_2"], ops["P4_2"], ops["S0_4"], ops["Y4"]
        if not use_deg8:
            add_scalar_pos([id_op, R4, P4, S0], [0.0, 1.0, 1.0, 1.0])
            add_scalar_kms([R4, P4, S0], [1.0, 1.0, 1.0])
        else:
            deg8_ops = [
                id_op, R4, P4, S0,
                eng.mul(R4, R4), eng.mul(P4, P4), eng.mul(R4, P4), eng.mul(S0, S0),
                Y4, ops["K_XP4"], ops["G2_XP4"], ops["W_Y4P"],
            ]
            deg8_degs = [0.0, 1.0, 1.0, 1.0] + [2.0] * 8
            if N == 3:
                deg8_ops.append(ops["G2_XX4"])
                deg8_degs.append(2.0)
            add_scalar_pos(deg8_ops, deg8_degs)
            add_scalar_loc([id_op, R4, P4, S0], Y4, [1.0, 2.0, 2.0, 2.0])
            add_scalar_loc([id_op, R4, P4, S0], H, [1.0, 2.0, 2.0, 2.0])
            add_scalar_kms([R4, P4, S0, Y4], [1.0, 1.0, 1.0, 2.0])

        # Localizing R4 and P4
        add_scalar_loc([id_op, R4, P4, S0], R4, [0.5, 1.5, 1.5, 1.5])
        add_scalar_loc([id_op, R4, P4, S0], P4, [0.5, 1.5, 1.5, 1.5])
        if not use_deg8:
            add_scalar_loc([id_op], Y4, [1.0])
            if mu0 > 0.0 and g == 0.0:
                E0_free = 2.0 * float(N * N - 1) * mu0
                add_scalar_loc([id_op, R4, P4, S0], eng.add(H, id_op, -E0_free), [0.5, 1.5, 1.5, 1.5])

        # SO(4) spin-2 traceless symmetric 9-tensor block
        t4_ops = [_flatten_tensor(ops["T4_XX"]), _flatten_tensor(ops["T4_PP"]), _flatten_tensor(ops["T4_XP"])]
        pos_mats.append((3, _contract_list_pos(eng, t4_ops, 1.0 / 9.0), [1.0, 1.0, 1.0]))
        At, Bt, Ct, sdt = _contract_list_kms(eng, t4_ops, H, 1.0 / 9.0)
        kms_mats.append((3, At, Bt, Ct, [1.0, 1.0, 1.0]))
        sd_polys.extend(sdt)

        # SO(4) angular momentum 6-tensor block
        pos_mats.append((1, _contract_list_pos(eng, [ops["J_so4"]], 1.0 / 6.0), [1.0]))

        # N=3 cubic d_{abc} 4-vectors
        if N == 3:
            v4_cubs = [ops["V4_XXX"], ops["V4_PPX"], ops["V4_XXP"], ops["V4_PPP"], ops["V4_XPX"], ops["V4_XPP"]]
            pos_mats.append((len(v4_cubs), _contract_list_pos(eng, v4_cubs, 0.25), [1.5] * len(v4_cubs)))
            if g == 0.0:
                Av, Bv, Cv, sdv = _contract_list_kms(eng, v4_cubs, H, 0.25)
                kms_mats.append((len(v4_cubs), Av, Bv, Cv, [1.5] * len(v4_cubs)))
                sd_polys.extend(sdv)

        extra_sd = [R4, P4, S0, Y4, G2, ops["G2_XX4"], ops["G2_PP4"], eng.mul(R4, R4), eng.mul(P4, P4), eng.mul(R4, P4)]
    else:
        R0, P0, S0_0 = ops["R0_2"], ops["P0_2"], ops["S0_0"]
        Rs, Ps, S0_s = ops["Rs_2"], ops["Ps_2"], ops["S0_s"]
        Y0s, Yss, Y4 = ops["Y0s"], ops["Yss"], ops["Y4"]
        sc_base = [id_op, R0, P0, S0_0, Rs, Ps, S0_s]
        sc_degs = [0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]
        kms_sc = [R0, P0, S0_0, Rs, Ps, S0_s]
        kms_sc_degs = [1.0] * 6
        myers_ops: List[Dict] = []
        if include_myers:
            myers_ops = [ops["M_XXX"], ops["M_XXP"], ops["M_XPP"], ops["M_PPP"]]
            sc_base = sc_base + myers_ops
            sc_degs = sc_degs + [1.5] * 4
            if g == 0.0:
                kms_sc = kms_sc + myers_ops
                kms_sc_degs = kms_sc_degs + [1.5] * 4

        add_scalar_pos(sc_base, sc_degs)
        add_scalar_kms(kms_sc, kms_sc_degs)
        add_scalar_loc([id_op, R0, P0, Rs, Ps], R0, [0.5, 1.5, 1.5, 1.5, 1.5])
        add_scalar_loc([id_op, R0, P0, Rs, Ps], Rs, [0.5, 1.5, 1.5, 1.5, 1.5])
        add_scalar_loc([id_op, R0, P0, Rs, Ps], P0, [0.5, 1.5, 1.5, 1.5, 1.5])
        add_scalar_loc([id_op, R0, P0, Rs, Ps], Ps, [0.5, 1.5, 1.5, 1.5, 1.5])
        add_scalar_loc([id_op], Y0s, [1.0])
        add_scalar_loc([id_op], Yss, [1.0])
        if g == 0.0 and alpha == 0.0 and mu0 > 0.0 and mus > 0.0:
            E0_aniso = 0.5 * float(N * N - 1) * (mu0 + 3.0 * mus)
            add_scalar_loc([id_op, R0, P0, Rs, Ps], eng.add(H, id_op, -E0_aniso), [0.5, 1.5, 1.5, 1.5, 1.5])

        # SO(3) spatial spin-2 traceless symmetric 5-tensor block
        ts_ops = [_flatten_tensor(ops["Ts_XX"]), _flatten_tensor(ops["Ts_PP"]), _flatten_tensor(ops["Ts_XP"])]
        pos_mats.append((3, _contract_list_pos(eng, ts_ops, 0.2), [1.0, 1.0, 1.0]))
        Ats, Bts, Cts, sdts = _contract_list_kms(eng, ts_ops, H, 0.2)
        kms_mats.append((3, Ats, Bts, Cts, [1.0, 1.0, 1.0]))
        sd_polys.extend(sdts)

        # SO(3) temporal-spatial Z_2-odd vector block (couples X_0 to X_i!)
        v0i_ops = [ops["V_X0Xi"], ops["V_P0Pi"], ops["V_X0Pi"], ops["V_P0Xi"]]
        pos_mats.append((4, _contract_list_pos(eng, v0i_ops, 1.0 / 3.0), [1.0] * 4))
        Av0, Bv0, Cv0, sdv0 = _contract_list_kms(eng, v0i_ops, H, 1.0 / 3.0)
        kms_mats.append((4, Av0, Bv0, Cv0, [1.0] * 4))
        sd_polys.extend(sdv0)

        # Spatial angular momentum
        pos_mats.append((1, _contract_list_pos(eng, [ops["J_so3"]], 1.0 / 3.0), [1.0]))

        if use_deg8:
            # Compact deg-8 scalar upgrades (Y0s, Yss, R0^2, Rs^2, R0*Rs, P0^2, Ps^2)
            d8_ops = sc_base + [eng.mul(R0, R0), eng.mul(Rs, Rs), eng.mul(R0, Rs), eng.mul(P0, P0), eng.mul(Ps, Ps), Y0s, Yss]
            d8_degs = sc_degs + [2.0] * 7
            add_scalar_pos(d8_ops, d8_degs)
            add_scalar_loc([id_op, R0, P0, Rs, Ps], Y0s, [1.0, 2.0, 2.0, 2.0, 2.0])
            add_scalar_loc([id_op, R0, P0, Rs, Ps], Yss, [1.0, 2.0, 2.0, 2.0, 2.0])
            if abs(alpha) <= g * mus + 1e-12:
                add_scalar_loc([id_op, R0, P0, Rs, Ps], H, [1.0, 2.0, 2.0, 2.0, 2.0])
            if myers_ops and g != 0.0:
                add_scalar_kms(myers_ops, [1.5] * len(myers_ops))

        extra_sd = [R0, P0, S0_0, Rs, Ps, S0_s, Y0s, Yss, ops["M3"], G2, eng.mul(R0, Rs), eng.mul(Rs, Rs)]

    for W in extra_sd:
        cHW = eng.comm(H, W)
        if cHW:
            sd_polys.append(cHW)

    # Collect keys
    keys_set = set()

    def collect(P: Dict) -> None:
        for k in P:
            ck = canon_fn(k)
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
    for nm in ("H", "R0_2", "Rs_2", "R4_2", "P0_2", "Ps_2", "P4_2", "S0_0", "S0_s", "S0_4", "Y0s", "Yss", "Y4", "M3", "M_XXP"):
        collect(ops[nm])

    # Equality constraints: Gauss law + Cayley-Hamilton
    eq_polys: List[Dict] = []
    deferred_eq: List[Dict] = []

    gauss_mults = [id_op, ops["R4_2"], ops["P4_2"], ops["S0_4"], ops["Y4"]]
    if symmetry == "so3_z2":
        gauss_mults.extend([ops["R0_2"], ops["Rs_2"], ops["P0_2"], ops["Ps_2"], ops["M3"]])
    for W in gauss_mults:
        for p in (eng.mul(W, G2), eng.mul(G2, W)):
            eq_polys.append(p)
            collect(p)

    # Linear matrix Gauss ideal Tr(W G_hat) = 0, Tr(G_hat W) = 0 up to Lw = 2 (always), Lw = 3, 4 (deferred in compact_basis)
    for Lw in (0, 1, 2, 3, 4):
        if compact_basis and Lw == 4 and symmetry == "so3_z2":
            continue
        for W in itertools.product(range(8), repeat=Lw):
            c = [0, 0, 0, 0]
            for t in W:
                c[t % 4] += 1
            if symmetry == "so4":
                if (c[0] | c[1] | c[2] | c[3]) & 1:
                    continue
            else:
                if c[0] % 2 != 0 or not (c[1] % 2 == c[2] % 2 == c[3] % 2):
                    continue
                if parity_even_only and c[1] % 2 != 0:
                    continue
            rg = eng.trace_right_G(W)
            lg = eng.trace_left_G(W)
            if (not compact_basis) or (Lw <= 2):
                eq_polys.extend([rg, lg])
                collect(rg)
                collect(lg)
            else:
                deferred_eq.extend([rg, lg])

    # Finite-N Cayley-Hamilton (cached per (N, symmetry, parity_even_only))
    ch_key = (N, symmetry, parity_even_only)
    if ch_key not in _CH4_CACHE:
        max_ch_deg = 6
        ch_raw = eng.build_su2_ch_polys_4mat(max_deg=max_ch_deg, canon_fn=canon_fn) if N == 2 else eng.build_su3_ch_polys_4mat(max_deg=max_ch_deg, canon_fn=canon_fn)
        ch_deg4_uncanon = (
            eng.build_su2_ch_polys_4mat(max_deg=4, canon_fn=None)
            if N == 2
            else eng.build_su3_ch_polys_4mat(max_deg=4, canon_fn=None)
        )
        _CH4_CACHE[ch_key] = (ch_raw, ch_deg4_uncanon)
    ch_all, ch_deg4_raw = _CH4_CACHE[ch_key]

    if not compact_basis:
        for P in ch_all:
            eq_polys.append(P)
            collect(P)
    else:
        for P in ch_all:
            # Always include pure-X and pure-P CH identities (preserves exact rank-3/Y4/M3 syzygies)
            if all(all(tok < 4 for w in ck for tok in w) or all(tok >= 4 for w in ck for tok in w) for ck in P):
                eq_polys.append(P)
                collect(P)
            else:
                deferred_eq.append(P)

    # Close keys_set under dagger and word reversal
    while True:
        extra = set()
        for ck in list(keys_set):
            for kk in eng.dag({ck: 1.0 + 0j}):
                ck2 = canon_fn(kk)
                if ck2 is not None and ck2 not in keys_set:
                    extra.add(ck2)
            rev_st = tuple(sorted(eng._canon_trace(w[::-1]) for w in ck))
            ck_rev = canon_fn(rev_st)
            if ck_rev is not None and ck_rev not in keys_set:
                extra.add(ck_rev)
        if not extra:
            break
        keys_set.update(extra)

    if compact_basis and deferred_eq:
        for P in deferred_eq:
            if all((canon_fn(k) is None or canon_fn(k) in keys_set) for k in P):
                eq_polys.append(P)

    # Zero-variable-bloat deg-8 filtered CH (uncanonicalized deg-4 * axis-balanced uv1)
    if use_deg8:
        uv_pairs = list(dict.fromkeys(
            eng._canon_trace((a, b))
            for a, b in itertools.combinations_with_replacement(range(8), 2)
            if (a % 4) == (b % 4)
        ))
        for P in ch_deg4_raw:
            for uv1 in uv_pairs:
                P_prod: Dict = {}
                keep = True
                for st, val in P.items():
                    new_st = tuple(sorted(st + (uv1,)))
                    ck = canon_fn(new_st)
                    if ck is not None and ck not in keys_set:
                        keep = False
                        break
                    P_prod[new_st] = P_prod.get(new_st, 0.0j) + val
                if keep and P_prod:
                    eq_polys.append(P_prod)

    # Continuous rotational invariance derivations
    rot_pairs = ((0, 1), (0, 2), (0, 3), (1, 2), (2, 3), (3, 1)) if symmetry == "so4" else ((1, 2), (2, 3), (3, 1))
    rot_polys: List[Dict] = []
    for ck in list(keys_set):
        for a, b in rot_pairs:
            for ti, w in enumerate(ck):
                for pos, tok in enumerate(w):
                    if tok % 4 == a:
                        shift = 4 if tok >= 4 else 0
                        nw = w[:pos] + (b + shift,) + w[pos + 1:]
                        seed = tuple(sorted(ck[:ti] + (eng._canon_trace(nw),) + ck[ti + 1:]))
                        dP = eng.rot_deriv({seed: 1.0 + 0j}, a, b)
                        if dP and all((canon_fn(k) is None or canon_fn(k) in keys_set) for k in dP):
                            rot_polys.append(dP)

    canon_list = sorted(keys_set)
    ck_to_base = {ck: i for i, ck in enumerate(canon_list)}
    n_vars = 2 * len(canon_list)

    # Exact orthogonal Time-Reversal pre-reduction v = P_TR @ w
    var_to_tr: List[Optional[Tuple[int, float]]] = [None] * n_vars
    tr_rows, tr_cols, tr_vals = [], [], []
    n_tr = 0
    inv_rt2 = 1.0 / math.sqrt(2.0)
    for idx, ck in enumerate(canon_list):
        bi = 2 * idx
        n_p = sum(1 for w in ck for tok in w if tok >= 4)
        sgn_tr = -1.0 if (n_p % 2 == 1) else 1.0
        rev_st = tuple(sorted(eng._canon_trace(w[::-1]) for w in ck))
        ck_rev = canon_fn(rev_st)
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
            ck = canon_fn(k)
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
        rdd, idd = poly_vecs_sparse(eng.dag({ck: 1.0 + 0j}))
        er = {c: -v for c, v in rdd.items()}
        er[bi] = er.get(bi, 0.0) + 1.0
        er = {c: v for c, v in er.items() if abs(v) > 1e-12}
        ei = {c: -v for c, v in idd.items()}
        ei[bi + 1] = ei.get(bi + 1, 0.0) - 1.0
        ei = {c: v for c, v in ei.items() if abs(v) > 1e-12}
        add_sparse_eq(er, 0.0)
        add_sparse_eq(ei, 0.0)

        n_p = sum(1 for w in ck for tok in w if tok >= 4)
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

    for Peq in sd_polys + eq_polys + rot_polys:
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
    assert res_eq < 1e-9, f"4-mat N={N} mode={mode} sym={symmetry} eq_res={res_eq}"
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

    obs_names = ("H", "R0_2", "Rs_2", "R4_2", "P0_2", "Ps_2", "P4_2", "S0_0", "S0_s", "S0_4", "Y0s", "Yss", "Y4", "M3", "M_XXP")
    obs_c = {nm: poly_vecs(ops[nm])[0] for nm in obs_names}

    stack = [obs_c[nm][None, :] @ N_null for nm in obs_names]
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

    obs_vecs = {nm: obs_proj(obs_c[nm]) for nm in obs_names}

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
        min_pos_eig_rel = float("inf")
        for (Fp, n2p), _ in Fpos:
            M = np.asarray(Fp @ v_cand).reshape(n2p, n2p)
            M = 0.5 * (M + M.T)
            evs = la.eigvalsh(M)
            e_min = float(np.min(evs))
            e_max = max(1.0, float(np.max(np.abs(evs))))
            min_pos_eig = min(min_pos_eig, e_min)
            min_pos_eig_rel = min(min_pos_eig_rel, e_min / e_max)
        beta = 1.0 / float(T_val)
        max_rel = -float("inf")
        for FA, FB, FC, n2, _ in Fkms:
            Am = np.asarray(FA @ v_cand).reshape(n2, n2); Am = 0.5 * (Am + Am.T)
            Bm = np.asarray(FB @ v_cand).reshape(n2, n2); Bm = 0.5 * (Bm + Bm.T)
            Cm = np.asarray(FC @ v_cand).reshape(n2, n2); Cm = 0.5 * (Cm + Cm.T)
            evA, UA = la.eigh(Am)
            evB, UB = la.eigh(Bm)
            Ah = (UA * np.sqrt(np.maximum(evA, 1e-14))[None, :]) @ UA.T
            Bi = (UB * (1.0 / np.maximum(evB, 1e-14))[None, :]) @ UB.T
            M = Ah @ Bi @ Ah; M = 0.5 * (M + M.T)
            evM, UM = la.eigh(M)
            Dop = Ah @ ((UM * np.log(np.maximum(evM, 1e-14))[None, :]) @ UM.T) @ Ah
            Dop = 0.5 * (Dop + Dop.T)
            max_rel = max(max_rel, float(np.max(la.eigvalsh(Dop - beta * Cm))))
        return {
            "E_from_v": float(obs_c["H"] @ v_cand),
            "R0_2_from_v": float(obs_c["R0_2"] @ v_cand),
            "Rs_2_from_v": float(obs_c["Rs_2"] @ v_cand),
            "Y4_from_v": float(obs_c["Y4"] @ v_cand),
            "max_eq_err": eq_err,
            "min_pos_eig": min_pos_eig,
            "min_pos_eig_rel": min_pos_eig_rel,
            "max_D_op_minus_betaC": max_rel,
        }

    def solve_T(
        T_val: float,
        targets: Sequence[str] = ("H", "R0_2", "Rs_2", "Y4"),
        m_q: int = 8,
        max_clarabel_iter: int = 800,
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

        # Exact Heisenberg uncertainty blocks (4-matrix total AND temporal/spatial split!)
        def expr(nm: str):
            return obs_vecs[nm][0] + obs_vecs[nm][1] @ z

        if symmetry == "so4":
            ccr4 = 2.0 * float(N * N - 1)
            A_h = cp.bmat([[expr("R4_2") / sb, expr("S0_4") / sb], [expr("S0_4") / sb, expr("P4_2") / sb]])
            B_h = np.array([[0.0, ccr4 / sb], [-ccr4 / sb, 0.0]])
            cons.append(cp.bmat([[A_h, -B_h], [B_h, A_h]]) >> 0)
        else:
            ccr0 = 0.5 * float(N * N - 1)
            ccrs = 1.5 * float(N * N - 1)
            A_0 = cp.bmat([[expr("R0_2") / sb, expr("S0_0") / sb], [expr("S0_0") / sb, expr("P0_2") / sb]])
            B_0 = np.array([[0.0, ccr0 / sb], [-ccr0 / sb, 0.0]])
            cons.append(cp.bmat([[A_0, -B_0], [B_0, A_0]]) >> 0)

            d1 = 1.0 / math.sqrt(sb)
            d2 = 1.0 / sb
            A_s_hm = cp.bmat([
                [d1 * d1 * expr("Rs_2"), d1 * d1 * expr("S0_s"), d1 * d2 * expr("M3")],
                [d1 * d1 * expr("S0_s"), d1 * d1 * expr("Ps_2"), d1 * d2 * expr("M_XXP")],
                [d1 * d2 * expr("M3"), d1 * d2 * expr("M_XXP"), 0.5 * d2 * d2 * expr("Yss")],
            ])
            B_s_hm = np.array([[0.0, d1 * d1 * ccrs, 0.0], [-d1 * d1 * ccrs, 0.0, 0.0], [0.0, 0.0, 0.0]])
            cons.append(cp.bmat([[A_s_hm, -B_s_hm], [B_s_hm, A_s_hm]]) >> 0)

            if use_kappa_lmi and include_myers:
                u_aux = cp.Variable(nonneg=True)
                s_y = sb ** 2
                s_m = sb ** 1.5
                s_u = math.sqrt(kappa_N * s_y)
                cons.append(cp.bmat([[u_aux / s_u, expr("M3") / s_m], [expr("M3") / s_m, (s_u / (s_m ** 2)) * expr("Yss")]]) >> 0)
                cons.append(cp.bmat([[kappa_N / s_u, u_aux / s_u], [u_aux / s_u, expr("Yss") / s_u]]) >> 0)
            if enforce_gibbs_sign and alpha != 0.0:
                cons.append(expr("M3") <= 0.0 if alpha > 0.0 else expr("M3") >= 0.0)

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
        "mu0": mu0,
        "mus": mus,
        "g": g,
        "alpha": alpha,
        "mode": mode,
        "symmetry": symmetry,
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
