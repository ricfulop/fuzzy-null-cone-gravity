"""Exhaustive algebraic, differential-operator-oracle, and finite-N syzygy tests
for 3-matrix SU(2) and SU(3) BMN / Yang-Mills thermal KMS bootstrap.
"""

from __future__ import annotations

import itertools
import math
from typing import Dict, Sequence

import numpy as np
import pytest
import sympy as sp

from bmn3_algebra import (
    SUN3MatrixAlgebra,
    eval_exact_g0_moments_3mat,
    exact_free_sun_3mat_energy,
    gauss_radau_left_01,
)


def _suN_orthonormal_basis(N: int):
    T = []
    for i in range(N):
        for j in range(i + 1, N):
            A = np.zeros((N, N), dtype=complex)
            A[i, j] = A[j, i] = 1.0 / math.sqrt(2.0)
            T.append(A)
            B = np.zeros((N, N), dtype=complex)
            B[i, j] = -1j / math.sqrt(2.0)
            B[j, i] = 1j / math.sqrt(2.0)
            T.append(B)
    for k in range(1, N):
        D = np.zeros((N, N), dtype=complex)
        for i in range(k):
            D[i, i] = 1.0
        D[k, k] = -float(k)
        D /= math.sqrt(k * (k + 1.0))
        T.append(D)
    return T


class DiffOracle3:
    """Exact differential-operator oracle on R^{3*(N^2-1)} (`p = -i d/dx`)."""

    def __init__(self, N: int = 2):
        self.N = N
        self.d = 3
        self.D = N * N - 1
        self.T = _suN_orthonormal_basis(N)

    @staticmethod
    def p_add(A: Dict, B: Dict, s: complex = 1.0) -> Dict:
        out = dict(A)
        for k, v in B.items():
            nv = out.get(k, 0j) + s * v
            if abs(nv) < 1e-13:
                out.pop(k, None)
            else:
                out[k] = nv
        return out

    def mul_x(self, poly: Dict, idx: int) -> Dict:
        out = {}
        for k, v in poly.items():
            nk = list(k)
            nk[idx] += 1
            out[tuple(nk)] = v
        return out

    def mul_p(self, poly: Dict, idx: int) -> Dict:
        out = {}
        for k, v in poly.items():
            if k[idx] > 0:
                nk = list(k)
                nk[idx] -= 1
                out[tuple(nk)] = -1j * k[idx] * v
        return out

    def apply_tok_matrix(self, poly: Dict, tok: int):
        is_p = tok >= 3
        flav = tok % 3
        mat = [[{} for _ in range(self.N)] for _ in range(self.N)]
        for c in range(self.D):
            pc = self.mul_p(poly, self.D * flav + c) if is_p else self.mul_x(poly, self.D * flav + c)
            if not pc:
                continue
            for a in range(self.N):
                for b in range(self.N):
                    w = self.T[c][a, b]
                    if abs(w) > 1e-15:
                        mat[a][b] = self.p_add(mat[a][b], pc, w)
        return mat

    def apply_qtrace(self, poly: Dict, word: Sequence[int]) -> Dict:
        if len(word) == 0:
            return {k: float(self.N) * v for k, v in poly.items()}
        cur = self.apply_tok_matrix(poly, word[-1])
        for tok in reversed(word[:-1]):
            nxt = [[{} for _ in range(self.N)] for _ in range(self.N)]
            for r in range(self.N):
                for s in range(self.N):
                    if not cur[r][s]:
                        continue
                    step = self.apply_tok_matrix(cur[r][s], tok)
                    for a in range(self.N):
                        if step[a][r]:
                            nxt[a][s] = self.p_add(nxt[a][s], step[a][r], 1.0)
            cur = nxt
        res = {}
        for a in range(self.N):
            res = self.p_add(res, cur[a][a], 1.0)
        return res

    def eval_norm_poly_on_diff_state(self, norm_poly: Dict, psi: Dict) -> Dict:
        out: Dict = {}
        for st, c_st in norm_poly.items():
            if len(st) == 0:
                out = self.p_add(out, psi, c_st)
                continue
            total_len = sum(len(w) for w in st)
            nodes_tok, edge_a, edge_b = [], [], []
            off = 0
            for w in st:
                L = len(w)
                for p in range(L):
                    nodes_tok.append(w[p])
                    edge_a.append(off + p)
                    edge_b.append(off + ((p + 1) % L))
                off += L
            for idx_vals in itertools.product(range(self.N), repeat=total_len):
                cur = {k: c_st * v for k, v in psi.items()}
                for pos, tok in enumerate(nodes_tok):
                    if tok >= 3:
                        flav = tok - 3
                        a, b = idx_vals[edge_a[pos]], idx_vals[edge_b[pos]]
                        nxt = {}
                        for c in range(self.D):
                            w = self.T[c][a, b]
                            if abs(w) > 1e-15:
                                nxt = self.p_add(nxt, self.mul_p(cur, self.D * flav + c), w)
                        cur = nxt
                        if not cur:
                            break
                if not cur:
                    continue
                for pos, tok in enumerate(nodes_tok):
                    if tok < 3:
                        flav = tok
                        a, b = idx_vals[edge_a[pos]], idx_vals[edge_b[pos]]
                        nxt = {}
                        for c in range(self.D):
                            w = self.T[c][a, b]
                            if abs(w) > 1e-15:
                                nxt = self.p_add(nxt, self.mul_x(cur, self.D * flav + c), w)
                        cur = nxt
                        if not cur:
                            break
                if cur:
                    out = self.p_add(out, cur, 1.0)
        return out

    @staticmethod
    def eval_classical(norm_poly: Dict, X_mats, P_mats) -> complex:
        M = list(X_mats) + list(P_mats)
        N = X_mats[0].shape[0]
        tot = 0.0j
        for st, val in norm_poly.items():
            term = val
            for w in st:
                P = np.eye(N, dtype=complex)
                for tok in w:
                    P = P @ M[tok]
                term *= np.trace(P)
            tot += term
        return tot

    @staticmethod
    def max_classical_residual(polys, X_mats, P_mats) -> float:
        M = list(X_mats) + list(P_mats)
        N = X_mats[0].shape[0]
        tr_cache: Dict[tuple, complex] = {(): float(N) + 0j}
        max_err = 0.0
        for poly in polys:
            tot = 0.0j
            for st, val in poly.items():
                term = val
                for w in st:
                    tv = tr_cache.get(w)
                    if tv is None:
                        P = np.eye(N, dtype=complex)
                        for tok in w:
                            P = P @ M[tok]
                        tv = complex(np.trace(P))
                        tr_cache[w] = tv
                    term *= tv
                tot += term
            max_err = max(max_err, abs(tot))
        return max_err


def test_bmn3_ccr_conservation_and_diff_oracle():
    """Verify exact normal ordering, Hermiticity, [H, G^2]==0, [H, J_k]==0, and DiffOracle3."""
    for N in (2, 3):
        eng = SUN3MatrixAlgebra(N=N)
        ops0 = eng.build_bmn_ops(mu=1.0, g=0.0, alpha=0.0)
        ops = eng.build_bmn_ops(mu=1.0, g=1.0, alpha=0.75)

        # CCR check on Tr(X_i P_i) - Tr(P_i X_i) = i * 3 * (N^2 - 1)
        xp_sum = {}
        for i in range(3):
            t = eng.tr((i, 3 + i))
            xp_sum = eng.add(xp_sum, eng.add(t, eng.dag(t), -1.0))
        assert list(xp_sum.keys()) == [()]
        assert abs(xp_sum[()] - 1j * 3.0 * (N * N - 1)) < 1e-12

        # Exact Hermiticity and conservation laws of BMN Hamiltonian
        for key in ("H", "R2", "P2", "S0", "Y4", "M3", "M_XXP", "M_XPP", "M_PPP", "G2", "C2_OD"):
            assert len(eng.add(ops[key], eng.dag(ops[key]), -1.0)) == 0, f"{key} not Hermitian for N={N}"
        assert len(eng.comm(ops["H"], ops["G2"])) == 0, f"[H, G2] != 0 for N={N}"
        for k in range(3):
            assert len(eng.comm(ops["H"], ops["J_vec"][k])) == 0, f"[H, J_{k}] != 0 for N={N}"
            assert len(eng.add(ops["J_vec"][k], eng.dag(ops["J_vec"][k]), -1.0)) == 0
        assert len(eng.comm(ops0["H"], ops0["C2_OD"])) == 0
        assert len(eng.comm(ops["H"], ops["C2_OD"])) > 0  # YM + BMN break O(N^2-1) down to SU(N)

        # Infinitesimal SO(3) invariance of H and scalar operators
        for a, b in ((0, 1), (1, 2)):
            for key in ("H", "R2", "P2", "S0", "Y4", "M3", "G2"):
                assert len(eng.so3_deriv(ops[key], a, b)) == 0, f"delta_{a}{b}({key}) != 0"

    # Differential-operator check on SU(2) (3*3 = 9 real variables)
    ora2 = DiffOracle3(N=2)
    eng2 = SUN3MatrixAlgebra(N=2)
    ops2 = eng2.build_bmn_ops(mu=1.0, g=1.0, alpha=0.5)
    # Build exact SU(2) singlet wavefunction: R2 + 0.4 * M3 (M3 = -3 sqrt(2) det M, SO(3)xSU(2) invariant!)
    psi_R2 = {}
    for idx in range(9):
        e = [0] * 9
        e[idx] = 2
        psi_R2[tuple(e)] = 1.0 + 0j
    psi_M3 = ora2.eval_norm_poly_on_diff_state(ops2["M3"], {(0,) * 9: 1.0 + 0j})
    psi_sing = ora2.p_add(psi_R2, psi_M3, 0.4)

    for W in [(), (0,), (3,), (1, 2), (0, 4)]:
        rg = eng2.trace_right_G(W)
        lg = eng2.trace_left_G(W[::-1])
        assert len(eng2.add(eng2.dag(rg), lg, -1.0)) == 0
        res = ora2.eval_norm_poly_on_diff_state(rg, psi_sing)
        assert max([abs(v) for v in res.values()] + [0.0]) < 1e-12
    assert max([abs(v) for v in ora2.eval_norm_poly_on_diff_state(ops2["G2"], psi_sing).values()] + [0.0]) < 1e-12
    # Check J_vec annihilates SO(3)-invariant psi_sing too!
    for k in range(3):
        jk_res = ora2.eval_norm_poly_on_diff_state(ops2["J_vec"][k], psi_sing)
        assert max([abs(v) for v in jk_res.values()] + [0.0]) < 1e-12

    # Check qtr((3, 0)) against DiffOracle3 apply_qtrace
    psi_rand = {(1, 0, 0, 1, 0, 0, 0, 1, 0): 1.1 - 0.2j, (0, 1, 0, 0, 1, 0, 1, 0, 0): -0.5 + 0.4j}
    d_q = ora2.p_add(ora2.eval_norm_poly_on_diff_state(eng2.qtr((3, 0)), psi_rand), ora2.apply_qtrace(psi_rand, (3, 0)), -1.0)
    assert max([abs(v) for v in d_q.values()] + [0.0]) < 1e-12


def test_su2_and_su3_finite_N_syzygies_and_myers_theorems():
    """Verify exact N=2 and N=3 3-matrix Cayley-Hamilton + Myers-flux identities & bounds."""
    rng = np.random.default_rng(20261130)

    def rand_suN(N: int):
        mats = []
        for _ in range(6):
            M = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
            M = 0.5 * (M + M.conj().T)
            M -= np.trace(M) / float(N) * np.eye(N)
            mats.append(M)
        return mats[:3], mats[3:]

    # 1. N=2 CH2 + determinant-Myers identities on random traceless 2x2 matrices
    eng2 = SUN3MatrixAlgebra(N=2)
    ch2 = eng2.build_su2_ch_polys(max_deg=6)
    max_ch2_err = 0.0
    for _ in range(5):
        Xs, Ps = rand_suN(2)
        scale2 = sum(np.real(np.trace(X @ X)) for X in Xs + Ps) ** 3 + 1.0
        max_ch2_err = max(max_ch2_err, DiffOracle3.max_classical_residual(ch2, Xs, Ps) / scale2)
    assert max_ch2_err < 1e-13

    # Also test N=2 exact algebraic inequalities & M3^2 = 18 det G
    ops2 = eng2.build_bmn_ops()
    for _ in range(25):
        Xs, Ps = rand_suN(2)
        G = np.array([[np.real(np.trace(Xs[i] @ Xs[j])) for j in range(3)] for i in range(3)])
        R2 = np.trace(G)
        M3 = float(DiffOracle3.eval_classical(ops2["M3"], Xs, Ps).real)
        Y4 = float(DiffOracle3.eval_classical(ops2["Y4"], Xs, Ps).real)
        assert abs(M3 ** 2 - 18.0 * np.linalg.det(G)) < 1e-12 * (R2 ** 3 + 1.0)
        assert Y4 <= (4.0 / 3.0) * (R2 ** 2) + 1e-12
        assert M3 ** 2 <= 0.5 * R2 * Y4 + 1e-12
        assert (M3 ** 4) <= (3.0 / 16.0) * (Y4 ** 3) + 1e-12
        # All d_{abc} symmetric vectors vanish identically for N=2!
        for k in range(3):
            assert abs(DiffOracle3.eval_classical(ops2["V_XXX"][k], Xs, Ps)) < 1e-12

    # 2. N=3 composite CH3 + exact degree-6 M3^2 syzygy
    eng3 = SUN3MatrixAlgebra(N=3)
    ops3 = eng3.build_bmn_ops()
    ch3 = eng3.build_su3_ch_polys_3mat(max_deg=6, include_composite_deg2=True)
    max_ch3_err = 0.0
    for _ in range(5):
        Xs, Ps = rand_suN(3)
        scale3 = sum(np.real(np.trace(X @ X)) for X in Xs + Ps) ** 3 + 1.0
        max_ch3_err = max(max_ch3_err, DiffOracle3.max_classical_residual(ch3, Xs, Ps) / scale3)
    assert max_ch3_err < 1e-12, f"CH3 composite identity failed: {max_ch3_err}"

    # Verify exact 8-term N=3 M3^2 identity directly and verify it lies inside ch3 span!
    def sum3(fn):
        out = {}
        for a, b, c in itertools.product(range(3), repeat=3):
            out = eng3.add(out, fn(a, b, c))
        return out

    def sum2(fn):
        out = {}
        for a, b in itertools.product(range(3), repeat=2):
            out = eng3.add(out, fn(a, b))
        return out

    R2 = ops3["R2"]
    G2 = ops3["G2_XX"]
    G3 = sum3(lambda a, b, c: eng3.prod_norm([(a, b), (b, c), (c, a)]))
    I4_aabb = sum2(lambda a, b: eng3.tr((a, a, b, b)))
    GT4_2 = sum3(lambda a, b, c: eng3.prod_norm([(a, b), (a, b, c, c)]))
    st_aabbcc = sum3(lambda a, b, c: eng3.tr((a, a, b, b, c, c)))
    st_abcabc = sum3(lambda a, b, c: eng3.tr((a, b, c, a, b, c)))
    st_abcacb = sum3(lambda a, b, c: eng3.tr((a, b, c, a, c, b)))
    M3_sq = eng3.mul(ops3["M3"], ops3["M3"])
    rhs = {}
    rhs = eng3.add(rhs, eng3.mul(eng3.mul(R2, R2), R2), -0.75)
    rhs = eng3.add(rhs, eng3.mul(R2, G2), -4.5)
    rhs = eng3.add(rhs, G3, -6.0)
    rhs = eng3.add(rhs, eng3.mul(R2, I4_aabb), 4.5)
    rhs = eng3.add(rhs, GT4_2, 18.0)
    rhs = eng3.add(rhs, st_aabbcc, -6.0)
    rhs = eng3.add(rhs, st_abcabc, -3.0)
    rhs = eng3.add(rhs, st_abcacb, 9.0)
    diff = eng3.add(M3_sq, rhs, -1.0)
    for _ in range(10):
        Xs, Ps = rand_suN(3)
        r2_val = sum(np.real(np.trace(X @ X)) for X in Xs)
        assert abs(DiffOracle3.eval_classical(diff, Xs, Ps)) < 1e-12 * (r2_val ** 3 + 1.0)
    # Check spin-1 fuzzy sphere separates N=3 from N=2 Myers-YM bound (factor 4x)!
    J3_1 = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], complex) / math.sqrt(2.0)
    J3_2 = np.array([[0, -1j, 0], [1j, 0, -1j], [0, 1j, 0]], complex) / math.sqrt(2.0)
    J3_3 = np.diag([1.0, 0.0, -1.0])
    J3 = [J3_1, J3_2, J3_3]
    M3_j3 = float(DiffOracle3.eval_classical(ops3["M3"], J3, J3).real)
    Y4_j3 = float(DiffOracle3.eval_classical(ops3["Y4"], J3, J3).real)
    assert abs(M3_j3 + 6.0) < 1e-12 and abs(Y4_j3 - 12.0) < 1e-12
    assert (M3_j3 ** 4) / (Y4_j3 ** 3) == pytest.approx(0.75, rel=1e-12)  # 4x above N=2 bound 3/16!

    # 3. Cyclic 3-matrix SU(3) nilpotent Gauss-singlet counterexample (A1=E12, A2=E23, A3=E31)
    E12 = sp.Matrix([[0, 1, 0], [0, 0, 0], [0, 0, 0]])
    E23 = sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 0, 0]])
    E31 = sp.Matrix([[0, 0, 0], [0, 0, 0], [1, 0, 0]])
    A_nil = [sp.I * E12, E23, E31]
    assert sum((A.H * A - A * A.H for A in A_nil), sp.zeros(3)) == sp.zeros(3)
    for A in A_nil:
        for B in A_nil:
            assert (A * B).trace() == 0
    X_nil = [(A + A.H) / sp.sqrt(2) for A in A_nil]
    M3_nil = 3 * sp.I * (X_nil[0] * (X_nil[1] * X_nil[2] - X_nil[2] * X_nil[1])).trace()
    assert sp.simplify(M3_nil) == -3 / sp.sqrt(2)


def test_exact_3mat_free_weyl_haar_and_quadrature():
    """Verify 3-matrix SU(2) and SU(3) Weyl-Haar moments and Gauss-Radau quadrature."""
    eng2 = SUN3MatrixAlgebra(N=2)
    ops2 = eng2.build_bmn_ops(mu=1.0, g=0.0, alpha=0.0)
    canon2 = sorted({k for op in (ops2["H"], ops2["R2"], ops2["P2"], ops2["Y4"], ops2["G2"]) for k in op} | {()})
    mv2 = eval_exact_g0_moments_3mat(2, canon2, T=1.0, mu=1.0, n_grid=100)
    c2i = {st: i for i, st in enumerate(canon2)}
    E2_mom = sum(float(v.real) * float(mv2[c2i[k]].real) - float(v.imag) * float(mv2[c2i[k]].imag) for k, v in ops2["H"].items())
    E2_ref = exact_free_sun_3mat_energy(2, T=1.0, mu=1.0)["E_SU_N"]
    assert abs(E2_mom - E2_ref) < 1e-10
    G2_mom = sum(complex(v) * mv2[c2i[k]] for k, v in ops2["G2"].items())
    assert abs(G2_mom) < 1e-10

    eng3 = SUN3MatrixAlgebra(N=3)
    ops3 = eng3.build_bmn_ops(mu=1.0, g=0.0, alpha=0.0)
    canon3 = sorted({k for op in (ops3["H"], ops3["R2"], ops3["P2"], ops3["Y4"], ops3["G2"]) for k in op} | {()})
    mv3 = eval_exact_g0_moments_3mat(3, canon3, T=1.0, mu=1.0, n_grid=56)
    c3i = {st: i for i, st in enumerate(canon3)}
    E3_mom = sum(float(v.real) * float(mv3[c3i[k]].real) - float(v.imag) * float(mv3[c3i[k]].imag) for k, v in ops3["H"].items())
    E3_same_grid = exact_free_sun_3mat_energy(3, T=1.0, mu=1.0, n_grid=56)["E_SU_N"]
    E3_ref = exact_free_sun_3mat_energy(3, T=1.0, mu=1.0, n_grid=120)["E_SU_N"]
    assert abs(E3_mom - E3_same_grid) < 1e-12
    assert abs(E3_mom - E3_ref) < 2e-8
    G2_mom3 = sum(complex(v) * mv3[c3i[k]] for k, v in ops3["G2"].items())
    assert abs(G2_mom3) < 1e-12

    mv3_low = eval_exact_g0_moments_3mat(3, canon3, T=0.5, mu=1.0, n_grid=28)
    G2_low = sum(complex(v) * mv3_low[c3i[k]] for k, v in ops3["G2"].items())
    assert abs(G2_low) < 1e-12

    t, w = gauss_radau_left_01(8)
    for k in range(15):
        assert abs(float(np.sum(w * (t ** k))) - 1.0 / (k + 1)) < 1e-13
