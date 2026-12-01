"""Exact Wick normal-ordered SU(N) 4-matrix CCR algebra (Mini-IKKT / 4D Yang-Mills QM),
SO(4) and SO(3) x Z_2 multiplet builders, exact Noether Gauss-law ideal, finite-N
Cayley-Hamilton syzygies (N=2, N=3), and exact 4-matrix free (g=0) Weyl-Haar moments
for both isotropic (mu_0 = mu_s) and anisotropic (mu_0 != mu_s) masses.

Hamiltonian convention (4-matrix Mini-IKKT / 4D YM QM):
    H = (1/2) sum_{mu=0}^3 Tr(P_mu^2)
      + (mu_0^2 / 2) Tr(X_0^2) + (mu_s^2 / 2) sum_{i=1}^3 Tr(X_i^2)
      - (g^2 / 4) sum_{mu,nu=0}^3 Tr([X_mu, X_nu]^2)
      + i * alpha * sum_{i,j,k=1}^3 eps_{ijk} Tr(X_i X_j X_k)

Tokens: `0, 1, 2, 3` denote X_0, X_1, X_2, X_3 and `4, 5, 6, 7` denote P_0, P_1, P_2, P_3.
"""

from __future__ import annotations

import functools
import itertools
import math
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import scipy.special as sp_spec


@functools.lru_cache(maxsize=131072)
def _canon_trace_cached(w: Tuple[int, ...]) -> Optional[Tuple[int, ...]]:
    L = len(w)
    if L == 0:
        return ()
    if L == 1:
        return None
    return min(w[i:] + w[:i] for i in range(L))


class SUN4MatrixAlgebra:
    """Exact Wick normal-ordered CCR algebra for d=4 traceless N x N Hermitian matrices."""

    def __init__(self, N: int = 3):
        self.N = int(N)
        self.d = 4
        self.D = self.N * self.N - 1
        self.invN = 1.0 / float(self.N)
        self._mul_cache: Dict[Tuple, Dict] = {}
        self._dag_cache: Dict[Tuple, Dict] = {}
        self._qtr_cache: Dict[Tuple, Dict] = {}

    @staticmethod
    def _canon_trace(w: Tuple[int, ...]) -> Optional[Tuple[int, ...]]:
        return _canon_trace_cached(w)

    @staticmethod
    def add(A: Dict, B: Dict, s: complex = 1.0, tol: float = 1e-13) -> Dict:
        out = dict(A)
        for k, v in B.items():
            nv = out.get(k, 0.0j) + s * v
            if abs(nv) < tol:
                out.pop(k, None)
            else:
                out[k] = nv
        return out

    @staticmethod
    def scale(A: Dict, s: complex, tol: float = 1e-13) -> Dict:
        if abs(s) < 1e-15:
            return {}
        return {k: s * v for k, v in A.items() if abs(s * v) >= tol}

    def tr(self, w: Sequence[int]) -> Dict:
        if len(w) == 0:
            return {(): complex(self.N)}
        if len(w) == 1:
            return {}
        return {(self._canon_trace(tuple(w)),): 1.0 + 0.0j}

    def prod_norm(self, traces: Sequence[Sequence[int]], coeff: complex = 1.0) -> Dict:
        c = complex(coeff)
        kept = []
        for w in traces:
            if len(w) == 0:
                c *= float(self.N)
            elif len(w) == 1:
                return {}
            else:
                kept.append(self._canon_trace(tuple(w)))
        kept.sort()
        if abs(c) < 1e-15:
            return {}
        return {tuple(kept): c}

    def _contract_traces_by_rank(
        self,
        traces: Sequence[Tuple[int, ...]],
        ranks: Sequence[Sequence[int]],
    ) -> Dict:
        tokens: List[int] = []
        op_rank: List[int] = []
        nxt: List[int] = []
        p_nodes: List[int] = []
        x_nodes: List[int] = []
        idx = 0
        for w, rvec in zip(traces, ranks):
            L = len(w)
            assert len(rvec) == L
            if L == 0:
                continue
            for pos, (tok, rk) in enumerate(zip(w, rvec)):
                tokens.append(tok)
                op_rank.append(rk)
                nxt.append(idx + ((pos + 1) % L))
                if tok >= self.d:
                    p_nodes.append(idx + pos)
                else:
                    x_nodes.append(idx + pos)
            idx += L

        n_nodes = idx
        empty_loops = sum(1 for w in traces if len(w) == 0)
        init_coeff = complex(float(self.N) ** empty_loops)
        if n_nodes == 0:
            return {(): init_coeff} if abs(init_coeff) >= 1e-15 else {}

        partner0 = [0] * (2 * n_nodes)
        for u in range(n_nodes):
            v = nxt[u]
            partner0[2 * u + 1] = 2 * v
            partner0[2 * v] = 2 * u + 1

        out: Dict = {}
        active0 = [True] * n_nodes
        p_nodes.sort(key=lambda u: (op_rank[u], u))

        def glue_pair(p_arr: List[int], port1: int, port2: int) -> float:
            q1 = p_arr[port1]
            if q1 == port2:
                return float(self.N)
            q2 = p_arr[port2]
            p_arr[q1] = q2
            p_arr[q2] = q1
            return 1.0

        def extract_state(p_arr: List[int], active: List[bool], coeff: complex) -> None:
            visited = [False] * n_nodes
            trs = []
            for u in range(n_nodes):
                if not active[u] or visited[u]:
                    continue
                w = []
                cur = u
                while not visited[cur]:
                    visited[cur] = True
                    w.append(tokens[cur])
                    cur = p_arr[2 * cur + 1] // 2
                if len(w) == 1:
                    return
                trs.append(self._canon_trace(tuple(w)))
            trs.sort()
            st = tuple(trs)
            nv = out.get(st, 0.0j) + coeff
            if abs(nv) < 1e-13:
                out.pop(st, None)
            else:
                out[st] = nv

        def recurse(p_idx: int, p_arr: List[int], active: List[bool], coeff: complex) -> None:
            if p_idx == len(p_nodes):
                extract_state(p_arr, active, coeff)
                return
            u = p_nodes[p_idx]
            recurse(p_idx + 1, p_arr, active, coeff)
            flav = tokens[u] - self.d
            ru = op_rank[u]
            for v in x_nodes:
                if op_rank[v] <= ru or not active[v] or tokens[v] != flav:
                    continue
                active[u] = False
                active[v] = False
                p1 = p_arr.copy()
                f1 = glue_pair(p1, 2 * u, 2 * v + 1) * glue_pair(p1, 2 * u + 1, 2 * v)
                recurse(p_idx + 1, p1, active, coeff * (-1j) * f1)
                p2 = p_arr.copy()
                f2 = glue_pair(p2, 2 * u, 2 * u + 1) * glue_pair(p2, 2 * v, 2 * v + 1)
                recurse(p_idx + 1, p2, active, coeff * (1j * self.invN) * f2)
                active[u] = True
                active[v] = True

        recurse(0, partner0, active0, init_coeff)
        return out

    def _wick_merge(self, left_traces: Tuple, right_traces: Tuple) -> Dict:
        key = (left_traces, right_traces)
        if key in self._mul_cache:
            return self._mul_cache[key]
        traces = list(left_traces) + list(right_traces)
        ranks = [
            [1 if tok >= self.d else 0 for tok in w] for w in left_traces
        ] + [
            [3 if tok >= self.d else 2 for tok in w] for w in right_traces
        ]
        res = self._contract_traces_by_rank(traces, ranks)
        self._mul_cache[key] = res
        return res

    def mul(self, A: Dict, B: Dict) -> Dict:
        out: Dict = {}
        for k1, v1 in A.items():
            for k2, v2 in B.items():
                c = v1 * v2
                for kp, vp in self._wick_merge(k1, k2).items():
                    nv = out.get(kp, 0.0j) + c * vp
                    if abs(nv) < 1e-13:
                        out.pop(kp, None)
                    else:
                        out[kp] = nv
        return out

    def comm(self, A: Dict, B: Dict) -> Dict:
        return self.add(self.mul(A, B), self.mul(B, A), -1.0)

    def dag(self, A: Dict) -> Dict:
        out: Dict = {}
        for st, v in A.items():
            vc = np.conjugate(v)
            if st not in self._dag_cache:
                rev_traces = [w[::-1] for w in st]
                ranks = [[0 if tok >= self.d else 1 for tok in w] for w in rev_traces]
                self._dag_cache[st] = self._contract_traces_by_rank(rev_traces, ranks)
            for kp, vp in self._dag_cache[st].items():
                nv = out.get(kp, 0.0j) + vc * vp
                if abs(nv) < 1e-13:
                    out.pop(kp, None)
                else:
                    out[kp] = nv
        return out

    def qtr(self, word: Sequence[int]) -> Dict:
        w = tuple(int(t) for t in word)
        if w in self._qtr_cache:
            return self._qtr_cache[w]
        if len(w) == 0:
            res = {(): complex(self.N)}
        elif len(w) == 1:
            res = {}
        else:
            res = self._contract_traces_by_rank([w], [list(range(len(w)))])
        self._qtr_cache[w] = res
        return res

    def sym_q(self, word: Sequence[int]) -> Dict:
        p = self.qtr(word)
        return self.scale(self.add(p, self.dag(p)), 0.5)

    def trace_right_G(self, W: Sequence[int]) -> Dict:
        w = tuple(int(t) for t in W)
        Lw = len(w)
        out: Dict = {}
        for flav in range(self.d):
            tr1 = w + (flav, self.d + flav)
            rk1 = list(range(Lw)) + [Lw, Lw + 1]
            p1 = self._contract_traces_by_rank([tr1], [rk1])
            tr2 = w + (self.d + flav, flav)
            rk2 = list(range(Lw)) + [Lw + 1, Lw]
            p2 = self._contract_traces_by_rank([tr2], [rk2])
            out = self.add(out, self.add(p1, p2, -1.0), -1j)
        return out

    def trace_left_G(self, W: Sequence[int]) -> Dict:
        w = tuple(int(t) for t in W)
        Lw = len(w)
        out: Dict = {}
        for flav in range(self.d):
            tr1 = (flav, self.d + flav) + w
            rk1 = [0, 1] + list(range(2, Lw + 2))
            p1 = self._contract_traces_by_rank([tr1], [rk1])
            tr2 = (self.d + flav, flav) + w
            rk2 = [1, 0] + list(range(2, Lw + 2))
            p2 = self._contract_traces_by_rank([tr2], [rk2])
            out = self.add(out, self.add(p1, p2, -1.0), -1j)
        return out

    def build_G2(self) -> Dict:
        out: Dict = {}
        signs = ((1, 1, +1.0), (1, -1, -1.0), (-1, 1, -1.0), (-1, -1, +1.0))
        for I in range(self.d):
            for J in range(self.d):
                for s1, s2, wt in signs:
                    t1, r1 = ((I, self.d + I), [0, 1]) if s1 == 1 else ((self.d + I, I), [1, 0])
                    t2, r2 = ((J, self.d + J), [2, 3]) if s2 == 1 else ((self.d + J, J), [3, 2])
                    out = self.add(out, self._contract_traces_by_rank([t1 + t2], [r1 + r2]), -wt)
        return out

    def build_C2_OD(self) -> Dict:
        D = self.D
        out: Dict = {}
        for I in range(self.d):
            for J in range(self.d):
                out = self.add(out, self.prod_norm([(I, J), (self.d + I, self.d + J)], 1.0))
                out = self.add(out, self.prod_norm([(I, self.d + J), (J, self.d + I)], -1.0))
            out = self.add(out, self.tr((I, self.d + I)), 1j * float(D - 1))
        return out

    def rot_deriv(self, P: Dict, a: int, b: int) -> Dict:
        """Infinitesimal SO(4) rotation derivation delta_{ab}(M_c) = delta_{ac} M_b - delta_{bc} M_a."""
        assert 0 <= a < 4 and 0 <= b < 4 and a != b
        out: Dict = {}
        for st, val in P.items():
            for ti, w in enumerate(st):
                for pos, tok in enumerate(w):
                    flav = tok % 4
                    shift = 4 if tok >= 4 else 0
                    if flav == a:
                        nw = w[:pos] + (b + shift,) + w[pos + 1:]
                        nst = tuple(sorted(st[:ti] + (self._canon_trace(nw),) + st[ti + 1:]))
                        out = self.add(out, {nst: val}, +1.0)
                    elif flav == b:
                        nw = w[:pos] + (a + shift,) + w[pos + 1:]
                        nst = tuple(sorted(st[:ti] + (self._canon_trace(nw),) + st[ti + 1:]))
                        out = self.add(out, {nst: val}, -1.0)
        return out

    def build_spatial_myers_scalar(self, tA: int, tB: int, tC: int) -> Dict:
        """Hermitian SO(3)-scalar i * eps_{ijk} Tr(M_i^{(tA)} M_j^{(tB)} M_k^{(tC)}) on spatial i,j,k in {1,2,3}."""
        oA, oB, oC = 4 * tA, 4 * tB, 4 * tC
        raw: Dict = {}
        for i, j, k in itertools.permutations((1, 2, 3)):
            sgn = 1.0 if ((i, j, k) in ((1, 2, 3), (2, 3, 1), (3, 1, 2))) else -1.0
            raw = self.add(raw, self.qtr((oA + i, oB + j, oC + k)), 1j * sgn)
        return self.scale(self.add(raw, self.dag(raw)), 0.5)

    def build_ikkt4_ops(
        self,
        mu0: float = 1.0,
        mus: float = 1.0,
        g: float = 1.0,
        alpha: float = 0.0,
    ) -> Dict:
        """Construct SO(4) and SO(3)xZ_2 covariant operators for 4-matrix Mini-IKKT / 4D YM QM."""
        R0_2 = self.tr((0, 0))
        P0_2 = self.tr((4, 4))
        xp0 = self.tr((0, 4))
        S0_0 = self.scale(self.add(xp0, self.dag(xp0)), 0.5)

        Rs_2, Ps_2, S0_s = {}, {}, {}
        for i in (1, 2, 3):
            Rs_2 = self.add(Rs_2, self.tr((i, i)))
            Ps_2 = self.add(Ps_2, self.tr((4 + i, 4 + i)))
            xpi = self.tr((i, 4 + i))
            S0_s = self.add(S0_s, self.scale(self.add(xpi, self.dag(xpi)), 0.5))

        R4_2 = self.add(R0_2, Rs_2)
        P4_2 = self.add(P0_2, Ps_2)
        S0_4 = self.add(S0_0, S0_s)

        Y0s, Yss = {}, {}
        for i in (1, 2, 3):
            # -2 Tr([X_0, X_i]^2) = 4 Tr(X_0^2 X_i^2) - 4 Tr(X_0 X_i X_0 X_i)
            Y0s = self.add(Y0s, self.tr((0, 0, i, i)), 4.0)
            Y0s = self.add(Y0s, self.tr((0, i, 0, i)), -4.0)
            for j in (1, 2, 3):
                if i == j:
                    continue
                Yss = self.add(Yss, self.tr((i, i, j, j)), 2.0)
                Yss = self.add(Yss, self.tr((i, j, i, j)), -2.0)
        Y4 = self.add(Y0s, Yss)

        M_XXX = self.build_spatial_myers_scalar(0, 0, 0)
        M_XXP = self.build_spatial_myers_scalar(0, 0, 1)
        M_XPP = self.build_spatial_myers_scalar(0, 1, 1)
        M_PPP = self.build_spatial_myers_scalar(1, 1, 1)

        H = self.scale(P4_2, 0.5)
        if mu0 != 0.0:
            H = self.add(H, R0_2, 0.5 * (mu0 ** 2))
        if mus != 0.0:
            H = self.add(H, Rs_2, 0.5 * (mus ** 2))
        if g != 0.0:
            H = self.add(H, Y4, 0.25 * (g ** 2))
        if alpha != 0.0:
            H = self.add(H, M_XXX, alpha)

        # Degree-4 SO(4) scalars:
        G2_XX4, G2_PP4, G2_XP4, K_XP4 = {}, {}, {}, {}
        for mu in range(4):
            for nu in range(4):
                G2_XX4 = self.add(G2_XX4, self.prod_norm([(mu, nu), (mu, nu)]))
                G2_PP4 = self.add(G2_PP4, self.prod_norm([(4 + mu, 4 + nu), (4 + mu, 4 + nu)]))
                s_mn = self.scale(self.add(self.tr((mu, 4 + nu)), self.dag(self.tr((mu, 4 + nu)))), 0.5)
                G2_XP4 = self.add(G2_XP4, self.mul(s_mn, s_mn))
                k_term = self.add(
                    self.add(self.sym_q((mu, 4 + nu, 4 + nu, mu)), self.sym_q((4 + nu, mu, mu, 4 + nu))),
                    self.add(self.sym_q((mu, 4 + nu, mu, 4 + nu)), self.sym_q((4 + nu, mu, 4 + nu, mu))),
                    -1.0,
                )
                K_XP4 = self.add(K_XP4, k_term)

        W_Y4P = self.scale(self.comm(self.scale(P4_2, 0.5), Y4), 1.0j)
        W_Y4P = self.scale(self.add(W_Y4P, self.dag(W_Y4P)), 0.5)

        # SO(4) angular momentum 6-tensor J_{mn} (m < n)
        J_so4 = []
        for m in range(4):
            for n in range(m + 1, 4):
                jmn = self.add(self.qtr((m, 4 + n)), self.qtr((n, 4 + m)), -1.0)
                J_so4.append(self.scale(self.add(jmn, self.dag(jmn)), 0.5))

        # SO(4) spin-2 traceless symmetric 4x4 tensors (9 independent components):
        def sym_tl_4(fn_mn) -> List[List[Dict]]:
            raw = [[fn_mn(m, n) for n in range(4)] for m in range(4)]
            tr_part = {}
            for m in range(4):
                tr_part = self.add(tr_part, raw[m][m], 0.25)
            out = [[None] * 4 for _ in range(4)]
            for m in range(4):
                for n in range(4):
                    t = self.scale(self.add(raw[m][n], raw[n][m]), 0.5)
                    if m == n:
                        t = self.add(t, tr_part, -1.0)
                    out[m][n] = t
            return out

        T4_XX = sym_tl_4(lambda m, n: self.tr((m, n)))
        T4_PP = sym_tl_4(lambda m, n: self.tr((4 + m, 4 + n)))
        T4_XP = sym_tl_4(lambda m, n: self.scale(self.add(self.qtr((m, 4 + n)), self.dag(self.qtr((m, 4 + n)))), 0.5))

        # SO(4) d_{abc} symmetric cubic 4-vectors (nonzero for N >= 3):
        def sym_vec4(a_t: int, b_t: int, c_t: int) -> List[Dict]:
            vec = []
            for k in range(4):
                vk = {}
                for i in range(4):
                    vk = self.add(vk, self.sym_q((4 * a_t + i, 4 * b_t + i, 4 * c_t + k)))
                vec.append(vk)
            return vec

        V4_XXX = sym_vec4(0, 0, 0)
        V4_PPX = sym_vec4(1, 1, 0)
        V4_XXP = sym_vec4(0, 0, 1)
        V4_PPP = sym_vec4(1, 1, 1)
        V4_XPX = []
        V4_XPP = []
        for k in range(4):
            v1, v2 = {}, {}
            for i in range(4):
                v1 = self.add(v1, self.sym_q((i, 4 + i, k)))
                v2 = self.add(v2, self.sym_q((i, 4 + i, 4 + k)))
            V4_XPX.append(v1)
            V4_XPP.append(v2)

        # SO(3) spatial spin-2 traceless symmetric 3x3 tensors (indices 1,2,3 -> 0,1,2):
        def sym_tl_3s(fn_ij) -> List[List[Dict]]:
            raw = [[fn_ij(i + 1, j + 1) for j in range(3)] for i in range(3)]
            tr_part = {}
            for i in range(3):
                tr_part = self.add(tr_part, raw[i][i], 1.0 / 3.0)
            out = [[None] * 3 for _ in range(3)]
            for i in range(3):
                for j in range(3):
                    t = self.scale(self.add(raw[i][j], raw[j][i]), 0.5)
                    if i == j:
                        t = self.add(t, tr_part, -1.0)
                    out[i][j] = t
            return out

        Ts_XX = sym_tl_3s(lambda i, j: self.tr((i, j)))
        Ts_PP = sym_tl_3s(lambda i, j: self.tr((4 + i, 4 + j)))
        Ts_XP = sym_tl_3s(lambda i, j: self.scale(self.add(self.qtr((i, 4 + j)), self.dag(self.qtr((i, 4 + j)))), 0.5))

        # SO(3) spatial-temporal vectors (Z_2 odd in X_0, P_0):
        V_X0Xi = [self.tr((0, i)) for i in (1, 2, 3)]
        V_P0Pi = [self.tr((4, 4 + i)) for i in (1, 2, 3)]
        V_X0Pi = [self.scale(self.add(self.qtr((0, 4 + i)), self.dag(self.qtr((0, 4 + i)))), 0.5) for i in (1, 2, 3)]
        V_P0Xi = [self.scale(self.add(self.qtr((4, i)), self.dag(self.qtr((4, i)))), 0.5) for i in (1, 2, 3)]

        # SO(3) spatial angular momentum (Z_2 even):
        J_so3 = []
        for idx_k in range(3):
            i, j = ((idx_k + 1) % 3) + 1, ((idx_k + 2) % 3) + 1
            jk = self.add(self.qtr((i, 4 + j)), self.qtr((j, 4 + i)), -1.0)
            J_so3.append(self.scale(self.add(jk, self.dag(jk)), 0.5))

        return {
            "id": {(): 1.0 + 0.0j},
            "R0_2": R0_2, "P0_2": P0_2, "S0_0": S0_0,
            "Rs_2": Rs_2, "Ps_2": Ps_2, "S0_s": S0_s,
            "R4_2": R4_2, "P4_2": P4_2, "S0_4": S0_4,
            "Y0s": Y0s, "Yss": Yss, "Y4": Y4,
            "M3": M_XXX, "M_XXX": M_XXX, "M_XXP": M_XXP, "M_XPP": M_XPP, "M_PPP": M_PPP,
            "H": H,
            "G2": self.build_G2(),
            "C2_OD": self.build_C2_OD(),
            "G2_XX4": G2_XX4, "G2_PP4": G2_PP4, "G2_XP4": G2_XP4, "K_XP4": K_XP4, "W_Y4P": W_Y4P,
            "J_so4": J_so4,
            "T4_XX": T4_XX, "T4_PP": T4_PP, "T4_XP": T4_XP,
            "V4_XXX": V4_XXX, "V4_PPX": V4_PPX, "V4_XXP": V4_XXP,
            "V4_PPP": V4_PPP, "V4_XPX": V4_XPX, "V4_XPP": V4_XPP,
            "Ts_XX": Ts_XX, "Ts_PP": Ts_PP, "Ts_XP": Ts_XP,
            "V_X0Xi": V_X0Xi, "V_P0Pi": V_P0Pi, "V_X0Pi": V_X0Pi, "V_P0Xi": V_P0Xi,
            "J_so3": J_so3,
        }

    # ------------------------------------------------------------------
    # Finite-N 4-Matrix Cayley-Hamilton & Rank-3 Identities (N=2, N=3)
    # ------------------------------------------------------------------

    def prod_norm_mul_classical(self, A: Dict, B: Dict) -> Dict:
        out: Dict = {}
        for k1, v1 in A.items():
            for k2, v2 in B.items():
                nst = tuple(sorted(k1 + k2))
                out = self.add(out, {nst: v1 * v2})
        return out

    def build_su2_ch_polys_4mat(self, max_deg: int = 6, canon_fn=None) -> List[Dict]:
        """Exact N=2 4-matrix trace identities (P_2 + su(2) epsilon-det syzygies)."""
        assert self.N == 2
        n_tok = 8
        polys: List[Dict] = []
        seen = set()

        def emit(P: Dict) -> None:
            if not P:
                return
            if canon_fn is not None:
                Pc: Dict = {}
                for k, v in P.items():
                    ck = canon_fn(k)
                    if ck is not None:
                        nv = Pc.get(ck, 0.0j) + v
                        if abs(nv) < 1e-13:
                            Pc.pop(ck, None)
                        else:
                            Pc[ck] = nv
                if not Pc:
                    return
                sig = tuple(sorted((k, round(v.real, 8), round(v.imag, 8)) for k, v in Pc.items()))
                if sig in seen:
                    return
                seen.add(sig)
                polys.append(Pc)
            else:
                polys.append(P)

        def p2_trace(W: Tuple[int, ...], a: int, b: int) -> Dict:
            P = {}
            P = self.add(P, self.prod_norm([W + (a, b)], 1.0))
            P = self.add(P, self.prod_norm([W + (b, a)], 1.0))
            if len(W) >= 2:
                P = self.add(P, self.prod_norm([W, (a, b)], -1.0))
            return P

        # Deg 3, 4 (and deg 5/6 filtered by parity balance to stay fast!)
        for L_W in range(1, max(1, max_deg - 1)):
            for W in itertools.product(range(n_tok), repeat=L_W):
                for a in range(n_tok):
                    for b in range(a, n_tok):
                        # Quick axis-parity filter: at most 1 axis can be odd if all 3 spatial are odd, or all even
                        counts = [0, 0, 0, 0]
                        for t in W + (a, b):
                            counts[t % 4] += 1
                        if canon_fn is not None:
                            if not (all(c % 2 == 0 for c in counts) or (counts[0] % 2 == 0 and counts[1] % 2 == counts[2] % 2 == counts[3] % 2)):
                                continue
                        emit(p2_trace(W, a, b))

        if max_deg >= 6:
            uv_pairs = list(itertools.combinations_with_replacement(range(n_tok), 2))
            for u, v in uv_pairs:
                uv = self._canon_trace((u, v))
                for L_W in (1, 2):
                    for W in itertools.product(range(n_tok), repeat=L_W):
                        for a in range(n_tok):
                            for b in range(a, n_tok):
                                counts = [0, 0, 0, 0]
                                for t in (u, v) + W + (a, b):
                                    counts[t % 4] += 1
                                if canon_fn is not None:
                                    if not (all(c % 2 == 0 for c in counts) or (counts[0] % 2 == 0 and counts[1] % 2 == counts[2] % 2 == counts[3] % 2)):
                                        continue
                                p4 = p2_trace(W, a, b)
                                if p4:
                                    emit({tuple(sorted(st + (uv,))): val for st, val in p4.items()})

            # su(2) epsilon-det syzygy for 3-tuples (including M_3^2 = 18 det G_spatial and 4D minors!)
            triples = list(itertools.combinations(range(n_tok), 3))
            for idxA, A in enumerate(triples):
                lhs_A = self.add(self.tr((A[0], A[1], A[2])), self.tr((A[1], A[0], A[2])), -1.0)
                for B in triples[idxA:]:
                    counts = [0, 0, 0, 0]
                    for t in A + B:
                        counts[t % 4] += 1
                    if canon_fn is not None:
                        if not (all(c % 2 == 0 for c in counts) or (counts[0] % 2 == 0 and counts[1] % 2 == counts[2] % 2 == counts[3] % 2)):
                            continue
                    lhs_B = self.add(self.tr((B[0], B[1], B[2])), self.tr((B[1], B[0], B[2])), -1.0)
                    P = self.prod_norm_mul_classical(lhs_A, lhs_B)
                    for perm in itertools.permutations((0, 1, 2)):
                        inv = (perm[0] > perm[1]) + (perm[0] > perm[2]) + (perm[1] > perm[2])
                        sgn = 1.0 if (inv % 2 == 0) else -1.0
                        P = self.add(
                            P,
                            self.prod_norm([(A[0], B[perm[0]]), (A[1], B[perm[1]]), (A[2], B[perm[2]])], 2.0 * sgn),
                        )
                    emit(P)
        return polys

    def build_su3_ch_polys_4mat(self, max_deg: int = 6, canon_fn=None) -> List[Dict]:
        """Exact N=3 4-matrix Cayley-Hamilton identities (single-letter up to deg 6 + deg-2*deg-4)."""
        assert self.N == 3
        n_tok = 8
        polys: List[Dict] = []
        seen = set()

        def emit(P: Dict) -> None:
            if not P:
                return
            if canon_fn is not None:
                Pc: Dict = {}
                for k, v in P.items():
                    ck = canon_fn(k)
                    if ck is not None:
                        nv = Pc.get(ck, 0.0j) + v
                        if abs(nv) < 1e-13:
                            Pc.pop(ck, None)
                        else:
                            Pc[ck] = nv
                if not Pc:
                    return
                sig = tuple(sorted((k, round(v.real, 8), round(v.imag, 8)) for k, v in Pc.items()))
                if sig in seen:
                    return
                seen.add(sig)
                polys.append(Pc)
            else:
                polys.append(P)

        def ch3_trace_left(W: Tuple[int, ...], abc: Tuple[int, int, int]) -> Dict:
            P: Dict = {}
            for pi in itertools.permutations(abc):
                P = self.add(P, self.prod_norm([W + pi], 1.0))
                if len(W) >= 1:
                    P = self.add(P, self.prod_norm([W + (pi[2],), (pi[0], pi[1])], -0.5))
                if len(W) >= 2:
                    P = self.add(P, self.prod_norm([W, pi], -1.0 / 3.0))
            return P

        for L_W in range(1, max(1, max_deg - 2)):
            for W in itertools.product(range(n_tok), repeat=L_W):
                for abc in itertools.combinations_with_replacement(range(n_tok), 3):
                    counts = [0, 0, 0, 0]
                    for t in W + abc:
                        counts[t % 4] += 1
                    if canon_fn is not None:
                        if not (all(c % 2 == 0 for c in counts) or (counts[0] % 2 == 0 and counts[1] % 2 == counts[2] % 2 == counts[3] % 2)):
                            continue
                    emit(ch3_trace_left(W, abc))

        if max_deg >= 6:
            uv_pairs = list(itertools.combinations_with_replacement(range(n_tok), 2))
            for u, v in uv_pairs:
                uv = self._canon_trace((u, v))
                for a in range(n_tok):
                    for bcd in itertools.combinations_with_replacement(range(n_tok), 3):
                        counts = [0, 0, 0, 0]
                        for t in (u, v, a) + bcd:
                            counts[t % 4] += 1
                        if canon_fn is not None:
                            if not (all(c % 2 == 0 for c in counts) or (counts[0] % 2 == 0 and counts[1] % 2 == counts[2] % 2 == counts[3] % 2)):
                                continue
                        ch4 = ch3_trace_left((a,), bcd)
                        if ch4:
                            emit({tuple(sorted(st + (uv,))): val for st, val in ch4.items()})
        return polys


# ---------------------------------------------------------------------------
# Exact 4-Matrix Free (g=0, alpha=0) SU(N) Weyl-Haar Partition & Moments
# ---------------------------------------------------------------------------

def exact_free_sun_4mat_energy(
    N: int,
    T: float,
    mu0: float = 1.0,
    mus: float = 1.0,
    n_grid: int = 160,
) -> Dict:
    """Exact free 4-matrix SU(N) gauged singlet energy (isotropic or anisotropic mu0 != mus)."""
    mus_list = [float(mu0), float(mus), float(mus), float(mus)]
    qs = [math.exp(-m / float(T)) for m in mus_list]
    if N == 2:
        if abs(mu0 - mus) < 1e-14:
            # Exact closed-form Molien series: Z(q) = q^6 (1 - 2q + 4q^2 - 2q^3 + q^4) / ((1-q)^2 (1-q^2)^7)
            q = qs[0]
            P = 1.0 - 2.0 * q + 4.0 * q * q - 2.0 * (q ** 3) + (q ** 4)
            dP = -2.0 + 8.0 * q - 6.0 * q * q + 4.0 * (q ** 3)
            E_su2 = mu0 * (6.0 + q * dP / P + 2.0 * q / (1.0 - q) + 14.0 * q * q / (1.0 - q * q))
            E_ung = mu0 * (6.0 + 12.0 * q / (1.0 - q))
            return {"E_SU_N": E_su2, "E_ungauged": E_ung}
        th = np.linspace(0.0, 2.0 * math.pi, max(n_grid, 160), endpoint=False)
        w = 4.0 * (np.sin(th) ** 2)
        c = np.cos(2.0 * th)
        log_fac = np.zeros_like(th)
        dlog = np.zeros_like(th)
        for m, q in zip(mus_list, qs):
            log_fac += -math.log(1.0 - q) - np.log(1.0 - 2.0 * q * c + q * q)
            dlog += m * (1.5 + q / (1.0 - q) + 2.0 * (q * c - q * q) / (1.0 - 2.0 * q * c + q * q))
        log_fac -= np.max(log_fac)
        wt = w * np.exp(log_fac)
        E_su2 = float(np.sum(wt * dlog) / np.sum(wt))
        E_ung = sum(m * (1.5 + 3.0 * q / (1.0 - q)) for m, q in zip(mus_list, qs))
        return {"E_SU_N": E_su2, "E_ungauged": E_ung}

    if N == 3:
        t = np.linspace(0.0, 2.0 * math.pi, n_grid, endpoint=False)
        T1, T2 = np.meshgrid(t, t, indexing="ij")
        T3 = -(T1 + T2)
        w = np.ones_like(T1)
        for dth in (T1 - T2, T2 - T3, T3 - T1):
            w *= 4.0 * (np.sin(0.5 * dth) ** 2)
        log_fac = np.zeros_like(T1)
        dlog = np.zeros_like(T1)
        for m, q in zip(mus_list, qs):
            log_fac += -2.0 * math.log(1.0 - q)
            dlog += m * (4.0 + 2.0 * q / (1.0 - q))
            for dth in (T1 - T2, T2 - T3, T3 - T1):
                c = np.cos(dth)
                f = 1.0 - 2.0 * q * c + q * q
                log_fac -= np.log(f)
                dlog += m * (2.0 * (q * c - q * q) / f)
        log_fac -= np.max(log_fac)
        wt = w * np.exp(log_fac)
        E_su3 = float(np.sum(wt * dlog) / np.sum(wt))
        E_ung = sum(m * (4.0 + 8.0 * q / (1.0 - q)) for m, q in zip(mus_list, qs))
        return {"E_SU_N": E_su3, "E_ungauged": E_ung}
    raise ValueError(f"Unsupported N={N}")


def eval_exact_g0_moments_4mat(
    N: int,
    canon_list: List[Tuple],
    T: float,
    mu0: float = 1.0,
    mus: float = 1.0,
    n_grid: int = 25,
) -> np.ndarray:
    """Exact free (g=0, alpha=0) 4-matrix SU(N) singlet Weyl-Haar moments (supports mu0 != mus)."""
    mus_list = [float(mu0), float(mus), float(mus), float(mus)]
    qs = [math.exp(-m / float(T)) for m in mus_list]
    if N == 2:
        th = np.linspace(0.0, 2.0 * math.pi, max(n_grid, 80), endpoint=False)
        ang = np.stack([th, -th], axis=1)
        haar_w = 4.0 * (np.sin(th) ** 2)
    elif N == 3:
        t = np.linspace(0.0, 2.0 * math.pi, n_grid, endpoint=False)
        T1, T2 = np.meshgrid(t, t, indexing="ij")
        T3 = -(T1 + T2)
        ang = np.stack([T1.ravel(), T2.ravel(), T3.ravel()], axis=1)
        haar_w = np.ones(len(ang))
        z = np.exp(1j * ang)
        for a in range(3):
            for b in range(a + 1, 3):
                haar_w *= np.abs(z[:, a] - z[:, b]) ** 2
    else:
        raise ValueError(f"Unsupported N={N}")

    dth = ang[:, :, None] - ang[:, None, :]
    exp_dth = np.exp(1j * dth)
    logZ = np.zeros(len(ang), dtype=complex)
    eyeN = np.eye(N)
    d_ad_bc = np.einsum("ad,bc->abcd", eyeN, eyeN)
    d_ab_cd = np.einsum("ab,cd->abcd", eyeN, eyeN)

    C_XX_f, C_PP_f, C_XP_f = [], [], []
    for m, q in zip(mus_list, qs):
        q_mat = q * exp_dth
        logZ += math.log(1.0 - q) - np.sum(np.log(1.0 - q_mat), axis=(1, 2))
        n0 = q / (1.0 - q)
        n_ab = q_mat / (1.0 - q_mat)
        n_sum = 1.0 + n_ab + np.swapaxes(n_ab, 1, 2)
        n_diff = n_ab - np.swapaxes(n_ab, 1, 2)
        C_XX_f.append((0.5 / m) * (np.einsum("gab,abcd->gabcd", n_sum, d_ad_bc) - ((1.0 + 2.0 * n0) / float(N)) * d_ab_cd[None, ...]))
        C_PP_f.append((0.5 * m) * (np.einsum("gab,abcd->gabcd", n_sum, d_ad_bc) - ((1.0 + 2.0 * n0) / float(N)) * d_ab_cd[None, ...]))
        C_XP_f.append(0.5j * (d_ad_bc[None, ...] + np.einsum("gab,abcd->gabcd", n_diff, d_ad_bc) - (1.0 / float(N)) * d_ab_cd[None, ...]))

    wt = haar_w * np.exp(logZ.real - np.max(logZ.real)) * np.exp(1j * logZ.imag)
    wt /= np.sum(wt)

    def all_pairings(items):
        if len(items) == 0:
            yield []
            return
        a = items[0]
        for i in range(1, len(items)):
            for rest in all_pairings(items[1:i] + items[i + 1:]):
                yield [(a, items[i])] + rest

    vals = np.zeros(len(canon_list), dtype=complex)
    idx_cache: Dict[int, np.ndarray] = {}
    chunk = 512
    for si, st in enumerate(canon_list):
        if st == ():
            vals[si] = 1.0
            continue
        edges, toks, v_off = [], [], 0
        for w in st:
            L = len(w)
            for pos in range(L):
                toks.append(w[pos])
                edges.append((v_off + pos, v_off + ((pos + 1) % L)))
            v_off += L
        n_v = v_off
        flavs = [
            [i for i, t in enumerate(toks) if t == f] + [i for i, t in enumerate(toks) if t == 4 + f]
            for f in range(4)
        ]
        if any(len(fl) % 2 != 0 for fl in flavs):
            continue
        if n_v not in idx_cache:
            idx_cache[n_v] = np.array(list(itertools.product(range(N), repeat=n_v)))
        idxs = idx_cache[n_v]
        plist = [list(all_pairings(fl)) for fl in flavs]
        grid_val = np.zeros(len(ang), dtype=complex)
        for start in range(0, len(ang), chunk):
            end = min(len(ang), start + chunk)
            gv = np.zeros(end - start, dtype=complex)
            for p0 in plist[0]:
                for p1 in plist[1]:
                    for p2 in plist[2]:
                        for p3 in plist[3]:
                            term = np.ones((end - start, len(idxs)), dtype=complex)
                            for f_idx, pairs in enumerate((p0, p1, p2, p3)):
                                for u, v in pairs:
                                    u_p, v_p = toks[u] >= 4, toks[v] >= 4
                                    if not u_p and not v_p:
                                        cu = C_XX_f[f_idx]
                                    elif u_p and v_p:
                                        cu = C_PP_f[f_idx]
                                    elif not u_p and v_p:
                                        cu = C_XP_f[f_idx]
                                    else:
                                        cu = C_XP_f[f_idx]
                                        u, v = v, u
                                    au, bu = edges[u]
                                    av, bv = edges[v]
                                    term *= cu[start:end, idxs[:, au], idxs[:, bu], idxs[:, av], idxs[:, bv]]
                            gv += np.sum(term, axis=1)
            grid_val[start:end] = gv
        vals[si] = np.sum(wt * grid_val)
    return vals


def gauss_radau_left_01(m: int) -> Tuple[np.ndarray, np.ndarray]:
    x, w_tilde = sp_spec.roots_sh_jacobi(m - 1, 2, 2)
    t_int = np.asarray(x, dtype=np.float64)
    w_int = np.asarray(w_tilde, dtype=np.float64) / t_int
    t_nodes = np.concatenate(([0.0], t_int))
    w_weights = np.concatenate(([1.0 - float(np.sum(w_int))], w_int))
    return t_nodes, w_weights
