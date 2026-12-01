"""Exact Wick normal-ordered SU(N) 3-matrix CCR algebra, SO(3) multiplet builders,
Noether Gauss-law ideal, finite-N Cayley-Hamilton + Myers-flux syzygies (N=2, N=3),
exact 3-matrix free Weyl-Haar moments, and Gauss-Radau KMS SDP helpers.

Hamiltonian convention (BMN / 3-matrix bosonic Yang-Mills):
    H = (1/2) sum_{i=1}^3 Tr(P_i^2)
      + (mu^2 / 2) sum_{i=1}^3 Tr(X_i^2)
      - (g^2 / 4) sum_{i,j=1}^3 Tr([X_i, X_j]^2)
      + i * alpha * sum_{i,j,k=1}^3 eps_{ijk} Tr(X_i X_j X_k)

Tokens: `0, 1, 2` denote X_1, X_2, X_3 and `3, 4, 5` denote P_1, P_2, P_3.
"""

from __future__ import annotations

import functools
import itertools
import math
import warnings
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import scipy.special as sp_spec


@functools.lru_cache(maxsize=65536)
def _canon_trace_cached(w: Tuple[int, ...]) -> Optional[Tuple[int, ...]]:
    L = len(w)
    if L == 0:
        return ()
    if L == 1:
        return None
    return min(w[i:] + w[:i] for i in range(L))


class SUN3MatrixAlgebra:
    """Exact Wick normal-ordered CCR algebra for d=3 traceless N x N Hermitian matrices."""

    def __init__(self, N: int = 3):
        self.N = int(N)
        self.d = 3
        self.D = self.N * self.N - 1
        self.invN = 1.0 / float(self.N)
        self._mul_cache: Dict[Tuple, Dict] = {}
        self._dag_cache: Dict[Tuple, Dict] = {}
        self._qtr_cache: Dict[Tuple, Dict] = {}

    @staticmethod
    def _canon_trace(w: Tuple[int, ...]) -> Optional[Tuple[int, ...]]:
        return _canon_trace_cached(w)

    @classmethod
    def canon_state(cls, traces: Sequence[Tuple[int, ...]]) -> Optional[Tuple[Tuple[int, ...], ...]]:
        out = []
        for w in traces:
            if len(w) == 0:
                continue
            if len(w) == 1:
                return None
            out.append(cls._canon_trace(tuple(w)))
        out.sort()
        return tuple(out)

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
        """Normal-ordered symbol : Tr(M_{w[0]} ... M_{w[L-1]}) :."""
        if len(w) == 0:
            return {(): complex(self.N)}
        if len(w) == 1:
            return {}
        return {(self._canon_trace(tuple(w)),): 1.0 + 0.0j}

    def prod_norm(self, traces: Sequence[Sequence[int]], coeff: complex = 1.0) -> Dict:
        """Normal-ordered product : prod_r Tr(traces[r]) : carrying empty traces as scalar N factors."""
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
        """Convert explicit quantum operator ordering `ranks` into Wick normal-ordered `: ... :` basis."""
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
        """Exact normal-ordered Tr(W * G_hat) = -i sum_I Tr(W :[X_I, P_I]:)."""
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
        """Exact normal-ordered Tr(G_hat * W)."""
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
        """Exact quadratic Gauss Casimir Tr(G_hat^2)."""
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
        """Exact O(D) Howe-duality Casimir summed over flavor contractions (D = N^2 - 1)."""
        D = self.D
        out: Dict = {}
        for I in range(self.d):
            for J in range(self.d):
                out = self.add(out, self.prod_norm([(I, J), (self.d + I, self.d + J)], 1.0))
                out = self.add(out, self.prod_norm([(I, self.d + J), (J, self.d + I)], -1.0))
            out = self.add(out, self.tr((I, self.d + I)), 1j * float(D - 1))
        return out

    def so3_deriv(self, P: Dict, a: int, b: int) -> Dict:
        """Infinitesimal SO(3) rotation derivation delta_{ab}(M_c) = delta_{ac} M_b - delta_{bc} M_a."""
        assert 0 <= a < 3 and 0 <= b < 3 and a != b
        out: Dict = {}
        for st, val in P.items():
            for ti, w in enumerate(st):
                for pos, tok in enumerate(w):
                    flav = tok % 3
                    shift = 3 if tok >= 3 else 0
                    if flav == a:
                        nw = w[:pos] + (b + shift,) + w[pos + 1:]
                        nst = tuple(sorted(st[:ti] + (self._canon_trace(nw),) + st[ti + 1:]))
                        out = self.add(out, {nst: val}, +1.0)
                    elif flav == b:
                        nw = w[:pos] + (a + shift,) + w[pos + 1:]
                        nst = tuple(sorted(st[:ti] + (self._canon_trace(nw),) + st[ti + 1:]))
                        out = self.add(out, {nst: val}, -1.0)
        return out

    def build_myers_scalar(self, tA: int, tB: int, tC: int) -> Dict:
        """Hermitian SO(3)-scalar i * eps_{ijk} Tr(M_i^{(tA)} M_j^{(tB)} M_k^{(tC)}) symmetrized.
        tA, tB, tC in {0 (X), 1 (P)}.
        """
        oA, oB, oC = 3 * tA, 3 * tB, 3 * tC
        raw: Dict = {}
        for i, j, k in itertools.permutations(range(3)):
            sgn = 1.0 if ((i, j, k) in ((0, 1, 2), (1, 2, 0), (2, 0, 1))) else -1.0
            raw = self.add(raw, self.qtr((oA + i, oB + j, oC + k)), 1j * sgn)
        return self.scale(self.add(raw, self.dag(raw)), 0.5)

    def build_bmn_ops(self, mu: float = 1.0, g: float = 1.0, alpha: float = 0.0) -> Dict:
        """Construct SO(3)-covariant operator dictionary for 3-matrix BMN / YM QM."""
        R2, P2, S0 = {}, {}, {}
        for i in range(3):
            R2 = self.add(R2, self.tr((i, i)))
            P2 = self.add(P2, self.tr((3 + i, 3 + i)))
            xp = self.tr((i, 3 + i))
            S0 = self.add(S0, self.scale(self.add(xp, self.dag(xp)), 0.5))

        Y4 = {}
        for i in range(3):
            for j in range(3):
                if i == j:
                    continue
                Y4 = self.add(Y4, self.tr((i, i, j, j)), 2.0)
                Y4 = self.add(Y4, self.tr((i, j, i, j)), -2.0)

        M_XXX = self.build_myers_scalar(0, 0, 0)
        M_XXP = self.build_myers_scalar(0, 0, 1)
        M_XPP = self.build_myers_scalar(0, 1, 1)
        M_PPP = self.build_myers_scalar(1, 1, 1)

        H = self.scale(P2, 0.5)
        if mu != 0.0:
            H = self.add(H, R2, 0.5 * (mu ** 2))
        if g != 0.0:
            H = self.add(H, Y4, 0.25 * (g ** 2))
        if alpha != 0.0:
            H = self.add(H, M_XXX, alpha)

        # SO(3) Gram contractions (deg 4):
        G2_XX, G2_PP, G2_XP, K_XP = {}, {}, {}, {}
        for i in range(3):
            for j in range(3):
                G2_XX = self.add(G2_XX, self.prod_norm([(i, j), (i, j)]))
                G2_PP = self.add(G2_PP, self.prod_norm([(3 + i, 3 + j), (3 + i, 3 + j)]))
                s_ij = self.scale(self.add(self.tr((i, 3 + j)), self.dag(self.tr((i, 3 + j)))), 0.5)
                G2_XP = self.add(G2_XP, self.mul(s_ij, s_ij))
                # -[X_i, P_j]^2 (Hermitian, PSD!):
                k_term = self.add(
                    self.add(self.sym_q((i, 3 + j, 3 + j, i)), self.sym_q((3 + j, i, i, 3 + j))),
                    self.add(self.sym_q((i, 3 + j, i, 3 + j)), self.sym_q((3 + j, i, 3 + j, i))),
                    -1.0,
                )
                K_XP = self.add(K_XP, k_term)
        # Conjugate Hermitian operator to Y4 under kinetic energy: W_Y4P = i [0.5*P2, Y4] (deg 4, X^3 P)
        W_Y4P = self.scale(self.comm(self.scale(P2, 0.5), Y4), 1.0j)
        W_Y4P = self.scale(self.add(W_Y4P, self.dag(W_Y4P)), 0.5)

        # j=1 vectors (length-3 lists):
        # Angular momentum J_k = eps_{ijk} Tr(X_i P_j) (Hermitian, [H, J_k] == 0)
        J_vec = []
        for k in range(3):
            i, j = (k + 1) % 3, (k + 2) % 3
            jk = self.add(self.qtr((i, 3 + j)), self.qtr((j, 3 + i)), -1.0)
            J_vec.append(self.scale(self.add(jk, self.dag(jk)), 0.5))

        # Symmetric d_{abc} cubic j=1 vectors (nonzero for N >= 3, vanish for N = 2):
        def sym_vec(a_t: int, b_t: int, c_t: int) -> List[Dict]:
            vec = []
            for k in range(3):
                vk = {}
                for i in range(3):
                    vk = self.add(vk, self.sym_q((3 * a_t + i, 3 * b_t + i, 3 * c_t + k)))
                vec.append(vk)
            return vec

        V_XXX = sym_vec(0, 0, 0)
        V_PPX = sym_vec(1, 1, 0)
        V_XXP = sym_vec(0, 0, 1)
        V_PPP = sym_vec(1, 1, 1)
        V_XPX = []
        V_XPP = []
        for k in range(3):
            v1, v2 = {}, {}
            for i in range(3):
                v1 = self.add(v1, self.sym_q((i, 3 + i, k)))
                v2 = self.add(v2, self.sym_q((i, 3 + i, 3 + k)))
            V_XPX.append(v1)
            V_XPP.append(v2)

        # j=2 symmetric traceless tensors (3x3 arrays):
        def sym_tl_tensor(fn_ij) -> List[List[Dict]]:
            raw = [[fn_ij(i, j) for j in range(3)] for i in range(3)]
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

        T_XX = sym_tl_tensor(lambda i, j: self.tr((i, j)))
        T_PP = sym_tl_tensor(lambda i, j: self.tr((3 + i, 3 + j)))
        T_XP = sym_tl_tensor(lambda i, j: self.scale(self.add(self.qtr((i, 3 + j)), self.dag(self.qtr((i, 3 + j)))), 0.5))

        # j=2 degree-3 pseudotensors (mixing with T_XX/T_PP under alpha*M_3):
        def eps_tensor(a_t: int, b_t: int, c_t: int) -> List[List[Dict]]:
            def f_ij(i: int, j: int) -> Dict:
                res = {}
                for k in range(3):
                    for l in range(3):
                        if (i, k, l) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
                            sgn = 1.0
                        elif (i, k, l) in ((0, 2, 1), (2, 1, 0), (1, 0, 2)):
                            sgn = -1.0
                        else:
                            continue
                        res = self.add(res, self.sym_q((3 * a_t + k, 3 * b_t + l, 3 * c_t + j)), sgn)
                return res
            return sym_tl_tensor(f_ij)

        T_XXP_ps = eps_tensor(0, 0, 1)
        T_XPP_ps = eps_tensor(0, 1, 1)

        return {
            "id": {(): 1.0 + 0.0j},
            "R2": R2,
            "P2": P2,
            "S0": S0,
            "Y4": Y4,
            "M3": M_XXX,
            "M_XXX": M_XXX,
            "M_XXP": M_XXP,
            "M_XPP": M_XPP,
            "M_PPP": M_PPP,
            "H": H,
            "G2": self.build_G2(),
            "C2_OD": self.build_C2_OD(),
            "G2_XX": G2_XX,
            "G2_PP": G2_PP,
            "G2_XP": G2_XP,
            "K_XP": K_XP,
            "W_Y4P": W_Y4P,
            "J_vec": J_vec,
            "V_XXX": V_XXX,
            "V_PPX": V_PPX,
            "V_XXP": V_XXP,
            "V_PPP": V_PPP,
            "V_XPX": V_XPX,
            "V_XPP": V_XPP,
            "T_XX": T_XX,
            "T_PP": T_PP,
            "T_XP": T_XP,
            "T_XXP_ps": T_XXP_ps,
            "T_XPP_ps": T_XPP_ps,
        }

    # ------------------------------------------------------------------
    # Finite-N Cayley-Hamilton + Myers-flux exact trace syzygies
    # ------------------------------------------------------------------

    def build_su2_ch_polys(self, max_deg: int = 6) -> List[Dict]:
        """Exact N=2 trace identities in normal-ordered `: ... :` basis:
        1. P_2(a, b) = a*b + b*a - Tr(a*b)*I_2 == 0 => : Tr(W * P_2(a, b)) : == 0.
        2. su(2) epsilon-determinant syzygy:
           Tr([A1, A2] A3) * Tr([B1, B2] B3) + 2 * det_{3x3}(Tr(Ai Bj)) == 0
           for all triples A, B in {X, P}^3 (including M_3^2 = 18 det G_XX!).
        """
        assert self.N == 2, "CH2 identities require N=2"
        n_tok = 2 * self.d
        polys: List[Dict] = []

        def p2_trace(W: Tuple[int, ...], a: int, b: int) -> Dict:
            P = {}
            P = self.add(P, self.prod_norm([W + (a, b)], 1.0))
            P = self.add(P, self.prod_norm([W + (b, a)], 1.0))
            if len(W) >= 2:
                P = self.add(P, self.prod_norm([W, (a, b)], -1.0))
            return P

        for L_W in range(1, max(1, max_deg - 1)):
            for W in itertools.product(range(n_tok), repeat=L_W):
                for a in range(n_tok):
                    for b in range(a, n_tok):
                        P = p2_trace(W, a, b)
                        if P:
                            polys.append(P)

        if max_deg >= 6:
            uv_pairs = list(itertools.combinations_with_replacement(range(n_tok), 2))
            for u, v in uv_pairs:
                uv = self._canon_trace((u, v))
                for w1 in range(n_tok):
                    for a in range(n_tok):
                        for b in range(a, n_tok):
                            p4 = p2_trace((w1,), a, b)
                            if p4:
                                P_prod = {tuple(sorted(st + (uv,))): val for st, val in p4.items()}
                                polys.append(P_prod)
                for w1, w2 in itertools.product(range(n_tok), repeat=2):
                    for a in range(n_tok):
                        for b in range(a, n_tok):
                            p4 = p2_trace((w1, w2), a, b)
                            if max_deg >= 6 and p4:
                                pass  # len 6 handled by L_W=4 below; wait deg(uv)+deg(W)+2 = 2+2+2=6!
                    # Handle deg-4 * deg-2: L_W=2 gives deg 4, * deg 2 = deg 6:
                    for a in range(n_tok):
                        for b in range(a, n_tok):
                            p4 = p2_trace((w1, w2), a, b)
                            if p4:
                                P_prod = {tuple(sorted(st + (uv,))): val for st, val in p4.items()}
                                polys.append(P_prod)

            # su(2) epsilon-determinant identity:
            # Tr([A1,A2]A3)*Tr([B1,B2]B3) + 2 * det_{3x3}(Tr(Ai Bj)) == 0
            triples = list(itertools.combinations(range(n_tok), 3))
            for idxA, A in enumerate(triples):
                lhs_A = self.add(self.tr((A[0], A[1], A[2])), self.tr((A[1], A[0], A[2])), -1.0)
                for B in triples[idxA:]:
                    lhs_B = self.add(self.tr((B[0], B[1], B[2])), self.tr((B[1], B[0], B[2])), -1.0)
                    P = self.prod_norm_mul_classical(lhs_A, lhs_B)
                    # Add +2 * det(Tr(Ai Bj)):
                    for perm in itertools.permutations((0, 1, 2)):
                        inv = (perm[0] > perm[1]) + (perm[0] > perm[2]) + (perm[1] > perm[2])
                        sgn = 1.0 if (inv % 2 == 0) else -1.0
                        P = self.add(
                            P,
                            self.prod_norm([(A[0], B[perm[0]]), (A[1], B[perm[1]]), (A[2], B[perm[2]])], 2.0 * sgn),
                        )
                    if P:
                        polys.append(P)
        return polys

    def prod_norm_mul_classical(self, A: Dict, B: Dict) -> Dict:
        """Multiply two normal-ordered polynomials purely classically inside `: ... :` (no CCR shifts)."""
        out: Dict = {}
        for k1, v1 in A.items():
            for k2, v2 in B.items():
                nst = tuple(sorted(k1 + k2))
                out = self.add(out, {nst: v1 * v2})
        return out

    def build_su3_ch_polys_3mat(self, max_deg: int = 6, include_composite_deg2: bool = True) -> List[Dict]:
        """Exact N=3 Cayley-Hamilton identities in normal-ordered `: ... :` basis,
        including composite degree-2 traceless blocks M_u M_v - (1/3)Tr(M_u M_v)I inside P_3(A, B, C)
        which are strictly needed to close the degree-6 M_3^2 Myers-flux syzygy in d >= 3!
        """
        assert self.N == 3, "CH3 identities require N=3"
        n_tok = 2 * self.d
        polys: List[Dict] = []

        def ch3_trace_left(W: Tuple[int, ...], abc: Tuple[int, int, int]) -> Dict:
            P: Dict = {}
            for pi in itertools.permutations(abc):
                P = self.add(P, self.prod_norm([W + pi], 1.0))
                if len(W) >= 1:
                    P = self.add(P, self.prod_norm([W + (pi[2],), (pi[0], pi[1])], -0.5))
                if len(W) >= 2:
                    P = self.add(P, self.prod_norm([W, pi], -1.0 / 3.0))
            return P

        # 1. Single-letter CH3: Tr(W * P_3(a, b, c)) == 0 for deg <= max_deg
        for L_W in range(1, max(1, max_deg - 2)):
            for W in itertools.product(range(n_tok), repeat=L_W):
                for abc in itertools.combinations_with_replacement(range(n_tok), 3):
                    P = ch3_trace_left(W, abc)
                    if P:
                        polys.append(P)

        # Multi-trace deg 2 * deg 4:
        if max_deg >= 6:
            uv_pairs = list(itertools.combinations_with_replacement(range(n_tok), 2))
            for u, v in uv_pairs:
                uv = self._canon_trace((u, v))
                for a in range(n_tok):
                    for bcd in itertools.combinations_with_replacement(range(n_tok), 3):
                        ch4 = ch3_trace_left((a,), bcd)
                        if ch4:
                            polys.append({tuple(sorted(st + (uv,))): val for st, val in ch4.items()})

        # 2. Composite degree-2 blocks inside P_3(A, B, C) (critical for 3-matrix M_3^2 syzygy!):
        # Notice: inside `: ... :`, a traceless matrix word is represented as list of (scalar_traces_tuple, word_tuple, coeff).
        if include_composite_deg2 and max_deg >= 6:
            def m_mul(M1, M2):
                return [(s1 + s2, w1 + w2, c1 * c2) for s1, w1, c1 in M1 for s2, w2, c2 in M2]

            def m_tr(M) -> Dict:
                out = {}
                for s, w, c in M:
                    out = self.add(out, self.prod_norm(list(s) + [w], c))
                return out

            def m_p3(A, B, C):
                res = []
                for pi in itertools.permutations((A, B, C)):
                    res.extend(m_mul(m_mul(pi[0], pi[1]), pi[2]))
                    tr01 = m_tr(m_mul(pi[0], pi[1]))
                    for st01, c01 in tr01.items():
                        for s2, w2, c2 in pi[2]:
                            res.append((st01 + s2, w2, -0.5 * c01 * c2))
                    tr012 = m_tr(m_mul(m_mul(pi[0], pi[1]), pi[2]))
                    for st012, c012 in tr012.items():
                        res.append((st012, (), (-1.0 / 3.0) * c012))
                return res

            T1 = [[((), (i,), 1.0)] for i in range(n_tok)]
            # Include commutators [M_u, M_v] (automatically traceless!) and traceless squares M_u M_v - 1/3 Tr(M_u M_v) I
            # Wait: for mixed (X, P) + SO(3), focus on all traceless [M_u, M_v] (15 pairs) and all M_u M_v - 1/3 Tr I (symmetric pairs):
            T2_comm = [[((), (u, v), 1.0), ((), (v, u), -1.0)] for u in range(n_tok) for v in range(u + 1, n_tok)]
            # Also SO(3)-isotropic quadratic commutators sum_i [X_i, P_j] etc., or simply all T2_comm (only 15!):
            # Wait: how many Tr(W_2 * P_3(C2, T1[k], T1[l]))? 36 * 15 * 21 = 11,340 -> keep SO(3)/flavor-balanced or full?
            # Actually even simpler: only feed composite blocks with SAME token-parity / SO(3) covariance, OR keep ALL T2_comm with W_2 of same pair!
            # Better: let's build the exact SO(3)-scalar composite CH3 identities + full T2_comm for X-only and P-only and mixed (X,P)!
            # Check count: for X-only (3 mats) + P-only (3 mats): 2 * (9 * 3 * 6 + 3 * 6 * 3) = ~432 polynomials!
            # Plus mixed (X, P) traceless commutators:
            for base_shift in (0, 3):
                # Pure X (0..2) and pure P (3..5) deg-2 blocks:
                t2_all_b = []
                for i in range(3):
                    for j in range(3):
                        uv = self._canon_trace((base_shift + i, base_shift + j))
                        t2_all_b.append([((), (base_shift + i, base_shift + j), 1.0), ((uv,), (), -1.0 / 3.0)])
                for w1, w2 in itertools.product(range(n_tok), repeat=2):
                    Wm = [((), (w1, w2), 1.0)]
                    for c2 in T2_comm:
                        for k in range(3):
                            for l in range(k, 3):
                                P = m_tr(m_mul(Wm, m_p3(c2, T1[base_shift + k], T1[base_shift + l])))
                                if P:
                                    polys.append(P)
                for w1 in range(n_tok):
                    W1 = T1[w1]
                    for a in range(len(t2_all_b)):
                        for b in range(a, len(t2_all_b)):
                            for k in range(n_tok):
                                P = m_tr(m_mul(W1, m_p3(t2_all_b[a], t2_all_b[b], T1[k])))
                                if P:
                                    polys.append(P)
            # Also mixed SO(3)-contracted composite CH3: Tr(X_i * P_3([X_j, P_k], X_l, P_m)) contracted with eps/delta:
            # Plus direct Tr(M_u * P_3([M_a, M_b], [M_c, M_d], M_e)) for all u, e and diagonal pairs (a,b),(c,d) sharing indices:
            for a, b in itertools.combinations(range(n_tok), 2):
                C_ab = [((), (a, b), 1.0), ((), (b, a), -1.0)]
                for c, d in itertools.combinations(range(n_tok), 2):
                    C_cd = [((), (c, d), 1.0), ((), (d, c), -1.0)]
                    # Keep combinations where indices have SO(3) pair balance to avoid bloat:
                    par_count = [0, 0, 0]
                    for t in (a, b, c, d):
                        par_count[t % 3] += 1
                    if sum(x % 2 for x in par_count) > 2:
                        continue
                    for u in range(n_tok):
                        for e in range(n_tok):
                            if (u % 3 != e % 3) and sum(x % 2 for x in par_count) == 0:
                                continue
                            P = m_tr(m_mul(T1[u], m_p3(C_ab, C_cd, T1[e])))
                            if P:
                                polys.append(P)
        return polys


# ---------------------------------------------------------------------------
# Exact 3-Matrix Free (g=0, alpha=0) SU(N) Weyl-Haar Partition & Moments
# ---------------------------------------------------------------------------

def exact_free_sun_3mat_energy(N: int, T: float, mu: float = 1.0, n_grid: int = 160) -> Dict:
    """Exact free 3-matrix SU(N) gauged singlet energy & ungauged energy at temperature T."""
    q = math.exp(-mu / float(T))
    if N == 2:
        # Exact closed-form Molien series Z(q) = q^{9/2} (1 + q^3) / (1 - q^2)^6
        E_su2 = mu * (4.5 + 12.0 * (q ** 2) / (1.0 - q ** 2) + 3.0 * (q ** 3) / (1.0 + q ** 3))
        E_ung = mu * (4.5 + 9.0 * q / (1.0 - q))
        E_j0 = mu * (4.5 + 2.0 * q ** 2 / (1.0 - q ** 2) + 3.0 * q ** 3 / (1.0 - q ** 3) + 4.0 * q ** 4 / (1.0 - q ** 4))
        return {"E_SU_N": E_su2, "E_ungauged": E_ung, "E_J0_only": E_j0}
    if N == 3:
        t = np.linspace(0.0, 2.0 * math.pi, n_grid, endpoint=False)
        T1, T2 = np.meshgrid(t, t, indexing="ij")
        T3 = -(T1 + T2)
        w = np.ones_like(T1)
        log_fac = np.full_like(T1, -6.0 * math.log(1.0 - q))
        dlog = np.full_like(T1, 6.0 * q / (1.0 - q))
        for dth in (T1 - T2, T2 - T3, T3 - T1):
            w *= 4.0 * (np.sin(0.5 * dth) ** 2)
            c = np.cos(dth)
            f = 1.0 - 2.0 * q * c + q * q
            log_fac -= 3.0 * np.log(f)
            dlog += 6.0 * (q * c - q * q) / f
        log_fac -= np.max(log_fac)
        wt = w * np.exp(log_fac)
        E_su3 = mu * (12.0 + float(np.sum(wt * dlog) / np.sum(wt)))
        E_ung = mu * (12.0 + 24.0 * q / (1.0 - q))
        return {"E_SU_N": E_su3, "E_ungauged": E_ung}
    raise ValueError(f"Unsupported N={N}")


def eval_exact_g0_moments_3mat(N: int, canon_list: List[Tuple], T: float, mu: float = 1.0, n_grid: int = 24) -> np.ndarray:
    """Exact free (g=0, alpha=0) 3-matrix SU(N) singlet Weyl-Haar moments for all states in `canon_list`."""
    q = math.exp(-mu / float(T))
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
    q_mat = q * np.exp(1j * dth)
    # 3 flavors => power -3 instead of -2 in logZ:
    logZ = 3.0 * math.log(1.0 - q) - 3.0 * np.sum(np.log(1.0 - q_mat), axis=(1, 2))
    wt = haar_w * np.exp(logZ.real - np.max(logZ.real)) * np.exp(1j * logZ.imag)
    wt /= np.sum(wt)

    n0 = q / (1.0 - q)
    n_ab = q_mat / (1.0 - q_mat)
    eyeN = np.eye(N)
    d_ad_bc = np.einsum("ad,bc->abcd", eyeN, eyeN)
    d_ab_cd = np.einsum("ab,cd->abcd", eyeN, eyeN)
    n_sum = 1.0 + n_ab + np.swapaxes(n_ab, 1, 2)
    n_diff = n_ab - np.swapaxes(n_ab, 1, 2)
    C_XX = (0.5 / mu) * (np.einsum("gab,abcd->gabcd", n_sum, d_ad_bc) - ((1.0 + 2.0 * n0) / float(N)) * d_ab_cd[None, ...])
    C_PP = (0.5 * mu) * (np.einsum("gab,abcd->gabcd", n_sum, d_ad_bc) - ((1.0 + 2.0 * n0) / float(N)) * d_ab_cd[None, ...])
    C_XP = 0.5j * (d_ad_bc[None, ...] + np.einsum("gab,abcd->gabcd", n_diff, d_ad_bc) - (1.0 / float(N)) * d_ab_cd[None, ...])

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
            [i for i, t in enumerate(toks) if t == f] + [i for i, t in enumerate(toks) if t == 3 + f]
            for f in range(3)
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
                        term = np.ones((end - start, len(idxs)), dtype=complex)
                        for u, v in p0 + p1 + p2:
                            u_p, v_p = toks[u] >= 3, toks[v] >= 3
                            if not u_p and not v_p:
                                cu = C_XX
                            elif u_p and v_p:
                                cu = C_PP
                            elif not u_p and v_p:
                                cu = C_XP
                            else:
                                # Inside normal order : ... :, X always precedes P!
                                cu = C_XP
                                u, v = v, u
                            au, bu = edges[u]
                            av, bv = edges[v]
                            term *= cu[start:end, idxs[:, au], idxs[:, bu], idxs[:, av], idxs[:, bv]]
                        gv += np.sum(term, axis=1)
            grid_val[start:end] = gv
        vals[si] = np.sum(wt * grid_val)
    return vals


def gauss_radau_left_01(m: int) -> Tuple[np.ndarray, np.ndarray]:
    """Exact left-endpoint Gauss-Radau nodes t_1=0 < t_2 < ... < t_m < 1 and weights."""
    x, w_tilde = sp_spec.roots_sh_jacobi(m - 1, 2, 2)
    t_int = np.asarray(x, dtype=np.float64)
    w_int = np.asarray(w_tilde, dtype=np.float64) / t_int
    t_nodes = np.concatenate(([0.0], t_int))
    w_weights = np.concatenate(([1.0 - float(np.sum(w_int))], w_int))
    return t_nodes, w_weights
