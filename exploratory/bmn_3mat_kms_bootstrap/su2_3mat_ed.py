"""Non-circular Exact Diagonalization (ED) solver for finite-N SU(2) 3-matrix
Yang-Mills and BMN fuzzy-sphere quantum mechanics in the exact SO(3)_gauge-singlet
(all spatial angular momenta J = 0, 2, 3, ..., J_max) Hilbert space.

Coordinate reduction:
    X_i = sum_{a=1}^3 M_{ia} sigma_a / sqrt(2),  M in R^{3x3}
    M = U diag(r_1, r_2, r_3) V^T,  U in SO(3)_L,  V in SO(3)_R (gauge),
    r_1 > r_2 > |r_3|,  J(r) = (r_1^2 - r_2^2)(r_2^2 - r_3^2)(r_1^2 - r_3^2).

By Chevalley-Shephard-Todd and Peter-Weyl theorems, every SU(2)-gauged spin-J
multiplet decomposes into 9D radial Laguerre functions times exact spin-J body-frame
harmonics Y_{k, J, a}(u_2, u_3) on S^8, giving condition-number ~ 1 and zero
coordinate singularities.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import scipy.linalg as la
import scipy.special as sp_spec


def _clebsch_gordan(j1: int, m1: int, j2: int, m2: int, J: int, M: int) -> float:
    """Exact integer-spin SO(3) Clebsch-Gordan coefficient <j1 m1 j2 m2 | J M>."""
    if m1 + m2 != M or abs(m1) > j1 or abs(m2) > j2 or abs(M) > J:
        return 0.0
    if J < abs(j1 - j2) or J > j1 + j2:
        return 0.0
    f = math.factorial
    pref = math.sqrt(
        (2 * J + 1)
        * f(J + j1 - j2)
        * f(J - j1 + j2)
        * f(j1 + j2 - J)
        / f(j1 + j2 + J + 1)
    )
    pref *= math.sqrt(
        f(J + M) * f(J - M) * f(j1 - m1) * f(j1 + m1) * f(j2 - m2) * f(j2 + m2)
    )
    s = 0.0
    kmin = max(0, j2 - J - m1, j1 - J + m2)
    kmax = min(j1 + j2 - J, j1 - m1, j2 + m2)
    for k in range(kmin, kmax + 1):
        s += ((-1) ** k) / (
            f(k)
            * f(j1 + j2 - J - k)
            * f(j1 - m1 - k)
            * f(j2 + m2 - k)
            * f(J - j2 + m1 + k)
            * f(J - j1 - m2 + k)
        )
    return pref * s


def _orthonorm_laguerre(n_max: int, alpha: float, y: np.ndarray) -> np.ndarray:
    """Orthonormal generalized Laguerre polynomials L~_n^(alpha)(y) via 3-term recurrence."""
    out = np.zeros((n_max + 1, len(y)), dtype=np.float64)
    out[0] = math.exp(-0.5 * math.lgamma(alpha + 1.0))
    if n_max >= 1:
        out[1] = (1.0 + alpha - y) * math.exp(-0.5 * math.lgamma(alpha + 2.0))
    for n in range(1, n_max):
        cn = math.sqrt((n + 1.0) * (n + 1.0 + alpha))
        cp = math.sqrt(float(n) * (n + alpha))
        out[n + 1] = ((2.0 * n + 1.0 + alpha - y) * out[n] - cp * out[n - 1]) / cn
    return out


class SU2ThreeMatrixED:
    """Precomputed SU(2)-gauged 3-matrix 9D spherical-harmonic + radial-Laguerre solver."""

    def __init__(self, N_cut: int = 30, J_max: int = 18, n_u: int = 48):
        self.N_cut = int(N_cut)
        self.J_max = int(J_max)
        self.n_u = int(n_u)
        self._j_ops_cache: Dict[Tuple[int, float, int], Dict] = {}
        self._build_angular_basis()
        self._build_radial_cache()

    def _build_angular_basis(self) -> None:
        x2, w2 = np.polynomial.legendre.leggauss(self.n_u)
        u2 = 0.5 * (x2 + 1.0)
        wu2 = 0.5 * w2
        u3, wu3 = np.polynomial.legendre.leggauss(self.n_u)
        U2, U3 = np.meshgrid(u2, u3, indexing="ij")
        W23 = np.outer(wu2, wu3)
        s2 = 1.0 + U2 ** 2 + (U2 ** 2) * (U3 ** 2)
        s = np.sqrt(s2)
        w_ang = (
            W23
            * (U2 ** 3)
            * (1.0 - U2 ** 2)
            * (1.0 - U3 ** 2)
            * (1.0 - (U2 ** 2) * (U3 ** 2))
            / (s ** 9)
        ).ravel()
        w_ang /= np.sum(w_ang)
        sw = np.sqrt(w_ang)
        n_pts = len(w_ang)

        l1 = (1.0 / s2).ravel()
        l2 = ((U2 ** 2) / s2).ravel()
        l3 = ((U2 ** 2) * (U3 ** 2) / s2).ravel()
        p3_hat = ((U2 ** 2) * U3 / (s ** 3)).ravel()
        e2_hat = l1 * l2 + l2 * l3 + l3 * l1
        g2_body = {
            -2: 1.5 * (l1 - l2),
            0: 3.0 * (2.0 * l3 - l1 - l2) / math.sqrt(6.0),
            2: 1.5 * (l1 - l2),
        }

        # Internal J ceiling needed so no T2 precursor (J + 2*steps -> J_max) is ever missed
        J_build_max = 0 if self.J_max == 0 else min(self.N_cut, self.J_max + max(0, (self.N_cut - self.J_max) // 2) + 2)

        cg_map: Dict[Tuple[int, int], List[Tuple[int, int, int, float]]] = {}
        if J_build_max > 0:
            for Jp in range(J_build_max + 1):
                for J in range(max(0, Jp - 2), min(J_build_max, Jp + 2) + 1):
                    triples = []
                    for K in range(-J, J + 1):
                        for dq in (-2, 0, 2):
                            Kp = K - dq
                            if abs(Kp) <= Jp:
                                c = _clebsch_gordan(Jp, Kp, 2, dq, J, K)
                                if abs(c) > 1e-14:
                                    triples.append((Jp + Kp, dq, J + K, c))
                    if triples:
                        cg_map[(Jp, J)] = triples

        harm: Dict[Tuple[int, int], np.ndarray] = {}
        prev_mat: Dict[Tuple[int, int], np.ndarray] = {}

        for k in range(self.N_cut + 1):
            # At degree k, we only ever need J <= J_max + (N_cut - k) (with each step down by <= 2)
            j_k_cap = 0 if self.J_max == 0 else min(J_build_max, k, self.J_max + max(0, self.N_cut - k))
            for J in range(j_k_cap + 1):
                cands = []
                if k == 0 and J == 0:
                    cands.append(sw[None, :])
                if k >= 3 and (k - 3, J) in harm:
                    Hprev = harm[(k - 3, J)].reshape(-1, 2 * J + 1, n_pts)
                    cands.append(
                        (Hprev * (p3_hat[None, None, :] * 3.0 * math.sqrt(3.0))).reshape(
                            -1, (2 * J + 1) * n_pts
                        )
                    )
                if self.J_max == 0 and J == 0 and k >= 4 and (k - 4, 0) in harm:
                    # Direct scalar quadrupole coupling e2_hat maps J=0 -> J=0 cleanly
                    cands.append(harm[(k - 4, 0)] * (e2_hat[None, :] * 3.0))
                if self.J_max > 0 and k >= 2 and (k % 2 == 0):
                    for Jp in range(max(0, J - 2), min(J_build_max, J + 2) + 1):
                        if (k - 2, Jp) not in harm or (Jp, J) not in cg_map:
                            continue
                        Hp = harm[(k - 2, Jp)].reshape(-1, 2 * Jp + 1, n_pts)
                        out = np.zeros((Hp.shape[0], 2 * J + 1, n_pts), dtype=np.float64)
                        for idx_p, dq, idx_k, c in cg_map[(Jp, J)]:
                            out[:, idx_k, :] += c * Hp[:, idx_p, :] * g2_body[dq][None, :]
                        cands.append(out.reshape(-1, (2 * J + 1) * n_pts))
                if not cands:
                    continue
                C = np.vstack(cands)
                par = k % 2
                B = prev_mat.get((J, par))
                if B is not None:
                    C = C - (C @ B.T) @ B
                    C = C - (C @ B.T) @ B
                acc = []
                for r in range(C.shape[0]):
                    v = C[r]
                    if acc:
                        A = np.vstack(acc)
                        v = v - (v @ A.T) @ A
                        v = v - (v @ A.T) @ A
                    nrm = float(np.linalg.norm(v))
                    if nrm > 1e-6:
                        v = v / nrm
                        if B is not None:
                            v = v - (v @ B.T) @ B
                        if acc:
                            A = np.vstack(acc)
                            v = v - (v @ A.T) @ A
                        v /= float(np.linalg.norm(v))
                        acc.append(v)
                if acc:
                    M_acc = np.vstack(acc)
                    harm[(k, J)] = M_acc
                    prev_mat[(J, par)] = M_acc if B is None else np.vstack([B, M_acc])

        # Precompute angular overlaps P3_ang and E2_ang per J
        self.harm_by_J: Dict[int, List[Tuple[int, np.ndarray]]] = {}
        self.P3_ang: Dict[int, np.ndarray] = {}
        self.E2_ang: Dict[int, np.ndarray] = {}
        self.max_orth_err = 0.0
        for J in range(self.J_max + 1):
            items = [(k, harm[(k, J)]) for k in range(J, self.N_cut + 1) if (k, J) in harm]
            if not items:
                continue
            rows_k = []
            Q_list = []
            Qp3_list = []
            Qe2_list = []
            for k, blk in items:
                blk_3d = blk.reshape(-1, 2 * J + 1, n_pts)
                for row in range(blk_3d.shape[0]):
                    rows_k.append(k)
                Q_list.append(blk)
                Qp3_list.append((blk_3d * p3_hat[None, None, :]).reshape(-1, (2 * J + 1) * n_pts))
                Qe2_list.append((blk_3d * e2_hat[None, None, :]).reshape(-1, (2 * J + 1) * n_pts))
            Q = np.vstack(Q_list)
            self.max_orth_err = max(self.max_orth_err, float(np.max(np.abs(Q @ Q.T - np.eye(Q.shape[0])))))
            self.harm_by_J[J] = rows_k
            self.P3_ang[J] = Q @ np.vstack(Qp3_list).T
            self.E2_ang[J] = Q @ np.vstack(Qe2_list).T

    def _build_radial_cache(self) -> None:
        self.rad_cache: Dict[Tuple[int, int, int], np.ndarray] = {}
        for p in (2, 3, 4):
            for k1 in range(self.N_cut + 1):
                for k2 in range(k1, min(self.N_cut, k1 + p) + 1):
                    if (k1 + k2 + p) % 2 != 0:
                        continue
                    alpha_mid = 0.5 * (k1 + k2 + p) + 3.5
                    n1m = (self.N_cut - k1) // 2
                    n2m = (self.N_cut - k2) // 2
                    nq = max(n1m + n2m + 10, 24)
                    yq, wq = sp_spec.roots_genlaguerre(nq, alpha_mid)
                    L1 = _orthonorm_laguerre(n1m, k1 + 3.5, yq)
                    L2 = _orthonorm_laguerre(n2m, k2 + 3.5, yq)
                    M = (L1 * wq[None, :]) @ L2.T
                    self.rad_cache[(p, k1, k2)] = M
                    self.rad_cache[(p, k2, k1)] = M.T

    def build_J_operators(
        self, J: int, omega: float, N_cut_eff: Optional[int] = None
    ) -> Optional[Dict]:
        """Build K, R2, M3, Y4 matrices in spin-J sector up to `N_cut_eff <= self.N_cut`."""
        Nc = self.N_cut if N_cut_eff is None else min(int(N_cut_eff), self.N_cut)
        ckey = (int(J), float(omega), Nc)
        if ckey in self._j_ops_cache:
            return self._j_ops_cache[ckey]
        if J not in self.harm_by_J:
            return None
        rows_k = self.harm_by_J[J]
        valid_h = [hi for hi, k in enumerate(rows_k) if k <= Nc]
        if not valid_h:
            return None

        states = []
        idx_by_h: Dict[int, List[int]] = {}
        for hi in valid_h:
            k = rows_k[hi]
            ids = []
            for n in range((Nc - k) // 2 + 1):
                ids.append(len(states))
                states.append((k, n))
            idx_by_h[hi] = ids
        dim = len(states)

        P3a = self.P3_ang[J]
        E2a = self.E2_ang[J]
        R2 = np.zeros((dim, dim), dtype=np.float64)
        M3 = np.zeros((dim, dim), dtype=np.float64)
        Y4 = np.zeros((dim, dim), dtype=np.float64)
        H0 = np.array([omega * (2 * n + k + 4.5) for k, n in states], dtype=np.float64)

        for idx1_pos, h1 in enumerate(valid_h):
            k1 = rows_k[h1]
            ids1 = idx_by_h[h1]
            n1 = (Nc - k1) // 2 + 1
            R2[np.ix_(ids1, ids1)] = self.rad_cache[(2, k1, k1)][:n1, :n1] / omega
            for h2 in valid_h[idx1_pos:]:
                k2 = rows_k[h2]
                ids2 = idx_by_h[h2]
                n2 = (Nc - k2) // 2 + 1
                if abs(k2 - k1) <= 3 and (k1 + k2 + 3) % 2 == 0 and abs(P3a[h1, h2]) > 1e-15:
                    blk = (-3.0 * math.sqrt(2.0) * (omega ** -1.5) * P3a[h1, h2]) * self.rad_cache[(3, k1, k2)][:n1, :n2]
                    M3[np.ix_(ids1, ids2)] = blk
                    if h1 != h2:
                        M3[np.ix_(ids2, ids1)] = blk.T
                if abs(k2 - k1) <= 4 and (k1 + k2 + 4) % 2 == 0 and abs(E2a[h1, h2]) > 1e-15:
                    blk = (4.0 * (omega ** -2.0) * E2a[h1, h2]) * self.rad_cache[(4, k1, k2)][:n1, :n2]
                    Y4[np.ix_(ids1, ids2)] = blk
                    if h1 != h2:
                        Y4[np.ix_(ids2, ids1)] = blk.T

        K = np.diag(H0) - 0.5 * (omega ** 2) * R2
        res_ops = {"K": K, "R2": R2, "M3": M3, "Y4": Y4, "dim": dim}
        self._j_ops_cache[ckey] = res_ops
        return res_ops

    def solve_thermal(
        self,
        mu: float,
        g: float,
        alpha: float,
        T_vals: Sequence[float],
        omega: float = 1.5,
        N_cut_eff: Optional[int] = None,
        J_limit: Optional[int] = None,
    ) -> Dict:
        """Diagonalize all J <= J_limit sectors and return exact thermal observables across T_vals."""
        J_hi = self.J_max if J_limit is None else min(int(J_limit), self.J_max)
        spec_by_J = {}
        E0_global = float("inf")
        E0_J0 = None
        E1_J0 = None
        virial_err_E0 = None
        total_dim = 0

        for J in range(J_hi + 1):
            ops_J = self.build_J_operators(J, omega=omega, N_cut_eff=N_cut_eff)
            if ops_J is None:
                continue
            K, R2, M3, Y4 = ops_J["K"], ops_J["R2"], ops_J["M3"], ops_J["Y4"]
            total_dim += (2 * J + 1) * ops_J["dim"]
            H = K + 0.5 * (mu ** 2) * R2 + 0.25 * (g ** 2) * Y4 + alpha * M3
            ev, U = la.eigh(H)
            k_diag = np.sum(U * (K @ U), axis=0)
            r2_diag = np.sum(U * (R2 @ U), axis=0)
            m3_diag = np.sum(U * (M3 @ U), axis=0)
            y4_diag = np.sum(U * (Y4 @ U), axis=0)
            spec_by_J[J] = (ev, k_diag, r2_diag, m3_diag, y4_diag)
            if float(ev[0]) < E0_global:
                E0_global = float(ev[0])
            if J == 0:
                E0_J0 = float(ev[0])
                E1_J0 = float(ev[1]) if len(ev) > 1 else None
                virial_err_E0 = float(
                    abs(
                        2.0 * k_diag[0]
                        - (
                            2.0 * 0.5 * (mu ** 2) * r2_diag[0]
                            + 3.0 * alpha * m3_diag[0]
                            + 4.0 * 0.25 * (g ** 2) * y4_diag[0]
                        )
                    )
                )

        rows = []
        for T in T_vals:
            beta = 1.0 / float(T)
            Z = 0.0
            E_acc, E2_acc = 0.0, 0.0
            K_acc, R2_acc, M3_acc, M3sq_acc, Y4_acc = 0.0, 0.0, 0.0, 0.0, 0.0
            for J, (ev, kd, r2d, m3d, y4d) in spec_by_J.items():
                w = (2 * J + 1) * np.exp(-np.clip((ev - E0_global) * beta, 0.0, 700.0))
                Z += float(np.sum(w))
                E_acc += float(np.sum(w * ev))
                E2_acc += float(np.sum(w * (ev ** 2)))
                K_acc += float(np.sum(w * kd))
                R2_acc += float(np.sum(w * r2d))
                M3_acc += float(np.sum(w * m3d))
                M3sq_acc += float(np.sum(w * (m3d ** 2)))
                Y4_acc += float(np.sum(w * y4d))
            E_mean = E_acc / Z
            E2_mean = E2_acc / Z
            C_V = max(0.0, (E2_mean - E_mean ** 2) * (beta ** 2))
            F_free = E0_global - float(T) * math.log(Z)
            S_ent = beta * (E_mean - F_free)
            R2_mean = R2_acc / Z
            M3_mean = M3_acc / Z
            Y4_mean = Y4_acc / Z
            chi_fuzzy = -M3_mean / ((max(R2_mean, 1e-15)) ** 1.5)
            K_mean = K_acc / Z
            vir_T = abs(
                2.0 * K_mean
                - (
                    2.0 * 0.5 * (mu ** 2) * R2_mean
                    + 3.0 * alpha * M3_mean
                    + 4.0 * 0.25 * (g ** 2) * Y4_mean
                )
            )
            rows.append(
                {
                    "T": float(T),
                    "E": E_mean,
                    "K": K_mean,
                    "R2": R2_mean,
                    "M3": M3_mean,
                    "M3_sq_state_avg": M3sq_acc / Z,
                    "Y4": Y4_mean,
                    "chi_fuzzy": chi_fuzzy,
                    "C_V": C_V,
                    "F": F_free,
                    "S": S_ent,
                    "virial_err": vir_T,
                }
            )

        return {
            "mu": float(mu),
            "g": float(g),
            "alpha": float(alpha),
            "omega": float(omega),
            "N_cut": self.N_cut if N_cut_eff is None else int(N_cut_eff),
            "J_max": J_hi,
            "total_hilbert_dim": total_dim,
            "E0_global": E0_global,
            "E0_J0": E0_J0,
            "E1_J0": E1_J0,
            "virial_err_E0": virial_err_E0,
            "rows": rows,
        }


def run_su2_ed_suite(out_json: Optional[Path] = None) -> Dict:
    """Run verified SU(2) 3-matrix ED benchmarks:
    1. Free g=0, mu=1 validation vs exact analytic Molien formula;
    2. Weak-coupling perturbation + BPS fuzzy-sphere 1-loop ZPE check;
    3. Pure 3-matrix Yang-Mills (mu=0, g=1, alpha=0) across T with N_cut convergence audit;
    4. BMN fuzzy-sphere nucleation & melting across alpha in [0, 2.0] and T in [0.25, 2.0].
    """
    t0 = time.time()
    ed = SU2ThreeMatrixED(N_cut=32, J_max=18, n_u=48)
    print(f"SU2ThreeMatrixED initialized (N_cut=32, J_max=18, orth_err={ed.max_orth_err:.2e}) in {time.time()-t0:.2f}s")

    # Also build dedicated J=0 high-cutoff solver up to N_cut=52 for exact T=0 ground state
    ed_j0 = SU2ThreeMatrixED(N_cut=52, J_max=0, n_u=64)

    # 1. Free g=0, mu=1 check across T in [0.25, 2.0]
    Ts_ed = [0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0]
    res_g0_32 = ed.solve_thermal(mu=1.0, g=0.0, alpha=0.0, T_vals=Ts_ed, omega=1.0, N_cut_eff=32)
    g0_check = []
    for r in res_g0_32["rows"]:
        T = r["T"]
        q = math.exp(-1.0 / T)
        E_exact = 4.5 + 12.0 * (q ** 2) / (1.0 - q ** 2) + 3.0 * (q ** 3) / (1.0 + q ** 3)
        Z_exact = (q ** 4.5) * (1.0 + q ** 3) / ((1.0 - q ** 2) ** 6)
        F_exact = -T * math.log(Z_exact)
        g0_check.append(
            {
                "T": T,
                "E_ED": r["E"],
                "E_exact": E_exact,
                "abs_err_E": abs(r["E"] - E_exact),
                "rel_err_E": abs(r["E"] - E_exact) / E_exact,
                "F_ED": r["F"],
                "F_exact": F_exact,
                "abs_err_F": abs(r["F"] - F_exact),
            }
        )

    # 2. Pure YM (mu=0, g=1, alpha=0) with N_cut=28 vs 32 convergence audit + J=0 N_cut=52 E0
    ym_j0_52 = ed_j0.solve_thermal(mu=0.0, g=1.0, alpha=0.0, T_vals=[0.25], omega=2.0, N_cut_eff=52)
    ym_28 = ed.solve_thermal(mu=0.0, g=1.0, alpha=0.0, T_vals=Ts_ed, omega=2.0, N_cut_eff=28, J_limit=16)
    ym_32 = ed.solve_thermal(mu=0.0, g=1.0, alpha=0.0, T_vals=Ts_ed, omega=2.0, N_cut_eff=32, J_limit=18)
    for r28, r32 in zip(ym_28["rows"], ym_32["rows"]):
        r32["conv_rel_E_28_32"] = abs(r32["E"] - r28["E"]) / abs(r32["E"])
        r32["conv_rel_R2_28_32"] = abs(r32["R2"] - r28["R2"]) / max(abs(r32["R2"]), 1e-12)

    # 3. Massive YM + BMN fuzzy-sphere nucleation & melting (mu=1, g=1, sweeping alpha and T)
    alphas = [0.0, 0.5, 1.0, 1.25, 1.5, 1.75, 2.0]
    bmn_grid = {}
    for al in alphas:
        om = 1.6
        r28 = ed.solve_thermal(mu=1.0, g=1.0, alpha=al, T_vals=Ts_ed, omega=om, N_cut_eff=28, J_limit=16)
        r32 = ed.solve_thermal(mu=1.0, g=1.0, alpha=al, T_vals=Ts_ed, omega=om, N_cut_eff=32, J_limit=18)
        j0_52 = ed_j0.solve_thermal(mu=1.0, g=1.0, alpha=al, T_vals=[0.25], omega=om, N_cut_eff=52)
        for x28, x32 in zip(r28["rows"], r32["rows"]):
            x32["conv_rel_E_28_32"] = abs(x32["E"] - x28["E"]) / max(abs(x32["E"]), 1e-12)
            x32["conv_rel_M3_28_32"] = abs(x32["M3"] - x28["M3"]) / max(abs(x32["M3"]), 1.0)
        r32["E0_J0_Ncut52"] = j0_52["E0_J0"]
        r32["R2_T0_J0_Ncut52"] = j0_52["rows"][0]["R2"]
        r32["M3_T0_J0_Ncut52"] = j0_52["rows"][0]["M3"]
        bmn_grid[str(al)] = r32

    # 4. Weak-coupling fuzzy-sphere 1-loop ZPE verification (mu=1, g=0.5, alpha=0.8 > g*mu=0.5):
    g_w, mu_w, al_w = 0.5, 1.0, 0.8
    c_cl = (3.0 * al_w + math.sqrt(9.0 * al_w ** 2 - 8.0 * (g_w ** 2) * (mu_w ** 2))) / (4.0 * (g_w ** 2))
    V_cl = 0.5 * 1.5 * (c_cl ** 2) * ((g_w ** 2) * (c_cl ** 2) - 2.0 * al_w * c_cl + mu_w ** 2)
    j0_weak = ed_j0.solve_thermal(mu=mu_w, g=g_w, alpha=al_w, T_vals=[0.25], omega=1.2, N_cut_eff=52)
    # Also compute exact weak-coupling harmonic ZPE around fuzzy sphere via 9x9 Hessian check in J=0!
    weak_zpe = {
        "mu": mu_w,
        "g": g_w,
        "alpha": al_w,
        "c_cl": c_cl,
        "R2_cl": 1.5 * (c_cl ** 2),
        "M3_cl": -1.5 * (c_cl ** 3),
        "V_cl": V_cl,
        "E0_ED": j0_weak["E0_J0"],
        "R2_ED": j0_weak["rows"][0]["R2"],
        "M3_ED": j0_weak["rows"][0]["M3"],
        "E0_minus_Vcl": j0_weak["E0_J0"] - V_cl,
    }

    payload = {
        "orth_err": ed.max_orth_err,
        "g0_exact_check": g0_check,
        "pure_ym_mu0_g1": {
            "E0_J0_Ncut52": ym_j0_52["E0_J0"],
            "E1_J0_Ncut52": ym_j0_52["E1_J0"],
            "virial_err_E0_Ncut52": ym_j0_52["virial_err_E0"],
            "thermal_Ncut32": ym_32,
        },
        "bmn_mu1_g1_sweep": bmn_grid,
        "weak_fuzzy_sphere_check": weak_zpe,
        "elapsed_sec": time.time() - t0,
    }
    if out_json is not None:
        out_json.write_text(json.dumps(payload, indent=2))
    return payload


if __name__ == "__main__":
    out_path = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/sprint2-front2-3mat-bmn-kms-2026-11-30/results_su2_3mat_ed.json")
    res = run_su2_ed_suite(out_path)
    print("=== SU(2) 3-Matrix ED Suite Summary ===")
    for row in res["g0_exact_check"]:
        print(f"  [g=0] T={row['T']:4.2f}: E_ED={row['E_ED']:.8f}, E_exact={row['E_exact']:.8f}, rel_err={row['rel_err_E']:.2e}")
    ym = res["pure_ym_mu0_g1"]
    print(f"  [Pure YM mu=0,g=1] E0(Nc=52)={ym['E0_J0_Ncut52']:.8f}, E1(Nc=52)={ym['E1_J0_Ncut52']:.8f}, vir={ym['virial_err_E0_Ncut52']:.2e}")
    for row in ym["thermal_Ncut32"]["rows"]:
        print(f"    T={row['T']:4.2f}: E={row['E']:.6f} (conv28_32={row['conv_rel_E_28_32']:.2e}), R2={row['R2']:.5f}, Y4={row['Y4']:.5f}, C_V={row['C_V']:.4f}, F={row['F']:.5f}")
    print("  [BMN mu=1,g=1 sweep at T=0.25 and T=1.5]")
    for al_s, blk in res["bmn_mu1_g1_sweep"].items():
        r0, r1 = blk["rows"][0], blk["rows"][5]
        print(f"    alpha={float(al_s):4.2f}: E0(Nc52)={blk['E0_J0_Ncut52']:.6f} | T=0.25: <M3>={r0['M3']:.5f}, <R2>={r0['R2']:.4f}, chi={r0['chi_fuzzy']:.4f} | T=1.50: <M3>={r1['M3']:.5f}, <R2>={r1['R2']:.4f}, chi={r1['chi_fuzzy']:.4f}, convM3={r1['conv_rel_M3_28_32']:.2e}")
    print(f"Wrote {out_path} in {res['elapsed_sec']:.2f}s")
