"""Module 3C: Eigenstate Thermalization Hypothesis (ETH), Fuzzy-Sphere Quantum Scars,
and Certified Finite-N KMS SDP (Direct Clarabel) in SU(2) 3-Matrix BMN QM.

Reuses:
  - `su2_3mat_ed.SU2ThreeMatrixED` (exact SO(3) x SU(2) singlet & thermal ED)
  - `bmn3_algebra.SUN3MatrixAlgebra` and `gauss_radau_left_01` (exact Wick CCR + CH2/Gauss)
Implements Paper III's `closed_deg8` + Myers + `kappa_lmi` KMS SDP directly in Clarabel 0.11.1
without `cvxpy`.
"""

from __future__ import annotations

import functools
import itertools
import math
import sys
import time
import warnings
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import clarabel
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import scipy.special as sp_spec

PILLAR3_DIR = Path(__file__).resolve().parent
BMN3_DIR = PILLAR3_DIR.parent / "bmn_3mat_kms_bootstrap"
if str(PILLAR3_DIR) not in sys.path:
    sys.path.insert(0, str(PILLAR3_DIR))
if str(BMN3_DIR) not in sys.path:
    sys.path.insert(0, str(BMN3_DIR))

from bmn3_algebra import SUN3MatrixAlgebra, gauss_radau_left_01
from common_pillar3 import append_decision, save_json_strict
from su2_3mat_ed import SU2ThreeMatrixED, _orthonorm_laguerre


_A3_PERMS = ((0, 1, 2), (1, 2, 0), (2, 0, 1))
_S3_PERMS = tuple(itertools.permutations((0, 1, 2)))
_CH_CACHE: Dict[Tuple[int, bool], Tuple[List[Dict], List[Dict]]] = {}


@functools.lru_cache(maxsize=131072)
def _canon_sym_3mat(st: Tuple[Tuple[int, ...], ...], parity_even_only: bool = True) -> Optional[Tuple]:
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


def _svec_col_upper(M: np.ndarray) -> np.ndarray:
    """Pack symmetric n x n matrix into Clarabel PSDTriangleConeT(n) column-major upper triangle."""
    n = M.shape[0]
    rt2 = math.sqrt(2.0)
    out = np.empty(n * (n + 1) // 2, dtype=np.float64)
    idx = 0
    for col in range(n):
        for row in range(col + 1):
            out[idx] = float(M[row, col]) * (rt2 if row < col else 1.0)
            idx += 1
    return out


def _build_angular_j0_vectors(N_cut: int, n_u: int = 76) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Reproduce exact SU2ThreeMatrixED J=0 angular basis vectors on the (u2, u3) quadrature grid."""
    x2, w2 = np.polynomial.legendre.leggauss(n_u)
    u2 = 0.5 * (x2 + 1.0)
    wu2 = 0.5 * w2
    u3, wu3 = np.polynomial.legendre.leggauss(n_u)
    U2, U3 = np.meshgrid(u2, u3, indexing="ij")
    W23 = np.outer(wu2, wu3)
    s2 = 1.0 + U2 ** 2 + (U2 ** 2) * (U3 ** 2)
    s = np.sqrt(s2)
    w_ang = (
        W23 * (U2 ** 3) * (1.0 - U2 ** 2) * (1.0 - U3 ** 2) * (1.0 - (U2 ** 2) * (U3 ** 2)) / (s ** 9)
    ).ravel()
    w_ang /= np.sum(w_ang)
    sw = np.sqrt(w_ang)
    p3_hat = ((U2 ** 2) * U3 / (s ** 3)).ravel()
    l1 = (1.0 / s2).ravel()
    l2 = ((U2 ** 2) / s2).ravel()
    l3 = ((U2 ** 2) * (U3 ** 2) / s2).ravel()
    e2_hat = l1 * l2 + l2 * l3 + l3 * l1

    harm: Dict[int, np.ndarray] = {}
    prev: Dict[int, np.ndarray] = {}
    for k in range(N_cut + 1):
        cands = []
        if k == 0:
            cands.append(sw[None, :])
        if k >= 3 and (k - 3) in harm:
            cands.append(harm[k - 3] * (p3_hat[None, :] * 3.0 * math.sqrt(3.0)))
        if k >= 4 and (k - 4) in harm:
            cands.append(harm[k - 4] * (e2_hat[None, :] * 3.0))
        if not cands:
            continue
        C = np.vstack(cands)
        par = k % 2
        B = prev.get(par)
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
            if np.linalg.norm(v) > 1e-6:
                v /= float(np.linalg.norm(v))
                if B is not None:
                    v = v - (v @ B.T) @ B
                if acc:
                    A = np.vstack(acc)
                    v = v - (v @ A.T) @ A
                v /= float(np.linalg.norm(v))
                acc.append(v)
        if acc:
            M_acc = np.vstack(acc)
            harm[k] = M_acc
            prev[par] = M_acc if B is None else np.vstack([B, M_acc])

    H_ang = np.vstack([harm[k] for k in sorted(harm.keys())])
    return H_ang, sw, p3_hat


def build_fuzzy_coherent_state(
    ed: SU2ThreeMatrixED,
    H_ang: np.ndarray,
    sw: np.ndarray,
    p3_hat: np.ndarray,
    R2_target: float,
    omega: float,
    N_cut: int,
    kappa_ang: float = 20.0,
    kappa_r: float = 2.5,
    sign_p3: float = 1.0,
) -> np.ndarray:
    """Project localized J=0 fuzzy-sphere Gaussian wavepacket onto the exact (k, n) Fock basis."""
    f_ang = np.exp(-kappa_ang * (1.0 - sign_p3 * 3.0 * math.sqrt(3.0) * p3_hat))
    c_ang = H_ang @ (sw * f_ang)
    rows_k = ed.harm_by_J[0]
    r0 = math.sqrt(max(R2_target, 1e-8))
    vec = []
    for hi, k in enumerate(rows_k):
        if k > N_cut:
            continue
        n_hi = (N_cut - k) // 2
        alpha_k = k + 3.5
        yq, wq = sp_spec.roots_genlaguerre(n_hi + 28, alpha_k)
        r_vals = np.sqrt(yq / omega)
        phi_target = np.exp(-kappa_r * ((r_vals - r0) ** 2))
        Lk = _orthonorm_laguerre(n_hi, alpha_k, yq)
        integrand = np.exp(0.5 * yq - 0.5 * k * np.log(np.maximum(yq, 1e-300))) * phi_target
        vec.append(c_ang[hi] * (Lk @ (wq * integrand)))
    psi = np.concatenate(vec)
    psi /= float(np.linalg.norm(psi))
    return psi


def analyze_eth_and_scars(
    ed: SU2ThreeMatrixED,
    H_ang: np.ndarray,
    sw: np.ndarray,
    p3_hat: np.ndarray,
    mu: float,
    g: float,
    alpha: float,
    omega: float = 2.2,
    N_cut: int = 64,
) -> Dict:
    """Measure eigenstate expectation values, ETH variance, fuzzy overlaps, scar z-scores, and revivals."""
    ops = ed.build_J_operators(0, omega=omega, N_cut_eff=N_cut)
    K, R2, M3, Y4 = ops["K"], ops["R2"], ops["M3"], ops["Y4"]
    H = K + 0.5 * (mu ** 2) * R2 + 0.25 * (g ** 2) * Y4 + alpha * M3
    ev, U = la.eigh(H)
    r2_diag = np.sum(U * (R2 @ U), axis=0)
    m3_diag = np.sum(U * (M3 @ U), axis=0)

    c_cl = (3.0 * alpha + math.sqrt(max(0.0, 9.0 * alpha * alpha - 8.0 * g * g * mu * mu))) / (4.0 * g * g)
    r2_cl = 1.5 * (c_cl ** 2)
    psi_fuzzy = build_fuzzy_coherent_state(
        ed, H_ang, sw, p3_hat, R2_target=r2_cl, omega=omega, N_cut=N_cut, kappa_ang=20.0, kappa_r=2.5
    )
    ov_fuzzy = np.abs(U.T @ psi_fuzzy) ** 2
    E_fuzzy = float(psi_fuzzy @ H @ psi_fuzzy)
    R2_fuzzy = float(psi_fuzzy @ R2 @ psi_fuzzy)
    M3_fuzzy = float(psi_fuzzy @ M3 @ psi_fuzzy)

    # Isotropic (p3=0) trivial-well coherent control wavepacket matching chaotic band energy
    target_E_ctrl = max(E_fuzzy, float(ev[min(25, len(ev) - 1)]))
    best_ctrl = None
    best_gap = float("inf")
    for r2_try in (1.5, 2.5, 3.5, 5.0, 7.0, 9.0):
        psi_try = build_fuzzy_coherent_state(
            ed, H_ang, sw, p3_hat, R2_target=r2_try, omega=omega, N_cut=N_cut, kappa_ang=0.0, kappa_r=2.5
        )
        E_try = float(psi_try @ H @ psi_try)
        if abs(E_try - target_E_ctrl) < best_gap:
            best_gap = abs(E_try - target_E_ctrl)
            best_ctrl = psi_try
    ov_triv = np.abs(U.T @ best_ctrl) ** 2
    ipr_fuzzy = float(np.sum(ov_fuzzy ** 2))
    ipr_triv = float(np.sum(ov_triv ** 2))

    # Fidelity revivals F(t) = |<psi | exp(-iHt) | psi>|^2
    ts = np.linspace(0.0, 35.0, 701)
    phases = np.exp(-1j * ts[:, None] * ev[None, :])
    F_fuzzy = np.abs(phases @ ov_fuzzy) ** 2
    F_triv = np.abs(phases @ ov_triv) ** 2

    # Microcanonical ETH curve & variance across the chaotic bulk (first 550 states, avoiding truncation edge)
    n_analyze = min(550, int(0.45 * len(ev)))
    dE_win = max(6.0, 0.10 * (ev[n_analyze - 1] - ev[0]))
    eth_rows: List[Dict] = []
    scar_candidates: List[Dict] = []

    # Identify top fuzzy-overlap eigenstates to compute uncontaminated bulk baseline too
    high_ov_mask = ov_fuzzy > 0.005

    for idx in range(n_analyze):
        in_win = np.where((np.abs(ev - ev[idx]) <= dE_win) & (np.arange(len(ev)) != idx))[0]
        if len(in_win) < 12:
            lo = max(0, idx - 12)
            hi = min(len(ev), idx + 13)
            in_win = np.array([j for j in range(lo, hi) if j != idx])
        in_bulk = in_win[~high_ov_mask[in_win]]
        if len(in_bulk) < 10:
            in_bulk = in_win

        m3_win = m3_diag[in_win]
        r2_win = r2_diag[in_win]
        m3_blk = m3_diag[in_bulk]
        r2_blk = r2_diag[in_bulk]

        mu_m3 = float(np.mean(m3_win))
        sd_m3 = float(np.std(m3_win, ddof=1)) + 1e-12
        mu_r2 = float(np.mean(r2_win))
        sd_r2 = float(np.std(r2_win, ddof=1)) + 1e-12

        med_m3 = float(np.median(m3_blk))
        mad_m3 = 1.4826 * float(np.median(np.abs(m3_blk - med_m3))) + 1e-12
        med_r2 = float(np.median(r2_blk))
        mad_r2 = 1.4826 * float(np.median(np.abs(r2_blk - med_r2))) + 1e-12

        z_m3_std = (float(m3_diag[idx]) - mu_m3) / sd_m3
        z_r2_std = (float(r2_diag[idx]) - mu_r2) / sd_r2
        z_m3_bulk = (float(m3_diag[idx]) - med_m3) / mad_m3
        z_r2_bulk = (float(r2_diag[idx]) - med_r2) / mad_r2

        row = {
            "n": int(idx),
            "E": float(ev[idx]),
            "R2": float(r2_diag[idx]),
            "M3": float(m3_diag[idx]),
            "ov_fuzzy": float(ov_fuzzy[idx]),
            "mu_ETH_M3": mu_m3,
            "sigma_ETH_M3": sd_m3,
            "mu_ETH_R2": mu_r2,
            "sigma_ETH_R2": sd_r2,
            "z_M3_std": float(z_m3_std),
            "z_R2_std": float(z_r2_std),
            "z_M3_bulk_mad": float(z_m3_bulk),
            "z_R2_bulk_mad": float(z_r2_bulk),
        }
        eth_rows.append(row)
        if ov_fuzzy[idx] >= 0.005 or abs(z_m3_bulk) >= 3.0 or abs(z_r2_bulk) >= 3.0:
            scar_candidates.append(row)

    # Sort scar candidates by fuzzy overlap
    scar_candidates.sort(key=lambda r: r["ov_fuzzy"], reverse=True)
    # Also find max z-score among states with ov_fuzzy >= 0.005 (or >= 0.01)
    hi_scars = [r for r in eth_rows if r["ov_fuzzy"] >= 0.005]
    max_abs_z_std_scar = max((max(abs(r["z_M3_std"]), abs(r["z_R2_std"])) for r in hi_scars), default=0.0)
    max_abs_z_bulk_scar = max((max(abs(r["z_M3_bulk_mad"]), abs(r["z_R2_bulk_mad"])) for r in hi_scars), default=0.0)

    # Check spacing of dominant fuzzy tower states (ov >= 0.02)
    tower = sorted([r for r in eth_rows if r["ov_fuzzy"] >= 0.02], key=lambda r: r["E"])
    tower_spacings = [float(tower[i + 1]["E"] - tower[i]["E"]) for i in range(len(tower) - 1)]

    sub_t = np.linspace(0, len(ts) - 1, 176, dtype=int)
    return {
        "mu": float(mu),
        "g": float(g),
        "alpha": float(alpha),
        "dim_J0": int(len(ev)),
        "E0": float(ev[0]),
        "R2_fuzzy_cl": float(r2_cl),
        "E_fuzzy_coh": E_fuzzy,
        "R2_fuzzy_coh": R2_fuzzy,
        "M3_fuzzy_coh": M3_fuzzy,
        "revival_max_t_ge_2": float(np.max(F_fuzzy[ts >= 2.0])),
        "revival_mean_t_ge_5": float(np.mean(F_fuzzy[ts >= 5.0])),
        "ipr_fuzzy": ipr_fuzzy,
        "ipr_triv_control": ipr_triv,
        "control_triv_revival_max_t_ge_2": float(np.max(F_triv[ts >= 2.0])),
        "control_triv_revival_mean_t_ge_5": float(np.mean(F_triv[ts >= 5.0])),
        "max_abs_z_std_high_ov": float(max_abs_z_std_scar),
        "max_abs_z_bulk_mad_high_ov": float(max_abs_z_bulk_scar),
        "n_gt3sigma_bulk_high_ov": int(sum(1 for r in hi_scars if max(abs(r["z_M3_bulk_mad"]), abs(r["z_R2_bulk_mad"])) > 3.0)),
        "n_gt3sigma_std_all": int(sum(1 for r in eth_rows if max(abs(r["z_M3_std"]), abs(r["z_R2_std"])) > 3.0)),
        "tower_states": tower,
        "tower_spacings": tower_spacings,
        "top_scar_candidates": scar_candidates[:12],
        "eth_states": eth_rows,
        "revival_t_grid": ts[sub_t].tolist(),
        "F_fuzzy_t": F_fuzzy[sub_t].tolist(),
        "F_triv_t": F_triv[sub_t].tolist(),
    }


# ---------------------------------------------------------------------------
# Direct Clarabel KMS SDP Engine (Paper III closed_deg8_myers + kappa_lmi)
# ---------------------------------------------------------------------------

def build_su2_kms_sdp_clarabel(mu: float, g: float, alpha: float) -> Dict:
    """Construct Paper III's exact SO(3) x SU(2) closed_deg8_myers KMS SDP directly for Clarabel."""
    N = 2
    eng = SUN3MatrixAlgebra(N=N)
    ops = eng.build_bmn_ops(mu=mu, g=g, alpha=alpha)
    H = ops["H"]
    R2 = ops["R2"]
    P2 = ops["P2"]
    S0 = ops["S0"]
    Y4 = ops["Y4"]
    M3 = ops["M3"]
    G2 = ops["G2"]
    id_op = ops["id"]

    include_myers = (alpha != 0.0)
    parity_even_only = not include_myers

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

    def contract_vec_pos(ops_a: Sequence[List[Dict]]) -> List[List[Dict]]:
        K = len(ops_a)
        mat = [[{} for _ in range(K)] for _ in range(K)]
        for i in range(K):
            for j in range(K):
                acc: Dict = {}
                for k in range(3):
                    acc = eng.add(acc, eng.mul(eng.dag(ops_a[i][k]), ops_a[j][k]), 1.0 / 3.0)
                mat[i][j] = acc
        return mat

    def contract_ten2_pos(ops_t: Sequence[List[List[Dict]]]) -> List[List[Dict]]:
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

    def contract_ten2_kms(ops_t: Sequence[List[List[Dict]]]):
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

    j0_pos_ops = [id_op, R2, P2, S0]
    j0_pos_degs = [0.0, 1.0, 1.0, 1.0]
    myers_ops: List[Dict] = []
    if include_myers:
        myers_ops = [ops["M_XXX"], ops["M_XXP"], ops["M_XPP"], ops["M_PPP"]]
        j0_pos_ops = j0_pos_ops + myers_ops
        j0_pos_degs = j0_pos_degs + [1.5] * 4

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
    pos_mats.append((len(j2_pos_ops), contract_ten2_pos(j2_pos_ops), j2_pos_degs))
    A2, B2, C2, sd2 = contract_ten2_kms(j2_kms_ops)
    kms_mats.append((len(j2_kms_ops), A2, B2, C2, j2_kms_degs))
    sd_polys.extend(sd2)

    pos_mats.append((1, contract_vec_pos([ops["J_vec"]]), [1.0]))
    add_scalar_loc([id_op, R2, P2, S0], R2, [0.5, 1.5, 1.5, 1.5])
    add_scalar_loc([id_op, R2, P2, S0], P2, [0.5, 1.5, 1.5, 1.5])

    deg8_ops = list(j0_pos_ops) + [
        eng.mul(R2, R2), eng.mul(P2, P2), eng.mul(R2, P2), eng.mul(S0, S0),
        Y4, ops["K_XP"], ops["G2_XP"], ops["W_Y4P"],
    ]
    deg8_degs = list(j0_pos_degs) + [2.0] * 8
    add_scalar_pos(deg8_ops, deg8_degs)
    add_scalar_loc([id_op, R2, P2, S0], Y4, [1.0, 2.0, 2.0, 2.0])
    if abs(alpha) <= g * mu + 1e-12:
        add_scalar_loc([id_op, R2, P2, S0], H, [1.0, 2.0, 2.0, 2.0])

    add_scalar_kms([R2, P2, S0, Y4], [1.0, 1.0, 1.0, 2.0])
    if myers_ops and g != 0.0:
        add_scalar_kms(myers_ops, [1.5] * len(myers_ops))

    extra_sd_ops = [id_op, R2, P2, S0, Y4, M3, G2, ops["C2_OD"], ops["G2_XX"], ops["G2_PP"], eng.mul(R2, R2), eng.mul(P2, P2), eng.mul(R2, P2)]
    for W in extra_sd_ops:
        cHW = eng.comm(H, W)
        if cHW:
            sd_polys.append(cHW)

    keys_set = set()

    def collect(P: Dict) -> None:
        for k in P:
            ck = _canon_sym_3mat(k, parity_even_only=parity_even_only)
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
    for op in (H, R2, Y4, M3):
        collect(op)

    eq_polys: List[Dict] = []
    for W in [id_op, R2, P2, S0, Y4, M3]:
        for p in (eng.mul(W, G2), eng.mul(G2, W)):
            eq_polys.append(p)
            collect(p)
    for Lw in (0, 1, 2, 3, 4):
        for W in itertools.product(range(6), repeat=Lw):
            c = [sum(1 for t in W if t % 3 == f) for f in range(3)]
            if not (c[0] % 2 == c[1] % 2 == c[2] % 2):
                continue
            if parity_even_only and (c[0] % 2 != 0):
                continue
            rg = eng.trace_right_G(W)
            lg = eng.trace_left_G(W)
            eq_polys.extend([rg, lg])
            collect(rg)
            collect(lg)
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
            eq_polys.append(p1)
            collect(p1)

    ch_key = (N, parity_even_only)
    if ch_key not in _CH_CACHE:
        ch_all_raw = eng.build_su2_ch_polys(max_deg=6)
        ch_filt = []
        ch_deg4_raw = []
        seen_ch = set()
        for P in ch_all_raw:
            if max((sum(len(w) for w in st) for st in P), default=0) <= 4:
                ch_deg4_raw.append(P)
            P_c: Dict = {}
            for k, v in P.items():
                ck = _canon_sym_3mat(k, parity_even_only=parity_even_only)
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

    for P in ch_all:
        eq_polys.append(P)
        collect(P)

    while True:
        extra = set()
        for ck in list(keys_set):
            for kk in eng.dag({ck: 1.0 + 0j}):
                ck2 = _canon_sym_3mat(kk, parity_even_only=parity_even_only)
                if ck2 is not None and ck2 not in keys_set:
                    extra.add(ck2)
            rev_st = tuple(sorted(eng._canon_trace(w[::-1]) for w in ck))
            ck_rev = _canon_sym_3mat(rev_st, parity_even_only=parity_even_only)
            if ck_rev is not None and ck_rev not in keys_set:
                extra.add(ck_rev)
        if not extra:
            break
        keys_set.update(extra)

    uv_pairs = list(
        dict.fromkeys(
            eng._canon_trace((a, b))
            for a, b in itertools.combinations_with_replacement(range(6), 2)
            if (a % 3) == (b % 3)
        )
    )
    for P in ch_deg4_raw:
        for uv1 in uv_pairs:
            P_prod: Dict = {}
            keep = True
            for st, val in P.items():
                new_st = tuple(sorted(st + (uv1,)))
                ck = _canon_sym_3mat(new_st, parity_even_only=parity_even_only)
                if ck is not None and ck not in keys_set:
                    keep = False
                    break
                P_prod[new_st] = P_prod.get(new_st, 0.0j) + val
            if keep and P_prod:
                eq_polys.append(P_prod)

    so3_polys: List[Dict] = []
    for ck in list(keys_set):
        for a, b in ((0, 1), (1, 2), (2, 0)):
            for ti, w in enumerate(ck):
                for pos, tok in enumerate(w):
                    if tok % 3 == a:
                        shift = 3 if tok >= 3 else 0
                        nw = w[:pos] + (b + shift,) + w[pos + 1 :]
                        seed = tuple(sorted(ck[:ti] + (eng._canon_trace(nw),) + ck[ti + 1 :]))
                        dP = eng.so3_deriv({seed: 1.0 + 0j}, a, b)
                        if dP and all(
                            (_canon_sym_3mat(k, parity_even_only=parity_even_only) is None
                             or _canon_sym_3mat(k, parity_even_only=parity_even_only) in keys_set)
                            for k in dP
                        ):
                            so3_polys.append(dP)

    canon_list = sorted(keys_set)
    ck_to_base = {ck: i for i, ck in enumerate(canon_list)}
    n_vars = 2 * len(canon_list)

    var_to_tr: List[Optional[Tuple[int, float]]] = [None] * n_vars
    tr_rows, tr_cols, tr_vals = [], [], []
    n_tr = 0
    inv_rt2 = 1.0 / math.sqrt(2.0)
    for idx, ck in enumerate(canon_list):
        bi = 2 * idx
        n_p = sum(1 for w in ck for tok in w if tok >= 3)
        sgn_tr = -1.0 if (n_p % 2 == 1) else 1.0
        rev_st = tuple(sorted(eng._canon_trace(w[::-1]) for w in ck))
        ck_rev = _canon_sym_3mat(rev_st, parity_even_only=parity_even_only)
        idx_rev = ck_to_base[ck_rev]
        if idx_rev < idx:
            continue
        if idx_rev == idx:
            off = 0 if sgn_tr > 0.0 else 1
            var_to_tr[bi + off] = (n_tr, 1.0)
            tr_rows.append(bi + off)
            tr_cols.append(n_tr)
            tr_vals.append(1.0)
            n_tr += 1
        else:
            bj = 2 * idx_rev
            var_to_tr[bi] = (n_tr, inv_rt2)
            var_to_tr[bj] = (n_tr, sgn_tr * inv_rt2)
            tr_rows.extend([bi, bj])
            tr_cols.extend([n_tr, n_tr])
            tr_vals.extend([inv_rt2, sgn_tr * inv_rt2])
            n_tr += 1
            var_to_tr[bi + 1] = (n_tr, inv_rt2)
            var_to_tr[bj + 1] = (n_tr, -sgn_tr * inv_rt2)
            tr_rows.extend([bi + 1, bj + 1])
            tr_cols.extend([n_tr, n_tr])
            tr_vals.extend([inv_rt2, -sgn_tr * inv_rt2])
            n_tr += 1
    P_TR = sp.csc_matrix((tr_vals, (tr_rows, tr_cols)), shape=(n_vars, n_tr))

    def poly_vecs_sparse(P: Dict) -> Tuple[Dict[int, float], Dict[int, float]]:
        rd: Dict[int, float] = {}
        id_: Dict[int, float] = {}
        for k, v in P.items():
            ck = _canon_sym_3mat(k, parity_even_only=parity_even_only)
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
            full_rows.append(n_full_eq)
            full_cols.append(col)
            full_vals.append(val * inv_nrm)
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
            w_rows.append(n_w_eq)
            w_cols.append(wc)
            w_vals.append(wx * inv_wn)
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
    assert res_eq < 1e-9, f"eq_res too large: {res_eq}"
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
    kappa_2 = float(N * (N * N - 1)) / 32.0  # 3/16 for N=2

    def solve_T_clarabel(
        T_val: float,
        targets: Sequence[str] = ("H", "R2", "M3"),
        m_q: int = 8,
        use_kappa_lmi: bool = True,
        enforce_gibbs_sign: bool = True,
    ) -> Dict:
        tq, wq = gauss_radau_left_01(m_q)
        sb = max(3.0, 2.5 * float(T_val), abs(alpha) * 1.5 + 1.0)
        beta = 1.0 / float(T_val)
        den = max(1.0, beta)
        s_beta = beta / den
        s_rhs = 1.0 / den

        # Allocate variable layout:
        # [0 .. rka-1]: z
        # For each KMS block (n2) and j=1..m_q-1: n2*(n2+1)//2 symmetric vars for Z_j
        # Optional u_aux >= 0 for kappa_lmi
        var_offset = rka
        z_slices: Dict[Tuple[int, int], Tuple[int, int]] = {}
        for blk_i, (_, _, _, n2, _) in enumerate(kms_proj):
            n_sym = n2 * (n2 + 1) // 2
            for j in range(1, m_q):
                z_slices[(blk_i, j)] = (var_offset, n_sym)
                var_offset += n_sym
        u_aux_idx = var_offset if use_kappa_lmi else -1
        if use_kappa_lmi:
            var_offset += 1
        total_vars = var_offset

        A_blocks: List[sp.csc_matrix] = []
        b_blocks: List[np.ndarray] = []
        cones: List[Any] = []

        def add_psd_block(n_sz: int, Hc: np.ndarray, col_mats: Dict[int, np.ndarray]) -> None:
            # Hc + sum_v x_v H_v >= 0  <==>  b - A x in PSDTriangleConeT(n_sz)
            b_blk = _svec_col_upper(0.5 * (Hc + Hc.T))
            cols_idx, rows_idx, vals = [], [], []
            for v_idx, Hv in col_mats.items():
                sv = -_svec_col_upper(0.5 * (Hv + Hv.T))
                nz = np.where(np.abs(sv) > 1e-15)[0]
                rows_idx.append(nz)
                cols_idx.append(np.full(len(nz), v_idx, dtype=np.int32))
                vals.append(sv[nz])
            if rows_idx:
                A_blk = sp.csc_matrix(
                    (np.concatenate(vals), (np.concatenate(rows_idx), np.concatenate(cols_idx))),
                    shape=(len(b_blk), total_vars),
                )
            else:
                A_blk = sp.csc_matrix((len(b_blk), total_vars))
            A_blocks.append(A_blk)
            b_blocks.append(b_blk)
            cones.append(clarabel.PSDTriangleConeT(n_sz))

        def build_sym_mat_map(c0: np.ndarray, B: np.ndarray, n_sz: int, D: Optional[np.ndarray] = None) -> Tuple[np.ndarray, Dict[int, np.ndarray]]:
            Hc = c0.reshape(n_sz, n_sz)
            Hc = 0.5 * (Hc + Hc.T)
            if D is not None:
                Hc = D @ Hc @ D
            Hv_map: Dict[int, np.ndarray] = {}
            for vi in range(rka):
                col = B[:, vi]
                if np.max(np.abs(col)) <= 1e-15:
                    continue
                Hv = col.reshape(n_sz, n_sz)
                Hv = 0.5 * (Hv + Hv.T)
                if D is not None:
                    Hv = D @ Hv @ D
                Hv_map[vi] = Hv
            return Hc, Hv_map

        # 1. Positivity blocks
        for (c0, B), n2p, degs in pos_proj:
            D = np.diag([sb ** (-d) for d in degs] * 2)
            Hc, Hv_map = build_sym_mat_map(c0, B, n2p, D)
            add_psd_block(n2p, Hc, Hv_map)

        # Basis of symmetric matrices E_{rs} for Z_j variables
        sym_basis_cache: Dict[int, List[np.ndarray]] = {}

        def get_sym_basis(n_sz: int) -> List[np.ndarray]:
            if n_sz not in sym_basis_cache:
                lst = []
                for col in range(n_sz):
                    for row in range(col + 1):
                        E = np.zeros((n_sz, n_sz), dtype=np.float64)
                        if row == col:
                            E[row, col] = 1.0
                        else:
                            E[row, col] = 1.0
                            E[col, row] = 1.0
                        lst.append(E)
                sym_basis_cache[n_sz] = lst
            return sym_basis_cache[n_sz]

        # 2. Gauss-Radau KMS blocks
        for blk_i, ((a0, Ba), (b0, Bb), (c0m, Bc), n2, degs) in enumerate(kms_proj):
            D = np.diag([sb ** (-d) for d in degs] * 2)
            Ac, Av = build_sym_mat_map(a0, Ba, n2, D)
            Bc_m, Bv = build_sym_mat_map(b0, Bb, n2, D)
            Cc, Cv = build_sym_mat_map(c0m, Bc, n2, D)
            add_psd_block(n2, Ac, Av)
            add_psd_block(n2, Bc_m, Bv)

            # rhs = wq[0]*(Am - Bm) + sum_j (wq[j]/tq[j])*(Zj - Am)
            sum_wt = sum(wq[j] / tq[j] for j in range(1, m_q))
            rhs_c = wq[0] * (Ac - Bc_m) - sum_wt * Ac
            rhs_v: Dict[int, np.ndarray] = {}
            for vi in range(rka):
                M_acc = np.zeros((n2, n2), dtype=np.float64)
                has = False
                if vi in Av:
                    M_acc += (wq[0] - sum_wt) * Av[vi]
                    has = True
                if vi in Bv:
                    M_acc -= wq[0] * Bv[vi]
                    has = True
                if has:
                    rhs_v[vi] = M_acc

            E_list = get_sym_basis(n2)
            for j in range(1, m_q):
                off_j, n_sym = z_slices[(blk_i, j)]
                wt_j = wq[j] / tq[j]
                # 2*n2 x 2*n2 LMI: [[Z_j, Am], [Am, (1-tq)*Am + tq*Bm]] >= 0
                Hc_lmi = np.zeros((2 * n2, 2 * n2), dtype=np.float64)
                Hc_lmi[:n2, n2:] = Ac
                Hc_lmi[n2:, :n2] = Ac
                Hc_lmi[n2:, n2:] = (1.0 - tq[j]) * Ac + tq[j] * Bc_m
                Hv_lmi: Dict[int, np.ndarray] = {}
                for vi in range(rka):
                    if vi not in Av and vi not in Bv:
                        continue
                    A_vi = Av.get(vi, np.zeros((n2, n2)))
                    B_vi = Bv.get(vi, np.zeros((n2, n2)))
                    Hm = np.zeros((2 * n2, 2 * n2), dtype=np.float64)
                    Hm[:n2, n2:] = A_vi
                    Hm[n2:, :n2] = A_vi
                    Hm[n2:, n2:] = (1.0 - tq[j]) * A_vi + tq[j] * B_vi
                    Hv_lmi[vi] = Hm
                for s_i, E_s in enumerate(E_list):
                    Hm_z = np.zeros((2 * n2, 2 * n2), dtype=np.float64)
                    Hm_z[:n2, :n2] = E_s
                    Hv_lmi[off_j + s_i] = Hm_z
                    rhs_v[off_j + s_i] = wt_j * E_s
                add_psd_block(2 * n2, Hc_lmi, Hv_lmi)

            # s_beta * Cm - s_rhs * rhs >= 0
            Hc_kms = s_beta * Cc - s_rhs * rhs_c
            Hv_kms: Dict[int, np.ndarray] = {}
            all_k = set(Cv.keys()) | set(rhs_v.keys())
            for vi in all_k:
                Hv_kms[vi] = s_beta * Cv.get(vi, np.zeros((n2, n2))) - s_rhs * rhs_v.get(vi, np.zeros((n2, n2)))
            add_psd_block(n2, Hc_kms, Hv_kms)

        # 3. Heisenberg-Myers 6x6 real PSD block for [X_i, P_i, C_i]
        ccr = 1.5 * float(N * N - 1)
        d1 = 1.0 / math.sqrt(sb)
        d2 = 1.0 / sb

        def obs_matrix_6(obs_name: str, scale: float) -> Tuple[float, np.ndarray]:
            c0, cz = obs_vecs[obs_name]
            return scale * c0, scale * cz

        r2_0, r2_z = obs_matrix_6("R2", d1 * d1)
        p2_0, p2_z = obs_matrix_6("P2", d1 * d1)
        s0_0, s0_z = obs_matrix_6("S0", d1 * d1)
        m3_0, m3_z = obs_matrix_6("M3", d1 * d2)
        mxxp_0, mxxp_z = obs_matrix_6("M_XXP", d1 * d2)
        y4_0, y4_z = obs_matrix_6("Y4", 0.5 * d2 * d2)

        def pack_6(r2v, p2v, s0v, m3v, mxxpv, y4v, ccr_v: float) -> np.ndarray:
            A = np.array([[r2v, s0v, m3v], [s0v, p2v, mxxpv], [m3v, mxxpv, y4v]], dtype=np.float64)
            B = np.array([[0.0, ccr_v, 0.0], [-ccr_v, 0.0, 0.0], [0.0, 0.0, 0.0]], dtype=np.float64)
            return np.block([[A, -B], [B, A]])

        Hc_6 = pack_6(r2_0, p2_0, s0_0, m3_0, mxxp_0, y4_0, d1 * d1 * ccr)
        Hv_6: Dict[int, np.ndarray] = {}
        for vi in range(rka):
            M6 = pack_6(r2_z[vi], p2_z[vi], s0_z[vi], m3_z[vi], mxxp_z[vi], y4_z[vi], 0.0)
            if np.max(np.abs(M6)) > 1e-15:
                Hv_6[vi] = M6
        add_psd_block(6, Hc_6, Hv_6)

        # 4. Optional kappa_2 LMI: |M3| <= kappa_2^(1/4) Y4^(3/4)
        if use_kappa_lmi:
            # u_aux >= 0 -> NonnegativeConeT(1): -(-u_aux) >= 0 => A x + s = 0, A = -e_{u}
            A_nn = np.zeros((1, total_vars), dtype=np.float64)
            A_nn[0, u_aux_idx] = -1.0
            A_blocks.append(sp.csc_matrix(A_nn))
            b_blocks.append(np.array([0.0], dtype=np.float64))
            cones.append(clarabel.NonnegativeConeT(1))

            s_y = sb ** 2
            s_m = sb ** 1.5
            s_u = math.sqrt(kappa_2 * s_y)
            m3c0, m3cz = obs_vecs["M3"]
            y4c0, y4cz = obs_vecs["Y4"]

            Hc_k1 = np.array([[0.0, m3c0 / s_m], [m3c0 / s_m, (s_u / (s_m ** 2)) * y4c0]])
            Hv_k1: Dict[int, np.ndarray] = {u_aux_idx: np.array([[1.0 / s_u, 0.0], [0.0, 0.0]])}
            for vi in range(rka):
                if abs(m3cz[vi]) > 1e-15 or abs(y4cz[vi]) > 1e-15:
                    Hv_k1[vi] = np.array(
                        [[0.0, m3cz[vi] / s_m], [m3cz[vi] / s_m, (s_u / (s_m ** 2)) * y4cz[vi]]]
                    )
            add_psd_block(2, Hc_k1, Hv_k1)

            Hc_k2 = np.array([[kappa_2 / s_u, 0.0], [0.0, y4c0 / s_u]])
            Hv_k2: Dict[int, np.ndarray] = {u_aux_idx: np.array([[0.0, 1.0 / s_u], [1.0 / s_u, 0.0]])}
            for vi in range(rka):
                if abs(y4cz[vi]) > 1e-15:
                    Hv_k2[vi] = np.array([[0.0, 0.0], [0.0, y4cz[vi] / s_u]])
            add_psd_block(2, Hc_k2, Hv_k2)

        # 5. Optional Gibbs sign constraint: alpha > 0 => M3 <= 0
        if enforce_gibbs_sign and alpha != 0.0:
            m3c0, m3cz = obs_vecs["M3"]
            # s = b - A x >= 0 where s = -sgn(alpha)*M3 = (-sgn(alpha)*m3c0) - (sgn(alpha)*m3cz) z >= 0
            sgn = 1.0 if alpha > 0.0 else -1.0
            A_gs = np.zeros((1, total_vars), dtype=np.float64)
            A_gs[0, :rka] = sgn * m3cz
            A_blocks.append(sp.csc_matrix(A_gs))
            b_blocks.append(np.array([-sgn * m3c0], dtype=np.float64))
            cones.append(clarabel.NonnegativeConeT(1))

        A_mat = sp.vstack(A_blocks, format="csc")
        b_vec = np.concatenate(b_blocks)
        P_mat = sp.csc_matrix((total_vars, total_vars))

        out: Dict[str, Any] = {"T": float(T_val), "rka": rka, "total_vars": total_vars}
        attempts = (
            dict(equilibrate=True, reg=1e-8, tol=1e-7, max_iter=800),
            dict(equilibrate=False, reg=1e-7, tol=1e-6, max_iter=1200),
        )
        for tgt in targets:
            c0_t, cz_t = obs_vecs[tgt]
            out[tgt] = {}
            for sense in ("min", "max"):
                q_vec = np.zeros(total_vars, dtype=np.float64)
                q_vec[:rka] = cz_t if sense == "min" else -cz_t
                best_val = None
                best_st = "error"
                for cfg in attempts:
                    st = clarabel.DefaultSettings()
                    st.verbose = False
                    st.chordal_decomposition_enable = False
                    st.max_threads = 1
                    st.equilibrate_enable = cfg["equilibrate"]
                    st.static_regularization_constant = cfg["reg"]
                    st.tol_gap_abs = cfg["tol"]
                    st.tol_gap_rel = cfg["tol"]
                    st.tol_feas = cfg["tol"]
                    st.max_iter = cfg["max_iter"]
                    sol = clarabel.DefaultSolver(P_mat, q_vec, A_mat, b_vec, cones, st).solve()
                    status_str = str(sol.status).replace("SolverStatus.", "")
                    if status_str == "Solved" and sol.x is not None:
                        val = float(c0_t + (cz_t @ np.asarray(sol.x[:rka])))
                        best_val = val
                        best_st = f"CLARABEL:{status_str}"
                        break
                    if status_str == "AlmostSolved" and sol.x is not None and best_val is None:
                        best_val = float(c0_t + (cz_t @ np.asarray(sol.x[:rka])))
                        best_st = f"CLARABEL:{status_str}"
                out[tgt][sense] = best_val
                out[tgt][f"status_{sense}"] = best_st
        return out

    return {
        "N": N,
        "mu": mu,
        "g": g,
        "alpha": alpha,
        "n_vars": n_vars,
        "rank": rk,
        "n_act": rka,
        "eq_res": res_eq,
        "solve_T": solve_T_clarabel,
    }


def run_module3c() -> Dict:
    t0 = time.time()

    # 1. Exact ED ETH & Fuzzy-Sphere Scars across key BMN regimes
    N_cut = 64
    n_u = 76
    omega = 2.2
    ed_j0 = SU2ThreeMatrixED(N_cut=N_cut, J_max=0, n_u=n_u)
    H_ang, sw, p3_hat = _build_angular_j0_vectors(N_cut=N_cut, n_u=n_u)

    eth_regimes: Dict[str, Dict] = {}
    for key, mu, g, alpha in [
        ("bmn_mu1.0_a2.0_fuzzy", 1.0, 1.0, 2.0),
        ("bmn_mu3.0_a3.0_bps", 3.0, 1.0, 3.0),
        ("bmn_mu4.5_a4.5_bps", 4.5, 1.0, 4.5),
    ]:
        eth_regimes[key] = analyze_eth_and_scars(
            ed_j0, H_ang, sw, p3_hat, mu=mu, g=g, alpha=alpha, omega=omega, N_cut=N_cut
        )

    # 2. Full-J SU(2) thermal ED (J <= 16, N_cut=32) + Direct Clarabel KMS SDP Comparison
    ed_full = SU2ThreeMatrixED(N_cut=32, J_max=16, n_u=48)

    # 2a. Free g=0 KMS SDP gate check against Paper III (T=1.0: [4.5000, 13.1984])
    sdp_free = build_su2_kms_sdp_clarabel(mu=1.0, g=0.0, alpha=0.0)
    res_free_T1 = sdp_free["solve_T"](1.0, targets=("H", "R2"), use_kappa_lmi=False, enforce_gibbs_sign=False)
    ed_free_T1 = ed_full.solve_thermal(mu=1.0, g=0.0, alpha=0.0, T_vals=[1.0], omega=1.0, N_cut_eff=32)["rows"][0]

    # 2b. Interacting BMN KMS SDP vs Full-J ED thermal averages & ETH bands
    kms_comparisons: Dict[str, List[Dict]] = {}
    configs_sdp = [
        ("bmn_mu1.0_a2.0_fuzzy", 1.0, 1.0, 2.0, [0.5, 1.0, 2.0, 4.0], 1.6),
        ("bmn_mu4.5_a4.5_bps", 4.5, 1.0, 4.5, [1.0, 2.0, 4.0, 6.0], 2.2),
    ]
    for key, mu, g, alpha, T_list, om_ed in configs_sdp:
        sdp_eng = build_su2_kms_sdp_clarabel(mu=mu, g=g, alpha=alpha)
        ed_therm = ed_full.solve_thermal(mu=mu, g=g, alpha=alpha, T_vals=T_list, omega=om_ed, N_cut_eff=32)
        rows_cmp: List[Dict] = []
        for T, ed_row in zip(T_list, ed_therm["rows"]):
            sdp_row = sdp_eng["solve_T"](T, targets=("H", "R2", "M3"), use_kappa_lmi=True, enforce_gibbs_sign=True)
            contained = {}
            for obs_name, ed_key in [("H", "E"), ("R2", "R2"), ("M3", "M3")]:
                lo = sdp_row[obs_name]["min"]
                hi = sdp_row[obs_name]["max"]
                val = ed_row[ed_key]
                contained[obs_name] = bool(lo is not None and hi is not None and (lo - 1e-6) <= val <= (hi + 1e-6))
            rows_cmp.append(
                {
                    "T": float(T),
                    "ed_thermal": ed_row,
                    "kms_sdp": sdp_row,
                    "ed_contained_in_kms_sdp": contained,
                    "eq_res": sdp_eng["eq_res"],
                    "n_act": sdp_eng["n_act"],
                }
            )
        kms_comparisons[key] = rows_cmp

    elapsed = time.time() - t0
    payload = {
        "module": "module3c_eth_fuzzy_scars_vs_kms_sdp",
        "elapsed_sec": elapsed,
        "eth_and_scars": eth_regimes,
        "free_g0_kms_gate_T1": {
            "ed_thermal": ed_free_T1,
            "kms_sdp": res_free_T1,
            "eq_res": sdp_free["eq_res"],
            "contained": bool(
                res_free_T1["H"]["min"] <= ed_free_T1["E"] <= res_free_T1["H"]["max"]
            ),
        },
        "kms_sdp_vs_ed": kms_comparisons,
    }
    out_path = PILLAR3_DIR / "module3c_results.json"
    save_json_strict(out_path, payload)
    append_decision(
        "module3c",
        "computed BMN eigenstate ETH bands, fuzzy-sphere scar towers, revivals, and direct Clarabel KMS SDP enclosures",
        "test fuzzy-sphere quantum many-body scar hypothesis against microcanonical ETH and certified finite-N KMS bounds",
        "exploratory/wave12_pillar3_matrix_chaos_and_eth/module3c_results.json",
        f"done in {elapsed:.2f}s",
    )
    return payload


if __name__ == "__main__":
    res = run_module3c()
    print(f"=== Module 3C Complete ({res['elapsed_sec']:.2f}s) ===")
    fg = res["free_g0_kms_gate_T1"]
    print(f"  [g=0 KMS Gate T=1.0] ED E={fg['ed_thermal']['E']:.4f}, KMS=[{fg['kms_sdp']['H']['min']:.4f}, {fg['kms_sdp']['H']['max']:.4f}], eq_res={fg['eq_res']:.2e}, contained={fg['contained']}")
    for k, blk in res["eth_and_scars"].items():
        print(
            f"  [ETH/Scars {k:20s}] dim={blk['dim_J0']}, E0={blk['E0']:.3f}, "
            f"revival_max={blk['revival_max_t_ge_2']:.4f} (ctrl={blk['control_triv_revival_max_t_ge_2']:.4f}), "
            f"max|z_std|={blk['max_abs_z_std_high_ov']:.2f}, max|z_bulk|={blk['max_abs_z_bulk_mad_high_ov']:.2f}, "
            f"n>3sig_bulk={blk['n_gt3sigma_bulk_high_ov']}, tower_E={[round(x['E'],2) for x in blk['tower_states'][:5]]}"
        )
    for k, rows in res["kms_sdp_vs_ed"].items():
        print(f"  [KMS vs ED {k}]")
        for r in rows:
            ed = r["ed_thermal"]
            km = r["kms_sdp"]
            print(
                f"    T={r['T']:3.1f}: E_ED={ed['E']:7.3f} in [{km['H']['min']:7.3f}, {km['H']['max']:7.3f}] ({km['H']['status_min']}/{km['H']['status_max']}), "
                f"M3_ED={ed['M3']:7.3f} in [{km['M3']['min']:7.3f}, {km['M3']['max']:7.3f}], ok={r['ed_contained_in_kms_sdp']}"
            )
