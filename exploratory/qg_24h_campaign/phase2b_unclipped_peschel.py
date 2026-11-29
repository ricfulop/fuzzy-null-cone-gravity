"""Phase 2B Supplement: Unclipped High-Precision Peschel & Exact Eisler-Peschel Parabolic Continuum Scaling.

Tests:
  1. Unclipped mpmath (dps=80) Peschel modular Hamiltonians h_M, h_N at L in {16, 32, 64}
     (zero float64 eigenvalue clipping!) to test if the 2.44 floor in Phase 2B was clipping-induced.
  2. Exact Eisler-Peschel commuting tridiagonal parabolic generator T_M, T_N across
     L in {16, 32, 64, 128, 256, 512}, verifying [C_M, T_M] == 0 and measuring the chiral
     right-moving Borchers-Wiesbrock boost defect vs 1/L.

Saves:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29/phase2b_unclipped_results.json
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Dict

import mpmath as mp
import numpy as np

ARTIFACTS_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29"
)
OUT_JSON = ARTIFACTS_DIR / "phase2b_unclipped_results.json"


def chiral_bulk_basis(L_N: int, a: int) -> np.ndarray:
    """Smooth bulk right-moving wavepackets around Fermi momentum k = +pi/2 inside N=[a, L)."""
    margin = max(3, (L_N + a) // 10)
    xs = np.arange(L_N, dtype=np.float64)
    win = np.zeros(L_N)
    inner = (xs >= margin) & (xs <= L_N - 1 - margin)
    win[inner] = np.sin(np.pi * (xs[inner] - margin) / max(1.0, (L_N - 1 - 2 * margin))) ** 2
    vecs = []
    for m in range(1, 5):
        v = win * np.exp(1j * (0.5 * np.pi + 2.0 * np.pi * m / L_N) * xs)
        v /= max(1e-12, np.linalg.norm(v))
        vecs.append(v)
    V_ch, _ = np.linalg.qr(np.column_stack(vecs))
    return V_ch


def measure_chiral_defect(h_M_N: np.ndarray, h_N: np.ndarray, V_ch: np.ndarray) -> Dict:
    comm = h_M_N.astype(np.complex128) @ h_N - h_N.astype(np.complex128) @ h_M_N
    gap = (h_M_N - h_N).astype(np.complex128)
    c_ch = V_ch.conj().T @ comm @ V_ch
    g_ch = V_ch.conj().T @ gap @ V_ch
    gn = max(1e-14, float(np.linalg.norm(g_ch)))
    d_p = float(np.linalg.norm(c_ch - 2j * np.pi * g_ch) / gn)
    d_m = float(np.linalg.norm(c_ch + 2j * np.pi * g_ch) / gn)
    return {
        "chiral_proj_defect": min(d_p, d_m),
        "best_sign": "-2pi*i" if d_p < d_m else "+2pi*i",
        "comm_over_2pi_gap": float(np.linalg.norm(c_ch) / (2.0 * np.pi * gn)),
        "gap_ch_norm": gn,
    }


def unclipped_mpmath_peschel(L: int, dps: int = 80) -> Dict:
    """Compute exact unclipped h_M, h_N using mp.eigh at dps=80."""
    t0 = time.time()
    a = L // 4
    L_N = L - a
    with mp.workdps(dps):
        def build_C(size: int) -> mp.matrix:
            C = mp.zeros(size, size)
            for i in range(size):
                C[i, i] = mp.mpf("0.5")
                for j in range(i + 1, size):
                    v = mp.sin(mp.pi * (i - j) / 2) / (mp.pi * (i - j))
                    C[i, j] = v
                    C[j, i] = v
            return C

        def exact_h(C: mp.matrix) -> Tuple[np.ndarray, float]:
            n = C.rows
            ev, Q = mp.eigh(C)
            min_ev = float(min(ev))
            max_1m = float(min(1 - e for e in ev))
            D_log = mp.zeros(n, n)
            for k in range(n):
                e = ev[k]
                D_log[k, k] = mp.log((1 - e) / e)
            H = Q * D_log * Q.T
            H_np = np.array([[float(H[i, j]) for j in range(n)] for i in range(n)], dtype=np.float64)
            return 0.5 * (H_np + H_np.T), min(min_ev, max_1m)

        C_M = build_C(L)
        C_N = build_C(L_N)
        h_M, dist_M = exact_h(C_M)
        h_N, dist_N = exact_h(C_N)
    V_ch = chiral_bulk_basis(L_N, a)
    m_res = measure_chiral_defect(h_M[a:, a:], h_N, V_ch)
    m_res["L"] = L
    m_res["dps"] = dps
    m_res["min_eig_dist_from_0_1_M"] = dist_M
    m_res["min_eig_dist_from_0_1_N"] = dist_N
    m_res["elapsed_sec"] = time.time() - t0
    return m_res


def eisler_peschel_tridiag(n: int) -> np.ndarray:
    """Exact commuting tridiagonal parabolic generator T_ij: [C, T] == 0 identically on interval [0, n)."""
    # Off-diagonal T_{j,j+1} = -(pi/n) * (j+1)*(n - 1 - j) matches continuum Dirac modular Hamiltonian 2*pi*x*(n-x)/n * p
    j = np.arange(n - 1, dtype=np.float64)
    off = -(np.pi / float(n)) * (j + 1.0) * (float(n) - 1.0 - j)
    T = np.diag(off, 1) + np.diag(off, -1)
    return T


def main() -> None:
    t0 = time.time()
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    print("=== [Phase 2B Unclipped] Exact mpmath Peschel & Eisler-Peschel Tridiagonal Scaling ===")

    # 1. Exact Eisler-Peschel tridiagonal verification & scaling L = 16..512
    # Also check [C_M, T_M] == 0 identically!
    idx16 = np.arange(16)
    diff16 = idx16[:, None] - idx16[None, :]
    with np.errstate(divide="ignore", invalid="ignore"):
        C16 = np.where(diff16 == 0, 0.5, np.sin(0.5 * np.pi * diff16) / (np.pi * diff16))
    T16 = eisler_peschel_tridiag(16)
    comm_CT = float(np.linalg.norm(C16 @ T16 - T16 @ C16) / np.linalg.norm(T16))
    print(f"[Check] Exact commutator ||[C_16, T_16]|| / ||T_16|| = {comm_CT:.3e}")
    assert comm_CT < 1e-13

    ep_rows = []
    for L in (16, 32, 64, 128, 256, 512):
        a = L // 4
        L_N = L - a
        T_M = eisler_peschel_tridiag(L)
        T_N = eisler_peschel_tridiag(L_N)
        V_ch = chiral_bulk_basis(L_N, a)
        m_ep = measure_chiral_defect(T_M[a:, a:], T_N, V_ch)
        m_ep["L"] = L
        ep_rows.append(m_ep)
        print(f"  [Eisler-Peschel T_M L={L:3d}] chiral_def={m_ep['chiral_proj_defect']:.5f} ({m_ep['best_sign']}) | comm/(2pi*gap)={m_ep['comm_over_2pi_gap']:.4f}")

    # Fit Eisler-Peschel chiral_def vs 1/L
    inv_L_ep = np.array([1.0 / r["L"] for r in ep_rows])
    defs_ep = np.array([r["chiral_proj_defect"] for r in ep_rows])
    sl_ep, int_ep = np.polyfit(inv_L_ep, defs_ep, 1)

    # 2. Unclipped mpmath (dps=80) Peschel h_M, h_N for L = 16, 32, 64
    mp_rows = []
    for L in (16, 32, 64):
        rm = unclipped_mpmath_peschel(L, dps=80)
        mp_rows.append(rm)
        print(f"  [Unclipped mpmath L={L:2d} dps=80] chiral_def={rm['chiral_proj_defect']:.5f} ({rm['best_sign']}) | min_eig_dist={rm['min_eig_dist_from_0_1_M']:.2e} | {rm['elapsed_sec']:.1f}s")

    out = {
        "eisler_peschel_comm_CT_rel": comm_CT,
        "eisler_peschel_scaling": {"levels": ep_rows, "fit_vs_invL": {"slope": float(sl_ep), "intercept": float(int_ep)}},
        "unclipped_mpmath_peschel": mp_rows,
        "elapsed_sec": time.time() - t0,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"Saved {OUT_JSON} in {out['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()
