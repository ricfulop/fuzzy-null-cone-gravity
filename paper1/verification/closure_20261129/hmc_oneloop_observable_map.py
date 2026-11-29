#!/usr/bin/env python3
"""Wave 2 Paper I HMC <-> Quantum Gravity Observable Map (`S_redTT_HMC`).

Closes the remaining simulation-to-quantum-gravity observable-map obligations
in `paper1/GOAL.md` item 3 and `paper2/GOAL.md` item 4:
  1. Exact perturbative one-loop graviton 2-point self-energy
     Delta G_TT^{(1-loop)}(Delta_tau, k) = O(kappa^2) of `S_redTT_HMC`
     decomposed into individual V_{4,curv} tadpole, V_{4,lich} Lichnerowicz
     exchange tadpole, curved SL(3,R)/SO(3) kinetic T_4 tadpole, and cubic
     V_3 sunset diagrams (independently cross-checked to < 1e-13 against
     direct torch.autograd derivatives of `RedTTHMCEngine`).
  2. Batched multi-chain GPU/CPU Fourier-Accelerated HMC (FAHMC) sweep over
     kappa in {0.0, 0.03, 0.05, 0.08, 0.10} and confining-regulator parameter
     w_0 in {0.35, 0.50, 0.80} with chain-level jackknife error bars, split-Rhat,
     integrated autocorrelation times, Creutz identity, and Schwinger-Dyson Ward
     identity.
  3. Measured Euclidean Osterwalder-Schrader reflection positivity (site-reflection
     Hankel H^{site}_{ij} = C(i+j), link-reflection Hankel H^{link}_{ij} = C(i+j+1),
     and Toeplitz Schwinger matrix M_{ij} = C(i-j)) plus periodic cosh effective-mass
     dispersion omega_eff(|k|) vs |k| across all spatial momentum shells, including
     negative tamper controls (wrong-sign ghost, broken time-reflection, flipped sign).
  4. Explicit Paper I fuzzy-S^2_N angular truncation compatibility audit
     (`S_redTT_fuzzyN`, explicitly distinct from archived `S_FSG` which remains
     strictly read-only and untouched): global positivity lower bound and exact
     O(1/N^2) parity-symmetrized vertex convergence vs unsymmetrized O(1/N) tamper.

Scope boundaries:
  - Archived `S_FSG` (`modal_fsg_hmc.py`), Paper I's unreduced coefficient-Galerkin
    action, Paper II's reduction-first Gaunt regulator, `S_redTT_HMC`, and
    `S_redTT_fuzzyN` are explicitly distinct models and never equated.
  - Spatial momentum cutoff k_max and fuzzy angular cutoff N are explicitly
    imposed UV regulators, not derived dynamically.
"""

from __future__ import annotations

import hashlib
import importlib.util
import itertools
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import torch


# Read-only input paths (NEVER modified!)
OUT_DIR = Path(__file__).resolve().parent
TRACK_PAPER1_BRIDGE = OUT_DIR / "paper1_hmc_bridge.py"
ARCHIVED_FSG_PATH = OUT_DIR.parent / "modal_fsg_hmc.py"


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _sanitize_json(obj: Any) -> Any:
    """Recursively convert non-finite floats (NaN/Inf) to None for strict RFC 8259 JSON."""
    if isinstance(obj, dict):
        return {k: _sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_sanitize_json(v) for v in obj]
    if isinstance(obj, tuple):
        return [_sanitize_json(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        return val if math.isfinite(val) else None
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    return obj


def _load_bridge_module():
    """Load read-only `paper1_hmc_bridge.py` from local workspace or Modal `/root`."""
    if "paper1_hmc_bridge" in sys.modules:
        return sys.modules["paper1_hmc_bridge"]
    candidates = [
        Path("/root/paper1_hmc_bridge.py"),
        TRACK_PAPER1_BRIDGE,
    ]
    for path in candidates:
        if path.exists():
            spec = importlib.util.spec_from_file_location("paper1_hmc_bridge", path)
            if spec is None or spec.loader is None:
                continue
            mod = importlib.util.module_from_spec(spec)
            sys.modules["paper1_hmc_bridge"] = mod
            spec.loader.exec_module(mod)
            return mod
    raise FileNotFoundError(f"Could not locate paper1_hmc_bridge.py in {candidates}")


def _load_archived_fsg_module():
    """Load pure-CPU functions from untouched `modal_fsg_hmc.py` without Modal SDK setup."""
    if not ARCHIVED_FSG_PATH.exists():
        raise FileNotFoundError(f"Read-only archived file missing: {ARCHIVED_FSG_PATH}")
    bridge = _load_bridge_module()
    return bridge._load_archived_fsg_cpu_functions(ARCHIVED_FSG_PATH)


# =============================================================================
# 1. Exact Perturbative One-Loop 2-Point Self-Energy of `S_redTT_HMC`
# =============================================================================
def _ch_batch_np(k_b: np.ndarray, E_b: np.ndarray) -> np.ndarray:
    """Christoffel numerator k_j E_{lk} + k_k E_{jl} - k_l E_{jk} on batched (..., 3), (..., 3, 3)."""
    return (
        np.einsum("...j,...lk->...ljk", k_b, E_b)
        + np.einsum("...k,...jl->...ljk", k_b, E_b)
        - np.einsum("...l,...jk->...ljk", k_b, E_b)
    )


def _g2_and_c2_batch_np(
    kA: np.ndarray,
    EA: np.ndarray,
    kB: np.ndarray,
    EB: np.ndarray,
    G1B: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    EAB = EA @ EB
    C2 = 1j * _ch_batch_np(kA + kB, EAB)
    G2 = -np.einsum("...km,...mil->...kil", EA, G1B) + 0.25 * C2
    return G2, C2


def solve_periodic_cosh_mass(ratio: float, dt: int, Nt: int) -> float:
    """Solve C(dt+1) / C(dt) = cosh(w * (dt + 1 - T)) / cosh(w * (dt - T)) for w >= 0.

    Returns NaN if ratio is non-positive or exceeds 1.0 (unphysical / non-decaying).
    """
    T = 0.5 * float(Nt)
    x0 = float(dt) - T
    x1 = float(dt + 1) - T
    if not np.isfinite(ratio) or ratio <= 0.0:
        return float("nan")
    # At w = 0, cosh ratio = 1.0. For dt < T - 0.5, |x1| < |x0| so ratio strictly decreases in (0, 1].
    if abs(x1) >= abs(x0):
        return float("nan")
    if ratio > 1.0:
        return float("nan")
    if ratio == 1.0:
        return 0.0

    def f(w: float) -> float:
        # Stable log-space evaluation avoids overflow for large w*T
        a0 = abs(x0) * w
        a1 = abs(x1) * w
        # cosh(a1) / cosh(a0) = exp(a1 - a0) * (1 + exp(-2*a1)) / (1 + exp(-2*a0))
        val = math.exp(a1 - a0) * (1.0 + math.exp(-2.0 * a1)) / (1.0 + math.exp(-2.0 * a0))
        return val - ratio

    lo, hi = 0.0, 20.0
    while f(hi) > 0.0 and hi < 200.0:
        hi *= 2.0
    if f(hi) > 0.0:
        return float("nan")
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def compute_exact_oneloop_self_energy(eng) -> dict[str, Any]:
    """Compute exact perturbative one-loop 1PI self-energy Sigma(kt, m, p, p') of `S_redTT_HMC`.

    Decomposes Sigma_total = Sigma_curv + Sigma_lich + Sigma_kin + Sigma_sunset:
      - Sigma_curv   : spatial quartic Einstein-Hilbert curvature tadpole (-2 <R_4>)
      - Sigma_lich   : spatial quartic Lichnerowicz conformal-factor exchange tadpole
      - Sigma_kin    : curved SL(3,R)/SO(3) temporal geodesic kinetic quartic tadpole (T_4)
      - Sigma_sunset : spatial cubic Einstein-Hilbert sunset diagram (-2 <R_3>)

    Exact through O(kappa^2): the confining regulator enters at O(kappa^5 Q^7) and
    contributes identically zero to all one-loop 2-point functions.
    """
    t0 = time.monotonic()
    M = eng.M
    Nt = eng.Nt
    k_half = eng.k_vecs.detach().cpu().numpy()  # (M, 3)
    Ep = eng.Ep.detach().cpu().numpy()          # (M, 3, 3)
    Ex = eng.Ex.detach().cpu().numpy()          # (M, 3, 3)

    k_full = np.concatenate([k_half, -k_half], axis=0)  # (2M, 3)
    E_full = np.stack(
        [np.concatenate([Ep, Ep], axis=0), np.concatenate([Ex, Ex], axis=0)],
        axis=1,
    )  # (2M, 2, 3, 3)
    k2_full = (k_full**2).sum(axis=-1)
    k_to_s = {tuple(int(round(x)) for x in kv): s for s, kv in enumerate(k_full)}

    kt_arr = np.arange(Nt, dtype=np.float64)
    kt2 = 4.0 * np.sin(math.pi * kt_arr / float(Nt)) ** 2
    D_tilde = 1.0 / (kt2[:, None] + k2_full[None, :])  # (Nt, 2M)
    cos_mat = np.cos(2.0 * math.pi * np.outer(np.arange(Nt), kt_arr) / float(Nt))
    D_time = (cos_mat @ D_tilde) / float(Nt)  # (Nt, 2M)
    D0 = D_time[0]
    D1 = D_time[1]

    N_c = 4 * M
    k_X = np.repeat(k_full, 2, axis=0)
    k2_X = np.repeat(k2_full, 2)
    E_X = E_full.reshape(N_c, 3, 3)
    D0_X = np.repeat(D0, 2)
    D1_X = np.repeat(D1, 2)
    bar_X = np.array(
        [2 * ((s + M) % (2 * M)) + p for s in range(2 * M) for p in range(2)],
        dtype=np.int64,
    )

    G1_X = 0.5j * _ch_batch_np(k_X, E_X)  # (4M, 3, 3, 3)

    # 1. Curved SL(3,R)/SO(3) kinetic quartic tadpole Sigma_kin(kt, m, p, p')
    Sigma_kin_A = np.zeros((M, 2, 2), dtype=np.float64)
    Sigma_kin_B = np.zeros((M, 2, 2), dtype=np.float64)
    for m in range(M):
        for p in range(2):
            cp = E_full[m, p][None] @ E_X - E_X @ E_full[m, p][None]
            for pp in range(2):
                cpp = E_full[m, pp][None] @ E_X - E_X @ E_full[m, pp][None]
                tr_v = np.einsum("xij,xij->x", cp, cpp)
                Sigma_kin_A[m, p, pp] = (1.0 / 6.0) * np.dot(tr_v, D0_X)
                Sigma_kin_B[m, p, pp] = (1.0 / 6.0) * np.dot(tr_v, D1_X)
    cos_kt = np.cos(2.0 * math.pi * kt_arr / float(Nt))
    Sigma_kin = Sigma_kin_A[None] - cos_kt[:, None, None, None] * Sigma_kin_B[None]

    # 2. Lichnerowicz exchange quartic tadpole Sigma_lich(m, p, p')
    Sigma_lich_c = np.zeros((M, 2, 2), dtype=np.complex128)
    for m in range(M):
        s_bar = m + M
        valid = np.array([(C // 2) != m for C in range(N_c)], dtype=bool)
        kC = k_X[valid]
        EC = E_X[valid]
        G1C = G1_X[valid]
        k2C = k2_X[valid]
        D0C = D0_X[valid]
        denom = ((kC - k_full[m][None]) ** 2).sum(axis=-1)
        R2_mat = np.zeros((2, kC.shape[0]), dtype=np.complex128)
        for p in range(2):
            kA = np.broadcast_to(k_full[s_bar], kC.shape)
            EA = np.broadcast_to(E_full[s_bar, p], EC.shape)
            G1A = np.broadcast_to(G1_X[2 * s_bar + p], G1C.shape)
            g2_ab, _ = _g2_and_c2_batch_np(kA, EA, kC, EC, G1C)
            g2_ba, _ = _g2_and_c2_batch_np(kC, EC, kA, EA, G1A)
            ktot = kA + kC
            tr_EAEC = np.einsum("xij,xij->x", EA, EC)
            r_ab = (
                1j * np.einsum("xk,xkii->x", ktot, g2_ab)
                - 0.5 * k2C * tr_EAEC
                - np.einsum("xkjl,xljk->x", G1A, G1C)
            )
            r_ba = (
                1j * np.einsum("xk,xkii->x", ktot, g2_ba)
                - 0.5 * k2_full[s_bar] * tr_EAEC
                - np.einsum("xkjl,xljk->x", G1C, G1A)
            )
            R2_mat[p] = 0.5 * (r_ab + r_ba)
        w = 2.0 * D0C / denom
        Sigma_lich_c[m] = np.einsum("x,px,qx->pq", w, R2_mat, R2_mat.conj())

    # 3. Spatial cubic Einstein-Hilbert sunset Sigma_sunset(kt, m, p, p')
    Sigma_sunset_c = np.zeros((Nt, M, 2, 2), dtype=np.complex128)
    perms3 = list(itertools.permutations(range(3)))
    for m in range(M):
        s_bar = m + M
        km_tup = tuple(int(round(x)) for x in k_full[m])
        pairs = []
        for sC in range(2 * M):
            kD_tup = tuple(km_tup[i] - int(round(k_full[sC, i])) for i in range(3))
            if kD_tup in k_to_s:
                sD = k_to_s[kD_tup]
                for pC in range(2):
                    for pD in range(2):
                        pairs.append((2 * sC + pC, 2 * sD + pD, sC, sD))
        if not pairs:
            continue
        idxC = np.array([x[0] for x in pairs], dtype=np.int64)
        idxD = np.array([x[1] for x in pairs], dtype=np.int64)
        sC_arr = np.array([x[2] for x in pairs], dtype=np.int64)
        sD_arr = np.array([x[3] for x in pairs], dtype=np.int64)
        n_p = len(pairs)
        conv_kt = np.fft.fft(D_time[:, sC_arr] * D_time[:, sD_arr], axis=0).real
        V3_mat = np.zeros((2, n_p), dtype=np.complex128)
        for p in range(2):
            idxA = np.full(n_p, 2 * s_bar + p, dtype=np.int64)
            slot_idx = [idxA, idxC, idxD]
            g2_sl = {}
            for i in range(3):
                for j in range(3):
                    if i == j:
                        continue
                    ii, jj = slot_idx[i], slot_idx[j]
                    g2_sl[(i, j)], _ = _g2_and_c2_batch_np(k_X[ii], E_X[ii], k_X[jj], E_X[jj], G1_X[jj])
            val = np.zeros(n_p, dtype=np.complex128)
            for a, b, c in perms3:
                ia, ib, ic = slot_idx[a], slot_idx[b], slot_idx[c]
                val += (
                    2.0 * np.einsum("xkil,xlik->x", G1_X[ia], g2_sl[(b, c)])
                    - np.einsum("xij,xkil,xljk->x", E_X[ia], G1_X[ib], G1_X[ic])
                )
            V3_mat[p] = -2.0 * val
        Sigma_sunset_c[:, m] = -0.5 * np.einsum("tx,px,qx->tpq", conv_kt, V3_mat, V3_mat.conj())

    # 4. Spatial quartic Einstein-Hilbert curvature tadpole Sigma_curv(m, p, p')
    Sigma_curv_c = np.zeros((M, 2, 2), dtype=np.complex128)
    perms4 = list(itertools.permutations(range(4)))
    idxC_all = np.arange(N_c, dtype=np.int64)
    idxCb_all = bar_X
    for m in range(M):
        s_bar = m + M
        for p in range(2):
            for pp in range(2):
                idxA = np.full(N_c, 2 * s_bar + p, dtype=np.int64)
                idxB = np.full(N_c, 2 * m + pp, dtype=np.int64)
                slot_idx = [idxA, idxB, idxC_all, idxCb_all]
                g2_sl = {}
                c2_sl = {}
                E_pair = {}
                for i in range(4):
                    for j in range(4):
                        if i == j:
                            continue
                        ii, jj = slot_idx[i], slot_idx[j]
                        g2_sl[(i, j)], c2_sl[(i, j)] = _g2_and_c2_batch_np(
                            k_X[ii], E_X[ii], k_X[jj], E_X[jj], G1_X[jj]
                        )
                        E_pair[(i, j)] = E_X[ii] @ E_X[jj]
                val = np.zeros(N_c, dtype=np.complex128)
                for a, b, c, d in perms4:
                    ia, ib, ic, id_ = slot_idx[a], slot_idx[b], slot_idx[c], slot_idx[d]
                    Ebc = E_pair[(b, c)]
                    Ebcd = Ebc @ E_X[id_]
                    k_bcd = k_X[ib] + k_X[ic] + k_X[id_]
                    C3_bcd = 1j * _ch_batch_np(k_bcd, Ebcd)
                    G3_bcd = (
                        0.5 * np.einsum("xkm,xmil->xkil", Ebc, G1_X[id_])
                        - 0.25 * np.einsum("xkm,xmil->xkil", E_X[ib], c2_sl[(c, d)])
                        + (1.0 / 12.0) * C3_bcd
                    )
                    val += (
                        2.0 * np.einsum("xkil,xlik->x", G1_X[ia], G3_bcd)
                        + np.einsum("xkil,xlik->x", g2_sl[(a, b)], g2_sl[(c, d)])
                        - 2.0 * np.einsum("xij,xkil,xljk->x", E_X[ia], G1_X[ib], g2_sl[(c, d)])
                        + 0.5 * np.einsum("xij,xkil,xljk->x", E_pair[(a, b)], G1_X[ic], G1_X[id_])
                    )
                Sigma_curv_c[m, p, pp] = 0.5 * np.dot(-2.0 * val, D0_X)

    max_imag = {
        "curv": float(np.abs(Sigma_curv_c.imag).max()),
        "lich": float(np.abs(Sigma_lich_c.imag).max()),
        "sunset": float(np.abs(Sigma_sunset_c.imag).max()),
    }
    assert max(max_imag.values()) < 1e-11, f"Nonzero imaginary self-energy: {max_imag}"

    Sigma_curv = Sigma_curv_c.real
    Sigma_lich = Sigma_lich_c.real
    Sigma_sunset = Sigma_sunset_c.real
    Sigma_total = Sigma_kin + Sigma_lich[None] + Sigma_curv[None] + Sigma_sunset

    # Organize per-shell predictions
    k2_half = k2_full[:M]
    k2_ints = np.rint(k2_half).astype(int)
    shells = sorted(set(int(x) for x in k2_ints))

    D_tilde_half = D_tilde[:, :M]
    D_time_half = D_time[:, :M]

    components_map = {
        "curv_tadpole": np.broadcast_to(Sigma_curv[None], Sigma_total.shape),
        "lich_tadpole": np.broadcast_to(Sigma_lich[None], Sigma_total.shape),
        "kin_tadpole": Sigma_kin,
        "V3_sunset": Sigma_sunset,
        "total": Sigma_total,
        "ablation_no_sunset": Sigma_total - Sigma_sunset,
        "ablation_no_kin": Sigma_total - Sigma_kin,
        "ablation_no_lich": Sigma_total - Sigma_lich[None],
    }

    per_shell: dict[str, Any] = {}
    all_mode_dG0_by_comp: dict[str, float] = {}
    for comp_name, S_comp in components_map.items():
        # Average over all M wavevectors (and 2 polarizations) at dt=0
        sig_tr = 0.5 * (S_comp[:, :, 0, 0] + S_comp[:, :, 1, 1])  # (Nt, M)
        dG_kt_all = -(D_tilde_half**2) * sig_tr
        dG_t_all = np.fft.ifft(dG_kt_all, axis=0).real
        all_mode_dG0_by_comp[comp_name] = float(dG_t_all[0].mean())

    for k2_val in shells:
        mask = k2_ints == k2_val
        idxs = np.where(mask)[0]
        G_free_sh = D_time_half[:, idxs].mean(axis=1)
        D_t_sh = D_tilde_half[:, idxs]  # (Nt, M_sh)
        sh_dict: dict[str, Any] = {
            "k2": int(k2_val),
            "k_norm": float(math.sqrt(k2_val)),
            "multiplicity_pairs": int(len(idxs)),
            "n_real_modes": int(4 * len(idxs)),
            "omega_cont": float(math.sqrt(k2_val)),
            "omega_free_lat": float(2.0 * math.asinh(0.5 * math.sqrt(k2_val))),
            "G_free": [float(x) for x in G_free_sh],
            "Sigma_kt0_by_component": {},
            "dG_over_k2_by_component": {},
        }
        for comp_name, S_comp in components_map.items():
            S_sh = S_comp[:, idxs]  # (Nt, M_sh, 2, 2)
            sig_diag = 0.5 * (S_sh[:, :, 0, 0] + S_sh[:, :, 1, 1])  # (Nt, M_sh)
            dG_kt = -(D_t_sh**2) * sig_diag
            dG_time = np.fft.ifft(dG_kt.mean(axis=1)).real
            sh_dict["Sigma_kt0_by_component"][comp_name] = float(sig_diag[0].mean())
            sh_dict["dG_over_k2_by_component"][comp_name] = [float(x) for x in dG_time]
        per_shell[str(k2_val)] = sh_dict

    return {
        "config": {"Nt": Nt, "k_max": eng.k_max, "L": eng.L, "M_pairs": M, "n_dof": eng.n_dof},
        "elapsed_seconds": round(time.monotonic() - t0, 4),
        "max_imag_residuals": max_imag,
        "shells": shells,
        "all_mode_G0_free": float(D_time_half[0].mean()),
        "all_mode_dG0_over_k2_by_component": all_mode_dG0_by_comp,
        "per_shell": per_shell,
        "_arrays": {
            "Sigma_curv": Sigma_curv,
            "Sigma_lich": Sigma_lich,
            "Sigma_kin": Sigma_kin,
            "Sigma_sunset": Sigma_sunset,
            "Sigma_total": Sigma_total,
            "D_tilde_half": D_tilde_half,
            "D_time_half": D_time_half,
            "k2_ints": k2_ints,
        },
    }


def predict_correlator_at_kappa(oneloop: dict[str, Any], kappa: float) -> dict[str, Any]:
    """Compute both strict O(kappa^2) and 1PI Dyson-resummed correlators & effective masses."""
    arr = oneloop["_arrays"]
    Sigma_total = arr["Sigma_total"]  # (Nt, M, 2, 2)
    D_tilde = arr["D_tilde_half"]     # (Nt, M)
    D_time = arr["D_time_half"]       # (Nt, M)
    k2_ints = arr["k2_ints"]
    Nt, M = D_tilde.shape
    M_free = 1.0 / D_tilde

    # Dyson-resummed 2x2 matrix inversion at every (kt, m)
    G_dyson_kt = np.zeros((Nt, M), dtype=np.float64)
    for kt in range(Nt):
        for m in range(M):
            mat = M_free[kt, m] * np.eye(2) + (kappa**2) * Sigma_total[kt, m]
            inv_m = np.linalg.inv(mat)
            G_dyson_kt[kt, m] = 0.5 * (inv_m[0, 0] + inv_m[1, 1])
    G_dyson_time = np.fft.ifft(G_dyson_kt, axis=0).real

    sig_tr = 0.5 * (Sigma_total[:, :, 0, 0] + Sigma_total[:, :, 1, 1])
    dG_strict_time = np.fft.ifft(-(D_tilde**2) * sig_tr, axis=0).real
    G_strict_time = D_time + (kappa**2) * dG_strict_time

    per_shell: dict[str, Any] = {}
    for k2_val in oneloop["shells"]:
        idxs = np.where(k2_ints == k2_val)[0]
        Gf = D_time[:, idxs].mean(axis=1)
        Gs = G_strict_time[:, idxs].mean(axis=1)
        Gd = G_dyson_time[:, idxs].mean(axis=1)
        dG_dyson_over_k2 = ((Gd - Gf) / (kappa**2)).tolist() if kappa > 0.0 else [0.0] * Nt
        per_shell[str(k2_val)] = {
            "G_free": [float(x) for x in Gf],
            "G_strict_1loop": [float(x) for x in Gs],
            "G_dyson_1loop": [float(x) for x in Gd],
            "dG_strict_over_k2": [float(x) for x in dG_strict_time[:, idxs].mean(axis=1)],
            "dG_dyson_over_k2": [float(x) for x in dG_dyson_over_k2],
            "omega_free_lat": float(2.0 * math.asinh(0.5 * math.sqrt(k2_val))),
            "omega_strict_dt01": float(solve_periodic_cosh_mass(Gs[1] / Gs[0], 0, Nt)),
            "omega_dyson_dt01": float(solve_periodic_cosh_mass(Gd[1] / Gd[0], 0, Nt)),
            "omega_dyson_dt12": float(solve_periodic_cosh_mass(Gd[2] / Gd[1], 1, Nt)),
        }

    return {
        "kappa": float(kappa),
        "all_mode_G0_free": float(D_time[0].mean()),
        "all_mode_G0_strict_1loop": float(G_strict_time[0].mean()),
        "all_mode_G0_dyson_1loop": float(G_dyson_time[0].mean()),
        "all_mode_dG0_strict_over_k2": float(dG_strict_time[0].mean()),
        "all_mode_dG0_dyson_over_k2": (
            float((G_dyson_time[0].mean() - D_time[0].mean()) / (kappa**2)) if kappa > 0.0 else 0.0
        ),
        "per_shell": per_shell,
    }


def verify_oneloop_against_direct_autograd(Nt: int = 4, k_max: int = 1, L: int = 6) -> dict[str, Any]:
    """Independent ground-truth verification of all four 1-loop self-energy diagrams
    against exact torch.autograd Hessians directly on `RedTTHMCEngine`."""
    t0 = time.monotonic()
    bridge = _load_bridge_module()
    eng = bridge.RedTTHMCEngine(
        Nt=Nt, k_max=k_max, L=L, kappa=1.0, w0=0.5, kinetic_order=1,
        use_confining_completion=False, device="cpu",
    )
    ol = compute_exact_oneloop_self_energy(eng)
    arr = ol["_arrays"]
    M = eng.M
    n_slice = 4 * M
    D_time_real = np.repeat(arr["D_time_half"], 4, axis=1)  # (Nt, 4M)
    D0_real = D_time_real[0]

    def expand_block(Sig_m22: np.ndarray) -> np.ndarray:
        out = np.zeros((n_slice, n_slice), dtype=np.float64)
        for m in range(M):
            for p in range(2):
                for pp in range(2):
                    for r in range(2):
                        out[4 * m + 2 * p + r, 4 * m + 2 * pp + r] = Sig_m22[m, p, pp]
        return out

    eng_curv = bridge.RedTTHMCEngine(
        Nt=1, k_max=k_max, L=L, kappa=1.0, use_confining_completion=False,
        include_v3=False, include_v4_curv=True, include_v4_lich=False, kinetic_order=0,
    )
    eng_lich = bridge.RedTTHMCEngine(
        Nt=1, k_max=k_max, L=L, kappa=1.0, use_confining_completion=False,
        include_v3=False, include_v4_curv=False, include_v4_lich=True, kinetic_order=0,
    )
    eng_v3 = bridge.RedTTHMCEngine(
        Nt=1, k_max=k_max, L=L, kappa=1.0, use_confining_completion=False,
        include_v3=True, include_v4_curv=False, include_v4_lich=False, kinetic_order=0,
    )
    eng_kin = bridge.RedTTHMCEngine(
        Nt=Nt, k_max=k_max, L=L, kappa=1.0, use_confining_completion=False,
        include_v3=False, include_v4_curv=False, include_v4_lich=False, kinetic_order=1,
    )

    def exact_hessian_tadpole(eng_sub, key: str) -> np.ndarray:
        Sig = np.zeros((n_slice, n_slice), dtype=np.float64)
        def fn(x_vec: torch.Tensor) -> torch.Tensor:
            return eng_sub.action_components(x_vec.reshape(1, 1, M, 2, 2))[key][0]
        for g in range(n_slice):
            eg = torch.zeros(n_slice, dtype=torch.float64)
            eg[g] = 1.0
            Sig += D0_real[g] * torch.autograd.functional.hessian(fn, eg).numpy()
        return Sig

    Sig_curv_auto = exact_hessian_tadpole(eng_curv, "V4_sum")
    Sig_lich_auto = exact_hessian_tadpole(eng_lich, "V4_lich_sum")

    Lam3 = np.zeros((n_slice, n_slice, n_slice), dtype=np.float64)
    def fn_v3(x_vec: torch.Tensor) -> torch.Tensor:
        return eng_v3.action_components(x_vec.reshape(1, 1, M, 2, 2))["V3_sum"][0]
    for g in range(n_slice):
        eg = torch.zeros(n_slice, dtype=torch.float64)
        eg[g] = 1.0
        Lam3[:, :, g] = torch.autograd.functional.hessian(fn_v3, eg).numpy()

    J_tad = 0.5 * np.einsum("abb,b->a", Lam3, D0_real)
    Sig_sun_auto = np.zeros((Nt, n_slice, n_slice), dtype=np.float64)
    for dt in range(Nt):
        W_dt = np.einsum("abg,cbg,b,g->ac", Lam3, Lam3, D_time_real[dt], D_time_real[dt])
        for kt in range(Nt):
            Sig_sun_auto[kt] += -0.5 * math.cos(2.0 * math.pi * kt * dt / float(Nt)) * W_dt

    def fn_t4_bond(x_vec: torch.Tensor, y_vec: torch.Tensor) -> torch.Tensor:
        u = torch.zeros((1, Nt, M, 2, 2), dtype=torch.float64)
        u[0, 0] = x_vec.reshape(M, 2, 2)
        u[0, 1] = y_vec.reshape(M, 2, 2)
        c = eng_kin.action_components(u)
        return (c["S_kin"] - c["S_kin_quad"])[0]

    A_kin_auto = np.zeros((n_slice, n_slice), dtype=np.float64)
    B_kin_auto = np.zeros((n_slice, n_slice), dtype=np.float64)
    z0 = torch.zeros(n_slice, dtype=torch.float64)
    for g in range(n_slice):
        eg = torch.zeros(n_slice, dtype=torch.float64)
        eg[g] = 1.0
        H_yy = torch.autograd.functional.hessian(lambda y: fn_t4_bond(eg, y), z0).numpy()
        A_kin_auto += 2.0 * H_yy * D0_real[g]
        B_kin_auto += 2.0 * H_yy * D_time_real[1, g]

    err_curv = float(np.abs(Sig_curv_auto - expand_block(arr["Sigma_curv"])).max())
    err_lich = float(np.abs(Sig_lich_auto - expand_block(arr["Sigma_lich"])).max())
    err_sun = float(max(np.abs(Sig_sun_auto[kt] - expand_block(arr["Sigma_sunset"][kt])).max() for kt in range(Nt)))
    err_kin = float(
        max(
            np.abs(
                (A_kin_auto - math.cos(2.0 * math.pi * kt / float(Nt)) * B_kin_auto)
                - expand_block(arr["Sigma_kin"][kt])
            ).max()
            for kt in range(Nt)
        )
    )
    v3_tad_max = float(np.abs(J_tad).max())

    # Independent third cross-check: direct Gaussian-ensemble connected Wick contraction
    # using antithetic variates (u and -u kill all odd-order noise!) to check exact signs & factors
    # of Delta G = -<u_a u_b S_4>_{0,conn} + (1/2)<u_a u_b S_3^2>_{0,conn} directly on RedTTHMCEngine!
    rng_t = torch.Generator().manual_seed(20261129)
    n_mc = 4000
    xi = torch.randn((n_mc, Nt, M, 2, 2), dtype=torch.float64, generator=rng_t)
    u_mc = eng.apply_M_power(xi, -0.5)
    with torch.no_grad():
        c_mc = eng.action_components(u_mc)
        S3_mc = c_mc["V3_sum"].numpy()
        S4_mc = (c_mc["V4_sum"] + (c_mc["S_kin"] - c_mc["S_kin_quad"])).numpy()
        O_mc = u_mc.square().mean(dim=(1, 2, 3, 4)).numpy()  # all-mode dt=0 observable
    # Exact connected estimator: -Cov(O, S4) + 0.5 * Cov(O, S3^2) (since <S3>=0!)
    O_c = O_mc - O_mc.mean()
    mc_term_S4 = -float(np.mean(O_c * (S4_mc - S4_mc.mean())))
    mc_term_S3 = +0.5 * float(np.mean(O_c * (S3_mc**2 - np.mean(S3_mc**2))))
    mc_total = mc_term_S4 + mc_term_S3
    # Standard error of connected estimator via 20 blocks
    blk = 20
    bsz = n_mc // blk
    blk_vals = []
    for bi in range(blk):
        sl = slice(bi * bsz, (bi + 1) * bsz)
        ob = O_mc[sl] - O_mc[sl].mean()
        t4 = -float(np.mean(ob * (S4_mc[sl] - S4_mc[sl].mean())))
        t3 = +0.5 * float(np.mean(ob * (S3_mc[sl] ** 2 - np.mean(S3_mc[sl] ** 2))))
        blk_vals.append(t4 + t3)
    mc_se = float(np.std(blk_vals, ddof=1) / math.sqrt(blk))
    exact_all_dG0 = ol["all_mode_dG0_over_k2_by_component"]["total"]
    mc_z = abs(mc_total - exact_all_dG0) / max(mc_se, 1e-12)

    return {
        "lattice": {"Nt": Nt, "k_max": k_max, "L": L, "n_slice": n_slice},
        "elapsed_seconds": round(time.monotonic() - t0, 4),
        "max_abs_err_curv_tadpole": err_curv,
        "max_abs_err_lich_tadpole": err_lich,
        "max_abs_err_sunset": err_sun,
        "max_abs_err_kin_tadpole": err_kin,
        "v3_tadpole_vector_max_abs": v3_tad_max,
        "norms": {
            "curv": float(np.abs(Sig_curv_auto).max()),
            "lich": float(np.abs(Sig_lich_auto).max()),
            "sunset": float(np.abs(Sig_sun_auto).max()),
            "kin": float(np.abs(A_kin_auto).max()),
        },
        "gaussian_connected_wick_check": {
            "n_samples": n_mc,
            "exact_all_mode_dG0_over_k2": exact_all_dG0,
            "mc_connected_dG0_over_k2": mc_total,
            "mc_se": mc_se,
            "z_score": mc_z,
            "mc_S4_part": mc_term_S4,
            "mc_S3_part": mc_term_S3,
            "exact_S4_part": (
                ol["all_mode_dG0_over_k2_by_component"]["curv_tadpole"]
                + ol["all_mode_dG0_over_k2_by_component"]["lich_tadpole"]
                + ol["all_mode_dG0_over_k2_by_component"]["kin_tadpole"]
            ),
            "exact_S3_part": ol["all_mode_dG0_over_k2_by_component"]["V3_sunset"],
        },
        "all_exact_checks_passed": bool(
            err_curv < 1e-12 and err_lich < 1e-13 and err_sun < 1e-12 and err_kin < 1e-13 and v3_tad_max < 1e-14
        ),
    }


# =============================================================================
# 2. Euclidean Reflection Positivity, Dispersion & Statistical Analysis
# =============================================================================
def _integrated_autocorr_time(series_2d: np.ndarray) -> float:
    """Madras-Sokal automatic-windowed integrated autocorrelation time across (n_meas, n_chains)."""
    n_meas, n_chains = series_2d.shape
    if n_meas < 8:
        return 1.0
    mean_all = series_2d.mean()
    x = series_2d - mean_all
    c0 = float(np.mean(x * x))
    if c0 <= 1e-30:
        return 1.0
    max_lag = min(n_meas // 3, 80)
    tau_int = 0.5
    for lag in range(1, max_lag + 1):
        rho = float(np.mean(x[:-lag] * x[lag:])) / c0
        if rho <= 0.0:
            break
        tau_int += rho
        if lag >= 5.0 * tau_int:
            break
    return max(0.5, float(tau_int))


def _split_rhat(series_2d: np.ndarray) -> float:
    """Split Gelman-Rubin R-hat across (n_meas, n_chains)."""
    n_meas, n_chains = series_2d.shape
    half = n_meas // 2
    if half < 2 or n_chains < 2:
        return 1.0
    split = np.concatenate([series_2d[:half].T, series_2d[half : 2 * half].T], axis=0)
    means = split.mean(axis=1)
    vars_ = split.var(axis=1, ddof=1)
    W = float(vars_.mean())
    B = float(half * means.var(ddof=1))
    if W <= 1e-30:
        return float("inf") if B > 1e-30 else 1.0
    var_hat = ((half - 1.0) / half) * W + (1.0 / half) * B
    return float(math.sqrt(max(1.0, var_hat / W)))


def _jackknife_mean_se(chain_vals: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Leave-one-chain-out jackknife mean and standard error for arbitrary estimator over chains.

    chain_vals: shape (n_chains, ...) where axis 0 indexes independent Markov chains.
    """
    C = chain_vals.shape[0]
    mean = chain_vals.mean(axis=0)
    if C < 2:
        return mean, np.zeros_like(mean)
    se = chain_vals.std(axis=0, ddof=1) / math.sqrt(float(C))
    return mean, se


def _build_os_matrices(C: np.ndarray) -> dict[str, np.ndarray]:
    """Build exact periodic Euclidean reflection-positivity matrices from correlator C(0..Nt-1).

    On a periodic circle of even length Nt = 2T:
      - H_site (T+1 x T+1): H_site[i, j] = C((i + j) % Nt), i, j = 0..T
        (site-reflection across tau=0 and tau=T; proven PSD for nearest-neighbor symmetric S_redTT_HMC!)
      - H_link (T x T):     H_link[i, j] = C((i + j + 1) % Nt), i, j = 0..T-1
        (link-reflection across link (-1, 0) and (T-1, T); tests positive transfer operator T >= 0!)
      - M_toeplitz (Nt x Nt): M_toeplitz[i, j] = C((i - j) % Nt)
        (Euclidean Schwinger covariance matrix; eigenvalues = power spectrum >= 0)
    Also extracts the well-resolved low-lag 4x4 subblocks H_site_4x4 and H_link_4x4.
    """
    Nt = len(C)
    T = Nt // 2
    idx_s = np.arange(T + 1)
    H_site = C[(idx_s[:, None] + idx_s[None, :]) % Nt]
    idx_l = np.arange(T)
    H_link = C[(idx_l[:, None] + idx_l[None, :] + 1) % Nt]
    idx_t = np.arange(Nt)
    M_toep = C[(idx_t[:, None] - idx_t[None, :]) % Nt]
    sub = min(4, T)
    H_site_sub = H_site[:sub, :sub]
    H_link_sub = H_link[:sub, :sub]
    return {
        "H_site": 0.5 * (H_site + H_site.T),
        "H_link": 0.5 * (H_link + H_link.T),
        "M_toeplitz": 0.5 * (M_toep + M_toep.T),
        "H_site_sub": 0.5 * (H_site_sub + H_site_sub.T),
        "H_link_sub": 0.5 * (H_link_sub + H_link_sub.T),
    }


def analyze_reflection_positivity_and_tampers(
    C_chains: np.ndarray,
    C_raw_asym_chains: np.ndarray | None = None,
) -> dict[str, Any]:
    """Compute jackknife-certified eigenvalue spectra of OS Hankel & Schwinger matrices,
    plus negative tamper controls (wrong-sign ghost, broken time-reflection / wrong-sign lag-1).

    C_chains: shape (n_chains, Nt) time-reflection-symmetrized chain mean correlators.
    """
    n_chains, Nt = C_chains.shape
    C_mean = C_chains.mean(axis=0)
    mats = _build_os_matrices(C_mean)

    # Leave-one-chain-out jackknife for every eigenvalue of every matrix!
    summary: dict[str, Any] = {}
    for name, mat in mats.items():
        evals_full = np.linalg.eigvalsh(mat)
        jk_evals = np.zeros((n_chains, len(evals_full)), dtype=np.float64)
        for c in range(n_chains):
            C_loo = (C_chains.sum(axis=0) - C_chains[c]) / float(n_chains - 1)
            jk_evals[c] = np.linalg.eigvalsh(_build_os_matrices(C_loo)[name])
        jk_mean = jk_evals.mean(axis=0)
        jk_se = np.sqrt(((n_chains - 1.0) / float(n_chains)) * np.sum((jk_evals - jk_mean) ** 2, axis=0))
        lmin = float(evals_full[0])
        lmin_se = float(jk_se[0])
        z_below_zero = float(-lmin / lmin_se) if (lmin < 0.0 and lmin_se > 0.0) else 0.0
        summary[name] = {
            "dim": int(len(evals_full)),
            "eigenvalues": [float(x) for x in evals_full],
            "eigenvalues_jk_se": [float(x) for x in jk_se],
            "lambda_min": lmin,
            "lambda_min_se": lmin_se,
            "lambda_max": float(evals_full[-1]),
            "psd_within_3sigma": bool(lmin >= -3.0 * max(lmin_se, 1e-14)),
            "strictly_positive": bool(lmin > 0.0),
            "z_below_zero": z_below_zero,
        }

    # Check direct time-reflection symmetry C(dt) == C(Nt - dt) on unsymmetrized correlator if provided
    time_refl_asym_max_z = 0.0
    if C_raw_asym_chains is not None:
        diffs = C_raw_asym_chains[:, 1 : Nt // 2] - C_raw_asym_chains[:, Nt - 1 : Nt // 2 : -1]
        dm, dse = _jackknife_mean_se(diffs)
        z_arr = np.abs(dm) / np.maximum(dse, 1e-15)
        time_refl_asym_max_z = float(z_arr.max())

    # Negative tamper controls (applied to the EXACT same chain ensemble C_chains!)
    T = Nt // 2
    dt_arr = np.arange(Nt, dtype=np.float64)
    kt_arr = np.arange(Nt, dtype=np.float64)
    kt2 = 4.0 * np.sin(math.pi * kt_arr / float(Nt)) ** 2

    # Tamper 1a: Wrong-sign heavy ghost subtraction preserving C(0) > C(1) > C(2) > 0
    # (monotonically decaying positive correlator that violates OS reflection positivity!)
    omega_g = 2.5
    g_ghost = np.cosh(omega_g * (dt_arr - T)) / np.cosh(omega_g * T)
    g_ghost = g_ghost * C_mean[0]
    C_ghost_chains = C_chains - 0.65 * g_ghost[None, :]
    evals_ghost_full = np.linalg.eigvalsh(_build_os_matrices(C_ghost_chains.mean(axis=0))["H_site_sub"])
    jk_ghost = np.array([
        np.linalg.eigvalsh(
            _build_os_matrices((C_ghost_chains.sum(axis=0) - C_ghost_chains[c]) / float(n_chains - 1))["H_site_sub"]
        )[0]
        for c in range(n_chains)
    ])
    ghost_lmin = float(evals_ghost_full[0])
    ghost_se = float(math.sqrt(((n_chains - 1.0) / n_chains) * np.sum((jk_ghost - jk_ghost.mean()) ** 2)))
    ghost_z = float(-ghost_lmin / max(ghost_se, 1e-15))

    # Tamper 1b: Exact unit-residue Stelle higher-derivative gravity ghost:
    # C_Stelle(dt) = C(dt) - G_heavy(dt; M^2 = 3.0) = [1/p^2 - 1/(p^2 + M^2)]
    # Toeplitz covariance stays strictly positive definite while OS Hankel H_site goes negative!
    G_stelle_ghost = np.fft.ifft(1.0 / (kt2 + 1.0 + 3.0)).real
    C_stelle_chains = C_chains - G_stelle_ghost[None, :]
    mats_stelle = _build_os_matrices(C_stelle_chains.mean(axis=0))
    stelle_site_lmin = float(np.linalg.eigvalsh(mats_stelle["H_site_sub"])[0])
    stelle_toep_lmin = float(np.linalg.eigvalsh(mats_stelle["M_toeplitz"])[0])
    jk_stelle = np.array([
        np.linalg.eigvalsh(
            _build_os_matrices((C_stelle_chains.sum(axis=0) - C_stelle_chains[c]) / float(n_chains - 1))["H_site_sub"]
        )[0]
        for c in range(n_chains)
    ])
    stelle_se = float(math.sqrt(((n_chains - 1.0) / n_chains) * np.sum((jk_stelle - jk_stelle.mean()) ** 2)))
    stelle_z = float(-stelle_site_lmin / max(stelle_se, 1e-15))

    # Tamper 2: Wrong-sign lag-1 / alternating (-1)^dt unphysical kinetic tamper:
    # C_alt(dt) = C(dt) * (-1)^dt (breaks link-reflection positivity while Toeplitz stays PSD!)
    alt_sign = np.where((np.arange(Nt) % 2) == 0, 1.0, -1.0)
    C_alt_chains = C_chains * alt_sign[None, :]
    mats_alt = _build_os_matrices(C_alt_chains.mean(axis=0))
    alt_link_lmin = float(np.linalg.eigvalsh(mats_alt["H_link_sub"])[0])
    alt_toep_lmin = float(np.linalg.eigvalsh(mats_alt["M_toeplitz"])[0])
    jk_alt = np.array([
        np.linalg.eigvalsh(
            _build_os_matrices((C_alt_chains.sum(axis=0) - C_alt_chains[c]) / float(n_chains - 1))["H_link_sub"]
        )[0]
        for c in range(n_chains)
    ])
    alt_se = float(math.sqrt(((n_chains - 1.0) / n_chains) * np.sum((jk_alt - jk_alt.mean()) ** 2)))
    alt_z = float(-alt_link_lmin / max(alt_se, 1e-15))

    # Tamper 3: Broken time-reflection symmetry C(dt) != C(Nt - dt)
    C_broken = C_mean.copy()
    C_broken[1] *= 1.35
    C_broken[Nt - 1] *= 0.65
    broken_asym = float(abs(C_broken[1] - C_broken[Nt - 1]) / max(C_mean[1], 1e-12))
    # Also check anti-symmetric off-diagonal defect in raw Toeplitz M_ij = C((i-j)%Nt)
    idx_t = np.arange(Nt)
    M_broken = C_broken[(idx_t[:, None] - idx_t[None, :]) % Nt]
    broken_herm_defect = float(np.abs(M_broken - M_broken.T).max())

    return {
        "matrices": summary,
        "time_reflection_symmetry_max_z": time_refl_asym_max_z,
        "negative_tampers": {
            "wrong_sign_ghost_H_site_sub_lambda_min": ghost_lmin,
            "wrong_sign_ghost_se": ghost_se,
            "wrong_sign_ghost_z_below_zero": ghost_z,
            "wrong_sign_ghost_detected": bool(ghost_lmin < -5.0 * max(ghost_se, 1e-14)),
            "stelle_unit_ghost_H_site_sub_lambda_min": stelle_site_lmin,
            "stelle_unit_ghost_se": stelle_se,
            "stelle_unit_ghost_z_below_zero": stelle_z,
            "stelle_unit_ghost_M_toeplitz_lambda_min": stelle_toep_lmin,
            "stelle_unit_ghost_detected_3sigma": bool(stelle_site_lmin < -3.0 * max(stelle_se, 1e-14)),
            "alternating_sign_H_link_sub_lambda_min": alt_link_lmin,
            "alternating_sign_M_toeplitz_lambda_min": alt_toep_lmin,
            "alternating_sign_z_below_zero": alt_z,
            "alternating_sign_detected": bool(alt_link_lmin < -5.0 * max(alt_se, 1e-14)),
            "broken_time_reflection_rel_asym": broken_asym,
            "broken_time_reflection_matrix_defect": broken_herm_defect,
            "broken_time_reflection_detected": bool(broken_herm_defect > 0.01),
            "wrong_sign_dispersion_ratio_dt01": float(C_alt_chains.mean(axis=0)[1] / C_alt_chains.mean(axis=0)[0]),
            "wrong_sign_dispersion_rejected_nan": bool(
                math.isnan(solve_periodic_cosh_mass(float(C_alt_chains.mean(axis=0)[1] / C_alt_chains.mean(axis=0)[0]), 0, Nt))
            ),
        },
    }


def extract_dispersion_with_jackknife(
    G_chains_by_shell: dict[str, np.ndarray],
    oneloop_pred: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Extract periodic cosh effective-mass dispersion omega_eff(|k|) with chain jackknife SE."""
    out: dict[str, Any] = {}
    for k2_str, C_chains in G_chains_by_shell.items():
        k2_val = int(k2_str)
        n_chains, Nt = C_chains.shape
        C_mean = C_chains.mean(axis=0)
        w01 = solve_periodic_cosh_mass(float(C_mean[1] / C_mean[0]), 0, Nt)
        w12 = solve_periodic_cosh_mass(float(C_mean[2] / C_mean[1]), 1, Nt) if C_mean[1] > 0 and C_mean[2] > 0 else float("nan")
        jk01 = np.array([
            solve_periodic_cosh_mass(
                float(((C_chains.sum(axis=0) - C_chains[c]) / (n_chains - 1))[1]
                      / ((C_chains.sum(axis=0) - C_chains[c]) / (n_chains - 1))[0]),
                0, Nt,
            )
            for c in range(n_chains)
        ])
        jk01_se = (
            float(math.sqrt(((n_chains - 1.0) / n_chains) * np.sum((jk01 - jk01.mean()) ** 2)))
            if np.all(np.isfinite(jk01))
            else float("nan")
        )
        jk12 = np.array([
            solve_periodic_cosh_mass(
                float(((C_chains.sum(axis=0) - C_chains[c]) / (n_chains - 1))[2]
                      / ((C_chains.sum(axis=0) - C_chains[c]) / (n_chains - 1))[1]),
                1, Nt,
            )
            for c in range(n_chains)
        ])
        jk12_se = (
            float(math.sqrt(((n_chains - 1.0) / n_chains) * np.sum((jk12 - jk12.mean()) ** 2)))
            if np.all(np.isfinite(jk12))
            else float("nan")
        )
        entry: dict[str, Any] = {
            "k2": k2_val,
            "k_norm": float(math.sqrt(k2_val)),
            "omega_cont": float(math.sqrt(k2_val)),
            "omega_free_lat": float(2.0 * math.asinh(0.5 * math.sqrt(k2_val))),
            "omega_eff_dt01": float(w01),
            "omega_eff_dt01_se": float(jk01_se),
            "omega_eff_dt12": float(w12) if np.isfinite(w12) else None,
            "omega_eff_dt12_se": float(jk12_se) if np.isfinite(jk12_se) else None,
        }
        if oneloop_pred is not None and k2_str in oneloop_pred["per_shell"]:
            ps = oneloop_pred["per_shell"][k2_str]
            entry["omega_dyson_1loop_dt01"] = ps["omega_dyson_dt01"]
            entry["omega_strict_1loop_dt01"] = ps["omega_strict_dt01"]
            if np.isfinite(w01) and np.isfinite(jk01_se) and jk01_se > 0:
                entry["z_vs_dyson_1loop"] = float((w01 - ps["omega_dyson_dt01"]) / jk01_se)
                entry["z_vs_free_lat"] = float((w01 - entry["omega_free_lat"]) / jk01_se)
        out[k2_str] = entry
    return out


# =============================================================================
# 3. Multi-Shell Batched GPU/CPU FAHMC Ensemble Runner
# =============================================================================
def _summarize_ensemble_arrays(
    config: dict[str, Any],
    elapsed_seconds: float,
    S_hist: np.ndarray,
    dH_hist: np.ndarray,
    acc_hist: np.ndarray,
    sd_hist: np.ndarray,
    v3_hist: np.ndarray,
    v4l_hist: np.ndarray,
    min_damp_hist: np.ndarray,
    max_w_hist: np.ndarray,
    G_allmode0_hist: np.ndarray,
    G_shell1_0_hist: np.ndarray,
    G_chains_by_shell: dict[str, np.ndarray],
    G_origin_s1_chains: np.ndarray,
    S_ratio_min: float,
    return_chain_data: bool = False,
) -> dict[str, Any]:
    """Compute all jackknife, split-Rhat, autocorrelation, OS reflection positivity,
    and dispersion statistics from raw chain-indexed histories."""
    w0 = float(config["w0"])
    sd_mean, sd_se = _jackknife_mean_se(sd_hist.mean(axis=0))
    creutz_mean, creutz_se = _jackknife_mean_se(np.exp(-np.clip(dH_hist, -50.0, 50.0)).mean(axis=0))
    all0_mean, all0_se = _jackknife_mean_se(G_allmode0_hist.mean(axis=0))
    S_mean, S_se = _jackknife_mean_se(S_hist.mean(axis=0))

    per_shell_meas: dict[str, Any] = {}
    for k2_str, ch_arr in G_chains_by_shell.items():
        g_m, g_se = _jackknife_mean_se(ch_arr)
        per_shell_meas[k2_str] = {
            "G_mean": [float(x) for x in g_m],
            "G_se": [float(x) for x in g_se],
        }

    rp_shell1 = analyze_reflection_positivity_and_tampers(
        G_chains_by_shell["1"], C_raw_asym_chains=G_origin_s1_chains
    )
    rp_shell2 = (
        analyze_reflection_positivity_and_tampers(G_chains_by_shell["2"])
        if "2" in G_chains_by_shell
        else None
    )
    dispersion = extract_dispersion_with_jackknife(G_chains_by_shell, oneloop_pred=None)

    res: dict[str, Any] = {
        "config": config,
        "elapsed_seconds": round(float(elapsed_seconds), 4),
        "diagnostics": {
            "acceptance_rate": float(acc_hist.mean()),
            "mean_abs_dH": float(np.abs(dH_hist).mean()),
            "max_abs_dH": float(np.abs(dH_hist).max()),
            "creutz_exp_neg_dH": float(creutz_mean),
            "creutz_se": float(creutz_se),
            "schwinger_dyson_mean": float(sd_mean),
            "schwinger_dyson_se": float(sd_se),
            "action_mean": float(S_mean),
            "action_se": float(S_se),
            "action_split_rhat": _split_rhat(S_hist),
            "G_shell1_0_split_rhat": _split_rhat(G_shell1_0_hist),
            "tau_int_action": _integrated_autocorr_time(S_hist),
            "tau_int_G_shell1_0": _integrated_autocorr_time(G_shell1_0_hist),
            "min_S_over_S_quad": float(S_ratio_min),
            "strict_positivity_bound_satisfied": bool(S_ratio_min >= (1.0 - w0) - 1e-12),
            "mean_min_regulator_damping": float(min_damp_hist.mean()),
            "min_regulator_damping_ever": float(min_damp_hist.min()),
            "mean_max_abs_w": float(max_w_hist.mean()),
            "v3_rms": float(np.sqrt(np.mean(v3_hist**2))),
            "v4_lich_mean": float(v4l_hist.mean()),
        },
        "all_mode_G0_mean": float(all0_mean),
        "all_mode_G0_se": float(all0_se),
        "per_shell_measured": per_shell_meas,
        "reflection_positivity_shell1": rp_shell1,
        "reflection_positivity_shell2": rp_shell2,
        "dispersion": dispersion,
    }
    if return_chain_data:
        res["_chain_data"] = {
            "S_hist": S_hist,
            "dH_hist": dH_hist,
            "acc_hist": acc_hist,
            "sd_hist": sd_hist,
            "v3_hist": v3_hist,
            "v4l_hist": v4l_hist,
            "min_damp_hist": min_damp_hist,
            "max_w_hist": max_w_hist,
            "G_allmode0_hist": G_allmode0_hist,
            "G_shell1_0_hist": G_shell1_0_hist,
            "G_chains_by_shell": G_chains_by_shell,
            "G_origin_s1_chains": G_origin_s1_chains,
            "S_ratio_min": float(S_ratio_min),
        }
    return res


def merge_replica_ensembles(label: str, replicas: list[dict[str, Any]]) -> dict[str, Any]:
    """Exactly pool independent multi-chain GPU replicas along the independent chain axis."""
    assert len(replicas) >= 1
    base_cfg = dict(replicas[0]["config"])
    cds = [r["_chain_data"] for r in replicas]
    S_hist = np.concatenate([c["S_hist"] for c in cds], axis=1)
    dH_hist = np.concatenate([c["dH_hist"] for c in cds], axis=1)
    acc_hist = np.concatenate([c["acc_hist"] for c in cds], axis=1)
    sd_hist = np.concatenate([c["sd_hist"] for c in cds], axis=1)
    v3_hist = np.concatenate([c["v3_hist"] for c in cds], axis=1)
    v4l_hist = np.concatenate([c["v4l_hist"] for c in cds], axis=1)
    min_damp_hist = np.concatenate([c["min_damp_hist"] for c in cds], axis=1)
    max_w_hist = np.concatenate([c["max_w_hist"] for c in cds], axis=1)
    G_allmode0_hist = np.concatenate([c["G_allmode0_hist"] for c in cds], axis=1)
    G_shell1_0_hist = np.concatenate([c["G_shell1_0_hist"] for c in cds], axis=1)
    shells = list(cds[0]["G_chains_by_shell"].keys())
    G_chains_by_shell = {
        k: np.concatenate([c["G_chains_by_shell"][k] for c in cds], axis=0) for k in shells
    }
    G_origin_s1_chains = np.concatenate([c["G_origin_s1_chains"] for c in cds], axis=0)
    S_ratio_min = min(float(c["S_ratio_min"]) for c in cds)

    base_cfg["n_chains"] = int(S_hist.shape[1])
    base_cfg["n_replicas"] = len(replicas)
    base_cfg["replica_seeds"] = [int(r["config"]["seed"]) for r in replicas]
    base_cfg["replica_final_eps"] = [float(r["config"]["final_eps"]) for r in replicas]
    base_cfg["total_gpu_seconds"] = round(sum(float(r["elapsed_seconds"]) for r in replicas), 4)
    max_sec = max(float(r["elapsed_seconds"]) for r in replicas)

    merged = _summarize_ensemble_arrays(
        config=base_cfg,
        elapsed_seconds=max_sec,
        S_hist=S_hist,
        dH_hist=dH_hist,
        acc_hist=acc_hist,
        sd_hist=sd_hist,
        v3_hist=v3_hist,
        v4l_hist=v4l_hist,
        min_damp_hist=min_damp_hist,
        max_w_hist=max_w_hist,
        G_allmode0_hist=G_allmode0_hist,
        G_shell1_0_hist=G_shell1_0_hist,
        G_chains_by_shell=G_chains_by_shell,
        G_origin_s1_chains=G_origin_s1_chains,
        S_ratio_min=S_ratio_min,
        return_chain_data=False,
    )
    merged["label"] = label
    return merged


def run_observable_hmc_ensemble(
    Nt: int = 16,
    k_max: int = 2,
    L: int = 10,
    kappa: float = 0.05,
    w0: float = 0.50,
    n_chains: int = 32,
    n_warmup: int = 60,
    n_meas: int = 320,
    n_steps: int = 8,
    init_eps: float = 0.14,
    seed: int = 2026,
    device: str = "cpu",
    verbose: bool = True,
    return_chain_data: bool = False,
) -> dict[str, Any]:
    """Run batched multi-chain FAHMC on `S_redTT_HMC` measuring ALL spatial momentum
    shells with chain-level jackknife error bars, OS reflection positivity, and dispersion."""
    t0 = time.monotonic()
    bridge = _load_bridge_module()
    dev = torch.device(device)
    eng = bridge.RedTTHMCEngine(
        Nt=Nt, k_max=k_max, L=L, kappa=kappa, w0=w0, kinetic_order=6, device=dev
    )

    torch.manual_seed(seed)
    np.random.seed(seed)
    if dev.type == "cuda":
        torch.cuda.manual_seed_all(seed)

    # Identify all spatial momentum shells |k|^2
    k2_np = np.rint(eng.k2.detach().cpu().numpy()).astype(int)
    shells = sorted(set(int(x) for x in k2_np))
    shell_indices = {
        k2_val: torch.tensor(np.where(k2_np == k2_val)[0], dtype=torch.long, device=dev)
        for k2_val in shells
    }

    # Overdispersed warm/cool starts from exact M_free^{-1/2}
    u_raw = torch.randn((n_chains, Nt, eng.M, 2, 2), dtype=torch.float64, device=dev)
    u = eng.apply_M_power(u_raw, -0.5)
    n_hot = n_chains // 2
    if n_hot > 0:
        u[:n_hot] *= 1.15
        u[n_hot:] *= 0.85

    S_cur, g_cur = eng.action_and_grad(u)
    eps = float(init_eps)
    warm_acc: list[float] = []

    S_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    dH_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    acc_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    sd_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    v3_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    v4l_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    min_damp_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    max_w_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    G_allmode0_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    G_shell1_0_hist = np.zeros((n_meas, n_chains), dtype=np.float64)

    # Accumulate chain-level sums of temporal correlators for every shell: (n_chains, Nt)
    G_shell_chain_sum = {k2_val: np.zeros((n_chains, Nt), dtype=np.float64) for k2_val in shells}
    # Also accumulate raw non-periodic-symmetrized shell-1 lag correlator directly from u(tau)*u(tau+dt)
    # Wait: by exact circular shift u(tau)*u((tau+dt)%Nt) averaged over tau, C(dt) == C(Nt-dt) algebraically!
    # To test genuine time-reflection symmetry of the ensemble (without circular averaging!),
    # record the fixed-origin correlator C_origin(dt) = <u(0) u(dt)> for dt = 0..Nt-1!
    G_shell1_origin_sum = np.zeros((n_chains, Nt), dtype=np.float64)
    S_ratio_min = float("inf")

    n_total = n_warmup + n_meas
    for it in range(n_total):
        xi = torch.randn_like(u)
        p = eng.apply_M_power(xi, 0.5)
        K_cur = 0.5 * xi.square().sum(dim=(1, 2, 3, 4))
        H_cur = S_cur + K_cur

        eps_it = eps * (0.85 + 0.30 * float(np.random.rand()))
        un = u.clone()
        pn = p - 0.5 * eps_it * g_cur
        for step in range(n_steps):
            vn = eng.apply_M_power(pn, -1.0)
            un = un + eps_it * vn
            S_new, gn = eng.action_and_grad(un)
            if step < n_steps - 1:
                pn = pn - eps_it * gn
            else:
                pn = pn - 0.5 * eps_it * gn

        vn_end = eng.apply_M_power(pn, -1.0)
        K_new = 0.5 * (pn * vn_end).sum(dim=(1, 2, 3, 4))
        H_new = S_new + K_new
        dH = H_new - H_cur

        valid = torch.isfinite(dH)
        rnd = torch.rand((n_chains,), dtype=torch.float64, device=dev)
        accept = valid & (torch.log(torch.clamp(rnd, min=1e-30)) < -dH)
        m5 = accept.view(n_chains, 1, 1, 1, 1)
        u = torch.where(m5, un, u)
        S_cur = torch.where(accept, S_new, S_cur)
        g_cur = torch.where(m5, gn, g_cur)
        acc_f = accept.to(torch.float64)

        if it < int(0.80 * n_warmup):
            warm_acc.append(float(acc_f.mean().item()))
            if len(warm_acc) >= 10:
                ma = sum(warm_acc) / len(warm_acc)
                if ma < 0.72:
                    eps *= 0.85
                elif ma > 0.88:
                    eps *= 1.15
                eps = max(1e-3, min(0.45, eps))
                warm_acc.clear()

        if verbose and it == n_warmup - 1:
            dt_w = time.monotonic() - t0
            print(
                f"  [HMC kap={kappa:.3f} w0={w0:.2f}] warmup done ({n_warmup} iters in {dt_w:.1f}s), "
                f"tuned eps={eps:.4f}",
                flush=True,
            )

        if it >= n_warmup:
            mi = it - n_warmup
            S_hist[mi] = S_cur.detach().cpu().numpy()
            dH_hist[mi] = torch.where(valid, dH, torch.full_like(dH, 99.0)).detach().cpu().numpy()
            acc_hist[mi] = acc_f.detach().cpu().numpy()
            with torch.no_grad():
                comps = eng.action_components(u)
                ratio = (comps["S_total"] / torch.clamp(comps["S_quad_total"], min=1e-30)).min().item()
                S_ratio_min = min(S_ratio_min, float(ratio))
                sd_val = (u * g_cur).sum(dim=(1, 2, 3, 4)) / float(eng.n_dof)
                sd_hist[mi] = sd_val.cpu().numpy()
                v3_hist[mi] = comps["V3_sum"].cpu().numpy()
                v4l_hist[mi] = comps["V4_lich_sum"].cpu().numpy()
                min_damp_hist[mi] = comps["min_damp"].cpu().numpy()
                max_w_hist[mi] = comps["max_abs_w"].cpu().numpy()
                G_allmode0_hist[mi] = u.square().mean(dim=(1, 2, 3, 4)).cpu().numpy()

                # Compute full-spectrum temporal autocorrelation for all modes in one batched rfft!
                fk_all = torch.fft.rfft(u, dim=1)
                corr_all = torch.fft.irfft(
                    fk_all.real.square() + fk_all.imag.square(), n=Nt, dim=1
                ) / float(Nt)  # (B, Nt, M, 2, 2)
                for k2_val in shells:
                    idx_s = shell_indices[k2_val]
                    c_sh = corr_all[:, :, idx_s, :, :].mean(dim=(2, 3, 4)).cpu().numpy()  # (B, Nt)
                    G_shell_chain_sum[k2_val] += c_sh
                    if k2_val == 1:
                        G_shell1_0_hist[mi] = c_sh[:, 0]

                # Fixed-origin shell-1 correlator <u(0) u(dt)> for genuine time-reflection symmetry check!
                idx_s1 = shell_indices[1]
                u_s1 = u[:, :, idx_s1, :, :]  # (B, Nt, M1, 2, 2)
                c_orig = (u_s1[:, 0:1, :, :, :] * u_s1).mean(dim=(2, 3, 4)).cpu().numpy()  # (B, Nt)
                G_shell1_origin_sum += c_orig

    # Finalize chain averages
    G_chains_by_shell = {str(k2_val): G_shell_chain_sum[k2_val] / float(n_meas) for k2_val in shells}
    G_origin_s1_chains = G_shell1_origin_sum / float(n_meas)

    elapsed = round(time.monotonic() - t0, 4)
    cfg = {
        "Nt": Nt,
        "k_max": k_max,
        "L": L,
        "M_pairs": eng.M,
        "n_dof": eng.n_dof,
        "kappa": float(kappa),
        "w0": float(w0),
        "n_chains": n_chains,
        "n_warmup": n_warmup,
        "n_meas": n_meas,
        "n_steps": n_steps,
        "final_eps": eps,
        "seed": seed,
        "device": str(dev),
        "gpu_name": torch.cuda.get_device_name(0) if dev.type == "cuda" else "cpu",
    }
    res = _summarize_ensemble_arrays(
        config=cfg,
        elapsed_seconds=elapsed,
        S_hist=S_hist,
        dH_hist=dH_hist,
        acc_hist=acc_hist,
        sd_hist=sd_hist,
        v3_hist=v3_hist,
        v4l_hist=v4l_hist,
        min_damp_hist=min_damp_hist,
        max_w_hist=max_w_hist,
        G_allmode0_hist=G_allmode0_hist,
        G_shell1_0_hist=G_shell1_0_hist,
        G_chains_by_shell=G_chains_by_shell,
        G_origin_s1_chains=G_origin_s1_chains,
        S_ratio_min=S_ratio_min,
        return_chain_data=return_chain_data,
    )
    if verbose:
        d = res["diagnostics"]
        g1_0 = res["per_shell_measured"]["1"]["G_mean"][0]
        g1_0_se = res["per_shell_measured"]["1"]["G_se"][0]
        print(
            f"  [DONE kap={kappa:.3f} w0={w0:.2f} seed={seed}] {elapsed:.1f}s | acc={d['acceptance_rate']:.3f} | "
            f"SD={d['schwinger_dyson_mean']:.4f}+/-{d['schwinger_dyson_se']:.4f} | "
            f"Rhat(S)={d['action_split_rhat']:.4f} | Rhat(G1)={d['G_shell1_0_split_rhat']:.4f} | "
            f"G1(0)={g1_0:.5f}+/-{g1_0_se:.5f} | min_damp={d['mean_min_regulator_damping']:.6f}",
            flush=True,
        )
    return res


def compare_sweep_with_oneloop(
    oneloop: dict[str, Any],
    kappa_runs: list[dict[str, Any]],
    w0_runs: list[dict[str, Any]],
) -> dict[str, Any]:
    """Assemble full quantitative comparison between nonperturbative HMC and exact 1-loop theory."""
    coupling_table = []
    for run in kappa_runs:
        kap = run["config"]["kappa"]
        pred = predict_correlator_at_kappa(oneloop, kap)

        # Attach 1-loop dispersion comparisons to run's dispersion table
        for k2_str, d_row in run["dispersion"].items():
            if k2_str in pred["per_shell"]:
                ps = pred["per_shell"][k2_str]
                d_row["omega_dyson_1loop_dt01"] = ps["omega_dyson_dt01"]
                d_row["omega_strict_1loop_dt01"] = ps["omega_strict_dt01"]
                se = d_row["omega_eff_dt01_se"]
                if np.isfinite(d_row["omega_eff_dt01"]) and np.isfinite(se) and se > 0:
                    d_row["z_vs_dyson_1loop"] = float((d_row["omega_eff_dt01"] - ps["omega_dyson_dt01"]) / se)
                    d_row["z_vs_free_lat"] = float((d_row["omega_eff_dt01"] - d_row["omega_free_lat"]) / se)

        sh1_m = run["per_shell_measured"]["1"]
        sh1_p = pred["per_shell"]["1"]
        g0_free_1 = sh1_p["G_free"][0]
        g1_free_1 = sh1_p["G_free"][1]
        g0_hmc_1 = sh1_m["G_mean"][0]
        g0_se_1 = sh1_m["G_se"][0]
        g1_hmc_1 = sh1_m["G_mean"][1]
        g1_se_1 = sh1_m["G_se"][1]

        all0_free = pred["all_mode_G0_free"]
        all0_hmc = run["all_mode_G0_mean"]
        all0_se = run["all_mode_G0_se"]

        row: dict[str, Any] = {
            "kappa": kap,
            "w0": run["config"]["w0"],
            "shell1_dt0_G_free": g0_free_1,
            "shell1_dt0_G_hmc": g0_hmc_1,
            "shell1_dt0_G_hmc_se": g0_se_1,
            "shell1_dt0_G_strict_1loop": sh1_p["G_strict_1loop"][0],
            "shell1_dt0_G_dyson_1loop": sh1_p["G_dyson_1loop"][0],
            "shell1_dt0_z_vs_dyson": float((g0_hmc_1 - sh1_p["G_dyson_1loop"][0]) / max(g0_se_1, 1e-15)),
            "shell1_dt0_z_vs_strict": float((g0_hmc_1 - sh1_p["G_strict_1loop"][0]) / max(g0_se_1, 1e-15)),
            "shell1_dt0_z_vs_free": float((g0_hmc_1 - g0_free_1) / max(g0_se_1, 1e-15)),
            "shell1_dt1_G_free": g1_free_1,
            "shell1_dt1_G_hmc": g1_hmc_1,
            "shell1_dt1_G_hmc_se": g1_se_1,
            "shell1_dt1_G_dyson_1loop": sh1_p["G_dyson_1loop"][1],
            "shell1_dt1_z_vs_dyson": float((g1_hmc_1 - sh1_p["G_dyson_1loop"][1]) / max(g1_se_1, 1e-15)),
            "all_mode_G0_free": all0_free,
            "all_mode_G0_hmc": all0_hmc,
            "all_mode_G0_se": all0_se,
            "all_mode_G0_strict_1loop": pred["all_mode_G0_strict_1loop"],
            "all_mode_G0_dyson_1loop": pred["all_mode_G0_dyson_1loop"],
            "all_mode_G0_z_vs_dyson": float((all0_hmc - pred["all_mode_G0_dyson_1loop"]) / max(all0_se, 1e-15)),
            "all_mode_G0_z_vs_strict": float((all0_hmc - pred["all_mode_G0_strict_1loop"]) / max(all0_se, 1e-15)),
        }
        if kap > 0.0:
            k2 = kap * kap
            row["shell1_dt0_dG_over_k2_hmc"] = float((g0_hmc_1 - g0_free_1) / k2)
            row["shell1_dt0_dG_over_k2_se"] = float(g0_se_1 / k2)
            row["shell1_dt0_dG_over_k2_strict_exact"] = sh1_p["dG_strict_over_k2"][0]
            row["shell1_dt0_dG_over_k2_dyson"] = sh1_p["dG_dyson_over_k2"][0]
            row["shell1_dt1_dG_over_k2_hmc"] = float((g1_hmc_1 - g1_free_1) / k2)
            row["shell1_dt1_dG_over_k2_se"] = float(g1_se_1 / k2)
            row["shell1_dt1_dG_over_k2_strict_exact"] = sh1_p["dG_strict_over_k2"][1]
            row["shell1_dt1_dG_over_k2_dyson"] = sh1_p["dG_dyson_over_k2"][1]
            row["all_mode_dG0_over_k2_hmc"] = float((all0_hmc - all0_free) / k2)
            row["all_mode_dG0_over_k2_se"] = float(all0_se / k2)
            row["all_mode_dG0_over_k2_strict_exact"] = pred["all_mode_dG0_strict_over_k2"]
            row["all_mode_dG0_over_k2_dyson"] = pred["all_mode_dG0_dyson_over_k2"]

            # Also check ablations (missing V3 sunset, missing curved kinetic T4, missing Lichnerowicz)
            ab_sh1 = oneloop["per_shell"]["1"]["dG_over_k2_by_component"]
            ab_all = oneloop["all_mode_dG0_over_k2_by_component"]
            row["ablation_z_all_mode"] = {
                name: float(((all0_hmc - all0_free) / k2 - ab_all[name]) / max(all0_se / k2, 1e-15))
                for name in ("total", "ablation_no_sunset", "ablation_no_kin", "ablation_no_lich", "curv_tadpole")
            }
            row["ablation_z_shell1_dt0"] = {
                name: float(((g0_hmc_1 - g0_free_1) / k2 - ab_sh1[name][0]) / max(g0_se_1 / k2, 1e-15))
                for name in ("total", "ablation_no_sunset", "ablation_no_kin", "ablation_no_lich", "curv_tadpole")
            }

        # Multi-shell chi2 vs Dyson 1-loop at dt=0 across ALL shells
        chi2_dyson = 0.0
        chi2_free = 0.0
        per_shell_dG0 = {}
        for k2_str in oneloop["per_shell"]:
            gm = run["per_shell_measured"][k2_str]["G_mean"][0]
            gs = run["per_shell_measured"][k2_str]["G_se"][0]
            gd = pred["per_shell"][k2_str]["G_dyson_1loop"][0]
            gf = pred["per_shell"][k2_str]["G_free"][0]
            chi2_dyson += ((gm - gd) / max(gs, 1e-15)) ** 2
            chi2_free += ((gm - gf) / max(gs, 1e-15)) ** 2
            per_shell_dG0[k2_str] = {
                "G0_free": gf,
                "G0_hmc": gm,
                "G0_se": gs,
                "G0_dyson": gd,
                "G0_strict": pred["per_shell"][k2_str]["G_strict_1loop"][0],
                "dG0_over_k2_hmc": float((gm - gf) / (kap**2)) if kap > 0 else 0.0,
                "dG0_over_k2_se": float(gs / (kap**2)) if kap > 0 else 0.0,
                "dG0_over_k2_strict": pred["per_shell"][k2_str]["dG_strict_over_k2"][0],
                "dG0_over_k2_dyson": pred["per_shell"][k2_str]["dG_dyson_over_k2"][0],
                "z_vs_dyson": float((gm - gd) / max(gs, 1e-15)),
            }
        row["all_shells_dt0_chi2_vs_dyson"] = float(chi2_dyson)
        row["all_shells_dt0_chi2_vs_free"] = float(chi2_free)
        row["n_shells"] = len(oneloop["per_shell"])
        row["per_shell_dt0"] = per_shell_dG0
        coupling_table.append(row)

    # Fit linear slope in kappa^2 + quadratic kappa^4 extrapolation (kappa -> 0 intercept of dG/kappa^2)!
    pos_rows = [r for r in coupling_table if r["kappa"] > 0.0]
    extrapolation = {}
    if len(pos_rows) >= 3:
        x_k2 = np.array([r["kappa"] ** 2 for r in pos_rows], dtype=np.float64)
        for label, y_key, se_key, exact_val in [
            ("shell1_dt0", "shell1_dt0_dG_over_k2_hmc", "shell1_dt0_dG_over_k2_se", oneloop["per_shell"]["1"]["dG_over_k2_by_component"]["total"][0]),
            ("shell1_dt1", "shell1_dt1_dG_over_k2_hmc", "shell1_dt1_dG_over_k2_se", oneloop["per_shell"]["1"]["dG_over_k2_by_component"]["total"][1]),
            ("all_mode_dt0", "all_mode_dG0_over_k2_hmc", "all_mode_dG0_over_k2_se", oneloop["all_mode_dG0_over_k2_by_component"]["total"]),
        ]:
            y = np.array([r[y_key] for r in pos_rows], dtype=np.float64)
            s = np.array([r[se_key] for r in pos_rows], dtype=np.float64)
            w = 1.0 / np.maximum(s**2, 1e-30)
            # Weighted least squares: y(k^2) = c0 + c1 * k^2  (c0 = exact 1-loop intercept, c1 = 2-loop/Dyson slope)
            X = np.column_stack([np.ones_like(x_k2), x_k2])
            XtWX = X.T @ (w[:, None] * X)
            cov = np.linalg.inv(XtWX)
            beta = cov @ (X.T @ (w * y))
            c0_hat, c1_hat = float(beta[0]), float(beta[1])
            c0_se, c1_se = float(math.sqrt(cov[0, 0])), float(math.sqrt(cov[1, 1]))
            resid = y - X @ beta
            chi2_fit = float(np.sum(w * resid**2))
            extrapolation[label] = {
                "intercept_1loop_fit": c0_hat,
                "intercept_1loop_se": c0_se,
                "slope_O_k4_fit": c1_hat,
                "slope_O_k4_se": c1_se,
                "exact_1loop_theory": float(exact_val),
                "z_intercept_vs_exact": float((c0_hat - exact_val) / max(c0_se, 1e-15)),
                "rel_diff_intercept_vs_exact": float(abs(c0_hat - exact_val) / abs(exact_val)),
                "fit_chi2": chi2_fit,
                "fit_dof": len(pos_rows) - 2,
            }

    # Confining-regulator w_0 independence analysis (grouped by fixed kappa)
    w0_groups: dict[str, list[dict[str, Any]]] = {}
    for r in w0_runs:
        # Also attach 1-loop dispersion comparison for non-w0=0.50 runs
        kap_r = r["config"]["kappa"]
        pred_r = predict_correlator_at_kappa(oneloop, kap_r)
        for k2_str, d_row in r["dispersion"].items():
            if k2_str in pred_r["per_shell"] and "omega_dyson_1loop_dt01" not in d_row:
                ps = pred_r["per_shell"][k2_str]
                d_row["omega_dyson_1loop_dt01"] = ps["omega_dyson_dt01"]
                d_row["omega_strict_1loop_dt01"] = ps["omega_strict_dt01"]
                se = d_row["omega_eff_dt01_se"]
                if d_row["omega_eff_dt01"] is not None and np.isfinite(d_row["omega_eff_dt01"]) and se is not None and np.isfinite(se) and se > 0:
                    d_row["z_vs_dyson_1loop"] = float((d_row["omega_eff_dt01"] - ps["omega_dyson_dt01"]) / se)
                    d_row["z_vs_free_lat"] = float((d_row["omega_eff_dt01"] - d_row["omega_free_lat"]) / se)
        k_key = f"{kap_r:.3f}"
        w0_groups.setdefault(k_key, []).append(r)

    w0_independence: dict[str, Any] = {}
    for k_key, grp in sorted(w0_groups.items()):
        grp_sorted = sorted(grp, key=lambda x: x["config"]["w0"])
        w0_vals = [g["config"]["w0"] for g in grp_sorted]
        all0_vals = np.array([g["all_mode_G0_mean"] for g in grp_sorted])
        all0_ses = np.array([g["all_mode_G0_se"] for g in grp_sorted])
        sh1_vals = np.array([g["per_shell_measured"]["1"]["G_mean"][0] for g in grp_sorted])
        sh1_ses = np.array([g["per_shell_measured"]["1"]["G_se"][0] for g in grp_sorted])

        def _const_chi2(vals, ses):
            wt = 1.0 / np.maximum(ses**2, 1e-30)
            mu = float(np.sum(wt * vals) / np.sum(wt))
            chi2 = float(np.sum(wt * (vals - mu) ** 2))
            max_pair_z = 0.0
            for i in range(len(vals)):
                for j in range(i + 1, len(vals)):
                    z = abs(vals[i] - vals[j]) / math.sqrt(ses[i] ** 2 + ses[j] ** 2)
                    max_pair_z = max(max_pair_z, float(z))
            return {
                "weighted_mean": mu,
                "chi2_const": chi2,
                "dof": len(vals) - 1,
                "max_pairwise_z": max_pair_z,
                "max_rel_spread": float((vals.max() - vals.min()) / abs(mu)),
            }

        w0_independence[k_key] = {
            "kappa": float(k_key),
            "w0_values": w0_vals,
            "min_regulator_damping_means": [g["diagnostics"]["mean_min_regulator_damping"] for g in grp_sorted],
            "all_mode_G0_means": [float(x) for x in all0_vals],
            "all_mode_G0_ses": [float(x) for x in all0_ses],
            "all_mode_const_test": _const_chi2(all0_vals, all0_ses),
            "shell1_G0_means": [float(x) for x in sh1_vals],
            "shell1_G0_ses": [float(x) for x in sh1_ses],
            "shell1_const_test": _const_chi2(sh1_vals, sh1_ses),
        }

    return {
        "coupling_sweep": coupling_table,
        "kappa_to_zero_extrapolation": extrapolation,
        "w0_regulator_independence": w0_independence,
    }


# =============================================================================
# 4. Task 3: Explicit Paper I Fuzzy-S^2_N Angular Truncation Audit (`S_redTT_fuzzyN`)
# =============================================================================
_SYM0_BASIS = np.array(
    [
        np.array([[1, 0, 0], [0, -1, 0], [0, 0, 0]], dtype=np.float64) / math.sqrt(2.0),
        np.array([[1, 0, 0], [0, 1, 0], [0, 0, -2]], dtype=np.float64) / math.sqrt(6.0),
        np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]], dtype=np.float64) / math.sqrt(2.0),
        np.array([[0, 0, 1], [0, 0, 0], [1, 0, 0]], dtype=np.float64) / math.sqrt(2.0),
        np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=np.float64) / math.sqrt(2.0),
    ],
    dtype=np.float64,
)


def _monomials_deg(d: int) -> list[tuple[int, int, int]]:
    return [
        (a, b, d - a - b)
        for a in range(d, -1, -1)
        for b in range(d - a, -1, -1)
    ]


def _build_divfree_tt_poly_basis(d: int) -> tuple[list[tuple[int, int, int]], np.ndarray]:
    mons_d = _monomials_deg(d)
    mons_dm1 = _monomials_deg(d - 1)
    idx_dm1 = {m: i for i, m in enumerate(mons_dm1)}
    A = np.zeros((3 * len(mons_dm1), 5 * len(mons_d)), dtype=np.float64)
    for m_i, (a, b, c) in enumerate(mons_d):
        for s_i in range(5):
            col = m_i * 5 + s_i
            Bmat = _SYM0_BASIS[s_i]
            for j in range(3):
                for axis, deg_ax in enumerate((a, b, c)):
                    if deg_ax == 0:
                        continue
                    t = [a, b, c]
                    t[axis] -= 1
                    A[idx_dm1[tuple(t)] * 3 + j, col] += deg_ax * Bmat[axis, j]
    _, S, Vt = np.linalg.svd(A, full_matrices=True)
    rank = int(np.sum(S > 1e-12))
    return mons_d, Vt[rank:]


def _ch_np_last3(dF: np.ndarray) -> np.ndarray:
    axes = list(range(dF.ndim))
    p1 = axes[:-3] + [axes[-2], axes[-3], axes[-1]]
    p2 = axes[:-3] + [axes[-1], axes[-2], axes[-3]]
    return np.transpose(dF, p1) + np.transpose(dF, p2) - dF


def run_fuzzy_s2n_compatibility_audit(
    N_list: tuple[int, ...] = (6, 8, 10, 12, 16, 20, 24, 32),
) -> dict[str, Any]:
    """Quantify whether a fuzzy-S^2_N angular truncation (`S_redTT_fuzzyN`) preserves:
      (1) the exact global positive action lower bound S >= (1 - w_0) S_2 >= 0,
      (2) exact O(1/N^2) parity-symmetrized convergence of V_2, V_3, V_{4,curv},
          T_4, TT divergence defect, and the reduced quadratic Lichnerowicz exchange
          `V_{4,lich}^{red}` (from R_2^{red} = -G_1 : G_1 inverted with the S^2
          Laplacian, omitting 3D div(tr G_2) and -0.5 Q:(-Delta Q) present in
          3D S_redTT_HMC) to continuum S^2 integrals,
      (3) detection of O(1/N) parity-odd & Hermiticity violation under unsymmetrized
          associative matrix product tamper.
    Explicitly distinct from archived `S_FSG` (`modal_fsg_hmc.py`, read-only and untouched).
    """
    from scipy.special import sph_harm_y

    t0 = time.monotonic()
    fsg = _load_archived_fsg_module()
    archived_sha = sha256_file(ARCHIVED_FSG_PATH)

    rng = np.random.default_rng(2026)
    terms_Q = []
    terms_dQt = []
    for d in (1, 2):
        mons_d, null = _build_divfree_tt_poly_basis(d)
        w1 = rng.standard_normal(null.shape[0]) / math.sqrt(null.shape[0])
        w2 = rng.standard_normal(null.shape[0]) / math.sqrt(null.shape[0])
        terms_Q.append((d, mons_d, (w1 @ null).reshape(len(mons_d), 5)))
        terms_dQt.append((d, mons_d, (w2 @ null).reshape(len(mons_d), 5)))

    def eval_poly_and_grad(terms, xyz: np.ndarray):
        sh = xyz.shape[:-1]
        Q = np.zeros(sh + (3, 3), dtype=np.float64)
        dQ = np.zeros(sh + (3, 3, 3), dtype=np.float64)
        x, y, z = xyz[..., 0], xyz[..., 1], xyz[..., 2]
        for _, mons_d, coeffs in terms:
            for m_i, (a, b, c) in enumerate(mons_d):
                Mmat = np.tensordot(coeffs[m_i], _SYM0_BASIS, axes=(0, 0))
                val = (x**a) * (y**b) * (z**c)
                Q += val[..., None, None] * Mmat
                if a > 0:
                    dQ[..., 0, :, :] += (a * (x ** (a - 1)) * (y**b) * (z**c))[..., None, None] * Mmat
                if b > 0:
                    dQ[..., 1, :, :] += (b * (x**a) * (y ** (b - 1)) * (z**c))[..., None, None] * Mmat
                if c > 0:
                    dQ[..., 2, :, :] += (c * (x**a) * (y**b) * (z ** (c - 1)))[..., None, None] * Mmat
        return Q, dQ

    def eval_continuum_s2(n_th: int, n_ph: int):
        cos_th, w_th = np.polynomial.legendre.leggauss(n_th)
        phis = np.linspace(0.0, 2.0 * math.pi, n_ph, endpoint=False)
        TH, PH = np.meshgrid(np.arccos(cos_th), phis, indexing="ij")
        W2D = (w_th[:, None] / 2.0) * (np.ones((1, n_ph)) / float(n_ph))
        xyz = np.stack([np.sin(TH) * np.cos(PH), np.sin(TH) * np.sin(PH), np.cos(TH)], axis=-1)
        Q, dQ = eval_poly_and_grad(terms_Q, xyz)
        dQt, _ = eval_poly_and_grad(terms_dQt, xyz)

        V2 = 0.5 * float(np.sum(W2D * np.sum(dQ**2, axis=(-1, -2, -3))))
        G1 = 0.5 * _ch_np_last3(dQ)
        Q2 = Q @ Q
        dQ2 = np.einsum("...lij,...jk->...lik", dQ, Q) + np.einsum("...ij,...ljk->...lik", Q, dQ)
        C2 = _ch_np_last3(dQ2)
        G2 = -np.einsum("...km,...mil->...kil", Q, G1) + 0.25 * C2
        L3 = 2.0 * np.einsum("...kil,...lik->...", G1, G2) - np.einsum("...ij,...kil,...ljk->...", Q, G1, G1)
        V3 = -2.0 * float(np.sum(W2D * L3))
        Q3 = Q2 @ Q
        dQ3 = (
            np.einsum("...lij,...jk->...lik", dQ, Q2)
            + np.einsum("...ij,...ljk,...km->...lim", Q, dQ, Q)
            + np.einsum("...ij,...ljk->...lik", Q2, dQ)
        )
        C3 = _ch_np_last3(dQ3)
        G3 = (
            0.5 * np.einsum("...km,...mil->...kil", Q2, G1)
            - 0.25 * np.einsum("...km,...mil->...kil", Q, C2)
            + (1.0 / 12.0) * C3
        )
        L4 = (
            2.0 * np.einsum("...kil,...lik->...", G1, G3)
            + np.einsum("...kil,...lik->...", G2, G2)
            - 2.0 * np.einsum("...ij,...kil,...ljk->...", Q, G1, G2)
            + 0.5 * np.einsum("...ij,...kil,...ljk->...", Q2, G1, G1)
        )
        V4_curv = -2.0 * float(np.sum(W2D * L4))
        # Reduced quadratic S^2 Lichnerowicz exchange R2_red = -G1 : G1 (omits 3D div(tr G2) and -0.5 Q:(-Delta Q))
        R2_src = -np.einsum("...kjl,...ljk->...", G1, G1)
        V4_lich = 0.0
        for j in range(1, 9):
            for m in range(-j, j + 1):
                Yjm = math.sqrt(4.0 * math.pi) * sph_harm_y(j, m, TH, PH)
                c_jm = np.sum(W2D * Yjm.conj() * R2_src)
                V4_lich += 0.25 * (abs(c_jm) ** 2) / float(j * (j + 1))
        comm = Q @ dQt - dQt @ Q
        T4 = (1.0 / 24.0) * float(np.sum(W2D * np.sum(comm**2, axis=(-1, -2))))
        return (
            {"V2": V2, "V3": V3, "V4_curv": V4_curv, "V4_lich": V4_lich, "T4": T4},
            {
                "tr_max": float(np.abs(np.einsum("...ii->...", Q)).max()),
                "div_max": float(np.abs(np.einsum("...iij->...j", dQ)).max()),
            },
            (TH, PH, W2D, xyz, dQt),
        )

    cont24, tt_checks, (TH, PH, W2D, xyz, dQt_c) = eval_continuum_s2(24, 48)
    cont32, _, _ = eval_continuum_s2(32, 64)
    quad_rel_diff = max(abs(cont24[k] - cont32[k]) / abs(cont32[k]) for k in cont32)
    assert quad_rel_diff < 1e-13, f"Continuum quadrature not converged: {quad_rel_diff}"

    def project_ylm(field_33: np.ndarray, j_max: int) -> dict[tuple[int, int], np.ndarray]:
        coeffs = {}
        for j in range(0, j_max + 1):
            for m in range(-j, j + 1):
                Yjm = math.sqrt(4.0 * math.pi) * sph_harm_y(j, m, TH, PH)
                c = np.einsum("ab,abij->ij", W2D * Yjm.conj(), field_33)
                if np.abs(c).max() > 1e-13:
                    coeffs[(j, m)] = c
        return coeffs

    Q_ylm_by_d = []
    for d, mons_d, coeffs in terms_Q:
        Qd, _ = eval_poly_and_grad([(d, mons_d, coeffs)], xyz)
        Q_ylm_by_d.append((d, project_ylm(Qd, j_max=d)))
    dQt_ylm = project_ylm(dQt_c, j_max=2)

    def eval_fuzzy_at_N(N: int, parity_sym: bool = True) -> dict[str, Any]:
        j0 = 0.5 * (N - 1)
        m_vals = np.array([j0 - a for a in range(N)], dtype=np.float64)
        c_vals = np.array(
            [math.sqrt((j0 - m_vals[a + 1]) * (j0 + m_vals[a + 1] + 1.0)) for a in range(N - 1)],
            dtype=np.float64,
        )
        Jp = np.diag(c_vals, k=1).astype(np.complex128)
        Jm = Jp.conj().T
        J3 = np.diag(m_vals).astype(np.complex128)
        J = [0.5 * (Jp + Jm), -0.5j * (Jp - Jm), J3]
        xh = [Ja / math.sqrt(j0 * (j0 + 1.0)) for Ja in J]
        v_basis = fsg._build_scalar_diagonal_basis_np(N)

        def get_T(j: int, m: int) -> np.ndarray:
            mat = np.zeros((N, N), dtype=np.complex128)
            v = v_basis[(j, m)]
            ln = N - abs(m)
            if m >= 0:
                for a in range(ln):
                    mat[a, a + m] = math.sqrt(N) * v[a]
            else:
                k = -m
                for r in range(ln):
                    mat[r + k, r] = math.sqrt(N) * v[r]
            return mat

        def prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
            return 0.5 * (A @ B + B @ A) if parity_sym else (A @ B)

        def D_ang(F: np.ndarray) -> np.ndarray:
            L_ops = [Jc @ F - F @ Jc for Jc in J]
            eps = [(0, 1, 2, +1), (0, 2, 1, -1), (1, 2, 0, +1), (1, 0, 2, -1), (2, 0, 1, +1), (2, 1, 0, -1)]
            out = [np.zeros_like(F) for _ in range(3)]
            for a, b, c, sgn in eps:
                out[a] += (-1j * sgn) * prod(xh[b], L_ops[c])
            return np.stack(out, axis=0)

        Q_N = np.zeros((3, 3, N, N), dtype=np.complex128)
        dQ_N = np.zeros((3, 3, 3, N, N), dtype=np.complex128)
        for d, ylm_d in Q_ylm_by_d:
            Qd_N = np.zeros((3, 3, N, N), dtype=np.complex128)
            for (j, m), Cij in ylm_d.items():
                Qd_N += Cij[:, :, None, None] * get_T(j, m)[None, None, :, :]
            Q_N += Qd_N
            ang_d = D_ang(Qd_N)
            for a in range(3):
                dQ_N[a] += d * prod(xh[a][None, None], Qd_N) + ang_d[a]

        dQt_N = np.zeros((3, 3, N, N), dtype=np.complex128)
        for (j, m), Cij in dQt_ylm.items():
            dQt_N += Cij[:, :, None, None] * get_T(j, m)[None, None, :, :]

        tr_Q_err = float(np.abs(Q_N[0, 0] + Q_N[1, 1] + Q_N[2, 2]).max())
        div_N = np.einsum("iijab->jab", dQ_N)
        div_rms = math.sqrt(
            float(np.real(np.sum(np.einsum("jab,jba->j", div_N.conj().swapaxes(-1, -2), div_N))) / float(N))
        )

        def tr_avg(Mmat: np.ndarray) -> float:
            return float(np.real(np.trace(Mmat)) / float(N))

        def mat_mul_33(A: np.ndarray, B: np.ndarray) -> np.ndarray:
            out = np.zeros((3, 3, N, N), dtype=np.complex128)
            for i in range(3):
                for k in range(3):
                    s = np.zeros((N, N), dtype=np.complex128)
                    for j in range(3):
                        s += prod(A[i, j], B[j, k])
                    out[i, k] = s
            return out

        def ch_f(dF: np.ndarray) -> np.ndarray:
            return np.transpose(dF, (1, 0, 2, 3, 4)) + np.transpose(dF, (2, 1, 0, 3, 4)) - dF

        V2 = 0.5 * sum(tr_avg(dQ_N[a, i, j].conj().T @ dQ_N[a, i, j]) for a in range(3) for i in range(3) for j in range(3))
        G1 = 0.5 * ch_f(dQ_N)
        Q2 = mat_mul_33(Q_N, Q_N)
        dQ2 = np.zeros_like(dQ_N)
        for l in range(3):
            dQ2[l] = mat_mul_33(dQ_N[l], Q_N) + mat_mul_33(Q_N, dQ_N[l])
        C2 = ch_f(dQ2)
        G2 = np.zeros_like(G1)
        for k in range(3):
            for i in range(3):
                for l in range(3):
                    s = 0.25 * C2[k, i, l]
                    for mi in range(3):
                        s = s - prod(Q_N[k, mi], G1[mi, i, l])
                    G2[k, i, l] = s

        L3_mat = np.zeros((N, N), dtype=np.complex128)
        for k in range(3):
            for i in range(3):
                for l in range(3):
                    L3_mat += 2.0 * prod(G1[k, i, l], G2[l, i, k])
        for i in range(3):
            for j in range(3):
                for k in range(3):
                    for l in range(3):
                        L3_mat -= prod(Q_N[i, j], prod(G1[k, i, l], G1[l, j, k]))
        V3 = -2.0 * float(np.real(np.trace(L3_mat)) / float(N))
        V3_imag = -2.0 * float(np.imag(np.trace(L3_mat)) / float(N))

        Q3 = mat_mul_33(Q2, Q_N)
        dQ3 = np.zeros_like(dQ_N)
        for l in range(3):
            dQ3[l] = mat_mul_33(dQ_N[l], Q2) + mat_mul_33(Q_N, mat_mul_33(dQ_N[l], Q_N)) + mat_mul_33(Q2, dQ_N[l])
        C3 = ch_f(dQ3)
        G3 = np.zeros_like(G1)
        for k in range(3):
            for i in range(3):
                for l in range(3):
                    s = (1.0 / 12.0) * C3[k, i, l]
                    for mi in range(3):
                        s = s + 0.5 * prod(Q2[k, mi], G1[mi, i, l]) - 0.25 * prod(Q_N[k, mi], C2[mi, i, l])
                    G3[k, i, l] = s

        L4_mat = np.zeros((N, N), dtype=np.complex128)
        for k in range(3):
            for i in range(3):
                for l in range(3):
                    L4_mat += 2.0 * prod(G1[k, i, l], G3[l, i, k]) + prod(G2[k, i, l], G2[l, i, k])
        for i in range(3):
            for j in range(3):
                for k in range(3):
                    for l in range(3):
                        L4_mat -= 2.0 * prod(Q_N[i, j], prod(G1[k, i, l], G2[l, j, k]))
                        L4_mat += 0.5 * prod(Q2[i, j], prod(G1[k, i, l], G1[l, j, k]))
        V4_curv = -2.0 * float(np.real(np.trace(L4_mat)) / float(N))

        # Reduced quadratic S^2_N Lichnerowicz exchange R2_red = -G1 : G1 (matches continuum S^2 benchmark above)
        R2_mat = np.zeros((N, N), dtype=np.complex128)
        for k in range(3):
            for j in range(3):
                for l in range(3):
                    R2_mat -= prod(G1[k, j, l], G1[l, j, k])
        V4_lich = 0.0
        for d_diag in range(-(N - 1), N):
            ln = N - abs(d_diag)
            if d_diag >= 0:
                diag_vec = np.array([R2_mat[a, a + d_diag] for a in range(ln)])
            else:
                k = -d_diag
                diag_vec = np.array([R2_mat[r + k, r] for r in range(ln)])
            for jv in range(max(1, abs(d_diag)), N):
                v = v_basis[(jv, d_diag)]
                c_jm = np.dot(v, diag_vec) / math.sqrt(float(N))
                V4_lich += 0.25 * (abs(c_jm) ** 2) / float(jv * (jv + 1))

        # Exact curved SL(3,R)/SO(3) temporal kinetic Taylor series through order K=4 on fuzzy S^2_N
        ad_cur = dQt_N.copy()
        T_quad = 0.5 * sum(tr_avg(dQt_N[i, j].conj().T @ dQt_N[i, j]) for i in range(3) for j in range(3))
        T_higher = {}
        for n_ord in (1, 2, 3):
            ad_cur = mat_mul_33(Q_N, ad_cur) - mat_mul_33(ad_cur, Q_N)
            cn = float(2 ** (2 * n_ord + 1)) / float(math.factorial(2 * n_ord + 2))
            T_higher[n_ord] = 0.5 * cn * (0.5 ** (2 * n_ord)) * sum(
                tr_avg(ad_cur[i, j].conj().T @ ad_cur[i, j]) for i in range(3) for j in range(3)
            )
        T4 = T_higher[1]

        # Test global positivity lower bound S_redTT_fuzzyN(scale * Q) / S_2 >= (1 - w_0) across 7 decades!
        w0_test = 0.5
        kap_test = 1.0
        min_pos_ratio = float("inf")
        bare_cubic_runaway = 0.0
        for scale in (1e-3, 1e-2, 1e-1, 1.0, 10.0, 1e2, 1e3):
            for sgn in (+1.0, -1.0):
                a = sgn * scale
                v2_s = (a**2) * V2
                v3_s = (a**3) * V3
                v4_s = (a**4) * (V4_curv + V4_lich)
                v_int_s = kap_test * v3_s + (kap_test**2) * v4_s
                w_rat = v_int_s / v2_s
                v_reg_s = v2_s * (1.0 + w_rat / ((1.0 + (w_rat / w0_test) ** 4) ** 0.25))
                s_kin_s = (a**2) * T_quad + (a**4) * T_higher[1] + (a**6) * T_higher[2] + (a**8) * T_higher[3]
                s_quad_s = (a**2) * (T_quad + V2)
                ratio = (s_kin_s + v_reg_s) / s_quad_s
                min_pos_ratio = min(min_pos_ratio, float(ratio))
                if abs(scale - 1e3) < 1e-9:
                    bare_cubic_runaway = min(bare_cubic_runaway, float(v2_s + kap_test * v3_s))

        # Check Z -> -Z symmetry breaking (unlike archived S_FSG which has exact U(1) symmetry!)
        a0 = 0.25
        v_pos = (a0**2) * V2 + a0**3 * V3 + a0**4 * (V4_curv + V4_lich)
        v_neg = (a0**2) * V2 - a0**3 * V3 + a0**4 * (V4_curv + V4_lich)

        return {
            "N": int(N),
            "V2": V2,
            "V3": V3,
            "V3_imag": V3_imag,
            "V4_curv": V4_curv,
            "V4_lich": V4_lich,
            "T4": T4,
            "rel_err": {
                k: float(abs(val - cont32[k]) / abs(cont32[k]))
                for k, val in (("V2", V2), ("V3", V3), ("V4_curv", V4_curv), ("V4_lich", V4_lich), ("T4", T4))
            },
            "tr_Q_max_abs": tr_Q_err,
            "div_rms": div_rms,
            "min_positivity_ratio_over_S2": min_pos_ratio,
            "lower_bound_1_minus_w0_preserved": bool(min_pos_ratio >= (1.0 - w0_test) - 1e-12),
            "bare_cubic_runaway_witness": bare_cubic_runaway,
            "cubic_z_flip_asymmetry": float(abs(v_pos - v_neg)),
        }

    sym_rows = [eval_fuzzy_at_N(N, parity_sym=True) for N in N_list]
    unsym_rows = [eval_fuzzy_at_N(N, parity_sym=False) for N in N_list]

    # Fit exact log-log power-law exponents p in err ~ C * N^{-p} over tail N >= 12
    tail_sym = [r for r in sym_rows if r["N"] >= 12]
    tail_unsym = [r for r in unsym_rows if r["N"] >= 12]
    logN = np.log(np.array([r["N"] for r in tail_sym], dtype=np.float64))

    def _fit_exp(vals: list[float]) -> float:
        y = np.log(np.maximum(np.array(vals, dtype=np.float64), 1e-30))
        slope, _ = np.polyfit(logN, y, 1)
        return float(-slope)

    sym_exponents = {
        k: _fit_exp([r["rel_err"][k] for r in tail_sym])
        for k in ("V2", "V3", "V4_curv", "V4_lich", "T4")
    }
    sym_exponents["div_rms"] = _fit_exp([r["div_rms"] for r in tail_sym])

    unsym_exponents = {
        k: _fit_exp([r["rel_err"][k] for r in tail_unsym])
        for k in ("V2", "V3", "V4_curv", "V4_lich", "T4")
    }
    unsym_exponents["div_rms"] = _fit_exp([r["div_rms"] for r in tail_unsym])
    unsym_exponents["V3_imag_leakage"] = _fit_exp([abs(r["V3_imag"]) for r in tail_unsym])

    return {
        "model_name": "S_redTT_fuzzyN (explicitly distinct from archived S_FSG and Paper II Gaunt regulator)",
        "archived_S_FSG_sha256_readonly": archived_sha,
        "elapsed_seconds": round(time.monotonic() - t0, 4),
        "continuum_s2_benchmark": cont32,
        "continuum_quadrature_rel_diff_24_vs_32": float(quad_rel_diff),
        "continuum_tt_checks": tt_checks,
        "N_values": list(N_list),
        "parity_symmetrized_rows": sym_rows,
        "unsymmetrized_tamper_rows": unsym_rows,
        "parity_symmetrized_convergence_exponents": sym_exponents,
        "unsymmetrized_tamper_convergence_exponents": unsym_exponents,
        "verdict": {
            "global_positive_lower_bound_preserved_all_N": all(r["lower_bound_1_minus_w0_preserved"] for r in sym_rows),
            "all_five_vertices_O_1_over_N2": all(1.90 <= sym_exponents[k] <= 2.10 for k in ("V2", "V3", "V4_curv", "V4_lich", "T4")),
            "parity_symmetrized_V3_imag_zero": max(abs(r["V3_imag"]) for r in sym_rows) < 1e-14,
            "unsymmetrized_tamper_has_O_1_over_N_parity_leakage": (
                min(abs(r["V3_imag"]) for r in unsym_rows) > 1e-4
                and 0.90 <= unsym_exponents["V3_imag_leakage"] <= 1.10
                and 0.90 <= unsym_exponents["div_rms"] <= 1.10
            ),
            "finite_N_divergence_defect_note": (
                "Trace-free constraint tr(Q)=0 is exact (<1e-15) at every N, whereas the 3D TT "
                "divergence constraint acquires an explicit O(1/N^2) fuzzy-commutator residual "
                f"(div_rms = {sym_rows[-1]['div_rms']:.3e} at N={sym_rows[-1]['N']}, exponent "
                f"{sym_exponents['div_rms']:.3f}) under parity symmetrization vs O(1/N) "
                f"({unsym_rows[-1]['div_rms']:.3e}, exponent {unsym_exponents['div_rms']:.3f}) "
                "without symmetrization."
            ),
        },
    }


# =============================================================================
# 5. Local CPU Smoke Test Entrypoint
# =============================================================================
def run_local_cpu_smoke() -> dict[str, Any]:
    """Fast local CPU end-to-end verification before launching Modal GPU."""
    t0 = time.monotonic()
    bridge = _load_bridge_module()

    # 1. Exact autograd cross-check of all four 1-loop self-energy diagrams on Nt=4, k_max=1, L=6
    autograd_check = verify_oneloop_against_direct_autograd(Nt=4, k_max=1, L=6)
    assert autograd_check["all_exact_checks_passed"], "Autograd 1-loop cross-check failed!"

    # 2. Exact 1-loop predictions on CPU smoke lattice (Nt=8, k_max=1, L=6) and GPU target lattice (Nt=16, k_max=2, L=10)
    eng_smoke = bridge.RedTTHMCEngine(Nt=8, k_max=1, L=6, kappa=0.08, w0=0.5, device="cpu")
    ol_smoke = compute_exact_oneloop_self_energy(eng_smoke)

    # 3. Fast CPU HMC smoke run at kappa=0.0 and kappa=0.08
    hmc_free = run_observable_hmc_ensemble(
        Nt=8, k_max=1, L=6, kappa=0.0, w0=0.5,
        n_chains=8, n_warmup=20, n_meas=40, n_steps=6, init_eps=0.18, seed=101, device="cpu",
    )
    hmc_int = run_observable_hmc_ensemble(
        Nt=8, k_max=1, L=6, kappa=0.08, w0=0.5,
        n_chains=8, n_warmup=25, n_meas=50, n_steps=6, init_eps=0.14, seed=202, device="cpu",
    )
    smoke_cmp = compare_sweep_with_oneloop(ol_smoke, [hmc_free, hmc_int], [hmc_int])

    # 4. Exact fuzzy-S^2_N compatibility audit (Task 3)
    fuzzy_audit = run_fuzzy_s2n_compatibility_audit()

    # Strip numpy _arrays before JSON serialization
    ol_smoke_json = {k: v for k, v in ol_smoke.items() if k != "_arrays"}
    return {
        "mode": "local_cpu_smoke",
        "elapsed_seconds": round(time.monotonic() - t0, 4),
        "oneloop_autograd_verification": autograd_check,
        "smoke_oneloop_prediction": ol_smoke_json,
        "smoke_hmc_free": hmc_free,
        "smoke_hmc_interacting": hmc_int,
        "smoke_comparison": smoke_cmp,
        "fuzzy_s2n_audit": fuzzy_audit,
    }


def main() -> None:
    if "--modal" in sys.argv:
        if _modal is None:
            raise RuntimeError("Modal client requested via --modal, but modal is not installed.")
        import subprocess
        subprocess.run(["modal", "run", str(Path(__file__).resolve())], check=True)
        return
    res = run_local_cpu_smoke()
    if "--write-smoke" in sys.argv:
        out_path = OUT_DIR / "cpu_smoke_results.json"
        out_path.write_text(json.dumps(_sanitize_json(res), indent=2, allow_nan=False) + "\n")
        print(f"Wrote {out_path}")
    ag = res["oneloop_autograd_verification"]
    fz = res["fuzzy_s2n_audit"]
    print(f"\n=== LOCAL CPU SMOKE PASSED ({res['elapsed_seconds']}s) ===")
    print(
        f"  Autograd 1-loop errors: curv={ag['max_abs_err_curv_tadpole']:.2e}, "
        f"lich={ag['max_abs_err_lich_tadpole']:.2e}, "
        f"sun={ag['max_abs_err_sunset']:.2e}, "
        f"kin={ag['max_abs_err_kin_tadpole']:.2e}, "
        f"V3_tad={ag['v3_tadpole_vector_max_abs']:.2e}"
    )
    gc = ag["gaussian_connected_wick_check"]
    print(
        f"  Connected Wick MC check: exact={gc['exact_all_mode_dG0_over_k2']:+.4f} vs "
        f"MC={gc['mc_connected_dG0_over_k2']:+.4f}+/-{gc['mc_se']:.4f} (z={gc['z_score']:.2f})"
    )
    print(
        f"  Fuzzy S^2_N exponents (parity-sym): "
        + ", ".join(f"{k}={v:.3f}" for k, v in fz["parity_symmetrized_convergence_exponents"].items())
    )
    print(
        f"  Fuzzy S^2_N tamper (unsym): V3_imag_exp={fz['unsymmetrized_tamper_convergence_exponents']['V3_imag_leakage']:.3f}, "
        f"div_exp={fz['unsymmetrized_tamper_convergence_exponents']['div_rms']:.3f}"
    )


# =============================================================================
# 6. Modal GPU Parallel Multi-Coupling & w_0 Sweep (`modal run hmc_oneloop_observable_map.py`)
#    Every Modal function has timeout=900 as required. Never executes on local import/pytest!
# =============================================================================
try:
    import modal as _modal
except ImportError:
    _modal = None

if _modal is not None and (
    any(k.startswith("MODAL_") for k in os.environ)
    or Path(sys.argv[0]).name == "modal"
    or "--modal" in sys.argv
):
    app = _modal.App("wave2-paper1-hmc-observable-map-gpu")
    _gpu_image = (
        _modal.Image.debian_slim(python_version="3.12")
        .uv_pip_install(
            "torch==2.7.0",
            "numpy==2.2.4",
            "scipy==1.15.2",
            extra_index_url="https://download.pytorch.org/whl/cu128",
        )
        .add_local_file(str(Path(__file__).resolve()), "/root/hmc_oneloop_observable_map.py")
        .add_local_file(str(TRACK_PAPER1_BRIDGE), "/root/paper1_hmc_bridge.py")
    )

    @app.function(image=_gpu_image, gpu="H100", timeout=900)
    def run_gpu_hmc_point(
        label: str,
        Nt: int,
        k_max: int,
        L: int,
        kappa: float,
        w0: float,
        n_chains: int,
        n_warmup: int,
        n_meas: int,
        n_steps: int,
        init_eps: float,
        seed: int,
    ) -> dict[str, Any]:
        import sys as _sys
        if "/root" not in _sys.path:
            _sys.path.insert(0, "/root")
        import torch as _torch
        import hmc_oneloop_observable_map as _mod

        assert _torch.cuda.is_available(), "CUDA GPU required"
        gpu_name = _torch.cuda.get_device_name(0)
        print(
            f"[GPU {gpu_name}] Starting {label}: Nt={Nt}, k_max={k_max}, L={L}, "
            f"kappa={kappa}, w0={w0}, chains={n_chains}, warm={n_warmup}, meas={n_meas}",
            flush=True,
        )
        res = _mod.run_observable_hmc_ensemble(
            Nt=Nt,
            k_max=k_max,
            L=L,
            kappa=kappa,
            w0=w0,
            n_chains=n_chains,
            n_warmup=n_warmup,
            n_meas=n_meas,
            n_steps=n_steps,
            init_eps=init_eps,
            seed=seed,
            device="cuda",
            verbose=True,
            return_chain_data=True,
        )
        res["label"] = label
        return res

    @app.local_entrypoint()
    def modal_main() -> None:
        t_all = time.monotonic()
        bridge = _load_bridge_module()

        # Production lattice matching Wave 1 (Nt=16, k_max=2, L=10, M=62, n_dof=3968, 9 momentum shells!)
        Nt, k_max, L = 16, 2, 10
        n_chains, n_warmup, n_meas, n_steps = 32, 60, 280, 8

        print("=== [1/4] Computing exact 1-loop self-energy & autograd verification locally ===", flush=True)
        autograd_check = verify_oneloop_against_direct_autograd(Nt=4, k_max=1, L=6)
        assert autograd_check["all_exact_checks_passed"], "Autograd verification failed!"
        eng_prod = bridge.RedTTHMCEngine(Nt=Nt, k_max=k_max, L=L, kappa=0.05, w0=0.5, device="cpu")
        oneloop_prod = compute_exact_oneloop_self_energy(eng_prod)
        print(
            f"  Exact 1-loop (Nt={Nt}, k_max={k_max}, L={L}) computed in {oneloop_prod['elapsed_seconds']}s | "
            f"shell1 dG(0)/k^2 = {oneloop_prod['per_shell']['1']['dG_over_k2_by_component']['total'][0]:+.5f} | "
            f"all-mode dG(0)/k^2 = {oneloop_prod['all_mode_dG0_over_k2_by_component']['total']:+.5f}",
            flush=True,
        )

        # Multi-replica parallel H100 design (timeout=900s each; ~500s per 32-chain replica!):
        # - 2 replicas = 64 independent chains (17,920 samples) for kappa in {0.00, 0.03, 0.08, 0.10}
        # - 3 replicas = 96 independent chains (26,880 samples) for kappa=0.05 across w0 in {0.35, 0.50, 0.80}
        #   so even the 14% curved SL(3,R)/SO(3) kinetic T_4 diagram is resolved at > 8 sigma at kappa=0.05!
        point_specs = [
            # (label, kappa, w0, init_eps, base_seed, n_replicas)
            ("kappa_0.00_w0_0.50", 0.00, 0.50, 0.18, 4100, 2),
            ("kappa_0.03_w0_0.50", 0.03, 0.50, 0.16, 4200, 2),
            ("kappa_0.05_w0_0.50", 0.05, 0.50, 0.15, 4300, 3),
            ("kappa_0.08_w0_0.50", 0.08, 0.50, 0.13, 4400, 2),
            ("kappa_0.10_w0_0.50", 0.10, 0.50, 0.11, 4500, 2),
            ("kappa_0.05_w0_0.35", 0.05, 0.35, 0.15, 4600, 3),
            ("kappa_0.05_w0_0.80", 0.05, 0.80, 0.15, 4700, 3),
            ("kappa_0.08_w0_0.35", 0.08, 0.35, 0.13, 4800, 2),
            ("kappa_0.08_w0_0.80", 0.08, 0.80, 0.13, 4900, 2),
        ]
        jobs = []
        for label, kap, w0_v, ieps, bseed, n_rep in point_specs:
            for r_idx in range(n_rep):
                jobs.append((label, Nt, k_max, L, kap, w0_v, n_chains, n_warmup, n_meas, n_steps, ieps, bseed + r_idx))

        print(
            f"=== [2/4] Launching {len(jobs)} parallel Modal H100 GPU replicas across 9 ensembles "
            f"(64-96 chains/ensemble, timeout=900s each) ===",
            flush=True,
        )
        raw_replicas = list(run_gpu_hmc_point.starmap(jobs))
        grouped: dict[str, list[dict[str, Any]]] = {}
        for rep in raw_replicas:
            grouped.setdefault(rep["label"], []).append(rep)

        all_gpu_runs = [merge_replica_ensembles(lbl, grouped[lbl]) for lbl, *_ in point_specs]
        by_label = {r["label"]: r for r in all_gpu_runs}

        kappa_runs = [
            by_label["kappa_0.00_w0_0.50"],
            by_label["kappa_0.03_w0_0.50"],
            by_label["kappa_0.05_w0_0.50"],
            by_label["kappa_0.08_w0_0.50"],
            by_label["kappa_0.10_w0_0.50"],
        ]
        w0_runs = [
            by_label["kappa_0.05_w0_0.35"],
            by_label["kappa_0.05_w0_0.50"],
            by_label["kappa_0.05_w0_0.80"],
            by_label["kappa_0.08_w0_0.35"],
            by_label["kappa_0.08_w0_0.50"],
            by_label["kappa_0.08_w0_0.80"],
        ]

        print("=== [3/4] Comparing GPU HMC sweep against exact 1-loop self-energy & running fuzzy-S^2_N audit ===", flush=True)
        comparison = compare_sweep_with_oneloop(oneloop_prod, kappa_runs, w0_runs)
        fuzzy_audit = run_fuzzy_s2n_compatibility_audit()

        oneloop_json = {k: v for k, v in oneloop_prod.items() if k != "_arrays"}
        final_results = {
            "script": "hmc_oneloop_observable_map.py",
            "elapsed_seconds_wall_total": round(time.monotonic() - t_all, 4),
            "readonly_provenance_sha256": {
                "paper1_hmc_bridge.py": sha256_file(TRACK_PAPER1_BRIDGE),
                "modal_fsg_hmc.py": sha256_file(ARCHIVED_FSG_PATH),
            },
            "oneloop_autograd_verification": autograd_check,
            "oneloop_exact_prediction_prod": oneloop_json,
            "gpu_hmc_ensembles": all_gpu_runs,
            "oneloop_vs_hmc_comparison": comparison,
            "fuzzy_s2n_compatibility_audit": fuzzy_audit,
        }

        out_path = OUT_DIR / "results_hmc_map.json"
        out_path.write_text(json.dumps(_sanitize_json(final_results), indent=2, allow_nan=False) + "\n")
        print(f"=== [4/4] COMPLETE ({final_results['elapsed_seconds_wall_total']}s wall) ===", flush=True)
        print("Multi-coupling HMC vs exact 1-loop summary (all-mode dt=0 and shell-1 dt=0):", flush=True)
        for row in comparison["coupling_sweep"]:
            if row["kappa"] == 0.0:
                print(
                    f"  kappa=0.00: shell1 G(0)={row['shell1_dt0_G_hmc']:.5f}+/-{row['shell1_dt0_G_hmc_se']:.5f} "
                    f"(free={row['shell1_dt0_G_free']:.5f}, z={row['shell1_dt0_z_vs_free']:+.2f})",
                    flush=True,
                )
            else:
                print(
                    f"  kappa={row['kappa']:.2f}: "
                    f"sh1 dG/k^2={row['shell1_dt0_dG_over_k2_hmc']:+.3f}+/-{row['shell1_dt0_dG_over_k2_se']:.3f} "
                    f"(1loop={row['shell1_dt0_dG_over_k2_strict_exact']:+.3f}, Dyson={row['shell1_dt0_dG_over_k2_dyson']:+.3f}, "
                    f"z_Dyson={row['shell1_dt0_z_vs_dyson']:+.2f}) | "
                    f"all dG/k^2={row['all_mode_dG0_over_k2_hmc']:+.3f}+/-{row['all_mode_dG0_over_k2_se']:.3f} "
                    f"(Dyson={row['all_mode_dG0_over_k2_dyson']:+.3f}, z_Dyson={row['all_mode_G0_z_vs_dyson']:+.2f})",
                    flush=True,
                )
        for lbl, ex in comparison["kappa_to_zero_extrapolation"].items():
            print(
                f"  Extrap [{lbl}] (k->0): fit={ex['intercept_1loop_fit']:+.4f}+/-{ex['intercept_1loop_se']:.4f} "
                f"vs exact={ex['exact_1loop_theory']:+.4f} (z={ex['z_intercept_vs_exact']:+.2f}, "
                f"rel_diff={ex['rel_diff_intercept_vs_exact']:.2%})",
                flush=True,
            )
        for k_key, winfo in comparison["w0_regulator_independence"].items():
            ct = winfo["all_mode_const_test"]
            print(
                f"  w0 independence (kappa={k_key}, w0={winfo['w0_values']}): "
                f"all_mode chi2/dof={ct['chi2_const']:.2f}/{ct['dof']}, "
                f"max_pair_z={ct['max_pairwise_z']:.2f}, max_rel_spread={ct['max_rel_spread']:.3%}",
                flush=True,
            )
        print(f"Wrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
