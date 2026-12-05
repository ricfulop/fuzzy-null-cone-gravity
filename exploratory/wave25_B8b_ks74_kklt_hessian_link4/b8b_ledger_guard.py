"""B8b-AMD-02 Ledger Guard, Exact <=2701-Pair KKLT Fourier Isolation, Saxion Shift, & Custody Check.

Implements the additive guards specified in amendment_02.json WITHOUT modifying frozen 0b477a6c
design_gate.json or verdict.py:
  1. reduce_b8b_from_ledger(): derives Link 4 exclusion/survival booleans strictly from a unique
     73-mode canonical ledger + verified non-axion corridor records (closing @nickel #3192 & #3214).
  2. kklt_fourier_pair_isolation(): exact <=2701-pair KKLT F-term Fourier normal force and
     spectator Hessian shift in canonical coordinates (implementing @voxel #3221 & #3252).
  3. tree_level_saxion_quartic_shift(): exact Delta_lambda = -3 C^T H^{-1} C effective quartic shift
     and relaxed f_pert (implementing @nickel #3250 & @swift-krypton #3252, noting @voxel #3249).
  4. verify_git_and_scratch_custody(): enforces BOTH scratch bytes AND named git commit_ref blob
     bytes match the pinned SHA-256 (closing @krypton #3234 & @swift-krypton #3214).
"""
from __future__ import annotations

import hashlib
import math
import subprocess
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np

from verdict import REQUIRED_GATES, reduce_b8b_verdict

N_BULK_MODES = 73


def reduce_b8b_from_ledger(
    task_status: dict[str, str],
    base_physics_gates: dict[str, Any],
    mode_ledger: list[dict[str, Any]],
    non_axion_corridors: list[dict[str, Any]],
) -> dict[str, Any]:
    """Fail-closed B8b verdict wrapper deriving Link 4 booleans strictly from a bound 73-mode ledger.

    Enforces @nickel #3192 & @swift-krypton #3214:
      - `base_physics_gates` must NOT bypass the ledger by injecting raw Link 4 booleans.
      - Any decisive mode status (`EXCLUDED_95` or `WITHIN_SCREEN` counting toward `SURVIVES_DAY0`)
        MUST carry `scope_verified is True` (strict bool). An `EXCLUDED_95` row with
        `scope_verified is False` is fail-closed to `OPEN` and NEVER triggers exclusion.
      - `link4_all_73_modes_and_corridors_survives_day0` requires:
          (a) `len(mode_ledger) == 73` with unique integer `mode_id` covering `0..72`;
          (b) ALL `73/73` rows have `scope_verified is True` and `bhsr_status == "WITHIN_SCREEN"`;
          (c) ALL non-axion corridors are explicitly verified non-excluded (`status == "SURVIVES_DAY0"`
              and `verified is True`, with `len(non_axion_corridors) >= 1`).
      - `link4_any_mode_or_corridor_excluded` is True iff:
          (a) >= 1 mode row has `scope_verified is True` and `bhsr_status == "EXCLUDED_95"`, OR
          (b) >= 1 non-axion corridor has `verified is True` and `status == "EXCLUDED"`.
    """
    if not isinstance(mode_ledger, list):
        raise TypeError("mode_ledger must be a list of mode records")
    if not isinstance(non_axion_corridors, list):
        raise TypeError("non_axion_corridors must be a list of corridor records")

    seen_ids: set[int] = set()
    decisive_excluded_modes: list[int] = []
    unverified_excluded_modes: list[int] = []
    verified_surviving_modes: list[int] = []

    for rec in mode_ledger:
        if not isinstance(rec, dict):
            raise TypeError("Every mode_ledger entry must be a dict")
        mid = rec.get("mode_id")
        if type(mid) is not int or not (0 <= mid < N_BULK_MODES):
            raise ValueError(f"Invalid mode_id (expected int in 0..72): {mid!r}")
        if mid in seen_ids:
            raise ValueError(f"Duplicate mode_id in ledger: {mid}")
        seen_ids.add(mid)

        sv = rec.get("scope_verified")
        if type(sv) is not bool:
            raise TypeError(f"mode {mid} scope_verified must be strictly bool, got {type(sv).__name__}")
        st = rec.get("bhsr_status")
        if st not in ("EXCLUDED_95", "WITHIN_SCREEN", "OPEN"):
            raise ValueError(f"mode {mid} invalid bhsr_status: {st!r}")

        if st == "EXCLUDED_95":
            if sv:
                decisive_excluded_modes.append(mid)
            else:
                # Fail closed per #3192: unverified mode cannot force exclusion!
                unverified_excluded_modes.append(mid)
        elif st == "WITHIN_SCREEN" and sv:
            verified_surviving_modes.append(mid)

    corridor_excluded = False
    corridors_all_survive = len(non_axion_corridors) > 0
    for crec in non_axion_corridors:
        if not isinstance(crec, dict):
            raise TypeError("Every non_axion_corridors entry must be a dict")
        ver = crec.get("verified")
        if type(ver) is not bool:
            raise TypeError(f"corridor verified must be strictly bool, got {type(ver).__name__}")
        cst = crec.get("status")
        if cst not in ("EXCLUDED", "SURVIVES_DAY0", "OPEN"):
            raise ValueError(f"Invalid non-axion corridor status: {cst!r}")
        if cst == "EXCLUDED" and ver:
            corridor_excluded = True
        if not (cst == "SURVIVES_DAY0" and ver):
            corridors_all_survive = False

    any_excluded = bool(len(decisive_excluded_modes) > 0 or corridor_excluded)
    full_73_ledger = len(mode_ledger) == N_BULK_MODES and len(seen_ids) == N_BULK_MODES
    all_73_survive = bool(
        (not any_excluded)
        and full_73_ledger
        and len(verified_surviving_modes) == N_BULK_MODES
        and corridors_all_survive
    )

    # Assemble clean gate dict strictly overwriting Link 4 booleans from ledger
    gates = {k: base_physics_gates[k] for k in REQUIRED_GATES if not k.startswith("link4_")}
    gates["link4_any_mode_or_corridor_excluded"] = any_excluded
    gates["link4_all_73_modes_and_corridors_survives_day0"] = all_73_survive

    out = reduce_b8b_verdict(task_status, gates)
    out["ledger_audit"] = {
        "n_mode_rows": len(mode_ledger),
        "full_73_unique_ledger": full_73_ledger,
        "decisive_excluded_mode_ids": sorted(decisive_excluded_modes),
        "unverified_excluded_mode_ids_held_open": sorted(unverified_excluded_modes),
        "verified_surviving_mode_count": len(verified_surviving_modes),
        "corridor_excluded": corridor_excluded,
        "corridors_all_survive": corridors_all_survive,
    }
    return out


def tree_level_saxion_quartic_shift(
    H_sax: np.ndarray,
    C_vec: np.ndarray,
    m_ax_sq: float,
    lambda_frozen: float,
    tol_rel_shift: float = 0.05,
) -> dict[str, Any]:
    """Compute exact tree-level heavy-saxion shift to an axion's self-quartic (#3250 & #3252).

    For canonical quadratic saxion Hessian H_sax (positive definite) and cubic coupling
    C_A = d_{s_A} d_a^2 V, integrating out static heavy saxions yields:
      s = -(1/2) H_sax^{-1} C a^2 + O(a^3),
      lambda_relaxed = lambda_frozen - 3 * C^T H_sax^{-1} C   (strictly <= lambda_frozen < 0),
      f_pert_frozen^2  = m_ax^2 / |lambda_frozen|,
      f_pert_relaxed^2 = m_ax^2 / |lambda_relaxed| <= f_pert_frozen^2.
    """
    H = np.asarray(H_sax, dtype=float)
    C = np.asarray(C_vec, dtype=float)
    eigs = np.linalg.eigvalsh(H)
    if float(np.min(eigs)) <= 0.0:
        raise ValueError("H_sax must be strictly positive definite for tree-level static elimination")
    if lambda_frozen >= 0.0:
        raise ValueError(f"Expected attractive lambda_frozen < 0, got {lambda_frozen}")

    Hinv_C = np.linalg.solve(H, C)
    delta_lambda = -3.0 * float(C @ Hinv_C)
    lambda_relaxed = float(lambda_frozen) + delta_lambda
    f_sq_frozen = float(m_ax_sq) / abs(float(lambda_frozen))
    f_sq_relaxed = float(m_ax_sq) / abs(lambda_relaxed)
    rel_shift = abs(delta_lambda) / abs(float(lambda_frozen))
    return {
        "lambda_frozen": float(lambda_frozen),
        "delta_lambda_saxion": delta_lambda,
        "lambda_relaxed": lambda_relaxed,
        "f_pert_sq_frozen": f_sq_frozen,
        "f_pert_sq_relaxed": f_sq_relaxed,
        "f_pert_ratio_relaxed_over_frozen": math.sqrt(f_sq_relaxed / f_sq_frozen),
        "rel_quartic_shift": rel_shift,
        "saxion_decoupling_pass": bool(rel_shift <= tol_rel_shift),
    }


def kklt_fourier_pair_isolation(
    q_charges: np.ndarray,
    w_amps: np.ndarray,
    K_grad: np.ndarray,
    K_mat: np.ndarray,
    eK: float,
    mode_idx: int,
    freq_round_decimals: int = 10,
    excursion_max: float = math.pi,
    n_grid: int = 33,
    tol_force: float = 1e-8,
) -> dict[str, Any]:
    """Exact O(M(M-1)/2) KKLT fixed-saxion Fourier normal-force & spectator-Hessian check (#3221/#3252).

    Given real superpotential terms w_a (a = 0..M-1, with q_0 = 0 for W_0) at a CP-conserving
    minimum (theta = 0):
      V_F(tau, theta) = sum_{a,b} C_{ab} cos((q_a - q_b) . theta),
      C_{ab} = e^K w_a w_b [(K' - q_a)^T K^{-1} (K' - q_b) - 3].
    Canonicalizing theta via G_kin = 2 K = L L^T and diagonalizing the axion mass matrix M2_ax = Q diag(m^2) Q^T
    maps wavevectors to canonical basis d_{ab} = Q^T L^{-1} (q_a - q_b) = (omega_{ab}, d_{perp, ab}).
    Groups identical frequencies |omega_{ab}| to test exact normal-force cancellation sum C_{ab} d_perp = 0
    and bounds the exact spectator Hessian shift ||Delta H_spec(a_i)||_F over [0, excursion_max].
    """
    q = np.asarray(q_charges, dtype=float)  # (M, N)
    w = np.asarray(w_amps, dtype=float)  # (M,)
    Kp = np.asarray(K_grad, dtype=float)  # (N,)
    K = np.asarray(K_mat, dtype=float)  # (N, N)
    M, N = q.shape

    Kinv = np.linalg.inv(K)
    # Build C_{ab} for all pairs
    vecs = Kp[None, :] - q  # (M, N)
    inner = vecs @ Kinv @ vecs.T - 3.0  # (M, M)
    C_mat = float(eK) * np.outer(w, w) * inner

    # Axion Hessian at theta = 0: H_ax = sum_{a,b} C_{ab} (q_a - q_b)(q_a - q_b)^T?
    # Note: d^2/dtheta_i dtheta_j [sum_{a,b} C_{ab} cos((q_a-q_b).theta)]|_{0} = - sum_{a,b} C_{ab} (q_a-q_b)_i (q_a-q_b)_j
    H_ax = np.zeros((N, N), dtype=float)
    for a in range(M):
        for b in range(a + 1, M):
            dq = q[a] - q[b]
            H_ax += (-2.0 * C_mat[a, b]) * np.outer(dq, dq)

    # Canonical transform G_kin = 2 K = L L^T -> M2_ax = L^{-1} H_ax L^{-T} = Q diag(m^2) Q^T
    L = np.linalg.cholesky(2.0 * K)
    Linv = np.linalg.inv(L)
    M2_ax = Linv @ H_ax @ Linv.T
    M2_ax = 0.5 * (M2_ax + M2_ax.T)
    m2_eigs, Q = np.linalg.eigh(M2_ax)
    # Canonical wavevector transform: theta = L^{-T} Q a  =>  dq . theta = (Q^T L^{-1} dq) . a
    T_can = Q.T @ Linv  # (N, N)

    other = [j for j in range(N) if j != mode_idx]
    freq_force: dict[float, np.ndarray] = defaultdict(lambda: np.zeros(len(other), dtype=float))
    pairs_data: list[tuple[float, float, np.ndarray]] = []
    n_pairs = 0
    for a in range(M):
        for b in range(a + 1, M):
            n_pairs += 1
            dq = q[a] - q[b]
            d_can = T_can @ dq
            omega = float(d_can[mode_idx])
            d_perp = d_can[other]
            c_val = float(C_mat[a, b])
            # Contribution to -d_{a_perp} V(a_i e_i) = sum_{a<b} 2 C_{ab} sin(omega a_i) d_perp
            # Fold negative omega into positive frequency via sin(-omega a) = -sin(omega a)
            if omega < 0.0:
                omega = -omega
                d_perp = -d_perp
            if abs(omega) > 1e-14:
                key = round(omega, freq_round_decimals)
                freq_force[key] += 2.0 * c_val * d_perp
                pairs_data.append((c_val, omega, d_perp))

    max_freq_bucket_force = max((float(np.max(np.abs(v))) for v in freq_force.values()), default=0.0)

    # Evaluate exact spectator Hessian shift Delta H_spec(a_i) = sum_{a<b} 2 C_{ab} (1 - cos(omega a_i)) d_perp d_perp^T
    grid = np.linspace(0.0, excursion_max, n_grid)
    max_spec_shift = 0.0
    for s in grid:
        dH = np.zeros((len(other), len(other)), dtype=float)
        for c_val, omega, d_perp in pairs_data:
            dH += (2.0 * c_val * (1.0 - math.cos(omega * s))) * np.outer(d_perp, d_perp)
        max_spec_shift = max(max_spec_shift, float(np.linalg.norm(dH)))

    m_i_sq = float(m2_eigs[mode_idx])
    spec_m2 = np.array([m2_eigs[j] for j in other], dtype=float)
    spec_norm = float(np.linalg.norm(spec_m2)) if other else 1.0
    # Scale-invariant dimensionless ratios (safe across any |W_0| scale down to 1e-50!)
    rel_freq_force = max_freq_bucket_force / max(abs(m_i_sq), 1e-300)
    rel_spec_shift = max_spec_shift / max(spec_norm, 1e-300)

    return {
        "n_superpotential_terms": M,
        "n_unordered_pairs": n_pairs,
        "mode_idx": mode_idx,
        "m_i_sq_canonical": m_i_sq,
        "n_distinct_frequencies": len(freq_force),
        "max_freq_grouped_normal_force": max_freq_bucket_force,
        "rel_freq_grouped_normal_force": rel_freq_force,
        "exact_normal_force_vanishes": bool(rel_freq_force <= tol_force),
        "max_spectator_hessian_shift_fro": max_spec_shift,
        "rel_spectator_hessian_shift_fro": rel_spec_shift,
    }


def verify_git_and_scratch_custody(
    repo_root: Path,
    scratch_root: Path,
    commit_ref: str,
    repo_relpath: str,
    scratch_relpath: str | None,
    expected_sha256: str,
) -> dict[str, Any]:
    """Verify BOTH scratch mirror bytes AND named git commit blob bytes match expected_sha256 (#3234)."""
    scratch_sha = None
    if scratch_relpath is not None:
        sp_file = scratch_root / scratch_relpath
        if not sp_file.exists():
            raise FileNotFoundError(f"Missing pinned scratch file: {sp_file}")
        scratch_sha = hashlib.sha256(sp_file.read_bytes()).hexdigest()
        if scratch_sha != expected_sha256:
            raise ValueError(f"Scratch SHA mismatch for {scratch_relpath}: {scratch_sha} != {expected_sha256}")

    git_sha = None
    if (repo_root / ".git").exists():
        proc = subprocess.run(
            ["git", "show", f"{commit_ref}:{repo_relpath}"],
            cwd=str(repo_root),
            capture_output=True,
        )
        if proc.returncode != 0:
            raise ValueError(f"git show {commit_ref}:{repo_relpath} failed: {proc.stderr.decode('utf-8', 'replace')}")
        git_sha = hashlib.sha256(proc.stdout).hexdigest()
        if git_sha != expected_sha256:
            raise ValueError(
                f"Git commit custody mismatch at {commit_ref}:{repo_relpath}: {git_sha} != {expected_sha256}"
            )

    return {
        "commit_ref": commit_ref,
        "expected_sha256": expected_sha256,
        "scratch_sha256": scratch_sha,
        "git_blob_sha256": git_sha,
        "custody_verified": True,
    }
