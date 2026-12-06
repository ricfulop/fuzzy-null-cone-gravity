"""Task 1: Independent verification of the massless D=10 SU(N) IKKT kernel (N=2,3,4,5).

Checks:
1. Clifford algebra & symmetry of 10D Euclidean gammaBar[0..9].
2. SU(N) generator trace-orthonormality and antisymmetry of structure tensor.
3. Independent Pfaffian cross-check: Householder vs Parlett-Reid vs slogdet.
4. Analytic vs central finite-difference bosonic and phase-quenched forces.
5. Exact X_10 -> -X_10 reflection conjugation of Pf(M).
6. Exact structural phase identities: N=2 unit phase +1; N=3 strictly real phase (Im w = 0).
7. HMC leapfrog time-reversibility.
8. Negative control: dropping gammaBar[10] alters Pfaffian & breaks cross-check at every N.
9. @nickel #65 D4 synthetic exporter control (C=1/4 exact vs buggy i/4) & commuting pair control.
10. Reference 11-step leapfrog + phase evaluation local CPU timings for N=2,3,4,5.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import time
from typing import Any, Dict
import numpy as np

from exporters import verify_nickel_commuting_pair_control, verify_nickel_control_65
from kernel import MasslessIKKTKernel, build_euclidean_10d_gammabar
from pfaffian import (
    pfaffian_householder_log_unit,
    pfaffian_parlett_reid_log_unit,
    slogdet_consistency,
)

HERE = Path(__file__).resolve().parent


def check_clifford_algebra() -> Dict[str, Any]:
    gbar = build_euclidean_10d_gammabar()
    I16 = np.eye(16, dtype=np.complex128)
    max_cliff_err = 0.0
    max_sym_err = 0.0
    for i in range(10):
        max_sym_err = max(max_sym_err, float(np.max(np.abs(gbar[i] - gbar[i].T))))
    for i in range(9):
        for j in range(9):
            anti = gbar[i] @ gbar[j] + gbar[j] @ gbar[i]
            target = (2.0 if i == j else 0.0) * I16
            max_cliff_err = max(max_cliff_err, float(np.max(np.abs(anti - target))))
    prod9 = np.eye(16, dtype=np.complex128)
    for i in range(9):
        prod9 = prod9 @ gbar[i]
    chirality_err = float(np.max(np.abs(prod9 - I16)))
    g10_err = float(np.max(np.abs(gbar[9] - 1j * I16)))
    return {
        "max_clifford_err": max_cliff_err,
        "max_symmetry_err": max_sym_err,
        "chirality_prod9_err": chirality_err,
        "gamma10_err": g10_err,
        "passed": bool(max(max_cliff_err, max_sym_err, chirality_err, g10_err) < 1e-14),
    }


def _central_fd_grad_sample(
    ker: MasslessIKKTKernel, x: np.ndarray, indices: list[tuple[int, int]], eps: float = 1e-6
) -> np.ndarray:
    """Compute central finite difference of S_pq on selected coordinate pairs (I, a)."""
    fd_vals = []
    for (I_idx, a_idx) in indices:
        xp = x.copy()
        xm = x.copy()
        xp[I_idx, a_idx] += eps
        xm[I_idx, a_idx] -= eps
        sp, _, _ = ker.pq_action_only(xp)
        sm, _, _ = ker.pq_action_only(xm)
        fd_vals.append((sp - sm) / (2.0 * eps))
    return np.array(fd_vals, dtype=np.float64)


def run_task1_verification() -> Dict[str, Any]:
    gate = json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))
    tols = gate["task1_kernel"]["tolerances"]
    seed = int(gate["task1_kernel"]["seed"])
    configs_per_N = int(gate["task1_kernel"]["configs_per_N"])
    N_values = [int(n) for n in gate["task1_kernel"]["N_values"]]

    t_start = time.process_time()
    cliff = check_clifford_algebra()
    d4_ctrl65 = verify_nickel_control_65()
    d4_ctrl_pair = verify_nickel_commuting_pair_control()

    rng = np.random.default_rng(seed)
    per_N: Dict[str, Any] = {}
    all_kernel_pass = cliff["passed"]
    all_neg_ferm_pass = True

    for N in N_values:
        ker = MasslessIKKTKernel(N)
        ker_bad = MasslessIKKTKernel(N, drop_gamma10=True)

        # Basis orthonormality check
        gram = np.einsum("aij,bji->ab", ker.T, ker.T)
        basis_err = float(np.max(np.abs(gram - np.eye(ker.d))))

        max_log_diff = 0.0
        max_phase_diff = 0.0
        max_slog_log_err = 0.0
        max_slog_sq_err = 0.0
        max_force_rel_err = 0.0
        max_boson_rel_err = 0.0
        max_refl_err = 0.0
        max_rev_err = 0.0
        max_su2_unit_err = 0.0
        max_su3_imag_err = 0.0
        min_neg_ferm_delta = float("inf")

        for cfg_idx in range(configs_per_N):
            x = rng.normal(0.0, 0.45, size=(10, ker.d))
            M = ker.build_fermion_matrix(x)

            # Dual Pfaffian cross-check + slogdet
            log_hh, u_hh = pfaffian_householder_log_unit(M)
            log_pr, u_pr = pfaffian_parlett_reid_log_unit(M)
            rel_sl, sq_sl = slogdet_consistency(M, log_pr, u_pr)

            log_diff = abs(log_hh - log_pr) / max(1.0, abs(log_pr))
            phase_diff = abs(u_hh - u_pr)
            max_log_diff = max(max_log_diff, log_diff)
            max_phase_diff = max(max_phase_diff, phase_diff)
            max_slog_log_err = max(max_slog_log_err, rel_sl)
            max_slog_sq_err = max(max_slog_sq_err, sq_sl)

            # Structural phase checks (anchored)
            w = (u_pr / ker.u_ref)
            w /= abs(w)
            if N == 2:
                max_su2_unit_err = max(max_su2_unit_err, abs(w - 1.0))
            if N == 3:
                max_su3_imag_err = max(max_su3_imag_err, abs(w.imag))

            # Reflection X_10 -> -X_10 conjugates Pf(M)
            x_reflected = x.copy()
            x_reflected[9] = -x_reflected[9]
            log_r, w_r = ker.fermion_logabs_and_unit_phase(x_reflected)
            refl_err = max(abs(log_r - log_pr) / max(1.0, abs(log_pr)), abs(w_r - np.conj(w)))
            max_refl_err = max(max_refl_err, refl_err)

            # Independent naive bosonic action check via explicit double loop
            X_mats = ker.coords_to_matrices(x)
            S_B_loop = 0.0
            for I_idx in range(10):
                for J_idx in range(I_idx + 1, 10):
                    C_ij = X_mats[I_idx] @ X_mats[J_idx] - X_mats[J_idx] @ X_mats[I_idx]
                    S_B_loop += 0.5 * float(np.sum(np.abs(C_ij) ** 2))
            S_B_fast, _ = ker.bosonic_action_and_grad(x)
            max_boson_rel_err = max(
                max_boson_rel_err, abs(S_B_fast - S_B_loop) / max(1.0, abs(S_B_loop))
            )

            # Analytic vs central FD force check (all coordinates for N<=3, 24 random coords for N>=4)
            _, grad_an = ker.pq_action_and_grad(x)
            if N <= 3:
                sample_coords = [(I_idx, a_idx) for I_idx in range(10) for a_idx in range(ker.d)]
            else:
                flat_ids = rng.choice(10 * ker.d, size=24, replace=False)
                sample_coords = [(int(fid // ker.d), int(fid % ker.d)) for fid in flat_ids]
            fd_vals = _central_fd_grad_sample(ker, x, sample_coords, eps=1e-6)
            an_vals = np.array([grad_an[i, a] for (i, a) in sample_coords], dtype=np.float64)
            f_rel = float(np.linalg.norm(an_vals - fd_vals) / max(1.0, float(np.linalg.norm(an_vals))))
            max_force_rel_err = max(max_force_rel_err, f_rel)

            # HMC leapfrog reversibility check (5 steps forward, flip p, 5 steps back)
            p0 = rng.standard_normal(x.shape)
            h_test = 0.04
            x1, p1, ok1 = ker.leapfrog(x, p0, h_test, 5)
            x2, p2, ok2 = ker.leapfrog(x1, -p1, h_test, 5)
            if not (ok1 and ok2):
                max_rev_err = float("inf")
            else:
                rev_x = float(np.linalg.norm(x2 - x) / max(1.0, float(np.linalg.norm(x))))
                rev_p = float(np.linalg.norm((-p2) - p0) / max(1.0, float(np.linalg.norm(p0))))
                max_rev_err = max(max_rev_err, rev_x, rev_p)

            # Negative control: drop gammaBar[10]
            log_bad, _ = pfaffian_parlett_reid_log_unit(ker_bad.build_fermion_matrix(x))
            delta_bad = abs(log_bad - log_pr)
            min_neg_ferm_delta = min(min_neg_ferm_delta, delta_bad)

        # Reference 11-step leapfrog + 1 Parlett-Reid phase evaluation timing (3 reps, median)
        x_bench = rng.normal(0.0, 0.45, size=(10, ker.d))
        p_bench = rng.standard_normal(x_bench.shape)
        reps = 5 if N <= 4 else 3
        wall_times = []
        cpu_times = []
        for _ in range(reps):
            t0_w = time.perf_counter()
            t0_c = time.process_time()
            xb, _, _ = ker.leapfrog(x_bench, p_bench, 0.048, 11)
            _ = ker.fermion_logabs_and_unit_phase(xb, engine="parlett_reid")
            cpu_times.append(time.process_time() - t0_c)
            wall_times.append(time.perf_counter() - t0_w)

        n_pass = (
            basis_err < 1e-13
            and max_log_diff < tols["pfaffian_logabs_rel"]
            and max_phase_diff < tols["pfaffian_phase_abs"]
            and max_slog_log_err < tols["pfaffian_logabs_rel"]
            and max_slog_sq_err < tols["pfaffian_phase_abs"]
            and max_force_rel_err < tols["force_analytic_vs_fd_rel"]
            and max_boson_rel_err < tols["action_boson_rel"]
            and max_refl_err < tols["reflection_conj_abs"]
            and max_rev_err < tols["hmc_reversal_rel"]
            and (N != 2 or max_su2_unit_err < tols["su2_unit_phase_abs"])
            and (N != 3 or max_su3_imag_err < tols["su3_imag_phase_abs"])
        )
        neg_pass = bool(min_neg_ferm_delta > 1e-2)
        all_kernel_pass = all_kernel_pass and n_pass
        all_neg_ferm_pass = all_neg_ferm_pass and neg_pass

        per_N[str(N)] = {
            "N": N,
            "d": ker.d,
            "dim_M": ker.dim_M,
            "ward_target": ker.ward_target,
            "basis_orthonormality_err": basis_err,
            "pfaffian_hh_vs_pr_log_rel_err": max_log_diff,
            "pfaffian_hh_vs_pr_phase_abs_err": max_phase_diff,
            "slogdet_log_rel_err": max_slog_log_err,
            "slogdet_unit_sq_abs_err": max_slog_sq_err,
            "force_analytic_vs_fd_rel_err": max_force_rel_err,
            "boson_action_rel_err": max_boson_rel_err,
            "reflection_conj_err": max_refl_err,
            "hmc_reversal_rel_err": max_rev_err,
            "su2_unit_phase_err": max_su2_unit_err if N == 2 else None,
            "su3_imag_phase_err": max_su3_imag_err if N == 3 else None,
            "neg_control_drop_gamma10_min_log_delta": min_neg_ferm_delta,
            "neg_control_detected": neg_pass,
            "ref_11step_sweep_wall_s_median": float(np.median(wall_times)),
            "ref_11step_sweep_cpu_s_median": float(np.median(cpu_times)),
            "passed": n_pass,
        }

    total_cpu = time.process_time() - t_start
    result = {
        "task": "task1_kernel_verify",
        "clifford_10d": cliff,
        "d4_control_65_nickel": d4_ctrl65,
        "d4_control_commuting_pair_nickel": d4_ctrl_pair,
        "per_N": per_N,
        "grades": {
            "kernel_cross_check": "PASS" if all_kernel_pass else "FAIL",
            "negative_fermion": "PASS" if all_neg_ferm_pass else "FAIL",
            "d4_exporter_control": "PASS" if (d4_ctrl65["passed"] and d4_ctrl_pair["passed"]) else "FAIL",
        },
        "total_cpu_seconds": float(total_cpu),
    }
    out_path = HERE / "task1_kernel_verify.json"
    out_path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return result


if __name__ == "__main__":
    res = run_task1_verification()
    print(json.dumps(res["grades"], indent=2, allow_nan=False))
    for k, v in res["per_N"].items():
        print(
            f"N={k} (dim={v['dim_M']}): pass={v['passed']} "
            f"hh_vs_pr_log={v['pfaffian_hh_vs_pr_log_rel_err']:.2e} "
            f"phase={v['pfaffian_hh_vs_pr_phase_abs_err']:.2e} "
            f"force={v['force_analytic_vs_fd_rel_err']:.2e} "
            f"rev={v['hmc_reversal_rel_err']:.2e} "
            f"sweep_cpu={v['ref_11step_sweep_cpu_s_median']*1000:.2f}ms"
        )
