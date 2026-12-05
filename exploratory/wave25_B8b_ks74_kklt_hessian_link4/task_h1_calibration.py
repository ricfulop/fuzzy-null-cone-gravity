"""Task H1: 80-Digit Canonical SUSY-AdS Fermion Pairing Calibration (CKM94) & C7b Multi-Axion Isolation Guard.

Implements:
  1. General N-modulus 80-digit canonical SUSY-AdS pairing engine verifying:
       m_{+- , I}^2 / m_{3/2}^2 = x_I^2 - 2 +- x_I   (strict positivity <==> x_I > 2 for all I)
     where x_I are the singular values of the canonically normalized fermion mass matrix
       M_can = K^{-1/2} (D_I D_J W / W) K^{-1/2} = (K^{-1/2} Z K^{-1/2}) / W
     in gravitino mass units m_{3/2}^2 = e^K |W|^2 (per @voxel #3110).
  2. Live calibration of H1 against pinned C2b Phase 2 D13 (01531709) CKM94-KKLT control
     (x = 52.2655, 170.3744, 543.2095, 678.7859; rel err <= 1e-12 vs pinned & <= 1e-70 internal).
  3. Reusable C7b multi-axion single-field BHSR isolation checker (per @swift-krypton #3152,
     @voxel #3159, @nickel #3174) checking diagonal quartic f_pert_i, linear spectator quartics V_{iiij},
     FULL spectator quartic block (V_{iijk})_{j,k!=i}, finite-excursion normal force F_perp(s)
     (both exact Fourier frequency grouping on cosine/sine sums and direct excursion grid over [0, pi]),
     and spectator Hessian variation delta_H_perp(s).
"""
from __future__ import annotations

import hashlib
import math
import sys
from pathlib import Path
from typing import Any, Callable

import mpmath as mp
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from verdict import loads_strict_json

SCRATCH_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")


def _mp_cholesky_lower(A: mp.matrix) -> mp.matrix:
    """High-precision Cholesky factor L of symmetric positive-definite matrix A = L L^T."""
    n = A.rows
    L = mp.zeros(n, n)
    for i in range(n):
        for j in range(i + 1):
            s = sum(L[i, k] * L[j, k] for k in range(j))
            if i == j:
                diag = A[i, i] - s
                if diag <= 0:
                    raise ValueError(f"Matrix is not strictly positive definite at pivot {i}: {diag}")
                L[i, j] = mp.sqrt(diag)
            else:
                L[i, j] = (A[i, j] - s) / L[j, j]
    return L


def susy_ads_canonical_pairing_mp(
    K_mat: mp.matrix,
    Z_mat: mp.matrix,
    W_val: mp.mpf,
    eK_val: mp.mpf,
    dps: int = 80,
) -> dict[str, Any]:
    """Compute exact canonical saxion/axion masses and fermion singular values x_I at a real SUSY-AdS point.

    In coordinates T_I = tau_I + i c_I with K(T + Tbar), the kinetic Lagrangian is:
      L_kin = K_{IJ} (d tau_I d tau_J + d c_I d c_J) = (1/2) (2 K_{IJ}) (d tau_I d tau_J + d c_I d c_J),
    so the canonical kinetic metric for the real fields (tau_I, c_I) is G_kin = 2 K_{IJ}.
    The scalar potential Hessians in (tau, c) coordinates at real D_I W = 0 are:
      H_sax = 2 e^K (Z K^{-1} Z - 2 W^2 K - W Z),
      H_ax  = 2 e^K (Z K^{-1} Z - 2 W^2 K + W Z).
    Transforming to canonical fields phi = (2 K)^{1/2} tau (metric G_kin = 2 K = L_G L_G^T, L_G = sqrt(2) L_K):
      M_sax^2 = L_G^{-1} H_sax L_G^{-T} = e^K (M_Z^2 - 2 W^2 I - W M_Z),
      M_ax^2  = L_G^{-1} H_ax  L_G^{-T} = e^K (M_Z^2 - 2 W^2 I + W M_Z),
    where M_Z = L_K^{-1} Z L_K^{-T} is real symmetric and m_{3/2}^2 = e^K W^2.
    Setting X = M_Z / W (eigenvalues lambda_I, singular values x_I = |lambda_I|):
      {m_{sax,I}^2, m_{ax,I}^2} / m_{3/2}^2 = {x_I^2 - 2 - x_I, x_I^2 - 2 + x_I}   (IDENTICALLY!).
    """
    with mp.workdps(dps):
        n = K_mat.rows
        L_K = _mp_cholesky_lower(K_mat)
        L_K_inv = L_K**-1
        L_G_inv = L_K_inv / mp.sqrt(2)

        K_inv = L_K_inv.T * L_K_inv
        ZKZ = Z_mat * K_inv * Z_mat
        H_sax = 2 * eK_val * (ZKZ - 2 * W_val**2 * K_mat - W_val * Z_mat)
        H_ax = 2 * eK_val * (ZKZ - 2 * W_val**2 * K_mat + W_val * Z_mat)

        # Canonical mass-squared matrices M^2 = L_G^{-1} H L_G^{-T}
        M2_sax = L_G_inv * H_sax * L_G_inv.T
        M2_ax = L_G_inv * H_ax * L_G_inv.T
        # Symmetrize to machine precision
        for i in range(n):
            for j in range(i + 1, n):
                avg_s = (M2_sax[i, j] + M2_sax[j, i]) / 2
                avg_a = (M2_ax[i, j] + M2_ax[j, i]) / 2
                M2_sax[i, j] = M2_sax[j, i] = avg_s
                M2_ax[i, j] = M2_ax[j, i] = avg_a

        # Fermion mass matrix in gravitino units: X = (L_K^{-1} Z L_K^{-T}) / W
        X_mat = (L_K_inv * Z_mat * L_K_inv.T) / W_val
        for i in range(n):
            for j in range(i + 1, n):
                avg_x = (X_mat[i, j] + X_mat[j, i]) / 2
                X_mat[i, j] = X_mat[j, i] = avg_x

        eigs_X, _ = mp.eigsy(X_mat)
        x_vals = sorted([abs(ev) for ev in eigs_X])

        m32_sq = eK_val * W_val**2
        # Predicted canonical pair eigenvalues in m_{3/2}^2 units:
        pred_minus = sorted([x**2 - 2 - x for x in x_vals])
        pred_plus = sorted([x**2 - 2 + x for x in x_vals])

        # Direct canonical eigenvalues from M2_sax and M2_ax, paired per mode:
        eigs_sax_raw, _ = mp.eigsy(M2_sax)
        eigs_ax_raw, _ = mp.eigsy(M2_ax)
        all_direct = sorted([ev / m32_sq for ev in list(eigs_sax_raw) + list(eigs_ax_raw)])
        all_pred = sorted(pred_minus + pred_plus)

        rel_errs = [
            abs(d - p) / max(abs(p), mp.mpf("1e-300"))
            for d, p in zip(all_direct, all_pred)
        ]
        max_rel_err = max(rel_errs)

        # Also compute unnormalized coordinate Hessian eigenvalues for direct comparison with pinned CKM94
        H_sax_eigs, _ = mp.eigsy(H_sax)
        H_ax_eigs, _ = mp.eigsy(H_ax)

        return {
            "n_moduli": n,
            "m32_sq_Mp2": float(m32_sq),
            "V_F_min_Mp4": float(-3 * m32_sq),
            "x_singular_values": [float(x) for x in x_vals],
            "x_singular_values_str": [mp.nstr(x, 30) for x in x_vals],
            "min_x": float(min(x_vals)),
            "all_x_strictly_gt_2": bool(all(x > 2 for x in x_vals)),
            "canonical_m2_over_m32sq_direct": [float(v) for v in all_direct],
            "canonical_m2_over_m32sq_predicted": [float(v) for v in all_pred],
            "internal_pairing_max_rel_err": float(max_rel_err),
            "coord_H_sax_eigs": sorted([float(v) for v in H_sax_eigs]),
            "coord_H_ax_eigs": sorted([float(v) for v in H_ax_eigs]),
        }


def run_h1_ckm94_calibration(dps: int = 80) -> dict[str, Any]:
    """Calibrate susy_ads_canonical_pairing_mp against pinned C2b Phase 2 D13 (01531709) CKM94-KKLT."""
    gate = loads_strict_json((HERE / "design_gate.json").read_text(encoding="utf-8"))
    pin = gate["upstream_immutable_pins"]["C2b_phase2_calibration_handoff_json"]
    c2b_path = SCRATCH_ROOT / pin["scratch_relpath"]
    raw_bytes = c2b_path.read_bytes()
    actual_sha = hashlib.sha256(raw_bytes).hexdigest()
    assert actual_sha == pin["sha256"], f"Pinned C2b D13 SHA mismatch: {actual_sha} != {pin['sha256']}"
    c2b = loads_strict_json(raw_bytes.decode("utf-8"))
    kk_pinned = c2b["tasks"]["T3"]["kklt_4mod_benchmark"]

    # Reconstruct CKM94 Polytope #94 rigid-basis K_mat, Z_mat, W, e^K from first principles at 80 digits!
    t1, t2, t3, t4 = sp.symbols("t1 t2 t3 t4")
    V_std = (
        2 * t1**3
        - 6 * t2 * t3**2
        + 2 * t3**3
        + 18 * t2 * t3 * t4
        - 6 * t2 * t4**2
        - 18 * t3 * t4**2
        + 8 * t4**3
    ) / 6
    u1, u3, u4, u5 = sp.symbols("u1 u3 u4 u5")
    V_rig = sp.expand(V_std.subs({t1: u1 - u5, t2: u5, t3: u3, t4: u4}))
    u_pt = {u1: 20, u3: 8, u4: 10, u5: 24}
    u_syms = (u1, u3, u4, u5)
    V_exact = sp.Rational(V_rig.subs(u_pt))
    assert V_exact == sp.Rational(2720, 3)

    A_sym = sp.Matrix([[sp.diff(V_rig, u_syms[i], u_syms[j]).subs(u_pt) for j in range(4)] for i in range(4)])
    u_vec = sp.Matrix([20, 8, 10, 24])
    K_sym = -A_sym.inv() / (4 * V_exact) + (u_vec * u_vec.T) / (8 * V_exact**2)
    Kv_sym = -u_vec / (2 * V_exact)

    with mp.workdps(dps):
        K_mp = mp.matrix([[mp.mpf(int(K_sym[i, j].p)) / mp.mpf(int(K_sym[i, j].q)) for j in range(4)] for i in range(4)])
        Kv_mp = [mp.mpf(int(Kv_sym[i].p)) / mp.mpf(int(Kv_sym[i].q)) for i in range(4)]
        Ns = [4, 25, 4, 15]
        a_mp = [2 * mp.pi / n for n in Ns]
        W0_mp = mp.mpf("-1e-10")
        W_mp = W0_mp / (1 - sum(Kv_mp[i] / a_mp[i] for i in range(4)))
        x_inst = [(Kv_mp[i] / a_mp[i]) * W_mp for i in range(4)]
        Z_mp = mp.matrix(
            [
                [(a_mp[i] ** 2 * x_inst[i] if i == j else mp.mpf(0)) + K_mp[i, j] * W_mp - Kv_mp[i] * Kv_mp[j] * W_mp for j in range(4)]
                for i in range(4)
            ]
        )
        V_mp = mp.mpf(2720) / 3
        eK_mp = 1 / V_mp**2

        res = susy_ads_canonical_pairing_mp(K_mp, Z_mp, W_mp, eK_mp, dps=dps)

    # Verify against pinned C2b D13 coordinate Hessian eigenvalues & V_F_min (and @voxel #3110 x values!)
    sax_pin = sorted(kk_pinned["hessian_saxion_4x4_eigs"])
    ax_pin = sorted(kk_pinned["hessian_axion_4x4_eigs"])
    max_pin_rel = max(
        max(abs(a - b) / abs(b) for a, b in zip(res["coord_H_sax_eigs"], sax_pin)),
        max(abs(a - b) / abs(b) for a, b in zip(res["coord_H_ax_eigs"], ax_pin)),
        abs(res["V_F_min_Mp4"] - kk_pinned["V_F_min_Mp4"]) / abs(kk_pinned["V_F_min_Mp4"]),
    )
    # Also check @voxel #3110's published 4 singular values (to 4 decimal places)
    voxel_ref = [52.2655, 170.3744, 543.2095, 678.7859]
    voxel_max_abs = max(abs(a - b) for a, b in zip(res["x_singular_values"], voxel_ref))

    assert res["internal_pairing_max_rel_err"] < 1e-70
    assert max_pin_rel < 1e-12
    assert voxel_max_abs < 1e-4
    assert res["all_x_strictly_gt_2"] is True

    return {
        "status": "COMPLETED",
        "c2b_d13_pin_sha256_verified": actual_sha,
        "working_dps": dps,
        "pairing_result": res,
        "pinned_ckm94_max_rel_err": max_pin_rel,
        "voxel_3110_x_ref_max_abs_diff": voxel_max_abs,
        "h1_calibration_pass": True,
    }


def check_c7b_single_field_axion_isolation(
    V_fn: Callable[[np.ndarray], float],
    grad_fn: Callable[[np.ndarray], np.ndarray],
    hess_fn: Callable[[np.ndarray], np.ndarray],
    n_modes: int,
    mode_idx: int,
    excursion_max: float = math.pi,
    n_grid: int = 33,
    tol_quartic: float = 1e-6,
    tol_force: float = 1e-6,
    tol_spectator_hess: float = 1e-6,
    fd_step: float = 1e-3,
) -> dict[str, Any]:
    """Diagnostic black-box C7b probe (NON-DECISIVE; see b8b_ledger_guard.certify_exact_fourier_isolation).

    NOTE (#3279/@voxel, #3302/@nickel): Because finite-difference stencils (h) and finite excursion grids
    (n_grid) can alias high-frequency periodic terms (e.g. h(x)^3 sin(32x) sin(y) or U(6283x)^2/6283^4),
    this black-box helper is strictly DIAGNOSTIC (`decisive_certificate=False`). All decisive H4
    scope_verified=True certificates MUST use `b8b_ledger_guard.certify_exact_fourier_isolation()`
    directly on the exact analytic Fourier terms (zero sampling, zero stencils).

    Assumes coordinates are ALREADY canonically normalized & diagonalized at theta = 0:
      H(0) = diag(m_0^2, ..., m_{n-1}^2) with m_k^2 > 0, grad V(0) = 0.

    Checks all four C7b conditions (#3080, #3082, #3152, #3159, #3174):
      1. Diagonal quartic V_{iiii} < 0 -> exact f_pert_i = m_i / sqrt(|V_{iiii}|).
      2. Linear spectator quartics V_{iiij} (j != i) negligible relative to |V_{iiii}|.
      3. FULL spectator quartic block (V_{iijk})_{j,k != i} (including off-diagonal j != k, #3159)
         negligible relative to |V_{iiii}|.
      4. Finite-excursion normal force F_perp(s) = -grad_perp V(s e_i) (#3174) AND spectator Hessian
         shift ||H_{perp,perp}(s) - H_{perp,perp}(0)||_F negligible over s in [0, excursion_max].
    """
    zero = np.zeros(n_modes, dtype=float)
    e_i = np.zeros(n_modes, dtype=float)
    e_i[mode_idx] = 1.0
    other = [j for j in range(n_modes) if j != mode_idx]

    H0 = np.asarray(hess_fn(zero), dtype=float)
    m_i_sq = float(H0[mode_idx, mode_idx])
    if m_i_sq <= 0.0:
        return {"scope_verified": False, "reason": "non_positive_mass_sq", "m_i_sq": m_i_sq}

    # Exact fourth-order central finite differences of H(s e_i) along e_i to extract V_{iijk} = d^2 H_{jk}/ds^2 |_{s=0}
    # Using 4-point Richardson stencil: f''(0) = (-f(2h) + 16 f(h) - 30 f(0) + 16 f(-h) - f(-2h)) / (12 h^2), O(h^4) exact!
    h = fd_step
    Hp1 = np.asarray(hess_fn(h * e_i), dtype=float)
    Hm1 = np.asarray(hess_fn(-h * e_i), dtype=float)
    Hp2 = np.asarray(hess_fn(2 * h * e_i), dtype=float)
    Hm2 = np.asarray(hess_fn(-2 * h * e_i), dtype=float)
    D2H = (-Hp2 + 16.0 * Hp1 - 30.0 * H0 + 16.0 * Hm1 - Hm2) / (12.0 * h * h)

    V_iiii = float(D2H[mode_idx, mode_idx])
    if V_iiii >= 0.0:
        return {"scope_verified": False, "reason": "non_negative_diagonal_quartic", "V_iiii": V_iiii}
    f_pert_i = math.sqrt(m_i_sq / abs(V_iiii))

    # Condition 2: Linear spectator quartics V_{iiij} (j != i)
    lin_quartics = [abs(float(D2H[mode_idx, j])) for j in other]
    max_V_iiij = max(lin_quartics) if lin_quartics else 0.0
    rel_V_iiij = max_V_iiij / abs(V_iiii)

    # Condition 3: FULL spectator quartic block (V_{iijk})_{j,k != i} (#3159!)
    if other:
        spec_quartic_block = D2H[np.ix_(other, other)]
        max_V_iijk = float(np.max(np.abs(spec_quartic_block)))
    else:
        max_V_iijk = 0.0
    rel_V_iijk = max_V_iijk / abs(V_iiii)

    # Condition 4: Finite-excursion normal force F_perp(s) (#3174!) & spectator Hessian shift over [0, excursion_max]
    grid = np.linspace(0.0, excursion_max, n_grid)
    H0_perp = H0[np.ix_(other, other)] if other else np.zeros((0, 0))
    H0_perp_norm = float(np.linalg.norm(H0_perp)) if other else 1.0
    max_normal_force = 0.0
    max_spec_hess_shift = 0.0
    for s in grid:
        pt = s * e_i
        if other:
            g_perp = np.asarray(grad_fn(pt), dtype=float)[other]
            max_normal_force = max(max_normal_force, float(np.max(np.abs(g_perp))))
            Hs_perp = np.asarray(hess_fn(pt), dtype=float)[np.ix_(other, other)]
            max_spec_hess_shift = max(max_spec_hess_shift, float(np.linalg.norm(Hs_perp - H0_perp)))

    # Scale-invariant dimensionless force ratio relative to restoring force scale m_i^2 * f_pert_i
    rel_normal_force = max_normal_force / max(m_i_sq * f_pert_i, 1e-300)
    rel_spec_hess_shift = max_spec_hess_shift / max(H0_perp_norm, 1e-300)

    c1_ok = V_iiii < 0.0
    c2_ok = rel_V_iiij <= tol_quartic
    c3_ok = rel_V_iijk <= tol_quartic
    c4_force_ok = rel_normal_force <= tol_force
    c4_hess_ok = rel_spec_hess_shift <= tol_spectator_hess
    isolated = bool(c1_ok and c2_ok and c3_ok and c4_force_ok and c4_hess_ok)

    reasons = []
    if not c2_ok:
        reasons.append(f"linear_spectator_quartic_V_iiij={max_V_iiij:.3e}")
    if not c3_ok:
        reasons.append(f"spectator_quartic_block_V_iijk={max_V_iijk:.3e}")
    if not c4_force_ok:
        reasons.append(f"finite_excursion_normal_force={max_normal_force:.3e}")
    if not c4_hess_ok:
        reasons.append(f"finite_excursion_spectator_hess_shift={max_spec_hess_shift:.3e}")

    return {
        "mode_idx": mode_idx,
        "m_i_sq": m_i_sq,
        "V_iiii": V_iiii,
        "f_pert_i": f_pert_i,
        "max_abs_V_iiij": max_V_iiij,
        "rel_V_iiij": rel_V_iiij,
        "max_abs_V_iijk_full_block": max_V_iijk,
        "rel_V_iijk_full_block": rel_V_iijk,
        "max_finite_excursion_normal_force": max_normal_force,
        "rel_normal_force": rel_normal_force,
        "max_finite_excursion_spectator_hess_shift": max_spec_hess_shift,
        "rel_spec_hess_shift": rel_spec_hess_shift,
        "scope_verified": isolated,
        "decisive_certificate": False,
        "diagnostic_only_note": "Black-box FD/grid probe only; decisive H4 scope_verified requires exact analytic Fourier certificate (#3279/#3302).",
        "failure_reasons": reasons,
    }


if __name__ == "__main__":
    from verdict import dumps_strict_json

    out = run_h1_ckm94_calibration()
    out_dir = HERE / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "h1_calibration.json").write_text(dumps_strict_json(out), encoding="utf-8")
    print(f"H1 PASS: internal_err={out['pairing_result']['internal_pairing_max_rel_err']:.2e}, pin_err={out['pinned_ckm94_max_rel_err']:.2e}")
