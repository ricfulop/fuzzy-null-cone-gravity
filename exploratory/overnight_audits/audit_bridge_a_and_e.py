#!/usr/bin/env python3
"""Independent Adversarial Red-Team Audit of ToE Bridges A and E.

Runs 100% locally on CPU with zero GPU/Modal launches, zero modifications to
Bridge A/E worktrees or manuscripts, and strict regulator non-equivalence.

Audit scope:
  Bridge A (d5ce763, explore/toe-bridgeA-ds-p2-p4):
    - Live rerun parity vs persisted JSON
    - Unnormalized survival_prob projection artifact in lambda_nariai_covariance_scan
    - Ceiling-spectator loophole at j_max=8 across energies near E_Nariai = 16*pi
    - Bounded Nariai GSL upper-ceiling turnover at high k_cl / tighter E_Nariai
    - 50-digit mpmath SdS geometry + Horowitz-Polchinski P2<->P4 sensitivity

  Bridge E (c5f16c8, explore/bridgeE-tensor-spectrum-geometry):
    - Pillar 1 H_local ~ R_*^2 geometric Euler triangulation decomposition
    - Pillar 4 basis-independent min_{(a,b)} S_13(a|s> + b|t>) finite-k Plucker check
    - Pillar 3 SU(2) 3-matrix BMN Fock truncation convergence (n_cut = 3 -> 4)
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import mpmath as mp
import numpy as np
from scipy import linalg as sp_linalg
from scipy import optimize, sparse
from scipy.spatial import ConvexHull

REPO_ROOT = Path(__file__).resolve().parents[2]
_REPO_BRIDGE_A = REPO_ROOT / "exploratory" / "toe_bridges" / "bridgeA_ds_p2_p4"
_REPO_BRIDGE_E = REPO_ROOT / "exploratory" / "toe_bridges" / "bridgeE_tensor_spectrum_geometry"
BRIDGE_A_DIR = (
    _REPO_BRIDGE_A
    if (_REPO_BRIDGE_A / "bridgeA_ds_p2_p4_lab.py").is_file()
    else Path(
        "/Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/"
        "subagent-Bridge-A-De-Sitter-P2-P4-Researcher-self-4ec40b79/exploratory/toe_bridges/bridgeA_ds_p2_p4"
    )
)
BRIDGE_E_DIR = (
    _REPO_BRIDGE_E
    if (_REPO_BRIDGE_E / "bridgeE_tensor_spectrum_lab.py").is_file()
    else Path(
        "/Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/"
        "chat_7333cb32-19e3-4df9-a28e-cdcae6fd438f/exploratory/toe_bridges/bridgeE_tensor_spectrum_geometry"
    )
)
BRIDGE_A_ART = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeA-ds-p2-p4-2026-12-01"
)
BRIDGE_E_ART = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeE-tensor-spectrum-geometry-2026-12-01"
)
AUDIT_DIR = Path(
    os.environ.get(
        "BRIDGE_AE_AUDIT_DIR",
        "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/overnight-qg-supervision-2026-12-01",
    )
)

for _p in (
    str(REPO_ROOT / "paper2" / "verification"),
    str(REPO_ROOT / "paper2" / "verification" / "wave4_20261129"),
    str(REPO_ROOT / "paper2" / "verification" / "wave5_20261129" / "corner_action"),
    str(REPO_ROOT / "exploratory" / "observer_dressed_typeII1_prop3"),
    str(REPO_ROOT / "exploratory" / "unified_cavity_ii1"),
    str(BRIDGE_E_DIR),
):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import bridgeE_tensor_spectrum_lab as bridgeE_lab  # noqa: E402
import bulk_corner_curated_lab as bc  # noqa: E402
import corner_action_derivation as cad  # noqa: E402
import observer_dressed_covariance as odc  # noqa: E402
import projection_and_constraint_defects as pcd  # noqa: E402
import unified_cavity_ii1_lab as u3  # noqa: E402


def _compare_nested_numbers(a: Any, b: Any, path: str = "root") -> Tuple[float, float, int]:
    """Compare all numeric leaves in two JSON structures."""
    max_abs = 0.0
    max_rel = 0.0
    count = 0
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a.keys()) & set(b.keys())):
            if k in {"elapsed_sec", "timestamp"}:
                continue
            da, dr, n = _compare_nested_numbers(a[k], b[k], f"{path}.{k}")
            max_abs = max(max_abs, da)
            max_rel = max(max_rel, dr)
            count += n
    elif isinstance(a, list) and isinstance(b, list):
        for idx, (xa, xb) in enumerate(zip(a, b)):
            da, dr, n = _compare_nested_numbers(xa, xb, f"{path}[{idx}]")
            max_abs = max(max_abs, da)
            max_rel = max(max_rel, dr)
            count += n
    elif isinstance(a, (int, float)) and not isinstance(a, bool) and isinstance(b, (int, float)) and not isinstance(b, bool):
        diff = abs(float(a) - float(b))
        denom = max(abs(float(a)), abs(float(b)), 1e-30)
        return diff, diff / denom, 1
    return max_abs, max_rel, count


def audit_bridge_a_rerun_parity() -> Dict[str, Any]:
    """Compare isolated live rerun of Bridge A against its persisted JSON artifact."""
    persisted_path = BRIDGE_A_ART / "results_bridgeA_ds_p2_p4.json"
    rerun_path = AUDIT_DIR / "bridgeA_rerun" / "results_bridgeA_ds_p2_p4.json"
    p_data = json.loads(persisted_path.read_text(encoding="utf-8"))
    if rerun_path.is_file():
        r_data = json.loads(rerun_path.read_text(encoding="utf-8"))
        max_abs, max_rel, n_num = _compare_nested_numbers(p_data, r_data)
        if max_rel < 1e-12:
            return {
                "present": True,
                "source": "historical_rerun_snapshot",
                "numeric_leaves_compared": n_num,
                "max_abs_diff": max_abs,
                "max_rel_diff": max_rel,
                "exact_match": True,
            }

    import subprocess
    import tempfile

    if not (BRIDGE_A_DIR / "bridgeA_ds_p2_p4_lab.py").is_file():
        return {"present": False, "reason": f"Missing Bridge A lab in {BRIDGE_A_DIR}"}
    with tempfile.TemporaryDirectory(prefix="bridgeA_live_parity_") as tmp:
        env = dict(os.environ)
        env["BRIDGEA_OUT_DIR"] = tmp
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        cmd = (
            f"import sys; sys.path.insert(0, {repr(str(BRIDGE_A_DIR))}); "
            "import bridgeA_ds_p2_p4_lab as lab; from pathlib import Path; "
            f"lab.LOCAL_DECISIONS_TSV = Path({repr(tmp)}) / 'local_decisions.tsv'; "
            "lab.run_all()"
        )
        subprocess.run([sys.executable, "-c", cmd], env=env, check=True, capture_output=True, text=True)
        live_data = json.loads((Path(tmp) / "results_bridgeA_ds_p2_p4.json").read_text(encoding="utf-8"))
    max_abs, max_rel, n_num = _compare_nested_numbers(p_data, live_data)
    return {
        "present": True,
        "source": "isolated_live_rerun",
        "numeric_leaves_compared": n_num,
        "max_abs_diff": max_abs,
        "max_rel_diff": max_rel,
        "exact_match": bool(max_rel < 1e-12),
    }


def _sparse_discrete_defect_vec(
    kx_sp: sparse.csr_matrix,
    ky_sp: sparse.csr_matrix,
    in_p_bool: np.ndarray,
    vec: np.ndarray,
) -> np.ndarray:
    """Apply D_xy = -P K_x Q K_y P + P K_y Q K_x P to a vector via sparse matvecs."""
    p = in_p_bool.astype(np.float64)
    q = 1.0 - p
    pv = p * vec
    return -(p * (kx_sp @ (q * (ky_sp @ pv)))) + (p * (ky_sp @ (q * (kx_sp @ pv))))


def _sparse_fiberwise_double_cutoff_defect(
    psi_g: np.ndarray,
    omega_g: np.ndarray,
    kx_sp: sparse.csr_matrix,
    ky_sp: sparse.csr_matrix,
    q_vals: np.ndarray,
    f_q: np.ndarray,
    B_tot: float,
    E_max_BY: float,
    sq_cache: Dict[Tuple[int, int], float] | None = None,
) -> Dict[str, float]:
    """Sparse exact equivalent of unified_cavity_ii1_lab._fiberwise_double_cutoff_defect."""
    psi_n = psi_g / np.linalg.norm(psi_g)
    f_n = f_q / np.linalg.norm(f_q)
    uniq_om = np.unique(np.round(omega_g, 12))
    idx_active = np.where(np.abs(psi_n) > 1e-15)[0]
    om0 = float(omega_g[idx_active[0]])
    if float(np.max(np.abs(omega_g[idx_active] - om0))) >= 1e-12:
        raise ValueError("Expected single degenerate cost eigenspace for psi_g.")

    if sq_cache is None:
        sq_cache = {}

    n_by = int(np.sum(uniq_om <= E_max_BY + 1e-12))
    sq_norm_sum = 0.0
    surv_prob = 0.0
    for qm, fm in zip(q_vals, f_n):
        prob = float(abs(fm) ** 2)
        if prob < 1e-32 or qm < -1e-12:
            continue
        E_tot = om0 + float(qm)
        if E_tot > B_tot + 1e-12 or om0 > E_max_BY + 1e-12:
            continue
        surv_prob += prob
        eff_cap = min(E_tot, E_max_BY)
        n_ok = int(np.sum(uniq_om <= eff_cap + 1e-12))
        key = (n_ok, n_by)
        if key not in sq_cache:
            in_p = omega_g <= eff_cap + 1e-12
            v = _sparse_discrete_defect_vec(kx_sp, ky_sp, in_p, psi_n)
            sq_cache[key] = float(np.vdot(v, v).real)
        sq_norm_sum += prob * sq_cache[key]

    return {
        "state_defect_l2": math.sqrt(max(0.0, sq_norm_sum)),
        "survival_prob": surv_prob,
    }


def _check_sparse_vs_dense_jmax4() -> float:
    """Prove sparse defect operator and fiberwise evaluator match dense odc/u3 to machine precision on j_max=4."""
    b4, _, _, (kx4_s, ky4_s, _) = pcd.build_spin2_gelfand_naimark_generators(4)
    d4 = len(b4)
    i4_d = np.eye(d4, dtype=complex)
    kx4_d = np.kron(kx4_s, i4_d) + np.kron(i4_d, kx4_s)
    ky4_d = np.kron(ky4_s, i4_d) + np.kron(i4_d, ky4_s)
    kx4_sp = sparse.csr_matrix(kx4_d)
    ky4_sp = sparse.csr_matrix(ky4_d)
    om4 = np.array(
        [
            1.0 + 0.5 * (j1 - 1) * (j1 + 2) + 1.0 + 0.5 * (j2 - 1) * (j2 + 2)
            for (j1, _) in b4
            for (j2, _) in b4
        ],
        dtype=float,
    )
    idx = np.where([j1 == 2 and j2 == 3 for (j1, _) in b4 for (j2, _) in b4])[0]
    in_p = om4 <= float(om4[idx[0]]) + 1e-12
    d_dense = odc.exact_discrete_defect(kx4_d, ky4_d, in_p)
    u_svd, _, _ = np.linalg.svd(d_dense[np.ix_(idx, idx)])
    psi = np.zeros(len(om4), dtype=complex)
    psi[idx] = u_svd[:, 0]
    psi /= np.linalg.norm(psi)

    vec_sp = _sparse_discrete_defect_vec(kx4_sp, ky4_sp, in_p, psi)
    vec_dn = d_dense @ psi
    err_vec = float(np.linalg.norm(vec_sp - vec_dn))

    q_fine = np.arange(0.0, 40.0 + 0.125, 0.25)
    fq = odc.make_clock_profile(q_fine, "gamma_thermal", beta=1.25, k_shape=4.0)
    res_dn = u3._fiberwise_double_cutoff_defect(
        psi, om4, kx4_d, ky4_d, q_fine, fq, B_tot=20.0, E_max_BY=20.0
    )
    res_sp = _sparse_fiberwise_double_cutoff_defect(
        psi, om4, kx4_sp, ky4_sp, q_fine, fq, B_tot=20.0, E_max_BY=20.0
    )
    return max(
        err_vec,
        abs(res_dn["state_defect_l2"] - res_sp["state_defect_l2"]),
        abs(res_dn["survival_prob"] - res_sp["survival_prob"]),
    )


def audit_bridge_a_unnormalized_scan_and_ceiling_spectators() -> Dict[str, Any]:
    """Audit Bridge A Pillar 1.3 for unnormalized survival-prob suppression and
    missing near-Nariai ceiling states on j_max = 8 using exact sparse operators."""
    persisted = json.loads((BRIDGE_A_ART / "results_bridgeA_ds_p2_p4.json").read_text(encoding="utf-8"))
    scan_rows = persisted["pillar1_sds_and_clpw"]["lambda_nariai_covariance_scan_k32_b10"]

    normalized_scan = []
    for row in scan_rows:
        surv = float(row["survival_prob"])
        raw_def = float(row["covariant_defect_l2"])
        norm_def = raw_def / math.sqrt(max(surv, 1e-300))
        normalized_scan.append(
            {
                "E_Nariai": float(row["E_Nariai"]),
                "survival_prob": surv,
                "reported_unnormalized_defect": raw_def,
                "true_normalized_surviving_defect": norm_def,
                "inflation_from_renorm": norm_def / max(raw_def, 1e-300),
            }
        )

    sparse_dense_err = _check_sparse_vs_dense_jmax4()

    # Independent sparse j_max = 8 spin-2 2-body construction spanning omega in [2, 72]
    b8, _, _, (kx_s, ky_s, _) = pcd.build_spin2_gelfand_naimark_generators(8)
    d8 = len(b8)
    kx1_sp = sparse.csr_matrix(kx_s)
    ky1_sp = sparse.csr_matrix(ky_s)
    eye1_sp = sparse.eye(d8, format="csr", dtype=complex)
    kx2_sp = sparse.kron(kx1_sp, eye1_sp, format="csr") + sparse.kron(eye1_sp, kx1_sp, format="csr")
    ky2_sp = sparse.kron(ky1_sp, eye1_sp, format="csr") + sparse.kron(eye1_sp, ky1_sp, format="csr")

    # Verify [Kx, Ky] = -i Lz algebra error on interior j <= 6 single-body states
    j_vals = np.array([j for (j, _) in b8], dtype=int)
    interior_mask = j_vals <= 6
    comm_s = kx_s @ ky_s - ky_s @ kx_s
    m_vals = np.array([m for (_, m) in b8], dtype=float)
    lz_s = np.diag(m_vals).astype(complex)
    alg_err = float(np.linalg.norm((comm_s + 1j * lz_s)[np.ix_(interior_mask, interior_mask)]))

    om2 = np.array(
        [
            1.0 + 0.5 * (j1 - 1) * (j1 + 2) + 1.0 + 0.5 * (j2 - 1) * (j2 + 2)
            for (j1, _) in b8
            for (j2, _) in b8
        ],
        dtype=float,
    )
    e_nariai = float(bc.H_BY_MAX)  # 16 * pi = 50.26548245743669

    # Build normalized fiberwise defect helper via sparse block multiplication on idx
    def _build_worst_state_in_pair(j1_t: int, j2_t: int) -> Tuple[np.ndarray, float]:
        idx = np.where([j1 == j1_t and j2 == j2_t for (j1, _) in b8 for (j2, _) in b8])[0]
        om0 = float(om2[idx[0]])
        p = (om2 <= om0 + 1e-12).astype(np.float64)
        q = 1.0 - p
        p_idx = p[idx]
        ky_cols = ky2_sp[:, idx].toarray() * p_idx[None, :]
        kx_cols = kx2_sp[:, idx].toarray() * p_idx[None, :]
        kx_rows = kx2_sp[idx, :].toarray()
        ky_rows = ky2_sp[idx, :].toarray()
        d_blk = -(p_idx[:, None] * (kx_rows @ (q[:, None] * ky_cols))) + (
            p_idx[:, None] * (ky_rows @ (q[:, None] * kx_cols))
        )
        u_svd, _, _ = np.linalg.svd(d_blk)
        psi = np.zeros(len(om2), dtype=complex)
        psi[idx] = u_svd[:, 0]
        return psi / np.linalg.norm(psi), om0

    q_fine = np.arange(0.0, 80.0 + 0.125, 0.25)
    probe_pairs = [
        ("low_ir_2_3", 2, 3),
        ("mid_4_6", 4, 6),
        ("near_ceil_5_7", 5, 7),
        ("near_ceil_4_8", 4, 8),
        ("at_ceil_6_7", 6, 7),
    ]
    ceiling_audit: Dict[str, Any] = {}
    for label, j1_t, j2_t in probe_pairs:
        psi_p, om0 = _build_worst_state_in_pair(j1_t, j2_t)
        sq_cache: Dict[Tuple[int, int], float] = {}
        rows = []
        for k_cl in (0.0, 4.0, 16.0, 28.0, 36.0):
            fq = odc.make_clock_profile(q_fine, "gamma_thermal", beta=1.25, k_shape=k_cl)
            res = _sparse_fiberwise_double_cutoff_defect(
                psi_p, om2, kx2_sp, ky2_sp, q_fine, fq, B_tot=e_nariai, E_max_BY=e_nariai, sq_cache=sq_cache
            )
            surv = float(res["survival_prob"])
            raw_d = float(res["state_defect_l2"])
            norm_d = raw_d / math.sqrt(surv) if surv > 1e-30 else None
            rows.append(
                {
                    "k_clock": k_cl,
                    "survival_prob": surv,
                    "raw_unnormalized_defect_l2": raw_d,
                    "normalized_surviving_defect_l2": norm_d,
                }
            )
        ceiling_audit[label] = {
            "j1": j1_t,
            "j2": j2_t,
            "omega_0": om0,
            "headroom_to_Nariai": e_nariai - om0,
            "rows": rows,
        }

    return {
        "sparse_vs_dense_jmax4_max_err": sparse_dense_err,
        "jmax8_interior_algebra_err": alg_err,
        "E_Nariai_16pi": e_nariai,
        "jmax5_max_energy_in_BridgeA": 30.0,
        "jmax8_max_energy": float(np.max(om2)),
        "normalized_lambda_nariai_scan": normalized_scan,
        "ceiling_spectator_audit": ceiling_audit,
    }


def audit_bridge_a_bounded_gsl_turnover() -> Dict[str, Any]:
    """Test whether raising k_cl past the upper Nariai ceiling causes bounded GSL error to climb back up."""
    solver = bc.AxisymEB2CavitySolver(D_max=18, L_max=12, D_york=12, Qr=40, Qth=28)
    th_em = solver.find_ray_thresholds(-1.0, 0.0)["lam_crit"]
    th_ep = solver.find_ray_thresholds(+1.0, 0.0)["lam_crit"]
    tab_e = bc.build_1d_gr_table(solver, 0, -th_em, th_ep, n_q_pde=36, n_p_pde=36)
    qr_e = bc.quantize_1d_gr_cavity(
        tab_e, n_basis=36, hbar_eff=0.25, weyl_basis="orth_sine", m_orth=36,
        include_pD2_bracket=False, include_leg_crosscheck=False,
    )
    dq_gsl = 0.25
    beta_gsl = 1.25
    q_arr_gsl = dq_gsl * np.arange(320, dtype=np.float64)
    live_gap_e2 = float(qr_e["evals_weyl"][1] - qr_e["evals_weyl"][0])
    n0_live = int(round(live_gap_e2 / dq_gsl))
    ns = [n0_live] + [2 + (r % 5) for r in range(1, 8)]
    om0 = ns[0] * dq_gsl
    a_op, ad_op, n_op0 = cad._single_mode_fock_ops(6)
    _, rho0_th, s0_b, e0_b, _ = cad._single_mode_displaced_squeezed_thermal(6, om0, beta_gsl, 0.0, 0.0)
    ints0 = ns[0] * np.arange(6, dtype=np.int64)
    bath_probs, bath_ints = [], []
    for r in range(1, 8):
        xr = beta_gsl * ns[r] * dq_gsl
        pr = np.exp(-xr * np.arange(6, dtype=np.float64))
        pr /= np.sum(pr)
        bath_probs.append(pr)
        bath_ints.append(ns[r] * np.arange(6, dtype=np.int64))

    u_cool = sp_linalg.expm(0.05 * (ad_op - a_op)) @ sp_linalg.expm(0.06 * (ad_op @ ad_op - a_op @ a_op))
    w_cool = np.exp(-2.6 * beta_gsl * om0 * np.arange(6, dtype=np.float64))
    w_cool /= np.sum(w_cool)
    sig_cool = u_cool @ np.diag(w_cool).astype(np.complex128) @ u_cool.conj().T
    sig_cool = 0.5 * (sig_cool + sig_cool.conj().T)
    s_cool = u3._vn_entropy_from_rho(sig_cool)
    e_cool = float(om0 * np.real(np.trace(sig_cool @ n_op0)))
    d_a_cool = beta_gsl * (e_cool - e0_b)
    d_s_gen_cool = d_a_cool + (s0_b - s_cool)

    scans: Dict[str, List[Dict[str, float]]] = {}
    for cap_label, cap_val in (("E_Nariai_16pi", float(bc.H_BY_MAX)), ("E_Nariai_30", 30.0)):
        rows = []
        for k_cl in (0.0, 16.0, 28.0, 36.0, 44.0, 52.0, 60.0):
            f_clk = odc.make_clock_profile(q_arr_gsl, "gamma_thermal", beta=beta_gsl, k_shape=k_cl).astype(np.complex128)
            b_cap = u3._bounded_grouped_crossed_product_entropy(
                rho0_th, ints0, bath_probs, bath_ints, f_clk, dq_gsl, beta_gsl, E_tot_cap=cap_val
            )
            c_cap = u3._bounded_grouped_crossed_product_entropy(
                sig_cool, ints0, bath_probs, bath_ints, f_clk, dq_gsl, beta_gsl, E_tot_cap=cap_val
            )
            ds_ii1 = b_cap["S_II1_exact"] - c_cap["S_II1_exact"]
            rows.append(
                {
                    "k_clock": k_cl,
                    "q_peak": k_cl / beta_gsl,
                    "Delta_S_gen": d_s_gen_cool,
                    "Delta_S_II1": ds_ii1,
                    "abs_err": abs(d_s_gen_cool - ds_ii1),
                    "survival_trace": c_cap["raw_survival_trace"],
                }
            )
        scans[cap_label] = rows
    return {"Delta_S_gen_exact": d_s_gen_cool, "scans": scans}


def audit_bridge_a_sds_mpmath_and_hp_sensitivity() -> Dict[str, Any]:
    """Independent 50-digit mpmath verification of Bridge A SdS roots and HP sensitivity."""
    mp.mp.dps = 50
    persisted = json.loads((BRIDGE_A_ART / "results_bridgeA_ds_p2_p4.json").read_text(encoding="utf-8"))
    sds_rows = persisted["pillar1_sds_and_clpw"]["sds_subextremal_sweep"]

    max_rb_err = 0.0
    max_rc_err = 0.0
    max_area_err = 0.0
    lam = mp.mpf("0.03")
    g_mp = mp.mpf("1.0")
    r_ds = mp.sqrt(mp.mpf(3) / lam)
    for row in sds_rows:
        m_val = mp.mpf(repr(row["M"]))
        # Solve (Lam/3) r^3 - r + 2 G M = 0 independently via Newton from Bridge A brackets
        f_cubic = lambda r: (lam / 3) * r**3 - r + 2 * g_mp * m_val
        rb_mp = mp.findroot(f_cubic, mp.mpf(repr(row["r_b"])))
        rc_mp = mp.findroot(f_cubic, mp.mpf(repr(row["r_c"])))
        max_rb_err = max(max_rb_err, float(abs(rb_mp - mp.mpf(repr(row["r_b"])))))
        max_rc_err = max(max_rc_err, float(abs(rc_mp - mp.mpf(repr(row["r_c"])))))
        area_mp = 4 * mp.pi * (rb_mp**2 + rc_mp**2)
        max_area_err = max(max_area_err, float(abs(area_mp - mp.mpf(repr(row["A_total"])))))

    # Sensitivity of Horowitz-Polchinski P2<->P4 to c_eff and coupling definition
    gamma0 = float(cad._solve_gamma_uq(None, "SU2"))
    sensitivity = []
    for scenario, g_gap, a_slope in (
        ("vs128_VS_cross", 0.19487, 2.0),
        ("vs128_k7_forced", 0.5278, 5.903),
        ("R12_elastic_forced", 0.5916, 17.330),
    ):
        for c_eff in (12.0, 6.0, 4.0, 1.0):
            beta_hat = (2.0 * math.pi / g_gap) * math.sqrt((c_eff / 3.0) * a_slope)
            m0 = beta_hat / (4.0 * math.pi)
            def _f(x: float) -> float:
                a_v = 16.0 * math.pi * x * x
                return (a_v / 4.0 - 1.5 * math.log(a_v)) - beta_hat * x
            x_min = math.sqrt(6.0 / (16.0 * math.pi))
            if _f(x_min) > 0:
                m_p2 = float("nan")
                k_by = float("nan")
                s_p2 = float("nan")
            else:
                m_p2 = float(optimize.brentq(_f, x_min, max(2.5 * m0, 3.0), xtol=1e-13))
                a_p2 = 16.0 * math.pi * m_p2 * m_p2
                s_p2 = a_p2 / 4.0 - 1.5 * math.log(a_p2)
                k_by = s_p2 / (math.pi * gamma0)
            sensitivity.append(
                {
                    "scenario": scenario,
                    "g_gap": g_gap,
                    "g_s_HP": g_gap / math.sqrt(2.0 * a_slope),
                    "alpha_slope": a_slope,
                    "c_eff": c_eff,
                    "M_corr0": m0,
                    "M_corr_P2": m_p2,
                    "M_corr_P2_over_M_gap": m_p2 / g_gap,
                    "S_P2_nats": s_p2,
                    "k_BY_P2": k_by,
                }
            )
    return {
        "mpmath_50digit_max_rb_err": max_rb_err,
        "mpmath_50digit_max_rc_err": max_rc_err,
        "mpmath_50digit_max_area_err": max_area_err,
        "hp_ceff_sensitivity": sensitivity,
    }


def audit_bridge_e_horizon_and_plucker_and_bmn() -> Dict[str, Any]:
    """Audit Bridge E Pillar 1 triangulation identity, Pillar 4 basis-independent
    finite-k Plucker breaking, and Pillar 3 BMN Fock truncation convergence."""
    # 1. Pillar 1: wire_len vs Euler 3*N_p - 6 edges
    euler_rows = []
    for n_p in (12, 32, 64, 128, 256, 512, 1024):
        r_star = math.sqrt(n_p / (4.0 * math.pi))
        pts = bridgeE_lab.fibonacci_sphere(n_p, radius=r_star)
        w_st, wire_len, n_edges = bridgeE_lab.mean_width_steiner(pts)
        hull = ConvexHull(pts)
        mean_ell = wire_len / n_edges
        euler_rows.append(
            {
                "N_p": n_p,
                "R_star": r_star,
                "n_edges": n_edges,
                "euler_3Np_minus_6": 3 * n_p - 6,
                "is_full_triangulation": bool(n_edges == 3 * n_p - 6),
                "mean_edge_len_lP": mean_ell,
                "H_local_bits_per_puncture": (wire_len * math.log2(math.sqrt(3.0))) / n_p,
                "W_over_R": w_st / r_star,
            }
        )

    # 2. Pillar 4: Basis-independent optimization min_{(a,b) in C^2 \ 0} S_13(a|s> + b|t>)
    def _s13_from_vec(vec: np.ndarray) -> float:
        ten4 = (vec / np.linalg.norm(vec)).reshape(2, 2, 2, 2)
        return bridgeE_lab._bipartite_entropy(ten4, [0, 2])

    plucker_rows = []
    for lvl in (3, 4, 5, 6, 8, 12, 20, None):
        st = bridgeE_lab._build_uq_4puncture_states(lvl)
        psi_s = st["psi_s"]
        psi_t = st["psi_t"]
        s13_equal = _s13_from_vec(psi_s + psi_t)
        s13_minus = _s13_from_vec(psi_s - psi_t)

        # Optimize over theta in (0, pi/2) and phi in (-pi, pi] excluding pure s/t endpoints
        # Wait: pure |s> has S13 > 0 (since |s> is (0,1)|(2,3), NOT (0,2)|(1,3))!
        # Let's optimize over the entire Bloch sphere CP^1 of superpositions cos(th)|s> + e^{i phi} sin(th)|t>!
        best_s13 = 1e9
        best_params = (0.0, 0.0)
        for th_init in np.linspace(0.0, 0.5 * math.pi, 9):
            for phi_init in np.linspace(-math.pi, math.pi, 9, endpoint=False):
                def _obj(p: np.ndarray) -> float:
                    v = math.cos(p[0]) * psi_s + np.exp(1j * p[1]) * math.sin(p[0]) * psi_t
                    return _s13_from_vec(v)

                res = optimize.minimize(
                    _obj,
                    np.array([th_init, phi_init]),
                    method="Nelder-Mead",
                    options={"xatol": 1e-9, "fatol": 1e-11, "maxiter": 400},
                )
                if res.fun < best_s13:
                    best_s13 = float(res.fun)
                    best_params = (float(res.x[0]), float(res.x[1]))

        # Also test q-shifted coefficient a/b = q^{+-1/2} if finite k
        if lvl is not None:
            q_val = np.exp(1j * math.pi / (lvl + 2.0))
            s13_q_plus = _s13_from_vec(q_val**0.5 * psi_s + q_val**-0.5 * psi_t)
            s13_q_minus = _s13_from_vec(q_val**-0.5 * psi_s + q_val**0.5 * psi_t)
        else:
            s13_q_plus = s13_equal
            s13_q_minus = s13_equal

        plucker_rows.append(
            {
                "level_k": "inf" if lvl is None else int(lvl),
                "S13_equal_plus": s13_equal,
                "S13_equal_minus": s13_minus,
                "S13_q_half_plus": s13_q_plus,
                "S13_q_half_minus": s13_q_minus,
                "S13_global_min_over_CP1": best_s13,
                "best_theta": best_params[0],
                "best_phi": best_params[1],
                "S13_pure_s": _s13_from_vec(psi_s),
                "S13_pure_t": _s13_from_vec(psi_t),
            }
        )

    # 3. Pillar 3: Check SU(2) 3-matrix BMN Fock truncation n_cut = 3 vs n_cut = 4
    bmn_ncut3 = bridgeE_lab._su2_bmn_tensor_ground_states(alphas=[0.0, 2.0], n_cut=3)
    bmn_ncut4 = bridgeE_lab._su2_bmn_tensor_ground_states(alphas=[0.0, 2.0], n_cut=4)

    return {
        "pillar1_euler_triangulation": euler_rows,
        "pillar4_plucker_global_min": plucker_rows,
        "pillar3_bmn_convergence": {
            "n_cut_3": bmn_ncut3,
            "n_cut_4": bmn_ncut4,
        },
    }


def run_all_audits() -> Dict[str, Any]:
    t0 = time.time()
    AUDIT_DIR.mkdir(parents=True, exist_ok=True)
    a1 = audit_bridge_a_rerun_parity()
    a2 = audit_bridge_a_unnormalized_scan_and_ceiling_spectators()
    a3 = audit_bridge_a_bounded_gsl_turnover()
    a4 = audit_bridge_a_sds_mpmath_and_hp_sensitivity()
    e_res = audit_bridge_e_horizon_and_plucker_and_bmn()

    payload = {
        "meta": {
            "audit": "Independent Adversarial Audit of Bridge A (d5ce763) and Bridge E (c5f16c8)",
            "compute": "100% local CPU",
            "elapsed_sec": float(time.time() - t0),
        },
        "bridgeA_rerun_parity": a1,
        "bridgeA_ceiling_and_unnormalized_audit": a2,
        "bridgeA_gsl_turnover_audit": a3,
        "bridgeA_sds_and_hp_audit": a4,
        "bridgeE_audit": e_res,
    }
    out_path = AUDIT_DIR / "bridge_a_e_audit.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Audit completed in {payload['meta']['elapsed_sec']:.2f}s -> {out_path}")
    return payload


if __name__ == "__main__":
    run_all_audits()
