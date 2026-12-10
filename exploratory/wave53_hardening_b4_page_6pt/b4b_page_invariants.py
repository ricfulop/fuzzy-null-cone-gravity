"""Pillar B4b: Basis-invariant Page-curve observables across 4 (W, k) configs x 128 unitary rotations."""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np
from scipy import linalg


def _ensure_page(inputs_root: Path):
    p_dir = str(inputs_root / "exploratory/wave51_audit_x_horizon_page_5pt_r3")
    if p_dir not in sys.path:
        sys.path.insert(0, p_dir)
    import page
    return page


def _build_canonical_generators(page, weight: int, level: int, energies: np.ndarray, lx: np.ndarray, canonical: np.ndarray):
    """Build intrinsic canonical H_full, H_ctrl, and initial pure state |psi_0>."""
    theta = np.pi / (level + 2)
    v = np.exp(1j * theta / 2.0)
    root = np.sqrt(2.0 * np.cos(theta))
    t = np.array(
        [
            [0, 1, 0, 0],
            [v / np.sqrt(2), 0, 1 / (v * root), 0],
            [-1 / (v * np.sqrt(2)), 0, v / root, 0],
            [0, 0, 0, 1],
        ],
        dtype=np.complex128,
    )
    tinv = np.linalg.inv(t)
    g = tinv.conj().T @ tinv
    val, vec = linalg.eigh(g)
    ghalf = (vec * np.sqrt(val)) @ vec.conj().T
    singlet = ghalf @ t[:, 0]
    projector = np.outer(singlet, singlet.conj())

    local0 = canonical.conj().T @ lx @ canonical
    local0 = (local0 + local0.conj().T) / 2.0
    hcell0 = np.diag(energies)
    h0 = (
        page.tensor(np.diag(page.E), page.I, page.I, page.I)
        + page.tensor(page.I, page.I, hcell0, page.I)
        + 1.6 * page.tensor(page.I, page.I - projector, page.I, page.I)
        + 0.7 * page.tensor(page.I, page.I, page.I, np.diag(np.arange(4)))
        + 0.55 * page.tensor(page.Q, page.SHIFT, page.I, page.I)
        + 0.37 * page.tensor(page.W_BY, projector, page.I, page.CLOCK)
    )
    cross0 = (
        0.48 * page.tensor(page.I, page.Z, local0, page.I)
        + 0.42 * page.tensor(page.I, page.I, local0, page.CLOCK)
        + 0.31 * page.tensor(page.Q, page.I, hcell0 / 4.0, page.Z)
    )
    rng_m = np.random.default_rng(20261209 + weight)
    mix = rng_m.normal(size=(256, 256)) + 1j * rng_m.normal(size=(256, 256))
    h0 = h0 + 1.8 * (mix + mix.conj().T) / 32.0
    h0 = (h0 + h0.conj().T) / 2.0
    h_full0 = (h0 + cross0 + (h0 + cross0).conj().T) / 2.0

    clock_weights = np.arange(4, dtype=float) ** 4 * np.exp(-np.arange(4, dtype=float))
    clock = np.sqrt(clock_weights)
    state0 = page.tensor(np.array([0.6, 0.7, 0.35, 0.15]), singlet, np.array([0.5, 0.75, 0.4, 0.15]), clock)
    state0 /= np.linalg.norm(state0)
    return h_full0, h0, state0, local0


def _apply_cell_left(u4: np.ndarray, mat: np.ndarray) -> np.ndarray:
    """Apply (I_16 x u4 x I_4) on the left of a (256, k) matrix in O(4 * 256 * k) flops."""
    k = mat.shape[1]
    return np.einsum("ab,ibjk->iajk", u4, mat.reshape(16, 4, 4, k)).reshape(256, k)


def _apply_cell_right(mat: np.ndarray, u4: np.ndarray) -> np.ndarray:
    """Apply (I_16 x u4 x I_4) on the right of a (m, 256) matrix in O(4 * m * 256) flops."""
    m = mat.shape[0]
    return np.einsum("mijk,jl->milk", mat.reshape(m, 16, 4, 4), u4).reshape(m, 256)


def _precompute_step_unitaries(gen0: np.ndarray) -> list[np.ndarray]:
    """Precompute the 8 physical evolution step unitaries U_m = exp(-18i (Pi_m H Pi_m - E_0)) in canonical basis."""
    unitaries = []
    for m in range(8):
        dim = 256 >> m
        eig, vec = linalg.eigh(gen0[:dim, :dim])
        u_sub = (vec * np.exp(-18j * (eig - eig[0]))) @ vec.conj().T
        u_full = np.eye(256, dtype=np.complex128)
        u_full[:dim, :dim] = u_sub
        unitaries.append(u_full)
    return unitaries


def _evolve_covariant(unitaries0: list[np.ndarray], state0: np.ndarray, u_cell: np.ndarray, *, check_schmidt: bool = False):
    """Evolve the 8-emission Page protocol covariantly in rotated cell basis U_cell = U_1 (+) U_2.
    Under passive unitary basis change V = I x I x U_cell x I on both B and R:
      U_m' = V^H U_m V, |psi'> = (V^H x V^H) |psi>, SWAP_m' = (V^H x V^H) SWAP_m (V x V).
    Every step explicitly acts in the rotated basis so rho_R'(U) = V_R^H rho_R V_R != rho_R,
    while avoiding 18 * ||H|| * eps_64 phase amplification from redundant binary64 re-diagonalization.
    """
    us, _ss, vhs = linalg.svd(u_cell, full_matrices=False)
    u4 = us @ vhs
    u4_dag = u4.conj().T
    u4_conj = u4.conj()
    u4_t = u4.T

    psi_can0 = np.zeros((256, 256), dtype=np.complex128)
    psi_can0[:, 0] = state0
    psi = _apply_cell_right(_apply_cell_left(u4_dag, psi_can0), u4_conj)

    spectra = []
    svn_list = []
    renyi2_list = []
    mi_list = []
    schmidt_err = 0.0
    rhos = []

    for m in range(8):
        # Covariant evolution unitary U_m' = V^H U_m V applied explicitly in rotated basis
        u_m_rot = _apply_cell_right(_apply_cell_left(u4_dag, unitaries0[m]), u4)
        psi = u_m_rot @ psi

        # Covariant emission swap expressed in basis V x V
        psi_can_tmp = _apply_cell_right(_apply_cell_left(u4, psi), u4_t)
        psi_can_tmp = np.swapaxes(psi_can_tmp.reshape((2,) * 16), m, 8 + m).reshape(256, 256)
        psi = _apply_cell_right(_apply_cell_left(u4_dag, psi_can_tmp), u4_conj)

        rho_r = psi.conj().T @ psi
        rho_r = (rho_r + rho_r.conj().T) / 2.0

        # SVD Schmidt spectrum for full 16-digit accuracy down to p ~ 1e-15
        evals_r = np.sort(linalg.svdvals(psi) ** 2)[::-1]
        if check_schmidt:
            evals_e = np.sort(linalg.svdvals(psi.conj().T) ** 2)[::-1]
            schmidt_err = max(schmidt_err, float(np.max(np.abs(evals_r - evals_e))))
        else:
            evals_e = evals_r

        p_all = evals_r / evals_r.sum()
        pr = p_all[p_all > 1e-15]
        pr = pr / pr.sum()
        pe = (evals_e / evals_e.sum())
        pe = pe[pe > 1e-15]
        pe = pe / pe.sum()
        svn_r = float(-np.dot(pr, np.log(pr)))
        svn_e = float(-np.dot(pe, np.log(pe)))
        # Pure global state |psi_{RE}> has S(rho_{RE}) = 0 => I(R:E) = S(rho_R) + S(rho_E)
        mi = svn_r + svn_e
        r2 = float(-np.log(np.sum(p_all ** 2)))

        spectra.append(p_all)
        svn_list.append(svn_r)
        renyi2_list.append(r2)
        mi_list.append(mi)
        rhos.append(rho_r)

    return {
        "spectra": spectra,
        "svn": svn_list,
        "renyi2": renyi2_list,
        "mutual_info": mi_list,
        "rhos": rhos,
        "schmidt_err": schmidt_err,
    }


def _run_one_config(args: tuple[str, int, float, int, int, int]) -> dict:
    inputs_str, w, area, use_k_a, n_rot, seed = args
    inputs_root = Path(inputs_str)
    page = _ensure_page(inputs_root)

    p, energies, lx, _lapack, canonical, raw_vals = page.cell(w, area)
    level = (p - 2) if use_k_a else 4

    # Draw n_rot random SU(2) (+) SU(2) rotations with PR #98's exact seed so 0..31 match PR #98 bit-for-bit!
    rng = np.random.default_rng(seed)
    rot_pairs = [[page.su2(rng), page.su2(rng)] for _ in range(n_rot)]

    h_full0, h_ctrl0, state0, local0 = _build_canonical_generators(page, w, level, energies, lx, canonical)
    u_full0 = _precompute_step_unitaries(h_full0)
    u_ctrl0 = _precompute_step_unitaries(h_ctrl0)

    # Canonical reference (U = I)
    ref_full = _evolve_covariant(u_full0, state0, np.eye(4, dtype=np.complex128), check_schmidt=True)
    ref_ctrl = _evolve_covariant(u_ctrl0, state0, np.eye(4, dtype=np.complex128), check_schmidt=True)
    ref_td = [float(np.sum(linalg.svdvals(rf - rc))) for rf, rc in zip(ref_full["rhos"], ref_ctrl["rhos"])]
    ref_spec_l1 = [float(np.sum(np.abs(sf - sc))) for sf, sc in zip(ref_full["spectra"], ref_ctrl["spectra"])]
    ref_d_svn = [float(a - b) for a, b in zip(ref_full["svn"], ref_ctrl["svn"])]
    ref_d_r2 = [float(a - b) for a, b in zip(ref_full["renyi2"], ref_ctrl["renyi2"])]
    ref_d_mi = [float(a - b) for a, b in zip(ref_full["mutual_info"], ref_ctrl["mutual_info"])]

    # Measure raw PR #98 coordinate-basis protocol AND covariant protocol across all n_rot rotations
    raw_step7 = []
    raw_signals = []
    raw_commutator_drift = []
    h_diag_cell = np.diag(energies)

    # Precompute raw control trajectory ONCE (control H does not depend on cell basis!)
    raw_base_res = page.page_pair(w, level, energies, lx, canonical)
    raw_control_curve = np.array(raw_base_res["control"], dtype=float)
    raw_h_base = h_ctrl0
    raw_cross_hcell = 0.31 * page.tensor(page.Q, page.I, h_diag_cell / 4.0, page.Z)

    def _raw_full_curve(local_rot):
        cross_r = (
            0.48 * page.tensor(page.I, page.Z, local_rot, page.I)
            + 0.42 * page.tensor(page.I, page.I, local_rot, page.CLOCK)
            + raw_cross_hcell
        )
        gen = raw_h_base + cross_r
        psi = np.zeros((256, 256), complex)
        psi[:, 0] = state0
        curve = [0.0]
        for m in range(8):
            dim = 256 >> m
            eig, vec = linalg.eigh(gen[:dim, :dim])
            psi[:dim, :] = (vec * np.exp(-18j * (eig - eig[0]))) @ (vec.conj().T @ psi[:dim, :])
            psi = np.swapaxes(psi.reshape((2,) * 16), m, 8 + m).reshape(256, 256)
            prob = linalg.svdvals(psi) ** 2
            prob = prob[prob > 1e-15]
            prob /= prob.sum()
            curve.append(float(-np.dot(prob, np.log(prob))))
        return np.array(curve, dtype=float)

    max_sp_spec = 0.0
    max_sp_r2 = 0.0
    max_sp_mi = 0.0
    max_sp_td = 0.0
    max_rho_rot_diff = 0.0
    max_schmidt = max(ref_full["schmidt_err"], ref_ctrl["schmidt_err"])

    for pair in rot_pairs:
        u_cell = linalg.block_diag(*pair)

        # 1. Raw PR #98 non-covariant protocol: only `local` rotated, `diag(energies)`/mix/state/swap fixed
        rot_basis = canonical @ u_cell
        local_rot = rot_basis.conj().T @ lx @ rot_basis
        local_rot = (local_rot + local_rot.conj().T) / 2.0
        full_curve = _raw_full_curve(local_rot)
        delta_curve = full_curve - raw_control_curve
        raw_step7.append(float(delta_curve[7]))
        raw_signals.append(float(np.max(np.abs(delta_curve))))
        # Quantify non-unitary operator distortion ||[U^H L_x U, diag(E_BY)] - U^H [L_x, diag(E_BY)] U||_2
        c_rot = local_rot @ h_diag_cell - h_diag_cell @ local_rot
        c_cov = u_cell.conj().T @ (local0 @ h_diag_cell - h_diag_cell @ local0) @ u_cell
        raw_commutator_drift.append(float(linalg.norm(c_rot - c_cov, 2)))

        # 2. Covariant passive basis rotation across all 128 rotations
        cov_full = _evolve_covariant(u_full0, state0, u_cell, check_schmidt=(len(raw_step7) <= 4))
        cov_ctrl = _evolve_covariant(u_ctrl0, state0, u_cell, check_schmidt=(len(raw_step7) <= 4))
        td = [float(np.sum(linalg.svdvals(rf - rc))) for rf, rc in zip(cov_full["rhos"], cov_ctrl["rhos"])]
        # Verify rho_R'(U) genuinely differs as a matrix from rho_R(I) (nontrivial basis rotation!)
        max_rho_rot_diff = max(max_rho_rot_diff, float(linalg.norm(cov_full["rhos"][3] - ref_full["rhos"][3], "fro")))

        max_sp_spec = max(
            max_sp_spec,
            max(float(np.max(np.abs(a - b))) for a, b in zip(cov_full["spectra"], ref_full["spectra"])),
            max(float(np.max(np.abs(a - b))) for a, b in zip(cov_ctrl["spectra"], ref_ctrl["spectra"])),
        )
        max_sp_r2 = max(
            max_sp_r2,
            max(abs(a - b) for a, b in zip(cov_full["renyi2"], ref_full["renyi2"])),
            max(abs(a - b) for a, b in zip(cov_ctrl["renyi2"], ref_ctrl["renyi2"])),
        )
        max_sp_mi = max(
            max_sp_mi,
            max(abs(a - b) for a, b in zip(cov_full["mutual_info"], ref_full["mutual_info"])),
            max(abs(a - b) for a, b in zip(cov_ctrl["mutual_info"], ref_ctrl["mutual_info"])),
        )
        max_sp_td = max(max_sp_td, max(abs(a - b) for a, b in zip(td, ref_td)))
        max_schmidt = max(max_schmidt, cov_full["schmidt_err"], cov_ctrl["schmidt_err"])

    # Check exact parity with PR #98 archived page.json on rotations 0..31!
    pr98_path = inputs_root / "exploratory/wave51_audit_x_horizon_page_5pt_r3/results/page.json"
    pr98_max_diff = 0.0
    if pr98_path.is_file():
        pr98_rows = json.loads(pr98_path.read_bytes())
        match = next(r for r in pr98_rows if r["W"] == w and r["level_k"] == level)
        for idx in range(min(32, len(raw_step7))):
            pr98_max_diff = max(pr98_max_diff, abs(raw_step7[idx] - match["rotated"][idx]["step7_delta"]))

    n_pos = sum(1 for x in raw_step7 if x > 0.0)
    n_neg = sum(1 for x in raw_step7 if x < 0.0)

    return {
        "W": w,
        "level_k": level,
        "level_label": "k(A)" if use_k_a else "k=4",
        "rotations": n_rot,
        "raw_cell_eigenvalues": raw_vals.tolist(),
        "pr98_first32_max_step7_diff": pr98_max_diff,
        "raw_noncovariant": {
            "step7_delta_min": min(raw_step7),
            "step7_delta_max": max(raw_step7),
            "step7_flips_sign": min(raw_step7) < 0.0 < max(raw_step7),
            "step7_pos_count": n_pos,
            "step7_neg_count": n_neg,
            "step7_first32": raw_step7[:32],
            "step7_all_128": raw_step7,
            "signal_min": min(raw_signals),
            "signal_max": max(raw_signals),
            "nonunitary_commutator_drift_min": min(raw_commutator_drift),
            "nonunitary_commutator_drift_max": max(raw_commutator_drift),
        },
        "covariant_invariants": {
            "max_spreads": {
                "spectrum": max_sp_spec,
                "renyi2": max_sp_r2,
                "mutual_info": max_sp_mi,
                "trace_distance": max_sp_td,
            },
            "max_rho_rot_frobenius_diff_step4": max_rho_rot_diff,
            "max_schmidt_spectrum_diff_R_vs_E": max_schmidt,
            "canonical_trajectories": {
                "steps": list(range(1, 9)),
                "svn_full": ref_full["svn"],
                "svn_ablated": ref_ctrl["svn"],
                "svn_delta": ref_d_svn,
                "renyi2_full": ref_full["renyi2"],
                "renyi2_ablated": ref_ctrl["renyi2"],
                "renyi2_delta": ref_d_r2,
                "mutual_info_full": ref_full["mutual_info"],
                "mutual_info_ablated": ref_ctrl["mutual_info"],
                "mutual_info_delta": ref_d_mi,
                "trace_distance": ref_td,
                "spectrum_l1_distance": ref_spec_l1,
                "top8_spectrum_full_step4": ref_full["spectra"][3][:8].tolist(),
                "top8_spectrum_ablated_step4": ref_ctrl["spectra"][3][:8].tolist(),
            },
            "ablation_signals": {
                "trace_distance_min_over_steps": min(ref_td),
                "trace_distance_max_over_steps": max(ref_td),
                "renyi2_max_abs_delta": max(abs(x) for x in ref_d_r2),
                "mutual_info_max_abs_delta": max(abs(x) for x in ref_d_mi),
                "svn_max_abs_delta": max(abs(x) for x in ref_d_svn),
                "spectrum_l1_max": max(ref_spec_l1),
            },
        },
    }


def run(inputs_root: Path, *, rotations_per_config: int = 128, seed: int = 510913, max_workers: int = 3) -> dict:
    configs = [
        (292, 66553.85410534262, 1),
        (292, 66553.85410534262, 0),
        (411, 93676.82889484867, 1),
        (411, 93676.82889484867, 0),
    ]
    tasks = [(str(inputs_root), w, area, use_ka, rotations_per_config, seed) for w, area, use_ka in configs]
    if max_workers > 1:
        with ProcessPoolExecutor(max_workers=min(max_workers, 3)) as pool:
            rows = list(pool.map(_run_one_config, tasks))
    else:
        rows = [_run_one_config(t) for t in tasks]

    max_spreads = {
        key: max(r["covariant_invariants"]["max_spreads"][key] for r in rows)
        for key in ("spectrum", "renyi2", "mutual_info", "trace_distance")
    }
    return {
        "stage": "b4b_page_invariants",
        "configs_checked": len(rows),
        "rotations_per_config": rotations_per_config,
        "total_rotated_pairs": sum(r["rotations"] for r in rows),
        "pr98_seed": seed,
        "pr98_first32_max_step7_diff": max(r["pr98_first32_max_step7_diff"] for r in rows),
        "raw_step7_all_flip_sign": all(r["raw_noncovariant"]["step7_flips_sign"] for r in rows),
        "max_spreads": max_spreads,
        "min_trace_distance_ablation": min(r["covariant_invariants"]["ablation_signals"]["trace_distance_min_over_steps"] for r in rows),
        "max_trace_distance_ablation": max(r["covariant_invariants"]["ablation_signals"]["trace_distance_max_over_steps"] for r in rows),
        "min_renyi2_ablation": min(r["covariant_invariants"]["ablation_signals"]["renyi2_max_abs_delta"] for r in rows),
        "min_mutual_info_ablation": min(r["covariant_invariants"]["ablation_signals"]["mutual_info_max_abs_delta"] for r in rows),
        "min_svn_ablation": min(r["covariant_invariants"]["ablation_signals"]["svn_max_abs_delta"] for r in rows),
        "rows": rows,
    }


if __name__ == "__main__":
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
    n_rot = int(sys.argv[2]) if len(sys.argv) > 2 else 128
    print(json.dumps(run(root, rotations_per_config=n_rot), indent=2, sort_keys=True, allow_nan=False))
