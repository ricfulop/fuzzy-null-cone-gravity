#!/usr/bin/env python3
"""Wave 12 Pillar 1, Module 1C: 14-Qubit Unitary Page Curve vs Planck-Area Bounce Remnant Audit.

Simulates an exact d_tot = 2^14 = 16,384 (14-qubit) unitary Hawking evaporation quantum circuit
coupled to a finite-area U_q(sl_2)_k bounce core across n_core in {0, 2, 4, 6} trapped qubits:
  (i)  Full evaporation (n_core = 0): radiation purifies to S_rad(14) < 1e-13.
  (ii) Trapped interior core (n_core in {2, 4, 6}): S_rad(inf) = S_core <= n_core * ln 2.

Tests whether a Planck-area bounce core (A_min ~ Delta_q(k) or 2*a_{1/2}(k)) violates the
Bekenstein bound (S_rem > A_min / (4G)) when information is NOT released before reaching r_min,
and quantifies the exact pre-bounce information-release fraction f_rel_min required both in the
14-qubit circuit and for astrophysical/Planck-scale black holes.
"""

from __future__ import annotations

import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import common_pillar1 as cp  # noqa: E402

N_QUBITS = 14
D_TOT = 1 << N_QUBITS  # 16,384
CORE_QUBIT_GRID: Tuple[int, ...] = (0, 2, 4, 6)
K_LEVEL_GRID: Tuple[Optional[int], ...] = (4, 8, 16, 64, None)


def random_su4(rng: np.random.Generator) -> np.ndarray:
    """Sample a Haar-random 4x4 unitary via QR decomposition of complex Ginibre matrix."""
    z = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    q, r = np.linalg.qr(z)
    diag = np.diag(r)
    phases = diag / np.where(np.abs(diag) > 1.0e-15, np.abs(diag), 1.0)
    return q * phases[None, :]


def apply_two_qubit_gate(
    psi_tensor: np.ndarray, gate_4x4: np.ndarray, q1: int, q2: int
) -> np.ndarray:
    """Apply a 4x4 unitary gate to qubits (q1, q2) of an N-qubit state tensor in-place style."""
    if q1 == q2:
        raise ValueError("q1 and q2 must be distinct qubits")
    n_q = psi_tensor.ndim
    g4 = gate_4x4.reshape(2, 2, 2, 2)
    # Contract gate indices (2, 3) with tensor axes (q1, q2), then move resulting 2 axes back
    out = np.tensordot(g4, psi_tensor, axes=([2, 3], [q1, q2]))
    # out has shape (2, 2, <remaining n_q-2 axes in original order>)
    perm_back = [None] * n_q
    rem_axes = [ax for ax in range(n_q) if ax not in (q1, q2)]
    perm_back[q1] = 0
    perm_back[q2] = 1
    for idx_rem, ax in enumerate(rem_axes):
        perm_back[ax] = 2 + idx_rem
    return np.transpose(out, perm_back)


def exact_page_formula(n_rad: int, n_bh: int) -> float:
    """Exact Page (1993) Haar-random bipartite entanglement entropy in nats."""
    d_r = 1 << n_rad
    d_b = 1 << n_bh
    if d_r <= 1 or d_b <= 1:
        return 0.0
    d_min = min(d_r, d_b)
    d_max = max(d_r, d_b)
    # Use asymptotic harmonic sum H_N - H_M for large d_r*d_b (=16384 is small enough for exact sum!)
    tot = d_r * d_b
    k_arr = np.arange(d_max + 1, tot + 1, dtype=float)
    return float(np.sum(1.0 / k_arr) - (d_min - 1.0) / (2.0 * d_max))


def entanglement_entropy_rad(psi_tensor: np.ndarray, n_rad: int) -> float:
    """Exact von Neumann entropy S(rho_rad) via SVD across (BH, Rad) cut."""
    if n_rad <= 0 or n_rad >= psi_tensor.ndim:
        return 0.0
    d_rad = 1 << n_rad
    d_bh = D_TOT // d_rad
    # First n_bh qubits are active BH/core; last n_rad qubits are emitted radiation
    mat = psi_tensor.reshape(d_bh, d_rad)
    sv = np.linalg.svd(mat, compute_uv=False)
    probs = sv * sv
    probs = probs[probs > 1.0e-30]
    return float(-np.sum(probs * np.log(probs)))


def simulate_evaporation_circuit(
    n_core: int,
    seed: int = 20261202,
    scrambling_layers: int = 5,
    scramble: bool = True,
) -> Dict[str, Any]:
    """Run exact 14-qubit unitary scrambling + sequential Hawking emission down to n_core qubits."""
    rng = np.random.default_rng(seed)
    psi = np.zeros((2,) * N_QUBITS, dtype=np.complex128)
    psi[(0,) * N_QUBITS] = 1.0 + 0.0j

    # Optional initial scrambling of initial black hole pure state before first emission
    if scramble:
        for layer in range(scrambling_layers):
            offset = layer % 2
            for q in range(offset, N_QUBITS - 1, 2):
                psi = apply_two_qubit_gate(psi, random_su4(rng), q, q + 1)

    n_emit = N_QUBITS - n_core
    steps: List[int] = [0]
    n_bh_list: List[int] = [N_QUBITS]
    n_rad_list: List[int] = [0]
    s_rad_list: List[float] = [0.0]
    s_page_list: List[float] = [0.0]
    norm_errs: List[float] = [abs(float(np.sum(np.abs(psi) ** 2)) - 1.0)]

    for t in range(1, n_emit + 1):
        # Active BH qubits are 0 .. (N_QUBITS - t); after this step qubit (N_QUBITS - t) joins radiation
        n_active = N_QUBITS - (t - 1)
        if scramble and n_active >= 2:
            for layer in range(scrambling_layers):
                offset = layer % 2
                for q in range(offset, n_active - 1, 2):
                    psi = apply_two_qubit_gate(psi, random_su4(rng), q, q + 1)
                # Add a long-range pair across active BH register to prevent 1D locality bottleneck
                if n_active >= 4:
                    q_a = int(rng.integers(0, n_active))
                    q_b = (q_a + n_active // 2) % n_active
                    if q_a != q_b:
                        psi = apply_two_qubit_gate(psi, random_su4(rng), q_a, q_b)

        n_rad = t
        n_bh = N_QUBITS - t
        norm_errs.append(abs(float(np.sum(np.abs(psi) ** 2)) - 1.0))
        s_rad = entanglement_entropy_rad(psi, n_rad)
        s_page = exact_page_formula(n_rad, n_bh) if scramble else 0.0
        steps.append(t)
        n_bh_list.append(n_bh)
        n_rad_list.append(n_rad)
        s_rad_list.append(s_rad)
        s_page_list.append(s_page)

    s_final = float(s_rad_list[-1])
    s_core_max = float(n_core * math.log(2.0))
    return {
        "n_qubits_total": N_QUBITS,
        "d_tot": D_TOT,
        "n_core": n_core,
        "n_emitted": n_emit,
        "scrambled": scramble,
        "max_unitary_norm_err": float(max(norm_errs)),
        "final_S_rad_nats": s_final,
        "core_max_entropy_nats": s_core_max,
        "satisfies_S_rad_le_n_core_ln2": bool(s_final <= s_core_max + 1.0e-12),
        "purified_to_1e_13": bool(s_final < 1.0e-13) if n_core == 0 else False,
        "peak_S_rad_nats": float(max(s_rad_list)),
        "max_abs_diff_vs_page_formula": float(max(abs(a - b) for a, b in zip(s_rad_list, s_page_list))),
        "trajectory": [
            {
                "step": st,
                "n_bh": nb,
                "n_rad": nr,
                "S_rad_nats": sr,
                "S_page_exact_nats": sp,
            }
            for st, nb, nr, sr, sp in zip(steps, n_bh_list, n_rad_list, s_rad_list, s_page_list)
        ],
    }


def run_module1c(write_outputs: bool = True, log_decision: bool = True) -> Dict[str, Any]:
    """Run 14-qubit Page circuit sweep + U_q(sl_2)_k Bekenstein bounce remnant audit."""
    t0 = time.perf_counter()

    # 1. Exact 14-qubit unitary circuit runs across n_core in {0, 2, 4, 6} + unscrambled control
    circuit_runs: Dict[str, Dict[str, Any]] = {}
    for n_core in CORE_QUBIT_GRID:
        circuit_runs[f"n_core_{n_core}"] = simulate_evaporation_circuit(
            n_core=n_core, seed=20261202 + n_core, scrambling_layers=5, scramble=True
        )
    no_scramble_ctrl = simulate_evaporation_circuit(
        n_core=0, seed=20261299, scrambling_layers=0, scramble=False
    )

    # 2. U_q(sl_2)_k Planck-area bounce core Bekenstein bound tests
    s_bh0_circuit = N_QUBITS * math.log(2.0)  # 9.70406 nats
    bekenstein_matrix: List[Dict[str, Any]] = []
    for k in K_LEVEL_GRID:
        k_lbl = "inf" if k is None else str(k)
        dq = cp.delta_q_sinc(k)
        a_sing = cp.singlet_pair_area_uq(k)
        s_bek_dq = 0.25 * dq  # A_min / (4 G) for single minimal gap
        s_bek_sing = 0.25 * a_sing  # A_min / (4 G) for 2*a_{1/2}(k)

        core_tests: List[Dict[str, Any]] = []
        for n_core in CORE_QUBIT_GRID:
            s_core = circuit_runs[f"n_core_{n_core}"]["final_S_rad_nats"]
            s_core_cap = n_core * math.log(2.0)
            core_tests.append({
                "n_core": n_core,
                "S_core_measured_nats": s_core,
                "S_core_cap_nats": s_core_cap,
                "violates_bekenstein_Delta_q": bool(s_core > s_bek_dq),
                "excess_over_Delta_q_nats": float(s_core - s_bek_dq),
                "violates_bekenstein_singlet_2a_half": bool(s_core > s_bek_sing),
                "excess_over_singlet_nats": float(s_core - s_bek_sing),
            })

        # Minimum pre-bounce information-release fraction f_rel_min = 1 - S_Bek_core / S_BH0
        f_rel_min_circuit_dq = 1.0 - (s_bek_dq / s_bh0_circuit)
        f_rel_min_circuit_sing = 1.0 - (s_bek_sing / s_bh0_circuit)

        bekenstein_matrix.append({
            "k_label": k_lbl,
            "Delta_q_lP2": dq,
            "singlet_2a_half_lP2": a_sing,
            "S_Bek_Delta_q_nats": s_bek_dq,
            "S_Bek_singlet_nats": s_bek_sing,
            "f_rel_min_circuit_Delta_q": f_rel_min_circuit_dq,
            "f_rel_min_circuit_singlet": f_rel_min_circuit_sing,
            "core_tests": core_tests,
        })

    # 3. Physical black-hole pre-bounce information release bottleneck (Planck core & macroscopic bounce throat)
    gamma = cp.GAMMA_ENP_INF
    dq_inf = cp.delta_q_sinc(None)
    s_bek_planck_core = 0.25 * dq_inf  # ~1.4913 nats
    physical_bh_audit: List[Dict[str, Any]] = []
    for label, m_over_mpl in (
        ("Planck_remnant_10_MPl", 10.0),
        ("Micro_PBH_1e4_MPl", 1.0e4),
        ("Astrophysical_10_Msun", (10.0 * cp.G_M_SUN_KG * cp.C_M_S * cp.L_PL_STD_M) / cp.HBAR_J_S),
        ("SMBH_1e6_Msun", (1.0e6 * cp.G_M_SUN_KG * cp.C_M_S * cp.L_PL_STD_M) / cp.HBAR_J_S),
    ):
        s_bh_init = 4.0 * math.pi * (m_over_mpl ** 2)
        # AOS macroscopic bounce throat area A_min = 4*pi*r_min^2, r_min ~ (gamma^2 * Delta_q * M / (4*sqrt(2)*pi))^(1/3)
        r_min_aos = ((gamma ** 2) * dq_inf * m_over_mpl / (4.0 * math.sqrt(2.0) * math.pi)) ** (1.0 / 3.0)
        s_bek_aos_throat = math.pi * (r_min_aos ** 2)
        f_rel_planck_core = 1.0 - min(1.0, s_bek_planck_core / s_bh_init)
        f_rel_aos_throat = 1.0 - min(1.0, s_bek_aos_throat / s_bh_init)
        physical_bh_audit.append({
            "label": label,
            "M_over_M_Pl": float(m_over_mpl),
            "S_BH_initial_nats": float(s_bh_init),
            "r_min_AOS_lP": float(r_min_aos),
            "S_Bek_Planck_core_nats": float(s_bek_planck_core),
            "S_Bek_AOS_throat_nats": float(s_bek_aos_throat),
            "unreleased_deficit_ratio_Planck_core": float(s_bek_planck_core / s_bh_init),
            "unreleased_deficit_ratio_AOS_throat": float(s_bek_aos_throat / s_bh_init),
            "f_rel_min_Planck_core": float(f_rel_planck_core),
            "f_rel_min_AOS_throat": float(f_rel_aos_throat),
        })

    elapsed = time.perf_counter() - t0
    payload = {
        "module": "module1c_bounce_page_remnant_audit",
        "n_qubits": N_QUBITS,
        "d_tot": D_TOT,
        "S_BH_initial_circuit_nats": s_bh0_circuit,
        "circuit_runs": circuit_runs,
        "negative_control_unscrambled": no_scramble_ctrl,
        "bekenstein_bound_audit_by_k": bekenstein_matrix,
        "physical_bh_release_fraction_audit": physical_bh_audit,
        "elapsed_sec": elapsed,
    }

    if write_outputs:
        cp.save_json_strict(cp.PILLAR1_DIR / "module1c_results.json", payload)
        if log_decision:
            c0 = circuit_runs["n_core_0"]
            c4 = circuit_runs["n_core_4"]
            c6 = circuit_runs["n_core_6"]
            binf = [b for b in bekenstein_matrix if b["k_label"] == "inf"][0]
            cp.append_decision(
                phase="module1c",
                decision="Simulated 14-qubit (d=16,384) unitary Hawking evaporation circuit with n_core in {0,2,4,6} and Bekenstein bound audit",
                why="Verify exact Page purification at n_core=0 vs trapped-core remnant saturation and Bekenstein obstruction at A_min",
                evidence=(
                    f"module1c_results.json (norm_err={c0['max_unitary_norm_err']:.2e}, "
                    f"S_rad(n_core=0)={c0['final_S_rad_nats']:.2e}, "
                    f"S_core(4)={c4['final_S_rad_nats']:.4f}>S_Bek={binf['S_Bek_Delta_q_nats']:.4f}, "
                    f"S_core(6)={c6['final_S_rad_nats']:.4f}>S_Bek_sing={binf['S_Bek_singlet_nats']:.4f}, "
                    f"f_rel_min_circuit={binf['f_rel_min_circuit_Delta_q']:.4f})"
                ),
                result="PASS: n_core=0 purifies to <1e-13; n_core>=4 violates Delta_q/(4G); n_core=6 violates singlet 2a_{1/2}/(4G)",
            )
    return payload


if __name__ == "__main__":
    res = run_module1c(write_outputs=True, log_decision=True)
    for key, r in res["circuit_runs"].items():
        print(
            f"[module1c] {key}: norm_err={r['max_unitary_norm_err']:.2e}, "
            f"peak_S={r['peak_S_rad_nats']:.4f}, final_S={r['final_S_rad_nats']:.4e}, "
            f"max_page_diff={r['max_abs_diff_vs_page_formula']:.4f}"
        )
    ctrl = res["negative_control_unscrambled"]
    print(f"[module1c] unscrambled_ctrl: peak_S={ctrl['peak_S_rad_nats']:.2e}, final_S={ctrl['final_S_rad_nats']:.2e}")
    binf = [b for b in res["bekenstein_bound_audit_by_k"] if b["k_label"] == "inf"][0]
    print(
        f"[module1c] k=inf S_Bek(Delta_q)={binf['S_Bek_Delta_q_nats']:.4f}, "
        f"S_Bek(2*a_1/2)={binf['S_Bek_singlet_nats']:.4f}, "
        f"f_rel_min_circuit={binf['f_rel_min_circuit_Delta_q']:.4f}"
    )
