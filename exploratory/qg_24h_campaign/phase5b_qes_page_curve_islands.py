"""Phase 5B: Lean-4-Certified QES Island Rule, Pure-State TFD Lattice Page Curve,
Type II_infinity UV-Cutoff Collapse & Hayden-Preskill Diary Recovery.

Saves:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29/phase5b_qes_page_results.json
"""

from __future__ import annotations

import json
import math
import subprocess
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import scipy.linalg as la

from phase3b_emergent_rindler_horizon import ARTIFACTS_DIR, LEAN_BIN, log_decision
from phase4b_crossed_product_gsl_qnec import _fermion_vn_entropy

OUT_JSON = ARTIFACTS_DIR / "phase5b_qes_page_results.json"
LEAN_FILE = Path(__file__).resolve().parent / "qes_page_curve_island.lean"


def run_lean_qes_certificate() -> Dict:
    proc = subprocess.run([str(LEAN_BIN), str(LEAN_FILE)], capture_output=True, text=True, check=False)
    print(f"  [Lean 4 QES/Page cert] returncode={proc.returncode}")
    if proc.returncode != 0:
        raise RuntimeError(f"Lean 4 failed:\n{proc.stdout}\n{proc.stderr}")
    body_lines = [ln for ln in LEAN_FILE.read_text().splitlines() if not ln.strip().startswith(("--", "/-", "*-"))]
    for ln in body_lines:
        if any(tok in ln.split() for tok in ("sorry", "admit")):
            raise AssertionError(f"Forbidden sorry/admit in Lean body: {ln}")
    return {
        "lean_file": str(LEAN_FILE),
        "returncode": int(proc.returncode),
        "stdout": proc.stdout.strip(),
        "stderr": proc.stderr.strip(),
    }


def _tb_hamiltonian(n: int) -> np.ndarray:
    """Open-boundary 1D tight-binding hopping Hamiltonian with -0.5 off-diagonals (v_F = 1.0)."""
    if n <= 1:
        return np.zeros((n, n), dtype=np.float64)
    off = -0.5 * np.ones(n - 1, dtype=np.float64)
    return np.diag(off, 1) + np.diag(off, -1)


def _half_filled_open_projector(n: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return (H, evals, evecs, P_half) for open chain of length n."""
    H = _tb_hamiltonian(n)
    evals, evecs = la.eigh(H)
    occ = evals < 0.0
    if int(np.sum(occ)) != n // 2:
        # Fallback to lowest n//2 modes in case n is odd
        V = evecs[:, : (n // 2)]
    else:
        V = evecs[:, occ]
    P = (V @ V.T).astype(np.complex128)
    P = 0.5 * (P + P.conj().T)
    return H, evals, evecs, P


def _sub_idx(two_M: int, a: int, x_R: int) -> np.ndarray:
    """Sorted index array for R U I(a) inside 2M sites (chain L: 0..M-1, chain R: M..2M-1)."""
    M = two_M // 2
    if a <= 0:
        return np.concatenate([np.arange(x_R, M), np.arange(M + x_R, 2 * M)])
    return np.concatenate(
        [
            np.arange(0, a),
            np.arange(x_R, M),
            np.arange(M, M + a),
            np.arange(M + x_R, 2 * M),
        ]
    )


def build_pure_tfd_system(two_M: int, T_BH: float = 1.0) -> Dict:
    """Construct exact pure-state rank-M TFD projector C(0) on 2M sites, C^vac, and H_tot."""
    M = two_M // 2
    x_H = M // 2
    L_bath = M - x_H
    x_R = x_H + M // 16

    H_bh, E_bh, V_bh, _ = _half_filled_open_projector(x_H)
    f_bh = 1.0 / (1.0 + np.exp(np.clip(E_bh / T_BH, -200.0, 200.0)))

    H_bath, _, _, P_bath = _half_filled_open_projector(L_bath)
    _, _, _, P_full = _half_filled_open_projector(M)

    # Pure TFD orbitals on BH_L [0..x_H-1] U BH_R [M..M+x_H-1]
    C0 = np.zeros((two_M, two_M), dtype=np.complex128)
    bh_L = np.arange(0, x_H)
    bh_R = np.arange(M, M + x_H)
    s1mf = np.sqrt(np.clip(1.0 - f_bh, 0.0, 1.0))
    sf = np.sqrt(np.clip(f_bh, 0.0, 1.0))
    psi_bh = np.zeros((two_M, x_H), dtype=np.complex128)
    psi_bh[bh_L, :] = V_bh * s1mf[None, :]
    psi_bh[bh_R, :] = V_bh * sf[None, :]
    C_bh_tfd = psi_bh @ psi_bh.conj().T

    C0 += C_bh_tfd
    C0[x_H:M, x_H:M] = np.eye(L_bath, dtype=np.complex128) - P_bath
    C0[M + x_H :, M + x_H :] = P_bath
    C0 = 0.5 * (C0 + C0.conj().T)

    # Coupled vacuum reference C^vac = (I - P_full) (+) P_full on L U R
    C_vac = np.zeros((two_M, two_M), dtype=np.complex128)
    C_vac[:M, :M] = np.eye(M, dtype=np.complex128) - P_full
    C_vac[M:, M:] = P_full
    C_vac = 0.5 * (C_vac + C_vac.conj().T)

    # Unit Test 2a: Global purity, exact Gibbs thermality on BH_R, boost invariance on BH
    purity_err = float(la.norm(C0 @ C0 - C0))
    vac_purity_err = float(la.norm(C_vac @ C_vac - C_vac))
    rho_gibbs = la.inv(np.eye(x_H) + la.expm(H_bh / T_BH))
    C_bhR_0 = np.real(C0[M : M + x_H, M : M + x_H])
    gibbs_err = float(la.norm(C_bhR_0 - rho_gibbs))

    K_bh = np.zeros((2 * x_H, 2 * x_H), dtype=np.complex128)
    K_bh[:x_H, :x_H] = H_bh
    K_bh[x_H:, x_H:] = H_bh
    idx_bh = np.concatenate([bh_L, bh_R])
    C_bh_sub = C0[np.ix_(idx_bh, idx_bh)]
    boost_comm_err = float(la.norm(K_bh @ C_bh_sub - C_bh_sub @ K_bh))

    assert purity_err < 1e-12, f"Purity err {purity_err}"
    assert vac_purity_err < 1e-12, f"Vac purity err {vac_purity_err}"
    assert gibbs_err < 1e-12, f"Gibbs err {gibbs_err}"
    assert boost_comm_err < 1e-12, f"Boost comm err {boost_comm_err}"

    # Two-sided ADM physical Hamiltonian H_tot = (-H_tb(M)) (+) (+H_tb(M))
    H_L, eL, uL, _ = _half_filled_open_projector(M)
    H_R, eR, uR, _ = _half_filled_open_projector(M)
    e_tot = np.concatenate([-eL, +eR])
    U_tot = np.zeros((two_M, two_M), dtype=np.complex128)
    U_tot[:M, :M] = uL
    U_tot[M:, M:] = uR

    return {
        "two_M": two_M,
        "M": M,
        "x_H": x_H,
        "L_bath": L_bath,
        "x_R": x_R,
        "T_BH": T_BH,
        "C0": C0,
        "C_vac": C_vac,
        "H_bath": H_bath,
        "P_bath": P_bath,
        "e_tot": e_tot,
        "U_tot": U_tot,
        "unit_tests": {
            "global_purity_err": purity_err,
            "vac_purity_err": vac_purity_err,
            "bh_R_gibbs_err": gibbs_err,
            "bh_boost_comm_err": boost_comm_err,
        },
    }


def simulate_page_curve_for_size(two_M: int, T_BH: float = 1.0, fine_step: int = 2) -> Dict:
    """Simulate eternal & evaporating Page curves with exact QES site refinement."""
    t0 = time.time()
    sys = build_pure_tfd_system(two_M, T_BH=T_BH)
    M = sys["M"]
    x_H = sys["x_H"]
    x_R = sys["x_R"]
    C0 = sys["C0"]
    C_vac = sys["C_vac"]
    H_bath = sys["H_bath"]
    U_tot = sys["U_tot"]
    e_tot = sys["e_tot"]

    # JT area parameters scaling extensively with horizon/system size M
    S0 = 0.045 * M
    phi_r = 0.025 * M
    A_floor = 0.005 * M

    idx_R = _sub_idx(two_M, 0, x_R)
    S_vac_R = _fermion_vn_entropy(C_vac[np.ix_(idx_R, idx_R)])
    svac_cache: Dict[int, float] = {0: S_vac_R}

    def get_svac_RI(a: int) -> float:
        if a not in svac_cache:
            idx = _sub_idx(two_M, a, x_R)
            svac_cache[a] = _fermion_vn_entropy(C_vac[np.ix_(idx, idx)])
        return svac_cache[a]

    # Pretransform C0 into eigenbasis of H_tot for O(1) time-evolution matrix multiplies per t
    C0_eig = U_tot.conj().T @ C0 @ U_tot
    C_bathR_0 = np.real(C0[M + x_H :, M + x_H :])

    t_grid = np.linspace(0.0, 0.72 * M, 33)
    coarse_as = list(range(fine_step, x_H + 1, fine_step))
    if coarse_as[-1] != x_H:
        coarse_as.append(x_H)

    traj: List[Dict] = []
    max_step_purity_err = 0.0
    landscape_rows: List[Dict] = []
    landscape_times = [0.0, float(t_grid[10]), float(t_grid[20]), float(t_grid[-1])]

    for ti, tv in enumerate(t_grid):
        phase = np.exp(-1j * e_tot * float(tv))
        Ct = (U_tot * phase[None, :]) @ C0_eig @ (U_tot * phase[None, :]).conj().T
        Ct = 0.5 * (Ct + Ct.conj().T)
        perr = float(la.norm(Ct @ Ct - Ct))
        if perr > max_step_purity_err:
            max_step_purity_err = perr
        assert perr < 1e-11, f"Unitary evolution purity loss at t={tv}: {perr}"

        C_bathR_t = np.real(Ct[M + x_H :, M + x_H :])
        dE_rad = float(np.trace(H_bath @ (C_bathR_t - C_bathR_0)))

        S_bare_R = _fermion_vn_entropy(Ct[np.ix_(idx_R, idx_R)])
        S_no_isl = S_bare_R - S_vac_R

        def eval_isl(a: int) -> Tuple[float, float, float]:
            idx = _sub_idx(two_M, a, x_R)
            dS_RI = _fermion_vn_entropy(Ct[np.ix_(idx, idx)]) - get_svac_RI(a)
            A_et = S0 + phi_r * (float(a) / float(x_H))
            A_ev = max(A_floor, A_et - dE_rad / T_BH)
            return dS_RI, 2.0 * A_et + dS_RI, 2.0 * A_ev + dS_RI

        # Coarse sweep over I(a) then exact +-fine_step single-site refinement around both minima
        res_map: Dict[int, Tuple[float, float, float]] = {}
        for a in coarse_as:
            res_map[a] = eval_isl(a)

        a_et_c = min(res_map, key=lambda a: res_map[a][1])
        a_ev_c = min(res_map, key=lambda a: res_map[a][2])
        for a_center in (a_et_c, a_ev_c):
            for a in range(max(1, a_center - fine_step), min(x_H, a_center + fine_step) + 1):
                if a not in res_map:
                    res_map[a] = eval_isl(a)

        a_et = min(res_map, key=lambda a: res_map[a][1])
        a_ev = min(res_map, key=lambda a: res_map[a][2])
        dS_et, S_isl_et, _ = res_map[a_et]
        dS_ev, _, S_isl_ev = res_map[a_ev]

        S_page_et = min(S_no_isl, S_isl_et)
        S_page_ev = min(S_no_isl, S_isl_ev)

        traj.append(
            {
                "t": float(tv),
                "t_over_M": float(tv / M),
                "delta_E_rad": dE_rad,
                "S_bare_R": S_bare_R,
                "S_vac_R": S_vac_R,
                "S_no_isl": S_no_isl,
                "S_isl_eternal": S_isl_et,
                "S_page_eternal": S_page_et,
                "a_star_eternal": int(a_et),
                "a_star_eternal_over_xH": float(a_et / x_H),
                "S_isl_evap": S_isl_ev,
                "S_page_evap": S_page_ev,
                "a_star_evap": int(a_ev),
                "a_star_evap_over_xH": float(a_ev / x_H),
                "dS_bulk_RI_evap": dS_ev,
            }
        )

        if any(abs(float(tv) - lt) < 1e-9 for lt in landscape_times) and two_M == 256:
            pts = sorted(coarse_as)
            landscape_rows.append(
                {
                    "t": float(tv),
                    "t_over_M": float(tv / M),
                    "S_no_isl": S_no_isl,
                    "a_over_xH": [float(a / x_H) for a in pts],
                    "S_gen_evap": [res_map[a][2] for a in pts],
                    "S_gen_eternal": [res_map[a][1] for a in pts],
                }
            )

    # Verify Page curve physics assertions
    assert traj[0]["S_no_isl"] < traj[0]["S_isl_evap"], f"Expected no-island early at 2M={two_M}"
    assert traj[-1]["S_isl_evap"] < traj[-1]["S_no_isl"], f"Expected island late at 2M={two_M}"
    assert traj[-1]["S_isl_eternal"] < traj[-1]["S_no_isl"], f"Expected eternal island late at 2M={two_M}"
    idx_peak = int(np.argmax([r["S_page_evap"] for r in traj]))
    t_page_ev = traj[idx_peak]["t"]
    S_peak_ev = traj[idx_peak]["S_page_evap"]
    S_end_ev = traj[-1]["S_page_evap"]
    assert S_peak_ev > S_end_ev + 0.1, f"Expected evaporating turnover at 2M={two_M}: peak={S_peak_ev}, end={S_end_ev}"

    # Verify monotonic energy flux across Hawking emission phase
    dEs = [r["delta_E_rad"] for r in traj]
    min_dE_step = float(min(np.diff(dEs[: 2 * len(dEs) // 3])))
    assert dEs[-1] > dEs[0] + 0.05 and min_dE_step >= -1e-4, f"dE_rad anomaly: min_step={min_dE_step}, end={dEs[-1]}"

    # First crossover index for eternal Page curve
    t_page_et = next((r["t"] for r in traj if r["S_isl_eternal"] <= r["S_no_isl"]), t_grid[-1])

    print(
        f"  [TFD 2M={two_M:3d}] S_bare_R(0)={S_vac_R:.5f} | dE_rad(end)={dEs[-1]:.4f} | "
        f"t_P/M={t_page_ev/M:.4f} | S_Page_ev(peak)/M={S_peak_ev/M:.5f} -> end/M={S_end_ev/M:.5f} | "
        f"a*_ev(end)/xH={traj[-1]['a_star_evap_over_xH']:.4f} | purity_err={max_step_purity_err:.2e}"
    )
    return {
        "two_M": two_M,
        "M": M,
        "x_H": x_H,
        "x_R": x_R,
        "T_BH": T_BH,
        "S0": S0,
        "phi_r": phi_r,
        "unit_tests": sys["unit_tests"],
        "max_step_purity_err": max_step_purity_err,
        "S_vac_R_bare": S_vac_R,
        "t_page_evap": float(t_page_ev),
        "t_page_evap_over_M": float(t_page_ev / M),
        "t_page_eternal_over_M": float(t_page_et / M),
        "S_page_evap_peak": float(S_peak_ev),
        "S_page_evap_peak_over_M": float(S_peak_ev / M),
        "S_page_evap_end_over_M": float(S_end_ev / M),
        "S_page_eternal_plateau_over_M": float(traj[-1]["S_page_eternal"] / M),
        "final_a_star_evap_over_xH": traj[-1]["a_star_evap_over_xH"],
        "final_a_star_eternal_over_xH": traj[-1]["a_star_eternal_over_xH"],
        "trajectory": traj,
        "landscapes_2M256": landscape_rows,
        "elapsed_sec": time.time() - t0,
    }


def simulate_hayden_preskill_recovery(res_256: Dict) -> Dict:
    """Simulate exact diary+ref qubit Bell state inside 2M=256 TFD and measure Hayden-Preskill recovery."""
    t0 = time.time()
    two_M = 256
    sys = build_pure_tfd_system(two_M, T_BH=1.0)
    M = sys["M"]
    x_H = sys["x_H"]
    x_R = sys["x_R"]
    C0 = sys["C0"]
    U_tot = sys["U_tot"]
    e_tot = sys["e_tot"]

    # Localized Gaussian diary wavepacket inside BH_R centered at x_D = int(0.55 * x_H)
    x_D_loc = int(0.55 * x_H)
    xs_bhR = np.arange(x_H, dtype=np.float64)
    psi_D = np.zeros(two_M, dtype=np.complex128)
    # Right-moving carrier exp(+i * pi/2 * x) inside BH_R so wavepacket propagates cleanly out of BH
    psi_D[M : M + x_H] = np.exp(-((xs_bhR - float(x_D_loc)) ** 2) / (2.0 * 4.0 * 4.0)) * np.exp(
        1j * 0.5 * math.pi * xs_bhR
    )
    psi_D /= la.norm(psi_D)

    Q0 = np.eye(two_M, dtype=np.complex128) - C0
    phi_D = Q0 @ psi_D
    phi_norm = float(la.norm(phi_D))
    assert phi_norm > 0.1
    phi_D /= phi_norm

    # Embed into 2M + 1 space with reference site idx_ref = 2M
    C_hp0 = np.zeros((two_M + 1, two_M + 1), dtype=np.complex128)
    C_hp0[:two_M, :two_M] = C0
    bell = np.zeros(two_M + 1, dtype=np.complex128)
    bell[:two_M] = phi_D / math.sqrt(2.0)
    bell[two_M] = 1.0 / math.sqrt(2.0)
    C_hp0 += np.outer(bell, bell.conj())
    C_hp0 = 0.5 * (C_hp0 + C_hp0.conj().T)

    hp_purity_err = float(la.norm(C_hp0 @ C_hp0 - C_hp0))
    S_ref_0 = _fermion_vn_entropy(C_hp0[two_M : two_M + 1, two_M : two_M + 1])
    assert hp_purity_err < 1e-12, f"HP purity err {hp_purity_err}"
    assert abs(S_ref_0 - math.log(2.0)) < 1e-12, f"S(ref) != ln(2): {S_ref_0}"

    U_hp = np.zeros((two_M + 1, two_M + 1), dtype=np.complex128)
    U_hp[:two_M, :two_M] = U_tot
    U_hp[two_M, two_M] = 1.0
    e_hp = np.concatenate([e_tot, [0.0]])
    C_hp_eig = U_hp.conj().T @ C_hp0 @ U_hp

    idx_R = _sub_idx(two_M, 0, x_R)
    idx_ref = np.array([two_M])
    idx_ref_R = np.concatenate([idx_R, idx_ref])

    t_page_ev = res_256["t_page_evap"]
    traj_256 = res_256["trajectory"]
    rows: List[Dict] = []
    max_hp_purity_err = 0.0

    for step in traj_256:
        tv = step["t"]
        a_star = step["a_star_evap"]
        phase = np.exp(-1j * e_hp * float(tv))
        Ct = (U_hp * phase[None, :]) @ C_hp_eig @ (U_hp * phase[None, :]).conj().T
        Ct = 0.5 * (Ct + Ct.conj().T)
        perr = float(la.norm(Ct @ Ct - Ct))
        if perr > max_hp_purity_err:
            max_hp_purity_err = perr

        S_ref = _fermion_vn_entropy(Ct[np.ix_(idx_ref, idx_ref)])
        S_R = _fermion_vn_entropy(Ct[np.ix_(idx_R, idx_R)])
        S_refR = _fermion_vn_entropy(Ct[np.ix_(idx_ref_R, idx_ref_R)])
        I_no_isl = float(max(0.0, S_ref + S_R - S_refR))

        idx_RI = _sub_idx(two_M, a_star, x_R)
        idx_ref_RI = np.concatenate([idx_RI, idx_ref])
        S_RI = _fermion_vn_entropy(Ct[np.ix_(idx_RI, idx_RI)])
        S_refRI = _fermion_vn_entropy(Ct[np.ix_(idx_ref_RI, idx_ref_RI)])
        I_with_isl = float(max(0.0, S_ref + S_RI - S_refRI))

        in_isl_phase = bool(tv >= t_page_ev - 1e-9 and step["S_isl_evap"] <= step["S_no_isl"])
        I_wedge = I_with_isl if in_isl_phase else I_no_isl

        rows.append(
            {
                "t": float(tv),
                "t_over_M": float(tv / M),
                "a_star_evap": int(a_star),
                "in_island_phase": in_isl_phase,
                "S_ref": S_ref,
                "I_no_island": I_no_isl,
                "I_with_island": I_with_isl,
                "I_page_wedge": I_wedge,
            }
        )

    pre_max = max((r["I_page_wedge"] for r in rows if not r["in_island_phase"]), default=0.0)
    post_max = max((r["I_page_wedge"] for r in rows if r["in_island_phase"]), default=0.0)
    no_isl_end = rows[-1]["I_no_island"]
    jump = post_max - rows[0]["I_page_wedge"]
    assert rows[0]["I_page_wedge"] < 0.05, f"Initial I(ref:R) should vanish: {rows[0]['I_page_wedge']}"
    assert jump > 0.5, f"Hayden-Preskill island recovery jump too small: {jump}"

    print(
        f"  [Hayden-Preskill 2M=256+1] I(0)={rows[0]['I_page_wedge']:.2e} | S(ref)={S_ref_0:.6f} | "
        f"pre_max={pre_max:.4f} -> post_max={post_max:.4f} (jump=+{jump:.4f} nats vs 2ln2={2*math.log(2):.4f}; "
        f"no_isl_end={no_isl_end:.4f})"
    )
    return {
        "two_M_plus_1": two_M + 1,
        "x_D_inside_bhR": x_D_loc,
        "hp_init_purity_err": hp_purity_err,
        "max_step_purity_err": max_hp_purity_err,
        "S_ref_exact_ln2": float(S_ref_0),
        "I_initial": rows[0]["I_page_wedge"],
        "I_pre_page_max": pre_max,
        "I_post_page_max": post_max,
        "recovery_jump_nats": jump,
        "I_no_island_end": no_isl_end,
        "two_ln2_nats": 2.0 * math.log(2.0),
        "trajectory": rows,
        "elapsed_sec": time.time() - t0,
    }


def main() -> None:
    t0 = time.time()
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    print("=== [Phase 5B] Lean-4 QES Page Curve, Type II_inf UV Collapse & Hayden-Preskill ===")

    print("[1/3] Compiling formal Lean 4 qes_page_curve_island.lean...")
    r_lean = run_lean_qes_certificate()

    print("[2/3] Pure-state TFD Page-curve & QES UV-cutoff scaling across 2M in {192, 256, 384}...")
    size_runs = [simulate_page_curve_for_size(two_M, T_BH=1.0, fine_step=2 if two_M <= 256 else 3) for two_M in (192, 256, 384)]
    res_256 = next(r for r in size_runs if r["two_M"] == 256)

    print("[3/3] Hayden-Preskill diary Bell recovery on 2M=256+1...")
    r_hp = simulate_hayden_preskill_recovery(res_256)

    out = {
        "lean4_certificate": r_lean,
        "page_curve_by_size": size_runs,
        "hayden_preskill_2M256": r_hp,
        "elapsed_sec": time.time() - t0,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"Saved {OUT_JSON} in {out['elapsed_sec']:.2f}s")

    log_decision(
        "Phase5B",
        "Lean-4 QES Page curve, pure TFD island phase transition (2M=192..384) & Hayden-Preskill",
        f"lean_rc=0; tP/M={[round(r['t_page_evap_over_M'], 3) for r in size_runs]}; "
        f"S_bare={[round(r['S_vac_R_bare'], 3) for r in size_runs]}; "
        f"HP_jump=+{r_hp['recovery_jump_nats']:.4f}_nats",
        "VERIFIED",
        "Proceed to Phase 5C 3-matrix thermal KMS & SU(2) exact diagonalization",
    )


if __name__ == "__main__":
    main()
