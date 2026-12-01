"""Run all Part 2 certified finite-N (N=2, 3) 4-matrix Mini-IKKT thermal KMS SDP
feasibility gates and bounds (isotropic SO(4), anisotropic mu0 != mus, and 3+1 Myers flux).
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Dict, List

import numpy as np

from ikkt4_algebra import eval_exact_g0_moments_4mat, exact_free_sun_4mat_energy
from ikkt4_kms_sdp import build_4mat_kms_engine

OUT_DIR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot5-mini-ikkt-4d-2026-12-01")


def _complex_to_v(vals: np.ndarray) -> np.ndarray:
    v = np.zeros(2 * len(vals), dtype=np.float64)
    v[0::2] = vals.real
    v[1::2] = vals.imag
    return v


def run_g0_gates() -> List[Dict]:
    gate_specs = [
        (2, 1.0, 1.0, "so4", "closed_deg6", 0.5, 100),
        (2, 1.0, 1.0, "so4", "closed_deg8", 1.0, 100),
        (2, 2.0, 1.0, "so3_z2", "closed_deg6", 1.0, 100),
        (3, 1.0, 1.0, "so4", "closed_deg6", 0.5, 29),
        (3, 1.0, 1.0, "so4", "closed_deg6", 1.0, 59),
        (3, 2.0, 1.0, "so3_z2", "closed_deg6", 0.5, 29),
    ]
    gates = []
    for N, mu0, mus, sym, mode, T, n_grid in gate_specs:
        t0 = time.time()
        eng = build_4mat_kms_engine(
            N=N, mu0=mu0, mus=mus, g=0.0, alpha=0.0, mode=mode, symmetry=sym, compact_basis=True
        )
        moms = eval_exact_g0_moments_4mat(N=N, canon_list=eng["canon_list"], T=T, mu0=mu0, mus=mus, n_grid=n_grid)
        v_cand = _complex_to_v(moms)
        chk = eng["check_feasible_vector"](v_cand, T)
        ref = exact_free_sun_4mat_energy(N=N, T=T, mu0=mu0, mus=mus, n_grid=max(n_grid, 160))
        row = {
            "N": N,
            "mu0": mu0,
            "mus": mus,
            "symmetry": sym,
            "mode": mode,
            "T": T,
            "n_grid": n_grid,
            "n_vars": eng["n_vars"],
            "n_act": eng["n_act"],
            "eq_res": eng["eq_res"],
            "E_exact": ref["E_SU_N"],
            "E_ungauged": ref["E_ungauged"],
            "wall_sec": time.time() - t0,
            **chk,
        }
        print(
            f"[GATE] N={N} sym={sym} mode={mode} mu=({mu0},{mus}) T={T}: "
            f"E={row['E_from_v']:.6f} (exact {row['E_exact']:.6f}), "
            f"eq_err={row['max_eq_err']:.2e}, min_pos_rel={row['min_pos_eig_rel']:.2e} (raw {row['min_pos_eig']:.2e}), "
            f"max_kms={row['max_D_op_minus_betaC']:.2e} ({row['wall_sec']:.1f}s)"
        )
        assert row["max_eq_err"] < 1e-11, f"Gate failed eq_err: {row}"
        assert row["min_pos_eig_rel"] >= -1e-13, f"Gate failed min_pos_eig_rel: {row}"
        assert row["max_D_op_minus_betaC"] <= 1e-10, f"Gate failed KMS: {row}"
        gates.append(row)
    return gates


def run_thermal_bounds() -> Dict:
    out: Dict = {}

    # 1. Free g=0 KMS bounds at T=1.0 (isotropic & anisotropic)
    free_rows = []
    for N, mu0, mus, sym, mode in [
        (2, 1.0, 1.0, "so4", "closed_deg6"),
        (2, 1.0, 1.0, "so4", "closed_deg8"),
        (3, 1.0, 1.0, "so4", "closed_deg6"),
        (2, 2.0, 1.0, "so3_z2", "closed_deg6"),
        (3, 2.0, 1.0, "so3_z2", "closed_deg6"),
    ]:
        t0 = time.time()
        eng = build_4mat_kms_engine(N=N, mu0=mu0, mus=mus, g=0.0, alpha=0.0, mode=mode, symmetry=sym, compact_basis=True)
        sol = eng["solve_T"](1.0, targets=("H", "R0_2", "Rs_2", "Y4"))
        ref = exact_free_sun_4mat_energy(N=N, T=1.0, mu0=mu0, mus=mus)
        row = {
            "N": N, "mu0": mu0, "mus": mus, "symmetry": sym, "mode": mode, "T": 1.0,
            "n_vars": eng["n_vars"], "n_act": eng["n_act"], "eq_res": eng["eq_res"],
            "E_exact": ref["E_SU_N"], "bounds": sol, "wall_sec": time.time() - t0,
        }
        print(
            f"[g=0] N={N} sym={sym} mode={mode} mu=({mu0},{mus}) T=1.0: "
            f"H in [{sol['H']['min']:.4f}, {sol['H']['max']:.4f}] (exact {ref['E_SU_N']:.4f}, "
            f"st={sol['H']['status_min']}/{sol['H']['status_max']}) ({row['wall_sec']:.1f}s)"
        )
        free_rows.append(row)
    out["free_g0_T1"] = free_rows

    # 2. Isotropic SO(4) Pure 4-Matrix Yang-Mills (mu0=mus=0, g=1) and Massive YM (mu0=mus=1, g=1)
    iso_rows = []
    for label, mu_val, T_list, mode_list in [
        ("pure_ym_so4", 0.0, [0.5, 1.0, 2.0], [(2, "closed_deg8"), (3, "closed_deg6"), (3, "closed_deg8")]),
        ("massive_ym_so4", 1.0, [0.5, 1.0, 2.0], [(2, "closed_deg8"), (3, "closed_deg8")]),
    ]:
        for N, mode in mode_list:
            t0 = time.time()
            eng = build_4mat_kms_engine(
                N=N, mu0=mu_val, mus=mu_val, g=1.0, alpha=0.0, mode=mode, symmetry="so4", compact_basis=True
            )
            t_build = time.time() - t0
            for T in T_list:
                if label == "pure_ym_so4" and N == 3 and mode == "closed_deg6" and T != 1.0:
                    continue
                ts = time.time()
                sol = eng["solve_T"](T, targets=("H", "R0_2", "Rs_2", "R4_2", "Y4"))
                row = {
                    "regime": label, "N": N, "mu0": mu_val, "mus": mu_val, "g": 1.0, "alpha": 0.0,
                    "symmetry": "so4", "mode": mode, "T": T,
                    "n_vars": eng["n_vars"], "n_act": eng["n_act"], "eq_res": eng["eq_res"],
                    "build_sec": t_build, "solve_sec": time.time() - ts, "bounds": sol,
                }
                print(
                    f"[{label}] N={N} {mode} T={T}: "
                    f"H in [{sol['H']['min']:.4f}, {sol['H']['max']:.4f}] ({sol['H']['status_min']}/{sol['H']['status_max']}), "
                    f"R0^2 in [{sol['R0_2']['min']:.3f}, {sol['R0_2']['max']:.3f}], "
                    f"Y4 in [{sol['Y4']['min']:.3f}, {sol['Y4']['max']:.3f}] ({row['solve_sec']:.1f}s)"
                )
                iso_rows.append(row)
    out["isotropic_so4_ym"] = iso_rows

    # 3. Anisotropic Lorentzian-regulated (mu0 != mus) and 3+1 Myers-deformed (alpha > 0) 4-Matrix Mini-IKKT
    aniso_rows = []
    specs = [
        ("aniso_heavy_time", 2.0, 1.0, 1.0, 0.0, "closed_deg6", False),
        ("aniso_light_time", 0.5, 1.0, 1.0, 0.0, "closed_deg6", False),
        ("myers_3plus1_a1.5", 1.0, 1.0, 1.0, 1.5, "closed_deg6", True),
        ("myers_3plus1_a2.0", 1.0, 1.0, 1.0, 2.0, "closed_deg6", True),
    ]
    for label, mu0, mus, g, alpha, mode, use_k in specs:
        for N in (2, 3):
            t0 = time.time()
            eng = build_4mat_kms_engine(
                N=N, mu0=mu0, mus=mus, g=g, alpha=alpha, mode=mode, symmetry="so3_z2",
                use_kappa_lmi=use_k, compact_basis=True,
            )
            t_build = time.time() - t0
            ts = time.time()
            tgts = ("H", "R0_2", "Rs_2", "Y4", "M3") if alpha != 0.0 else ("H", "R0_2", "Rs_2", "Y0s", "Yss", "Y4")
            sol = eng["solve_T"](1.0, targets=tgts, enforce_gibbs_sign=(alpha != 0.0))
            row = {
                "regime": label, "N": N, "mu0": mu0, "mus": mus, "g": g, "alpha": alpha,
                "symmetry": "so3_z2", "mode": mode, "T": 1.0,
                "n_vars": eng["n_vars"], "n_act": eng["n_act"], "eq_res": eng["eq_res"],
                "build_sec": t_build, "solve_sec": time.time() - ts, "bounds": sol,
            }
            print(
                f"[{label}] N={N} {mode} T=1.0 (n_act={eng['n_act']}): "
                f"H in [{sol['H']['min']:.4f}, {sol['H']['max']:.4f}] ({sol['H']['status_min']}/{sol['H']['status_max']}), "
                f"R0^2 in [{sol['R0_2']['min']:.3f}, {sol['R0_2']['max']:.3f}], "
                f"Rs^2 in [{sol['Rs_2']['min']:.3f}, {sol['Rs_2']['max']:.3f}] ({row['solve_sec']:.1f}s)"
            )
            aniso_rows.append(row)
    out["anisotropic_and_myers_so3z2"] = aniso_rows
    return out


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    gates = run_g0_gates()
    bounds = run_thermal_bounds()
    payload = {
        "feasibility_gates_g0": gates,
        **bounds,
    }
    out_path = OUT_DIR / "results_part2_4mat_kms.json"
    out_path.write_text(json.dumps(payload, indent=2))
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
