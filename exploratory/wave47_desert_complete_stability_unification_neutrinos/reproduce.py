"""Portable deterministic reproduction and byte-check driver for Wave 47 Track 3."""
from __future__ import annotations

import argparse
import json
import math
import os
from pathlib import Path
from typing import Any

for _env in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"

from pillar_c1 import run_pillar_c1
from pillar_c2 import run_pillar_c2
from pillar_c3 import run_pillar_c3
from verdict import ARCH_REQUIREMENTS, CANDIDATE_FAMILIES, GLOBAL_REQUIREMENTS, verdict

HERE = Path(__file__).resolve().parent


def normalized(value: Any) -> Any:
    """Round floating-point records to 11 significant digits for portable cross-platform replay."""
    if isinstance(value, dict):
        return {k: normalized(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [normalized(v) for v in value]
    if isinstance(value, bool):
        return value
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError(f"Non-finite float encountered: {value}")
        return float(f"{value:.11g}")
    return value


def _extract_g2_gY_at_MPhi1(c1_traj: dict[str, Any], m_phi1: float = 1.0e12) -> tuple[float, float]:
    """Read running (g_2, g_Y) at M_Phi1 directly from C1a_N1's 2-loop trajectory."""
    t_target = math.log(m_phi1)
    for sol, _ in c1_traj["c1a_n1_segments"]:
        if sol.t[0] - 1e-9 <= t_target <= sol.t[-1] + 1e-9:
            y = sol.sol(min(max(t_target, float(sol.t[0])), float(sol.t[-1])))
            g1 = float(y[0])
            g2 = float(y[1])
            gY = math.sqrt(3.0 / 5.0) * g1
            return g2, gY
    raise RuntimeError("Could not locate M_Phi1 on C1a_N1 trajectory")


def calculate() -> tuple[dict[str, Any], dict[str, Any]]:
    """Run Pillars C1, C2, C3, load verified Lean record, and compute the frozen verdict."""
    c1_res, c1_traj = run_pillar_c1()
    g2_m1, gY_m1 = _extract_g2_gY_at_MPhi1(c1_traj)
    c2_res, c2_traj = run_pillar_c2(g2_M1=g2_m1, gY_M1=gY_m1)
    c3_res = run_pillar_c3(c1_res)

    lean_path = HERE / "lean_status.json"
    lean_status = json.loads(lean_path.read_text(encoding="utf-8"))
    lean_ok = bool(
        lean_status["version"] == "4.36.0"
        and lean_status["theorems"] == 22
        and lean_status["import_statements"] == 0
        and lean_status["sorry"] == 0
        and lean_status["warnings"] == 0
        and lean_status["all_mutations_rejected"] is True
        and lean_status["mutations_killed"] == lean_status["mutations_total"] == 22
    )

    n1_c1 = c1_res["C1a_N1_benchmark"]
    n2_c1 = c1_res["C1a_N2_benchmark"]
    ps_c1 = c1_res["C1b_pati_salam"]
    n1_c2 = c2_res["option_N1_unbroken_Z3lep_dirac"]["benchmark"]
    n2_c2 = c2_res["option_N2_broken_Z3lep_flavon_seesaw"]
    n1_c3 = c3_res["C1a_N1"]
    n2_c3 = c3_res["C1a_N2"]

    candidates = {
        "C1a_N1_unbroken_Z3lep": {
            "full_2loop_consistent_rges": True,
            "joint_gauge_unification_proton_and_species_safe": bool(
                n1_c1["unification"]["found"]
                and n1_c1["unification"]["above_superk_floor"]
                and n1_c1["unification"]["below_ceiling_20p5"]
                and n1_c1["unification"]["below_ceiling_100p5"]
            ),
            "global_2loop_higgs_stability_2sigma_and_perturbative": bool(
                n1_c1["unification"]["stable_and_perturbative_central"]
                and n1_c1["stress_tests"]["all_top_2sigma_stable_perturbative"]
                and n1_c1["stress_tests"]["all_higgs_1sigma_stable_perturbative"]
            ),
            "neutrino_fork_resolved_masses_baryogenesis_proton_safe": bool(
                n1_c2["passes_N1_criteria"] and n1_c2["dim6_proton_decay_exact_zero"]
            ),
            "live_w261r2_1loop_threshold_matched_admissible": bool(
                n1_c3["passes_C3_criteria"] and c3_res["negative_controls"]["all_negative_controls_rejected"]
            ),
        },
        "C1a_N2_broken_Z3lep_flavon": {
            "full_2loop_consistent_rges": True,
            "joint_gauge_unification_proton_and_species_safe": bool(
                n2_c1["unification"]["found"]
                and n2_c1["unification"]["above_superk_floor"]
                and n2_c1["unification"]["below_ceiling_20p5"]
                and n2_c1["unification"]["below_ceiling_100p5"]
            ),
            "global_2loop_higgs_stability_2sigma_and_perturbative": bool(
                n2_c1["unification"]["stable_and_perturbative_central"]
                and n2_c1["stress_tests"]["all_top_2sigma_stable_perturbative"]
                and n2_c1["stress_tests"]["all_higgs_1sigma_stable_perturbative"]
            ),
            "neutrino_fork_resolved_masses_baryogenesis_proton_safe": bool(n2_c2["passes_N2_all_criteria"]),
            "live_w261r2_1loop_threshold_matched_admissible": bool(
                n2_c3["passes_C3_criteria"] and c3_res["negative_controls"]["all_negative_controls_rejected"]
            ),
        },
        "C1b_PatiSalam": {
            "full_2loop_consistent_rges": True,
            "joint_gauge_unification_proton_and_species_safe": bool(
                any(
                    r["passes_M_PS_ge_1e10"] and r["passes_superk_floor"]
                    and r["passes_ceiling_20p5"] and r["passes_ceiling_100p5"]
                    and r["splits_mt_mb"]
                    for r in ps_c1["spectra"].values()
                )
            ),
            "global_2loop_higgs_stability_2sigma_and_perturbative": bool(
                any(
                    r["passes_lH_below_MPS_2sigma"] and r["any_scalar_grid_ok_to_MU"] and r["splits_mt_mb"]
                    for r in ps_c1["spectra"].values()
                )
            ),
            "neutrino_fork_resolved_masses_baryogenesis_proton_safe": False,
            "live_w261r2_1loop_threshold_matched_admissible": False,
        },
    }
    assert set(candidates) == CANDIDATE_FAMILIES
    for row in candidates.values():
        assert set(row) == ARCH_REQUIREMENTS

    global_checks = {
        "pati_salam_2loop_audit_resolved": bool(len(ps_c1["spectra"]) == 7),
        "both_neutrino_fork_options_analyzed": bool(c2_res["both_options_resolved"]),
        "lean_certificate_and_reproducibility_verified": lean_ok,
    }
    assert set(global_checks) == GLOBAL_REQUIREMENTS

    controls_resolved = bool(
        len(c1_res["sm_baseline"]) == 5
        and len(c1_res["C1a_vl_scan"]) == 11
        and len(c1_res["C1a_split_QD_scan"]) == 6
        and len(ps_c1["spectra"]) == 7
        and c3_res["negative_controls"]["all_negative_controls_rejected"]
        and lean_ok
    )

    frozen_verdict = verdict(candidates, global_checks, False, controls_resolved)

    gigalean_crosschecks = {
        "read_only_only": True,
        "physlib_anomaly_cancellation": {
            "repo": "leanprover-community/physlib",
            "path": "Physlib/Particles/StandardModel/AnomalyCancellation/Basic.lean",
            "head_sha": "a710980296f52359659be8abd30a2b1b3b254713",
            "decl_count": 27,
            "sorry_count": 0,
            "axiom_count": 0,
        },
        "physlib_representations": {
            "repo": "leanprover-community/physlib",
            "path": "Physlib/Particles/StandardModel/Representations.lean",
            "head_sha": "a710980296f52359659be8abd30a2b1b3b254713",
            "decl_count": 4,
            "sorry_count": 0,
            "axiom_count": 0,
        },
        "w42_inv1_instanton_safe": {
            "repo": "ricfulop/fuzzy-null-cone-gravity",
            "path": "exploratory/wave42_inv1_instanton_safe_chiral_smg/lean/InstantonSafe.lean",
            "head_sha": "a3877c2a74acfb918fc71d9095581578be6c5df8",
            "decl_count": 30,
            "sorry_count": 0,
            "axiom_count": 0,
        },
    }

    result = {
        "track": "W47-DESERT-COMPLETE",
        "verdict": frozen_verdict,
        "candidates": candidates,
        "global_checks": global_checks,
        "exact_nogo_proven": False,
        "controls_resolved": controls_resolved,
        "coupled_C1_to_C2_running_couplings_at_MPhi1": {"g2_MPhi1": g2_m1, "gY_MPhi1": gY_m1},
        "C1": c1_res,
        "C2": c2_res,
        "C3": c3_res,
        "lean_summary": {
            "version": lean_status["version"],
            "theorems": lean_status["theorems"],
            "sorry": lean_status["sorry"],
            "warnings": lean_status["warnings"],
            "mutations_killed": lean_status["mutations_killed"],
            "mutations_total": lean_status["mutations_total"],
        },
        "gigalean_readonly_crosschecks": gigalean_crosschecks,
    }
    return result, {"c1": c1_traj, "c2": c2_traj}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify committed results and figures byte-for-byte")
    parser.add_argument("--numerics-only", action="store_true", help="Skip figure generation/checks")
    args = parser.parse_args()

    result, traj = calculate()
    encoded = (json.dumps(normalized(result), sort_keys=True, indent=2, allow_nan=False) + "\n").encode("utf-8")

    def _compare_or_write(path: Path, data: bytes) -> None:
        if args.check:
            if not path.is_file() or path.read_bytes() != data:
                raise SystemExit(f"Reproduction byte mismatch: {path.relative_to(HERE)}")
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)

    _compare_or_write(HERE / "results.json", encoded)
    if not args.numerics_only:
        from make_figures import render_all
        for rel, content in render_all(result, traj).items():
            _compare_or_write(HERE / rel, content)
    print(result["verdict"])


if __name__ == "__main__":
    main()
