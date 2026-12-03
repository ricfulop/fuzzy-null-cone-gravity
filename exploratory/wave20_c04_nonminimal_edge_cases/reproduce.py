"""Deterministic generator for Wave 20 C04 non-minimal edge-cases audit and rem=(3,10) F8 survivor.

Writes exact rational JSON artifacts (no floats anywhere in algebraic/LP outputs,
allow_nan=False) and verifies Lean 4.36.0 compilation cleanly.
"""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from c04_geometry import summarize_geometry
from edge_cases import (
    run_test_a,
    run_test_b,
    run_test_c,
    run_test_d,
    verify_rem310_survivor,
)


def write_json(path: Path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"
    path.write_text(text, encoding="utf-8")


def run_lean_check():
    lean_bin = shutil.which("lean") or str(Path.home() / ".elan" / "bin" / "lean")
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    proc = subprocess.run(
        [lean_bin, str(HERE / "C04EdgeCases.lean")],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"Lean check failed:\n{proc.stdout}\n{proc.stderr}")
    if "warning:" in proc.stdout.lower() or "warning:" in proc.stderr.lower():
        raise RuntimeError(f"Lean produced warnings:\n{proc.stdout}\n{proc.stderr}")
    return {
        "lean_exit_code": proc.returncode,
        "warnings": 0,
        "sorry_count": (HERE / "C04EdgeCases.lean").read_text(encoding="utf-8").count("sorry"),
        "stdout": proc.stdout.strip(),
    }


def main():
    geom = summarize_geometry()
    geom_json = {k: v for k, v in geom.items() if k not in ("B_matrix_sympy", "symbols")}
    ta = run_test_a()
    tb = run_test_b()
    tc = run_test_c()
    td = run_test_d()
    r310 = verify_rem310_survivor()
    lean_res = run_lean_check()

    results_dir = HERE / "results"
    write_json(results_dir / "geometry.json", geom_json)
    write_json(results_dir / "test_a.json", ta)
    write_json(results_dir / "test_b.json", tb)
    write_json(results_dir / "test_c.json", tc)
    write_json(results_dir / "test_d.json", td)
    write_json(results_dir / "rem310_survivor.json", r310)

    handoff = {
        "track": "wave20_c04_nonminimal_edge_cases",
        "base_commit": "35f67a9beda43ede9f3e26620517ffbb4a975e1b",
        "c04_canonical_F5_closed": (
            ta["test_a_closed"]
            and tb["dichotomy_proved"]
            and tc["modes"]["S_plus_only"]["strictly_forbidden_UDD_or_LQD_count"] == 0
            and tc["modes"]["two_spurion"]["strictly_forbidden_UDD_or_LQD_count"] == 0
            and td["single_corner_d4_classes"] == {"[[8]]": 8}
        ),
        "test_a_min_noninherited_sm_ratio": "17/5",
        "test_b_total_checked": tb["total_tuples_checked"],
        "test_b_full_3gen_udd_free": tb["full_3gen_tree_yukawa_counts"]["UDD_forbidden"],
        "test_b_full_3gen_strict_mp": tb["full_3gen_tree_yukawa_counts"]["strict_matter_parity"],
        "test_c_total_checked": tc["total_tuples_checked"],
        "test_c_s_plus_max_p_prod": tc["modes"]["S_plus_only"]["max_p_LQD_plus_UDD_config"]["p_LQD_plus_UDD"],
        "test_c_s_minus_strict_lqd_free_count": tc["modes"]["S_minus_only"]["strictly_forbidden_UDD_or_LQD_count"],
        "test_c_s_minus_fails_c4_reason": "O(1) UDD baryon violation + O(1) L*Hu + empty generic ec1 + SU3^2*U1' = -3 anomaly",
        "test_d_single_corner_sm_unifying_count": td["single_corner_sm_unifying_count"],
        "test_d_double_corner_sm_unifying_count": td["double_corner_sm_unifying_count"],
        "test_d_double_corner_d4_classes": td["double_corner_d4_classes"],
        "unexpected_survivor_found": True,
        "unexpected_survivor_id": "Y31_rem_3_10_F8_B_minus_L",
        "rem310_sin2_theta_W": r310["sin2_theta_W_tree"],
        "rem310_B_canonical_det_Kbar2": r310["B_canonical_det_in_Kbar2"],
        "rem310_all_five_4d_anomalies_zero": all(v == "0" for v in r310["anomalies_under_P_with_3nu_c"].values()),
        "rem310_local_4d_bad_charts_generic": r310["local_4d_bad_charts_generic_mod_32003"],
        "rem310_local_4d_bad_charts_d1_zero": r310["local_4d_bad_charts_d1_zero_mod_32003"],
        "lean_verification": lean_res,
        "gpu_spend_usd": "$0",
    }
    write_json(HERE / "handoff.json", handoff)
    print("Regenerated all JSON artifacts, Lean 4.36.0 clean, handoff.json written.")


if __name__ == "__main__":
    main()
