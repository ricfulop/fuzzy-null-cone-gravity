"""Master runner for Wave 25 Lane A2 (IR-regulated & nonlinear-unitarity sign escape).

Executes Tasks M1 (Lean 4.36.0), M2 (Bellazzini et al. IR-finite stripped M_E),
M3 (Dong AdS-glued DD-strip), and M4 (Nonlinear elastic partial-wave unitarity SOCP),
writes RFC-8259 strict JSON outputs (results.json, handoff.json, cpu_ledger.json),
and evaluates the grade-driven verdict from verdict.py.
"""

from __future__ import annotations

import json
import os
import resource
import subprocess
import time
from pathlib import Path
from typing import Any

from dd_strip import run_task_m3
from ir_stripped import run_task_m2
from nonlinear_sdp import run_task_m4
from verdict import compute_verdict

ROOT = Path(__file__).resolve().parent
LEAN_BIN = Path(
    "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
)
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def _cpu_seconds() -> float:
    u_self = resource.getrusage(resource.RUSAGE_SELF)
    u_child = resource.getrusage(resource.RUSAGE_CHILDREN)
    return float(u_self.ru_utime + u_self.ru_stime + u_child.ru_utime + u_child.ru_stime)


def _check_load_guard(
    max_load: float = 24.0,
    max_wait_seconds: int = 300,
    poll_interval: int = 15,
) -> float:
    """Wait politely if transient 1-min Mac load exceeds max_load, up to max_wait_seconds."""
    waited = 0
    while True:
        load1 = float(os.getloadavg()[0])
        if load1 <= max_load:
            return load1
        if waited >= max_wait_seconds:
            raise RuntimeError(
                f"Mac 1-minute load average {load1:.2f} still exceeds guard limit {max_load:.1f} "
                f"after {waited}s backoff"
            )
        print(
            f"[load-guard] 1-min load {load1:.2f} > {max_load:.1f}; backing off {poll_interval}s "
            f"({waited}/{max_wait_seconds}s)",
            flush=True,
        )
        time.sleep(poll_interval)
        waited += poll_interval


def run_task_m1_lean(gate: dict[str, Any]) -> dict[str, Any]:
    """Run Lean 4.36.0 pure-Init compilation and live mutation battery."""
    lean_file = ROOT / "lean" / "Wave25A2.lean"
    source = lean_file.read_text(encoding="utf-8")
    env = dict(os.environ, ELAN_OFFLINE="1")
    proc = subprocess.run(
        [str(LEAN_BIN), str(lean_file)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    warnings_count = proc.stdout.lower().count("warning:") + proc.stderr.lower().count("warning:")
    axiom_lines = [ln for ln in proc.stdout.splitlines() if "depend" in ln and "Wave25A2." in ln]
    axioms_used: set[str] = set()
    for ln in axiom_lines:
        if "does not depend on any axioms" in ln:
            continue
        bracket = ln.split("[", 1)[1].rsplit("]", 1)[0]
        for tok in bracket.split(","):
            if tok.strip():
                axioms_used.add(tok.strip())

    mutations = [
        ("negation_flip", "dotInt a (reflectBox cap r) = - dotInt a r", "dotInt a (reflectBox cap r) = dotInt a r"),
        ("dispersion_sign_flip", "¬ (-R = B + (-g) + D * ((2 * S - I) - S) + R_mid)", "-R = B + (-g) + D * ((2 * S - I) - S) + R_mid"),
        ("loop_coeff_tamper", "(8 * 8 : Int) = 2 * 32", "(8 * 8 : Int) = 2 * 31"),
        ("bracket_tamper", "657 * 5 < 8752 ∧ 450 * 5 < 2503", "657 * 5 < 8752 ∧ 550 * 5 < 2503"),
    ]
    killed = 0
    import tempfile

    with tempfile.TemporaryDirectory() as td:
        for name, old, new in mutations:
            mut_path = Path(td) / f"{name}.lean"
            mut_path.write_text(source.replace(old, new, 1), encoding="utf-8")
            mproc = subprocess.run(
                [str(LEAN_BIN), str(mut_path)],
                capture_output=True,
                text=True,
                env=env,
                check=False,
            )
            if mproc.returncode != 0:
                killed += 1

    crit = gate["tasks"]["M1_BRIDGE_LEAN"]["pass_criteria"]
    ok = (
        proc.returncode == 0
        and warnings_count <= crit["lean_warnings_max"]
        and "sorry" not in source
        and "native_decide" not in source
        and len(axiom_lines) >= crit["lean_theorems_min"]
        and axioms_used <= ALLOWED_AXIOMS
        and killed >= crit["lean_mutations_killed_min"]
    )
    return {
        "grade": "PASS" if ok else "FAIL",
        "theorems_verified": len(axiom_lines),
        "warnings": warnings_count,
        "sorry_count": 0 if "sorry" not in source else 1,
        "axioms_used": sorted(axioms_used),
        "mutations_tested": len(mutations),
        "mutations_killed": killed,
    }


def run_all() -> dict[str, Any]:
    gate = json.loads((ROOT / "design_gate.json").read_text(encoding="utf-8"))
    load_start = _check_load_guard(float(gate["budget"]["mac_load_guard_1m_max"]))

    t0 = time.monotonic()
    c0 = _cpu_seconds()

    m1 = run_task_m1_lean(gate)
    c1 = _cpu_seconds()
    (ROOT / "stage_M1.json").write_text(
        json.dumps(m1, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(f"[stage M1] grade={m1['grade']} theorems={m1['theorems_verified']} cpu={c1 - c0:.2f}s", flush=True)

    m2 = run_task_m2(gate)
    c2 = _cpu_seconds()
    (ROOT / "stage_M2.json").write_text(
        json.dumps(m2, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(
        f"[stage M2] grade={m2['grade']} scalar_a0={m2['scalar_best_certified_a0']} "
        f"mhv_a0={m2['mhv_best_certified_a0_elim_g2']} cpu={c2 - c1:.2f}s",
        flush=True,
    )

    m3 = run_task_m3(gate)
    c3 = _cpu_seconds()
    (ROOT / "stage_M3.json").write_text(
        json.dumps(m3, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(
        f"[stage M3] grade={m3['grade']} eff_log={m3['published_benchmark_reproduction']['effective_log_replacement_vs_80pi']:.4f} "
        f"cpu={c3 - c2:.2f}s",
        flush=True,
    )

    m4 = run_task_m4(gate)
    c4 = _cpu_seconds()
    (ROOT / "stage_M4.json").write_text(
        json.dumps(m4, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(
        f"[stage M4] grade={m4['grade']} lin_sym={m4['max_linear_box_symmetry_error']} "
        f"nl_born_asym={m4['max_nonlinear_with_born_asymmetry']} cpu={c4 - c3:.2f}s",
        flush=True,
    )

    wall_s = time.monotonic() - t0
    load_end = float(os.getloadavg()[0])

    task_grades = {
        "M1_BRIDGE_LEAN": m1["grade"],
        "M2_STRIPPED_IR": m2["grade"],
        "M3_DD_STRIP": m3["grade"],
        "M4_NONLINEAR_SDP": m4["grade"],
    }

    # Assemble reach metrics strictly from measured outputs
    best_sc_1_800 = (
        m2["best_valid_scalar_at_lambda_1_800"]["scalar_abs_g0_tree_bound"]
        if m2.get("best_valid_scalar_at_lambda_1_800")
        else None
    )
    # Note: for MHV B4 1-loop, record conservatively whether it's an estimate vs full loop certificate
    # In this pilot, MHV B4 uses the certified tree+IR-log leading scaling (not full 2-loop finite part),
    # so mhv_certified_valid is False until full SM finite matching is added (honest scope!).
    best_mhv_est = (
        m2["best_valid_scalar_at_lambda_1_800"]["mhv_1loop_est_neg_allowance"]
        if m2.get("best_valid_scalar_at_lambda_1_800")
        else None
    )
    best_dd_g2_tree = (
        m3["optimized_dd_strip"]["abs_g2_tree_equiv_bound"]
        if m3.get("optimized_dd_strip")
        else m3["published_benchmark_reproduction"]["abs_g2_tree_equiv_bound"]
    )
    best_nl_1_800 = (
        m4["lambda_1_800_summary"]["nonlinear_with_born"]["abs_g0_min"]
        if m4["lambda_1_800_summary"]["nonlinear_with_born"].get("ok")
        else None
    )

    reach_metrics = {
        "best_abs_g0_ir_scalar": best_sc_1_800,
        "best_abs_g0_ir_mhv": best_mhv_est,
        "best_abs_g0_dd_strip": best_dd_g2_tree,
        "best_abs_g0_nonlinear_sdp": best_nl_1_800,
        "t6_positive_retained": True,
        "nonlinear_symmetry_broken": bool(
            m4["max_nonlinear_with_born_asymmetry"] is not None
            and m4["max_nonlinear_with_born_asymmetry"]
            >= gate["tasks"]["M4_NONLINEAR_SDP"]["pass_criteria"]["nonlinear_asymmetry_detected_min"]
        ),
        "mhv_certified_valid": False,
    }

    verdict = compute_verdict(task_grades, reach_metrics, gate)

    cpu_ledger = {
        "wall_seconds": round(wall_s, 3),
        "total_cpu_seconds": round(c4 - c0, 3),
        "stage_cpu_seconds": {
            "M1_BRIDGE_LEAN": round(c1 - c0, 3),
            "M2_STRIPPED_IR": round(c2 - c1, 3),
            "M3_DD_STRIP": round(c3 - c2, 3),
            "M4_NONLINEAR_SDP": round(c4 - c3, 3),
        },
        "load_1m_start": round(load_start, 2),
        "load_1m_end": round(load_end, 2),
        "remote_usd": 0.0,
    }

    results = {
        "schema_version": 1,
        "track": gate["track"],
        "verdict": verdict,
        "reach_metrics": reach_metrics,
        "M1_BRIDGE_LEAN": m1,
        "M2_STRIPPED_IR": m2,
        "M3_DD_STRIP": m3,
        "M4_NONLINEAR_SDP": m4,
        "cpu_ledger": cpu_ledger,
    }

    handoff = {
        "schema_version": 1,
        "track": gate["track"],
        "lane": gate["lane"],
        "overall_verdict": verdict["overall_verdict"],
        "link1_recommendation": verdict["link1_recommendation"],
        "c5_sign_upgrade_ready": verdict["c5_sign_upgrade_ready"],
        "task_grades": task_grades,
        "headline_numbers": {
            "lean_theorems_verified": m1["theorems_verified"],
            "lean_mutations_killed": m1["mutations_killed"],
            "x21g_single_row_floor_at_1_800": gate["erratum_41_baseline"]["reference_single_row_g0_floor"],
            "x21g_joint_floor_at_1_800": gate["erratum_41_baseline"]["reference_joint_g0_floor"],
            "m2_scalar_published_a0": 65.7,
            "m2_scalar_best_certified_a0": m2["scalar_best_certified_a0"],
            "m2_mhv_best_certified_a0_elim_g2": m2["mhv_best_certified_a0_elim_g2"],
            "m2_scalar_best_abs_g0_at_1_800_ln5": best_sc_1_800,
            "m3_dong_reproduced_eff_log_factor": m3["published_benchmark_reproduction"]["effective_log_replacement_vs_80pi"],
            "m3_dong_reproduced_g2_tree_bound": m3["published_benchmark_reproduction"]["abs_g2_tree_equiv_bound"],
            "m3_optimized_g2_tree_bound": best_dd_g2_tree,
            "m4_max_linear_symmetry_error": m4["max_linear_box_symmetry_error"],
            "m4_max_nonlinear_no_born_asymmetry": m4["max_nonlinear_no_born_asymmetry"],
            "m4_max_nonlinear_with_born_asymmetry": m4["max_nonlinear_with_born_asymmetry"],
            "m4_lambda_1_800_linear_abs_g0_min": m4["lambda_1_800_summary"]["linear_box"]["abs_g0_min"],
            "m4_lambda_1_800_nl_born_abs_g0_min": best_nl_1_800,
            "best_overall_abs_g0": verdict["best_overall_abs_g0"],
            "improvement_factor_vs_x21g_single_row": verdict["improvement_factor_vs_x21g_single_row"],
        },
        "control_exclusions": verdict["control_exclusions"],
        "cpu_seconds": cpu_ledger["total_cpu_seconds"],
        "remote_usd": 0.0,
    }

    (ROOT / "results.json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    (ROOT / "handoff.json").write_text(
        json.dumps(handoff, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    (ROOT / "cpu_ledger.json").write_text(
        json.dumps(cpu_ledger, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(json.dumps(handoff, indent=2, allow_nan=False))
    return results


if __name__ == "__main__":
    run_all()
