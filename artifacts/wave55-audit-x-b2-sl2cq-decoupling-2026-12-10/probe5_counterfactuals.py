"""Probe 5b: Counterfactual replay F0, F1, F2, F3, F123 on PR #112 unchanged verdict.py."""

from copy import deepcopy
import json
from pathlib import Path
import subprocess
import sys
import tempfile

from harvest import write_clean_json

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
TARGET_DIR = REPO / "exploratory/wave54_b2_sl2cq_decoupling_dynamical"


def invoke_target_verdict(evidence):
    with tempfile.TemporaryDirectory(prefix="w55-cf-") as tmp:
        ev_path = Path(tmp) / "evidence.json"
        ev_path.write_text(json.dumps(evidence, sort_keys=True, allow_nan=False))
        proc = subprocess.run(
            [sys.executable, "-B", str(TARGET_DIR / "verdict.py"), str(ev_path)],
            capture_output=True,
            text=True,
            env={"PATH": "/usr/bin:/bin", "PYTHONDONTWRITEBYTECODE": "1"},
        )
        if proc.returncode != 0:
            return "ERROR", proc.stderr.strip()
        return proc.stdout.strip(), ""


def run_counterfactuals():
    target_ev = json.loads((TARGET_DIR / "results/summary.json").read_text())["evidence"]
    p2 = json.loads((HERE / "results/probe2_analysis.json").read_text())
    p3 = json.loads((HERE / "results/probe3_jacobi_and_pins.json").read_text())
    p4 = json.loads((HERE / "results/probe4_inv1_deformation.json").read_text())

    # Pillar F1: Probe 2 independent algebra + exchange metrics
    f1_metrics = dict(p2["independent_f1_metrics"])

    # Pillar F2: Probe 3 independent continuous Hahn Jacobi seed terminal resolvent error (N=24 sharp)
    n24_sharp_spec = [
        r["resolvent_error"]
        for r in p3["jacobi_seed_measure"]["rows"]
        if r["depth"] == 24 and r["profile"] == "sharp"
    ]
    f2_resolvent = float(max(n24_sharp_spec))

    # Pillar F3: Probe 4 independent 480-dim INV-1 + SM48 matter slope and exact trace checks
    f3_slope = float(p4["fixed_site_matter_scaling"]["slopes"]["gg"])
    inv = p4["inv1_slab"]
    sm = p4["sm48_anomaly_traces"]
    nc = p4["negative_control_no_ec"]
    f3_trace_ok = bool(
        inv["gauss_violations"] == 0
        and inv["hermiticity_integer_max"] == 0
        and sm["gravity_y"] == 0.0
        and sm["y_cubed"] == 0.0
        and sm["witten_parity"] == 0
        and sm["operator_lift_max_residual"] < 1e-11
        and nc["gravity_y"] == -6.0
        and nc["y_cubed"] == -216.0
    )

    cases_spec = {
        "F0": (),
        "F1": ("1",),
        "F2": ("2",),
        "F3": ("3",),
        "F123": ("1", "2", "3"),
    }

    cases = {}
    verdict_map = {}
    for label, pillars in cases_spec.items():
        ev = deepcopy(target_ev)
        if "1" in pillars:
            ev["metrics"].update(f1_metrics)
        if "2" in pillars:
            ev["metrics"]["terminal_resolvent_error"] = f2_resolvent
        if "3" in pillars:
            ev["metrics"]["matter_slope"] = f3_slope
            ev["flags"]["exact_matter_trace_checks"] = f3_trace_ok
        verdict, err = invoke_target_verdict(ev)
        cases[label] = {
            "substituted_pillars": list(pillars),
            "evidence": ev,
            "target_verdict": verdict,
            "stderr": err,
        }
        verdict_map[label] = verdict

    return {
        "independent_substitutions": {
            "F1": f1_metrics,
            "F2": {"terminal_resolvent_error": f2_resolvent},
            "F3": {"matter_slope": f3_slope, "exact_matter_trace_checks": f3_trace_ok},
        },
        "verdict_map": verdict_map,
        "all_match_target_verdict": all(v == "BOUNDARY2_PARTIALLY_SCOPED" for v in verdict_map.values()),
        "cases": cases,
    }


if __name__ == "__main__":
    res = run_counterfactuals()
    write_clean_json(HERE / "results/probe5_counterfactuals.json", res)
    print("Probe 5 counterfactuals:", res["verdict_map"], "all_match=", res["all_match_target_verdict"])
