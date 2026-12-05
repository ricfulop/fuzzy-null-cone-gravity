"""Deterministic misalignment and CDI ceiling calculation for the frozen gate."""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
import json
import math
import re
import resource
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Iterable

from gate_contract import FROZEN_GATE_SHA256, load_frozen_gate, parse_strict_json
from verdict import classify_point


ROOT = Path(__file__).resolve().parent
FROZEN_GATE_COMMIT = "0b6a2d40af1bdb855ca8af5fd06ee0cdf93f11f2"
BASELINE_COMMIT = "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca"
ESTIMATED_PEAK_RSS_BYTES = 64 * 1024 * 1024
LOCAL_CPU_IDLE_MIN_PCT = 15.0
LOCAL_MEMORY_FREE_MIN_PCT = 25.0
PI = math.pi


def omega_dm(gate: dict[str, Any]) -> float:
    fixed = gate["fixed_inputs"]
    return fixed["omega_c_h2"] / (fixed["h"] ** 2)


@dataclass(frozen=True)
class AngleSolution:
    theta: float
    delta: float
    residual: float
    fd_error: float


def anharmonic_log(theta: float, *, delta: float | None = None) -> float:
    if not 0.0 < theta < PI:
        raise ValueError("theta must lie strictly between zero and pi")
    delta = PI - theta if delta is None else delta
    if not 0.0 < delta < PI:
        raise ValueError("delta must lie strictly between zero and pi")
    x = (theta / PI) ** 2
    if x <= 0.5:
        log_complement = math.log1p(-x)
    else:
        complement = (delta / PI) * ((PI + theta) / PI)
        if not 0.0 < complement < 1.0:
            raise ValueError("theta is outside the numerically resolved fit domain")
        log_complement = math.log(complement)
    return 1.0 - log_complement


def abundance_factor(
    theta: float, gate: dict[str, Any], *, delta: float | None = None
) -> float:
    exponent = gate["fixed_inputs"]["anharmonic_exponent"]
    return theta * theta * (anharmonic_log(theta, delta=delta) ** exponent)


def omega_axion(
    theta: float,
    f_a_gev: float,
    gate: dict[str, Any],
    *,
    delta: float | None = None,
) -> float:
    fixed = gate["fixed_inputs"]
    scale = f_a_gev / fixed["axion_abundance_fa_reference_GeV"]
    return (
        fixed["axion_abundance_prefactor"]
        * abundance_factor(theta, gate, delta=delta)
        * (scale ** fixed["anharmonic_exponent"])
    )


def abundance_response(
    theta: float, gate: dict[str, Any], *, delta: float | None = None
) -> float:
    delta = PI - theta if delta is None else delta
    log_term = anharmonic_log(theta, delta=delta)
    exponent = gate["fixed_inputs"]["anharmonic_exponent"]
    return 2.0 / theta + (2.0 * exponent) * theta / (delta * (PI + theta) * log_term)


def finite_difference_response(
    theta: float,
    f_a_gev: float,
    gate: dict[str, Any],
    *,
    delta: float | None = None,
) -> float:
    delta = PI - theta if delta is None else delta
    distance = min(theta, delta)
    step = min(1e-5, theta * 1e-4, distance * 1e-3)
    if step <= 0 or step >= distance:
        raise ValueError("finite-difference step is outside the open angle domain")
    upper = math.log(
        omega_axion(theta + step, f_a_gev, gate, delta=delta - step)
    )
    lower = math.log(
        omega_axion(theta - step, f_a_gev, gate, delta=delta + step)
    )
    return (upper - lower) / (2.0 * step)


def solve_angle(f_a_gev: float, gate: dict[str, Any]) -> AngleSolution:
    if not math.isfinite(f_a_gev) or f_a_gev <= 0:
        raise ValueError("f_a must be finite and positive")
    target = omega_dm(gate)
    theta_lo = 1e-12
    delta_lo = 1e-12
    theta_hi = PI - delta_lo
    if omega_axion(theta_lo, f_a_gev, gate, delta=PI - theta_lo) > target:
        raise ValueError("the frozen root bracket starts above the target abundance")
    if omega_axion(theta_hi, f_a_gev, gate, delta=delta_lo) < target:
        raise ValueError("the frozen root bracket does not reach the target abundance")

    theta_midpoint = PI / 2.0
    omega_midpoint = omega_axion(
        theta_midpoint, f_a_gev, gate, delta=theta_midpoint
    )
    if omega_midpoint > target:
        theta_hi = theta_midpoint
        for _ in range(200):
            mid = theta_lo + 0.5 * (theta_hi - theta_lo)
            if mid <= theta_lo or mid >= theta_hi:
                break
            delta_mid = PI - mid
            if omega_axion(mid, f_a_gev, gate, delta=delta_mid) < target:
                theta_lo = mid
            else:
                theta_hi = mid
        theta_candidates = (
            theta_lo,
            theta_hi,
            theta_lo + 0.5 * (theta_hi - theta_lo),
        )
        theta = min(
            theta_candidates,
            key=lambda value: abs(
                omega_axion(value, f_a_gev, gate, delta=PI - value) - target
            ),
        )
        delta = PI - theta
    elif omega_midpoint < target:
        delta_hi = theta_midpoint
        for _ in range(200):
            mid = delta_lo + 0.5 * (delta_hi - delta_lo)
            if mid <= delta_lo or mid >= delta_hi:
                break
            if omega_axion(PI - mid, f_a_gev, gate, delta=mid) < target:
                delta_hi = mid
            else:
                delta_lo = mid
        delta_candidates = (
            delta_lo,
            delta_hi,
            delta_lo + 0.5 * (delta_hi - delta_lo),
        )
        delta = min(
            delta_candidates,
            key=lambda value: abs(
                omega_axion(PI - value, f_a_gev, gate, delta=value) - target
            ),
        )
        theta = PI - delta
    else:
        theta = theta_midpoint
        delta = theta_midpoint

    residual = abs(omega_axion(theta, f_a_gev, gate, delta=delta) - target) / target
    response = abundance_response(theta, gate, delta=delta)
    fd_response = finite_difference_response(theta, f_a_gev, gate, delta=delta)
    fd_error = abs(response - fd_response) / max(abs(response), abs(fd_response))
    if residual > 1e-10 or fd_error > 1e-6:
        raise ArithmeticError(f"abundance/response control failed at f_a={f_a_gev:.12g} GeV")
    return AngleSolution(theta, delta, residual, fd_error)


def solve_theta(f_a_gev: float, gate: dict[str, Any]) -> tuple[float, float, float]:
    solution = solve_angle(f_a_gev, gate)
    return solution.theta, solution.residual, solution.fd_error


def log_grid(lo: float, hi: float, count: int) -> list[float]:
    if count < 2 or not (0 < lo < hi):
        raise ValueError("log grid needs count >= 2 and 0 < lo < hi")
    lower = math.log10(lo)
    upper = math.log10(hi)
    return [10.0 ** (lower + (upper - lower) * index / (count - 1)) for index in range(count)]


def _tensor_ratio(h_gev: float, gate: dict[str, Any]) -> float:
    fixed = gate["fixed_inputs"]
    return 2.0 * h_gev * h_gev / (
        PI * PI * fixed["reduced_planck_mass_GeV"] ** 2 * fixed["A_s"]
    )


def check_fixed_configuration(gate: dict[str, Any]) -> dict[str, float]:
    reference = parse_strict_json((ROOT / "portability_reference.json").read_bytes())
    f_a = reference["configuration"]["f_a_GeV"]
    ratio = reference["configuration"]["fI_over_fa"]
    solution = solve_angle(f_a, gate)
    theta = solution.theta
    response = abundance_response(theta, gate, delta=solution.delta)
    f_i = ratio * f_a
    sqrt_ai = math.sqrt(
        gate["fixed_inputs"]["A_s"]
        * gate["fixed_inputs"]["beta_iso_max"]
        / (1.0 - gate["fixed_inputs"]["beta_iso_max"])
    )
    h_iso = 2.0 * PI * f_i * sqrt_ai / abs(response)
    r_iso = _tensor_ratio(h_iso, gate)
    actual = {
        "omega_dm": omega_dm(gate),
        "theta_i": theta,
        "D": response,
        "H_iso_GeV": h_iso,
        "H_PQ_ceiling_GeV": 2.0 * PI * f_i,
        "r_iso_ceiling": r_iso,
        "abundance_relative_residual": solution.residual,
        "response_fd_relative_error": solution.fd_error,
    }
    tolerances = reference["tolerances"]
    for name, expected in reference["expected"].items():
        value = actual[name]
        tolerance = tolerances[name]
        error = abs(value - expected)
        allowed = tolerance["absolute"] + tolerance["relative"] * abs(expected)
        if error > allowed:
            raise ArithmeticError(f"fixed-configuration portability check failed for {name}")
    return actual


def _parse_local_headroom(top_output: str, memory_pressure_output: str) -> dict[str, float]:
    cpu_match = re.search(
        r"CPU usage:.*?,\s*[0-9]+(?:\.[0-9]+)?%\s*sys,\s*"
        r"([0-9]+(?:\.[0-9]+)?)%\s*idle",
        top_output,
    )
    memory_match = re.search(
        r"System-wide memory free percentage:\s*([0-9]+(?:\.[0-9]+)?)%",
        memory_pressure_output,
    )
    if cpu_match is None or memory_match is None:
        raise RuntimeError("Local headroom guard: telemetry output is missing CPU idle or free memory")
    cpu_idle_pct = float(cpu_match.group(1))
    memory_free_pct = float(memory_match.group(1))
    if not all(math.isfinite(value) and 0.0 <= value <= 100.0 for value in (cpu_idle_pct, memory_free_pct)):
        raise RuntimeError("Local headroom guard: telemetry percentages must be finite and in [0, 100]")
    return {"cpu_idle_pct": cpu_idle_pct, "memory_free_pct": memory_free_pct}


def _read_local_headroom() -> dict[str, float]:
    try:
        top_result = subprocess.run(
            ["top", "-l", "1", "-n", "0"], check=True, capture_output=True, text=True
        )
        memory_result = subprocess.run(
            ["memory_pressure"], check=True, capture_output=True, text=True
        )
    except (OSError, subprocess.CalledProcessError) as error:
        raise RuntimeError("Local headroom guard: telemetry command failed") from error
    return _parse_local_headroom(top_result.stdout, memory_result.stdout)


def check_environment_guards() -> dict[str, Any]:
    if sys.platform.startswith("linux"):
        load_1m = float(Path("/proc/loadavg").read_text(encoding="ascii").split()[0])
        if load_1m > 16.0:
            raise RuntimeError(f"Spark load guard: 1-minute load {load_1m:.3f} exceeds 16")
        mem_available_kib = None
        for line in Path("/proc/meminfo").read_text(encoding="ascii").splitlines():
            if line.startswith("MemAvailable:"):
                mem_available_kib = int(line.split()[1])
                break
        if mem_available_kib is None:
            raise RuntimeError("Spark memory guard: MemAvailable is absent")
        available_bytes = mem_available_kib * 1024
        minimum_bytes = 2 * ESTIMATED_PEAK_RSS_BYTES
        if available_bytes < minimum_bytes:
            raise RuntimeError(
                "Spark memory guard: MemAvailable="
                f"{available_bytes} bytes is below twice estimated peak RSS="
                f"{ESTIMATED_PEAK_RSS_BYTES} bytes"
            )
        return {
            "backend": "ssh",
            "threads": 1,
            "load_1m_before": load_1m,
            "mem_available_before_bytes": available_bytes,
            "estimated_peak_rss_bytes": ESTIMATED_PEAK_RSS_BYTES,
            "memory_guard_minimum_bytes": minimum_bytes,
        }
    headroom = _read_local_headroom()
    cpu_idle_pct = headroom["cpu_idle_pct"]
    memory_free_pct = headroom["memory_free_pct"]
    if cpu_idle_pct < LOCAL_CPU_IDLE_MIN_PCT:
        raise RuntimeError(
            f"Local CPU guard: idle {cpu_idle_pct:.3f}% is below {LOCAL_CPU_IDLE_MIN_PCT:g}%"
        )
    if memory_free_pct < LOCAL_MEMORY_FREE_MIN_PCT:
        raise RuntimeError(
            f"Local memory guard: free {memory_free_pct:.3f}% is below {LOCAL_MEMORY_FREE_MIN_PCT:g}%"
        )
    return {
        "backend": "local",
        "threads": 1,
        "cpu_idle_pct_before": cpu_idle_pct,
        "cpu_idle_min_pct": LOCAL_CPU_IDLE_MIN_PCT,
        "memory_free_pct_before": memory_free_pct,
        "memory_free_min_pct": LOCAL_MEMORY_FREE_MIN_PCT,
        "estimated_peak_rss_bytes": ESTIMATED_PEAK_RSS_BYTES,
    }


def _point(
    f_a: float,
    ratio: float,
    theta: float,
    response: float,
    h_gev: float,
) -> dict[str, Any]:
    return {
        "f_a_GeV": f_a,
        "f_I_GeV": ratio * f_a,
        "H_I_GeV": h_gev,
        "D": response,
        "n_II": 1,
        "uncorrelated": True,
        "full_dm": True,
        "pq_broken": True,
        "standard_history": True,
    }


def build_rows(
    gate: dict[str, Any],
    fa_values: Iterable[float] | None = None,
    ratios: Iterable[float] | None = None,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    scan = gate["scan"]
    domain = scan["fa_GeV"]
    if fa_values is None:
        fa_values = log_grid(domain["min"], domain["max"], domain["count"])
    fa_values = list(fa_values)
    ratios = list(scan["fI_over_fa"] if ratios is None else ratios)
    solved: dict[float, AngleSolution] = {}
    for index, f_a in enumerate(fa_values, 1):
        solved[f_a] = solve_angle(f_a, gate)
        print(f"STAGE phase=solve_abundance step={index} of={len(fa_values)}", flush=True)

    sqrt_ai = math.sqrt(
        gate["fixed_inputs"]["A_s"]
        * gate["fixed_inputs"]["beta_iso_max"]
        / (1.0 - gate["fixed_inputs"]["beta_iso_max"])
    )
    rows: list[dict[str, Any]] = []
    total = len(fa_values) * len(ratios)
    step = 0
    for f_a in fa_values:
        solution = solved[f_a]
        theta = solution.theta
        residual = solution.residual
        fd_error = solution.fd_error
        response = abundance_response(theta, gate, delta=solution.delta)
        for ratio in ratios:
            step += 1
            f_i = ratio * f_a
            h_iso = 2.0 * PI * f_i * sqrt_ai / abs(response)
            h_pq = 2.0 * PI * f_i
            h_active = min(h_iso, h_pq)
            pq_limited = h_pq <= h_iso
            low = classify_point(_point(f_a, ratio, theta, response, h_iso * 0.5), gate)
            high = classify_point(_point(f_a, ratio, theta, response, h_iso * 2.0), gate)
            row = {
                "f_a_GeV": f_a,
                "f_I_over_fa": ratio,
                "theta_i": theta,
                "D": response,
                "abundance_relative_residual": residual,
                "response_fd_relative_error": fd_error,
                "H_iso_GeV": h_iso,
                "H_PQ_ceiling_GeV": h_pq,
                "H_active_ceiling_GeV": h_active,
                "r_iso_ceiling": _tensor_ratio(h_iso, gate),
                "r_active_ceiling": _tensor_ratio(h_active, gate),
                "pq_limited": pq_limited,
                "half_ceiling_verdict": low["verdict"],
                "double_ceiling_verdict": high["verdict"],
            }
            rows.append(row)
            print(
                "ROW phase=propagate step={step} of={total} fa={fa:.12e} xi={xi:.8g} "
                "theta={theta:.12e} D={d:.12e} H_iso={h_iso:.12e} H_pq={h_pq:.12e} "
                "H_active={h_active:.12e} r_iso={r_iso:.12e} r_active={r_active:.12e} "
                "pq_limited={pq} low={low} high={high}".format(
                    step=step,
                    total=total,
                    fa=f_a,
                    xi=ratio,
                    theta=theta,
                    d=response,
                    h_iso=h_iso,
                    h_pq=h_pq,
                    h_active=h_active,
                    r_iso=row["r_iso_ceiling"],
                    r_active=row["r_active_ceiling"],
                    pq=int(pq_limited),
                    low=low["verdict"],
                    high=high["verdict"],
                ),
                flush=True,
            )
    return rows, {"fa_values": fa_values, "ratios": ratios, "root_solutions": solved}


def build_handoff(
    gate: dict[str, Any] | None = None,
    fa_values: Iterable[float] | None = None,
    ratios: Iterable[float] | None = None,
) -> dict[str, Any]:
    gate = load_frozen_gate() if gate is None else gate
    rows, details = build_rows(gate, fa_values, ratios)
    if fa_values is None and len(rows) != gate["scan"]["output_rows_expected"]:
        raise ArithmeticError("row count differs from the frozen design")
    summary = {
        "row_count": len(rows),
        "f_a_count": len(details["fa_values"]),
        "fI_over_fa_count": len(details["ratios"]),
        "min_H_iso_GeV": min(row["H_iso_GeV"] for row in rows),
        "max_H_iso_GeV": max(row["H_iso_GeV"] for row in rows),
        "max_r_iso_ceiling": max(row["r_iso_ceiling"] for row in rows),
        "max_r_active_ceiling": max(row["r_active_ceiling"] for row in rows),
        "pq_limited_rows": sum(row["pq_limited"] for row in rows),
        "max_abundance_relative_residual": max(row["abundance_relative_residual"] for row in rows),
        "max_response_fd_relative_error": max(row["response_fd_relative_error"] for row in rows),
        "decision": "NO_VACUUM_GRADE",
    }
    return {
        "schema_version": 1,
        "experiment": "wave25_E_qcd_axion_misalignment",
        "gate_id": gate["gate_id"],
        "gate_sha256": FROZEN_GATE_SHA256,
        "frozen_gate_commit": FROZEN_GATE_COMMIT,
        "baseline_commit": BASELINE_COMMIT,
        "sources": {
            "misalignment_fit": "arXiv:2606.11312v2 Eq. (2.9)",
            "isocurvature_threshold": "prior clean-base commit cc56d75; threshold frozen in design_gate.json",
        },
        "fixed_fiducials": {
            "Omega_DM": omega_dm(gate),
            "A_s": gate["fixed_inputs"]["A_s"],
            "beta_iso_max": gate["fixed_inputs"]["beta_iso_max"],
            "n_II": gate["fixed_inputs"]["n_II"],
            "axion_fraction": gate["fixed_inputs"]["axion_fraction"],
        },
        "summary": summary,
        "rows": rows,
        "scope": {
            "conditional_fit_only": True,
            "candidate_vacuum_supplied": False,
            "gate_5_credit": False,
        },
    }


def canonical_json(payload: Any) -> bytes:
    return json.dumps(payload, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def verify_handoff(actual: Any, expected: Any) -> bool:
    try:
        return canonical_json(actual) == canonical_json(expected)
    except (TypeError, ValueError):
        return False


def _write_outputs(handoff: dict[str, Any]) -> None:
    json_path = ROOT / "handoff.json"
    with json_path.open("w", encoding="utf-8", newline="\n") as stream:
        json.dump(handoff, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    fields = list(handoff["rows"][0])
    with (ROOT / "misalignment_corridor.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(handoff["rows"])
    summary = handoff["summary"]
    report = """# Pre-inflationary QCD axion misalignment corridor

This deterministic screen solves the anharmonic abundance fit of [Petretti et al.](https://arxiv.org/abs/2606.11312), Eq. (2.9), for a full-dark-matter axion, differentiates that fit, and propagates the fixed $n_{{II}}=1$ isocurvature threshold through $f_I/f_a$ to a conditional Hubble and tensor ceiling.

## Result

- Rows: {rows}; $f_a$ values: {fa_count}; $f_I/f_a$ ratios: {ratio_count}.
- Isocurvature Hubble ceilings: {hmin:.6e} to {hmax:.6e} GeV.
- Largest derived tensor ceiling: {rmax:.6e}.
- PQ-restoration ceiling active in {pq_count} rows.
- Maximum abundance relative residual: {abundance_error:.3e}; maximum analytic-response vs finite-difference relative error: {response_error:.3e}.
- Decision: **NO_VACUUM_GRADE**.

The result is conditional on the frozen homogeneous pre-inflationary misalignment model, full axion dark-matter fraction, standard post-inflationary history, uncorrelated $n_{{II}}=1$ CDI, and the independently frozen $β_{{iso}}$ threshold. It does not provide a stabilized vacuum, an uncertainty envelope, or Gate 5 credit. The numerical values are generated from the frozen handoff and CSV alongside this report.
""".format(
        rows=summary["row_count"],
        fa_count=summary["f_a_count"],
        ratio_count=summary["fI_over_fa_count"],
        hmin=summary["min_H_iso_GeV"],
        hmax=summary["max_H_iso_GeV"],
        rmax=summary["max_r_iso_ceiling"],
        pq_count=summary["pq_limited_rows"],
        abundance_error=summary["max_abundance_relative_residual"],
        response_error=summary["max_response_fd_relative_error"],
    )
    (ROOT / "report.md").write_text(report, encoding="utf-8")


def _peak_rss_bytes() -> int:
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(peak if sys.platform == "darwin" else peak * 1024)


def _read_handoff_file(path: Path) -> Any:
    return parse_strict_json(path.read_bytes())


def run_tracked() -> dict[str, Any]:
    started = time.monotonic()
    environment = check_environment_guards()
    print("STAGE phase=checks step=0 of=1", flush=True)
    gate = load_frozen_gate()
    portability = check_fixed_configuration(gate)
    print("STAGE phase=checks step=1 of=1", flush=True)
    print("STAGE phase=solve_abundance step=0 of=141", flush=True)
    handoff = build_handoff(gate)
    print("STAGE phase=audit_export step=0 of=1", flush=True)
    _write_outputs(handoff)
    actual_handoff = _read_handoff_file(ROOT / "handoff.json")
    verified = verify_handoff(actual_handoff, handoff)
    if not verified:
        raise ArithmeticError("canonical handoff replay failed")
    handoff["run_metadata"] = {
        **environment,
        "peak_rss_bytes": _peak_rss_bytes(),
        "elapsed_seconds": time.monotonic() - started,
        "fixed_configuration_portability": "PASS",
        "portability_reference": portability,
        "handoff_replay": "PASS",
    }
    _write_outputs(handoff)
    actual_handoff = _read_handoff_file(ROOT / "handoff.json")
    if not verify_handoff(actual_handoff, handoff):
        raise ArithmeticError("written handoff does not replay byte-canonically")
    summary = handoff["summary"]
    metrics = {
        "row_count": summary["row_count"],
        "max_r_iso_ceiling": summary["max_r_iso_ceiling"],
        "min_H_iso_GeV": summary["min_H_iso_GeV"],
        "max_H_iso_GeV": summary["max_H_iso_GeV"],
        "pq_limited_rows": summary["pq_limited_rows"],
        "max_abundance_relative_residual": summary["max_abundance_relative_residual"],
        "max_response_fd_relative_error": summary["max_response_fd_relative_error"],
        "peak_rss_bytes": handoff["run_metadata"]["peak_rss_bytes"],
    }
    for name in (
        "load_1m_before",
        "mem_available_before_bytes",
        "memory_guard_minimum_bytes",
        "cpu_idle_pct_before",
        "cpu_idle_min_pct",
        "memory_free_pct_before",
        "memory_free_min_pct",
    ):
        if name in handoff["run_metadata"]:
            metrics[name] = handoff["run_metadata"][name]
    for name, value in metrics.items():
        print(f"METRIC name={name} value={value:.12e}" if isinstance(value, float) else f"METRIC name={name} value={value}", flush=True)
    print("STAGE phase=audit_export step=1 of=1", flush=True)
    return handoff


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--tracked", action="store_true")
    args = parser.parse_args()
    if not args.tracked:
        parser.error("the tracked run requires --tracked")
    run_tracked()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
