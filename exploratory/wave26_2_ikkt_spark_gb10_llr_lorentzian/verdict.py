"""Conjunctive finite-regulator grade. Missing evidence retains an open gate."""
import json
from math import isfinite
from pathlib import Path

GATE = json.loads(Path(__file__).with_name("design_gate.json").read_text())


def within(value, limit):
    return type(value) in (float, int) and isfinite(value) and 0 <= value <= limit


def gpu_pass(data):
    gate = GATE["gpu_kernel"]
    return (
        data.get("cuda_completed") is True
        and data.get("sizes") == gate["sizes"]
        and data.get("fixed_case_counts") == gate["fixed_case_counts"]
        and within(data.get("fp64_max_scaled_residual"), gate["fp64_max_scaled_residual"])
    )


def refinement_pass(data):
    gate = GATE["phase_refinement"]
    return all(
        data.get(start, {}).get("trajectories", 0) >= gate["min_paired_trajectories_per_start"]
        and all(
            within(data[start].get("jump_fractions", {}).get(str(divisor)),
                   gate["max_jump_fraction"])
            for divisor in gate["step_divisors"][1:]
        )
        for start in gate["starts"]
    )


def density_pass(data):
    gate = GATE["density"]
    return all(
        row.get("replicas", 0) >= gate["min_independent_replicas"]
        and row.get("held_out") is True
        and row.get("mixing_pass") is True
        and within(row.get("reference_z"), gate["max_combined_z"])
        and within(row.get("efficiency_gain"), float("inf"))
        and row["efficiency_gain"] >= gate["min_efficiency_gain"]
        for row in (data.get(str(size), {}) for size in gate["sizes"])
    )


def lorentzian_pass(data):
    gate = GATE["lorentzian"]
    return (
        data.get("sizes") == gate["sizes"]
        and data.get("signed_pfaffian") is True
        and data.get("bosonic_control") is True
        and data.get("two_regulators") is True
        and within(data.get("max_control_residual"), gate["max_control_residual"])
        and within(data.get("min_weight_snr"), float("inf"))
        and data["min_weight_snr"] >= gate["min_weight_snr"]
    )


def evaluate(evidence):
    gpu = gpu_pass(evidence.get("gpu", {}))
    refinement = refinement_pass(evidence.get("refinement", {}))
    density = refinement and density_pass(evidence.get("density", {}))
    lorentzian = lorentzian_pass(evidence.get("lorentzian", {}))
    return {
        "grade": "FINITE-PILOT-PASS" if all((gpu, density, lorentzian)) else "HOLD",
        "gpu_kernel": gpu,
        "phase_refinement": refinement,
        "density_efficiency": density,
        "lorentzian_pilot": lorentzian,
        "link2_full_pass_granted": False,
    }
