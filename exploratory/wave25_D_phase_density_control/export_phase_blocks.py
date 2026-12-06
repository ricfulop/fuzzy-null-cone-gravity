"""Summarize ordered phase-quenched blocks for independent uncertainty analysis."""
from bisect import bisect_right
import json
import math
from pathlib import Path
import sys


def reject_constant(value):
    raise ValueError(f"Invalid JSON constant: {value}")


def angle(value):
    if type(value) not in (int, float) or not -math.pi <= value <= math.pi:
        raise ValueError("Phase or bin edge lies outside [-pi, pi]")
    return float(value)


def moments(phases):
    return {
        "count": len(phases),
        "phase_real_sum": math.fsum(math.cos(phase) for phase in phases),
        "phase_imag_sum": math.fsum(math.sin(phase) for phase in phases),
    }


def export(source):
    if source["sampling_measure"] != "phase_quenched":
        raise ValueError("Exporter requires direct phase-quenched blocks")
    if source["data_kind"] not in ("synthetic_control", "physical_ikkt"):
        raise ValueError("Declare whether the data are physical or synthetic")
    convention = source["phase_convention"]
    for key in ("kernel", "fermion_basis", "pfaffian_ordering", "pfaffian_phase_reference"):
        if not isinstance(convention[key], str) or not convention[key].strip():
            raise ValueError(f"Missing phase convention: {key}")
    radial_rule = source["radial_support"]
    if not isinstance(radial_rule, str) or not radial_rule.strip():
        raise ValueError("Declare the radial support rule")
    edges = [angle(edge) for edge in source["phase_bin_edges_radians"]]
    if len(edges) < 2 or any(lower >= upper for lower, upper in zip(edges, edges[1:])):
        raise ValueError("Expected strictly increasing phase bin edges")
    blocks = []
    seen = set()
    for block in source["blocks"]:
        identity = tuple(block[key] for key in ("start_id", "chain_id", "block_id"))
        if any(not isinstance(key, str) or not key.strip() for key in identity):
            raise ValueError("Block identity requires a start, chain and block")
        if identity in seen or not block["samples"]:
            raise ValueError("Duplicate block identity or empty block")
        seen.add(identity)
        bins = [[] for _ in edges[1:]]
        outside = []
        for sample in block["samples"]:
            phase = angle(sample["phase_radians"])
            if phase == math.pi:
                phase = -math.pi
            inside_radial = sample["in_radial_support"]
            if type(inside_radial) is not bool:
                raise ValueError("Radial membership must be boolean")
            index = bisect_right(edges, phase) - 1
            if inside_radial and 0 <= index < len(bins):
                bins[index].append(phase)
            else:
                outside.append(phase)
        blocks.append(dict(zip(("start_id", "chain_id", "block_id"), identity)) | {
            "sample_count": len(block["samples"]),
            "bins": [moments(phases) for phases in bins],
            "catch_all": moments(outside),
        })
    if not blocks:
        raise ValueError("At least one block is required")
    return {
        "format_version": 1,
        "sampling_measure": source["sampling_measure"],
        "data_kind": source["data_kind"],
        "phase_convention": convention,
        "radial_support": radial_rule,
        "phase_interval_rule": "[-pi, pi), lower-inclusive bins, +pi maps to -pi",
        "phase_bin_edges_radians": edges,
        "blocks": blocks,
        "adjacent_mass_ratio_intervals": None,
        "conditional_cosine_intervals": None,
        "catch_all_mass_upper_bound": None,
        "status": "UNCERTIFIED_BLOCK_SUMMARY",
    }


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python3 -B export_phase_blocks.py SOURCE.json")
    source = json.loads(Path(sys.argv[1]).read_text(), parse_constant=reject_constant)
    print(json.dumps(export(source), indent=2, allow_nan=False))
