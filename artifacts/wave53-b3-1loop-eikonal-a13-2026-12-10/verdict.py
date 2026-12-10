"""Frozen reducer. Unknown or unmeasured physical conditions cannot pass."""
import json
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())
RESOLVED = "BOUNDARY3_RESOLVED"
PARTIAL = "BOUNDARY3_PARTIALLY_SCOPED"
OBSTRUCTED = "BOUNDARY3_OBSTRUCTED"


def classify(evidence):
    loop = evidence.get("loop", {})
    disk = evidence.get("disk", {})
    anchored = loop.get("anchor_count") == DESIGN["loop"]["anchors"]
    both_meshes = loop.get("nodes") == DESIGN["loop"]["nodes"]
    complete = all(loop.get(key) is True for key in DESIGN["loop"]["required"])
    supported = anchored and both_meshes and complete
    physical_failures = (
        loop.get("resolved_negative_delays", 0) > 0
        or loop.get("resolved_optical_failures", 0) > 0
    )
    if supported and physical_failures:
        return OBSTRUCTED
    # A separate tree-order obstruction needs an explicit certified coefficient
    # mismatch in coupling power. A toy-loop counterexample cannot set this flag.
    if evidence.get("certified_tree_order_optical_obstruction") is True:
        return OBSTRUCTED
    disk_ok = (
        disk.get("energies") == DESIGN["disk"]["energies"]
        and disk.get("both_contours") is True
        and 0 <= disk.get("worst_mesh_drift", float("inf"))
        < DESIGN["disk"]["relative_mesh_tolerance"]
    )
    if (
        supported and loop.get("resolved_anchors") == DESIGN["loop"]["anchors"]
        and loop.get("resolved_negative_delays") == 0
        and loop.get("resolved_optical_failures") == 0
        and evidence.get("shapiro_subtracted_causality") is True
        and evidence.get("species_threshold_map") is True and disk_ok
    ):
        return RESOLVED
    return PARTIAL
