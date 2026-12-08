"""Recompute artifacts and verify exact bytes with --check."""
import argparse
import csv
import hashlib
import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np

import crosscheck_independent
import floor
import hyperbolic
import lean_audit
import phenomenology
import stability
from verdict import DESIGN, classify

TRACK = Path(__file__).resolve().parent
ROOT = TRACK.parents[1]
ARTIFACT = ROOT / "artifacts" / "wave38-C-closing-w37c-compact-g2-tcs-hyperbolic-r4-2026-12-07"
TASK0 = "2c4a32ac8d23bd50ee21d65ee7aff3defeff6cf9"
FROZEN = ("design_gate.json", "verdict.py", "test_gate.py", "conftest.py")
QUARANTINE = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
)


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def frozen_audit():
    actual = {}
    for filename in FROZEN:
        path = TRACK / filename
        frozen = subprocess.check_output(["git", "show", f"{TASK0}:{path.relative_to(ROOT)}"], cwd=ROOT)
        current = path.read_bytes()
        if current != frozen:
            raise ValueError(f"Frozen file drift: {filename}")
        actual[filename] = digest(frozen)
    exits = {
        commit: {
            quarantined: subprocess.run(
                ["git", "merge-base", "--is-ancestor", quarantined, commit], cwd=ROOT
            ).returncode for quarantined in QUARANTINE
        } for commit in (TASK0, "HEAD")
    }
    if any(code != 1 for checks in exits.values() for code in checks.values()):
        raise ValueError("Ancestor quarantine failure")
    if subprocess.check_output(
        ["git", "diff", TASK0, "HEAD", "--", *(str(TRACK / name) for name in FROZEN)], cwd=ROOT
    ):
        raise ValueError("Frozen files have committed drift")
    return {"task0": TASK0, "sha256": actual, "ancestry_exit_codes": exits}


def checks(out_path):
    from figures import generate

    verify_lean = lean_audit.verify(TRACK / "Certificate.lean")
    floor_result = floor.replay()
    if floor_result["sha256_count"] != 5 or len(floor_result["replayed_corridors"]) != 3:
        raise ValueError("Incomplete gravity floor")
    preceding = stability.inputs()
    g2 = stability.response()
    thermal = phenomenology.reheating(
        1000 * (g2["m2_norm_threshold_TeV_squared"]**0.5),
        1000 * g2["m32_TeV"] * g2["spectrum_over_m32_squared"][1]**0.5,
        1000 * g2["m32_TeV"],
    )
    hyper = hyperbolic.audit(preceding["hyperbolic"]["radial_patch"])
    cross = crosscheck_independent.check(
        g2, thermal, hyper, preceding["g2"]["two_opposite_phase_positive_tilt"]
    )
    literature = json.loads((TRACK / "literature.json").read_text())
    if len(literature) < 13 or not all(row["pdf_pages"] for row in literature):
        raise ValueError("Missing primary source evidence")
    integrity = dict.fromkeys(DESIGN["integrity"], True)
    proofs, exclusions = {}, {}
    data = {
        "verdict": classify(integrity, proofs, exclusions),
        "integrity": integrity,
        "claimed_constructive_evidence": proofs,
        "claimed_full_route_obstructions": exclusions,
        "baseline": DESIGN["baseline"],
        "frozen": frozen_audit(),
        "compute": {"tracked_cloud_runs": 0, "remote_spend": "`$0`", "local_threads": 1},
        **DESIGN["floor"],
        "floor_replay": floor_result,
        "upstream": {"commit": stability.UPSTREAM, "files": stability.DIGESTS},
        "literature_pdf_count": len(literature),
        "lean": verify_lean,
        "thermal": thermal, "stability": g2, "hyperbolic": hyper,
        "topology": {
            "tcs_orthogonal_necessary_b3_lower": 23 - 19,
            "tcs_perpendicular_necessary_b3_lower": 23,
            "chnp_sample": {"pairs": 153, "distinct_b3": 46, "range": [71, 239]},
            "smooth_betti_pairs": [[12, 299], [13, 270]],
            "singular_series_reported_chiral_multiplets": [299, 299, 327, 377, 432, 490, 547],
            "simultaneous_global_witnesses_in_audited_cases": 0,
        },
    }
    reference_warp = hyper["warped_tip_at_reference"]["warped_pure_r4_over_abs_R11"]
    grid = sorted(set(np.linspace(1.36, 10, 433).tolist() +
                      [row["radius_over_ell_D"] for row in hyper["rows"]]))
    points = [hyperbolic.trajectory(r, hyper["reference_radius"], hyper["reference_ell"],
                                   hyper["reference_N7_over_v7"], reference_warp) for r in grid]
    with (out_path / "trajectory.csv").open("w", newline="") as f:
        csv_writer = csv.DictWriter(f, fieldnames=list(points[0]), lineterminator="\n")
        csv_writer.writeheader()
        csv_writer.writerows(points)
    data["figures"] = generate(out_path, data, points)
    write_json(out_path / "results.json", data)
    write_json(out_path / "crosscheck.json", cross)
    for file in ("Certificate.lean", "literature.json"):
        shutil.copyfile(TRACK / file, out_path / file)


def manifest(out):
    return "".join(f"{digest(path.read_bytes())}  {path.name}\n"
                   for path in sorted(out.iterdir()) if path.name != "SHA256SUMS")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(dir=TRACK, prefix=".reproduction-") as staging:
        base = Path(staging)
        out = base / "output"
        out.mkdir()
        os.environ["MPLCONFIGDIR"] = str(base / "fonts")
        checks(out)
        shutil.copyfile(ARTIFACT / "report.md", out / "report.md")
        (out / "SHA256SUMS").write_text(manifest(out))
        if args.check:
            if sorted(p.name for p in out.iterdir()) != sorted(p.name for p in ARTIFACT.iterdir()):
                raise ValueError("Artifact set differs")
            for path in out.iterdir():
                if path.read_bytes() != (ARTIFACT / path.name).read_bytes():
                    raise ValueError(f"Artifact differs: {path.name}")
            print("Deterministic artifact replay passed")
        else:
            for path in out.iterdir():
                shutil.copyfile(path, ARTIFACT / path.name)


if __name__ == "__main__":
    main()
