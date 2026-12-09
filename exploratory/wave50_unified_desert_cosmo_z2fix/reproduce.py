"""Check a portable lane or mirror using the pinned snapshot and live solvers."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

from assemble import load, parameter_card
from cosmology import wall_result
from decay import run as decay_run
from eft import run as eft_run
from flow import active_state, solve
from kinetic import run as kinetic_run
from lean_check import check as check_lean
from model import HERE, P, digest
from verdict import GATE, INVALID, reduce


def file_digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def numeric_equal(actual, expected, *, rel=5e-8, abs_=1e-14):
    if isinstance(expected, dict):
        return actual.keys() == expected.keys() and all(
            numeric_equal(actual[k], expected[k], rel=rel, abs_=abs_) for k in expected
        )
    if isinstance(expected, list):
        return len(actual) == len(expected) and all(
            numeric_equal(a, b, rel=rel, abs_=abs_) for a, b in zip(actual, expected, strict=True)
        )
    if type(expected) in (float, int):
        return math.isclose(actual, expected, rel_tol=rel, abs_tol=abs_)
    return actual == expected


def validate_packet(ev):
    ledger = load("spark_ledger.json")
    if (ledger["host"] != "spark-0808" or ledger["architecture"] != "aarch64"
            or ledger["MemAvailable_KiB"] < 4 * 1024 * 1024
            or not 0 < ledger["peak_sampled_tree_RSS_KiB"] <= 2_500_000
            or not 1 <= ledger["workers"] <= 3 or ledger["paid_usd"] != 0
            or ledger["gzip_archive_bytes"] >= 2_500_000
            or ledger["thread_caps"] != {"OPENBLAS_NUM_THREADS": "2", "OMP_NUM_THREADS": "2"}):
        raise AssertionError("Spark contract or admission violated")
    for filename, row in ledger["files"].items():
        path = HERE / "results" / filename
        if path.stat().st_size != row["bytes"] or file_digest(path) != row["sha256"]:
            raise AssertionError("transported bytes changed")
    grids = load("spark_boxes.json")
    if ev["rge"]["grids"] != grids:
        raise AssertionError("reducer used different Spark rows")
    main = {tuple(row["offsets"]): row for row in grids["3"]}
    if any(main[tuple(row["offsets"])] != row for row in grids["2"]):
        raise AssertionError("the two input boxes do not share their common points")


def check():
    token = (chr(111) + chr(114) + chr(120)).encode()
    for path in HERE.rglob("*"):
        if path.is_file() and path.suffix != ".pyc":
            if token in path.read_bytes().lower() or token in path.name.lower().encode():
                raise ValueError(f"banned token in {path.relative_to(HERE)}")
    custody = load("custody.json")
    for name, expected in custody["frozen_sha256"].items():
        if file_digest(HERE / name) != expected:
            raise AssertionError("Task-0 bytes changed")
    for name, expected in custody["reference_sha256"].items():
        if file_digest(HERE / "reference" / name) != expected:
            raise AssertionError("reference artifact bytes changed")
    ev = load("evidence.json")
    validate_packet(ev)
    verdict = reduce(ev)
    if verdict["verdict"] == INVALID or json.loads(json.dumps(verdict)) != load("verdict.json"):
        raise AssertionError("frozen reducer outputs differ")
    if parameter_card(ev) != load("toe_parameter_card.json"):
        raise AssertionError("parameter card is not bound to the evidence")

    central, flow = solve()
    if not numeric_equal(central, ev["rge"]["central"]):
        raise AssertionError("central flow disagrees")
    kin = ev["kinetics"]
    expected_phi1 = active_state(flow, P["M_Phi1"])
    if (digest(kin["phi1_state"]) != kin["phi1_state_sha256"]
            or not numeric_equal(expected_phi1, kin["phi1_state"])):
        raise AssertionError("kinetic inputs are not from the recorded shared flow")
    for offsets in ((-3, -3, -3), (0, 0, 0), (2, -2, 2), (3, 3, 3)):
        archived = next(r for r in ev["rge"]["grids"]["3"] if tuple(r["offsets"]) == offsets)
        row, _ = solve(offsets)
        if not numeric_equal(row, archived, rel=3e-7, abs_=1e-12):
            raise AssertionError(f"Spark numerical replay differs at {offsets}")
    if not numeric_equal(wall_result(), ev["cosmology"]["wall"], abs_=0):
        raise AssertionError("wall replay disagrees")
    kin_replay = kinetic_run(flow, ev["cosmology"]["wall"])
    for scenario in (None, "warm_thermal_reference", "instantaneous_reheat_empty_Phi1"):
        actual, stored = (kin_replay, kin) if scenario is None else (kin_replay[scenario], kin[scenario])
        for method in ("Radau", "LSODA"):
            for field in ("eta_B", "Delta_N_eff"):
                if not numeric_equal(actual[method][field], stored[method][field], rel=1e-6, abs_=0):
                    raise AssertionError("kinetic integration disagrees")
    if not numeric_equal(decay_run(central, flow), ev["rge"]["decay"]):
        raise AssertionError("decay endpoint replay disagrees")
    live = eft_run(central, flow)
    stored = ev["eft"]
    for group in ("live_scores", "controls"):
        for now, then in zip(live[group], stored[group], strict=True):
            for key in ("native_status", "unit"):
                if now[key] != then[key]:
                    raise AssertionError("AMD-01 status or units differ")
            if group == "live_scores" and not numeric_equal(now["coupled_margin"], then["coupled_margin"]):
                raise AssertionError("AMD-01 margin differs")
    if check_lean() != load("lean.json"):
        raise AssertionError("Lean proof or mutation audit differs")
    env = os.environ | {"PYTHONDONTWRITEBYTECODE": "1"}
    subprocess.run([sys.executable, "-m", "pytest", "-W", "error", "-p", "no:cacheprovider"],
                   cwd=HERE, check=True, env=env)
    print(f"Verified {P['model']} packet and live checks. {verdict['verdict']}.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", required=True)
    parser.parse_args()
    check()
