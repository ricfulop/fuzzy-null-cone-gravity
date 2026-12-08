"""Task-0 custody, quarantine status and archived predecessor values, read from git objects."""

import hashlib
import json
import subprocess
from pathlib import Path

from verdict import GATE

HERE = Path(__file__).resolve().parent
TASK0 = "010e038ae835447b7594fe9efb8137da15f15f8f"
LANE = "exploratory/wave42_inv1_instanton_safe_chiral_smg"
FROZEN = ("design_gate.json", "test_gate.py", "verdict.py")
W34C = GATE["inputs"]["W34-C"]
W35C1 = GATE["inputs"]["W35-C1"]
W34C_DIR = "artifacts/wave34-C-coupled-lorentzian-smg-gauge-wall-2026-12-06"
W35C1_DIR = "artifacts/wave35-C1-bulk-gauged-relativistic-smg-slab-2026-12-07"
PREDECESSORS = {
    "W34-C/results.json": (W34C, f"{W34C_DIR}/results.json"),
    "W34-C/w34c_interface.json": (W34C, f"{W34C_DIR}/w34c_interface.json"),
    "W35-C1/results.json": (W35C1, f"{W35C1_DIR}/results.json"),
    "W35-C1/w35c1_interface.json": (W35C1, f"{W35C1_DIR}/w35c1_interface.json"),
}


def git(*args):
    return subprocess.run(["git", *args], cwd=HERE, capture_output=True)


def blob(commit, path):
    result = git("show", f"{commit}:{path}")
    if result.returncode:
        raise FileNotFoundError(f"{commit[:8]}:{path}")
    return result.stdout


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def custody():
    frozen = {name: blob(TASK0, f"{LANE}/{name}") for name in FROZEN}
    local = {}
    for name in FROZEN:
        with (HERE / name).open("rb") as handle:
            local[name] = handle.read()
    task0_files = sorted(git("show", "--name-only", "--format=", TASK0).stdout.decode().split())
    parents = git("show", "-s", "--format=%P", TASK0).stdout.decode().split()
    return {
        "task0_commit": TASK0,
        "task0_parent": parents,
        "task0_files": task0_files,
        "task0_sha256": {name: sha256(data) for name, data in frozen.items()},
        "task0_diff_bytes": sum(abs(len(local[n]) - len(frozen[n])) + sum(
            a != b for a, b in zip(local[n], frozen[n])) for n in FROZEN),
        "task0_is_ancestor_of_head": git("merge-base", "--is-ancestor", TASK0, "HEAD").returncode == 0,
        "quarantine_object_present": {q: git("cat-file", "-e", f"{q}^{{commit}}").returncode == 0
                                      for q in GATE["quarantine"]},
        "quarantine_exit_codes": {q: git("merge-base", "--is-ancestor", q, "HEAD").returncode
                                  for q in GATE["quarantine"]},
        "predecessor_sha256": {name: sha256(blob(c, p)) for name, (c, p) in PREDECESSORS.items()},
    }


def custody_ok(record):
    return (record["task0_diff_bytes"] == 0 and record["task0_parent"] == [GATE["baseline"]]
            and record["task0_files"] == sorted(f"{LANE}/{n}" for n in FROZEN)
            and record["task0_is_ancestor_of_head"] is True)


def quarantine_ok(record):
    return (all(record["quarantine_object_present"].values())
            and all(code == 1 for code in record["quarantine_exit_codes"].values()))


def archived_w34c():
    """W34-C on-site quartic record (results.json at 94e64b94)."""
    return json.loads(blob(W34C, f"{W34C_DIR}/results.json"))["onsite_quartic"]


def archived_w35c1():
    """W35-C1 width 2-4 neutral gaps, thresholds, left occupations and the width-2 dense check."""
    record = json.loads(blob(W35C1, f"{W35C1_DIR}/results.json"))
    interface = json.loads(blob(W35C1, f"{W35C1_DIR}/w35c1_interface.json"))
    names = {"uniform": "w35c1_uniform", "tapered_magnetic_stiffness": "w35c1_tapered"}
    out = {name: {"neutral_gap": {}, "threshold": {}, "left": {}, "dense_check": None}
           for name in names.values()}
    for row in record["slab"]["spectra"]:
        if row["coupling"] == GATE["mechanism_1B"]["fixed"]["mirror_pair_coupling"]:
            target = out[names[row["profile"]]]
            target["neutral_gap"][row["width"]] = row["neutral_gap"]
            target["left"][row["width"]] = row["left_chiral_occupation"]
            if row["dense_check"] is not None:
                target["dense_check"] = row["dense_check"]
    for row in record["slab"]["dressed_green"]:
        if row["twist_radians"] == 0.0:
            thresholds = row["probe_sector_thresholds"]
            assert thresholds["1"] == thresholds["-1"]
            out[names[row["profile"]]]["threshold"][row["width"]] = thresholds["1"]
    flags = interface["evidence"]
    return out, {"literal_kinetic_gauge_and_quartics_conserve_onsite_lepton_number":
                 flags["literal_kinetic_gauge_and_quartics_conserve_onsite_lepton_number"],
                 "weak_instanton_selection_reproduced": flags["weak_instanton_selection_reproduced"],
                 "verdict": interface["verdict"]}
