"""Recalculate the archived audit outputs or check them without rewriting."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from PIL import Image

import decay_audit
import early_cosmology
import eft_audit
import gauge_sweep
import kinetic_audit
import lean_check
import phase2_checks
import probe_b_boxes
import reheat_audit
import repair_sets
import tamper
from probe_a import AMD, HERE, PIN, RESULTS, TARGET, extract, read, run, run_replay, write
from verdict import GATE, reduce

FREEZE = "9785d32a4a8264ba712d58047893fa0f2f59635d"
AUDIT = Path("exploratory/wave51_audit_x_unified_desert_cosmo_r5")
FROZEN = ("design_gate.json", "verdict.py", "tests/test_gate.py")
FIGURES = ("collision_kernels", "reheating_channels", "spark_gauge_screening", "spurion_generation")


def tree_hygiene():
    encodings = (
        (97, 110, 116, 105, 103, 114, 97, 118, 105, 116, 121),
        (111, 112, 101, 110, 114, 101, 115, 101, 97, 114, 99, 104),
        (47, 117, 115, 101, 114, 115, 47),
        (111, 114, 120),
    )
    banned = [bytes(vals) for vals in encodings]
    hits = []
    for path in HERE.rglob("*"):
        relative = path.relative_to(HERE)
        if any(part.startswith(".") or part == "__pycache__" for part in relative.parts):
            continue
        if not path.is_file():
            continue
        name = str(relative).lower().encode()
        contents = path.read_bytes().lower() if path.suffix not in {".pdf", ".png"} else b""
        if any(term in name or term in contents for term in banned):
            hits.append(str(relative))
    return hits


def same(left, right, location=""):
    if isinstance(left, dict) and isinstance(right, dict):
        if left.keys() != right.keys():
            raise ValueError(f"Distinct keys at {location}")
        for key in left:
            same(left[key], right[key], f"{location}.{key}")
    elif isinstance(left, (tuple, list)) and isinstance(right, (tuple, list)):
        for i, (a, b) in enumerate(zip(left, right, strict=True)):
            same(a, b, f"{location}[{i}]")
    elif isinstance(left, float) and isinstance(right, float):
        abs_tol = 2e-11 if location.endswith("inverse_alpha_mismatch") else 1e-140
        if not math.isclose(left, right, rel_tol=8e-6, abs_tol=abs_tol):
            raise ValueError(f"Different result at {location}: {left} / {right}")
    elif left != right:
        raise ValueError(f"Different result at {location}: {left} / {right}")


def summary(records):
    vectors = records["tampers"]["vectors"]
    survivors = [k for k in sorted(vectors) if k.startswith("F") and not vectors[k]["rejected"]]
    return {
        "completed": {
            "isolated_replay": records["probe_a"]["pytest_passed"] == 50,
            "legacy_tampers": len([k for k, v in vectors.items() if not k.startswith("F") and v["rejected"]]) == 22,
            "level3_tampers": set(GATE["level3"]) <= set(vectors),
            "dense_69_state": False,
            "spark_boxes": False,
            "rank2_and_fcnc": all(row["n_stable_Q"] == 0 and max(row["ratio_channels"].values()) < 1
                                   for row in records["decay"]["rotations"].values()),
            "spurions": False,
            "reheating_and_walls": len(records["reheating"]["regimes"]) == 9,
            "inflation_and_axion": False,
            "boltzmann_and_offshell": "RIS_crossed_CP_normalized" in records["kinetics"],
            "all_wilson_shifts_and_amd01": False,
            "lean_certificate": records["lean"]["theorems"] == len(records["lean"]["mutations_killed"]),
        },
        "repair_sets": {k: records["repair_sets"]["sets"][k] for k in GATE["repair_sets"]},
        "amendments": sorted([*survivors, "dimension_four_charm_spurion", "right_handed_basis",
                              "cp_counting_and_collision_normalization"]),
    }


def calculated(repo, recheck_target):
    with TemporaryDirectory(prefix="w51-r5-inputs-") as directory:
        root = Path(directory)
        extract(repo, root, TARGET, AMD)
        bare = root/TARGET
        ev = read(bare/"results/evidence.json")
        gate = read(bare/"design_gate.json")
        records = {
            "probe_b": probe_b_boxes.compare(ev),
            "decay": decay_audit.evaluate(ev, gate),
            "reheating": reheat_audit.evaluate(ev, gate),
            "kinetics": kinetic_audit.evaluate(ev, gate),
            "eft": eft_audit.evaluate(ev, gate, root/AMD),
            "early_cosmology": {"inflation": early_cosmology.inflation(ev), "axion": early_cosmology.axion(ev)},
            "lean": lean_check.check(),
            "tampers": tamper.execute(repo),
            "probe_a": run_replay(repo) if recheck_target else read(RESULTS/"probe_a.json"),
        }
        records.update(phase2_checks.match_thresholds(ev,bare/"reference",root/AMD))
    records["repair_sets"] = repair_sets.evaluate(repo, records["decay"], records["kinetics"], records["eft"])
    records["audit_record"] = summary(records)
    flags, repairs = phase2_checks.collect(repo,ev,records)
    records["audit_record"]["completed"].update(flags)
    records["audit_record"]["repair_sets"].update(repairs)
    records["repair_sets"]["sets"].update(repairs)
    records["verdict"] = reduce(records["audit_record"])
    return records


def custody(repo):
    for path in FROZEN:
        old = subprocess.check_output(["git", "show", f"{FREEZE}:{AUDIT/path}"], cwd=repo)
        if old != (HERE/path).read_bytes():
            raise ValueError(f"Audit freeze differs at {path}")
    bad = tree_hygiene()
    if bad:
        raise ValueError(f"Forbidden text in {bad}")
    data = read(RESULTS/"spark_gauge_screening.json")
    blob = json.dumps(data["data"], sort_keys=True, separators=(",", ":")).encode()
    if hashlib.sha256(blob).hexdigest() != data["payload_sha256"]:
        raise ValueError("Spark payload checksum changed")
    same(data["data"], gauge_sweep.grid(), "spark")
    names = FIGURES + (("spark_coupled_grid",) if (RESULTS/"spark_coupled.json").is_file() else ())
    for name in names:
        with Image.open(HERE/f"figures/{name}.png") as png:
            if not all(abs(v-300)<0.1 for v in png.info["dpi"]):
                raise ValueError(f"PNG DPI differs for {name}")
        pdf = run(["pdffonts", str(HERE/f"figures/{name}.pdf")], HERE).stdout.splitlines()[2:]
        if not pdf or any("Arial" not in row.split()[0] for row in pdf):
            raise ValueError(f"Unexpected PDF font in {name}")
    if not (HERE/"figures/figure_data.json").is_file():
        raise ValueError("Missing figure data")


def find_repo():
    for parent in HERE.parents:
        if (parent/".git").exists():
            return parent
    return None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--repo", type=Path, default=find_repo())
    ns = parser.parse_args()
    if ns.repo is None:
        parser.error("Pass --repo pointing to a checkout that contains the pinned revisions")
    repo = ns.repo.resolve()
    records = calculated(repo, recheck_target=ns.check)
    for name, value in records.items():
        path = RESULTS/f"{name}.json"
        if ns.check:
            same(read(path), value, name)
        else:
            write(path, value)
    if ns.check:
        custody(repo)
    print(json.dumps({"baseline": PIN, "freeze": FREEZE, **records["verdict"]}, indent=2))


if __name__ == "__main__":
    main()
