"""Probe 5 and the post-gate checks D11, D12, D15: rerun 24K at its pinned commit.

24K is extracted with `git archive` into a temporary directory under the
download cache (X24K_CACHE), never into this folder, and its own pytest, Lean
verifier and reproduce.py are run there. Regenerated files are compared byte
for byte with the committed ones. Git plumbing checks the post-gate changes.
The record keeps counts and booleans only (no timings), so it is reproducible.
"""

import csv
import io
import json
import os
import re
import subprocess
import sys
import tarfile
import tempfile
import time
from pathlib import Path

import guard_x

TRACK = "94c337ce0703dd5b7a8ac676de6c5f223de20c14"
FREEZE = "3bfa89470933e6e11de0e459fbc3d3aa4a90e685"
CONTROLS = "ecb00e8f9b27ed0da246886d1a7198a9850c54ba"
CHANGE = "604eb86f65ee08e1a993eb173a44bf6db97250e0"
FOLDER = "exploratory/wave24_track24k_k3a_rho_r_orome_pfv_and_quiver"
PDFFONTS = "/opt/homebrew/bin/pdffonts"
ENV = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2", "TORCH_NUM_THREADS": "4",
       "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}


def toplevel():
    return subprocess.run(["git", "rev-parse", "--show-toplevel"], capture_output=True, check=True, text=True,
                          cwd=str(guard_x.HERE)).stdout.strip()


def git(*args, text=True):
    """Run git from the repository top level: archive and ls-tree paths are relative to the cwd."""
    return subprocess.run(["git", *args], capture_output=True, check=True, text=text, cwd=toplevel()).stdout


def show(commit, name, text=True):
    return git("show", f"{commit}:{FOLDER}/{name}", text=text)


def tree(commit):
    return set(git("ls-tree", "-r", "--name-only", commit, "--", FOLDER).split())


def d12():
    cpp_old, cpp_new = show(FREEZE, "enumerate.cpp"), show(CHANGE, "enumerate.cpp")
    stage_new = show(CHANGE, "stage1.py")
    unchanged = {}
    for name in ("design_gate.json", "verdict.py", "pfv.py", "geometry.py", "ambient.py", "decoder.py"):
        unchanged[name] = show(FREEZE, name) == show(TRACK, name)
    pre = [c for c in (FREEZE, CONTROLS, CHANGE) if f"{FOLDER}/pfv_stage1.json" in tree(c)]
    out = {
        "unchanged_since_freeze": unchanged,
        "cpp_filter_added": "cone_rejects" in cpp_new and "cone_rejects" not in cpp_old,
        "cpp_filter_strict_on_curves": "<= 0" in cpp_new and "effective" in cpp_new,
        "cpp_throat_and_bulk_filter": "bulk_twice_q <= 0" in cpp_new and "np0 <= Wide(k0)*denominator" in cpp_new,
        "python_replay_raises_on_disagreement": "independent replay rejects the kernel's effective cone check" in stage_new
                                                and "independent replay rejects the kernel's bulk or throat check" in stage_new,
        "bounds_read_from_design": 'cfg["M_max_abs"]' in stage_new,
        "stage1_output_in_commits_before_change": pre,
    }
    out["same_filters"] = (all(unchanged.values()) and out["cpp_filter_added"] and out["cpp_filter_strict_on_curves"]
                           and out["cpp_throat_and_bulk_filter"] and out["python_replay_raises_on_disagreement"]
                           and out["bounds_read_from_design"])
    out["no_stage1_output_before_change"] = not pre
    return out


def d11():
    data = json.loads(show(TRACK, "pfv_stage1.json"))
    ctrl = data["control"]["records"]["dkmmr"]
    dec = show(TRACK, "decisions.tsv")
    return {"control_cone_witness": ctrl.get("cone_witness"), "control_cone_grade": ctrl["checks"]["cone"],
            "control_Q": ctrl.get("Q"), "control_det_N": ctrl.get("det_N"), "control_p": ctrl.get("p"),
            "control_algebra_grade": ctrl.get("inherited_control_algebra_grade"),
            "decision_row_present": "D11\tMatch the inherited DKMMR control" in dec,
            "control_scope_inherited": (ctrl.get("cone_witness") is None and ctrl["checks"]["cone"] == "OPEN"
                                        and "24G had explicitly left that witness OPEN" in dec)}


def ledger_and_d15():
    rows = list(csv.DictReader(io.StringIO(show(TRACK, "compute.tsv")), delimiter="\t"))
    cpu = sum(float(r["cpu_seconds"]) for r in rows)
    killed = [r for r in rows if r["job"] == "pytest" and r["exit_code"] == "-15"]
    dec = show(TRACK, "decisions.tsv")
    return ({"rows": len(rows), "cpu_seconds": round(cpu, 3), "core_hours": round(cpu / 3600, 4)},
            {"decision_row_present": "D15\tSerialize validation jobs" in dec,
             "overlap_seconds": float(killed[0]["elapsed_seconds"]) if killed else 0.0,
             "killed_pytest_cpu_seconds": float(killed[0]["cpu_seconds"]) if killed else 0.0})


def licence():
    pg = json.loads(show(TRACK, "inputs/period_geometry.json"))
    src = show(TRACK, "sources.tsv")
    return {"dkmmr_derived_block_committed": "dkmmr" in pg, "dkmmr_block_keys": sorted(pg.get("dkmmr", {})),
            "mmns_licence_recorded": "Apache-2.0" in src, "apache_licence_copy_in_folder": f"{FOLDER}/LICENSE" in tree(TRACK),
            "raw_archives_committed": any(n.endswith((".p", ".tar.gz")) for n in tree(TRACK))}


def run_track():
    cache = os.environ.get("X24K_CACHE")
    if not cache:
        raise RuntimeError("set X24K_CACHE to the scratch download cache")
    out = {}
    with tempfile.TemporaryDirectory(dir=cache, prefix="rerun24k_") as tmp:
        blob = git("archive", TRACK, "--", FOLDER, text=False)
        with tarfile.open(fileobj=io.BytesIO(blob)) as tar:
            tar.extractall(tmp, filter="data")
        root = Path(tmp) / FOLDER
        env = os.environ | ENV
        res = subprocess.run([sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q"],
                             cwd=root, env=env, capture_output=True, text=True)
        tail = res.stdout.strip().splitlines()[-1]
        count = lambda word: int(m.group(1)) if (m := re.search(rf"(\d+) {word}", tail)) else 0
        out["pytest"] = {"exit_code": res.returncode, "passed": count("passed"), "failed": count("failed"),
                         "skipped": count("skipped"), "warnings": count("warning")}
        res = subprocess.run([sys.executable, "-B", "lean_verify.py"], cwd=root, env=env, capture_output=True, text=True)
        status = json.loads((root / "lean_status.json").read_text())
        out["lean"] = {"exit_code": res.returncode, "theorems": len(status["theorems"]), "warnings": status["warnings"],
                       "sorry": status["sorry"], "axioms": status["axioms"],
                       "mutations": len(status["mutations"]),
                       "mutations_rejected": sum(1 for m in status["mutations"] if m["rejected"])}
        res = subprocess.run([sys.executable, "-B", "reproduce.py"], cwd=root, env=env, capture_output=True, text=True)
        compared = {}
        for name in sorted(tree(TRACK)):
            rel = name[len(FOLDER) + 1:]
            if rel.endswith((".json", ".md", ".tsv", ".png", ".pdf", ".lean")):
                compared[rel] = (root / rel).read_bytes() == show(TRACK, rel, text=False)
        out["reproduce"] = {"exit_code": res.returncode, "files_compared": len(compared),
                            "differing": sorted(k for k, v in compared.items() if not v),
                            "byte_identical": all(compared.values())}
        fonts = set()
        for pdf in sorted((root / "figures").glob("*.pdf")):
            lines = subprocess.run([PDFFONTS, str(pdf)], capture_output=True, text=True).stdout.splitlines()[2:]
            fonts |= {ln.split()[0].split("+")[-1] for ln in lines if ln.strip()}
        out["figure_fonts"] = sorted(fonts)
        out["figures_arial_only"] = bool(fonts) and fonts <= {"ArialMT", "Arial-BoldMT"}
    return out


def main(out_path="outputs/track_rerun.json"):
    gate = guard_x.gate()
    cpu0, wall0 = guard_x.cpu_seconds(), time.time()
    rec = run_track()
    led, d15 = ledger_and_d15()
    rec.update({"track_commit": TRACK, "d12": d12(), "d11": d11(), "track_ledger": led, "d15": d15,
                "licence": licence()})
    with open(out_path, "w") as handle:
        json.dump(rec, handle, indent=1, sort_keys=True, allow_nan=False)
        handle.write("\n")
    guard_x.ledger("rerun_x", cpu0, wall0, "24K pytest, Lean and reproduce rerun (child CPU included)")
    return rec


if __name__ == "__main__":
    print(json.dumps(main(), indent=1)[:3000])
