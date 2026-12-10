"""W50-XCINF-EIKONAL verifier.

  python reproduce.py --check          fast replay (a few minutes):
      1. the Task-0 files (design_gate.json, verdict.py, tests/test_gate.py) equal the freeze commit bytes;
      2. every Spark payload re-hashes to the run ledger (harvest.py --verify);
      3. analysis.py --check recomputes evidence.json, analysis_details.json and verdict.json byte for byte,
         running the frozen reducer in an isolated child;
      4. repair_sets.py --check rebuilds F0-F123 and re-runs the unchanged W49 verdict.py in an isolated
         child inside a fresh clone at the audited merge commit;
      5. lean_check.py --check recompiles the Lean certificate and re-kills every mutant;
      6. hygiene.py (token, host paths, RFC 8259 JSON, Arial-only PDFs, 300-dpi PNGs);
      7. integrity.json matches every file of this folder;
      8. the lane and its mirror are byte-identical when both are present in the checkout;
      9. pytest -W error -p no:cacheprovider on tests/.
  python reproduce.py --check --full   also re-runs the local P1 rebuild (about 15 minutes), the live AMD-01
                                       scoring, the W48 control, the alpha = 2.5 boundary follow-up and the
                                       figures, each with --check (the figure bytes depend on the matplotlib
                                       version and the installed Arial files).
  python reproduce.py --manifest       rewrite integrity.json.
Run it from any directory; every path is resolved from this file.
"""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DESIGN = json.loads((HERE / "design_gate.json").read_text())
FREEZE = "ccbb33ecafa41fa7b3a7240327b67898fac14045"
TASK0 = ("design_gate.json", "verdict.py", "tests/test_gate.py")
MANIFEST = HERE / "integrity.json"
SKIP_NAMES = {"__pycache__", ".pytest_cache"}
ENV = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
           PYTHONDONTWRITEBYTECODE="1", ELAN_OFFLINE="1")


def lane_files(root):
    out = []
    for p in sorted(root.rglob("*")):
        if p.is_file() and not any(part in SKIP_NAMES for part in p.relative_to(root).parts):
            out.append(p)
    return out


def manifest_record(root):
    return {p.relative_to(root).as_posix(): {"sha256": sha256(p.read_bytes()).hexdigest(), "bytes": p.stat().st_size}
            for p in lane_files(root) if p.relative_to(root).as_posix() != MANIFEST.name}


def write_manifest():
    MANIFEST.write_text(json.dumps({"files": manifest_record(HERE)}, indent=1, sort_keys=True) + "\n")


def child(label, args, results):
    p = subprocess.run([sys.executable, "-I", "-B", *args], cwd=str(HERE), env=ENV, capture_output=True, text=True)
    ok = p.returncode == 0
    tail = (p.stdout.strip().splitlines() or [""])[-1][:200]
    results.append((label, ok, tail if ok else (p.stderr.strip() or p.stdout.strip())[-1500:]))
    return ok


def task0_ok():
    bad = []
    for name in TASK0:
        frozen = subprocess.run(["git", "-C", str(REPO), "show", f"{FREEZE}:{DESIGN['lane']}/{name}"],
                                capture_output=True).stdout
        if not frozen or (HERE / name).read_bytes() != frozen:
            bad.append(name)
    return not bad, bad


def mirror_ok():
    lane, mirror = REPO / DESIGN["lane"], REPO / DESIGN["mirror"]
    if not (lane.is_dir() and mirror.is_dir()):
        return True, "mirror or lane not present in this checkout (skipped)"
    a, b = manifest_record(lane), manifest_record(mirror)
    a_manifest = (lane / MANIFEST.name).read_bytes() if (lane / MANIFEST.name).is_file() else None
    b_manifest = (mirror / MANIFEST.name).read_bytes() if (mirror / MANIFEST.name).is_file() else None
    same = a == b and a_manifest == b_manifest
    return same, f"{len(a)} files identical" if same else "lane and mirror differ"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--manifest", action="store_true")
    a = ap.parse_args()
    if a.manifest:
        write_manifest()
        print(f"integrity.json: {len(manifest_record(HERE))} files")
        return
    if not a.check:
        ap.error("pass --check (or --manifest)")

    results = []
    ok, bad = task0_ok()
    results.append(("task0 freeze bytes", ok, "identical to " + FREEZE[:8] if ok else f"changed: {bad}"))
    child("spark payload hashes", ["harvest.py", "--verify"], results)
    child("analysis --check", ["analysis.py", "--check"], results)
    child("repair sets --check", ["repair_sets.py", "--check"], results)
    child("lean --check", ["lean_check.py", "--check"], results)
    child("hygiene", ["hygiene.py"], results)
    if a.full:
        child("P1 rebuild --check", ["p1_rebuild.py", "--check"], results)
        child("P1 AMD-01 --check", ["p1_amd01.py", "--check"], results)
        child("W48 control --check", ["w48_control.py", "--check"], results)
        child("boundary follow-up --check", ["boundary_diag.py", "--check"], results)
        child("figures --check", ["figures.py", "--check"], results)
    recorded = json.loads(MANIFEST.read_text())["files"] if MANIFEST.is_file() else None
    live = manifest_record(HERE)
    results.append(("integrity manifest", recorded == live,
                    f"{len(live)} files" if recorded == live else "integrity.json differs from the folder"))
    ok, note = mirror_ok()
    results.append(("mirror identity", ok, note))
    child("pytest", ["-m", "pytest", "-W", "error", "-p", "no:cacheprovider", "-q", "tests"], results)

    width = max(len(r[0]) for r in results)
    for label, ok, note in results:
        print(f"{'PASS' if ok else 'FAIL'}  {label.ljust(width)}  {note}")
    verdict = json.loads((HERE / "results" / "verdict.json").read_text())["verdict"]
    passed = all(r[1] for r in results)
    print(f"{'ALL CHECKS PASS' if passed else 'CHECKS FAILED'}; frozen audit verdict {verdict}")
    sys.exit(0 if passed else 1)


if __name__ == "__main__":
    main()
