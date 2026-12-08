"""Finalize the lane: record every deliverable from a live run, evaluate the verdict, mirror the folder.

    python finalize.py --mirror DIR

  1. lean_verify.py: build, axiom audit and mutations          -> D.lean_clean, D.lean_mutations_killed
  2. make_figures.py --check and the visual-inspection record   -> D.figures_ok
  3. design_gate.json and verdict.py equal the freeze commit    -> D.frozen_gate_unchanged
  4. build_verdict_inputs.py (a first pass, so the tests see a current record)
  5. reproduce.py --check                                       -> D.reproduce_check_pass
  6. pytest -W error: 0 failed, errors, warnings and skipped    -> D.pytest_clean
  7. hygiene and remote-compute scans                           -> D.hygiene_clean, D.zero_remote_compute
  8. copy the lane to DIR and compare byte for byte             -> D.mirror_identical
  9. write results/deliverables.json, rebuild the verdict, copy and compare again.
DIR comes from the command line and is never written into the lane.
"""
from __future__ import annotations

import filecmp
import hashlib
import re
import shutil
import subprocess
import sys
from pathlib import Path

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))
sys.dont_write_bytecode = True

import hygiene as H  # noqa: E402
import reproduce as R  # noqa: E402
import verdict as V  # noqa: E402

RESULTS = LANE / "results"


def run(cmd: list[str]) -> tuple[int, str]:
    p = subprocess.run(cmd, cwd=LANE, env=R.env(), capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def lean_step() -> dict[str, bool]:
    rc, out = run([sys.executable, "-B", "lean_verify.py"])
    rec = V.load_strict_json(RESULTS / "lean_verify.json")
    print(out.strip().splitlines()[0] if out.strip() else "lean_verify: no output")
    return {k: v is True and rc == 0 for k, v in rec["deliverables"].items()}


def figures_step() -> bool:
    rc, _ = run([sys.executable, "-B", "make_figures.py", "--check"])
    rec = V.load_strict_json(RESULTS / "figures.json")
    insp = V.load_strict_json(RESULTS / "figure_inspection.json")
    inspected = insp["visually_inspected"] is True and all(
        hashlib.sha256((LANE / rel).read_bytes()).hexdigest() == e["sha256"] for rel, e in insp["files"].items())
    pngs = {r for r in rec["files"] if r.endswith(".png")}
    return rc == 0 and all(rec["checks"].values()) and inspected and set(insp["files"]) == pngs


def pytest_step() -> tuple[bool, dict[str, int]]:
    rc, out = run([sys.executable, "-B", "-m", "pytest", "-W", "error", "-p", "no:cacheprovider", "-q", "tests"])
    tail = out.strip().splitlines()[-1] if out.strip() else ""
    counts = {k: 0 for k in ("passed", "failed", "errors", "skipped", "warnings")}
    for n, word in re.findall(r"(\d+) (passed|failed|errors?|skipped|warnings?)", tail):
        key = {"error": "errors", "warning": "warnings"}.get(word, word)
        counts[key] = int(n)
    print(f"pytest: {tail}")
    ok = rc == 0 and counts["passed"] > 0 and not any(counts[k] for k in ("failed", "errors", "skipped", "warnings"))
    return ok, counts


def mirror(dest: Path) -> tuple[bool, int]:
    files = H.lane_files(LANE)
    if len(files) < 20 or not (LANE / "report.md").exists():
        raise RuntimeError("lane looks empty; refusing to mirror")
    dest.mkdir(parents=True, exist_ok=True)
    wanted = {f.relative_to(LANE) for f in files}
    for p in sorted(dest.rglob("*"), reverse=True):
        rel = p.relative_to(dest)
        if p.is_file() and rel not in wanted:
            p.unlink()
        elif p.is_dir() and not any(p.iterdir()):
            p.rmdir()
    for rel in sorted(wanted):
        (dest / rel).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(LANE / rel, dest / rel)
    same = all(filecmp.cmp(LANE / rel, dest / rel, shallow=False) for rel in wanted)
    extra = {p.relative_to(dest) for p in dest.rglob("*") if p.is_file()} - wanted
    diff = subprocess.run(["diff", "-r", str(LANE), str(dest)], capture_output=True, text=True)
    return same and not extra and diff.returncode == 0 and diff.stdout == "", len(wanted)


def main(argv: list[str]) -> int:
    if "--mirror" not in argv:
        sys.stderr.write(__doc__)
        return 2
    dest = Path(argv[argv.index("--mirror") + 1]).resolve()
    gate = V.load_strict_json(LANE / "design_gate.json")
    if dest.name != gate["mirror_slug"]:
        raise SystemExit(f"mirror folder must be named {gate['mirror_slug']}")
    d: dict[str, bool] = {}
    d.update(lean_step())
    d["D.figures_ok"] = figures_step()
    d["D.frozen_gate_unchanged"] = all(R.check_frozen().values())
    run([sys.executable, "-B", "build_verdict_inputs.py"])
    rc, out = run([sys.executable, "-B", "reproduce.py", "--check"])
    d["D.reproduce_check_pass"] = rc == 0
    print(out.strip().splitlines()[-1])
    d["D.pytest_clean"], counts = pytest_step()
    found = H.scan(LANE)
    remote = H.remote_compute_imports(LANE)
    d["D.hygiene_clean"] = H.clean(found)
    d["D.zero_remote_compute"] = remote == []
    d["D.mirror_identical"], n_files = mirror(dest)
    lean = V.load_strict_json(RESULTS / "lean_verify.json")
    doc = {
        "deliverables": {k: d[k] for k in gate["deliverables"]},
        "evidence": {
            "pytest": counts,
            "lean": {"theorems": lean["theorems"], "axiom_free_theorems": lean["axiom_free_theorems"],
                     "axioms_used": lean["axioms_used"], "mutants_killed": lean["mutants_killed"],
                     "mutants": len(lean["mutations"])},
            "reproduce_check": "reproduce.py --check exit 0" if d["D.reproduce_check_pass"] else "failed",
            "hygiene_findings": {k: len(v) for k, v in found.items()},
            "remote_compute_imports": remote,
            "compute": "local CPU only, single-threaded; no remote, GPU or cloud job",
            "mirror": {"slug": gate["mirror_slug"], "files": n_files},
        },
    }
    (RESULTS / "deliverables.json").write_text(V.dump_strict_json(doc), encoding="utf-8")
    rc, out = run([sys.executable, "-B", "build_verdict_inputs.py"])
    print(out.strip())
    final_found = H.scan(LANE)
    again, _ = mirror(dest)
    ok = again and H.clean(final_found) and all(d.values())
    print(f"deliverables: {d}")
    print(f"mirror identical after the final write: {again}; final hygiene clean: {H.clean(final_found)}")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
