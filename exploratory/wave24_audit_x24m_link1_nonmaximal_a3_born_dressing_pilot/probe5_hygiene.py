"""Probe 5: rerun 24M's own pytest, Lean check and reproduce.py (read-only and regenerating).

24M's code is executed only as a black box inside a scratch clone detached at the 24M CPU commit
(made by c5_audit.py with `git clone --shared --no-checkout` + `git checkout --detach`); nothing
from 24M is imported here.  Every job goes through meter.run (part "probe5"), one at a time.
After each job the clone must still be clean (`git status --porcelain` empty, no __pycache__):
that is the read-only property.  Logs are kept in results/probe5/.

Usage: python3 -B probe5_hygiene.py --clone <scratch clone root>
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

import common as c
import meter

PYTEST = "/Library/Frameworks/Python.framework/Versions/3.13/bin/pytest"
PDFFONTS = "/opt/homebrew/bin/pdffonts"
MIRROR_24M = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
                  "wave24-track24m-link1-nonmaximal-a3-born-dressing-pilot-2026-12-04")
LOGS = c.RESULTS / "probe5"
ALLOWED_FONTS = {"ArialMT", "Arial-BoldMT"}
# Every committed 24M output and the ledger job that produced it (A15 check).
PRODUCERS = {
    "pilot/checks.json": "pilot_gates", "c5/replay_git.json": "replay_git",
    "c5/replay_archive.json": "replay_archive", "lean/status.json": "lean_and_mutations",
    "figures/replay_policy.png": "figure", "figures/replay_policy.pdf": "figure",
    "results.json": "build_release", "wave24_handoff.json": "build_release",
    "c5/records/24M_adversarial.json": "build_release", "pytest_first.log": "pytest_first",
    "pytest.log": "pytest_release",
}


def git(clone, *args):
    return subprocess.run(["git", *args], cwd=clone, capture_output=True, text=True, check=True).stdout


def clean_state(clone, track):
    return {"porcelain": git(clone, "status", "--porcelain", "--untracked-files=all"),
            "pycache_dirs": sorted(str(p.relative_to(track)) for p in track.rglob("__pycache__"))}


def job(name, command, track, clone):
    log = LOGS / f"{name}.log"
    LOGS.mkdir(parents=True, exist_ok=True)
    with log.open("wb") as fh:
        code = meter.run("probe5", name, command, cwd=track, stdout=fh)
    text = log.read_text()
    state = clean_state(clone, track)
    return {"exit": code, "log": str(log.relative_to(c.ROOT)), "tail": text.splitlines()[-3:],
            "clean_after": state["porcelain"] == "" and not state["pycache_dirs"], "state_after": state}, text


def pytest_counts(text):
    last = [ln for ln in text.splitlines() if ln.startswith("=") and (" passed" in ln or " failed" in ln)][-1]
    counts = {k: 0 for k in ("passed", "failed", "skipped", "warnings", "errors")}
    plural = {"warning": "warnings", "error": "errors"}
    for n, k in re.findall(r"(\d+) (passed|failed|skipped|warnings?|errors?)", last):
        counts[plural.get(k, k)] = int(n)
    return counts


def fonts(pdf):
    out = subprocess.run([PDFFONTS, str(pdf)], capture_output=True, text=True, check=True).stdout
    names = [ln.split()[0] for ln in out.splitlines()[2:] if ln.strip()]
    return sorted({n.split("+", 1)[1] if "+" in n else n for n in names})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--clone", required=True, type=Path)
    args = ap.parse_args()
    clone = args.clone.resolve()
    track = clone / c.DIR_24M
    head = git(clone, "rev-parse", "HEAD").strip()
    assert head == c.C24M["cpu"], head
    before = clean_state(clone, track)
    assert before["porcelain"] == "" and not before["pycache_dirs"], before
    py = [sys.executable, "-B"]
    out = {"clone_head": head, "clean_before": True, "jobs": {}}

    res, text = job("pytest_24m", [PYTEST, "-p", "no:cacheprovider", "-W", "error", "-v"], track, clone)
    res["counts"] = pytest_counts(text)
    out["jobs"]["pytest_24m"] = res

    res, text = job("lean_24m", [*py, "lean_check.py"], track, clone)
    committed = (track / "lean/status.json").read_text()
    res["stdout_equals_committed_status"] = text == committed
    status = json.loads(committed)
    res["committed_status"] = {"theorems": status["theorems"], "warnings": status["warnings"],
                               "sorry": status["sorry"], "axioms": status["axioms"],
                               "mutations_failing": sorted(k for k, v in status["mutations"].items()
                                                           if v["exit"] != 0)}
    out["jobs"]["lean_24m"] = res

    for name, extra in (("reproduce_default", []), ("reproduce_archive_only", ["--archive-only"]),
                        ("reproduce_figures", ["--figures"]),
                        ("reproduce_mirror_figures", ["--mirror", str(MIRROR_24M), "--figures"])):
        res, text = job(name, [*py, "reproduce.py", *extra], track, clone)
        res["success_line"] = "Pilot, C5, Lean, and handoff reproduced" in text
        out["jobs"][name] = res

    out["figure_fonts"] = {p: fonts(track / p) for p in ("figures/replay_policy.pdf",)}
    out["figure_fonts_arial_only"] = all(set(v) <= ALLOWED_FONTS for v in out["figure_fonts"].values())
    png = (track / "figures/replay_policy.png").read_bytes()
    out["figure_png"] = {"sha256": hashlib.sha256(png).hexdigest(),
                         "dpi_chunk_pHYs_300": b"pHYs" in png and _png_dpi(png) == 300}

    ledger = json.loads((track / "cpu_ledger.json").read_text())
    jobs = [r["job"] for r in ledger]
    out["ledger_24m"] = {
        "rows": len(ledger), "total_core_seconds": round(sum(r["core_seconds"] for r in ledger), 6),
        "jobs": jobs,
        "every_output_has_producer_row": all(PRODUCERS[p] in jobs and (track / p).exists() for p in PRODUCERS),
        "missing_producers": sorted(p for p in PRODUCERS if PRODUCERS[p] not in jobs),
        "nonzero_exit_rows": [r["job"] for r in ledger if r["exit"] != 0],
        "max_load_1m": max(r["load_1m"] for r in ledger),
        "max_job_core_seconds": max(r["core_seconds"] for r in ledger),
        "reproduce_default_independent_of_mirror": out["jobs"]["reproduce_default"]["exit"] == 0,
    }
    out["all_pass"] = (out["jobs"]["pytest_24m"]["counts"] == {"passed": 80, "failed": 0, "skipped": 0,
                                                              "warnings": 0, "errors": 0}
                       and all(j["exit"] == 0 and j["clean_after"] for j in out["jobs"].values())
                       and out["jobs"]["lean_24m"]["stdout_equals_committed_status"]
                       and all(out["jobs"][k]["success_line"] for k in out["jobs"] if k.startswith("reproduce"))
                       and out["figure_fonts_arial_only"] and out["ledger_24m"]["every_output_has_producer_row"])
    c.write_json("results/probe5_hygiene.json", out)
    print(json.dumps({k: out[k] for k in ("all_pass", "figure_fonts", "ledger_24m")}, indent=1))


def _png_dpi(png):
    i = png.index(b"pHYs") + 4
    x = int.from_bytes(png[i:i + 4], "big")
    unit = png[i + 8]
    return round(x * 0.0254) if unit == 1 else None


if __name__ == "__main__":
    main()
