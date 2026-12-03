"""Audit X17E probe 7: hygiene of Track 17E from a clean extraction of 582dc8e.

Runs 17E's own pytest suite (which includes its Lean check and four live Lean
mutations) on a `git archive` extraction, then applies five single-field JSON
mutations, one per copy of the tree, and records whether 17E's suite rejects each.
Also checks commit ancestry, the frozen handoff, the byte-identical mirror, the
figure fonts, strict JSON, control characters and the banned token.

Usage: python3 hygiene_audit.py [scratch_dir]
Executing 17E's code is allowed: 582dc8e does not descend from the quarantined
commits (checked below before anything is run).
"""

import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
REPO = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=HERE, text=True).strip())
T17E = "582dc8e8c4a9710f978e8d54160fccd67a3a412c"
FROZEN = "37eb226"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
QUARANTINED = ("c3c4dca", "a0a5f68", "417c8be")
FOLDER = "exploratory/wave17_track17e_wall_principle"
MIRROR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave17-track17e-wall-principle-2026-12-03")
PDFFONTS = "/opt/homebrew/bin/pdffonts"
ENV = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
           TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")
TOKEN = bytes([111, 114, 120])


def set_path(doc, keys, fn):
    node = doc
    for key in keys[:-1]:
        node = node[key]
    node[keys[-1]] = fn(node[keys[-1]])


MUTATIONS = [
    # (name, file, list of (key path, transform)), expectation is recorded, not assumed
    ("handoff_row17_gain_margin", "wall_principle_handoff.json",
     [(("rows", 17, "gain_margin"), lambda v: v + 1e-9)]),
    ("finite_bath_recurrence_s", "finite_bath_results.json",
     [(("events", "GW190519_153544", "recurrence_s"), lambda v: v * 1.001)]),
    ("lean_theorem_count", "lean_results.json",
     [(("theorems",), lambda v: v + 1)]),
    ("winding_h0p05_count_both_methods", "winding_results.json",
     [(("events", "GW150914", "by_offset", 0, "counts", 2, "numerical_winding"), lambda v: v + 1),
      (("events", "GW150914", "by_offset", 0, "counts", 2, "alt_winding"), lambda v: v + 1)]),
    ("principle_entropy_loop_gain", "principle_results.json",
     [(("GW150914", "2,2", "max_loop_entropy_example"), lambda v: 0.05)]),
]


def git(*args):
    return subprocess.run(["git", *args], cwd=REPO, capture_output=True, text=True)


def extract(dest):
    dest.mkdir(parents=True)
    archive = subprocess.run(["git", "archive", T17E, FOLDER], cwd=REPO, capture_output=True, check=True)
    subprocess.run(["tar", "-x", "-C", str(dest)], input=archive.stdout, check=True)
    return dest / FOLDER


def pytest(folder, stop_first=False):
    cmd = [sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v", "test_track17e.py"]
    if stop_first:
        cmd.insert(-1, "-x")
    run = subprocess.run(cmd, cwd=folder, env=ENV, capture_output=True, text=True)
    summary = run.stdout.strip().splitlines()[-1]
    counts = {key: int(n) for n, key in re.findall(r"(\d+) (passed|failed|skipped|warnings?|errors?)", summary)}
    failed = re.findall(r"^(test_track17e\.py::\S+) FAILED", run.stdout, re.MULTILINE)
    return {"returncode": run.returncode, "summary": summary, "counts": counts, "failed_tests": failed}


def strict_load(path):
    def unique(pairs):
        keys = [k for k, _ in pairs]
        if len(set(keys)) != len(keys):
            raise ValueError("duplicate key")
        return dict(pairs)

    def reject(token):
        raise ValueError(token)

    return json.loads(path.read_text(), parse_constant=reject, object_pairs_hook=unique)


def static_checks(folder):
    files = [p for p in folder.rglob("*") if p.is_file()]
    control = {}
    for p in files:
        if p.suffix in {".md", ".py", ".json", ".tsv", ".lean", ".txt"}:
            bad = [b for b in p.read_bytes() if b < 32 and b not in (9, 10)]
            if bad:
                control[str(p.relative_to(folder))] = len(bad)
    token_hits = [str(p.relative_to(folder)) for p in files
                  if TOKEN in p.read_bytes().lower() or TOKEN in str(p.relative_to(folder)).lower().encode()]
    json_ok = {}
    for p in folder.rglob("*.json"):
        try:
            strict_load(p)
            json_ok[str(p.relative_to(folder))] = True
        except ValueError:
            json_ok[str(p.relative_to(folder))] = False
    fonts = subprocess.run([PDFFONTS, str(folder / "winding.pdf")], capture_output=True, text=True).stdout
    font_names = sorted({line.split()[0].split("+")[-1] for line in fonts.splitlines()[2:] if line.strip()})
    return {"control_character_files": control, "banned_token_files": token_hits,
            "strict_json": json_ok, "pdf_fonts": font_names,
            "pdf_fonts_arial_only": bool(font_names) and set(font_names) <= {"ArialMT", "Arial-BoldMT"}}


def main(scratch):
    work = Path(tempfile.mkdtemp(prefix="x17e_hygiene_", dir=scratch))
    out = {"t17e_commit": T17E}
    out["ancestry"] = {
        "base_35f67a9_is_ancestor": git("merge-base", "--is-ancestor", BASE, T17E).returncode == 0,
        "frozen_37eb226_is_ancestor": git("merge-base", "--is-ancestor", FROZEN, T17E).returncode == 0,
        **{f"quarantined_{q}_is_ancestor": git("merge-base", "--is-ancestor", q, T17E).returncode == 0
           for q in QUARANTINED},
    }
    assert out["ancestry"]["base_35f67a9_is_ancestor"]
    assert not any(v for k, v in out["ancestry"].items() if k.startswith("quarantined"))
    frozen_diff = git("diff", "--name-only", FROZEN, T17E, "--", f"{FOLDER}/wall_principle_handoff.json")
    out["handoff_unchanged_since_37eb226"] = frozen_diff.returncode == 0 and frozen_diff.stdout.strip() == ""
    try:
        clean = extract(work / "clean")
        out["clean_extraction_files"] = sorted(str(p.relative_to(clean)) for p in clean.rglob("*") if p.is_file())
        diff = subprocess.run(["diff", "-r", str(clean), str(MIRROR)], capture_output=True, text=True)
        out["mirror_diff_r_returncode"] = diff.returncode
        out["mirror_diff_r_output_lines"] = len(diff.stdout.splitlines())
        out["static"] = static_checks(clean)
        out["baseline_pytest"] = pytest(clean)
        mutations = {}
        for index, (name, filename, edits) in enumerate(MUTATIONS):
            copy = work / f"mut{index}"
            shutil.copytree(clean, copy)
            target = copy / filename
            doc = json.loads(target.read_text())
            for keys, fn in edits:
                set_path(doc, keys, fn)
            target.write_text(json.dumps(doc, indent=2, allow_nan=False) + "\n")
            result = pytest(copy, stop_first=True)
            mutations[name] = {"file": filename, "fields": [list(map(str, k)) for k, _ in edits],
                               "caught": result["returncode"] != 0, "failed_tests": result["failed_tests"]}
            shutil.rmtree(copy)
        out["json_mutations"] = mutations
    finally:
        shutil.rmtree(work)
    return out


if __name__ == "__main__":
    scratch = sys.argv[1] if len(sys.argv) > 1 else None
    result = main(scratch)
    (HERE / "hygiene_results.json").write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")
    print(json.dumps({k: v for k, v in result.items() if k != "clean_extraction_files"}, indent=1))
