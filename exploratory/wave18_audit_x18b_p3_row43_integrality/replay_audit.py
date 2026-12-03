"""Reproduce the upstream package and probe raw-source and handoff mutations."""
import argparse
import json
import re
import subprocess
import sys
import tempfile
import unicodedata
from pathlib import Path

from guard import guarded

HERE = Path(__file__).resolve().parent
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
UPSTREAM = "159077e3595d2048b13b52a5d4e840bd58877148"
SOURCE = "exploratory/wave18_track18b_p3_row43_integrality"
MIRROR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
              "wave18-track18b-p3-row43-integrality-2026-12-03")
QUARANTINED = ("c3c4dca", "a0a5f68", "417c8be")
PYTEST = ["pytest", "-p", "no:cacheprovider", "-W", "error", "-v", "test_track18b.py"]


def git(*args):
    return subprocess.check_output(["git", *args], cwd=HERE.parents[1])


def ancestry(ref):
    values = {}
    for commit in (BASE, *QUARANTINED):
        exit_code = subprocess.run(["git", "merge-base", "--is-ancestor", commit, ref], cwd=HERE).returncode
        assert exit_code == (0 if commit == BASE else 1), (commit, ref, exit_code)
        values[commit] = exit_code
    return values


def source_files():
    files = git("ls-tree", "-r", "--full-tree", "--name-only", f"{UPSTREAM}:{SOURCE}").decode().splitlines()
    assert len(files) == 73, files
    return {f: git("show", f"{UPSTREAM}:{SOURCE}/{f}") for f in files}


def controls(files):
    return {
        f: [f"U+{ord(c):04X}" for c in sorted(set(b.decode())) if unicodedata.category(c) == "Cc" and c not in "\t\n"]
        for f, b in files.items() if Path(f).suffix not in {".pdf", ".png"}
    }


def remove_timing(value):
    if isinstance(value, dict):
        return {k: remove_timing(v) for k, v in value.items() if k not in {"seconds", "runtime_s"}}
    if isinstance(value, list):
        return [remove_timing(v) for v in value]
    return value


def upstream_replay(work, existing):
    if existing:
        baseline = (HERE/".upstream-pytest.log").read_text()
        stages = (HERE/".upstream-reproduce.log").read_text()
    else:
        archive = git("archive", f"{UPSTREAM}:{SOURCE}")
        subprocess.run(["tar", "-xf", "-"], input=archive, check=True, cwd=work)
        original = guarded(PYTEST, cwd=work, text=True, capture_output=True, check=True)
        baseline = original.stdout + original.stderr
        pipeline = guarded([sys.executable, "reproduce.py"], cwd=work, text=True, capture_output=True, check=True)
        stages = pipeline.stdout + pipeline.stderr
    assert "27 passed" in baseline
    stage_matches = re.findall(r"^([a-z_0-9]+)\s+exit (\d+)", stages, flags=re.M)
    assert len(stage_matches) == 22 and all(v == "0" for _, v in stage_matches), stage_matches
    return baseline, [k for k, _ in stage_matches]


def mutate(work, file, selector, new_value, test):
    path = work/file
    original = path.read_bytes()
    content = json.loads(original)
    entry = content
    for key in selector[:-1]:
        entry = entry[key]
    old = entry[selector[-1]]
    entry[selector[-1]] = new_value
    try:
        path.write_text(json.dumps(content, allow_nan=False))
        measured = guarded([*PYTEST[:-1], f"{PYTEST[-1]}::{test}"], cwd=work, text=True, capture_output=True)
    finally:
        path.write_bytes(original)
    status = measured.stdout + measured.stderr
    assert measured.returncode in (0, 1), status
    return {"file": file, "field": selector, "old": old, "new": new_value,
            "test": test, "failed_as_expected": measured.returncode == 1,
            "status_line": [line.strip() for line in status.splitlines() if "passed in" in line or "failed in" in line][-1]}


def verify(work, existing):
    files = source_files()
    upstream_refs = ancestry(UPSTREAM)
    local_refs = ancestry("HEAD")
    baseline, stages = upstream_replay(work, existing)
    mirror_files = {str(f.relative_to(MIRROR)) for f in MIRROR.rglob("*") if f.is_file()}
    mirror_identical = mirror_files == set(files) and all((MIRROR/f).read_bytes() == b for f, b in files.items())
    changed_json = sorted(k for k, v in files.items() if k.endswith(".json") and (work/k).read_bytes() != v)
    changed_without_timing = [k for k in changed_json
                              if remove_timing(json.loads(files[k])) != remove_timing(json.loads((work/k).read_bytes()))]
    clean_lean = (work/"logs/lean_main.log").read_text()
    lean_src = (work/"Track18B.lean").read_text()
    lean_proofs = re.findall(r"^theorem (\w+)", lean_src, flags=re.M)
    axioms = sorted({a.strip() for block in re.findall(r"depends on axioms: \[([^\]]+)\]", clean_lean)
                     for a in block.split(",")})
    lean_mutations = json.loads((work/"lean_mutations.json").read_text())
    handoff = "track18b_handoff.json"
    handoff_test = "test_handoff_matches_fresh_build"
    mutations = [
        mutate(work, handoff, ["row43", "obstruction", "x_S"], "4", handoff_test),
        mutate(work, handoff, ["row43", "smith_L", 9], 145, handoff_test),
        mutate(work, handoff, ["row43", "N_D3"], "44", handoff_test),
        mutate(work, "geometry43.json", ["surfaces", "E1s_section", "x_S"], "4", "test_handoff_matches_fresh_build"),
        mutate(work, "geometry43.json", ["smith_sage", 9], 145, "test_row43_invariants"),
        mutate(work, "geometry43.json", ["N_D3"], "44", "test_unique_flux_and_tadpole"),
    ]
    independent_x_test = mutate(work, "geometry43.json", ["surfaces", "E1s_section", "x_S"],
                                "4", "test_obstruction_pairing_recomputed")
    # A coordinated raw-source-plus-handoff mutation checks that regenerating
    # the handoff is not itself an independent assertion about the science.
    paired = [work/"geometry43.json", work/handoff]
    originals = [p.read_bytes() for p in paired]
    try:
        geo, rec = map(json.loads, originals)
        geo["surfaces"]["E1s_section"]["x_S"] = "4"
        rec["row43"]["obstruction"]["x_S"] = "4"
        for path, value in zip(paired, (geo, rec)):
            path.write_text(json.dumps(value, allow_nan=False))
        result = guarded([*PYTEST[:-1], f"{PYTEST[-1]}::{handoff_test}"], cwd=work, text=True, capture_output=True)
        paired_detected = result.returncode == 1
    finally:
        for path, old in zip(paired, originals):
            path.write_bytes(old)
    return {"upstream": UPSTREAM, "base": BASE, "upstream_ancestry_exit": upstream_refs,
            "audit_ancestry_exit": local_refs, "committed_files": len(files),
            "mirror_byte_identical": mirror_identical,
            "text_control_hits": {f: v for f, v in controls(files).items() if v},
            "pytest": {"passed": 27, "failed": 0, "skipped": 0, "warnings": 0},
            "lean": {"theorems": len(lean_proofs), "version": "4.36.0",
                     "warnings": len(re.findall(r"warning:", clean_lean)),
                     "sorry": len(re.findall(r"\bsorry\b", re.sub(r"--[^\n]*", "", re.sub(r"/-.*?-/", "", lean_src, flags=re.S)))),
                     "axioms": axioms, "live_mutations_killed": sum(m["killed"] for m in lean_mutations["mutations"])},
            "reproduce_stages": stages,
            "changed_json_bytes": changed_json, "changed_json_after_excluding_timing": changed_without_timing,
            "mutations": mutations, "independent_x_test": independent_x_test,
            "paired_x_mutation_detected": paired_detected}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--existing", action="store_true")
    args = parser.parse_args()
    if args.existing:
        result = verify(HERE/".replay", True)
    else:
        with tempfile.TemporaryDirectory(prefix=".upstream-", dir=HERE) as tmp:
            result = verify(Path(tmp), False)
    (HERE/"upstream_replay.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
