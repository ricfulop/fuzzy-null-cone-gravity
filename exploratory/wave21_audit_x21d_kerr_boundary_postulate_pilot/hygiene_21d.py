"""Probe 7: hygiene of the audited 21D deliverable.

Usage: python3 -B hygiene_21d.py <scratch_dir>
<scratch_dir> must hold a throwaway clone at 66f69d9 in clone21d/. The script
re-extracts 66f69d9 with git archive, reruns 21D's reproduce.py there, mutates
three handoff/screen fields in the clone and runs 21D's tests after each,
restores the bytes, compiles Freeze21D.lean with 21D's three live mutations,
and checks ancestry, the 21D mirror, control bytes and the absence of strain inputs. Output: hygiene_21d.json in this folder.
"""

import json
import os
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULTS = "66f69d9fe779cd58a206de319a5c539edddf229b"
PREREG = "ef0db239a3c4f70b442590cbb686d7515d62755a"
MAIN = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
QUARANTINE = ("c3c4dca", "a0a5f68", "417c8be")
REL = "exploratory/wave21_track21d_kerr_boundary_postulate_pilot"
MIRROR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
              "wave21-track21d-kerr-boundary-postulate-pilot-2026-12-03")
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
ENV = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
           PYTHONDONTWRITEBYTECODE="1", ELAN_OFFLINE="1", TORCH_NUM_THREADS="4")


def run(cmd, cwd, check=False):
    return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, env=ENV, check=check)


def top():
    return Path(run(["git", "rev-parse", "--show-toplevel"], HERE, True).stdout.strip())


def is_ancestor(a, b):
    return run(["git", "merge-base", "--is-ancestor", a, b], top()).returncode == 0


def pytest_summary(folder):
    out = run([sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q"], folder)
    last = [ln for ln in out.stdout.splitlines() if re.search(r"\d+ (passed|failed)", ln)]
    summary = re.sub(r" in [0-9.]+s.*", "", last[-1]).strip("= ") if last else "no summary"
    return out.returncode, summary


def mutate_and_test(clone, rel_file, old, new):
    path = clone / REL / rel_file
    original = path.read_bytes()
    text = original.decode("utf-8")
    assert text.count(old) >= 1, (rel_file, old)
    path.write_bytes(text.replace(old, new, 1).encode("utf-8"))
    try:
        code, summary = pytest_summary(clone / REL)
    finally:
        path.write_bytes(original)
    clean = run(["git", "status", "--porcelain"], clone).stdout.strip() == ""
    return {"file": rel_file, "mutation": f"{old} -> {new}", "pytest_exit": code,
            "summary": summary, "caught": code != 0, "restored_clean": clean}


def control_bytes(path):
    data = path.read_bytes()
    return sum(1 for b in data if (b < 0x20 and b not in (9, 10)) or b == 0x7F)


def main():
    scratch = Path(sys.argv[1]).resolve()
    clone = scratch / "clone21d"
    assert run(["git", "rev-parse", "HEAD"], clone, True).stdout.strip() == RESULTS
    record = {"ancestry": {
        "main_35f67a9_ancestor_of_66f69d9": is_ancestor(MAIN, RESULTS),
        "ef0db23_ancestor_of_66f69d9": is_ancestor(PREREG, RESULTS),
        "main_35f67a9_ancestor_of_audit_HEAD": is_ancestor(MAIN, "HEAD"),
        "quarantined_ancestor_of_66f69d9": {q: is_ancestor(q, RESULTS) for q in QUARANTINE},
        "quarantined_ancestor_of_audit_HEAD": {q: is_ancestor(q, "HEAD") for q in QUARANTINE},
    }}

    # Fresh archive rerun of 21D reproduce.py, byte comparison of its two outputs.
    fresh = scratch / "x21d_fresh_archive"
    fresh.mkdir(exist_ok=True)
    archive = subprocess.run(["git", "archive", RESULTS, REL], cwd=top(), capture_output=True, check=True).stdout
    subprocess.run(["tar", "-x", "-C", str(fresh)], input=archive, check=True)
    folder = fresh / REL
    committed = {n: (folder / n).read_bytes() for n in ("screen_21d.json", "wave22_handoff.json")}
    rerun = run([sys.executable, "-B", "reproduce.py"], folder)
    record["fresh_reproduce"] = {
        "exit": rerun.returncode,
        "byte_identical": {n: (folder / n).read_bytes() == b for n, b in committed.items()},
    }

    # Unmutated suite, then three field mutations.
    code, summary = pytest_summary(clone / REL)
    record["pytest_unmutated"] = {"exit": code, "summary": summary}
    record["mutations"] = [
        mutate_and_test(clone, "wave22_handoff.json", '"verdict": "STOP"', '"verdict": "GO"'),
        mutate_and_test(clone, "wave22_handoff.json",
                        '"outcome": "UNDETERMINED",\n      "members": 50',
                        '"outcome": "FAMILY-PASS",\n      "members": 50'),
        mutate_and_test(clone, "screen_21d.json",
                        '"worst_sampled_signed_loop_margin_numerical": -0.497340577962024',
                        '"worst_sampled_signed_loop_margin_numerical": 0.002659422037976'),
    ]

    # Lean: compile the archived Freeze21D.lean and apply 21D's three live mutations via stdin.
    source = (folder / "Freeze21D.lean").read_text(encoding="utf-8")
    compiled = subprocess.run([LEAN, "--stdin"], input=source, capture_output=True, text=True, env=ENV)
    axioms = re.findall(r"depends on axioms: \[([^]]*)\]", compiled.stdout)
    lean_rec = {
        "exit": compiled.returncode,
        "stderr_empty": compiled.stderr == "",
        "warnings": compiled.stdout.casefold().count("warning"),
        "theorems": len(re.findall(r"^theorem ", source, re.M)),
        "print_axioms_lines": len(compiled.stdout.splitlines()),
        "sorry_or_native_decide_in_source": bool(re.search(r"\bsorry\b|native_decide", source)),
        "axioms_used": sorted({a.strip() for line in axioms for a in line.split(",")}),
        "mutations": [],
    }
    for before, after in (("weakest : Nat := 9991054975", "weakest : Nat := 9991054976"),
                          ("programSlots : Nat := 8", "programSlots : Nat := 7"),
                          ("decide (o = .fixedPass)", "decide (o = .familyPass)")):
        assert source.count(before) == 1, before
        mutated = subprocess.run([LEAN, "--stdin"], input=source.replace(before, after),
                                 capture_output=True, text=True, env=ENV)
        lean_rec["mutations"].append({"mutation": f"{before} -> {after}",
                                      "exit": mutated.returncode,
                                      "breaks": mutated.returncode != 0 and "error" in mutated.stdout})
    record["lean_freeze21d"] = lean_rec

    # Mirror, control bytes (every text file), strain inputs.
    diff = run(["diff", "-r", str(clone / REL), str(MIRROR)], clone)
    record["mirror_diff_r"] = {"exit": diff.returncode, "output": diff.stdout.strip()}
    record["report_control_bytes"] = control_bytes(clone / REL / "report.md")
    texts = [p for p in (clone / REL).rglob("*")
             if p.is_file() and p.suffix in (".md", ".json", ".py", ".tsv", ".lean")]
    record["text_files_scanned"] = len(texts)
    record["text_files_with_control_bytes"] = [p.name for p in texts if control_bytes(p)]
    names = [p.name.lower() for p in (clone / REL).rglob("*") if p.is_file()]
    code_text = "\n".join((clone / REL / n).read_text() for n in ("reproduce.py", "walls.py", "test_21d.py"))
    record["strain"] = {
        "strain_like_files": [n for n in names if n.endswith((".hdf5", ".h5", ".gwf"))],
        "code_mentions_gwosc_or_hdf5": bool(re.search(r"gwosc|hdf5|\.gwf|urlopen|requests", code_text, re.I)),
        "handoff_flag": json.loads((clone / REL / "wave22_handoff.json").read_text())["strain_data_opened"],
    }
    (HERE / "hygiene_21d.json").write_text(json.dumps(record, indent=2, allow_nan=False) + "\n",
                                           encoding="utf-8")
    print(json.dumps(record, indent=1))


if __name__ == "__main__":
    main()
