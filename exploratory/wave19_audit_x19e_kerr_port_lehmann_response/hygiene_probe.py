"""Audit X19E probe 7: hygiene of 19E from a clean clone (never the audit worktree).

    python3 -B hygiene_probe.py <empty scratch directory>
    python3 -B hygiene_probe.py <same directory> --reproduce [<log of a finished run>]

Clones this repository into the scratch directory and, at 42eb74a and at the follow-up
84b24ac, runs 19E's own pytest (-p no:cacheprovider -W error), scans every text file of
19E's folder for control bytes (gzip members decompressed; DEL included), checks the
banned token, the ancestry rules and that the follow-up touches only report.md and
test_track19e.py, back-tests the follow-up's control-byte test on the 42eb74a report,
mutates handoff fields and one CSV row and records whether 19E's suite catches each,
compiles Freeze.lean, and compares 19E's mirror with the clean 84b24ac tree.
Writes hygiene_19e.json (timings stripped, so reruns are byte-identical).
"""

import copy
import csv
import filecmp
import gzip
import io
import json
import os
import re
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parent.parent
REL = "exploratory/wave19_track19e_kerr_port_lehmann_response"
MAIN = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
FREEZE = "2baf373254d51c4958e98fa063d7e77756984d1b"
RESULTS = "42eb74a65db0345f8bb5551a34200c0c7987fd15"
FOLLOWUP = "84b24aca74345bd61456e142de537f4b0aa74459"
QUARANTINE = ("c3c4dca", "a0a5f68", "417c8be")
MIRROR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
              "wave19-track19e-kerr-port-lehmann-response-2026-12-03")
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
TOKEN = bytes((111, 114, 120))
ENV = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
       "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1",
       "PATH": os.environ.get("PATH", "/usr/bin:/bin"), "HOME": str(Path.home())}


def git(clone, *args, text=True):
    return subprocess.check_output(["git", "-C", str(clone), *args], text=text)


def pytest(folder, select=None):
    cmd = [sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q",
           "test_track19e.py"]
    if select:
        cmd += ["-k", select]
    r = subprocess.run(cmd, cwd=folder, capture_output=True, text=True, env=ENV)
    last = r.stdout.strip().splitlines()[-1]
    summary = re.sub(r" in [0-9.]+s", "", last).strip("= ")
    return {"exit": r.returncode, "summary": summary}


def control_scan(clone, commit):
    names = [n for n in git(clone, "ls-tree", "-r", "--name-only", commit, "--", REL).split("\n") if n]
    hits = {}
    for n in names:
        if n.endswith((".png", ".pdf")):
            continue
        raw = git(clone, "show", f"{commit}:{n}", text=False)
        if n.endswith(".gz"):
            raw = gzip.decompress(raw)
        bad = [i for i, b in enumerate(raw) if (b < 32 and b not in (9, 10, 13)) or b == 127]
        if bad:
            hits[n.rsplit("/", 1)[-1]] = {"count": len(bad), "offsets": bad[:8],
                                          "bytes": sorted({hex(raw[i]) for i in bad})}
    return {"files_scanned": len(names), "files_with_control_bytes": hits}


def token_scan(clone, commit):
    names = [n for n in git(clone, "ls-tree", "-r", "--name-only", commit, "--", REL).split("\n") if n]
    hits = 0
    for n in names:
        raw = git(clone, "show", f"{commit}:{n}", text=False)
        if n.endswith(".gz"):
            raw = gzip.decompress(raw)
        hits += TOKEN in raw.lower() or TOKEN in n.lower().encode()
    messages = git(clone, "log", f"{MAIN}..{commit}", "--format=%B", text=False).lower()
    return {"file_hits": hits, "commit_message_hits": messages.count(TOKEN)}


def mutations(clone, folder):
    original = {name: git(clone, "show", f"{FOLLOWUP}:{REL}/{name}", text=False)
                for name in ("wave20_handoff.json", "response.csv")}

    def handoff(fn):
        h = json.loads(original["wave20_handoff.json"])
        fn(h)
        (folder / "wave20_handoff.json").write_text(json.dumps(h, indent=2, sort_keys=True,
                                                               allow_nan=False) + "\n")
        try:
            return pytest(folder)
        finally:
            (folder / "wave20_handoff.json").write_bytes(original["wave20_handoff.json"])

    def row(index, field, factor):
        rows = list(csv.DictReader(io.StringIO(original["response.csv"].decode())))
        rows[index][field] = repr(float(rows[index][field]) * factor)
        out = io.StringIO()
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        (folder / "response.csv").write_text(out.getvalue())
        try:
            return pytest(folder)
        finally:
            (folder / "response.csv").write_bytes(original["response.csv"])

    def scale(path, factor=None, delta=None):
        def fn(h):
            parent = h
            for key in path[:-1]:
                parent = parent[key]
            value = parent[path[-1]]
            parent[path[-1]] = value * factor if factor is not None else value + delta
        return fn

    cases = {
        "null handoff rewrite (control)": lambda: handoff(lambda h: None),
        "response.all_exact_finite_g_absorption_upper_max x10":
            lambda: handoff(scale(("response", "all_exact_finite_g_absorption_upper_max"), factor=10)),
        "response.min_exact_finite_g_witness_gain_lower -1e-7":
            lambda: handoff(scale(("response", "min_exact_finite_g_witness_gain_lower"), delta=-1e-7)),
        "edge_cutoff_cost[-1].edge +1e-9":
            lambda: handoff(scale(("edge_cutoff_cost", -1, "edge"), delta=1e-9)),
        "verdict OPEN -> RETIRE": lambda: handoff(lambda h: h.__setitem__("verdict", "RETIRE")),
        "null csv rewrite (control)": lambda: row(5000, "dissipative_peak", 1.0),
        "response.csv row 5000 dissipative_peak x1.5": lambda: row(5000, "dissipative_peak", 1.5),
    }
    out = {}
    for name, fn in cases.items():
        res = fn()
        out[name] = {**res, "caught": res["exit"] != 0}
    return out


def main(scratch):
    scratch = Path(scratch)
    clone = scratch / "clone19e"
    if not clone.exists():
        subprocess.check_call(["git", "clone", "-q", "--no-checkout", str(REPO), str(clone)])
    folder = clone / REL
    result = {"clone": "fresh git clone of the repository, detached checkouts, no worktree reuse"}
    result["ancestry"] = {
        "freeze_parent_is_main": git(clone, "rev-parse", FREEZE + "^").strip() == MAIN,
        "results_parent_is_freeze": git(clone, "rev-parse", RESULTS + "^").strip() == FREEZE,
        "followup_parent_is_results": git(clone, "rev-parse", FOLLOWUP + "^").strip() == RESULTS,
        "quarantined_ancestors": [q for q in QUARANTINE if subprocess.run(
            ["git", "-C", str(clone), "merge-base", "--is-ancestor", q, FOLLOWUP],
            capture_output=True).returncode == 0],
    }
    result["freeze_files"] = sorted(git(clone, "diff", "--name-only", MAIN, FREEZE).split())
    after = git(clone, "diff", "--name-status", FREEZE, FOLLOWUP).split("\n")
    result["frozen_files_modified_after_freeze"] = sorted(
        line.split("\t")[1] for line in after if line and not line.startswith("A"))
    result["followup_changed_paths"] = sorted(git(clone, "diff", "--name-only", RESULTS, FOLLOWUP).split())
    result["followup_numstat"] = git(clone, "diff", "--numstat", RESULTS, FOLLOWUP).strip().split("\n")
    report_diff = git(clone, "diff", "-U0", RESULTS, FOLLOWUP, "--", f"{REL}/report.md", text=False)
    lines = report_diff.split(b"\n")
    result["followup_report_diff_backspaces"] = {
        "removed": sum(x.count(b"\x08") for x in lines if x.startswith(b"-") and not x.startswith(b"---")),
        "added": sum(x.count(b"\x08") for x in lines if x.startswith(b"+") and not x.startswith(b"+++")),
        "lines_changed": sum(1 for x in lines if x.startswith(b"-") and not x.startswith(b"---"))}
    result["control_bytes"] = {c[:7]: control_scan(clone, c) for c in (FREEZE, RESULTS, FOLLOWUP)}
    result["banned_token"] = token_scan(clone, FOLLOWUP)
    suites = {}
    for commit in (RESULTS, FOLLOWUP):
        git(clone, "checkout", "-q", "--detach", commit)
        suites[commit[:7]] = pytest(folder)
    result["pytest_19e"] = suites
    # back-test: the follow-up's new control-byte test against the 42eb74a report
    report = git(clone, "show", f"{RESULTS}:{REL}/report.md", text=False)
    (folder / "report.md").write_bytes(report)
    back = pytest(folder, "control_bytes")
    (folder / "report.md").write_bytes(git(clone, "show", f"{FOLLOWUP}:{REL}/report.md", text=False))
    result["backtest_new_control_test_on_42eb74a_report"] = back
    result["mutations_on_84b24ac"] = mutations(clone, folder)
    lean = subprocess.run([LEAN, str(folder / "Freeze.lean")], capture_output=True, text=True,
                          env=ENV)
    result["freeze_lean"] = {"exit": lean.returncode,
                             "axiom_free_theorems": lean.stdout.count("does not depend on any axioms"),
                             "warnings": lean.stdout.lower().count("warning")}
    compare = filecmp.dircmp(folder, MIRROR)
    def differences(d):
        out = d.left_only + d.right_only + d.diff_files + d.funny_files
        for sub in d.subdirs.values():
            out += differences(sub)
        return out
    # dircmp compares shallowly; confirm byte equality file by file
    files = sorted(p.relative_to(folder) for p in folder.rglob("*") if p.is_file())
    byte_equal = all((folder / f).read_bytes() == (MIRROR / f).read_bytes() for f in files)
    result["mirror_19e"] = {"path": str(MIRROR), "files": len(files),
                            "differences": sorted(differences(compare)), "byte_identical": byte_equal}
    result["tree_clean_after_probe"] = git(clone, "status", "--porcelain") == ""
    (ROOT / "hygiene_19e.json").write_text(json.dumps(result, indent=2, sort_keys=True,
                                                      allow_nan=False) + "\n")
    print(json.dumps(result, indent=1))


def reproduce_check(scratch, log_path=None):
    """Rerun 19E's reproduce.py in the clean 84b24ac clone (about 13 CPU-minutes; it waits
    while load > 24), or record a run already made there with its stdout in log_path, then
    require every tracked output to be byte-identical (empty git status)."""
    clone = Path(scratch) / "clone19e"
    assert git(clone, "rev-parse", "HEAD").strip() == FOLLOWUP
    if log_path is None:
        run = subprocess.run([sys.executable, "-B", "reproduce.py"], cwd=clone / REL,
                             capture_output=True, text=True, env=ENV)
        text, code = run.stdout + run.stderr, run.returncode
    else:
        text = Path(log_path).read_text()
        code = 0 if re.search(r"^exit 0$", text, flags=re.M) else 1
    finished = re.findall(r"Finished, (\d+) rows", text)
    status = git(clone, "status", "--porcelain").strip()
    record = {"commit": FOLLOWUP, "exit": code,
              "finished_rows": int(finished[-1]) if finished else None,
              "git_status_after_rerun": status.split("\n") if status else [],
              "outputs_byte_identical": status == ""}
    path = ROOT / "hygiene_19e.json"
    result = json.loads(path.read_text())
    result["reproduce19e_check"] = record
    path.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps(record, indent=1))


if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[2] == "--reproduce":
        reproduce_check(sys.argv[1], sys.argv[3] if len(sys.argv) > 3 else None)
    else:
        main(sys.argv[1])
