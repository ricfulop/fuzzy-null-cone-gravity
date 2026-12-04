"""Probe 7 (hygiene of 21A): clean-checkout rerun, handoff mutations, ancestry, mirror, bytes.

Usage:  python3 upstream_check.py <scratch_dir>
The scratch directory receives a fresh clone of the local repository checked out at the 21A
results commit.  Track 21A's code is only ever executed as a subprocess inside that clone.
Writes upstream_integrity.json (strict JSON) and upstream-pytest.log next to this file.
"""

import hashlib
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MAIN = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
GATE = "e5b9434"
RESULTS = "18958160920e221f2de68a97f4c4afd126867b79"
QUARANTINE = ("c3c4dca", "a0a5f68", "417c8be")
FOLDER = "exploratory/wave21_track21a_klein_221_compact_stopgo"
MIRROR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
              "wave21-track21a-klein-221-compact-stopgo-2026-12-03")
ENV = {**os.environ, "OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
       "TORCH_NUM_THREADS": "4", "PYTHONDONTWRITEBYTECODE": "1", "ELAN_OFFLINE": "1"}
MUTATIONS = {
    "q_in_chi1": (("chi1",), [8, 8]),
    "r_in_chi2": (("chi2",), [5, 5]),
    "u_c_even_odd_multiplicity": (("equivariant_10_5", "u_c_on_10_5", "even_odd_multiplicity"), [0, 2]),
    "FY_square": (("topology", "kernel_square"), -1),
    "10_5_index": (("curve_data", "10_5", "index"), [1, 0, 2]),
}


def git(*args, cwd=HERE):
    return subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def pytest_counts(text):
    out = {}
    for key in ("passed", "failed", "skipped", "warnings", "errors", "error"):
        m = re.search(rf"(\d+) {key}", text)
        out[key] = int(m.group(1)) if m else 0
    return out


def run_pytest(folder, extra=()):
    t0 = time.time()
    p = subprocess.run([sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-rA",
                        *extra], cwd=folder, env=ENV, capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr, round(time.time() - t0, 1)


def control_bytes(path):
    data = Path(path).read_bytes()
    return sum(1 for b in data if (b < 32 and b not in (9, 10)) or b == 127)


def main(scratch):
    scratch = Path(scratch)
    scratch.mkdir(parents=True, exist_ok=True)
    res, log = {}, []
    common = Path(git("rev-parse", "--git-common-dir").stdout.strip())
    if not common.is_absolute():
        common = (HERE / common).resolve()
    # ancestry on the shared object store
    anc = lambda a, b: git("merge-base", "--is-ancestor", a, b).returncode == 0
    res["ancestry"] = {
        "main_is_ancestor_of_results": anc(MAIN, RESULTS),
        "gate_is_ancestor_of_results": anc(GATE, RESULTS),
        "main_is_ancestor_of_gate": anc(MAIN, GATE),
        "quarantine_not_ancestor_of_results": {q: not anc(q, RESULTS) for q in QUARANTINE},
        "quarantine_not_ancestor_of_audit_HEAD": {q: not anc(q, "HEAD") for q in QUARANTINE},
        "main_is_ancestor_of_audit_HEAD": anc(MAIN, "HEAD"),
        "results_parent_is_gate": git("rev-parse", RESULTS + "^").stdout.strip().startswith(GATE),
    }
    # gate versus results: which files changed and how decisions.tsv changed
    res["gate_to_results_changed_files"] = sorted(
        git("diff", "--name-only", GATE, RESULTS).stdout.split())
    gate_dec = git("show", f"{GATE}:{FOLDER}/decisions.tsv").stdout.splitlines()
    res_dec = git("show", f"{RESULTS}:{FOLDER}/decisions.tsv").stdout.splitlines()
    res["decisions_gate_rows"] = len(gate_dec)
    res["decisions_results_rows"] = len(res_dec)
    res["decisions_gate_rows_unchanged_in_results"] = res_dec[:len(gate_dec)] == gate_dec
    res["decisions_appended_ids"] = [r.split("\t")[0] for r in res_dec[len(gate_dec):]]
    # commit timestamps
    res["commit_times"] = {c: git("show", "-s", "--format=%cI", c).stdout.strip() for c in (GATE, RESULTS)}
    # fresh clone checked out at the results commit
    clone = scratch / f"clone_{int(time.time())}"
    p = subprocess.run(["git", "clone", "--quiet", "--no-checkout", str(common), str(clone)],
                       capture_output=True, text=True)
    res["clone_ok"] = p.returncode == 0
    subprocess.run(["git", "checkout", "--quiet", "--detach", RESULTS], cwd=clone, check=True)
    folder = clone / FOLDER
    files = sorted(x.name for x in folder.iterdir())
    res["upstream_files"] = files
    # mirror byte identity and control bytes
    res["mirror_identical"] = {f: (MIRROR / f).exists() and sha(MIRROR / f) == sha(folder / f) for f in files}
    res["mirror_extra_files"] = sorted(set(x.name for x in MIRROR.iterdir()) - set(files))
    res["control_bytes"] = {f: control_bytes(folder / f) for f in files}
    original = sha(folder / "handoff.json")
    res["handoff_sha256"] = original
    # pytest on the clean checkout
    rc, out, dt = run_pytest(folder, ("-v",))
    log.append(f"=== clean pytest (rc={rc}, {dt}s)\n{out}")
    res["clean_pytest"] = {"returncode": rc, **pytest_counts(out.splitlines()[-1] if out else ""),
                           "seconds": dt}
    # reproduce.py byte reproducibility
    p = subprocess.run([sys.executable, "reproduce.py"], cwd=folder, env=ENV, capture_output=True, text=True)
    res["reproduce_returncode"] = p.returncode
    res["reproduce_byte_identical"] = sha(folder / "handoff.json") == original
    # mutations of the serialized handoff
    base = json.loads((folder / "handoff.json").read_text())
    mres = {}
    for name, (path, value) in MUTATIONS.items():
        mutated = json.loads(json.dumps(base))
        node = mutated
        for key in path[:-1]:
            node = node[key]
        old = node[path[-1]]
        node[path[-1]] = value
        (folder / "handoff.json").write_text(json.dumps(mutated, indent=2, allow_nan=False) + "\n")
        rc, out, dt = run_pytest(folder, ("-v",))
        failed = sorted(set(re.findall(r"FAILED [\w./]+::(\w+)", out)))
        log.append(f"=== mutation {name}: {path} {old} -> {value} (rc={rc}, {dt}s)\n{out}")
        mres[name] = {"path": list(path), "old": old, "new": value, "returncode": rc,
                      "failed_tests": failed, "caught": rc != 0 and len(failed) > 0}
        (folder / "handoff.json").write_bytes(
            (json.dumps(base, indent=2, allow_nan=False) + "\n").encode())
    res["mutations"] = mres
    res["handoff_restored"] = sha(folder / "handoff.json") == original
    rc, out, dt = run_pytest(folder)
    res["post_restore_pytest"] = {"returncode": rc, **pytest_counts(out.splitlines()[-1] if out else "")}
    (HERE / "upstream-pytest.log").write_text(
        "\n".join(line.replace(str(scratch), "<scratch>") for line in "\n".join(log).splitlines()) + "\n")
    (HERE / "upstream_integrity.json").write_text(json.dumps(res, indent=1, sort_keys=True, allow_nan=False) + "\n")
    return res


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=1, sort_keys=True))
