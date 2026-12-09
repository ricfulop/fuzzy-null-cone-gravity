"""W48-XDESERT custody (refute trigger R1 a-e) and W47 replay (amend trigger A10).

``--check`` (fast): re-runs the git custody checks R1 (a)-(e), compares them with
``results/custody.json``, and verifies the recorded replay block for internal
consistency (A10 recomputed from its parts, matching stdout digests, Lean names
equal to W47's committed lean_status.json, independent theorem count of the
committed Lean file).  It does not re-run the heavy replays.

``--full``: additionally re-runs, in throwaway shared clones of the audit commit
and of the baseline main commit,
  * W47's documented ``reproduce.py --check`` (report.md lines 128-133) on both,
  * W47's documented pytest command (report.md lines 135-139) on the audit clone,
  * W47 ``verify_lean.py --check`` in an isolated child process, and an
    independent pure-Init Lean replay (own theorem count, axiom audit, and W47's
    22 mutations read from verify_lean.py text with ``ast``, never imported),
then writes ``results/custody.json``.  Before each heavy step it waits until
system memory free >= 25 % and CPU idle >= 15 % (macOS ``memory_pressure`` and
``top``), and runs children under ``nice -n 10``.

R1 (f) (W47 verdict.py on repair set F0) is outside this file's scope.
No timings, dates or host paths are recorded.  Stdlib only.
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True

LANE = Path(__file__).resolve().parent
REPO = LANE.parents[1]
DESIGN = json.loads((LANE / "design_gate.json").read_text(encoding="utf-8"))
TGT = DESIGN["audit_target"]
AUDIT = TGT["commit"]
TASK0 = TGT["task0_freeze_commit"]
BASE = DESIGN["baseline_main_sha"]
W47_LANE = TGT["lane"]
W47_MIRROR = TGT["mirror"]
QUAR = DESIGN["quarantined_commits"]
OUT = LANE / "results" / "custody.json"

UV_DEPS = [
    "--with", "numpy==2.3.3", "--with", "scipy==1.16.2", "--with", "matplotlib==3.10.6",
    "--with", "python-flint==0.9.0", "--with", "pyparsing==3.2.3",
]
REPRO_CMD = ["uv", "run", "--python", "3.12", "--no-project", "--isolated", *UV_DEPS,
             "python", "-B", "-W", "error", "reproduce.py", "--check"]
PYTEST_CMD = ["uv", "run", "--python", "3.12", "--no-project", "--isolated", *UV_DEPS, "--with", "pytest",
              "python", "-B", "-m", "pytest", "-W", "error", "-q", "-p", "no:cacheprovider"]
THREAD_ENV = {k: "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")}
HOME_PREFIX = "/" + "Us" + "ers/"
TIMING_RX = re.compile(r"\s+in\s+[0-9.]+s\b|\b[0-9]+\.[0-9]+s\b")


# ---------------------------------------------------------------------------
# git helpers
# ---------------------------------------------------------------------------
def git(*args: str, check: bool = True) -> subprocess.CompletedProcess[str]:
    return subprocess.run(["git", *args], cwd=REPO, check=check, capture_output=True, text=True)


def rev(spec: str) -> str:
    return git("rev-parse", spec).stdout.strip()


def is_ancestor(a: str, b: str) -> int:
    rc = git("merge-base", "--is-ancestor", a, b, check=False).returncode
    if rc not in (0, 1):
        raise RuntimeError(f"merge-base --is-ancestor {a} {b} returned {rc}")
    return rc


def check_r1() -> dict[str, Any]:
    head = rev("HEAD")
    lane_audit = rev(f"{AUDIT}:{W47_LANE}")
    lane_base = rev(f"{BASE}:{W47_LANE}")
    mirror_base = rev(f"{BASE}:{W47_MIRROR}")
    lane_head = rev(f"HEAD:{W47_LANE}")
    n_files = len(git("ls-tree", "-r", "--name-only", f"{BASE}:{W47_LANE}").stdout.split())
    n_mirror = len(git("ls-tree", "-r", "--name-only", f"{BASE}:{W47_MIRROR}").stdout.split())
    task0 = {}
    for f in TGT["task0_files"]:
        b_t = rev(f"{TASK0}:{W47_LANE}/{f}")
        b_a = rev(f"{AUDIT}:{W47_LANE}/{f}")
        task0[f] = {"blob_task0": b_t, "blob_audit": b_a, "equal": b_t == b_a}
    anc_rc = is_ancestor(TASK0, AUDIT)
    quar = {}
    for q in QUAR:
        typ = git("cat-file", "-t", q, check=False).stdout.strip()
        quar[q] = {
            "object_type": typ,
            "rc_vs_audit": is_ancestor(q, AUDIT),
            "rc_vs_baseline": is_ancestor(q, BASE),
            "rc_vs_head": is_ancestor(q, head),
        }
    a_ok = lane_audit == lane_base
    b_ok = mirror_base == lane_base and n_files == TGT["expected_lane_file_count"]
    c_ok = all(v["equal"] for v in task0.values())
    d_ok = anc_rc == 0
    e_ok = all(v["object_type"] == "commit" and v["rc_vs_audit"] == v["rc_vs_baseline"] == v["rc_vs_head"] == 1
               for v in quar.values())
    return {
        # Each letter records whether that R1 clause is BROKEN (True fires R1).
        "a": not a_ok,
        "b": not b_ok,
        "c": not c_ok,
        "d": not d_ok,
        "e": not e_ok,
        "fired_a_to_e": not (a_ok and b_ok and c_ok and d_ok and e_ok),
        "f_scope": "R1 (f) (W47 verdict.py on F0) is evaluated outside this file",
        "details": {
            "lane_tree_audit": lane_audit,
            "lane_tree_baseline": lane_base,
            "lane_tree_head": lane_head,
            "mirror_tree_baseline": mirror_base,
            "lane_file_count_baseline": n_files,
            "mirror_file_count_baseline": n_mirror,
            "expected_lane_file_count": TGT["expected_lane_file_count"],
            "task0_blobs": task0,
            "task0_is_ancestor_of_audit_rc": anc_rc,
            "audit_is_ancestor_of_baseline_rc": is_ancestor(AUDIT, BASE),
            "quarantined": quar,
            "note": "main squash-merged W47 (#83): the audit commit is not an ancestor of baseline main, so custody "
                    "rests on tree equality (a) and (b)",
        },
    }


# ---------------------------------------------------------------------------
# Lean helpers
# ---------------------------------------------------------------------------
def lean_binary() -> str:
    for env in ("W48_LEAN", "DESERT_LEAN", "LEAN_BIN"):
        if os.environ.get(env):
            return os.environ[env]
    pinned = Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean"
    if pinned.is_file():
        return str(pinned)
    raise RuntimeError("Lean 4.36.0 binary not found (set W48_LEAN)")


def lean_static(source: str) -> dict[str, Any]:
    code = re.sub(r"/-.*?-/", "", source, flags=re.S)
    code = re.sub(r"--[^\n]*", "", code)
    return {
        "theorem_decls": len(re.findall(r"^\s*theorem\s+\w+", code, re.M)),
        "lemma_decls": len(re.findall(r"^\s*lemma\s+\w+", code, re.M)),
        "theorem_names": re.findall(r"^\s*theorem\s+(\w+)", code, re.M),
        "sorry_tokens": len(re.findall(r"\bsorry\b", code)),
        "admit_tokens": len(re.findall(r"\badmit\b", code)),
        "axiom_decls": len(re.findall(r"^\s*axiom\b", code, re.M)),
        "import_lines": len(re.findall(r"^\s*import\b", code, re.M)),
        "native_decide_tokens": len(re.findall(r"\bnative_decide\b", code)),
    }


def w47_mutations(verify_src: str) -> list[tuple[str, str]]:
    tree = ast.parse(verify_src)
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "MUTATIONS" for t in node.targets):
            return [tuple(x) for x in ast.literal_eval(node.value)]
    raise LookupError("MUTATIONS not found")


def run_lean(binary: str, text: str) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ, ELAN_OFFLINE="1")
    for _ in range(3):
        try:
            return subprocess.run(["nice", "-n", "10", binary, "-j1", "--stdin"], input=text, text=True,
                                  capture_output=True, timeout=120, env=env)
        except subprocess.TimeoutExpired:
            continue
    raise RuntimeError("Lean timed out three times")


def independent_lean(lean_src: str, verify_src: str) -> dict[str, Any]:
    binary = lean_binary()
    ver = subprocess.run([binary, "--version"], capture_output=True, text=True, check=True).stdout.strip()
    st = lean_static(lean_src)
    probe = lean_src + "\n" + "\n".join(f"#print axioms W47.{n}" for n in st["theorem_names"]) + "\n"
    res = run_lean(binary, probe)
    out = res.stdout + res.stderr
    axiom_lines = [ln for ln in res.stdout.splitlines() if "axiom" in ln]
    muts = w47_mutations(verify_src)
    rejected = 0
    unique = 0
    for before, after in muts:
        if lean_src.count(before) == 1:
            unique += 1
        r = run_lean(binary, lean_src.replace(before, after, 1))
        if r.returncode != 0 and "error:" in (r.stdout + r.stderr):
            rejected += 1
    return {
        "lean_version_ok": ver.startswith("Lean (version 4.36.0,"),
        "compile_rc": res.returncode,
        "errors": out.count("error:"),
        "warnings": out.count("warning:"),
        "theorems": st["theorem_decls"],
        "lemmas": st["lemma_decls"],
        "sorry": st["sorry_tokens"],
        "admit": st["admit_tokens"],
        "axiom_decls": st["axiom_decls"],
        "imports": st["import_lines"],
        "sorryAx_in_axiom_report": sum(1 for ln in axiom_lines if "sorryAx" in ln),
        "axiom_report_lines": len(axiom_lines),
        "theorem_names": st["theorem_names"],
        "mutations_total": len(muts),
        "mutation_targets_unique": unique,
        "mutations_rejected": rejected,
    }


# ---------------------------------------------------------------------------
# Heavy replays (--full only)
# ---------------------------------------------------------------------------
def load_ok() -> tuple[bool, str]:
    try:
        mp = subprocess.run(["memory_pressure"], capture_output=True, text=True, timeout=60).stdout
        free = int(re.search(r"free percentage:\s*(\d+)%", mp).group(1))
        top = subprocess.run(["top", "-l", "1", "-n", "0"], capture_output=True, text=True, timeout=60).stdout
        idle = float(re.search(r"([0-9.]+)% idle", top).group(1))
    except (OSError, AttributeError, subprocess.SubprocessError):
        return True, "load guard unavailable on this platform"
    return (free >= 25 and idle >= 15.0), f"memory free {free}% / CPU idle {idle:.0f}%"


def wait_for_load(max_wait_s: int = 1800) -> str:
    waited = 0
    while True:
        ok, msg = load_ok()
        if ok:
            return msg
        if waited >= max_wait_s:
            raise RuntimeError(f"load guard not met after waiting: {msg}")
        time.sleep(60)
        waited += 60


def norm_stdout(text: str) -> str:
    return "\n".join(TIMING_RX.sub("", ln).rstrip() for ln in text.strip().splitlines())


def run_child(cmd: list[str], cwd: Path) -> dict[str, Any]:
    wait_for_load()
    env = dict(os.environ, **THREAD_ENV)
    r = subprocess.run(["nice", "-n", "10", *cmd], cwd=cwd, capture_output=True, text=True, env=env)
    out = norm_stdout(r.stdout)
    return {
        "exit_code": r.returncode,
        "stdout_sha256_timing_stripped": hashlib.sha256(out.encode("utf-8")).hexdigest(),
        "stdout_last_lines": out.splitlines()[-3:],
        "stderr_has_traceback": "Traceback" in r.stderr,
    }


def make_clone(tmp: Path, name: str, commit: str) -> Path:
    dst = tmp / name
    subprocess.run(["git", "clone", "-q", "--no-hardlinks", "--shared", "--no-checkout", str(REPO), str(dst)], check=True)
    subprocess.run(["git", "-C", str(dst), "checkout", "-q", "--detach", commit], check=True)
    return dst


def clone_clean(path: Path) -> bool:
    st = subprocess.run(["git", "-C", str(path), "status", "--short"], capture_output=True, text=True, check=True).stdout
    return st.strip() == ""


def full_replay() -> dict[str, Any]:
    tmp = Path(tempfile.mkdtemp(prefix="w48xdesert-"))
    try:
        audit = make_clone(tmp, "audit", AUDIT)
        main = make_clone(tmp, "main", BASE)
        lane_a, lane_m = audit / W47_LANE, main / W47_LANE
        rep_a = run_child(REPRO_CMD, lane_a)
        rep_m = run_child(REPRO_CMD, lane_m)
        py = run_child(PYTEST_CMD, lane_a)
        last = py["stdout_last_lines"][-1] if py["stdout_last_lines"] else ""
        passed = int(m.group(1)) if (m := re.search(r"(\d+) passed", last)) else 0
        failed = int(m.group(1)) if (m := re.search(r"(\d+) failed", last)) else 0
        errors = int(m.group(1)) if (m := re.search(r"(\d+) error", last)) else 0
        wait_for_load()
        vl = subprocess.run(["nice", "-n", "10", sys.executable, "-I", "-B", "-W", "error", "verify_lean.py", "--check"],
                            cwd=lane_a, capture_output=True, text=True,
                            env=dict(os.environ, ELAN_OFFLINE="1", DESERT_LEAN=lean_binary()))
        ind = independent_lean((lane_a / "lean" / "DesertComplete.lean").read_text(encoding="utf-8"),
                               (lane_a / "verify_lean.py").read_text(encoding="utf-8"))
        clean = {"audit_clone_clean_after": clone_clean(audit), "main_clone_clean_after": clone_clean(main)}
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return {
        "reproduce_audit_commit": {"commit": AUDIT, "cwd": "<clone>/" + W47_LANE, "command": " ".join(REPRO_CMD), **rep_a},
        "reproduce_main_portability": {"commit": BASE, "cwd": "<clone>/" + W47_LANE, "command": " ".join(REPRO_CMD), **rep_m},
        "pytest": {"commit": AUDIT, "command": " ".join(PYTEST_CMD), "passed": passed, "failed": failed, "errors": errors,
                   "exit_code": py["exit_code"], "stdout_last_lines": py["stdout_last_lines"],
                   "claimed": TGT["claimed_pytest_tests"]},
        "lean": {
            "w47_verify_lean_check": {"exit_code": vl.returncode, "stdout_last_line": vl.stdout.strip().splitlines()[-1:]},
            "independent": ind,
            "claimed_theorems": TGT["claimed_lean_theorems"],
            "claimed_mutations": TGT["claimed_lean_mutations"],
        },
        "clones": clean,
        "clone_method": "git clone --no-hardlinks --shared, detached checkout (pillar_c3.py:32 walks parents for .git, "
                        "so a git-archive export without .git cannot run the C3 live gate)",
    }


def a10_fired(a10: dict[str, Any]) -> bool:
    ind = a10["lean"]["independent"]
    ok = (
        a10["reproduce_audit_commit"]["exit_code"] == 0
        and a10["reproduce_main_portability"]["exit_code"] == 0
        and a10["pytest"]["exit_code"] == 0
        and a10["pytest"]["failed"] == 0
        and a10["pytest"]["errors"] == 0
        and a10["pytest"]["passed"] == TGT["claimed_pytest_tests"]
        and a10["lean"]["w47_verify_lean_check"]["exit_code"] == 0
        and ind["lean_version_ok"]
        and ind["compile_rc"] == 0
        and ind["theorems"] == TGT["claimed_lean_theorems"]
        and ind["sorry"] == 0
        and ind["warnings"] == 0
        and ind["errors"] == 0
        and ind["sorryAx_in_axiom_report"] == 0
        and ind["mutations_total"] == ind["mutations_rejected"] == TGT["claimed_lean_mutations"]
    )
    return not ok


# ---------------------------------------------------------------------------
def render(data: dict[str, Any]) -> bytes:
    return (json.dumps(data, sort_keys=True, indent=1, allow_nan=False) + "\n").encode("utf-8")


def consistency(rec: dict[str, Any]) -> list[str]:
    """Fast internal checks of a recorded custody.json."""
    errs = []
    a10 = rec["a10"]
    if a10["fired"] != a10_fired(a10):
        errs.append("a10.fired disagrees with its recorded parts")
    ra, rm = a10["reproduce_audit_commit"], a10["reproduce_main_portability"]
    if ra["exit_code"] == rm["exit_code"] == 0 and ra["stdout_sha256_timing_stripped"] != rm["stdout_sha256_timing_stripped"]:
        errs.append("reproduce stdout digests differ between audit and main clones")
    committed = json.loads(git("show", f"{AUDIT}:{W47_LANE}/lean_status.json").stdout)
    if committed["theorem_names"] != a10["lean"]["independent"]["theorem_names"]:
        errs.append("independent Lean theorem names differ from W47 lean_status.json")
    st = lean_static(git("show", f"{AUDIT}:{W47_LANE}/lean/DesertComplete.lean").stdout)
    if st["theorem_decls"] != a10["lean"]["independent"]["theorems"]:
        errs.append("recorded theorem count differs from a static recount of the committed Lean file")
    muts = w47_mutations(git("show", f"{AUDIT}:{W47_LANE}/verify_lean.py").stdout)
    if len(muts) != a10["lean"]["independent"]["mutations_total"]:
        errs.append("recorded mutation total differs from W47 verify_lean.py MUTATIONS")
    blob = render(rec).decode("utf-8")
    if HOME_PREFIX in blob or re.search(r"(?i)\b(seconds|runtime|elapsed|timestamp|date)\b", blob):
        errs.append("custody.json holds a host path or timing field")
    return errs


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--check", action="store_true", help="fast custody re-check plus record consistency")
    g.add_argument("--full", action="store_true", help="also re-run the heavy W47 replays and rewrite custody.json")
    args = ap.parse_args()
    r1 = check_r1()
    if args.full:
        a10 = full_replay()
        a10["fired"] = a10_fired(a10)
        rec = {"audit_commit": AUDIT, "baseline_main_sha": BASE, "r1": r1, "a10": a10,
               "trigger_text_r1": DESIGN["refute_triggers"]["R1_custody_provenance_broken"],
               "trigger_text_a10": DESIGN["amend_triggers"]["A10_replay_or_portability_failure"]}
        errs = consistency(rec)
        if errs:
            print("\n".join(errs))
            return 1
        OUT.parent.mkdir(parents=True, exist_ok=True)
        OUT.write_bytes(render(rec))
        print(f"wrote results/custody.json: R1(a-e) fired={r1['fired_a_to_e']}; A10 fired={a10['fired']}")
        return 0
    rec = json.loads(OUT.read_text(encoding="utf-8"))
    errs = []
    if render(r1) != render(rec["r1"]):
        errs.append("R1 custody re-check differs from results/custody.json")
    errs += consistency(rec)
    if errs:
        print("\n".join(errs))
        return 1
    print(f"custody OK: R1(a-e) fired={r1['fired_a_to_e']}; A10 fired={rec['a10']['fired']} (recorded)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
