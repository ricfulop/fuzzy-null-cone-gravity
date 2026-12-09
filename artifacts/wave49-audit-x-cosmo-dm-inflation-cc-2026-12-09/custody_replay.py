"""W49-XCOSMO custody (refute trigger R1 clauses a-g) and W48 replay/portability (amend trigger A10).

Pattern copied from exploratory/wave48_audit_x_desert_complete/custody_replay.py (adapted).

R1 (each clause records ``broken``; R1 fires iff any clause is broken):
  (a) tree of the W48 lane at the audit commit == its tree at baseline main;
  (b) W48 mirror tree at baseline main == lane tree (tree SHA and per-file blob SHAs),
      lane holds exactly expected_lane_file_count files;
  (c) design_gate.json, verdict.py, tests/test_gate.py blobs equal at the Task-0 freeze
      and the audit commit;
  (d) Task-0 freeze is an ancestor of the audit commit;
  (e) no quarantined commit is an ancestor of the audit commit or baseline main, and no
      forbidden_ancestors_of_audit_head entry is an ancestor of this audit's HEAD
      (git merge-base --is-ancestor must exit 1);
  (f) SHA-256 of W48 results/m1_spark.json, m2_spark.json, m3_spark.json and
      spark_summary.json equal results/spark_ledger.json (file_sha256 and verified_files)
      and the verdict.json spark_provenance block, whose exp/run/snapshot ids equal the
      design_gate pins;
  (g) W48's unchanged verdict.py on repair set F0, in an isolated child process
      (replay_flip.run_w48_verdict), returns frozen_label.

A10: in throwaway shared clones (outside the repository) checked out at the audit commit
and at baseline main, run W48's documented commands from the clone root (W48 report.md
lines 176-191): reproduce.py --check, pytest (count; claimed 21), verify_lean.py --check,
hygiene.py --check, plus the documented lane/mirror ``diff -rq``.  Independently count
theorems and sorry in lean/CosmoDMInflationCC.lean, compile it with #print axioms, and
re-run W48's 20 mutations (read from verify_lean.py text with ast, never imported).
Children run under ``nice -n 10`` after a load guard (memory free >= 25 %, CPU idle >= 15 %).

``python3 -I -B custody_replay.py`` writes results/custody.json; ``--check`` recomputes
everything (including the clone replays) and compares byte-exactly (exit 1 on mismatch);
``--quick`` re-runs R1 only and checks the recorded A10 block for internal consistency.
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
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))
import replay_flip  # noqa: E402  (same-lane helper)

DESIGN = json.loads((LANE / "design_gate.json").read_text(encoding="utf-8"))
TGT = DESIGN["audit_target"]
AUDIT = TGT["commit"]
TASK0 = TGT["task0_freeze_commit"]
BASE = DESIGN["baseline_main_sha"]
W48_LANE = TGT["lane"]
W48_MIRROR = TGT["mirror"]
QUAR = DESIGN["quarantined_commits"]
FORBID_HEAD = DESIGN["forbidden_ancestors_of_audit_head"]
OUT = LANE / "results" / "custody.json"
SPARK_FILES = ("m1_spark.json", "m2_spark.json", "m3_spark.json", "spark_summary.json")
LEAN_REL = "lean/CosmoDMInflationCC.lean"

THREADS = {k: "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")}
UV = ["uv", "run", "--python", "3.12", "--no-project", "--isolated",
      "--with", "numpy==2.3.3", "--with", "scipy==1.16.2", "--with", "matplotlib==3.10.6", "--with", "pyparsing==3.2.3"]
# W48 report.md lines 176-191, run from the clone root.
DOC_CMDS = [
    ("reproduce_check", UV + ["python", "-B", "-W", "error", f"{W48_LANE}/reproduce.py", "--check"], {}),
    ("pytest", UV + ["--with", "pytest", "pytest", "-W", "error", "-q", "-p", "no:cacheprovider", f"{W48_LANE}/tests"],
     {"PYTHONDONTWRITEBYTECODE": "1"}),
    ("verify_lean_check", ["python3", "-B", "-W", "error", f"{W48_LANE}/verify_lean.py", "--check"], {"ELAN_OFFLINE": "1"}),
    ("hygiene_check", ["python3", "-B", "-W", "error", f"{W48_LANE}/hygiene.py", "--check"], {}),
    ("mirror_diff", ["diff", "-rq", W48_LANE, W48_MIRROR], {}),
]
HOME_PREFIX = "/" + "Us" + "ers/"
TIMING_RX = re.compile(r"\s+in\s+[0-9.]+s\b|\b[0-9]+(?:\.[0-9]+)?m?s\b")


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


def blob_map(treeish: str) -> dict[str, str]:
    out = {}
    for ln in git("ls-tree", "-r", treeish).stdout.splitlines():
        meta, path = ln.split("\t", 1)
        out[path] = meta.split()[2]
    return out


def show_bytes(spec: str) -> bytes:
    return subprocess.run(["git", "show", spec], cwd=REPO, check=True, capture_output=True).stdout


# ---------------------------------------------------------------------------
# R1
# ---------------------------------------------------------------------------
def check_r1() -> dict[str, Any]:
    head = rev("HEAD")
    lane_audit, lane_base, lane_head = rev(f"{AUDIT}:{W48_LANE}"), rev(f"{BASE}:{W48_LANE}"), rev(f"HEAD:{W48_LANE}")
    mirror_base = rev(f"{BASE}:{W48_MIRROR}")
    lane_files, mirror_files = blob_map(f"{BASE}:{W48_LANE}"), blob_map(f"{BASE}:{W48_MIRROR}")
    per_file_equal = lane_files == mirror_files
    a = {"broken": lane_audit != lane_base, "lane_tree_audit": lane_audit, "lane_tree_baseline": lane_base,
         "lane_tree_head": lane_head}
    b = {"broken": not (mirror_base == lane_base and per_file_equal
                        and len(lane_files) == TGT["expected_lane_file_count"]),
         "mirror_tree_baseline": mirror_base, "lane_file_count_baseline": len(lane_files),
         "mirror_file_count_baseline": len(mirror_files), "expected_lane_file_count": TGT["expected_lane_file_count"],
         "per_file_blob_sha_equal": per_file_equal,
         "files_only_in_lane": sorted(set(lane_files) - set(mirror_files)),
         "files_only_in_mirror": sorted(set(mirror_files) - set(lane_files)),
         "files_with_differing_blobs": sorted(k for k in set(lane_files) & set(mirror_files)
                                              if lane_files[k] != mirror_files[k])}
    task0 = {}
    for f in TGT["task0_files"]:
        bt, ba = rev(f"{TASK0}:{W48_LANE}/{f}"), rev(f"{AUDIT}:{W48_LANE}/{f}")
        task0[f] = {"blob_task0": bt, "blob_audit": ba, "equal": bt == ba}
    c = {"broken": not all(v["equal"] for v in task0.values()), "task0_blobs": task0}
    anc = is_ancestor(TASK0, AUDIT)
    d = {"broken": anc != 0, "task0_is_ancestor_of_audit_rc": anc,
         "audit_is_ancestor_of_baseline_rc": is_ancestor(AUDIT, BASE)}
    quar = {q: {"object_type": git("cat-file", "-t", q, check=False).stdout.strip(),
                "rc_vs_audit": is_ancestor(q, AUDIT), "rc_vs_baseline": is_ancestor(q, BASE)} for q in QUAR}
    forb = {q: {"object_type": git("cat-file", "-t", q, check=False).stdout.strip(),
                "rc_vs_head": is_ancestor(q, head)} for q in FORBID_HEAD}
    e = {"broken": not (all(v["object_type"] == "commit" and v["rc_vs_audit"] == v["rc_vs_baseline"] == 1
                            for v in quar.values())
                        and all(v["object_type"] == "commit" and v["rc_vs_head"] == 1 for v in forb.values())),
         "quarantined_vs_audit_and_baseline": quar, "forbidden_vs_head": forb,
         "head_note": "HEAD is this audit's branch head at the time of the run; only the rc values are recorded"}
    f = check_r1f()
    g = check_r1g()
    clauses = {"a": a, "b": b, "c": c, "d": d, "e": e, "f": f, "g": g}
    return {"clauses": clauses, "broken_by_clause": {k: v["broken"] for k, v in clauses.items()},
            "r1_fired": any(v["broken"] for v in clauses.values())}


def check_r1f() -> dict[str, Any]:
    ledger = json.loads(show_bytes(f"{AUDIT}:{W48_LANE}/results/spark_ledger.json"))
    vdoc = json.loads(show_bytes(f"{AUDIT}:{W48_LANE}/results/verdict.json"))
    prov = vdoc["spark_provenance"]
    files = {}
    for fname in SPARK_FILES:
        raw_a = show_bytes(f"{AUDIT}:{W48_LANE}/results/{fname}")
        raw_b = show_bytes(f"{BASE}:{W48_LANE}/results/{fname}")
        raw_w = (REPO / W48_LANE / "results" / fname).read_bytes()
        sha = hashlib.sha256(raw_a).hexdigest()
        files[fname] = {
            "sha256_audit_commit": sha,
            "sha256_baseline_equal": hashlib.sha256(raw_b).hexdigest() == sha,
            "sha256_worktree_equal": hashlib.sha256(raw_w).hexdigest() == sha,
            "bytes": len(raw_a),
            "ledger_file_sha256": ledger["file_sha256"].get(fname),
            "ledger_verified_sha256": ledger["verified_files"].get(fname, {}).get("sha256"),
            "ledger_verified_bytes": ledger["verified_files"].get(fname, {}).get("bytes"),
            "verdict_json_sha256": prov["file_sha256"].get(fname),
        }
        r = files[fname]
        r["match"] = bool(sha == r["ledger_file_sha256"] == r["ledger_verified_sha256"] == r["verdict_json_sha256"]
                          and r["bytes"] == r["ledger_verified_bytes"] and r["sha256_baseline_equal"]
                          and r["sha256_worktree_equal"])
    ids = {
        "exp_id": {"pin": TGT["spark_exp_id"], "ledger": ledger["exp_id"], "verdict_json": prov["exp_id"]},
        "run_id": {"pin": TGT["spark_run_id"], "ledger": ledger["run_id"], "verdict_json": prov["run_id"]},
        "spark_snapshot_commit": {"pin": TGT["spark_snapshot_commit"], "ledger": ledger["spark_snapshot_commit"],
                                  "verdict_json": prov["spark_snapshot_commit"]},
    }
    ids_ok = all(v["pin"] == v["ledger"] == v["verdict_json"] for v in ids.values())
    snap_type = git("cat-file", "-t", TGT["spark_snapshot_commit"], check=False).stdout.strip() or "absent"
    return {"broken": not (all(r["match"] for r in files.values()) and ids_ok
                           and set(ledger["file_sha256"]) == set(SPARK_FILES)),
            "files": files, "ids": ids, "ids_match_pins": ids_ok,
            "ledger_file_set": sorted(ledger["file_sha256"]),
            "snapshot_commit_object_in_this_repo": snap_type}


def check_r1g() -> dict[str, Any]:
    inputs = replay_flip.build_inputs({})
    res = replay_flip.run_w48_verdict(inputs)
    derived_equal = inputs == replay_flip.derive_from_records()
    return {"broken": not (res["label"] == TGT["frozen_label"] and res["error"] is None),
            "repair_set": "F0", "label": res["label"], "error": res["error"], "frozen_label": TGT["frozen_label"],
            "f0_inputs": inputs, "f0_equals_reproduce_py_derivation_from_records": derived_equal,
            "w48_reducer_files": replay_flip.verify_w48_reducer_files(),
            "isolation": "python -I -B child, cwd = W48 lane, minimal env; W48 verdict.py not imported here"}


# ---------------------------------------------------------------------------
# Lean (independent)
# ---------------------------------------------------------------------------
def lean_binary() -> str:
    pinned = Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean"
    if pinned.is_file():
        return str(pinned)
    raise RuntimeError("Lean 4.36.0 binary not found")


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
        "sorry_tokens_raw_incl_comments": len(re.findall(r"\bsorry\b", source)),
    }


def w48_mutations(verify_src: str) -> list[tuple[str, str]]:
    for node in ast.parse(verify_src).body:
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "MUTATIONS" for t in node.targets):
            return [tuple(x) for x in ast.literal_eval(node.value)]
    raise LookupError("MUTATIONS not found")


def run_lean(binary: str, text: str) -> subprocess.CompletedProcess[str]:
    env = {"PATH": os.environ.get("PATH", ""), "HOME": str(Path.home()), "ELAN_OFFLINE": "1"}
    for _ in range(3):
        try:
            return subprocess.run(["nice", "-n", "10", binary, "-j1", "--stdin"], input=text, text=True,
                                  capture_output=True, timeout=180, env=env)
        except subprocess.TimeoutExpired:
            continue
    raise RuntimeError("Lean timed out three times")


def independent_lean(lean_src: str, verify_src: str) -> dict[str, Any]:
    binary = lean_binary()
    ver = subprocess.run([binary, "--version"], capture_output=True, text=True, check=True).stdout.strip()
    st = lean_static(lean_src)
    body = lean_src if lean_src.endswith("\n") else lean_src + "\n"
    probe = body + "\n".join(f"#print axioms W48.{n}" for n in st["theorem_names"]) + "\n"
    res = run_lean(binary, probe)
    out = res.stdout + res.stderr
    axiom_lines = [ln for ln in res.stdout.splitlines() if "axiom" in ln]
    muts = w48_mutations(verify_src)
    rejected = unique = 0
    for before, after in muts:
        if lean_src.count(before) == 1:
            unique += 1
        r = run_lean(binary, lean_src.replace(before, after, 1))
        if r.returncode != 0 and "error" in (r.stdout + r.stderr):
            rejected += 1
    return {
        "lean_version_ok": ver.startswith("Lean (version 4.36.0,"),
        "compile_rc": res.returncode, "errors": out.count("error:"), "warnings": out.count("warning:"),
        "theorems": st["theorem_decls"], "lemmas": st["lemma_decls"], "theorem_names": st["theorem_names"],
        "sorry": st["sorry_tokens"], "sorry_raw_incl_comments": st["sorry_tokens_raw_incl_comments"],
        "admit": st["admit_tokens"], "axiom_decls": st["axiom_decls"], "imports": st["import_lines"],
        "native_decide": st["native_decide_tokens"],
        "axiom_report_lines": len(axiom_lines),
        "sorryAx_in_axiom_report": sum(1 for ln in axiom_lines if "sorryAx" in ln),
        "axiom_set_ok": all(("does not depend on any axioms" in ln)
                            or set(re.findall(r"\[(.*)\]", ln)[0].replace(" ", "").split(","))
                            <= {"propext", "Classical.choice", "Quot.sound"} for ln in axiom_lines),
        "mutations_total": len(muts), "mutation_targets_unique": unique, "mutations_rejected": rejected,
    }


# ---------------------------------------------------------------------------
# A10 clone replays
# ---------------------------------------------------------------------------
def load_ok() -> bool:
    try:
        mp = subprocess.run(["memory_pressure"], capture_output=True, text=True, timeout=60).stdout
        free = int(re.search(r"free percentage:\s*(\d+)%", mp).group(1))
        top = subprocess.run(["top", "-l", "1", "-n", "0"], capture_output=True, text=True, timeout=60).stdout
        idle = float(re.search(r"([0-9.]+)% idle", top).group(1))
    except (OSError, AttributeError, subprocess.SubprocessError):
        return True
    return free >= 25 and idle >= 15.0


def wait_for_load(max_wait_s: int = 1800) -> None:
    waited = 0
    while not load_ok():
        if waited >= max_wait_s:
            raise RuntimeError("load guard not met after waiting")
        time.sleep(60)
        waited += 60


def norm_stdout(text: str) -> str:
    return "\n".join(TIMING_RX.sub("", ln).rstrip() for ln in text.strip().splitlines())


def child_env(extra: dict[str, str]) -> dict[str, str]:
    env = {"PATH": os.environ.get("PATH", ""), "HOME": str(Path.home()), **THREADS, **extra}
    if os.environ.get("TMPDIR"):
        env["TMPDIR"] = os.environ["TMPDIR"]
    return env


def run_doc(cmd: list[str], cwd: Path, extra: dict[str, str]) -> dict[str, Any]:
    wait_for_load()
    r = subprocess.run(["nice", "-n", "10", *cmd], cwd=cwd, capture_output=True, text=True, env=child_env(extra),
                       timeout=3600)
    out = norm_stdout(r.stdout)
    return {"exit_code": r.returncode,
            "stdout_sha256_timing_stripped": hashlib.sha256(out.encode("utf-8")).hexdigest(),
            "stdout_last_lines": out.splitlines()[-3:], "stdout_line_count": len(out.splitlines()),
            "stderr_has_traceback": "Traceback" in r.stderr}


def parse_pytest(lines: list[str]) -> dict[str, int]:
    last = lines[-1] if lines else ""
    grab = lambda pat: int(m.group(1)) if (m := re.search(pat, last)) else 0  # noqa: E731
    return {"passed": grab(r"(\d+) passed"), "failed": grab(r"(\d+) failed"), "errors": grab(r"(\d+) error"),
            "skipped": grab(r"(\d+) skipped")}


def make_clone(tmp: Path, name: str, commit: str) -> Path:
    dst = tmp / name
    subprocess.run(["git", "clone", "-q", "--no-hardlinks", "--shared", "--no-checkout", str(REPO), str(dst)],
                   check=True, capture_output=True)
    subprocess.run(["git", "-C", str(dst), "checkout", "-q", "--detach", commit], check=True, capture_output=True)
    return dst


def clone_status_clean(path: Path) -> bool:
    st = subprocess.run(["git", "-C", str(path), "status", "--short", "--ignored"], capture_output=True, text=True,
                        check=True).stdout
    return st.strip() == ""


def replay_clone(tmp: Path, name: str, commit: str) -> dict[str, Any]:
    root = make_clone(tmp, name, commit)
    rec: dict[str, Any] = {"commit": commit, "head_after_checkout": subprocess.run(
        ["git", "-C", str(root), "rev-parse", "HEAD"], capture_output=True, text=True, check=True).stdout.strip(),
        "clean_before": clone_status_clean(root), "cwd": "<clone root>"}
    for key, cmd, extra in DOC_CMDS:
        rec[key] = {"command": " ".join(f"{k}={v}" for k, v in sorted(extra.items())).strip() + (" " if extra else "")
                    + "nice -n 10 " + " ".join(cmd), **run_doc(cmd, root, extra)}
    rec["pytest"].update(parse_pytest(rec["pytest"]["stdout_last_lines"]))
    rec["clean_after"] = clone_status_clean(root)
    rec["lean_file_blob"] = subprocess.run(["git", "-C", str(root), "rev-parse", f"HEAD:{W48_LANE}/{LEAN_REL}"],
                                           capture_output=True, text=True, check=True).stdout.strip()
    if name == "audit":
        rec["lean_independent"] = independent_lean((root / W48_LANE / LEAN_REL).read_text(encoding="utf-8"),
                                                   (root / W48_LANE / "verify_lean.py").read_text(encoding="utf-8"))
    return rec


def full_replay() -> dict[str, Any]:
    tmp = Path(tempfile.mkdtemp(prefix="w49xcosmo-"))
    try:
        audit = replay_clone(tmp, "audit", AUDIT)
        main = replay_clone(tmp, "main", BASE)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return {"audit_clone": audit, "main_clone": main,
            "claimed": {"pytest_tests": TGT["claimed_pytest_tests"], "lean_theorems": TGT["claimed_lean_theorems"],
                        "lean_mutations": TGT["claimed_lean_mutations"]},
            "clone_method": "git clone --no-hardlinks --shared --no-checkout into a temporary directory outside the "
                            "repository, then a detached checkout; removed afterwards",
            "commands_source": f"{W48_LANE}/report.md lines 176-191 (run from the clone root, as documented)"}


def a10_parts(a10: dict[str, Any]) -> dict[str, bool]:
    ind = a10["audit_clone"]["lean_independent"]
    parts = {}
    for side in ("audit_clone", "main_clone"):
        c = a10[side]
        parts[f"{side}_reproduce_check_ok"] = c["reproduce_check"]["exit_code"] == 0
        parts[f"{side}_pytest_ok"] = (c["pytest"]["exit_code"] == 0 and c["pytest"]["failed"] == 0
                                      and c["pytest"]["errors"] == 0 and c["pytest"]["skipped"] == 0
                                      and c["pytest"]["passed"] == TGT["claimed_pytest_tests"])
        parts[f"{side}_verify_lean_check_ok"] = c["verify_lean_check"]["exit_code"] == 0
        parts[f"{side}_hygiene_check_ok"] = c["hygiene_check"]["exit_code"] == 0
        parts[f"{side}_mirror_diff_ok"] = c["mirror_diff"]["exit_code"] == 0
        parts[f"{side}_clean_before"] = bool(c["clean_before"])
    parts["independent_lean_ok"] = bool(
        ind["lean_version_ok"] and ind["compile_rc"] == 0 and ind["errors"] == 0 and ind["warnings"] == 0
        and ind["theorems"] == TGT["claimed_lean_theorems"] and ind["sorry"] == 0 and ind["admit"] == 0
        and ind["axiom_decls"] == 0 and ind["sorryAx_in_axiom_report"] == 0 and ind["axiom_set_ok"]
        and ind["axiom_report_lines"] == ind["theorems"]
        and ind["mutations_total"] == ind["mutations_rejected"] == ind["mutation_targets_unique"]
        == TGT["claimed_lean_mutations"])
    parts["lean_file_same_blob_both_clones"] = a10["audit_clone"]["lean_file_blob"] == a10["main_clone"]["lean_file_blob"]
    return parts


# Parts named in the frozen A10 text (reproduce on both clones, pytest, Lean replay); the
# hygiene and lane/mirror diff parts come from the lead's brief and are reported separately.
EXTRA_PARTS = ("audit_clone_hygiene_check_ok", "main_clone_hygiene_check_ok",
               "audit_clone_mirror_diff_ok", "main_clone_mirror_diff_ok")


def a10_verdicts(parts: dict[str, bool]) -> dict[str, bool]:
    frozen = {k: v for k, v in parts.items() if k not in EXTRA_PARTS}
    return {"fired_frozen_text_parts": not all(frozen.values()),
            "fired_incl_hygiene_and_mirror": not all(parts.values())}


def consistency(rec: dict[str, Any]) -> list[str]:
    errs = []
    a10 = rec["a10"]
    if a10["parts"] != a10_parts(a10):
        errs.append("a10.parts disagree with the recorded replays")
    if a10["fired"] != (not all(a10["parts"].values())) or a10["verdicts"] != a10_verdicts(a10["parts"]):
        errs.append("a10.fired disagrees with its parts")
    committed = json.loads(show_bytes(f"{AUDIT}:{W48_LANE}/results/lean_status.json"))
    if committed["theorem_names"] != a10["audit_clone"]["lean_independent"]["theorem_names"]:
        errs.append("independent Lean theorem names differ from W48 lean_status.json")
    st = lean_static(show_bytes(f"{AUDIT}:{W48_LANE}/{LEAN_REL}").decode("utf-8"))
    if st["theorem_decls"] != a10["audit_clone"]["lean_independent"]["theorems"]:
        errs.append("recorded theorem count differs from a static recount of the committed Lean file")
    blob = render(rec).decode("utf-8")
    if HOME_PREFIX in blob or ("/var" + "/folders/") in blob or re.search(r"(?i)\b(seconds|elapsed|timestamp)\b", blob):
        errs.append("custody.json holds a host path or timing field")
    if bytes([111, 114, 120]).decode() in blob.lower():
        errs.append("custody.json holds the banned token")
    return errs


def render(data: dict[str, Any]) -> bytes:
    return (json.dumps(data, sort_keys=True, indent=1, allow_nan=False) + "\n").encode("utf-8")


def build() -> dict[str, Any]:
    r1 = check_r1()
    a10 = full_replay()
    a10["parts"] = a10_parts(a10)
    a10["verdicts"] = a10_verdicts(a10["parts"])
    a10["fired"] = not all(a10["parts"].values())
    return {"audit_commit": AUDIT, "baseline_main_sha": BASE, "task0_freeze_commit": TASK0,
            "r1": r1, "a10": a10,
            "trigger_text_r1": DESIGN["refute_triggers"]["R1_custody_provenance_broken"],
            "trigger_text_a10": DESIGN["amend_triggers"]["A10_replay_or_portability_failure"]}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--check", action="store_true", help="recompute everything and compare byte-exactly")
    g.add_argument("--quick", action="store_true", help="re-run R1 only and check the recorded A10 block")
    args = ap.parse_args()
    if args.quick:
        rec = json.loads(OUT.read_text(encoding="utf-8"))
        errs = [] if render(check_r1()) == render(rec["r1"]) else ["R1 re-check differs from results/custody.json"]
        errs += consistency(rec)
        print("\n".join(errs) if errs else f"custody quick OK: R1 fired={rec['r1']['r1_fired']}; "
                                            f"A10 fired={rec['a10']['fired']} (recorded)")
        return 1 if errs else 0
    rec = build()
    errs = consistency(rec)
    if errs:
        print("\n".join(errs))
        return 1
    data = render(rec)
    if args.check:
        if not OUT.is_file() or OUT.read_bytes() != data:
            print("results/custody.json differs from the recomputation")
            return 1
        print(f"custody.json reproduces byte-exactly: R1 fired={rec['r1']['r1_fired']}; A10 fired={rec['a10']['fired']}")
        return 0
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_bytes(data)
    print(f"wrote results/custody.json: R1 fired={rec['r1']['r1_fired']} {rec['r1']['broken_by_clause']}; "
          f"A10 fired={rec['a10']['fired']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
