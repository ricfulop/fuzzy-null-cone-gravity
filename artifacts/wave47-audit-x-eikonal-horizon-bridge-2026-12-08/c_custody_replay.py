"""Pillar C of W47-XEIKONAL: custody, faithful replay and independent Lean replay of W46-EIKONAL-BRIDGE.

Stages (python c_custody_replay.py <stage>):
  custody  git plumbing only (frozen files, ancestry, freeze tree, lane/mirror parity, quarantine, W45 pins)
           -> results/c_custody.json  (cheap; re-run by reproduce.py --check)
  replay   fresh local clone at the W46 final commit on the W46 author branch name; W46 reproduce.py --check,
           W46 pytest and W46 hygiene; then the same three on a clean clone of the merged main commit
           -> results/c_replay.json
  lean     independent Lean 4.36.0 compile of the W46 certificate from its git blob, theorem count, axiom
           report, sorry and warning scan, and the 20 W46 mutations read from lean_verify.py by AST
           -> results/c_lean.json

The audited lane is never imported; it runs only inside the replay clones as its own process.
"""
from __future__ import annotations

import ast
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import audit_common as AC  # noqa: E402

FROZEN = AC.AUD["frozen_files"]
EXPECT = AC.AUD["expected_counts"]
QUAR = AC.GATE["git_baseline"]["quarantined_non_ancestors"]
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


# ----------------------------------------------------------------------------------------------- custody
def _blob_id(commit: str, rel: str) -> str | None:
    res = AC.git("rev-parse", f"{commit}:{rel}")
    return res.stdout.strip() if res.returncode == 0 else None


def custody() -> dict[str, Any]:
    lane, mirror = AC.W46_LANE_REL, AC.W46_MIRROR_REL
    commits = {"freeze": AC.W46_FREEZE, "final": AC.W46_FINAL, "main": AC.MAIN}

    # C1 frozen-file bytes
    c1_rows = {}
    for f in FROZEN:
        ids = {k: _blob_id(c, f"{lane}/{f}") for k, c in commits.items()}
        c1_rows[f] = {"blob_ids": ids, "identical": len({*ids.values()}) == 1 and None not in ids.values()}
    c1_ok = all(r["identical"] for r in c1_rows.values())

    # C2 ancestry
    c2 = {
        "freeze_ancestor_of_final": AC.is_ancestor(AC.W46_FREEZE, AC.W46_FINAL),
        "final_ancestor_of_main": AC.is_ancestor(AC.W46_FINAL, AC.MAIN),
        "base_ancestor_of_freeze": AC.is_ancestor(AC.W46_BASE, AC.W46_FREEZE),
    }
    c2_ok = c2["freeze_ancestor_of_final"] and c2["final_ancestor_of_main"]

    # C3 freeze tree holds no outputs
    freeze_tree = sorted(AC.tree_blobs(AC.W46_FREEZE, lane))
    c3_outputs = [p for p in freeze_tree if p.startswith("results/") or p.startswith("figures/")]
    c3_ok = not c3_outputs

    # C4 lane and mirror unchanged final -> main
    c4_diff = AC.git_ok("diff", "--name-only", AC.W46_FINAL, AC.MAIN, "--", lane + "/", mirror + "/").split()
    c4_ok = not c4_diff

    # C5 lane-mirror parity at final and main
    c5 = {}
    for key in ("final", "main"):
        lb = AC.tree_blobs(commits[key], lane)
        mb = AC.tree_blobs(commits[key], mirror)
        c5[key] = {
            "lane_files": len(lb),
            "mirror_files": len(mb),
            "only_in_lane": sorted(set(lb) - set(mb)),
            "only_in_mirror": sorted(set(mb) - set(lb)),
            "differing": sorted(k for k in set(lb) & set(mb) if lb[k] != mb[k]),
        }
        c5[key]["identical"] = not (c5[key]["only_in_lane"] or c5[key]["only_in_mirror"] or c5[key]["differing"])
    c5_ok = all(r["identical"] and r["lane_files"] == EXPECT["lane_files"] and r["mirror_files"] == EXPECT["mirror_files"]
                for r in c5.values())

    # C6 quarantine
    c6 = {f"{q[:8]}_ancestor_of_{k}": AC.is_ancestor(q, commits[k]) for q in QUAR for k in ("final", "main")}
    c6_ok = not any(c6.values())

    # C7 W45 pins recorded in the W46 gate
    w46_gate = AC.load_strict_json_text(AC.git_text(AC.W46_FINAL, f"{lane}/design_gate.json"))
    pins = w46_gate["pinned_read_only_inputs_sha256"]
    c7_rows = {}
    for rel, want in sorted(pins.items()):
        got = {k: AC.sha256_bytes(AC.git_blob(commits[k], rel)) for k in ("final", "main")}
        c7_rows[rel] = {"pinned": want, "final": got["final"], "main": got["main"],
                        "ok": got["final"] == want and got["main"] == want}
    c7_ok = all(r["ok"] for r in c7_rows.values())

    flags = {"C1": c1_ok, "C2": c2_ok, "C3": c3_ok, "C4": c4_ok, "C5": c5_ok, "C6": c6_ok, "C7": c7_ok}
    return {
        "schema_version": "w47_xeikonal_custody_v1",
        "commits": commits,
        "C1_frozen_files": c1_rows,
        "C2_ancestry": c2,
        "C3_freeze_tree_files": freeze_tree,
        "C3_freeze_tree_outputs": c3_outputs,
        "C4_lane_or_mirror_paths_changed_final_to_main": c4_diff,
        "C5_lane_mirror_parity": c5,
        "C6_quarantine_ancestry": c6,
        "C7_w46_pinned_w45_inputs": c7_rows,
        "condition_ok": flags,
        "custody_breach": not all(flags.values()),
    }


# ----------------------------------------------------------------------------------------------- replay
_COUNT_RE = re.compile(r"(\d+) (passed|failed|errors?|skipped|xfailed|xpassed|warnings?|deselected)")


def pytest_counts(text: str) -> dict[str, int]:
    tail = [ln for ln in text.strip().splitlines() if ln.strip()]
    last = tail[-1] if tail else ""
    out = {"passed": 0, "failed": 0, "errors": 0, "skipped": 0, "xfailed": 0, "xpassed": 0, "warnings": 0,
           "deselected": 0}
    for n, kind in _COUNT_RE.findall(last):
        key = {"error": "errors", "warning": "warnings"}.get(kind, kind)
        out[key] = int(n)
    return out


def _json_tail(text: str) -> Any:
    idx = text.find("\n{")
    start = 0 if text.lstrip().startswith("{") else (idx + 1 if idx >= 0 else -1)
    if start < 0:
        return None
    try:
        return AC.load_strict_json_text(text[start:])
    except ValueError:
        return None


def _clone(dest: Path, commit: str, branch: str) -> None:
    r = AC.run(["git", "clone", "--quiet", "--no-checkout", str(AC.REPO), str(dest)], timeout=1800)
    if r.returncode != 0:
        raise RuntimeError(f"clone failed: {r.stderr.strip()}")
    r = AC.run(["git", "checkout", "--quiet", "-B", branch, commit], cwd=dest, timeout=1800)
    if r.returncode != 0:
        raise RuntimeError(f"checkout failed: {r.stderr.strip()}")


def _run_w46_commands(clone: Path) -> dict[str, Any]:
    lane = clone / AC.W46_LANE_REL
    py = sys.executable
    env = AC.child_env()
    out: dict[str, Any] = {}

    rc = AC.run([py, "-B", "-W", "error", "reproduce.py", "--check"], cwd=lane, env=env, timeout=4 * 3600)
    doc = _json_tail(rc.stdout)
    out["reproduce_check"] = {
        "returncode": rc.returncode,
        "checks": (doc or {}).get("checks"),
        "verdict": (doc or {}).get("verdict"),
        "sub_verdict": (doc or {}).get("sub_verdict"),
        "pytest_counts": pytest_counts((doc or {}).get("pytest_summary") or ""),
        "stderr_tail": [ln for ln in rc.stderr.strip().splitlines()[-6:]],
    }

    pt = AC.run([py, "-B", "-W", "error", "-m", "pytest", "-q", "-p", "no:cacheprovider", "tests"], cwd=lane, env=env,
                timeout=2 * 3600)
    out["pytest"] = {"returncode": pt.returncode, "counts": pytest_counts(pt.stdout),
                     "failed_tests": sorted(set(re.findall(r"^FAILED (\S+)", pt.stdout, re.M)))}

    hy = AC.run([py, "-B", "-W", "error", "hygiene.py", "--require-mirror"], cwd=lane, env=env, timeout=3600)
    out["hygiene"] = {"returncode": hy.returncode, "flags": _json_tail(hy.stdout)}

    st = AC.run(["git", "status", "--porcelain", "--untracked-files=all"], cwd=clone)
    changed = sorted({ln[3:] for ln in st.stdout.splitlines() if ln.strip()})
    out["tree_after_runs"] = {"clean": not changed, "changed_paths": changed}
    for p in sorted(clone.rglob("__pycache__")):
        shutil.rmtree(p, ignore_errors=True)
    return out


def replay(scratch: Path | None = None) -> dict[str, Any]:
    base = Path(tempfile.mkdtemp(prefix="w47x-replay-", dir=None if scratch is None else str(scratch)))
    try:
        faithful = base / "faithful"
        _clone(faithful, AC.W46_FINAL, AC.AUD["author_branch"])
        head = AC.git_ok("rev-parse", "HEAD", cwd=faithful).strip()
        branch = AC.git_ok("rev-parse", "--abbrev-ref", "HEAD", cwd=faithful).strip()
        res_f = _run_w46_commands(faithful)

        on_main = base / "main"
        _clone(on_main, AC.MAIN, "main")
        head_m = AC.git_ok("rev-parse", "HEAD", cwd=on_main).strip()
        res_m = _run_w46_commands(on_main)
    finally:
        shutil.rmtree(base, ignore_errors=True)

    def _passes(r: dict[str, Any]) -> dict[str, bool]:
        c = r["pytest"]["counts"]
        return {
            "P1_reproduce_check_exit0": r["reproduce_check"]["returncode"] == 0,
            "P2_pytest_exactly_34_passed": (r["pytest"]["returncode"] == 0 and c["passed"] == EXPECT["pytest_passed"]
                                            and c["failed"] == 0 and c["errors"] == 0 and c["skipped"] == 0),
            "hygiene_exit0": r["hygiene"]["returncode"] == 0,
        }

    return {
        "schema_version": "w47_xeikonal_replay_v1",
        "python": AC.python_tag(),
        "faithful_clone": {"head": head, "branch": branch, **res_f, "conditions": _passes(res_f)},
        "main_clone": {"head": head_m, "branch": "main", **res_m, "conditions": _passes(res_m)},
    }


# ----------------------------------------------------------------------------------------------- lean
def _strip_lean_comments(src: str) -> str:
    out = re.sub(r"/-.*?-/", "", src, flags=re.S)
    return re.sub(r"--[^\n]*", "", out)


def parse_w46_mutations(source: str) -> list[tuple[str, str, str]]:
    tree = ast.parse(source)
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef) and node.name == "_live_mutations":
            for sub in ast.walk(node):
                if isinstance(sub, ast.Return) and isinstance(sub.value, ast.List):
                    rows = []
                    for elt in sub.value.elts:
                        if not (isinstance(elt, ast.Tuple) and len(elt.elts) == 3
                                and all(isinstance(e, ast.Constant) and isinstance(e.value, str) for e in elt.elts)):
                            raise ValueError("unexpected mutation literal")
                        rows.append(tuple(e.value for e in elt.elts))
                    return rows
    raise ValueError("_live_mutations not found")


def _lean_stdin(source: str, timeout: float = 300.0) -> subprocess.CompletedProcess[str]:
    last: Exception | None = None
    for _ in range(3):
        try:
            return AC.run([AC.lean_binary(), "-j1", "--stdin"], input_text=source, env=AC.lean_env(), timeout=timeout)
        except subprocess.TimeoutExpired as exc:  # retry a hung compile
            last = exc
    raise RuntimeError(f"lean timed out three times: {last}")


def lean() -> dict[str, Any]:
    rel = f"{AC.W46_LANE_REL}/{AC.AUD['lean_file']}"
    src = AC.git_text(AC.W46_FINAL, rel)
    stripped = _strip_lean_comments(src)
    ns_m = re.search(r"^namespace\s+(\S+)", src, re.M)
    ns = ns_m.group(1) if ns_m else ""
    theorems = re.findall(r"^\s*theorem\s+([A-Za-z0-9_'.]+)", stripped, re.M)
    lemmas = re.findall(r"^\s*lemma\s+", stripped, re.M)
    forbidden = {t: bool(re.search(rf"\b{t}\b", stripped)) for t in ("sorry", "admit", "native_decide")}
    imports = re.findall(r"^\s*import\s+\S+", stripped, re.M)
    axiom_decls = re.findall(r"^\s*axiom\s+\S+", stripped, re.M)

    comp = _lean_stdin(src)
    msgs = (comp.stdout + "\n" + comp.stderr).splitlines()
    warnings = [m for m in msgs if "warning" in m.lower()]
    errors = [m for m in msgs if "error" in m.lower()]

    ax_src = src + "\n\n" + "\n".join(f"#print axioms {ns}.{t}" for t in theorems) + "\n"
    ax = _lean_stdin(ax_src)
    ax_map: dict[str, list[str]] = {}
    for line in ax.stdout.splitlines():
        line = line.strip()
        m0 = re.match(rf"^'{re.escape(ns)}\.([^']+)' does not depend on any axioms$", line)
        m1 = re.match(rf"^'{re.escape(ns)}\.([^']+)' depends on axioms: \[(.*)\]$", line)
        if m0:
            ax_map[m0.group(1)] = []
        elif m1:
            ax_map[m1.group(1)] = sorted(a.strip() for a in m1.group(2).split(",") if a.strip())
    used = sorted({a for v in ax_map.values() for a in v})

    muts = parse_w46_mutations(AC.git_text(AC.W46_FINAL, f"{AC.W46_LANE_REL}/lean_verify.py"))
    mut_rows = []
    for name, target, repl in muts:
        count = src.count(target)
        row: dict[str, Any] = {"mutation": name, "target_occurrences": count}
        if count != 1:
            row.update({"applied": False, "rejected": False})
        else:
            res = _lean_stdin(src.replace(target, repl, 1))
            first_err = next((m for m in (res.stdout + "\n" + res.stderr).splitlines() if "error" in m.lower()), "")
            row.update({"applied": True, "returncode": res.returncode, "rejected": res.returncode != 0,
                        "first_error": first_err[:200]})
        mut_rows.append(row)
    rejected = sum(1 for r in mut_rows if r["rejected"])

    p3_ok = (comp.returncode == 0 and not warnings and not errors and not any(forbidden.values())
             and set(used) <= ALLOWED_AXIOMS and len(theorems) == EXPECT["lean_theorems"]
             and len(ax_map) == len(theorems) and not imports and not axiom_decls)
    return {
        "schema_version": "w47_xeikonal_lean_replay_v1",
        "lean_version": AC.lean_version(),
        "lean_file": rel,
        "lean_file_sha256": AC.sha256_bytes(src.encode("utf-8")),
        "namespace": ns,
        "theorem_count": len(theorems),
        "lemma_keyword_count": len(lemmas),
        "imports": imports,
        "axiom_declarations": axiom_decls,
        "forbidden_tokens": forbidden,
        "compile_returncode": comp.returncode,
        "warnings": warnings,
        "errors": errors,
        "axioms_used": used,
        "theorems_without_axioms": sum(1 for v in ax_map.values() if not v),
        "axiom_report_complete": len(ax_map) == len(theorems),
        "mutations": mut_rows,
        "mutations_total": len(mut_rows),
        "mutations_rejected": rejected,
        "conditions": {
            "P3_independent_compile_clean": p3_ok,
            "P4_all_mutations_rejected": rejected == EXPECT["lean_mutations"] == len(mut_rows),
        },
    }


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    stage = args[0] if args else "custody"
    if stage == "custody":
        doc = custody()
        AC.write_json(AC.RESULTS / "c_custody.json", doc)
        print(AC.dumps_strict(doc["condition_ok"]))
        return 0
    if stage == "replay":
        scratch = Path(args[1]) if len(args) > 1 else None
        doc = replay(scratch)
        AC.write_json(AC.RESULTS / "c_replay.json", doc)
        print(AC.dumps_strict({"faithful": doc["faithful_clone"]["conditions"], "main": doc["main_clone"]["conditions"]}))
        return 0
    if stage == "lean":
        doc = lean()
        AC.write_json(AC.RESULTS / "c_lean.json", doc)
        print(AC.dumps_strict({**doc["conditions"], "theorems": doc["theorem_count"],
                               "mutations_rejected": doc["mutations_rejected"], "axioms": doc["axioms_used"]}))
        return 0
    raise SystemExit(f"unknown stage {stage!r}")


if __name__ == "__main__":
    raise SystemExit(main())
