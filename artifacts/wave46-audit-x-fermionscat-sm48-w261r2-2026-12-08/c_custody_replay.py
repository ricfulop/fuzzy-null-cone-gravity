"""Pillar C of W46-XFERMIONSCAT: custody, quarantine and live replay of W45-FERMIONSCAT.

Reads the audited lane only through git objects and a separate local clone. Nothing from the
audited lane is imported: its Python files run as child processes inside the clone, its Lean
file is compiled by this script's own driver, and its mutation list is read with ast.literal_eval
from the committed source text.

Writes results/c_custody_replay.json (no host paths, no timings).
Usage: python -B c_custody_replay.py [--out PATH] [--skip-replay]
"""
from __future__ import annotations

import ast
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
ROOT = LANE.parents[1]
GATE = json.loads((LANE / "design_gate.json").read_text(encoding="utf-8"))
AUD = GATE["audited"]
W45 = AUD["lane_relpath"].rstrip("/")
W45M = AUD["mirror_relpath"].rstrip("/")
FREEZE = AUD["task0_freeze_commit"]
FINAL = AUD["final_commit"]
MAIN = AUD["merged_main_commit"]
QUARANTINE = GATE["git_baseline"]["quarantined_non_ancestors"]
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
FORBIDDEN_LEAN = ("sorry", "admit", "native_decide", "axiom ", "import ")
THREAD_ENV = GATE["compute_policy"]["thread_env"]


def git(*args: str, cwd: Path = ROOT, check: bool = True) -> str:
    res = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True, check=False)
    if check and res.returncode != 0:
        raise RuntimeError(f"git {' '.join(args)} failed: {res.stderr.strip()[:200]}")
    return res.stdout


def is_ancestor(a: str, b: str, cwd: Path = ROOT) -> bool:
    return subprocess.run(["git", "merge-base", "--is-ancestor", a, b], cwd=cwd, check=False).returncode == 0


def tree_map(commit: str, prefix: str, cwd: Path = ROOT) -> dict[str, str]:
    out = git("ls-tree", "-r", commit, "--", prefix + "/", cwd=cwd)
    rows: dict[str, str] = {}
    for line in out.splitlines():
        meta, path = line.split("\t", 1)
        rows[path[len(prefix) + 1:]] = meta.split()[2]
    return rows


def blob(commit: str, path: str, cwd: Path = ROOT) -> str | None:
    res = subprocess.run(["git", "rev-parse", f"{commit}:{path}"], cwd=cwd, capture_output=True, text=True, check=False)
    return res.stdout.strip() if res.returncode == 0 else None


def custody() -> dict[str, Any]:
    frozen = {}
    for rel in AUD["frozen_files"]:
        ids = {c[:8]: blob(c, f"{W45}/{rel}") for c in (FREEZE, FINAL, MAIN)}
        frozen[rel] = {"blobs": ids, "identical": len(set(ids.values())) == 1 and None not in ids.values()}
    c1 = all(v["identical"] for v in frozen.values())
    c2 = is_ancestor(FREEZE, FINAL) and is_ancestor(FINAL, MAIN)
    freeze_files = sorted(p for p in git("show", "--name-only", "--format=", FREEZE).splitlines() if p)
    freeze_tree = tree_map(FREEZE, W45)
    c3_hits = sorted(p for p in freeze_tree if p.startswith(("results/", "figures/")))
    lane_final, lane_main = tree_map(FINAL, W45), tree_map(MAIN, W45)
    mir_final, mir_main = tree_map(FINAL, W45M), tree_map(MAIN, W45M)
    c4 = lane_final == lane_main and mir_final == mir_main
    parity = {
        FINAL[:8]: {"lane_files": len(lane_final), "mirror_files": len(mir_final), "identical": lane_final == mir_final},
        MAIN[:8]: {"lane_files": len(lane_main), "mirror_files": len(mir_main), "identical": lane_main == mir_main},
    }
    c5 = all(v["identical"] for v in parity.values())
    quarantine = {
        q[:8]: {c[:8]: is_ancestor(q, c) for c in (FINAL, MAIN, "HEAD")} for q in QUARANTINE
    }
    c6 = not any(v[FINAL[:8]] or v[MAIN[:8]] for v in quarantine.values())
    author_diff = sorted(
        p for p in git("diff", "--name-only", f"{AUD['author_base_commit']}..{FINAL}").splitlines() if p
    )
    author_scope_ok = all(p.startswith((W45 + "/", W45M + "/")) for p in author_diff)
    return {
        "C1_frozen_files_identical": c1,
        "C2_ancestry_ok": c2,
        "C3_freeze_tree_without_outputs": not c3_hits,
        "C4_lane_unchanged_on_main": c4,
        "C5_lane_mirror_parity": c5,
        "C6_no_quarantined_ancestor": c6,
        "frozen_files": frozen,
        "freeze_commit_files": freeze_files,
        "freeze_tree_output_files": c3_hits,
        "mirror_parity": parity,
        "quarantine_ancestry": quarantine,
        "author_diff_file_count": len(author_diff),
        "author_diff_within_own_prefixes": author_scope_ok,
        "custody_breach": not (c1 and c2 and not c3_hits and c4 and c5 and c6),
    }


def _child_env() -> dict[str, str]:
    env = dict(os.environ)
    env.update(THREAD_ENV)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["ELAN_OFFLINE"] = "1"
    elan = str(Path.home() / ".elan" / "bin")
    env["PATH"] = f"{elan}:{env.get('PATH', '')}"
    return env


def _scrub(text: str, roots: list[str]) -> str:
    for r in roots:
        text = text.replace(r, "<clone>")
    text = re.sub(r"(/Users|/home|/private|/tmp|/var/folders)/[^\s'\"]*", "<path>", text)
    return text


def _run(cmd: list[str], cwd: Path, timeout: int) -> tuple[int, str]:
    res = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, env=_child_env(), timeout=timeout, check=False)
    return res.returncode, (res.stdout + "\n" + res.stderr)


def _last_lines(text: str, roots: list[str], n: int = 3) -> list[str]:
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    return [_scrub(ln, roots)[:240] for ln in lines[-n:]]


def make_clone(base: Path, commit: str, branch: str) -> Path:
    common = Path(git("rev-parse", "--path-format=absolute", "--git-common-dir").strip())
    dest = base / "repo"
    subprocess.run(["git", "clone", "--quiet", "--no-checkout", str(common), str(dest)], check=True)
    subprocess.run(["git", "checkout", "--quiet", "-B", branch, commit], cwd=dest, check=True)
    return dest


def lean_driver(source: str) -> dict[str, Any]:
    def run(src: str) -> subprocess.CompletedProcess[str]:
        # A compile takes a few seconds. A timeout is a hung process, not an outcome, so it is retried;
        # the replay fails closed if three attempts in a row hang. Retries are not recorded.
        for _ in range(3):
            try:
                return subprocess.run(["lean", "-j1", "--stdin"], input=src, text=True, capture_output=True,
                                      env=_child_env(), timeout=300, check=False)
            except subprocess.TimeoutExpired:
                continue
        raise RuntimeError("lean --stdin hung on three consecutive attempts")

    raw_version = subprocess.run(["lean", "--version"], text=True, capture_output=True, env=_child_env(),
                                 check=True).stdout.strip().splitlines()[0]
    # semantic version and toolchain commit only, so the record does not depend on the platform
    mv = re.search(r"version\s+([0-9.]+)", raw_version)
    mc = re.search(r"commit\s+([0-9a-f]{40})", raw_version)
    version = f"{mv.group(1) if mv else 'unknown'} (commit {mc.group(1) if mc else 'unknown'})"
    stripped = re.sub(r"/-.*?-/", "", re.sub(r"--[^\n]*", "", source), flags=re.DOTALL)
    forbidden = [t for t in FORBIDDEN_LEAN if t in stripped]
    namespaces = re.findall(r"^namespace\s+(\S+)", source, flags=re.MULTILINE)
    theorems = re.findall(r"^\s*theorem\s+([A-Za-z0-9_'.]+)", stripped, flags=re.MULTILINE)
    comp = run(source)
    text = comp.stdout + "\n" + comp.stderr
    warnings = [ln for ln in text.splitlines() if "warning" in ln.lower()]
    errors = [ln for ln in text.splitlines() if "error" in ln.lower()]
    ns = namespaces[0] if namespaces else ""
    qual = [f"{ns}.{t}" if ns else t for t in theorems]
    ax_src = source + "\n\n" + "\n".join(f"#print axioms {q}" for q in qual) + "\n"
    ax = run(ax_src)
    axioms_seen: set[str] = set()
    reported = 0
    for line in ax.stdout.splitlines():
        line = line.strip()
        if "does not depend on any axioms" in line:
            reported += 1
        m = re.search(r"depends on axioms: \[(.*)\]$", line)
        if m:
            reported += 1
            axioms_seen.update(a.strip() for a in m.group(1).split(",") if a.strip())
    return {
        "lean_version": version,
        "compile_exit": comp.returncode,
        "warning_lines": len(warnings),
        "error_lines": len(errors),
        "forbidden_tokens": forbidden,
        "theorem_count": len(theorems),
        "axiom_reports": reported,
        "axioms_seen": sorted(axioms_seen),
        "axioms_within_allowed": axioms_seen <= ALLOWED_AXIOMS and ax.returncode == 0 and reported == len(theorems),
        "run": run,
    }


def read_w45_mutations(lean_verify_src: str) -> list[tuple[str, str, str]]:
    tree = ast.parse(lean_verify_src)
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef) and node.name == "_live_mutations":
            for sub in ast.walk(node):
                if isinstance(sub, ast.Return) and sub.value is not None:
                    return [tuple(x) for x in ast.literal_eval(sub.value)]
    raise RuntimeError("mutation list not found")


def replay() -> dict[str, Any]:
    base = Path(tempfile.mkdtemp(prefix="w46x_replay_"))
    roots = [str(base), str(base.resolve())]
    out: dict[str, Any] = {}
    try:
        clone = make_clone(base, FINAL, AUD["author_branch"])
        lane = clone / W45
        rc, text = _run([sys.executable, "-B", "-W", "error", "reproduce.py", "--check"], lane, 7200)
        out["reproduce_check"] = {"exit": rc, "tail": _last_lines(text, roots)}
        rc, text = _run([sys.executable, "-B", "-W", "error", "-m", "pytest", "-q", "-W", "error",
                         "-p", "no:cacheprovider", "tests"], lane, 3600)
        summary = [ln for ln in text.splitlines() if re.search(r"\d+ (passed|failed|error)", ln)]
        m = re.search(r"(\d+) passed", summary[-1]) if summary else None
        bad = re.search(r"(\d+) (failed|error|errors|skipped)", summary[-1]) if summary else None
        # The wall-clock suffix (" in 6.45s") is dropped so the pinned record holds no timing.
        tidy = re.sub(r"\s+in\s+[0-9.]+s\b.*$", "", summary[-1].strip()) if summary else ""
        out["pytest"] = {"exit": rc, "passed": int(m.group(1)) if m else 0, "other_outcomes": bool(bad),
                         "summary": _scrub(tidy, roots)}
        rc, text = _run([sys.executable, "-B", "-W", "error", "hygiene.py", "--check"], lane, 1800)
        out["hygiene_check"] = {"exit": rc, "tail": _last_lines(text, roots)}
        rc, text = _run(["git", "status", "--porcelain", "--untracked-files=all"], clone, 120)
        out["clone_clean_after_replay"] = rc == 0 and not text.strip()

        source = (lane / "lean" / "W45FermionScat.lean").read_text(encoding="utf-8")
        drv = lean_driver(source)
        run = drv.pop("run")
        muts = read_w45_mutations((lane / "lean_verify.py").read_text(encoding="utf-8"))
        rows = []
        for name, target, repl in muts:
            unique = source.count(target) == 1
            res = run(source.replace(target, repl, 1)) if unique else None
            rows.append({"name": name, "target_unique": unique, "rejected": bool(res is not None and res.returncode != 0)})
        drv["mutations_total"] = len(rows)
        drv["mutations_rejected"] = sum(r["rejected"] for r in rows)
        drv["mutations"] = rows
        out["lean"] = drv

        main_base = base / "main_diag"
        main_base.mkdir()
        main_clone = make_clone(main_base, MAIN, "main")
        rc, text = _run([sys.executable, "-B", "-W", "error", "reproduce.py", "--check"], main_clone / W45, 7200)
        out["diagnostic_check_on_main"] = {"exit": rc, "tail": _last_lines(text, roots + [str(main_base)])}
    finally:
        shutil.rmtree(base, ignore_errors=True)
    lean = out["lean"]
    out["P1_check_failed"] = out["reproduce_check"]["exit"] != 0
    out["P2_pytest_failed"] = not (out["pytest"]["exit"] == 0 and out["pytest"]["passed"] == AUD["expected_counts"]["pytest_passed"]
                                   and not out["pytest"]["other_outcomes"])
    out["P3_lean_failed"] = not (lean["compile_exit"] == 0 and lean["warning_lines"] == 0 and lean["error_lines"] == 0
                                 and not lean["forbidden_tokens"] and lean["axioms_within_allowed"]
                                 and lean["theorem_count"] == AUD["expected_counts"]["lean_theorems"])
    out["P4_mutations_failed"] = not (lean["mutations_total"] == AUD["expected_counts"]["lean_mutations"]
                                      and lean["mutations_rejected"] == lean["mutations_total"])
    out["replay_breach"] = any(out[k] for k in ("P1_check_failed", "P2_pytest_failed", "P3_lean_failed", "P4_mutations_failed"))
    out["check_not_portable_to_main"] = out["reproduce_check"]["exit"] == 0 and out["diagnostic_check_on_main"]["exit"] != 0
    return out


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    out_path = LANE / "results" / "c_custody_replay.json"
    if "--out" in args:
        out_path = Path(args[args.index("--out") + 1])
    record: dict[str, Any] = {
        "schema_version": "w46_xfermionscat_c_custody_v1",
        "audited_final_commit": FINAL,
        "custody": custody(),
    }
    if "--skip-replay" not in args:
        record["replay"] = replay()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(record, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    c = record["custody"]
    print(f"custody_breach={c['custody_breach']} replay_breach={record.get('replay', {}).get('replay_breach')}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
