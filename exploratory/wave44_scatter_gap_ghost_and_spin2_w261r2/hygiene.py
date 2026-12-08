"""Comprehensive hygiene, PDF-stream, git-scope, and Task-0 freeze auditor for W44-SCATTER.

Scans every file in the lane (and mirror when present) for:
- banned internal harness token (constructed programmatically so this file stays clean),
- host filesystem path leaks,
- non-finite JSON constants,
- Python bytecode artifacts (__pycache__, *.pyc),
- PDF streams decoded per-stream according to /Filter (/FlateDecode),
- git baseline, quarantined non-ancestors, strict allowed write paths, and Task-0 freeze immutability.
"""
from __future__ import annotations

import hashlib
import json
import re
import subprocess
import sys
import zlib
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import common as C  # noqa: E402

HOST_PATH_PROBES = (
    "/" + "Users" + "/",
    "/" + "home" + "/",
    "/" + "var" + "/folders/",
    "." + "local/share/",
    "." + "gemini/",
)
FROZEN_RELPATHS = (
    "design_gate.json",
    "verdict.py",
    "tests/test_gate.py",
)
STREAM_RE = re.compile(rb"<<(.*?)>>\s*stream\r?\n(.*?)\r?\nendstream", flags=re.S)


def _git(*args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        ["git", *args],
        cwd=str(C.REPO),
        capture_output=True,
        text=True,
        check=False,
    )


def _scan_pdf_streams(raw: bytes) -> list[str]:
    hits: list[str] = []
    tok = C.BANNED_TOKEN.encode("ascii")
    if tok in raw.lower():
        hits.append("raw_pdf_banned_token")
    for probe in HOST_PATH_PROBES:
        if probe.encode("ascii") in raw:
            hits.append(f"raw_pdf_host_path:{probe}")
    for idx, m in enumerate(STREAM_RE.finditer(raw)):
        hdr, payload = m.group(1), m.group(2)
        decoded = payload
        if b"/FlateDecode" in hdr:
            try:
                decoded = zlib.decompress(payload)
            except zlib.error:
                decoded = payload
        if tok in decoded.lower():
            hits.append(f"pdf_stream_{idx}_banned_token")
        for probe in HOST_PATH_PROBES:
            if probe.encode("ascii") in decoded:
                hits.append(f"pdf_stream_{idx}_host_path")
    return hits


def scan_tree(root: Path) -> dict[str, Any]:
    tok = C.BANNED_TOKEN.lower()
    tok_b = tok.encode("ascii")
    violations: list[dict[str, str]] = []
    file_count = 0
    json_count = 0
    pdf_count = 0
    png_count = 0

    if not root.exists():
        return {"exists": False, "clean": False, "violations": [{"path": root.name, "issue": "missing_dir"}]}

    for p in sorted(root.rglob("*")):
        rel = p.relative_to(root).as_posix()
        if "__pycache__" in p.parts or p.suffix == ".pyc":
            violations.append({"path": rel, "issue": "bytecode_artifact"})
            continue
        if tok in rel.lower():
            violations.append({"path": rel, "issue": "banned_token_in_path"})
        if p.is_dir():
            continue
        file_count += 1
        raw = p.read_bytes()
        if p.suffix.lower() == ".pdf":
            pdf_count += 1
            for issue in _scan_pdf_streams(raw):
                violations.append({"path": rel, "issue": issue})
            continue
        if p.suffix.lower() == ".png":
            png_count += 1
            if tok_b in raw.lower():
                violations.append({"path": rel, "issue": "banned_token_in_png"})
            for probe in HOST_PATH_PROBES:
                if probe.encode("ascii") in raw:
                    violations.append({"path": rel, "issue": "host_path_in_png"})
            continue

        # Text / JSON / source files
        try:
            text = raw.decode("utf-8")
        except UnicodeDecodeError:
            if tok_b in raw.lower():
                violations.append({"path": rel, "issue": "banned_token_in_binary"})
            continue
        if tok in text.lower():
            violations.append({"path": rel, "issue": "banned_token_in_text"})
        for probe in HOST_PATH_PROBES:
            if probe in text:
                violations.append({"path": rel, "issue": "host_path_in_text"})
        if p.suffix.lower() == ".json":
            json_count += 1
            try:
                json.loads(text, parse_constant=C._reject_constant)
            except Exception as exc:  # noqa: BLE001
                violations.append({"path": rel, "issue": f"invalid_strict_json:{exc}"})

    return {
        "exists": True,
        "file_count": file_count,
        "json_count": json_count,
        "pdf_count": pdf_count,
        "png_count": png_count,
        "violations": violations,
        "clean": len(violations) == 0,
    }


def check_git_invariants() -> dict[str, Any]:
    branch = _git("rev-parse", "--abbrev-ref", "HEAD").stdout.strip()
    head = _git("rev-parse", "HEAD").stdout.strip()
    base_ok = _git("merge-base", "--is-ancestor", C.BASE_COMMIT, "HEAD").returncode == 0
    freeze_ok = _git("merge-base", "--is-ancestor", C.FREEZE_COMMIT, "HEAD").returncode == 0

    quarantine_checks = {}
    for sha in C.QUARANTINED:
        rc = _git("merge-base", "--is-ancestor", sha, "HEAD").returncode
        quarantine_checks[sha] = {"exit_code": rc, "excluded_ok": rc == 1}
    all_quarantined_excluded = all(v["excluded_ok"] for v in quarantine_checks.values())

    allowed = tuple(C.DESIGN["git_baseline"]["allowed_write_paths"])
    diff_committed = [
        ln.strip()
        for ln in _git("diff", "--name-only", f"{C.BASE_COMMIT}..HEAD").stdout.splitlines()
        if ln.strip()
    ]
    diff_working = [
        ln.strip()
        for ln in _git("diff", "--name-only").stdout.splitlines()
        if ln.strip()
    ]
    diff_staged = [
        ln.strip()
        for ln in _git("diff", "--cached", "--name-only").stdout.splitlines()
        if ln.strip()
    ]
    untracked = [
        ln.strip()
        for ln in _git("ls-files", "--others", "--exclude-standard").stdout.splitlines()
        if ln.strip()
    ]
    all_touched = sorted(set(diff_committed + diff_working + diff_staged + untracked))
    outside_scope = [p for p in all_touched if not any(p.startswith(pref) for pref in allowed)]

    # Verify Task-0 frozen files byte-identical to FREEZE_COMMIT
    frozen_checks: dict[str, dict[str, Any]] = {}
    frozen_unchanged = True
    lane_prefix = C.DESIGN["lane_relpath"]
    for rel in FROZEN_RELPATHS:
        git_obj = f"{C.FREEZE_COMMIT}:{lane_prefix}/{rel}"
        proc = subprocess.run(
            ["git", "show", git_obj],
            cwd=str(C.REPO),
            capture_output=True,
            check=False,
        )
        disk_path = LANE / rel
        if proc.returncode != 0 or not disk_path.exists():
            frozen_unchanged = False
            frozen_checks[rel] = {"ok": False, "reason": "missing_blob_or_file"}
            continue
        blob_sha = hashlib.sha256(proc.stdout).hexdigest()
        disk_sha = C.sha256_file(disk_path)
        ok = blob_sha == disk_sha
        frozen_unchanged = frozen_unchanged and ok
        frozen_checks[rel] = {"freeze_sha256": blob_sha, "disk_sha256": disk_sha, "ok": ok}

    return {
        "branch": branch,
        "branch_ok": branch == C.BRANCH_NAME,
        "head_commit": head,
        "base_commit_ancestor_ok": base_ok,
        "freeze_commit_ancestor_ok": freeze_ok,
        "quarantine_checks": quarantine_checks,
        "all_quarantined_excluded": all_quarantined_excluded,
        "touched_paths_count": len(all_touched),
        "outside_scope_paths": outside_scope,
        "file_scope_ok": len(outside_scope) == 0,
        "frozen_gate_checks": frozen_checks,
        "frozen_gate_unchanged": frozen_unchanged,
    }


def check_mirror_identical() -> dict[str, Any]:
    if not C.MIRROR.exists():
        return {"mirror_exists": False, "mirror_identical": False, "diffs": ["mirror_missing"]}
    lane_files = {
        p.relative_to(LANE).as_posix(): C.sha256_file(p)
        for p in sorted(LANE.rglob("*"))
        if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".pyc"
    }
    mirror_files = {
        p.relative_to(C.MIRROR).as_posix(): C.sha256_file(p)
        for p in sorted(C.MIRROR.rglob("*"))
        if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".pyc"
    }
    diffs = []
    for k in sorted(set(lane_files) | set(mirror_files)):
        if lane_files.get(k) != mirror_files.get(k):
            diffs.append(k)
    return {
        "mirror_exists": True,
        "lane_file_count": len(lane_files),
        "mirror_file_count": len(mirror_files),
        "diffs": diffs,
        "mirror_identical": len(diffs) == 0 and len(lane_files) > 0,
    }


def run_hygiene(check_mirror: bool = False, write_output: bool = True) -> dict[str, Any]:
    git_info = check_git_invariants()
    pins_info = C.verify_pinned_inputs()
    lane_scan = scan_tree(LANE)
    mirror_scan = scan_tree(C.MIRROR) if (check_mirror or C.MIRROR.exists()) else {"exists": False, "clean": True, "violations": []}
    mirror_cmp = check_mirror_identical() if check_mirror else {"mirror_exists": C.MIRROR.exists(), "mirror_identical": False, "diffs": []}

    hygiene_clean = bool(
        lane_scan["clean"]
        and (mirror_scan["clean"] if mirror_scan["exists"] else True)
    )
    all_scope_ok = bool(
        git_info["branch_ok"]
        and git_info["base_commit_ancestor_ok"]
        and git_info["freeze_commit_ancestor_ok"]
        and git_info["all_quarantined_excluded"]
        and git_info["file_scope_ok"]
        and pins_info["all_pins_ok"]
        and pins_info["amd01_accepted_ok"]
    )
    payload = {
        "schema_version": "w44_scatter_hygiene_v1",
        "git": git_info,
        "pins": pins_info,
        "lane_scan": lane_scan,
        "mirror_scan": mirror_scan,
        "mirror_comparison": mirror_cmp,
        "hygiene_clean": hygiene_clean,
        "all_scope_ok": all_scope_ok,
    }
    if write_output:
        C.write_json(C.RESULTS / "hygiene_audit.json", payload)
    return payload


if __name__ == "__main__":
    chk_m = "--check-mirror" in sys.argv[1:]
    res = run_hygiene(check_mirror=chk_m, write_output=True)
    print(C.dumps_strict({
        "hygiene_clean": res["hygiene_clean"],
        "all_scope_ok": res["all_scope_ok"],
        "frozen_gate_unchanged": res["git"]["frozen_gate_unchanged"],
        "lane_violations": res["lane_scan"]["violations"],
        "mirror_violations": res["mirror_scan"]["violations"],
        "mirror_identical": res["mirror_comparison"]["mirror_identical"],
    }))
    if not (res["hygiene_clean"] and res["all_scope_ok"] and res["git"]["frozen_gate_unchanged"]):
        raise SystemExit(1)
    if chk_m and not res["mirror_comparison"]["mirror_identical"]:
        raise SystemExit(1)
