"""Comprehensive hygiene, PDF-stream, git-scope, mirror, and Task-0 freeze auditor
for Wave 45 Track 3 (W45-FERMIONSCAT).

Scans every file in the lane (and mirror when present) for:
  * banned internal harness token (constructed programmatically so this file stays clean),
  * host filesystem path leaks,
  * non-finite JSON constants,
  * Python bytecode artifacts (__pycache__, *.pyc),
  * per-stream /Filter-decoded PDF streams,
  * git baseline, quarantined non-ancestors, strict allowed write paths, and Task-0 freeze immutability,
  * pinned read-only input SHA-256 integrity (including AMD-01 acceptance and W26-1R2 BOUNDS_SHA256).

Writes results/hygiene.json.
"""
from __future__ import annotations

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
ALLOWED_WRITE_PREFIXES = (
    "exploratory/wave45_fermionscat_sm48_chiral_w261r2/",
    "artifacts/wave45-fermionscat-sm48-chiral-w261r2-2026-12-08/",
)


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
        if "__pycache__" in p.parts or p.suffix == ".pyc" or ".pytest_cache" in p.parts:
            violations.append({"path": rel, "issue": "bytecode_or_cache_artifact"})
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
    base_is_anc = _git("merge-base", "--is-ancestor", C.BASE_COMMIT, "HEAD").returncode == 0
    freeze_is_anc = _git("merge-base", "--is-ancestor", C.FREEZE_COMMIT, "HEAD").returncode == 0
    quarantine_exit = {q: _git("merge-base", "--is-ancestor", q, "HEAD").returncode for q in C.QUARANTINED}
    quarantine_clean = all(code == 1 for code in quarantine_exit.values())

    # Check all paths modified between BASE_COMMIT and working tree (committed + staged + unstaged + untracked)
    diff_committed = _git("diff", "--name-only", C.BASE_COMMIT, "HEAD").stdout.splitlines()
    diff_work = _git("diff", "--name-only").stdout.splitlines()
    diff_staged = _git("diff", "--cached", "--name-only").stdout.splitlines()
    untracked = _git("ls-files", "--others", "--exclude-standard").stdout.splitlines()
    all_changed = sorted({p for p in (diff_committed + diff_work + diff_staged + untracked) if p})
    out_of_scope = [p for p in all_changed if not any(p.startswith(pref) for pref in ALLOWED_WRITE_PREFIXES)]

    # Check Task-0 freeze immutability byte-for-byte against FREEZE_COMMIT
    freeze_checks: dict[str, bool] = {}
    for rel in FROZEN_RELPATHS:
        repo_rel = f"exploratory/wave45_fermionscat_sm48_chiral_w261r2/{rel}"
        committed_blob = subprocess.run(
            ["git", "show", f"{C.FREEZE_COMMIT}:{repo_rel}"],
            cwd=str(C.REPO),
            capture_output=True,
            check=False,
        )
        disk_path = LANE / rel
        ok = (
            committed_blob.returncode == 0
            and disk_path.exists()
            and committed_blob.stdout == disk_path.read_bytes()
        )
        freeze_checks[rel] = ok

    return {
        "branch": branch,
        "branch_expected": C.BRANCH_NAME,
        "branch_ok": branch == C.BRANCH_NAME,
        "base_commit_is_ancestor": base_is_anc,
        "freeze_commit_is_ancestor": freeze_is_anc,
        "quarantine_exit_codes": quarantine_exit,
        "quarantine_clean": quarantine_clean,
        "changed_file_count": len(all_changed),
        "out_of_scope_files": out_of_scope,
        "file_scope_clean": len(out_of_scope) == 0,
        "frozen_files_unchanged": freeze_checks,
        "frozen_gate_unchanged": all(freeze_checks.values()),
        "baseline_and_quarantine_ok": bool(branch == C.BRANCH_NAME and base_is_anc and freeze_is_anc and quarantine_clean),
    }


def compare_lane_and_mirror(lane_dir: Path = LANE, mirror_dir: Path = C.MIRROR) -> dict[str, Any]:
    if not mirror_dir.exists():
        return {"mirror_exists": False, "identical": False, "only_in_lane": [], "only_in_mirror": [], "differing": []}

    def _files(root: Path) -> dict[str, Path]:
        out: dict[str, Path] = {}
        for p in sorted(root.rglob("*")):
            if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".pyc":
                out[p.relative_to(root).as_posix()] = p
        return out

    f_lane = _files(lane_dir)
    f_mir = _files(mirror_dir)
    only_lane = sorted(set(f_lane) - set(f_mir))
    only_mir = sorted(set(f_mir) - set(f_lane))
    differing = [k for k in sorted(set(f_lane) & set(f_mir)) if f_lane[k].read_bytes() != f_mir[k].read_bytes()]
    return {
        "mirror_exists": True,
        "lane_file_count": len(f_lane),
        "mirror_file_count": len(f_mir),
        "only_in_lane": only_lane,
        "only_in_mirror": only_mir,
        "differing": differing,
        "identical": (len(only_lane) == 0 and len(only_mir) == 0 and len(differing) == 0),
    }


def run_hygiene(*, require_mirror: bool = False, write_output: bool = True) -> dict[str, Any]:
    lane_scan = scan_tree(LANE)
    mirror_scan = scan_tree(C.MIRROR) if C.MIRROR.exists() else {"exists": False, "clean": not require_mirror, "violations": []}
    git_inv = check_git_invariants()
    pins = C.verify_pinned_inputs()
    mirror_cmp = compare_lane_and_mirror(LANE, C.MIRROR)

    hygiene_clean = bool(lane_scan["clean"] and (mirror_scan["clean"] if (C.MIRROR.exists() or require_mirror) else True))
    out = {
        "schema_version": "w45_fermionscat_hygiene_v1",
        "lane_scan": lane_scan,
        "mirror_scan": mirror_scan,
        "mirror_comparison": mirror_cmp,
        "git_invariants": git_inv,
        "pinned_inputs": {"all_pins_ok": pins["all_pins_ok"], "amd01_accepted_ok": pins["amd01_accepted_ok"]},
        "flags": {
            "S.baseline_and_quarantine": git_inv["baseline_and_quarantine_ok"],
            "S.file_scope": git_inv["file_scope_clean"],
            "S.pinned_inputs_and_amd01_verified": bool(pins["all_pins_ok"] and pins["amd01_accepted_ok"]),
            "D.frozen_gate_unchanged": git_inv["frozen_gate_unchanged"],
            "D.hygiene_clean": hygiene_clean,
            "D.mirror_identical": mirror_cmp["identical"],
        },
    }
    if write_output:
        C.write_json(C.RESULTS / "hygiene.json", out)
    return out


if __name__ == "__main__":
    req_m = "--require-mirror" in sys.argv[1:]
    res = run_hygiene(require_mirror=req_m, write_output=True)
    print(C.dumps_strict(res["flags"]))
    if not (
        res["flags"]["S.baseline_and_quarantine"]
        and res["flags"]["S.file_scope"]
        and res["flags"]["S.pinned_inputs_and_amd01_verified"]
        and res["flags"]["D.frozen_gate_unchanged"]
        and res["flags"]["D.hygiene_clean"]
        and (res["flags"]["D.mirror_identical"] if req_m else True)
    ):
        raise SystemExit(1)
