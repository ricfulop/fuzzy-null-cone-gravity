"""Probe A: custody, isolated replay of the audited R4 lane, and the tamper suite.

Writes results/parts/a_replay.json (every probe_a criterion key) and results/parts/a_tampers.json
(per-vector table). The replay runs inside a temporary detached `git worktree` of the baseline in a
scratch directory, which is removed at the end.

    python3 exploratory/wave51_audit_x_unified_desert_cosmo_r4/probe_a.py [--work-dir DIR]
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import xml.etree.ElementTree as ET

import isolated as iso
import tamper

EXP = iso.PINS["replay_expectations"]
CUSTODY_START = iso.LANE / "results" / "custody_start.json"
REFLOG_MARK = "branch: Created from"


# ---------------------------------------------------------------- custody (read-only git)
def _reflog_creation_point(branch: str) -> str | None:
    proc = iso.git("reflog", "show", "--date=iso", branch, check=False)
    if proc.returncode != 0:
        return None
    for line in proc.stdout.splitlines():
        if REFLOG_MARK in line and "@{" in line:
            return line.split("@{", 1)[1].split("}:", 1)[0]
    return None


def custody() -> tuple[dict, dict]:
    start = iso.load_json(CUSTODY_START)["observed_at_start"]
    recorded = start["origin_main"]
    created = _reflog_creation_point(start["branch"])
    at_start = None
    if created is not None:
        proc = iso.git("rev-parse", "--verify", "-q", f"refs/remotes/origin/main@{{{created}}}", check=False)
        at_start = proc.stdout.strip() or None
    fallback = at_start is None
    if fallback:
        value = recorded
    elif at_start == recorded:
        value = at_start
    else:
        value = f"CUSTODY_DISAGREEMENT_reflog_{at_start}_recorded_{recorded}"

    now = iso.git("rev-parse", "refs/remotes/origin/main").stdout.strip()
    now_subject = iso.git("log", "-1", "--format=%s", now).stdout.strip()
    parent = iso.git("rev-parse", f"{now}^", check=False).stdout.strip()
    is_anc = iso.git("merge-base", "--is-ancestor", iso.BASELINE, now, check=False).returncode
    touched = sorted({"/".join(p.split("/")[:2]) for p in
                      iso.git("diff", "--name-only", iso.BASELINE, now).stdout.split()}) if now != iso.BASELINE else []

    codes = {}
    for sha in iso.GATE["forbidden_ancestors"]:
        codes[sha] = iso.git("merge-base", "--is-ancestor", sha, "HEAD", check=False).returncode
    nonanc = sum(1 for rc in codes.values() if rc == 1)

    meas = {"I_custody_origin_main": value, "I_custody_forbidden_nonancestors": nonanc}
    diag = {
        "origin_main_rule": (
            "origin/main at audit start = refs/remotes/origin/main resolved at the reflog time of this "
            "research branch's 'Created from' entry, required to equal results/custody_start.json "
            "observed_at_start.origin_main (no fetch by this probe)"
        ),
        "origin_main_from_reflog": at_start,
        "origin_main_recorded_at_start": recorded,
        "reflog_entry_unavailable_used_recorded_value": fallback,
        "origin_main_now": now,
        "origin_main_now_subject": now_subject,
        "origin_main_now_parent": parent,
        "baseline_is_ancestor_of_origin_main_now_exit": is_anc,
        "baseline_to_origin_main_now_touched_dirs": touched,
        "forbidden_ancestor_is_ancestor_exit_codes": codes,
    }
    return meas, diag


# ---------------------------------------------------------------- replay steps
def _tracked(checkout: iso.Checkout, rel: str) -> list[str]:
    out = iso.git("ls-files", "-z", "--", rel, repo=checkout.path).stdout
    prefix = rel.rstrip("/") + "/"
    return sorted(p[len(prefix):] for p in out.split("\0") if p)


def mirror_parity(checkout: iso.Checkout) -> tuple[dict, dict]:
    lane_files = _tracked(checkout, iso.R4_REL)
    mirror_files = _tracked(checkout, iso.MIRROR_REL)
    diffs = sorted(set(lane_files) ^ set(mirror_files))
    for rel in sorted(set(lane_files) & set(mirror_files)):
        a = (checkout.path / iso.R4_REL / rel).read_bytes()
        b = (checkout.path / iso.MIRROR_REL / rel).read_bytes()
        if a != b:
            diffs.append(rel)
    meas = {"A_replay_mirror_files": len(lane_files) + len(mirror_files),
            "A_replay_mirror_diffs": len(diffs)}
    return meas, {"lane_tracked": len(lane_files), "mirror_tracked": len(mirror_files),
                  "mirror_diff_paths": sorted(diffs)}


def pins(checkout: iso.Checkout) -> tuple[dict, dict]:
    lane = checkout.lane
    task0 = {rel: iso.sha256_file(lane / rel) for rel in iso.PINS["task0_sha256"]}
    artifacts = {rel: iso.sha256_file(lane / rel) for rel in iso.PINS["artifact_sha256"]}
    meas = {
        "A_replay_spark_sha_boxes": iso.sha256_file(lane / "results" / "spark_boxes.json"),
        "A_replay_spark_sha_controls": iso.sha256_file(lane / "results" / "spark_controls.json"),
        "A_replay_task0_identical": task0 == iso.PINS["task0_sha256"],
    }
    diag = {"task0_sha256": task0,
            "artifact_sha256_match": {rel: artifacts[rel] == iso.PINS["artifact_sha256"][rel] for rel in artifacts}}
    return meas, diag


def pytest_replay(checkout: iso.Checkout, work, log) -> tuple[dict, dict]:
    junit = work / "r4_pytest_junit.xml"
    if junit.exists():
        junit.unlink()
    proc = iso.run([sys.executable, "-m", "pytest", "-W", "error", "-p", "no:cacheprovider", "-q",
                    f"--junitxml={junit}"], cwd=checkout.lane, timeout=2400, log=log)
    counts = {"tests": 0, "failures": 0, "errors": 0, "skipped": 0}
    parsed = junit.exists()
    if parsed:
        root = ET.fromstring(junit.read_bytes())
        for case in root.iter("testcase"):
            counts["tests"] += 1
            tags = {child.tag for child in case}
            counts["failures"] += "failure" in tags
            counts["errors"] += "error" in tags
            counts["skipped"] += "skipped" in tags
    passed = counts["tests"] - counts["failures"] - counts["errors"] - counts["skipped"]
    not_passed = counts["tests"] - passed if parsed else EXP["pytest_tests"]
    return ({"A_replay_pytest_passed": passed, "A_replay_pytest_not_passed": not_passed},
            {"pytest_exit": proc.returncode, "pytest_counts": counts, "junit_parsed": parsed,
             "pytest_command": "python3 -m pytest -W error -p no:cacheprovider (cwd = R4 lane in the checkout)"})


def reproduce_replay(checkout: iso.Checkout, lean_bin, log) -> tuple[dict, dict]:
    env = iso.child_env(lean_bin.parent if lean_bin else None)
    proc = iso.run([sys.executable, "reproduce.py", "--check"], cwd=checkout.lane, timeout=3000, env=env, log=log)
    summary = None
    try:
        summary = json.loads(proc.stdout)
    except (ValueError, TypeError):
        summary = None
    keep = ("verdict", "lean_theorems", "lean_mutations_killed", "ward_checks_passed", "figures_verified",
            "hygiene_hits", "box_pass_counts") if isinstance(summary, dict) else ()
    return ({"A_replay_reproduce_exit": proc.returncode},
            {"reproduce_summary": {k: summary[k] for k in keep if k in summary} if keep else None})


def lean_replay(checkout: iso.Checkout, lean_bin, log) -> tuple[dict, dict]:
    if lean_bin is None:
        return ({"A_replay_lean_theorems": 0, "A_replay_lean_mutations_killed": 0},
                {"lean": "Lean 4.36.0 not found (env LEAN, PATH, elan toolchain dir)"})
    res = iso.lean_in_child(checkout, lean_bin, log=log)
    meas = {"A_replay_lean_theorems": int(res.get("theorems", 0)),
            "A_replay_lean_mutations_killed": int(res.get("mutations_killed", 0))}
    diag = {"lean_ok": res.get("ok"), "lean_mutations_total": res.get("mutations_total"),
            "lean_sorry": res.get("sorry"), "lean_imports": res.get("imports"),
            "lean_axioms": res.get("axioms"), "lean_error": res.get("error")}
    return meas, diag


# ---------------------------------------------------------------- main
def run_probe(work) -> tuple[dict, dict, dict]:
    log = work / "probe_a.log"
    meas, diag = custody()
    co = iso.Checkout(work, "r4_replay").create()
    suite = None
    try:
        for step in (mirror_parity, pins):
            m, d = step(co)
            meas.update(m)
            diag.update(d)
        lean_bin = iso.find_lean()
        diag["lean_found"] = lean_bin is not None
        for step, args in ((pytest_replay, (work, log)), (reproduce_replay, (lean_bin, log)),
                           (lean_replay, (lean_bin, log))):
            m, d = step(co, *args)
            meas.update(m)
            diag.update(d)
        suite = tamper.run_suite(co, log=log)
    finally:
        co.remove()
    meas["I_replay_checkout_removed"] = co.removed()
    meas.update(suite["measurements"])
    diag["tamper"] = suite["diagnostics"]
    return meas, diag, suite


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work-dir", default=None, help="scratch directory for the checkout and logs")
    args = ap.parse_args()
    work = iso.make_work_dir(args.work_dir, "probe-a-")
    meas, diag, suite = run_probe(work)
    wanted = sorted(c["key"] for c in iso.GATE["criteria"] if c["source"] == "probe_a")
    missing = sorted(set(wanted) - set(meas))
    extra = sorted(set(meas) - set(wanted))
    if missing or extra:
        raise SystemExit(f"probe_a key mismatch: missing {missing}, extra {extra}")
    parts = iso.LANE / "results" / "parts"
    iso.write_part(parts / "a_replay.json", iso.part_file("probe_a.py", {k: meas[k] for k in wanted}, diag))
    iso.write_part(parts / "a_tampers.json", iso.part_file(
        "tamper.py", {}, suite["diagnostics"] | {"measurements_in_a_replay": suite["measurements"]}))
    print(iso.lane_json_text({k: meas[k] for k in wanted}), end="")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except subprocess.CalledProcessError as exc:
        raise SystemExit(f"git step failed: {exc.cmd[3:]} exit {exc.returncode}") from None
