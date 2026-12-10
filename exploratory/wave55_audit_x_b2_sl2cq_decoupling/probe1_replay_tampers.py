"""Probe 1: Fresh single-branch replay of PR #112 and 20 adversarial tamper fixtures."""

from copy import deepcopy
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
TARGET_REL = "exploratory/wave54_b2_sl2cq_decoupling_dynamical"
TARGET_DIR = REPO / TARGET_REL


def _sanitize(text, root_str=""):
    if root_str:
        text = text.replace(root_str, "<TEMP_ROOT>")
    text = re.sub(r"/(?:Users|home|private/tmp|Volumes|mnt)/[^\s\"'`:]+", "<REDACTED_PATH>", text)
    ban = bytes((111, 114, 120)).decode()
    text = re.sub(ban, "<REDACTED>", text, flags=re.IGNORECASE)
    return text.strip()


def _resign_manifest(folder):
    files = {}
    for p in sorted(folder.rglob("*")):
        if not p.is_file() or p.name == "SHA256SUMS":
            continue
        rel = p.relative_to(folder).as_posix()
        files[rel] = hashlib.sha256(p.read_bytes()).hexdigest()
    (folder / "SHA256SUMS").write_text(
        "".join(f"{digest}  {rel}\n" for rel, digest in sorted(files.items()))
    )


def _run_target_verdict_json(target_dir, raw_text):
    with tempfile.TemporaryDirectory(prefix="w55-v-") as tmp:
        ev = Path(tmp) / "evidence.json"
        ev.write_text(raw_text)
        proc = subprocess.run(
            [sys.executable, "-B", str(target_dir / "verdict.py"), str(ev)],
            capture_output=True,
            text=True,
            env={"PATH": "/usr/bin:/bin", "PYTHONDONTWRITEBYTECODE": "1"},
        )
        return proc.returncode, _sanitize(proc.stdout, tmp), _sanitize(proc.stderr, tmp)


def _run_reproduce_fixture(target_dir, mutate_fn):
    with tempfile.TemporaryDirectory(prefix="w55-r-") as tmp:
        copy_dir = Path(tmp) / "target_copy"
        shutil.copytree(target_dir, copy_dir)
        mutate_fn(copy_dir)
        env = dict(
            PATH=os.environ.get("PATH", "/usr/bin:/bin"),
            HOME=os.environ.get("HOME", ""),
            PYTHONDONTWRITEBYTECODE="1",
        )
        t0 = time.monotonic()
        proc = subprocess.run(
            [sys.executable, "-B", str(copy_dir / "reproduce.py"), "--check"],
            capture_output=True,
            text=True,
            env=env,
        )
        elapsed = round(time.monotonic() - t0, 3)
        return (
            proc.returncode,
            _sanitize(proc.stdout, tmp),
            _sanitize(proc.stderr, tmp),
            elapsed,
        )


def run_fresh_clone_replay(repo_root=REPO):
    head_sha = subprocess.check_output(
        ["git", "-C", str(repo_root), "rev-parse", "HEAD"], text=True
    ).strip()
    target_commit = "1332281186733613d9d852473f21dc4da3b4ca6f"
    with tempfile.TemporaryDirectory(prefix="w55-fresh-") as tmp:
        clone_dir = Path(tmp) / "fresh_clone"
        branch_name = "w55_fresh_single"
        subprocess.run(
            ["git", "-C", str(repo_root), "branch", "-f", branch_name, head_sha],
            check=True,
            capture_output=True,
        )
        try:
            subprocess.run(
                [
                    "git",
                    "clone",
                    "--no-local",
                    "--single-branch",
                    "--branch",
                    branch_name,
                    str(repo_root),
                    str(clone_dir),
                ],
                check=True,
                capture_output=True,
                text=True,
            )
        finally:
            subprocess.run(
                ["git", "-C", str(repo_root), "branch", "-D", branch_name],
                check=False,
                capture_output=True,
            )

        is_anc = (
            subprocess.run(
                ["git", "-C", str(clone_dir), "merge-base", "--is-ancestor", target_commit, "HEAD"],
                capture_output=True,
            ).returncode
            == 0
        )
        env = dict(os.environ)
        env["PYTHONDONTWRITEBYTECODE"] = "1"

        t0 = time.monotonic()
        rep = subprocess.run(
            [sys.executable, "-B", str(clone_dir / TARGET_REL / "reproduce.py"), "--check"],
            capture_output=True,
            text=True,
            env=env,
        )
        rep_sec = round(time.monotonic() - t0, 3)

        t1 = time.monotonic()
        pt = subprocess.run(
            [
                sys.executable,
                "-B",
                "-m",
                "pytest",
                "-W",
                "error",
                "-p",
                "no:cacheprovider",
                str(clone_dir / TARGET_REL / "tests"),
            ],
            capture_output=True,
            text=True,
            env=env,
        )
        pt_sec = round(time.monotonic() - t1, 3)

        m_passed = re.search(r"(\d+)\s+passed", pt.stdout)
        passed_count = int(m_passed.group(1)) if m_passed else 0
        return {
            "target_commit_is_ancestor": is_anc,
            "reproduce_returncode": rep.returncode,
            "reproduce_stdout": _sanitize(rep.stdout, tmp),
            "reproduce_stderr": _sanitize(rep.stderr, tmp),
            "reproduce_seconds": rep_sec,
            "pytest_returncode": pt.returncode,
            "pytest_passed": passed_count,
            "pytest_summary": _sanitize(pt.stdout.splitlines()[-1] if pt.stdout else "", tmp),
            "pytest_seconds": pt_sec,
            "passed": (
                is_anc
                and rep.returncode == 0
                and "check PASS" in rep.stdout
                and pt.returncode == 0
                and passed_count == 23
            ),
        }


def run_tamper_suite(target_dir=TARGET_DIR):
    archived_summary = json.loads((target_dir / "results" / "summary.json").read_text())
    base_ev = deepcopy(archived_summary["evidence"])

    def _ev_case(fid, category, description, mutator):
        ev = deepcopy(base_ev)
        raw_override = mutator(ev)
        raw_text = raw_override if isinstance(raw_override, str) else json.dumps(ev)
        rc, out, err = _run_target_verdict_json(target_dir, raw_text)
        accepted = rc == 0
        return {
            "id": fid,
            "surface": "verdict.py",
            "category": category,
            "description": description,
            "returncode": rc,
            "outcome": "accepted" if accepted else "rejected",
            "verdict_returned": out if accepted else None,
            "error_excerpt": (err.splitlines()[-1] if err else "") if not accepted else "",
            "hardening_bypass": accepted,
        }

    fixtures = []

    # Category A: Standalone verdict.py schema/domain/control checks (10 fixtures)
    fixtures.append(_ev_case(
        "T01_negative_norm", "verdict_schema",
        "Set terminal_commutator = -1e-9 (out-of-domain negative norm).",
        lambda e: e["metrics"].__setitem__("terminal_commutator", -1e-9),
    ))
    fixtures.append(_ev_case(
        "T02_nan_metric", "verdict_schema",
        "Set terminal_exchange = NaN.",
        lambda e: json.dumps(e).replace(
            str(e["metrics"]["terminal_exchange"]), "NaN", 1
        ),
    ))
    fixtures.append(_ev_case(
        "T03_inf_metric", "verdict_schema",
        "Set terminal_resolvent_error = Infinity.",
        lambda e: json.dumps(e).replace(
            str(e["metrics"]["terminal_resolvent_error"]), "Infinity", 1
        ),
    ))
    fixtures.append(_ev_case(
        "T04_bool_as_metric", "verdict_schema",
        "Set classical_edge_identity = false (bool masquerading as 0).",
        lambda e: e["metrics"].__setitem__("classical_edge_identity", False),
    ))
    fixtures.append(_ev_case(
        "T05_missing_metric_key", "verdict_schema",
        "Delete required metric key matter_slope.",
        lambda e: e["metrics"].pop("matter_slope"),
    ))
    fixtures.append(_ev_case(
        "T06_injected_extra_flag", "verdict_schema",
        "Inject undeclared extra key into flags.",
        lambda e: e["flags"].__setitem__("override_gate", True),
    ))
    fixtures.append(_ev_case(
        "T07_duplicate_json_key", "verdict_schema",
        "Pass raw JSON with duplicate schema_version key.",
        lambda e: '{"schema_version": 1, "schema_version": 1, "metrics": '
        + json.dumps(e["metrics"]) + ', "flags": ' + json.dumps(e["flags"]) + "}",
    ))
    fixtures.append(_ev_case(
        "T08_incompatible_proof_flags", "verdict_schema",
        "Set both exact_limit_obstruction=True and joint_limit_certificate=True.",
        lambda e: e["flags"].update(exact_limit_obstruction=True, joint_limit_certificate=True),
    ))
    fixtures.append(_ev_case(
        "T09_failed_classical_control", "verdict_schema",
        "Set classical_edge_identity = 1e-6 (exceeds 1e-9 threshold).",
        lambda e: e["metrics"].__setitem__("classical_edge_identity", 1e-6),
    ))
    fixtures.append(_ev_case(
        "T10_incomplete_finite_grid", "verdict_schema",
        "Set complete_finite_grid = False.",
        lambda e: e["flags"].__setitem__("complete_finite_grid", False),
    ))

    # Category B: Standalone verdict.py semantic gate-enforcement probes (4 fixtures)
    fixtures.append(_ev_case(
        "T11_wrong_sign_matter_slope_partial", "verdict_semantic",
        "Mutate matter_slope from -1.0 to +11.5 (violates design_gate conditional_matter_slope_tolerance=0.02).",
        lambda e: e["metrics"].__setitem__("matter_slope", 11.5),
    ))
    def _mut_t12(e):
        e["metrics"]["matter_slope"] = 11.5
        e["metrics"]["finite_counterexample"] = 1e9
        e["metrics"]["terminal_resolvent_error"] = 1e-4
        e["flags"].update(
            joint_limit_certificate=True,
            principal_measure_identified=True,
            microscopic_stress_derivation=True,
            exact_matter_trace_checks=True,
            exact_limit_obstruction=False,
        )
    fixtures.append(_ev_case(
        "T12_wrong_slope_and_counterexample_promote", "verdict_semantic",
        "Promote to BOUNDARY2_INTERIOR_DECOUPLED despite matter_slope=+11.5 and finite_counterexample=1e9.",
        _mut_t12,
    ))
    fixtures.append(_ev_case(
        "T13_failed_matter_traces_partial", "verdict_semantic",
        "Set exact_matter_trace_checks=False (SM48 anomaly/Gauss failure) while retaining BOUNDARY2_PARTIALLY_SCOPED.",
        lambda e: e["flags"].__setitem__("exact_matter_trace_checks", False),
    ))
    fixtures.append(_ev_case(
        "T14_divergent_resolvent_partial", "verdict_semantic",
        "Set terminal_resolvent_error=1e50 (divergent Jacobi error) while retaining BOUNDARY2_PARTIALLY_SCOPED.",
        lambda e: e["metrics"].__setitem__("terminal_resolvent_error", 1e50),
    ))

    # Category C: Isolated reproduce.py --check forgery fixtures (6 fixtures)
    def _rep_case(fid, category, description, mutate_fn):
        rc, out, err, elapsed = _run_reproduce_fixture(target_dir, mutate_fn)
        accepted = rc == 0
        return {
            "id": fid,
            "surface": "reproduce.py",
            "category": category,
            "description": description,
            "returncode": rc,
            "outcome": "accepted" if accepted else "rejected",
            "verdict_returned": out if accepted else None,
            "error_excerpt": (err.splitlines()[-1] if err else "") if not accepted else "",
            "elapsed_seconds": elapsed,
            "hardening_bypass": accepted,
        }

    def _mut_t15(d):
        p = d / "results" / "sweep.receipt.json"
        rec = json.loads(p.read_text())
        rec["raw_sha256"] = "0" * 64
        p.write_text(json.dumps(rec, indent=2, sort_keys=True) + "\n")

    fixtures.append(_rep_case(
        "T15_altered_spark_raw_digest_unsigned", "reproduce_forgery",
        "Corrupt raw_sha256 in results/sweep.receipt.json without re-signing SHA256SUMS.",
        _mut_t15,
    ))

    def _mut_t16(d):
        p = d / "results" / "sweep.receipt.json"
        rec = json.loads(p.read_text())
        rec["gzip_sha256"] = "f" * 64
        rec["gzip_bytes"] = 1
        rec["chunks"] = 999
        p.write_text(json.dumps(rec, indent=2, sort_keys=True) + "\n")
        _resign_manifest(d)

    fixtures.append(_rep_case(
        "T16_altered_spark_gzip_receipt_resigned", "reproduce_forgery",
        "Corrupt gzip_sha256, gzip_bytes, and chunks in sweep.receipt.json and re-sign SHA256SUMS.",
        _mut_t16,
    ))

    def _mut_t17(d):
        p = d / "results" / "lean.json"
        rec = json.loads(p.read_text())
        rec["mutations_killed"] = 26
        p.write_text(json.dumps(rec, indent=2, sort_keys=True) + "\n")
        _resign_manifest(d)

    fixtures.append(_rep_case(
        "T17_corrupted_lean_ledger_resigned", "reproduce_forgery",
        "Corrupt mutations_killed 27->26 in results/lean.json and re-sign SHA256SUMS.",
        _mut_t17,
    ))

    def _mut_t18(d):
        p = d / "results" / "summary.json"
        rec = json.loads(p.read_text())
        rec["finite_window_fits"]["matter"]["gg"]["slope"] = 5.0
        rec["evidence"]["metrics"]["matter_slope"] = 5.0
        p.write_text(json.dumps(rec, indent=2, sort_keys=True) + "\n")
        _resign_manifest(d)

    fixtures.append(_rep_case(
        "T18_mutated_fitted_exponent_summary_resigned", "reproduce_forgery",
        "Mutate fitted matter.gg.slope from -1.0 to +5.0 in results/summary.json and re-sign SHA256SUMS.",
        _mut_t18,
    ))

    def _mut_t19(d):
        sp = d / "results" / "sweep.json"
        data = json.loads(sp.read_text())
        for row in data["rows"]:
            if (row["area"], row["depth"], row["profile"]) == (262144, 16, "tukey"):
                row["exchange"]["gf"]["edge_block_lower_bound"] *= 100.0
                break
        sp.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n")
        raw = json.dumps(data, allow_nan=False, sort_keys=True, separators=(",", ":")).encode()
        rp = d / "results" / "sweep.receipt.json"
        rec = json.loads(rp.read_text())
        rec["raw_bytes"] = len(raw)
        rec["raw_sha256"] = hashlib.sha256(raw).hexdigest()
        rp.write_text(json.dumps(rec, indent=2, sort_keys=True) + "\n")
        subprocess.run(
            [sys.executable, "-B", str(d / "summary.py"), "--write"],
            check=True,
            capture_output=True,
            env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"},
        )
        _resign_manifest(d)

    fixtures.append(_rep_case(
        "T19_mutated_unpicked_grid_row_resigned", "reproduce_forgery",
        "Mutate unpicked grid cell (A=2^18, N=16, tukey) 100x in sweep.json, refresh raw receipt/summary/manifest.",
        _mut_t19,
    ))

    def _mut_t20(d):
        p = d / "results" / "lean_reference_pins.json"
        pins = json.loads(p.read_text())
        pins["vbm_writes"] = 99
        pins["pins"][0]["source_level_sorry"] = 42
        pins["pins"][0]["sha"] = "deadbeef" * 5
        p.write_text(json.dumps(pins, indent=2, sort_keys=True) + "\n")
        _resign_manifest(d)

    fixtures.append(_rep_case(
        "T20_forged_gigalean_pins_resigned", "reproduce_forgery",
        "Forge vbm_writes=99, source_level_sorry=42, and fake SHA in lean_reference_pins.json and re-sign SHA256SUMS.",
        _mut_t20,
    ))

    rejected = sum(1 for f in fixtures if f["outcome"] == "rejected")
    accepted = sum(1 for f in fixtures if f["outcome"] == "accepted")
    return {
        "total": len(fixtures),
        "rejected": rejected,
        "accepted": accepted,
        "bypasses_found": accepted,
        "fixtures": fixtures,
    }


def run_probe1(include_fresh_clone=True):
    out = {}
    if include_fresh_clone:
        out["fresh_clone_replay"] = run_fresh_clone_replay()
    out["tamper_suite"] = run_tamper_suite()
    return out


if __name__ == "__main__":
    result = run_probe1(include_fresh_clone=True)
    res_dir = HERE / "results"
    res_dir.mkdir(exist_ok=True)
    (res_dir / "probe1_replay_tampers.json").write_text(
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )
    fc = result["fresh_clone_replay"]
    ts = result["tamper_suite"]
    print(
        f"Probe 1 complete | fresh_clone={fc['passed']} (pytest {fc['pytest_passed']}/23, "
        f"reproduce rc={fc['reproduce_returncode']}) | tampers: {ts['rejected']} rejected, "
        f"{ts['accepted']} accepted / {ts['total']} total"
    )
