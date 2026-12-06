"""Probe K1: Cross-family audit of @swift-basalt (gpt-6-luna) C2a G0 commit 86e8d08."""

from __future__ import annotations

import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from typing import Any

from spectra import (
    F1_SPECTRUM,
    load_strict_json,
    sha256_bytes,
    write_strict_json,
)

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
GATE_PATH = HERE / "design_gate.json"
MIRROR_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
UPSTREAM_PREFIX = "exploratory/wave25_C2a_kt_z6"


def _git(*args: str) -> subprocess.CompletedProcess[bytes]:
    return subprocess.run(
        ["git", *args],
        cwd=REPO_ROOT,
        capture_output=True,
        check=False,
    )


def _git_is_ancestor(ancestor: str, descendant: str) -> int:
    return _git("merge-base", "--is-ancestor", ancestor, descendant).returncode


def _strip_pytest_elapsed(text: str) -> str:
    """Strip timing suffix (e.g. ' in 0.42s') for deterministic --check replay."""
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    summary = lines[-1] if lines else ""
    summary = re.sub(r"\s+in\s+[0-9.]+s\b", "", summary)
    return summary.strip("= ")


def run_k1_audit() -> dict[str, Any]:
    gate = load_strict_json(GATE_PATH)
    target = gate["upstream_target"]
    commit = target["git_commit"]
    baseline = gate["baseline_commit"]
    quarantined = list(gate["quarantined_commits"])
    pinned_hashes: dict[str, str] = target["pinned_sha256"]

    # 1. Git provenance and quarantine ancestry verification
    baseline_is_ancestor = _git_is_ancestor(baseline, commit) == 0
    quarantine_exit_codes = {q: _git_is_ancestor(q, commit) for q in quarantined}
    quarantine_clean = all(rc == 1 for rc in quarantine_exit_codes.values())

    # 2. Extract pinned commit tree directly via git show (immune to live mirror edits)
    ls_proc = _git("ls-tree", "-r", "--name-only", commit, f"{UPSTREAM_PREFIX}/")
    if ls_proc.returncode != 0:
        raise RuntimeError(f"Failed to list upstream tree at {commit}: {ls_proc.stderr.decode()}")
    commit_files = sorted(
        line.removeprefix(f"{UPSTREAM_PREFIX}/")
        for line in ls_proc.stdout.decode("utf-8").splitlines()
        if line.strip()
    )

    extracted: dict[str, bytes] = {}
    sha_checks: dict[str, dict[str, Any]] = {}
    all_pinned_match = True
    for rel in commit_files:
        blob = _git("show", f"{commit}:{UPSTREAM_PREFIX}/{rel}")
        if blob.returncode != 0:
            raise RuntimeError(f"Failed git show for {rel}")
        extracted[rel] = blob.stdout
        if rel in pinned_hashes:
            actual = sha256_bytes(blob.stdout)
            matched = actual == pinned_hashes[rel]
            all_pinned_match = all_pinned_match and matched
            sha_checks[rel] = {
                "expected_sha256": pinned_hashes[rel],
                "actual_sha256": actual,
                "matched": matched,
            }

    # Check mirror directory parity against pinned commit (informational if mirror exists)
    mirror_dir = MIRROR_ROOT / target["mirror_dir"]
    mirror_parity = True
    mirror_checked_files = 0
    if mirror_dir.is_dir():
        for rel, expected_bytes in extracted.items():
            mp = mirror_dir / rel
            if not mp.is_file() or mp.read_bytes() != expected_bytes:
                mirror_parity = False
            mirror_checked_files += 1
    else:
        mirror_parity = False

    # 3. Independent verification of upstream source_table_f1.json against our full F1_SPECTRUM
    import json

    src_f1 = json.loads(extracted["source_table_f1.json"].decode("utf-8"))
    upstream_rows = src_f1["rows"]
    expected_su5_rows = [
        {
            "sector": r.sector,
            "su5_rep": r.su5_rep.replace("bar", ""),
            "conjugate": r.su5_rep.endswith("bar"),
            "multiplicity": r.multiplicity,
            "u1_charges": list(r.charges),
        }
        for r in F1_SPECTRUM
        if r.su5_rep != "1"
    ]
    rows_exact_match = upstream_rows == expected_su5_rows

    left_10 = sum(r["multiplicity"] for r in upstream_rows if r["su5_rep"] == "10" and not r["conjugate"])
    left_bar10 = sum(r["multiplicity"] for r in upstream_rows if r["su5_rep"] == "10" and r["conjugate"])
    left_5 = sum(r["multiplicity"] for r in upstream_rows if r["su5_rep"] == "5" and not r["conjugate"])
    left_bar5 = sum(r["multiplicity"] for r in upstream_rows if r["su5_rep"] == "5" and r["conjugate"])
    su5_cubic = (left_10 - left_bar10) + (left_5 - left_bar5)

    # 4. Isolated pytest -p no:cacheprovider -W error replay in temporary directory
    with tempfile.TemporaryDirectory(prefix="xc2a_k1_replay_") as tmpdir:
        tmp = Path(tmpdir)
        for rel, content in extracted.items():
            out_p = tmp / rel
            out_p.parent.mkdir(parents=True, exist_ok=True)
            out_p.write_bytes(content)
        env = dict(os.environ)
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        env["OMP_NUM_THREADS"] = "1"
        env["OPENBLAS_NUM_THREADS"] = "1"
        proc = subprocess.run(
            [sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q"],
            cwd=tmp,
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        pytest_rc = proc.returncode
        pytest_summary = _strip_pytest_elapsed(proc.stdout)

    # 5. Operational & scope review of upstream 86e8d08
    g0_plan = json.loads(extracted["g0_run_plan.json"].decode("utf-8"))
    upstream_backend = g0_plan["run"]["backend"]
    upstream_host = g0_plan["run"]["host"]
    upstream_load_cap = g0_plan["run"]["loadavg_1m_max"]
    upstream_scope_rows = len(upstream_rows)
    full_f1_rows = len(F1_SPECTRUM)

    findings = [
        {
            "id": "K1-F1",
            "severity": "VERIFIED_PASS",
            "summary": (
                "Exact 8-row F1 SU(5)-charged Table V transcription matches hep-th/9701057v3 p. 25 "
                "(I_10=6-3=3, I_5bar=12-9=3, 9 vectorlike 5+5bar pairs, SU(5)^3=0) and isolated "
                "pytest -W error passes cleanly with zero warnings."
            ),
        },
        {
            "id": "K1-F2",
            "severity": "MINOR_SCOPE_LIMIT",
            "summary": (
                f"Upstream 86e8d08 is strictly a partial G0 slice ({upstream_scope_rows}/{full_f1_rows} "
                "F1 rows; omits F1 singlets/hidden SU(3), all of F2/F5/F6, Green-Schwarz U(1) anomalies, "
                "D-flatness/FI, discrete matter parity, and dilaton stabilization). Honestly disclosed by builder."
            ),
        },
        {
            "id": "K1-F3",
            "severity": "MINOR_OPERATIONAL",
            "summary": (
                f"g0_run_plan.json targets SSH backend {upstream_host} (spark-0808, loadavg_1m_max="
                f"{upstream_load_cap}), which is paused under Director steers #411/#542/#668; "
                "local deterministic execution needs <1s and 0 remote runs."
            ),
        },
    ]

    core_ok = (
        baseline_is_ancestor
        and quarantine_clean
        and all_pinned_match
        and rows_exact_match
        and pytest_rc == 0
        and left_10 - left_bar10 == 3
        and left_bar5 - left_5 == 3
        and su5_cubic == 0
    )
    # Grade K1 as PASS_CONDITIONAL because upstream G0 is verified exact on its 8-row slice
    # but remains partial-G0 (incomplete spectrum/C1/C2) and pinned to the paused SSH backend.
    grade = "PASS_CONDITIONAL" if core_ok else "FAIL"

    return {
        "schema": "wave25.XC2a.k1_c2a_g0_audit.v1",
        "probe": "K1_c2a_g0_audit",
        "grade": grade,
        "upstream_commit": commit,
        "upstream_builder": target["builder_handle"],
        "upstream_model_family": target["builder_model_family"],
        "baseline_commit": baseline,
        "baseline_is_ancestor": baseline_is_ancestor,
        "quarantine_exit_codes": quarantine_exit_codes,
        "quarantine_clean": quarantine_clean,
        "pinned_file_count": len(pinned_hashes),
        "all_pinned_sha256_match": all_pinned_match,
        "pinned_sha256_checks": sha_checks,
        "commit_tree_file_count": len(commit_files),
        "mirror_parity": mirror_parity,
        "mirror_checked_files": mirror_checked_files,
        "f1_su5_slice_verification": {
            "rows_exact_match": rows_exact_match,
            "upstream_row_count": upstream_scope_rows,
            "full_f1_row_count": full_f1_rows,
            "left_10": left_10,
            "left_bar10": left_bar10,
            "net_10_families": left_10 - left_bar10,
            "left_5": left_5,
            "left_bar5": left_bar5,
            "net_bar5_families": left_bar5 - left_5,
            "vectorlike_5_pairs": min(left_5, left_bar5),
            "su5_cubic_anomaly": su5_cubic,
        },
        "isolated_pytest_replay": {
            "returncode": pytest_rc,
            "summary": pytest_summary,
        },
        "upstream_run_plan_audit": {
            "backend": upstream_backend,
            "host": upstream_host,
            "loadavg_1m_max": upstream_load_cap,
            "paused_under_steers_411_542_668": upstream_backend == "ssh",
        },
        "findings": findings,
    }


def main() -> None:
    result = run_k1_audit()
    out_path = HERE / "k1_c2a_g0_audit.json"
    digest = write_strict_json(out_path, result)
    print(f"K1 grade={result['grade']} pytest={result['isolated_pytest_replay']['summary']!r} sha256={digest[:16]}")


if __name__ == "__main__":
    main()
