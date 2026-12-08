"""Task V1B: Pure-Init Lean 4.36.0 Compiler, Axiom Audit, & 12-Mutation Live Rejection Harness for W29-G."""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from typing import Any

import verdict as V

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "lean" / "Wave29TrackG.lean"
RESULTS_DIR = HERE / "results"
OUT_PATH = RESULTS_DIR / "v1b_lean_status.json"

ALLOWED_AXIOMS = {"propext", "Quot.sound"}


def _find_lean_bin() -> str:
    found = shutil.which("lean")
    if found:
        return found
    elan_lean = Path.home() / ".elan" / "bin" / "lean"
    if elan_lean.is_file():
        return str(elan_lean)
    raise FileNotFoundError("Lean 4.36.0 binary not found on PATH or in .elan/bin/lean")


def _run_lean(lean_bin: str, path: Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = "1"
    return subprocess.run(
        [lean_bin, str(path)],
        capture_output=True,
        text=True,
        timeout=60,
        env=env,
    )


def verify_lean_certificate() -> dict[str, Any]:
    lean_bin = _find_lean_bin()
    ver_proc = subprocess.run([lean_bin, "--version"], capture_output=True, text=True, timeout=15)
    assert ver_proc.returncode == 0
    version_line = ver_proc.stdout.strip().splitlines()[0]
    assert "4.36.0" in version_line, f"Expected Lean 4.36.0, got: {version_line}"

    raw_bytes = LEAN_FILE.read_bytes()
    lean_sha256 = hashlib.sha256(raw_bytes).hexdigest()
    src = raw_bytes.decode("utf-8")

    # Strict source hygiene assertions
    assert re.search(r"^\s*import\s+", src, flags=re.MULTILINE) is None, "Imports beyond Init forbidden"
    assert "sorry" not in src, "sorry forbidden"
    assert "admit" not in src, "admit forbidden"
    assert "native_decide" not in src, "native_decide forbidden"
    assert "Classical.choice" not in src, "Classical.choice forbidden"

    proc = _run_lean(lean_bin, LEAN_FILE)
    assert proc.returncode == 0, f"Lean compile failed:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
    assert proc.stderr.strip() == "", f"Unexpected Lean stderr/warnings: {proc.stderr}"
    assert "warning:" not in proc.stdout.lower(), f"Lean emitted warning:\n{proc.stdout}"

    axiom_map: dict[str, list[str]] = {}
    for line in proc.stdout.splitlines():
        m_none = re.match(r"^'([^']+)' does not depend on any axioms$", line.strip())
        m_some = re.match(r"^'([^']+)' depends on axioms: \[([^\]]+)\]$", line.strip())
        if m_none:
            axiom_map[m_none.group(1)] = []
        elif m_some:
            axs = [x.strip() for x in m_some.group(2).split(",") if x.strip()]
            axiom_map[m_some.group(1)] = axs

    theorem_names = re.findall(r"^\s*theorem\s+([A-Za-z0-9_']+)", src, flags=re.MULTILINE)
    assert len(theorem_names) == 18, f"Expected 18 theorems, found {len(theorem_names)}"
    zero_axiom_count = 0
    for tname in theorem_names:
        fq = f"Wave29TrackG.{tname}"
        assert fq in axiom_map, f"Missing #print axioms output for {fq}"
        illegal = set(axiom_map[fq]) - ALLOWED_AXIOMS
        assert not illegal, f"Theorem {fq} uses forbidden axioms: {illegal}"
        if not axiom_map[fq]:
            zero_axiom_count += 1

    # 12 live failing kernel mutations across all 4 pillars (all MUST be rejected!)
    mutations: list[tuple[str, str, str]] = [
        ("M01_break_ks_lefschetz_ceiling", "lefschetzLocalCov h11 h21 h11Minus h21Plus ≤ 504", "lefschetzLocalCov h11 h21 h11Minus h21Plus ≤ 503"),
        ("M02_break_odd_cycle_penalty", "lefschetzLocalCov h11 h21 h11Minus h21Plus ≤ 502", "lefschetzLocalCov h11 h21 h11Minus h21Plus ≤ 500"),
        ("M03_break_cqsv22_whitney_6664", "(3 * 168 + 20 + 19468 = 3 * 6664)", "(3 * 168 + 20 + 19468 = 3 * 6665)"),
        ("M04_break_cqv20_whitney_292", "(1 + 13 + 1 + 277 = 292)", "(1 + 13 + 1 + 277 = 298)"),
        ("M05_break_bbgl_cp3_euler_erratum", "(cy4Euler 2 2 3878 = 23316)", "(cy4Euler 2 2 3878 = 23328)"),
        ("M06_break_cy4_master_ineq", "≤ aDen * (h11 + 8 - h21) := by", "≤ aDen * (h11 + 7 - h21) := by"),
        ("M07_break_whitney_tc_deficit", "(13288 - 3 * 3332 = 3292)", "(13288 - 3 * 3332 = 3290)"),
        ("M08_break_lt22_e6_tadpole", "(13 + 6 = 19)", "(13 + 6 = 20)"),
        ("M09_break_small_h21_shortfall", "(ddMilliDex.all (fun x => x + 35900 < 88936) = true)", "(ddMilliDex.all (fun x => x + 40000 < 88936) = true)"),
        ("M10_break_plauschinn_mo_closure", "(39 < 51 ∧ 51 < 64)", "(39 < 51 ∧ 65 < 64)"),
        ("M11_break_tbrane_38_over_33", "(2 * 171 * 33 = 27 * 11 * 38)", "(2 * 171 * 33 = 27 * 11 * 39)"),
        ("M12_break_zero_unified_survivors", "((w29_G_auditRows.filter (fun r => r.1 && r.2.1 && r.2.2.1 && r.2.2.2)).length = 0)", "((w29_G_auditRows.filter (fun r => r.1 && r.2.1 && r.2.2.1 && r.2.2.2)).length = 1)"),
    ]
    mut_results: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory(prefix="w29_g_lean_mut_") as tmpdir:
        tmp_path = Path(tmpdir)
        for mid, target, repl in mutations:
            assert target in src, f"Mutation target not found for {mid}: {target!r}"
            mut_src = src.replace(target, repl, 1)
            mut_file = tmp_path / f"{mid}.lean"
            mut_file.write_text(mut_src, encoding="utf-8")
            mproc = _run_lean(lean_bin, mut_file)
            rejected = bool(mproc.returncode != 0)
            mut_results.append({
                "mutation_id": mid,
                "rejected_by_lean_kernel": rejected,
                "exit_code": mproc.returncode,
            })

    rejected_count = sum(1 for r in mut_results if r["rejected_by_lean_kernel"])
    assert rejected_count == len(mutations) and rejected_count >= 6

    payload = {
        "task_id": "V1B_lean4_36_pure_init_certificate",
        "grade": "PASS",
        "lean_version": version_line,
        "lean_file": "lean/Wave29TrackG.lean",
        "lean_file_sha256": lean_sha256,
        "imports_beyond_init": 0,
        "warning_count": 0,
        "sorry_count": 0,
        "classical_choice_count": 0,
        "native_decide_count": 0,
        "theorem_count": len(theorem_names),
        "zero_axiom_theorem_count": zero_axiom_count,
        "axioms_by_theorem": axiom_map,
        "mutations_tested": len(mutations),
        "mutations_rejected": rejected_count,
        "mutation_results": mut_results,
    }
    V.assert_strict_finite_json(payload)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return payload


if __name__ == "__main__":
    res = verify_lean_certificate()
    print(
        f"Lean V1B grade={res['grade']} thms={res['theorem_count']} "
        f"zero_ax={res['zero_axiom_theorem_count']} muts={res['mutations_rejected']}/{res['mutations_tested']}"
    )
