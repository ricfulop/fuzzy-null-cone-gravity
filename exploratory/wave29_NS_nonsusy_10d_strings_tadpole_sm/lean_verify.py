"""Task V1: Pure-Init Lean 4.36.0 Compiler, Axiom Auditor, & Live Failing-Mutation Harness (W29-NS)."""

from __future__ import annotations

import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from typing import Any

import verdict as V

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "lean" / "Wave29TrackNS.lean"
RESULTS_DIR = HERE / "results"
OUT_PATH = RESULTS_DIR / "v1_lean_status.json"

ALLOWED_AXIOMS = {"propext", "Quot.sound"}


def _find_lean_bin() -> str:
    found = shutil.which("lean")
    if found:
        return found
    elan_lean = Path.home() / ".elan" / "bin" / "lean"
    if elan_lean.is_file():
        return str(elan_lean)
    raise FileNotFoundError("Lean 4.36.0 binary not found on PATH or ~/.elan/bin/lean")


def _run_lean(lean_bin: str, path: Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    return subprocess.run(
        [lean_bin, "-j1", str(path)],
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

    src = LEAN_FILE.read_text(encoding="utf-8")
    assert V.check_text_hygiene(src) == [], f"Hygiene violation in {LEAN_FILE.name}"
    assert re.search(r"^\s*import\s+", src, flags=re.MULTILINE) is None, "Imports beyond Init forbidden"
    # Check active Lean code (excluding comments) has zero sorry/admit/native_decide/Classical.choice
    code_no_comments = re.sub(r"/-.*?-/", "", src, flags=re.DOTALL)
    code_no_comments = re.sub(r"--[^\n]*", "", code_no_comments)
    for tok in ("sorry", "admit", "native_decide", "Classical.choice"):
        assert tok not in code_no_comments, f"Forbidden Lean token in code: {tok}"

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
    assert len(theorem_names) == 22, f"Expected 22 theorems, found {len(theorem_names)}"
    zero_axiom_count = 0
    for tname in theorem_names:
        fq = f"Wave29TrackNS.{tname}"
        assert fq in axiom_map, f"Missing #print axioms output for {fq}"
        illegal = set(axiom_map[fq]) - ALLOWED_AXIOMS
        assert not illegal, f"Theorem {fq} uses forbidden axioms: {illegal}"
        if len(axiom_map[fq]) == 0:
            zero_axiom_count += 1

    # 10 live failing kernel mutations (ALL MUST fail with non-zero exit code!)
    mutations: list[tuple[str, str, str]] = [
        ("M01_break_so16_nF_minus_nB", "nF - nB = 2112", "nF - nB = 2111"),
        ("M02_break_orientifold_runaway", "3 * vT + 2 * vH + vF > 0", "3 * vT + 2 * vH + vF = 0"),
        ("M03_break_classical_het_nogo", "vT + vH + vF + vR < 0", "vT + vH + vF + vR ≥ 0"),
        ("M04_break_casimir_radion_tachyon", "-20 * vT - 4 * vF - 128 * vTot", "-19 * vT - 4 * vF - 128 * vTot"),
        ("M05_break_casimir_hessian_det", "-1600 * (vT * vT) - 4480 * (vT * vTot)", "-1500 * (vT * vT) - 4480 * (vT * vTot)"),
        ("M06_break_banks_zaks_ads", "16 * v1 + 36 * v2 = -24 * vTot", "16 * v1 + 36 * v2 = 24 * vTot"),
        ("M07_break_ads7_xs3_ell1_eigenval", "((-12 : Int) < -9)", "((-12 : Int) ≥ -9)"),
        ("M08_break_ads3_xs7_ell234_det", "ads3s7Det12 3 > 0", "ads3s7Det12 3 < 0"),
        ("M09_break_dark_radiation_0p17", "4 * gHid * 468 > 17 * 7 * 100 := by", "4 * gHid * 468 < 17 * 7 * 100 := by"),
        ("M10_break_zero_unified_survivors", "(w29NSAuditTable.filter (fun p => p.1 && p.2)).length = 0", "(w29NSAuditTable.filter (fun p => p.1 && p.2)).length = 1"),
    ]
    mut_results: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory(prefix="w29_ns_lean_mut_") as tmpdir:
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

    payload: dict[str, Any] = {
        "pillar_id": "V1_lean4_36_certificate",
        "grade": "PASS",
        "build_succeeded": True,
        "lean_version": version_line,
        "lean_file": "lean/Wave29TrackNS.lean",
        "lean_file_sha256": V.sha256_file(LEAN_FILE),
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
    OUT_PATH.write_text(V.strict_json_dumps(payload), encoding="utf-8")
    return payload


if __name__ == "__main__":
    res = verify_lean_certificate()
    print(
        f"Lean V1 complete: grade={res['grade']}, version={res['lean_version']}, "
        f"theorems={res['theorem_count']} (zero-axiom={res['zero_axiom_theorem_count']}), "
        f"mutations_rejected={res['mutations_rejected']}/{res['mutations_tested']}"
    )
