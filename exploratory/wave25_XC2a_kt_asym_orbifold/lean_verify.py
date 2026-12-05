"""Probe K5: Pure-Init Lean 4.36.0 verifier and live mutation suite for KTAsymOrbifoldAudit.lean."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from typing import Any

from spectra import sha256_file, write_strict_json

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "KTAsymOrbifoldAudit.lean"
STANDARD_AXIOMS = frozenset({"propext", "Classical.choice", "Quot.sound"})
FORBIDDEN_WORDS = (
    "sor" + "ry",
    "native_" + "decide",
    "axiom ",
    "unsafe ",
)


def _find_lean() -> str:
    found = shutil.which("lean")
    if found:
        return found
    cand = Path.home() / ".elan" / "bin" / "lean"
    if cand.is_file():
        return str(cand)
    raise FileNotFoundError("Lean binary not found in PATH or ~/.elan/bin/lean")


def _run_lean(lean_bin: str, path: Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [lean_bin, str(path)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )


def _parse_axioms(stdout: str) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    for m in re.finditer(r"'([^']+)'\s+depends on axioms:\s*\[([^\]]*)\]", stdout, flags=re.DOTALL):
        thm = m.group(1)
        axs = [a.strip() for a in m.group(2).split(",") if a.strip()]
        out[thm] = axs
    for m2 in re.finditer(r"'([^']+)'\s+does not depend on any axioms", stdout):
        out[m2.group(1)] = []
    return out


MUTATIONS: list[tuple[str, str, str]] = [
    (
        "M1_f1_family_index_tamper",
        "sumInt (f1Spectrum.map fun r => if r.su5Dim = 10 then r.mult * r.su5Cubic else 0) = 3 ∧",
        "sumInt (f1Spectrum.map fun r => if r.su5Dim = 10 then r.mult * r.su5Cubic else 0) = 4 ∧",
    ),
    (
        "M2_f2_cubic_gs_ratio_tamper",
        "12 * f2TrCubic f2Spectrum a b c =",
        "10 * f2TrCubic f2Spectrum a b c =",
    ),
    (
        "M3_f1_u1_basis_orthogonality_tamper",
        "def f1QA : Int × Int × Int × Int := (2, -9, -3, 0)",
        "def f1QA : Int × Int × Int × Int := (2, -8, -3, 0)",
    ),
    (
        "M4_f2_universal_z5_center_tamper",
        "let z5 := k0 + 3 * k3 + 3 * k4",
        "let z5 := k0 + 2 * k3 + 3 * k4",
    ),
    (
        "M5_f1_farkas_functional_tamper",
        "q2 - q3 + 4 ≠ 0 ∧",
        "q2 - q3 - 4 ≠ 0 ∧",
    ),
    (
        "M6_f2_5q3_minus_q4_target_tamper",
        "5 * q3 - q4 ≠ 30 := by",
        "5 * q3 - q4 ≠ -30 := by",
    ),
    (
        "M7_dine_seiberg_derivative_sign_tamper",
        "(2 * q * q < p * p → -(p + q) * (p * p - 2 * q * q) < 0)",
        "(2 * q * q < p * p → 0 < -(p + q) * (p * p - 2 * q * q))",
    ),
    (
        "M8_verdict_scoped_obstruction_tamper",
        "reduceVerdict .PASS_CONDITIONAL .VERIFIED_PASS .OBSTRUCTED_SCOPED .OBSTRUCTED_SCOPED .VERIFIED_PASS .VERIFIED_PASS\n      = .SCOPED_OBSTRUCTION ∧",
        "reduceVerdict .PASS_CONDITIONAL .VERIFIED_PASS .OBSTRUCTED_SCOPED .OBSTRUCTED_SCOPED .VERIFIED_PASS .VERIFIED_PASS\n      = .CONDITIONAL_C1_C2_OPEN ∧",
    ),
]


def run_k5_audit() -> dict[str, Any]:
    lean_bin = _find_lean()
    ver_proc = subprocess.run(
        [lean_bin, "--version"],
        capture_output=True,
        text=True,
        env={**os.environ, "ELAN_OFFLINE": "1"},
        check=True,
    )
    lean_version = ver_proc.stdout.strip().splitlines()[0]

    src = LEAN_FILE.read_text(encoding="utf-8")
    # Static hygiene checks: zero imports, zero forbidden words
    has_imports = any(line.strip().startswith("import ") for line in src.splitlines())
    forbidden_hits = [w for w in FORBIDDEN_WORDS if w in src]
    theorems = re.findall(r"^theorem\s+([A-Za-z0-9_]+)\b", src, flags=re.MULTILINE)

    proc = _run_lean(lean_bin, LEAN_FILE)
    stderr_warnings = [ln for ln in proc.stderr.splitlines() if ln.strip()]
    stdout_warnings = [ln for ln in proc.stdout.splitlines() if "warning:" in ln.lower()]
    axioms_map = _parse_axioms(proc.stdout)
    all_axioms = sorted({ax for axs in axioms_map.values() for ax in axs})
    axioms_standard_only = set(all_axioms).issubset(STANDARD_AXIOMS)
    all_theorems_audited = len(axioms_map) == len(theorems)

    # Run all 8 live mutations in temporary directory (<= 2 workers) and confirm every one fails
    mutation_results = []
    with tempfile.TemporaryDirectory(prefix="xc2a_lean_mut_") as tmpdir:
        tmp = Path(tmpdir)

        def _check_one(item: tuple[str, str, str]) -> dict[str, Any]:
            name, target, replacement = item
            if src.count(target) != 1:
                raise RuntimeError(f"Mutation {name} target count = {src.count(target)} (expected 1)")
            mut_path = tmp / f"{name}.lean"
            mut_path.write_text(src.replace(target, replacement, 1), encoding="utf-8")
            m_proc = _run_lean(lean_bin, mut_path)
            return {
                "name": name,
                "failed_as_expected": m_proc.returncode != 0,
                "returncode": m_proc.returncode,
            }

        with ThreadPoolExecutor(max_workers=2) as pool:
            mutation_results = list(pool.map(_check_one, MUTATIONS))

    all_mutations_failed = all(m["failed_as_expected"] for m in mutation_results)
    ok = (
        proc.returncode == 0
        and not has_imports
        and not forbidden_hits
        and len(stderr_warnings) == 0
        and len(stdout_warnings) == 0
        and len(theorems) >= 20
        and all_theorems_audited
        and axioms_standard_only
        and len(mutation_results) >= 6
        and all_mutations_failed
    )

    return {
        "schema": "wave25.XC2a.k5_lean_status.v1",
        "probe": "K5_lean_formalization",
        "grade": "VERIFIED_PASS" if ok else "FAIL",
        "lean_version": lean_version,
        "lean_file": LEAN_FILE.name,
        "lean_file_sha256": sha256_file(LEAN_FILE),
        "pure_init_zero_imports": not has_imports,
        "forbidden_word_hits": forbidden_hits,
        "returncode": proc.returncode,
        "warning_count": len(stderr_warnings) + len(stdout_warnings),
        "theorem_count": len(theorems),
        "theorems": theorems,
        "axioms_audited_count": len(axioms_map),
        "axioms_used": all_axioms,
        "standard_axioms_only": axioms_standard_only,
        "mutation_count": len(mutation_results),
        "mutations_rejected": sum(1 for m in mutation_results if m["failed_as_expected"]),
        "all_mutations_rejected": all_mutations_failed,
        "mutation_details": mutation_results,
    }


def main() -> None:
    result = run_k5_audit()
    out_path = HERE / "lean_status.json"
    digest = write_strict_json(out_path, result)
    print(
        f"K5 grade={result['grade']} thms={result['theorem_count']} "
        f"mut={result['mutations_rejected']}/{result['mutation_count']} "
        f"axioms={result['axioms_used']} sha256={digest[:16]}"
    )


if __name__ == "__main__":
    main()
