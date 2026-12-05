"""Probe Q5: Pure-Init Lean 4.36.0 verifier and 8-mutation live suite for B6QuiverC2C4Audit.lean."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from typing import Any

from b6_common import HERE, sha256_file, write_strict_json

LEAN_FILE = HERE / "B6QuiverC2C4Audit.lean"
STANDARD_AXIOMS = frozenset({"propext", "Classical.choice", "Quot.sound"})
FORBIDDEN_WORDS = (
    "sor" + "ry",
    "native_" + "decide",
    "axiom ",
    "unsafe ",
)

MUTATIONS: list[tuple[str, str, str]] = [
    (
        "M1_toric_p2_mod2_tamper",
        "(s0 + b0 + c0) % 2 = a0 % 2 ∧",
        "(s0 + b0 + c0) % 2 = (a0 + 1) % 2 ∧",
    ),
    (
        "M2_case_ii_so_mod3_tamper",
        "3 * (N - N0) + 4 ≠ 0 := by",
        "3 * (N - N0) + 3 ≠ 0 := by",
    ),
    (
        "M3_case_ii_so8_flavor_tamper",
        "3 * (N - N0) - 4 - (n0f - n1f) = 3 * (N - N0 + n1f - 4) ∧",
        "3 * (N - N0) - 4 - (n0f - n1f) = 3 * (N - N0 + n1f - 3) ∧",
    ),
    (
        "M4_case_ii_sym_lower_bound_tamper",
        "6 ≤ N * (N + 1) ∧",
        "8 ≤ N * (N + 1) ∧",
    ),
    (
        "M5_case_i_su7_rpv_charge_tamper",
        "(-2 : Int) + (-2) + 4 = 0 ∧",
        "(-2 : Int) + (-2) + 3 = 0 ∧",
    ),
    (
        "M6_f0_even_generation_tamper",
        "2 * k ≠ 3 := by",
        "2 * k ≠ 4 := by",
    ),
    (
        "M7_lr232_rpv_forbidden_tamper",
        "(1 : Int) + (-3) + (-1) ≠ 0 ∧",
        "(1 : Int) + (-3) + (-1) = 0 ∧",
    ),
    (
        "M8_verdict_actual_b6_tamper",
        "reduceVerdict .VERIFIED_PASS .OBSTRUCTED_SCOPED .PASS_CONDITIONAL .PASS_CONDITIONAL .VERIFIED_PASS .VERIFIED_PASS\n      = .CONDITIONAL_ESCAPE_HATCH_OPEN ∧",
        "reduceVerdict .VERIFIED_PASS .OBSTRUCTED_SCOPED .PASS_CONDITIONAL .PASS_CONDITIONAL .VERIFIED_PASS .VERIFIED_PASS\n      = .SCOPED_DP0_QUIVER_OBSTRUCTION ∧",
    ),
]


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
    return subprocess.run([lean_bin, str(path)], capture_output=True, text=True, env=env, check=False)


def _parse_axioms(stdout: str) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    for m in re.finditer(r"'([^']+)'\s+depends on axioms:\s*\[([^\]]*)\]", stdout, flags=re.DOTALL):
        out[m.group(1)] = [a.strip() for a in m.group(2).split(",") if a.strip()]
    for m2 in re.finditer(r"'([^']+)'\s+does not depend on any axioms", stdout):
        out[m2.group(1)] = []
    return out


def run_q5_audit() -> dict[str, Any]:
    lean_bin = _find_lean()
    lean_version = subprocess.run(
        [lean_bin, "--version"],
        capture_output=True,
        text=True,
        env={**os.environ, "ELAN_OFFLINE": "1"},
        check=True,
    ).stdout.strip().splitlines()[0]

    src = LEAN_FILE.read_text(encoding="utf-8")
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

    with tempfile.TemporaryDirectory(prefix="b6_lean_mut_") as tmpdir:
        tmp = Path(tmpdir)

        def _check_one(item: tuple[str, str, str]) -> dict[str, Any]:
            name, target, replacement = item
            if src.count(target) != 1:
                raise RuntimeError(f"Mutation {name} target count={src.count(target)}")
            mut_path = tmp / f"{name}.lean"
            mut_path.write_text(src.replace(target, replacement, 1), encoding="utf-8")
            mp = _run_lean(lean_bin, mut_path)
            return {"name": name, "failed_as_expected": mp.returncode != 0, "returncode": mp.returncode}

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
        and len(mutation_results) >= 7
        and all_mutations_failed
    )

    return {
        "schema": "wave25.B6.q5_lean_status.v1",
        "probe": "Q5_lean_formalization",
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
    res = run_q5_audit()
    digest = write_strict_json(HERE / "lean_status.json", res)
    print(
        f"Q5 grade={res['grade']} thms={res['theorem_count']} "
        f"mut={res['mutations_rejected']}/{res['mutation_count']} "
        f"axioms={res['axioms_used']} sha={digest[:16]}"
    )


if __name__ == "__main__":
    main()
