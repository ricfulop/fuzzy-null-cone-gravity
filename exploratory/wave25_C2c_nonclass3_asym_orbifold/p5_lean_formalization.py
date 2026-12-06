"""Probe P5 for Wave 25 Lane C2c: Portable Pure-Init Lean 4.36.0 compiler,
axiom audit, and 12-mutation live kill runner (zero hardcoded host paths).
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any, Dict, List, Tuple


LANE_DIR = Path(__file__).resolve().parent
LEAN_FILE = LANE_DIR / "lean" / "C2cCert.lean"
RESULTS_DIR = LANE_DIR / "results"


# 12 live mathematical mutations across P1-P4 that MUST fail Lean 4.36.0 compilation:
LIVE_MUTATIONS: Tuple[Tuple[str, str, str], ...] = (
    ("M01_unimodularity_det", "768 * 768 = (4 ^ 7) * 12 * 3", "768 * 768 = (4 ^ 7) * 12 * 4"),
    ("M02_shift_modular_even", "3 * (0 + 6 + 6 + 6 + 2 + 2 + 2) = 9 * 8", "3 * (0 + 6 + 6 + 6 + 2 + 2 + 2) = 9 * 7"),
    ("M03_bad_shift_check", "(3 * (0 + 6 + 6 + 6 + 2 + 2 + 6)) % 18 ≠ 0", "(3 * (0 + 6 + 6 + 6 + 2 + 2 + 6)) % 18 = 0"),
    ("M04_table1_rows", "12 + 36 = 48 ∧ 48 * 3 = 144", "12 + 36 = 49 ∧ 48 * 3 = 144"),
    ("M05_ky_11_over_3", "2 * 11 * 3 = 6 * 11 ∧ (11 : Nat) * 3 ≠ 5 * 3", "2 * 11 * 3 = 6 * 10 ∧ (11 : Nat) * 3 ≠ 5 * 3"),
    ("M06_sin2_tree_3_14", "3 * 10000 < 2312 * 14", "3 * 10000 > 2312 * 14"),
    ("M07_qy_qa_orth", "(4 : Int) + 3 - 2 - 6 + 3 - 2 = 0", "(4 : Int) + 3 - 2 - 6 + 3 - 1 = 0"),
    ("M08_eq8_d3_ratio", "15 * 12 = 4 * 45 ∧ 9 * 5 = 45", "15 * 12 = 4 * 45 ∧ 9 * 6 = 45"),
    ("M09_qx_orth_qa", "(-4 : Int) + 1 + 1 + 6 - 4 = 0", "(-4 : Int) + 1 + 1 + 6 - 3 = 0"),
    ("M10_qx_on_f2", "qx144 0 0 0 0 12 = 144", "qx144 0 0 0 0 12 = 0"),
    ("M11_su3_2_f28_protect", "(qx28 + qx8 = 144 ∧ qz28 + qz8 = 0)", "(qx28 + qx8 = 0 ∧ qz28 + qz8 = 0)"),
    ("M12_racetrack_bound", "s_num * 2 < s_den * 3", "s_num * 2 > s_den * 3"),
)


def resolve_lean_binary() -> str:
    """Resolve Lean binary portably via PATH or user's ~/.elan/bin/lean."""
    found = shutil.which("lean")
    if found:
        return found
    elan_lean = Path.home() / ".elan" / "bin" / "lean"
    if elan_lean.is_file():
        return str(elan_lean)
    raise FileNotFoundError("Lean binary not found on PATH or ~/.elan/bin/lean")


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


def parse_axioms(stdout: str) -> Tuple[int, List[str]]:
    """Parse Lean #print axioms output; return (theorem_count, sorted_unique_axioms)."""
    pat_depends = re.compile(r"^'([^']+)' depends on axioms: \[([^\]]*)\]$")
    pat_none = re.compile(r"^'([^']+)' does not depend on any axioms$")
    seen_thms: List[str] = []
    axioms: set[str] = set()
    for line in stdout.splitlines():
        s = line.strip()
        m1 = pat_depends.match(s)
        if m1:
            seen_thms.append(m1.group(1))
            for tok in m1.group(2).split(","):
                t = tok.strip()
                if t:
                    axioms.add(t)
            continue
        m2 = pat_none.match(s)
        if m2:
            seen_thms.append(m2.group(1))
    return len(seen_thms), sorted(axioms)


def run_p5() -> Dict[str, Any]:
    lean_bin = resolve_lean_binary()
    ver_proc = subprocess.run([lean_bin, "--version"], capture_output=True, text=True, check=True)
    lean_version_line = ver_proc.stdout.strip().splitlines()[0]

    src_text = LEAN_FILE.read_text(encoding="utf-8")
    src_sha = hashlib.sha256(LEAN_FILE.read_bytes()).hexdigest()

    # Strip Lean block (/- ... -/) and line (-- ...) comments before checking imports / sorry
    code_only = re.sub(r"/-.*?-/", "", src_text, flags=re.S)
    code_only = re.sub(r"--[^\n]*", "", code_only)
    has_imports = any(line.strip().startswith("import ") for line in code_only.splitlines())
    has_sorry = bool(re.search(r"\bsorry\b", code_only))

    base_proc = _run_lean(lean_bin, LEAN_FILE)
    if base_proc.returncode != 0:
        raise RuntimeError(f"Lean compilation failed:\n{base_proc.stdout}\n{base_proc.stderr}")

    warnings = sum(
        1 for line in (base_proc.stdout + "\n" + base_proc.stderr).splitlines()
        if "warning:" in line.lower()
    )
    thm_count, axioms_used = parse_axioms(base_proc.stdout)

    # Live mutation suite in isolated temp dir
    mut_results: List[Dict[str, Any]] = []
    killed = 0
    with tempfile.TemporaryDirectory(prefix="c2c_lean_mut_") as td:
        td_path = Path(td)
        for mid, target, repl in LIVE_MUTATIONS:
            if src_text.count(target) != 1:
                raise RuntimeError(f"Mutation {mid} target not unique (count={src_text.count(target)})")
            mutated = src_text.replace(target, repl, 1)
            mfile = td_path / f"{mid}.lean"
            mfile.write_text(mutated, encoding="utf-8")
            mp = _run_lean(lean_bin, mfile)
            was_killed = mp.returncode != 0
            if was_killed:
                killed += 1
            mut_results.append({"mutation_id": mid, "returncode": mp.returncode, "killed": was_killed})

    pure_init_ok = (not has_imports) and (not has_sorry)
    forbidden_axioms = {"Classical.choice", "Quot.sound", "sorryAx"}
    axioms_clean = not any(a in forbidden_axioms for a in axioms_used)
    grade = (
        "VERIFIED_PASS"
        if (pure_init_ok and axioms_clean and warnings == 0 and thm_count >= 24 and killed == len(LIVE_MUTATIONS))
        else "FAIL_CONSISTENCY"
    )

    payload: Dict[str, Any] = {
        "probe_id": "P5_lean_formalization",
        "model_id": "BKK_Z3_L30_1603_08313",
        "control_classification": "physical",
        "claimed_grade": grade,
        "lean_version_banner": lean_version_line,
        "lean_source_relpath": "lean/C2cCert.lean",
        "lean_source_sha256": src_sha,
        "theorem_count": thm_count,
        "live_mutations_killed": killed,
        "live_mutations_total": len(LIVE_MUTATIONS),
        "compiler_warnings": warnings,
        "pure_init_zero_imports": pure_init_ok,
        "axioms_used": axioms_used,
        "mutation_details": mut_results,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    (RESULTS_DIR / "P5_lean_formalization.json").write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return payload


if __name__ == "__main__":
    res = run_p5()
    print(
        f"P5 DONE: grade={res['claimed_grade']}, thms={res['theorem_count']}, "
        f"axioms={res['axioms_used']}, muts={res['live_mutations_killed']}/{res['live_mutations_total']}, "
        f"warnings={res['compiler_warnings']}"
    )
