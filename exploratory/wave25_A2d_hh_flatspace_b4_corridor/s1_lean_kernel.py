"""Stage S1: Pure-Init Lean 4.36.0 Formal Kernel Compiler & Live Mutation Runner (Wave 25 A2d)."""
from __future__ import annotations

from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
from typing import Any

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from strict_json import sha256_file, write_json_strict

LEAN_FILE = HERE / "lean" / "Wave25A2d.lean"
OUT_JSON = HERE / "results" / "stage_S1_lean.json"

MUTATIONS: list[tuple[str, str, str]] = [
    ("M1_literal_sign_flip", "I_num - lit_sub < 0", "0 < I_num - lit_sub"),
    ("M2_improved_sign_flip", "0 < I_num - imp_sub", "I_num - imp_sub < 0"),
    ("M3_g5_cancellation_break", "c_db4 * (dB4_low - B5_low) = c_db4 * g3_term", "c_db4 * (dB4_low + B5_low) = c_db4 * g3_term"),
    ("M4_eq39_bernstein_floor_inflate", "21397326 * (q * q * q) ≤ poly", "21397327 * (q * q * q) ≤ poly"),
    ("M5_Fg4_bernstein_floor_inflate", "9128423 * (q * q * q) ≤ poly", "9128424 * (q * q * q) ≤ poly"),
    ("M6_amgm_constant_inflate", "8 * A2 * c4 * m4 * b5 ≤", "9 * A2 * c4 * m4 * b5 ≤"),
    ("M7_pm_sector_J_ge_4_false", "(hJ : 5 ≤ J)", "(hJ : 4 ≤ J)"),
    ("M8_asymptotic_A2_wrong", "-2 * (-15 : Int) = 30", "-2 * (-15 : Int) = 31"),
    ("M9_heavy_density_pp_wrong_sign", "dB4_coeff - B5_coeff = -(2 * (J * (J + 1)))", "dB4_coeff + B5_coeff = -(2 * (J * (J + 1)))"),
    ("M10_heavy_density_pm_wrong_const", "-(2 * (J * (J + 1) - 21))", "-(2 * (J * (J + 1) - 20))"),
    ("M11_interior_m_gt_1_sign_flip", "lit_num < 0 ∧", "0 < lit_num ∧"),
    ("M12_eq313_counterexample_wrong_sum", "f_0_neg_s_coeff + f_0_pos_s_coeff = 0", "f_0_neg_s_coeff + f_0_pos_s_coeff = 2 * g5"),
]


def _find_lean() -> str:
    found = shutil.which("lean")
    if found:
        return found
    elan = Path.home() / ".elan" / "bin" / "lean"
    if elan.exists():
        return str(elan)
    raise RuntimeError("lean binary not found")


def run_s1(*, write: bool = True) -> dict[str, Any]:
    lean_bin = _find_lean()
    ver = subprocess.check_output([lean_bin, "--version"], text=True).strip()
    src = LEAN_FILE.read_text(encoding="utf-8")

    # Enforce zero forbidden constructs and pure Init (no external imports)
    has_import_stmt = bool(re.search(r"^\s*import\s+", src, flags=re.MULTILINE))
    imports = ["Init"] if not has_import_stmt else re.findall(r"^\s*import\s+(\S+)", src, flags=re.MULTILINE)
    has_sorry_or_nd = bool(re.search(r"\b(sorry|native_decide|admit)\b", src))

    proc = subprocess.run([lean_bin, str(LEAN_FILE)], capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"Lean compilation failed (rc={proc.returncode}):\n{proc.stdout}\n{proc.stderr}")

    combined = (proc.stdout or "") + "\n" + (proc.stderr or "")
    warnings = len(re.findall(r"\bwarning:", combined))

    # Parse #print axioms lines
    thm_axioms: dict[str, list[str]] = {}
    all_axioms: set[str] = set()
    for line in combined.splitlines():
        m_none = re.match(r"^'Wave25A2d\.(thm\d+_\w+)' does not depend on any axioms$", line.strip())
        if m_none:
            thm_axioms[m_none.group(1)] = []
            continue
        m_ax = re.match(r"^'Wave25A2d\.(thm\d+_\w+)' depends on axioms: \[([^\]]+)\]$", line.strip())
        if m_ax:
            axs = [a.strip() for a in m_ax.group(2).split(",") if a.strip()]
            thm_axioms[m_ax.group(1)] = axs
            all_axioms.update(axs)

    # Live mutation suite
    mut_results: list[dict[str, Any]] = []
    killed = 0
    with tempfile.TemporaryDirectory() as td:
        for mname, old, new in MUTATIONS:
            assert old in src, f"Mutation target missing for {mname}: {old!r}"
            mut_src = src.replace(old, new, 1)
            mp_path = Path(td) / f"{mname}.lean"
            mp_path.write_text(mut_src, encoding="utf-8")
            mp = subprocess.run([lean_bin, str(mp_path)], capture_output=True, text=True)
            is_killed = mp.returncode != 0
            if is_killed:
                killed += 1
            mut_results.append({"name": mname, "killed": is_killed, "returncode": mp.returncode})

    out: dict[str, Any] = {
        "stage": "S1",
        "status": "COMPLETED",
        "lean_version": ver,
        "lean_file": "lean/Wave25A2d.lean",
        "lean_file_sha256": sha256_file(LEAN_FILE),
        "imports": imports,
        "theorems_proved": len(thm_axioms),
        "axiom_free_theorems": sum(1 for v in thm_axioms.values() if not v),
        "used_axioms": sorted(all_axioms),
        "compiler_warnings": warnings,
        "zero_sorry_and_native_decide": (not has_sorry_or_nd) and ("sorryAx" not in all_axioms),
        "mutations_tested": len(MUTATIONS),
        "mutations_killed": killed,
        "theorem_axioms": dict(sorted(thm_axioms.items())),
        "mutation_results": mut_results,
    }
    if write:
        write_json_strict(OUT_JSON, out)
    return out


if __name__ == "__main__":
    res = run_s1(write=True)
    print(
        f"S1 PASS | theorems={res['theorems_proved']} (axiom_free={res['axiom_free_theorems']}) "
        f"| axioms={res['used_axioms']} | warnings={res['compiler_warnings']} "
        f"| mutations={res['mutations_killed']}/{res['mutations_tested']}"
    )
