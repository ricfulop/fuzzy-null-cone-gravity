"""Pure-Init Lean 4.36.0 certificate runner and mutation verifier (Probe B6)."""
from __future__ import annotations

import os
from pathlib import Path
import re
import subprocess
import tempfile
from typing import Any

LANE_DIR = Path(__file__).resolve().parent
LEAN_FILE = LANE_DIR / "XC1P4Audit.lean"
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

EXPECTED_THEOREMS = [
    "triple_form_kbar_cubed",
    "normal_bundle_deg_and_f4",
    "ring_restriction_all_six_pairs",
    "hypercharge_orthogonal_to_picB",
    "c0_mori_boundary",
    "gamma0_on_P_negative_fibre",
    "gamma0_degree_obstruction_unique",
    "gamma0_coker_dim_four",
    "gamma0_stripped_effective_on_P",
    "other_seven_coeffs_nonnegative_margin",
    "yukawa_partition_exact",
    "su7_neutrino_partition_exact",
    "c2_adjunction_genus_41",
]

MUTATIONS = [
    (
        "mut1_G3_triple_product",
        "| (2, 2, 2) => -6",
        "| (2, 2, 2) => -5",
    ),
    (
        "mut2_hypercharge_direction",
        "def cHyper : DivS := { h := 0, m1 := -1, m2 := 1 }",
        "def cHyper : DivS := { h := 0, m1 := -1, m2 := -1 }",
    ),
    (
        "mut3_gamma0_fibre_gap",
        "(14 - 11 - 4 : Int) = -1",
        "(15 - 11 - 4 : Int) = -1",
    ),
    (
        "mut4_so12_partition",
        "dp2Dot tS g1S = 10",
        "dp2Dot tS g1S = 9",
    ),
    (
        "mut5_c2_genus_41",
        "1 + (80 : Int) / 2 = 41",
        "1 + (80 : Int) / 2 = 40",
    ),
]


def _run_lean(path: Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [str(LEAN_BIN), str(path)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )


def _check_source_clean(source: str) -> dict[str, bool]:
    """Ensure pure Init with no imports, sorry, admit, native_decide, or custom axioms."""
    lines = source.splitlines()
    has_import = any(re.match(r"^\s*import\b", line) for line in lines)
    has_sorry = bool(re.search(r"\bsorry\b", source))
    has_admit = bool(re.search(r"\badmit\b", source))
    has_native_decide = bool(re.search(r"\bnative_decide\b", source))
    has_axiom_decl = any(re.match(r"^\s*axiom\b", line) for line in lines)
    return {
        "pure_init_no_import": not has_import,
        "no_sorry": not has_sorry,
        "no_admit": not has_admit,
        "no_native_decide": not has_native_decide,
        "no_custom_axiom": not has_axiom_decl,
    }


def _parse_axioms(stdout: str) -> dict[str, list[str]]:
    """Parse '#print axioms' lines from Lean stdout."""
    parsed: dict[str, list[str]] = {}
    for line in stdout.splitlines():
        m_no = re.match(r"^'([^']+)' does not depend on any axioms$", line.strip())
        if m_no:
            parsed[m_no.group(1)] = []
            continue
        m_ax = re.match(r"^'([^']+)' depends on axioms: \[([^\]]+)\]$", line.strip())
        if m_ax:
            axioms = [a.strip() for a in m_ax.group(2).split(",") if a.strip()]
            parsed[m_ax.group(1)] = axioms
    return parsed


def run_probe_b6(lean_path: Path = LEAN_FILE) -> dict[str, Any]:
    """Compile Lean 4.36.0 proofs, audit axioms/warnings, and verify 5 live failing mutations."""
    if not LEAN_BIN.is_file():
        return {"grade": "FAIL", "error": f"Lean binary missing at {LEAN_BIN}"}
    source = lean_path.read_text(encoding="utf-8")
    source_checks = _check_source_clean(source)

    proc = _run_lean(lean_path)
    combined_out = proc.stdout + "\n" + proc.stderr
    zero_warnings = "warning:" not in combined_out.lower()
    compile_ok = proc.returncode == 0 and zero_warnings

    axioms_map = _parse_axioms(proc.stdout)
    theorems_present = all(thm in axioms_map for thm in EXPECTED_THEOREMS)
    axioms_ok = theorems_present and all(
        set(ax_list).issubset(ALLOWED_AXIOMS) for ax_list in axioms_map.values()
    )

    mutation_results: dict[str, Any] = {}
    all_mutations_killed = True
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_root = Path(tmpdir)
        for name, old_str, new_str in MUTATIONS:
            count = source.count(old_str)
            if count != 1:
                mutation_results[name] = {
                    "replaced_count": count,
                    "killed": False,
                }
                all_mutations_killed = False
                continue
            mut_src = source.replace(old_str, new_str, 1)
            mut_file = tmp_root / f"{name}.lean"
            mut_file.write_text(mut_src, encoding="utf-8")
            mut_proc = _run_lean(mut_file)
            killed = mut_proc.returncode != 0
            if not killed:
                all_mutations_killed = False
            mutation_results[name] = {
                "replaced_count": count,
                "returncode": mut_proc.returncode,
                "killed": killed,
            }

    all_ok = (
        all(source_checks.values())
        and compile_ok
        and axioms_ok
        and all_mutations_killed
        and len(EXPECTED_THEOREMS) == 13
    )
    grade = "VERIFIED_PASS" if all_ok else "FAIL"
    return {
        "grade": grade,
        "lean_binary": str(LEAN_BIN),
        "theorem_count": len(EXPECTED_THEOREMS),
        "theorems": EXPECTED_THEOREMS,
        "source_checks": source_checks,
        "returncode": proc.returncode,
        "zero_warnings": zero_warnings,
        "axioms_map": axioms_map,
        "axioms_allowed_only": axioms_ok,
        "mutations_killed_count": sum(1 for v in mutation_results.values() if v["killed"]),
        "mutations_total": len(MUTATIONS),
        "mutations": mutation_results,
    }
