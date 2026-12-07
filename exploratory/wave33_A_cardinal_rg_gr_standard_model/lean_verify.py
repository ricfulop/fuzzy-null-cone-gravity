"""Pure-Init Lean 4.36.0 verifier + 10 live adversarial kernel mutations for Wave 33 Track W33-A."""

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

LEAN_BIN_CANDIDATES = [
    os.path.expanduser("~/.elan/bin/lean"),
    shutil.which("lean") or "",
]


def _find_lean() -> str:
    for cand in LEAN_BIN_CANDIDATES:
        if cand and Path(cand).is_file():
            return cand
    raise RuntimeError("Lean 4 executable not found")


def _run_lean(lean_bin: str, lean_file: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [lean_bin, str(lean_file)],
        capture_output=True,
        text=True,
        check=False,
    )


def verify_lean_and_mutations() -> Dict[str, Any]:
    lean_bin = _find_lean()
    ver_proc = subprocess.run([lean_bin, "--version"], capture_output=True, text=True, check=True)
    lean_version = ver_proc.stdout.strip()

    track_dir = Path(__file__).resolve().parent
    lean_file = track_dir / "lean" / "Wave33TrackA.lean"
    source = lean_file.read_text(encoding="utf-8")
    lean_sha256 = hashlib.sha256(lean_file.read_bytes()).hexdigest()

    # Static hygiene checks on Lean source
    has_import = bool(re.search(r"^\s*import\s+", source, re.M))
    sorry_count = len(re.findall(r"\bsorry\b|\badmit\b", source))
    native_decide_count = len(re.findall(r"\bnative_decide\b", source))
    theorem_names = re.findall(r"^\s*theorem\s+([A-Za-z0-9_]+)", source, re.M)

    # Compile clean file
    proc = _run_lean(lean_bin, lean_file)
    stdout = proc.stdout
    stderr = proc.stderr
    build_ok = proc.returncode == 0
    warning_lines = [
        line for line in (stdout + "\n" + stderr).splitlines() if "warning:" in line.lower()
    ]

    # Parse #print axioms outputs
    axioms_by_thm: Dict[str, List[str]] = {}
    all_axioms: set[str] = set()
    zero_axiom_count = 0
    for line in stdout.splitlines():
        m_none = re.match(r"^'Wave33TrackA\.([A-Za-z0-9_]+)' does not depend on any axioms$", line.strip())
        if m_none:
            axioms_by_thm[m_none.group(1)] = []
            zero_axiom_count += 1
            continue
        m_ax = re.match(r"^'Wave33TrackA\.([A-Za-z0-9_]+)' depends on axioms: \[([^\]]*)\]$", line.strip())
        if m_ax:
            axs = [a.strip() for a in m_ax.group(2).split(",") if a.strip()]
            axioms_by_thm[m_ax.group(1)] = axs
            all_axioms.update(axs)

    classical_choice_used = "Classical.choice" in all_axioms

    # 10 live adversarial kernel mutations (every single one MUST be rejected by Lean 4 kernel!)
    mutations: List[Tuple[str, str, str]] = [
        (
            "M01_fake_positive_sm_delta",
            "((28 : Int) - 2 * 45 < 0)",
            "((28 : Int) - 2 * 45 > 0)",
        ),
        (
            "M02_fake_graviton_flips_delta",
            "(28 : Int) + (10 - 8) - 90 = -60",
            "(28 : Int) + (10 - 8) - 90 = 60",
        ),
        (
            "M03_fake_48weyl_delta_count",
            "(30 : Int) - 2 * 48 = -66",
            "(30 : Int) - 2 * 48 = -60",
        ),
        (
            "M04_fake_fermion_root_sign_flip",
            "D * (4 * x * r - D * x * x * r * r - 4 * r * r) < 0",
            "D * (4 * x * r - D * x * x * r * r - 4 * r * r) > 0",
        ),
        (
            "M05_fake_species_split_ratio_half",
            "(30 * q - 90 * p > 0) ↔ (3 * p < q)",
            "(30 * q - 90 * p > 0) ↔ (2 * p < q)",
        ),
        (
            "M06_fake_r3_min_bosons_60",
            "(30 + nb - 90 ≥ 1) ↔ (nb ≥ 61)",
            "(30 + nb - 90 ≥ 1) ↔ (nb ≥ 60)",
        ),
        (
            "M07_fake_7_thermal_bosons_pass_neff",
            "7 ^ 3 * 427 ^ 4 * 17 ^ 3 < (4 * 7) ^ 3 * 43 ^ 4 * 100 ^ 3",
            "(4 * 7) ^ 3 * 43 ^ 4 * 100 ^ 3 ≤ 7 ^ 3 * 427 ^ 4 * 17 ^ 3",
        ),
        (
            "M08_fake_qcd_dof_jump_19",
            "(3 : Int) - ((16 : Int) - 36) = 23",
            "(3 : Int) - ((16 : Int) - 36) = 19",
        ),
        (
            "M09_fake_nuckn_0p64_passes_bbn",
            "17 * 7 * (6 * 31416 - 6400) < 43 * 100 * 6400",
            "43 * 100 * 6400 ≤ 17 * 7 * (6 * 31416 - 6400)",
        ),
        (
            "M10_fake_verdict_bypasses_integrity",
            "decideVerdict false repairsCount viableCount allClear allObs openC = Verdict.HOLD_EXACT_OPEN_GAP",
            "decideVerdict false repairsCount viableCount allClear allObs openC = Verdict.CONSTRUCTIVE_SM_CARDINAL_VIABLE",
        ),
    ]

    mutation_results: List[Dict[str, Any]] = []
    rejected_count = 0
    with tempfile.TemporaryDirectory(prefix="w33a_lean_mut_") as tmpdir:
        tmp_path = Path(tmpdir)
        for mid, old_str, new_str in mutations:
            assert old_str in source, f"Mutation anchor missing for {mid}"
            mutated = source.replace(old_str, new_str, 1)
            mfile = tmp_path / f"{mid}.lean"
            mfile.write_text(mutated, encoding="utf-8")
            mproc = _run_lean(lean_bin, mfile)
            rejected = mproc.returncode != 0
            if rejected:
                rejected_count += 1
            mutation_results.append(
                {
                    "id": mid,
                    "returncode": mproc.returncode,
                    "rejected": rejected,
                }
            )

    return {
        "lean_version": lean_version,
        "lean_file": "lean/Wave33TrackA.lean",
        "lean_file_sha256": lean_sha256,
        "build_ok": build_ok,
        "pure_init_no_mathlib": not has_import,
        "warnings": len(warning_lines),
        "sorry_count": sorry_count,
        "native_decide_count": native_decide_count,
        "classical_choice_used": classical_choice_used,
        "axioms_used": sorted(all_axioms),
        "theorem_count": len(theorem_names),
        "zero_axiom_theorem_count": zero_axiom_count,
        "theorems": theorem_names,
        "mutations_total": len(mutations),
        "mutations_rejected": rejected_count,
        "mutations_escaped": len(mutations) - rejected_count,
        "mutation_results": mutation_results,
        "bounded_scope_note": (
            "Pure-Init Lean 4.36.0 kernel proofs cover exact integer/rational DOF supertraces, "
            "fermion-dominance discriminant/root destruction, constructive repair thresholds, "
            "quartic Vise cardinality scaling, QCD confinement DOF jump, master quadratic balance, "
            "Cribiori-Tonioni CEB vanishing, nuCKN BBN ceiling, and 3-way fail-closed gate logic; "
            "continuum 120-digit integrals and loop functions are verified in Python/SymPy and "
            "cross-checked independently."
        ),
        "stderr": stderr.strip(),
    }


if __name__ == "__main__":
    res = verify_lean_and_mutations()
    out_path = Path(__file__).resolve().parent / "results" / "lean_status.json"
    out_path.write_text(
        json.dumps(res, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(
        f"Lean 4.36.0: build_ok={res['build_ok']}, theorems={res['theorem_count']} "
        f"(zero-axiom={res['zero_axiom_theorem_count']}), axioms={res['axioms_used']}, "
        f"warnings={res['warnings']}, mutations_rejected={res['mutations_rejected']}/{res['mutations_total']}"
    )
    if not res["build_ok"]:
        print("STDERR:", res["stderr"])
    assert res["build_ok"] and res["warnings"] == 0 and res["mutations_escaped"] == 0
