"""Standalone Pure-Init Lean 4.36.0 verifier and live mutation kill battery
for Wave 29 Route II (W29-R2).

Portable Lean binary resolution (zero hardcoded user-home paths).
"""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "lean" / "Wave29Route2InverseDesign.lean"
RESULTS_DIR = HERE / "results"


def resolve_lean_bin() -> str:
    found = shutil.which("lean")
    if found:
        return found
    elan_candidate = Path.home() / ".elan" / "bin" / "lean"
    if elan_candidate.exists():
        return str(elan_candidate)
    raise FileNotFoundError("Lean 4 binary not found on PATH or in ~/.elan/bin/lean")


MUTATIONS: list[tuple[str, str, str]] = [
    ("M01_bdgl_nc_floor_overclaim_71", "N_c >= 70 := by", "N_c >= 71 := by"),
    ("M02_A1_small_h11_overclaim_h11_7", "(hh : h11 <= 6)\n    (hcap : N_c <= 10 * h11)", "(hh : h11 <= 7)\n    (hcap : N_c <= 10 * h11)"),
    ("M03_A1_extra_u1_overclaim_h11_7", "(hh : h11 <= 6)\n    (hsub : h11m + 2 <= h11)", "(hh : h11 <= 7)\n    (hsub : h11m + 2 <= h11)"),
    ("M04_A2_bdgl_ceiling_relaxed_47000", "44842 * gs_den", "47000 * gs_den"),
    ("M05_A2_ed3_control_relaxed_1200", "234 * t_den", "1200 * t_den"),
    ("M06_A3_A4_whitney_cap_raised_170", "152 * Q_den", "170 * Q_den"),
    ("M07_A4_hydra_dneff_threshold_25pct", "17 * d_den", "25 * d_den"),
    ("M08_A5_diophantine_rhs_divisible_395", "(heq : 3160 * N_D3 + 395 * k_h = 107432)", "(heq : 3160 * N_D3 + 395 * k_h = 107440)"),
    ("M09_A6_c1b_tadpole_cap_raised_220", "5 * 182", "5 * 220"),
    ("M10_A7_N3_g2_hydra_overclaim_b3_ge_2", "(hb3 : b3 >= 3)", "(hb3 : b3 >= 2)"),
    ("M11_N5a_ebao_ceiling_relaxed_142", "133 * q", "142 * q"),
    ("M12_N5b_tcc_window_false_upper_bound", "17 * 17 < 2 * 20 * 20", "17 * 17 > 2 * 20 * 20"),
]


def _run_lean(lean_bin: str, path: Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [lean_bin, "-j1", str(path)],
        capture_output=True,
        text=True,
        env=env,
    )


def verify_lean() -> dict[str, Any]:
    lean_bin = resolve_lean_bin()
    ver_proc = subprocess.run([lean_bin, "--version"], capture_output=True, text=True, check=True)
    lean_version = ver_proc.stdout.strip()

    source = LEAN_FILE.read_text(encoding="utf-8")
    # Static hygiene checks
    import_lines = [l.strip() for l in source.splitlines() if re.match(r"^\s*import\s+", l)]
    sorry_hits = re.findall(r"\b(sorry|admit)\b", source)
    native_decide_hits = re.findall(r"\bnative_decide\b", source)
    theorem_names = re.findall(r"^theorem\s+([A-Za-z0-9_]+)", source, flags=re.M)

    proc = _run_lean(lean_bin, LEAN_FILE)
    combined_out = (proc.stdout + "\n" + proc.stderr).strip()
    warning_lines = [l for l in combined_out.splitlines() if "warning:" in l.lower()]
    axiom_lines = [l for l in proc.stdout.splitlines() if "depends on axioms" in l or "does not depend on any axioms" in l]
    classical_hits = [l for l in axiom_lines if "Classical.choice" in l]
    forbidden_axioms = [
        l for l in axiom_lines
        if any(bad in l for bad in ("sorryAx", "Classical.choice", "Lean.ofReduceBool", "Lean.trustCompiler"))
    ]

    # Run all 12 live kernel mutation tests
    mutation_results: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory() as tmpdir:
        for mut_id, old_str, new_str in MUTATIONS:
            if old_str not in source:
                raise RuntimeError(f"Mutation {mut_id} target substring not found in Lean file")
            mutated = source.replace(old_str, new_str, 1)
            mut_path = Path(tmpdir) / f"{mut_id}.lean"
            mut_path.write_text(mutated, encoding="utf-8")
            mproc = _run_lean(lean_bin, mut_path)
            rejected = mproc.returncode != 0
            raw_head = (mproc.stdout + " " + mproc.stderr).strip().splitlines()[:2]
            norm_head = [line.replace(str(tmpdir), "<tmpdir>") for line in raw_head]
            mutation_results.append(
                {
                    "mutation_id": mut_id,
                    "returncode": int(mproc.returncode),
                    "rejected_by_kernel": rejected,
                    "stderr_head": norm_head,
                }
            )

    mutations_rejected = sum(1 for m in mutation_results if m["rejected_by_kernel"])
    lean_passed = (
        proc.returncode == 0
        and len(import_lines) == 0
        and len(sorry_hits) == 0
        and len(native_decide_hits) == 0
        and len(warning_lines) == 0
        and len(classical_hits) == 0
        and len(forbidden_axioms) == 0
        and len(axiom_lines) == len(theorem_names)
        and mutations_rejected == len(MUTATIONS)
    )

    payload = {
        "schema_version": "wave29-route2-lean-status/1",
        "lean_version": lean_version,
        "lean_file": "lean/Wave29Route2InverseDesign.lean",
        "lean_passed": lean_passed,
        "returncode": int(proc.returncode),
        "pure_init_only": len(import_lines) == 0,
        "external_imports": import_lines,
        "theorems_count": len(theorem_names),
        "theorem_names": theorem_names,
        "axiom_audit_count": len(axiom_lines),
        "axiom_lines": axiom_lines,
        "warnings_count": len(warning_lines),
        "sorry_count": len(sorry_hits),
        "classical_choice_count": len(classical_hits),
        "native_decide_count": len(native_decide_hits),
        "mutations_total": len(MUTATIONS),
        "mutations_rejected": mutations_rejected,
        "mutations": mutation_results,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    (RESULTS_DIR / "v1b_lean_status.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return payload


if __name__ == "__main__":
    res = verify_lean()
    print(
        f"Lean 4.36.0 passed={res['lean_passed']} | theorems={res['theorems_count']} | "
        f"warnings={res['warnings_count']} | sorry={res['sorry_count']} | "
        f"Classical.choice={res['classical_choice_count']} | "
        f"mutations_rejected={res['mutations_rejected']}/{res['mutations_total']}"
    )
    if not res["lean_passed"]:
        raise SystemExit(1)
