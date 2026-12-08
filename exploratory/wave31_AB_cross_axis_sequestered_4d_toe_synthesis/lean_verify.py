"""Pure-Init Lean 4.36.0 kernel verifier + live adversarial mutation suite for Wave 31 W31-AB."""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any

TRACK_DIR = Path(__file__).resolve().parent
LEAN_FILE = TRACK_DIR / "lean" / "Wave31ABCrossAxis.lean"
RESULTS_DIR = TRACK_DIR / "results"


def resolve_lean_bin() -> str:
    env_lean = os.environ.get("LEAN")
    if env_lean and Path(env_lean).is_file():
        return env_lean
    found = shutil.which("lean")
    if found:
        return found
    elan = Path.home() / ".elan" / "bin" / "lean"
    if elan.is_file():
        return str(elan)
    raise FileNotFoundError("Lean 4 executable not found in LEAN, PATH, or ~/.elan/bin/lean")


def run_lean_verify() -> dict[str, Any]:
    lean_bin = resolve_lean_bin()
    ver_proc = subprocess.run([lean_bin, "--version"], capture_output=True, text=True, check=True)
    lean_version = ver_proc.stdout.strip().splitlines()[0]

    src = LEAN_FILE.read_text(encoding="utf-8")
    # Static hygiene checks
    has_import = bool(re.search(r"^\s*import\s+", src, flags=re.MULTILINE))
    sorry_hits = len(re.findall(r"\b(sorry|admit)\b", src))
    native_decide_hits = len(re.findall(r"\bnative_decide\b", src))
    theorem_names = re.findall(r"^\s*theorem\s+(thm\w+)", src, flags=re.MULTILINE)

    proc = subprocess.run([lean_bin, str(LEAN_FILE)], capture_output=True, text=True)
    kernel_ok = proc.returncode == 0
    stdout_all = proc.stdout + "\n" + proc.stderr
    has_warning = "warning:" in stdout_all.lower()
    has_classical_choice = "Classical.choice" in stdout_all
    has_sorry_ax = "sorryAx" in stdout_all
    has_reduce_bool = "ofReduceBool" in stdout_all

    # 10 Live adversarial mutations (EVERY ONE MUST BE REJECTED with returncode != 0!)
    mutations = [
        ("M01_a1_bmp07_flip_bound", "¬ (h11m ≥ 5)", "¬ (h11m ≥ 4)"),
        ("M02_a5_f11_diophantine_false", "≠ 107432", "≠ 107440"),
        ("M03_a7_g2_hydra_false_b3_ge_2", "hb : b3 ≥ 3", "hb : b3 ≥ 2"),
        ("M04_a10_cy4_master_wrong_dir", "3 * 3332 < 13288", "3 * 3332 > 13288"),
        ("M05_u2_fR_overclaim_ceiling", "≥ 551 * (p * p)", "≥ 552 * (p * p)"),
        ("M06_u3b_fig10_overclaim_u", "5 * ud < 26 * un", "6 * ud < 26 * un"),
        ("M07_u3c_b_overclaim_18", "hbn_hi : bn ≤ 17 * bd", "hbn_hi : bn ≤ 18 * bd"),
        ("M08_riabokon_wrong_bracket", "((18378 : Int) * 18378 - 100000 * 18378 + 1500000000 < 0)", "((18377 : Int) * 18377 - 100000 * 18377 + 1500000000 < 0)"),
        ("M09_stelle_a1c_r3_false", "hr : r ≥ 4", "hr : r ≥ 3"),
        ("M10_knorr_platania_sign_flip", "(3 * (792 : Int) - 9550 - 2 * 55 < 0)", "(3 * (792 : Int) - 9550 - 2 * 55 > 0)"),
    ]

    mutation_results: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory() as tmpdir:
        for mid, target, repl in mutations:
            assert target in src, f"Mutation target not found for {mid}: {target}"
            mutated = src.replace(target, repl, 1)
            mpath = Path(tmpdir) / f"{mid}.lean"
            mpath.write_text(mutated, encoding="utf-8")
            mproc = subprocess.run([lean_bin, str(mpath)], capture_output=True, text=True)
            mutation_results.append(
                {
                    "mutation_id": mid,
                    "exit_code": int(mproc.returncode),
                    "rejected": mproc.returncode != 0,
                }
            )

    rejected_count = sum(1 for m in mutation_results if m["rejected"])
    all_passed = (
        kernel_ok
        and (not has_import)
        and (sorry_hits == 0)
        and (native_decide_hits == 0)
        and (not has_warning)
        and (not has_classical_choice)
        and (not has_sorry_ax)
        and (not has_reduce_bool)
        and (rejected_count == len(mutations))
    )

    output = {
        "schema_version": "wave31_ab_lean_status_v1",
        "lean_version": lean_version,
        "lean_file": "lean/Wave31ABCrossAxis.lean",
        "kernel_exit_code": int(proc.returncode),
        "lean_passed": all_passed,
        "lean_pure_init": not has_import,
        "lean_sorry_count": sorry_hits,
        "native_decide_count": native_decide_hits,
        "warning_free": not has_warning,
        "classical_choice_used": has_classical_choice,
        "sorry_ax_used": has_sorry_ax,
        "theorem_count": len(theorem_names),
        "theorems": theorem_names,
        "mutations_tested": len(mutations),
        "lean_mutations_rejected": rejected_count,
        "mutation_results": mutation_results,
        "axioms_report": [line.strip() for line in proc.stdout.splitlines() if "depends on axioms" in line],
    }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RESULTS_DIR / "v1b_lean_status.json"
    out_path.write_text(
        json.dumps(output, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    return output


if __name__ == "__main__":
    res = run_lean_verify()
    print(
        f"Lean verify: passed={res['lean_passed']}, pure_init={res['lean_pure_init']}, "
        f"theorems={res['theorem_count']}, rejected={res['lean_mutations_rejected']}/{res['mutations_tested']}, "
        f"warnings_free={res['warning_free']}, classical_choice={res['classical_choice_used']}"
    )
    for ax in res["axioms_report"]:
        print(" ", ax)
