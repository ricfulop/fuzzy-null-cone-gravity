"""Pure-Init Lean 4.36.0 compiler audit and live adversarial mutation verifier for W40-D3.

Verifies:
  1. Lean 4.36.0 + Lake clean build (`lake build`) with `-DwarningAsError=true`.
  2. Zero external imports (pure Init), zero forbidden tokens (sorry, admit, axiom,
     native_decide, Classical.choice), and live `#print axioms` audit on every theorem.
  3. >= 10 live adversarial statement mutations compiled under `lake build` and
     confirmed to FAIL (exit code != 0).
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

from common import RESULTS_DIR, TRACK_DIR, write_strict_json

LEAN_DIR = TRACK_DIR / "lean"
LEAN_FILE = LEAN_DIR / "Wave40D3Certificate.lean"

FORBIDDEN_TOKENS = ("sorry", "admit", "axiom ", "native_decide", "Classical.choice", "import Mathlib")

LIVE_MUTATIONS: list[tuple[str, str, str]] = [
    (
        "M01_corrupt_tw96_factor",
        "2 * (1 : Nat) * 3 = 6 * 1",
        "2 * (1 : Nat) * 3 = 7 * 1",
    ),
    (
        "M02_invert_nbreak_vs_tw16",
        "1000 * S < 8 * (S * S * S)",
        "8 * (S * S * S) < 1000 * S",
    ),
    (
        "M03_corrupt_tw96_at_nbreak",
        "(10000000000000000 : Nat) ^ 3 < 1728 * (S ^ 4)",
        "(10000000000000000 : Nat) ^ 3 > 1728 * (S ^ 4)",
    ),
    (
        "M04_break_pow2_threshold",
        "theorem pow2_gt_sq (n : Nat) (hn : 5 ≤ n) : n * n < 2 ^ n",
        "theorem pow2_gt_sq (n : Nat) (hn : 4 ≤ n) : n * n < 2 ^ n",
    ),
    (
        "M05_invert_branchina_bbn",
        "43 * 1459 * 100 > 7 * (10000 - 1459) * 17",
        "43 * 1459 * 100 < 7 * (10000 - 1459) * 17",
    ),
    (
        "M06_invert_kw_crossover",
        "4 * q_num * L_cross < 4 * q_den * rho_L",
        "4 * q_den * rho_L < 4 * q_num * L_cross",
    ),
    (
        "M07_invert_sol_reheating",
        "25 < 155 ∧",
        "155 < 25 ∧",
    ),
    (
        "M08_invert_gkr_b10",
        "244 * 244 * (10 : Nat) ^ 18 < (400 : Nat) ^ 9",
        "244 * 244 * (10 : Nat) ^ 18 > (400 : Nat) ^ 9",
    ),
    (
        "M09_invert_cassini_ceiling",
        "23 * (b2_den + b2_num) < 1000000 * (2 * b2_num)",
        "1000000 * (2 * b2_num) < 23 * (b2_den + b2_num)",
    ),
    (
        "M10_forge_d3_breach_verdict",
        "classifyD3 auditedDoorD3Mechanisms = .SCOPED_OBSTRUCTION_DOOR_D3_CLOSED",
        "classifyD3 auditedDoorD3Mechanisms = .CONSTRUCTIVE_DOOR_D3_BREACH",
    ),
]


def _lean_env() -> dict[str, str]:
    env = dict(os.environ)
    elan_bin = str(Path.home() / ".elan" / "bin")
    env["PATH"] = f"{elan_bin}:{env.get('PATH', '')}"
    return env


def _run_cmd(cmd: list[str], cwd: Path, env: dict[str, str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        cmd,
        cwd=str(cwd),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )


def run_lean_verification() -> dict[str, Any]:
    env = _lean_env()
    src = LEAN_FILE.read_text(encoding="utf-8")

    # 1. Static hygiene audit: zero external imports, zero forbidden tokens
    import_lines = [ln.strip() for ln in src.splitlines() if ln.strip().startswith("import ")]
    forbidden_hits = [tok for tok in FORBIDDEN_TOKENS if tok in src]
    theorem_names = re.findall(r"^theorem\s+(thm\d+_[A-Za-z0-9_]+)\b", src, re.M)

    # 2. Check Lean version
    ver_proc = _run_cmd(["lean", "--version"], LEAN_DIR, env)
    lean_version_str = ver_proc.stdout.strip()

    # 3. Clean lake build of primary certificate
    build_proc = _run_cmd(["lake", "build"], LEAN_DIR, env)
    primary_ok = (build_proc.returncode == 0)

    # 4. Live #print axioms audit on every named thmXX theorem
    axiom_lines = [src, ""] + [f"#print axioms Wave40D3.{t}" for t in theorem_names]
    with tempfile.TemporaryDirectory() as tmpdir:
        ax_file = Path(tmpdir) / "AxiomAudit.lean"
        ax_file.write_text("\n".join(axiom_lines) + "\n", encoding="utf-8")
        ax_proc = _run_cmd(["lean", "-DwarningAsError=true", str(ax_file)], Path(tmpdir), env)
    ax_ok = (ax_proc.returncode == 0)
    axioms_by_theorem: dict[str, list[str]] = {}
    for ln in ax_proc.stdout.splitlines():
        m = re.match(r"^'Wave40D3\.(thm\d+_[A-Za-z0-9_]+)' depends on axioms: \[(.*)\]$", ln.strip())
        if m:
            axs = [a.strip() for a in m.group(2).split(",") if a.strip()]
            axioms_by_theorem[m.group(1)] = axs
        else:
            m0 = re.match(r"^'Wave40D3\.(thm\d+_[A-Za-z0-9_]+)' does not depend on any axioms$", ln.strip())
            if m0:
                axioms_by_theorem[m0.group(1)] = []

    forbidden_axioms_used = sorted(
        {
            ax
            for axs in axioms_by_theorem.values()
            for ax in axs
            if ax not in ("propext", "Quot.sound")
        }
    )

    # 5. Live adversarial mutation battery via real `lake build`
    mutation_results: list[dict[str, Any]] = []
    for mid, target, replacement in LIVE_MUTATIONS:
        if target not in src:
            raise ValueError(f"Mutation target for {mid} not found in {LEAN_FILE.name}")
        mut_src = src.replace(target, replacement, 1)
        with tempfile.TemporaryDirectory() as tmpdir:
            tpath = Path(tmpdir)
            shutil.copy(LEAN_DIR / "lean-toolchain", tpath / "lean-toolchain")
            shutil.copy(LEAN_DIR / "lakefile.lean", tpath / "lakefile.lean")
            (tpath / "Wave40D3Certificate.lean").write_text(mut_src, encoding="utf-8")
            mproc = _run_cmd(["lake", "build"], tpath, env)
            rejected = (mproc.returncode != 0)
            mutation_results.append(
                {
                    "id": mid,
                    "exit_code": mproc.returncode,
                    "rejected": rejected,
                }
            )

    rejected_count = sum(1 for m in mutation_results if m["rejected"])
    all_passed = (
        primary_ok
        and ax_ok
        and ("4.36.0" in lean_version_str)
        and len(import_lines) == 0
        and len(forbidden_hits) == 0
        and len(forbidden_axioms_used) == 0
        and len(theorem_names) >= 14
        and len(axioms_by_theorem) == len(theorem_names)
        and rejected_count == len(LIVE_MUTATIONS)
    )

    payload = {
        "schema_version": "w40d3-lean-v1",
        "lean_version": lean_version_str,
        "pure_init_only": len(import_lines) == 0,
        "external_imports": import_lines,
        "forbidden_tokens_found": forbidden_hits,
        "primary_lake_build_exit_code": build_proc.returncode,
        "theorem_count": len(theorem_names),
        "theorem_names": theorem_names,
        "zero_axiom_theorem_count": sum(1 for axs in axioms_by_theorem.values() if len(axs) == 0),
        "axioms_by_theorem": axioms_by_theorem,
        "forbidden_axioms_used": forbidden_axioms_used,
        "classical_choice_used": "Classical.choice" in forbidden_axioms_used,
        "mutations_total": len(LIVE_MUTATIONS),
        "mutations_rejected": rejected_count,
        "mutations": mutation_results,
        "all_passed": all_passed,
    }
    write_strict_json(RESULTS_DIR / "lean_verification.json", payload)
    return payload


if __name__ == "__main__":
    res = run_lean_verification()
    print(
        f"LEAN OK={res['all_passed']}: {res['theorem_count']} theorems "
        f"({res['zero_axiom_theorem_count']} zero-axiom), "
        f"{res['mutations_rejected']}/{res['mutations_total']} live lake-build mutations rejected, "
        f"forbidden_axioms={res['forbidden_axioms_used']}"
    )
    sys.exit(0 if res["all_passed"] else 1)
