"""Compile Pure-Init Lean 4.36.0 certification, audit axioms, and run 12 live failing mutations."""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any


HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "lean" / "B9R69Cert.lean"
OUT_JSON = HERE / "results" / "w5_lean_status.json"


def find_lean_binary() -> str:
    found = shutil.which("lean")
    if found:
        return found
    candidate = Path.home() / ".elan" / "bin" / "lean"
    if candidate.is_file():
        return str(candidate)
    raise FileNotFoundError("Lean 4 binary not found on PATH or ~/.elan/bin/lean")


def run_lean(lean_bin: str, path: Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [lean_bin, str(path)],
        capture_output=True,
        text=True,
        env=env,
        timeout=60,
        check=False,
    )


MUTATIONS: list[tuple[str, str, str]] = [
    ("M01_r69_forced_1d_wrong_bound", "(h96 : m0 - m1 - m2 - m3 ≥ -(k : Int)) :\n    m1 = 0 ∧ m2 = 0 ∧ m3 = 0 ∧ -(k : Int) ≤ m0 ∧ m0 ≤ 0 :=", "(h96 : m0 - m1 - m2 - m3 ≥ -(k : Int)) :\n    m1 = 0 ∧ m2 = 0 ∧ m3 = 0 ∧ -(k : Int) ≤ m0 ∧ m0 ≤ -1 :="),
    ("M02_r69_injectivity_relaxed_h88", "(h80 : -m1 - m2 ≥ 1)\n    (h88 : m2 ≥ 1)", "(h80 : -m1 - m2 ≥ 1)\n    (h88 : m2 ≥ -2)"),
    ("M03_r69_even_octic_wrong_count", "r69EvenCountDeg8 = 5", "r69EvenCountDeg8 = 4"),
    ("M04_ks106_forced_1d_wrong_bound", "(h140 : m0 - m1 - m2 - m3 ≥ -(k : Int)) :\n    m1 = 0 ∧ m2 = 0 ∧ m3 = 0 ∧ -(k : Int) ≤ m0 ∧ m0 ≤ 0 :=", "(h140 : m0 - m1 - m2 - m3 ≥ -(k : Int)) :\n    m1 = 1 ∧ m2 = 0 ∧ m3 = 0 ∧ -(k : Int) ≤ m0 ∧ m0 ≤ 0 :="),
    ("M05_r11_extra_monomial_odd_parity", "((m0 + m1 + m2 + m3) % 2 = 0)", "((m0 + m1 + m2 + m3) % 2 = 1)"),
    ("M06_padic_cancel_broken", "(7 + 9 : Int) = 2 * 8", "(7 + 7 : Int) = 2 * 8"),
    ("M07_isotropic_unique_corrupted", "(a0 == 0 && a1 == 20)", "(a0 == 0 && a1 == 10)"),
    ("M08_f12_isotropic_nonzero", "dotList f12Vec (matVec G12 f12Vec) = 0", "dotList f12Vec (matVec G12 f12Vec) = 2"),
    ("M09_hodge_even_bound_too_tight", "-fSq ≥ 2 ∧ -(4 * fSq) ≥ 8", "-fSq ≥ 4 ∧ -(4 * fSq) ≥ 8"),
    ("M10_four_flux_gram_non_orth", "[ 0, -8,  0,  0],", "[ 2, -8,  0,  0],"),
    ("M11_w2_tadpole_margin_wrong", "(73 : Int) - 38 - 8 = 27", "(73 : Int) - 38 - 8 = 29"),
    ("M12_spread_ratio_too_high", "1313 > 12 * 107", "1313 > 13 * 107"),
]


def verify_lean_and_mutations() -> dict[str, Any]:
    lean_bin = find_lean_binary()
    ver_proc = subprocess.run(
        [lean_bin, "--version"],
        capture_output=True,
        text=True,
        env={**os.environ, "ELAN_OFFLINE": "1"},
        timeout=30,
        check=True,
    )
    lean_version = ver_proc.stdout.strip().splitlines()[0]

    src = LEAN_FILE.read_text(encoding="utf-8")
    # Static hygiene checks: zero imports, zero sorry, zero native_decide, zero axiom
    imports = re.findall(r"^\s*import\s+\S+", src, flags=re.MULTILINE)
    sorry_hits = re.findall(r"\bsorry\b", src)
    native_decide_hits = re.findall(r"\bnative_decide\b", src)
    theorems = re.findall(r"^theorem\s+(T\d+_[A-Za-z0-9_]+)", src, flags=re.MULTILINE)

    if imports:
        raise RuntimeError(f"Non-pure-Init imports found: {imports}")
    if sorry_hits:
        raise RuntimeError(f"sorry found in {LEAN_FILE}")
    if native_decide_hits:
        raise RuntimeError(f"native_decide found in {LEAN_FILE}")

    # 1. Compile original Lean file
    res = run_lean(lean_bin, LEAN_FILE)
    warnings_count = len(re.findall(r"\bwarning:", res.stdout + res.stderr))
    if res.returncode != 0 or warnings_count != 0:
        raise RuntimeError(
            f"Lean build failed (rc={res.returncode}, warnings={warnings_count}):\n"
            f"STDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
        )

    # 2. Axiom audit via temporary wrapper appending `#print axioms Wave25B9.<thm>`
    axiom_lines = "\n".join(f"#print axioms Wave25B9.{t}" for t in theorems)
    with tempfile.TemporaryDirectory() as tmpdir:
        ax_file = Path(tmpdir) / "B9AxiomAudit.lean"
        ax_file.write_text(src + "\n" + axiom_lines + "\n", encoding="utf-8")
        ax_res = run_lean(lean_bin, ax_file)
        if ax_res.returncode != 0:
            raise RuntimeError(f"Axiom audit failed:\n{ax_res.stdout}\n{ax_res.stderr}")
        ax_out = ax_res.stdout + "\n" + ax_res.stderr

    classical_choice_count = len(re.findall(r"\bClassical\.choice\b", ax_out))
    sorry_ax_count = len(re.findall(r"\bsorryAx\b", ax_out))
    reduce_bool_count = len(re.findall(r"\bLean\.ofReduceBool\b", ax_out))
    zero_axiom_theorems = len(
        re.findall(r"does not depend on any axioms", ax_out)
    )
    if classical_choice_count != 0 or sorry_ax_count != 0 or reduce_bool_count != 0:
        raise RuntimeError(
            f"Disallowed axioms detected: Classical.choice={classical_choice_count}, "
            f"sorryAx={sorry_ax_count}, ofReduceBool={reduce_bool_count}"
        )

    # 3. Run 12 live failing mutations
    mut_results: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory() as tmpdir:
        for mid, target, repl in MUTATIONS:
            if src.count(target) != 1:
                raise RuntimeError(
                    f"Mutation {mid} target matched {src.count(target)} times (expected 1)"
                )
            mutated = src.replace(target, repl, 1)
            mfile = Path(tmpdir) / f"{mid}.lean"
            mfile.write_text(mutated, encoding="utf-8")
            mres = run_lean(lean_bin, mfile)
            rejected = mres.returncode != 0
            mut_results.append(
                {
                    "mutation_id": mid,
                    "returncode": mres.returncode,
                    "rejected": rejected,
                }
            )
            if not rejected:
                raise RuntimeError(f"LIVE MUTATION {mid} WAS NOT REJECTED BY LEAN!")

    payload = {
        "schema_version": "wave25_B9_w5_lean_status_v1",
        "status": "COMPLETED",
        "lean_version": lean_version,
        "lean_file": "lean/B9R69Cert.lean",
        "lean_file_sha256": hashlib.sha256(LEAN_FILE.read_bytes()).hexdigest(),
        "pure_init_zero_imports": True,
        "lean_theorems_proved": len(theorems),
        "zero_axiom_theorems": zero_axiom_theorems,
        "theorem_names": theorems,
        "lean_classical_choice_count": classical_choice_count,
        "lean_sorry_count": sorry_ax_count,
        "lean_reduce_bool_count": reduce_bool_count,
        "lean_warnings": warnings_count,
        "lean_live_mutations_total": len(mut_results),
        "lean_live_mutations_rejected": sum(1 for m in mut_results if m["rejected"]),
        "mutations": mut_results,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(
        json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return payload


if __name__ == "__main__":
    out = verify_lean_and_mutations()
    print(
        f"LEAN PASS: {out['lean_theorems_proved']} thms "
        f"({out['zero_axiom_theorems']} zero-axiom), "
        f"{out['lean_classical_choice_count']} Classical.choice, "
        f"{out['lean_warnings']} warnings, "
        f"{out['lean_live_mutations_rejected']}/{out['lean_live_mutations_total']} live mutations rejected"
    )
