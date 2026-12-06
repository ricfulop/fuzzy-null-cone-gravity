"""Probe M5: Pure-Init Lean 4.36.0 verifier and 12-mutation kernel harness for Wave 25 Lane B8d.

Verifies:
  1. Zero imports, zero forbidden tokens (sorry, admit, axiom, opaque, native_decide, unsafe, ...).
  2. Clean Lean 4.36.0 compilation with 0 warnings / 0 errors.
  3. Exact theorem count >= 24 and #print axioms strictly subset of {propext, Quot.sound}
     (ZERO Classical.choice!).
  4. 12/12 live kernel mutations rejected with nonzero exit code.
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any

from pin_loader import LANE_DIR, sha256_file, strict_json_dumps

LEAN_FILE = LANE_DIR / "lean" / "B8dKS106Cert.lean"
FORBIDDEN_TOKENS = (
    "sorry",
    "admit",
    "axiom ",
    "opaque ",
    "native_decide",
    "unsafe ",
    "implemented_by",
    "extern ",
    "partial ",
)
ALLOWED_AXIOMS = frozenset({"propext", "Quot.sound"})


def find_lean_binary() -> str:
    found = shutil.which("lean")
    if found:
        return found
    elan = Path.home() / ".elan" / "bin" / "lean"
    if elan.is_file():
        return str(elan)
    raise FileNotFoundError("Lean 4 binary not found on PATH or in ~/.elan/bin/lean")


def _strip_comments(src: str) -> str:
    no_block = re.sub(r"/-.*?-/", "", src, flags=re.DOTALL)
    return re.sub(r"--[^\n]*", "", no_block)


def run_lean_verification(lane_dir: Path = LANE_DIR, write_output: bool = True) -> dict[str, Any]:
    lean_bin = find_lean_binary()
    ver_proc = subprocess.run([lean_bin, "--version"], capture_output=True, text=True, check=True)
    lean_version = ver_proc.stdout.strip().splitlines()[0]

    lean_path = lane_dir / "lean" / "B8dKS106Cert.lean"
    src = lean_path.read_text(encoding="utf-8")
    code_only = _strip_comments(src)

    # 1. Zero imports & zero forbidden tokens
    imports = re.findall(r"^\s*import\s+\S+", code_only, flags=re.MULTILINE)
    if imports:
        raise RuntimeError(f"Pure-Init Lean file must have 0 imports, found: {imports}")
    bad_hits = [tok for tok in FORBIDDEN_TOKENS if tok in code_only]
    if bad_hits:
        raise RuntimeError(f"Forbidden Lean tokens detected: {bad_hits}")

    # 2. Extract all theorem names
    theorems = re.findall(r"^\s*theorem\s+([A-Za-z0-9_']+)", code_only, flags=re.MULTILINE)
    if len(theorems) < 24:
        raise RuntimeError(f"Expected >= 24 theorems, found {len(theorems)}")

    # 3. Compile main file cleanly (0 warnings, 0 errors)
    env = dict(os.environ)
    proc = subprocess.run([lean_bin, str(lean_path)], capture_output=True, text=True, env=env, check=False)
    if proc.returncode != 0 or proc.stdout.strip() or proc.stderr.strip():
        raise RuntimeError(
            f"Lean compilation failed or emitted warnings (rc={proc.returncode}):\n"
            f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )

    # 4. Run #print axioms on EVERY theorem via temporary wrapper file
    axioms_by_thm: dict[str, list[str]] = {}
    all_axioms: set[str] = set()
    with tempfile.TemporaryDirectory(prefix="b8d_lean_ax_") as td:
        ax_file = Path(td) / "CheckAxioms.lean"
        ax_lines = [src, ""]
        for thm in theorems:
            ax_lines.append(f"#print axioms Wave25B8dKS106.{thm}")
        ax_file.write_text("\n".join(ax_lines) + "\n", encoding="utf-8")
        ax_proc = subprocess.run([lean_bin, str(ax_file)], capture_output=True, text=True, env=env, check=False)
        if ax_proc.returncode != 0:
            raise RuntimeError(f"Axiom check failed:\n{ax_proc.stdout}\n{ax_proc.stderr}")
        for line in ax_proc.stdout.splitlines():
            m_none = re.match(r"^'Wave25B8dKS106\.([^']+)' does not depend on any axioms$", line.strip())
            if m_none:
                axioms_by_thm[m_none.group(1)] = []
                continue
            m_dep = re.match(r"^'Wave25B8dKS106\.([^']+)' depends on axioms: \[([^\]]+)\]$", line.strip())
            if m_dep:
                axs = [a.strip() for a in m_dep.group(2).split(",") if a.strip()]
                axioms_by_thm[m_dep.group(1)] = axs
                all_axioms.update(axs)

    if len(axioms_by_thm) != len(theorems):
        raise RuntimeError(f"Axiom parser matched {len(axioms_by_thm)}/{len(theorems)} theorems")
    disallowed = sorted(all_axioms - ALLOWED_AXIOMS)
    if disallowed:
        raise RuntimeError(f"Disallowed axioms used (must be subset of {sorted(ALLOWED_AXIOMS)}): {disallowed}")

    # 5. Live 12-mutation kernel rejection suite
    mutations: list[tuple[str, str, str]] = [
        ("M01_chi_wrong_sign", "chi_ks106 = 204", "chi_ks106 = -204"),
        ("M02_bbhl_wrong_sign", "-(chi_ks106 * zeta3_scaled) < 0", "-(chi_ks106 * zeta3_scaled) > 0"),
        ("M03_bulk_count_104", "23 + 82 = (105 : Nat)", "23 + 82 = (104 : Nat)"),
        ("M04_k3_gap_18", "105 - 86 = (19 : Nat)", "105 - 86 = (18 : Nat)"),
        ("M05_newton_split_20", "10 + 8 + 1 = (19 : Nat)", "10 + 8 + 1 = (20 : Nat)"),
        ("M06_Rstar_wrong_22", "414 * 6 = (108 * 23 : Nat)", "414 * 6 = (108 * 22 : Nat)"),
        ("M07_pfaffian_gap_18", "6 * (tau_max - tau_min) ≥ 17 * tau_min", "6 * (tau_max - tau_min) ≥ 18 * tau_min"),
        ("M08_ks74_ratio_203", "(101 * 6 : Nat) * 23 = (3 * 23) * 202", "(101 * 6 : Nat) * 23 = (3 * 23) * 203"),
        ("M09_involution_stabilizer", "241 < (547 : Nat)", "241 = (547 : Nat)"),
        ("M10_index_split_wrong", "(6 : Nat) = 3 * 2", "(6 : Nat) = 3 * 3"),
        ("M11_verdict_wrong_actual", "VerdictClass.OBSTRUCTED_SCOPED_EQUAL_PFAFFIAN_ALIGNMENT", "VerdictClass.EXTCONE_STRETCHED_ALIGNED_CHAMBER_CERTIFIED"),
        ("M12_overclaim_flag_true", "link3_full_pass_claimed = false", "link3_full_pass_claimed = true"),
    ]
    mut_results: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory(prefix="b8d_lean_mut_") as td:
        for mid, target, repl in mutations:
            if target not in src:
                raise RuntimeError(f"Mutation {mid} target not found in Lean source: {target!r}")
            # Replace only first occurrence to keep each mutation surgical
            mutated = src.replace(target, repl, 1)
            mfile = Path(td) / f"{mid}.lean"
            mfile.write_text(mutated, encoding="utf-8")
            mproc = subprocess.run([lean_bin, str(mfile)], capture_output=True, text=True, env=env, check=False)
            rejected = mproc.returncode != 0
            mut_results.append({"mutation_id": mid, "rejected": rejected, "returncode": int(mproc.returncode)})
            if not rejected:
                raise RuntimeError(f"Mutation {mid} unexpectedly PASSED Lean kernel!")

    status = {
        "schema_version": "wave25-B8d-m5-lean-status-v1",
        "lean_version": lean_version,
        "lean_file": "lean/B8dKS106Cert.lean",
        "lean_file_sha256": sha256_file(lean_path),
        "imports_count": 0,
        "warnings_count": 0,
        "forbidden_tokens_count": 0,
        "theorems_count": len(theorems),
        "theorems": theorems,
        "axioms_used": sorted(all_axioms),
        "classical_choice_used": "Classical.choice" in all_axioms,
        "mutations_tested": len(mut_results),
        "mutations_rejected": sum(1 for m in mut_results if m["rejected"]),
        "mutation_results": mut_results,
        "m5_verified_pass": True,
    }
    if write_output:
        res_dir = lane_dir / "results"
        res_dir.mkdir(parents=True, exist_ok=True)
        (res_dir / "m5_lean_status.json").write_text(strict_json_dumps(status), encoding="utf-8")
    return status


if __name__ == "__main__":
    st = run_lean_verification()
    print(
        f"M5 Pure-Init Lean PASS ({st['lean_version']}): {st['theorems_count']} theorems, "
        f"axioms={st['axioms_used']}, classical_choice={st['classical_choice_used']}, "
        f"mutations_rejected={st['mutations_rejected']}/{st['mutations_tested']}"
    )
