"""Probe P5: Pure-Init Lean 4.36.0 verification harness and live mutation runner
for Wave 25 X-A1b34 (AuditXA1b.lean).

Verifies:
  1. Lean 4.36.0 compiles AuditXA1b.lean cleanly with 0 errors and 0 warnings.
  2. Static comment-stripped source contains 0 sorry, 0 admit, 0 axiom, 0 native_decide.
  3. Every theorem's #print axioms output uses only standard kernel axioms subset
     {propext, Classical.choice, Quot.sound} (and checks zero custom axioms).
  4. >= 20 theorems verified (gate floor: 15).
  5. 6 live failing mutations are each rejected by the Lean 4.36.0 kernel (gate floor: 4).
"""
from __future__ import annotations

import argparse
import json
import os
import pathlib
import re
import subprocess
import sys
import tempfile
import time

LEAN_DIR = pathlib.Path(__file__).resolve().parent
AUDIT_DIR = LEAN_DIR.parent
sys.path.insert(0, str(AUDIT_DIR))

from verdict import grade_p5_lean  # noqa: E402

LEAN_FILE = LEAN_DIR / "AuditXA1b.lean"
RESULTS_DIR = AUDIT_DIR / "results"
OUT_JSON = RESULTS_DIR / "p5_lean.json"

DEFAULT_LEAN_BIN = pathlib.Path(
    "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
)
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def strip_lean_comments(src: str) -> str:
    """Remove Lean block comments /- ... -/ (including nested) and line comments -- ..."""
    out: list[str] = []
    i = 0
    n = len(src)
    depth = 0
    while i < n:
        if depth == 0 and i + 1 < n and src[i] == "/" and src[i + 1] == "-":
            depth += 1
            i += 2
        elif depth > 0 and i + 1 < n and src[i] == "/" and src[i + 1] == "-":
            depth += 1
            i += 2
        elif depth > 0 and i + 1 < n and src[i] == "-" and src[i + 1] == "/":
            depth -= 1
            i += 2
        elif depth == 0 and i + 1 < n and src[i] == "-" and src[i + 1] == "-":
            while i < n and src[i] != "\n":
                i += 1
        elif depth == 0:
            out.append(src[i])
            i += 1
        else:
            i += 1
    return "".join(out)


def run_lean(path: pathlib.Path, lean_bin: pathlib.Path = DEFAULT_LEAN_BIN) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [str(lean_bin), str(path)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )


def parse_axioms(stdout: str) -> dict[str, list[str]]:
    axioms_map: dict[str, list[str]] = {}
    for line in stdout.splitlines():
        m_none = re.match(r"^'([^']+)' does not depend on any axioms$", line.strip())
        if m_none:
            axioms_map[m_none.group(1)] = []
            continue
        m_dep = re.match(r"^'([^']+)' depends on axioms: \[([^\]]*)\]$", line.strip())
        if m_dep:
            axs = [a.strip() for a in m_dep.group(2).split(",") if a.strip()]
            axioms_map[m_dep.group(1)] = axs
    return axioms_map


def run_live_mutations(src: str, lean_bin: pathlib.Path = DEFAULT_LEAN_BIN) -> list[dict[str, object]]:
    """Apply 6 targeted mathematical mutations and assert the Lean 4.36.0 kernel rejects every single one."""
    mutation_specs = [
        (
            "mut1_dirac_Q_sign_flip",
            "(-8 : Int) * 360 = (-1) * 2880",
            "(-8 : Int) * 360 = (1) * 2880",
        ),
        (
            "mut2_conformal_xi_wrong_value",
            "5 * q - 30 * p = 0 ↔ q = 6 * p",
            "5 * q - 30 * p = 0 ↔ q = 5 * p",
        ),
        (
            "mut3_factor2_false_reconciliation",
            "(hg2 : p * p = 16 * q * q) (hbeta : p = 2 * q) : False",
            "(hg2 : p * p = 16 * q * q) (hbeta : p = 4 * q) : False",
        ),
        (
            "mut4_hmrv_g2_prime_wrong_sign",
            "((16 * (-13) + 32 * 1 : Int) * 45 = (-22) * 360)",
            "((16 * 13 + 32 * (-1) : Int) * 45 = (-22) * 360)",
        ),
        (
            "mut5_w_to_r_wrong_ratio",
            "(12 * 5 = 6 * 10)",
            "(12 * 5 = 5 * 10)",
        ),
        (
            "mut6_verdict_wrong_outcome",
            "= OverallVerdict.AUDIT_VERIFIED_WITH_CORRECTIONS := by",
            "= OverallVerdict.AUDIT_VERIFIED_PASS := by",
        ),
    ]
    results: list[dict[str, object]] = []
    with tempfile.TemporaryDirectory(prefix="xa1b_lean_mut_") as td:
        for name, target, repl in mutation_specs:
            assert target in src, f"Mutation target not found: {name}"
            mut_src = src.replace(target, repl, 1)
            mut_path = pathlib.Path(td) / f"{name}.lean"
            mut_path.write_text(mut_src, encoding="utf-8")
            proc = run_lean(mut_path, lean_bin=lean_bin)
            rejected = (proc.returncode != 0)
            results.append({
                "name": name,
                "rejected_by_kernel": rejected,
                "returncode": proc.returncode,
            })
    return results


def run_p5(lean_bin: pathlib.Path = DEFAULT_LEAN_BIN) -> dict[str, object]:
    t0 = time.monotonic()
    src = LEAN_FILE.read_text(encoding="utf-8")
    stripped = strip_lean_comments(src)

    # Static bans
    forbidden_hits: dict[str, int] = {}
    for tok in ("sorry", "admit", "native_decide"):
        forbidden_hits[tok] = len(re.findall(rf"\b{tok}\b", stripped))
    forbidden_hits["custom_axiom_decl"] = len(re.findall(r"(?m)^\s*axiom\b", stripped))
    zero_sorry = all(v == 0 for v in forbidden_hits.values())

    theorem_names = re.findall(r"(?m)^\s*theorem\s+([A-Za-z0-9_']+)", stripped)
    theorem_count = len(theorem_names)

    # Compile cleanly
    proc = run_lean(LEAN_FILE, lean_bin=lean_bin)
    has_warning = ("warning:" in proc.stdout.lower() or "warning:" in proc.stderr.lower())
    compiles_clean = (proc.returncode == 0 and not has_warning)

    # Axioms audit
    axioms_map = parse_axioms(proc.stdout)
    all_theorems_printed = (len(axioms_map) == theorem_count)
    all_used_axioms = sorted({ax for axs in axioms_map.values() for ax in axs})
    axioms_allowed = (all_theorems_printed and set(all_used_axioms).issubset(ALLOWED_AXIOMS))

    # Live mutations
    mutations = run_live_mutations(src, lean_bin=lean_bin)
    mutations_killed = sum(1 for m in mutations if m["rejected_by_kernel"])

    # Lean version string
    ver_proc = subprocess.run([str(lean_bin), "--version"], capture_output=True, text=True, check=False)
    lean_version = ver_proc.stdout.strip().splitlines()[0] if ver_proc.stdout.strip() else "unknown"

    grade = grade_p5_lean(
        compiles_clean=compiles_clean,
        zero_sorry=zero_sorry,
        axioms_allowed=axioms_allowed,
        theorem_count=theorem_count,
        mutations_killed=mutations_killed,
        min_theorems=15,
        min_mutations=4,
    )

    return {
        "probe": "P5_lean_formalization",
        "grade": grade,
        "lean_version": lean_version,
        "lean_file": "lean/AuditXA1b.lean",
        "compiles_clean": compiles_clean,
        "returncode": proc.returncode,
        "has_warning": has_warning,
        "zero_sorry_and_forbidden": zero_sorry,
        "forbidden_hits": forbidden_hits,
        "theorem_count": theorem_count,
        "theorem_names": theorem_names,
        "all_theorems_axiom_audited": all_theorems_printed,
        "axioms_used_union": all_used_axioms,
        "axioms_allowed": axioms_allowed,
        "axioms_per_theorem": axioms_map,
        "mutations_total": len(mutations),
        "mutations_killed": mutations_killed,
        "mutations": mutations,
        "elapsed_seconds": round(time.monotonic() - t0, 3),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Run Probe P5 (Lean 4.36.0 verification & live mutations).")
    parser.add_argument("--write", action="store_true", help="Write results/p5_lean.json")
    args = parser.parse_args()

    res = run_p5()
    if args.write:
        RESULTS_DIR.mkdir(parents=True, exist_ok=True)
        OUT_JSON.write_text(json.dumps(res, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({
        "probe": res["probe"],
        "grade": res["grade"],
        "lean_version": res["lean_version"],
        "compiles_clean": res["compiles_clean"],
        "zero_sorry_and_forbidden": res["zero_sorry_and_forbidden"],
        "theorem_count": res["theorem_count"],
        "axioms_used_union": res["axioms_used_union"],
        "axioms_allowed": res["axioms_allowed"],
        "mutations_killed": f"{res['mutations_killed']}/{res['mutations_total']}",
        "elapsed_seconds": res["elapsed_seconds"],
    }, indent=2, allow_nan=False))
    return 0 if res["grade"] == "VERIFIED_PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
