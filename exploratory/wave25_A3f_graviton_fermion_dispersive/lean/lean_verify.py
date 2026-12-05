"""Unit U3 for Wave 25 Lane A3f: Pure-Init Lean 4.36.0 compiler, axiom auditor,
and live kernel mutation-rejection harness (>=18 theorems, >=6 mutations, zero Classical.choice).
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
A3F_DIR = LEAN_DIR.parent
RESULTS_DIR = A3F_DIR / "results"
OUT_JSON = RESULTS_DIR / "u3_lean.json"
LEAN_FILE = LEAN_DIR / "A3fGravitonFermion.lean"
LEAN_BIN = pathlib.Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")

if str(A3F_DIR) not in sys.path:
    sys.path.insert(0, str(A3F_DIR))

from verdict import grade_u3_lean  # noqa: E402

ALLOWED_AXIOMS = {"propext", "Quot.sound"}

# 6 live semantic mutations that MUST be rejected by the Lean 4.36.0 kernel
MUTATIONS: list[tuple[str, str, str]] = [
    (
        "mut1_false_nonminimal_3pt_poly",
        "isNonMinimalWeylPoly (threePtExponents h1_2 h2_2 h3_2) = false",
        "isNonMinimalWeylPoly (threePtExponents h1_2 h2_2 h3_2) = true",
    ),
    (
        "mut2_false_elastic_4pt_degree_9",
        "a12 + a13 + a14 + a23 + a24 + a34 + b12 + b13 + b14 + b23 + b24 + b34 ≥ 8 := by",
        "a12 + a13 + a14 + a23 + a24 + a34 + b12 + b13 + b14 + b23 + b24 + b34 ≥ 9 := by",
    ),
    (
        "mut3_wrong_yukawa_moment_ratio",
        "(36 : Int) = 3 * 12 := by",
        "(36 : Int) = 2 * 12 := by",
    ),
    (
        "mut4_wrong_ortho_a1_coeff",
        "(56 * 80640 - 1008 * 4480 : Int) = 0 := by",
        "(56 * 80640 - 1000 * 4480 : Int) = 0 := by",
    ),
    (
        "mut5_wrong_upper_bound_prefactor",
        "(120 * 10 : Int) = 3 * 400 := by",
        "(120 * 10 : Int) = 3 * 300 := by",
    ),
    (
        "mut6_wrong_measured_verdict",
        "reduceVerdict measured = .A3F_CERTIFIED_FINITE_WINDOW ∧",
        "reduceVerdict measured = .A3F_CERTIFIED_DISPERSIVE ∧",
    ),
    (
        "mut7_wrong_ortho_c2_coeff",
        "(-19) * 29 * 80640 * 1013760 := by",
        "(-17) * 29 * 80640 * 1013760 := by",
    ),
]


def run_lean(path: pathlib.Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run([str(LEAN_BIN), str(path)], capture_output=True, text=True, env=env, check=False)


def parse_axioms(stdout: str) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    for line in stdout.splitlines():
        m = re.match(r"^'([^']+)'\s+depends on axioms:\s+\[([^\]]*)\]", line.strip())
        if m:
            thm = m.group(1)
            raw = m.group(2).strip()
            out[thm] = [x.strip() for x in raw.split(",") if x.strip()] if raw else []
        elif "does not depend on any axioms" in line:
            m2 = re.match(r"^'([^']+)'\s+does not depend on any axioms", line.strip())
            if m2:
                out[m2.group(1)] = []
    return out


def run_u3() -> dict[str, object]:
    t0 = time.monotonic()
    src = LEAN_FILE.read_text(encoding="utf-8")

    # Static forbidden-token scan (word-boundary check ignoring comments)
    code_only = re.sub(r"/-.*?-/", "", src, flags=re.S)
    code_only = re.sub(r"--[^\n]*", "", code_only)
    forbidden = [tok for tok in ("sorry", "admit", "native_decide", "axiom ") if re.search(rf"\b{tok.strip()}\b", code_only)]
    zero_forbidden = (len(forbidden) == 0)

    proc = run_lean(LEAN_FILE)
    compiles_clean = (proc.returncode == 0)
    has_warning = ("warning:" in proc.stdout.lower()) or ("warning:" in proc.stderr.lower())
    axioms_map = parse_axioms(proc.stdout)
    used_axioms = sorted({a for vals in axioms_map.values() for a in vals})
    axioms_ok = set(used_axioms).issubset(ALLOWED_AXIOMS)
    zero_classical = ("Classical.choice" not in used_axioms)

    # Run all 6 live kernel mutations inside a temporary directory
    mut_results = {}
    killed = 0
    with tempfile.TemporaryDirectory() as td:
        for name, target, repl in MUTATIONS:
            assert target in src, f"Mutation target not found in Lean source: {name}"
            mut_src = src.replace(target, repl, 1)
            mp_path = pathlib.Path(td) / f"{name}.lean"
            mp_path.write_text(mut_src, encoding="utf-8")
            mproc = run_lean(mp_path)
            rejected = (mproc.returncode != 0)
            if rejected:
                killed += 1
            mut_results[name] = {"rejected_by_kernel": rejected, "returncode": mproc.returncode}

    grade = grade_u3_lean(
        compiles_clean=compiles_clean,
        zero_warnings=(not has_warning),
        zero_sorry_and_forbidden=zero_forbidden,
        theorem_count=len(axioms_map),
        axioms_subset_allowed=axioms_ok,
        zero_classical_choice=zero_classical,
        mutations_killed=killed,
    )
    return {
        "unit": "U3_lean4_formalization",
        "grade": grade,
        "lean_version": "4.36.0",
        "lean_file": "lean/A3fGravitonFermion.lean",
        "compiles_clean": compiles_clean,
        "has_warning": has_warning,
        "zero_sorry_and_forbidden": zero_forbidden,
        "forbidden_hits": forbidden,
        "theorem_count": len(axioms_map),
        "axioms_by_theorem": axioms_map,
        "axioms_used_union": used_axioms,
        "axioms_subset_allowed": axioms_ok,
        "zero_classical_choice": zero_classical,
        "mutations_total": len(MUTATIONS),
        "mutations_killed": killed,
        "mutation_results": mut_results,
        "elapsed_seconds": round(time.monotonic() - t0, 3),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Run Wave 25 A3f Unit U3 (Lean 4.36.0).")
    parser.add_argument("--write", action="store_true", help="Write results/u3_lean.json")
    args = parser.parse_args()
    res = run_u3()
    if args.write:
        RESULTS_DIR.mkdir(parents=True, exist_ok=True)
        OUT_JSON.write_text(json.dumps(res, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({
        "unit": res["unit"],
        "grade": res["grade"],
        "compiles_clean": res["compiles_clean"],
        "has_warning": res["has_warning"],
        "theorem_count": res["theorem_count"],
        "axioms_used_union": res["axioms_used_union"],
        "mutations_killed": res["mutations_killed"],
        "elapsed_seconds": res["elapsed_seconds"],
    }, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
