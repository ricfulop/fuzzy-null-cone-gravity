"""Check the Lean certificate: Lean 4.36.0, pure Init, lean -j1, no warnings, axioms, mutants rejected.

  * the source has no import, sorry, admit, native_decide, ofReduceBool, axiom, unsafe,
    implemented_by or extern;
  * `lean -j1` on the file exits 0 with empty output (no warning, no error);
  * `#print axioms` for every theorem lists at most propext and Quot.sound;
  * each semantic mutant (a guard, a limit, the X26-1R string, the whitespace set, an exponent)
    is a one-occurrence text change, and Lean must reject every mutated file.

    python lean_verify.py          write results/lean.json
    python lean_verify.py --check  exit 1 if the record differs from the committed copy
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True
LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import w43_common as W  # noqa: E402

SOURCE = LANE / "lean" / "W43_UV_Gate_Guards.lean"
OUT = W.RESULTS / "lean.json"
ALLOWED_AXIOMS = {"propext", "Quot.sound"}
FORBIDDEN = r"\b(import|sorry|admit|native_decide|ofReduceBool|axiom|unsafe|implemented_by|extern)\b"

# name -> (old text, new text, what the mutant breaks)
MUTANTS: dict[str, tuple[str, str, str]] = {
    "term_guard_pinned_comparator": (
        "def termOk (t : Q) : Bool := decide (qlt (qabs t) termLimit)",
        "def termOk (t : Q) : Bool := decide (qle (qabs t) termLimit)",
        "the product-term guard admits |t| = 10^300 again (X26-1R discrepancies 1 and 2)"),
    "length_guard_trimmed": (
        "def lenOk (s : List Nat) : Bool := decide (s.length ≤ maxLen)",
        "def lenOk (s : List Nat) : Bool := decide ((trimmed s).length ≤ maxLen)",
        "the length guard measures the trimmed string again (X26-1R discrepancy 3)"),
    "length_limit_65": (
        "def maxLen : Nat := 64", "def maxLen : Nat := 65", "the length limit moves by one"),
    "input_guard_strict": (
        "def inputOk (x : Q) : Bool := decide (qle (qabs x) inputLimit)",
        "def inputOk (x : Q) : Bool := decide (qlt (qabs x) inputLimit)",
        "the input guard rejects exactly 10^150 (huge_scale_ratio)"),
    "term_limit_10_299": (
        "def termLimit : Q := qi (p10 300)", "def termLimit : Q := qi (p10 299)", "the term limit moves"),
    "x26_product_g2_1e99": (
        "termOk (hatG2 (qi (p10 100)) (qi (p10 40)) (qi (p10 60))) = false",
        "termOk (hatG2 (qi (p10 99)) (qi (p10 40)) (qi (p10 60))) = false",
        "the X26-1R product is no longer at the limit"),
    "x26_string_64_spaces": (
        "def x26String : List Nat := List.replicate 65 32",
        "def x26String : List Nat := List.replicate 60 32",
        "the X26-1R string fits in 64 raw characters"),
    "whitespace_without_space": (
        "def wsCodes : List Nat :=\n  [9, 10, 11, 12, 13, 28, 29, 30, 31, 32, ",
        "def wsCodes : List Nat :=\n  [9, 10, 11, 12, 13, 28, 29, 30, 31, ",
        "U+0020 leaves the whitespace set"),
    "digits_602": (
        "theorem short_int_digits : (2 : Nat) ^ 2000 ≤ 10 ^ 603",
        "theorem short_int_digits : (2 : Nat) ^ 2000 ≤ 10 ^ 602",
        "2000-bit integers would fit in 602 digits"),
    "exponent_limit_1001": (
        "def expOk (e : Int) : Bool := decide (e.natAbs ≤ 1000)",
        "def expOk (e : Int) : Bool := decide (e.natAbs ≤ 1001)",
        "the exponent limit moves by one"),
    "float_bound_10_310": (
        "(404460033779 : Nat) * 10 ^ 300", "(404460033779 : Nat) * 10 ^ 310",
        "terms of 10^310 would overflow a double"),
}


def lean_exe() -> str:
    exe = os.environ.get("LEAN_BIN") or shutil.which("lean")
    if not exe:
        exe = str(Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean")
    return exe


def run(args: list[str], stdin: str | None = None) -> subprocess.CompletedProcess[str]:
    env = W.child_env()
    return subprocess.run([lean_exe(), "-j1", *args], input=stdin, text=True, capture_output=True, env=env,
                          cwd=SOURCE.parent, timeout=1800)


def verify() -> dict[str, Any]:
    version = subprocess.check_output([lean_exe(), "--version"], text=True, env=W.child_env()).strip()
    source = SOURCE.read_text(encoding="utf-8")
    body = re.sub(r"--[^\n]*", "", re.sub(r"/-.*?-/", "", source, flags=re.S))
    forbidden = sorted(set(re.findall(FORBIDDEN, body)))
    names = re.findall(r"^theorem (\w+)", source, re.M)
    compiled = run([SOURCE.name])
    printed = run(["--stdin"], source + "\n" + "\n".join(f"#print axioms W43.{n}" for n in names) + "\n")
    axioms: dict[str, list[str]] = {}
    for n in names:
        m = re.search(rf"'W43\.{n}' (does not depend on any axioms|depends on axioms: \[([^\]]*)\])", printed.stdout)
        axioms[n] = [] if m is None or m.group(2) is None else [a.strip() for a in m.group(2).split(",")]
        if m is None:
            axioms[n] = ["<missing>"]
    used = sorted({a for v in axioms.values() for a in v})
    mutants = {}
    for name, (old, new, why) in MUTANTS.items():
        count = source.count(old)
        result = run(["--stdin"], source.replace(old, new)) if count == 1 else None
        rejected = result is not None and result.returncode != 0 and "error" in (result.stdout + result.stderr)
        mutants[name] = {"breaks": why, "anchor_occurrences": count, "rejected": rejected}
    checks = {
        "version_4_36_0": "version 4.36.0," in version,
        "pure_init_no_forbidden_tokens": not forbidden,
        "compiles_exit_0": compiled.returncode == 0,
        "no_warnings_or_messages": compiled.stdout == "" and compiled.stderr == "",
        "axioms_print_exit_0": printed.returncode == 0,
        "axioms_allowed": set(used) <= ALLOWED_AXIOMS,
        "every_theorem_has_axiom_report": all("<missing>" not in v for v in axioms.values()),
        "all_mutants_rejected": all(m["rejected"] for m in mutants.values()),
    }
    return {
        "lean_version": (re.search(r"version (\d+\.\d+\.\d+)", version) or re.search(r"(.*)", version)).group(1),
        "source": f"{W.LANE_REL}/lean/{SOURCE.name}",
        "source_sha256": W.sha256_bytes(source.encode("utf-8")),
        "command": "lean -j1 W43_UV_Gate_Guards.lean (LEAN_NUM_THREADS=1, ELAN_OFFLINE=1)",
        "theorems": len(names),
        "theorem_names": names,
        "warnings": compiled.stdout.count("warning") + compiled.stderr.count("warning"),
        "sorry_or_admit": len(re.findall(r"\b(sorry|admit)\b", body)),
        "forbidden_tokens": forbidden,
        "axioms_by_theorem": axioms,
        "axioms_used": used,
        "mutants": mutants,
        "mutants_rejected": sum(m["rejected"] for m in mutants.values()),
        "mutants_total": len(mutants),
        "checks": checks,
        "D.lean_clean": all(v for k, v in checks.items() if k != "all_mutants_rejected"),
        "D.lean_mutations_killed": checks["all_mutants_rejected"],
    }


def main(argv: list[str]) -> int:
    doc = verify()
    if "--check" in argv:
        same = OUT.read_text(encoding="utf-8") == W.dump_strict_json(doc)
        print("lean_verify --check:", "identical" if same else "DIFFERS")
        return 0 if same and doc["D.lean_clean"] and doc["D.lean_mutations_killed"] else 1
    W.write_json(OUT, doc)
    print(f"Lean {doc['lean_version']}: {doc['theorems']} theorems, warnings {doc['warnings']}, axioms {doc['axioms_used']}, "
          f"mutants rejected {doc['mutants_rejected']}/{doc['mutants_total']}")
    for k, v in doc["checks"].items():
        print(f"  {k}: {v}")
    for k, v in doc["mutants"].items():
        if not v["rejected"]:
            print("  SURVIVED", k, v)
    return 0 if doc["D.lean_clean"] and doc["D.lean_mutations_killed"] else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
