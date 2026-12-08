"""Compile the original and require proof failures for live counterfactuals."""
import argparse
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
SLUG = "wave32-N6-4d-ir-finite-graviton-sm-bootstrap-2026-12-06"
OUTPUT = HERE.parents[1] / "artifacts" / SLUG / "lean_verification.json"
TOOLCHAIN = "leanprover--lean4---v4.36.0"
DEFAULT_LEAN = Path.home() / ".elan" / "toolchains" / TOOLCHAIN / "bin" / "lean"

MUTANTS = (
    ("allow_missing_common", "  else .hold\n", "  else .primal\n"),
    ("grant_conflicting_certificates", "if primal == dual then .hold", "if primal == dual then .dual"),
    ("swap_grants", "if primal then .primal else .dual", "if primal then .dual else .primal"),
    ("erase_distinct_phase_distance", "(1 : Int) - (-1) = 2", "(1 : Int) - (-1) = 1"),
    ("tighten_sharp_slack_bound", "x*x + d*(n+n-d) := by", "x*x + d*(n+n-d-d) := by"),
    ("give_unit_weight_uniform_inverse", "k * 1 < n * 1", "k * n < n * 1"),
    ("accept_invalid_coupled_minor", "(2 : Int) * 2 > 1 * 1", "(2 : Int) * 2 ≤ 1 * 1"),
)


def run(lean, source):
    return subprocess.run((str(lean), "-DwarningAsError=true", str(source)),
                          cwd=HERE, capture_output=True, text=True, check=False)


def verify(lean):
    version = subprocess.check_output((str(lean), "--version"), text=True).strip()
    if "version 4.36.0," not in version:
        raise ValueError(f"Lean version differs: {version}")
    path = HERE / "Bounded.lean"
    good = run(lean, path)
    if good.returncode != 0 or good.stdout or good.stderr:
        raise ValueError(good.stdout + good.stderr)
    source = path.read_text()
    record = []
    with TemporaryDirectory(prefix="LeanMutation", dir=HERE) as temp:
        mutant = Path(temp) / "Mutant.lean"
        for name, target, replacement in MUTANTS:
            if source.count(target) != 1:
                raise ValueError(f"Mutation target {name} is ambiguous")
            mutant.write_text(source.replace(target, replacement))
            failure = run(lean, mutant)
            diagnostic = failure.stdout + failure.stderr
            if failure.returncode == 0 or "error:" not in diagnostic:
                raise ValueError(f"Mutation survived or failed without a proof error: {name}")
            if "unexpected token" in diagnostic or "unknown identifier" in diagnostic:
                raise ValueError(f"Malformed mutation: {name}\n{diagnostic}")
            headline = diagnostic.split("error:", 1)[1].strip().splitlines()[0]
            record.append({"case": name, "exit_code": failure.returncode, "proof_error": headline})
    return {"lean_version": version, "imports": ["Init"], "original_exit_code": good.returncode,
            "live_mutants_rejected": len(record), "mutations": record,
            "scope": "Boolean verdict reduction and selected denominator-cleared scalar inequalities."}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", type=Path, default=DEFAULT_LEAN)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    output = (json.dumps(verify(args.lean), indent=2, allow_nan=False, sort_keys=True) + "\n").encode()
    if args.write:
        OUTPUT.write_bytes(output)
    elif OUTPUT.read_bytes() != output:
        raise ValueError("Lean verification record differs")
    print(f"Lean 4.36.0 verified; {len(MUTANTS)} live proof mutations rejected")


if __name__ == "__main__":
    main()
