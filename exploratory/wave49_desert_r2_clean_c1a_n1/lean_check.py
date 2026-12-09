"""Check the pure-Init certificate and live semantic mutants."""
import argparse
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
LEAN = HERE / "lean" / "Desert.lean"
VERSION = "4.36.0"
MUTANTS = {
    "Z6 weakening": ("(h6 : 6 ∣ b - l) (h3 : 3 ∣ l) : 3 ∣ b", "(h6 : 4 ∣ b - l) (h3 : 3 ∣ l) : 3 ∣ b"),
    "Z3 weakening": ("(hBL : b = l) (h3 : 3 ∣ l) : 3 ∣ b", "(hBL : b = l) (h3 : 2 ∣ l) : 3 ∣ b"),
    "UV lower bound": ("32 ≤ 3 * q + 3 * nl + 2 * ns", "34 ≤ 3 * q + 3 * nl + 2 * ns"),
    "SM witness field": ("[0, 4, 5, 0, 1, 0, 0, -1]", "[0, 5, 4, 0, 1, 0, 0, -1]"),
    "post-VEV witness": ("twoDim wsm - 2 * absSum (wsm.drop 7) = 30", "twoDim wsm - 2 * absSum (wsm.drop 7) = 28"),
    "scalar g": ("1440 2 45", "1440 11 45"),
    "scalar f": ("1440 1 30", "1440 1 15"),
    "scalar beta": ("= -1 * 180 * 16", "= 1 * 180 * 16"),
    "Dirac g": ("360 11 45", "360 44 45"),
    "Dirac f": ("360 (-1) 15", "360 1 15"),
    "Dirac beta": ("= 1 * 180 * 16", "= -1 * 180 * 16"),
    "vectorlike hypercharge": ("(1 + 2) * 5", "(1 + 2) * 6"),
    "vectorlike weak": ("theorem vectorlike_b2 : (2 : Int) * 4 * 3", "theorem vectorlike_b2 : (2 : Int) * 3 * 3"),
    "vectorlike color": ("4 * (2 + 1) = 4 * 3 * 2", "4 * (2 + 2) = 4 * 3 * 2"),
    "two-loop off diagonal": ("shiftB2 0 1 = 6480", "shiftB2 0 1 = 6479"),
    "two-loop diagonal": ("shiftB2 2 2 = 820800", "shiftB2 2 2 = 820801"),
}


def check():
    exact = Path.home() / ".elan" / "toolchains" / f"leanprover--lean4---v{VERSION}" / "bin" / "lean"
    binary = os.environ.get("W49_LEAN") or (str(exact) if exact.is_file() else shutil.which("lean"))
    if not binary:
        raise RuntimeError("Lean executable missing")
    version = subprocess.check_output([binary, "--version"], text=True)
    if f"version {VERSION}," not in version:
        raise RuntimeError("Lean version mismatch")

    def invoke(path):
        return subprocess.run([binary, "-j1", str(path)], text=True, capture_output=True, timeout=60)

    source = LEAN.read_text()
    forbidden = re.findall(r"(?m)^\s*(?:import|axiom)\b|\b(?:sorry|admit)\b", source)
    if forbidden:
        raise RuntimeError(f"Unexpected proof tokens: {forbidden}")
    base = invoke(LEAN)
    if base.returncode or base.stdout or base.stderr:
        raise RuntimeError(base.stdout + base.stderr)
    mutants = {}
    with tempfile.TemporaryDirectory() as temporary:
        path = Path(temporary) / "Mutant.lean"
        for name, (old, new) in MUTANTS.items():
            if old not in source:
                raise ValueError(f"Mutation target missing: {name}")
            path.write_text(source.replace(old, new, 1))
            result = invoke(path)
            mutants[name] = result.returncode != 0 and "error:" in result.stdout + result.stderr
    if not all(mutants.values()):
        raise RuntimeError(f"Surviving mutations: {[k for k, v in mutants.items() if not v]}")
    return {"version": VERSION, "theorems": len(re.findall(r"(?m)^theorem ", source)),
            "imports": len(re.findall(r"(?m)^import ", source)),
            "proof_holes": len(forbidden), "warnings": (base.stdout + base.stderr).count("warning:"),
            "killed": sum(mutants.values()), "mutants": mutants}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    output = json.dumps(check(), indent=2, sort_keys=True) + "\n"
    if args.write:
        (HERE / "results").mkdir(exist_ok=True)
        (HERE / "results" / "lean_status.json").write_text(output)
    print(output, end="")
