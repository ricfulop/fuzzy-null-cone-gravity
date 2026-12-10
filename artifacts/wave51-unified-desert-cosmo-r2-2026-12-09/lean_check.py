"""Compile pure-Init Lean 4.36.0 certificate and kill 100% of live semantic mutations."""
from __future__ import annotations

import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "lean/UnifiedR2.lean"

MUTATIONS = {
    "supertraceCount": ("= -129", "= -130"),
    "uvRadiationCount": ("= 8 * 186", "= 8 * 185"),
    "speciesCount": ("speciesWeight = 411", "speciesWeight = 410"),
    "reheatGstarCount": ("reheatQuarters = 4 * 176 + 3", "reheatQuarters = 4 * 176 + 2"),
    "pqInvariantMass": ("+ pqCharges.2.2 = 0", "+ pqCharges.2.2 = 1"),
    "pqInvariantDecay": ("pqInvariantDecay : pqCharges.2.2 = 0", "pqInvariantDecay : pqCharges.2.2 = 1"),
    "pqColorAnomaly": ("pqCharges.2.1 - pqCharges.2.2 = 1", "pqCharges.2.1 - pqCharges.2.2 = 2"),
    "pqEmRatioTwoThirds": ("3 * (2 * 1) = 2 * 3", "3 * (2 * 1) = 2 * 4"),
    "forbidsMajorana": ("% 3 ≠ 0", "% 3 = 0"),
    "twoSigmaGrid": ("boxCardinality 2 = 125", "boxCardinality 2 = 124"),
    "threeSigmaGrid": ("boxCardinality 3 = 343", "boxCardinality 3 = 342"),
    "distinctG3Units": ("fourPhotonPower ≠ amdG3GeVPower", "fourPhotonPower = amdG3GeVPower"),
    "gravG3UnitMatch": ("gravR3PlanckPower = amdG3GeVPower", "gravR3PlanckPower = 6"),
    "gravG3SusyCancellation": ("(2 : Int) + (-2) = 0", "(2 : Int) + (-2) = 1"),
    "gravG3HeavySpectrumSum": ("heavySignedDofSum = -62", "heavySignedDofSum = -60"),
    "cR2F2ScalarSum": ("(1 + 2) * 50400 = 151200", "(1 + 2) * 50400 = 151201"),
    "cR2F2DiracSum": ("(14 + 19) * 100800 = 11 * 302400", "(14 + 19) * 100800 = 10 * 302400"),
    "cHpsiScalarSum": ("(1 + 2) * 3200 = 9600", "(1 + 2) * 3200 = 9601"),
    "cHpsiDiracVLSum": ("6 + 7 = 13", "6 + 7 = 14"),
    "c4psiDiracScalarRatio": ("2 * 210 = 12 * 35", "2 * 210 = 11 * 35"),
}


def check() -> dict:
    bin_path = shutil.which("lean") or str(Path.home() / ".elan/bin/lean")
    env = os.environ.copy()
    env.pop("LEAN_PATH", None)
    version = subprocess.check_output([bin_path, "--version"], text=True, env=env)
    if "version 4.36.0" not in version:
        raise ValueError(f"Expected Lean 4.36.0, got: {version}")
    source = SOURCE.read_text()
    forbidden_commands = re.findall(r"(?m)^\s*(?:import |axiom |opaque )|\bsorry\b", source)
    if forbidden_commands:
        raise ValueError(f"Forbidden Lean commands present: {forbidden_commands}")
    result = subprocess.run(
        [bin_path, "-j1", str(SOURCE)],
        text=True,
        capture_output=True,
        check=True,
        env=env,
    )
    output = result.stdout + result.stderr
    if "warning:" in output or "error:" in output:
        raise ValueError(output)
    axiom_lines = [line for line in output.splitlines() if "axioms" in line]
    if len(axiom_lines) != len(MUTATIONS):
        raise ValueError(f"Expected {len(MUTATIONS)} axiom lines, got {len(axiom_lines)}:\n{output}")
    used: set[str] = set()
    for line in axiom_lines:
        match = re.search(r"depends on axioms: \[(.*)\]", line)
        if match:
            used.update(match[1].split(", "))
        elif "does not depend on any axioms" not in line:
            raise ValueError(line)
    if used - {"propext", "Quot.sound", "Classical.choice"}:
        raise ValueError(f"Non-standard axioms used: {used}")

    killed = []
    with tempfile.TemporaryDirectory(prefix="wave51-lean-") as temp:
        mutant = Path(temp) / "Mutation.lean"
        for theorem, (before, after) in MUTATIONS.items():
            if source.count(before) != 1:
                raise ValueError(f"Mutation target is ambiguous: {theorem}")
            mutant.write_text(source.replace(before, after, 1))
            failed = subprocess.run([bin_path, "-j1", str(mutant)], capture_output=True, text=True, env=env)
            if failed.returncode != 1 or "decide" not in (failed.stdout + failed.stderr):
                raise ValueError(f"Live semantic mutation escaped: {theorem}")
            killed.append(theorem)

    return {
        "version": "4.36.0",
        "theorems": len(axiom_lines),
        "warnings": output.count("warning:"),
        "imports": len(re.findall(r"^import ", source, re.M)),
        "axioms": sorted(used),
        "sorry": len(re.findall(r"\bsorry\b", source)),
        "mutations_total": len(MUTATIONS),
        "mutations_killed": len(killed),
        "kill_rate": 1.0 if len(killed) == len(MUTATIONS) else len(killed) / len(MUTATIONS),
        "semantic_mutations_killed": killed,
    }


if __name__ == "__main__":
    res = check()
    out_dir = HERE / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "lean_audit.json").write_text(json.dumps(res, indent=2, sort_keys=True) + "\n")
    print(json.dumps(res, indent=2, sort_keys=True))
