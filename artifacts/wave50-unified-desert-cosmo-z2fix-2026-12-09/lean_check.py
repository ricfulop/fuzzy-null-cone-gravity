"""Check exact arithmetic and mutate ten live Lean propositions."""
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "lean/Unified.lean"
MUTATIONS = {
    "supertraceCount": ("= -129", "= -130"),
    "uvRadiationCount": ("= 8 * 186", "= 8 * 185"),
    "speciesCount": ("speciesWeight = 411", "speciesWeight = 410"),
    "pqInvariantMass": ("+ pqCharges.2.2 = 0", "+ pqCharges.2.2 = 1"),
    "pqInvariantDecay": ("pqInvariantDecay : pqCharges.2.2 = 0", "pqInvariantDecay : pqCharges.2.2 = 1"),
    "pqColorAnomaly": ("pqCharges.2.1 - pqCharges.2.2 = 1", "pqCharges.2.1 - pqCharges.2.2 = 2"),
    "forbidsMajorana": ("% 3 ≠ 0", "% 3 = 0"),
    "twoSigmaGrid": ("boxCardinality 2 = 125", "boxCardinality 2 = 124"),
    "threeSigmaGrid": ("boxCardinality 3 = 343", "boxCardinality 3 = 342"),
    "distinctG3Units": ("fourPhotonPower ≠ amdG3GeVPower", "fourPhotonPower = amdG3GeVPower"),
}


def check():
    bin_path = shutil.which("lean") or str(Path.home() / ".elan/bin/lean")
    env = os.environ.copy()
    env.pop("LEAN_PATH", None)
    version = subprocess.check_output([bin_path, "--version"], text=True, env=env)
    if "version 4.36.0" not in version:
        raise ValueError(version)
    source = SOURCE.read_text()
    forbidden_commands = re.findall(r"(?m)^\s*(?:import |axiom |opaque )|\bsorry\b", source)
    if forbidden_commands:
        raise ValueError(forbidden_commands)
    result = subprocess.run([bin_path, "-j1", str(SOURCE)], text=True,
                            capture_output=True, check=True, env=env)
    output = result.stdout + result.stderr
    if "warning:" in output or "error:" in output:
        raise ValueError(output)
    axiom_lines = [line for line in output.splitlines() if "axioms" in line]
    if len(axiom_lines) != len(MUTATIONS):
        raise ValueError(output)
    used = set()
    for line in axiom_lines:
        match = re.search(r"depends on axioms: \[(.*)\]", line)
        if match:
            used.update(match[1].split(", "))
        elif "does not depend on any axioms" not in line:
            raise ValueError(line)
    if used - {"propext", "Quot.sound", "Classical.choice"}:
        raise ValueError(used)
    killed = []
    with tempfile.TemporaryDirectory(prefix="wave50-lean-") as temp:
        mutant = Path(temp) / "Mutation.lean"
        for theorem, (before, after) in MUTATIONS.items():
            if source.count(before) != 1:
                raise ValueError(f"mutation target is ambiguous: {theorem}")
            mutant.write_text(source.replace(before, after, 1))
            failed = subprocess.run([bin_path, "-j1", str(mutant)], capture_output=True,
                                    text=True, env=env)
            if failed.returncode != 1 or "decide" not in failed.stdout + failed.stderr:
                raise ValueError(f"live semantic mutation escaped: {theorem}")
            killed.append(theorem)
    return {"version": "4.36.0", "theorems": len(axiom_lines), "warnings": output.count("warning:"),
            "imports": len(re.findall(r"^import ", source, re.M)), "axioms": sorted(used),
            "sorry": len(re.findall(r"\bsorry\b", source)), "semantic_mutations_killed": killed}


if __name__ == "__main__":
    result = check()
    (HERE / "results/lean.json").write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result))
