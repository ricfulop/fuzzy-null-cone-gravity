"""Compile pure-Init Lean 4.36.0 R4 certificate and kill 100% of live semantic mutations."""
from __future__ import annotations

import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "lean/UnifiedR4.lean"

MUTATIONS = {
    "nonnegPortalConservative": (
        "+ m * r0 * r1",
        "+ m * r0 * r1 - 1",
    ),
    "sylvesterTwoByTwoNonneg": (
        "(hdet : 0 ≤ d0 * d1 - a * a)",
        "(hdet : 0 ≤ d0 * d1 - a * a + 1)",
    ),
    "cauchySchwarzUnitSphereTwoField": (
        "b0 * b1 * ((r0 + r1) * (r0 + r1)) ≤ (b0 * r0 * r0 + b1 * r1 * r1) * (b0 + b1)",
        "b0 * b1 * ((r0 + r1) * (r0 + r1)) + 1 ≤ (b0 * r0 * r0 + b1 * r1 * r1) * (b0 + b1)",
    ),
    "diagonalSignsInsufficientWitness": (
        "(143 * 500 - 350 * 350 : Int) < 0",
        "(143 * 500 - 350 * 350 : Int) > 0",
    ),
    "fiveFieldEnvelopeGershgorinSafe": (
        "(500 : Nat) > 0",
        "(500 : Nat) = 0",
    ),
    "thermalBlockingForbidsOnShellDecay": (
        "¬ (mS > 2 * mH)",
        "(mS > 2 * mH)",
    ),
    "r4CoherentAndFragmentedAreThermallyBlocked": (
        "(2 : Nat) * 250000000 > 100000000",
        "(2 : Nat) * 250000000 < 100000000",
    ),
    "r4UnconditionalReheatingAboveMPhi1": (
        "(580000000 : Nat) > 200000000",
        "(580000000 : Nat) < 200000000",
    ),
    "msThreeSigmaHiggsStabilityCeiling": (
        "(331005233 : Nat) < 500000000",
        "(331005233 : Nat) > 500000000",
    ),
    "r4MassHierarchyOrdered": (
        "(800000000 : Nat) < 85042142494",
        "(800000000 : Nat) > 85042142494",
    ),
    "fourWaySinglePhasePlanckConsistency": (
        "eta1 ≤ eta2 + 2 * tol ∧ eta2 ≤ eta1 + 2 * tol",
        "eta1 ≤ eta2 + tol ∧ eta2 ≤ eta1 + tol",
    ),
    "massiveGstarCohAndFragBounds": (
        "(14400 : Nat) > 13000",
        "(14400 : Nat) < 13000",
    ),
    "equalityTotalHubbleFactorSquared": (
        "rho + rho = 2 * rho",
        "rho + rho = 3 * rho",
    ),
    "neffBoundsBelowGateAndPlanck95": (
        "(1700 : Nat) < 2800",
        "(1700 : Nat) > 2800",
    ),
    "forbidsMajoranaZ3Lep": (
        "(2 * 1 : Nat) % 3 ≠ 0",
        "(2 * 1 : Nat) % 3 = 0",
    ),
    "flavorExactPhiTopZero": (
        "directPhiTopCoupling 2 3 ySq = 0",
        "directPhiTopCoupling 2 3 ySq = 1",
    ),
    "crossingAverageCR2F2Scalar": (
        "(1 : Nat) * 50400 = 2 * 25200",
        "(1 : Nat) * 50400 = 2 * 25201",
    ),
    "crossingAverageCR2F2Dirac": (
        "(11 : Nat) * 100800 = 22 * 50400",
        "(11 : Nat) * 100800 = 21 * 50400",
    ),
    "crossingAverageCHpsiScalar": (
        "(1 : Nat) * 3200 = 2 * 1600",
        "(1 : Nat) * 3200 = 2 * 1601",
    ),
    "crossingAverageCHpsiVL": (
        "(13 : Nat) * 38400 = 26 * 19200",
        "(13 : Nat) * 38400 = 25 * 19200",
    ),
    "distinctG3Units": (
        "(2 * 3 : Nat) ≠ 4",
        "(2 * 3 : Nat) = 4",
    ),
    "gravG3UnitMatch": (
        "(2 + 2 : Nat) = 4",
        "(2 + 2 : Nat) = 6",
    ),
    "gravG3HeavySpectrumSum": (
        "= -62",
        "= -60",
    ),
    "c4psiDiracScalarRatio": (
        "(2 : Nat) * 210 = 12 * 35",
        "(2 : Nat) * 210 = 11 * 35",
    ),
    "subSRungBelowMSAndLiveEvals": (
        "(36 + 36 + 8 : Nat) = 80",
        "(36 + 36 + 8 : Nat) = 72",
    ),
    "failClosedOnTamper": (
        "decideGate false fragSafe r1 r2 r3 r4 = GateVerdict.invalid",
        "decideGate false fragSafe r1 r2 r3 r4 = GateVerdict.unconditional",
    ),
    "unconditionalClosureRequiresAllChecks": (
        "integrityOk = true ∧ fragSafe = true ∧ r1 = true ∧ r2 = true ∧ r3 = true ∧ r4 = true",
        "integrityOk = true ∧ fragSafe = false ∧ r1 = true ∧ r2 = true ∧ r3 = true ∧ r4 = true",
    ),
    "supertraceCount": (
        "= -129",
        "= -130",
    ),
    "uvRadiationCount": (
        "= 8 * 186",
        "= 8 * 185",
    ),
    "speciesCount": (
        "speciesWeight = 411",
        "speciesWeight = 410",
    ),
    "pqInvariantsAndAnomaly": (
        "pqCharges.2.1 - pqCharges.2.2 = 1",
        "pqCharges.2.1 - pqCharges.2.2 = 2",
    ),
    "gridAndControlCardinalities": (
        "(3 * 3 * 3 : Nat) = 27",
        "(3 * 3 * 3 : Nat) = 26",
    ),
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
    with tempfile.TemporaryDirectory(prefix="wave51-r4-lean-") as temp:
        mutant = Path(temp) / "Mutation.lean"
        for theorem, (before, after) in MUTATIONS.items():
            if source.count(before) != 1:
                raise ValueError(f"Mutation target is ambiguous: {theorem}")
            mutant.write_text(source.replace(before, after, 1))
            failed = subprocess.run([bin_path, "-j1", str(mutant)], capture_output=True, text=True, env=env)
            if failed.returncode == 0:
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
