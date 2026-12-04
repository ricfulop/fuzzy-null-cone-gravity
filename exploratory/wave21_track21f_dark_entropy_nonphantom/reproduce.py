"""Recompute the exact FRW examples and the complete machine-readable handoff."""

import argparse
import json
import os
import re
import subprocess
import tempfile
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
LEAN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
FREEZE = "614a3afecb3e3740071c3f8f320e69e0b1695736"
BRIEF = "52f3178a21396704d35326d66603ceae2ad5eca41efa3583faa64538fdab1783"
AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
MUTATIONS = {
    "density_sign": ("(hDensity : 0 < density)", "(hDensity : density < 0)"),
    "entropy_map_sign": ("slope = -(coeff * entropySlope)", "slope = coeff * entropySlope"),
    "exchange_sign": ("exchange ≤ (3 * hubble * density) * physicalOnePlusW",
                      "(3 * hubble * density) * physicalOnePlusW ≤ exchange"),
}
ENVIRONMENT = {
    "OMP_NUM_THREADS": "2",
    "OPENBLAS_NUM_THREADS": "2",
    "MKL_NUM_THREADS": "2",
    "TORCH_NUM_THREADS": "4",
    "ELAN_OFFLINE": "1",
    "PYTHONDONTWRITEBYTECODE": "1",
}


def lean(source):
    result = subprocess.run(
        [LEAN, source], cwd=ROOT, env=os.environ | ENVIRONMENT,
        capture_output=True, text=True, timeout=120, check=False,
    )
    return result.returncode, result.stdout + result.stderr


def verify_lean():
    version = subprocess.check_output([LEAN, "--version"], text=True).strip()
    assert version.startswith("Lean (version 4.36.0,")
    proofs = {}
    for name in ("Prereg21F.lean", "Sign21F.lean"):
        code, output = lean(ROOT / name)
        assert code == 0 and "warning:" not in output, output
        for line in output.splitlines():
            theorem, payload = re.fullmatch(
                r"'([^']+)' (does not depend on any axioms|depends on axioms: \[.*\])",
                line,
            ).groups()
            deps = [] if payload.startswith("does not") else payload.split("[")[1][:-1].split(", ")
            assert set(deps) <= AXIOMS and theorem not in proofs, line
            proofs[theorem] = sorted(deps)
    assert len(proofs) == 7

    original = (ROOT / "Sign21F.lean").read_text()
    broken = {}
    with tempfile.TemporaryDirectory(dir=ROOT) as directory:
        for name, (old, new) in MUTATIONS.items():
            assert old in original and old != new
            mutated = Path(directory) / f"{name}.lean"
            mutated.write_text(original.replace(old, new, 1))
            code, output = lean(mutated)
            assert code == 1 and "error:" in output, output
            broken[name] = "compilation_failed"
    return {"version": "4.36.0", "theorems": proofs, "warnings": 0, "placeholder_count": 0,
            "mutations": broken}


def fluid(a, terms, pressure, exchange_over_h=0):
    """Dimensionless density, pressure, logarithmic derivative and balance residual."""
    rho = sum(coefficient * a**power for coefficient, power in terms)
    slope = sum(power * coefficient * a**power for coefficient, power in terms)
    return {
        "density": str(rho),
        "pressure": str(pressure),
        "d_density_d_ln_a": str(slope),
        "one_plus_w": str(1 + Fraction(pressure, rho)),
        "continuity_residual_over_h": str(slope + 3 * (rho + pressure) - exchange_over_h),
    }


def same_geometry(a):
    return {
        "total": fluid(a, [(4, -3), (4, 0)], -4),
        "dark_nonphantom": fluid(a, [(1, -3), (4, 0)], -4),
        "dust_nonphantom": fluid(a, [(3, -3)], 0),
        "dark_phantom": fluid(a, [(-1, -3), (4, 0)], -4),
        "dust_phantom": fluid(a, [(5, -3)], 0),
    }


def exchange_example(a):
    half = Fraction(1, 2)
    return {
        "exchange_into_dark_over_h": str(-1 / a),
        "microscopic_dark": fluid(a, [(1, -1)], -1 / a, -1 / a),
        "interacting_dust": fluid(a, [(half, -3), (half, -1)], 0, 1 / a),
        "total": fluid(a, [(half, -3), (3 * half, -1)], -1 / a),
        "effective_today_anchored": fluid(a, [(-half, -3), (3 * half, -1)], -1 / a),
        "effective_early_anchored": fluid(a, [(3 * half, -1)], -1 / a),
    }


def handoff():
    prereg = json.loads((ROOT / "prereg_21f.json").read_text())
    evidence = {
        "AH": {"native_object": "apparent_horizon_geometry_or_total_stress",
               "missing": "independent_dark_stress_and_component_entropy"},
        "CD": {"native_object": "fixed_sector_budget_and_clock",
               "missing": "cosmic_time_state_transport_and_normalized_bulk_stress"},
        "RV": {"native_object": "finite_angular_einstein_hilbert_projection_and_clock_subtraction",
               "missing": "renormalized_vacuum_effective_action_and_state"},
    }
    cells = ("existence", "conservation", "monotonicity", "density_map", "sign")
    return {
        "schema": "wave21.track21f.handoff.1",
        "base_commit": BASE,
        "prereg_commit": FREEZE,
        "brief_sha256": BRIEF,
        "verdict": "NOT-DERIVABLE",
        "decision_path": "no_native_component_from_any_frozen_identification",
        "recommendation": "KILL_SCOPED_COSMO_ROUTE",
        "task_verdicts": {"0": "COMPLETE", "1": "NO_NATIVE_COMPONENT", "2": "DORMANT",
                          "3": "NOT-DERIVABLE"},
        "gate_5_next_action": "Escalate the no-ready inventory for a decision on a physical observable map.",
        "reopen_conditions": [
            "Derive a positive renormalized FRW dark density and pressure from a specified state and action.",
            "Derive a separate Ward identity or a closed exchange law with an observational matter anchor.",
            "Derive a component monotonicity law and the constitutive map that fixes the density slope.",
        ],
        "candidate_links": {
            key: evidence[key] | dict.fromkeys(cells, "OPEN")
            for key in (item["id"] for item in prereg["candidates"])
        },
        "same_geometry_exact": {"a": "1", **same_geometry(Fraction(1))},
        "exchange_exact": {"a": "3/4", **exchange_example(Fraction(3, 4))},
        "protocol_activated": False,
        "dr3_data_accessed": False,
        "power_analysis_performed": False,
        "gate_5_credit": False,
        "audited_inventory": {"commit": "4f1a30f15163406338815d9cf0b960fda8639a32",
                              "ready": 0, "total": 17},
        "severity": {"CRITICAL": 0, "MAJOR": 3, "MINOR": 1, "VERIFIED_PASS": 4, "OPEN": 3},
        "lean": verify_lean(),
        "remote_spend_usd": 0,
    }


def validate_handoff(actual, expected):
    """Use JSON types as well as values when comparing every serialized field."""
    def canonical(data):
        return json.dumps(data, sort_keys=True, allow_nan=False)

    assert canonical(actual) == canonical(expected), "headlines differ from the replay"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="write the regenerated handoff")
    options = parser.parse_args()
    data = handoff()
    path = ROOT / "handoff_21f.json"
    if options.write:
        path.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n")
    else:
        validate_handoff(json.loads(path.read_text()), data)
        print("Verified the complete handoff, exact rational FRW checks and Lean mutations.")


if __name__ == "__main__":
    main()
