"""Regenerate or verify every computed scientific output from its inputs."""
import argparse
import json
from pathlib import Path

from figures import figures
import gem_audit
from gem import exact_polynomials
from gravity import run as gravity_run
from lean_check import run as lean_run
from verdict import grade

ROOT = Path(__file__).resolve().parent


def json_bytes(value):
    return (json.dumps(value, indent=2, allow_nan=False) + "\n").encode()


def outputs(gem):
    gravity = gravity_run()
    evidence = {
        "order3_replayed": True,
        "order4_coefficients_validated": True,
        "all_six_dimensions_audited": len(gem["by_dimension"]) == 6,
        "on_shell_stable_background": False,
        "full_reduced_operator_verified": False,
        "positive_newton_coefficient": gravity["mixed_leading_induced_EH_sign"] == 1,
        "sourced_scalar_vector_ghost_absent": False,
        "tt_pole_residues": gravity["full_sourced_tt_residues"],
        "ward_relative_residual": gravity["full_matrix_ward_residual"],
        "minimum_higher_spin_m_over_H": gravity["physical_spin3_and_higher_minimum_m_over_H"],
        "exact_higher_spin_decoupling": False,
        "same_background_dynamically_selected": False,
    }
    return {
        "gem_results.json": json_bytes(gem),
        "gem_polynomials.json": json_bytes(exact_polynomials()),
        "gravity_results.json": json_bytes(gravity),
        "lean_status.json": json_bytes(lean_run()),
        "result.json": json_bytes(grade(evidence) | {"evidence": evidence}),
    } | figures(gem)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = parser.parse_args()
    gem = gem_audit.run(lambda message: print(message, flush=True))
    for name, data in outputs(gem).items():
        path = ROOT / name
        if args.check:
            if path.read_bytes() != data:
                raise SystemExit(f"Byte mismatch in {name}")
            print(f"MATCH {name}", flush=True)
        else:
            path.write_bytes(data)
            print(f"WROTE {name}", flush=True)


if __name__ == "__main__":
    main()
