"""Regenerate the finite diagnostics or check their byte-for-byte replay."""
import argparse
from fractions import Fraction
import hashlib
from itertools import product
import json
import os
from pathlib import Path
import tempfile

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

from control import band_rows, pole_smearing, prop_benchmark, solve_control
from figures import make_figures
from lean_check import check_lean
from verdict import COMMON, grade

ROOT = Path(__file__).resolve().parent
PINS = {
    "design_gate.json": "11318993ebe33fad0ff17ff567dec7b4823a3c1c7ec664288fcd2d891d8bd453",
    "verdict.py": "57cf6ee928cbef873b9c28f3048b66d4b2d6fe0b7a64c186eb18883774ee5eaa",
}


def generate(root, work):
    for name, sha in PINS.items():
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != sha:
            raise ValueError(f"Frozen byte mismatch: {name}")
    design = json.loads((ROOT / "design_gate.json").read_text())
    setup = design["local_control"]
    # These facts are limited to this delivery. No diagnostic certifies a physical gate.
    flags = dict.fromkeys(COMMON, False)
    data = {
        "verdict": grade(flags),
        "physical_gates": flags,
        "physical_production_sdps": 0,
        "physical_wilson_brackets": dict.fromkeys(design["normalization"]["couplings"]),
        "physical_c4": {"weight_lower": None, "M4_over_MP": None},
        "physical_ir_scope": "Uncertified for the common coupled nonperturbative operator",
        "control_sdp": [
            solve_control([j for j in setup["spins"] if j <= bound], energies)
            for bound, energies in product(setup["j_max"], setup["sqrt_s_over_M"])
        ],
        "spectral_control": band_rows(),
        "born_test": [pole_smearing(2, Fraction(1, 10**k)) for k in (2, 4, 6)],
        "knorr_two_point": prop_benchmark(),
        "lean": check_lean(ROOT / "Certificate.lean", work),
    }
    (root / "results.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    make_figures(data, root)
    print(f'{3*len(data["control_sdp"])} exact control brackets, '
          f'{len(data["spectral_control"])} Arb spectral values, '
          f'{len(data["born_test"])} Born remainder checks, '
          f'{data["lean"]["mutations_killed"]} Lean mutations killed')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(dir=ROOT) as tmp:
        work = Path(tmp)
        if args.check:
            generate(work, work)
            (work / "Mutation.lean").unlink()
            paths = sorted(work.iterdir())
            for artifact in paths:
                if artifact.read_bytes() != (ROOT / artifact.name).read_bytes():
                    raise ValueError(f"Replayed output differs: {artifact.name}")
            print(f"{len(paths)}/{len(paths)} generated files match byte for byte")
        else:
            generate(ROOT, work)


if __name__ == "__main__":
    main()
