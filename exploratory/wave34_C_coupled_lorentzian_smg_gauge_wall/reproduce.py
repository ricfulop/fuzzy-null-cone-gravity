"""Rebuild or verify the local evidence bundle with deterministic serialization."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from figures import setup, spatial_figure, wall_figure
from formal import lean_audit
from hamiltonian import projected_wall, spatial_scan
from ir_floor import wave25_replay
from triality import anomaly_arithmetic, mirror_ed
from verdict import DESIGN, classify

TRACK = Path(__file__).resolve().parent
ROOT = TRACK.parents[1]
BUNDLE = ROOT/"artifacts/wave34-C-coupled-lorentzian-smg-gauge-wall-2026-12-06"
FREEZE = "a3c9067beb40f2255e07f6821cebaf5704ecc300"
FROZEN = {
    "design_gate.json": "cb37cbfe26d44f19e5c5b30cc9e4403c211128009c6cd43bef3e0c30ae795ac3",
    "verdict.py": "ad071b3176a02a1224eed5716f98011406f7cae76abb0f2ecc2321647284aedc",
    "test_gate.py": "27b77e4d562c1dfcc4c0f6e18c40e7e606afd29ab31c02708bd46d8201fbfc9c",
    "conftest.py": "703f859c45a11b93f641bf9161cace8aa8ac8819245ff55b685461e426aabe87",
}
PREDECESSOR_DIGESTS = {
    "report.md": "db7108ff17d2e44227dc29270d3c5e02e36746cb5f5fd57c86272415d8f71380",
    "sm_interface_spec.json": "08288642c46c398defd7208173bb477f37bdac3a19e8804b9ebc2ff8720a13f2",
    "results.json": "c0e821c49c983df90e437ab539d24719561637ad18ad53bf4a5f97a15e4fd93e",
}


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT)


def custody():
    base = DESIGN["baseline"]
    if git("rev-parse", FREEZE+"^").decode().strip() != base:
        raise AssertionError("Mismatched freeze parent")
    path_prefix = TRACK.relative_to(ROOT)
    files = [str(path_prefix/name) for name in FROZEN]
    diff = git("diff", FREEZE, "--", *files)
    if diff:
        raise AssertionError("Frozen files changed")
    for name, digest in FROZEN.items():
        original = git("show", f"{FREEZE}:{path_prefix/name}")
        if original != (TRACK/name).read_bytes() or sha256(original).hexdigest() != digest:
            raise AssertionError(f"Freeze hash mismatch for {name}")

    quarantine = {}
    for commit in DESIGN["quarantine"]:
        for anchor in [base, "HEAD"]:
            check = subprocess.run(["git", "merge-base", "--is-ancestor", commit, anchor], cwd=ROOT)
            if check.returncode != 1:
                raise AssertionError(f"Quarantine ancestry check failed for {commit}")
        quarantine[commit] = 1

    changes = git("diff", "--name-only", base, "--").decode().splitlines()
    changes += git("ls-files", "--others", "--exclude-standard").decode().splitlines()
    if any(not Path(path).is_relative_to(path_prefix) and
           not Path(path).is_relative_to(BUNDLE.relative_to(ROOT)) for path in changes):
        raise AssertionError("Change outside authorized scope")
    return dict(baseline=base, task0_commit=FREEZE, task0_sha256=FROZEN,
                task0_diff_bytes=len(diff), quarantine_exit_codes=quarantine,
                predecessor_sha256=PREDECESSOR_DIGESTS)


def write_json(path, content):
    path.write_text(json.dumps(content, allow_nan=False, sort_keys=True, indent=2)+"\n")


def compute(directory):
    provenance = custody()
    wall = []
    for width in DESIGN["controls"]["widths"]:
        row, ground = projected_wall(width)
        wall.append(row)
        if width == 4:
            spatial = spatial_scan(row["ssh_tunneling"], ground)
    anomaly = anomaly_arithmetic()
    onsite = mirror_ed()
    ir = wave25_replay()
    lean = lean_audit()
    flags = {
        "microscopic_local_coupled_wall": False,
        "certified_width_limit": False,
        "complete_chiral_spatial_poles": False,
        "all_quotient_triality_with_spin_scope": True,
        "triality_invariant_spatial_mirror_gapping": False,
        "matched_wave25_amplitudes": False,
        "exact_obstruction": True,
        "obstruction_applies_to_target": False,
    }
    outcome = classify(flags)
    interface = {
        "track": "W34-C",
        "verdict": outcome,
        "flags": flags,
        "N_g": 3,
        "nu_R": 3,
        "link1_full_pass": False,
        "link1_reference": ir,
        "proton": {
            "triality_forbids_QQQL_and_uude_if_exact_in_UV": True,
            "UV_proton_protection_credited": False,
            "unit_single_operator_conditional_scale_floor_GeV": 3.29e15,
            "unconditional_scale_floor_GeV": None,
            "matched_coefficient": None,
            "kappa": None,
        },
        "scope": {
            "gauge": "Gauss-law square C8, two active endpoint sets, bulk SSH modes factored out",
            "dispersion": "Three spatial dimensions, fixed single charged defect propagation",
            "triality": "Relative Dai–Freed class on Spin and independent Spin^c with 3(B-L) lift",
            "quartic": "One on-site internal oscillator per Weyl component, no physical wall kinetic term",
            "open": ["Local gauge coupling through the full slab",
                     "Physical three-dimensional Brillouin zone and complete interpolator set",
                     "Four-dimensional chiral matter and dynamical spin geometry",
                     "Derived proton coefficients or UV symmetry and matching to audited amplitudes"],
        },
        **DESIGN["constants"],
    }
    write_json(directory/"w34c_interface.json", interface)
    write_json(directory/"results.json", dict(custody=provenance, wall=wall, spatial=spatial,
               anomaly=anomaly, onsite_quartic=onsite, lean=lean, verdict=outcome,
               **DESIGN["constants"]))
    setup()
    wall_figure(wall, directory)
    spatial_figure(spatial, directory)


def manifest(directory):
    return "".join(f"{sha256(path.read_bytes()).hexdigest()}  {path.name}\n"
                   for path in sorted(directory.iterdir()) if path.name != "SHA256SUMS")


def hygiene():
    forbidden = bytes((111, 114, 120))
    for folder in [TRACK, BUNDLE]:
        for path in folder.rglob("*"):
            if path.is_file() and forbidden in path.read_bytes().lower():
                raise AssertionError(f"Disallowed token in {path.name}")


def main():
    parser = argparse.ArgumentParser()
    operation = parser.add_mutually_exclusive_group(required=True)
    operation.add_argument("--check", action="store_true")
    operation.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        if os.environ.get(variable) != "1":
            raise RuntimeError(f"Set {variable}=1 for the local single-threaded replay")
    if os.nice(0) != 19:
        raise RuntimeError("Run the replay with nice -n 19")
    if args.write:
        BUNDLE.mkdir(parents=True, exist_ok=True)
        compute(BUNDLE)
        (BUNDLE/"SHA256SUMS").write_text(manifest(BUNDLE))
    else:
        with TemporaryDirectory() as target:
            staging = Path(target)
            compute(staging)
            for path in staging.iterdir():
                if path.read_bytes() != (BUNDLE/path.name).read_bytes():
                    raise AssertionError(f"Replay mismatch for {path.name}")
        if manifest(BUNDLE) != (BUNDLE/"SHA256SUMS").read_text():
            raise AssertionError("Artifact manifest mismatch")
    hygiene()
    print("Wave 34 C verified")


if __name__ == "__main__":
    main()
