"""Rebuild computed evidence, or compare it byte for byte with the audited copy."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import matplotlib
import mpmath
import sympy

from audit import calculate
from figures import generate
from verdict import DESIGN, grade
from verify_lean import verify


HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
OUTPUT = REPO/"artifacts"/"wave31-B2-twistor-celestial-chiral-gravity-sm-2026-12-06"
FREEZE = "cb2c8c56e0f29a13a44ebf92e3105150e7fc96c0"
FROZEN_NAMES = ("design_gate.json", "verdict.py", "test_gate.py")
QUARANTINED = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
)


def git_bytes(*args):
    return subprocess.check_output(["git", *args], cwd=REPO)


def verify_provenance():
    baseline = DESIGN["baseline"]
    assert git_bytes("rev-parse", f"{FREEZE}^").decode().strip() == baseline
    track = HERE.relative_to(REPO).as_posix()
    hashes = {}
    for name in FROZEN_NAMES:
        current = (HERE/name).read_bytes()
        assert current == git_bytes("show", f"{FREEZE}:{track}/{name}")
        assert current == git_bytes("show", f"HEAD:{track}/{name}")
        hashes[name] = sha256(current).hexdigest()
    source = json.loads((OUTPUT/"source_provenance.json").read_text())
    assert source["baseline"] == baseline
    assert set(source["link1_pinned_files"]) == {"A5", "A1c", "A2d", "A3g"}
    for files in source["link1_pinned_files"].values():
        assert len(files) == 3
        for path, digest in files.items():
            assert sha256(git_bytes("show", f"{baseline}:{path}")).hexdigest() == digest
    code_hashes = source["audit_code_sha256"]
    assert set(code_hashes) == {path.name for path in HERE.iterdir() if path.is_file()}
    for name, digest in code_hashes.items():
        assert sha256((HERE/name).read_bytes()).hexdigest() == digest
    hashes_of_pdfs = source["PDF_files"]
    assert len(hashes_of_pdfs) == 24
    for row in hashes_of_pdfs.values():
        assert len(bytes.fromhex(row["sha256"])) == 32 and row["url"].startswith("https://")
    statuses = {commit: subprocess.run(
        ["git", "merge-base", "--is-ancestor", commit, "HEAD"], cwd=REPO, check=False,
    ).returncode for commit in QUARANTINED}
    assert set(statuses.values()) == {1}
    return {"freeze_commit": FREEZE, "task0_sha256": hashes, "task0_diff_bytes": 0,
            "quarantine_exit_statuses": statuses}


def record(results, provenance):
    trace = results["SM_6D_spin_index"]["same_positive_chirality"]
    holomorphic = results["published_holomorphic_field_content"]
    evidence = {
        "pdf_sources_checked": True,  # manual equation/page audit in report.md
        "pinned_link1_sources_checked": bool(provenance["task0_sha256"]),
        "exact_crosscheck_passed": results["precision"]["working_digits"] >= 100,
        "three_gen_no_proxy": True,
        "actual_4d_lorentzian_nonselfdual_completion": False,
        "three_gen_twistor_spectrum_and_local_global_anomaly_cancellation": False,
        "positive_physical_spin2_and_other_propagating_poles": False,
        "full_nonselfdual_uv_control_with_sm": False,
        "link1_matched_in_certified_domain": False,
        "higgs_ew_fifth_force_proton_checks": False,
        "conformal_weyl_dipole_in_tested_twistor_string": True,  # direct spectrum and kinetic action
        "nonzero_irreducible_sm_quartic_for_equal_6d_chirality_lift":
            bool(trace["odd_color_cubic_coefficient"]),
        "uncanceled_sm_quartic_for_literal_costello_field_content":
            holomorphic["SM_pure_holomorphic_bf_gauge_quartic_rank"] > 1,
        "negative_or_dipole_rho_poles_in_tested_local_lorentzian_completion":
            results["poles"]["two_field_two_derivative_kinetic_det"] < 0,
        "uncanceled_uv_operator_in_tested_einstein_sector":
            bool(results["loops"]["pure_GR"]["R3_counterterm_coefficient_kappa_over_2_squared"]),
    }
    evidence = {name: bool(field) for name, field in evidence.items()}
    return {
        "verdict": grade(evidence).value, "inputs": evidence,
        "link1_status": "PARTIAL", "link1_full_pass_granted": False,
        "link3_full_pass_claimed": DESIGN["link3_full_pass_claimed"],
        "link4_day0_pass_claimed": DESIGN["link4_day0_pass_claimed"],
        "gate5_credit": DESIGN["gate5_credit"],
        "fabricated_proxy_spectrum_used": DESIGN["fabricated_proxy_spectrum_used"],
        "remote_cloud_spend_usd": DESIGN["remote_cloud_spend_usd"],
        "tracked_cloud_runs": DESIGN["tracked_cloud_runs"],
    }


def plain(obj):
    if isinstance(obj, dict):
        return {k: plain(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [plain(v) for v in obj]
    if isinstance(obj, sympy.Integer):
        return int(obj)
    if isinstance(obj, sympy.Basic):
        return str(obj)
    return obj


def dump(output, name, obj):
    (output/name).write_text(json.dumps(plain(obj), indent=2, sort_keys=True, allow_nan=False)+"\n")


def rebuild(out):
    provenance = verify_provenance()
    results = calculate()
    lean_receipt = verify(HERE/"ExactAudit.lean")
    dump(out, "verification.json", {"git": provenance, "lean": lean_receipt, "python_packages": {
        "sympy": sympy.__version__, "mpmath": mpmath.__version__, "matplotlib": matplotlib.__version__,
    }})
    dump(out, "results.json", {"verdict": record(results, provenance), "calculations": results})
    generate(results, out)


def sha_manifest(root):
    return {path.name: sha256(path.read_bytes()).hexdigest() for path in sorted(root.iterdir())
            if path.is_file() and path.name != "SHA256SUMS"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group(required=True)
    options.add_argument("--build", action="store_true")
    options.add_argument("--check", action="store_true")
    args = parser.parse_args()
    for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        if os.environ.get(variable) != "1":
            parser.error(f"set {variable}=1")
    with TemporaryDirectory(prefix="w31b2-check-") as tmp:
        rebuilt = Path(tmp)
        rebuild(rebuilt)
        files = sha_manifest(rebuilt)
        if args.build:
            for name in files:
                (OUTPUT/name).write_bytes((rebuilt/name).read_bytes())
            return
        differences = [name for name, digest in files.items()
                       if not (OUTPUT/name).exists() or sha256((OUTPUT/name).read_bytes()).hexdigest() != digest]
        expected = "".join(f"{digest}  {name}\n" for name, digest in sha_manifest(OUTPUT).items())
        if differences or expected != (OUTPUT/"SHA256SUMS").read_text():
            raise SystemExit(f"Artifact check failed. Computed differences: {differences}")
        print(f"{len(files)} generated files matched exactly. Artifact SHA-256 manifest passed.")


if __name__ == "__main__":
    main()
