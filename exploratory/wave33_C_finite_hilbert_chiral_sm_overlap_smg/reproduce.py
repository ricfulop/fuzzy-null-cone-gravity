"""Recompute the finite controls, verify the freeze and replay the handoff."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import tempfile

from PIL import Image

from check_lean import verify
from figures import render
from ir import audited_floor, BASE
from lattice import free_overlap, smg, transfer
from matter import anomaly_and_symmetry, proton
from verdict import GATES, ROUTES, grade

LANE = Path(__file__).resolve().parent
REPO = LANE.parents[1]
ART = REPO / "artifacts/wave33-C-finite-hilbert-chiral-sm-overlap-smg-2026-12-06"
FREEZE = "f6f8408e1ac4591b6d6b90de05fe7c61b0ed0633"
FROZEN = ("design_gate.json", "verdict.py", "test_gate.py", "conftest.py")
QUARANTINE = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def strict_read(path):
    def reject(value):
        raise ValueError("Invalid JSON constant " + value)
    return json.loads(path.read_text(), parse_constant=reject)


def write_json(path, data):
    path.write_text(json.dumps(data, allow_nan=False, sort_keys=True, indent=2) + "\n")


def freeze_check():
    hashes = {}
    for name in FROZEN:
        path = LANE.relative_to(REPO) / name
        pre = subprocess.check_output(["git", "show", f"{FREEZE}:{path}"], cwd=REPO)
        assert pre == (LANE / name).read_bytes(), name
        hashes[name] = digest(pre)
    assert subprocess.check_output(
        ["git", "diff", "--no-ext-diff", FREEZE, "--", *[str(LANE / name) for name in FROZEN]], cwd=REPO
    ) == b""
    assert subprocess.check_output(["git", "rev-parse", FREEZE + "^"], cwd=REPO).decode().strip() == BASE
    statuses = {
        ref: subprocess.run(["git", "merge-base", "--is-ancestor", ref, "HEAD"], cwd=REPO).returncode
        for ref in QUARANTINE
    }
    assert set(statuses.values()) == {1}
    paths = subprocess.check_output([
        "git", "diff", "--name-only", BASE, "HEAD",
    ], cwd=REPO).decode().splitlines()
    assert all(any((REPO / p).is_relative_to(where) for where in (ART, LANE)) for p in paths)
    return {
        "task0_commit": FREEZE, "frozen_sha256": hashes, "quarantine_exit_codes": statuses,
        "baseline_commit": BASE, "task0_diff_bytes": 0,
    }


def interface(matter, rate, floor, flags):
    reasons = {
        "craig_overlap": [
            "Coupled reflection and finite exact gauge-link Hilbert space are unconstructed despite the same-support gauge repair.",
            "Euclidean chiral representation is selected; a physical three-generation Hamiltonian spectrum is unverified.",
            "Curved coframe anomaly-polynomial probe passes; no dynamical geometry measure or reflection proof.",
            "Yukawa monomials are allowed and both proton operators are symmetry-allowed; UV Wilson coefficients are unknown.",
            "Audited IR reference is available; regulated SM scattering observables have not been derived.",
        ],
        "domain_wall_smg": [
            "Positive transfer follows in each finite Hamiltonian control; unverified for a 4D dynamical SM regulator.",
            "Finite interaction and wall blocks gap selectively only in the isolated cases studied; no chiral 4D screen spectrum.",
            "Dai-Freed bookkeeping is conditional on symmetry and content; no coupled geometry construction.",
            "No matching of the interacting mirror sector to the baryon-violating Wilson coefficients or Yukawas.",
            "Audited IR reference is available; regulated SM scattering observables have not been derived.",
        ],
    }
    states = {route: dict.fromkeys(GATES, "open") for route in ROUTES}
    return {
        "schema_version": 1,
        "track": "W33-C",
        "verdict": grade(states),
        "route_gates": states,
        "evidence_limits_by_route_and_gate": {
            route: dict(zip(GATES, reasons[route])) for route in ROUTES
        },
        **flags,
        "N_g": 3,
        "required_light_content": "Three left-handed SM generations with no light mirrors or extra charged exotics",
        "nu_R": {
            "ordinary_spin_SM": "Optional for the tested perturbative SM gauge and mixed gravitational coefficients.",
            "if_Spin_Z4_X_preserved_and_no_inflow_or_topological_sector": "Three sterile right-handed neutrinos in the minimal family-complete option.",
            "if_gauged_continuous_BminusL": "Cancel the cubic and mixed gravitational anomalies. Three singlets with conjugate charge +1 supply the minimal family-complete option.",
            "neutrino_mass_terms": "Dirac Yukawa allowed. Majorana and Weinberg monomials need symmetry breaking or charged insertions for X.",
        },
        "anomalies": matter["anomalies"],
        "proton_operator_selection": matter["operator_charges"],
        "proton_protection": {
            "BminusL_and_Spin_Z4_X": "Allow both benchmark dimension-six operators.",
            "lepton_triality": "Candidate selection rule only. Require exact UV implementation and anomaly audit on actual gauge/geometry backgrounds.",
        },
        "tilde_L_eq_convention": "Cardinal equilibrium momentum radius in GeV, not an inverse length variable or the Wave 25 dispersive gap M.",
        "tilde_L_min_GeV": None,
        "conditional_tilde_L_min_GeV": {
            "matching": "Lambda_SMG = kappa * tilde_L_eq. Use matched dimensionless coefficients at 2 GeV.",
            "formula": "tilde_L_eq > [K*tau_seconds/hbar*sum_chirality(abs(sum_i(W_i*c_i))^2)]^(1/4)/kappa",
            "example_unit_matched_coefficient_and_kappa_1_GeV": rate[
                "conditional_Lambda_min_GeV_at_unit_matched_coefficient"
            ],
            "unknowns": ["kappa", "matched Wilson coefficients", "chirality and flavor mixing", "exact protecting UV selection rules"],
        },
        "W33_A_inputs": [
            "Supply a positive map kappa from equilibrium momentum radius to the SMG matching mass.",
            "Supply Wilson coefficients or an exact proton selection rule and the actual curved spin backgrounds.",
        ],
        "W33_B_inputs": [
            "Supply finite gauge/geometry Hilbert spaces, their reflection or Lorentzian evolution, and a coupled chiral-spectrum test.",
            "Track wall hybridization and composite interpolators through the four-dimensional dispersion test.",
        ],
        "link1_reference": floor,
    }


def generate(folder, custody):
    folder.mkdir(parents=True, exist_ok=True)
    flags = strict_read(LANE / "design_gate.json")["invariants"]
    gauge, fermion = transfer(), smg()
    matter, rate, floor = anomaly_and_symmetry(), proton(), audited_floor()
    cert = verify()
    spec = interface(matter, rate, floor, flags)
    write_json(folder / "results.json", {
        "verdict": spec["verdict"], "custody": custody, "transfer": gauge,
        "smg": fermion, "free_overlap": free_overlap(), "matter": matter, "proton": rate,
        "lean_certificate": cert, **flags,
    })
    write_json(folder / "sm_interface_spec.json", spec)
    render(folder, gauge, fermion["wall"])


def inventory(folder):
    return {str(p.relative_to(folder)): digest(p.read_bytes()) for p in sorted(folder.rglob("*"))
            if p.is_file() and p.name != "SHA256SUMS"}


def audit_files(folder):
    for stem in ("wall_spectra", "gauge_transfer"):
        with Image.open(folder / (stem + ".png")) as img:
            assert all(abs(d-300) < 0.01 for d in img.info["dpi"])
        font_output = subprocess.check_output(["pdffonts", folder / (stem + ".pdf")], text=True)
        fonts = font_output.splitlines()[2:]
        assert fonts and all(re.match(r"^\S+\+Arial(?:MT|[-A-Za-z]+MT)\s+", line) for line in fonts), font_output
    banned = bytes((111, 114, 120))
    for root in (LANE, folder):
        for path in root.rglob("*"):
            if path.is_file():
                assert banned not in path.read_bytes().lower(), path
                if path.suffix == ".json":
                    strict_read(path)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="replay into a temporary directory")
    args = parser.parse_args()
    custody = freeze_check()
    if args.check:
        with tempfile.TemporaryDirectory(prefix="w33c-replay-") as scratch:
            path = Path(scratch)
            generate(path, custody)
            for p in path.iterdir():
                assert p.read_bytes() == (ART / p.name).read_bytes(), p.name
        manifest = "".join(f"{sha}  {p}\n" for p, sha in inventory(ART).items())
        assert (ART / "SHA256SUMS").read_text() == manifest
        audit_files(ART)
        print("Replay verified: matrix results, handoff, Lean, figures, freeze, and artifact manifest.")
    else:
        generate(ART, custody)
        audit_files(ART)
        (ART / "SHA256SUMS").write_text(
            "".join(f"{sha}  {p}\n" for p, sha in inventory(ART).items())
        )


if __name__ == "__main__":
    main()
