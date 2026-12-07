"""Rebuild and byte-compare the result packet with local single-threaded CPU."""
import argparse
from fractions import Fraction
import json
import os
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

import boosts
import certificates
import eft
import equilibrium
import figures
import formal
import provenance
import qpr
from verdict import DESIGN, grade

TRACK = Path(__file__).resolve().parent
NAME = "wave33-B-lorentzian-finite-hilbert-qpr-codes-2026-12-06"
ART = TRACK.parents[1]/"artifacts"/NAME


def write_json(path, data):
    serial = json.dumps(data, allow_nan=False, sort_keys=True, indent=2) + "\n"
    provenance.strict_load(serial)
    path.write_text(serial)


def numerical_controls(overlaps, boost, interval, field, thermodynamics, formal_result, custody):
    t = DESIGN["thresholds"]
    eps = t["identity_tolerance"]
    samples = [s for r in overlaps for s in r["samples"]]
    code = boost["codes"]
    baseline = float(Fraction(DESIGN["boost"]["baseline_norm_squared"]))**0.5
    edge = float(Fraction(DESIGN["boost"]["edge_norm_squared"]))**0.5
    controls = all(
        r["retained_probe"] < eps and r["retained_edge"] < eps
        and r["fourier_probe"] < eps and r["fourier_edge"] < eps
        and r["nullity"] > 0 and r["coisometry_residual"] < eps
        and r["encoded_forbidden_first_step"] > eps
        for r in code
    )
    exact = all(
        row["contains_expected_to_width_1e_45"]
        and Fraction(row["symbolic"]["squared"]) == Fraction(row["expected_rational"])
        for row in interval["probe_squared"] + interval["edge_squared"]
    ) and all(
        abs(r["ceiling_probe"]-baseline) < eps and abs(r["ceiling_edge"]-edge) < eps
        and r["energy_intertwining_residual"] < eps
        and r["ceiling_boost_intertwining_residual"] < eps
        and r["ceiling_forbidden_norm"] == 0
        for r in code
    )
    target = t["boost_error_factor"]
    return {
        "qpr_interacting_control": all(
            s["paired_spectral_l1"] < eps and abs(s["uncoupled_entropy_nats"]) < eps for s in samples
        ) and all(
            r["coupling_frobenius"] > 0
            and len(set(r["cut_counts"])) == 1 and r["cut_counts"][0] == r["overlap_dimension"]
            and max(s["entropy_nats"] for s in r["samples"]) > t["entanglement_variation_min"]
            and max(s["unpaired_spectral_l1"] for s in r["samples"]) > t["unpaired_qpr_gap_min"]
            for r in overlaps
        ),
        "qpr_geometric_consistency": False,
        "boost_controls": controls,
        "boost_ceiling_scaling": all(
            max(r["ceiling_probe"], r["ceiling_edge"]) <= target * r["entropy_target"] for r in code
        ),
        "zero_ghosts_and_unitarity": all(
            r["euclidean_target_metric_min_eigenvalue"] > 0
            and r["unitarity_frobenius_residual"] < eps and r["max_hermiticity_residual"] < eps
            for r in code
        ),
        "scoped_exact_theorem": exact and interval["exact_covariant_kms_bound_above_7_457"],
        "eft_finite_controls": all(
            r["delta_c_over_c"] == 0 and r["same_dimension_vacuum_witness"]["area_bound"]
            and all(v["area_bound"] for v in r["allocations"].values())
            for r in field["cavity"]
        ) and all(
            r["amplitude_round_trip_error"] < eps and r["closed_form_residual"] < eps
            and r["amplitude_discarded_shell_error"] > eps
            and r["positive_gram"] for r in field["scattering"]
        ) and all(r["entropy_formula_error"] < eps for r in field["bridge"]),
        "physical_eft_matching": False,
        "equilibrium_controls": all(
            r["identity_certified"] for r in thermodynamics["first_law_and_jump"]
        ) and thermodynamics["first_law_and_jump"][-1]["relative_entropy_midpoint"] > t["finite_jump_relative_entropy_min"],
        "physical_lambda_selection": False,
        "audited_floor": custody["link1_global_verdict"] == "LINK1-CONDITIONAL",
        "formal_controls": formal_result["killed"] >= t["mutations_min"]
        and formal_result["killed"] == len(formal_result["mutations"]),
    }


def generated(out):
    custody = provenance.run()
    overlap, boost, interval = qpr.run(), boosts.run(), certificates.run()
    field, thermodynamics, formal_result = eft.run(), equilibrium.run(), formal.run()
    checks = numerical_controls(overlap, boost, interval, field, thermodynamics, formal_result, custody)
    write_json(out/"results.json", {
        "qpr": overlap, "boost": boost, "spin2_certificates": interval,
        "eft": field, "equilibrium": thermodynamics, "lean": formal_result,
        "provenance": custody,
    })
    write_json(out/"verdict.json", {
        "verdict": grade(checks), "checks": checks, **DESIGN["invariants"],
    })
    write_json(out/"figure_audit.json", figures.render(out, overlap, boost))


def file_hashes(directory, exclude=()):
    return {
        p.relative_to(directory).as_posix(): provenance.sha(p.read_bytes())
        for p in sorted(directory.rglob("*")) if p.is_file() and p.name not in exclude
    }


def manifest(out):
    return file_hashes(out, ("sha256.json",))


def mirror(source):
    dest = Path.home()/".local/share/openresearch/files/scratch-db17dab4"/NAME
    dest.mkdir(parents=True, exist_ok=True)
    stale = set(file_hashes(dest)) - set(file_hashes(source))
    if stale:
        raise ValueError(f"Unexpected pre-existing files at mirror destination: {sorted(stale)}")
    shutil.copytree(source, dest, dirs_exist_ok=True)
    if file_hashes(dest) != file_hashes(source):
        raise ValueError("Mirror SHA-256 mismatch")
    return dest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--mirror", action="store_true")
    args = parser.parse_args()
    if args.check and args.mirror:
        parser.error("--check is read-only and cannot be combined with --mirror")
    with TemporaryDirectory(prefix="w33b-replay-") as tmp:
        replay = Path(tmp)
        generated(replay)
        if args.check:
            expected = provenance.strict_load((ART/"sha256.json").read_bytes())
            if expected != manifest(ART):
                raise ValueError("Artifact SHA-256 ledger mismatch")
            for path, expected_hash in file_hashes(replay).items():
                if expected.get(path) != expected_hash:
                    raise ValueError(f"Reproduction mismatch: {path}")
            print(f"Byte-identical replay of {len(file_hashes(replay))} generated files")
        else:
            ART.mkdir(parents=True, exist_ok=True)
            shutil.copytree(replay, ART, dirs_exist_ok=True)
            write_json(ART/"sha256.json", manifest(ART))
            print("Generated evidence", ART)
        if args.mirror:
            dest = mirror(ART)
            print(f"SHA-256 parity {len(file_hashes(dest))}/{len(file_hashes(ART))}", dest)


if __name__ == "__main__":
    main()
