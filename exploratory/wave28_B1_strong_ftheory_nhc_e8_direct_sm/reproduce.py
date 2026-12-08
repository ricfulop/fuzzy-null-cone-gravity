"""Reproduce the arithmetic and scope verdict without running the pinned solver."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from geometry import generic_bundle, product_fan, repaired_b17, rigid_divisor_tuning_ceiling, toric_control
from verdict import GATES, classify


LANE = Path(__file__).resolve().parent
ARTIFACT_NAME = "wave28-B1-strong-ftheory-nhc-e8-direct-sm-2026-12-06"
ARTIFACTS = LANE.parent.parent / "artifacts" / ARTIFACT_NAME
SOURCES = json.loads((LANE / "sources.json").read_text())
SCOPE = ["weak_fano_anticanonical_f11_nhc", "split_p2_anticanonical_f11_nhc"]


def pinned_hashes(directory):
    expected = SOURCES["w26_1_expected_sha256"]
    actual = {name: sha256((directory / name).read_bytes()).hexdigest() for name in expected}
    if actual != expected:
        mismatched = sorted(name for name in actual if actual[name] != expected[name])
        raise ValueError(f"Pinned W26-1 hash mismatch: {mismatched}")
    return actual


def f11_flux(cube):
    alpha = Q(-15, cube)
    capacity = 12 + Q(5*cube, 8)
    flux_charge = Q(45, 2*cube)
    residual = capacity - flux_charge
    return {
        "Kbar_cubed": cube,
        "a": str(alpha), "omega_as_multiple_of_Kbar": str(-5 / alpha),
        "chiral_index_each_visible_rep": str(-alpha * cube / 5),
        "chi_fourfold_as_predicted_by_formula": int(24*capacity),
        "chi24": str(capacity), "Q_vertical_G4": str(flux_charge),
        "N_D3_vertical_only": str(residual),
        "integer_nonnegative": residual.denominator == 1 and residual >= 0,
        "full_shifted_integral_lattice": "OPEN" if residual.denominator == 1 else "EXCLUDED_FOR_PUBLISHED_ANSATZ",
        "Higgs_pairs": None, "physical_total_N_D3": None,
    }


def gate_rows():
    common = {
        "same_geometry": "A resolved same-geometry strong-coupling exceptional NHC and direct-SM pair is absent.",
        "full_bulk_axion_lifting": "Physical instanton prefactors, charge matrix, gauging and vacuum Hessian are absent.",
        "controlled_stabilized_uplift": "A controlled stationary point, error estimate and positive physical Hessian are absent.",
        "integral_shifted_flux": "A marked integral middle-lattice witness for the proposed total background is absent.",
        "integer_nonnegative_d3": "Euler number and total flux, hidden and uplift contributions are needed on the same model.",
        "three_chiral_generations": "The direct-SM vertical formula is conditional on its geometry and flux.",
        "higgs_pairs": "The physical flux-induced matter sheaf and its cohomology are undetermined.",
        "proton_stability": "A parity assignment and a dimension-four and dimension-five coupling audit are absent.",
        "delta_neff": "The physical decay widths, reheating temperature and light spectrum are undetermined.",
        "cmp_bhsr": "The masses, lifetimes, branching fractions and superradiance inputs are undetermined.",
        "link1": "A certified weakly matched dispersive EFT point is absent."
    }
    exclusions = {
        SCOPE[0]: ("same_geometry", "Toric weak-Fano anticanonical sections are globally generated, so no base-forced NHC exists."),
        SCOPE[1]: ("same_geometry", "Every anticanonical coefficient has a common fixed negative section for n>3; n<=3 has no generic NHC."),
        "B17_line_blowup_anticanonical_f11": ("same_geometry", "The repaired base retains a fixed anticanonical component on the strict E8 section."),
    }
    rows = []
    for row_id in [*exclusions, "alternative_top_or_flux_breaking", "alternative_uplift"]:
        checks = {gate: {"status": "OPEN", "evidence": common[gate]} for gate in GATES}
        if row_id in exclusions:
            gate, evidence = exclusions[row_id]
            checks[gate] = {"status": "EXCLUDED", "evidence": evidence}
        rows.append({"id": row_id, "concrete_model": False,
                     "fabricated_proxy_spectrum_used": False, "gates": checks})
    return rows


def build(pin):
    p39 = SOURCES["p39"]
    rays = p39["rays"]
    forbidden = [set(pair) for pair in p39["stanley_reisner_pairs_one_based"]]
    cones = [[i - 1 for i in cone] for cone in combinations(range(1, len(rays) + 1), 3)
             if all(not (pair <= set(cone)) for pair in forbidden)]
    controls = [toric_control("P39", rays, cones, p39["prior_neutral_m5_divisors"])]
    for name, polygon in (
        ("product_degree3", [(-1,-1),(0,-1),(1,-1),(2,-1),(1,0),(0,1),(-1,2),(-1,1),(-1,0)]),
        ("product_degree4", [(-1,-1),(0,-1),(1,-1),(1,0),(1,1),(0,1),(-1,1),(-1,0)]),
    ):
        controls.append(toric_control(name, *product_fan(polygon)))

    rows = gate_rows()
    verdict, links = classify(rows, SCOPE)
    expanded_verdict, _ = classify(rows, [row["id"] for row in rows])
    # GHJ matching, with the audit convention Re(T)>KM. BDGL's rounded
    # 6.8 is shown independently of the specified 46.1 screen.
    threshold = Q(3, 2) * Q("46.1")
    rounded_bdgl_threshold = Q(3, 2) * Q("6.8")**2
    return {
        "verdict": verdict, "broader_program_verdict": expanded_verdict,
        "frozen_scope_rows": SCOPE, "candidate_rows": rows,
        "fabricated_proxy_spectrum_used": False,
        "remote_spend_usd": 0, "tracked_cloud_runs": 0,
        "weak_fano_controls": controls,
        "p2_projective_bundles": [generic_bundle(n) for n in range(20)],
        "n_ge_19": "Ord(f)>=4 and ord(g)>=6 on S; every Weierstrass tuning is non-minimal there.",
        "B17_line_blowup": repaired_b17(),
        "rigid_divisor_tuning": rigid_divisor_tuning_ceiling(),
        "conditional_throat_screen": {
            "specified_gs_M_squared_lower": "46.1", "Nc_strict_lower": str(threshold),
            "minimum_integer_Nc": threshold.numerator // threshold.denominator + 1,
            "BDGL_rounded_6_8_gives_Nc_strict_lower": str(rounded_bdgl_threshold),
            "BDGL_cprime_cdoubleprime_times_pi_in_gsM2": str(Q(64,9)*Q("1.18")*Q("1.75")),
            "E8_Nc": 30, "E8_pass": Q(30) > threshold,
            "applicability": "Conditional KS anti-D3 uplift with the stated volume normalization and leading exponential matching.",
        },
        "anticanonical_f11_flux_controls": [f11_flux(cube) for cube in (2,6,10,12,18,24,30,90)],
        "delta_neff": {"project_design_target": "0.17", "Planck_Neff_center": "2.99",
                       "Planck_Neff_68_percent_error": "0.17", "physical_prediction": None},
        "link_1": {"status": "OPEN", "solver_launched": False, "observed_sha256": pinned_hashes(pin)},
        "link_4": {"status": "OPEN", "by_row": links},
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--pin", type=Path, required=True, help="Read-only W26-1 bundle")
    parser.add_argument("--output", type=Path, default=ARTIFACTS / "results.json")
    args = parser.parse_args()
    rendered = json.dumps(build(args.pin), allow_nan=False, indent=2, sort_keys=True) + "\n"
    if args.check:
        if args.output.read_bytes() != rendered.encode("utf-8"):
            raise SystemExit("Result drift")
        print("Exact results and all seven input hashes verified")
    else:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_bytes(rendered.encode("utf-8"))


if __name__ == "__main__":
    main()
