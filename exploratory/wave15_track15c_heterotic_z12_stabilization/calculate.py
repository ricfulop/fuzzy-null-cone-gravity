"""Rebuild all Track 15C scientific machine-readable outputs."""

import json
from pathlib import Path

from effective import gauge_and_species, hidden_holonomies, stationary_controls
from geometry import (cohomology_blocks, curves, fan_symmetries, gauge_anomalies,
                      operator_characters, spectrum, topological_data)
from polynomials import conic_transversality, degree_one_curve_transversality, polynomial_checks, syzygy_block


ROOT = Path(__file__).resolve().parent


def write(name, values):
    (ROOT/name).write_text(json.dumps(values, indent=2, sort_keys=True, allow_nan=False)+"\n")


def main():
    blocks = cohomology_blocks()
    write("geometry_results.json", {
        "topology": topological_data(), "negative_divisor_pair_blocks": blocks,
        "corrected_spectrum": spectrum(blocks), "curve_data": curves(),
        "primitive_curve_checks": degree_one_curve_transversality(),
        "degree_two_conic_checks": conic_transversality(),
        "perturbative_operator_wilson_characters": operator_characters(),
        "visible_gauge_anomalies": gauge_anomalies(),
        "residual_fan_symmetries": fan_symmetries(), "polynomial_checks": polynomial_checks(),
        "wedge_square_polynomial_witnesses": {"d": syzygy_block(2, 2), "L": syzygy_block(10, 2)},
    })
    write("effective_results.json", {
        "stabilization_controls": stationary_controls(), "gauge_and_species": gauge_and_species(),
        "hidden_wilson_lines": hidden_holonomies(),
    })
    write("stabilized_moduli_handoff.json", {
        "status": "no certified controlled stabilized vacuum",
        "branch_grading_recommendation": "KILL for (3,4,4) as the specified MSSM vacuum",
        "certified_obstructions": [
            "Corrected generic classical spectrum lacks a Higgs pair; a triplet pair survives throughout the specified smooth monad.",
            "Leading tree K plus shared full linear hidden threshold admits no isolated stationary vacuum.",
            "Axion-independent perturbative K with a shared hidden holomorphic argument leaves an axion flat.",
        ],
        "parameter_units": {"g_s": "dimensionless", "v": "volume in (2*pi*sqrt(alpha_prime))^6",
                            "M_string": "GeV, inverse square root of alpha_prime",
                            "Re S": "dimensionless", "Re T": "dimensionless primitive curve area",
                            "U_inv": "four complex period coordinates", "m_3/2": "GeV",
                            "Lambda_h": "GeV", "V_min": "reduced Planck units"},
        "values": dict.fromkeys(("g_s", "v", "M_string", "Re S", "Re T", "U_inv", "m_3/2",
                                "Lambda_h", "V_min")),
        "uncertainties": None,
        "matching_for_test_only": "M_string/M_Pl,red = sqrt(pi/v)*g_s at heterotic tree level",
        "use_for_genus_one": "Neither a vacuum scale nor a bound on the full corrected theory. Use explicit independent benchmark moduli if needed.",
    })


if __name__ == "__main__":
    main()
