"""Weighted spin traces, compact-sphere determinant and matter EFT controls."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import log, log10, pi, sqrt


def spin_traces():
    rows = []
    for flux in ((1, 0, 0, 0, 0), (1, 1, 0, 0, 0), (1, 2, 3, 4, 5), (2, -3, 1, 5, -2)):
        vector = [x * sign for x in flux for sign in (1, -1)]
        spinor = [Q(sum(s * x for s, x in zip(signs, flux, strict=True)), 2)
                  for signs in product((1, -1), repeat=5) if signs.count(-1) % 2 == 0]
        traces = [sum(x ** degree for x in vector) - sum(x ** degree for x in spinor) / 2
                  - 2 * (degree == 0) for degree in range(6)]
        assert traces[:4] == [0] * 4
        assert traces[4] == 3 * sum(x**4 for x in flux) - Q(3, 2) * sum(x*x for x in flux)**2
        rows.append({"cartan_flux": flux, "weighted_moments_F0_to_F5": list(map(str, traces))})
    return rows


def sphere_loop(n):
    # X_i = u J_i, u=1 in the dimensionless spectrum. Remove the central l=0 modes.
    weights = defaultdict(Q)
    shells = []
    heat_trace = 0
    for l in range(1, n):
        dim = 2 * l + 1
        casimir = l * (l + 1)
        vector = {l * (l - 1): dim + 2, casimir + 2: dim, (l + 1) * (l + 2): dim - 2}
        vector[casimir] = 7 * dim
        fermion = {l * l: 16 * (l + 1), (l + 1) ** 2: 16 * l}
        assert sum(vector.values()) == 10 * dim and sum(fermion.values()) == 16 * dim
        for eigen, multiplicity in vector.items():
            weights[eigen] += Q(multiplicity, 2)
        for eigen, multiplicity in fermion.items():
            weights[eigen] -= Q(multiplicity, 4)
        weights[casimir] -= dim
        numerator = 2 * casimir
        heat_trace += Q(dim * numerator, casimir)
        shells.append({"l": l, "laplacian_over_u2": casimir, "multiplicity": dim,
                       "vector": vector, "fermion_squared": fermion})
    assert sum(weights.values()) == 0 and heat_trace == 2 * (n * n - 1)
    # For common positive shift v, the dimensionless combined action is
    # sum_e w_e log(v + e). The v -> 0 singularity is retained.
    return {"matrix_dimension": n, "shells": shells, "signed_log_weights": {
        str(eigen): str(weights[eigen]) for eigen in sorted(weights) if weights[eigen]},
        "newton_trace_over_u2": str(heat_trace),
        "newton_trace_over_top_laplacian": str(Q(heat_trace, n * (n - 1)))}


def matter_control():
    c = Q(4, 120) + Q(48, 40) + Q(12, 10)
    assert c == Q(73, 30)
    mp, mz = Q("2.435e18"), Q("91.1876")
    higgs_v, higgs_m, qcd = Q(246), Q(125), Q("0.2")
    rho = 3 * mp**2 * Q("1.43692352e-42")**2 * Q("0.685")
    thresholds = []
    for threshold in (Q(2300), Q(14000), Q("3.29e15"), mp):
        alpha = float(c) * log(float(threshold / mz)) / (16 * pi**2)
        poles = 1 / sqrt(4 * alpha)
        thresholds.append({"threshold_GeV": str(threshold),
                           "alpha_C_at_mZ_zero_boundary": alpha,
                           "local_stelle_mass_over_Mp": poles,
                           "local_stelle_pole_relative_residue": -1,
                           "one_matched_pair_MSbar_vacuum_abs_ratio_log10":
                               log10(float(threshold**4 / rho) * 3 / (128 * pi**2))})
    return {"conventional_Weyl_log_coefficient": str(c),
            "conventional_R2_log_coefficient_xi0": str(4 * Q(1, 2) * Q(1, 6)**2),
            "conventional_R2_log_coefficient_xi_conformal": "0",
            "vacuum_density_reference_GeV4": float(rho),
            "EW_tree_potential_shift_GeV4": str(-higgs_m**2 * higgs_v**2 / 8),
            "EW_tree_potential_abs_ratio_log10": log10(float(higgs_m**2 * higgs_v**2 / (8 * rho))),
            "QCD_dimensional_reference_GeV4": str(qcd**4),
            "QCD_dimensional_ratio_log10": log10(float(qcd**4 / rho)),
            "benchmarks": thresholds,
            "heuristic_effective_count_if_mK_is_2300_GeV": str((mp / 2300)**2),
            "softly_split_F0_weight_for_common_boson_mass_shift": "8*(exp(-t*delta)-1)",
            "softly_split_single_plane_F2_moment_for_common_boson_mass_shift": "2*(exp(-t*delta)-1)"}


def calculate():
    return {"character": spin_traces(), "off_shell_compact_sphere": [sphere_loop(n) for n in range(2, 8)],
            "conventional_eft_control": matter_control()}
