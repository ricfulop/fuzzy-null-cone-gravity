"""Apply the frozen evidence gates to complete or partial result packets."""

from geometry_calc import classify


def geometry_verdict(fan, adjunction, hodge_chow, dp5, fixed_locus, lvs):
    state = classify([fan, adjunction, hodge_chow, dp5, fixed_locus, lvs])
    return "CERTIFIED" if state == "PASS" else state


def tadpole_verdict(d7_cancelled, d5_cancelled, covering_residual):
    residual_ok = None if covering_residual is None else covering_residual == 40
    return classify([d7_cancelled, d5_cancelled, residual_ok])


def freed_witten_verdict(integral_lifts):
    return classify(integral_lifts)


def e3_verdict(neutral_universal, zero_indices, remaining_charged_groups):
    groups_clear = None if remaining_charged_groups is None else not any(remaining_charged_groups)
    return classify([neutral_universal, zero_indices, groups_clear])


def lattice_verdict(integral_basis, odd_kernel, pairing):
    return classify([integral_basis, odd_kernel, pairing])


def solver_verdict(charge, candidate, lvs_matches, stability):
    if candidate is None:
        state = classify([charge == 18, None, lvs_matches, stability])
    else:
        numerical = (candidate["residual"] < 1e-8
                     and abs(candidate["g_s"]-.29) < .006
                     and abs(complex(*candidate["W0"])-complex(-120.3,-38.86)) < .5)
        state = classify([charge == 18, numerical, lvs_matches, stability])
    return "REPRODUCED" if state == "PASS" else "NOT"
