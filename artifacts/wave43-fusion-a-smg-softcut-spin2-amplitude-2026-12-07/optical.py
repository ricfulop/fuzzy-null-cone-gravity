"""Exact two-spin optical dual and finite-IR moment-preserving diagnostic."""
from fractions import Fraction as Q

from flint import acb, arb, ctx

from dispersion import ball


def optical_dual():
    # With P4(z)-1 = -(1-z²)(35z²+5)/8, the pole cancels in P0-P4.
    difference = (Q(35, 3) + 5)/2
    vectors = ((Q(1), -difference/2), (Q(1), difference/2))
    weights = [[[x*y for y in v] for x in v] for v in vectors]
    # Objective for the trace pairing against the two optical blocks.
    # The variable a4 cancels after a0=a4+d; b0=b4=0.
    offdiag = [2 * w[0][1] for w in weights]
    assert sum(offdiag) == 0
    dual_value = offdiag[0]*difference + sum(w[1][1] for w in weights)
    lower = difference**2/4
    assert dual_value == -2*lower < 0
    return {
        "spins": [0, 4], "channel": "hh(++ to ++)",
        "normalized_real_difference": str(difference),
        "dual_vectors": [[str(x) for x in v] for v in vectors],
        "dual_trace": str(dual_value),
        "optimal_local_max_absorption_floor": str(lower),
        "local_saturator_a": [str(difference/2), str(-difference/2)],
        "local_saturator_b": [str(lower), str(lower)],
        "physical_crossing_feasibility": None,
    }


def mps_diagnostic(mps):
    """Repeat J=0 under W26-1R's MPS weights in relative angle coordinates."""
    phi = [Q(0), Q(1)]
    rows = {}
    with ctx.workprec(144):
        for e in (Q(1, 100), Q(1, 1000), Q(1, 10**6)):
            eta = mps.eta(phi, e)
            defects = mps.moment_defects(phi, e, eta)
            assert defects[:3] == [0, 0, 0] and defects[3] != 0
            # d^2_00(1-p²) = 1 - 3p² + 3p⁴/2.
            spin2_projection = Q(1, 2) - Q(3, 4) + Q(3, 2)*Q(1, 6)
            assert spin2_projection == 0
            rat, log2 = mps.gravity_constant(phi, e)
            pole = (1/ball(e)).log() + ball(rat) + ball(log2)*arb(2).log()

            def regular(p, analytic):
                v = (p - ball(e))/ball(e)
                correction = (1-v)**2 * sum(ball(c)*v**i for i, c in enumerate(eta))
                return correction/(2-p**2)

            regular_tree = ((2-ball(e)**2)/arb(1)).log()/2
            delta = acb.integral(regular, acb(ball(e)), acb(2*ball(e)),
                                 abs_tol=arb(2)**-90, rel_tol=arb(2)**-90)
            assert delta.is_finite() and delta.imag.contains(0)
            coefficient = 4*(pole + regular_tree + delta.real)
            assert coefficient > 0
            rows[str(e)] = {
                "eta": [str(x) for x in eta],
                "defects": [str(x) for x in defects],
                "spin2_projection": str(spin2_projection),
                "normalized_tree_J0": coefficient.str(15),
                "normalized_J0_optical_margin_upper": (-coefficient**2).str(15),
            }
    return rows
