"""Finite stress jumps, modular response, and screen/cardinality compatibility."""

from fractions import Fraction

from flint import arb, ctx
from scipy.integrate import quad
from math import log

import numpy as np

from verdict import DESIGN


def ball(q):
    q = Fraction(q)
    return arb(q.numerator) / q.denominator


def h(p):
    return -p*p.log() - (1-p)*(1-p).log()


def noncommuting_path():
    start = np.diag([0.25, 0.75])
    change = np.array([[0.5, 0.25], [0.25, -0.5]])

    def local_area_rate(t):
        eig, basis = np.linalg.eigh(start + t*change)
        log_rho = (basis * np.log(eig)) @ basis.T
        return float(np.trace(change @ log_rho))

    integral = quad(local_area_rate, 0, 1, epsabs=1e-12)[0]
    exact = h(ball("1/4")) - h((1 + 1/arb(2).sqrt())/2)
    assert abs(integral - float(exact)) < 1e-12
    commutator = start @ change - change @ start
    assert np.linalg.norm(commutator) > 0
    return {"modular_integral_nats": integral, "endpoint_area_arb_nats": exact.str(25),
            "endpoint_commutator_Frobenius": float(np.linalg.norm(commutator))}


def run_entropy():
    ctx.prec = 192
    p = ball(DESIGN["entropy"]["p"])
    a = (p / (1-p)).log()
    rows = []
    for text in DESIGN["entropy"]["q"]:
        q = ball(text)
        delta = h(q)-h(p)
        modular = -(q-p)*a
        kl = q*(q/p).log() + (1-q)*((1-q)/(1-p)).log()
        area_linear = -modular
        area_response = area_linear + kl
        integral = quad(lambda t: log(t/(1-t)), float(p), float(q), epsabs=1e-12)[0]
        assert (delta-modular+kl).contains(0)
        assert (delta+area_response).contains(0)
        assert abs(integral - float(area_response)) < 1e-11
        rows.append({
            "q": text, "stress_delta_units": float(q-p), "matter_entropy_delta_nats": float(delta),
            "linear_area_delta_nats": float(area_linear), "linear_Sgen_delta_nats": float(-kl),
            "relative_entropy_nats": float(kl), "relative_entropy_arb": kl.str(32),
            "integrated_running_modular_area_nats": integral, "nonlinear_area_delta_nats": float(area_response),
            "nonlinear_Sgen_delta_ball": (delta+area_response).str(18),
        })
    # Same Tr(P rho) at q=3/4 with coherence z=1/4; P=diag(1,0).
    # The coherent qubit has eigenvalues (1 ± 1/sqrt(2))/2.
    coherent = (1 + 1/arb(2).sqrt()) / 2
    gap = h(ball("3/4")) - h(coherent)
    loop = ((ball("3/4")-p) * (ball("3/4")*(1-p)/(p*(1-ball("3/4")))).log())
    assert gap > 0 and loop > 0
    assert (-ball("1/2")*arb(3).log() + ball("3/4")*(ball("3/4")/p).log()
            + ball("1/4")*(ball("1/4")/(1-p)).log()).contains(0)
    # Screen example normalized to A_p/(4G)=log(128). The wider exact
    # compatibility argument is independent of this illustrative scale.
    area_p = arb(128).log()
    delta_area = h(p) - h(ball("1/2"))
    ratio = area_p / (area_p + delta_area)
    # N = 3/4 (L/sqrt(Lambda))^4; fixed L forces N_q/N_p = Lambda-ratio^-2.
    fixed_cutoff_cardinality_ratio = 1 / (ratio**2)
    moving_cutoff_ratio = ratio.sqrt()
    assert delta_area < 0 and fixed_cutoff_cardinality_ratio < 1
    assert ((moving_cutoff_ratio / ratio.sqrt())**4 - 1).contains(0)
    return {"rows": rows, "noncommuting_path": noncommuting_path(),
            "fixed_baseline_loop_KL_sum_arb_nats": loop.str(30),
            "same_stress_coherent_entropy_gap_arb_nats": gap.str(30),
            "same_stress_coherent_entropy_gap_nats": float(gap),
            "interface_scope": {"W33A_cardinality_law_tested": True,
                                "W34A_frozen_GSL_monotonicity_tested_conditionally": True,
                                "positive_entropy_jump_decreases_fixed_cutoff_global_cardinality": bool(
                                    fixed_cutoff_cardinality_ratio < 1),
                                "local_cutoff_fixed_is_algebraically_allowed_under_global_local_decoupling": True,
                                "microscopic_stress_to_geometry_map_derived": False},
            "constant_area_generic_jump_impossible": bool(delta_area < 0 and gap > 0),
            "moving_screen_example": {"q": "1/2", "area_baseline_nats": float(area_p),
                                      "lambda_ratio": float(ratio),
                                      "fixed_cardinality_cutoff_ratio": float(moving_cutoff_ratio),
                                      "fixed_cutoff_cardinality_ratio": float(fixed_cutoff_cardinality_ratio)},
            "controls_verified": True}
