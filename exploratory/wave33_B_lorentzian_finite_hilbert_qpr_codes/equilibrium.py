"""Finite relative entropy tests for the fixed-dimension hypothesis."""
from fractions import Fraction

from flint import arb, ctx

from verdict import DESIGN


def rational(text):
    x = Fraction(text)
    return arb(x.numerator)/x.denominator


def binary_entropy(p):
    return -p*p.log()-(1-p)*(1-p).log()


def run():
    ctx.prec = 192
    cfg = DESIGN["equilibrium"]
    p = rational(cfg["reference_probability"])
    jump = rational(cfg["finite_jump_probability"])
    modular_gap = ((1-p)/p).log()
    rows = []
    for q in [p + arb(10)**-k for k in (1,2,3,4,5)] + [jump]:
        delta_k = (q-p)*modular_gap
        delta_s = binary_entropy(q)-binary_entropy(p)
        relative = q*(q/p).log()+(1-q)*((1-q)/(1-p)).log()
        rows.append({
            "q": str(q), "stress_proxy_delta_p": float((q-p).mid()),
            "matter_entropy_change": str(delta_s), "fixed_first_order_area_response": str(-delta_k),
            "uncancelled_generalized_entropy": str(delta_s-delta_k),
            "relative_entropy": str(relative), "relative_entropy_midpoint": float(relative.mid()),
            "identity_certified": bool(abs(delta_s-delta_k+relative) < arb("1e-45")),
        })
    # The degeneracy term cancels from both entropy differences and
    # relative entropy for rho(p)=diag(p,1-p) tensor I_(N/2)/(N/2).
    dimensions = []
    for n in cfg["input_dimensions"]:
        imposed_lambda = 3*arb.pi()/arb(n).log()
        dimensions.append({
            "N": n, "implied_Lambda_G_planck": str(imposed_lambda),
            "entropy": str(arb(n).log()), "phase_jump_residual": rows[-1]["uncancelled_generalized_entropy"],
        })
    return {
        "dimension_examples": dimensions, "first_law_and_jump": rows,
        "vacuum_counterterm": "H -> H + C I leaves Gibbs probabilities, modular Hamiltonian and N unchanged while absolute vacuum energy shifts by C.",
        "phase_jump_lb_above_0_01": bool((jump-p)*modular_gap > arb("0.01")),
    }
