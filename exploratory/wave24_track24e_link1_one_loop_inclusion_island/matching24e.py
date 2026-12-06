"""L1-d: genus-one scheme conversion (keyhole -> finite transfer at mu = E) and its propagation.

Degree argument for g0 and g2 (analytic, stated with its assumptions):
  (A1) the conversion is a one-loop effect, so each shift Delta g_k is lambda times a
       polynomial in the tree data of total mass power p_k - 2 (a G x contact one-loop term)
       or lambda times a product of two contacts with p_i + p_j + 2 = p_k;
  (A2) the only scales are M_gap, the IR resolution E and the couplings; E enters the
       IR-safe finite-transfer amplitude only through logarithms (soft gravitational IR
       divergences are logarithmic: Weinberg 1965; BKZ 2103.12728 Sec. II H), never as an
       inverse power that could supply the missing mass dimension;
  (A3) pure-GR one loop (G x G) has mass power 4 and no polynomial (contact) part: its
       stripped form is lambda (u Ls Lt + ...)/(stu), non-polynomial at every order.
  Mass powers: Einstein 2, g0 6, g2 10, g3 12, g4 14, and sigma_1 = s + t + u = 0 kills the
  power-8 contact. A g0 shift needs power 4 (none); a g2 shift needs power 8 (zero) or
  6 + 6 + 2 = 14 (too high). Hence Delta g0 = Delta g2 = 0. Delta g3 receives Einstein x g2
  and Delta g4 receives Einstein x g3 and g0 x g0: their finite parts are not computed here.

Hypothesis bound for g3 and g4: 17C (matching_v2.json, 3b8bac9) gives the log coefficients
c_log = (0, 0, 6.044e-6, 1.404e-7) at the T6 point with a scheme log |rho| <= 21; X17C found
that |rho| <= 21 has no proof and that finite constants are not bounded. The size used here,
|Delta g_k| <= 21 |c_log,k| at T6, is therefore a HYPOTHESIS_BOUND, not a certificate.

Propagation: the interface widens every coefficient box by the scheme tolerance. The
certified tolerance budget is the largest tested symmetric tolerance on (g3, g4) for which
the T6 point still returns PASS on the whole frozen window; it is compared with the
hypothesized size.
"""
import sys

import common24e as c
from c5_interface import Interface, make_record

Q = c.Q
_M17 = c.read_json("vendor/17c_matching_v2.json")["scheme_map"]
C_LOG = tuple(Q(_M17["conversion"][k]["c_log_at_gap"]) for k in c.CONTACTS)
RHO_HYPOTHESIS = Q(_M17["rho_bound"])
BUDGET_LADDER = tuple(Q(4) ** k for k in range(-1, 9))  # 1/4, 1, 4, ..., 65536


def hypothesized_tolerance():
    return [RHO_HYPOTHESIS * abs(x) for x in C_LOG]


def tolerance_budget(iface):
    """Largest ladder value t such that T6 with tolerance (0, 0, t, t) is PASS over the window."""
    best, first_fail = Q(0), None
    trail = []
    for t in BUDGET_LADDER:
        rec = make_record(list(c.T6), Q(1, 800), tol=[0, 0, t, t])
        cls = iface.classify(rec)["class"]
        trail.append({"tolerance_g3_g4": c.fstr(t), "class": cls})
        if cls == "PASS":
            best = t
        else:
            first_fail = t
            break
    return best, first_fail, trail


def run(log=sys.stderr):
    iface = Interface()
    hyp = hypothesized_tolerance()
    budget, first_fail, trail = tolerance_budget(iface)
    with_hyp = iface.classify(make_record(list(c.T6), Q(1, 800), tol=hyp))["class"]
    return {
        "delta": {"g0": "ANALYTIC_ZERO", "g2": "ANALYTIC_ZERO",
                  "g3": "HYPOTHESIS_BOUND", "g4": "HYPOTHESIS_BOUND"},
        "degree_argument": {
            "mass_powers": {"Einstein": 2, "g0": 6, "g2": 10, "g3": 12, "g4": 14},
            "assumptions": ["A1 one-loop conversion: lambda x (tree data of power p_k - 2) or lambda x contact x contact (p_i + p_j + 2 = p_k)",
                            "A2 E enters only through logarithms (no inverse powers of E in the IR-safe finite-transfer amplitude)",
                            "A3 G x G one loop has no polynomial part"],
            "g0": "needs a power-4 contact: none exists",
            "g2": "needs a power-8 contact (sigma_1 = 0) or 6+6+2 = 14 != 10: none",
            "g3": "Einstein x g2 finite part (not computed)",
            "g4": "Einstein x g3 and g0 x g0 finite parts (not computed)",
            "status": "analytic argument, not machine-checked; Delta g0 = Delta g2 = 0 removes the X17C concern about finite analytic shifts at zero c_log"},
        "hypothesis": {"c_log_at_T6": [c.fstr(x) for x in C_LOG], "rho_bound": c.fstr(RHO_HYPOTHESIS),
                       "tolerance": [c.fstr(x) for x in hyp],
                       "tolerance_float": [float(x) for x in hyp],
                       "source": "17C matching_v2.json (3b8bac9); X17C: |rho| <= 21 unproved",
                       "status_17c": _M17["status"]},
        "propagated": True,
        "T6_with_hypothesized_tolerance": with_hyp,
        "certified_tolerance_budget_g3_g4": c.fstr(budget),
        "budget_ladder": trail,
        "first_non_pass_tolerance": c.fstr(first_fail) if first_fail is not None else None,
        "budget_over_hypothesis_g3": float(budget / hyp[2]) if hyp[2] else None,
        "statement": "T6 membership is exact for any scheme shift with |Delta g3|, |Delta g4| <= the certified budget; "
                     "only the size of the true shifts (finite parts of Einstein x g2, Einstein x g3, g0 x g0) remains unproved.",
    }


if __name__ == "__main__":
    res = run()
    c.write_json("results/matching.json", res)
    print(res["delta"], res["certified_tolerance_budget_g3_g4"], res["T6_with_hypothesized_tolerance"],
          res["budget_over_hypothesis_g3"])
