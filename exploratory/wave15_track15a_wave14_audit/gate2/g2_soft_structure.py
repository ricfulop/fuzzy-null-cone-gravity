"""Symbolic check of the Gate 2 'soft' integrand structure.

Claim checked: 2 (s Lt Lu + t Ls Lu + u Ls Lt) / (s t u) is the IR-finite part,
at the scale E (logs L_x = log(-x/E^2)), of the sum of the three massless scalar
box functions stu [I4(s,t) + I4(t,u) + I4(u,s)] / (stu), where in D = 4 - 2 eps

  I4(s,t) = (1/(s t)) { (2/eps^2) [(-s/E^2)^(-eps) + (-t/E^2)^(-eps)] - log^2(s/t) - pi^2 } + O(eps),

and that the double pole cancels on s + t + u = 0 while the single pole is
(2/eps)(s Ls + t Lt + u Lu)/(stu), the Weinberg IR structure.  The overall
normalisation G/(2 pi) is taken from the cited source and is not re-derived.
Writes gate2_soft_structure.json.
"""

import json
from pathlib import Path

import sympy as sp

eps = sp.symbols("epsilon")
s, t = sp.symbols("s t")
u = -s - t
Ls, Lt, Lu = sp.symbols("L_s L_t L_u")


def box(La, Lb):
    # expansion of (2/eps^2)[e^{-eps La} + e^{-eps Lb}] - (La - Lb)^2 - pi^2 to O(eps^0)
    ser = lambda L: 1 - eps * L + eps ** 2 * L ** 2 / 2
    return (2 / eps ** 2) * (ser(La) + ser(Lb)) - (La - Lb) ** 2 - sp.pi ** 2


total = sp.expand(u * box(Ls, Lt) + s * box(Lt, Lu) + t * box(Lu, Ls))   # stu/(st) = u, etc.
pole2 = sp.simplify(total.coeff(eps, -2))
pole1 = sp.simplify(total.coeff(eps, -1))
finite = sp.simplify(total.coeff(eps, 0))
soft_numerator = 2 * (s * Lt * Lu + t * Ls * Lu + u * Ls * Lt)
res = {
    "double_pole_vanishes_on_shell": sp.simplify(pole2) == 0,
    "single_pole_equals_2(sLs+tLt+uLu)": sp.simplify(pole1 - 2 * (s * Ls + t * Lt + u * Lu)) == 0,
    "finite_part_equals_soft_numerator": sp.simplify(finite - soft_numerator) == 0,
    "finite_part": str(finite),
}
Path(__file__).with_name("gate2_soft_structure.json").write_text(json.dumps(res, indent=2) + "\n")
print(res)
