"""Factor the x-bisection over a plane while keeping the point tuning."""
from itertools import combinations_with_replacement
import random

from sympy import Poly, symbols

from fan import evaluate_terms
from tuning import tuned_member

PLANE = [[1,0,0,0,1],[0,1,0,0,2],[0,0,1,0,3],[0,0,0,1,4]]
M = 2


def build_graph_member():
    data = tuned_member()
    coefficients = data["coefficients"]
    base = symbols("a b c d")
    d8 = int(coefficients["8"][0][-1])
    ell = coefficients["9"]
    ell_poly = evaluate_terms(ell,base)
    plane = evaluate_terms(PLANE,base)
    cubic = evaluate_terms(data["W3"],base)
    rng = random.Random(1977)

    def quad():
        return sum(rng.randint(1,29)*a*b for a,b in combinations_with_replacement(base,2))

    for index, equation in [("9",-d8*ell_poly-M*cubic+plane*quad()),
                            ("10",M*ell_poly+plane*quad())]:
        coefficients[index] = [[*m,int(q)] for m,q in Poly(equation,*base).terms() if q]
    return {"member":data,"plane":PLANE,"ell":ell,"m":M}
