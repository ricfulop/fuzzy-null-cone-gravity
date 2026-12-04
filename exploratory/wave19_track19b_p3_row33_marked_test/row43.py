"""Apply the point-fibre witness to the Cartan-compensated row-43 flux."""
import json
from pathlib import Path

from sympy import Matrix, Poly, Rational, expand, symbols

from chow import chern
from fan import ROW43, evaluate_terms

HERE = Path(__file__).resolve().parent
POINT = (0, 0, 0, 1)


def reference():
    return json.loads((HERE/"row43_reference.json").read_text())


def tune():
    data = reference()
    w,a,b,c = base = symbols("w a b c")
    line = [sum(k*x for k,x in zip(row,base)) for row in data["line"]]
    point = dict(zip(base, POINT))
    assert all(f.subs(point) != 0 for f in line)
    w2 = evaluate_terms(data["W2"], base)
    w2 -= w2.subs(point)*c**2*line[0]/line[0].subs(point)
    data["W2"] = [[*m,int(q)] for m,q in Poly(w2,*base).terms() if q]
    for i,transverse in (("6",a),("7",b)):
        polynomial = evaluate_terms(data["coefficients"][i], base)
        polynomial += transverse*c**3 - polynomial.subs(point)*c**4
        data["coefficients"][i] = [[*m,int(q)] for m,q in Poly(polynomial,*base).terms() if q]
    assert all(evaluate_terms(data["coefficients"][i], POINT) == 0 for i in ("6","7"))
    assert evaluate_terms(data["W2"], POINT) == 0
    assert w2.diff(a).subs(point) != 0 or w2.diff(b).subs(point) != 0
    start, direction = Matrix(data["line"]).nullspace()
    r,s = symbols("r s")
    coords = list(r*start+s*direction)
    assert expand(evaluate_terms(data["W2"],coords)) == 0
    assert all(expand(evaluate_terms(data["coefficients"][i],coords)) == 0 for i in ("1","5"))
    return data


def arithmetic(chow):
    d,h = chow.d,chow.h
    section = d["e1"]*d["s"]*h**2
    indices = list(chow.gram.rref()[1])
    v = Matrix([chow.degree(section*chow.product_classes[i]) for i in indices])
    p_coeffs = chow.gram.extract(indices,indices).inv()*v
    projection = sum(a*chow.product_classes[i] for a,i in zip(p_coeffs,indices))
    projection_square = (p_coeffs.T * v)[0]
    # The section and Cartan surface over the old line miss the point fibre.
    # The base hyperplane term of the Cartan correction restricts to zero.
    point_fibre = h**2*d["e1"]*d["f1"]
    self_intersection = chow.degree(section*chern([d["e1"],d["s"],h,h],[*chow.q,chow.p],2)[2])
    charge = chow.degree(section*d["e1"]*h)
    assert (self_intersection,charge) == (10,-1)
    perpendicular_square = self_intersection-projection_square-Rational(2,3)*charge**2
    assert perpendicular_square == Rational(82,9)
    candidate_x = chow.x-3*projection+d["e1"]*h/2
    mark = chow.degree(candidate_x*point_fibre)
    assert (4*mark).q == 1
    vertical_mark = chow.restrict_divisor_variables(4*candidate_x)
    assert all(q.q == 1 for q in Poly(vertical_mark,*[d[k] for k in chow.basis]).coeffs())
    tadpole = chow.integrate(chow.c4)/24-(chow.integrate(chow.g**2)+9*perpendicular_square)/2
    return {
        "row": list(ROW43), "a": 3, "point": list(POINT), "N_D3": str(tadpole),
        "U_square": str(perpendicular_square), "x_prime_pairing": str(mark),
        "four_x_prime_pairing": int(4*mark), "marked_functional_mod4": int(4*mark) % 4,
        "vertical_mark_representative": str(vertical_mark),
        "nonabelian_cartan_projection": "cancelled",
        "inherited_ambient_indices": "unchanged",
        "full_physical_spectrum": "unestablished",
    }
