"""Exact checks of published semi-local indices and one marked E7 parity."""
from fractions import Fraction as F

import sympy as sp


def review_checks():
    # Table 4 of 1512.09148, written in the paper's signed 5 convention.
    ten = [(m,m-n,m+n) for m,n in [(2,1),(0,0),(1,-1)]]
    five = [(m,m+n) for m,n in [(0,-1),(0,2),(-2,1),(0,-2),(-1,0)]]
    assert [sum(column) for column in zip(*ten)] == [3,3,3]
    assert five == [(0,-1),(0,2),(-2,-1),(0,-2),(-1,-1)]

    # 2401.00040 Figure 1 and equations (2.10), (3.3), (5.1), (5.13).
    cartan = 2*sp.eye(7)
    for i,j in [(1,2),(2,3),(3,4),(4,5),(5,6),(3,7)]:
        cartan[i-1,j-1] = cartan[j-1,i-1] = -1
    r = sp.Matrix([0,0,0,1,0,1,1])
    assert cartan.det()==2 and all(value%2==0 for value in cartan*r)
    intersection = sp.Matrix([[-2,1,1,0],[1,-1,0,1],[1,0,-1,1],[0,1,1,-1]])
    n = sp.Matrix([0,F(-3,2),0,F(3,2)]).T
    phi5 = sp.Matrix([0,-5,2,3]).T
    phi6 = sp.Matrix([1,F(-7,2),1,F(-1,2)]).T
    flux = sp.Matrix.vstack(2*n,4*n,6*n,5*n,phi5,phi6,3*n)
    theta = -cartan*flux*intersection
    assert all(theta[i,:]==sp.zeros(1,4) for i in (0,1,2,6))
    twice_axion_shift = [int(value) for value in r.T*theta]
    assert twice_axion_shift == [9,-4,-3,4]
    return {"klein_10_indices_by_curve":ten,"klein_5_signed_indices_by_curve":five,
            "klein_M515_inferred_from_table_10":-2, "klein_Higgs_pairs_before_lifting":2,
            "E7_marked_centre_coroot_numerator":list(map(int,r)),
            "E7_marked_centre_twice_axion_shift":twice_axion_shift,
            "E7_marked_centre_mod2":[a%2 for a in twice_axion_shift]}
