"""Independent low-cost regressions for the finite computations."""
from decimal import Decimal as D
from fractions import Fraction as Q
import math
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from contacts import reduced_contact
from kinematics import solve
from partial_waves import contour, coupled_level
from regge import lorentzian_kinematics
from singularities import jacobi_projection


def test_exact_collinear_solve_has_no_denominator_guard():
    with pytest.raises(ZeroDivisionError):
        solve([(Q(1),Q(0)),(Q(2),Q(0)),(Q(1),Q(1))],[(Q(1),Q(1))]*3)


def test_contact_coefficient_is_photon_twice_fermion():
    point=(D(".3"),D("-.1"),D("-.2"))
    ph,fe=[reduced_contact(point,k,96) for k in ("photon","fermion")]
    assert abs(ph-2*fe)<D("1e-65")


def test_level_one_exact_coupled_minor():
    # Each monomial integral is B(a+1,b+1), evaluated over x in [0,1].
    def b(a,b):
        return Q(math.factorial(a)*math.factorial(b),math.factorial(a+b+1))
    g=7*(b(0,6)-6*b(1,6))
    f=7*sum(c*(b(j,5)+Q(3,2)*b(j+1,3)) for j,c in enumerate((1,-10,15)))
    off=7*(2*b(1,5)-6*b(2,5))
    assert g==Q(1,4) and f==Q(1,40) and off==Q(1,12)
    assert g*f-Q(5,2)*off**2==-Q(1,90)
    row=next(r for r in coupled_level(1,48) if r["J"]==3)
    assert np.linalg.det(row["matrix"])==pytest.approx(-1/90,abs=1e-13)


@pytest.mark.parametrize("n",range(1,6))
def test_exact_elastic_spins(n):
    assert all(jacobi_projection(n,j)>0 for j in range(4,2*n+3))
    assert jacobi_projection(n,2*n+3)==0
    assert contour(n,-.33,.04)["relative"]<1e-12


def test_regge_kinematics_exact_transfer_geometry():
    for s in (1e5,1e7,1e9):
        s1,s2,closure,defect=lorentzian_kinematics(s,-.075,-.05)
        assert s1>0 and s2>0 and s1*s2/s<.1
        assert closure<1e-10 and defect<1e-10
