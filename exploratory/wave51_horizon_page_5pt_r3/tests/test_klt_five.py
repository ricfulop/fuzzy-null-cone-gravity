"""Independent low-cost checks of disk, polarization and limit conventions."""
import json
from fractions import Fraction as Q
from pathlib import Path
import sys

import pytest

LANE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(LANE))

from klt5_disk import MP, integral, numeric, rule
from klt5_kin import from_momenta, points
from klt5_sym import current_amplitudes, outer, parketaylor
from klt_five import (FORMS, SECTORS, SEED, amplitude, collinear_checks, double_charts,
                      double_soft_checks, hard_checks, single_soft_checks, superstates)


def check_layout():
    design = json.loads((LANE / "design_gate.json").read_text())["h2"]["five"]
    return design, {name: {sector: {form: [] for form in FORMS} for sector in sectors}
                    for name,sectors in design["coverage"].items()}


def test_disk_integral_against_independent_euler_series():
    # An alternating series with a rapidly convergent excess, integrated
    # independently term-by-term with two Euler beta integrals.
    a,b,c,d,e = map(numeric, (Q(-11,4), Q(2,5), Q(3,7), Q(105,8), Q(144,11)))
    current, total = MP.one, MP.one
    for k in range(1,250):
        n = k-1
        current *= (a+n)*(b+n)*(c+n)/((d+n)*(e+n)*k)
        total += current
    expected = MP.beta(b,d-b)*MP.beta(c,e-c)*total
    assert abs(integral(a,b,c,d,e,180)/expected-1) < MP.mpf("1e-43")


def test_exact_fermion_current_has_a_nonzero_transverse_control():
    l,t,_,_ = points(SEED,5,1)[0]
    states = superstates(SECTORS["hh_g_psipsi"])[0]
    order = (0,1,2,3,4)
    physical = current_amplitudes(l,t,states)(order)
    assert physical == parketaylor(l,states)(order)
    replaced = current_amplitudes(l,t,states,(4,outer(l[4],t[4])))(order)
    assert physical and replaced == 0


def test_regulated_amplitudes_and_crossing():
    l,t,_,_ = points(SEED,5,1)[0]
    fixed = amplitude("hhhhh",(l,t),"fixed")
    smeared = amplitude("hhhhh",(l,t),"smeared",nodes=32)
    refined = amplitude("hhhhh",(l,t),"smeared",nodes=48)
    crossed = amplitude("hhhhh",(l,t),"smeared",basis=(3,0,2,4,1),nodes=32)
    assert abs(smeared/refined-1) < MP.mpf("1e-9")
    assert abs(crossed/smeared-1) < MP.mpf("1e-28")
    assert abs(fixed/smeared-1) > MP.mpf("1e-6")
    moments = tuple(outer(a,b)[:4] for a,b in zip(l,t))
    assert amplitude("hhhhh",moments) == amplitude("hhhhh",from_momenta(moments))

    with pytest.raises(ValueError,match="sum to zero"):
        amplitude("hhhhh",(l,t[::-1]),"fixed")
    with pytest.raises(ValueError,match="sector particle content"):
        amplitude("hhh_gg",(l,t),"fixed",states=SECTORS["hhhhh"])


def test_friedrichs_boundary_values():
    l,t,_,_ = points(SEED,5,1)[0]
    # Enlarge s by 4 so the first massive pole enters the bump.
    l = tuple(tuple(2*x for x in row) for row in l)
    t = tuple(tuple(2*x for x in row) for row in t)
    upper = amplitude("hhhhh",(l,t),"smeared",nodes=64,terms=144)
    lower = amplitude("hhhhh",(l,t),"smeared",nodes=64,terms=144,rim="lower")
    assert abs(upper.imag) > MP.mpf("1e-7")
    assert abs(lower/upper.conjugate()-1) < MP.mpf("1e-52")
    normalization = sum(w for _,w in rule(96,"upper"))
    assert abs(normalization-1) < MP.mpf("1e-10")


def test_every_frozen_check_on_a_small_local_sample():
    design, checks = check_layout()
    hard_checks(checks,*points(SEED,5,1)[0][:2],2,156)
    single_soft_checks(checks,*points(SEED+1,4,1)[0],2,156)
    collinear_checks(checks,*points(SEED+2,4,1)[0],2,156)
    for chart in double_charts(SEED+7,2):
        double_soft_checks(checks,chart,2,156)
    for name,sectors in checks.items():
        assert sectors.keys() == set(design["coverage"][name])
        for forms in sectors.values():
            assert forms.keys() == set(design["forms"])
            for residuals in forms.values():
                assert residuals and 0 <= max(residuals) <= design["tolerance"][name]
