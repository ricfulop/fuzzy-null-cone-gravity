"""Regression tests for the cut, joint conic implementation and live proofs."""

from fractions import Fraction as F
import json
from pathlib import Path
import re
import subprocess

import mpmath as mp
import numpy as np
import pytest

from campaign import HERE, LAM, lower, select
from certify import S, pairing, rounded_rows
from genus1 import (Vacuum, heterotic_light_counts, heterotic_linear_threshold_line,
                    heterotic_tree_gauge_line, match)
from grid import Grid, heavy
from interference import basis, coefficients, endpoint_polynomial, local_running, matched, NAMES
from joint import solve
from refine import dyadic_dot, wave_rows
from spectral import beta_int, harmonic

LEAN = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode():
    yield
    for item in HERE.rglob("*.pyc"):
        item.unlink()
    for item in HERE.rglob("__pycache__"):
        if not any(item.iterdir()):
            item.rmdir()


@pytest.mark.parametrize("spin", [0,1,2,3,4])
def test_high_precision_finite_einstein_projection(spin):
    with mp.workdps(60):
        exact_h = lambda n: sum((mp.mpf(1)/k for k in range(1,n+1)),mp.mpf(0))
        beta = beta_int(8,spin+1)
        target = -exact_h(spin)-exact_h(spin+8)+(-1)**spin*mp.mpf(beta.numerator)/beta.denominator
        p = lambda y: mp.jacobi(spin,0,8,2*y-1)
        integ = mp.quad(lambda y: (y**7*p(y)-1)/(1-y),[0,.5,1])
        assert abs(integ-target) < mp.mpf("1e-56")
        if spin % 2 == 0:
            p = lambda y: mp.legendre(spin,2*y-1)
            integ = mp.quad(lambda y: (p(y)-1)/(1-y),[0,.5,1])
            assert abs(integ+2*exact_h(spin)) < mp.mpf("1e-56")


@pytest.mark.parametrize("name", NAMES)
def test_crossed_cuts_and_crossing(name):
    e = .01
    for equal, (s,t) in [(True,(.83,-.41)),(False,(-.41,.83))]:
        complex_s = s+(1j if equal else -1j)*1e-12
        complex_t = t+(-1j if equal else 1j)*1e-12
        x, z = (s,t) if equal else (t,s)
        target = LAM*x*(np.log(x/e**2)*basis(name,s,t)+endpoint_polynomial(name,x,z,equal))
        assert matched(name,complex_s,complex_t,LAM,e).imag == pytest.approx(target,abs=2e-11)
        assert matched(name,complex_s,complex_t,LAM,e) == pytest.approx(
            matched(name,complex_s,-complex_s-complex_t,LAM,e),abs=1e-12)
    assert not any(coefficients(name,True)[1::2])


def test_diamond_applies_to_both_discrete_spins_and_tail():
    grid = Grid(1)
    data = heavy(grid,lower(8,.0001)[0],return_impacts=True)
    rays = select(data,45)
    assert len(rays[0]) == np.count_nonzero(data[-2]<=45)
    assert len(rays[1]) == np.count_nonzero(data[-1]<=45)
    assert np.isinf(rays[3]).sum() < np.isinf(data[3]).sum()
    assert np.array_equal(rays[2], data[2][data[-2]<=45]/LAM)
    for a,b in zip(select(data,None),select(data,500)):
        assert np.array_equal(a,b)


def test_running_includes_degree_one_mhv_contact():
    s = .35+.4j
    assert local_running("g0",s,-.22) == pytest.approx(harmonic(7)*s)


def test_contracted_integer_rows_retain_exact_binary_input():
    rows = np.array([[.23,-32.026,0.],[3e13,-.02,1.],[1e-124,1e-111,1e-67]])
    weights = [F(1,7),F(-2,9),F(41,97)]
    assert rounded_rows(rows,weights) == [round(pairing(row,weights)*S) for row in rows]


def test_joint_solver_imposes_coherence_and_cap_together():
    nn = np.array([[0.,0.,0.,1.]])
    psd = np.array([[[1.,0.,0.,0.],[0.,1.,0.,0.],[0.,0.,1.,0.]]])
    wilson = np.empty((4,0))
    caps = np.ones(1)
    feasible,_ = solve(nn,psd,caps,caps,np.array([.1,.8,.1,.4]),wilson)
    excluded,_ = solve(nn,psd,caps,caps,np.array([.1,.8,.4,.4]),wilson)
    assert feasible["phase"] < 1e-8
    assert excluded["phase"] > 1e-3


def test_published_exact_witness_independent_recheck():
    payload = json.loads((HERE/"primal_R8_cut_matched.json").read_text())
    sys,source,columns = lower(8,.0004)
    data = heavy(Grid(8,q0=.0004),sys,return_impacts=True)
    nn,psd,cn,cp = select(data,None)
    ns,nb = payload["scalar_count"],payload["block_count"]
    assert (ns,nb) == (len(nn),len(psd))
    base = np.array([float.fromhex(x) for x in payload["dyadic_weights"]])
    frac,expo = np.frexp(base)
    binary = np.ldexp(frac,53).astype(np.int64),expo
    changes = {int(k):F(v) for k,v in payload["rational_corrections"].items()}
    p,q,c = psd.transpose(1,0,2)
    mat = np.column_stack((nn.T,p.T,q.T,c.T,-columns["cut_matched"]))
    for row,b in zip(mat,source):
        assert dyadic_dot(row,binary)+sum(F(float(row[i]))*v for i,v in changes.items()) == F(float(b))
    weights = [F(float(x))+changes.get(i,0) for i,x in enumerate(base)]
    assert all(0 < w < F(float(cap)) for w,cap in zip(weights[:ns],cn))
    for i, cap in enumerate(cp):
        a,b,c = (weights[ns+i+k*nb] for k in range(3))
        assert a > 0 and b > 0 and a*b > c*c
        if np.isfinite(cap):
            top = F(float(cap))
            assert a < top and b < top and (top-a)*(top-b) > c*c
    assert sum(sum(F(float(w))*g for w,g in zip(row,weights[-4:]))**2
               for row in wave_rows()) <= F(1,16)


def test_matching_requires_physical_inputs_and_translates_units():
    line = heterotic_tree_gauge_line(1)
    assert line["gs"] == .4
    vac = Vacuum("heterotic",.4,1,.5,.02,0)
    spectrum = heterotic_light_counts("D8_above_confinement",extra_chirals=0)
    assert spectrum == {"scalars":110,"weyl":187,"vectors":132,"gravitinos":1}
    assert heterotic_light_counts("E8_above_confinement",extra_chirals=0)["vectors"]==260
    data = {"g0":1.,"g2":0.,"g3":0.,"g4":0.,"f0":0.}
    args = dict(tree=data,threshold=lambda _,__:data,spectrum=spectrum,scheme="test")
    with pytest.raises(ValueError,match="complete"):
        match(vac,**args)
    result = match(vac,**args,topology_complete=True)
    assert result["wilson"]["g0"] == pytest.approx(1.16/64)
    assert result["lambda"] == pytest.approx(.005)
    assert result["alpha_gauge"] == pytest.approx(.04)
    alternative = heterotic_light_counts("below_gap",extra_chirals=0,visible_chirals=51)
    assert alternative["scalars"] == 114
    assert alternative["weyl"] == 69
    window = heterotic_linear_threshold_line(1.7)
    alternate_vac = Vacuum("heterotic",window["gs"],window["v"],.5,.02,
                           window["visible_delta_inverse_alpha"],
                           heterotic_inverse_alpha_coefficient=1.)
    assert alternate_vac.gauge_alpha() == pytest.approx(.04)


def lean_file(path):
    return subprocess.run([str(LEAN),str(path)],capture_output=True,text=True,timeout=240)


def test_live_lean_verifier(tmp_path):
    text = (HERE/"Wave15.lean").read_text()
    assert not re.search(r"\b(sorry|native_decide)\b",re.sub(r"/-.*?-/", "",text,flags=re.S))
    source = lean_file(HERE/"Wave15.lean")
    assert source.returncode == 0, source.stdout+source.stderr
    assert "warning:" not in source.stdout+source.stderr
    lines = [line for line in source.stdout.splitlines() if "depends on axioms:" in line]
    assert len(lines) >= 4
    assert all(line.endswith("[propext, Classical.choice, Quot.sound]") for line in lines)
    rows = text.splitlines()
    sign = [r for r in rows if r.startswith(("def scale : Int","def r8q1x8CutmatchedRhs",
                                               "theorem r8q1x8CutmatchedSign"))]
    reduction = text[text.index("def deficit (e"):text.index("def value (Q")]
    lump = [r for r in rows if r.startswith(("def r8q1x8CutmatchedPart0 :",
                                               "theorem r8q1x8CutmatchedPart0Cost"))]
    mutations = [
        ("\n".join(sign), r"(def r8q1x8CutmatchedRhs : Int := )-\d+",r"\g<1>1"),
        (reduction+"\n"+"\n".join(lump),
         r"(def r8q1x8CutmatchedPart0 : List \(Int × Int\) := \[\()-?\d+",r"\g<1>-1000000000000")
    ]
    for i,(lemma,pattern,replacement) in enumerate(mutations):
        mutated,count = re.subn(pattern,replacement,lemma,count=1)
        assert count == 1
        path = tmp_path/f"Mutation{i}.lean"
        path.write_text("import Init\n"+lemma+"\n")
        base = lean_file(path)
        assert base.returncode == 0, base.stdout+base.stderr
        path.write_text("import Init\n"+mutated+"\n")
        out = lean_file(path)
        assert out.returncode != 0 and "error:" in out.stdout+out.stderr
