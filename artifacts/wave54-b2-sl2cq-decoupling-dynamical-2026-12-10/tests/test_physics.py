from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))

from exchange import Pair, defect
from geometry import Particle, algebra, spectral_reference
from matter import CHIRAL, anomalies, inv1
from supplement import AdjointPair, full_pair, spectral_columns


def test_classical_edge_and_reference():
    g = algebra(Particle("g",5,None,"sharp"))
    assert g["edge_identity_residual"]<1e-12
    assert g["cross"]["fixed_input"]<1e-12
    assert g["cross"]["edge_outputs"]>10
    assert max(spectral_reference(name)[1] for name in "gf")<1e-10


@pytest.mark.parametrize("profile",["sharp","friedrichs","tukey","fejer"])
def test_pair_matrix_free_on_complete_weight_block(profile):
    left,right = (Particle(x,4,1024,profile) for x in "gf")
    pair = Pair(left,right)
    total = 5
    r,layout = pair.dense(total)
    rng = np.random.default_rng(71)
    input_vector = rng.normal(size=len(r))+1j*rng.normal(size=len(r))
    block = {w:input_vector[sl].reshape(len(i),len(j))
             for w,(i,j,sl) in layout.items()}
    measured = pair.apply(total,block)
    adjoint = pair.apply_adjoint(total,block)
    flatten = lambda b: np.concatenate([b[w].ravel() for w in layout])
    np.testing.assert_allclose(flatten(measured),r@input_vector,atol=8e-14)
    np.testing.assert_allclose(flatten(adjoint),r.conj().T@input_vector,atol=8e-14)
    dual,_ = AdjointPair(pair).dense(total)
    assert defect(dual)==pytest.approx(defect(r),abs=3e-14)


def test_small_full_reproduces_independent_wave46():
    l,r = (Particle(x,5,128,"sharp") for x in "gf")
    out = full_pair(Pair(l,r))
    assert out["full_gram"] == pytest.approx(189.89, rel=2e-4)
    band = spectral_columns(l)
    assert band["spectral_top_shell_overlap"]>0.5
    assert band["cross_spectral_band"]>1


def test_conditional_stress_and_exact_trace():
    f,e,b,gauss = inv1()
    h = f+e+b
    assert gauss == 0
    assert np.array_equal(h,h.T)
    assert np.max(abs(f@(e+b)-(e+b)@f))>0
    smallest = np.linalg.eigvalsh(h/100)[:2]
    np.testing.assert_allclose(smallest,[-5.985271696118698,-4.818993836389774],atol=2e-12)
    assert set(anomalies(CHIRAL*3).values()) == {0}
    assert anomalies(CHIRAL[:-2])["gravity_y"] == -6
