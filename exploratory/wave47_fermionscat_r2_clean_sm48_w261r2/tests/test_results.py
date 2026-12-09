"""Regression controls on the restored amplitude and committed measurements."""
import numpy as np
import pytest

from model import B, C, MU2, S_box, polynomial
from sweep import alpha_grid, compare
from reproduce import derive, read
from verdict import evaluate


@pytest.mark.parametrize("channel", ("gpsi_12","gpsi_32","gg_to_psi_pm","psipsi_pp","psipsi_pm"))
def test_corrected_numerators(channel):
    expected = {"gpsi_12": 2**2.5, "gpsi_32": 2**1.5, "gg_to_psi_pm": -1.,
                "psipsi_pp": 10., "psipsi_pm": 4.}
    assert polynomial(channel,2.,1.,1.) == pytest.approx(expected[channel])


def test_exact_signed_annihilation():
    data = read("weyl")
    assert all(data["exact_weyl_magnitudes"].values())
    assert all(data["exact_crossing"].values())
    assert all(data["fermi_signed_exact"].values())
    assert data["HW_exact"] == [["-1","sqrt(3)","-2*sqrt(3)"],["sqrt(3)","-3","6"],["-2*sqrt(3)","6","-12"]]
    assert data["HW_rank"] == read("levels")["level1_J4"]["corrected_phase_rank"] == 1
    assert min(read("levels")["level1_J4"]["flipped_minor_signs"]) == -1


def test_kernel_at_removable_point():
    left, at, right = S_box(np.array([-1.-1e-8,-1.,-1.+1e-8]),4*MU2,1.)
    assert at.imag == 0
    assert left.real < at.real < right.real


@pytest.mark.parametrize("mechanism,expected_sign", ((B,1),(C,-1)))
def test_resolved_hybrid_dip(mechanism,expected_sign):
    samples = list(compare(1.03, mechanism, 4))
    value, err = next((v[0],e[0]) for name,j,v,e in samples if name == "gg_parity" and j == 4)
    assert expected_sign*value > 10*err


def test_frozen_reducer_math_and_grid():
    data = read("verdict")
    inputs = derive()
    assert data == {"inputs":inputs,**evaluate(inputs)}
    for name in ("dense_b","dense_c"):
        assert [r["alpha"] for r in read(name)["rows"]] == alpha_grid()
    assert len(alpha_grid()) > 200


def test_nonzero_proton_projection_control():
    from eft import proton
    data = proton()
    assert not any(data["anomaly_traces"].values())
    assert data["tensor_count"] == 2 * 48**2
    assert set(data["charge_histogram_6Y_3B_L"]) == {"(0, 0, 0)"}
    assert data["operator_charges_6Y_3B_L"]["QQQL"] == (0,3,1)
    assert data["operator_charges_6Y_3B_L"]["uude"] == (0,-3,-1)
    assert not any(data["projection_nonzero_counts"].values())
