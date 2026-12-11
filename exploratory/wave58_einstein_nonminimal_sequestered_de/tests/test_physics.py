from background import Background, ORH2
from likelihood import Likelihood, calibration_values
from orbifolds import affine_check, spectrum
import numpy as np
import pytest


def test_constant_scalar_recovers_gr():
    sol = Background(.143, .32, 0., 1., 0., "quadratic", precise=True)
    z = np.array([0., .3, 4., 1090., 1e9])
    assert sol.h2(z) == pytest.approx(.143*(1+z)**3+ORH2*(1+z)**4+.32, rel=1e-13)
    assert sol.constraints()[:4] == pytest.approx([0,0,0,0], abs=1e-15)


def test_hubble_derivative_agrees_with_raychaudhuri():
    sol = Background(.143,.37,.001,1.2,.35,"quadratic",precise=True)
    for n in (-7.,-2.,-.2):
        d = 1e-5
        h2 = sol.point([n-d,n+d])[4]
        assert (np.log(h2[1])-np.log(h2[0]))/(4*d) == pytest.approx(sol.point(n)[5], abs=5e-9)


def test_coupled_drag_uses_background_and_baryons():
    def h2(z):
        return .143*(1+z)**3+ORH2*(1+z)**4+.31
    rd, _ = calibration_values(h2,.143,.022)
    assert 140 < rd < 151
    assert calibration_values(h2,.143,.024)[0] < rd
    assert calibration_values(lambda z:1.04*h2(z),.143,.022)[0] == pytest.approx(rd/np.sqrt(1.04))


@pytest.mark.parametrize("calibration,target", [("rd_om",-14.138),("theta_rd",-15.421)])
def test_reproduced_desy5_control(calibration,target):
    fit = Likelihood("DESY5",calibration)
    assert fit.control(True)["chi2"]-fit.control(False)["chi2"] == pytest.approx(target,abs=.0005)


def test_nonabelian_projection():
    assert affine_check() == {"affine_products_checked":36,"nonidentity_free":5,"spin_relations_checked":3}
    result = spectrum()
    assert result["n_b"] == 669
    assert result["n_f"] == 320
    assert result["a0"] == 349
