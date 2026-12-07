from fractions import Fraction

from flint import ctx
import pytest

from certificates import BITS, cone_cell, norm_squares, reduced_at, wigner_square
from reproduce import floor


@pytest.mark.parametrize("j2", (1, 3, 5, 8, 16, 32, 64))
def test_wigner_exact_normalized_and_central_sign(j2):
    u = Fraction(2, 5)
    labels = range(-j2, j2+1, 2)
    for n2 in (min(labels), labels[len(labels)//2], max(labels)):
        assert sum(wigner_square(j2, m2, n2, u) for m2 in labels) == 1
        for m2 in labels:
            a, ar = reduced_at(j2, m2, n2, u)
            b, br = reduced_at(j2, n2, m2, u)
            assert ar == br and a == (-1)**(((m2-n2)//2) % 2)*b
            diagonal, _ = reduced_at(j2, m2, n2, Fraction(0))
            assert bool(diagonal) == (m2 == n2)
    if j2 == 1:
        a, ar = reduced_at(1, 1, -1, u)
        assert a == -u and ar == 1/(1+u*u)


@pytest.mark.parametrize("j", (4, 8, 16, 32))
def test_true_midpoint_primal_dual_objective_and_cell_endpoints(j):
    ctx.prec = BITS
    for index in (0, 7, 33, 86, 127):
        row = cone_cell(j, 128, index)
        lower, upper = (Fraction(row[k]) for k in ("point_lower", "point_upper"))
        squared = Fraction(row["midpoint_support_squared"])
        assert lower >= 0
        assert lower**2 <= squared <= upper**2
        assert upper - lower <= Fraction(2, 10**95)
        cell_lo, cell_hi = (Fraction(row[k]) for k in ("cell_lower", "cell_upper"))
        for numerator in (index, index + 1):
            a2, b2 = norm_squares(j, Fraction(numerator, 128))
            assert cell_lo**2 <= a2*b2 <= cell_hi**2


def test_imported_floor_coordinates():
    data = floor()
    assert data["A5_M_GeV"] == "10219979/20000000000"
    assert data["A5_c1"] == "2801/100"
    assert data["A1c_pure_g2_c1"] == "3243/125"
    assert data["A1c_RN_WGC_c1"] == "19191/250"
    assert data["corridors"]["1e-6"] == {
        "A5_shifted": "504/1", "A5_raw_Mb": "1211972769/2500000",
        "A2d_hh_raw_Mb": 6444, "A3g_hpsi_raw_Mb": 16811,
    }
