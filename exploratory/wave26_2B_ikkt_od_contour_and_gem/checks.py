"""Numerical controls from published and algebraic results."""
from fractions import Fraction

from gem import ANSAETZE, coefficients

REFERENCE = {
    "SO4_Kawai": (.696885300, 3.059307619),
    "SO7_Kawai": (1.620942535, 2.156828390),
}


def low_dimension_controls():
    controls = {}
    for spec in ANSAETZE[-2:]:
        # Expand the independent determinant as -Tr log(1 - sqrt(g) U Gamma ad_A).
        # The planar adjoint trace gives 2 C_mu, and the Weyl trace is n_W
        # along the chosen gamma axis and -n_W in all transverse directions.
        big, small = spec.groups
        assert small == 1
        weyl_dim = spec.spin//2
        expected = {(1, 0, 2): -big*weyl_dim, (0, 1, 2): weyl_dim,
                    (2, 0, 0): big*(big-1)//2, (1, 1, 0): big}
        actual = coefficients(spec)[0][0]
        residual = max(abs(actual.get(key, Fraction(0))-expected.get(key, 0))
                       for key in actual.keys() | expected.keys())
        controls[spec.label] = dict(exact_first_order=residual == 0,
                                    maximum_coefficient_residual=str(residual))
    return controls


def published_controls(gem_rows):
    result = {}
    for label, (energy, ratio) in REFERENCE.items():
        row = next(r for r in gem_rows if r["label"] == label and r["order"] == 3)
        root = min(row["roots"], key=lambda item: abs(float(item["f"])-energy))
        result[label] = dict(energy_error=abs(float(root["f"])-energy),
                             extent_ratio_error=abs(float(root["R_over_r"])-ratio))
    return result
