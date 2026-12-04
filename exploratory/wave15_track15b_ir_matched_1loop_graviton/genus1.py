"""Compactification matching interface in gap units, using only the standard library."""

from dataclasses import dataclass
from math import isfinite, pi

POWERS = {"g0": 3, "g2": 5, "g3": 6, "g4": 7, "f0": 3}
SURFACES = {
    "heterotic": ("torus",),
    "iib_closed": ("torus",),
    "iib_orientifold": ("torus", "annulus", "mobius", "klein"),
    "type_i": ("torus", "annulus", "mobius", "klein"),
}


def heterotic_light_counts(hidden, *, extra_chirals, visible_chirals=49,
                           visible_vectors=12, geometry_chirals=6):
    """Multiplicities for the N=1 MSSM plus specified neutral fields.

    Use below-gap only when the entire tested low-energy interval is below
    the first hidden composite. Above-confinement counts are UV approximations.
    """
    adjoint = {"below_gap": 0, "D8_above_confinement": 120,
               "E8_above_confinement": 248}[hidden]
    if any(type(n) is not int or n < 0
           for n in (extra_chirals,visible_chirals,visible_vectors,geometry_chirals)):
        raise ValueError("Multiplet counts must be nonnegative integers")
    chiral = visible_chirals + geometry_chirals + extra_chirals
    vector = visible_vectors + adjoint
    return {"scalars": 2*chiral, "weyl": chiral+vector, "vectors": vector,
            "gravitinos": 1}


@dataclass(frozen=True)
class Vacuum:
    family: str
    gs: float
    v: float
    gap_over_oscillator: float
    gn_oscillator_sq: float
    gauge_threshold_inverse_alpha: float
    gauge_cycle: float | None = None
    gauge_normalization: float | None = None
    heterotic_inverse_alpha_coefficient: float = 4.

    def gauge_alpha(self):
        if self.family == "heterotic":
            coeff = self.heterotic_inverse_alpha_coefficient
            if not isfinite(coeff) or coeff <= 0:
                raise ValueError("Supply a positive heterotic gauge normalization")
            inverse_tree = coeff*self.v/self.gs**2
        else:
            if (self.gauge_cycle is None or self.gauge_normalization is None
                or not isfinite(self.gauge_cycle) or not isfinite(self.gauge_normalization)
                or min(self.gauge_cycle,self.gauge_normalization) <= 0):
                raise ValueError("Supply brane-cycle volume and gauge normalization")
            inverse_tree = self.gauge_normalization*self.gauge_cycle/self.gs
        inverse = inverse_tree+self.gauge_threshold_inverse_alpha
        if not isfinite(inverse) or inverse <= 0:
            raise ValueError("The matched inverse gauge coupling must be positive")
        return 1/inverse


def match(vacuum, *, tree, threshold, spectrum, scheme, topology_complete=False):
    """Evaluate caller-supplied finite 4D amplitude data.

    threshold(surface, vacuum) returns the IR-subtracted finite contact
    coefficients expressed in oscillator units after Einstein normalization.
    The Euler-characteristic factor gs**2 is applied here.
    """
    surfaces = SURFACES[vacuum.family]
    if any(not isfinite(v) or v <= 0 for v in (vacuum.gs,vacuum.v,vacuum.gap_over_oscillator,
                                             vacuum.gn_oscillator_sq)):
        raise ValueError("Scales and Newton coupling must be positive and finite")
    if not topology_complete:
        raise ValueError("Supply complete one-loop topology inputs for the selected vacuum")
    if not scheme:
        raise ValueError("Identify the finite subtraction and light spectrum scheme")
    files = {surface: threshold(surface, vacuum) for surface in surfaces}
    for values in [tree, *files.values()]:
        if set(values) != set(POWERS) or any(not isfinite(v) for v in values.values()):
            raise ValueError("Each topology needs every finite contact coefficient")
        if values["f0"] != 0:
            raise ValueError("Expected the exact unbroken N=1 slice")
    dofs = {"scalars", "weyl", "vectors", "gravitinos"}
    if set(spectrum) != dofs or any(type(n) is not int or n < 0 for n in spectrum.values()):
        raise ValueError("Supply integer multiplicities of the 4D light fields")
    if 2+spectrum["scalars"]+2*(spectrum["vectors"]-spectrum["weyl"]-spectrum["gravitinos"]):
        raise ValueError("Light spectrum must close supersymmetry multiplets")
    wilson = {name: vacuum.gap_over_oscillator**(2*power) * (
               tree[name]+vacuum.gs**2*sum(row[name] for row in files.values()))
              for name,power in POWERS.items()}
    return {"wilson": {**wilson,"a3":0.0}, "spectrum":dict(spectrum), "scheme":scheme,
            "alpha_gauge":vacuum.gauge_alpha(), "lambda":vacuum.gn_oscillator_sq*
            vacuum.gap_over_oscillator**2}


def heterotic_tree_gauge_line(v):
    """Reference line at alpha=1/25, level one, with zero gauge threshold."""
    if not isfinite(v) or not 0 < v < 6.25:
        raise ValueError("Weak-coupling tree reference requires 0 < v < 6.25")
    return {"v":v,"gs":(4*v/25)**.5,"alpha_gauge":1/25,"gn_oscillator_sq":1/50,
            "oscillator_over_reduced_planck":(4*pi/25)**.5}


def heterotic_linear_threshold_line(t):
    """Track 15C's illustrative normalization and linear visible correction."""
    v = 3*t**3
    shift = 6*t
    if not isfinite(t) or t <= 1 or 25-shift <= v:
        raise ValueError("Expected t>1 on the weak-coupling linear-only line")
    gs = (v/(25-shift))**.5
    return {"t":t,"v":v,"gs":gs,"alpha_gauge":1/25,"inverse_alpha_coefficient":1.,
            "visible_delta_inverse_alpha":shift,"hidden_inverse_alpha":25-2*shift}
