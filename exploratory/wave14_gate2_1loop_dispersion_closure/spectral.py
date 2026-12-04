"""Massless Einstein and minimally coupled matter cuts in four dimensions."""

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from math import factorial, fsum, log, pi

import numpy as np


@dataclass(frozen=True)
class Spectrum:
    scalars: int
    weyl: int
    vectors: int
    gravitinos: int = 0

    @property
    def matter_dofs(self):
        return self.scalars + 2*(self.weyl + self.vectors + self.gravitinos)

    @property
    def bose_minus_fermi(self):
        return 2 + self.scalars + 2*(self.vectors - self.weyl - self.gravitinos)


SPECTRA = {
    "GR": Spectrum(0, 0, 0),
    "SM": Spectrum(4, 45, 12),
    "MSSM": Spectrum(98, 61, 12),
    "MSSM_SUGRA": Spectrum(98, 61, 12, 1),
}


def beta_int(a, b):
    return Fraction(factorial(a-1)*factorial(b-1), factorial(a+b-1))


@lru_cache(maxsize=None)
def matter_weight(j, m):
    """Im a[J] / (G_N s)^2 for a real scalar, Weyl, vector or Majorana gravitino.

    m is twice the intermediate particle spin. The spinor phase is removed
    before projection. The real scalar pair has a symmetry factor of 1/2.
    """
    if not 0 <= m <= 3:
        raise ValueError("Expected twice the matter spin in 0..3")
    if j < 4:
        return Fraction(0)
    n = j-4
    a, b = 4-m, 4+m
    norm_sq = Fraction(factorial(j+4)*factorial(j-4), factorial(j+m)*factorial(j-m))
    moment = beta_int(b+n+1, a) + (-1)**n * beta_int(b, a+n+1)
    return norm_sq * moment**2 / (8 if m == 0 else 4)


def forward_matter_trace(m):
    """Exact sum of (2J+1) times the optical weight by Jacobi completeness."""
    if m not in (0, 1, 2):
        raise ValueError("Only spin zero, one-half and one have a finite forward trace")
    return beta_int(3+m, 3-m) / (8 if m == 0 else 4)


@lru_cache(maxsize=None)
def harmonic(n):
    return fsum(1/k for k in range(1, n+1))


def optical_cut(j, s, gn, resolution, spectrum):
    """Fixed-J cut in the endpoint phase scheme of Oller and Peláez, Sec. 2.

    All energies are in the same units, and s is an energy squared. The
    resolution is the finite soft scale in L=log(s/resolution**2). Each
    graviton entry gives (phase squared, interference, finite Born squared).
    The three terms are combined before applying unitarity.
    """
    if j < 0 or gn < 0 or s <= 0 or resolution <= 0:
        raise ValueError("Expected physical spin, energy and soft scale")
    phase = log(s / resolution**2)
    zero = (0.0, 0.0, 0.0)
    if j % 2 == 0:
        finite = -2*harmonic(j)
        same = tuple((gn*s)**2 * v/2 for v in (phase**2, 2*phase*finite, finite**2))
    else:
        same = zero
    if j >= 4:
        finite = -harmonic(j-4) - harmonic(j+4) + float((-1)**(j-4)*beta_int(8, j-3))
        opposite = tuple((gn*s)**2 * v/4 for v in (phase**2, 2*phase*finite, finite**2))
    else:
        opposite = zero
    counts = (spectrum.scalars, spectrum.weyl, spectrum.vectors, spectrum.gravitinos)
    matter = (gn*s)**2 * float(sum(n*matter_weight(j, m) for m, n in enumerate(counts) if n))
    rho0 = sum(same)
    rho4 = sum(opposite) + matter
    return {
        "rho_0": rho0, "rho_4": rho4, "rho_all_plus": 0.0, "rho_04": 0.0,
        "gr_same_phase_interference_finite": same,
        "gr_opposite_phase_interference_finite": opposite, "matter": matter,
    }


def stripped_mhv_parts(s, t, gn, resolution, spectrum):
    """Parts of the 1-loop MHV scalar amplitude divided by kinematic s^4 and 8πG_N.

    s joins equal helicities in the all-outgoing convention. This amplitude
    is analytic off the Landau cuts, with log(-s-i0) on the physical upper rim.
    Massless matter uses Dunbar–Norridge (3.3), (4.3), (4.6), and the
    graviton remainder uses the corrected Bern–Kosmopoulos–Zhiboedov (F35).
    """
    s = np.asarray(s, dtype=np.complex128)
    t = np.asarray(t, dtype=np.complex128)
    u = -s-t
    # Apply upper/lower boundary values via complex s and u. t is spacelike.
    rt = np.log(-t)
    ru = np.log(-u)
    pair_log = rt-ru
    box = pair_log**2 + pi**2
    p = t*u
    s2, s4 = s*s, s**4
    p2 = p*p

    # Rewrite symmetric polynomials in t+u=-s and t*u.
    hard_gr = (
        (4*s**6 - 10*p*s4 + 8*p2*s2 - p**3) * box/s**8
        + (t-u)*(261*s4 - 235*p*s2 + 30*p2)*pair_log/(30*s**7)
        + (1682*s4 - 1425*p*s2 + 180*p2)/(180*s**6)
    )
    # We keep the analytic Weinberg terms once, at the measurement scale.
    ls = np.log(-s / resolution**2)
    lt = rt - 2*log(resolution)
    lu = ru - 2*log(resolution)
    soft = 2*(s*lt*lu + t*ls*lu + u*ls*lt)/(s*t*u)

    scalar = (
        (t-u)*(s4 + 5*p*s2 + 30*p2)*pair_log/(30*s**7)
        + (2*s4 + 15*p*s2 + 180*p2)/(180*s**6)
        - p**3*box/s**8
    )
    # Fix the printed chiral-multiplet overall sign by the positive Weyl cut.
    susy1 = -(
        -(s2 + 12*p)/(24*s4)
        + p2*box/(2*s**6)
        - (t-u)*(s2 + 6*p)*pair_log/(12*s**5)
    )
    susy4 = ((t-u)*s*pair_log - p*box + s2)/(2*s4)
    susy6 = -box/(2*s2)
    matter = (
        spectrum.scalars*scalar/2
        + spectrum.weyl*(susy1-scalar)
        + spectrum.vectors*(susy4-4*susy1+scalar)
        + spectrum.gravitinos*(susy6-6*susy4+9*susy1-scalar)
    )
    factor = gn/(2*pi)
    return factor*soft, factor*hard_gr, factor*matter


def all_plus_coefficient(spectrum):
    """Coefficient of the rational all-outgoing ++++ amplitude in the optical-cut normalization."""
    return Fraction(-spectrum.bose_minus_fermi, 240)
