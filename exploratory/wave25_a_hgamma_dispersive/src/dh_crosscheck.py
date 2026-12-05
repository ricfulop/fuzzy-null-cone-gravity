"""Unit A1b-2: cross-source check of the Drummond-Hathrell (W F F) coefficient beta.

All values are converted to the coefficient of the on-shell operator C_{mu nu rho sigma} F F
(= R_{mu nu rho sigma} F F up to Ricci terms that only shift F^4 contacts), in units of
alpha / (pi m^2), with alpha = e^2/(4 pi) (Heaviside-Lorentz).  Signs are convention dependent
(signature and Riemann sign); magnitudes and the fermion:scalar ratio are not.

Sources (read 2026-12-04):
  CR14  Cheung-Remmen 1407.7865 eq. (3.8): b3 = -q^2/(1440 pi^2 m^2) [fermion], +q^2/(2880 pi^2 m^2)
        [scalar], q = e (units 4 pi G = eps0 = 1; checked by a1 = q^4/(1440 pi^2 m^4) = alpha^2/(90 m^4)).
  DH80  Drummond-Hathrell (as tabulated in CR14 ref [13] and in the lane's SM input table
        6ee930f): c = 2/720 = 1/360 in units alpha/(pi m^2) for a Dirac fermion.
  HMRV  2203.08164 eqs. (3.59)-(3.61): beta = betahat alpha / M^2, betahat = -1/(180 pi) [QED],
        +1/(360 pi) [sQED], with M = 2m (the unit that reproduces their Table 3 g2, f2; unit A1b-1).
"""
from __future__ import annotations

from fractions import Fraction as Fr


def cr14():
    # b3 = coeff * q^2 / (pi^2 m^2), q^2 = e^2 = 4 pi alpha  ->  coeff * 4 * alpha/(pi m^2)
    return {"fermion": Fr(-1, 1440) * 4, "scalar": Fr(1, 2880) * 4}


def dh80_fermion_magnitude():
    return Fr(2, 720)


def hmrv(M_over_m=2):
    # beta = betahat alpha/M^2 = betahat/(M/m)^2 alpha/m^2 ; betahat = k/pi -> k/(M/m)^2 alpha/(pi m^2)
    return {"fermion": Fr(-1, 180) / M_over_m ** 2, "scalar": Fr(1, 360) / M_over_m ** 2}


def build():
    c, h2, h1 = cr14(), hmrv(2), hmrv(1)
    return {
        "units": "alpha/(pi m^2), coefficient of C_{mu nu rho sigma}F^{mu nu}F^{rho sigma}",
        "cr14": {k: str(v) for k, v in c.items()},
        "dh80_fermion_abs": str(dh80_fermion_magnitude()),
        "hmrv_M_eq_2m": {k: str(v) for k, v in h2.items()},
        "hmrv_M_eq_m": {k: str(v) for k, v in h1.items()},
        "ratio_hmrv_2m_over_cr14": {k: str(h2[k] / c[k]) for k in c},
        "ratio_hmrv_m_over_cr14": {k: str(h1[k] / c[k]) for k in c},
        "M_over_m_squared_needed_for_agreement": str(h1["fermion"] / c["fermion"]),
        "fermion_over_scalar": {"cr14": str(c["fermion"] / c["scalar"]), "hmrv": str(h2["fermion"] / h2["scalar"])},
        "verdict": "FLAG: HMRV betahat is a factor 2 below DH/CR14 in the M = 2m unit that fixes g2, f2 "
                   "(factor 2 above if M = m); no single M reconciles beta with g2. Ratio fermion:scalar = -2 agrees.",
    }
