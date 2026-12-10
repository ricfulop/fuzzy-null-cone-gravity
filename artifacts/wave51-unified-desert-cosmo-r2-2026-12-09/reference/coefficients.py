"""Exact weak-field coefficients from the proper-time series."""
from fractions import Fraction as Fr
import math


def _fact(n: int) -> int:
    return math.factorial(n)


def _ser_div(a: list[Fr], b: list[Fr], n: int) -> list[Fr]:
    out: list[Fr] = []
    for k in range(n):
        s = a[k] - sum((out[j] * b[k - j] for j in range(k)), Fr(0))
        out.append(s / b[0])
    return out


def euler_heisenberg_lagrangian_coefficients() -> dict[str, dict[str, Fr]]:
    """(F^2)^2 and (F Ftilde)^2 coefficients a1, a2 in units alpha^2/m^4, per unit N_c Q^4.

    Schwinger (1951) proper-time weak-field expansion.  Series in z = x^2 (x = e s a, y = e s b,
    a^2 - b^2 = B^2 - E^2 = F^2/2, a b = E.B = -F Ftilde/4):
      spinor: L = -(1/8 pi^2) int ds s^-3 e^{-m^2 s} [x coth x * y cot y - ...]
      scalar: L = +(1/16 pi^2) int ds s^-3 e^{-m^2 s} [(x / sinh x)(y / sin y) - ...]
    The quartic term is K' alpha^2/m^4 (C_u u^2 + C_v v^2) with K' = -2 (spinor), +1 (scalar),
    after e^4 = 16 pi^2 alpha^2 and int ds s e^{-m^2 s} = 1/m^4.
    """
    n = 3
    sinh_over_x = [Fr(1, _fact(2 * k + 1)) for k in range(n)]
    cosh = [Fr(1, _fact(2 * k)) for k in range(n)]
    sin_over_y = [Fr((-1) ** k, _fact(2 * k + 1)) for k in range(n)]
    cos = [Fr((-1) ** k, _fact(2 * k)) for k in range(n)]
    one = [Fr(1)] + [Fr(0)] * (n - 1)
    series = {
        "dirac": (_ser_div(cosh, sinh_over_x, n), _ser_div(cos, sin_over_y, n), Fr(-2)),
        "complex_scalar": (_ser_div(one, sinh_over_x, n), _ser_div(one, sin_over_y, n), Fr(1)),
    }
    out: dict[str, dict[str, Fr]] = {}
    for name, (p, q, kprime) in series.items():
        if p[0] != 1 or q[0] != 1 or p[2] != q[2]:
            raise ArithmeticError("Inconsistent proper-time series")
        c_u = p[2]
        c_v = 2 * p[2] + p[1] * q[1]
        out[name] = {"a1": kprime * c_u / 4, "a2": kprime * c_v / 16,
                     "series_p": [str(x) for x in p], "series_q": [str(x) for x in q]}
    return out


def literature_coefficients() -> dict[str, dict[str, Fr]]:
    """HMRV-convention g2, f2 (alpha^2/m^4 per N_c Q^4) and beta (alpha/(pi m^2) per N_c Q^2).

    g2 = 8 (a1 + a2), f2 = 8 (a1 - a2): the repository's audited HMRV map (wave25 A1b-1 eh_map,
    recorded in wave25_a_hgamma_dispersive/results/beta_g2_handoff_v2.json; equivalently
    alpha1 = (g2 + f2)/16, alpha2 = (g2 - f2)/16).
    beta: coefficient of R_mnrs F^mn F^rs in HMRV 2203.08164 Eq. (1.1), Lorentzian (-,+,+,+) MTW:
      Dirac  BDS08 0812.4849 Eq. (1.6): 2 e^2 / (180 (4 pi)^2 m^2) = + alpha/(360 pi m^2)
      scalar BDS08 Eq. (5.5):          -(1/180) e^2/(16 pi^2 m^2)   = - alpha/(720 pi m^2)
    with the sign fixed by the X-A1b audit (MAJOR-SIGN-01) and Erratum E1 (handoff v2).
    """
    eh = euler_heisenberg_lagrangian_coefficients()
    beta = {"dirac": Fr(2, 180) * Fr(4, 16), "complex_scalar": Fr(-1, 180) * Fr(4, 16)}
    out: dict[str, dict[str, Fr]] = {}
    for sp in ("dirac", "complex_scalar"):
        a1, a2 = eh[sp]["a1"], eh[sp]["a2"]
        out[sp] = {"a1": a1, "a2": a2, "g2": 8 * (a1 + a2), "f2": 8 * (a1 - a2), "beta": beta[sp]}
    for sp in ("real_scalar", "weyl_fermion"):  # electrically neutral in both W47 spectra
        out[sp] = {"a1": Fr(0), "a2": Fr(0), "g2": Fr(0), "f2": Fr(0), "beta": Fr(0)}
    return out
