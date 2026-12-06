"""Complex-dimension-one analogue of the relative flat-bundle torsion (Kronecker's second limit
formula; Ray-Singer, Ann. Math. 98 (1973) 154).  Main probe B, question 1.

Flat torus E_tau, tau = i tau2, flat unitary line L_(u,v) with twisted Laplacian eigenvalues
proportional to |m + u + tau (n + v)|^2 / (A tau2).  Here v is the holonomy phase around the
SHORT cycle when tau2 >> 1 (it gaps the class at the short scale) and u the phase around the
LONG cycle (it shifts the light tower).

* For (u, v) not in Z^2, zeta(0) = 0, so det Delta_(u,v) does not depend on the area A:
  the analogue of F12-F13 (only the H^{0,0} norm, i.e. the untwisted zero mode, carries A).
* log det Delta_(u,v) = log|theta_1(u + tau v | tau) / eta(tau)|^2 - 2 pi tau2 v^2   (closed form)
                      = sum_n log|1 - exp(2 pi i s_n a_n)|^2 - 2 pi tau2 B_2(v)      (direct)
  with a_n = u + tau (n + v), s_n = sign(n + v), B_2(v) = v^2 - v + 1/6.
* Untwisted: log det' Delta_O = log(tau2 |eta|^4) + log A + const.
So R(u, v) = log det Delta_(u,v) - log det' Delta_O grows like 2 pi tau2 v (1 - v) for v != 0
(linear in the aspect ratio: no moduli-uniform bound) and like -log tau2 for v = 0.
"""
import cmath
from math import exp, log, pi, sin, sqrt


def log_abs_theta1(z, tau2, nmax=60):
    """theta_1(z|tau) = 2 sum_n (-1)^n q^((n+1/2)^2) sin((2n+1) pi z), q = e^{i pi tau}.
    Each term is combined in the exponent so that large Im z cannot overflow."""
    total = 0j
    for n in range(nmax):
        damp = -pi * tau2 * (n + 0.5) ** 2
        w = (2 * n + 1) * pi * z
        sin_term = (cmath.exp(damp + 1j * w) - cmath.exp(damp - 1j * w)) / 2j
        total += (-1) ** n * sin_term
    return log(abs(2 * total))


def log_abs_eta(tau2, nmax=200):
    return -pi * tau2 / 12 + sum(log(1 - exp(-2 * pi * tau2 * n)) for n in range(1, nmax))


def logdet_closed(u, v, tau2):
    z = complex(u, tau2 * v)
    return 2 * (log_abs_theta1(z, tau2) - log_abs_eta(tau2)) - 2 * pi * tau2 * v * v


def b2(v):
    return v * v - v + 1 / 6


def logdet_direct(u, v, tau2, nmax=60):
    total = 0.0
    for n in range(-nmax, nmax + 1):
        a = complex(u, tau2 * (n + v))
        x = n + v
        if x == 0:
            total += log(abs(2 * sin(pi * u)) ** 2)
            continue
        s = 1 if x > 0 else -1
        total += log(abs(1 - cmath.exp(2j * pi * s * a)) ** 2)
    return total - 2 * pi * tau2 * b2(v)


def logdet_untwisted(tau2):
    return log(tau2) + 4 * log_abs_eta(tau2)


def table(tau2_values=(1, 2, 5, 10, 20, 50)):
    rows = []
    for t2 in tau2_values:
        short = logdet_closed(0.0, 1 / 3, t2)
        long_ = logdet_closed(1 / 3, 0.0, t2)
        base = logdet_untwisted(t2)
        rows.append({
            "tau2": t2,
            "R_short_cycle_twist": short - base,
            "R_long_cycle_twist": long_ - base,
            "closed_minus_direct_short": short - logdet_direct(0.0, 1 / 3, t2),
            "closed_minus_direct_long": long_ - logdet_direct(1 / 3, 0.0, t2),
            "closed_minus_direct_generic": logdet_closed(0.2, 0.45, t2) - logdet_direct(0.2, 0.45, t2),
            "linear_prediction_short": 2 * pi * t2 * (1 / 3) * (2 / 3) - log(t2),
            "log_prediction_long": log(abs(2 * sin(pi / 3)) ** 2) - log(t2),
        })
    slope = (rows[-1]["R_short_cycle_twist"] - rows[-2]["R_short_cycle_twist"]
             + log(rows[-1]["tau2"]) - log(rows[-2]["tau2"])) / (rows[-1]["tau2"] - rows[-2]["tau2"])
    return {"rows": rows, "short_twist_slope_per_tau2": slope, "expected_slope": 4 * pi / 9,
            "max_route_mismatch": max(max(abs(r["closed_minus_direct_short"]),
                                          abs(r["closed_minus_direct_long"]),
                                          abs(r["closed_minus_direct_generic"])) for r in rows)}


def dkl_control():
    """DKL N=2 factor f(T2) = -ln(T2 |eta(i T2)|^4): modular invariance and asymptote (F10)."""
    def f(t2):
        return -(log(t2) + 4 * log_abs_eta(t2))
    return {"f": {str(t): f(t) for t in (0.5, 1, 2, 10)},
            "modular_pair_difference": f(0.5) - f(2.0),
            "asymptote_error_at_10": f(10.0) - (10 * pi / 3 - log(10.0))}


if __name__ == "__main__":
    import json
    print(json.dumps(table(), indent=1))
    print(dkl_control())
