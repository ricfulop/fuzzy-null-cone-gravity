"""Differentiated multichannel scattering and dressing stress cases."""
import numpy as np
from scipy.linalg import expm


SX = np.array([[0, 1], [1, 0]])
SZ = np.diag([1, -1])
I = np.eye(2)


def mul(*factors):
    value, deriv = factors[0]
    for right, d_right in factors[1:]:
        deriv = deriv @ right + value @ d_right
        value = value @ right
    return value, deriv


def dagger(pair):
    return tuple(matrix.conj().T for matrix in pair)


def evolution(e, h):
    value = expm(1j * e * h)
    return value, 1j * h @ value


def factor(e, center, width, p):
    z = e - center
    a = width / 2
    f = (z - 1j * a) / (z + 1j * a)
    return I + (f - 1) * p, 2j * a / (z + 1j * a)**2 * p


def dark(e, width, signed):
    # Three overlapping resonances with nonorthogonal projectors.
    p1, p2, p3 = ((I + sz) / 2 for sz in (SZ, SX, .6 * SX - .8 * SZ))
    p = (p1, p2, p3)
    factors = [factor(e, c, width * scale, proj)
               for c, scale, proj in zip((-.08, .03, .14), (1., 1.6, .7), p)]
    # The signed family uses unitary moving basis conjugations. Its
    # generators need not be positive; it is an algebraic stress control.
    if signed:
        for i, (pauli, rate) in enumerate(zip((SX, SZ, .6*SX+.8*SZ), (11., -7., 5.))):
            rotation = evolution(e, rate * pauli)
            factors[i] = mul(rotation, factors[i], dagger(rotation))
    else:
        factors.insert(1, evolution(e, .35 * (I + SX)))
        factors.insert(3, evolution(e, .6 * (I + SZ)))
    return mul(*factors)


def mix(e, strength, rates):
    angle = np.array([.8, .52]) * strength + e * rates
    c, s = np.diag(np.cos(angle)), np.diag(np.sin(angle))
    dc, ds = -s * rates, c * rates
    return np.block([[c, 1j*s], [1j*s, c]]), np.block([[dc, 1j*ds], [1j*ds, dc]])


def model(e, strength, width, family):
    rates = {
        "causal": (np.zeros(2), [.08, .2, .01, .02]),
        "signed_base": (np.array([.6, -1.1]), [-.31, .25, -2.7, -.06]),
        "weak_dark_dressing": (np.array([.15, -.3]), [.05, .13, -6., -.03]),
        "moving_basis": (np.zeros(2), [.08, .2, .01, .02]),
    }
    mixing_rates, delays = rates[family]
    s = mul(mix(e, strength, mixing_rates), evolution(e, np.diag(delays)))
    u, du = dark(e, 12 * width if family == "weak_dark_dressing" else width,
                 family == "moving_basis")
    zero = np.zeros_like(I)
    return s, (np.block([[I, zero], [zero, u]]), np.block([[zero, zero], [zero, du]]))


def q(pair):
    value, deriv = pair
    result = -1j * value.conj().T @ deriv
    return (result + result.conj().T) / 2


def smallest(a):
    return float(np.linalg.eigvalsh(a)[0])


def scan():
    rows = []
    for family in ("causal", "signed_base", "weak_dark_dressing", "moving_basis"):
        for strength in (.25, 1, 1.55):
            for width in (.04, .2, 1.):
                for e in (-.08, .03, .14):
                    s, w = model(e, strength, width, family)
                    left, both = mul(w, s), mul(w, s, dagger(w))
                    qs, qw = q(s), q(w)
                    rotated = s[0].conj().T @ qw @ s[0]
                    ql, qc = q(left), q(both)
                    target_left = qs + rotated
                    target_both = w[0] @ (qs + rotated - qw) @ w[0].conj().T
                    error = max(np.linalg.norm(ql - target_left), np.linalg.norm(qc - target_both),
                                np.linalg.norm(ql[:2, :2] - qc[:2, :2]))
                    h = 5e-6
                    def combined(at):
                        a, b = model(at, strength, width, family)
                        return mul(b, a)[0], mul(b, a, dagger(b))[0]
                    stencil = (np.array(combined(e - 2*h)) - 8*np.array(combined(e - h))
                               + 8*np.array(combined(e + h)) - np.array(combined(e + 2*h))) / (12*h)
                    fd = max(np.linalg.norm(q((pair[0], d)) - exact)
                             for pair, d, exact in zip((left, both), stencil, (ql, qc)))
                    unit = max(np.linalg.norm(x[0].conj().T @ x[0] - np.eye(4))
                               for x in (s, w, left, both))
                    rows.append({
                        "family": family, "mixing": strength, "width": width, "energy": e,
                        "bare_projected": smallest(qs[:2, :2]), "bare_full": smallest(qs),
                        "dressed_projected": smallest(ql[:2, :2]), "one_sided": smallest(ql),
                        "two_sided": smallest(qc), "dark_generator": smallest(qw[2:, 2:]),
                        "projected_shift": smallest(rotated[:2, :2]),
                        "norm": float(np.linalg.norm(s[0][:2, :2], ord=2)),
                        "composition_error": float(error), "unitarity_error": float(unit),
                        "derivative_error": float(fd),
                    })
    minima = {k: min(row[k] for row in rows) for k in ("bare_projected", "one_sided", "two_sided")}
    minima["positive_generator_shift"] = min(row["projected_shift"] for row in rows
                                               if row["family"] != "moving_basis")
    return {
        "rows": rows, "stress": minima,
        "ews_composition_error": max(row["composition_error"] for row in rows),
        "ews_unitarity_error": max(row["unitarity_error"] for row in rows),
        "ews_max_elastic_norm": max(row["norm"] for row in rows),
        "derivative_error": max(row["derivative_error"] for row in rows),
    }
