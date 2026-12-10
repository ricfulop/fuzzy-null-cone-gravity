"""Independent two-loop pure-gauge screening of the threshold grid.

Gauge/Yukawa terms are checked separately at eight archived phase snapshots.
The shooting sweep keeps the gauge-gauge terms and omits gauge-Yukawa terms.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import json
from math import exp, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root

C_A = (0, 2, 3)
SM_FERMIONS = (
    (3, 2, F(1, 6), 3), (3, 1, F(2, 3), 3), (3, 1, F(1, 3), 3),
    (1, 2, F(1, 2), 3), (1, 1, F(1), 3),
)
SM_SCALARS = ((1, 2, F(1, 2), 1),)
PHASES = {
    "SM": (0, 0, 0), "SM_S": (0, 0, 0), "SM_S_Phi1": (0, 0, 1),
    "SM_S_2D": (2, 0, 0), "SM_S_2D_Phi1": (2, 0, 1),
    "SM_S_2D_Phi1_Phi2": (2, 0, 2), "SM_S_2D_2Q_Phi1_Phi2": (2, 2, 2),
    "FULL_UV": (2, 2, 2),
}


@lru_cache(maxsize=None)
def coefficients(nd, nq, nphi):
    b = [-F(11, 3) * ca for ca in C_A]
    matrix = [[-F(34, 3) * ca**2 if i == j else F(0) for j in range(3)]
              for i, ca in enumerate(C_A)]
    fields = [(*r, False) for r in SM_FERMIONS]
    fields += [(3, 1, F(1, 3), 2*nd, False), (3, 2, F(1, 6), 2*nq, False)]
    fields += [(*r, True) for r in SM_SCALARS] + [(1, 2, F(1, 2), nphi, True)]
    for nc, nw, charge, copies, scalar in fields:
        casimir = (F(3, 5) * charge**2, F(3, 4) if nw == 2 else 0,
                   F(4, 3) if nc == 3 else 0)
        for i, adj_dim in enumerate((1, 3, 8)):
            index = casimir[i] * F(nc * nw * copies, adj_dim)
            b[i] += index * (F(1, 3) if scalar else F(2, 3))
            matrix[i][i] += index * C_A[i] * (F(2, 3) if scalar else F(10, 3))
            for j, c_j in enumerate(casimir):
                matrix[i][j] += index * c_j * (4 if scalar else 2)
    return b, matrix


@lru_cache(maxsize=None)
def numeric(phase):
    b, matrix = coefficients(*phase)
    return np.asarray(b, float), np.asarray(matrix, float)


def evolve(start, stop, inverse, phase):
    b, matrix = numeric(phase)
    return solve_ivp(
        lambda _t, y: -(b + matrix @ (1 / y) / (4 * pi)) / (2 * pi),
        (start, stop), inverse, method="DOP853", rtol=2e-10, atol=2e-11, dense_output=True,
    ).sol


def shoot(kt, ks, ratio):
    mt = 172.57 + 0.29 * kt
    das = (0.1180 + 0.0009 * ks - 0.1184) / 0.0007
    g3 = 1.1666 + 0.00314 * das - 0.00046 * (mt - 173.34)
    inv = np.array([127.95 * (1 - 0.23122) * 3/5, 127.95 * 0.23122, 1 / (0.118 + 0.0009 * ks)])
    initial = evolve(log(91.1876), log(mt), inv, (0, 0, 0))(log(mt))
    initial[2] = 4 * pi / g3**2

    def crossing(log_md, log_mu):
        thresholds = sorted(((log_md, (2, 0, 0)), (log_md+log(ratio), (0, 2, 0)),
                             (log(2e8), (0, 0, 1)), (log(8e8), (0, 0, 1))))
        t = log(mt)
        state = initial
        phase = (0, 0, 0)
        for end, addition in thresholds:
            if end > t:
                state = evolve(t, end, state, phase)(end)
                t = end
            phase = tuple(a+b for a, b in zip(phase, addition, strict=True))
        final = evolve(t, log_mu, state, phase)(log_mu)
        return (float(final[0] - final[2]), float(final[0] - final[1]))

    initial_guess = (log(2.3e8 if ratio == 12 else 1e10), log(1.5e16))
    solution = root(lambda p: crossing(*p), initial_guess, tol=1e-10)
    md, log_mu = solution.x
    mismatch = max(map(abs, crossing(md, log_mu)))
    if mismatch > 1e-8:
        raise RuntimeError(f"Gauge shooting residual {mismatch:g}")
    mu = exp(log_mu)
    return {"M_D_GeV": exp(md), "M_U_GeV": mu, "inverse_alpha_mismatch": mismatch,
            "passes_M_U_only": 1.11e16 < mu < 3.989027e16}


def grid():
    result = {"scope": "two-loop gauge-gauge terms only", "grids": {}}
    for label, extent, ratio in (("3", 3, 12), ("1_control", 1, 1)):
        rows = []
        for kt, ks in product(range(-extent, extent+1), repeat=2):
            match = shoot(kt, ks, ratio)
            rows.extend({"offsets": [kt, ks, kh], **match} for kh in range(-extent, extent+1))
        result["grids"][label] = rows
    result["grids"]["2"] = [row for row in result["grids"]["3"] if max(map(abs, row["offsets"])) <= 2]
    return result


def sprint():
    import socket
    from base64 import b64encode
    from hashlib import sha256
    from zlib import compress

    print("HOST", socket.gethostname(), flush=True)
    print("SCREENING_START", flush=True)
    payload = json.dumps(grid(), sort_keys=True, separators=(",", ":")).encode()
    print("SCREENING_PAYLOAD", sha256(payload).hexdigest(), b64encode(compress(payload)).decode(), flush=True)
    print("SCREENING_DONE 495", flush=True)


if __name__ == "__main__":
    sprint()
