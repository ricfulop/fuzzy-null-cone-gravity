"""Task P1: constant Pfaffian phase of the own type-I Majorana fermion matrix at SU(2), SU(3), SU(4).

For each group, n_configs random configurations x (Gaussian entries with a per-configuration scale
drawn log-uniformly from [0.05, 20], so that both the mass-dominated and the commutator-dominated
regimes are sampled, plus near-commuting configurations).  For each configuration:
  * Pf of the own 4F x 4F Majorana matrix M = -(C Gamma^I) (x) X_I + 2 Omega C (x) 1 (Parlett-Reid);
  * phase arg(Pf), |Pf|^2 / det(H^dag H + 4 Omega^2) (Martina Eq. (B.6)) and the uniform floor
    |Pf| >= (2 |Omega|)^{2F}, which follows from det(H^dag H + 4 Omega^2) >= (4 Omega^2)^{2F}.
Negative control: Omega -> i Omega (imaginary mass).  Then det(H^dag H - 4|Omega|^2) can vanish and the
same code must detect sign changes, showing the phase test has power.
"""
from __future__ import annotations

import json
import math
import sys
import time

import numpy as np

from d4_model import D4Model, pfaffian


def run_group(N, n_configs, omega, rng, control=False):
    m = D4Model(N, omega)
    F = m.F
    phases, ratio_dev, floor_ratio, signs, scales, logabs_list = [], [], [], [], [], []
    near_commuting = 0
    t0 = time.process_time()
    for t in range(n_configs):
        scale = math.exp(rng.uniform(math.log(0.05), math.log(20.0)))
        scales.append(scale)
        x = rng.normal(0.0, scale, size=(4, F))
        if t % 5 == 4:
            # near-commuting configuration: all X_I close to a common Cartan direction
            base = rng.normal(0.0, scale, size=F)
            x = np.outer(rng.normal(size=4), base) + 1e-3 * scale * rng.normal(size=(4, F))
            near_commuting += 1
        if control:
            M = m.majorana_matrix(x, omega=1j * omega)
        else:
            M = m.majorana_matrix(x)
        pf = pfaffian(M)
        A = m.A_matrix(x) if not control else (m.H_matrix(x).conj().T @ m.H_matrix(x)
                                               - 4.0 * omega ** 2 * np.eye(2 * F))
        ev = np.linalg.eigvalsh(A)                      # Hermitian: robust log|det| (avoids LAPACK FP flags)
        logdet = float(np.sum(np.log(np.abs(ev))))
        logabs = math.log(abs(pf)) if pf != 0 else -math.inf
        phases.append(float(np.angle(pf)))
        logabs_list.append(logabs)
        if not control:
            ratio_dev.append(abs(2.0 * logabs - logdet))
            floor_ratio.append(logabs - 2 * F * math.log(2.0 * omega))
        signs.append(float(np.sign(pf.real)))
    cpu = time.process_time() - t0
    phases = np.array(phases)
    out = {
        "N": N,
        "F": F,
        "matrix_size": 4 * F,
        "n_configs": n_configs,
        "near_commuting_configs": near_commuting,
        "omega": omega,
        "phase_min": float(phases.min()),
        "phase_max": float(phases.max()),
        "phase_spread_rad": float(phases.max() - phases.min()),
        "n_negative_real_part": int(np.sum(np.array(signs) < 0)),
        "n_positive_real_part": int(np.sum(np.array(signs) > 0)),
        "cpu_seconds": cpu,
    }
    out["per_config"] = {"scale": scales, "phase": phases.tolist(), "sign_re_pf": signs,
                         "log_abs_pf": logabs_list if not control else None}
    if not control:
        out["per_config"]["log_pf_over_floor"] = floor_ratio
        out["max_abs_log_pf2_over_det"] = float(max(ratio_dev))
        out["min_log_pf_over_floor"] = float(min(floor_ratio))
        out["zero_crossings"] = 0 if min(floor_ratio) > 0 else -1
    else:
        # sign changes of Re Pf for the imaginary-mass control (the Pfaffian is real there up to a constant phase)
        out["control_sign_changes_detected"] = bool(out["n_negative_real_part"] > 0 and out["n_positive_real_part"] > 0)
    return out


def exact_su2_certificate():
    """Exact check at integer SU(2) points: Pf(M) computed by recursive expansion in Gaussian integers
    equals 16 W^2 (e1 + 2 W^2)^2 + 32 e3 with W = Omega = 1 and x = y / sqrt 2, y integer.
    With x = y / sqrt(2) the adjoint entries f.x = eps.y are integers."""
    from d4_model import GaussInt, pfaffian_exact
    rng = np.random.default_rng(20261203)
    m = D4Model(2, 1.0)
    gams, C = m.gams, m.C
    eps3 = np.zeros((3, 3, 3), dtype=int)
    eps3[0, 1, 2] = eps3[1, 2, 0] = eps3[2, 0, 1] = 1
    eps3[0, 2, 1] = eps3[2, 1, 0] = eps3[1, 0, 2] = -1
    checks = []
    for t in range(4):
        y = rng.integers(-3, 4, size=(4, 3))
        Xa = np.einsum("abc,ic->iab", eps3, y)               # integer adjoint matrices
        # M = -(C Gamma^I) (x) X_I + 2 C (x) 1 ; C Gamma^I has entries in {0, +-1, +-i}
        Mc = 2 * np.kron(C, np.eye(3))
        for I in range(4):
            Mc = Mc - np.kron(C @ gams[I], Xa[I])
        assert all(abs(v.real - round(v.real)) < 1e-12 and abs(v.imag - round(v.imag)) < 1e-12 for row in Mc for v in row)
        rows = [[GaussInt(round(v.real), round(v.imag)) for v in row] for row in Mc]
        pf = pfaffian_exact(rows)
        x = y / math.sqrt(2.0)
        G = x @ x.T                                             # (4,3) rows I: G_{IJ}; use colour Gram instead
        Gc = x.T @ x
        e1 = float(np.trace(Gc))
        e3 = float(np.linalg.det(Gc))
        # exact integer version: e1 = sum y^2 / 2, e3 = det(y^T y) / 8
        Yg = [[int(sum(int(y[I, a]) * int(y[I, b]) for I in range(4))) for b in range(3)] for a in range(3)]
        detY = (Yg[0][0] * (Yg[1][1] * Yg[2][2] - Yg[1][2] * Yg[2][1])
                - Yg[0][1] * (Yg[1][0] * Yg[2][2] - Yg[1][2] * Yg[2][0])
                + Yg[0][2] * (Yg[1][0] * Yg[2][1] - Yg[1][1] * Yg[2][0]))
        s = int(np.sum(y * y))
        # 16 (s/2 + 2)^2 + 32 det/8 = 4 (s + 4)^2 + 4 det
        closed = 4 * (s + 4) ** 2 + 4 * detY
        checks.append({"y": y.tolist(), "pf_exact_real": pf.a, "pf_exact_imag": pf.b,
                       "closed_form": closed, "match": bool(pf.a == closed and pf.b == 0),
                       "float_check": abs(16 * (e1 + 2) ** 2 + 32 * e3 - closed) < 1e-6 * closed})
        _ = G
    return checks


def main(n_configs=1200, omega=1.0, seed=16004):
    rng = np.random.default_rng(seed)
    res = {"groups": [], "controls": []}
    for N in (2, 3, 4):
        res["groups"].append(run_group(N, n_configs, omega, rng))
    for N in (2, 3):
        res["controls"].append(run_group(N, 200, omega, rng, control=True))
    res["exact_su2"] = exact_su2_certificate()
    res["pass"] = all(g["phase_spread_rad"] < 1e-9 and g["n_configs"] >= 1000 and g["zero_crossings"] == 0
                      and g["n_negative_real_part"] == 0 for g in res["groups"])
    return res


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 1200
    out = main(n)
    print(json.dumps(out, indent=1, allow_nan=False))
