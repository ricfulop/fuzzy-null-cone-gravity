"""Own check of the Pfaffian phase in SYM matrix integrals for D = 3, 4, 6, 10.

Route grading for a Wave 16 positive-measure pre-flight needs to know which reduced SYM models
have a real non-negative fermion weight. The Euclidean Weyl matrices are built from the normed
division algebras (R, C, H, O) exactly as the D = 10 case in ikkt_audit.py: Sigma^0 = i 1 and
D - 1 real symmetric (2k x 2k) Clifford matrices, k = D - 2. The fermion matrix
M = sum_mu Sigma^mu (x) F^mu is complex antisymmetric; we record Pf M / |Pf M| across random
SU(N) configurations. A constant phase means a sign-problem-free weight (after removing a
configuration-independent constant); a varying phase means a genuine sign/phase problem.
"""

from __future__ import annotations

import cmath
import math

import numpy as np

import ikkt_audit as ia
from audit_common import merge_section

QUAT = {(1, 2): (1, 3), (2, 3): (1, 1), (3, 1): (1, 2)}


def left_mult(k):
    """Integer left-multiplication matrices of the imaginary units of the k-dim division algebra."""
    if k == 1:
        return []
    if k == 2:
        return [np.array([[0, -1], [1, 0]], dtype=np.int64)]
    if k == 8:
        return ia.octonion_left()
    table = {}
    for (a, b), (s, c) in QUAT.items():
        table[(a, b)] = (s, c)
        table[(b, a)] = (-s, c)
    mats = []
    for i in range(1, 4):
        L = np.zeros((4, 4), dtype=np.int64)
        for j in range(4):
            if j == 0:
                sign, kk = 1, i
            elif j == i:
                sign, kk = -1, 0
            else:
                sign, kk = table[(i, j)]
            L[kk, j] = sign
        mats.append(L)
    return mats


def gammas(D):
    k = D - 2
    sig = left_mult(k) + [np.eye(k, dtype=np.int64)]
    zero = np.zeros((k, k), dtype=np.int64)
    gam = [np.block([[zero, s], [s.T, zero]]) for s in sig]
    gam.append(np.block([[np.eye(k, dtype=np.int64), zero], [zero, -np.eye(k, dtype=np.int64)]]))
    return gam


def clifford_ok(gam):
    n = gam[0].shape[0]
    for i, a in enumerate(gam):
        if np.any(a != a.T):
            return False
        for j, b in enumerate(gam):
            if np.any(a @ b + b @ a != 2 * np.eye(n, dtype=np.int64) * (i == j)):
                return False
    return True


def pf_phase_scan(D, N, samples, rng):
    gam = gammas(D)
    sig = [1j * np.eye(gam[0].shape[0])] + [g.astype(complex) for g in gam]
    basis = ia.integer_basis(N)
    phases, mags = [], []
    for _ in range(samples):
        coords = rng.normal(size=(D, N * N - 1))
        M = ia.fermion_matrix(sig, basis, coords)
        p = ia.pf_float(M)
        phases.append(cmath.phase(p))
        mags.append(abs(p))
    ph = np.asarray(phases)
    # spread of the phase on the circle after removing the first sample's phase
    rel = np.angle(np.exp(1j * (ph - ph[0])))
    return {"D": D, "N": N, "samples": samples, "clifford_ok": clifford_ok(gam),
            "max_abs_relative_phase": float(np.max(np.abs(rel))),
            "reference_phase_over_pi": float(ph[0] / math.pi),
            "fraction_phase_flips_mod_pi": float(np.mean(np.abs(np.abs(rel) - math.pi) < 1e-6)),
            "min_abs_pf": float(min(mags)), "max_abs_pf": float(max(mags))}


def run(samples=40, seed=20261202):
    rng = np.random.default_rng(seed)
    out = {}
    for D in (3, 4, 6, 10):
        for N in (2, 3, 4):
            if D == 10 and N == 4:
                samples_here = 8
            else:
                samples_here = samples
            r = pf_phase_scan(D, N, samples_here, rng)
            out[f"D{D}_SU{N}"] = r
            print(f"D={D} SU({N}) phase spread {r['max_abs_relative_phase']:.3e} "
                  f"flip fraction {r['fraction_phase_flips_mod_pi']:.2f}", flush=True)
    d4_const = all(out[f"D4_SU{N}"]["max_abs_relative_phase"] < 1e-8 for N in (2, 3, 4))
    d6_phase = out["D6_SU3"]["max_abs_relative_phase"] > 1e-3 or out["D6_SU4"]["max_abs_relative_phase"] > 1e-3
    out["summary"] = {"D4_constant_phase_all_N": bool(d4_const),
                      "D6_nonconstant_phase_N3_or_N4": bool(d6_phase),
                      "D10_SU4_nonconstant_phase": bool(out["D10_SU4"]["max_abs_relative_phase"] > 1e-3)}
    merge_section("pfaffian_dimension_scan", out)
    return out


if __name__ == "__main__":
    print(run()["summary"])
