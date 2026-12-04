#!/usr/bin/env python3
"""Probe 1b: is the exact SU(2) reference complex, and does Gate 5a's real-part match discriminate?

Convention (fixed end to end, this audit's own):
  Z = int d^30 x  Pf(M(x)) exp(-S_b(x)),   <O> = Z^-1 int d^30 x  O Pf(M) exp(-S_b),
  S_b = -(N/4) sum_{mu != nu} c_{mu nu} Tr[X_mu, X_nu]^2 + (N/2) m^2 sum_mu Tr X_mu^2,
  c_ij = 1 - i (space-space), c_0i = c_i0 = 1 + i, m^2 = 1, N = 2, O = Tr X_0^2 / N.
  Since exp(-S_b) = exp(+i S_L) * exp(-S_damp) with the Lorentzian Yang-Mills action
  S_L = -(N/4) Tr[X_mu,X_nu][X^mu,X^nu] (metric -+...+), this is the e^{+iS} convention with
  a Euclidean-type damping. M = sum_mu s_mu (x) ad(X_mu) is real for real X, so flipping to
  e^{-iS} complex-conjugates <O>; that is checked below.
For SU(2) Pf = c det(G_s - t t^T)^4 (checked numerically in p1). The O(9) x SO(3) reduction gives
ordered spatial Gram eigenvalues with weight (prod g)^{2.5} |Vandermonde|, and the three time
components are integrated exactly through Gaussian moments (MGF power series).

Computed here, by deterministic quadrature (no Monte Carlo noise):
  * the exact complex reference on the real spatial contour and on the tilted spatial contour
    (Cauchy: must agree), and with the opposite e^{iS} sign (must be the complex conjugate);
  * four estimators that drop the phase, on the real and on the Gate 5a tilted contour
    (spatial rows e^{i pi/16}, time row e^{-3 i pi/16}):
      ppq: |spatial weight x time-integrated factor| as weight (residual phase dropped);
      pq:  full phase quench, |Pf exp(-S_b) Jacobian| as weight, observable kept.
Then the audited estimators (tilted_17 spectral rule, HMC arms) are scored jointly on Re and Im.

No audited module is imported; only this folder's p1 helpers (own code) are reused.
Usage: python3 p1b_complex_reference.py   (writes p1b_complex_reference.json, about 1-2 min)
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent
OUT = HERE / "p1b_complex_reference.json"
PH_S = np.exp(1j * np.pi / 16)       # Gate 5a spatial row phase
PH_T = np.exp(-3j * np.pi / 16)      # Gate 5a time row phase


def gauss_moments(alpha, beta, jmax=4):
    """E[W^j], E[T W^j] (j <= jmax) for W = sum a_k z_k^2, T = sum b_k z_k^2, z_k iid N(0,1); analytic in a, b."""
    L = [None] + [sum((2 * a) ** n / (2 * n) for a in alpha) for n in range(1, jmax + 1)]
    M = [np.ones_like(alpha[0])]
    for n in range(1, jmax + 1):
        M.append(sum(m * L[m] * M[n - m] for m in range(1, n + 1)) / n)
    Q = [sum(b * (2 * a) ** n for a, b in zip(alpha, beta)) for n in range(jmax + 1)]
    MQ = [sum(M[i] * Q[n - i] for i in range(n + 1)) for n in range(jmax + 1)]
    EW = [math.factorial(j) * M[j] for j in range(jmax + 1)]
    ETW = [math.factorial(j) * MQ[j] for j in range(jmax + 1)]
    return EW, ETW


def slice_terms(lam, W, phs, sgn, mode):
    """One v1-slice of the ordered-eigenvalue quadrature. lam = (a, b, c) real, a >= b >= c > 0.

    phs: spatial contour phase (G = phs^2 * lam); the time contour is fixed by the mode.
    sgn: +1 for the e^{+iS} convention (c = 1 - i, 1 + i), -1 for its conjugate.
    Returns (D, N) partial sums; constant contour Jacobian phases are omitted (they cancel in N/D,
    and have modulus one in the phase-quenched weights).
    """
    a, b, c = lam
    lr = [a, b, c]
    g = [phs ** 2 * x for x in lr]
    tr = g[0] + g[1] + g[2]
    e2 = g[0] * g[1] + g[0] * g[2] + g[1] * g[2]
    vdm_abs = (a - b) * (a - c) * (b - c)
    css, cts = 1 - sgn * 1j, 1 + sgn * 1j
    p = [1 + 2 * cts * (tr - gk) for gk in g]
    log_spatial = 6.5 * np.log(a * b * c) - css * 2 * e2 - tr       # modulus part of prod g^{6.5} up to a constant phase
    ok = c > 0
    if mode in ("exact", "ppq"):
        with np.errstate(divide="ignore", invalid="ignore"):
            alpha = [1 / (2 * pk * gk) for pk, gk in zip(p, g)]
        beta = [1 / (2 * pk) for pk in p]
        EW, ETW = gauss_moments(alpha, beta)
        den_t = sum(math.comb(4, j) * (-1) ** j * EW[j] for j in range(5))
        num_t = sum(math.comb(4, j) * (-1) ** j * ETW[j] for j in range(5))
        base = np.exp(log_spatial) * vdm_abs * p[0] ** -0.5 * p[1] ** -0.5 * p[2] ** -0.5
        base = np.where(ok, base, 0)
        wD = np.where(ok, base * den_t, 0)
        if mode == "exact":
            return np.sum(W * wD), np.sum(W * np.where(ok, base * num_t, 0)) / 2
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = np.where(ok, num_t / den_t, 0)
        aw = np.abs(wD)
        return np.sum(W * aw), np.sum(W * aw * ratio) / 2
    # full phase quench: time row on its own contour phase pht, weight |...|
    pht = 1.0 if phs == 1.0 else PH_T
    r = [(pk * pht ** 2).real for pk in p]                             # |exp(-p t^2)| = exp(-r tau^2)
    kappa = [pht ** 2 / gk for gk in g]                                # t^2/g = kappa tau^2
    beta = [1 / (2 * rk) for rk in r]
    spatial_abs = np.exp(log_spatial.real) * vdm_abs * r[0] ** -0.5 * r[1] ** -0.5 * r[2] ** -0.5
    if phs == 1.0:     # kappa real: |1 - W|^4 = (1 - W)^4
        alpha = [kk.real / (2 * rk) for kk, rk in zip(kappa, r)]
        EW, ETW = gauss_moments(alpha, beta)
        den_t = sum(math.comb(4, j) * (-1) ** j * EW[j] for j in range(5))
        num_t = sum(math.comb(4, j) * (-1) ** j * ETW[j] for j in range(5))
        obs_phase = 1.0
    else:              # Gate 5a tilt: kappa = -i / lam exactly, so |1 + i W|^4 = (1 + W^2)^2
        assert all(np.allclose(kk[ok] * lk[ok], -1j) for kk, lk in zip(kappa, lr))
        alpha = [1 / (lk * 2 * rk) for lk, rk in zip(lr, r)]
        EW, ETW = gauss_moments(alpha, beta)
        den_t = EW[0] + 2 * EW[2] + EW[4]
        num_t = ETW[0] + 2 * ETW[2] + ETW[4]
        obs_phase = pht ** 2                                           # O = t.t/2 = pht^2 tau.tau/2
    w = np.where(ok, spatial_abs * den_t, 0)
    n = np.where(ok, spatial_abs * num_t, 0) * obs_phase
    return np.sum(W * w), np.sum(W * n) / 2


def quadrature(order, vmax, phs=1.0, sgn=1, mode="exact"):
    x, w = roots_legendre(order)
    v = (x + 1) * vmax / 2
    wv = w * vmax / 2
    D, N = 0j, 0j
    for i in range(order):
        v2, v3 = np.meshgrid(v, v, indexing="ij")
        v1 = np.full_like(v2, v[i])
        W = wv[i] * np.outer(wv, wv) * 8 * v1 * v2 * v3
        c = v1 ** 2; b = c + v2 ** 2; a = b + v3 ** 2
        d_, n_ = slice_terms((a, b, c), W, phs, sgn, mode)
        D += d_; N += n_
    return complex(N / D)


def gh_check(nchk=4, seed=5):
    """Validate the closed-form time moments of the phase-quenched tilted weight against brute tensor Gauss-Hermite."""
    from numpy.polynomial.hermite import hermgauss
    rng = np.random.default_rng(seed)
    xs, ws = hermgauss(12)
    T = np.array(np.meshgrid(xs, xs, xs, indexing="ij")).reshape(3, -1)
    Wt = np.prod(np.array(np.meshgrid(ws, ws, ws, indexing="ij")).reshape(3, -1), axis=0) / np.pi ** 1.5
    worst = 0.0
    for _ in range(nchk):
        lam = np.sort(rng.uniform(0.2, 2.0, 3))[::-1]
        g = PH_S ** 2 * lam
        p = 1 + 2 * (1 + 1j) * (g.sum() - g)
        r = (p * PH_T ** 2).real
        tau = T / np.sqrt(r)[:, None]
        t = PH_T * tau
        f = np.abs(1 - np.sum(t * t / g[:, None], axis=0)) ** 4
        d_bf = np.sum(Wt * f)
        n_bf = np.sum(Wt * f * np.sum(tau * tau, axis=0))
        EW, ETW = gauss_moments([1 / (lk * 2 * rk) for lk, rk in zip(lam, r)], [1 / (2 * rk) for rk in r])
        d_cf = EW[0] + 2 * EW[2] + EW[4]
        n_cf = ETW[0] + 2 * ETW[2] + ETW[4]
        worst = max(worst, abs(d_bf - d_cf) / abs(d_cf), abs(n_bf - n_cf) / abs(n_cf))
    return worst


def joint(re, im, se_re, se_im, ex):
    zr, zi = (re - ex.real) / se_re, (im - ex.imag) / se_im
    q = zr * zr + zi * zi
    return {"z_re": zr, "z_im": zi, "chi2_2dof_uncorrelated": q, "p_value": float(chi2.sf(q, 2))}


def main():
    res = {"probe": "P1b exact complex SU(2) reference and phase-dropping estimators", "imports_from_audited_code": 0,
           "convention": "Z = int Pf(M) exp(-S_b); c_ss = 1 - i, c_0s = 1 + i, m^2 = 1 (e^{+iS_L} with damping); "
                         "O = Tr X_0^2 / N; real spatial contour unless stated; time integrated exactly"}
    conv = {}
    for order, vmax in ((80, 4.0), (110, 4.0), (140, 4.6)):
        conv[f"{order}_{vmax}"] = quadrature(order, vmax)
    best = conv["140_4.6"]
    res["exact"] = {"re": best.real, "im": best.imag, "abs": abs(best), "arg_deg": math.degrees(math.atan2(best.imag, best.real)),
                    "im_over_re": best.imag / best.real,
                    "convergence": {k: [v.real, v.imag] for k, v in conv.items()},
                    "conv_spread_re": max(abs(v.real - best.real) for k, v in conv.items() if k != "80_4.0"),
                    "conv_spread_im": max(abs(v.imag - best.imag) for k, v in conv.items() if k != "80_4.0")}
    tilt = quadrature(110, 4.0, phs=PH_S)
    flip = quadrature(110, 4.0, sgn=-1)
    res["contour_independence_tilted_spatial_minus_real"] = [tilt.real - best.real, tilt.imag - best.imag]
    res["opposite_sign_convention"] = {"value": [flip.real, flip.imag],
                                       "minus_conjugate_of_exact": [flip.real - best.real, flip.imag + best.imag]}
    res["track15e_quoted"] = {"re": 0.0538362979, "im": -0.0401134226,
                              "minus_this_audit": [0.0538362979 - best.real, -0.0401134226 - best.imag],
                              "note": "15E figures quoted by the Track 15A lead; compared only after this computation"}
    res["gh_check_pq_tilted_time_moments_max_rel"] = gh_check()

    aud_se = 3.279150114382661e-05
    rows = {}
    for name, phs, mode in (("ppq_real_contour", 1.0, "ppq"), ("ppq_tilted_contour", PH_S, "ppq"),
                            ("pq_real_contour", 1.0, "pq"), ("pq_tilted_contour", PH_S, "pq")):
        v80 = quadrature(80, 4.0, phs=phs, mode=mode)
        v = quadrature(110, 4.0, phs=phs, mode=mode)
        rel = abs(v.real - best.real) / best.real
        rows[name] = {"re": v.real, "im": v.imag, "quad_change_80_to_110": abs(v - v80),
                      "re_minus_exact": v.real - best.real, "re_rel_err": rel,
                      "re_dev_in_audited_tilted17_se": (v.real - best.real) / aud_se,
                      "would_pass_audited_real_only_rule_at_tilted17_se": bool(rel <= 0.02 and abs(v.real - best.real) / aud_se < 1.5),
                      "would_pass_audited_real_only_rule_at_hmc030_se": bool(rel <= 0.02 and abs(v.real - best.real) / 0.008783507854634416 < 1.5)}
    res["phase_dropping_estimators"] = rows

    audited = {
        "tilted_17_spectral": (0.05383298053410646, -0.040122195426987105, 3.279150114382661e-05, 1.3590555810469806e-05),
        "real_17_spectral": (0.05411943558390487, -0.040127973110547756, 8.924587151824667e-05, 0.00017565471620633894),
        "hmc_su2_floor_0.16_block": (0.05225407758769507, -0.029762712927479652, 0.011036318571766427, 0.0078049636694220645),
        "hmc_su2_floor_0.16_whole_chain": (0.05225407758769507, -0.029762712927479652, 0.01051888625813217, 0.005171446775831016),
        "hmc_su2_floor_0.30_block": (0.05410610046373912, -0.034514584606147286, 0.008783507854634416, 0.008279352969800317),
        "hmc_su2_floor_0.30_whole_chain": (0.05410610046373912, -0.034514584606147286, 0.003194274078920277, 0.007007776935200543),
    }
    res["audited_estimators_joint_test"] = {k: dict(joint(*v, best), re=v[0], im=v[1], se_re=v[2], se_im=v[3])
                                            for k, v in audited.items()}
    t17 = audited["tilted_17_spectral"]
    res["tilted_17_complex_relative_error"] = abs(complex(t17[0], t17[1]) - best) / abs(best)
    res["audited_pass_rule"] = ("contours.py comparison(): relative = |re - target| / |target|, "
                                "delta_se = |re - target| / hypot(se_re, target_se); passes = relative <= 0.02 and delta_se < 1.5; "
                                "the imaginary part is not used. gate_5a.su2_independent_spectral_crosscheck = this flag for tilted_17.")
    OUT.write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")
    print(json.dumps({k: v for k, v in res.items() if k not in ("audited_estimators_joint_test",)}, indent=1))
    for k, v in res["audited_estimators_joint_test"].items():
        print(k, round(v["z_re"], 3), round(v["z_im"], 3), round(v["p_value"], 3))


if __name__ == "__main__":
    main()
