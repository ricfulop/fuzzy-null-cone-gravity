"""Reachability controls (erratum 33) for the replica-exchange machinery of Track 23H.

Negative control: a deliberately mis-specified swap (the first of the four actions at the wrong coupling,
Omega_mid instead of Omega_a; pt.swap_logratio_misspecified) must be detected by two detailed-balance tests,
and the correct swap (pt.swap_logratio) must pass both.

* NC1 (exact). On stored configuration pairs (X_a, X_b) of adjacent slots, the detailed-balance residual
      [log pi(x) + min(0, r(x -> y))] - [log pi(y) + min(0, r(y -> x))],   x = (X_a, X_b), y = (X_b, X_a),
  with pi the product of the two slots' phase-quenched weights computed by the OTHER implementation (sampler C's
  model for ladder A and vice versa). It vanishes to rounding for a correct swap.
* NC2 (statistical). For stationary pairs the swap log-ratio obeys the fluctuation theorem
  E[f(r)] = E[e^r f(-r)], hence T = <min(1, e^r)> - 2 P(r > 0) = 0. T is computed per edge on the recorded
  swap attempts (correct r) and on the shadow log-ratios recorded alongside them (mis-specified r), with a
  blocked jackknife error.

Positive control: the bottom (Omega = 4.2) slot of the SU(3) ladder must reproduce erratum 52's audited
Omega = 4.2 gate and traces, and the localization target, within 2 sigma (combined errors).
"""
from __future__ import annotations

import numpy as np

import kernels
import pt
import pt_analysis as PA

OTHER = {'A': 'C', 'C': 'A'}


def _convert(kind_from, kind_to, N, Om, X):
    if kind_from == kind_to:
        return X
    kf = kernels.KERNELS[kind_from](N, Om, 1.0, 1.0, None)
    kt = kernels.KERNELS[kind_to](N, Om, 1.0, 1.0, None)
    Xm = kf.mats(X)
    if kind_to == 'A':
        return kt.m.from_mats(Xm)
    return kt.m.coords(Xm)


def nc1(data, kind, N, omegas, pairs_per_edge=12, seed=0):
    rng = np.random.default_rng(seed)
    K = len(omegas)
    ker = [kernels.KERNELS[kind](N, o, 1.0, 1.0, None) for o in omegas]
    sh = [kernels.KERNELS[kind](N, 0.5 * (omegas[k] + omegas[k + 1]), 1.0, 1.0, None) for k in range(K - 1)]
    ind = [kernels.KERNELS[OTHER[kind]](N, o, 1.0, 1.0, None) for o in omegas]
    cX = data['c_X']
    worst_ok, worst_bad = 0.0, 0.0
    rows = []
    for k in range(K - 1):
        idx = rng.choice(cX.shape[0], size=min(pairs_per_edge, cX.shape[0]), replace=False)
        for i in idx:
            Xa = cX[i, k].astype(float)
            Xb = cX[i, k + 1].astype(float)
            a, b, s = ker[k], ker[k + 1], sh[k]
            Ya = _convert(kind, OTHER[kind], N, omegas[k], Xa)
            Yb = _convert(kind, OTHER[kind], N, omegas[k], Xb)
            lpx = -(ind[k].S_eff(Ya) + ind[k + 1].S_eff(Yb))
            lpy = -(ind[k].S_eff(Yb) + ind[k + 1].S_eff(Ya))
            # correct swap
            r_xy = pt.swap_logratio(a.S_eff(Xa), b.S_eff(Xb), a.S_eff(Xb), b.S_eff(Xa))
            r_yx = pt.swap_logratio(a.S_eff(Xb), b.S_eff(Xa), a.S_eff(Xa), b.S_eff(Xb))
            res_ok = (lpx + min(0.0, r_xy)) - (lpy + min(0.0, r_yx))
            # mis-specified swap
            rb_xy = pt.swap_logratio_misspecified(a, s, b, Xa, Xb)
            rb_yx = pt.swap_logratio_misspecified(a, s, b, Xb, Xa)
            res_bad = (lpx + min(0.0, rb_xy)) - (lpy + min(0.0, rb_yx))
            worst_ok = max(worst_ok, abs(res_ok))
            worst_bad = max(worst_bad, abs(res_bad))
            rows.append({'edge': k, 'conf_index': int(i), 'r': r_xy, 'residual_correct': res_ok, 'residual_bad': res_bad})
    return {'max_residual_correct': worst_ok, 'max_residual_bad': worst_bad, 'n_pairs': len(rows), 'rows': rows}


def nc2(data, burn_sweep):
    ok = PA.swap_stats(data, burn_sweep, 'swap_r')
    bad = PA.swap_stats(data, burn_sweep, 'swap_rbad')
    return {'correct': ok, 'bad': bad,
            'max_abs_z_correct': max(abs(e['T_z']) for e in ok if 'T_z' in e),
            'max_abs_z_bad': max(abs(e['T_z']) for e in bad if 'T_z' in e),
            'edges_detected_bad': int(sum(1 for e in bad if 'T_z' in e and abs(e['T_z']) > 4.0))}


def positive_control(est, ref, target):
    """est: pt_analysis.estimate of the Omega = 4.2 slot; ref: erratum 52 {'gate','X3','X10'} -> (v, e)."""
    z = {}
    for name in ('gate', 'X3', 'X10'):
        z[name] = PA.zscore(est[name]['value'], est[name]['error'], ref[name][0], ref[name][1])
    z['target'] = (est['gate']['value'] - target) / est['gate']['error']
    return z
