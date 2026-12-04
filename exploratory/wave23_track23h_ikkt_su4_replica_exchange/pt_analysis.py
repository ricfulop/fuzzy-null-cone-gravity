"""Analysis of replica-exchange ladders (Track 23H): mobility, walkers, basins, estimators and errors.

Everything here is a pure function of the chunk files written by pt.py and of the basin-label files written
by labels.py. Conventions (design_gate.json):

* Observables per slot, phase-reweighted within the slot: <O> = <O cos theta> / <cos theta>, with the
  symmetrized per-matrix traces X3 = (1/3) sum_{i<=3} Tr X_i^2 and X10 = (1/7) sum_{p>=4} Tr X_p^2, and the
  gate G = X3 - X10 (the protected <Tr phi^2>).
* Errors: delete-one-block jackknife on the time series of one ladder at one slot. The block length b (in
  measurements) is the largest of 50, 20 tau_int (Gamma method, S = 1.5, on the gate, X3 and X10) and
  3 per-walker round-trip times; it is capped at n/10. The quoted error is max(err(b), err(2b)), the second
  only when at least 5 blocks of length 2b exist.
* Round trip: a walker that has been in the top slot, then in the bottom slot, arrives at the top slot again.
"""
from __future__ import annotations

import glob
import json
import math
import os

import numpy as np

import analysis as AN


def load_phase(run_dir, phase):
    files = sorted(glob.glob(os.path.join(run_dir, f'{phase}_c*.npz')))
    if not files:
        raise FileNotFoundError(f'no {phase} chunks in {run_dir}')
    parts = []
    metas = []
    for fn in files:
        with np.load(fn) as z:
            d = {k: z[k] for k in z.files if k != 'meta'}
            metas.append(json.loads(str(z['meta'])))
        parts.append(d)
    out = {}
    for k in parts[0]:
        out[k] = np.concatenate([p[k] for p in parts], axis=0)
    # sanity: contiguous sweeps
    sw = out['sweeps']
    if len(sw) and not np.array_equal(sw, np.arange(sw[0], sw[0] + len(sw))):
        raise ValueError('non-contiguous sweeps in ' + run_dir)
    out['metas'] = metas
    out['files'] = files
    return out


def cpu_of(data):
    return float(sum(m['cpu_seconds'] for m in data['metas']))


# ---------------------------------------------------------------------------------------------------
# walkers and round trips
# ---------------------------------------------------------------------------------------------------

def walker_slots(walker_at):
    """slot_of[t, w] from walker_at[t, k]."""
    n, K = walker_at.shape
    slot_of = np.empty_like(walker_at)
    rows = np.arange(n)[:, None]
    slot_of[rows, walker_at] = np.arange(K)[None, :]
    return slot_of


def round_trips(walker_at, sweeps=None):
    """Per-walker list of completion sweeps of top -> bottom -> top round trips, and one-way counts."""
    n, K = walker_at.shape
    slot_of = walker_slots(walker_at)
    sw = np.arange(n) if sweeps is None else np.asarray(sweeps)
    trips = {}
    down = {}
    up = {}
    for w in range(K):
        s = slot_of[:, w]
        last = None
        seen_top = False
        comp = []
        nd = nu = 0
        for t in range(n):
            if s[t] == K - 1:
                if last == 'bottom':
                    nu += 1
                    if seen_top:
                        comp.append(int(sw[t]))
                seen_top = True
                last = 'top'
            elif s[t] == 0:
                if last == 'top':
                    nd += 1
                last = 'bottom'
        trips[w] = comp
        down[w] = nd
        up[w] = nu
    return {'completions': trips, 'n_round_trips': int(sum(len(v) for v in trips.values())),
            'n_down': int(sum(down.values())), 'n_up': int(sum(up.values())),
            'walkers_with_round_trip': int(sum(1 for v in trips.values() if v))}


def per_walker_round_trip_time(n_sweeps, K, n_rt):
    return float('inf') if n_rt == 0 else K * n_sweeps / n_rt


# ---------------------------------------------------------------------------------------------------
# basins
# ---------------------------------------------------------------------------------------------------

def walker_label_history(c_sweep, c_walker, labels):
    """For each walker: list of (sweep, slot, label) at the stored-configuration times."""
    nc, K = c_walker.shape
    hist = {w: [] for w in range(K)}
    for i in range(nc):
        for k in range(K):
            hist[int(c_walker[i, k])].append((int(c_sweep[i]), k, labels[i][k]))
    return hist


def basin_changes(hist, mobile_slots, valid):
    """Per walker: number of label changes between consecutive labelled points inside the mobile slots."""
    out = {}
    for w, h in hist.items():
        prev = None
        nchg = 0
        events = []
        for sw, k, lab in h:
            if k not in mobile_slots or lab not in valid:
                continue
            if prev is not None and lab != prev:
                nchg += 1
                events.append((sw, prev, lab))
            prev = lab
        out[w] = {'n': nchg, 'events': events[:50]}
    return out


def outside_arrivals(hist, seed_parts, seed_slot, irr, walker_at, sweeps, K):
    """Walkers seeded outside the irreducible basin that are later seen in the top slot with the irreducible
    label, after having visited the bottom slot. Returns {walker: first such sweep}."""
    slot_of = walker_slots(walker_at)
    first_bottom = {}
    for w in range(K):
        idx = np.nonzero(slot_of[:, w] == 0)[0]
        first_bottom[w] = int(sweeps[idx[0]]) if len(idx) else None
    out = {}
    for w in range(K):
        if seed_parts[seed_slot[w]] == irr:
            continue
        fb = first_bottom[w]
        if fb is None:
            continue
        for sw, k, lab in hist[w]:
            if k == K - 1 and lab == irr and sw > fb:
                out[w] = sw
                break
    return out


def outside_flag_times(hist, seed_parts, seed_slot, irr, valid, K):
    """First sweep at which each walker is known to have been outside the irreducible basin
    (0 if seeded outside; else first labelled point with a valid non-irreducible label)."""
    out = {}
    for w in range(K):
        if seed_parts[seed_slot[w]] != irr:
            out[w] = 0
            continue
        out[w] = None
        for sw, k, lab in hist[w]:
            if lab in valid and lab != irr:
                out[w] = sw
                break
    return out


def arrival_after_flag(walker_at, sweeps, flag_time, K):
    """For each walker with a flag time: first sweep >= flag at which it is in the top slot after having been in
    the bottom slot at or after the flag time. Samples of that walker in the top slot from then on are
    'arrived from outside'."""
    slot_of = walker_slots(walker_at)
    out = {}
    for w in range(K):
        f = flag_time.get(w)
        if f is None:
            continue
        s = slot_of[:, w]
        been_bottom = False
        for t in range(len(sweeps)):
            if sweeps[t] < f:
                continue
            if s[t] == 0:
                been_bottom = True
            if been_bottom and s[t] == K - 1:
                out[w] = int(sweeps[t])
                break
    return out


def sector_round_trips(walker_at, sweeps, hist, irr, valid, seed_parts, seed_slot, K):
    """Round trips (top -> bottom -> top) during which the walker carried a non-irreducible valid label, or
    which are the walker's first round trip when it was seeded outside."""
    slot_of = walker_slots(walker_at)
    lab_by_w = {w: [(sw, lab) for sw, k, lab in hist[w] if lab in valid] for w in range(K)}
    out = {}
    for w in range(K):
        s = slot_of[:, w]
        last = None
        start = None
        trips = []
        for t in range(len(sweeps)):
            if s[t] == K - 1:
                if last == 'bottom' and start is not None:
                    trips.append((start, int(sweeps[t])))
                start = int(sweeps[t])
                last = 'top'
            elif s[t] == 0 and last == 'top':
                last = 'bottom'
        seeded_out = seed_parts[seed_slot[w]] != irr
        good = []
        for j, (a, b) in enumerate(trips):
            labs = [lab for sw, lab in lab_by_w[w] if a <= sw <= b]
            if any(l != irr for l in labs) or (seeded_out and j == 0):
                good.append((a, b))
        out[w] = good
    return out


# ---------------------------------------------------------------------------------------------------
# estimators
# ---------------------------------------------------------------------------------------------------

def slot_series(data, k, burn_sweep, weight=None):
    """Arrays (a, b, c) = (X3 cos, X10 cos, cos) for slot k, measurements at sweep >= burn, times weight."""
    sel = data['m_sweep'] >= burn_sweep
    tr2 = data['m_tr2'][sel, k, :]
    cos = data['m_phase_re'][sel, k]
    x3 = tr2[:, :3].mean(axis=1)
    x10 = tr2[:, 3:].mean(axis=1)
    w = np.ones_like(cos) if weight is None else np.asarray(weight, float)[sel]
    return np.vstack([x3 * cos * w, x10 * cos * w, cos * w, w])


def _f_x3(m):
    return m[0] / m[2]


def _f_x10(m):
    return m[1] / m[2]


def _f_gate(m):
    return (m[0] - m[1]) / m[2]


def _f_cos(m):
    return m[2] / m[3]


FUNCS = {'gate': _f_gate, 'X3': _f_x3, 'X10': _f_x10, 'cos': _f_cos}


def tau_ints(series):
    out = {}
    for name in ('gate', 'X3', 'X10'):
        g = AN.gamma_method(series, FUNCS[name])
        out[name] = g['tau_int']
    return out


def block_length(n, taus, trt_meas):
    b = max(50.0, 20.0 * max(taus.values()), 3.0 * trt_meas if math.isfinite(trt_meas) else 0.0)
    capped = False
    if b > n / 10.0:
        b = n / 10.0
        capped = True
    return max(1, int(math.ceil(b))), capped


def estimate(series, trt_meas):
    """Values, quoted errors (max of b and 2b blocks), tau_int and block info for gate, X3, X10, cos."""
    n = series.shape[1]
    taus = tau_ints(series)
    b, capped = block_length(n, taus, trt_meas)
    out = {'n': int(n), 'block': b, 'block_capped': capped, 'tau_int': taus}
    for name, f in FUNCS.items():
        j1 = AN.blocked_jackknife(series, f, b)
        e = j1['error']
        e2 = None
        if n // (2 * b) >= 5:
            j2 = AN.blocked_jackknife(series, f, 2 * b)
            e2 = j2['error']
            e = max(e, e2)
        out[name] = {'value': j1['value'], 'error': e, 'error_b': j1['error'], 'error_2b': e2}
    return out


def combine(ests):
    """Inverse-variance combination of independent (value, error) pairs, Birge-inflated when chi2/dof > 1."""
    v = np.array([e[0] for e in ests], float)
    s = np.array([e[1] for e in ests], float)
    w = 1.0 / s ** 2
    m = float(np.sum(w * v) / np.sum(w))
    err = float(1.0 / math.sqrt(np.sum(w)))
    dof = len(v) - 1
    chi2 = float(np.sum(w * (v - m) ** 2))
    birge = math.sqrt(chi2 / dof) if dof > 0 and chi2 > dof else 1.0
    return {'value': m, 'error': err * birge, 'error_raw': err, 'chi2': chi2, 'birge': birge}


def zscore(a, sa, b, sb):
    return (a - b) / math.sqrt(sa * sa + sb * sb)


# ---------------------------------------------------------------------------------------------------
# swaps
# ---------------------------------------------------------------------------------------------------

def swap_stats(data, burn_sweep, key='swap_r', block=200):
    """Per edge: attempts, empirical acceptance, Rao-Blackwell acceptance <min(1, e^r)>, mean r, and the
    detailed-balance (swap fluctuation theorem) statistic T = <min(1, e^r)> - 2 P(r > 0) with its blocked
    jackknife error. T = 0 holds exactly in expectation for a correct swap of stationary configurations."""
    sel = data['sweeps'] >= burn_sweep
    R = data[key][sel]
    A = data['swap_acc'][sel]
    out = []
    for e in range(R.shape[1]):
        r = R[:, e]
        ok = np.isfinite(r)
        r = r[ok]
        n = int(r.size)
        if n < 2:
            out.append({'edge': e, 'n': n})
            continue
        rb = np.minimum(1.0, np.exp(np.minimum(r, 0.0)))
        pos = (r > 0).astype(float)
        ser = np.vstack([rb, pos])
        bl = max(1, min(block, n // 10))
        j = AN.blocked_jackknife(ser, lambda mm: mm[0] - 2.0 * mm[1], bl)
        jr = AN.blocked_jackknife(ser, lambda mm: mm[0], bl)
        out.append({'edge': e, 'n': n, 'acc_empirical': float(np.mean(A[:, e][ok] == 1)),
                    'acc_rb': float(rb.mean()), 'acc_rb_err': jr['error'], 'mean_r': float(r.mean()),
                    'mu': float(max(0.0, -r.mean())), 'T': j['value'], 'T_err': j['error'],
                    'T_z': (j['value'] / j['error']) if j['error'] and j['error'] > 0 else 0.0})
    return out
