"""X24I audit analysis. One process, numpy only, CPU booked in results/cpu_ledger.jsonl.

 1. 24I's frozen estimator, re-implemented from the design_gate.json statistics text and run on
    24I's committed chain rows (git archive of the audited commit); matched to su4.json and
    calibration.json at 1e-9 relative.
 2. Radial-cutoff grade under both Ward columns (pre-refresh column 6, as before 6ff03d8, and the
    aligned post-refresh action, as after) and 24I's frozen reducer on each grade set.
 3. SU(3) sign calibration of 24I's chain: sign flips, Sokal/Geyer tau, SE ratio, projection
    sensitivity (the m3 at which 24I's projection would STOP).
 4. Ward blindness: the Ward identity holds conditionally on every angular configuration, checked
    in angular bins and under arbitrary angular reweighting.
 5. Audit chains (independent sampler): own Sokal-tau blocking plus the frozen estimator.
 6. 6ff03d8 forensics from git history.
 7. Phase-decay fits (three forms, Monte Carlo error propagation) and cost model at N = 5, 6, 8.
 8. Verdicts via verdict.all_verdicts on measured grades.
"""
from __future__ import annotations

import importlib.util
import json
import math
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import verdict as V  # noqa: E402
import x24i  # noqa: E402
from kernel_checks import AUDITED, FOLDER, extract_24i, repo_root  # noqa: E402

DESIGN = json.loads((HERE / "audit_design.json").read_text())
AMEND = json.loads((HERE / "amendments.json").read_text())
NAMES = ["ward", "radius", "radius2", "commutator_ratio", "gap3", "gap4"] + [
    f"lambda{k}" for k in range(1, 11)]
SHAPE = ["radius", "radius2", "gap3", "gap4"] + [f"lambda{k}" for k in range(1, 11)]
BURN24 = 600
CHANGE_COMMIT = "6ff03d8f49920f658bfdc5249235bbb64f5fb6c4"
TOL = 1e-9


# --------------------------------------------------------------------------------------------
# autocorrelation
# --------------------------------------------------------------------------------------------
def _acf(x):
    v = np.asarray(x, float)
    v = v - v.mean()
    if np.max(np.abs(v)) < 1e-12:
        return None
    n = len(v)
    size = 1 << (2 * n - 1).bit_length()
    f = np.fft.rfft(v, n=size)
    acf = np.fft.irfft(f * f.conj(), n=size)[:n]
    return acf / acf[0]


def tau_geyer(x):
    """Geyer initial-positive monotone pair sequence, half convention, floor 0.5 (24I text)."""
    acf = _acf(x)
    if acf is None:
        return 0.5
    m = len(acf) // 2
    pairs = acf[:2 * m:2] + acf[1:2 * m:2]
    bad = np.nonzero(pairs <= 0)[0]
    pairs = pairs[:bad[0] if len(bad) else m]
    return max(0.5, float(np.minimum.accumulate(pairs).sum() - 0.5))


def tau_sokal(x, c=6.0):
    """Sokal automatic window: smallest W with W >= c * tau(W), tau(W) = 1/2 + sum_1^W rho."""
    acf = _acf(x)
    if acf is None:
        return 0.5
    cum = 0.5 + np.cumsum(acf[1:])
    w = np.arange(1, len(acf))
    ok = np.nonzero(w >= c * cum)[0]
    return max(0.5, float(cum[ok[0]] if len(ok) else cum[-1]))


# --------------------------------------------------------------------------------------------
# 24I frozen estimator, from the design text (row layout: re, im, acc, bad, path, wraps, 16 obs)
# --------------------------------------------------------------------------------------------
def block_size(raw, taufn=tau_geyer):
    w, v = raw[:, 0], raw[:, 6:]
    cols = {"phase_real": taufn(raw[:, 0]), "phase_imag": taufn(raw[:, 1])}
    for j, name in enumerate(NAMES):
        cols[name] = taufn(v[:, j])
        centre = (np.dot(w, v[:, j]) / w.sum()) if abs(w.mean()) > 1e-12 else v[:, j].mean()
        cols["influence_" + name] = taufn(w * (v[:, j] - centre))
    return max(50, math.ceil(20 * max(cols.values()))), cols


def jack(values):
    values = np.asarray(values)
    c = values - values.mean(axis=0)
    return np.sqrt((len(values) - 1) * np.mean(np.abs(c) ** 2, axis=0))


def blocks(raw, size, mask=None):
    count = len(raw) // size
    if count < 4:
        return None
    n = count * size
    raw = raw[:n]
    keep = np.ones(n, bool) if mask is None else mask[:n]
    v = raw[:, 6:]
    w = raw[:, 0] + 1j * raw[:, 1]
    data = np.column_stack((np.ones(n), w, v, w[:, None] * v)) * keep[:, None]
    s = data.reshape(count, size, -1).sum(axis=1)
    full = s.sum(axis=0)
    dele = full - s
    if full[0].real == 0 or (dele[:, 0].real == 0).any():
        return None
    m = len(NAMES)
    phase = full[1] / full[0]
    phase_del = dele[:, 1] / dele[:, 0]
    perr = float(jack(phase_del))
    pq = full[2:2 + m].real / full[0].real
    pq_del = dele[:, 2:2 + m].real / dele[:, [0]].real
    den = full[1].real
    stable = abs(den) > 1e-12 and bool(np.all(dele[:, 1].real * np.sign(den) > 1e-12))
    out = {"n": n, "count": count, "used": int(keep.sum()), "phase": phase, "phase_se": perr,
           "phase_real_se": float(jack(phase_del.real)), "phase_imag_se": float(jack(phase_del.imag)),
           "phase_del": phase_del, "phase_snr": (abs(phase) / perr if perr > 1e-14 else None),
           "pq": pq, "pq_del": pq_del, "pq_se": jack(pq_del),
           "rw": None, "rw_del": None, "rw_se": None, "complex_rw": None, "complex_err": None}
    if stable:
        cd = dele[:, 2 + m:] / dele[:, [1]]
        out.update(rw=full[2 + m:].real / den, rw_del=dele[:, 2 + m:].real / dele[:, [1]].real,
                   complex_rw=full[2 + m:] / full[1],
                   complex_err=np.column_stack((jack(cd.real), jack(cd.imag))))
        out["rw_se"] = jack(out["rw_del"])
    return out


def safe_z(value, err):
    return float(abs(value) / err) if err > 1e-14 else (0.0 if abs(value) < 1e-12 else None)


def summary(e, target):
    if e is None:
        return None
    r = {k: e[k] for k in ("n", "count", "used", "phase_se", "phase_real_se", "phase_imag_se",
                           "phase_snr")}
    r["phase"] = [e["phase"].real, e["phase"].imag]
    r["ward_target"] = target
    r["ward_pq_z"] = safe_z(e["pq"][0] - target, e["pq_se"][0])
    r["ward_rw_z"] = safe_z(e["rw"][0] - target, e["rw_se"][0]) if e["rw"] is not None else None
    obs = {}
    for j, name in enumerate(NAMES):
        row = {"pq": [e["pq"][j], e["pq_se"][j]], "rw": None}
        if e["rw"] is not None:
            row["rw"] = [e["rw"][j], e["rw_se"][j]]
        obs[name] = row
    r["observables"] = obs
    return r


def traversals(r, bands):
    low, high = bands
    state, crossings = 0, 0
    for value in r:
        lab = -1 if value <= low else (1 if value >= high else 0)
        if lab:
            crossings += int(lab == -state)
            state = lab
    return crossings


def compare_delta(delta, err, scale):
    lim = np.maximum.reduce([3.5 * err, 0.05 * np.abs(scale), np.full_like(err, 0.005)])
    return np.abs(delta) <= lim


def cutoff_test(base, full, cutoffs, size):
    """Synchronized within-chain delete-block comparison of a radial cut against the full prefix."""
    out = []
    for cut in cutoffs:
        res = blocks(base, 2 * size, base[:, 7] <= cut)
        if res is None or res["rw"] is None or full["rw"] is None:
            out.append({"cutoff": cut, "pass": None})
            continue
        delta = np.r_[res["phase"].real - full["phase"].real, res["rw"] - full["rw"]]
        diffs = np.column_stack((res["phase_del"].real - full["phase_del"].real,
                                 res["rw_del"] - full["rw_del"]))
        err = jack(diffs)
        ok = compare_delta(delta, err, np.r_[full["phase"].real, full["rw"]])
        worst = int(np.argmax(np.abs(delta) / np.maximum.reduce(
            [3.5 * err, 0.05 * np.abs(np.r_[full["phase"].real, full["rw"]]), np.full_like(err, .005)])))
        out.append({"cutoff": cut, "removed": res["n"] - res["used"], "pass": bool(ok.all()),
                    "n_fail": int((~ok).sum()), "worst": (["phase"] + NAMES)[worst],
                    "details": {k: [float(a), float(b), bool(c)] for k, a, b, c in
                                zip(["phase"] + NAMES, delta, err, ok)},
                    "ward_uncut": float(full["rw"][0])})
    return out


def analyze(raw, n, cutoffs=None, bands=None, taufn=tau_geyer):
    target = 18 * (n * n - 1)
    size, taus = block_size(raw, taufn)
    shared = raw[:len(raw) // (2 * size) * (2 * size)]
    nominal, double = blocks(shared, size), blocks(shared, 2 * size)
    accept, bad = raw[:, 2].mean(), raw[:, 3].mean()
    if bands is None:
        bands = np.quantile(raw[:, 7], [.25, .75])
    trav = [traversals(h[:, 7], bands) for h in np.array_split(raw, 2)]
    qualified = double is not None and accept >= .5 and bad <= .01 and min(trav) >= 2
    est = summary(double, target)
    ward = est is not None and all(est[k] is not None and est[k] <= 3.5 for k in ("ward_pq_z", "ward_rw_z"))
    out = {"N": n, "measurements": len(raw), "block_size": size, "tau": taus,
           "nominal": summary(nominal, target), "double": est, "acceptance": float(accept),
           "numerical_failure_rate": float(bad), "bands": list(map(float, bands)),
           "traversals_by_half": trav, "control_qualified": bool(qualified),
           "mobile": bool(qualified and np.max(np.ptp(raw[:, :2], axis=0)) > 1e-12),
           "ward_pass": bool(qualified and ward), "snr_min": None, "blocks_pass": None,
           "_double": double, "_shared": shared}
    if double is not None:
        snrs = [nominal["phase_snr"], double["phase_snr"]]
        out["snr_min"] = min(snrs) if None not in snrs else None
        if double["rw"] is not None and nominal["rw"] is not None:
            a = np.r_[nominal["phase_se"], nominal["pq_se"], nominal["rw_se"]]
            b = np.r_[double["phase_se"], double["pq_se"], double["rw_se"]]
            zero = (a < 1e-12) & (b < 1e-12)
            out["blocks_pass"] = bool(np.all(zero | ((b >= .5 * a) & (b <= 2 * a))))
        if cutoffs is not None:
            aligned = shared.copy()
            aligned[:, 6] = 4 * shared[:, 9] * (n * shared[:, 8]) ** 2
            out["radial_pre"] = cutoff_test(shared, double, cutoffs, size)
            out["radial_aligned"] = cutoff_test(aligned, blocks(aligned, 2 * size), cutoffs, size)
            out["refresh_rows_fraction"] = float(np.mean(
                np.abs(aligned[:, 6] - shared[:, 6]) > 1e-9 * np.abs(shared[:, 6])))
    return out


def grade(value):
    return "OPEN" if value is None else ("PASS" if value else "FAIL")


def cutoff_grade(chains, key):
    radial = [c.get(key, []) for c in chains]
    if all(r and r[0].get("removed", 0) >= 20 and all(x["pass"] is not None for x in r) for r in radial):
        return grade(all(x["pass"] for r in radial for x in r))
    return "OPEN"


def su4_grades(a, b):
    ready = a["double"] is not None and b["double"] is not None
    mob = a["mobile"] and b["mobile"]
    snrs = [a["snr_min"], b["snr_min"]]
    phase = "OPEN" if None in snrs else ("FAIL" if min(snrs) < 2 else "MARGINAL" if min(snrs) < 5 else "PASS")
    comp = {}
    if ready:
        x, y = a["double"], b["double"]
        comp["phase"] = safe_z(np.linalg.norm(np.array(x["phase"]) - y["phase"]),
                               np.hypot(x["phase_se"], y["phase_se"]))
        for k in NAMES:
            u, v = x["observables"][k]["rw"], y["observables"][k]["rw"]
            comp[k] = safe_z(u[0] - v[0], np.hypot(u[1], v[1])) if u and v else None
    start = grade(all(z <= 3.5 for z in comp.values()) if comp and None not in comp.values() else None)
    stab = [a["blocks_pass"], b["blocks_pass"]]
    common = {"mobility": grade(mob if ready else None), "phase": phase, "start": start,
              "ward": grade(a["ward_pass"] and b["ward_pass"] if ready and mob else None),
              "blocks": grade(all(stab) if None not in stab else None)}
    return (dict(common, cutoffs=cutoff_grade([a, b], "radial_pre")),
            dict(common, cutoffs=cutoff_grade([a, b], "radial_aligned")), comp)


# --------------------------------------------------------------------------------------------
# data
# --------------------------------------------------------------------------------------------
def read24(root, name):
    rows, exp, cpu = [], 0, 0.0
    files = sorted((root / "chains").glob(f"{name}_[0-9][0-9][0-9][0-9].npz"))
    for p in files:
        with np.load(p, allow_pickle=False) as z:
            meta = json.loads(str(z["metadata"]))
            data = z["rows"]
        assert meta["start"] == exp and len(data) == meta["end"] - meta["start"]
        assert np.isfinite(data).all()
        exp += len(data)
        cpu = meta["total_cpu"]
        rows.append(data)
    return np.concatenate(rows)[BURN24:], {"files": len(files), "rows_total": exp, "cpu": cpu}


def read_mine(name):
    cfg = DESIGN["chains"][name]
    files = sorted((HERE / "chains").glob(f"{name}_c[0-9][0-9][0-9].npz"))
    if not files:
        return None, None
    rows, exp, meta = [], 0, None
    for p in files:
        with np.load(p, allow_pickle=False) as z:
            meta = json.loads(str(z["metadata"]))
            data = z["rows"]
        assert meta["start"] == exp and len(data) == meta["end"] - meta["start"]
        assert meta["config"] == cfg
        exp += len(data)
        rows.append(data)
    r = np.concatenate(rows)
    info = {"files": len(files), "sweeps": exp, "cpu": meta["total_cpu"], "eps": meta["eps"],
            "stalled": bool(meta.get("stalled")), "start_info": meta.get("start_info"),
            "target_cpu_s": meta.get("target_cpu_s"), "acc_all": float(r[:, 2].mean()),
            "dil_acc": float(r[:, 4].mean())}
    return r[cfg["burn"]:], info


def as24(r):
    """My row layout -> 24I layout (4 S_B in column 6; nonfinite dH flagged as numerical failure)."""
    bad = (r[:, 3] >= 1e299).astype(float)
    z = np.zeros(len(r))
    return np.column_stack((r[:, 0], r[:, 1], r[:, 2], bad, z, z, 4 * r[:, 7], r[:, 8:]))


# --------------------------------------------------------------------------------------------
# comparison of my re-implementation with 24I's stored output
# --------------------------------------------------------------------------------------------
def compare(mine, theirs, path="", acc=None):
    acc = acc if acc is not None else {"n": 0, "max_rel": 0.0, "mismatch": []}
    if isinstance(theirs, dict):
        for k, v in theirs.items():
            if isinstance(mine, dict) and k in mine:
                compare(mine[k], v, f"{path}/{k}", acc)
    elif isinstance(theirs, (list, tuple)) and isinstance(mine, (list, tuple, np.ndarray)):
        for i, (a, b) in enumerate(zip(mine, theirs)):
            compare(a, b, f"{path}[{i}]", acc)
    elif isinstance(theirs, bool) or theirs is None or isinstance(theirs, str):
        acc["n"] += 1
        if mine != theirs and not (theirs is None and mine is None):
            acc["mismatch"].append([path, str(mine), str(theirs)])
    elif isinstance(theirs, (int, float)):
        acc["n"] += 1
        a, b = float(mine), float(theirs)
        rel = abs(a - b) / max(abs(a), abs(b), 1e-300) if a != b else 0.0
        if abs(a - b) <= 1e-12:
            rel = 0.0
        acc["max_rel"] = max(acc["max_rel"], rel)
        if rel > TOL:
            acc["mismatch"].append([path, a, b])
    return acc


def public(d):
    return {k: v for k, v in d.items() if not k.startswith("_")}


# --------------------------------------------------------------------------------------------
# probes
# --------------------------------------------------------------------------------------------
def weighted_ratio(values, weights, size):
    """Block-jackknife ratio sum(w v)/sum(w) over complete blocks of the given size."""
    k = len(values) // size
    n = k * size
    num = (weights[:n] * values[:n]).reshape(k, size).sum(axis=1)
    den = weights[:n].reshape(k, size).sum(axis=1)
    est = num.sum() / den.sum()
    dele = (num.sum() - num) / (den.sum() - den)
    return float(est), float(jack(dele))


def ward_blindness(chains, n):
    """Exact identity: for X = r * Omega the pq density is r^(18d-1) exp(-r^4 s(Omega)) |Pf(Omega)|,
    so 4 S_B | Omega ~ 4 Gamma(18d/4) and E[4 S_B | Omega] = 18d for every angle; any angular
    reweighting (the true phase or a wrong one) leaves Ward at 18d. Checked numerically."""
    target = 18 * (n * n - 1)
    out = {"target": target, "angular_bins": [], "fake_reweighting": []}
    pool = np.concatenate([c["_shared"] for c in chains])
    size = max(c["block_size"] for c in chains) * 2
    aligned = 4 * pool[:, 9] * (n * pool[:, 8]) ** 2
    for obs, col in (("commutator_ratio", 9), ("gap3", 10), ("gap4", 11)):
        edges = np.quantile(pool[:, col], np.linspace(0, 1, 6))
        for i in range(5):
            m = (pool[:, col] >= edges[i]) & (pool[:, col] <= edges[i + 1])
            for label, vals in (("pre_refresh", pool[:, 6]), ("aligned", aligned)):
                est, se = weighted_ratio(vals, m.astype(float), size)
                out["angular_bins"].append({"observable": obs, "bin": i, "column": label,
                                            "ward": est, "se": se, "z": (est - target) / se})
    g3, ratio = pool[:, 10], pool[:, 9]
    fakes = {"exp(+ratio)": np.exp((ratio - np.median(ratio)) / np.std(ratio)),
             "exp(-ratio)": np.exp(-(ratio - np.median(ratio)) / np.std(ratio)),
             "1+0.9*sign(g3-med)": 1 + 0.9 * np.sign(g3 - np.median(g3)),
             "true_phase_real": pool[:, 0]}
    for label, f in fakes.items():
        w_est, w_se = weighted_ratio(aligned, f, size)
        g_est, g_se = weighted_ratio(g3, f, size)
        g0, g0se = weighted_ratio(g3, np.ones(len(g3)), size)
        out["fake_reweighting"].append({
            "weights": label, "ward": w_est, "ward_se": w_se, "ward_z": (w_est - target) / w_se,
            "gap3_shift_z": (g_est - g0) / math.hypot(g_se, g0se)})
    zb = [abs(b["z"]) for b in out["angular_bins"]]
    zf = [abs(f["ward_z"]) for f in out["fake_reweighting"]]
    sh = [abs(f["gap3_shift_z"]) for f in out["fake_reweighting"] if f["weights"] != "true_phase_real"]
    out["max_abs_z_bins"], out["max_abs_z_fake"], out["min_fake_gap3_shift_z"] = max(zb), max(zf), min(sh)
    out["blind"] = bool(max(zf) <= 3.5 and min(sh) > 5.0)
    out["tau_geyer_ward_pre"] = float(np.mean([tau_geyer(c["_shared"][:, 6]) for c in chains]))
    out["tau_geyer_radius"] = float(np.mean([tau_geyer(c["_shared"][:, 7]) for c in chains]))
    return out


def su3_probe(raw24, cal24, proj24, kern_timing):
    sign = np.sign(raw24[:, 0])
    flips = int(np.count_nonzero(sign[1:] != sign[:-1]))
    n = len(sign)
    ts, tg = tau_sokal(sign), tau_geyer(sign)
    var = float(np.var(sign))
    se_auto = math.sqrt(2 * ts * var / n)
    se24 = cal24["double"]["phase_se"]
    K = cal24["double"]["count"]
    m3 = float(np.mean(sign))

    def snr(m3v, tau_used):
        obs = proj24["per_start_measurements"]
        m4 = min(max(m3v, 0), 1) ** (12 / 5)
        return m4 * math.sqrt(obs / (2 * tau_used * (1 - m4 ** 2))) if m4 < 1 else None

    t = max(1., 15 / 8 * max(cal24["tau"]["phase_real"], cal24["tau"]["phase_imag"]), 3.)
    lo, hi = 1e-6, 0.999
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if snr(mid, t) < 2 else (lo, mid)
    m3_stop = 0.5 * (lo + hi)
    resid = [abs(snr(s["m3"], t) - s["snr"]) / s["snr"] for s in proj24["sensitivities"]]
    return {"rows": n, "flips": flips, "mean_sign": m3, "max_abs_imag": float(np.max(np.abs(raw24[:, 1]))),
            "tau_sokal_sign": ts, "tau_geyer_sign": tg, "se_auto_sokal": se_auto,
            "se_24i_blocked": se24, "se_ratio": se24 / se_auto, "doubled_blocks": K,
            "se_relative_uncertainty_from_K": 1 / math.sqrt(2 * (K - 1)),
            "projection_tau_used": t, "projection_snr_reproduction_max_rel": max(resid),
            "m3_at_which_projection_stops": m3_stop,
            "m3_distance_to_stop_in_se": (m3 - m3_stop) / se24,
            "projection_grade_neutral": bool((m3 - m3_stop) / se24 > 4),
            "kernel_timing_s_per_sweep": kern_timing}


def forensics():
    """Commits on the 24I branch between base main and the audited commit."""
    g = ["git", "-C", str(repo_root())]
    revs = subprocess.check_output(g + ["rev-list", "--reverse", f"{DESIGN['base_main']}..{AUDITED}"],
                                   text=True).split()
    rows = []
    for c in revs:
        t = int(subprocess.check_output(g + ["show", "-s", "--format=%ct", c], text=True))
        names = subprocess.check_output(g + ["ls-tree", "-r", "--name-only", c, "--", FOLDER],
                                        text=True).split()
        base = [x.rsplit("/", 1)[-1] for x in names]
        rows.append({"commit": c, "unix_time": t,
                     "su4_spread_chunks": sum(b.startswith("su4_spread_") and b.endswith(".npz") for b in base),
                     "su4_commuting_chunks": sum(b.startswith("su4_commuting_") and b.endswith(".npz") for b in base),
                     "has_su4_json": "su4.json" in base,
                     "results_has_su4_grades": False})
        if "results.json" in base:
            txt = subprocess.check_output(g + ["show", f"{c}:{FOLDER}/results.json"], text=True)
            gr = json.loads(txt).get("grades", {})
            rows[-1]["results_has_su4_grades"] = any(gr.get(k) not in (None, "OPEN") for k in
                                                     ("phase", "start", "cutoffs", "blocks", "mobility"))
    idx = next(i for i, r in enumerate(rows) if r["commit"] == CHANGE_COMMIT)
    before = rows[:idx]
    at = rows[idx]
    return {"commits": rows, "change_index": idx, "change_time": at["unix_time"],
            "spread_chunks_at_change": at["su4_spread_chunks"],
            "commuting_chunks_at_change": at["su4_commuting_chunks"],
            "su4_estimate_committed_before": any(r["has_su4_json"] or r["results_has_su4_grades"] for r in before),
            "su4_incomplete_at_change": at["su4_spread_chunks"] < 24 or at["su4_commuting_chunks"] < 24}


def pooled(values, ses):
    w = 1 / np.asarray(ses, float) ** 2
    return float(np.sum(w * values) / w.sum()), float(1 / math.sqrt(w.sum()))


def phase_cost(m3, s3, m4, s4, t4, tau_phase, tau_max, draws=20000, seed=24990):
    """Three decay forms through m(2) = 1 or free intercept; cost per start for SNR 5 at N."""
    rng = np.random.default_rng(seed)
    a3 = np.clip(rng.normal(m3, s3, draws), 1e-4, 0.9999)
    a4 = np.clip(rng.normal(m4, s4, draws), 1e-4, 0.9999)
    y3, y4 = -np.log(a3), -np.log(a4)
    w3, w4 = (a3 / s3) ** 2, (a4 / s4) ** 2   # 1 / var(log m)
    forms = {
        "F1_24I_su3_only": lambda N: np.exp(-(y3 / 5) * (N * N - 4)),
        "F2_N2m4_fit_N3_N4": lambda N: np.exp(-((w3 * 5 * y3 + w4 * 12 * y4) / (w3 * 25 + w4 * 144)) * (N * N - 4)),
        "F3_free_intercept_N3_N4": lambda N: np.exp(-(y4 + (y4 - y3) / 7 * (N * N - 16))),
    }
    out = {}
    d4 = 15
    for name, f in forms.items():
        per_n = {}
        for N in (4, 5, 6, 8, 12):
            m = f(N)
            dN = N * N - 1
            q = np.quantile(m, [.16, .5, .84])
            res = {"m_q16_50_84": q.tolist()}
            for label, tf, kf in (("central", 1.0, 1.0), ("pessimistic", dN / d4, (dN / d4) ** .25)):
                t_sweep = t4 * (dN / d4) ** 3 * kf
                need = 2 * tau_phase * tf * (1 - m ** 2) * 25 / m ** 2
                floor = 8 * max(50, math.ceil(20 * tau_max * tf))
                sweeps = BURN24 + np.maximum(need, floor)
                hours = sweeps * t_sweep / 3600
                res[label] = {"s_per_sweep": t_sweep, "core_h_snr5_q16_50_84":
                              np.quantile(hours, [.16, .5, .84]).tolist()}
            per_n[str(N)] = res
        out[name] = per_n
    pred4 = float(np.exp(-(-math.log(m3) / 5) * 12))
    out["F1_predicted_m4"] = pred4
    out["F1_m4_miss_z"] = (m4 - pred4) / s4
    return out


# --------------------------------------------------------------------------------------------
def recompute():
    out = {"audited_commit": AUDITED, "amendments": ["A1", "A2", "A3"]}
    with tempfile.TemporaryDirectory() as tmp:
        root = extract_24i(tmp)
        su4_24 = json.loads((root / "su4.json").read_text())
        cal_24 = json.loads((root / "calibration.json").read_text())
        res_24 = json.loads((root / "results.json").read_text())
        kern_24 = json.loads((root / "kernel" / "cross_checks.json").read_text())
        nxt = (root / "next_step.md").read_text()
        rep24 = (root / "report.md").read_text()
        spec = importlib.util.spec_from_file_location("verdict24", root / "verdict.py")
        V24 = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(V24)
        raw = {k: read24(root, k) for k in ("su2", "su3", "su4_spread", "su4_commuting")}

    # 1-2: frozen estimator on 24I rows
    cal = {k: analyze(raw[k][0], n) for k, n in (("su2", 2), ("su3", 3))}
    trunc = analyze(raw["su2"][0][:100], 2)["double"] is None
    pool_r = np.concatenate([raw[k][0][:, 7] for k in ("su4_spread", "su4_commuting")])
    cuts, bands = np.quantile(pool_r, [.995, .999]), np.quantile(pool_r, [.25, .75])
    a = analyze(raw["su4_spread"][0], 4, cuts, bands)
    b = analyze(raw["su4_commuting"][0], 4, cuts, bands)
    g_pre, g_al, start_z = su4_grades(a, b)
    keep = ("measurements", "block_size", "tau", "nominal", "double", "snr_min", "acceptance",
            "numerical_failure_rate", "traversals_by_half", "control_qualified", "mobile",
            "ward_pass", "blocks_pass")
    mine_su4 = {"chains": {}, "start_z": start_z, "grades": g_al}
    for k, c in (("su4_spread", a), ("su4_commuting", b)):
        d = {x: c[x] for x in keep}
        d["radial_cutoff_comparison"] = [{"cutoff": r["cutoff"], "removed": r["removed"], "pass": r["pass"],
                                          "details": r["details"], "ward_aligned_uncut": r["ward_uncut"]}
                                         for r in c["radial_aligned"]]
        mine_su4["chains"][k] = d
    mine_cal = {k: {x: cal[k][x] for x in keep} for k in cal}
    mine_cal["negative_truncation"] = trunc
    cmp_su4 = compare(json.loads(json.dumps(mine_su4, default=_js)), su4_24)
    cmp_cal = compare(json.loads(json.dumps(mine_cal, default=_js)),
                      {k: v for k, v in cal_24.items() if k != "projection"})
    reproduction_ok = not cmp_su4["mismatch"] and not cmp_cal["mismatch"]
    control = {f["criterion"]: f["grade"] for f in res_24["findings"]}
    kc = json.loads((HERE / "results" / "kernel_checks.json").read_text())
    kernel_grade = kernel_pass(kc)
    base = {k: control[k] for k in V24.CONTROL + ("projection",)}
    base.update(kernel=kernel_grade, negative_truncation=grade(trunc),
                calibration_ward=grade(cal["su2"]["ward_pass"] and cal["su3"]["ward_pass"]))
    v_pre, v_al = V24.verdict(dict(base, **g_pre)), V24.verdict(dict(base, **g_al))
    out["frozen_recomputation"] = {
        "reproduction": {"su4_numbers_compared": cmp_su4["n"], "su4_max_rel": cmp_su4["max_rel"],
                         "su4_mismatches": cmp_su4["mismatch"][:20],
                         "calibration_numbers_compared": cmp_cal["n"], "calibration_max_rel": cmp_cal["max_rel"],
                         "calibration_mismatches": cmp_cal["mismatch"][:20], "ok": reproduction_ok},
        "chain_info": {k: v[1] for k, v in raw.items()},
        "cutoffs": cuts.tolist(), "bands": bands.tolist(),
        "grades_pre": g_pre, "grades_aligned": g_al, "verdict_pre": v_pre, "verdict_aligned": v_al,
        "control_grades_used": base, "start_z": start_z,
        "radial_pre": {"su4_spread": a["radial_pre"], "su4_commuting": b["radial_pre"]},
        "radial_aligned": {"su4_spread": a["radial_aligned"], "su4_commuting": b["radial_aligned"]},
        "refresh_rows_fraction": [a["refresh_rows_fraction"], b["refresh_rows_fraction"]],
        "su4": {k: public(c) for k, c in (("su4_spread", a), ("su4_commuting", b))},
        "timing_s_per_sweep": {k: raw[k][1]["cpu"] / raw[k][1]["rows_total"] for k in ("su4_spread", "su4_commuting")},
    }
    out["findings_24i"] = res_24["findings"]
    out["link2_status_24i"] = res_24["link2_status"]
    # 5 (shape): rank caps measured on 24I rows, text inspection of the report
    rank = {}
    for k, n in (("su2", 2), ("su3", 3), ("su4_spread", 4), ("su4_commuting", 4)):
        lam = raw[k][0][:, 12:22] / raw[k][0][:, [8]]
        d = n * n - 1
        rank[k] = {"cap": min(10, d), "max_rel_lambda_beyond_cap": float(np.max(lam[:, min(10, d):])) if d < 10 else 0.0,
                   "min_rel_lambda_at_cap": float(np.min(lam[:, min(10, d) - 1]))}
    out["shape"] = {"rank": rank,
                    "rank_ok": all(r["max_rel_lambda_beyond_cap"] <= 1e-10 for r in rank.values()),
                    "no_ssb_inference": "cannot prove spontaneous symmetry breaking" in rep24,
                    "control_descriptive": "descriptive" in rep24,
                    "archive_method_only": any(f["criterion"] == "shape" and "method only" in f["finding"]
                                               for f in res_24["findings"]),
                    "dod_uv_gate_sentence": "UV gate receives the massless finite-N evidence" in rep24}
    # 3: SU(3) sign calibration of 24I's chain
    proj24 = cal_24["projection"]
    out["su3_24i"] = su3_probe(raw["su3"][0], cal_24["su3"], proj24, kern_24["4"]["cpu_seconds_per_sweep"])
    # 4: Ward blindness
    out["ward_blindness"] = {"su4": ward_blindness([a, b], 4), "su3": ward_blindness([cal["su3"]], 3)}
    # 6: forensics
    fx = forensics()
    out["forensics_6ff03d8"] = fx

    # 5: audit chains
    chains = {}
    for name in DESIGN["chains"]:
        r, info = read_mine(name)
        if r is None:
            continue
        N = DESIGN["chains"][name]["N"]
        r24 = as24(r)
        own = analyze(r24, N, bands=None, taufn=tau_sokal)
        frz = analyze(r24, N, bands=None, taufn=tau_geyer)
        sign = np.sign(r[:, 0])
        chains[name] = {"info": info, "N": N, "rows_post_burn": len(r),
                        "flips": int(np.count_nonzero(sign[1:] != sign[:-1])),
                        "max_abs_imag": float(np.max(np.abs(r[:, 1]))),
                        "own": public(own), "frozen": public(frz),
                        "s_per_sweep": info["cpu"] / info["sweeps"]}
    out["audit_chains"] = chains

    # SU(3) grades
    su3_names = [k for k in ("su3_hmc_plus", "su3_hmc_minus", "su3_gibbs") if k in chains and chains[k]["own"]["double"]]
    m3s = [chains[k]["own"]["double"]["phase"][0] for k in su3_names]
    s3s = [chains[k]["own"]["double"]["phase_se"] for k in su3_names]
    su3 = {"z_24i_vs_indep": None, "z_between_indep": None, "flips_24i": out["su3_24i"]["flips"],
           "se_ratio_24i": out["su3_24i"]["se_ratio"]}
    if len(su3_names) >= 2:
        mp, sp = pooled(m3s, s3s)
        su3["z_24i_vs_indep"] = (out["su3_24i"]["mean_sign"] - mp) / math.hypot(sp, out["su3_24i"]["se_24i_blocked"])
        su3["z_between_indep"] = max(abs(m3s[i] - m3s[j]) / math.hypot(s3s[i], s3s[j])
                                     for i in range(len(m3s)) for j in range(i + 1, len(m3s)))
        out["su3_indep_pooled"] = {"chains": su3_names, "mean": mp, "se": sp}

    # SU(4) independent grades
    m24 = [complex(*c["double"]["phase"]) for c in (a, b)]
    s24 = [c["double"]["phase_se"] for c in (a, b)]
    p24 = complex(pooled([z.real for z in m24], s24)[0], pooled([z.imag for z in m24], s24)[0])
    sp24 = pooled([z.real for z in m24], s24)[1]
    out["su4_24i_pooled"] = {"phase": [p24.real, p24.imag], "abs": abs(p24), "se": sp24}
    su4_names = [k for k in ("su4_hmc_spread", "su4_hmc_commuting") if k in chains and chains[k]["own"]["double"]]
    go_indep = {"indep_phase": "OPEN", "indep_snr": None, "indep_ward": "FAIL", "indep_dist": "BAD"}
    if len(su4_names) == 2:
        cs = [chains[k]["own"]["double"] for k in su4_names]
        mm = [complex(*c["phase"]) for c in cs]
        ss = [c["phase_se"] for c in cs]
        pm = complex(pooled([z.real for z in mm], ss)[0], pooled([z.imag for z in mm], ss)[0])
        psd = pooled([z.real for z in mm], ss)[1]
        zph = (abs(pm) - abs(p24)) / math.hypot(psd, sp24)
        dist = {}
        for o in SHAPE:
            mv, ms = pooled([c["observables"][o]["pq"][0] for c in cs], [c["observables"][o]["pq"][1] for c in cs])
            tv, ts = pooled([c["double"]["observables"][o]["pq"][0] for c in (a, b)],
                            [c["double"]["observables"][o]["pq"][1] for c in (a, b)])
            dist[o] = (mv - tv) / math.hypot(ms, ts)
        zmax = max(abs(z) for z in dist.values())
        ward_ok = all(c["ward_pq_z"] is not None and c["ward_rw_z"] is not None and c["ward_pq_z"] <= 3.5
                      and c["ward_rw_z"] <= 3.5 for c in cs)
        go_indep = {"indep_phase": V.grade_threshold(zph, 3.0, 4.0), "indep_snr": abs(pm) / psd,
                    "indep_ward": "PASS" if ward_ok else "FAIL",
                    "indep_dist": "OK" if zmax <= 3.5 else ("BAD" if zmax > 4.5 else "TENSION")}
        out["su4_indep"] = {"pooled_phase": [pm.real, pm.imag], "abs": abs(pm), "se": psd, "z_abs_vs_24i": zph,
                            "dist_z": dist, "dist_max_abs_z": zmax, "ward_z": {k: [c["ward_pq_z"], c["ward_rw_z"]]
                                                                              for k, c in zip(su4_names, cs)}}

    # 7: phase decay and cost
    m3_all = [out["su3_24i"]["mean_sign"]] + m3s
    s3_all = [out["su3_24i"]["se_24i_blocked"]] + s3s
    m3p, s3p = pooled(m3_all, s3_all)
    if len(su4_names) == 2:
        m4p, s4p = pooled([abs(p24), out["su4_indep"]["abs"]], [sp24, out["su4_indep"]["se"]])
    else:
        m4p, s4p = abs(p24), sp24
    t4 = float(np.mean(list(out["frozen_recomputation"]["timing_s_per_sweep"].values())))
    taus4 = [max(c["tau"]["phase_real"], c["tau"]["phase_imag"]) for c in (a, b)]
    taumax4 = [max(c["tau"].values()) for c in (a, b)]
    cost = phase_cost(m3p, s3p, m4p, s4p, t4, max(taus4), max(taumax4))
    kt = kern_24["4"]["cpu_seconds_per_sweep"]
    cost.update(inputs={"m3": m3p, "s3": s3p, "m4": m4p, "s4": s4p, "t4_production": t4,
                        "t4_kernel_24i": kt, "timing_ratio": t4 / kt, "tau_phase4": max(taus4),
                        "tau_max4": max(taumax4)})
    su5 = cost["F2_N2m4_fit_N3_N4"]["5"]["central"]["core_h_snr5_q16_50_84"][1]
    su6 = cost["F2_N2m4_fit_N3_N4"]["6"]["central"]["core_h_snr5_q16_50_84"][1]
    su8 = cost["F2_N2m4_fit_N3_N4"]["8"]["central"]["core_h_snr5_q16_50_84"][1]
    stop_rule = "stop if" in nxt.lower()
    # pilot: 600 warmup sweeps at SU(5) inside a 20-minute chunk, steps 7-15 vs 14-30
    t5 = cost["F2_N2m4_fit_N3_N4"]["5"]["central"]["s_per_sweep"]
    cost["pilot"] = {"t5_s_per_sweep_7_15": t5, "warmup_cpu_s_7_15": 600 * t5, "warmup_cpu_s_14_30": 1200 * t5,
                     "chunk_cpu_s": 1200, "warmup_share_14_30": 1200 * t5 / 1200,
                     "post_warmup_sweeps_7_15": max(0, (1200 - 600 * t5) / t5),
                     "post_warmup_sweeps_14_30": max(0, (1200 - 1200 * t5) / (2 * t5)),
                     "stop_rule_present": stop_rule}
    named = []
    if t4 / kt > 1.5:
        named.append("timing")
    if su6 > 80:
        named.append("su6_ceiling")
    if abs(cost["F1_m4_miss_z"]) > 3:
        named.append("su3_only_projection")
    if not stop_rule:
        named.append("stop_rule")
    out["cost"] = cost

    # 8: verdicts
    wb = out["ward_blindness"]["su4"]
    scope = []
    if wb["blind"]:
        scope.append("ward_phase_blind")
    if kc["su3_reality"]["max_abs_imag"] <= 1e-8:
        scope.append("su3_calibration_is_real_sign")
    if su8 > 80:
        scope.append("plain_reweighting_su8_beyond_80h")
    if abs(cost["F1_m4_miss_z"]) > 3:
        scope.append("projection_missed_m4")
    text_match = {"estimator_reproduction": reproduction_ok,
                  "cutoff_ward_is_frozen_observable": False}
    change = {"grades_pre": g_pre, "grades_aligned": g_al, "verdict_pre": v_pre, "verdict_aligned": v_al,
              "text_match": all(text_match.values()),
              "estimate_before_change": (False if (not fx["su4_estimate_committed_before"]
                                                   and fx["commuting_chunks_at_change"] == 0) else None),
              "su4_incomplete_at_change": fx["su4_incomplete_at_change"]}
    go = dict(kernel=kernel_grade, reflection=reflection_pass(kc), recomputed_verdict=v_al,
              winding=winding_pass(kc), scope_flags=scope, **go_indep)
    grades = {"su3": su3, "change": change, "go": go,
              "cost": {"su5_hours_snr5": su5, "su5_ceiling": 24.0, "named_changes": named}}
    out["text_match_clauses"] = text_match
    out["grades"] = grades
    out["verdicts"] = V.all_verdicts(grades)
    out["complete"] = len(su4_names) == 2 and len(su3_names) == 3
    return out


def main():
    t0, w0 = time.process_time(), time.time()
    load, waited = x24i.wait_for_load()
    out = recompute()
    cpu = time.process_time() - t0
    out["cpu_seconds"], out["load1"], out["load_wait_s"] = cpu, load, waited
    x24i.dump_json(HERE / "results" / "analysis.json", json.loads(json.dumps(out, default=_js)))
    with (HERE / "results" / "cpu_ledger.jsonl").open("a") as fh:
        fh.write(json.dumps({"stage": "analysis", "job": "analysis", "cpu_s": cpu, "wall_s": time.time() - w0,
                             "load1": load, "unix_time": time.time()}, allow_nan=False, sort_keys=True) + "\n")
    print(json.dumps(out["verdicts"]), f"cpu {cpu:.1f}s complete={out['complete']}")
    return out


def kernel_pass(kc):
    tol = DESIGN["probes"]["P2_kernel"]["tolerances"]
    ok = all(c["force_rel_vs_24I_model"] <= tol["force_rel"] and c["force_rel_vs_24I_reference"] <= tol["force_rel"]
             and c["logabs_abs_vs_24I"] <= tol["logabs_abs"] and c["phase_abs_vs_24I_model"] <= tol["phase_abs"]
             and c["phase_abs_vs_24I_reference"] <= tol["phase_abs"] and c["phase_abs_pr_vs_hh"] <= tol["phase_abs"]
             and c["sb_rel_vs_24I"] <= tol["sb_rel"] for c in kc["fixed_configs"])
    ok = ok and all(c["phase_abs_vs_stored"] <= tol["phase_abs"] and c["sb_rel_vs_stored"] <= tol["sb_rel"]
                    for c in kc["chain_endpoints"])
    return "PASS" if ok else "FAIL"


def reflection_pass(kc):
    return "PASS" if all(max(v for k, v in r.items() if k != "N") <= 1e-10 for r in kc["reflection"]) else "FAIL"


def winding_pass(kc):
    return "PASS" if all(max(t["rev_x"], t["rev_p"]) <= 1e-8 for t in kc["trajectories"]) else "FAIL"


def _js(o):
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.floating, np.integer, np.bool_)):
        return o.item()
    if isinstance(o, complex):
        return [o.real, o.imag]
    raise TypeError(type(o))


if __name__ == "__main__":
    main()
