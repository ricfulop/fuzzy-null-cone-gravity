"""Derive all criterion grades from saved observations."""
import json

import numpy as np

from kernel.model import Model
from sampler import chain_files
from shape_diagnostics import NAMES, iso_rows
from stats import block_size, blocks, jack_error, safe_z, summary
from storage import DESIGN, ROOT


def read_chain(name, burn=True):
    rows, metas = [], []
    expected = 0
    for path in chain_files(name):
        with np.load(path, allow_pickle=False) as saved:
            meta = json.loads(str(saved["metadata"]))
            data = saved["rows"]
            assert len(data) == meta["end"] - meta["start"]
            assert meta["start"] == expected and np.isfinite(data).all()
            assert meta["config"] == DESIGN["chains"][name]
            expected += len(data)
            metas.append(meta)
            rows.append(data)
    offset = DESIGN["chains"][name]["burn"] if burn else 0
    return (np.concatenate(rows)[offset:] if rows else np.empty((0, 6 + len(NAMES)))), metas


def traversals(r, thresholds):
    low, high = thresholds
    state, crossings = 0, 0
    for value in r:
        label = -1 if value <= low else 1 if value >= high else 0
        if label:
            crossings += int(label == -state)
            state = label
    return crossings


def compare_delta(delta, error, scale):
    limit = np.maximum.reduce([3.5*error, .05 * np.abs(scale), np.full_like(error, .005)])
    return np.abs(delta) <= limit


def grade_check(value):
    return "OPEN" if value is None else ("PASS" if value else "FAIL")


def analyze_chain(raw, metas, n, cutoffs=None, bands=None):
    d = n*n - 1
    if len(raw) < 2:
        return {"measurements": len(raw), "ward_pass": False, "double": None, "tau": {},
                "cpu_seconds": metas[-1]["total_cpu"] if metas else 0,
                "control_qualified": False, "mobile": False, "blocks_pass": None}
    size, taus = block_size(raw)
    shared = raw[:len(raw)//(2*size)*(2*size)]
    nominal = blocks(shared, size)
    double = blocks(shared, 2 * size)
    accept, bad = raw[:, 2:4].mean(axis=0)
    target = 18*d
    if bands is None:
        bands = np.quantile(raw[:, 7], [.25, .75])
    crossing_count = [traversals(half[:, 7], bands) for half in np.array_split(raw, 2)]
    timing = metas[-1]["total_cpu"] if metas else 0
    base_qualified = double is not None and accept >= .50 and bad <= .01 and min(crossing_count) >= 2
    nonconstant = np.max(np.ptp(raw[:, :2], axis=0)) > 1e-12
    estimate = summary(double, target)
    ward = estimate is not None and all(estimate[key] is not None and estimate[key] <= 3.5
                                       for key in ("ward_pq_z", "ward_rw_z"))
    block_pass, ratios, radial = None, {}, []
    min_snr = None
    if double is not None:
        phases = [nominal["phase_snr"], double["phase_snr"]]
        if all(p is not None for p in phases):
            min_snr = min(phases)
        if double["rw"] is not None and nominal["rw"] is not None:
            smaller = np.r_[nominal["phase_se"], nominal["pq_se"], nominal["rw_se"]]
            larger = np.r_[double["phase_se"], double["pq_se"], double["rw_se"]]
            both_zero = (smaller < 1e-12) & (larger < 1e-12)
            block_pass = bool(np.all(both_zero | ((larger >= .5 * smaller) & (larger <= 2 * smaller))))
            ratios = dict(zip(["phase"] + ["pq_" + s for s in NAMES] + ["rw_" + s for s in NAMES],
                              [None if e <= 1e-12 else float(f/e) for e, f in zip(smaller, larger)]))
        if cutoffs is not None:
            # The unrestricted Ward stationarity control keeps the pre-refresh action.
            # A radial cut needs the Ward value at the same configuration as the radius.
            aligned = shared.copy()
            aligned[:, 6] = 4 * shared[:, 9] * (n * shared[:, 8])**2
            aligned_full = blocks(aligned, 2 * size)
            for cutoff in cutoffs:
                restricted = blocks(aligned, 2 * size, aligned[:, 7] <= cutoff)
                if restricted is None or restricted["rw"] is None or aligned_full["rw"] is None:
                    radial.append({"cutoff": cutoff, "pass": None})
                    continue
                delta = np.r_[restricted["phase"].real - aligned_full["phase"].real,
                              restricted["rw"] - aligned_full["rw"]]
                differences = np.column_stack((
                    restricted["phase_del"].real - aligned_full["phase_del"].real,
                    restricted["rw_del"] - aligned_full["rw_del"]))
                error = jack_error(differences)
                scale = np.r_[aligned_full["phase"].real, aligned_full["rw"]]
                passes = compare_delta(delta, error, scale)
                radial.append({"cutoff": cutoff, "removed": restricted["n"] - restricted["used"],
                               "pass": bool(passes.all()), "details": dict(zip(["phase"] + NAMES,
                               [[float(a), float(b), bool(c)] for a, b, c in zip(delta, error, passes)])),
                               "ward_aligned_uncut": float(aligned_full["rw"][0]),
                               "estimate": summary(restricted, target)})
    return {
        "N": n, "measurements": len(raw), "chunks": len(metas), "cpu_seconds": timing,
        "acceptance": accept, "numerical_failure_rate": bad, "block_size": size, "tau": taus,
        "nominal": summary(nominal, target), "double": estimate, "snr_min": min_snr,
        "unblocked_phase": raw[:, :2].mean(axis=0).tolist(),
        "unblocked_ward_pq": float(raw[:, 6].mean()),
        "phase_max_from_one": float(np.max(np.abs(raw[:, 0] - 1 + 1j * raw[:, 1]))),
        "phase_negative_count": int((raw[:, 0] < 0).sum()),
        "path_steps": {"abs_max_increment": raw[:, 4].max(),
                       "accepted_paths_with_increment_ge_pi_over_two": int((raw[:, 4] >= np.pi/2).sum()),
                       "nonzero_discrete_wraps": int(np.count_nonzero(raw[:, 5]))},
        "bands": list(bands), "traversals_by_half": crossing_count,
        "control_qualified": bool(base_qualified),
        "mobile": bool(base_qualified and nonconstant),
        "ward_pass": bool(base_qualified and ward),
        "blocks_pass": block_pass, "block_se_ratios": ratios, "radial_cutoff_comparison": radial,
        "radial_quantiles": dict(zip(["0.5", "0.9", "0.95", "0.99", "0.995", "0.999", "1"],
                                   np.quantile(raw[:, 7], [.5, .9, .95, .99, .995, .999, 1]))),
    }


def calibration():
    result = {}
    for name, n in (("su2", 2), ("su3", 3)):
        raw, metas = read_chain(name)
        result[name] = analyze_chain(raw, metas, n)
    truncated, _ = read_chain("su2")
    if len(truncated) >= 100:
        result["negative_truncation"] = analyze_chain(truncated[:100], [], 2)["double"] is None
    else:
        result["negative_truncation"] = None
    return result


def su4_evidence():
    names = ("su4_spread", "su4_commuting")
    pairs = [read_chain(name) for name in names]
    pooled = np.concatenate([p[0][:, 7] for p in pairs])
    cutoffs = np.quantile(pooled, [.995, .999]) if len(pooled) else None
    bands = np.quantile(pooled, [.25, .75]) if len(pooled) else None
    chains = [analyze_chain(raw, meta, 4, cutoffs, bands) for raw, meta in pairs]
    a, b = chains
    ready = a["double"] is not None and b["double"] is not None
    all_mob = a["mobile"] and b["mobile"]
    mobility = grade_check(all_mob if ready else None)
    snrs = [c.get("snr_min") for c in chains]
    phase = "OPEN"
    if all(s is not None for s in snrs):
        phase = "FAIL" if min(snrs) < 2 else "MARGINAL" if min(snrs) < 5 else "PASS"
    comparison = {}
    if ready:
        x, y = a["double"], b["double"]
        dist = np.linalg.norm(np.array(x["phase"]) - y["phase"])
        comparison["phase"] = safe_z(dist, np.hypot(x["phase_se"], y["phase_se"]))
        for key in NAMES:
            u, v = x["observables"][key]["rw"], y["observables"][key]["rw"]
            comparison[key] = safe_z(u[0] - v[0], np.hypot(u[1], v[1])) if u and v else None
    start = grade_check(all(z <= 3.5 for z in comparison.values())
                        if comparison and None not in comparison.values() else None)
    ward = grade_check(all(c["ward_pass"] for c in chains) if ready and all_mob else None)
    stability = [c["blocks_pass"] for c in chains]
    bgrade = grade_check(all(stability) if None not in stability else None)
    radial = [c.get("radial_cutoff_comparison", []) for c in chains]
    cgrade = "OPEN"
    if all(r and r[0].get("removed", 0) >= 20 and all(c["pass"] is not None for c in r) for r in radial):
        cgrade = grade_check(all(c["pass"] for r in radial for c in r))
    return {"chains": dict(zip(names, chains)), "start_z": comparison,
            "grades": {"mobility": mobility, "phase": phase, "start": start,
                       "ward": ward, "blocks": bgrade, "cutoffs": cgrade}}


def distribution(values, w, control):
    """Shared bins with every observation retained in the checkpoint."""
    out = {}
    for j, name in enumerate(NAMES):
        low, high = min(values[:, j].min(), control[:, j].min()), max(values[:, j].max(), control[:, j].max())
        if high - low < 1e-12:
            low, high = low - .005, high + .005
        bins = np.linspace(low, high, 65)
        real_total = w.real.sum()
        pq = np.histogram(values[:, j], bins=bins)[0] / len(values)
        iso = np.histogram(control[:, j], bins=bins)[0] / len(control)
        rw = (np.histogram(values[:, j], bins=bins, weights=w.real)[0] / real_total
              if abs(real_total) > 1e-12 else None)
        out[name] = {
            "edges": bins.tolist(),
            "pq_mass": pq.tolist(), "control_mass": iso.tolist(),
            "rw_mass": rw.tolist() if rw is not None else None,
            "max_cumulative_difference_from_control": {
                "pq": float(np.max(np.abs(np.cumsum(pq - iso)))),
                "rw": float(np.max(np.abs(np.cumsum(rw - iso)))) if rw is not None else None,
            },
        }
    return out


def shape_evidence():
    output = {}
    for n in (3, 4):
        path = ROOT / "chains" / f"polarized_su{n}.npz"
        if path.exists():
            with np.load(path, allow_pickle=False) as a:
                v, w, c = a["values"], a["phase"], a["control"]
                output[f"polarized_su{n}"] = {"count": len(v), "distributions": distribution(v, w, c)}
    for name, cfg in DESIGN["chains"].items():
        raw, _ = read_chain(name)
        if len(raw):
            w = raw[:, 0] + 1j * raw[:, 1]
            v = raw[:, 6:]
            c = iso_rows(Model(cfg["N"]), v[:, 1], 24011)
            output[name] = {"count": len(v), "distributions": distribution(v, w, c)}
    return output
