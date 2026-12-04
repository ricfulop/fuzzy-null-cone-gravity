"""Independent port scan, band coverage and Lambda analysis (Probes 2 and 4).

Inputs are the archived 19E paired atoms and response rows (84b24ac) and the
X19E MST gains (427b03c). The bath impedance per g^2 is

  Z_b(nu) = i sum_i (w_i/delta_i) [1/(nu - delta_i + i0) + 1/(nu + delta_i + i0)]

broadened by an even triangle of half-width h, so that
  Re Z_b = (pi/h^2) sum_i (w_i/delta_i) [max(0, h-|nu-delta_i|) + max(0, h-|nu+delta_i|)],
  Im Z_b = (1/h)   sum_i (w_i/delta_i) [f((nu-delta_i)/h) + f((nu+delta_i)/h)],
with f(u) = PV int_{-1}^{1} (1-|s|)/(u-s) ds = (u+1)log|u+1| - 2u log|u| + (u-1)log|u-1|.
"""

import csv
import gzip
import io
import math
from collections import Counter, defaultdict

import numpy as np

from common import F19E, F20E, PRE_20E, RES_20E, T19E, blob, pinned_json
from gain_disk_own import SPIN_LABEL, tables

GUARD = 5e-10
MARGIN = 1e-8
HILBERT_SUP = 1.762747174039086  # max_u |f(u)|, at u = 1/sqrt(2) (gain_disk_own)


def tri_hilbert(u):
    u = np.asarray(u, dtype=float)
    out = np.empty_like(u)
    far = np.abs(u) >= 32.0
    v = 1.0 / u[far]
    v2 = v * v
    # Even moments of the unit triangle: 1/6, 1/15, 1/28, 1/45.
    out[far] = v * (1 + v2 * (1/6 + v2 * (1/15 + v2 * (1/28 + v2 / 45))))
    n = u[~far]

    def xlogx(t):
        safe = np.where(t == 0, 1.0, np.abs(t))
        return np.where(t == 0, 0.0, t * np.log(safe))

    out[~far] = xlogx(n + 1) - 2 * xlogx(n) + xlogx(n - 1)
    return out


def bath_per_g2(nu, delta, wd, h):
    """Return (Re, Im) of Z_b/g^2 at the frequencies nu (cost units)."""
    nu = np.atleast_1d(np.asarray(nu, dtype=float))[:, None]
    lo, hi = nu - delta[None, :], nu + delta[None, :]
    re = (math.pi / h**2) * ((np.clip(h - np.abs(lo), 0, None) + np.clip(h - np.abs(hi), 0, None)) @ wd)
    im = (1 / h) * ((tri_hilbert(lo / h) + tri_hilbert(hi / h)) @ wd)
    return re, im


def band_max_real(delta, wd, h, edge):
    """Exact maximum of the piecewise-linear Re Z_b/g^2 on [-edge, 0].

    The maximum sits at an endpoint or a kernel breakpoint. Each candidate is
    evaluated as a sum of non-negative local terms (lines within h only), so no
    cancellation occurs. A slope sweep was rejected: residual slopes from large
    distant lines produce spurious values (decisions.tsv D07).
    """
    amp = (math.pi / h**2) * wd
    order = np.argsort(np.concatenate((delta, -delta)), kind="stable")
    centers = np.concatenate((delta, -delta))[order]
    amps = np.concatenate((amp, amp))[order]
    xs = np.concatenate((centers - h, centers, centers + h))
    xs = np.unique(np.concatenate((xs[(xs > -edge) & (xs < 0.0)], [-edge, 0.0])))
    lo = np.searchsorted(centers, xs - h, side="right")
    hi = np.searchsorted(centers, xs + h, side="left")
    counts = hi - lo
    if counts.sum() == 0:
        return 0.0
    seg = np.repeat(np.arange(len(xs)), counts)
    offset = np.arange(counts.sum()) - np.repeat(np.cumsum(counts) - counts, counts)
    line = lo[seg] + offset
    contrib = amps[line] * np.clip(h - np.abs(xs[seg] - centers[line]), 0.0, None)
    return float(np.bincount(seg, weights=contrib, minlength=len(xs)).max())


def uncovered(delta, h, edge):
    """Measure of the open band (-edge, 0) where every triangle vanishes (Re Z_b = 0)."""
    centers = np.sort(np.concatenate((delta, -delta)))
    gaps, cursor = [], -edge
    for c in centers:
        left, right = c - h, c + h
        if right <= cursor:
            continue
        if left > cursor:
            gaps.append((cursor, min(left, 0.0)))
        cursor = max(cursor, right)
        if cursor >= 0.0:
            break
    if cursor < 0.0:
        gaps.append((cursor, 0.0))
    gaps = [(a, b) for a, b in gaps if b > a]
    return sum(b - a for a, b in gaps), gaps


def reflection(x, y=0.0):
    return math.hypot(1 - x, y) / math.hypot(1 + x, y)


def ray_window(re, im, gain):
    """Lambda interval in which Lambda*(re + i im) lies in the gain disk, or None.

    The ray from the origin meets the disk (x-C)^2+y^2 <= C^2-1 iff cos(arg) >= 1/C.
    Returns (log10 Lambda_minus, log10 Lambda_plus, cos(arg)*C).
    """
    if re <= 0.0:
        return None, 0.0
    d = (gain - 1) / (gain + 1)
    c = (1 + d * d) / (2 * d)
    r = math.hypot(re, im)
    alpha = re / r
    test = alpha * c
    if test < 1.0:
        return None, test
    mu_plus = test + math.sqrt(test * test - 1)
    return (math.log10(1 / mu_plus) - math.log10(r), math.log10(mu_plus) - math.log10(r)), test


def load():
    rows = list(csv.DictReader(io.StringIO(blob(T19E, F19E + "response.csv").decode())))
    atoms = pinned_json(T19E, F19E + "atoms.json.gz")
    return rows, atoms


def analyse(rows, atoms, gains):
    sampled = gains["sampled_gains"]
    per_mode = gains["per_mode"]
    cache = {}
    out = []
    worst_witness = {"re_rel": 0.0, "im_rel": 0.0, "peak_rel": 0.0}
    bound_checks = {"A19E_ge_exact_band_peak": True, "A19E_ge_all_line_mine": True,
                    "im_bound_holds": True, "max_A_mine_over_A19E": 0.0}
    for r in rows:
        key = f"{SPIN_LABEL[(r['event'], r['draw'])]}|{r['ell']},{r['m']}"
        h = float(r["window_half_width_cost"])
        edge = float(r["band_minus_nu_min"])
        g2 = float(r["g"]) ** 2
        ck = (r["atom_id"], h, edge)
        if ck not in cache:
            atom = atoms[r["atom_id"]]
            delta = np.asarray(atom["positive_delta"], dtype=float)
            w = np.asarray(atom["w_per_g2"], dtype=float)
            assert np.all(delta > 0) and np.all(w >= 0)
            keep = w > 0
            delta, wd = delta[keep], (w / delta)[keep]
            fracs = [f for f, _ in sampled[key]]
            nus = np.array([-(1 - f) * edge for f in fracs])
            re, im = bath_per_g2(nus, delta, wd, h)
            hole, gaps = uncovered(delta, h, edge)
            nearest = [float(np.min(np.abs(np.abs(nu) - delta)) - h) if len(delta) else math.inf
                       for nu in nus]
            cache[ck] = {
                "re": re, "im": im, "fracs": fracs,
                "peak": band_max_real(delta, wd, h, edge),
                "A_mine": 2 * (math.pi / h) * float(wd.sum()),
                "im_sup_mine": 2 * (HILBERT_SUP / h) * float(wd.sum()),
                "hole_fraction": hole / edge, "hole_count": len(gaps),
                "nearest_margin": nearest,
                "witness": bath_per_g2([float(r["witness_k_times_lambda"])], delta, wd, h),
            }
        c = cache[ck]
        wre, wim = (float(c["witness"][0][0]) * g2, float(c["witness"][1][0]) * g2)
        ref_re, ref_im = float(r["witness_ReZ"]), float(r["witness_ImZ"])
        if max(abs(wre), abs(ref_re)) > 1e-280:
            worst_witness["re_rel"] = max(worst_witness["re_rel"],
                                          abs(wre - ref_re) / max(abs(wre), abs(ref_re)))
        else:
            assert wre == ref_re == 0.0
        worst_witness["im_rel"] = max(worst_witness["im_rel"],
                                      abs(wim - ref_im) / max(abs(wim), abs(ref_im)))
        peak = c["peak"] * g2
        ref_peak = float(r["dissipative_peak"])
        if max(peak, ref_peak) > 0:
            worst_witness["peak_rel"] = max(worst_witness["peak_rel"],
                                            abs(peak - ref_peak) / max(peak, ref_peak))
        A19 = float(r["all_line_absorption_upper"])
        A_mine = c["A_mine"] * g2
        bound_checks["A19E_ge_exact_band_peak"] &= A19 >= peak
        bound_checks["A19E_ge_all_line_mine"] &= A19 >= A_mine * (1 - 1e-12)
        bound_checks["im_bound_holds"] &= c["im_sup_mine"] * g2 <= 2 / math.pi * A19 * (1 + 1e-12)
        bound_checks["max_A_mine_over_A19E"] = max(bound_checks["max_A_mine_over_A19E"], A_mine / A19)
        # Lambda analysis for a contact-free (Re Z0 = 0) wall at every sampled frequency.
        windows, phase_fail, hole_fail, lam_lo, lam_hi = [], False, False, -math.inf, math.inf
        samples, hole_margins, failing_tests = [], [], []
        for (frac, gain), re, im, margin in zip(sampled[key], c["re"], c["im"], c["nearest_margin"]):
            g_lo = gain - GUARD
            if g_lo <= 1 + MARGIN:
                continue
            samples.append((g_lo, float(re) * g2, float(im) * g2))
            win, test = ray_window(re * g2, im * g2, g_lo)
            if re == 0.0:
                assert margin > 1e-9 * h, "sample on a triangle edge"
                hole_margins.append(margin / h)
                hole_fail = True
            elif win is None:
                failing_tests.append(test)
                phase_fail = True
            else:
                lam_lo, lam_hi = max(lam_lo, win[0]), min(lam_hi, win[1])
            windows.append((frac, test))
        d_w = per_mode[key]["D_witness"]
        out.append({
            "event": r["event"], "draw": r["draw"], "ell": int(r["ell"]), "m": int(r["m"]),
            "slot": r["map_slot"], "regime": r["coupling_regime"],
            "c_g": r["c_g"], "h": h, "N": r["N"], "B": r["B"], "g2": g2,
            "s_from_g": (32 * math.pi**2 * float(r["c_g"])**2 / g2) if r["c_g"] else None,
            "A19": A19, "A_mine": A_mine, "peak": peak,
            "witness_re": wre, "witness_im": wim,
            "hole_fraction": c["hole_fraction"], "hole_count": c["hole_count"],
            "sample_hole": hole_fail, "sample_phase_fail": phase_fail,
            "fails_every_lambda_at_samples": hole_fail or phase_fail or lam_lo > lam_hi,
            "log10_lambda_lo": lam_lo if not (hole_fail or phase_fail) else None,
            "log10_lambda_hi": lam_hi if not (hole_fail or phase_fail) else None,
            "log10_need_peak": math.log10(d_w / peak) if peak > 0 else None,
            "log10_need_all_line": math.log10(d_w / A19),
            "log10_need_witness": math.log10(d_w / wre) if wre > 0 else None,
            "min_phase_test": min(t for _, t in windows) if windows else None,
            "max_hole_margin_over_h": max(hole_margins) if hole_margins else None,
            "min_failing_phase_test": min(failing_tests) if failing_tests else None,
            "_samples": samples,
        })
    return out, worst_witness, bound_checks


def brute_force(analysis, exponents=np.linspace(-320.0, 300.0, 1241)):
    """Direct check: for every row and every Lambda on a log grid, some sampled
    frequency has guarded loop gain G_lo |R_w(Lambda Z_b)| > 1 when Re Z0 = 0."""
    lam = 10.0 ** exponents
    worst = math.inf
    for a in analysis:
        best = np.zeros_like(lam)
        for g_lo, re, im in a["_samples"]:
            x, y = lam * re, lam * im
            # |R|^2 = 1 - 4x/((1+x)^2 + y^2), evaluated after scaling to avoid overflow.
            s = np.maximum(1.0, np.maximum(np.abs(x), np.abs(y)))
            deficit = 4 * (x / s) / s / (((1 + x) / s)**2 + (y / s)**2)
            loop_minus_one = g_lo * np.sqrt(1 - deficit) - 1
            best = np.maximum(best, loop_minus_one)
        worst = min(worst, float(best.min()))
        if best.min() <= 0:
            return {"all_rows_fail_on_grid": False, "row": [a["event"], a["draw"], a["slot"]]}
    return {"all_rows_fail_on_grid": True, "grid_log10": [float(exponents[0]), float(exponents[-1])],
            "grid_points": len(lam), "rows": len(analysis),
            "min_over_rows_of_min_over_grid_of_max_loop_minus_one": worst}


def classify(d, lam, A, gw, gb, dw_guarded, db):
    """Independent rule set from the 20E frozen decision text; returns (status, bounds)."""
    a = lam * A
    contact = reflection(d)
    radius = 2 * a * math.sqrt(1 + (2 / math.pi)**2) / (1 + d)**2
    nearest_one = min(max(d, 1.0), d + a)
    lower = max(reflection(nearest_one), contact - radius)
    upper = min(1.0, contact + radius)
    low_loop = (gw - GUARD) * lower
    high_peak = (gb + GUARD) * upper
    if d + a < dw_guarded or low_loop > 1:
        status = "FAIL_GUARDED_WITNESS"
    elif d >= db and high_peak <= 1 - MARGIN:
        status = "CLEARS_EMPIRICAL_BAND_PEAK"
    else:
        status = "UNRESOLVED"
    return status, lower, upper, low_loop, high_peak


def rescan(rows, gains):
    pre = pinned_json(PRE_20E, F20E + "prereg_20e.json")
    per_mode = gains["per_mode"]
    counts = Counter()
    groups = defaultdict(list)
    stress_fail = 0
    min_mirror_margin = math.inf
    for r in rows:
        key = f"{SPIN_LABEL[(r['event'], r['draw'])]}|{r['ell']},{r['m']}"
        pm = per_mode[key]
        gw, gb = pm["gain_witness"], pm["gain_band"]
        dw_g = (gw - GUARD - 1) / (gw - GUARD + 1)
        if r["coupling_regime"] != "lead_g2":
            z = complex(float(r["witness_ReZ"]), float(r["witness_ImZ"]))
            if (gw - GUARD) * abs((1 - z) / (1 + z)) > 1:
                stress_fail += 1
            continue
        A = float(r["all_line_absorption_upper"])
        min_mirror_margin = min(min_mirror_margin, (gw - GUARD) * reflection(A) - 1)
        for lam in pre["scan"]["Lambda"]:
            for d in pre["scan"]["ReZ0"]:
                st, lo, hi, ll, hp = classify(d, lam, A, gw, gb, dw_g, pm["D_band"])
                counts[st] += 1
                groups[(r["event"], r["draw"], r["ell"], r["m"], r["map_slot"],
                        r["c_g"], d, lam)].append((st, lo, hi, ll, hp))
    return counts, groups, stress_fail, min_mirror_margin


def compare_table(groups):
    text = gzip.decompress(blob(RES_20E, F20E + "port_table.csv.gz")).decode()
    table = list(csv.DictReader(io.StringIO(text)))
    worst = Counter()
    mismatched_status = 0
    covered = Counter()
    for t in table:
        key = (t["event"], t["draw"], t["ell"], t["m"], t["map_slot"], t["c_g"],
               float(t["contact_re"]), float(t["Lambda"]))
        mine = groups[key]
        assert len(mine) == int(t["underlying_rows"]) == 24
        statuses = "/".join(sorted({m[0] for m in mine}))
        mismatched_status += statuses != t["gain"]
        covered[(t["contact_re"], t["Lambda"], t["map_slot"])] += 24
        for name, value in (("abs_R_all_line_lower", min(m[1] for m in mine)),
                            ("abs_R_all_line_upper", max(m[2] for m in mine)),
                            ("guarded_loop_witness_lower_min", min(m[3] for m in mine)),
                            ("estimated_loop_peak_upper_max", max(m[4] for m in mine))):
            ref = float(t[name])
            scale = max(abs(ref), abs(value), 1e-300)
            worst[name] = max(worst[name], abs(ref - value) / scale)
    return {"table_rows": len(table), "status_mismatches": mismatched_status,
            "max_relative_differences": dict(worst),
            "cells_covered": len(covered),
            "min_comparisons_per_contact_lambda_slot": min(covered.values())}


def summarize(analysis):
    per_slot = {}
    for slot in sorted({a["slot"] for a in analysis}):
        for regime in ("lead_g2", "stress_exact"):
            rs = [a for a in analysis if a["slot"] == slot and a["regime"] == regime]
            alive = [a for a in rs if not a["fails_every_lambda_at_samples"]]
            peak_need = [a["log10_need_peak"] for a in rs if a["log10_need_peak"] is not None]
            entry = {
                "rows": len(rs),
                "rows_with_band_hole": int(sum(a["hole_fraction"] > 0 for a in rs)),
                "rows_with_hole_at_sampled_gain": sum(a["sample_hole"] for a in rs),
                "rows_failing_phase_test_at_sample": sum(a["sample_phase_fail"] for a in rs),
                "rows_failing_every_lambda_at_samples": sum(a["fails_every_lambda_at_samples"] for a in rs),
                "rows_with_nonempty_sampled_lambda_window": len(alive),
                "min_hole_fraction": min(a["hole_fraction"] for a in rs),
                "max_hole_fraction": max(a["hole_fraction"] for a in rs),
                "rows_with_zero_witness_ReZ": sum(a["witness_re"] == 0.0 for a in rs),
                "min_log10_lambda_need_from_band_peak": min(peak_need) if peak_need else None,
                "min_log10_lambda_need_from_all_line_bound": min(a["log10_need_all_line"] for a in rs),
                "max_log10_lambda_need_from_all_line_bound": max(a["log10_need_all_line"] for a in rs),
            }
            if alive:
                entry["min_log10_lambda_lower_sampled_window"] = min(a["log10_lambda_lo"] for a in alive)
                entry["max_log10_lambda_upper_sampled_window"] = max(a["log10_lambda_hi"] for a in alive)
            margins = [a["max_hole_margin_over_h"] for a in rs if a["max_hole_margin_over_h"] is not None]
            tests = [a["min_failing_phase_test"] for a in rs if a["min_failing_phase_test"] is not None]
            entry["rows_failing_by_phase_only"] = sum(
                a["sample_phase_fail"] and not a["sample_hole"] for a in rs)
            entry["min_hole_margin_over_h_among_hole_rows"] = min(margins) if margins else None
            phase_only = [a["min_failing_phase_test"] for a in rs
                          if a["sample_phase_fail"] and not a["sample_hole"]]
            entry["max_phase_test_among_phase_only_rows"] = max(phase_only) if phase_only else None
            entry["max_failing_phase_test"] = max(tests) if tests else None
            if regime == "lead_g2":
                s_vals = [a["s_from_g"] for a in rs]
                entry["log10_s_range"] = [math.log10(min(s_vals)), math.log10(max(s_vals))]
                entry["min_log10_need_peak_over_s"] = min(
                    a["log10_need_peak"] - math.log10(a["s_from_g"]) for a in rs
                    if a["log10_need_peak"] is not None)
            per_slot[f"{regime}|{slot}"] = entry
    return per_slot


def run():
    gains = tables()
    rows, atoms = load()
    analysis, witness_check, bound_checks = analyse(rows, atoms, gains)
    counts, groups, stress_fail, mirror_margin = rescan(rows, gains)
    table = compare_table(groups)
    lead = [a for a in analysis if a["regime"] == "lead_g2"]
    return {
        "rows": len(rows), "lead_rows": len(lead),
        "witness_and_peak_vs_19E": witness_check,
        "all_line_bound_checks": bound_checks,
        "counts": dict(counts), "comparisons": sum(counts.values()),
        "stress_rechecked_fail": stress_fail,
        "min_guarded_mirror_margin_unit_lambda": mirror_margin,
        "table_comparison": table,
        "per_slot": summarize(analysis),
        "every_lead_row_fails_every_lambda_at_samples": all(
            a["fails_every_lambda_at_samples"] for a in lead),
        "lead_rows_failing_every_lambda": sum(a["fails_every_lambda_at_samples"] for a in lead),
        "lead_rows_with_band_hole": int(sum(a["hole_fraction"] > 0 for a in lead)),
        "all_rows_fail_every_lambda_at_samples": all(
            a["fails_every_lambda_at_samples"] for a in analysis),
        "brute_force_lambda_grid": brute_force(analysis),
        "_analysis": analysis,
    }


if __name__ == "__main__":
    import json
    res = run()
    res.pop("_analysis")
    print(json.dumps(res, indent=1, default=str))
