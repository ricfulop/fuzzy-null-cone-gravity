"""Audit X19E probes 2b and 3: recompute all 8,064 frozen response rows with own code.

Inputs: the frozen protocol (inputs/prereg_19e_2baf373.json), 19E's response.csv at
42eb74a (read through git or 19E's mirror, sha256-pinned; used only for comparison), and
the auditor's own Kerr gains (kerr_gains_own.json). Nothing from 19E's code is imported.

For every row the auditor recomputes beta_cost, band edge, witness, coupling, retained
dimension, resolved-atom count, the exact in-band maximum of Re Z, Z at the witness, the
all-line absorption bound, and the gain verdict with the auditor's own barrier gain and
guard. The sampled |Im Z| maximum is recomputed on every row except the hottest slot at
B = 12, where a pinned subset is recomputed (its breakpoint grid is ~10^5 nodes).
"""

import csv
import hashlib
import io
import json
import math
import os
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True

import numpy as np

from geometry_own import kerr_scales, slot_parameters
from retained_own import (Retained, all_line_upper, band_peak_real, band_sampled_imag,
                          impedance_per_g2)

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parent.parent
RESPONSE_SHA = "60895e58a4e186c7631c886fe93dbec0c59decec5d89feee789ad9ea67e54c80"
MIRROR_19E = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
                  "wave19-track19e-kerr-port-lehmann-response-2026-12-03/response.csv")
PLANCK = "(R_A/l_P)/kappa_H"


def load_19e_rows():
    raw = None
    try:
        raw = subprocess.check_output(
            ["git", "-C", str(REPO), "show",
             "42eb74a:exploratory/wave19_track19e_kerr_port_lehmann_response/response.csv"],
            stderr=subprocess.DEVNULL)
    except (subprocess.CalledProcessError, FileNotFoundError):
        raw = MIRROR_19E.read_bytes()
    if hashlib.sha256(raw).hexdigest() != RESPONSE_SHA:
        raise ValueError("19E response.csv does not match the pinned 42eb74a digest")
    return list(csv.DictReader(io.StringIO(raw.decode())))


def frozen():
    return json.loads((ROOT / "inputs" / "prereg_19e_2baf373.json").read_text())


def event_points(pre):
    """(event, draw, spin label for the gain file, spin, source mass) in the frozen order."""
    out = []
    ev = pre["events"]
    gw = ev["GW250114_082203"]
    lo_m, med_m, hi_m = gw["final_mass_source"]
    lo_a, med_a, hi_a = gw["final_spin"]
    out.append(("GW250114_082203", "median", "GW250114_median", med_a, med_m))
    for sname, a, slabel in (("lo", lo_a, "GW250114_spin_lo"), ("hi", hi_a, "GW250114_spin_hi")):
        for mname, mass in (("lo", lo_m), ("hi", hi_m)):
            out.append(("GW250114_082203", f"spin_{sname}_mass_{mname}", slabel, a, mass))
    out.append(("GW150914", "median", "GW150914", ev["GW150914"]["a"], ev["GW150914"]["M_source"]))
    out.append(("GW190519_153544", "median", "GW190519_153544", ev["GW190519_153544"]["a"],
                ev["GW190519_153544"]["M_source"]))
    return out


def guard_for(mode_gain):
    """Auditor guard: max(5e-10 floor of the frozen rule, 10x the two-route flux mismatch
    at the witness, 10x the dps/nmax convergence difference recorded in the gain file)."""
    best = [s for s in mode_gain["samples"] if s["fraction"] == mode_gain["best_fraction"]][0]
    conv = mode_gain.get("convergence_delta", 0.0)
    return max(5e-10, 10 * best["flux_mismatch"], 10 * conv)


def run(imag_subset_stride=7):
    pre = frozen()
    gains = json.loads((ROOT / "kerr_gains_own.json").read_text())
    rows19 = load_19e_rows()
    index19 = {(r["event"], r["draw"], r["ell"], r["m"], r["map_slot"], r["N"], r["B"], r["B_ext"],
                r["c_g"], r["window_half_width_cost"]): r for r in rows19}
    baths = {}
    measures = {}
    peaks = {}
    out_rows = []
    stats = {}
    n_imag = 0

    def bath(rank, budget, ell):
        key = (rank, budget, ell)
        if key not in baths:
            baths[key] = Retained(rank, budget, ell)
        return baths[key]

    for event, draw, slabel, spin, mass in event_points(pre):
        print(f"{event} {draw}: rows so far {len(out_rows)}", file=sys.stderr, flush=True)
        sc = kerr_scales(spin, mass)
        for ell, m in pre["modes"]:
            mg = gains["spins"][slabel]["modes"][f"{ell},{m}"]
            barrier = mg["best_gain"]
            guard = guard_for(mg)
            omega_w = mg["best_fraction"] * m * sc["Omega_H"]
            for slot in pre["rotating_time"]["maps_in_M_units"]:
                lam = sc["maps"][slot]
                beta, edge, witness = slot_parameters(sc, lam, m, omega_w)
                for rank, budget, bext in pre["surrogate"]["regulators_N_B_Bext"]:
                    b = bath(rank, budget, ell)
                    for regime in ("lead_g2", "stress_exact"):
                        gdiag = 0.0 if regime == "lead_g2" else pre["g"]["stress_g"]
                        mkey = (rank, budget, ell, gdiag, beta)
                        if mkey not in measures:
                            measures[mkey] = b.measure(gdiag, beta)
                        delta, w, coal, p0 = measures[mkey]
                        slots = pre["g"]["c_g_slots"] if regime == "lead_g2" else [None]
                        for width in pre["renormalization"]["half_widths_cost"]:
                            pkey = (mkey, edge, width, witness)
                            if pkey not in peaks:
                                dpk = band_peak_real(edge, delta, w, width)
                                zw = impedance_per_g2(witness, delta, w, width)[0]
                                do_imag = not (slot == PLANCK and budget == 12) or \
                                    (len(peaks) % imag_subset_stride == 0)
                                xi = band_sampled_imag(edge, delta, w, width, witness) if do_imag else None
                                peaks[pkey] = (dpk, zw, xi)
                            dpk, zw, xi = peaks[pkey]
                            for c_g in slots:
                                g = gdiag if c_g is None else c_g * sc["g_over_cg"]
                                up = all_line_upper(beta, width, b.force_frob2, g)
                                zwit = zw * g * g
                                wall = abs((1 - zwit) / (1 + zwit))
                                loop = barrier * wall
                                if regime == "lead_g2":
                                    wall_min = (1 - up) / (1 + up) if up < 1 else 0.0
                                    lower = (barrier - guard) * wall_min
                                    status = "FAIL_EXACT_FINITE_G_BOUND" if lower > 1 else (
                                        "FAIL_WITNESS" if loop - guard > 1 else "NO_FAIL")
                                else:
                                    lower = None
                                    status = "FAIL_WITNESS" if loop - guard > 1 else "NO_FAIL"
                                key19 = (event, draw, str(ell), str(m), slot, str(rank), str(budget),
                                         str(bext), "" if c_g is None else str(float(c_g)), str(width))
                                ref = index19[key19]
                                mine = {"beta_cost": beta, "band_minus_nu_min": edge,
                                        "witness_k_times_lambda": witness, "g": g,
                                        "dimension": b.dim, "atoms_total_count": len(delta),
                                        "dissipative_peak_per_g2": dpk,
                                        "witness_ReZ": zwit.real, "witness_ImZ": zwit.imag,
                                        "all_line_absorption_upper": up,
                                        "witness_loop_gain": loop}
                                if xi is not None:
                                    mine["reactive_abs_peak_per_g2_sampled"] = xi
                                    n_imag += 1
                                for k, v in mine.items():
                                    rv = float(ref[k])
                                    scale = max(abs(rv), abs(v))
                                    rel = 0.0 if scale == 0 else abs(v - rv) / scale
                                    if k in ("witness_ReZ", "witness_ImZ") and scale < 1e-60:
                                        rel = 0.0 if abs(v - rv) < 1e-60 else rel
                                    sk = (k, regime)
                                    if rel > stats.get(sk, (-1, None))[0]:
                                        stats[sk] = (rel, ref["measurement_id"], v, rv)
                                out_rows.append({
                                    "event": event, "draw": draw, "ell": ell, "m": m, "map_slot": slot,
                                    "N": rank, "B": budget, "B_ext": bext, "regime": regime,
                                    "c_g": c_g, "half_width": width, "g": g, "beta_cost": beta,
                                    "dissipative_peak": dpk * g * g, "all_line_upper": up,
                                    "witness_ReZ": zwit.real, "witness_loop_gain": loop,
                                    "barrier_gain": barrier, "guard": guard,
                                    "exact_lower": lower, "status": status,
                                    "status_19e": ref["gain_status"],
                                    "D_need_witness": (barrier - 1) / (barrier + 1),
                                    "D_need_band": (mg["band_max"]["gain"] - 1) / (mg["band_max"]["gain"] + 1),
                                })
    return out_rows, stats, n_imag


def summarize(out_rows, stats, n_imag):
    lead = [r for r in out_rows if r["regime"] == "lead_g2"]
    stress = [r for r in out_rows if r["regime"] == "stress_exact"]
    per_slot = {}
    for slot in sorted({r["map_slot"] for r in out_rows}):
        for regime, sub in (("lead_g2", lead), ("stress_exact", stress)):
            rs = [r for r in sub if r["map_slot"] == slot]
            dmax = max(r["dissipative_peak"] for r in rs)
            upmax = max(r["all_line_upper"] for r in rs)
            # orders of magnitude between the needed Ohmic damping at the witness and the
            # largest in-band dissipation anywhere on that slot (closest approach)
            gaps = [math.log10(r["D_need_witness"] / r["dissipative_peak"]) if r["dissipative_peak"] > 0
                    else float("inf") for r in rs]
            finite = [x for x in gaps if math.isfinite(x)]
            per_slot[f"{regime}|{slot}"] = {
                "rows": len(rs), "max_in_band_ReZ": dmax, "max_all_line_upper": upmax,
                "closest_orders_short": min(finite) if finite else None,
                "rows_with_zero_in_band_ReZ": len(gaps) - len(finite),
                "fail_count": sum(r["status"].startswith("FAIL") for r in rs)}
    margin = min((r["exact_lower"] if r["exact_lower"] is not None else r["witness_loop_gain"] - r["guard"])
                 for r in out_rows) - 1
    return {
        "row_count": len(out_rows),
        "lead_rows": len(lead), "stress_rows": len(stress),
        "lead_fail_exact_bound": sum(r["status"] == "FAIL_EXACT_FINITE_G_BOUND" for r in lead),
        "stress_fail_witness": sum(r["status"] == "FAIL_WITNESS" for r in stress),
        "all_fail": all(r["status"].startswith("FAIL") for r in out_rows),
        "status_agrees_with_19e": all(r["status"] == r["status_19e"] for r in out_rows),
        "max_all_line_upper_lead": max(r["all_line_upper"] for r in lead),
        "min_guarded_margin_above_unity": margin,
        "max_guard": max(r["guard"] for r in out_rows),
        "per_slot": per_slot,
        "imag_rows_recomputed": n_imag,
        "max_relative_difference_vs_19e": {f"{k}|{reg}": v[0] for (k, reg), v in sorted(stats.items())},
        "worst_rows": {f"{k}|{reg}": [v[1], v[2], v[3]] for (k, reg), v in sorted(stats.items())},
    }


def write_rows(out_rows, path):
    """Own per-row results, gzip CSV with a fixed mtime so reruns are byte-identical."""
    import gzip
    cols = ["event", "draw", "ell", "m", "map_slot", "N", "B", "B_ext", "regime", "c_g", "half_width",
            "g", "beta_cost", "dissipative_peak", "all_line_upper", "witness_ReZ", "witness_loop_gain",
            "barrier_gain", "guard", "exact_lower", "status", "status_19e", "D_need_witness",
            "D_need_band"]
    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(cols)
    for r in out_rows:
        writer.writerow(["" if r[c] is None else (repr(float(r[c])) if isinstance(r[c], (float, np.floating))
                                                   else r[c]) for c in cols])
    with open(path, "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as handle:
            handle.write(buf.getvalue().encode())


if __name__ == "__main__":
    import os
    import time
    while os.getloadavg()[0] > 24:
        print(f"load {os.getloadavg()[0]:.1f} > 24, waiting", flush=True)
        time.sleep(30)
    rows, st, ni = run()
    summary = summarize(rows, st, ni)
    write_rows(rows, ROOT / "response_rows_own.csv.gz")
    (ROOT / "response_audit.json").write_text(json.dumps(summary, indent=2, sort_keys=True,
                                                         allow_nan=False) + "\n")
    print(json.dumps(summary, indent=1, allow_nan=False))
