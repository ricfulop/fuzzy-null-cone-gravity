"""Replay 21D without network, GW strain, or external Python dependencies."""

import csv
import gzip
import hashlib
import json
import math
import os
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path

from walls import (GUARD, LABEL, ONE, ZERO, amplitude_enclosure, amplitude_square,
                   band_amplitude_upper, compare_sample,
                   enumerate_members, independent_modulus, wave_reflection)

HERE = Path(__file__).resolve().parent
INPUTS = HERE / "inputs"
OVERLAPS = tuple(map(Q, ("0", "1", "1e60", "1e66")))
LOSS_PAD = 1 + Q("1e-11")
PASS_NUMERICAL = "empirical_peak_envelope_clear"
FAIL_WITNESS = "guarded_witness_failure"
UNRESOLVED = "unresolved"
FINDINGS = {
    "CRITICAL": [],
    "MAJOR": [],
    "MINOR": [],
    "VERIFIED_PASS": ["V1", "V2", "V3", "V4", "V5"],
    "OPEN": ["O1", "O2", "O3", "O4"],
}
# A fail on one frozen remnant suffices to disqualify a member across all three.
# Every open partial-echo postulate below still has an unclosed Kerr-level gate.
CLOSURE = {
    "P-M": "Exact null echo control; physical continuation is used only in the classical horizon limit.",
    "P-D": "Fixed-offset qualitative Dirichlet result; unquantified data and time at extreme Brown–York conditioning.",
    "P-B": "Reduced causal load only; covariant boundary constraints, Kerr map and quantitative finite-offset gravity IBVP open.",
    "P-AQ": "Reduced causal load only; Kerr tensor action and constraints, physical width and profile, quantitative gravity IBVP open.",
    "P-II": "Reduced traction and trace ensemble fixed by fiat; perturbed York/mixed constraint closure, canonical Kerr map and quantitative IBVP open.",
    "P-FN": "FN constraint-compatible curvature data and local existence in the original gauge theorem; finite-offset quantitative lifetime and curvature-to-Kerr-flux/action match open.",
}


def load(path):
    return json.loads(path.read_text(), parse_float=Q)


def csv_rows(name):
    with gzip.open(INPUTS / name, "rt", encoding="utf-8", newline="") as file:
        return list(csv.DictReader(file))


def verify_inputs():
    manifest = load(INPUTS / "manifest.json")
    for name, entry in manifest.items():
        blob = (INPUTS / name).read_bytes()
        assert hashlib.sha256(blob).hexdigest() == entry["copy_sha256"], name
        original = gzip.decompress(blob) if entry["repacked_gzip"] else blob
        assert hashlib.sha256(original).hexdigest() == entry["original_sha256"], name
    return manifest


def port_key(row):
    return tuple(str(row[key]) for key in ("event", "draw", "ell", "m", "map_slot"))


def parent_key(row):
    return (*port_key(row), row["c_g"])


def mode_data(freeze):
    geometry = load(INPUTS / "geometry.json")
    spins = load(INPUTS / "kerr_gains_own.json")["spins"]
    prior_frozen = load(INPUTS / "prereg_20e.json")
    gains = {port_key(row): row for row in prior_frozen["D_need"]["rows"]}
    q_spin = load(INPUTS / "posterior_audit.json")["primary_quantiles"]["final_spin"]
    assert q_spin == list(map(Q, freeze["conditional_template"]["GW250114_spin_q05_q50_q95"]))
    modes = {}
    unique = set()
    for draw in geometry:
        event, name = draw["key"].split("/")
        spin_key = event
        if event == "GW250114_082203":
            label = "_".join(name.split("_")[:2]) if name != "median" else name
            spin_key = "GW250114_" + label
        spin = spins[spin_key]
        assert spin["a"] == draw["spin"]
        for mode, record in spin["modes"].items():
            ell, m = mode.split(",")
            key = (event, name, ell, m)
            x_sq = (int(m)*spin["a"])**2 / (1-spin["a"]**2)
            samples = [("grid", p) for p in record["samples"]]
            samples.extend((label, record[label])
                           for label in ("near_bottom", "near_corotation", "band_max"))
            data = [{**point, "label": label,
                     "x_sq": x_sq*(1-point["fraction"])**2} for label, point in samples]
            modes[key] = {
                "x_max_sq": x_sq,
                "samples": data,
                "witness": next(p for p in data if p["fraction"] == record["best_fraction"]),
                "peak": record["band_max"]["gain"],
            }
            for slot in draw["lambda_by_slot"]:
                frozen_row = gains[(*key, slot)]
                assert frozen_row["gain_witness"] == record["best_gain"]
                assert frozen_row["gain_band_estimate"] == modes[key]["peak"]
            unique.update((spin_key, mode, row["fraction"]) for row in data)
    assert len(unique) == 120 and len(modes) == 21
    assert sum(len(data["samples"]) for data in modes.values()) == 168
    return modes, gains, geometry


def archives(gains):
    parent = csv_rows("track19e_response.csv.gz")
    audit = csv_rows("response_rows_own.csv.gz")
    table = csv_rows("port_table.csv.gz")
    row_id = ("N", "B", "B_ext")
    audit_key = {(parent_key(r), *(r[k] for k in row_id), r["regime"], Q(r["half_width"])): r
                 for r in audit}
    assert len(audit_key) == len(audit) == len(parent) == 8064
    original_groups = defaultdict(list)
    original_status = Counter()
    numeric_gap = None
    for row in parent:
        regime = row["coupling_regime"]
        key = parent_key(row)
        pair = audit_key.pop((key, *(row[k] for k in row_id), regime,
                              Q(row["window_half_width_cost"])))
        assert row["gain_status"] == pair["status"] == pair["status_19e"]
        A = Q(row["all_line_absorption_upper"])
        independent_A = Q(pair["all_line_upper"])
        assert abs(A-independent_A) <= Q("1e-12")*max(A, independent_A)
        assert 0 <= Q(row["witness_ReZ"]) <= A
        assert abs(Q(row["witness_ImZ"])) <= A
        assert Q(pair["barrier_gain"]) == gains[key[:5]]["gain_witness"]
        # Independent direct complex-witness check in impedance space at unit overlap.
        d, y = Q(row["witness_ReZ"]), Q(row["witness_ImZ"])
        r_sq = ((1-d)**2+y*y) / ((1+d)**2+y*y)
        assert compare_sample(Q(pair["barrier_gain"]), (r_sq, r_sq)) == "fails"
        if regime == "lead_g2":
            upper = A*LOSS_PAD
            lower_gain = (Q(pair["barrier_gain"])-GUARD)*(1-upper)/(1+upper)
            numeric_gap = lower_gain-1 if numeric_gap is None else min(numeric_gap, lower_gain-1)
        original_status[regime] += 1
        original_groups[(key, regime)].append(max(A, independent_A)*LOSS_PAD)
    assert not audit_key

    # Map each old 20E aggregate to its inherited 24-member bath envelope.
    # Contact is replaced by the candidate rather than stacked on top of it.
    table_groups = defaultdict(Counter)
    for row in table:
        key = parent_key(row)
        overlap = Q(row["Lambda"])
        contact = Q(row["contact_re"])
        assert overlap in OVERLAPS and Q(row["ReZ_all_line_lower"]) == contact
        group = original_groups[(key, "lead_g2")]
        assert int(row["underlying_rows"]) == len(group) == 24
        archived_upper = Q(row["ReZ_all_line_upper"])
        assert abs(archived_upper-(contact+overlap*max(group))) <= Q("2e-11")*(1+archived_upper)
        assert Q(row["D_need_witness"]) == gains[key[:5]]["D_need_witness"]
        assert Q(row["D_need_band_estimate"]) == gains[key[:5]]["D_need_band_estimate"]
        table_groups[overlap][key] += 1
    assert len(table) == 9072
    assert all(len(groups) == 252 and set(groups.values()) == {9} for groups in table_groups.values())

    return ({k: sorted(v) for k, v in original_groups.items()}, table_groups,
            original_status, float(numeric_gap))


def perturbation_limits(witness_gain, witness_r, peak_gain, band_r):
    # |R(Z+Lambda Zb)-R(Z)| <= 2 |Lambda Zb| <= 4 Lambda A.
    fail_below = (witness_r - 1/(witness_gain-GUARD))/4
    pass_at_most = (1/(peak_gain+GUARD) - band_r)/4
    return fail_below, pass_at_most


def count_row_classes(values, overlap, fail_below, pass_at_most):
    if overlap == 0:
        return {
            FAIL_WITNESS: len(values) if 0 < fail_below else 0,
            PASS_NUMERICAL: len(values) if 0 <= pass_at_most else 0,
            UNRESOLVED: len(values) if fail_below <= 0 and pass_at_most < 0 else 0,
        }
    fails = bisect_left(values, fail_below/overlap)
    clears = bisect_right(values, pass_at_most/overlap)
    assert not (fails and clears), "Contradictory inherited comparisons"
    return {FAIL_WITNESS: fails, PASS_NUMERICAL: clears,
            UNRESOLVED: len(values)-fails-clears}


def surrogate_scan(name, params, modes, original, table):
    limits = {}
    for key, data in modes.items():
        witness = data["witness"]
        lo = amplitude_enclosure(amplitude_square(name, params, witness["x_sq"]))[0]
        hi = band_amplitude_upper(name, params, data["x_max_sq"])
        limits[key] = perturbation_limits(witness["gain"], lo, data["peak"], hi)
    output = {}
    for overlap, label in zip(OVERLAPS, ("0", "1", "1e60", "1e66")):
        summaries = {kind: Counter() for kind in
                     ("lead_g2", "stress_exact", "20E_distinct", "20E_aggregates")}
        # The ideal clamp still fixes the velocity when a finite admittance is added.
        wall_overlap = ZERO if name == "P-D" else overlap
        for (key, kind), values in original.items():
            result = count_row_classes(values, wall_overlap, *limits[key[:4]])
            summaries[kind].update(result)
        for key, count in table[overlap].items():
            upper = original[(key, "lead_g2")][-1]
            result = count_row_classes([upper], wall_overlap, *limits[key[:4]])
            summaries["20E_distinct"].update(result)
            summaries["20E_aggregates"].update({k: v*count for k, v in result.items()})
        output[label] = {k: dict(v) for k, v in summaries.items()}
    return output


def candidate_screen(name, params, modes):
    numeric_loop, numeric_r, statuses = [], [], Counter()
    certified_relative, band_upper_margins = [], []
    by_draw = defaultdict(Counter)
    discrepancy = 0.0
    for key, data in modes.items():
        x_max_sq = data["x_max_sq"]
        band_r = band_amplitude_upper(name, params, x_max_sq)
        band_upper_margins.append((data["peak"]+GUARD)*band_r - 1)
        for point in data["samples"]:
            g, x_sq = point["gain"], point["x_sq"]
            square = amplitude_square(name, params, x_sq)
            x = math.sqrt(float(x_sq))
            reflection = wave_reflection(name, params, x)
            image = abs(reflection)
            check = independent_modulus(name, params, x, x_sq)
            discrepancy = max(discrepancy, abs(image-check))
            # Forward response and the independent amplitude route must both be passive.
            assert image <= 1+2e-14 and abs(image-check) < 2e-14
            status = compare_sample(g, square)
            statuses[status] += 1
            by_draw["/".join(key[:2])][status] += 1
            numeric_loop.append(float(g)*image - 1)
            numeric_r.append(image)
            certified_relative.append((((g-GUARD)**2*square[0]-1),
                                       ((g+GUARD)**2*square[1]-1)))
    return {
        "label": LABEL, "candidate": name, "parameters": list(params),
        "sample_counts": dict(statuses),
        "per_draw_counts": {k: dict(v) for k, v in by_draw.items()},
        "reflectivity_amplitude_numerical_range": [min(numeric_r), max(numeric_r)],
        "worst_sampled_signed_loop_margin_numerical": max(numeric_loop),
        "largest_guarded_lower_squared_loop_minus_one": float(max(a for a, _ in certified_relative)),
        "largest_guarded_upper_squared_loop_minus_one": float(max(b for _, b in certified_relative)),
        "guarded_band_peak_envelope_cleared_pairs": sum(a <= 0 for a in band_upper_margins),
        "guarded_band_peak_envelope_worst_signed_loop_margin": float(max(band_upper_margins)),
        "independent_max_absolute_amplitude_discrepancy": discrepancy,
    }


def summarize_candidates(members):
    summary = {}
    for name, note in CLOSURE.items():
        group = [row for row in members if row["candidate"] == name]
        survives = [row for row in group if not row["sample_counts"].get("fails")]
        status = ("FAIL" if name == "P-M" or not survives else "UNDETERMINED")
        summary[name] = {
            "label": LABEL,
            "outcome": status,
            "members": len(group),
            "members_with_a_guarded_failure_in_168_samples": len(group)-len(survives),
            "members_clearing_all_168_guarded_samples": sum(
                row["sample_counts"].get("clears") == 168 for row in group),
            "members_clearing_all_21_empirical_peak_envelopes": sum(
                row["guarded_band_peak_envelope_cleared_pairs"] == 21 for row in group),
            "best_to_worst_member_max_sampled_signed_loop_margin_numerical": [
                min(row["worst_sampled_signed_loop_margin_numerical"] for row in group),
                max(row["worst_sampled_signed_loop_margin_numerical"] for row in group),
            ],
            "best_to_worst_empirical_peak_envelope_signed_loop_margin": [
                min(row["guarded_band_peak_envelope_worst_signed_loop_margin"] for row in group),
                max(row["guarded_band_peak_envelope_worst_signed_loop_margin"] for row in group),
            ],
            "disposition": note,
        }
    return summary


def handoff(freeze, candidates, context):
    fixed_passes = [k for k, rec in candidates.items() if rec["outcome"] == "PARAMETER-FIXED-PASS"]
    family_passes = [k for k, rec in candidates.items() if rec["outcome"] == "FAMILY-PASS"]
    return {
        "schema": "wave21.track21d.handoff.1",
        "label": LABEL,
        "prereg_commit": "ef0db239a3c4f70b442590cbb686d7515d62755a",
        "verdict": "GO" if fixed_passes else "STOP",
        "recommendation": "PASS" if fixed_passes else "KILL (scoped)",
        "candidate_results": candidates,
        "fixed_passes": fixed_passes,
        "family_passes": family_passes,
        "severity_tally": {key: len(items) for key, items in FINDINGS.items()},
        "task0": "FROZEN",
        "task1": "SCREENED",
        "task2": "TRIGGERED" if fixed_passes else "NOT TRIGGERED",
        "task3": "GO" if fixed_passes else "STOP",
        "gate5": "NO DERIVED CREDIT",
        "gate5_frozen_test_accounting": freeze["conditional_template"]["familywise"],
        "context": context,
        "scope": "The tested pilot has no fully screened fixed response. Paper II's present postulates leave the Kerr port response undetermined. The added load models are reopenable.",
        "reopen_trigger": "A constraint-compatible Kerr boundary action, retarded state, canonical source and flux map, and quantitative well-posedness at the chosen radius, plus a certified gain bound. A matched detectability floor would be required before a data-facing test.",
        "strain_data_opened": False,
        "remote_spend_usd": 0,
    }


def calculate():
    freeze = load(HERE / "prereg_21d.json")
    verify_inputs()
    modes, gains, geometry = mode_data(freeze)
    original, table, status, min_mirror_margin = archives(gains)
    candidates = []
    for name, params in enumerate_members(freeze):
        record = candidate_screen(name, params, modes)
        record["surrogates"] = surrogate_scan(name, params, modes, original, table)
        candidates.append(record)
    audit = load(INPUTS / "x20e_audit_results.json")
    scan = audit["port_scan"]
    geometric_slots = [value for key, value in scan["per_slot"].items()
                       if key.startswith("lead_g2|")]
    band_holes = sum(item["rows_with_hole_at_sampled_gain"] for item in geometric_slots)
    phase_only = sum(item["rows_failing_by_phase_only"] for item in geometric_slots)
    assert scan["every_lead_row_fails_every_lambda_at_samples"]
    assert band_holes + phase_only == scan["lead_rows_failing_every_lambda"]
    ratios = [Q(str(p["ratio"])) for draw in geometry for p in draw["points"]]
    context = {
        "distinct_gain_samples": 120,
        "draw_gain_samples": 168,
        "draw_mode_pairs": len(modes),
        "19E_rows": dict(status),
        "20E_aggregates": sum(sum(group.values()) for group in table.values()),
        "20E_underlying_comparisons": sum(sum(group.values()) for group in table.values())*24,
        "D_need_weakest_witness": freeze["screen"]["D_need_weakest_witness"],
        "D_need_largest_empirical_band_peak": freeze["screen"]["D_need_largest_empirical_band_peak"],
        "minimum_geometric_mirror_guarded_loop_minus_one_at_unit_overlap": min_mirror_margin,
        "X20E_geometric_all_Lambda_bath_only": {
            "holes": band_holes,
            "phase": phase_only,
        },
        "Brown_York_numerical_ratio_range": [float(min(ratios)), float(max(ratios))],
        "maximum_19E_geometric_all_line_A_with_rounding_pad": float(max(
            max(a) for (_, kind), a in original.items() if kind == "lead_g2")),
        "GW250114_spin_q05_q50_q95": freeze["conditional_template"]["GW250114_spin_q05_q50_q95"],
        "independent_max_absolute_amplitude_discrepancy": max(
            row["independent_max_absolute_amplitude_discrepancy"] for row in candidates),
    }
    result = handoff(freeze, summarize_candidates(candidates), context)
    return {"label": LABEL, "members": candidates}, result


def dump_json(value):
    return json.dumps(value, indent=2, allow_nan=False) + "\n"


def main():
    if os.getloadavg()[0] > 24:
        raise SystemExit("One-minute load above 24; retry when it drops.")
    screen, result = calculate()
    (HERE / "screen_21d.json").write_text(dump_json(screen), encoding="utf-8")
    (HERE / "wave22_handoff.json").write_text(dump_json(result), encoding="utf-8")


if __name__ == "__main__":
    main()
