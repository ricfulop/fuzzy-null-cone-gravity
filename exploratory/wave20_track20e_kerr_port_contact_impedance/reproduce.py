"""Reproduce the contact scan from pinned spectral data and new envelope checks."""

import csv
import gzip
import io
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from math import fsum, hypot, pi, sqrt
from os import environ, getloadavg
from pathlib import Path

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    environ[name] = "2"
environ["TORCH_NUM_THREADS"] = "4"
environ["ELAN_OFFLINE"] = "1"
environ["PYTHONDONTWRITEBYTECODE"] = "1"

import numpy as np
from sympy.physics.wigner import wigner_3j, wigner_6j
from sympy import Rational

from freeze_inputs import AUD, AUDIT, HERE, OLD, TRACK, blob, build, json_text, read
from kerr_geometry import audit as geometry_audit

KEY = ("event", "draw", "ell", "m", "map_slot")
GROUP = (*KEY, "c_g", "contact_re", "Lambda")
PRE_SHA = "12bc495ddcbf54223183d2e0580ad19370ed8afb"
MISSING = {
    "Lambda": "canonical source and symplectic flux matching map",
    "Z0": "timelike ensemble, retarded boundary state, and finite boundary response",
    "c_g": "normalized on-shell reduced Kerr modes and magnetic/radial cubic matching",
    "clock": "a generator and an identification of affine/corner time with Kerr time",
}


def row_key(row):
    return tuple(str(row[k]) for k in KEY)


@cache
def angular(jf, jz):
    small, large = Rational(29, 2), Rational(33, 2)
    tr = float(wigner_3j(jf, 2, jz, 0, 0, 0))
    if tr == 0:
        return 0.0
    s1 = float(wigner_6j(jf, 2, jz, large, small, small))
    s2 = float(wigner_6j(jf, 2, jz, small, large, large))
    return sqrt(5*(2*jf+1)*(2*jz+1)) * tr * (sqrt(30)*s1+sqrt(34)*s2)/2


def calibrate(j_cap, k_cap):
    squares = []
    edge = None
    for jf in range(2, j_cap+1):
        for jz in range(2, j_cap+1):
            factor = angular(jf,jz)
            if abs(factor) <= 1e-12:
                continue
            for kf in range(1, k_cap+1):
                f = Fraction(kf) + Fraction(jf*(jf+1), 2*kf)
                for kz in range(1, k_cap+1):
                    z = Fraction(kz) + Fraction((jz-1)*(jz+2), 2*kz)
                    if f+z > 26:
                        continue
                    edge = f+z if edge is None else min(edge, f+z)
                    assert f+z > 6   # The single retained state is the cost-3 probe.
                    squares.append(0.08**2 * factor**2 * float(kf*kz/(f*z*(f+z-3))))
    return dict(states=len(squares)+1, sigma_norm=fsum(squares), edge=float(edge))


def paired_real(frequency, gaps, weights_over_gap, width):
    """Independent evaluation of the boundary density of the paired measure."""
    centers = np.concatenate((gaps, -gaps))
    weights = np.tile(weights_over_gap, 2)
    slack = np.clip(width - np.abs(frequency - centers), 0, None)
    return pi / width**2 * np.dot(weights, slack)


def reflection(real, imag):
    return hypot(1-real, imag)/hypot(1+real, imag)


def gain_class(d, loss_bound, target, d_witness, rw_upper):
    """Compare in impedance space before evaluating the estimated band peak."""
    if d + loss_bound < d_witness:
        return "FAIL_GUARDED_WITNESS"
    if d >= target and rw_upper < 1:
        return "CLEARS_D_NEED_ESTIMATE"
    return "UNRESOLVED"


def rows_and_summary(pre, gain_data):
    text = blob(TRACK, OLD, "response.csv").decode()
    atoms = read_atoms()
    table = {row_key(row): row for row in pre["D_need"]["rows"]}
    buckets = defaultdict(list)
    counts = Counter()
    max_fraction_error = 0.0
    max_bath = 0.0
    min_guarded_gap = 1.0
    max_finite_witness_error = 0.0
    proxy = pre["floor"]["reflectivity_proxy_screen"]

    for row in csv.DictReader(io.StringIO(text)):
        ident = row_key(row)
        frozen = table[ident]
        d_need = frozen["D_need_band_estimate"]
        witness_g = frozen["gain_witness"]
        guard = 5e-10
        atom = atoms[row["atom_id"]]
        gaps = np.asarray(atom["positive_delta"])
        weights = np.asarray(atom["w_per_g2"])
        assert np.all(weights >= 0) and np.all(gaps > 0)
        geometric = row["coupling_regime"] == "lead_g2"
        width = float(row["window_half_width_cost"])
        g_sq = float(row["g"])**2
        event = gain_data["events"]["/".join(ident[:2])]
        if geometric:
            assert abs(float(row["g"])/(event["g_over_cg"]*float(row["c_g"]))-1) < 1e-14
        freq = float(row["witness_k_times_lambda"])
        contact_free_re = paired_real(freq, gaps, weights/gaps, width)*g_sq
        old_witness_re = float(row["witness_ReZ"])
        error = abs(old_witness_re-contact_free_re)
        assert error <= 2e-12*max(abs(old_witness_re),abs(contact_free_re))+1e-145
        if max(abs(old_witness_re), abs(contact_free_re)) > 1e-140:
            max_fraction_error = max(max_fraction_error, error / max(old_witness_re, contact_free_re))
        # The Hilbert transform of the triangle is bounded by 2/h on the real axis.
        # This upper bound covers every exact finite-g transition, even coalescences.
        im = float(row["witness_ImZ"])
        if not geometric:
            assert (witness_g-guard)*reflection(contact_free_re,im) > 1
            counts["stress_rechecked_fail"] += 1
            continue

        all_line_bound = float(row["all_line_absorption_upper"])
        old_peak = float(row["dissipative_peak"])
        assert 0 <= old_peak <= all_line_bound
        assert abs(im) <= 2/pi * all_line_bound
        max_bath = max(max_bath, all_line_bound)
        lower_gain = (witness_g-guard)*reflection(all_line_bound,0)
        min_guarded_gap = min(min_guarded_gap, lower_gain-1)
        assert lower_gain > 1 + 1e-8
        max_finite_witness_error = max(max_finite_witness_error,
                                       abs(float(row["witness_loop_gain"])-witness_g))
        counts["geometric_rechecked_fail"] += 1
        for overlap in pre["scan"]["Lambda"]:
            a = overlap * all_line_bound
            for d in pre["scan"]["ReZ0"]:
                # R is a contraction in the closed right half-plane. This sharper
                # disk enclosure follows from the Cayley difference identity.
                contact_r = reflection(d, 0)
                radius = 2*a*hypot(1, 2/pi)/(1+d)**2
                closest_to_one = min(max(1, d), d+a)
                rw_lo = max(reflection(closest_to_one, 0), contact_r-radius)
                rw_hi = min(1, contact_r+radius)
                # Independent loop route with the effective wall reconstructed.
                estimate = frozen["gain_band_estimate"]
                low_loop = (witness_g-guard)*rw_lo
                high_peak = (estimate+guard)*rw_hi
                stamp = gain_class(d,a,d_need,frozen["D_need_guarded_fail"],rw_hi)
                # Near the target, evaluate the actual complex modulus as well.
                witness_rw = reflection(d+overlap*contact_free_re, overlap*im)
                witness_loop = (witness_g-guard)*witness_rw
                if stamp == "FAIL_GUARDED_WITNESS":
                    assert low_loop > 1 and witness_loop > 1
                    status = stamp
                elif high_peak <= 1-1e-8 and stamp == "CLEARS_D_NEED_ESTIMATE":
                    assert witness_loop < 1 and d >= d_need
                    status = "CLEARS_EMPIRICAL_BAND_PEAK"
                elif low_loop > 1:
                    status = "FAIL_GUARDED_WITNESS"
                else:
                    status = "UNRESOLVED"
                counts[status] += 1
                buckets[(*ident, row["c_g"],d,overlap)].append(
                    (d+a, d+overlap*old_peak, rw_lo, rw_hi, low_loop, high_peak,
                     witness_rw, status, witness_loop))
    summaries = []
    for key, band in sorted(buckets.items()):
        ident = key[:5]
        stats = Counter(item[7] for item in band)
        d = key[-2]
        frozen = table[ident]
        r_min = min(item[2] for item in band)
        r_max = max(item[3] for item in band)
        summaries.append(dict(zip(GROUP,key)) | {
            "D_need_witness": frozen["D_need_witness"],
            "D_need_band_estimate": frozen["D_need_band_estimate"],
            "ReZ_all_line_lower": d,
            "ReZ_all_line_upper": max(item[0] for item in band),
            "ReZ_lead_band_peak_max": max(item[1] for item in band),
            "abs_R_all_line_lower": r_min,
            "abs_R_all_line_upper": r_max,
            "historical_proxy_comparison": ("ABOVE" if r_min > proxy else
                                            "BELOW" if r_max < proxy else "STRADDLES"),
            "witness_lead_abs_R_min": min(item[6] for item in band),
            "witness_lead_abs_R_max": max(item[6] for item in band),
            "witness_lead_guarded_gain_min": min(item[8] for item in band),
            "guarded_loop_witness_lower_min": min(item[4] for item in band),
            "estimated_loop_peak_upper_max": max(item[5] for item in band),
            "passivity": "POSITIVE_REAL",
            "gain": "/".join(sorted(stats)),
            "underlying_rows": len(band),
        })
    audit = dict(counts=counts, rows=len(summaries), max_all_line_at_unit_Lambda=max_bath,
                 min_guarded_mirror_margin=min_guarded_gap,
                 max_relative_witness_density_error=max_fraction_error,
                 max_unit_overlap_witness_gain_delta_vs_19e=max_finite_witness_error)
    return summaries, audit


def read_atoms():
    import json
    return json.loads(gzip.decompress(blob(TRACK,OLD,"atoms.json.gz")))


def table_text(rows):
    text = io.StringIO(newline="")
    writer = csv.DictWriter(text, fieldnames=rows[0].keys(), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return text.getvalue()


def run():
    pre = build()
    kerr = read(TRACK, OLD, "kerr_and_gain.json")
    geometry = geometry_audit(kerr["events"])
    limits = [point["ratio"] for geo in geometry for point in geo["points"]]
    b6 = calibrate(6,19)
    natural = calibrate(31,26)
    assert abs(b6["sigma_norm"]-0.1604771169401506) < 1e-14
    assert b6["states"] == 2497
    table, checks = rows_and_summary(pre,kerr)
    hand = {
        "schema": "wave20.track20e.handoff.1",
        "pre_registration_commit": PRE_SHA,
        "outcome": "UNDERDETERMINED",
        "recommendation": "HOLD",
        "detection_band_eligible": False,
        "gate4": "Finite-offset Kerr Brown–York signature test passes for geometric vacuum Dirichlet data. Physical constraint-reduced Kerr port remains open.",
        "gate5": "No derived port or matched detectability floor; no derived falsifier and no strain band.",
        "physical_port": dict.fromkeys(MISSING),
        "missing": MISSING,
        "boundary": {
            "Dirichlet": "PASS local smooth compatible vacuum data on fixed-offset Kerr background",
            "Conformal": "OPEN for Kerr",
            "real_mixed": "PASS reduced energy model; full Einstein completion open",
            "dissipative": "PASS reduced energy model; exact ingoing continuation requires classical interior/data postulate",
        },
        "numbers": {
            "D_need_weakest_witness": pre["D_need"]["weakest_witness"],
            "D_need_largest_empirical_band_peak": pre["D_need"]["largest_band_estimate"],
            "Brown_York_orthonormal_ratio_min": min(limits),
            "Brown_York_orthonormal_ratio_max": max(limits),
            "Sigma_B6": b6,
            "no_j6_k19_caps": natural,
            "historical_R_proxy_comparison_only": pre["floor"]["reflectivity_proxy_screen"],
            **checks,
        },
        "scope": "Four frozen clock slots, finite 19E surrogates, no waveform prediction. Ohmic family underdetermination holds in the reduced model. No general classification of nonlinear Kerr boundary extensions.",
        "wave21": "After a boundary law and Q_* are specified, construct a lower-bounded corotating constrained generator, prove a relative form bound and tight subtracted spectral measures along B=sQ_*, then test finite-size proxies and complex gain.",
        "wave21_CPU_core_hour_estimate": [16,32],
        "remote_spend_usd": 0,
        "strain_accessed": False,
        "search_run": False,
    }
    return geometry, table, hand


if __name__ == "__main__":
    if getloadavg()[0] > 24:
        raise SystemExit("One-minute CPU load above 24. Retry when it drops.")
    geometry, table, handoff = run()
    (HERE/"geometry.json").write_text(json_text(geometry))
    (HERE/"port_table.csv.gz").write_bytes(gzip.compress(table_text(table).encode(),mtime=0))
    (HERE/"wave21_handoff.json").write_text(json_text(handoff))
    print(json_text(handoff["numbers"]), end="")
