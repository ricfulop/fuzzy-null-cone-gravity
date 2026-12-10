"""A13 optical-root extension and inherited W51 J=2 eikonal thresholds."""

from functools import cache
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from phase_source import e2_eikonal_3pm as E2
from species_source import unresummed as optical

SOURCE = Path(__file__).resolve().parent / "species_source"
W50_SHA256 = "63981a9014e6a626c6b719ac84b7f55a65dcbfd682e5962c5483fe67411b8b63"
MP_GEV = optical.MP_GEV
ALPHA_MIN, ALPHA_MAX = 10.5, 10000.0
HORIZON = 1000.5
REGGE_SWITCH = 1000.0
REGGE_START = math.nextafter(REGGE_SWITCH, math.inf)
THRESHOLDS = (0.01, 0.1, 0.5, 1.0, 2.0)
ORDERS = (128, 256)
M_U_GEV = 1.6789e16
LAMBDA_411_GEV = 3.9890272957338536e16
CALIBRATIONS = {292: LAMBDA_411_GEV * math.sqrt(411 / 292), 411: LAMBDA_411_GEV}
ANCHORS = (10.5, 20.5, 40.5, 60.5, 100.5, 150.5, 200.5, 300.5,
           500.5, 700.5, REGGE_SWITCH, HORIZON, 2000., 3000., 4000., 6000., 10000.)


def _pinned_rows():
    source = (SOURCE / "w50_species.json").read_bytes()
    if sha256(source).hexdigest() != W50_SHA256:
        raise ValueError("W50 historical species evidence digest mismatch")
    return {row["result"]["alpha"]: row["result"] for row in json.loads(source)["rows"]}


def _mass_energy(mass, alpha):
    energy = mass * math.sqrt(alpha)
    return {"mass_gev": mass, "mass_over_mp": mass / MP_GEV,
            "collision_energy_gev": energy, "collision_energy_over_mp": energy / MP_GEV}


def _phase(alpha, calibration_mass, order):
    mass = calibration_mass / MP_GEV
    impact = 5.0 / (mass * math.sqrt(alpha))
    values = E2.phases(alpha, mass, impact, order=order, use_regge=alpha > REGGE_SWITCH)
    diagonal = values[0, :len(E2.CHANNELS)]
    index = int(np.argmax(np.abs(diagonal)))
    value = diagonal[index]
    if not math.isfinite(abs(value)):
        raise ValueError(f"Nonfinite A13 phase at alpha {alpha}, order {order}")
    return {"two_abs_delta": float(2 * abs(value)), "channel": E2.CHANNELS[index],
            "delta": [float(value.real), float(value.imag)]}


def _root_tol(alpha):
    return max(1e-14, 4 * math.ulp(alpha))


def _crossings(alphas, function, *, splice=False):
    """Refine every sampled sign change, treating the inherited kernel switch as a jump."""
    rows = []
    values = [function(alpha) for alpha in alphas]
    for lo, hi, left, right in zip(alphas, alphas[1:], values, values[1:]):
        if left is None or right is None:
            continue
        if left == 0.0:
            rows.append({"alpha": lo, "bracket_alpha": [lo, lo], "residual": left,
                         "direction": "sample_zero", "status": "sample_zero"})
        if (left < 0.0 < right) or (right < 0.0 < left):
            direction = "up" if right > left else "down"
            if splice and lo == REGGE_SWITCH and hi == REGGE_START:
                rows.append({"alpha": None, "bracket_alpha": [lo, hi],
                             "endpoint_residuals": [left, right], "direction": direction,
                             "status": "kernel_switch_jump"})
                continue
            root = float(brentq(function, lo, hi, xtol=_root_tol(lo), rtol=1e-14))
            rows.append({"alpha": root, "bracket_alpha": [lo, hi],
                         "endpoint_residuals": [left, right], "residual": function(root),
                         "direction": direction, "status": "bracketed"})
    if values[-1] == 0.0:
        last = alphas[-1]
        rows.append({"alpha": last, "bracket_alpha": [last, last], "residual": values[-1],
                     "direction": "sample_zero", "status": "sample_zero"})
    return rows


def _eikonal_calibration(weight, order, phase, alphas, root_energy, references):
    mass = CALIBRATIONS[weight]
    comparison_alpha = (root_energy / mass)**2
    at_root_energy = phase(comparison_alpha, weight, order)
    thresholds = []
    for target in THRESHOLDS:
        hits = _crossings(alphas, lambda a: phase(a, weight, order)["two_abs_delta"] - target,
                          splice=True)
        for hit in hits:
            if hit["alpha"] is not None:
                hit.update(_mass_energy(mass, hit["alpha"]))
        first = next((hit for hit in hits if hit["direction"] != "down"), None)
        energy = first.get("collision_energy_gev") if first else None
        if energy is None:
            ordering = "no_continuous_up_crossing"
        elif energy <= root_energy:
            ordering = "eikonal_boundary_at_or_below_pinned_optical_root_energy"
        else:
            ordering = "pinned_optical_root_energy_below_eikonal_boundary"
        thresholds.append({"threshold": target, "crossings": hits, "ordering": ordering,
                           "boundary_collision_energy_gev": energy,
                           "boundary_collision_energy_over_mp": energy / MP_GEV if energy else None,
                           "energy_equivalent_mass_curve": (
                               [{"alpha": alpha, "mass_gev": energy / math.sqrt(alpha)}
                                for alpha in alphas] if energy else []),
                           "energy_equivalent_masses_at_pinned_alpha": (
                               _mass_ratios(energy / math.sqrt(HORIZON), references)
                               if energy else None),
                           "energy_equivalent_mass_reference_crossings": (
                               {key: {"alpha": (energy / value)**2,
                                      "inside_alpha_range": ALPHA_MIN <= (energy / value)**2 <= ALPHA_MAX}
                                for key, value in references.items()} if energy else None)})
    phases = [{"alpha": alpha, **_mass_energy(mass, alpha), **phase(alpha, weight, order)}
              for alpha in alphas]
    return {"weight": weight, "order": order, "calibration_mass_gev": mass, "phase_curve": phases,
            "phase_at_pinned_root_collision_energy": {
                "calibration_alpha": comparison_alpha, "collision_energy_gev": root_energy,
                "collision_energy_over_mp": root_energy / MP_GEV, **at_root_energy},
            "thresholds": thresholds}


def _mass_ratios(mass, references):
    return {"mass_gev": mass, "mass_over_mp": mass / MP_GEV,
            "ratios": {key: mass / value for key, value in references.items()}}


def run():
    archived = _pinned_rows()
    pinned = archived[HORIZON]["roots"][-1]["root"]
    references = {"M_U": M_U_GEV, "Lambda_sp_411": LAMBDA_411_GEV, "W50_root_at_1000_5": pinned}
    root_energy = pinned * math.sqrt(HORIZON)
    alpha_grid = sorted(set(ANCHORS) | set(map(float, np.geomspace(ALPHA_MIN, ALPHA_MAX, 29))))
    phase_grid = sorted(set(alpha_grid) | {REGGE_START})
    coeffs = optical.c2_numeric_all(2 * math.ceil(ALPHA_MAX))

    @cache
    def phase(alpha, weight, order):
        return _phase(alpha, CALIBRATIONS[weight], order)

    @cache
    def optical_row(alpha):
        n = math.ceil(alpha)
        levels = tuple(archived[alpha]["levels"]) if alpha in archived else (n, 2 * n)
        row = optical.root_row(alpha, levels, coeffs)
        for entry in row["roots"]:
            mass = entry["mass_gev"]
            if mass is not None:
                entry.update(_mass_energy(mass, alpha))
                entry["mass_ratios"] = _mass_ratios(mass, references)["ratios"]
        low, high = [entry["mass_gev"] for entry in row["roots"][-2:]]
        row["relative_level_shift"] = abs(low - high) / high if low and high else None
        if alpha in archived:
            historical = [entry["root"] for entry in archived[alpha]["roots"]]
            row["historical_roots_gev"] = historical
            rebuilt = [entry["mass_gev"] for entry in row["roots"]]
            row["historical_relative_errors"] = [
                abs(a - b) / b if a and b else None for a, b in zip(rebuilt, historical)]
        return row

    def root_residual(alpha, value, key):
        root = optical_row(alpha)["roots"][-1].get(key)
        return (root - value) / value if root is not None else None

    optical_crossings = {}
    for key, value in references.items():
        hits = _crossings(alpha_grid, lambda a: root_residual(a, value, "mass_gev"))
        for hit in hits:
            hit.update(_mass_energy(optical_row(hit["alpha"])["roots"][-1]["mass_gev"], hit["alpha"]))
        optical_crossings[key] = hits

    calibrations = [_eikonal_calibration(weight, order, phase, phase_grid, root_energy, references)
                    for weight in CALIBRATIONS for order in ORDERS]
    for card in calibrations:
        for target in card["thresholds"]:
            energy = target["boundary_collision_energy_gev"]
            if energy is None:
                target["optical_energy_crossings"] = []
                continue
            hits = _crossings(alpha_grid,
                              lambda a: root_residual(a, energy, "collision_energy_gev"))
            for hit in hits:
                hit.update(_mass_energy(optical_row(hit["alpha"])["roots"][-1]["mass_gev"], hit["alpha"]))
            target["optical_energy_crossings"] = hits

    optical_curve = [optical_row(alpha) for alpha in alpha_grid]
    optical_horizon = optical_row(HORIZON)["roots"][-1]
    order_checks = []
    for lo, hi in zip(calibrations[::2], calibrations[1::2]):
        for left, right in zip(lo["thresholds"], hi["thresholds"]):
            e_lo = left["boundary_collision_energy_gev"]
            e_hi = right["boundary_collision_energy_gev"]
            order_checks.append({
                "weight": hi["weight"], "threshold": right["threshold"],
                "relative_boundary_energy_shift_128_to_256": (
                    abs(e_hi - e_lo) / e_hi if e_lo is not None and e_hi is not None else None),
                "same_pinned_root_ordering": left["ordering"] == right["ordering"],
            })
    finite_curve = all(row["roots"][-1]["status"] == "bracketed" and
                       row["roots"][-1]["lower_sign"] and row["roots"][-1]["upper_sign"]
                       for row in optical_curve)
    reference_error = abs(optical_horizon["mass_gev"] / pinned - 1) if optical_horizon["mass_gev"] else None
    return {
        "species_threshold_map": finite_curve and reference_error is not None and reference_error < 1e-5
        and all(target["boundary_collision_energy_gev"] is not None
                for card in calibrations for target in card["thresholds"]),
        "alpha_range": [ALPHA_MIN, ALPHA_MAX], "mp_gev": MP_GEV, "thresholds": list(THRESHOLDS),
        "mass_references_gev": references,
        "mass_references_at_pinned_alpha": {
            key: _mass_energy(value, HORIZON) for key, value in references.items()},
        "pinned_unresummed_root": {"alpha": HORIZON, **_mass_energy(pinned, HORIZON),
                                   "mass_ratios": _mass_ratios(pinned, references)["ratios"],
                                   "historical_levels": archived[HORIZON]["levels"],
                                   "historical_source_sha256": W50_SHA256,
                                   "live_relative_error": reference_error},
        "optical_root_curve": optical_curve, "optical_mass_reference_crossings": optical_crossings,
        "eikonal_calibrations": calibrations, "eikonal_order_checks": order_checks,
        "definitions": {
            "unresummed": "W50 extension of W49 SM48 first sampled loss of J=2 optical positivity.",
            "resummed": "Inherited W51 diagonal phase diagnostic: 2 max_h |delta_h| at b=5/sqrt(s). "
                        "Uses the inherited W49 2PM and 3PM terms.",
            "splice": "W51 Voronoi kernel through alpha=1000 and Regge kernel above alpha=1000.",
            "energy_equivalent_mass": "The boundary energy divided by sqrt(alpha). "
                                      "This converts a fixed-calibration energy to a mass coordinate. "
                                      "The phase is evaluated at the fixed calibration mass.",
            "crossing_scope": "Continuous roots refined within sampled sign-change brackets. "
                              "The grid gives no all-alpha or uniqueness certificate.",
        },
    }
