"""Pinned partial-wave mass roots and a finite Wave 49 eikonal comparison."""

from functools import lru_cache
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent
EXPLORATORY = HERE.parents[1] / "exploratory"
W49 = EXPLORATORY / "wave49_cinf_eikonal_3pm_bridge"
SWITCH_ALPHA = 1000.0
ALPHAS = (100.5, 150.5, 200.5, 300.5, 500.5, 700.5, 1000.0, 1000.5,
          2000.0, 3000.0, 4000.0, 5000.0, 10000.0, 30000.0, 60000.0, 100000.0)


def pinned_input(name, expected_sha):
    raw = (HERE / "inputs" / name).read_bytes()
    if sha256(raw).hexdigest() != expected_sha:
        raise ValueError(f"Input digest mismatch for {name}")
    return json.loads(raw)


def interpolate_alpha(horizons, mass_gev):
    """Interpolate log(alpha) against log(M) within the first crossing."""
    for lo, hi in zip(horizons, horizons[1:]):
        if lo["root_gev"] >= mass_gev >= hi["root_gev"]:
            fraction = math.log(mass_gev / lo["root_gev"]) / math.log(hi["root_gev"] / lo["root_gev"])
            return lo["alpha"] * (hi["alpha"] / lo["alpha"]) ** fraction
    return None


def classify(probe, horizon_energy):
    boundary = probe["boundary_energy_over_mp"]
    if boundary is None:
        return "unbracketed"
    if boundary <= horizon_energy:
        return "eikonal_artifact"
    return "perturbative_species_bound"


def run(design):
    h3 = design["h3"]
    mp = design["scale"]["MP_GeV"]
    species = pinned_input("species.json", design["species_sha256"])
    card = pinned_input("toe_parameter_card.json", design["card_sha256"])
    canonical = card["Lambda_sp"]
    roots = {row["result"]["alpha"]: row["result"]["roots"][-1] for row in species["rows"]}
    horizons = []
    for alpha in h3["a13_horizons"]:
        root = roots[alpha]
        if root["lower_sign"] != 1 or root["upper_sign"] != 1 or root["root"] <= 0:
            raise ValueError(f"Unresolved pinned species root at alpha={alpha}")
        root_gev = root["root"]
        horizons.append({"alpha": alpha, "root_gev": root_gev, "energy_over_mp": root_gev * math.sqrt(alpha) / mp})
    ceiling = roots[h3["a13_alpha"]]["root"]
    if ceiling != h3["a13_ceiling_gev"]:
        raise ValueError("Pinned mass ceiling differs from the frozen anchor")
    alpha_star = interpolate_alpha(horizons, canonical)
    masses = [canonical / mp, ceiling / mp]
    job = {"masses": masses, "J": h3["eikonal_J"], "threshold": h3["eikonal_threshold"], "alpha_star": alpha_star}
    result = subprocess.run(
        [sys.executable, "-I", "-B", str(Path(__file__).resolve()), "--wave49-probe"],
        cwd=W49, input=json.dumps(job, allow_nan=False), capture_output=True, text=True, check=True, timeout=90,
    )
    main, ceiling_probe = json.loads(result.stdout)
    high_energy = horizons[-1]["energy_over_mp"]
    energies = [row["energy_over_mp"] for row in horizons]
    classification = classify(main["probe"], high_energy)
    a13 = {
        "horizons": horizons,
        "ceiling_gev": ceiling,
        "lambda_sp_over_mp": masses[0],
        "eikonal": main["probe"],
        "classification": classification,
    }
    diagnostics = {
        "species_sha256": design["species_sha256"],
        "energy_range_over_mp": [min(energies), max(energies)],
        "energy_max_over_min": max(energies) / min(energies),
        "root_log_slope_endpoints": math.log(ceiling / horizons[0]["root_gev"]) /
        math.log(horizons[-1]["alpha"] / horizons[0]["alpha"]),
        "ceiling_mass_over_mp": masses[1],
        "canonical_mass_over_ceiling_mass": canonical / ceiling,
        "alpha_star": alpha_star,
        "alpha_star_probe_at_canonical_mass": main.get("alpha_star_row"),
        "canonical_eikonal_diagnostics": main["diagnostics"],
        "ceiling_mass_eikonal": ceiling_probe,
        "reconciliation": (
            "The parameter card gives a fixed canonical mass. The final partial-wave horizon gives a lower "
            "mass, with its collision energy obtained by multiplying by sqrt(alpha). At the interpolated "
            "crossing of the canonical mass and the horizon curve, the phase is still small. The eikonal "
            "threshold at fixed mass and impact parameter 5/E occurs above the last horizon collision energy. "
            "The horizon roots are finite-scan zeros of the Wave 49 perturbative eigenvalue criterion. "
            "The phase threshold is a finite diagnostic with the inherited Wave 49 approximations."
        ),
    }
    return a13, diagnostics


def wave49_probes(job):
    """Load sibling modules only inside the isolated process; evaluate the original phases."""
    sys.path.insert(0, str(W49))
    from e2_eikonal_3pm import CHANNELS, phases
    from scipy.optimize import brentq

    j, threshold = job["J"], job["threshold"]
    results = []
    for index, mass in enumerate(job["masses"]):
        @lru_cache(maxsize=None)
        def diagonal(alpha, regge, order=128):
            b = (2 * j + 1) / (mass * math.sqrt(alpha))
            return phases(float(alpha), mass, b, order=order, use_regge=regge)[0, :len(CHANNELS)]

        def row(alpha, order=128):
            magnitudes = 2 * abs(diagonal(alpha, alpha > SWITCH_ALPHA, order))
            return {"alpha": alpha, "energy_over_mp": mass * math.sqrt(alpha),
                    "two_delta": float(magnitudes.max())}

        rows = [row(alpha) for alpha in ALPHAS]

        def solve(sample_rows, order):
            bracket = next(((lo["alpha"], hi["alpha"]) for lo, hi in zip(sample_rows, sample_rows[1:])
                            if lo["two_delta"] < threshold <= hi["two_delta"]), None)
            if bracket is None:
                return None
            return brentq(lambda alpha: row(alpha, order)["two_delta"] - threshold, *bracket, xtol=1e-9)

        boundary = solve(rows, 128)
        fine_boundary = solve([row(alpha, 256) for alpha in ALPHAS], 256)
        direct, regge = [diagonal(SWITCH_ALPHA, use_regge) for use_regge in (False, True)]
        boundary_row = row(boundary) if boundary is not None else None
        probe = {
            "J": j, "mass_over_mp": mass, "rows": rows, "boundary_alpha": boundary,
            "boundary_energy_over_mp": boundary_row["energy_over_mp"] if boundary_row else None,
        }
        entry = {
            "probe": probe,
            "diagnostics": {
                "switch_alpha": SWITCH_ALPHA,
                "two_delta_at_switch_direct": float(2 * abs(direct).max()),
                "two_delta_at_switch_regge": float(2 * abs(regge).max()),
                "switch_max_diagonal_difference_times_two": float(2 * abs(regge - direct).max()),
                "two_delta_at_boundary": boundary_row["two_delta"] if boundary_row else None,
                "boundary_alpha_momentum_order_256": fine_boundary,
                "boundary_energy_momentum_order_256_over_mp": (
                    mass * math.sqrt(fine_boundary) if fine_boundary is not None else None
                ),
            },
        }
        if index == 0 and job["alpha_star"] is not None:
            entry["alpha_star_row"] = row(job["alpha_star"])
        results.append(entry)
    return results


if __name__ == "__main__" and sys.argv[1:] == ["--wave49-probe"]:
    print(json.dumps(wave49_probes(json.load(sys.stdin)), allow_nan=False))
