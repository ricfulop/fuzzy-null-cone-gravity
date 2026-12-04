"""Reproduce the audit's numerical comparisons. Pass an extracted 16E folder."""
import argparse
from collections import Counter
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, minimize_scalar, root

from exterior import horizons, qnm, scattering

EVENTS = {
    "GW150914": (0.69, 63.1, 0.09, "a0p69"),
    "GW190519_153544": (0.79, 101.0, 0.44, "a0p79"),
}
SOLAR_TIME = 4.925490947e-6
QNMS = [
    (0.0, 0, .37367166-.08896229j),
    (.25, 0, .41051791-.08804765j),
    (.5, 0, .46412303-.08563883j),
    (.68965517, 0, .5280722-.08117468j),
    (.75, 0, .55681739-.07860254j),
    (.8, 0, .58601697-.07562955j),
    (.9, 0, .67161427-.06486924j),
    (.75, 1, .54696353-.23735737j),
]


def read_json(path):
    def reject(value):
        raise ValueError(f"Invalid JSON constant {value}")

    def finite(value):
        parsed = float(value)
        if not math.isfinite(parsed):
            raise ValueError(f"Non-finite numeric value {value}")
        return parsed

    def unique(items):
        value = dict(items)
        if len(value) != len(items):
            raise ValueError("Duplicate JSON key")
        return value

    return json.loads(path.read_text(), parse_constant=reject, parse_float=finite, object_pairs_hook=unique)


def thermal_z(k, temperature):
    """Unit-gamma subtracted principal value in units of temperature."""
    if k == 0:
        return 0j
    v = abs(k)/temperature
    limit = max(160, v+20)

    def subtracted(x):
        tail = math.exp(-x/2)
        return -2*tail/(1+tail)

    pv = -quad(subtracted, 0, limit, weight="cauchy", wvar=v, epsabs=3e-12)[0]
    pv += quad(lambda x: subtracted(x)/(v+x), 0, limit, epsabs=3e-12)[0]
    return math.tanh(v/4) + 1j*np.sign(k)*pv/math.pi


def wall(family, params, k):
    gamma = params["gamma"]
    if family == "A_ohmic":
        impedance = gamma
    elif family == "B_drude":
        width = params["W"]
        impedance = gamma*width/(width-1j*k)
    elif family == "C_thermal_ohmic":
        impedance = gamma*thermal_z(k, params["T"])
    elif family == "D_gapped":
        gap = params["nu_th"]
        argument = complex(k)
        impedance = gamma + 1j*gamma/math.pi*(np.log(argument-gap)-np.log(argument+gap))
    else:
        raise ValueError(family)
    return (1-impedance)/(1+impedance)


def wall_checks():
    gamma, width, temperature = .6, .45, .0334

    def ohmic(x):
        return gamma

    def drude(x):
        return gamma*width**2/(width**2+x*x)

    rows = {}
    for name, spectral, subtraction, analytic in (
        ("ohmic", ohmic, gamma, lambda z: gamma),
        ("drude", drude, 0, lambda z: gamma*width/(width-1j*z)),
    ):
        samples = []
        for k in (-.34, -.061, .18, .55):
            pv = quad(lambda x: spectral(x)-subtraction, -160, 160,
                      weight="cauchy", wvar=k, epsabs=1e-12)[0]
            real_frequency_z = spectral(k)-1j*pv/math.pi
            z = complex(k, .08)
            real_uhp = quad(lambda x: spectral(x)*z.imag/abs(z-x)**2, -np.inf, np.inf,
                            epsabs=2e-12)[0]/math.pi
            positive_omega = abs(k)
            boson = 1/math.expm1(positive_omega/temperature)
            weight = 2*positive_omega*spectral(positive_omega)
            large, small = weight*(1+boson), weight*boson
            greater, lesser = (large, small) if k > 0 else (small, large)
            samples.append({
                "k": k, "real_uhp": real_uhp,
                "uhp_error": abs(real_uhp-complex(analytic(z)).real),
                "kk_error": abs(real_frequency_z-analytic(k)),
                "kms_error": abs((lesser/greater)/math.exp(-k/temperature)-1),
                "fdt_error": abs(greater-lesser-2*k*spectral(k)),
                "min_wightman": min(greater, lesser),
                "wall_modulus": abs((1-analytic(k))/(1+analytic(k))),
            })
        rows[name] = samples

    def deviation(v):
        z = thermal_z(v, 1)
        return abs((1-z)/(1+z))-math.exp(-v/2)

    maximum = minimize_scalar(lambda v: -deviation(v), bounds=(.02, 40), method="bounded")
    rows["thermal_vs_boltzmann"] = {
        "maximum": -maximum.fun, "abs_k_over_T": maximum.x,
        "log_integrals": {str(cut): math.log1p(cut**2)/(2*temperature) for cut in (1, 10, 100, 1000)},
    }
    # Positive sample for q = exp(-beta*k) = 3 and signed 2*k*g = -2.
    rows["signed_kms_rational"] = {"q": 3, "rho": -2, "greater": 1, "lesser": 3}
    return rows


def tortoise(spin, eps):
    outer, inner = horizons(spin)
    offset = outer*eps
    return (outer+offset+
            (2*outer*math.log(offset/2)-2*inner*math.log((outer-inner+offset)/2))/(outer-inner))


def fit_headline(spin, mass, redshift, eps, q, transmitted):
    """Direct frequency quadrature of the matched correlation in 16E's basis."""
    peak = spin/horizons(spin)[0]
    rstar = tortoise(spin, eps)
    w = np.arange(.03, 2.4, 2*math.pi/16384)
    taper = np.ones(w.size)
    for left, right, rises in [(.03, .12, True), (1.6, 2.4, False)]:
        use = (w >= left) & (w <= right)
        x = (w[use]-left)/(right-left)
        if not rises:
            x = 1-x
        x = np.clip(x, 1e-14, 1-1e-14)
        taper[use] = 1/(1+np.exp(np.clip(1/x-1/(1-x), -700, 700)))
    weights = taper*taper/abs(w-q)**2
    transfer = transmitted(w)*((1-.1)/(1+.1))
    # Factor out e^(i omega D_geo) before locating the peak.
    corr = lambda off: np.dot(weights*transfer, np.exp(-1j*w*off))/sum(weights)
    deltas = np.linspace(-35, 65, 301)
    index = np.argmax([abs(corr(off)) for off in deltas])
    fit = minimize_scalar(lambda off: -abs(corr(off)), method="bounded",
                          bounds=(deltas[index-1], deltas[index+1]), options={"xatol": 1e-8})
    c = corr(fit.x)*np.exp(2j*peak*rstar)
    seconds = mass*(1+redshift)*SOLAR_TIME
    outer, inner = horizons(spin)
    return {
        "detector_mass_Msun_product_of_medians": mass*(1+redshift),
        "epsilon": eps, "M_seconds": seconds, "rstar_M": rstar,
        "geometric_delay_M": -2*rstar, "geometric_delay_s": -2*rstar*seconds,
        "delay_M": -2*rstar+fit.x, "delay_s": (-2*rstar+fit.x)*seconds,
        "delay_offset_M": fit.x, "phase_rad": float(np.angle(c)), "amplitude": abs(c),
        "equatorial_wall_distance_m": 2*outer*math.sqrt(outer*eps/(outer-inner))*mass*SOLAR_TIME*299792458,
    }


def independent_transmission(spin):
    threshold = spin/horizons(spin)[0]
    nodes = np.unique(np.r_[np.arange(.03, .28, .008), np.arange(.28, .73, .003),
                            np.arange(.73, 1.2, .01), np.arange(1.2, 2.4, .022), 2.4])
    reduced = [scattering(spin, omega, flux_check=False)["T_bh"]/math.sqrt(abs(omega-threshold))
               for omega in nodes]
    curve = CubicSpline(nodes, reduced)
    return lambda omega: curve(omega)*np.sqrt(abs(omega-threshold))


def low_frequency_bcp(spin, frequency):
    outer, inner = horizons(spin)
    k = frequency-spin/outer
    width = outer-inner
    return (-8*outer*k*frequency**5*width**4/225 *
            math.prod(1+(4*outer*k/(width*h))**2 for h in (1, 2)))


def maximum_gain(spin):
    threshold = spin/horizons(spin)[0]

    def greybody(w):
        return scattering(spin, w, flux_check=False)["greybody"]

    # Broad screening brackets the peak before local scalar optimization.
    grid = np.linspace(.003, threshold-1e-6, 31)
    best = np.argmin([greybody(w) for w in grid])
    peak = minimize_scalar(greybody, bounds=(grid[best-1], grid[best+1]),
                           method="bounded", options={"xatol": 5e-8})
    amp = math.sqrt(1-peak.fun)
    cutoff = (amp-1)/(amp+1)
    return {"argmax": peak.x, "Z_max": -peak.fun, "R_max": amp,
            "gamma_min": cutoff, "gamma_max": 1/cutoff}


def gain_classification(spin, maximum, sets):
    threshold = spin/horizons(spin)[0]
    # Lower detuning points test the nearly lossless threshold of thermal walls.
    grid = np.unique(np.r_[np.linspace(.003, threshold-1e-6, 181),
                           threshold-np.geomspace(1e-7, .06, 30), maximum["argmax"]])
    reflect = np.sqrt(1-np.array([scattering(spin, omega, flux_check=False)["greybody"]
                                  for omega in grid]))
    classified = {}
    for candidate in sets:
        label, family, params = candidate["label"], candidate["family"], candidate["params"]
        if label not in classified:
            local_grid = grid
            local_reflect = reflect
            if family == "D_gapped":
                gap_w = threshold - params["nu_th"]
                extra = [gap_w+1e-8, gap_w+1e-6]
                local_grid = np.r_[grid, extra]
                local_reflect = np.r_[reflect, [math.sqrt(1-scattering(spin, w, flux_check=False)["greybody"])
                                               for w in extra]]
            loop = max(float(r)*abs(wall(family, params, omega-threshold))
                       for omega, r in zip(local_grid, local_reflect))
            predicted = "no_echo" if loop == 0 else ("unstable_ergoregion" if loop > 1 else "valid")
            classified[label] = {"independent_peak_grid_gain": loop, "gain_flag": predicted,
                                 "mismatch_ids": [], "cases": 0}
        cell = classified[label]
        cell["cases"] += 1
        if candidate["status"] != cell["gain_flag"]:
            cell["mismatch_ids"].append(candidate["id"])
    return classified


def cavity_probe(spin, epsilon, gap):
    """Near-horizon 16E phase convention, continued locally into complex omega."""
    w_h = spin/horizons(spin)[0]
    rstar = tortoise(spin, epsilon)
    family = "D_gapped" if gap else "A_ohmic"
    params = {"gamma": 1, "nu_th": gap} if gap else {"gamma": 0}
    k_lo = -min(gap, w_h) if gap else -.26

    def loop(k, refined=False):
        exterior = scattering(spin, complex(w_h+k), tolerance=(7e-13 if refined else 6e-12),
                              extent=(49 if refined else 38), flux_check=False, pole_search=True)
        return exterior*wall(family, params, k)*np.exp(-2j*k*rstar)

    k_hi = -min(5e-6, abs(k_lo)*1e-3)
    samples = max(43, math.ceil(abs(k_lo)*(-2*rstar+20)/(math.pi/4))+1)
    grid = sorted(set(np.r_[np.linspace(.99999*k_lo, k_hi, samples),
                            k_lo+abs(k_lo)*np.geomspace(1e-12, 1e-4, 37)]))
    values = [loop(k) for k in grid]
    phase = np.unwrap(np.angle(values))
    result = {"epsilon": epsilon, "gap": gap, "k_domain": [min(grid), max(grid)],
              "unwrapped_phase_range_rad": [float(min(phase)), float(max(phase))],
              "max_grid_gain": float(max(map(abs, values))), "pole": None}
    # Locate a real phase match with positive cosine, then find a complex pole.
    real_matches = []
    for l, r, vl, vr in zip(grid, grid[1:], values, values[1:]):
        if vl.imag*vr.imag < 0 and (vl+vr).real > 0:
            candidate = brentq(lambda x: loop(x).imag, l, r, xtol=3e-15)
            if loop(candidate).real > 1:
                real_matches.append(candidate)
    result["sampled_positive_gain_phase_matches"] = len(real_matches)
    if not real_matches:
        return result
    k_real = max(real_matches, key=lambda k: abs(loop(k)))
    derivative_step = min(1e-6, abs(k_real)*.1, (k_real-k_lo)*.1)
    phase_rate = np.angle(loop(k_real+derivative_step)/loop(k_real-derivative_step))/(2*derivative_step)
    estimate = math.log(abs(loop(k_real)))/phase_rate

    def residual(pair, refined):
        value = loop(complex(*pair), refined)-1
        return [value.real, value.imag]

    solution = root(residual, [k_real, estimate], args=(False,), tol=1e-9)
    refined = root(residual, [k_real, estimate], args=(True,), tol=1e-9)
    result["pole"] = {"omega": [float(w_h+refined.x[0]), float(refined.x[1])],
                      "residual": float(np.linalg.norm(residual(refined.x, True))),
                      "delta_under_refinement": float(np.linalg.norm(refined.x-solution.x)),
                      "at_real_phase_match_gain": float(abs(loop(k_real))),
                      "first_order_growth": estimate,
                      "sign_resolved": bool(refined.x[1] > 5*np.linalg.norm(refined.x-solution.x)
                                            and np.linalg.norm(residual(refined.x, True)) < 5e-9)}
    return result


def main(track, output):
    doc = read_json(track/"echo_template.json")
    qdata = read_json(track/"data/qnm_validation.json")
    qrows = []
    for spin, overtone, published in QNMS:
        value = qnm(spin, overtone, published)
        previous = next((complex(*row["computed"]) for row in qdata["rows"]
                         if row["a"] == spin and overtone == 0), None)
        qrows.append({"a": spin, "n": overtone, "computed": [value.real, value.imag],
                      "published": [published.real, published.imag],
                      "relative_error": abs(value-published)/abs(published),
                      "track_abs_diff": None if previous is None else abs(value-previous),
                      "depth_change": abs(value-qnm(spin, overtone, value, depth=850))})
    results = {"qnms": qrows, "events": {}, "walls": wall_checks(),
               "maxima_crosscheck": {str(a): maximum_gain(a) for a in (.7, .9)},
               "template": {"sets": len(doc["parameter_sets"]),
                            "status_counts": dict(Counter(row["status"] for row in doc["parameter_sets"])),
                            "caveats": len(doc["caveats"])},
               }
    for name, (spin, mass, redshift, tag) in EVENTS.items():
        print(f"Checking {name}", flush=True)
        track_samples = read_json(track/f"data/bh_grid_{tag}.json")["rows"]
        samples = []
        for frequency in (.12, .23, .31, .44, .60):
            gold = next(row for row in track_samples if row["omega"] == frequency)
            result = scattering(spin, frequency)
            refined = scattering(spin, frequency, tolerance=9e-13, extent=51, terms=46)
            samples.append({"Momega": frequency, "greybody": result["greybody"],
                            "track_greybody": gold["greybody"],
                            "independent_horizon_R_squared": abs(result["R_bh_c"])**2,
                            "track_horizon_R_squared": abs(complex(*gold["R_bh_c"]))**2,
                            "horizon_R_complex_error": abs(result["R_bh_c"]-complex(*gold["R_bh_c"])),
                            "transmission_complex_error": abs(result["T_bh"]-complex(*gold["T_bh"])),
                            "infinity_flux_residual": result["flux_residual_infty"],
                            "horizon_flux_residual": result["flux_residual_horizon"],
                            "greybody_refinement_abs_delta": abs(result["greybody"]-refined["greybody"])})
        sets = [row for row in doc["parameter_sets"] if row["remnant"] == name]
        fit_set = next(row for row in sets if row["label"] == "A_ohmic(gamma=0.1)" and row["epsilon"] == 1e-80)
        prompt = qnm(spin, 0, .55-.08j)
        expansion = independent_transmission(spin)
        fit = fit_headline(spin, mass, redshift, 1e-80, prompt, expansion)
        other_fit = fit_headline(spin, mass, redshift, 1e-40, prompt, expansion)
        fit["locking_error_rad"] = abs(float(np.angle(np.exp(1j*(
            fit["phase_rad"]-other_fit["phase_rad"]
            -2*spin/horizons(spin)[0]*(fit["rstar_M"]-other_fit["rstar_M"]))))))

        fit["track_delay_s"] = fit_set["echoes"][0]["delay_s_detector"]
        fit["track_phase_rad"] = fit_set["echoes"][0]["phase_rad"]
        fit["max_serialized_unit_error_s"] = max(
            abs(echo["delay_s_detector"]-echo["delay_M"]*fit["M_seconds"])
            for row in sets for echo in row["echoes"] if echo["delay_M"] is not None)
        maximum = maximum_gain(spin)
        results["events"][name] = {
            "qnm": [prompt.real, prompt.imag], "headline": fit, "gain": maximum,
            "scattering": samples, "classification": gain_classification(spin, maximum, sets),
            "low_frequency": [
                {"Momega": w, "numerical_amplification": -scattering(spin, w, flux_check=False)["greybody"],
                 "BCP_leading": low_frequency_bcp(spin, w)} for w in (.0025, .005, .01, .02)],
            "poles": [cavity_probe(spin, eps, gap) for eps, gap in
                      [(1e-10, .05), (1e-80, .05), (1e-80, .2), (1e-80, 0), (1e-80, 1e-6)]],
        }
        output.write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
    print(f"Wrote {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("track", type=Path)
    parser.add_argument("--output", type=Path, default=Path("audit_results.json"))
    args = parser.parse_args()
    main(args.track, args.output)
