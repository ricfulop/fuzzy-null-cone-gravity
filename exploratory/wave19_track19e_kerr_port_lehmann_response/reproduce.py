"""Reproduce the frozen local finite-bath, Kerr exterior and UV diagnostics."""

import csv
import gzip
import json
import math
import os
import resource
import time
from functools import cache, lru_cache
from pathlib import Path

for name, cap in {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2",
                  "MKL_NUM_THREADS": "2", "TORCH_NUM_THREADS": "4",
                  "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}.items():
    os.environ[name] = cap

import numpy as np
from scipy.linalg import expm, solve_sylvester

import bath
import kerr_exterior
import window
import x18_spectrum as inherited

ROOT = Path(__file__).resolve().parent
PREREG = json.loads((ROOT / "prereg_19e.json").read_text())
FREEZE_SHA = "2baf373254d51c4958e98fa063d7e77756984d1b"
MODES = PREREG["modes"]
FRACTIONS = np.array(PREREG["port"]["gain_fractions_of_m_omega_h"])
MSUN_METRES = 1476.625
PLANCK_METRES = 1.616255e-35
LOAD_LIMIT = 24
CPU_BUDGET_SECONDS = 40 * 3600


def cpu_seconds():
    usage = resource.getrusage(resource.RUSAGE_SELF)
    return usage.ru_utime + usage.ru_stime


def check_load(stage):
    if cpu_seconds() >= CPU_BUDGET_SECONDS:
        raise RuntimeError("Frozen local CPU budget reached")
    while os.getloadavg()[0] > LOAD_LIMIT:
        print(f"{stage}: waiting while load is {os.getloadavg()[0]:.2f}", flush=True)
        time.sleep(30)
    print(f"{stage}: CPU seconds {cpu_seconds():.2f}; load {os.getloadavg()[0]:.2f}", flush=True)


def write_json(name, values):
    (ROOT / name).write_text(json.dumps(values, indent=2, sort_keys=True,
                                       allow_nan=False) + "\n")


def calibrate():
    replay = inherited.published_replay()
    # Second angular algebra, exact rational costs, and unvectorized summation.
    norms = {b: [] for b in (6, 14, 24)}
    count = 1
    for j in range(2, 7):
        for l in range(2, 7):
            angular = bath.independent_coefficient(32, 2, j, l)
            if angular <= 1e-12:
                continue
            for k in range(1, 20):
                for r in range(1, 20):
                    e1, e2 = bath.cost(j, k, True), bath.cost(l, r, False)
                    if e1 + e2 <= 26:
                        count += 1
                        for b, terms in norms.items():
                            if e1 + e2 > b:
                                terms.append((0.08*angular)**2 * float(k*r/(e1*e2*(e1+e2-3))))
    replay["independent"] = {"dimension": count,
                             "norms": {str(b): math.fsum(val) for b, val in norms.items()}}
    return replay


def q_edge_and_uv():
    output, uv = [], []
    direct = None
    for cutoff in [14, *PREREG["surrogate"]["edge_cutoffs"]]:
        check_load(f"QHQ extent {cutoff}")
        table = inherited.pairs(32, cutoff)
        _, _, _, _, energy, vertex = table
        if cutoff == 14:
            lift = inherited.Lift(table, 6, cutoff)
            full = lift.full_matrix(0.08).toarray()
            eigenvalues, eigenvectors = np.linalg.eigh(full)
            reference = float((0.08 * (lift.probe @ eigenvectors[:len(lift.d2), 0]))**2)
            condensed = inherited.CondensedBudgetSix(table, cutoff).lowest_bright(0.08)
            direct = {"dimension": len(full), "edge": float(eigenvalues[0]), "residue": reference,
                      "edge_error": abs(eigenvalues[0]-condensed[0]),
                      "residue_error": abs(reference-condensed[1])}
            continue
        edge, residue = inherited.CondensedBudgetSix(table, cutoff).lowest_bright(0.08)
        output.append({"B_ext": cutoff, "edge": edge, "probe_residue": residue})
        # Vacuum pair diagnostic only. Divide out the source overlap. The
        # subtracted expression is evaluated directly to avoid cancellation.
        energy, vertex = energy[energy > 6], vertex[energy > 6]
        w = 1.5 * (0.08*vertex)**2
        nu = -1.0
        uv.append({"B_ext": cutoff, "chi0": float(-2*np.sum(w/energy)),
                   "subtracted_ImZ": float(np.sum(2*w*nu/(energy*(nu*nu-energy*energy))))})
    return {"rows": output, "direct": direct, "vacuum_pair_uv": uv}


def event_draws():
    for name, event in PREREG["events"].items():
        if "posterior" not in event:
            yield name, "median", event["a"], event["M_source"]
            continue
        low_m, mass, high_m = event["final_mass_source"]
        low_a, spin, high_a = event["final_spin"]
        yield name, "median", spin, mass
        for spin_name, a in (("lo", low_a), ("hi", high_a)):
            for mass_name, m in (("lo", low_m), ("hi", high_m)):
                yield name, f"spin_{spin_name}_mass_{mass_name}", a, m


def geometry(a, mass):
    root = math.sqrt(1-a*a)
    rp, rm = 1+root, 1-root
    ra = math.sqrt(2*rp)
    kappa = root/(2*rp)
    ratio_m = mass*MSUN_METRES/PLANCK_METRES
    ratio_r = ra*ratio_m
    log_offset = math.log((rp-rm)/(4*rp*rp)) - 2*math.log(ratio_m)
    rstar = rp + (2*rp*(log_offset-math.log(2))-2*rm*math.log((rp-rm)/2))/(rp-rm)
    maps = dict(zip(PREREG["rotating_time"]["maps_in_M_units"],
                    (rp, ra, 1/kappa, ratio_r/kappa), strict=True))
    return {"a": a, "mass_source": mass, "T_H": kappa/(2*math.pi), "Omega_H": a/(2*rp),
            "s": math.pi*ratio_r**2, "g_over_cg": math.sqrt(32*math.pi)/ratio_r,
            "wall_rstar_M": rstar, "wall_log_r_minus_rplus_M": log_offset, "maps": maps}


@cache
def exterior(a, ell, m):
    check_load(f"Kerr exterior a={a:.6f} ({ell},{m})")
    wave_numbers = FRACTIONS * m*geometry(a, 1)["Omega_H"]
    broad = [kerr_exterior.scattering(a, omega, ell=ell, m=m, tolerance=2e-11,
                                     extent=44, terms=36) for omega in wave_numbers]
    peaks = np.array([abs(row["R_bh_c"]) for row in broad])
    best = int(peaks.argmax())
    refined = kerr_exterior.scattering(a, wave_numbers[best], ell=ell, m=m,
                                        tolerance=3e-12, extent=62, terms=44)
    gain = abs(refined["R_bh_c"])
    error = max(5e-10, 10*max(abs(gain-peaks[best]), abs(refined["flux_residual_horizon"]),
                              abs(broad[best]["flux_residual_horizon"])))
    return {"sample_omega_M": wave_numbers.tolist(), "sample_gains": peaks.tolist(),
            "best": best, "best_gain_refined": gain, "guard": error,
            "greybody_refined": refined["greybody"],
            "max_flux_residual": max(abs(row["flux_residual_horizon"]) for row in broad)}


@cache
def prepared(rank, budget, ell):
    d, v, f = bath.make_bath(rank, budget, ell)
    out = {}
    for strength in (0, PREREG["g"]["stress_g"]):
        e, ft = bath.eigensystem(d, v, f, strength)
        out[strength] = (e, bath.transitions(e, ft))
    return out, float(np.sum(f**2)), len(d), float(np.linalg.norm(v, ord=np.inf))


def independent_response():
    d, v, f = bath.make_bath(32, 10, 2)
    h = np.diag(d) + 0.08*v
    beta = 1.8
    z = 0.37 + 0.51j
    rho = expm(-beta*h)
    rho /= np.trace(rho)
    lin = solve_sylvester(h + z*np.eye(len(h)), -h, rho @ f - f @ rho)
    direct = np.trace(f @ lin)
    e, fx = bath.eigensystem(d, v, f, 0.08)
    delta, w, _, _ = bath.thermal_measure(e, bath.transitions(e, fx), beta)
    spectral = np.sum(w*(1/(z-delta)-1/(z+delta)))
    return {"dimension": len(d), "z": [z.real, z.imag], "beta": beta,
            "chi_spectral_per_g2": [spectral.real, spectral.imag],
            "chi_direct_per_g2": [direct.real, direct.imag],
            "absolute_difference": abs(direct-spectral)}


@lru_cache(maxsize=96)
def _measure_profile(edge, eta, delta, w, witness):
    delta, w = np.asarray(delta), np.asarray(w)
    nodes = window.band_nodes(edge, delta, eta, witness)
    z = window.impedance(nodes, delta, w, eta)
    at_witness = window.impedance(witness, delta, w, eta)[0]
    return float(z.real.max(initial=0)), float(abs(z.imag).max(initial=0)), at_witness


def response_row(edge, eta, delta, w, witness, barrier, gain_error, g, force2, beta,
                 coalescent, unique_window):
    d_peak, x_peak, at_witness = _measure_profile(edge, eta, tuple(delta), tuple(w), witness)
    witness_z = g**2 * at_witness
    witness_gain = barrier * abs((1-witness_z)/(1+witness_z))
    absorption_upper = math.pi*beta/eta * force2 * g**2
    # For fixed D>=0, |R(D+iX)| has its minimum at X=0.
    if absorption_upper < 1:
        proven_wall_min = (1-absorption_upper)/(1+absorption_upper)
    else:
        proven_wall_min = 0.0
    guarded = float(witness_gain - gain_error)
    return {
        "window_half_width_cost": eta, "band_minus_nu_min": edge,
        "atoms_strictly_inside_count": int(np.count_nonzero(delta < edge)),
        "atoms_total_count": len(delta), "nearest_resolved_atom_cost": float(delta.min()) if len(delta) else None,
        "dissipative_peak_per_g2": d_peak,
        "reactive_abs_peak_per_g2_sampled": x_peak,
        "dissipative_peak": d_peak*g**2,
        "reactive_abs_peak_sampled": x_peak*g**2,
        "witness_k_times_lambda": witness, "witness_ReZ": float(witness_z.real),
        "witness_ImZ": float(witness_z.imag), "witness_loop_gain": float(witness_gain),
        "witness_guarded_loop_gain": guarded,
        "all_line_absorption_upper": absorption_upper,
        "exact_finite_g_witness_gain_lower": (barrier-gain_error)*proven_wall_min,
        "coalescing_dissipation_upper_per_g2": 2*math.pi/eta*coalescent,
        "passivity": "POSITIVE_REAL_PAIRED_MEASURE",
        "gain_status": "FAIL_WITNESS" if guarded > 1 else "NO_PASS_CERTIFICATE",
        "measurement_id": unique_window,
    }


def evaluate():
    response_rows, atoms, gain_rows, event_rows = [], {}, {}, {}
    cached = {}
    for event, draw, spin, mass in event_draws():
        geo = geometry(spin, mass)
        event_rows[f"{event}/{draw}"] = geo
        for ell, m in MODES:
            bh = exterior(spin, ell, m)
            gain_rows[f"{event}/{draw}/{ell},{m}"] = bh
            threshold = m * geo["Omega_H"]
            omega = bh["sample_omega_M"][bh["best"]]
            for label, lam in geo["maps"].items():
                beta = 1/(lam*geo["T_H"])
                edge, witness = lam*threshold, lam*(omega-threshold)
                family = f"{event}/{draw}/{ell}/{label}"
                for rank, budget, extended in PREREG["surrogate"]["regulators_N_B_Bext"]:
                    nominal, force2, dimension, vnorm = prepared(rank, budget, ell)
                    for stress, (e, transitions) in nominal.items():
                        coupling_slots = PREREG["g"]["c_g_slots"] if stress == 0 else [None]
                        key = f"{family}/{rank}/{budget}/{stress}"
                        if key not in atoms:
                            d, w, coalescent, p0 = bath.thermal_measure(e, transitions, beta)
                            atoms[key] = {"positive_delta": d.tolist(), "w_per_g2": w.tolist(),
                                          "measure_counting": "one row per transition, including equal gaps",
                                          "coalescing_weight_upper_per_g2": coalescent,
                                          "largest_occupation": p0, "beta_cost": beta}
                        record = atoms[key]
                        for c_g in coupling_slots:
                            g = geo["g_over_cg"]*c_g if c_g is not None else stress
                            for width in PREREG["renormalization"]["half_widths_cost"]:
                                obs = (key, m, width, c_g)
                                if obs not in cached:
                                    cached[obs] = response_row(
                                        edge, width, np.array(record["positive_delta"]),
                                        np.array(record["w_per_g2"]), witness,
                                        bh["best_gain_refined"], bh["guard"], g, force2, beta,
                                        record["coalescing_weight_upper_per_g2"],
                                        f"{key}/{m}/{width}/{c_g}")
                                row = dict(event=event, draw=draw, ell=ell, m=m, map_slot=label,
                                           N=rank, B=budget, B_ext=extended, Qstar=budget/geo["s"],
                                           c_g=c_g, g=g, beta_cost=beta, dimension=dimension,
                                           cubic_row_norm_upper=vnorm, atom_id=key,
                                           coupling_regime="lead_g2" if stress == 0 else "stress_exact")
                                row.update(cached[obs])
                                if stress == 0:
                                    row["gain_status"] = (
                                        "FAIL_EXACT_FINITE_G_BOUND"
                                        if row["exact_finite_g_witness_gain_lower"] > 1
                                        else row["gain_status"])
                                response_rows.append(row)
    return response_rows, atoms, gain_rows, event_rows


def summarize(rows, calibration, uv, independent, gain, events):
    primary = [r for r in rows if r["event"] == "GW250114_082203" and r["draw"] == "median"
               and (r["ell"], r["m"]) == (2, 2) and r["N"] == 32 and r["B"] == 12
               and r["B_ext"] == 26 and r["window_half_width_cost"] == 0.1 and r["c_g"] == 1.0]
    physical = [row for row in rows if row["coupling_regime"] == "lead_g2"]
    stress = [row for row in rows if row["coupling_regime"] == "stress_exact"]
    return {
        "prereg_sha": FREEZE_SHA,
        "posterior": PREREG["events"]["GW250114_082203"],
        "median_event_scales": {k: v for k, v in events.items() if k.endswith("/median")},
        "calibration": {"dimension": calibration["dimension"],
                        "sigma_norm_B6": calibration["budgets"][0]["norm"],
                        "independent_sigma_norm_B6": calibration["independent"]["norms"]["6"]},
        "independent_kubo_absolute_difference": independent["absolute_difference"],
        "edge_cutoff_cost": uv["rows"],
        "response": {
            "row_count": len(rows), "physical_scaling_row_count": len(physical),
            "physical_scaling_failed_count": sum(r["gain_status"].startswith("FAIL") for r in physical),
            "physical_scaling_bounded_failed_count": sum(
                r["gain_status"] == "FAIL_EXACT_FINITE_G_BOUND" for r in physical),
            "stress_row_count": len(stress),
            "stress_failed_count": sum(r["gain_status"].startswith("FAIL") for r in stress),
            "all_exact_finite_g_absorption_upper_max": max(r["all_line_absorption_upper"] for r in physical),
            "min_exact_finite_g_witness_gain_lower": min(r["exact_finite_g_witness_gain_lower"] for r in physical),
            "primary_rows": primary,
            "median_exterior_witnesses": {
                k: {"gain": v["best_gain_refined"], "guard": v["guard"]} for k, v in gain.items()
                if "/median/" in k},
        },
        "verdict": "OPEN",
        "recommendation": "HOLD",
        "derived_echo_injection_eligible": False,
        "on_source_search": False,
        "wave20_action": ("Derive the quadratic Kerr flux boundary overlap and contact term using the "
                          "constraint-reduced boundary action at the frozen surface, and match the "
                          "first nonzero on-shell cubic matrix element to the same corotating modes."),
    }


def main():
    check_load("calibration")
    calibration = calibrate()
    write_json("calibration.json", calibration)
    uv = q_edge_and_uv()
    write_json("edge_and_uv.json", uv)
    check_load("independent retained response")
    independent = independent_response()
    write_json("independent_response.json", independent)
    rows, atoms, gain, events = evaluate()
    with (ROOT / "response.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    encoded = json.dumps(atoms, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    (ROOT / "atoms.json.gz").write_bytes(gzip.compress(encoded, mtime=0))
    write_json("kerr_and_gain.json", {"events": events, "witnesses": gain})
    write_json("wave20_handoff.json", summarize(rows, calibration, uv, independent, gain, events))
    print(f"Finished, {len(rows)} rows; CPU seconds {cpu_seconds():.2f}", flush=True)


if __name__ == "__main__":
    main()
