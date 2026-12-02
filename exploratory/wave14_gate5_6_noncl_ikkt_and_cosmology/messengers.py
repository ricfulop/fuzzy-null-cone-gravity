"""First-echo template checks and conditional instrument benchmarks."""

import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

import h5py
import numpy as np
from scipy.signal.windows import tukey

import dataset_loaders as data
from kerr_track4 import (KerrTeukolsky2Plus1D, estimate_offsource_psd, kerr_thermo,
                         matched_filter_complex_snr, psi4_to_strain_fd)

HERE = Path(__file__).resolve().parent
SOLAR_TIME = 4.925490947641267e-6
LIGHT_M_S = 299792458.
PLANCK_LENGTH_M = 1.616255e-35
EVENTS = {
    "GW190519_153544": {"spin": .82, "spin_range": [.70, .92],
                       "spin_source": "fixed high-spin search benchmark, not an event posterior"},
    "GW200208_222617": {"spin": .83, "spin_range": [.57, .97],
                       "spin_source": "GWTC-3 Sec. VI A, posterior median and 90% interval"},
}
SPIN_CONTROLS = {
    "GW190519_153544": ((.79, "GWOSC C01:Mixed median"),),
    "GW200208_222617": ((.57, "GWTC-3 published 90% lower endpoint"),
                       (.97, "GWTC-3 published 90% upper endpoint")),
}
WALL_GAIN = .5


def echo_delay(rest_mass, redshift, spin):
    """Round trip to the wall one proper Planck length outside r+ at the equator."""
    th = kerr_thermo(spin)
    rp, rm = th["r_plus_M"], th["r_minus_M"]
    gap = rp-rm
    m_length = rest_mass*SOLAR_TIME*LIGHT_M_S
    dr = gap*(PLANCK_LENGTH_M/(2*rp*m_length))**2
    wall = rp+dr+(2*rp/gap)*np.log(dr/2)-(2*rm/gap)*np.log((gap+dr)/2)
    return -2*wall*rest_mass*(1+redshift)*SOLAR_TIME


def qnm_frequency_dimensionless(spin):
    """Berti–Cardoso–Will 220 real-frequency fit."""
    return 1.5251-1.1568*(1.-spin)**.1292


def passive_response(w, spin, gain=WALL_GAIN):
    """Bounded causal one-pole wall response; a declared transfer ansatz."""
    th = kerr_thermo(spin)
    gamma = th["kappa_H_M"]
    return -gain*gamma/(gamma-1j*(w-th["two_Omega_H_M"]))


def waveform(spin, dr, nth, observation=42.):
    # A fixed incident packet is reflected once. This is an isolated exterior
    # response driven at the computational boundary, without feedback.
    t = np.arange(901)*.2
    carrier = qnm_frequency_dimensionless(spin)
    pulse = np.exp(-.5*((t-28)/5)**2-1j*carrier*(t-28))
    w = 2*np.pi*np.fft.fftfreq(len(t), d=.2)
    # ifft is the forward transform for the exp(-i omega t) convention.
    drive = np.fft.fft(np.fft.ifft(pulse)*passive_response(w, spin))
    solver = KerrTeukolsky2Plus1D(spin, s=-2, m=2, rs_min=-28., rs_max=126.,
                                 drs_target=dr, nth=nth)
    result = solver.evolve_horizon_echo_injection(t, drive, obs_rs=observation)
    if not result["finite"]:
        raise RuntimeError("Nonfinite Kerr exterior propagation")
    h = psi4_to_strain_fd(t, result["wf_l2"], f_low_M=.14)
    start, end = 72., 150.
    mask = (t >= start) & (t <= end)
    segment = h[mask]*tukey(np.count_nonzero(mask), alpha=.30)
    peak = int(np.argmax(abs(segment)))
    return t[mask]-t[mask][peak], segment, {
        "dr": solver.drs, "n_theta": nth, "peak_M": float(t[mask][peak]),
        "strain_l2_l2_norm": float(np.linalg.norm(segment)),
        "curvature_l3_to_l2_norm": float(np.linalg.norm(result["wf_l3"][mask])/np.linalg.norm(result["wf_l2"][mask])),
    }


def verified_supplement():
    manifest = json.loads((HERE/"gwosc_supplement.json").read_text())
    out = {}
    for name, entries in manifest.items():
        out[name] = {}
        for key, entry in entries.items():
            p = data.get_cache_root()/entry["rel_path"]
            checksum = hashlib.sha256(p.read_bytes()).hexdigest()
            if checksum != entry["sha256"]:
                raise ValueError(f"Supplement digest mismatch for {name} {key}")
            out[name][key] = p
    return out


def fetch_supplement():
    manifest = json.loads((HERE/"gwosc_supplement.json").read_text())
    for entries in manifest.values():
        for entry in entries.values():
            path = data.get_cache_root()/entry["rel_path"]
            if path.exists() and hashlib.sha256(path.read_bytes()).hexdigest() == entry["sha256"]:
                continue
            with urlopen(entry["url"], timeout=60) as stream:
                raw = stream.read()
            if hashlib.sha256(raw).hexdigest() != entry["sha256"]:
                raise ValueError(f"Remote bytes differ from pinned digest for {entry['url']}")
            path.parent.mkdir(parents=True, exist_ok=True)
            temp = path.with_suffix(path.suffix+".tmp")
            temp.write_bytes(raw)
            temp.replace(path)


def read_strain(path):
    with h5py.File(path) as f:
        ds = f["strain/Strain"]
        mask_group = f["quality/simple"]
        names = [name.decode() for name in mask_group["DQShortnames"][:]]
        mask = np.asarray(mask_group["DQmask"][:], dtype=np.int64)
        strain = np.asarray(ds, dtype=np.float64)
        if not np.all(np.isfinite(strain)) or "DATA" not in names or not np.all(mask & (1 << names.index("DATA"))):
            raise ValueError("Invalid DATA coverage")
        return strain, float(ds.attrs["Xspacing"]), float(ds.attrs["Xstart"])


def scan_event(name, paths, output, spin_case=None):
    spec = EVENTS[name]
    spin, spin_source = spin_case or (spec["spin"], spec["spin_source"])
    meta = next(iter(json.loads(paths["meta"].read_text())["events"].values()))
    mass, z = meta["final_mass_source"], meta["redshift"]
    msec = mass*(1+z)*SOLAR_TIME
    f220 = qnm_frequency_dimensionless(spin)/(2*np.pi*msec)
    delay = echo_delay(mass, z, spin)
    # A fixed timing window around the benchmark; this is not a posterior-marginal search.
    half = max(.05, .12*delay)
    tc, hc, coarse = waveform(spin, .28, 8)
    tf, hf, fine = waveform(spin, .20, 10)
    h_ref = np.interp(tf, tc, hc.real, left=0., right=0.) + 1j*np.interp(tf, tc, hc.imag, left=0., right=0.)
    match = float(abs(np.vdot(hf, h_ref))/(np.linalg.norm(hf)*np.linalg.norm(h_ref)))
    if match < .98:
        raise ValueError(f"First-echo template grid mismatch ({name}): {match}")
    output.mkdir(parents=True, exist_ok=True)
    if spin_case is None:
        np.savetxt(output/f"{name}_template.csv", np.c_[tf, hf.real, hf.imag], delimiter=",",
                   header="t_over_M,re_h,im_h")

    snr = []
    centers = []
    autocorr = []
    offsets = None
    for det in ("H1", "L1"):
        strain, dt, start = read_strain(paths[det])
        if len(strain) != 131072 or dt != 1/4096:
            raise ValueError("Unexpected GWOSC sample grid")
        t0 = meta["GPS"]-start
        t = np.arange(len(strain))*dt - t0
        peak_grid = np.arange(len(strain))*dt - .25
        template = np.interp(peak_grid, tf*msec, hf.real, left=0., right=0.)
        template = np.roll(template, -round(.25/dt))
        fs, psd = estimate_offsource_psd(strain, 1/dt, t0)
        band = max(25., .55*f220), min(600., 1.6*f220)
        args = (dt, fs, psd, template, *band)
        stat, sigma = matched_filter_complex_snr(strain, *args)
        auto, _ = matched_filter_complex_snr(template, *args, tukey_alpha=0.)
        cc = round((t0+delay)/dt)
        width = int(np.ceil((half+.011)/dt))
        this_offsets = np.arange(-width, width+1)
        if offsets is not None and not np.array_equal(offsets, this_offsets):
            raise ValueError("Unequal detector grids")
        offsets = this_offsets
        centers.append(cc)
        snr.append(stat)
        autocorr.append(auto/sigma)

    snr = np.asarray(snr)
    idx = np.asarray(centers)[:, None]+offsets[None, :]
    def statistic(z):
        # Incoherent detector sum; a common offset tests the fixed time prediction.
        return float(np.max(np.sum(abs(z)**2, axis=0)))
    observed = statistic(np.take_along_axis(snr, idx, axis=1))
    # Non-overlapping off-source windows. Exclude merger, signal, segment edges.
    step = max(.25, 2*(half+.011)+.025)
    background_offsets = np.r_[np.arange(-12., -2., step), np.arange(4., 12., step)]
    windows = [np.take_along_axis(snr, idx+round(s/dt), axis=1) for s in background_offsets]
    background = np.array([statistic(window) for window in windows])
    null_p = (1+np.count_nonzero(background >= observed))/(1+len(background))
    cutoff = float(np.quantile(background, .95, method="higher"))
    auto = np.array(autocorr)[:, offsets % len(strain)]
    rng = np.random.default_rng(140906)
    injection_power = {}
    for rho in (3., 5., 8., 12.):
        # Use explicit equal norm and independent noise phases per detector.
        phase = np.exp(1j*rng.uniform(0, 2*np.pi, (len(windows), 2, 1)))
        count = sum(statistic(w+(rho/np.sqrt(2))*p*auto) > cutoff for w, p in zip(windows, phase))
        injection_power[str(rho)] = count/len(windows)
    return {
        "event": name, "catalog": meta["catalog.shortName"], "spin": spin,
        "spin_source": spin_source, "spin_range_for_delay_only": spec["spin_range"],
        "chi_eff": meta["chi_eff"], "published_network_merger_snr": meta["network_matched_filter_snr"],
        "detector_mass_solar": mass*(1+z), "f220_hz": float(f220),
        "echo_delay_s": float(delay), "fixed_window_halfwidth_s_including_11ms": half+.011,
        "spin_only_delay_s": [float(echo_delay(mass,z,a)) for a in spec["spin_range"]],
        "band_hz": band, "template": {"coarse": coarse, "fine": fine, "grid_match": match},
        "background_count": len(background), "background_95_stat": cutoff,
        "on_source_stat": observed, "empirical_p_nominal": float(null_p),
        "injection_power_at_background_95": injection_power,
    }


def benchmarks():
    fiducial = {"mass_source_Msun": 80., "z": .15, "spin": .85}
    rho = {"LIGO_O5": 30., "Einstein_Telescope": 100., "Cosmic_Explorer": 150.}
    m, z, a = fiducial.values()
    m_agn, z_agn, a_agn = 1.6e6, .00775, .90
    msec_agn = m_agn*(1+z_agn)*SOLAR_TIME
    w = qnm_frequency_dimensionless(a)
    return {
        "ground": {
            "scenario": fiducial, "first_echo_delay_s": float(echo_delay(m,z,a)),
            "f220_hz": w/(2*np.pi*SOLAR_TIME*m*(1+z)), "wall_magnitude_at_f220": float(abs(passive_response(w,a))),
            "target_echo_snr": 8., "assumed_ringdown_network_snr": rho,
            "minimum_detector_weighted_echo_to_ringdown_norm": {k: 8/v for k,v in rho.items()},
        },
        "LISA_MCG_06_30_15": {
            "mass_source_Msun": m_agn, "z": z_agn, "assumed_spin": a_agn,
            "if_a_merger_occurs_f220_mHz": float(1e3*qnm_frequency_dimensionless(a_agn)/(2*np.pi*msec_agn)),
            "if_a_merger_occurs_echo_delay_s": float(echo_delay(m_agn,z_agn,a_agn)),
            "trigger": "a detected binary merger in the host, with measured remnant mass and spin",
            "assumed_ringdown_snr": 100., "minimum_detector_weighted_echo_to_ringdown_norm": .08,
        },
        "Euclid_DR1": {"inputs": "cosmology_results.json, per-likelihood euclid_inputs",
                       "units": ["Mpc", "km/s/Mpc", "unitless", "unitless"],
                       "observable_vector": ["D_M", "H", "f_sigma8"],
                       "test": "Use available matched redshift bins and full published covariance; test posterior predictive residuals prospectively.",
                       "instrument_covariance_forecast": None},
        "CMB_S4_design_benchmark": {
            "a3": 0, "a3_definition": "declared dimension-five photon propagation coefficient",
            "assumed_Neff": 3.044, "scenario_sigma_Neff": .03,
            "scenario_sigma_r": .001, "primordial_r_model_prediction": None,
            "two_sided_95_delta_Neff_scenario": 1.96*.03,
            "r_null_95_upper_scenario_half_normal": 1.96*.001,
            "dimension_six": {"operator": "C_{mu nu}{}^{rho sigma} C_{rho sigma}{}^{alpha beta} C_{alpha beta}{}^{mu nu}",
                              "coefficient_units": "c6/Lambda^4 in Einstein-Hilbert bracket",
                              "on_shell_graviton_cubic": "The C^3 coefficient would also vanish in a benchmark that fixes the independent all-plus graviton amplitude to zero.",
                              "linear_FLRW_transfer_shift": 0.,
                              "first_nonzero_in_perturbation": "cubic; primordial tensor bispectrum if active during inflation",
                              "numerical_c6_limit": None},
        },
    }


def run(output, progress):
    paths = verified_supplement()
    responses = {}
    for index, (name, path) in enumerate(paths.items(), start=1):
        responses[name] = scan_event(name, path, output)
        row = responses[name]
        progress(index, f"{name} p={row['empirical_p_nominal']:.5f}, grid match={row['template']['grid_match']:.8f}",
                 {"grid_match": row["template"]["grid_match"], "echo_p": row["empirical_p_nominal"]})
    spin_controls = {}
    for name, cases in SPIN_CONTROLS.items():
        spin_controls[name] = []
        for case in cases:
            row = scan_event(name, paths[name], output, spin_case=case)
            spin_controls[name].append(row)
            index += 1
            progress(index, f"{name} spin {case[0]:.2f} control p={row['empirical_p_nominal']:.5f}",
                     {"grid_match": row["template"]["grid_match"], "echo_p": row["empirical_p_nominal"]})
    heasarc = {mission: len(data.load_heasarc_table(mission))
               for mission in ("ixpe_master", "fermi_gbm_bright", "nicer_master_deep")}
    result = {"events": responses, "spin_controls": spin_controls, "forecasts": benchmarks(), "heasarc_verified_rows": heasarc,
              "gate3_exact_wall_match_available": False,
              "absolute_reflectivity_constraint": None, "remote_gpu_usd": 0}
    (output/"messenger_results.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    progress(index+1, "HEASARC catalog integrity and conditional instrument benchmarks",
             {"heasarc_rows": sum(heasarc.values())})
    return result


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", required=True)
    parser.parse_args()
    fetch_supplement()
