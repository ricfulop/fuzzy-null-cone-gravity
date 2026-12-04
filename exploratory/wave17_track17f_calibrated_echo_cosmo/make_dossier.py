"""Compose falsifier_dossier_v2.json (pre-registration) from fixed choices and data-free inputs.

Run ONCE before any new on-source evaluation; its sha256 and UTC time go into decisions.tsv, and the file is
committed before the on-source stages run. Inputs used here contain no on-source echo statistic and no new
cosmology fit: the bank (16E transfers + 17E classification), the remnant posteriors, the data-quality masks
(window counts), and the frozen LCDM BAO prediction (published Planck 2018 parameters).
"""
import json
import time

from common import HERE, load, manifest

EPOCH = "2026-12-03"


def echo_entry():
    bank = load("bank_summary.json")
    man = manifest()["inputs"]
    ev = bank["events"]
    rows = bank["rows"]
    prim = {e: [r["id"] for r in rows if r["event"] == e and r["use"] == "conditional_injection"] for e in ev}
    therm = {e: [r["id"] for r in rows if r["event"] == e and r["use"] == "separate_threshold_sensitive"] for e in ev}
    dil = {e: [r["id"] for r in rows if r["event"] == e and r["use"] == "conditional_injection"
               and r["dilatation_tag"] == "compatible"] for e in ev}
    null = {e: [r["id"] for r in rows if r["event"] == e and r["use"] == "null_control"] for e in ev}
    gate = {e: {"tau220_s": ev[e]["tau220_s"], "inner_zero_s": [-0.25, 5 * ev[e]["tau220_s"]],
                "ramp_s": [5 * ev[e]["tau220_s"], 10 * ev[e]["tau220_s"]], "gate_end_E_s": 10 * ev[e]["tau220_s"],
                "shape": "sin^2 ramp from 0 to 1 over the ramp interval; 1 elsewhere"} for e in ev}
    files = {"GW150914": ["strain_GW150914_H1_4096", "strain_GW150914_L1_4096"],
             "GW190519_153544": ["strain_GW190519_H1_4096", "strain_GW190519_L1_4096"]}
    return {
        "id": "echo_gate_matched_imr_referenced_v2",
        "label": "phenomenological",
        "hypothesis_status": ("Every bank row is a conditional phenomenological injection. After Track 17E "
                              "(derived_echo = false, offset_selected = false) no derived nonzero echo prediction exists. "
                              "The classical matched ingoing port (Z = 1, R = 0, zero loop gain) is the theory-preferred "
                              "null; it is the 8 null-control rows."),
        "events": ["GW150914", "GW190519_153544"],
        "events_rule": "No other event is analysed under this entry.",
        "data": {
            "files": {e: {k: {"sha256": man[k]["sha256"], "gwosc_url": man[k]["gwosc_url"], "route": man[k]["route"]}
                          for k in ks} for e, ks in files.items()},
            "spans_gps": {"GW150914": [1126257415, 1126261511], "GW190519_153544": [1242312704, 1242316800]},
            "sample_rate_hz": 4096,
            "data_quality_rule": "Use a second only if DATA, CBC_CAT1 and CBC_CAT2 are set and NO_CBC_HW_INJ is set, "
                                 "in both detectors (GWOSC 1 Hz masks in the same files).",
            "coincident_valid_seconds": {"GW150914": 4096, "GW190519_153544": 2903},
        },
        "bank": {
            "catalog": bank["catalog_16e"], "classification": bank["handoff_17e"],
            "primary_family": {"definition": "the 32 conditional_injection rows of the event (A Ohmic gamma 0.1, 0.5, 2, 10; "
                                             "B Drude gamma 0.5, 1 with W 0.1, 1; eps 1e-10, 1e-20, 1e-40, 1e-80)",
                               "rows": prim},
            "thermal_family": {"definition": "the 8 separate_threshold_sensitive rows of the event; own trials; "
                                             "reported separately and never merged into the primary p", "rows": therm},
            "dilatation_subset": {"definition": "the 16 Ohmic primary rows tagged dilatation-compatible by 17E; "
                                                "secondary report with its own trials", "rows": dil},
            "null_controls": {"definition": "classical matched-port null (no echo); used as IMR-only injections that "
                                            "test merger leakage and the calibration", "rows": null},
            "excluded": "the 24 exclude_gain_flagged rows",
            "templates": ("pulse n = 1, 2, 3 is h_n(w) = K_n(w) h0(w) with 16E conventions (symmetric-source closure), "
                          "time-domain complex series at 4,096 Hz with the posterior-median detector-frame mass "
                          "(GW150914 68.788, GW190519_153544 146.480 Msun) and the 16E spins a_med = 0.69, 0.79; support = "
                          "central 99.5% of the pulse energy. h0 is the unit-amplitude prompt ringdown at t = 0, so alpha = 1 "
                          "below is the 16E symmetric-source echo amplitude relative to the fitted ringdown amplitude"),
            "template_content_sha256": bank["template_arrays"]["content_sha256"],
        },
        "time_origin": ("Per detector, the fitted IMR peak: complex matched filter of the whitened strain with the "
                        "IMRPhenomXPHM templates of X16F (imr_waveforms.json, commit 847b6f4; GWTC medians, mass scales "
                        "0.95, 1.00, 1.05) over arrival times GPS - 0.05 s to GPS + 0.20 s; the mass scale with the "
                        "largest network SNR is used for both detectors; the peak is the template sample maximizing "
                        "h+^2 + hx^2 placed at the fitted arrival time. t = 0 of the 16E prompt ringdown h0 is the "
                        "detector's IMR peak. The GWOSC GPS is never a time origin."),
        "whitening": ("Per detector and contiguous segment without missing samples (DATA set, no NaN): 128 s blocks "
                      "(the last block of a segment is aligned to its end); block PSD = median-averaged Welch "
                      "(Hann, 4 s segments, 50% overlap) over 4 s segments lying entirely in data-quality-valid seconds "
                      "within the block centre +-256 s; whitening by "
                      "division by sqrt(PSD fs/2) in the frequency domain on the block with 8 s Tukey-tapered margins "
                      "(margins discarded), pass band 20-1,900 Hz. Templates are whitened with the PSD of the block "
                      "containing the event GPS and cropped to their unwhitened support +-0.05 s."),
        "gate": {"applied_to": "whitened strain only", "centre": "each detector's IMR peak (background: the anchor "
                 "time with the on-source H1-L1 peak offset)", "geometry": gate,
                 "identical_at_every_anchor": True,
                 "visibility_rule": "pulse n of row r enters only if s_lo D_n + (support start relative to D_n) - 0.05 s "
                                    ">= gate end E; rows with no visible pulse are unsearchable and reported as such",
                 "implementation": "the gate multiplies the whitened strain; because every visible cropped template lies "
                                   "after E, full-stream filtering equals literal per-anchor gating. This identity is checked "
                                   "on >= 50 anchors per event with the literal gate applied (relative agreement <= 1e-9); "
                                   "on any failure the literal path is used everywhere"},
        "statistic": {
            "per_detector_pulse": "z = <y, w_c>/|w_c| + i <y, w_s>/|w_s| (y whitened, gated data; w_c, w_s whitened real "
                                  "and imaginary parts of the pulse); |z|^2 ~ chi^2_2 in Gaussian noise",
            "per_row": "Lambda_r = max over s in S_r of sum_{d in H1,L1} sum_{n visible} omega_{r,n,d} "
                       "|z_{r,n,d}(t_d + s D_n)|^2",
            "weights": "omega_{r,n,d} proportional to A_d^2 |w_{c,n,d}|^2 (expected SNR^2 of pulse n in detector d at the "
                       "16E amplitude), normalised to sum 1 over visible (n, d); A_d = fitted IMR peak strain amplitude",
            "delay_scale": "S_r = central 95% posterior interval of s = D_1(M, a)/D_1(M_med, a_med) with "
                           "D_1(M, a) = M [D_1,M + 2(|r*_w(a, eps)| - |r*_w(a_med, eps)|)]; grid step 1/(4096 max D_n) "
                           "(one sample at the latest visible pulse); positions rounded to the nearest sample",
            "phase_freedom": "each pulse in each detector is phase-maximised (incoherent over pulses and detectors)",
        },
        "background": {
            "anchors": "t_k = t_peak,H1 + k Delta (k != 0), Delta = footprint (latest visible pulse end at s_hi, plus "
                       "0.05 s, minus E, plus |t_H1 - t_L1| + 0.01 s), rounded up to 0.01 s",
            "exclusion": "|t_k - t_peak| < 16 s",
            "validity": "[t_k - 4.25 s, t_k + latest pulse end + 4 s] valid in both detectors",
            "zero_lag_only": True,
            "independent_windows_estimate": {"GW150914": 3755, "GW190519_153544": 916},
            "resolution_floor_estimate": {"GW150914": 1 / 3756, "GW190519_153544": 1 / 917},
            "slides_are_trials": False,
        },
        "exchangeability": ("Anderson-Darling k-sample test of the primary-family statistic T between anchors with "
                            "|t_k - t_peak| <= 300 s and the rest. If p_AD < 0.01, the near-merger anchors "
                            "(|t_k - t_peak| <= 600 s) become the calibration set and the result is flagged; if that set "
                            "has fewer than 370 windows the event's echo verdict is HOLD (background insufficient)."),
        "calibration": {
            "pool": "the N background windows plus the evaluated window (on-source; or one injected window, whose anchor "
                    "is then removed from the background)",
            "per_row_p": "p_r,i = #{j in pool: Lambda_r,j >= Lambda_r,i}/|pool|; for the on-source window this is "
                         "(1 + #{anchors with Lambda_r >= Lambda_r,on})/(N + 1)",
            "bank_look_elsewhere": ("T_i = min_r p_r,i over the searchable primary rows; event P = #{i in pool: T_i <= T_eval}"
                                    "/|pool| (Westfall-Young min-p permutation calibration over the bank, exact under "
                                    "exchangeability); Bonferroni and Sidak over the searchable rows are reported as bounds"),
            "families": "thermal family and dilatation subset each get their own min-p P by the same rule; secondary",
            "uncertainty": "Clopper-Pearson 95% interval on the exceedance count",
            "combination": "two-event Sidak 1 - (1 - min P)^2 (primary); Fisher's method (secondary)",
        },
        "injections": {
            "anchors": "the 40 valid background anchors nearest the event; injection j of a row uses anchor j mod 40",
            "seed": 20261203,
            "per_row": 60, "amplitude_grid_alpha": [0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0],
            "signal": ("on-source best-fit IMR (per detector) plus alpha A_d Re[e^{i(phi_d + phi_0)} sum_n e^{i n psi} "
                       "h_n^{(M,a)}(t)] with phi_d the fitted ringdown phase in detector d, (M, a) a joint "
                       "remnant-posterior draw, phi_0 and psi uniform; pulse n is placed at "
                       "D_n(M, a) = (G M/c^3)[D_n,M + 2n(|r*_w(a, eps)| - |r*_w(a_med, eps)|)] (D_n,M the bank delay in "
                       "units of M) and its shape is time-stretched about its delay by (M/M_med) omega_R(a_med)/omega_R(a) "
                       "(Berti (2,2,0) fit)"),
            "pipeline": "whitened with the anchor's block PSD, IMR peak re-fitted (same mass scale; arrival-time window "
                        "placed as on-source relative to the injected merger), gated and scored exactly as on-source; "
                        "P from the background",
            "recovery": "P <= 0.0027 (familywise over the bank)",
            "sensitivity_floor": "alpha_50 and alpha_90 (50% and 90% recovery), interpolated in log alpha, plus the "
                                 "network optimal echo SNR at alpha_50; reported as '> 10' when not reached",
            "null_controls": "IMR-only injections (the classical matched-port null rows: no echo) at the 200 valid anchors "
                              "nearest the event; P must be consistent with uniform (one-sided KS p > 0.01)",
            "time_origin_robustness": "secondary: on-source P recomputed with the IMR peak from the other two mass scales",
        },
        "thresholds": {"per_event_familywise_p": 0.0027, "combined_p": 0.0027,
                       "reachable": {"GW150914": True, "GW190519_153544": True,
                                     "reason": "independent windows exceed 370 (Lean-certified requirement)"}},
        "interpretation": [
            "An echo claim needs combined p <= 0.0027 with the exchangeability test passed and null controls uniform.",
            "A non-detection with alpha_50 < 1 for a row is stated as: that row is phenomenologically disfavoured at the "
            "16E symmetric-source amplitude, conditional on the closure. It is never a statement about Paper II.",
            "No other statistic, gate, bank or event may be substituted after the on-source look.",
        ],
    }


def wz_entry():
    return {
        "id": "wz_phantom_crossing_AL_free_v2",
        "label": "phenomenological",
        "statistic": "Q = min chi^2(non-phantom CPL: w0 >= -1 and w0 + wa >= -1) - min chi^2(unrestricted CPL)",
        "A_L_treatment": {
            "primary": "A_L free and profiled (flat, 0.6-1.8) in every fit",
            "lensing_reconstruction": "when a lensing-reconstruction likelihood is included, two variants: (a) consistent, "
                                      "A_L scales C_L^phiphi in the reconstruction as well as the lensed spectra; "
                                      "(b) smoothing-only, A_L scales the lensed primary spectra and the reconstruction "
                                      "uses the physical C_L^phiphi",
            "reference": "A_L = 1 fits are reported only for comparison with X16F",
        },
        "profiled_parameters": "omega_b, omega_c, 100 theta_MC, tau, ln(1e10 A_s), n_s, A_L and every likelihood nuisance",
        "datasets": {
            "BAO": "DESI DR2 (always)",
            "SN": ["DES-SN5YR", "Pantheon+", "Union3 (if runnable)"],
            "CMB_combinations": {
                "C1": "Planck 2018 plik-lite TTTEEE + two low-l TT bins + SimAll low-l EE (X16F reference)",
                "C2": "C1 + Planck PR4 lensing reconstruction (variant a)",
                "C3": "C1 + Planck PR4 lensing + ACT DR6 lensing, joint (variant a)",
                "C4": "C2 with variant b",
                "C5": "Planck PR4 CamSpec TTTEEE + low-l TT + SimAll low-l EE + PR4 lensing (if runnable)",
                "C6": "ACT DR6 CMB-only (foreground-marginalised) + Planck plik-lite restricted to TT l < 1000 and "
                      "TE/EE l < 600 (P-ACT-style cut) + two low-l TT bins + SimAll low-l EE + ACT DR6 lensing (if runnable)",
            },
            "runnable_rule": "a likelihood is runnable if it installs at $0 from public sources and reproduces its "
                             "package's published reference value or test to the package's stated tolerance; every "
                             "non-runnable candidate is recorded with its error",
            "independent_of_plik_highl": ["C2-C4 add lensing data", "C5", "C6"],
        },
        "calibration": {
            "method": "X16F method extended: CAMB grid in (w0, wa), exact at nodes and bicubic between them; all other "
                      "parameters including A_L enter linearly (profiled analytically); parametric bootstrap",
            "null_points": "at least 9 on the non-phantom boundary: the Lambda corner, 4 on the face w0 + wa = -1, "
                           "3 on the face w0 = -1, and the constrained best fit",
            "simulations": "20,000 per null point for every combination labelled 'calibrated'; others use the "
                           "chi-bar^2 mixture at the corner cone angle and are labelled approximate",
            "headline": "the supremum p over tested null points, with 95% Monte Carlo interval ends on every z",
            "nuisance_treatment": "linear (stated); exact re-profiles at >= 4 off-node points validate the emulator",
        },
        "freezing_vs_thawing": "Delta chi^2 of freezing (w0 >= -1, wa >= 0) and thawing (w0 >= -1, w0 + wa >= -1, "
                               "wa <= 0) relative to unrestricted CPL, A_L free; disfavoured is never excluded",
        "thresholds": {"A_L_robust_preference_one_sided_p": 0.00135,
                       "A_L_robust_preference_falsified_if": "sup p > 0.0228 (2 sigma one-sided) under every independent "
                                                             "combination for that SN sample",
                       "reachable": True},
        "wording": ["Every statement names its SN sample and carries the A_L treatment.",
                    "Say 'removing all CMB information', never 'dropping the compressed block'.",
                    "Not a detection and not evidence of phantom physics."],
    }


def bao_entry():
    b = load("bao_frozen_prediction.json")
    return {
        "id": "bao_desi_z0p934_frozen_lcdm_v2",
        "label": "phenomenological",
        "observable": "D_M(z = 0.934)/r_d from DESI LRG+ELG BAO",
        "frozen_prediction": {"model": "flat LCDM, Planck 2018 TT,TE,EE+lowE+lensing (arXiv:1807.06209v4 Table 2) means, "
                                       "m_nu = 0.06 eV",
                              "DM_over_rd": b["prediction"]["DM_over_rd"], "sigma_pred": b["sigma_pred"]["DM_over_rd"],
                              "DH_over_rd": b["prediction"]["DH_over_rd"], "sigma_pred_DH": b["sigma_pred"]["DH_over_rd"],
                              "camb_version": b["camb_version"]},
        "current": {"desi_dr2": b["desi_dr2"], "residual_sigma": b["dr2_residual_sigma_DM"]},
        "falsifier": {"data": "DESI DR3 (or later) D_M/r_d at the same tracer and z_eff",
                      "rule": "frozen LCDM at z = 0.934 is falsified if |D_M/r_d - prediction| > "
                              "3 sqrt(sigma_data^2 + sigma_pred^2)",
                      "forecast_sigma_DR3": b["dr3_forecast_sigma_DM"], "forecast_threshold_abs": b["dr3_threshold_abs_DM"],
                      "reachable": True},
    }


def main():
    doc = {
        "schema": "wave17_track17f_falsifier_dossier_v2",
        "status": "pre-registered before any new on-source evaluation",
        "label": "phenomenological",
        "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "supersedes": "Track 16F falsifier_dossier_v1 (commit 39e51fa), with X16F errata 1-9 applied",
        "binding_wording": [
            "There is no echo evidence for GW150914 in this program (X16F erratum 1).",
            "Every gated echo statistic is calibrated against a gate-matched background; only whitened or line-notched "
            "strain is gated; delays and gate centres are measured from each detector's fitted IMR peak.",
            "Slide counts are never trials.",
            "Every phantom statement names its SN sample and carries the A_L caveat.",
            "No derived nonzero echo prediction exists after Track 17E; all bank rows are conditional phenomenological "
            "injections; the classical matched-port null is theory-preferred.",
            "Every statement in this dossier is phenomenological.",
        ],
        "entries": [echo_entry(), wz_entry(), bao_entry()],
    }
    text = json.dumps(doc, allow_nan=False, indent=1) + "\n"
    (HERE / "falsifier_dossier_v2.json").write_text(text)
    print("written", len(text))


if __name__ == "__main__":
    main()
