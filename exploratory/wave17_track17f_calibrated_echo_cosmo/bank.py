"""Echo bank for Track 17F: classification from Track 17E's handoff, per-pulse time-domain templates from
Track 16E's transfer functions, and the remnant-posterior delay-scale ranges.

Row classification (17E `wall_principle_handoff.json`, commit 37eb226, sha256 pinned below):
  conditional_injection (64; 32 per event)  -> primary search family and conditional injections
  separate_threshold_sensitive (16)          -> separate thermal family, own trials
  null_control (8)                           -> classical matched ingoing port (Z = 1, R = 0): no echo;
                                                used as IMR-only injections (theory-preferred null)
  exclude_gain_flagged (24)                  -> excluded
Every bank row is a conditional phenomenological injection: no derived nonzero echo exists within the tested
hypothesis class (17E; X17E). The claim is conditional: Paper II's projected self-energy Sigma_P has not been
computed at a Kerr port.

Pulse n of a row is h_n(w) = K_n(w) h0(w) (16E conventions: K_n = T_bh R_bh^(n-1) (R_w e^{-2ik r*_w})^n,
h0 = taper(w) i/(w - w_220), symmetric-source closure), evaluated as a complex (one-sided, e^{-iwt}) time
series on the 4,096 Hz detector grid with the posterior-median detector-frame mass. Its real and imaginary
parts are a quadrature pair, so a complex matched filter maximizes over the unknown phase of each pulse.
"""
import json
import math
import sys

import numpy as np

from common import HERE, cache_dir, load, save, sha256, sha256_bytes

sys.path.insert(0, str(HERE / "kerr16e"))  # the verbatim 16E modules import each other by bare name
import echo as e16  # noqa: E402
import kerr_core as kc  # noqa: E402
import wall_model as wm  # noqa: E402

e16.DATA = str(HERE / "kerr16e" / "data")
FS = 4096
EVENTS = ("GW150914", "GW190519_153544")
GRID = {"GW150914": "a0p69", "GW190519_153544": "a0p79"}
HANDOFF_17E = "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave17-track17e-wall-principle-2026-12-03/wall_principle_handoff.json"
HANDOFF_17E_SHA256 = "2443ada822132b108a3803e7ab4d14d82b50769725b62737cc7f9589a958cc44"
ENERGY_WINDOW = (0.0025, 0.9975)     # pulse support: central 99.5% of the pulse energy
S_QUANTILES = (0.025, 0.975)         # delay-scale search range: central 95% of the remnant posterior
N_PULSES = 3


def family_from_label(label, T_H):
    for fam in wm.family_catalog(T_H):
        if fam.label() == label:
            return fam
    raise KeyError(label)


def load_handoff():
    if sha256(HANDOFF_17E) != HANDOFF_17E_SHA256:
        raise ValueError("17E handoff sha256 changed")
    return json.loads(open(HANDOFF_17E).read())


def catalog_rows():
    cat = json.loads((HERE / "kerr16e" / "echo_template.json").read_text())
    return cat, {p["id"]: p for p in cat["parameter_sets"]}


def rstar_abs(eps, a):
    return abs(float(kc.rstar_wall(eps, a)))


def pulse_series(eng, K, sec_per_M, t_lo, t_hi):
    """Complex pulse h(t) = sum_j h0_j K_j exp(-i w_j t) dw/2pi on the 4096 Hz grid t in [t_lo, t_hi] seconds."""
    t_s = np.arange(int(math.floor(t_lo * FS)), int(math.ceil(t_hi * FS)) + 1) / FS
    t_M = t_s / sec_per_M
    spec = eng.h0 * K * eng.dw / (2 * math.pi)
    out = np.empty(t_M.size, complex)
    for i in range(0, t_M.size, 256):
        out[i:i + 256] = np.exp(-1j * np.outer(t_M[i:i + 256], eng.w)) @ spec
    return t_s, out


def coarse_support(eng, K, sec_per_M):
    """Energy-support window of a pulse from the 16E FFT grid (time in seconds)."""
    F = eng.h0 * K
    hs = np.fft.fft(F, eng.nfft) * eng.dw / (2 * math.pi)
    t = 2 * math.pi * np.arange(eng.nfft) / (eng.nfft * eng.dw)
    hs = hs * np.exp(-1j * eng.wlo * t)
    half = t < eng.Tw / 2
    p = np.abs(hs[half]) ** 2
    c = np.cumsum(p) / np.sum(p)
    lo = t[half][np.searchsorted(c, ENERGY_WINDOW[0])]
    hi = t[half][np.searchsorted(c, ENERGY_WINDOW[1])]
    return lo * sec_per_M, hi * sec_per_M


def build():
    handoff = load_handoff()
    cat, cat_by_id = catalog_rows()
    post = load("remnant_posterior.json")
    rows_out, arrays = [], {}
    for ev in EVENTS:
        rem = cat["remnants"][ev]
        a_med_cat = rem["a"]
        M_med = post[ev]["Mf_det_median"]
        sec_per_M = M_med * e16.G_MSUN_S
        bh = e16.BHInterp(GRID[ev])
        w220 = complex(*rem["omega_220"])
        eng = e16.EchoEngine(bh, w220)
        draws_M = np.asarray(post[ev]["draws"]["Mf_det"])
        draws_a = np.asarray(post[ev]["draws"]["af"])
        tau220_s = sec_per_M / abs(w220.imag)
        for r in handoff["rows"]:
            if r["event"] != ev or r["use"] == "exclude_gain_flagged":
                continue
            c = cat_by_id[r["id"]]
            fam = family_from_label(c["label"], rem["T_H"])
            eps = r["epsilon"]
            rsw = float(kc.rstar_wall(eps, a_med_cat))
            entry = {"id": r["id"], "event": ev, "family": r["family"], "label": c["label"], "use": r["use"],
                     "dilatation_tag": r["principle_tags"]["dilatation"],
                     "classical_port_tag": r["principle_tags"]["classical_ingoing_port_match"],
                     "epsilon": eps, "gain_margin": r["gain_margin"], "rstar_wall_M": rsw,
                     "label_17e": "conditional phenomenological injection" if r["use"] != "null_control"
                     else "classical matched-port null (theory-preferred null; no echo)"}
            if r["use"] == "null_control":
                entry["pulses"] = []
                rows_out.append(entry)
                continue
            Ks = eng.transfers(fam, rsw, N_PULSES)
            fits = eng.template(fam, rsw, N_PULSES)
            pulses = []
            for n, (K, fit) in enumerate(zip(Ks, fits), start=1):
                cat_e = c["echoes"][n - 1]
                D_s = fit["delay_M"] * sec_per_M
                lo, hi = coarse_support(eng, K, sec_per_M)
                t_s, h = pulse_series(eng, K, sec_per_M, lo, hi)
                key = f"{r['id']}|n={n}"
                arrays[key] = h
                pulses.append({"n": n, "delay_M": fit["delay_M"], "delay_s": D_s,
                               "delay_M_catalog": cat_e["delay_M"], "delay_diff_M": fit["delay_M"] - cat_e["delay_M"],
                               "amplitude_rel_h0": fit["amplitude"], "rms_ratio": fit["rms_ratio"], "match": fit["match"],
                               "support_s": [float(t_s[0]), float(t_s[-1])],
                               "support_rel_delay_s": [float(t_s[0] - D_s), float(t_s[-1] - D_s)],
                               "n_samples": int(t_s.size), "first_sample_index": int(round(t_s[0] * FS)),
                               "energy_strain_units": float(np.sum(np.abs(h) ** 2) / FS)})
            # delay scale s = D_1(M, a) / D_1(M_med, a_med): mass scaling plus the wall tortoise shift with spin
            D1_M = pulses[0]["delay_M"]
            shift = np.array([2 * (rstar_abs(eps, a) - rstar_abs(eps, a_med_cat)) for a in draws_a])
            s_draws = (draws_M / M_med) * (D1_M + shift) / D1_M
            entry["s_range"] = [float(np.quantile(s_draws, S_QUANTILES[0])), float(np.quantile(s_draws, S_QUANTILES[1]))]
            entry["s_median"] = float(np.median(s_draws))
            entry["pulses"] = pulses
            rows_out.append(entry)
    blob = b"".join(np.ascontiguousarray(arrays[k]).tobytes() for k in sorted(arrays))
    path = cache_dir("bank") / "pulse_templates.npz"
    np.savez(path, **{k.replace("|", "__"): v for k, v in arrays.items()})
    summary = {
        "handoff_17e": {"path": HANDOFF_17E, "sha256": HANDOFF_17E_SHA256, "commit": "37eb22695d28838b42db629332d6be47036c925f",
                        "repo_path": "exploratory/wave17_track17e_wall_principle/wall_principle_handoff.json",
                        "derived_echo": handoff["derived_echo"], "offset_selected": handoff["offset_selected"],
                        "classification_counts": handoff["classification_counts"], "new_rows": handoff["new_rows"]},
        "catalog_16e": {"commit": "7ae8031", "path": "exploratory/wave16_track16e_kerr_wall_response/echo_template.json",
                        "sha256": sha256(HERE / "kerr16e" / "echo_template.json")},
        "conventions": {"time_origin": "t = 0 of the 16E prompt ringdown h0 is placed at each detector's fitted IMR peak",
                        "mass": "posterior-median detector-frame final mass", "energy_window": list(ENERGY_WINDOW),
                        "s_quantiles": list(S_QUANTILES),
                        "s_definition": "D_1(M, a)/D_1(M_med, a_med) with D_1(M, a) = M [D_1,M + 2(|r*_w(a, eps)| - |r*_w(a_med, eps)|)]"},
        "events": {ev: {"Mf_det_median": load("remnant_posterior.json")[ev]["Mf_det_median"],
                        "sec_per_M": load("remnant_posterior.json")[ev]["Mf_det_median"] * e16.G_MSUN_S,
                        "tau220_s": load("remnant_posterior.json")[ev]["Mf_det_median"] * e16.G_MSUN_S
                        / abs(cat["remnants"][ev]["omega_220"][1]),
                        "f220_hz": cat["remnants"][ev]["omega_220"][0]
                        / (2 * math.pi * load("remnant_posterior.json")[ev]["Mf_det_median"] * e16.G_MSUN_S)}
                   for ev in EVENTS},
        "template_arrays": {"cache_file": str(path), "content_sha256": sha256_bytes(blob), "n_pulses": len(arrays)},
        "rows": rows_out,
        "counts": {u: sum(r["use"] == u for r in rows_out) for u in
                   ("conditional_injection", "separate_threshold_sensitive", "null_control")},
    }
    save("bank_summary.json", summary)
    return summary


def load_templates():
    """Return {row_id|n=k: complex array} from the cache, checking the content hash."""
    summ = load("bank_summary.json")
    data = np.load(summ["template_arrays"]["cache_file"])
    arrays = {k.replace("__", "|"): data[k] for k in data.files}
    blob = b"".join(np.ascontiguousarray(arrays[k]).tobytes() for k in sorted(arrays))
    if sha256_bytes(blob) != summ["template_arrays"]["content_sha256"]:
        raise ValueError("template cache hash mismatch; rerun bank.py")
    return arrays


if __name__ == "__main__":
    s = build()
    print(s["counts"], s["template_arrays"])
    for r in s["rows"][:3] + s["rows"][-3:]:
        print(r["id"], r["use"], r.get("s_range"), [(p["n"], round(p["delay_s"], 4), round(p["delay_diff_M"], 6),
                                                    [round(x, 4) for x in p["support_rel_delay_s"]], round(p["rms_ratio"], 3))
                                                   for p in r["pulses"]])
