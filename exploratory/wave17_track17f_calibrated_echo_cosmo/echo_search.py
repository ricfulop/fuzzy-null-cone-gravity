"""Gate-matched, IMR-peak-referenced echo search: the stages of dossier v2 entry echo_gate_matched_imr_referenced_v2.

usage: python3 -s echo_search.py <stage> [event] [analysis: primary | secondary_transient_vetoed]
stages (run in this order; the on-source echo statistic is computed only in 'onsource'):
  prep        whiten both detectors (cache) and record segments, blocks and whitening checks
  imr         fit the IMR peak per detector (on-source merger fit; not an echo statistic)
  background  gate-matched background: anchors, per-row Lambda for every anchor (full-stream filtering)
  exchange    Anderson-Darling exchangeability (near <= 300 s vs far), background only
  literal     literal-gate check: per-anchor gating of whitened strain and direct inner products
  inject      near-merger injections of every searchable row; recovery curves and sensitivity floors
  null        IMR-only injections (classical matched-port null) at the 200 nearest anchors
  onsource    on-source statistic, per-row p, familywise P with Clopper-Pearson intervals, robustness
  combine     two-event Sidak and Fisher, summary -> echo_results.json
"""
import json
import math
import sys
import time

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.stats import anderson_ksamp, kstest

import echo_core as ec
from common import cache_dir, load, save

sys.path.insert(0, str(ec.HERE / "kerr16e"))
import kerr_core as kc  # noqa: E402

FS = ec.FS
SEED = 20261203
ALPHAS = np.array([0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0])
N_INJ_ANCHORS = 40
N_PER_ROW = 60
N_NULL = 200
N_LITERAL = 50
THRESH = 0.0027
NEAR_S, FALLBACK_S = 300.0, 600.0
PRE_S = 2.0          # local span before the peak (IMR re-fit needs the inspiral template)
POST_PAD_S = 0.5
A_MED = {"GW150914": 0.69, "GW190519_153544": 0.79}


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def wcache(event, det):
    return cache_dir("whiten") / f"{event}_{det}.npz"


# ============================================================================================================
# prep
def stage_prep(event):
    out = {}
    for det in ec.DETS:
        st = ec.load_strain(ec.EVENTS[event]["files"][det])
        w = ec.whiten_stream(st)
        usable = st["valid"] & w["whitened"]
        np.savez(wcache(event, det), y=w["y"], whitened=w["whitened"], valid=st["valid"], data_ok=st["data_ok"],
                 block_of_second=w["block_of_second"], psds=w["psds"], psd_f=w["psd_f"], t0=st["t0"])
        # whitening checks on usable seconds: per-block standard deviation and excess kurtosis
        y = w["y"]
        stds, kurt = [], []
        for b, blk in enumerate(w["blocks"]):
            secs = np.flatnonzero((w["block_of_second"] == b) & usable)
            if secs.size < 16:
                continue
            v = np.concatenate([y[s * FS:(s + 1) * FS] for s in secs])
            stds.append(float(v.std()))
            kurt.append(float(np.mean((v - v.mean()) ** 4) / v.var() ** 2 - 3))
        out[det] = {"t0": st["t0"], "data_ok_seconds": int(st["data_ok"].sum()), "valid_seconds": int(st["valid"].sum()),
                    "whitened_seconds": int(w["whitened"].sum()), "usable_seconds": int(usable.sum()),
                    "data_segments": ec.runs(st["data_ok"]), "n_blocks": len(w["blocks"]), "blocks": w["blocks"],
                    "whitened_std_median": float(np.median(stds)), "whitened_std_range": [min(stds), max(stds)],
                    "band_expected_std": math.sqrt((ec.BAND[1] - ec.BAND[0]) / (FS / 2)),
                    "excess_kurtosis_median": float(np.median(kurt)), "excess_kurtosis_max": float(max(kurt))}
        log(event, det, {k: v for k, v in out[det].items() if k not in ("blocks", "data_segments")})
    a = np.load(wcache(event, "H1"))["valid"]
    b = np.load(wcache(event, "L1"))["valid"]
    out["coincident_valid_seconds"] = int((a & b).sum())
    res = load("echo_preprocess.json") if (ec.HERE / "echo_preprocess.json").exists() else {}
    res[event] = out
    save("echo_preprocess.json", res)


def stream(event, det):
    d = np.load(wcache(event, det))
    return {k: d[k] for k in d.files}


def block_psd(s, t_gps):
    sec = int(math.floor(t_gps - float(s["t0"])))
    b = int(s["block_of_second"][sec])
    if b < 0:
        raise ValueError("time not in a whitened block")
    return s["psd_f"], s["psds"][b]


# ============================================================================================================
# imr
def imr_filters(event, s_by_det, scale):
    tpl = ec.load_inputs_imr()[event]
    gps = ec.EVENTS[event]["gps"]
    out = {}
    for det in ec.DETS:
        psd_f, psd = block_psd(s_by_det[det], gps)
        out[det] = ec.imr_filter(tpl["hplus"][scale], tpl["hcross"][scale], tpl["peak_index"][scale], psd_f, psd)
    return out


def complex_peak(event, scale, a_plus, a_cross):
    tpl = ec.load_inputs_imr()[event]
    k = tpl["peak_index"][scale]
    hc = tpl["hplus"][scale][k] - 1j * tpl["hcross"][scale][k]
    c = (a_plus + 1j * a_cross) * hc
    return abs(c), math.atan2(c.imag, c.real)


def stage_imr(event):
    gps = ec.EVENTS[event]["gps"]
    s_by_det = {d: stream(event, d) for d in ec.DETS}
    scales = ec.load_inputs_imr()[event]["mass_scales"]
    res = {"window_gps": [gps + ec.IMR_WINDOW_S[0], gps + ec.IMR_WINDOW_S[1]], "scales": {}}
    for sc in scales:
        key = str(sc)
        filt = imr_filters(event, s_by_det, key)
        per = {}
        for det in ec.DETS:
            s = s_by_det[det]
            t0 = float(s["t0"])
            p_lo = int(math.ceil((gps + ec.IMR_WINDOW_S[0] - t0) * FS))
            p_hi = int(math.floor((gps + ec.IMR_WINDOW_S[1] - t0) * FS))
            fit = ec.fit_peak(s["y"], filt[det], p_lo, p_hi)
            amp, phase = complex_peak(event, key, fit["A_plus"], fit["A_cross"])
            fit.update({"t_peak_gps": t0 + fit["peak_sample"] / FS, "t_peak_minus_gps_ms": 1e3 * (t0 + fit["peak_sample"] / FS - gps),
                        "snr": math.sqrt(fit["snr2"]), "A_d": amp, "phi_d": phase,
                        "at_window_edge": fit["peak_sample"] in (p_lo, p_hi)})
            per[det] = fit
        net = math.sqrt(sum(per[d]["snr2"] for d in ec.DETS))
        res["scales"][key] = {"detectors": per, "network_snr": net,
                              "L1_minus_H1_ms": per["L1"]["t_peak_minus_gps_ms"] - per["H1"]["t_peak_minus_gps_ms"]}
        log(event, key, round(net, 3), {d: (round(per[d]["t_peak_minus_gps_ms"], 2), round(per[d]["snr"], 2)) for d in ec.DETS})
    best = max(res["scales"], key=lambda k: res["scales"][k]["network_snr"])
    res["chosen_scale"] = best
    res["t_peak_gps"] = {d: res["scales"][best]["detectors"][d]["t_peak_gps"] for d in ec.DETS}
    res["peak_sample"] = {d: res["scales"][best]["detectors"][d]["peak_sample"] for d in ec.DETS}
    res["A_d"] = {d: res["scales"][best]["detectors"][d]["A_d"] for d in ec.DETS}
    res["phi_d"] = {d: res["scales"][best]["detectors"][d]["phi_d"] for d in ec.DETS}
    allres = load("echo_imr_fit.json") if (ec.HERE / "echo_imr_fit.json").exists() else {}
    allres[event] = res
    save("echo_imr_fit.json", allres)


# ============================================================================================================
# templates and geometry shared by the later stages
class Search:
    def __init__(self, event, scale=None):
        self.event = event
        self.geo = ec.event_geometry(event)
        self.imr = load("echo_imr_fit.json")[event]
        self.scale = scale or self.imr["chosen_scale"]
        self.s = {d: stream(event, d) for d in ec.DETS}
        self.t0 = float(self.s["H1"]["t0"])
        assert all(abs(float(self.s[d]["t0"]) - self.t0) < 1e-9 for d in ec.DETS)
        self.rows = [r for r in self.geo["rows"] if r["visible"]]
        self.unsearchable = [r["id"] for r in self.geo["rows"] if not r["visible"]]
        self.fam = {"primary": [i for i, r in enumerate(self.rows) if r["use"] == "conditional_injection"],
                    "thermal": [i for i, r in enumerate(self.rows) if r["use"] == "separate_threshold_sensitive"]}
        self.fam["dilatation"] = [i for i in self.fam["primary"] if self.rows[i]["dilatation_tag"] == "compatible"]
        self.E = self.geo["E"]
        self.peak = {d: self.imr["scales"][self.scale]["detectors"][d]["peak_sample"] for d in ec.DETS}
        self.off = self.peak["L1"] - self.peak["H1"]            # samples
        self.latest_end = max(r["end_s"] for r in self.rows)
        delta = self.latest_end - self.E + abs(self.off) / FS + 0.01
        self.delta = math.ceil(delta * 100 - 1e-9) / 100
        self.usable = {d: self.s[d]["valid"] & self.s[d]["whitened"] for d in ec.DETS}
        self._templates()

    def _templates(self):
        from bank import load_templates
        arrays = load_templates()
        gps = ec.EVENTS[self.event]["gps"]
        self.ent = {d: [] for d in ec.DETS}
        for d in ec.DETS:
            psd_f, psd = block_psd(self.s[d], gps)
            A = self.imr["A_d"][d]
            for ri, r in enumerate(self.rows):
                for p in r["pulses"]:
                    if p["n"] not in r["visible"]:
                        continue
                    W, o0 = ec.whiten_template(arrays[f"{r['id']}|n={p['n']}"], p["first_sample_index"], psd_f, psd)
                    wc, ws = W.real.copy(), W.imag.copy()
                    nc, ns = math.sqrt(float(wc @ wc)), math.sqrt(float(ws @ ws))
                    shifts = np.rint((r["s_grid"] - 1.0) * p["delay_s"] * FS).astype(np.int64)
                    self.ent[d].append({"row": ri, "n": p["n"], "wc": wc, "ws": ws, "nc": nc, "ns": ns, "o0": o0,
                                        "shifts": shifts, "snr2_unit": A * A * nc * nc})
        for ri in range(len(self.rows)):
            tot = sum(e["snr2_unit"] for d in ec.DETS for e in self.ent[d] if e["row"] == ri)
            for d in ec.DETS:
                for e in self.ent[d]:
                    if e["row"] == ri:
                        e["w"] = e["snr2_unit"] / tot

    # ---------------------------------------------------------------------------------------------------- anchors
    def anchor_ok(self, t_h1):
        for d, sh in (("H1", 0.0), ("L1", self.off / FS)):
            a = t_h1 + sh - self.t0
            lo = int(math.floor(a - ec.VALID_PAD_S[0]))
            hi = int(math.ceil(a + self.latest_end + ec.VALID_PAD_S[1]))
            if lo < 0 or hi > self.usable[d].size or not self.usable[d][lo:hi].all():
                return False
        return True

    def anchors(self):
        tH = self.t0 + self.peak["H1"] / FS
        kmin = int(math.floor((self.t0 - tH) / self.delta)) - 1
        kmax = int(math.ceil((self.t0 + self.usable["H1"].size - tH) / self.delta)) + 1
        ks, ts = [], []
        for k in range(kmin, kmax + 1):
            t = tH + k * self.delta
            if abs(t - tH) < ec.EXCLUSION_S:
                continue
            if self.anchor_ok(t):
                ks.append(k)
                ts.append(t)
        return np.array(ks), np.array(ts)

    def anchor_samples(self, t_h1):
        p = np.rint((np.asarray(t_h1) - self.t0) * FS).astype(np.int64)
        return {"H1": p, "L1": p + self.off}

    # ---------------------------------------------------------------------------------------------------- full stream
    def background_lambda(self, t_h1):
        P = self.anchor_samples(t_h1)
        K = len(t_h1)
        lam = np.zeros((K, len(self.rows)))
        arg = np.zeros((K, len(self.rows)), np.int64)
        for ri, r in enumerate(self.rows):
            acc = np.zeros((K, r["s_grid"].size))
            for d in ec.DETS:
                y = self.s[d]["y"]
                for e in self.ent[d]:
                    if e["row"] != ri:
                        continue
                    cc = ec.full_correlation(y, e["wc"])
                    cs = ec.full_correlation(y, e["ws"])
                    pos = P[d][:, None] + e["o0"] + e["shifts"][None, :]
                    acc += e["w"] * ((cc[pos] / e["nc"]) ** 2 + (cs[pos] / e["ns"]) ** 2)
            lam[:, ri] = acc.max(axis=1)
            arg[:, ri] = acc.argmax(axis=1)
            log(self.event, "row", ri, r["id"], "n_s", r["s_grid"].size)
        return lam, arg

    # ---------------------------------------------------------------------------------------------------- literal
    def literal_lambda(self, peaks, ydict=None, gated=True):
        """Gate the whitened strain around each detector's peak and take direct inner products (slow reference)."""
        g = ec.gate_fn(self.geo["tau"])
        lam = np.zeros(len(self.rows))
        for ri, r in enumerate(self.rows):
            acc = np.zeros(r["s_grid"].size)
            for d in ec.DETS:
                y = self.s[d]["y"] if ydict is None else ydict[d]
                for e in self.ent[d]:
                    if e["row"] != ri:
                        continue
                    L = e["wc"].size
                    lo = peaks[d] + e["o0"] + int(e["shifts"].min())
                    hi = peaks[d] + e["o0"] + int(e["shifts"].max()) + L
                    seg = y[lo:hi].copy()
                    if gated:
                        seg *= g((np.arange(lo, hi) - peaks[d]) / FS)
                    win = np.lib.stride_tricks.sliding_window_view(seg, L)[e["shifts"] - int(e["shifts"].min())]
                    acc += e["w"] * ((win @ e["wc"] / e["nc"]) ** 2 + (win @ e["ws"] / e["ns"]) ** 2)
            lam[ri] = acc.max()
        return lam


# ============================================================================================================
def stage_background(event):
    S = Search(event)
    ks, ts = S.anchors()
    log(event, "anchors", len(ts), "delta", S.delta, "latest_end", round(S.latest_end, 4), "E", round(S.E, 5))
    lam, arg = S.background_lambda(ts)
    np.savez(cache_dir("echo") / f"background_{event}.npz", k=ks, t=ts, lam=lam, arg=arg)
    tH = S.t0 + S.peak["H1"] / FS
    res = load("echo_background.json") if (ec.HERE / "echo_background.json").exists() else {}
    res[event] = {
        "chosen_scale": S.scale, "E_s": S.E, "latest_end_s": S.latest_end, "delta_s": S.delta,
        "L1_minus_H1_s": S.off / FS, "n_windows": int(len(ts)), "resolution_floor": 1.0 / (len(ts) + 1),
        "reaches_0p0027": bool(1.0 / (len(ts) + 1) <= THRESH), "anchor_dt_range_s": [float(ts.min() - tH), float(ts.max() - tH)],
        "n_near_300s": int(np.sum(np.abs(ts - tH) <= NEAR_S)), "n_near_600s": int(np.sum(np.abs(ts - tH) <= FALLBACK_S)),
        "rows": [{"id": r["id"], "use": r["use"], "visible_pulses": r["visible"], "n_s": int(r["s_grid"].size),
                  "s_range": r["s_range"], "lambda_median": float(np.median(lam[:, i])),
                  "lambda_q99": float(np.quantile(lam[:, i], 0.99)), "lambda_max": float(lam[:, i].max())}
                 for i, r in enumerate(S.rows)],
        "unsearchable_rows": S.unsearchable,
        "families": {k: [S.rows[i]["id"] for i in v] for k, v in S.fam.items()},
        "cache": str(cache_dir("echo") / f"background_{event}.npz"),
    }
    save("echo_background.json", res)


def background(event):
    d = np.load(cache_dir("echo") / f"background_{event}.npz")
    return d["k"], d["t"], d["lam"]


def family_T(lam_fam):
    """Background-only pooled T (each window ranked among the background windows)."""
    c = ec.exceed_counts(lam_fam)
    return (c / lam_fam.shape[0]).min(axis=1)


def stage_exchange(event):
    S = Search(event)
    _, ts, lam = background(event)
    tH = S.t0 + S.peak["H1"] / FS
    near = np.abs(ts - tH) <= NEAR_S
    out = {}
    for fam, idx in S.fam.items():
        if not idx:
            continue
        T = family_T(lam[:, idx])
        ad = anderson_ksamp([T[near], T[~near]], method=None)
        # scipy caps the reported p to [0.001, 0.25]; the statistic and critical values are kept
        out[fam] = {"n_near": int(near.sum()), "n_far": int((~near).sum()), "ad_statistic": float(ad.statistic),
                    "p_value_capped": float(ad.pvalue), "p_cap_range": [0.001, 0.25],
                    "median_T_near": float(np.median(T[near])), "median_T_far": float(np.median(T[~near]))}
        per_row = []
        for i in idx:
            a = anderson_ksamp([lam[near, i], lam[~near, i]], method=None)
            per_row.append(float(a.pvalue))
        out[fam]["per_row_p_capped_min"] = min(per_row)
        out[fam]["per_row_n_below_0p01"] = int(sum(p < 0.01 for p in per_row))
    prim = out["primary"]
    out["decision"] = ("calibrate on all windows" if prim["p_value_capped"] >= 0.01 else
                       f"fallback: calibrate on |dt| <= {FALLBACK_S:.0f} s (flagged)")
    log(event, out)
    res = load("echo_exchangeability.json") if (ec.HERE / "echo_exchangeability.json").exists() else {}
    res[event] = out
    save("echo_exchangeability.json", res)


VETO_THRESH = 25.0
ANALYSES = ("primary", "secondary_transient_vetoed")


def anchor_max_abs(event, ts):
    """Largest whitened |y| of either detector inside each anchor's validity window (uninjected data)."""
    b = load("echo_background.json")[event]
    s = {d: stream(event, d) for d in ec.DETS}
    t0 = float(s["H1"]["t0"])
    out = np.zeros(len(ts))
    for i, t in enumerate(ts):
        for d, sh in (("H1", 0.0), ("L1", b["L1_minus_H1_s"])):
            a = t + sh - t0
            lo = int(math.floor((a - ec.VALID_PAD_S[0]) * FS))
            hi = int(math.ceil((a + b["latest_end_s"] + ec.VALID_PAD_S[1]) * FS))
            out[i] = max(out[i], float(np.abs(s[d]["y"][lo:hi]).max()))
    return out


def calibration_set(event, ts, tH, analysis="primary"):
    ex = load("echo_exchangeability.json")[event]
    mask = np.ones(ts.size, bool) if ex["primary"]["p_value_capped"] >= 0.01 else np.abs(ts - tH) <= FALLBACK_S
    flagged = bool(ex["primary"]["p_value_capped"] < 0.01)
    if analysis == "secondary_transient_vetoed":
        mask &= anchor_max_abs(event, ts) <= VETO_THRESH
    return mask, flagged


def stage_literal(event):
    S = Search(event)
    _, ts, lam = background(event)
    tH = S.t0 + S.peak["H1"] / FS
    order = np.argsort(np.abs(ts - tH))[:N_LITERAL]
    P = S.anchor_samples(ts[order])
    worst, worst_ungated = 0.0, 0.0
    for j, i in enumerate(order):
        peaks = {d: int(P[d][j]) for d in ec.DETS}
        lit = S.literal_lambda(peaks, gated=True)
        ung = S.literal_lambda(peaks, gated=False)
        worst = max(worst, float(np.max(np.abs(lit - lam[i]) / np.abs(lam[i]))))
        worst_ungated = max(worst_ungated, float(np.max(np.abs(lit - ung) / np.abs(lit))))
    res = load("echo_literal_gate.json") if (ec.HERE / "echo_literal_gate.json").exists() else {}
    res[event] = {"n_anchors": int(len(order)), "max_rel_diff_literal_vs_fullstream": worst,
                  "max_rel_diff_gated_vs_ungated": worst_ungated, "tolerance": 1e-9, "pass": bool(worst <= 1e-9)}
    log(event, res[event])
    save("echo_literal_gate.json", res)


# ============================================================================================================
# local (injection) machinery
class Local:
    """Local FFT correlations over [peak - PRE_S, peak + latest_end + POST_PAD_S] for every template."""

    def __init__(self, S):
        self.S = S
        self.pre = int(PRE_S * FS)
        self.post = int(math.ceil((S.latest_end + POST_PAD_S) * FS))
        self.n = self.pre + self.post
        self.nfft = 1 << int(math.ceil(math.log2(self.n)))
        self.spec, self.meta = {}, {}
        for d in ec.DETS:
            ws = []
            for e in S.ent[d]:
                ws.append(e["wc"])
                ws.append(e["ws"])
            F = np.fft.rfft(np.stack([np.pad(w, (0, self.nfft - w.size)) for w in ws]), axis=1)
            self.spec[d] = np.conj(F)
        tpl = ec.load_inputs_imr()[S.event]
        self.imr = imr_filters(S.event, S.s, S.scale)
        self.imr_tpl = (np.asarray(tpl["hplus"][S.scale]), np.asarray(tpl["hcross"][S.scale]), int(tpl["peak_index"][S.scale]))
        gps = ec.EVENTS[S.event]["gps"]
        self.win_rel = {d: (int(math.ceil((gps + ec.IMR_WINDOW_S[0] - S.t0) * FS)) - S.peak[d],
                            int(math.floor((gps + ec.IMR_WINDOW_S[1] - S.t0) * FS)) - S.peak[d]) for d in ec.DETS}

    def corr(self, d, yloc):
        Y = np.fft.rfft(yloc, self.nfft)
        return np.fft.irfft(self.spec[d] * Y[None, :], self.nfft, axis=1)

    def imr_scan(self, d, yloc):
        lo, hi = self.win_rel[d]
        f = self.imr[d]
        return ec.imr_scan(yloc, f, self.pre + lo, self.pre + hi)

    def score(self, d_corr, peaks_rel):
        """Lambda for every row given local correlations and peak positions (local index)."""
        S = self.S
        lam = np.zeros(len(S.rows))
        accs = [np.zeros(r["s_grid"].size) for r in S.rows]
        for d in ec.DETS:
            C = d_corr[d]
            for k, e in enumerate(S.ent[d]):
                pos = peaks_rel[d] + e["o0"] + e["shifts"]
                accs[e["row"]] += e["w"] * ((C[2 * k, pos] / e["nc"]) ** 2 + (C[2 * k + 1, pos] / e["ns"]) ** 2)
        for i, a in enumerate(accs):
            lam[i] = a.max()
        return lam

    def best_fit_imr(self, d):
        hp, hc, k = self.imr_tpl
        fit = self.S.imr["scales"][self.S.scale]["detectors"][d]
        return fit["A_plus"] * hp + fit["A_cross"] * hc, k

    def place(self, d, sig, sig_peak_index, psd_f, psd):
        """Whiten a signal (anchor block PSD) and place it so that its sample sig_peak_index sits at local self.pre."""
        w, pad = ec.whiten_signal(sig, psd_f, psd)
        out = np.zeros(self.n)
        start = self.pre - sig_peak_index - pad     # local index of w[0]
        a0, a1 = max(0, start), min(self.n, start + w.size)
        out[a0:a1] = w[a0 - start:a1 - start]
        return out

    def noise(self, d, anchor_sample):
        y = self.S.s[d]["y"]
        return y[anchor_sample - self.pre:anchor_sample + self.post].copy()


def rstar_abs(eps, a):
    return abs(float(kc.rstar_wall(eps, a)))


def omega_r(a):
    return 1.5251 - 1.1568 * (1.0 - a) ** 0.1292      # Berti, Cardoso & Will (2006) (2,2,0) fit


def echo_signal(row, arrays, M, a, M_med, a_med, sec_per_M_med, phi, psi):
    """Complex echo sum_n e^{i n psi} h_n^{(M,a)}(t) relative to the peak; returns (series, index of t = 0)."""
    lam_stretch = (M / M_med) * omega_r(a_med) / omega_r(a)
    sec_M = sec_per_M_med * M / M_med
    pieces = []
    for p in row["pulses"]:
        h = arrays[f"{row['id']}|n={p['n']}"]
        t_med = (p["first_sample_index"] + np.arange(h.size)) / FS
        D_new = sec_M * (p["delay_M"] + 2 * p["n"] * (rstar_abs(row["epsilon"], a) - rstar_abs(row["epsilon"], a_med)))
        t_lo = D_new + (t_med[0] - p["delay_s"]) * lam_stretch
        t_hi = D_new + (t_med[-1] - p["delay_s"]) * lam_stretch
        i_lo, i_hi = int(math.ceil(t_lo * FS)), int(math.floor(t_hi * FS))
        t_new = np.arange(i_lo, i_hi + 1) / FS
        u = p["delay_s"] + (t_new - D_new) / lam_stretch
        cr, ci = CubicSpline(t_med, h.real), CubicSpline(t_med, h.imag)
        pieces.append((i_lo, np.exp(1j * p["n"] * psi) * (cr(u) + 1j * ci(u))))
    lo = min(i for i, _ in pieces)
    hi = max(i + v.size for i, v in pieces)
    out = np.zeros(hi - lo, complex)
    for i, v in pieces:
        out[i - lo:i - lo + v.size] += v
    return np.exp(1j * phi) * out, -lo


def stage_inject(event, null_only=False, analysis="primary"):
    from bank import load_templates
    S = Search(event)
    L = Local(S)
    arrays = load_templates()
    _, ts, lam_bg = background(event)
    tH = S.t0 + S.peak["H1"] / FS
    cal_mask, flagged = calibration_set(event, ts, tH, analysis)
    ts_c, lam_c = ts[cal_mask], lam_bg[cal_mask]
    N = ts_c.size
    order = np.argsort(np.abs(ts_c - tH))
    fam_counts = {f: ec.exceed_counts(lam_c[:, idx]) for f, idx in S.fam.items() if idx}
    fam_sorted = {f: np.sort(lam_c[:, idx], axis=0) for f, idx in S.fam.items() if idx}
    post = load("remnant_posterior.json")[event]
    draws_M, draws_a = np.asarray(post["draws"]["Mf_det"]), np.asarray(post["draws"]["af"])
    M_med = S.geo["M_med"]
    a_med = A_MED[event]
    rng = np.random.default_rng(SEED + (0 if event == "GW150914" else 1))

    def P_of(fam, k, v):
        """Familywise P of injected Lambda vectors v (n_alpha, R_f) evaluated with background anchor k removed."""
        idx = S.fam[fam]
        B = lam_c[:, idx]
        C = fam_counts[fam]
        n = N
        rm = (B[k][None, :] >= B).astype(np.int64)                        # (N, R): removed anchor's contribution
        out = []
        for va in v:
            c = C - rm + (va[None, :] >= B)
            c = np.delete(c, k, axis=0)
            T_bg = (c / n).min(axis=1)
            c_inj = (n - np.array([np.searchsorted(fam_sorted[fam][:, j], va[j], side="left") for j in range(len(idx))])
                     - (B[k] >= va) + 1)
            T_inj = (c_inj / n).min()
            out.append((int(np.sum(T_bg <= T_inj)) + 1) / n)
        return np.array(out)

    def local_base(k_anchor):
        pa = S.anchor_samples([ts_c[k_anchor]])
        base, psd = {}, {}
        for d in ec.DETS:
            t_d = ts_c[k_anchor] + (S.off / FS if d == "L1" else 0.0)
            psd[d] = block_psd(S.s[d], t_d)
            sig, kpk = L.best_fit_imr(d)
            base[d] = L.noise(d, int(pa[d][0])) + L.place(d, sig, kpk, *psd[d])
        return base, psd

    def evaluate(ybase, yecho, alphas):
        """Lambda vectors for each alpha with the IMR peak re-fitted per detector."""
        cb = {d: L.corr(d, ybase[d]) for d in ec.DETS}
        ce = {d: L.corr(d, yecho[d]) for d in ec.DETS} if yecho is not None else None
        ib = {d: L.imr_scan(d, ybase[d]) for d in ec.DETS}
        ie = {d: L.imr_scan(d, yecho[d]) for d in ec.DETS} if yecho is not None else None
        lams, shifts = [], []
        for al in alphas:
            peaks, C = {}, {}
            for d in ec.DETS:
                z1, z2 = ib[d]
                if ie is not None:
                    z1 = z1 + al * ie[d][0]
                    z2 = z2 + al * ie[d][1]
                peaks[d] = L.pre + L.win_rel[d][0] + int(np.argmax(z1 * z1 + z2 * z2))
                C[d] = cb[d] if ce is None else cb[d] + al * ce[d]
            lams.append(L.score(C, peaks))
            shifts.append({d: peaks[d] - L.pre for d in ec.DETS})
        return np.array(lams), shifts

    if null_only:
        res = {"n": 0, "P_primary": [], "P_thermal": [], "peak_shift_samples": []}
        for j in range(min(N_NULL, N)):
            k = int(order[j])
            base, _ = local_base(k)
            lam, sh = evaluate(base, None, [0.0])
            res["P_primary"].append(float(P_of("primary", k, lam[:, S.fam["primary"]])[0]))
            if S.fam["thermal"]:
                res["P_thermal"].append(float(P_of("thermal", k, lam[:, S.fam["thermal"]])[0]))
            res["peak_shift_samples"].append(sh[0])
            res["n"] += 1
        Pp = np.array(res["P_primary"])
        res["ks_one_sided_p"] = float(kstest(Pp, "uniform", alternative="greater").pvalue)
        res["fraction_P_le_0p0027"] = float(np.mean(Pp <= THRESH))
        res["fraction_P_le_0p05"] = float(np.mean(Pp <= 0.05))
        res["P_primary_median"] = float(np.median(Pp))
        res["max_abs_peak_shift_samples"] = int(max(max(abs(v) for v in s.values()) for s in res["peak_shift_samples"]))
        res["pass"] = bool(res["ks_one_sided_p"] > 0.01)
        res["calibration_flagged"] = flagged
        res["calibration_windows"] = int(N)
        log(event, analysis, "null", {k: v for k, v in res.items() if k not in ("P_primary", "P_thermal", "peak_shift_samples")})
        allr = load("echo_null_controls.json") if (ec.HERE / "echo_null_controls.json").exists() else {}
        allr.setdefault(event, {})[analysis] = res
        save("echo_null_controls.json", allr)
        return

    # assign draws: injection j of row r uses anchor order[j mod 40]
    plan = []
    for ri, r in enumerate(S.rows):
        for j in range(N_PER_ROW):
            q = int(rng.integers(draws_M.size))
            plan.append({"row": ri, "j": j, "anchor": int(order[j % N_INJ_ANCHORS]), "M": float(draws_M[q]),
                         "a": float(draws_a[q]), "phi0": float(rng.uniform(0, 2 * np.pi)),
                         "psi": float(rng.uniform(0, 2 * np.pi))})
    rec = {ri: {"P": np.zeros((N_PER_ROW, ALPHAS.size)), "snr1": np.zeros(N_PER_ROW)} for ri in range(len(S.rows))}
    t_start = time.time()
    for ai, k in enumerate(sorted({p["anchor"] for p in plan})):
        base, psd = local_base(k)
        for p in [q for q in plan if q["anchor"] == k]:
            r = S.rows[p["row"]]
            yecho, snr2 = {}, 0.0
            for d in ec.DETS:
                h, i0 = echo_signal(r, arrays, p["M"], p["a"], M_med, a_med, S.geo["sec_per_M"], p["phi0"], p["psi"])
                amp = S.imr["A_d"][d] * np.exp(1j * S.imr["phi_d"][d])
                sig = (amp * h).real
                yecho[d] = L.place(d, sig, i0, *psd[d])
                post_gate = yecho[d][L.pre + int(math.ceil(S.E * FS)):]
                snr2 += float(post_gate @ post_gate)
            lam, _ = evaluate(base, yecho, ALPHAS)
            fam = "primary" if r["use"] == "conditional_injection" else "thermal"
            rec[p["row"]]["P"][p["j"]] = P_of(fam, k, lam[:, S.fam[fam]])
            rec[p["row"]]["snr1"][p["j"]] = math.sqrt(snr2)
        log(event, analysis, "anchor", ai + 1, "of", N_INJ_ANCHORS, f"{time.time() - t_start:.0f}s")
    rows_out = []
    for ri, r in enumerate(S.rows):
        frac = (rec[ri]["P"] <= THRESH).mean(axis=0)
        a50, a90 = crossing(frac, 0.5), crossing(frac, 0.9)
        snr_med = float(np.median(rec[ri]["snr1"]))
        rows_out.append({"id": r["id"], "use": r["use"], "family_for_P": "primary" if r["use"] == "conditional_injection" else "thermal",
                         "recovery_fraction": frac.tolist(), "alpha_50": a50, "alpha_90": a90,
                         "alpha_50_reached": a50 is not None, "alpha_90_reached": a90 is not None,
                         "echo_snr_at_alpha1_median": snr_med,
                         "echo_snr_at_alpha50": None if a50 is None else a50 * snr_med,
                         "false_positive_rate_alpha0": float(frac[0])})
    np.savez(cache_dir("echo") / f"injections_{event}_{analysis}.npz", **{f"P_{ri}": rec[ri]["P"] for ri in rec},
             **{f"snr_{ri}": rec[ri]["snr1"] for ri in rec})
    allr = load("echo_injections.json") if (ec.HERE / "echo_injections.json").exists() else {}
    allr.setdefault(event, {})[analysis] = {"alphas": ALPHAS.tolist(), "n_per_row": N_PER_ROW, "n_anchors": N_INJ_ANCHORS, "seed": SEED,
                   "threshold": THRESH, "calibration_windows": int(N), "calibration_flagged": flagged,
                   "alpha_definition": "alpha = 1 is the 16E symmetric-source echo amplitude relative to the fitted ringdown amplitude A_d",
                   "rows": rows_out, "unsearchable_rows": S.unsearchable}
    save("echo_injections.json", allr)


def crossing(frac, level):
    """Smallest alpha where the recovery fraction reaches level, interpolated linearly in log alpha."""
    a = ALPHAS
    for i in range(1, a.size):
        if frac[i] >= level:
            if i == 1 or frac[i - 1] >= level:
                return float(a[i]) if frac[i - 1] < level else float(a[i - 1])
            x0, x1 = math.log(a[i - 1]), math.log(a[i])
            f0, f1 = frac[i - 1], frac[i]
            return float(math.exp(x0 + (level - f0) * (x1 - x0) / (f1 - f0)))
    return None


# ============================================================================================================
def stage_onsource(event):
    S = Search(event)
    lam_on = S.literal_lambda(S.peak, gated=True)
    allr = load("echo_onsource.json") if (ec.HERE / "echo_onsource.json").exists() else {}
    allr[event] = {}
    for analysis in ANALYSES:
        allr[event][analysis] = onsource_analysis(S, lam_on, analysis)
    save("echo_onsource.json", allr)


def onsource_analysis(S, lam_on, analysis):
    event = S.event
    _, ts, lam_bg = background(event)
    tH = S.t0 + S.peak["H1"] / FS
    cal_mask, flagged = calibration_set(event, ts, tH, analysis)
    lam_c = lam_bg[cal_mask]
    if analysis == "secondary_transient_vetoed":
        on_max = anchor_max_abs(event, [tH])[0]
        if on_max > VETO_THRESH:
            return {"vetoed": True, "onsource_max_abs_whitened": on_max}
    out = {"calibration_windows": int(lam_c.shape[0]), "calibration_flagged": flagged,
           "t_peak_gps": S.imr["t_peak_gps"], "chosen_scale": S.scale,
           "rows": [{"id": r["id"], "use": r["use"], "lambda_on": float(lam_on[i]),
                     "p_row": float((1 + np.sum(lam_c[:, i] >= lam_on[i])) / (lam_c.shape[0] + 1))}
                    for i, r in enumerate(S.rows)], "families": {}}
    for fam, idx in S.fam.items():
        if not idx:
            continue
        r = ec.pooled_P(lam_c[:, idx], lam_on[idx])
        m = len(idx)
        pmin = float(r["p_rows"].min())
        out["families"][fam] = {"n_rows": m, "P": r["P"], "count": r["count"], "n_pool": r["n_pool"],
                                "P_CI95": ec.clopper_pearson(r["count"], r["n_pool"]),
                                "min_row_p": pmin, "bonferroni": min(1.0, m * pmin), "sidak": ec.sidak(pmin, m),
                                "best_row": S.rows[idx[int(np.argmin(r["p_rows"]))]]["id"]}
    # robustness: IMR peak from the other mass scales (same templates and background)
    rob = {}
    for sc in S.imr["scales"]:
        if sc == S.scale:
            continue
        pk = {d: S.imr["scales"][sc]["detectors"][d]["peak_sample"] for d in ec.DETS}
        lam_sc = S.literal_lambda(pk, gated=True)
        r = ec.pooled_P(lam_c[:, S.fam["primary"]], lam_sc[S.fam["primary"]])
        rob[sc] = {"peak_shift_samples": {d: pk[d] - S.peak[d] for d in ec.DETS}, "P_primary": r["P"]}
    out["time_origin_robustness"] = rob
    out["attainable_floor"] = {}
    for fam, idx in S.fam.items():
        if idx:
            m = len(set(np.argmax(lam_c[:, idx], axis=0).tolist()))
            out["attainable_floor"][fam] = {"distinct_row_maximizers": m,
                                            "P_if_onsource_wins_one_row": (m + 1) / (lam_c.shape[0] + 1),
                                            "P_if_onsource_wins_every_row": 1.0 / (lam_c.shape[0] + 1)}
    out["vetoed"] = False
    log(event, analysis, out["families"], rob)
    return out


def stage_combine():
    from scipy.stats import chi2
    on = load("echo_onsource.json")
    bg = load("echo_background.json")
    inj = load("echo_injections.json")
    nul = load("echo_null_controls.json")
    ex = load("echo_exchangeability.json")
    lit = load("echo_literal_gate.json")
    out = {"threshold": THRESH, "analyses": {}}
    for analysis in ANALYSES:
        res = {"events": {}, "combined": {}}
        for ev in on:
            o = on[ev][analysis]
            if o.get("vetoed"):
                res["events"][ev] = {"vetoed": True}
                continue
            ij = inj[ev][analysis]
            res["events"][ev] = {
                "P_primary": o["families"]["primary"]["P"], "P_primary_CI95": o["families"]["primary"]["P_CI95"],
                "count": o["families"]["primary"]["count"], "n_pool": o["families"]["primary"]["n_pool"],
                "best_row": o["families"]["primary"]["best_row"], "min_row_p": o["families"]["primary"]["min_row_p"],
                "calibration_windows": o["calibration_windows"], "attainable_floor": o["attainable_floor"],
                "exchangeability_primary_p_capped": ex[ev]["primary"]["p_value_capped"],
                "null_controls_ks_p": nul[ev][analysis]["ks_one_sided_p"], "null_controls_pass": nul[ev][analysis]["pass"],
                "literal_gate_pass": lit[ev]["pass"],
                "primary_rows_alpha50_reached": sum(1 for r in ij["rows"] if r["alpha_50"] is not None
                                                    and r["family_for_P"] == "primary"),
                "primary_rows_alpha50_le_1": sum(1 for r in ij["rows"] if r["alpha_50"] is not None and r["alpha_50"] <= 1.0
                                                 and r["family_for_P"] == "primary"),
                "time_origin_robustness": o["time_origin_robustness"]}
            for fam in ("thermal", "dilatation"):
                if fam in o["families"]:
                    res["events"][ev][f"P_{fam}"] = o["families"][fam]["P"]
                    res["events"][ev][f"P_{fam}_CI95"] = o["families"][fam]["P_CI95"]
        for fam in ("primary", "thermal", "dilatation"):
            ps = [on[ev][analysis]["families"][fam]["P"] for ev in on
                  if not on[ev][analysis].get("vetoed") and fam in on[ev][analysis]["families"]]
            if len(ps) == 2:
                pmin = min(ps)
                fisher = -2 * sum(math.log(p) for p in ps)
                res["combined"][fam] = {"sidak_two_event": ec.sidak(pmin, 2), "fisher_p": float(chi2.sf(fisher, 4)),
                                        "fisher_note": "secondary; discrete permutation p-values make Fisher approximate"}
        res["echo_claim"] = bool("primary" in res["combined"] and res["combined"]["primary"]["sidak_two_event"] <= THRESH
                                 and all(res["events"][e].get("null_controls_pass", False) for e in res["events"]))
        out["analyses"][analysis] = res
    out["bg_windows"] = {ev: bg[ev]["n_windows"] for ev in bg}
    save("echo_results.json", out)
    log(json.dumps(out["analyses"]["primary"]["combined"]))


if __name__ == "__main__":
    st = sys.argv[1]
    evs = [sys.argv[2]] if len(sys.argv) > 2 and sys.argv[2] not in ("", "all") else list(ec.EVENTS)
    if st == "combine":
        stage_combine()
    else:
        an = sys.argv[3] if len(sys.argv) > 3 else "primary"
        fn = {"prep": stage_prep, "imr": stage_imr, "background": stage_background, "exchange": stage_exchange,
              "literal": stage_literal, "inject": lambda e: stage_inject(e, analysis=an),
              "null": lambda e: stage_inject(e, null_only=True, analysis=an), "onsource": stage_onsource}[st]
        for e in evs:
            fn(e)
