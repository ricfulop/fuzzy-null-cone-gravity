"""X16F probe 1: test the GW150914 echo rank 0.0032 to destruction (32 s public strain).

Stages (all on the hash-pinned GWOSC 32 s, 4 kHz H1/L1 files):
  replicate   16F's on-source statistic, gated and ungated, and its 4,096-pair rank.
  matched     a background in which every anchor receives the SAME gate as the on-source.
  domains     the gate applied to raw strain, to 20 Hz high-passed strain, to whitened strain,
              and to raw strain after notching narrow spectral lines.
  widths      a gate-geometry scan (inner half-width, ramp) for raw and whitened gating.
  ringdown    an independent IMRPhenomXPHM merger-ringdown fit subtracted before filtering
              (waveforms produced by imr_waveforms.py in a lalsuite environment).
  trials      non-overlapping trial counting and the two-event look-elsewhere correction.
"""
import json
import sys
import time

import numpy as np
from scipy.fft import irfft, rfft, rfftfreq
from scipy.signal.windows import tukey
from scipy.stats import beta

import echo_core as ec
from audit_common import HERE, load, save

FS = ec.FS
EVENTS = ("GW150914", "GW190519_153544")
# The GWOSC event GPS is rounded to 0.1 s: it precedes the IMR peak by about 16-23 ms (GW150914)
# and 77-80 ms (GW190519_153544), so the arrival-time search of the subtraction fit spans +-120 ms.
FIT_WINDOW_S = 0.12
REPORTED_16F = {"GW150914": {"on": 30.961565797498913, "on_ungated": 16.321235618808707,
                             "exceed": 12, "trials": 4096},
                "GW190519_153544": {"on": 22.91616839281494, "on_ungated": 21.27602218296225,
                                    "exceed": 272, "trials": 4096}}


def setup(event):
    meta, x, c, start = ec.read_event(event)
    bank = ec.bank_for(meta, event)
    fmin = min(b.freq for b in bank)
    fmax = max(b.freq for b in bank)
    band = (max(25.0, 0.55 * fmin), min(650.0, 1.65 * fmax))
    delays = np.rint(np.array([b.delay for b in bank]) * FS).astype(int)
    return meta, x, c, start, bank, band, delays


def anchors_16f(center):
    """Anchor grid and the 4,096 asynchronous pairs as described in the 16F report."""
    offsets = np.rint(FS * np.r_[np.arange(-12, -3, 0.125), np.arange(3, 11, 0.125)]).astype(int)
    ah, al = map(np.ravel, np.meshgrid(center + offsets, center + offsets))
    valid = np.abs(ah - al) >= 2 * FS
    rng = np.random.default_rng(160015)
    pick = rng.choice(np.flatnonzero(valid), 4096, replace=False)
    return offsets, ah[valid], al[valid], ah[pick], al[pick]


def rank(bg, value):
    k = int(np.count_nonzero(np.asarray(bg) >= value))
    n = len(bg)
    lo = float(beta.ppf(0.025, k + 1, n - k + 1)) if k < n else 1.0
    hi = float(beta.ppf(0.975, k + 1, n - k)) if k < n else 1.0
    return {"exceedances": k, "trials": n, "p": (k + 1) / (n + 1), "p_95_binomial_iid": [lo, hi]}


class Domain:
    """Builds the filtered series for a given gate placement in a chosen gating domain."""

    def __init__(self, x, c, bank, band, kind, notch=None):
        self.kind, self.n = kind, x.shape[-1]
        self.taper = tukey(self.n, 0.08)
        base = ec.highpass(x, 20.0) if kind == "highpass" else x
        masks = None
        if kind == "notched":
            base, masks = notch_lines(x, c) if notch is None else notch_lines(x, c, notch)
        self.base = base
        # PSD from the un-notched data so that notched bins are excluded, not divided by zero.
        self.mf = ec.MatchedFilter(base, c, bank, band, psd_source=x if masks is not None else None)
        if masks is not None:
            self.mf.exclude(masks)
        f = rfftfreq(self.n, 1.0 / FS)
        self.asd = np.stack([np.sqrt(np.interp(f, *ec.psd_excluding(s, c))) for s in base])
        if kind == "whitened":
            self.white = irfft(rfft(base * self.taper, axis=-1) / self.asd, n=self.n, axis=-1)

    def series(self, gate):
        if self.kind == "whitened":
            return irfft(rfft(self.white * gate, axis=-1) * self.asd, n=self.n, axis=-1)
        return self.base * self.taper * gate


def notch_lines(x, c, threshold=30.0, half_width_hz=0.75):
    """Remove narrow lines: zero rfft bins whose PSD exceeds `threshold` x the running median."""
    out = np.empty_like(x)
    n = x.shape[-1]
    f = rfftfreq(n, 1.0 / FS)
    masks = []
    for d in range(x.shape[0]):
        fr, p = ec.psd_excluding(x[d], c)
        width = 41
        pad = np.pad(p, width // 2, mode="edge")
        med = np.array([np.median(pad[i:i + width]) for i in range(len(p))])
        lines = fr[(p > threshold * med) & (fr > 20.0)]
        spec = rfft(x[d])
        mask = np.zeros(len(f), bool)
        for fl in lines:
            mask |= np.abs(f - fl) <= half_width_hz
        spec[mask] = 0.0
        out[d] = irfft(spec, n=n)
        masks.append(mask)
    return out, masks


def line_table(x, c, lo, hi, threshold=30.0):
    rows = []
    for d, det in enumerate(("H1", "L1")):
        fr, p = ec.psd_excluding(x[d], c)
        width = 41
        pad = np.pad(p, width // 2, mode="edge")
        med = np.array([np.median(pad[i:i + width]) for i in range(len(p))])
        sel = (p > threshold * med) & (fr >= lo) & (fr <= hi)
        for fl, ratio in zip(fr[sel], (p / med)[sel]):
            rows.append({"detector": det, "freq_hz": float(fl), "psd_over_median": float(ratio)})
    return rows


def footprints(dom, anchors, delays, gate_geom, gate_at_anchor):
    """Per-anchor |z|^2 footprints for H1 and L1.

    gate_at_anchor=True gates each anchor's own neighbourhood (matched treatment);
    False uses the series gated at nothing (or as configured by caller).
    """
    inner, ramp = gate_geom
    out = {}
    shared = None if gate_at_anchor else dom.mf.snr(dom.series(np.ones(dom.n)))
    for a in np.unique(anchors):
        z = shared if shared is not None else dom.mf.snr(dom.series(ec.gate_window(dom.n, a, inner, ramp)))
        ph, lo = ec.window_power(z[0], delays, int(a))
        pl, _ = ec.window_power(z[1], delays, int(a))
        out[int(a)] = (ph, pl)
    return out, lo


def pair_background(fp, lo, ah, al):
    return np.array([ec.pair_stat(fp[int(h)][0], fp[int(l)][1], lo) for h, l in zip(ah, al)])


def on_source(dom, c, delays, gate_geom):
    """On-source statistic; the gate is centred on the (fractional) merger sample c, as in 16F."""
    gate = np.ones(dom.n) if gate_geom is None else ec.gate_window(dom.n, c, *gate_geom)
    z = dom.mf.snr(dom.series(gate))
    center = round(c)
    return ec.statistic(z[0], z[1], delays, center, center), z


def decompose(z, delays, center):
    """Location and per-detector split of the maximizing (template, offset, lag)."""
    best = None
    for j, d in enumerate(delays):
        ih = center + d + ec.SEARCH
        il = center + d + ec.SEARCH[:, None] + ec.LAGS[None, :]
        tot = np.abs(z[0][j, ih])[:, None] ** 2 + np.abs(z[1][j, il]) ** 2
        k = np.unravel_index(np.argmax(tot), tot.shape)
        if best is None or tot[k] > best["stat"]:
            best = {"stat": float(tot[k]), "template": j, "offset_samples": int(ec.SEARCH[k[0]]),
                    "lag_samples": int(ec.LAGS[k[1]]), "H1_power": float(np.abs(z[0][j, ih[k[0]]]) ** 2),
                    "L1_power": float(np.abs(z[1][j, il[k]]) ** 2),
                    "seconds_after_merger": float((d + ec.SEARCH[k[0]]) / FS)}
    return best


def independent_count(delays, bank, offsets_s):
    """Non-overlapping anchor footprints per detector inside the usable off-source span.

    The footprint of one anchor covers every sample any template can touch: from the earliest
    search start to the end of the longest three-pulse template, plus the L1 lag range.
    """
    lo = (delays.min() + ec.SEARCH.min() + ec.LAGS.min()) / FS
    longest = max((2 * b.delay if b.ratio else 0.0) + 9 * b.tau for b in bank)
    hi = (delays.max() + ec.SEARCH.max() + ec.LAGS.max()) / FS + longest
    span = hi - lo
    used_left = offsets_s[offsets_s < 0]
    used_right = offsets_s[offsets_s > 0]
    blocks = []
    for used in (used_left, used_right):
        start, end = used.min() + lo, used.max() + hi
        blocks.append(int(np.floor((end - start) / span)))
    return {"footprint_seconds": float(span), "independent_per_detector": int(sum(blocks)),
            "by_block": blocks, "min_resolvable_p": 1.0 / (sum(blocks) + 1)}


def main(stages):
    results = load("echo_audit_results.json") if (HERE / "echo_audit_results.json").exists() else {}
    t_start = time.time()
    for event in EVENTS:
        meta, x, c, start, bank, band, delays = setup(event)
        center = round(c)
        res = results.setdefault(event, {})
        res["band_hz"] = list(band)
        res["delays_s"] = (delays / FS).tolist()
        offsets, ah_all, al_all, ah, al = anchors_16f(center)
        res["anchor_count_per_detector"] = int(len(offsets))
        res["valid_async_pairs"] = int(len(ah_all))
        if "replicate" in stages:
            raw = Domain(x, c, bank, band, "raw")
            on_g, zg = on_source(raw, c, delays, (0.12, 0.12))
            on_u, zu = on_source(raw, c, delays, None)
            # 16F evaluated its slides on the series gated only at the true merger.
            fp = {}
            for a in np.unique(np.r_[ah_all, al_all]):
                ph, lo = ec.window_power(zg[0], delays, int(a))
                pl, _ = ec.window_power(zg[1], delays, int(a))
                fp[int(a)] = (ph, pl)
            bg4096 = pair_background(fp, lo, ah, al)
            bg_all = pair_background(fp, lo, ah_all, al_all)
            res["replicate"] = {
                "on_gated": on_g, "on_ungated": on_u,
                "reported_16F": REPORTED_16F[event],
                "abs_diff_gated": abs(on_g - REPORTED_16F[event]["on"]),
                "abs_diff_ungated": abs(on_u - REPORTED_16F[event]["on_ungated"]),
                "rank_gated_vs_ungated_bg_4096": rank(bg4096, on_g),
                "rank_ungated_vs_ungated_bg_4096": rank(bg4096, on_u),
                "rank_gated_vs_ungated_bg_all_pairs": rank(bg_all, on_g),
                "bg_quantiles_50_95_99": np.quantile(bg_all, [0.5, 0.95, 0.99]).tolist(),
                "argmax_gated": decompose(zg, delays, center),
                "argmax_ungated": decompose(zu, delays, center)}
            print(event, "replicate", on_g, on_u, res["replicate"]["rank_gated_vs_ungated_bg_4096"], flush=True)
            save("echo_audit_results.json", results)
        if "matched" in stages or "domains" in stages:
            dom_rows = {}
            notch_rows = line_table(x, c, band[0], band[1])
            for kind in ("raw", "highpass", "whitened", "notched"):
                dom = Domain(x, c, bank, band, kind)
                on_g, zg = on_source(dom, c, delays, (0.12, 0.12))
                on_u, _ = on_source(dom, c, delays, None)
                fp_g, lo = footprints(dom, np.r_[ah_all, al_all], delays, (0.12, 0.12), True)
                fp_u, _ = footprints(dom, np.r_[ah_all, al_all], delays, (0.12, 0.12), False)
                bg_g = pair_background(fp_g, lo, ah_all, al_all)
                bg_u = pair_background(fp_u, lo, ah_all, al_all)
                coin = offsets[::4] + center
                coin_g = np.array([ec.pair_stat(fp_g[int(a)][0], fp_g[int(a)][1], lo) for a in coin])
                dom_rows[kind] = {
                    "on_gated": on_g, "on_ungated": on_u,
                    "gated_vs_gate_matched_bg": rank(bg_g, on_g),
                    "gated_vs_ungated_bg": rank(bg_u, on_g),
                    "ungated_vs_ungated_bg": rank(bg_u, on_u),
                    "gated_vs_gate_matched_coincident": rank(coin_g, on_g),
                    "gate_matched_bg_quantiles_50_95_99": np.quantile(bg_g, [0.5, 0.95, 0.99]).tolist(),
                    "ungated_bg_quantiles_50_95_99": np.quantile(bg_u, [0.5, 0.95, 0.99]).tolist(),
                    "gate_inflation_median": float(np.median(bg_g - bg_u)),
                    "argmax_gated": decompose(zg, delays, center)}
                print(event, kind, on_g, on_u, dom_rows[kind]["gated_vs_gate_matched_bg"]["p"],
                      dom_rows[kind]["gated_vs_ungated_bg"]["p"], round(time.time() - t_start), flush=True)
            res["domains"] = dom_rows
            res["lines_over_30x_median_in_band"] = notch_rows
            save("echo_audit_results.json", results)
        if "widths" in stages:
            rows = []
            for inner, ramp in ((0.03, 0.03), (0.06, 0.06), (0.12, 0.06), (0.12, 0.12), (0.18, 0.06),
                                (0.06, 0.18), (0.20, 0.10)):
                for kind in ("raw", "whitened"):
                    dom = Domain(x, c, bank, band, kind)
                    on_g, zg = on_source(dom, c, delays, (inner, ramp))
                    sub_h, sub_l = ah_all[::4], al_all[::4]
                    fp_g, lo = footprints(dom, np.r_[sub_h, sub_l], delays, (inner, ramp), True)
                    bg_g = pair_background(fp_g, lo, sub_h, sub_l)
                    rows.append({"inner_s": inner, "ramp_s": ramp, "domain": kind, "on": on_g,
                                 "gate_matched_rank": rank(bg_g, on_g),
                                 "argmax_seconds_after_merger": decompose(zg, delays, center)["seconds_after_merger"],
                                 "gate_end_s": inner + ramp})
                    print(event, "width", inner, ramp, kind, round(on_g, 3), rows[-1]["gate_matched_rank"]["p"], flush=True)
            res["gate_width_scan"] = rows
            save("echo_audit_results.json", results)
        if "ringdown" in stages:
            res["ringdown_subtraction"] = ringdown_stage(event, x, c, start, bank, band, delays, center,
                                                         ah_all, al_all)
            save("echo_audit_results.json", results)
        if "trials" in stages:
            offs = offsets / FS
            res["independence"] = independent_count(delays, bank, offs)
            save("echo_audit_results.json", results)
    if "trials" in stages:
        p150 = results["GW150914"]["replicate"]["rank_gated_vs_ungated_bg_4096"]["p"]
        p190 = results["GW190519_153544"]["replicate"]["rank_gated_vs_ungated_bg_4096"]["p"]
        pmin = min(p150, p190)
        results["look_elsewhere"] = {
            "nominal_min_p": pmin, "sidak_two_events": 1 - (1 - pmin) ** 2, "bonferroni_two_events": min(1.0, 2 * pmin),
            "note": "Template bank maximization is inside the statistic and is calibrated by the background; "
                    "the event pair and the analysis-variant choices (gate/no gate, async/coincident) are not."}
        save("echo_audit_results.json", results)


def ringdown_stage(event, x, c, start, bank, band, delays, center, ah_all, al_all):
    """Subtract an independent IMRPhenomXPHM fit, then rerun gated and ungated statistics."""
    wf = json.loads((HERE / "imr_waveforms.json").read_text())[event]
    n = x.shape[-1]
    f = rfftfreq(n, 1.0 / FS)
    fit_band = (20.0, 1000.0)
    out = {"waveform": {k: wf[k] for k in wf if k not in ("hplus", "hcross")}, "fit_window_s": FIT_WINDOW_S}
    variants = {}
    for scale in sorted(wf["mass_scales"]):
        hp = np.asarray(wf["hplus"][str(scale)])
        hc = np.asarray(wf["hcross"][str(scale)])
        peak = int(wf["peak_index"][str(scale)])
        resid = np.empty_like(x)
        fits = []
        for d in range(2):
            fr, p = ec.psd_excluding(x[d], c)
            psd = np.interp(f, fr, p)
            sel = (f >= fit_band[0]) & (f <= fit_band[1])
            # template placed with its peak at the geocentric merger sample
            tmpl = np.zeros(n)
            seg = hp[: min(len(hp), n)]
            shift = center - peak
            idx = np.arange(len(seg)) + shift
            ok = (idx >= 0) & (idx < n)
            tmpl[idx[ok]] = seg[ok]
            ht = rfft(tmpl) / FS
            dt = rfft(x[d] * tukey(n, 0.08)) / FS
            df = FS / n
            sigma2 = 4 * df * np.sum(np.abs(ht[sel]) ** 2 / psd[sel])
            # complex overlap vs time shift within +-FIT_WINDOW_S, oversampled 8x
            over = 8
            full = np.zeros(n * over, complex)
            idx_sel = np.flatnonzero(sel)
            full[idx_sel] = dt[sel] * np.conj(ht[sel]) / psd[sel]
            series = np.fft.ifft(full) * (4 * df) * (n * over)
            window = np.arange(-int(FIT_WINDOW_S * FS * over), int(FIT_WINDOW_S * FS * over) + 1) % (n * over)
            k = window[np.argmax(np.abs(series[window]))]
            lag = k if k < n * over // 2 else k - n * over
            amp = series[k] / sigma2
            model = np.zeros(len(f), complex)
            model[idx_sel] = amp * ht[sel] * np.exp(-2j * np.pi * f[sel] * lag / (FS * over))
            # subtract in full band, keep data outside fit band untouched
            resid[d] = x[d] - irfft(model * FS, n=n)
            fits.append({"detector": ("H1", "L1")[d], "snr": float(np.abs(series[k]) / np.sqrt(sigma2)),
                         "time_shift_ms": float(1000 * lag / (FS * over)), "abs_amplitude": float(abs(amp))})
        variant = {"fits": fits}
        for kind in ("raw", "whitened"):
            dom = Domain(resid, c, bank, band, kind)
            on_u, zu = on_source(dom, c, delays, None)
            on_g, zg = on_source(dom, c, delays, (0.12, 0.12))
            sub_h, sub_l = ah_all[::2], al_all[::2]
            fp_u, lo = footprints(dom, np.r_[sub_h, sub_l], delays, (0.12, 0.12), False)
            fp_g, _ = footprints(dom, np.r_[sub_h, sub_l], delays, (0.12, 0.12), True)
            bg_u = pair_background(fp_u, lo, sub_h, sub_l)
            bg_g = pair_background(fp_g, lo, sub_h, sub_l)
            variant[kind] = {"on_ungated": on_u, "on_gated": on_g,
                             "ungated_rank": rank(bg_u, on_u), "gated_vs_gate_matched": rank(bg_g, on_g)}
            print(event, "ringdown", scale, kind, round(on_u, 3), round(on_g, 3),
                  variant[kind]["ungated_rank"]["p"], variant[kind]["gated_vs_gate_matched"]["p"], flush=True)
        # residual in-band power within +-30 ms of each detector's fitted IMR peak (not the rounded GPS),
        # before and after subtraction: a leakage check
        dom = Domain(resid, c, bank, band, "raw")
        z = dom.mf.snr(dom.series(np.ones(n)))
        dom0 = Domain(x, c, bank, band, "raw")
        z0 = dom0.mf.snr(dom0.series(np.ones(n)))
        half = int(0.03 * FS)
        peaks = [center + int(round(fi["time_shift_ms"] * FS / 1000.0)) for fi in fits]
        variant["merger_power_window"] = "+-30 ms around each detector's fitted IMR peak"
        variant["merger_peak_power_before_after"] = [
            max(float(np.max(np.abs(z0[d, :, pk - half:pk + half]) ** 2)) for d, pk in enumerate(peaks)),
            max(float(np.max(np.abs(z[d, :, pk - half:pk + half]) ** 2)) for d, pk in enumerate(peaks))]
        variants[str(scale)] = variant
    out["variants"] = variants
    return out


if __name__ == "__main__":
    main(set(sys.argv[1:]) or {"replicate", "matched", "widths", "ringdown", "trials"})
