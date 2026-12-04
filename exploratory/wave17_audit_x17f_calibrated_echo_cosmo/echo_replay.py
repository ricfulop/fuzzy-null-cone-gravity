"""Independent detector-domain replay using registered pulse arrays as data."""
import hashlib
import math
import warnings

import h5py
import numpy as np
from scipy import fft, signal, stats
from scipy.interpolate import CubicSpline

from audit_io import CACHE, digest, load, pinned, save

FS = 4096
CROP = round(0.05 * FS)
MARGIN = 8
GPS = {"GW150914": 1126259462.4, "GW190519_153544": 1242315362.3}
DETECTORS = ("H1", "L1")


def strain(event, detector):
    shortname = event.split("_")[0]
    path = pinned(f"strain_{shortname}_{detector}_4096")
    with h5py.File(path) as data:
        series = data["strain/Strain"]
        raw = series[:]
        t0 = float(series.attrs["Xstart"])
        good = np.isfinite(raw.reshape(-1, FS)).all(axis=1)
        available = good.copy()
        for part, flags in (("simple/DQ", ["DATA", "CBC_CAT1", "CBC_CAT2"]),
                            ("injections/Inj", ["NO_CBC_HW_INJ"])):
            labels = list(data["quality/" + part + "Shortnames"].asstr()[:])
            mask = data["quality/" + part + "mask"][:].astype(int)
            for flag in flags:
                enabled = (mask & (1 << labels.index(flag))) != 0
                good &= enabled
                if flag == "DATA":
                    available &= enabled
    overlap = None
    if event == "GW150914":
        with h5py.File(pinned(f"gwosc32_{event}_{detector}")) as short:
            s = short["strain/Strain"]
            start = round((s.attrs["Xstart"] - t0) * FS)
            expected = s[:]
            actual = raw[start:start + expected.size]
            overlap = {"sample_offset": start, "samples": expected.size,
                       "byte_identical": actual.tobytes() == expected.tobytes()}
    return raw.astype(float), t0, good, available, {"sha256": digest(path), "overlap": overlap}


def filter_gain(freq, psd):
    f = np.abs(freq)
    rising = np.clip((f - 18) / 2, 0, 1)
    falling = np.clip((1905 - f) / 5, 0, 1)
    passband = np.sin(np.pi * rising / 2)**2 * np.sin(np.pi * falling / 2)**2
    return passband / np.sqrt(FS / 2 * np.interp(f, np.arange(len(psd)) / 4, psd))


def whiten(raw, valid, available):
    """Use scipy density periodograms, then independent frequency-domain block filtering."""
    starts = np.array([s for s in range(0, len(valid) - 3, 2) if valid[s:s+4].all()])
    frames = raw[starts[:, None] * FS + np.arange(4 * FS)]
    _, periodograms = signal.periodogram(frames, fs=FS, window="hann", axis=-1)
    del frames
    edges = np.flatnonzero(np.diff(np.r_[False, available, False])).reshape(-1, 2)
    output = np.zeros_like(raw)
    ownership = np.full(len(valid), -1)
    taper = np.sin((np.pi / 2) * np.arange(MARGIN * FS) / (MARGIN * FS))**2
    spectra = []
    for left, right in edges:
        lo, hi = left + MARGIN, right - MARGIN
        if hi - lo < 32:
            continue
        first_seconds = list(range(lo, max(lo + 1, hi - 127), 128))
        if first_seconds[-1] + 128 < hi:
            first_seconds.append(hi - 128)
        for begin in first_seconds:
            end = min(hi, begin + 128)
            select = np.abs(starts + 2 - (begin + end) / 2) <= 256
            count = select.sum()
            if count < 16:
                continue
            orders = np.arange(2, count, 2)
            mean_median = 1 - np.sum(1/orders - 1/(orders + 1))
            psd = np.median(periodograms[select], axis=0) / mean_median
            piece = raw[(begin-MARGIN)*FS:(end+MARGIN)*FS].copy()
            piece[:taper.size] *= taper
            piece[-taper.size:] *= taper[::-1]
            result = fft.irfft(fft.rfft(piece) * filter_gain(fft.rfftfreq(piece.size, 1/FS), psd))
            fresh = np.flatnonzero(ownership[begin:end] < 0)
            if fresh.size:
                start = begin + fresh[0]
                output[start*FS:end*FS] = result[(start-begin+MARGIN)*FS:(end-begin+MARGIN)*FS]
                ownership[start:end] = len(spectra)
                spectra.append(psd)
    return output, ownership, np.array(spectra)


def whiten_pulse(wave, psd):
    pad = MARGIN * FS
    nfft = 1 << (len(wave) + 2*pad - 1).bit_length()
    series = fft.ifft(fft.fft(np.pad(wave, (pad, nfft - len(wave) - pad)))
                      * filter_gain(fft.fftfreq(nfft, 1/FS), psd))
    return series, pad


def crop_template(wave, psd):
    series, pad = whiten_pulse(wave, psd)
    return series[pad-CROP:pad+len(wave)+CROP]


def imr_fit(data, wave, q, index, lo, hi):
    offset = index + CROP
    piece = data[..., lo-offset:hi-offset+q.shape[0]]
    # Each row of data may be a different injection amplitude.
    c = np.stack([signal.fftconvolve(piece, col[::-1].reshape((1,)*(piece.ndim-1)+(-1,)), axes=-1, mode="valid")
                  for col in q.T], axis=-1)
    snr2 = np.sum(c*c, axis=-1)
    best = snr2.argmax(axis=-1)
    if data.ndim > 1:
        return lo + best
    coefficients = np.linalg.lstsq(wave, data[lo+best-offset:lo+best-offset+len(q)], rcond=None)[0]
    return lo + best, float(snr2[best]), coefficients


def gate(time, tau):
    ramp = np.clip((time - 5*tau) / (5*tau), 0, 1)
    return np.where(time < -0.25, 1, np.sin(np.pi*ramp/2)**2)


def ranks(matrix):
    return stats.rankdata(-matrix, method="max", axis=0).min(axis=1)


def family_rank(bg, on):
    r = ranks(np.vstack([bg, on]))
    return float(np.mean(r <= r[-1]))


def binomial_interval(count, n):
    ci = stats.binomtest(int(count), n).proportion_ci()
    return [float(ci.low), float(ci.high)]


def echo_waveform(row, arrays, mass, spin, median_mass, fid_spin, sec_m, phi, psi):
    def wall(a):
        b = 2 * math.sqrt(1 - a*a)
        rp, rm = 1 + b/2, 1 - b/2
        x = row["epsilon"] * rp
        return abs(rp + x + (2*rp/b)*math.log(x/2) - (2*rm/b)*math.log((b+x)/2))

    def frequency(a):
        return 1.5251 - 1.1568*(1-a)**0.1292

    stretch = mass / median_mass * frequency(fid_spin) / frequency(spin)
    pulses = []
    for pulse in row["pulses"]:
        n = pulse["n"]
        template = arrays[row["id"], n]
        delay = pulse["delay_s"]
        original = (pulse["first_sample_index"] + np.arange(len(template))) / FS
        new_delay = sec_m * mass / median_mass * (pulse["delay_M"] + 2*n*(wall(spin)-wall(fid_spin)))
        shifted = (original - delay) * stretch + new_delay
        i = math.ceil(shifted[0]*FS)
        j = math.floor(shifted[-1]*FS) + 1
        pulses.append((i, np.exp(1j*(phi+n*psi))*CubicSpline(shifted, template)(np.arange(i, j)/FS)))
    left = min(i for i, _ in pulses)
    output = np.zeros(max(i+len(w) for i, w in pulses)-left, complex)
    for i, w in pulses:
        output[i-left:i-left+len(w)] += w
    return output, -left


class Replay:
    def __init__(self, event, catalog, arrays):
        self.event, self.arrays = event, arrays
        self.ev = catalog["events"][event]
        self.tau = self.ev["tau220_s"]
        self.rows = []
        ends = []
        for row in catalog["rows"]:
            if row["event"] != event or row["use"] == "null_control":
                continue
            lo, hi = row["s_range"]
            visible = [p for p in row["pulses"]
                       if p["support_s"][0] + (lo-1)*p["delay_s"] - .05 >= 10*self.tau]
            if visible:
                self.rows.append((row, visible))
                ends.extend(p["support_s"][1]+(hi-1)*p["delay_s"]+.05 for p in visible)
        self.latest = max(ends)
        self.data = {}
        metadata = {}
        for det in DETECTORS:
            raw, self.t0, valid, available, meta = strain(event, det)
            y, owner, psds = whiten(raw, valid, available)
            event_psd = psds[owner[int(GPS[event]-self.t0)]]
            self.data[det] = (y, valid & (owner >= 0), owner, psds, event_psd)
            metadata[det] = meta
        self.metadata = metadata
        self.coincident_valid_whitened_s = int(np.sum(self.data["H1"][1] & self.data["L1"][1]))
        self.fit_mergers()
        self.make_filters()

    def fit_mergers(self):
        imr = load("inputs/imr_waveforms_x16f.json")[self.event]
        lo = math.ceil((GPS[self.event] - 0.05 - self.t0)*FS)
        hi = math.floor((GPS[self.event] + 0.20 - self.t0)*FS)
        options = []
        for scale in map(str, imr["mass_scales"]):
            h = np.column_stack([imr["hplus"][scale], imr["hcross"][scale]])
            k = imr["peak_index"][scale]
            by_detector = {}
            for d in DETECTORS:
                y, *_, psd = self.data[d]
                wave = np.column_stack([crop_template(col, psd).real for col in h.T])
                q, _ = np.linalg.qr(wave)
                peak, snr2, coeff = imr_fit(y, wave, q, k, lo, hi)
                amplitude = complex(*coeff) * complex(h[k, 0], -h[k, 1])
                by_detector[d] = (peak, snr2, amplitude, q, h @ coeff, k)
            options.append((sum(v[1] for v in by_detector.values()), scale, by_detector))
        _, self.scale, self.fit = max(options)
        self.peaks = np.array([self.fit[d][0] for d in DETECTORS])
        self.scan_bounds = (lo-self.peaks, hi-self.peaks)

    def make_filters(self):
        self.filters = []
        for row, visible in self.rows:
            lo, hi = row["s_range"]
            max_delay = max(p["delay_s"] for p in visible)
            grid = np.linspace(lo, hi, math.ceil((hi-lo)*FS*max_delay) + 1)
            queue = []
            for i, d in enumerate(DETECTORS):
                psd = self.data[d][-1]
                amp = self.fit[d][2]
                for p in visible:
                    wave = crop_template(self.arrays[row["id"], p["n"]], psd)
                    weight = abs(amp)**2 * np.dot(wave.real, wave.real)
                    kernel = np.stack([wave.real, wave.imag])
                    kernel = kernel / np.linalg.norm(kernel, axis=1)[:, None]
                    starts = p["first_sample_index"] - CROP + np.rint((grid-1)*p["delay_s"]*FS).astype(int)
                    queue.append((i, kernel, weight, starts))
            normalizer = sum(entry[2] for entry in queue)
            self.filters.append([(i, k, w/normalizer, s) for i, k, w, s in queue])

    def anchors(self):
        off = (self.peaks[1]-self.peaks[0])/FS
        step = math.ceil((self.latest-10*self.tau+abs(off)+0.01)*100-1e-9)/100
        tH = self.t0+self.peaks[0]/FS
        k = np.arange(-math.ceil((tH-self.t0)/step), math.ceil((self.t0+4096-tH)/step)+1)
        ts = tH + k*step
        keep = np.abs(ts-tH) >= 16
        peaks = np.rint((ts-self.t0)*FS).astype(int)[:,None] + self.peaks - self.peaks[0]
        maxima = np.zeros(len(ts))
        glitch_pos = np.zeros((len(ts), 2), int)
        for i, d in enumerate(DETECTORS):
            y, usable, *_ = self.data[d]
            center = ts+i*off-self.t0
            for j in np.flatnonzero(keep):
                lo, hi = center[j]-4.25, center[j]+self.latest+4
                if lo < 0 or hi > len(usable) or not usable[math.floor(lo):math.ceil(hi)].all():
                    keep[j] = False
                    continue
                begin, end = math.floor(lo*FS), math.ceil(hi*FS)
                chunk = np.abs(y[begin:end])
                glitch_pos[j, i] = begin + np.argmax(chunk)
                maxima[j] = max(maxima[j], chunk.max())
        return step, ts[keep], peaks[keep], maxima[keep], glitch_pos[keep]

    def score(self, streams, peaks):
        """Batched correlations with the literal per-detector gate at each anchor."""
        count = len(peaks)
        scored = np.empty((count, len(self.filters)))
        for ri, row in enumerate(self.filters):
            acc = np.zeros((count, len(row[0][3])))
            for i, kernel, weight, starts in row:
                begin, end = starts.min(), starts.max()+kernel.shape[1]
                local = np.arange(begin, end)
                taper = gate(local/FS, self.tau)
                # Round-off at the support/crop boundary is checked by the recorded gate minimum.
                indices = peaks[:, i, None] + local
                y = streams[i]
                for j in range(0, count, 128):
                    index = indices[j:j+128]
                    if y.ndim == 1:
                        windows = y[index] * taper
                    else:
                        windows = np.take_along_axis(y[j:j+128], index, axis=1) * taper
                    dots = signal.fftconvolve(windows[:,None,:], kernel[None,:,::-1],
                                              axes=-1, mode="valid")
                    power = np.sum(dots*dots, axis=1)
                    acc[j:j+len(windows)] += weight*power[:,starts-begin]
            scored[:, ri] = acc.max(axis=1)
        return scored

    def local(self, peaks, draws=None):
        n = len(peaks)
        alpha = np.array([0.0]) if draws is None else self.alphas
        before = 2*FS
        after = math.ceil((self.latest+.5)*FS)
        streams, fitted = [], []
        for i, d in enumerate(DETECTORS):
            y, _, owner, psds, _ = self.data[d]
            _, _, amp, q, imr, imr_peak = self.fit[d]

            def place(w, k, psd):
                full, pad = whiten_pulse(w, psd)
                idx = np.arange(-before, after) + k + pad
                return full[idx % len(full)].real

            offsets = np.arange(-before, after)
            rows = []
            for j, p in enumerate(peaks[:, i]):
                psd = psds[owner[p//FS]]
                base = y[p+offsets] + place(imr, imr_peak, psd)
                if draws is None:
                    rows.append(base[None, :])
                else:
                    w, k = draws[j]
                    rows.append(base + alpha[:,None] * place((amp*w).real, k, psd))
            batch = np.concatenate(rows)
            lo, hi = (before + bound[i] for bound in self.scan_bounds)
            fitted.append(imr_fit(batch, None, q, imr_peak, lo, hi))
            streams.append(batch)
        positions = np.column_stack(fitted)
        result = self.score(streams, positions)
        return result.reshape(n, len(alpha), -1), positions.reshape(n, len(alpha), 2)-before


def recovery(alpha, frac):
    hit = np.flatnonzero(frac >= .5)
    if not len(hit):
        return None
    i = int(hit[0])
    if i <= 1:
        return float(alpha[i])
    return float(np.exp(np.interp(.5, frac[i-1:i+1], np.log(alpha[i-1:i+1]))))


def run_event(event, catalog, arrays):
    replay = Replay(event, catalog, arrays)
    print(event, "whitened and fitted", replay.peaks, flush=True)
    step, times, peaks, maxima, gl_pos = replay.anchors()
    streams = [replay.data[d][0] for d in DETECTORS]
    background = replay.score(streams, peaks)
    observed = replay.score(streams, replay.peaks[None, :])[0]
    ids = [r["id"] for r, _ in replay.rows]
    labels = [r["use"] for r, _ in replay.rows]
    primary = np.array(labels) == "conditional_injection"
    thermal = ~primary
    ts0 = replay.t0+replay.peaks[0]/FS
    dt = np.abs(times-ts0)
    near = dt <= 300
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "p-value capped.*")
        warnings.filterwarnings("ignore", "p-value floored.*")
        r = ranks(background[:,primary])
        ad = stats.anderson_ksamp([r[near], r[~near]]).pvalue
    archived = np.load(CACHE / "echo" / f"background_{event}.npz")
    assert np.array_equal(times, archived["t"])
    reported_on = [r["lambda_on"] for r in load("echo_onsource.json")[event]["primary"]["rows"]]
    out = {"strain": replay.metadata, "sample_peaks": replay.peaks.tolist(), "scale": replay.scale,
           "step_s": step, "latest_end_s": replay.latest, "first_revival_s": 17.4 if event=="GW150914" else 36.9,
           "row_ids": ids, "on_source_scores": observed.tolist(),
           "max_fractional_background_delta": float(np.max(np.abs(background/archived["lam"]-1))),
           "max_fractional_on_source_delta": float(np.max(np.abs(observed/reported_on-1))),
           "minimum_gate_on_tested_support": min(float(gate(start.min()/FS, replay.tau))
                                                 for row in replay.filters for _, _, _, start in row),
           "anderson_darling_p_capped": float(ad), "analyses": {}}
    near_ok = np.ones_like(near) if ad >= .01 else dt <= 600
    for label, mask in (("primary", near_ok), ("secondary", near_ok & (maxima <= 25))):
        base = background[mask]
        n = len(base)
        p = family_rank(base[:,primary], observed[primary])
        p_thermal = family_rank(base[:,thermal], observed[thermal])
        assert np.all(np.sum(base[:,primary] == base[:,primary].max(axis=0),axis=0) == 1)
        win_idx, wins = np.unique(np.argmax(base[:,primary], axis=0), return_counts=True)
        m = len(wins)
        source_wins_one_minimum = (m+1-int(np.any(wins == 1)))/(n+1)
        detail = []
        for idx, multiplicity in zip(win_idx, wins):
            j = np.flatnonzero(mask)[idx]
            peak_rows = []
            for i, d in enumerate(DETECTORS):
                y, _, own, *_ = replay.data[d]
                s = gl_pos[j,i]//FS
                peak_rows.append({"detector": d, "gps": replay.t0+gl_pos[j,i]/FS,
                                  "amplitude": float(y[gl_pos[j,i]]),
                                  "seconds_to_whitening_block_edge": int(min(s-np.where(own==own[s])[0][0],
                                                                              np.where(own==own[s])[0][-1]-s))})
            detail.append({"anchor_gps":float(times[j]), "winning_rows":int(multiplicity),
                           "window_max_abs":float(maxima[j]), "maxima_by_detector":peak_rows})
        selected = np.flatnonzero(mask)[np.argsort(dt[mask])[:200]]
        null_scores, shifts = replay.local(peaks[selected])
        loc = {j:k for k, j in enumerate(np.flatnonzero(mask))}
        nullp = [family_rank(np.delete(base[:,primary], loc[j], axis=0), null_scores[i,0,primary])
                 for i, j in enumerate(selected)]
        expected = load("echo_null_controls.json")[event]["primary" if label=="primary" else "secondary_transient_vetoed"]
        out["analyses"][label] = {"N":n, "P":p, "P95": binomial_interval(round(p*(n+1))-1,n),
                                    "P_thermal":p_thermal, "m":m, "registered_one_row_floor":(m+1)/(n+1),
                                    "actual_min_if_exactly_one_row_wins":source_wins_one_minimum,
                                    "minimum_if_any_rows_win":1/(n+1), "row_maxima":detail,
                                    "null_ks_one_sided_p":float(stats.kstest(nullp, "uniform", alternative="greater").pvalue),
                                    "null_threshold_count":int(np.sum(np.array(nullp)<=.0027)),
                                    "null_p_max_abs_error":float(np.max(np.abs(np.array(nullp)-expected["P_primary"]))),
                                    "null_max_peak_shift_samples":int(np.max(np.abs(shifts)))}
        print(event, label, "P", p, "floor", source_wins_one_minimum, flush=True)
    if event == "GW150914":
        replay.alphas = np.asarray(load("falsifier_dossier_v2.json")["entries"][0]["injections"]["amplitude_grid_alpha"])
        out["injections"] = {}
        posterior = load("remnant_posterior.json")[event]["draws"]
        rng = np.random.default_rng(20261203)
        targets = [f"{event}|A_ohmic(gamma={g})|eps=1e-40" for g in ("0.1","10")]
        close = np.argsort(dt)[:40]
        anchors = close[np.arange(60) % 40]
        for row, _ in replay.rows:
            draws = []
            for _ in range(60):
                j = int(rng.integers(len(posterior["af"])))
                phi, psi = rng.uniform(0, 2*np.pi, 2)
                draws.append((posterior["Mf_det"][j], posterior["af"][j], phi, psi))
            if row["id"] not in targets:
                continue
            waves = [echo_waveform(row, arrays, m, a, replay.ev["Mf_det_median"], .69,
                                  replay.ev["sec_per_M"], phi, psi) for m,a,phi,psi in draws]
            rec = []
            for start in range(0, len(anchors), 10):
                which = anchors[start:start+10]
                scores, _ = replay.local(peaks[which], waves[start:start+10])
                for j, grid in zip(which, scores):
                    leave_out = np.delete(background[:,primary], j, axis=0)
                    rec.append([family_rank(leave_out, s[primary]) <= .0027 for s in grid])
            frac = np.mean(rec, axis=0)
            a50 = recovery(replay.alphas, frac)
            out["injections"][row["id"]] = {"n":len(rec), "alpha_50":a50,
                                               "alphas":replay.alphas.tolist(), "fractions":frac.tolist()}
            print(row["id"], "alpha_50", a50, flush=True)
    return out


def corroborate_transients(primary_maxima):
    """Compare the strongest O3 H1 excursions to the separate 16 kHz re-encoding."""
    path = pinned("mirror_GW190519_H1_16k")
    high = np.load(path, mmap_mode="r", allow_pickle=False)
    band = signal.butter(6, (20,1000), btype="bandpass", fs=FS, output="sos")
    results = []
    with h5py.File(pinned("strain_GW190519_H1_4096")) as h5:
        series = h5["strain/Strain"]
        t0 = series.attrs["Xstart"]
        for entry in primary_maxima:
            marker = entry["maxima_by_detector"][0]
            if abs(marker["amplitude"]) <= 25:
                continue
            j = round((marker["gps"]-t0)*FS)
            a,b = j-2*FS,j+2*FS
            low = series[a:b]
            reference = signal.resample_poly(high[4*a:4*b],1,4)
            filtered = [signal.sosfiltfilt(band,x)[FS:-FS] for x in (low,reference)]
            results.append({"gps":marker["gps"],"corr_20_1000_Hz":float(np.corrcoef(filtered)[0,1]),
                            "raw_4k_peak_abs_strain":float(np.abs(low[FS:-FS]).max())})
    return {"sha256_16k":digest(path),"comparisons":results}


def main():
    archive = np.load(CACHE / "bank" / "pulse_templates.npz")
    data = {k.replace("__","|"):archive[k] for k in archive.files}
    catalog = load("bank_summary.json")
    content = hashlib.sha256(b"".join(data[k].tobytes() for k in sorted(data))).hexdigest()
    assert content == catalog["template_arrays"]["content_sha256"]
    arrays = {(key.rsplit("|",1)[0],int(key.rsplit("=",1)[1])): value for key,value in data.items()}
    out = {}
    for event in GPS:
        out[event] = run_event(event, catalog, arrays)
        save("echo_audit.json", out)
    o3 = out["GW190519_153544"]
    o3["independent_rate_crosscheck"] = corroborate_transients(o3["analyses"]["primary"]["row_maxima"])
    out["combined_sidak"] = 1-(1-min(out[event]["analyses"]["primary"]["P"] for event in GPS))**2
    save("echo_audit.json", out)


if __name__ == "__main__":
    main()
