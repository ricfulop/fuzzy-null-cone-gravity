"""Core of the gate-matched, IMR-peak-referenced echo search (dossier v2 entry echo_gate_matched_imr_referenced_v2).

Pieces, in the order the dossier states them:
  load_strain      4,096 s GWOSC file, 1 Hz data-quality masks (hash-pinned input)
  whiten_stream    128 s blocks, median-Welch block PSDs from valid 4 s segments within +-256 s, 8 s Tukey margins
  whiten_template  the same filter applied to a template (event-block PSD), cropped to support +-0.05 s
  fit_imr          complex matched filter with the X16F IMRPhenomXPHM templates; peak = argmax(h+^2 + hx^2)
  Search           per-row statistic Lambda_r = max_s sum_{visible (n, d)} w_{r,n,d} |z_{r,n,d}|^2
  pooled ranks     per-row p, Westfall-Young min-p over the bank, event P (exact under exchangeability)

All arithmetic is float64. No code from quarantined commits is used.
"""
import math

import h5py
import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
from scipy.signal import oaconvolve

from common import HERE, load, pinned

FS = 4096
SEG = 4 * FS                 # Welch segment (4 s)
STRIDE = 2 * FS              # 50% overlap
BLOCK_S = 128
MARGIN_S = 8
PSD_HALF_S = 256
MIN_PSD_SEGMENTS = 16
BAND = (20.0, 1900.0)
ROLL = (2.0, 5.0)            # cosine roll-off widths below 20 Hz and above 1,900 Hz
CROP_S = 0.05
CROP = int(round(CROP_S * FS))
EVENTS = {
    "GW150914": {"gps": 1126259462.4, "files": {"H1": "strain_GW150914_H1_4096", "L1": "strain_GW150914_L1_4096"}},
    "GW190519_153544": {"gps": 1242315362.3,
                        "files": {"H1": "strain_GW190519_H1_4096", "L1": "strain_GW190519_L1_4096"}},
}
DETS = ("H1", "L1")
GATE_INNER_START_S = -0.25
IMR_WINDOW_S = (-0.05, 0.20)   # fitted peak searched within GPS - 0.05 s ... GPS + 0.20 s
EXCLUSION_S = 16.0
VALID_PAD_S = (4.25, 4.0)      # validity window [t_k - 4.25 s, t_k + latest end + 4 s]


# --------------------------------------------------------------------------------------------------------------
# data
def load_strain(key):
    with h5py.File(pinned(key), "r") as f:
        s = f["strain/Strain"]
        x = np.asarray(s[:], float)
        t0 = float(s.attrs["Xstart"])
        dq = np.asarray(f["quality/simple/DQmask"][:]).astype(np.int64)
        inj = np.asarray(f["quality/injections/Injmask"][:]).astype(np.int64)
        names = [n.decode() if isinstance(n, bytes) else str(n) for n in f["quality/simple/DQShortnames"][:]]
        inames = [n.decode() if isinstance(n, bytes) else str(n) for n in f["quality/injections/InjShortnames"][:]]
    bit = {n: i for i, n in enumerate(names)}
    ibit = {n: i for i, n in enumerate(inames)}
    nsec = x.size // FS
    nan_sec = np.isnan(x[: nsec * FS]).reshape(nsec, FS).any(axis=1)
    data_ok = (((dq >> bit["DATA"]) & 1) == 1)[:nsec] & ~nan_sec
    valid = (data_ok & (((dq >> bit["CBC_CAT1"]) & 1) == 1)[:nsec] & (((dq >> bit["CBC_CAT2"]) & 1) == 1)[:nsec]
             & (((inj >> ibit["NO_CBC_HW_INJ"]) & 1) == 1)[:nsec])
    return {"x": x, "t0": t0, "data_ok": data_ok, "valid": valid, "nsec": nsec}


def runs(mask):
    """[start, stop) index pairs of True runs."""
    m = np.concatenate([[False], np.asarray(mask, bool), [False]])
    d = np.flatnonzero(np.diff(m.astype(np.int8)))
    return list(zip(d[0::2].tolist(), d[1::2].tolist()))


# --------------------------------------------------------------------------------------------------------------
# PSD and whitening
def _median_bias(n):
    ii = 2 * np.arange(1.0, (n - 1) // 2 + 1)
    return 1 + np.sum(1.0 / (ii + 1) - 1.0 / ii)


def segment_periodograms(x, valid):
    """One-sided density periodograms of 4 s Hann segments on a 2 s stride; only segments wholly in valid seconds."""
    win = np.hanning(SEG + 1)[:-1]          # periodic Hann, as scipy.signal.get_window('hann', SEG)
    scale = 1.0 / (FS * np.sum(win ** 2))
    nsec = valid.size
    starts = [j for j in range(0, nsec - 3, 2) if valid[j:j + 4].all()]
    out = np.empty((len(starts), SEG // 2 + 1))
    for i0 in range(0, len(starts), 128):
        idx = starts[i0:i0 + 128]
        seg = np.stack([x[j * FS:j * FS + SEG] for j in idx])
        seg = seg - seg.mean(axis=1, keepdims=True)
        p = np.abs(np.fft.rfft(seg * win, axis=1)) ** 2 * scale
        p[:, 1:-1] *= 2
        out[i0:i0 + len(idx)] = p
    centres = np.asarray(starts, float) + 2.0     # seconds from file start
    return centres, out


def band_mask(f):
    f = np.abs(f)
    g = np.zeros_like(f)
    lo, hi = BAND
    g[(f >= lo) & (f <= hi)] = 1.0
    r = (f >= lo - ROLL[0]) & (f < lo)
    g[r] = np.sin(0.5 * np.pi * (f[r] - (lo - ROLL[0])) / ROLL[0]) ** 2
    r = (f > hi) & (f <= hi + ROLL[1])
    g[r] = np.cos(0.5 * np.pi * (f[r] - hi) / ROLL[1]) ** 2
    return g


def inverse_asd(f, psd_f, psd):
    """Whitening filter |H(f)| = band(f) / sqrt(PSD(f) fs / 2)."""
    p = np.interp(np.abs(f), psd_f, psd)
    return band_mask(f) / np.sqrt(p * FS / 2.0)


def tukey_margins(n, m):
    w = np.ones(n)
    k = np.arange(m) / m
    w[:m] = np.sin(0.5 * np.pi * k) ** 2
    w[n - m:] = w[:m][::-1]
    return w


def whiten_stream(strain):
    """Whiten a 4,096 s stream block by block. Returns whitened series, per-second 'whitened' mask, block table."""
    x, data_ok, valid = strain["x"], strain["data_ok"], strain["valid"]
    nsec = strain["nsec"]
    centres, pgram = segment_periodograms(x, valid)
    psd_f = np.fft.rfftfreq(SEG, 1.0 / FS)
    y = np.zeros(x.size)
    whitened = np.zeros(nsec, bool)
    block_of_second = -np.ones(nsec, int)
    blocks, psds = [], []
    for s0, s1 in runs(data_ok):
        r0, r1 = s0 + MARGIN_S, s1 - MARGIN_S
        if r1 - r0 < 32:
            continue
        starts = list(range(r0, r1 - BLOCK_S + 1, BLOCK_S)) if r1 - r0 >= BLOCK_S else [r0]
        if r1 - r0 >= BLOCK_S and starts[-1] + BLOCK_S < r1:
            starts.append(r1 - BLOCK_S)
        for b0 in starts:
            b1 = min(b0 + BLOCK_S, r1)
            centre = 0.5 * (b0 + b1)
            sel = np.abs(centres - centre) <= PSD_HALF_S
            if sel.sum() < MIN_PSD_SEGMENTS:
                continue
            psd = np.median(pgram[sel], axis=0) / _median_bias(int(sel.sum()))
            e0, e1 = (b0 - MARGIN_S) * FS, (b1 + MARGIN_S) * FS
            seg = x[e0:e1] * tukey_margins(e1 - e0, MARGIN_S * FS)
            f = np.fft.rfftfreq(e1 - e0, 1.0 / FS)
            w = np.fft.irfft(np.fft.rfft(seg) * inverse_asd(f, psd_f, psd), e1 - e0)
            # an end-aligned last block overlaps its predecessor at its start; each second keeps one block's output
            fresh = np.flatnonzero(~whitened[b0:b1])
            if fresh.size == 0:
                continue
            first = int(b0 + fresh[0])
            y[first * FS:b1 * FS] = w[(first - b0 + MARGIN_S) * FS:(b1 - b0 + MARGIN_S) * FS]
            whitened[first:b1] = True
            block_of_second[first:b1] = len(blocks)
            blocks.append({"start_s": int(b0), "stop_s": int(b1), "n_psd_segments": int(sel.sum())})
            psds.append(psd)
    return {"y": y, "whitened": whitened, "block_of_second": block_of_second, "blocks": blocks,
            "psds": np.asarray(psds), "psd_f": psd_f}


def whiten_signal(h, psd_f, psd, pad_s=8):
    """Whiten a finite (real or complex) signal with a block PSD; zero padding of pad_s seconds on each side."""
    pad = pad_s * FS
    n = h.size + 2 * pad
    nfft = 1 << int(math.ceil(math.log2(n)))
    buf = np.zeros(nfft, complex if np.iscomplexobj(h) else float)
    buf[pad:pad + h.size] = h
    if np.iscomplexobj(h):
        f = np.fft.fftfreq(nfft, 1.0 / FS)
        out = np.fft.ifft(np.fft.fft(buf) * inverse_asd(f, psd_f, psd))
    else:
        f = np.fft.rfftfreq(nfft, 1.0 / FS)
        out = np.fft.irfft(np.fft.rfft(buf) * inverse_asd(f, psd_f, psd), nfft)
    return out, pad


def whiten_template(h, first_index, psd_f, psd):
    """Whitened pulse cropped to its unwhitened support +-0.05 s. Returns (complex array, offset of sample 0
    relative to t = 0 in samples)."""
    out, pad = whiten_signal(h, psd_f, psd)
    lo = pad - CROP
    return out[lo:lo + h.size + 2 * CROP].copy(), int(first_index - CROP)


# --------------------------------------------------------------------------------------------------------------
# IMR peak
def load_inputs_imr():
    import json
    return json.loads((HERE / "inputs" / "imr_waveforms_x16f.json").read_text())


def imr_filter(hp, hc, peak_index, psd_f, psd):
    """Whitened, orthonormalised quadrature pair for an IMR template; offsets relative to the template peak."""
    wp, pad = whiten_signal(np.asarray(hp), psd_f, psd)
    wc, _ = whiten_signal(np.asarray(hc), psd_f, psd)
    lo = pad - CROP
    n = len(hp) + 2 * CROP
    wp, wc = wp[lo:lo + n], wc[lo:lo + n]
    n1 = math.sqrt(float(wp @ wp))
    e1 = wp / n1
    beta = float(wc @ wp) / float(wp @ wp)
    r = wc - beta * wp
    n2 = math.sqrt(float(r @ r))
    e2 = r / n2
    return {"e1": e1, "e2": e2, "n1": n1, "n2": n2, "beta": beta, "offset": -int(peak_index) - CROP}


def imr_scan(y, f, p_lo, p_hi):
    """|z|^2 of the IMR quadrature filter for peak samples p in [p_lo, p_hi] (y indexed like the stream)."""
    L = f["e1"].size
    start = p_lo + f["offset"]
    seg = y[start:p_hi + f["offset"] + L]
    win = sliding_window_view(seg, L)
    z1 = win @ f["e1"]
    z2 = win @ f["e2"]
    return z1, z2


def fit_peak(y, f, p_lo, p_hi):
    z1, z2 = imr_scan(y, f, p_lo, p_hi)
    snr2 = z1 ** 2 + z2 ** 2
    i = int(np.argmax(snr2))
    c1, c2 = float(z1[i]), float(z2[i])
    a_plus = c1 / f["n1"] - c2 * f["beta"] / f["n2"]
    a_cross = c2 / f["n2"]
    return {"peak_sample": p_lo + i, "snr2": float(snr2[i]), "A_plus": a_plus, "A_cross": a_cross}


# --------------------------------------------------------------------------------------------------------------
# bank geometry
def event_geometry(event):
    """Searchable rows, visible pulses and delay-scale grids of an event from bank_summary.json."""
    bank = load("bank_summary.json")
    ev = bank["events"][event]
    tau = ev["tau220_s"]
    E = 10.0 * tau
    rows = []
    for r in bank["rows"]:
        if r["event"] != event or r["use"] == "null_control":
            continue
        s_lo, s_hi = r["s_range"]
        vis = [p for p in r["pulses"] if s_lo * p["delay_s"] + p["support_rel_delay_s"][0] - CROP_S >= E]
        entry = {"id": r["id"], "use": r["use"], "dilatation_tag": r["dilatation_tag"], "s_range": [s_lo, s_hi],
                 "visible": [p["n"] for p in vis], "pulses": r["pulses"], "epsilon": r["epsilon"],
                 "rstar_wall_M": r["rstar_wall_M"], "label": r["label"], "family": r["family"]}
        if vis:
            dmax = max(p["delay_s"] for p in vis)
            step = 1.0 / (FS * dmax)
            n_s = int(math.ceil((s_hi - s_lo) / step)) + 1
            entry["s_grid"] = np.linspace(s_lo, s_hi, n_s)
            entry["end_s"] = max(s_hi * p["delay_s"] + p["support_rel_delay_s"][1] + CROP_S for p in vis)
        rows.append(entry)
    return {"E": E, "tau": tau, "rows": rows, "sec_per_M": ev["sec_per_M"], "M_med": ev["Mf_det_median"]}


def gate_fn(tau):
    """Gate on whitened strain, t in seconds relative to the gate centre: 0 on [-0.25 s, 5 tau], sin^2 ramp to 1
    on [5 tau, 10 tau], 1 elsewhere."""
    def g(t):
        t = np.asarray(t, float)
        out = np.ones_like(t)
        inner = (t >= GATE_INNER_START_S) & (t <= 5 * tau)
        out[inner] = 0.0
        ramp = (t > 5 * tau) & (t < 10 * tau)
        out[ramp] = np.sin(0.5 * np.pi * (t[ramp] - 5 * tau) / (5 * tau)) ** 2
        return out
    return g


# --------------------------------------------------------------------------------------------------------------
# pooled-rank calibration
def exceed_counts(lam):
    """c[i, r] = #{j: lam[j, r] >= lam[i, r]} for a (n, R) matrix (each member counts itself)."""
    n = lam.shape[0]
    c = np.empty(lam.shape, np.int64)
    for r in range(lam.shape[1]):
        srt = np.sort(lam[:, r])
        c[:, r] = n - np.searchsorted(srt, lam[:, r], side="left")
    return c


def pooled_P(lam_bg, lam_eval):
    """Westfall-Young min-p over rows with the evaluated window pooled with the background.
    Returns per-row p of the evaluated window, its T, the familywise P and the exceedance count."""
    pool = np.vstack([lam_bg, lam_eval[None, :]])
    n = pool.shape[0]
    c = exceed_counts(pool)
    p = c / n
    T = p.min(axis=1)
    t_eval = T[-1]
    count = int(np.sum(T <= t_eval))
    return {"p_rows": p[-1], "T": float(t_eval), "P": count / n, "count": count, "n_pool": n}


def clopper_pearson(k, n, conf=0.95):
    from scipy.stats import beta
    a = (1 - conf) / 2
    lo = 0.0 if k == 0 else float(beta.ppf(a, k, n - k + 1))
    hi = 1.0 if k == n else float(beta.ppf(1 - a, k + 1, n - k))
    return [lo, hi]


def sidak(p, m):
    return 1.0 - (1.0 - p) ** m


def full_correlation(y, w):
    """corr[j] = sum_k y[j + k] w[k] for j in [0, len(y) - len(w)] (float64, overlap-add FFT)."""
    return oaconvolve(y, w[::-1], mode="valid")
