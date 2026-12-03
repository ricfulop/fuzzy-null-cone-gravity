"""Independent echo matched filter for the X16F audit.

This re-implements, from the written description in the 16F report, the 16F echo statistic
(phase-maximized damped-sinusoid trains, two detectors, shared arrival window, five
detector lags), so that the audit tests the same number. It also provides the audit's
controls: a gate applied identically at every background anchor, a gate applied after a
high-pass filter, a gate-width scan and an independent-trial count.
No Track 16F code is imported or copied.
"""
from dataclasses import dataclass
from itertools import product
import json

import h5py
import numpy as np
from scipy.fft import irfft, rfft, rfftfreq, ifft
from scipy.signal import butter, sosfiltfilt, welch
from scipy.signal.windows import tukey

from audit_common import pinned

FS = 4096
T_SUN = 4.925490947641267e-6        # G M_sun / c^3 in seconds
L_SUN = 1476.6250385                # G M_sun / c^2 in metres
L_PLANCK = 1.616255e-35             # metres
SPIN = {"GW150914": 0.69, "GW190519_153544": 0.79}
FILES = {"GW150914": ("gwosc_GW150914_meta", "gwosc_GW150914_H1", "gwosc_GW150914_L1"),
         "GW190519_153544": ("gwosc_GW190519_meta", "gwosc_GW190519_H1", "gwosc_GW190519_L1")}


@dataclass(frozen=True)
class Echo:
    delay: float
    freq: float
    tau: float
    ratio: float


def tortoise(dr, rp, rm):
    """Equatorial Kerr tortoise coordinate (M = 1) as a function of r - r_plus."""
    return rp + dr + (2.0 / (rp - rm)) * (rp * np.log(dr / 2.0) - rm * np.log((rp - rm + dr) / 2.0))


def echo_spec(mass_src, redshift, spin, ratio):
    """Planck-proper-distance wall, prograde photon-orbit barrier, BCW 220 ringdown.

    The wall sits one Planck length (proper) outside the horizon in units of the source-frame
    mass; times scale with the detector-frame (redshifted) mass.
    """
    mass_det = mass_src * (1.0 + redshift)
    root = np.sqrt(1.0 - spin * spin)
    rp, rm = 1.0 + root, 1.0 - root
    ell = L_PLANCK / (L_SUN * mass_src)
    wall = (rp - rm) * (ell / (2.0 * rp)) ** 2
    photon = 2.0 * (1.0 + np.cos(2.0 / 3.0 * np.arccos(-spin))) - rp
    unit = mass_det * T_SUN
    delay = 2.0 * unit * (tortoise(photon, rp, rm) - tortoise(wall, rp, rm))
    freq = (1.5251 - 1.1568 * (1.0 - spin) ** 0.1292) / (2.0 * np.pi * unit)
    quality = 0.7 + 1.4187 * (1.0 - spin) ** (-0.4990)
    return Echo(float(delay), float(freq), float(quality / (np.pi * freq)), ratio)


def bank_for(meta, event):
    return [echo_spec(meta["final_mass_source"] * m, meta["redshift"], SPIN[event] + s, r)
            for m, s, r in product((0.88, 1.0, 1.12), (-0.07, 0.0, 0.07), (0.0, 0.55))]


def waveform(spec, n):
    """Real (cosine-phase) causal damped pulses at 0, delay, 2 delay with a 0.9 ms turn-on."""
    t = np.arange(n) / FS
    out = np.zeros(n)
    for k in range(3 if spec.ratio else 1):
        start = round(k * spec.delay * FS) / FS
        u = t - start
        sel = (u >= 0) & (u < 9.0 * spec.tau)
        v = u[sel]
        out[sel] += spec.ratio ** k * np.exp(-v / spec.tau) * np.cos(2 * np.pi * spec.freq * v) * np.tanh(v / 0.0009) ** 2
    return out


def read_event(event):
    meta_key, h_key, l_key = FILES[event]
    meta = next(iter(json.loads(pinned(meta_key).read_text())["events"].values()))
    series, starts = [], []
    for key in (h_key, l_key):
        with h5py.File(pinned(key), "r") as handle:
            data = handle["strain/Strain"]
            if abs(data.attrs["Xspacing"] - 1.0 / FS) > 1e-12:
                raise ValueError("unexpected sample rate")
            starts.append(float(data.attrs["Xstart"]))
            series.append(np.asarray(data[:], dtype=float))
    if starts[0] != starts[1] or len(series[0]) != len(series[1]):
        raise ValueError("H1/L1 grids differ")
    x = np.stack(series)
    if not np.all(np.isfinite(x)):
        raise ValueError("non-finite strain")
    center = (meta["GPS"] - starts[0]) * FS
    return meta, x, center, starts[0]


def gate_window(n, center, inner, ramp):
    """Inverse window: 0 within |t-center| < inner, sin^2 ramp to 1 over `ramp` seconds."""
    t = np.abs(np.arange(n) - center) / FS
    if ramp <= 0:
        return (t >= inner).astype(float)
    return np.sin(0.5 * np.pi * np.clip((t - inner) / ramp, 0.0, 1.0)) ** 2


def psd_excluding(x, center, guard=2.0, seg=4.0):
    """Welch PSD (Hann, 50% overlap, mean) from the two pieces outside +-guard s of center."""
    c = int(round(center))
    pieces = [x[: c - int(guard * FS)], x[c + int(round(guard * FS)):]]
    est = [welch(p, fs=FS, nperseg=int(round(seg * FS))) for p in pieces]
    w = np.array([len(p) for p in pieces], float)
    return est[0][0], (w[0] * est[0][1] + w[1] * est[1][1]) / w.sum()


def highpass(x, f0=20.0, order=8):
    sos = butter(order, f0, btype="highpass", fs=FS, output="sos")
    return sosfiltfilt(sos, x, axis=-1)


class MatchedFilter:
    """Analytic-signal matched filter: |z|^2 is the phase-maximized SNR^2 per template."""

    def __init__(self, x, center, bank, band, psd_source=None, guard=2.0, seg=4.0):
        self.n = n = x.shape[-1]
        f = rfftfreq(n, 1.0 / FS)
        self.sel = np.flatnonzero((f >= band[0]) & (f <= band[1]))
        source = x if psd_source is None else psd_source
        self.psd = np.stack([np.interp(f[self.sel], *psd_excluding(s, center, guard, seg)) for s in source])
        shapes = np.stack([waveform(s, n) for s in bank])
        self.h = rfft(shapes, axis=-1)[:, self.sel] / FS
        df = FS / n
        self.sigma = np.sqrt(4.0 * df * np.sum(np.abs(self.h[None]) ** 2 / self.psd[:, None, :], axis=-1))

    def exclude(self, masks):
        """Give zero weight to masked in-band bins (e.g. notched lines) and renormalize."""
        for d, mask in enumerate(masks):
            self.psd[d, mask[self.sel]] = np.inf
        df = FS / self.n
        self.sigma = np.sqrt(4.0 * df * np.sum(np.abs(self.h[None]) ** 2 / self.psd[:, None, :], axis=-1))

    def snr(self, series):
        """Complex SNR time series, shape (detector, template, time)."""
        spec = rfft(series, axis=-1)[:, self.sel] / FS
        out = np.empty((2, self.h.shape[0], self.n), complex)
        for d in range(2):
            full = np.zeros((self.h.shape[0], self.n), complex)
            full[:, self.sel] = spec[d][None] * np.conj(self.h) / self.psd[d][None] / self.sigma[d][:, None]
            out[d] = ifft(full, axis=-1) * (4.0 * FS)
        return out


SEARCH = np.arange(-round(0.026 * FS), round(0.026 * FS) + 1, 3)
LAGS = np.rint(FS * np.array([-0.010, -0.005, 0.0, 0.005, 0.010])).astype(int)


def statistic(zh, zl, delays, anchor_h, anchor_l):
    """max over template, shared arrival offset and L1 lag of |zH|^2 + |zL|^2.

    zh, zl: arrays (template, time) of complex SNR; anchors are sample indices.
    """
    best = -np.inf
    for j, dly in enumerate(delays):
        ih = anchor_h + dly + SEARCH
        ph = np.abs(zh[j, ih]) ** 2
        il = anchor_l + dly + SEARCH[:, None] + LAGS[None, :]
        pl = np.abs(zl[j, il]) ** 2
        best = max(best, float(np.max(ph[:, None] + pl)))
    return best


def window_power(z, delays, anchor):
    """Per-template |z|^2 on the anchor's search footprint (offsets x lags superset)."""
    lo = SEARCH.min() + LAGS.min()
    hi = SEARCH.max() + LAGS.max()
    idx = np.arange(lo, hi + 1)
    return np.stack([np.abs(z[j, anchor + d + idx]) ** 2 for j, d in enumerate(delays)]), lo


def pair_stat(ph, pl, lo):
    """Statistic from precomputed footprints ph (H at its anchor) and pl (L at its anchor)."""
    s = SEARCH - lo
    a = ph[:, s]                                     # template x search
    b = pl[:, s[:, None] + LAGS[None, :]]            # template x search x lag
    return float(np.max(a[:, :, None] + b))
