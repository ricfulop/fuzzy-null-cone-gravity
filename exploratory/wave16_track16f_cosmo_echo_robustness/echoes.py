"""H1/L1 phase-maximized ringdown trains and a controlled historical replay."""
from dataclasses import asdict, dataclass
from itertools import product
import json

import h5py
import numpy as np
from scipy.fft import ifft, rfft, rfftfreq
from scipy.signal import welch
from scipy.signal.windows import tukey
from scipy.stats import beta

from common import HERE, checked, save, sha

FS = 4096
MS = 4.925490947641267e-6
PLANCK_M = 1.616255e-35
SOLAR_M = 1476.6250385
EVENTS = {"GW150914": .69, "GW190519_153544": .79}


@dataclass(frozen=True)
class Template:
    delay: float
    frequency: float
    tau: float
    decay: float


def remnant_template(mass, z, spin, echo_decay):
    """Equatorial proper Planck distance and co-rotating photon-orbit barrier."""
    q = np.sqrt(1 - spin**2)
    rp, rm = 1 + q, 1 - q
    ell = PLANCK_M / (SOLAR_M * mass)
    dx = (rp - rm) * (ell / (2 * rp))**2
    barrier = 2 * (1 + np.cos(2 * np.arccos(-spin)/3)) - rp
    def rstar(dr):
        return rp + dr + 2 * (rp*np.log(dr/2) - rm*np.log((rp-rm+dr)/2))/(rp-rm)
    time = mass * (1 + z) * MS
    delay = 2 * time * (rstar(barrier) - rstar(dx))
    hz = (1.5251 - 1.1568 * (1-spin)**.1292) / (2*np.pi*time)
    quality = .7 + 1.4187*(1-spin)**(-.499)
    return Template(float(delay), float(hz), float(quality/(np.pi*hz)), echo_decay)


def template_wave(spec, n):
    """Three causal damped echoes with a smooth 0.9 ms turn-on."""
    t = np.arange(n)/FS
    h = np.zeros(n, complex)
    for i in range(3 if spec.decay else 1):
        u = t - round(i*spec.delay*FS)/FS
        mask = (u >= 0) & (u < 9*spec.tau)
        v = u[mask]
        h[mask] += spec.decay**i * np.exp((-1/spec.tau + 2j*np.pi*spec.frequency)*v) * np.tanh(v/.0009)**2
    return h


def load(name):
    meta, = json.loads(checked(f"gwosc_{name}_meta").read_text())["events"].values()
    arrays = []
    centers = []
    for det in ("H1","L1"):
        with h5py.File(checked(f"gwosc_{name}_{det}_hdf5"), "r") as source:
            dataset = source["strain/Strain"]
            names = source["quality/simple/DQShortnames"][:].astype(str).tolist()
            status = source["quality/simple/DQmask"][:]
            if dataset.attrs["Xspacing"] != 1 / FS or not np.all(status & (1 << names.index("DATA"))):
                raise ValueError("Expected finite 4 kHz H1/L1 DATA")
            starts = float(dataset.attrs["Xstart"])
            centers.append((meta["GPS"]-starts)*FS)
            arrays.append(dataset[:].astype(float))
    xs = np.stack(arrays)
    if not np.all(np.isfinite(xs)) or abs(centers[0] - centers[1]) > 1e-3:
        raise ValueError("Strain sampling grids do not match")
    return meta, xs, centers[0]


def frequency_psd(x, merger, duration=4., convention="audit"):
    if convention == "gate14":
        crop, post, equal = (1.,4.,True)
    elif convention == "audit":
        crop, post, equal = (0.,2.,False)
    else:
        crop, post, equal = convention
    left, right = int(crop*FS), len(x)-int(crop*FS)
    c = int(merger) if crop else round(merger)
    pieces = (x[left:c-2*FS], x[c+round(post*FS):right])
    weights = [1.,1.] if equal else list(map(len,pieces))
    estimates = [welch(piece, fs=FS, nperseg=round(duration*FS)) for piece in pieces]
    return estimates[0][0], np.average([p for _,p in estimates], axis=0, weights=weights)


class Filter:
    def __init__(self, xs, center, real_bank, band, duration=4., taper=.08,
                 gate=False, convention="audit"):
        self.n = n = xs.shape[-1]
        self.taper = tukey(n, taper)
        self.gate = np.ones(n)
        if gate:
            t = abs(np.arange(n) / FS - center / FS)
            self.gate = np.sin(.5 * np.pi * np.clip((t-.12)/.12, 0., 1.))**2
        f = rfftfreq(n, 1/FS)
        self.index = np.flatnonzero((f >= band[0]) & (f <= band[1]))
        backgrounds = [frequency_psd(x, center, duration, convention) for x in xs]
        self.psd = np.stack([np.interp(f[self.index], freq, value) for freq,value in backgrounds])
        self.h = rfft(real_bank, axis=-1)[:,self.index] / FS
        self.norm = np.sqrt(4 * np.sum(abs(self.h)**2 / self.psd[:,None,:], axis=-1)/(n/FS))
        self.z = self.apply(xs * self.taper * self.gate)

    def apply(self, xs):
        d = rfft(xs, axis=-1)[:,self.index] / FS
        return self.response(d)

    def response(self, signal_spectra):
        out = np.empty((2,len(self.h),self.n), complex)
        for det in range(2):
            fft_series = np.zeros((len(self.h),self.n), complex)
            fft_series[:,self.index] = (signal_spectra[det] * self.h.conj() /
                                       self.psd[det] / self.norm[det,:,None])
            out[det] = ifft(fft_series, axis=-1) * (4 * FS)
        return out


def p_rank(bg, value):
    count = int(np.count_nonzero(bg >= value))
    return {"exceedances": count, "trials": len(bg), "p_rank": (1+count)/(1+len(bg))}


def legacy():
    name = "GW190519_153544"
    path = HERE / "historical/GW190519_template.csv"
    assert sha(path) == "331692e3d7e6462d294b6ddc47c0bcf062cb853e074bda4ae5c935fe0424b0c0"
    tm, amplitude, _ = np.loadtxt(path, delimiter=",", unpack=True)
    meta, xs, c = load(name)
    fs = FS
    n = len(xs[0])
    time = meta["final_mass_source"]*(1+meta["redshift"])*MS
    x = (np.arange(n) - n//2)/fs
    signal = np.roll(np.interp(x, tm*time, amplitude, left=0., right=0.), -n//2)
    delay, freq = .7304573918409061, 133.30264832830463
    width = int(np.ceil((max(.05,.12*delay)+.011)*fs))
    offsets = np.arange(-width,width+1)
    off = np.r_[np.arange(-12.,-2.,.25),np.arange(4.,12.,.25)]
    rows = []
    for convention, nper, taper, rounding in product(("audit", "gate14"), (2.,4.), (.08,.10), ("via_center", "direct")):
        mf = Filter(xs, c, signal[None,:], (.55*freq, 1.6*freq), nper, taper, convention=convention)
        zsq = np.sum(abs(mf.z[:,0])**2,axis=0)
        c0 = round(c + delay*fs)
        shifts = c0 + np.rint(off*fs).astype(int) if rounding == "via_center" else np.rint(c+(delay+off)*fs).astype(int)
        bg = np.max(zsq[shifts[:,None] + offsets], axis=1)
        on = float(np.max(zsq[c0+offsets]))
        rows.append({"psd_pieces": convention,"segment_s":nper,"tukey_alpha":taper,"rounding":rounding,
                     "on": on,"bg95":float(np.quantile(bg,.95,method="higher")),**p_rank(bg,on)})
    decomposition = []
    for nper,crop,post,equal in product((2.,4.),(0.,1.),(2.,4.),(False,True)):
        mf = Filter(xs,c,signal[None,:],(.55*freq,1.6*freq),nper,.08,convention=(crop,post,equal))
        zsq = np.sum(abs(mf.z[:,0])**2,axis=0)
        c0 = round(c + delay*fs)
        shifts = c0 + np.rint(off*fs).astype(int)
        bg = np.max(zsq[shifts[:,None]+offsets],axis=1)
        on = float(np.max(zsq[c0+offsets]))
        decomposition.append({"segment_s":nper,"edge_crop_s":crop,"postguard_s":post,
                              "equal_weight":equal,"on":on,**p_rank(bg,on)})
    return rows,decomposition


def bank_stat(z_h, z_l, delays, lag, centers_h, centers_l, phase_response=None):
    """One identical maximization for zero lag, slides and injections."""
    search = np.arange(-round(.026*FS), round(.026*FS)+1, 3)
    h_idx = delays[None,:,None] + centers_h[:,None,None] + search
    l_idx = delays[None,:,None,None] + centers_l[:,None,None,None] + search[:,None] + lag
    bank = np.arange(len(delays))
    h = z_h[bank[:,None],h_idx]
    l = z_l[bank[:,None,None],l_idx]
    if phase_response is not None:
        response, injection, anchor = phase_response
        h = h + response[0,bank[:,None],h_idx-injection[0]+anchor]
        l = l + response[1,bank[:,None,None],l_idx-injection[1]+anchor]
    scores = abs(h[...,None])**2 + abs(l)**2
    best = scores.reshape(len(centers_h),-1).argmax(axis=1)
    row = np.arange(len(centers_h))
    scores = scores.reshape(len(row),-1)[row,best]
    j, t, _ = np.unravel_index(best,(len(delays),len(search),len(lag)))
    return scores, h_idx[row,j,t]


def binomial_interval(k,n):
    lo = float(beta.ppf(.025,k,n-k+1)) if k else 0.
    hi = float(beta.ppf(.975,k+1,n-k)) if k < n else 1.
    return [lo,hi]


def results(name):
    meta, xs, t0 = load(name)
    center = round(t0)
    n = len(xs[0])
    mass, z, spin = [meta["final_mass_source"],meta["redshift"],EVENTS[name]]
    specs = [remnant_template(mass*m,z,spin+s,decay) for m,s,decay in product(
        (.88,1.,1.12),(-.07,0.,.07),(0.,.55))]
    shapes = np.array([template_wave(s,n) for s in specs])
    fmin, fmax = [fun(s.frequency for s in specs) for fun in (min,max)]
    delays = np.rint(np.array([s.delay for s in specs])*FS).astype(int)
    lag = np.rint(FS*np.array([-.010,-.005,0,.005,.010])).astype(int)
    mf = Filter(xs,t0,shapes.real,(max(25.,.55*fmin),min(650.,1.65*fmax)),gate=True)
    ungated = Filter(xs,t0,shapes.real,(max(25.,.55*fmin),min(650.,1.65*fmax)),gate=False)
    fit = lambda f,h,l,inj=None: bank_stat(*f.z,delays,lag,np.atleast_1d(h),np.atleast_1d(l),inj)
    on = float(fit(mf,center,center)[0][0])
    on_raw = float(fit(ungated,center,center)[0][0])
    rng = np.random.default_rng(160015)
    offsets = np.rint(FS*np.r_[np.arange(-12,-3,.125),np.arange(3,11,.125)]).astype(int)
    centers_h, centers_l = map(np.ravel,np.meshgrid(center+offsets,center+offsets))
    valid = abs(centers_h-centers_l) >= 2*FS
    indices = rng.choice(np.flatnonzero(valid),4096,replace=False)
    h, l = centers_h[indices],centers_l[indices]
    slides = np.concatenate([fit(mf,hh,ll)[0] for hh,ll in zip(np.array_split(h,64),np.array_split(l,64),strict=True)])
    coincident_times = center+offsets[::4]
    coin, _ = fit(mf,coincident_times,coincident_times)
    near_offsets = np.rint(FS*np.r_[np.arange(-1.65,-1.,.1),np.arange(1.8,2.4,.1)]).astype(int)
    near, _ = fit(mf,center+near_offsets,center+near_offsets)
    leave_out = []
    # Each deletion drops a whole one-second anchor interval from one stream.
    # This is a dependence diagnostic, rather than a confidence interval.
    for stream in (h,l):
        block = (stream-center)//FS
        for key in np.unique(block):
            leave_out.append(p_rank(slides[block!=key],on)["p_rank"])
    cut = float(np.quantile(slides,.95,method="higher"))
    anchor = int(delays.max()-delays.min()+round(.20*FS))
    crop = np.arange(-anchor,anchor+1) % n
    levels = (3.,5.,8.,12.)
    results_on = {rho: [] for rho in levels}
    results_off = {rho: [] for rho in levels}
    for j, shape in enumerate(shapes):
        unit_a = rfft(shape.real)[mf.index]/FS
        unit_b = -rfft(shape.imag)[mf.index]/FS
        response_a = mf.response(np.broadcast_to(unit_a,(2,len(unit_a))))[:,:,crop]
        response_b = mf.response(np.broadcast_to(unit_b,(2,len(unit_b))))[:,:,crop]
        for rho in levels:
            for trial in range(4):
                phase = rng.uniform(0,2*np.pi)
                a,b = np.cos(phase), np.sin(phase)
                spectrum = a*unit_a+b*unit_b
                corr = 4*np.sum(abs(spectrum)**2/mf.psd,axis=1)/(n/FS)
                # These pulses land in the flat parts of both the gate and the taper.
                response = (a*response_a+b*response_b)*(rho/np.sqrt(2*corr[:,None,None]))
                jitter = rng.integers(-round(.012*FS),round(.012*FS)+1)
                delay = int(rng.choice(lag))
                primary = center+delays[j]+jitter
                noise = int(rng.choice(coincident_times))
                shifted = noise-center
                on_score, on_time = fit(mf,center,center,(response,(primary,primary+delay),anchor))
                off_score, off_time = fit(mf,noise,noise,(response,(primary+shifted,primary+delay+shifted),anchor))
                tol = round(.025*FS)
                results_on[rho].append(bool(on_score[0]>=cut and abs(on_time[0]-primary)<=tol))
                results_off[rho].append(bool(off_score[0]>=cut and abs(off_time[0]-primary-shifted)<=tol))
    efficiencies = []
    for rho in levels:
        k = sum(results_on[rho])
        count = len(results_on[rho])
        efficiencies.append({"rho_injected":rho,"n":count,"on_recovered":k,
                             "on_fraction":k/count,"binomial_phase_draw_95":binomial_interval(k,count),
                             "off_recovered":sum(results_off[rho]),"off_fraction":np.mean(results_off[rho])})
    return {"GPS":meta["GPS"],"mass_source_msun":mass,"redshift":z,"spin_benchmark":spin,
            "bank":[asdict(s) for s in specs],"lag_grid_samples":lag.tolist(),"on_stat":on,"on_stat_ungated":on_raw,
            "slide_threshold95":cut,"slide_rank":p_rank(slides,on),"slide_p_leave_1sec_block_range":[min(leave_out),max(leave_out)],
            "coincident_rank":p_rank(coin,on),
            "near_control_stats":near.tolist(),"near_control_offsets_s":(near_offsets/FS).tolist(),
            "near_control_above_slide_95":int((near >= cut).sum()),"injections":sum(x["n"] for x in efficiencies),
            "efficiencies":efficiencies,"unique_H_anchors":len(np.unique(h)),"unique_L_anchors":len(np.unique(l)),
            "background_trials":slides.tolist(),"coincident_trials":coin.tolist()}


def main():
    historic, decomposition = legacy()
    save("echo_results.json",{"historical_factorial":historic,"historical_psd_decomposition":decomposition,"events":{}})
    for name in EVENTS:
        print("Calibrating",name,flush=True)
        data = results(name)
        result = json.loads((HERE/"echo_results.json").read_text())
        result["events"][name] = data
        save("echo_results.json", result)
        print(name,data["slide_rank"],data["coincident_rank"],"injections",data["injections"],flush=True)


if __name__ == "__main__":
    main()
