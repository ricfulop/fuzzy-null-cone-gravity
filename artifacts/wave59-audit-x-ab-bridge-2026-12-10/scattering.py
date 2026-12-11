"""Independent finite dispersive phase, FFT controls and Smith derivatives."""
import json
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.special import gammaln, rgamma, j0, k0, roots_legendre
from scipy.optimize import brentq

from geometry import AREAS, slope

MASS = 0.01943270798886
G = 1/(8*np.pi)
X = np.array([[0, 1], [1, 0]])
BUMP_NODES, BUMP_WEIGHTS = roots_legendre(256)


def bump(z):
    x = np.clip(1-z*z, 0, None)
    out = np.zeros_like(x)
    np.exp(np.divide(-1, x, out=np.full_like(x, -np.inf), where=x>1e-16), out=out)
    return out


BUMP_NORM = .75*(BUMP_WEIGHTS @ bump(BUMP_NODES))


def spectral(s, q, sharp=False):
    s = np.atleast_1d(s).astype(float)
    n = np.arange(1, int(np.floor(max(s)))+1)
    ratio = s[:, None]/n
    use = (ratio>=1)&(ratio<2.5)&(s[:,None]>q)
    i, j = np.nonzero(use)
    e = n[j]*np.minimum(q/s[i], 1-q/s[i])
    w = n[j]-e
    # Gamma reflection eliminates the oscillatory trigonometric factor.
    gamma_ratio = np.exp(gammaln(w)-gammaln(n[j]))*rgamma(1-e)
    density = 2/3 if sharp else bump((ratio[i,j]-1.75)/.75)/BUMP_NORM
    weighted = density*e*w*gamma_ratio**2/n[j]**3
    total = np.bincount(i, weighted, minlength=len(s))
    return np.pi*s**4*total/(q*(s-q))


def finite_phase():
    cut = 1600
    gl_x, gl_w = roots_legendre(12)
    angle_x, angle_w = roots_legendre(18)
    cache = {}

    def angular(cap):
        if cap not in cache:
            qlo, qhi = np.sqrt(cap)*np.array([1e-4,1-1e-4])
            q = (qlo+qhi)/2+(qhi-qlo)/2*angle_x
            weights = (qhi-qlo)/2*angle_w*q*np.exp(1-1/(1-q*q/cap))
            entries = []
            for transfer in q*q:
                start = 1-transfer/2
                end = np.r_[np.arange(start,4,.25), np.arange(4,16), 16*1.25**np.arange(21),cut]
                end = sorted(set(v for v in end if v<=cut))
                lo, hi = np.asarray(end[:-1]), np.asarray(end[1:])
                ds = ((lo+hi)[:,None]/2 + (hi-lo)[:,None]/2*gl_x).ravel()
                wg = ((hi-lo)[:,None]/2*gl_w).ravel()
                entries.append((transfer, start, ds, wg*spectral(ds+transfer/2,transfer)))
            cache[cap] = q, weights, entries
        return cache[cap]

    def phase(alpha, b):
        q, w, table = angular(min(alpha/2,2))
        uv = []
        for transfer, start, ds, weighted_density in table:
            nu = alpha-transfer/2
            base = 2*nu**2/(ds*(ds+nu))
            if nu <= start:
                uv.append(np.sum(weighted_density*base/(ds-nu))/np.pi)
            else:
                im = spectral(alpha,transfer)[0]
                # The subtraction uses the same integration nodes without dividing through a pole.
                end = np.r_[np.arange(start,4,.25), np.arange(4,16), 16*1.25**np.arange(21),cut]
                end = sorted(set(v for v in end if v<=cut))
                wg = (np.diff(end)[:,None]/2*gl_w).ravel()
                frac = (weighted_density*base-wg*im)/(ds-nu)
                pv = np.sum(frac)+im*np.log((cut-nu)/(nu-start))
                uv.append(pv/np.pi+1j*im)
        s = MASS*MASS*alpha
        ir = G*s*k0(1e-6*b*MASS) + G**2*s/(np.pi*(b*b+MASS**-2))
        ultraviolet = MASS**4/(128*np.pi**2*alpha)*(j0(b[:,None]*MASS*q)@(w*np.array(uv)))
        return ir, ultraviolet

    all_rows = []
    for alpha in (.1,.5,1.,2.5,10.,32.,100.,np.sqrt(100000)):
        energy = MASS*np.sqrt(alpha)
        b = 2*G*energy*np.array([1,2,5,10])
        ir, uv = phase(alpha,b)
        derivs = []
        for h in (2e-4,1e-4):
            samples = []
            for sign in (-1,1):
                a = phase(alpha*(1+sign*h)**2,b)
                delta = a[0]+a[1]
                # Real-axis dilation has eigenphases 2 Re(delta) +/- arccos(exp(-2 Im(delta))).
                if np.min(delta.imag) < 0:
                    raise ValueError("negative unprojected absorption")
                samples.append(np.array([2*delta.real, np.arccos(np.exp(-2*delta.imag))]))
            derivs.append((samples[1]-samples[0])/(2*h*energy))
        common, mixing = (4*derivs[1]-derivs[0])/3
        for impact, aa, bb, cc, dd in zip((1,2,5,10),common,mixing,4*ir/energy,uv.imag):
            all_rows.append(dict(alpha=alpha,b_over_rs=impact,elastic=float(aa),
                                 full=float(aa-abs(bb)),ir_only=float(cc), absorption=float(dd)))
    return all_rows


def packet():
    t = np.arange(-2048,2048)/32
    w = 2*np.pi*np.fft.fftfreq(len(t),d=1/32)
    incoming = bump((t-2)/2)
    incoming /= np.linalg.norm(incoming)/np.sqrt(32)
    spectrum = np.fft.fft(np.roll(incoming,2048))
    a = np.abs(w)
    smooth = np.e*bump(np.maximum(0,(a-2)/6))
    u_half = np.sqrt(1-1/(1+np.log(2)))
    same_half = np.e*bump(np.maximum(0,(a-1.4)/((3.5-1.4)/u_half)))
    matched_l2 = brentq(lambda cutoff: np.sum((np.e*bump(a/cutoff))**2)-np.sum(a<=3.5),
                        3.5,15)
    profiles = {}
    for name, window in {
        "identity": np.ones_like(w),
        "sharp": a <= 3.5,
        "smooth_target": smooth,
        "smooth_same_half_amplitude": same_half,
        "smooth_same_l2_bandwidth": np.e*bump(a/matched_l2),
    }.items():
        for tau in [1.5, 0]:
            out = np.fft.fftshift(np.fft.ifft(spectrum*np.exp(-1j*w*tau)*window))
            label = name if tau else name+"_zero_delay"
            profiles[label] = dict(negative_weight=float(np.sum(abs(out[t<-.5])**2)/32),
                                   total_weight=float(np.sum(abs(out)**2)/32),
                                   profile=abs(out[(t>=-6)&(t<=8)][::4]).tolist())
    return dict(t=t[(t>=-6)&(t<=8)][::4].tolist(),
                smooth_target_half_amplitude=2+6*u_half,
                sharp_half_amplitude=3.5, profiles=profiles)


def track2a():
    a = np.diag([0, 1])
    rows = {}
    for dark in (.35,-4.2):
        d = np.diag([.25,dark])
        d3 = np.diag(np.exp(3j*np.diag(d)))
        s = d3 @ (np.cos(.55)*np.eye(2)+1j*np.sin(.55)*X) @ d3
        q = s.conj().T@d@s+d
        q = (q+q.conj().T)/2
        if dark > 0:
            shift = s.conj().T@X@s-X
            rows["moving"] = [dict(rate=r, elastic=float((q+r*shift)[0,0].real),
                                   full=float(np.linalg.eigvalsh(q+r*shift)[0]))
                              for r in (.5,2,6,14,40,80)]
        gamma = .5 if dark > 0 else 1.5
        ws = q+(4/gamma)*(s.conj().T@a@s)
        rows["static" if dark>0 else "signed"] = dict(
            elastic=float(ws[0,0].real), full=float(np.linalg.eigvalsh(ws)[0]))
    # Static rephasing is an exact basis change when states and detector co-transform.
    phase = np.diag(np.exp(1j*np.array([.4,-.9])))
    elastic = np.diag([1.,0.])
    sample = np.array([np.sqrt(.65),1j*np.sqrt(.35)])
    rotation = (np.cos(.51)*np.eye(2)+1j*np.sin(.51)*X)@phase
    detected = s@sample
    moved = (rotation@s@rotation.conj().T)@(rotation@sample)
    probability = np.vdot(detected,elastic@detected).real
    co_transformed = np.vdot(moved,(rotation@elastic@rotation.conj().T)@moved).real
    fixed_detector = np.vdot(moved,elastic@moved).real
    rows["basis"] = dict(co_transformed_difference=float(abs(probability-co_transformed)),
                         fixed_detector_difference=float(abs(probability-fixed_detector)))
    return rows


def boost_sensitivity(eps):
    m = mp.mpf(str(MASS))
    grav = 1/(8*mp.pi)
    e = m*mp.sqrt(10)
    b = 4*grav*e
    phi = grav*e**2*mp.besselk(0,mp.mpf('1e-6')*b*m)+grav**2*e**2/(mp.pi*(b**2+1/m**2))

    def eigen(frac):
        mix = mp.acos(mp.exp(-2*mp.mpf('.001')*frac))
        return [mp.exp(mp.j*(2*phi*frac+sign*mix)) for sign in (-1,1)]

    s1 = eigen(1)
    s2 = eigen(1+mp.tanh(mp.mpf(eps)/4))
    return float(mp.norm([a-b for a,b in zip(s1,s2)])/mp.norm([a-1 for a in s1]))


def run(geometry):
    energies = np.arange(48,128.001,.25)
    slopes = {}
    for name in ("smooth","sharp"):
        density = spectral(energies,.25,name=="sharp")
        slopes[name] = (np.diff(np.log(density))/np.diff(np.log(energies))).tolist()
    regge = float(np.log2(spectral([64,128],.25)[1]/spectral([64,128],.25)[0]))
    forward_slope = float(np.log2(spectral([64,128],1e-6)[1]/spectral([64,128],1e-6)[0]))
    packet_data = packet()
    smooth_rows = finite_phase()
    # Half-plane counterexample: exp(-i tau E) has unit boundary modulus and grows in Im(E)>0.
    # The signed generator of the moving clock also has reciprocal eigenvalues off axis.
    counterexample = dict(entire_advance_real_modulus=1.0, entire_advance_uhp_modulus=float(np.exp(1.5)),
                          moving_rotation_uhp_singular_values=[float(np.exp(8)),float(np.exp(-8))])
    w = np.array([1.005,1.01,1.02,1.05,2.45,2.48,2.49,2.495])
    e = np.sqrt(w)
    sharp_exact = .5-e/1.5*(1/(2.5-w)+1/(w-1))
    def log_phase(x):
        return np.log((2.5-x*x)/(x*x-1))/1.5
    sharp_finite = .5+.5*(log_phase(e+1e-4)-log_phase(e-1e-4))/(2e-4)
    track = track2a()
    eps = [row["norm"] for row in geometry["grid"] if row["K"]==512]
    lv = [boost_sensitivity(value) for value in eps]
    horizon = [float(abs((z:=mp.sqrt(4*mp.pi/area))*mp.besselk(1,z)-1)) for area in AREAS]
    return dict(metrics=dict(ir_slope=slope(AREAS,lv),ir_undressed=boost_sensitivity(geometry["undressed_raw"]),
                             regge=regge,smooth_ews=min(row["full"] for row in smooth_rows),
                             sharp_ews=float(min(sharp_finite)),
                             smooth_precursor=packet_data["profiles"]["smooth_target"]["negative_weight"],
                             sharp_precursor=packet_data["profiles"]["sharp"]["negative_weight"],
                             moving_ews=min(row["elastic"] for row in track["moving"])),
                ir_rows=dict(areas=AREAS, boost_lv=lv, deflection=horizon),
                threshold_ews_exact=sharp_exact.tolist(), threshold_ews_fd=sharp_finite.tolist(),
                min_ews_ir_only=min(row["ir_only"] for row in smooth_rows), smooth_ews_grid=smooth_rows,
                track2a=track, forward_slope=forward_slope, regge_grid=((energies[:-1]+energies[1:])/2).tolist(),
                slope_curves=slopes, packets=packet_data, analytic_counterexample=counterexample)


if __name__ == "__main__":
    out=Path(__file__).with_name("results")
    geo=json.loads((out/"geometry.json").read_bytes())
    (out/"scattering.json").write_text(json.dumps(run(geo),indent=2,sort_keys=True,allow_nan=False)+"\n")
