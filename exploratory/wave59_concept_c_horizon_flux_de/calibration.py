"""Wave 58 pinned SN readers and acoustic calibration conventions."""
from functools import lru_cache
import gzip
from pathlib import Path

import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.special import roots_legendre

ROOT = Path(__file__).resolve().parent
C = 299792.458
OG = 2.4728e-5
ORH2 = OG * (1+.2271*3.044)
NUH2 = .06/93.14
XCMB, WCMB = roots_legendre(80)
MEANCMB = np.array([.01041, .02223, .14208])
LCMB = cholesky(1e-9*np.array([[.006621,.12444,-1.1929],
                              [.12444,21.344,-94.001],[-1.1929,-94.001,1488.4]]), lower=True)

@lru_cache
def supernova(sample):
    if sample == "DESY5":
        folder, datafile, covfile = sample, "DES-SN5YR_HD.csv", "covsys_000.txt"
        data = np.genfromtxt(ROOT/"inputs"/folder/(datafile+".gz"), delimiter=",", names=True,
                             usecols=("zHD", "zHEL", "MU", "MUERR_FINAL"))
        z, hel, mag, stat = (data[n] for n in data.dtype.names)
        mask = np.ones(len(z), dtype=bool)
    elif sample == "PantheonPlus":
        folder, datafile, covfile = sample, "Pantheon+SH0ES.dat", "Pantheon+SH0ES_STAT+SYS.cov"
        data = np.genfromtxt(ROOT/"inputs"/folder/(datafile+".gz"), names=True,
                             usecols=("zHD", "zHEL", "m_b_corr"))
        z, hel, mag = (data[n] for n in data.dtype.names)
        stat, mask = np.zeros(len(z)), z > .01
    elif sample == "Union3":
        folder, datafile, covfile = "Union3", "lcparam_full.txt", "mag_covmat.txt"
        z, hel, mag, stat = np.loadtxt(ROOT/"inputs"/folder/(datafile+".gz"),
                                      usecols=(1,2,4,5), unpack=True)
        mask = np.ones(len(z), dtype=bool)
    else:
        raise ValueError("unknown supernova release")
    with gzip.open(ROOT/"inputs"/folder/(covfile+".gz"), "rt") as f:
        size = int(f.readline())
        cov = np.fromstring(f.read(), sep=" ").reshape(size, size)
    if size != len(z) or np.max(abs(cov-cov.T)) >= 4e-8:
        raise ValueError("invalid supernova covariance")
    cov = (cov+cov.T)/2
    cov.flat[::size+1] += stat**2
    lower = cholesky(cov[np.ix_(mask, mask)], lower=True)
    whitened_one = solve_triangular(lower, np.ones(mask.sum()), lower=True, check_finite=False)
    return z[mask], hel[mask], mag[mask], lower, whitened_one/np.linalg.norm(whitened_one)




def integrate(fn, lo, hi):
    y = (XCMB+1)*(hi-lo)/2 + lo
    return (hi-lo)/2 * (WCMB @ fn(y))


def epochs(wb, wm):
    g1 = .0783*wb**(-.238)/(1+39.5*wb**.763)
    g2 = .560/(1+21.1*wb**1.81)
    zs = 1048*(1+.00124*wb**(-.738))*(1+g1*wm**g2)
    b1 = .313*wm**(-.419)*(1+.607*wm**.674)
    b2 = .238*wm**.223
    zd = 1291*wm**.251/(1+.659*wm**.828)*(1+b1*wb**b2)*(1059.94/1020.716)
    return zs, zd


def calibration_values(h2, wm, wb):
    zs, zd = epochs(wb, wm)
    baryon = 3*wb/(4*OG)

    def sound(z, subtract_neutrino):
        def integrand(a):
            zz = 1/a-1
            early = h2(zz)
            if subtract_neutrino:
                standard = wm/a**3+ORH2/a**4
                early = early*(1-NUH2/a**3/standard)
            return 1/(a*a*np.sqrt(early*3*(1+baryon*a)))
        return integrate(integrand, 0., 1/(1+z))

    # Exact same drag-vs-recombination neutrino bookkeeping as the
    # PR 146 calibration branch. Its approximations are documented.
    rd = (C/100)*sound(zd, True)
    dm = integrate(lambda x: np.exp(x)/np.sqrt(h2(np.expm1(x))), 0., np.log1p(zs))
    theta = sound(zs, False)/dm
    prior = solve_triangular(LCMB, np.array([theta, wb, wm-NUH2])-MEANCMB, lower=True)
    return rd, prior
