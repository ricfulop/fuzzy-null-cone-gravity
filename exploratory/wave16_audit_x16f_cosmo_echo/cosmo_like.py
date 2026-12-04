"""Independent spectral-CMB + DESI DR2 BAO + SN likelihood wrapper for the X16F audit.

Written from the public data formats; no Track 16F code is imported. Choices that differ from
16F on purpose (to make the reproduction independent):
  * plik-lite read from Cobaya's native distribution (byte-identical data, independent copy);
  * SimAll low-l EE: piecewise-linear interpolation of the tabulated log-likelihood;
  * nonphantom CPL fitted in hinge coordinates (w0 = -1 + s, wa = -s + t, s, t >= 0);
  * scipy least_squares (trust-region reflective) with forward-difference Jacobians.
All likelihood pieces are whitened residual vectors so chi2 = |r|^2.
"""
import csv
from io import BytesIO
from zipfile import ZipFile

import camb
import numpy as np
from scipy.linalg import cho_factor, solve_triangular

from audit_common import pinned

C_KMS = 299792.458
NUIS = ("ombh2", "omch2", "theta100", "tau", "logA", "ns", "A_planck")
NUIS_CENTER = np.array([0.02240, 0.1195, 1.04100, 0.0560, 3.045, 0.968, 1.0])
NUIS_STEP = np.array([0.00004, 0.0004, 0.00008, 0.002, 0.004, 0.0015, 0.0005])
NUIS_BOUNDS = (np.array([0.019, 0.09, 1.030, 0.02, 2.8, 0.90, 0.98]),
               np.array([0.026, 0.15, 1.050, 0.11, 3.3, 1.03, 1.02]))


class Whitened:
    """Gaussian block with Cholesky whitening: r = L^-1 (model - data)."""

    def __init__(self, data, cov):
        self.data = np.asarray(data, float)
        self.L = np.linalg.cholesky(0.5 * (cov + cov.T))

    def __call__(self, model):
        return solve_triangular(self.L, np.asarray(model) - self.data, lower=True)


class PlikLite:
    def __init__(self):
        with ZipFile(pinned("plik_lite_cobaya")) as z:
            blmin = np.loadtxt(BytesIO(z.read("blmin.dat"))).astype(int)
            blmax = np.loadtxt(BytesIO(z.read("blmax.dat"))).astype(int)
            weight = np.loadtxt(BytesIO(z.read("bweight.dat")))
            cl = np.loadtxt(BytesIO(z.read("cl_cmb_plik_v22.dat")))
            raw = z.read("c_matrix_plik_v22.dat")
        # Fortran unformatted record: 4-byte header, 613*613 float64, 4-byte trailer.
        n = 613
        if len(raw) != 8 * n * n + 8:
            raise ValueError("unexpected plik-lite covariance size")
        m = np.frombuffer(raw[4:-4], dtype="<f8").reshape(n, n)
        cov = np.tril(m) + np.tril(m, -1).T  # stored as one triangle
        self.nbins = {"TT": 215, "TE": 199, "EE": 199}
        self.lmax = 2508
        # binning matrices acting on C_l for l = 0..lmax; plik-lite bins start at l = 30
        def bmat(nb):
            b = np.zeros((nb, self.lmax + 1))
            for i in range(nb):
                ls = np.arange(blmin[i], blmax[i] + 1) + 30
                b[i, ls] = weight[blmin[i]:blmax[i] + 1]
            return b
        self.B_tt, self.B_pol = bmat(215), bmat(199)
        self.data = cl[:, 1]
        self.full = Whitened(self.data, cov)
        self.tt = Whitened(self.data[:215], cov[:215, :215])

    def residual(self, dl, calib, which="TTTEEE"):
        """dl: (lmax+1, 4) D_l in muK^2 with columns TT, EE, BB, TE (CAMB order)."""
        ell = np.arange(self.lmax + 1)
        fac = np.zeros(self.lmax + 1)
        fac[2:] = 2 * np.pi / (ell[2:] * (ell[2:] + 1.0))
        cl = dl[: self.lmax + 1] * fac[:, None] / calib ** 2
        tt = self.B_tt @ cl[:, 0]
        if which == "TT":
            return self.tt(tt)
        te = self.B_pol @ cl[:, 3]
        ee = self.B_pol @ cl[:, 1]
        return self.full(np.concatenate([tt, te, ee]))

    def check_reference(self, dl_ref):
        """-0.5 chi2 for the planck-lite-py reference spectrum (Planck 2015 best fit)."""
        r = self.residual(dl_ref, 1.0)
        rt = self.residual(dl_ref, 1.0, "TT")
        return -0.5 * float(r @ r), -0.5 * float(rt @ rt)


class LowTTBins:
    """Two Gaussian low-l TT bins (Prince & Dunkley 2019) from the planck-lite-py archive."""

    def __init__(self):
        root = "planck-lite-py-2c0d0f67e59ce781654cf62dd7fb10757b0e60be/data/"
        with ZipFile(pinned("plik_lite_prince")) as z:
            d = root + "planck2018_low_ell/"
            blmin = np.loadtxt(BytesIO(z.read(d + "blmin_low_ell.dat"))).astype(int)
            blmax = np.loadtxt(BytesIO(z.read(d + "blmax_low_ell.dat"))).astype(int)
            w = np.loadtxt(BytesIO(z.read(d + "bweight_low_ell.dat")))
            obs = np.loadtxt(BytesIO(z.read(d + "CTT_bin_low_ell_2018.dat")))
            self.ref = np.loadtxt(BytesIO(z.read(root + "Dl_planck2015fit.dat")))
        self.B = np.zeros((2, 31))
        for i in range(2):
            ls = np.arange(blmin[i], blmax[i] + 1) + 2
            self.B[i, ls] = w[blmin[i]:blmax[i] + 1]
        self.mean, self.sig = obs[:, 1], obs[:, 2]

    def residual(self, dl, calib):
        ell = np.arange(31)
        fac = np.zeros(31)
        fac[2:] = 2 * np.pi / (ell[2:] * (ell[2:] + 1.0))
        cl = dl[:31, 0] * fac / calib ** 2
        return (self.B @ cl - self.mean) / self.sig


class SimAllEE:
    """Planck 2018 SimAll low-l EE: tabulated log-likelihood per multipole l = 2..29 in D_l [muK^2]."""

    def __init__(self):
        with ZipFile(pinned("simall_lowE")) as z:
            table = np.loadtxt(BytesIO(z.read("prob_table.txt")))
        self.step = 1e-4
        self.grid = np.arange(table.shape[0]) * self.step
        self.dev = 2.0 * (table.max(axis=0) - table)          # deviance >= 0 per multipole
        self.mode = self.grid[np.argmax(table, axis=0)]

    def residual(self, dl, calib):
        x = dl[2:30, 1] / calib ** 2
        out = np.empty(28)
        for i in range(28):
            d = np.interp(x[i], self.grid, self.dev[:, i], left=np.nan, right=np.nan)
            out[i] = np.sign(x[i] - self.mode[i]) * np.sqrt(max(d, 0.0))
        return out


class BAO:
    def __init__(self):
        rows = [ln.split() for ln in pinned("desi_dr2_mean").read_text().splitlines() if ln and not ln.startswith("#")]
        self.z = np.array([float(r[0]) for r in rows])
        self.kind = [r[2] for r in rows]
        self.gauss = Whitened([float(r[1]) for r in rows], np.loadtxt(pinned("desi_dr2_cov")))

    def residual(self, res):
        dm = res.comoving_radial_distance(self.z)
        dh = C_KMS / res.hubble_parameter(self.z)
        rd = res.get_derived_params()["rdrag"]
        pred = []
        for i, k in enumerate(self.kind):
            if k == "DM_over_rs":
                pred.append(dm[i] / rd)
            elif k == "DH_over_rs":
                pred.append(dh[i] / rd)
            elif k == "DV_over_rs":
                pred.append((self.z[i] * dm[i] ** 2 * dh[i]) ** (1 / 3) / rd)
            else:
                raise ValueError(k)
        return self.gauss(np.array(pred))


class Supernovae:
    """SN Hubble diagram with the additive magnitude offset profiled analytically."""

    def __init__(self, name):
        if name == "DES-SN5YR":
            with pinned("desy5_hd").open() as fh:
                rows = list(csv.DictReader(fh))
            z = np.array([float(r["zHD"]) for r in rows])
            zhel = np.array([float(r["zHEL"]) for r in rows])
            mu = np.array([float(r["MU"]) for r in rows])
            err = np.array([float(r["MUERR_FINAL"]) for r in rows])
            raw = np.loadtxt(pinned("desy5_cov"))
            n = int(raw[0])
            cov = raw[1:].reshape(n, n) + np.diag(err ** 2)
        elif name == "Pantheon+":
            path = pinned("pantheon_dat")
            head = path.read_text().splitlines()[0].split()
            data = np.loadtxt(path, skiprows=1, usecols=[head.index(k) for k in ("zHD", "zHEL", "m_b_corr")])
            raw = np.loadtxt(pinned("pantheon_cov"))
            n = int(raw[0])
            cov = raw[1:].reshape(n, n)
            keep = data[:, 0] > 0.01
            z, zhel, mu = data[keep, 0], data[keep, 1], data[keep, 2]
            cov = cov[np.ix_(keep, keep)]
        else:
            raise ValueError(name)
        self.z, self.zhel = z, zhel
        self.gauss = Whitened(mu, cov)
        u = solve_triangular(self.gauss.L, np.ones(len(z)), lower=True)
        self.unit = u / np.linalg.norm(u)

    def residual(self, res):
        dl = (1.0 + self.zhel) * res.comoving_radial_distance(self.z)
        r = self.gauss(5.0 * np.log10(dl))
        return r - (r @ self.unit) * self.unit


def camb_params(nuis, de, alens=1.0, accuracy=1.0, lmax=2508):
    ombh2, omch2, th, tau, logA, ns, _ = nuis
    p = camb.CAMBparams()
    # Dark energy must be set BEFORE set_cosmology: CAMB solves H0 from cosmomc_theta inside
    # set_cosmology with the dark-energy model current at that moment.
    w = (-1.0, 0.0) if de is None else (float(de[0]), float(de[1]))
    p.set_dark_energy(w=w[0], wa=w[1], dark_energy_model="ppf")
    p.set_cosmology(cosmomc_theta=th / 100.0, ombh2=ombh2, omch2=omch2, mnu=0.06, nnu=3.044, tau=tau,
                    theta_H0_range=[30, 120])
    p.InitPower.set_params(As=np.exp(logA) * 1e-10, ns=ns)
    p.set_for_lmax(lmax + 50, lens_potential_accuracy=1)
    p.Alens = alens
    if accuracy != 1.0:
        p.set_accuracy(AccuracyBoost=accuracy, lSampleBoost=accuracy, lAccuracyBoost=accuracy)
    return p


class Likelihood:
    def __init__(self, sn_names=("DES-SN5YR", "Pantheon+")):
        self.plik = PlikLite()
        self.lowtt = LowTTBins()
        self.lowee = SimAllEE()
        self.bao = BAO()
        self.sn = {name: Supernovae(name) for name in sn_names}
        self.calls = 0
        self.cache = {}

    def blocks(self, nuis, de, alens=1.0, accuracy=1.0):
        key = (tuple(np.round(nuis, 12)), None if de is None else tuple(np.round(de, 12)), alens, accuracy)
        if key in self.cache:
            return self.cache[key]
        self.calls += 1
        res = camb.get_results(camb_params(nuis, de, alens, accuracy))
        dl = res.get_total_cls(self.plik.lmax, CMB_unit="muK")
        cal = nuis[6]
        out = {
            "highl_TTTEEE": self.plik.residual(dl, cal),
            "highl_TT": self.plik.residual(dl, cal, "TT"),
            "lowTT": self.lowtt.residual(dl, cal),
            "lowEE": self.lowee.residual(dl, cal),
            "BAO": self.bao.residual(res),
            "cal": np.array([(cal - 1.0) / 0.0025]),
        }
        for name, s in self.sn.items():
            out["SN_" + name] = s.residual(res)
        der = res.get_derived_params()
        out["_derived"] = {"H0": res.Params.H0, "omegam": res.Params.omegam, "rdrag": der["rdrag"],
                           "zstar": der["zstar"], "rstar": der["rstar"], "thetastar": der["thetastar"],
                           "DAstar": der["DAstar"]}
        if len(self.cache) > 4000:
            self.cache.clear()
        self.cache[key] = out
        return out


def stack(blocks, sn, cmb="TTTEEE", use_low=True, use_highl=True):
    parts = []
    if use_highl:
        parts.append(blocks["highl_TTTEEE"] if cmb == "TTTEEE" else blocks["highl_TT"])
    if use_low:
        parts += [blocks["lowTT"], blocks["lowEE"]]
    parts += [blocks["BAO"], blocks["SN_" + sn], blocks["cal"]]
    return np.concatenate(parts)


def chi2_parts(blocks, sn, cmb="TTTEEE"):
    hl = blocks["highl_TTTEEE"] if cmb == "TTTEEE" else blocks["highl_TT"]
    return {"highl": float(hl @ hl), "lowTT": float(blocks["lowTT"] @ blocks["lowTT"]),
            "lowEE": float(blocks["lowEE"] @ blocks["lowEE"]), "BAO": float(blocks["BAO"] @ blocks["BAO"]),
            "SN": float(blocks["SN_" + sn] @ blocks["SN_" + sn]), "cal": float(blocks["cal"] @ blocks["cal"])}
