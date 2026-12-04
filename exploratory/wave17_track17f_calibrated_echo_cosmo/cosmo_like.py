"""Track 17F likelihoods for the A_L-robust phantom test (runs in the CAMB environment, see README).

Provenance: the plik-lite, low-l TT, SimAll low-l EE, DESI DR2 BAO and DES-SN5YR/Pantheon+ blocks and the
CAMB parameter set-up are adapted from the X16F audit (commit 847b6f4,
exploratory/wave16_audit_x16f_cosmo_echo/cosmo_like.py), with A_planck moved from the CAMB key to the fast
nuisances. New blocks, written from the public data formats and the reference code listed in
data_manifest.json (read, never imported or run):
  * Planck PR4 lensing reconstruction (carronj/planck_PR4_lensing e08f1dc, PS1 dataset, CMBlikes binned
    Gaussian form with the linear CMB correction),
  * ACT DR6 lensing (act_dr6_lenslike 5d54308, baseline bins, likelihood corrections pre-multiplied by
    acquisition/act_lens_to_npz.py),
  * CamSpec PR4 12.6cl TTTEEE (Cobaya b76b6fe planck_NPIPE_highl_CamSpec, power-law residual model),
  * ACT DR6 CMB-only (DR6-ACT-lite 627aeaf) and Planck plik-lite with the P-ACT multipole cut
    (TT l <= 1000, TE/EE l <= 600, as act_dr6_cmbonly.PlanckActCut),
  * Union3 (Cobaya sn.union3: binned distance moduli, offset marginalised).
Every block returns a whitened residual r with chi^2 = |r|^2. A_L enters CAMB as Alens; CAMB 2.0.5 scales
both the lensed spectra and its lensing-potential output by Alens (checked in cosmo_reference.py), so
variant (a) uses CAMB's C^pp as is and variant (b) divides it by A_L.
"""
import csv
from io import BytesIO
from zipfile import ZipFile

import camb
import numpy as np
from scipy.linalg import cho_factor, solve_triangular

from common import pinned

C_KMS = 299792.458
SLOW = ("ombh2", "omch2", "theta100", "tau", "logA", "ns", "A_L")
SLOW_CENTER = np.array([0.02240, 0.1195, 1.04100, 0.0560, 3.045, 0.968, 1.0])
SLOW_STEP = np.array([0.00004, 0.0004, 0.00008, 0.002, 0.004, 0.0015, 0.01])
SLOW_BOUNDS = (np.array([0.019, 0.09, 1.030, 0.02, 2.8, 0.90, 0.6]),
               np.array([0.026, 0.15, 1.050, 0.11, 3.3, 1.03, 1.8]))
# fast nuisances: (centre, finite-difference step, lower bound, upper bound)
FAST = {"A_planck": (1.0, 0.0005, 0.98, 1.02),
        "amp_143": (10.0, 0.5, 0.0, 50.0), "amp_217": (18.0, 0.5, 0.0, 50.0), "amp_143x217": (7.5, 0.5, 0.0, 50.0),
        "n_143": (0.85, 0.05, 0.0, 5.0), "n_217": (0.95, 0.05, 0.0, 5.0), "n_143x217": (1.2, 0.05, 0.0, 5.0),
        "calTE": (1.0, 0.002, 0.9, 1.1), "calEE": (1.0, 0.002, 0.9, 1.1),
        "A_act": (1.0, 0.002, 0.5, 1.5), "P_act": (1.0, 0.002, 0.9, 1.1)}
CAMSPEC_FAST = ("amp_143", "amp_217", "amp_143x217", "n_143", "n_217", "n_143x217", "calTE", "calEE")
COMBOS = {
    "C1": {"cmb": ("plik", "lowTT", "lowEE"), "fast": ("A_planck",), "lmax": 3000,
           "label": "Planck 2018 plik-lite TTTEEE + low-l TT + SimAll low-l EE (X16F reference)"},
    "C2": {"cmb": ("plik", "lowTT", "lowEE", "pr4lens_a"), "fast": ("A_planck",), "lmax": 3000,
           "label": "C1 + Planck PR4 lensing (variant a)"},
    "C3": {"cmb": ("plik", "lowTT", "lowEE", "actplancklens_a"), "fast": ("A_planck",), "lmax": 3000,
           "label": "C1 + ACT DR6 + Planck PR4 lensing, joint (variant a)"},
    "C4": {"cmb": ("plik", "lowTT", "lowEE", "pr4lens_b"), "fast": ("A_planck",), "lmax": 3000,
           "label": "C1 + Planck PR4 lensing (variant b)"},
    "C5": {"cmb": ("camspec", "lowTT", "lowEE", "pr4lens_a"), "fast": ("A_planck",) + CAMSPEC_FAST, "lmax": 3000,
           "label": "Planck PR4 CamSpec TTTEEE + low-l TT + SimAll low-l EE + PR4 lensing (variant a)"},
    "C6": {"cmb": ("actlite", "plik_actcut", "lowTT", "lowEE", "actlens_a"), "fast": ("A_planck", "A_act", "P_act"),
           "lmax": 6400,
           "label": "ACT DR6 CMB-only + plik-lite (TT l<=1000, TE/EE l<=600) + low-l TT + SimAll low-l EE + "
                    "ACT DR6 lensing (variant a)"},
}
SN_SAMPLES = ("DES-SN5YR", "Pantheon+", "Union3")


class Whitened:
    """Gaussian block with Cholesky whitening: r = L^-1 (model - data)."""

    def __init__(self, data, cov, chol=None):
        self.data = np.asarray(data, float)
        self.L = np.linalg.cholesky(0.5 * (cov + cov.T)) if chol is None else chol

    def __call__(self, model):
        return solve_triangular(self.L, np.asarray(model) - self.data, lower=True, check_finite=False)


def to_cl(dl):
    """D_l -> C_l along axis 0 (l = 0, 1 set to zero)."""
    ell = np.arange(dl.shape[0], dtype=float)
    fac = np.zeros_like(ell)
    fac[2:] = 2 * np.pi / (ell[2:] * (ell[2:] + 1.0))
    return dl * (fac[:, None] if dl.ndim == 2 else fac)


class PlikLite:
    """X16F plik-lite (binned C_l, 613 bins), plus the P-ACT cut used with ACT DR6."""

    def __init__(self):
        with ZipFile(pinned("plik_lite_cobaya")) as z:
            blmin = np.loadtxt(BytesIO(z.read("blmin.dat"))).astype(int)
            blmax = np.loadtxt(BytesIO(z.read("blmax.dat"))).astype(int)
            weight = np.loadtxt(BytesIO(z.read("bweight.dat")))
            cl = np.loadtxt(BytesIO(z.read("cl_cmb_plik_v22.dat")))
            raw = z.read("c_matrix_plik_v22.dat")
        n = 613
        if len(raw) != 8 * n * n + 8:
            raise ValueError("unexpected plik-lite covariance size")
        m = np.frombuffer(raw[4:-4], dtype="<f8").reshape(n, n)
        cov = np.tril(m) + np.tril(m, -1).T
        self.lmax = 2508

        def bmat(nb):
            b = np.zeros((nb, self.lmax + 1))
            for i in range(nb):
                b[i, np.arange(blmin[i], blmax[i] + 1) + 30] = weight[blmin[i]:blmax[i] + 1]
            return b
        self.B_tt, self.B_pol = bmat(215), bmat(199)
        self.data = cl[:, 1]
        self.full = Whitened(self.data, cov)
        # P-ACT cut (act_dr6_cmbonly.PlanckActCut): drop bins whose upper multipole exceeds 1000 (TT) or 600 (TE, EE)
        top = blmax + 30
        keep = np.concatenate([np.flatnonzero(top[:215] <= 1000), 215 + np.flatnonzero(top[:199] <= 600),
                               414 + np.flatnonzero(top[:199] <= 600)])
        self.cut_index = keep
        self.cut = Whitened(self.data[keep], cov[np.ix_(keep, keep)])

    def model(self, dl, cal):
        cl = to_cl(dl[: self.lmax + 1]) / cal ** 2
        return np.concatenate([self.B_tt @ cl[:, 0], self.B_pol @ cl[:, 3], self.B_pol @ cl[:, 1]])

    def residual(self, dl, cal, which="full"):
        m = self.model(dl, cal)
        return self.full(m) if which == "full" else self.cut(m[self.cut_index])


class LowTTBins:
    """X16F: two Gaussian low-l TT bins (Prince & Dunkley 2019) from the planck-lite-py archive."""

    def __init__(self):
        root = "planck-lite-py-2c0d0f67e59ce781654cf62dd7fb10757b0e60be/data/"
        with ZipFile(pinned("plik_lite_prince")) as z:
            d = root + "planck2018_low_ell/"
            blmin = np.loadtxt(BytesIO(z.read(d + "blmin_low_ell.dat"))).astype(int)
            blmax = np.loadtxt(BytesIO(z.read(d + "blmax_low_ell.dat"))).astype(int)
            w = np.loadtxt(BytesIO(z.read(d + "bweight_low_ell.dat")))
            obs = np.loadtxt(BytesIO(z.read(d + "CTT_bin_low_ell_2018.dat")))
        self.B = np.zeros((2, 31))
        for i in range(2):
            self.B[i, np.arange(blmin[i], blmax[i] + 1) + 2] = w[blmin[i]:blmax[i] + 1]
        self.mean, self.sig = obs[:, 1], obs[:, 2]

    def residual(self, dl, cal):
        cl = to_cl(dl[:31, 0]) / cal ** 2
        return (self.B @ cl - self.mean) / self.sig


class SimAllEE:
    """X16F: Planck 2018 SimAll low-l EE, tabulated log-likelihood per multipole l = 2..29 (D_l, muK^2)."""

    def __init__(self):
        with ZipFile(pinned("simall_lowE")) as z:
            table = np.loadtxt(BytesIO(z.read("prob_table.txt")))
        self.step = 1e-4
        self.grid = np.arange(table.shape[0]) * self.step
        self.dev = 2.0 * (table.max(axis=0) - table)
        self.mode = self.grid[np.argmax(table, axis=0)]

    def residual(self, dl, cal):
        x = dl[2:30, 1] / cal ** 2
        out = np.empty(28)
        for i in range(28):
            d = np.interp(x[i], self.grid, self.dev[:, i], left=np.nan, right=np.nan)
            out[i] = np.sign(x[i] - self.mode[i]) * np.sqrt(max(d, 0.0))
        return out


class PR4Lensing:
    """Planck PR4 lensing (PS1, CMBlikes binned Gaussian): band = W PP + D_TT,EE,TE,PP (spectra) - fid."""

    STEM = "pp_consext8_npipe_smicaed_TiPi_jTP_pre30T_kfilt_rdn0cov_PS1"
    LMIN, LMAX = 2, 2500

    def __init__(self, marged=False):
        path = pinned("pr4_lensing_src")
        with ZipFile(path) as z:
            root = z.namelist()[0] + "planckpr4lensing/data_pr4/"
            stem = self.STEM + ("_CMBmarged" if marged else "")
            band = np.loadtxt(BytesIO(z.read(root + self.STEM + "_bandpowers.dat")))
            fid = np.loadtxt(BytesIO(z.read(root + stem + "_lensing_fiducial_correction.dat")))
            cov = np.loadtxt(BytesIO(z.read(root + stem + "_cov.dat")))
            nb = band.shape[0]
            ls = np.arange(self.LMIN, self.LMAX + 1)
            self.W = np.zeros((nb, ls.size))
            ncorr = 1 if marged else 4
            self.D = np.zeros((ncorr, nb, ls.size))
            for b in range(nb):
                w = np.loadtxt(BytesIO(z.read(root + f"{self.STEM}_window/window{b + 1}.dat")))
                self.W[b, w[:, 0].astype(int) - self.LMIN] = w[:, 1]
                dw = np.loadtxt(BytesIO(z.read(root + f"{stem}_lens_delta_window/window{b + 1}.dat")))
                sel = (dw[:, 0] >= self.LMIN) & (dw[:, 0] <= self.LMAX)
                if np.any(dw[~sel, 1:]):
                    raise ValueError("correction window outside the multipole range")
                for c in range(ncorr):
                    self.D[c, b, dw[sel, 0].astype(int) - self.LMIN] = dw[sel, 1 + c]
        self.marged = marged
        self.fid = fid[:, 1]
        self.gauss = Whitened(band[:, 4], cov)

    def model(self, dl, ppd, cal):
        """dl: D_l (TT, EE, BB, TE) in muK^2; ppd: [L(L+1)]^2 C^pp / 2 pi; CMB spectra divided by cal^2."""
        s = slice(self.LMIN, self.LMAX + 1)
        pp = ppd[s]
        band = self.W @ pp - self.fid
        if self.marged:
            return band + self.D[0] @ pp
        tt, ee, te = dl[s, 0] / cal ** 2, dl[s, 1] / cal ** 2, dl[s, 3] / cal ** 2
        return band + self.D[0] @ tt + self.D[1] @ ee + self.D[2] @ te + self.D[3] @ pp

    def residual(self, dl, ppd, cal):
        return self.gauss(self.model(dl, ppd, cal))


class ACTLensing:
    """ACT DR6 lensing baseline (act_baseline or actplanck_baseline) with likelihood corrections."""

    NLEN = 3000
    SPECS = ("tt", "ee", "bb", "te")

    def __init__(self, variant="actplanck", lens_only=False, nsims_act=792, nsims_planck=400):
        d = np.load(pinned("act_dr6_lens_compact"), allow_pickle=False)
        self.blocks = ("act", "planck") if variant == "actplanck" else ("act",)
        self.lens_only = lens_only
        self.mats = {k: d[k] for k in d.files if k.split("_")[0] in ("act", "planck")}
        data = np.concatenate([d["data_" + b] for b in self.blocks])
        cov = d["cov_" + variant + ("_cmbmarg" if lens_only else "")]
        nsims = min(nsims_act, nsims_planck) if variant == "actplanck" else nsims_act
        self.hartlap = (nsims - data.size - 2.0) / (nsims - 1.0)
        self.gauss = Whitened(data, cov / self.hartlap)

    def model(self, dl, ppd):
        """dl: D_l (TT, EE, BB, TE) muK^2 up to l >= 2999; ppd: [L(L+1)]^2 C^pp / 2 pi."""
        n = self.NLEN
        kk = ppd[:n] * 2.0 * np.pi / 4.0
        cl = to_cl(dl[:n])
        cols = {"tt": cl[:, 0], "ee": cl[:, 1], "bb": cl[:, 2], "te": cl[:, 3]}
        out = []
        for b in self.blocks:
            if self.lens_only:
                out.append(self.mats[b + "_B"] @ kk)
                continue
            v = self.mats[b + "_K"] @ kk + self.mats[b + "_const"]
            for s in self.SPECS:
                v = v + self.mats[f"{b}_T_{s}"] @ cols[s]
            out.append(v)
        return np.concatenate(out)

    def residual(self, dl, ppd):
        return self.gauss(self.model(dl, ppd))


class CamSpecPR4:
    """CamSpec PR4 12.6cl TTTEEE with the power-law residual foreground model (use_fg_residual_model = 0)."""

    PIVOT = 1500.0

    def __init__(self):
        d = np.load(pinned("camspec_npipe_data"), allow_pickle=False)
        self.names = [str(x) for x in d["names"]]
        if self.names != ["143x143", "217x217", "143x217", "TE", "EE"]:
            raise ValueError(self.names)
        self.ells = [np.arange(a, b + 1) for a, b in zip(d["lmin"], d["lmax"])]
        self.gauss = Whitened(d["data"], None, chol=np.load(pinned("camspec_npipe_chol"), allow_pickle=False))
        self.lmax = int(max(d["lmax"]))

    def model(self, dl, nu):
        ap2 = nu["A_planck"] ** 2
        amp = {"143x143": ("amp_143", "n_143"), "217x217": ("amp_217", "n_217"), "143x217": ("amp_143x217", "n_143x217")}
        out = []
        for name, ls in zip(self.names, self.ells):
            if name in amp:
                a, n = amp[name]
                out.append((dl[ls, 0] + nu[a] * (ls / self.PIVOT) ** nu[n]) / ap2)
            elif name == "TE":
                out.append(dl[ls, 3] / (nu["calTE"] * ap2))
            else:
                out.append(dl[ls, 1] / (nu["calEE"] * ap2))
        return np.concatenate(out)

    def residual(self, dl, nu):
        return self.gauss(self.model(dl, nu))


class ACTLite:
    """ACT DR6 CMB-only (foreground-marginalised): 135 bandpowers, model = W (D_l / A_act^2 / P_act^n_E)."""

    def __init__(self, lmax=6400):
        d = np.load(pinned("act_dr6_cmbonly_arrays"), allow_pickle=False)
        meta = [str(x) for x in d["meta"]]
        n = int(d["n_data"])
        data = np.zeros(n)
        self.parts = []
        for k, m in enumerate(meta):
            pol = m.split("|")[0].lower()
            idx = d[f"idx_{k}"]
            ls = d[f"wvalues_{k}"].astype(int)
            w = d[f"wweight_{k}"].T.astype(float)            # (nbin, nell)
            if np.any(w[:, ls > lmax]):
                raise ValueError("ACT window extends beyond lmax")
            keep = ls <= lmax
            self.parts.append((pol, idx, ls[keep], w[:, keep]))
            data[idx] = d[f"spec_{k}"]
            if d[f"cut_{k}"].size:
                raise ValueError("unexpected multipole cut")
        self.gauss = Whitened(data, np.asarray(d["covmat"], float))
        self.n = n

    def model(self, dl, a_act, p_act):
        col = {"tt": 0, "ee": 1, "te": 3}
        out = np.zeros(self.n)
        for pol, idx, ls, w in self.parts:
            v = dl[ls, col[pol]] / a_act ** 2
            v = v / p_act ** (pol.count("e"))
            out[idx] = w @ v
        return out

    def residual(self, dl, a_act, p_act):
        return self.gauss(self.model(dl, a_act, p_act))


class BAO:
    """X16F: DESI DR2 BAO (Gaussian, 13 points)."""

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
    """SN Hubble diagram with the additive magnitude offset profiled analytically (X16F; Union3 added)."""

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
        elif name == "Union3":
            with ZipFile(pinned("sn_data_union3")) as zf:
                root = zf.namelist()[0] + "Union3/"
                lines = zf.read(root + "lcparam_full.txt").decode().splitlines()
                raw = np.loadtxt(BytesIO(zf.read(root + "mag_covmat.txt")))
            cols = lines[0].lstrip("#").split()
            vals = np.array([[float(v) for v in ln.split()[1:]] for ln in lines[1:] if ln.strip()])
            z = vals[:, cols.index("zcmb") - 1]
            mu = vals[:, cols.index("mb") - 1]
            zhel = z.copy()                                   # Cobaya sn.union3 sets zhel = zcmb
            n = int(raw[0])
            cov = raw[1:].reshape(n, n)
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


def camb_params(slow, de, lmax):
    """X16F set-up (ppf dark energy set before set_cosmology), A_L as CAMB's Alens."""
    ombh2, omch2, th, tau, logA, ns, alens = slow
    p = camb.CAMBparams()
    w = (-1.0, 0.0) if de is None else (float(de[0]), float(de[1]))
    p.set_dark_energy(w=w[0], wa=w[1], dark_energy_model="ppf")
    p.set_cosmology(cosmomc_theta=th / 100.0, ombh2=ombh2, omch2=omch2, mnu=0.06, nnu=3.044, tau=tau,
                    theta_H0_range=[30, 120])
    p.InitPower.set_params(As=np.exp(logA) * 1e-10, ns=ns)
    p.set_for_lmax(lmax + 50, lens_potential_accuracy=1)
    p.Alens = alens
    return p


class Likelihood:
    """All blocks; CAMB outputs are cached by (slow parameters, dark energy, lmax), fast nuisances are cheap."""

    def __init__(self, sn_names=SN_SAMPLES, cmb=None):
        need = set(cmb) if cmb is not None else {b for c in COMBOS.values() for b in c["cmb"]}
        self.plik = PlikLite() if need & {"plik", "plik_actcut"} else None
        self.lowtt = LowTTBins()
        self.lowee = SimAllEE()
        self.pr4 = PR4Lensing() if need & {"pr4lens_a", "pr4lens_b"} else None
        self.actpl = ACTLensing("actplanck") if "actplancklens_a" in need else None
        self.act = ACTLensing("act") if "actlens_a" in need else None
        self.camspec = CamSpecPR4() if "camspec" in need else None
        self.actlite = ACTLite() if "actlite" in need else None
        self.bao = BAO()
        self.sn = {name: Supernovae(name) for name in sn_names}
        self.calls = 0
        self.cache = {}

    def theory(self, slow, de, lmax):
        key = (tuple(np.round(slow, 12)), None if de is None else tuple(np.round(de, 12)), lmax)
        if key in self.cache:
            return self.cache[key]
        self.calls += 1
        res = camb.get_results(camb_params(slow, de, lmax))
        dl = res.get_total_cls(lmax, CMB_unit="muK")
        pp_camb = res.get_lens_potential_cls(lmax=3000, CMB_unit="muK")[:, 0]
        der = res.get_derived_params()
        out = {"dl": dl, "pp_a": pp_camb, "pp_b": pp_camb / slow[6], "BAO": self.bao.residual(res),
               "derived": {"H0": res.Params.H0, "omegam": res.Params.omegam, "rdrag": der["rdrag"],
                           "zstar": der["zstar"], "rstar": der["rstar"], "thetastar": der["thetastar"]}}
        for name, s in self.sn.items():
            out["SN_" + name] = s.residual(res)
        if len(self.cache) > 600:
            self.cache.clear()
        self.cache[key] = out
        return out

    def block(self, name, th, nu):
        dl = th["dl"]
        ap = nu.get("A_planck", 1.0)
        if name == "plik":
            return self.plik.residual(dl, ap)
        if name == "plik_actcut":
            return self.plik.residual(dl, ap, "cut")
        if name == "lowTT":
            return self.lowtt.residual(dl, ap)
        if name == "lowEE":
            return self.lowee.residual(dl, ap)
        if name in ("pr4lens_a", "pr4lens_b"):
            return self.pr4.residual(dl, th["pp_" + name[-1]], ap)
        if name == "actplancklens_a":
            return self.actpl.residual(dl, th["pp_a"])
        if name == "actlens_a":
            return self.act.residual(dl, th["pp_a"])
        if name == "camspec":
            return self.camspec.residual(dl, nu)
        if name == "actlite":
            return self.actlite.residual(dl, nu["A_act"], nu["P_act"])
        raise ValueError(name)

    @staticmethod
    def priors(combo, nu):
        out = [(nu["A_planck"] - 1.0) / 0.0025]
        if "calTE" in COMBOS[combo]["fast"]:
            out += [(nu["calTE"] - 1.0) / 0.01, (nu["calEE"] - 1.0) / 0.01]
        return np.array(out)

    def parts(self, combo, sn, slow, de, nu):
        th = self.theory(slow, de, COMBOS[combo]["lmax"])
        out = {b: self.block(b, th, nu) for b in COMBOS[combo]["cmb"]}
        out["BAO"] = th["BAO"]
        out["SN"] = th["SN_" + sn]
        out["priors"] = self.priors(combo, nu)
        return out, th

    def residual(self, combo, sn, slow, de, nu):
        parts, _ = self.parts(combo, sn, slow, de, nu)
        return np.concatenate(list(parts.values()))
