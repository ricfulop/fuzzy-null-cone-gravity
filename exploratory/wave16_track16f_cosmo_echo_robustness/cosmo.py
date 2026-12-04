"""Direct CAMB evaluations and local profile refinement in spectral data space."""

import argparse
import csv
from functools import lru_cache
from io import BytesIO
from time import monotonic
from zipfile import ZipFile

import camb
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.linalg.lapack import dpotrf, dtrtrs
from scipy.optimize import LinearConstraint, minimize
from scipy.sparse import csr_matrix

from common import cache_file, checked, save

SNE = ("DES-SN5YR", "Pantheon+")
MODELS = ("LambdaCDM", "freezing", "thawing", "nonphantom", "CPL")
CMB = ("TTTEEE+low", "TT+low")
BASE = np.array([.02237, .1200, 1.0410, .0544, 3.044, .965, 1.000])
SCALE = np.array([.0002, .002, .0004, .010, .020, .010, .0025])
DBOUNDS = [(.019, .026), (.085, .155), (1.032, 1.051), (.025, .105),
          (2.85, 3.25), (.88, 1.05), (.990, 1.010)]
PRIORS = {"wave15": ((-2., -.35), (-3., 1.5)), "tight": ((-1.2, -.65), (-1.15, .55))}
ZPRED = np.array([.9, 1.1, 1.3, 1.5, 1.7])


class Gaussian:
    def __init__(self, observed, covariance):
        self.obs = observed
        self.chol, info = dpotrf((covariance + covariance.T) / 2, lower=True)
        if info:
            raise ArithmeticError(f"Cholesky failed ({info})")

    def whiten(self, vector):
        result, info = dtrtrs(self.chol, vector, lower=True)
        if info:
            raise ArithmeticError(f"Triangular solve failed ({info})")
        return result

    def residual(self, prediction):
        return self.whiten(prediction - self.obs)


def binner(low, high, weights, start, nrows):
    rows, cols, vals = [], [], []
    for i, (a, b) in enumerate(zip(low[:nrows], high[:nrows], strict=True)):
        j = np.arange(a, b + 1)
        ell = j + start
        rows.extend([i] * len(j))
        cols.extend(ell)
        vals.extend(weights[j] * 2 * np.pi / (ell * (ell + 1)))
    return csr_matrix((vals, (rows, cols)), shape=(nrows, 2509))


class Planck:
    def __init__(self):
        with ZipFile(checked("plik_lite")) as archive:
            root = archive.namelist()[0] + "data/"
            def table(folder, file, dtype=float):
                return np.loadtxt(BytesIO(archive.read(root + folder + "/" + file))).astype(dtype)
            folder = "planck2018_plik_lite"
            lo, hi, w = [table(folder, name, typ) for name, typ in
                         [("blmin.dat", int), ("blmax.dat", int), ("bweight.dat", float)]]
            self.tt = binner(lo, hi, w, 30, 215)
            self.pol = binner(lo, hi, w, 30, 199)
            observed = table(folder, "cl_cmb_plik_v22.dat")[:, 1]
            raw_bytes = archive.read(root + folder + "/c_matrix_plik_v22.dat")
            raw = np.frombuffer(raw_bytes[4:-4], dtype="<f8").reshape(613, 613)
            cov = np.tril(raw) + np.tril(raw, -1).T
            self.high = [Gaussian(observed, cov), Gaussian(observed[:215], cov[:215, :215])]
            folder = "planck2018_low_ell"
            lo, hi, w = [table(folder, name, typ) for name, typ in [
                ("blmin_low_ell.dat", int), ("blmax_low_ell.dat", int), ("bweight_low_ell.dat", float)]]
            self.low_tt = binner(lo, hi, w, 2, 2)
            low_obs = table(folder, "CTT_bin_low_ell_2018.dat")
            self.low = Gaussian(low_obs[:, 1], np.diag(low_obs[:, 2] ** 2))
            self.fid = np.loadtxt(
                BytesIO(archive.read(root + "Dl_planck2015fit.dat")))
        with ZipFile(checked("simall_ee")) as archive:
            logl = np.loadtxt(BytesIO(archive.read("prob_table.txt")))
        self.ee_grid = np.arange(len(logl)) * .0001
        mode_index = logl.argmax(axis=0)
        deviance = 2 * (logl.max(axis=0) - logl)
        sign = np.sign(np.arange(len(logl))[:, None] - mode_index)
        self.ee_resid = [PchipInterpolator(self.ee_grid, f, extrapolate=False)
                         for f in (sign * np.sqrt(deviance)).T]

    def spectra(self, dl, calibration):
        dl = dl / calibration**2
        prediction = np.concatenate([self.tt @ dl[:, 0], self.pol @ dl[:, 3], self.pol @ dl[:, 1]])
        tt_low = self.low.residual(self.low_tt @ dl[:, 0])
        ee_low = np.array([interp(value) for interp, value in zip(self.ee_resid, dl[2:30, 1], strict=True)])
        return self.high[0].residual(prediction), self.high[1].residual(prediction[:215]), tt_low, ee_low

    def reference(self):
        dl = np.zeros((2509, 4))
        dl[2:, [0, 3, 1]] = self.fid[:2507, 1:]
        full, tt, low, _ = self.spectra(dl, 1.)
        return [-.5 * (full @ full), -.5 * (tt @ tt), -.5 * (full @ full + low @ low)]


class SNe:
    def __init__(self, name):
        if name == "DES-SN5YR":
            with checked("desy5_hd").open() as handle:
                rows = list(csv.DictReader(handle))
            n = len(rows)
            z, zhel, obs, sig = np.array([[float(row[key]) for row in rows] for key in
                                         ("zHD", "zHEL", "MU", "MUERR_FINAL")])
            cov = np.loadtxt(checked("desy5_cov"), skiprows=1).reshape(n, n)
            cov.flat[::n + 1] += sig**2
        else:
            path = checked("pantheon_dat")
            with path.open() as handle:
                names = handle.readline().split()
            z, zhel, obs = np.loadtxt(path, skiprows=1, unpack=True,
                                     usecols=[names.index(k) for k in ("zHD", "zHEL", "m_b_corr")])
            keep = z > .01
            cov = np.loadtxt(checked("pantheon_cov"), skiprows=1).reshape(len(z), len(z))
            z, zhel, obs, cov = z[keep], zhel[keep], obs[keep], cov[np.ix_(keep, keep)]
        self.z, self.zhel, self.gauss = z, zhel, Gaussian(obs, cov)
        v = self.gauss.whiten(np.ones(len(z)))
        self.offset = v / np.linalg.norm(v)

    def residual(self, bg):
        dm = bg.comoving_radial_distance(self.z)
        r = self.gauss.residual(5 * np.log10((1 + self.zhel) * dm))
        return r - (r @ self.offset) * self.offset


class Likelihood:
    def __init__(self):
        self.planck = Planck()
        self.sn = [SNe(name) for name in SNE]
        bao = np.loadtxt(checked("desi_dr2_bao_mean"), dtype=str)
        self.zbao, self.tag = bao[:, 0].astype(float), bao[:, 2]
        self.bao = Gaussian(bao[:, 1].astype(float), np.loadtxt(checked("desi_dr2_bao_cov")))
        rsd = np.loadtxt(checked("sdss_dr12_fs_mean"), dtype=str)
        mask = rsd[:, 2] == "f_sigma8"
        self.zrsd = rsd[mask, 0].astype(float)[::-1].copy()
        self.rsd = Gaussian(rsd[mask, 1].astype(float)[::-1],
                            np.loadtxt(checked("sdss_dr12_fs_cov"))[np.ix_(mask, mask)][::-1, ::-1])
        self.calls = 0

    @lru_cache(maxsize=768)
    def evaluate(self, model, vector, accuracy=1):
        self.calls += 1
        theta = np.asarray(vector)
        p = parameters(model, theta, accuracy, self.zrsd)
        bg = camb.get_results(p)
        dm = bg.comoving_radial_distance(self.zbao)
        dh = 299792.458 / bg.hubble_parameter(self.zbao)
        rd = bg.get_derived_params()["rdrag"]
        bao = self.bao.residual(np.select([self.tag == "DM_over_rs", self.tag == "DH_over_rs"],
                                         [dm, dh], default=np.cbrt(self.zbao * dh * dm**2)) / rd)
        full, tt, low_tt, low_ee = self.planck.spectra(bg.get_total_cls(2508, CMB_unit="muK"), theta[6])
        rsd = self.rsd.residual(bg.get_fsigma8()[:-1])
        snx, sny = [sample.residual(bg) for sample in self.sn]
        calib = np.array([(theta[6] - 1.) / .0025])
        derived = {"H0": bg.Params.H0, "Omega_m": bg.Params.omegam,
                   "rd": rd, "sigma8_z0": float(bg.get_sigma8_0())}
        derived["distance_forecast"] = {
            "z": ZPRED.tolist(), "DM_over_rd": (bg.comoving_radial_distance(ZPRED) / rd).tolist(),
            "DH_over_rd": (299792.458 / bg.hubble_parameter(ZPRED) / rd).tolist(),
        }
        return (full, tt, low_tt, low_ee, bao, rsd, snx, sny, calib), derived


def parameters(model, t, accuracy, zrsd):
    ob, oc, theta, tau, ln_as, ns, _ = t[:7]
    p = camb.CAMBparams()
    de = camb.dark_energy.DarkEnergyPPF()
    a = np.exp(-np.linspace(8.5, 0, 470))
    if model in ("nonphantom", "CPL"):
        de.set_params(w=t[7], wa=t[8])
    h0 = 67.
    for _ in range(9 if model in ("freezing", "thawing") else 1):
        if model == "thawing":
            ratio = 4.18e-5 / (ob + oc + .06 / 93.14)
            de.set_w_a_table(a, -1 + t[7] * (1 + ratio) * a**4 / (a + ratio))
        if model == "freezing":
            m = (ob + oc + .06 / 93.14) / (h0 / 100)**2
            r = 4.18e-5 / (h0 / 100)**2
            f, g = t[7:9]
            gamma = g * np.sqrt((1 - m - r) * (1 - f))
            def expansion2(x, y):
                return m * np.exp(3*x) + r * np.exp(4*x) + (1-m-r)*(1-f+f*np.exp(y))
            x = -np.log(a)[::-1]
            y = solve_ivp(lambda x, y: gamma / np.sqrt(expansion2(x, y)), (0, x[-1]), [0.],
                          t_eval=x, rtol=2e-8, atol=2e-9).y[0]
            w = -1 + gamma * f * np.exp(y) / (3 * (1-f+f*np.exp(y)) * np.sqrt(expansion2(x, y)))
            de.set_w_a_table(a, w[::-1])
        p.DarkEnergy = de
        p.set_cosmology(cosmomc_theta=theta / 100., ombh2=ob, omch2=oc, mnu=.06, tau=tau,
                        nnu=3.044, theta_H0_range=(38, 110))
        if abs(p.H0 - h0) < 1e-5 or model != "freezing":
            break
        h0 = p.H0
    else:
        raise ArithmeticError("Freezing background did not reach its H0 fixed point")
    p.InitPower.set_params(As=np.exp(ln_as) * 1e-10, ns=ns)
    p.set_for_lmax(2550, lens_potential_accuracy=1)
    p.set_accuracy(AccuracyBoost=accuracy, lSampleBoost=accuracy, lAccuracyBoost=accuracy)
    p.set_matter_power(redshifts=[*zrsd, 0.], kmax=1.5, silent=True)
    return p


def base_details(model, prior):
    bounds = list(DBOUNDS)
    center, scale = list(BASE), list(SCALE)
    if model in ("CPL", "nonphantom"):
        bounds += list(PRIORS[prior])
        center += [-.87, -.50] if model == "CPL" else [-1., 0.]
        scale += [.12, .4]
    if model == "freezing":
        bounds += [(0., .5), (.5, 8.)]
        center += [.005, 4.]
        scale += [.02, 1.]
    if model == "thawing":
        bounds += [(0., 1.)]
        center += [.03]
        scale += [.1]
    return np.array(center), np.array(scale), np.array(bounds)


def to_pieces(values, sn, cmb, rsd):
    hi = CMB.index(cmb)
    return [values[hi], values[2], values[3], values[4], values[6 + SNE.index(sn)],
            values[5] if rsd else np.empty(0), values[8]]


def freezing_slack(p, h0):
    h = h0 / 100.
    m = (p[0] + p[1] + .06/93.14)/h**2
    r = 4.18e-5/h**2
    f, g = p[7:9]
    return g*np.sqrt((1-m-r)*(1-f))*(1-f-(1-m-r)*f/2) - 1.5*m - 2*r


def fit(like, model, sn, cmb, rsd, prior, initial=None, rounds=6, accuracy=1, strict_freezing=False):
    center, scale, bounds = base_details(model, prior)
    x = np.clip(initial, *bounds.T) if initial is not None else center.copy()
    def exact(x):
        values, _ = like.evaluate(model, tuple(x), accuracy)
        v = np.concatenate(to_pieces(values, sn, cmb, rsd))
        if not np.all(np.isfinite(v)):
            raise ArithmeticError("Out-of-range CMB prediction")
        return v

    def hubble(t):
        return like.evaluate(model, tuple(t), accuracy)[1]["H0"]

    if strict_freezing and model != "freezing":
        raise ValueError("Strict freezing mode applies to the freezing family")
    if strict_freezing and freezing_slack(x, hubble(x)) < 1e-6:
        x[8] += .01

    history = []
    for turn in range(rounds):
        r = exact(x)
        jac = np.empty((len(r), len(x)))
        hubble_jac = np.zeros(len(x))
        h0 = hubble(x) if model == "freezing" else None
        for i in range(len(x)):
            dx = np.zeros(len(x))
            step = .06 if i < 7 else .035
            # Reuse the incumbent evaluation and choose an in-range difference.
            if x[i] + step * scale[i] > bounds[i, 1]:
                step = -step
            dx[i] = step * scale[i]
            jac[:, i] = (exact(x + dx) - r) / step
            if strict_freezing:
                hubble_jac[i] = (hubble(x+dx) - h0) / step
        hess, grad = jac.T @ jac, jac.T @ r
        lo, hi = ((bounds - x[:, None]) / scale[:, None]).T
        local = 2.5 if turn == 0 else 1.5
        cons = []
        if model == "nonphantom":
            a = np.zeros((2, len(x)))
            a[0, 7], a[1, 7:9] = 1., 1.
            cons.append(LinearConstraint(a * scale, -1 - a @ x, np.inf))
        if model == "freezing":
            def freeze_constraint(y):
                p = x + scale*y
                # Include the local dependence of H0 on the acoustic-scale solve.
                return freezing_slack(x + scale*y, h0 + hubble_jac@y) - (1e-6 if strict_freezing else 0.)
            cons.append({"type": "ineq", "fun": freeze_constraint})
        objective = lambda y: y @ hess @ y + 2 * (grad @ y)
        deriv = lambda y: 2 * (hess @ y + grad)
        sol = minimize(objective, np.zeros(len(x)), jac=deriv, method="SLSQP",
                       bounds=list(zip(np.maximum(lo, -local), np.minimum(hi, local))),
                       constraints=cons, options={"ftol": 1e-10, "maxiter": 150})
        chi = r @ r
        accepted = False
        for fraction in (1., .5, .25, .125):
            y = fraction * sol.x
            candidate = x + scale * y
            rc = exact(candidate)
            if strict_freezing and freezing_slack(candidate,hubble(candidate)) < 0.:
                continue
            realized = rc @ rc - chi
            if realized < -1e-7:
                history.append({"chi2": float(rc @ rc), "actual_change": float(realized),
                                "local_change": float(objective(y)), "scaled_step": float(np.linalg.norm(y)),
                                "qp_status": sol.message})
                x = candidate
                accepted = True
                break
        if not accepted:
            history.append({"chi2": float(chi), "actual_change": 0., "local_change": float(objective(sol.x)),
                            "scaled_step": 0., "qp_status": sol.message})
        if not accepted or abs(realized) < (.0001 if strict_freezing else .001):
            break
    values, derived = like.evaluate(model, tuple(x), accuracy)
    chis = {name: float(v @ v) for name, v in zip(["highl", "lowTT", "lowEE", "BAO", "SN", "RSD", "cal"],
                                                 to_pieces(values, sn, cmb, rsd), strict=True)}
    record = {"chi2": sum(chis.values()), "components": chis, "theta": x.tolist(),
              "derived": derived, "trace": history, "accuracy": accuracy}
    return record, jac, scale


def profiles():
    start = monotonic()
    like = Likelihood()
    reference = like.planck.reference()
    print("Planck reference", reference, flush=True)
    assert np.max(np.abs(np.asarray(reference) - [-291.33481235418, -101.581230687226, -293.955865017951])) < 1e-7
    from calibration import linear_calibration
    output = {"order": ["ombh2","omch2","100thetaMC","tau","log(10^10 As)","ns","A_planck"],
              "planck_reference_loglikes": reference, "camb": camb.__version__, "base": {}, "grid": []}
    for sn in SNE:
        base = output["base"][sn] = {}
        for model in MODELS:
            initial = (np.r_[base["LambdaCDM"]["theta"], base_details(model, "wave15")[0][7:]]
                       if model != "LambdaCDM" else None)
            record, _, _ = fit(like, model, sn, CMB[0], False, "wave15", initial=initial, rounds=9)
            base[model] = record
            print(sn, model, record["chi2"], record["theta"], "CAMB calls", like.calls, flush=True)
            save("cosmology_results.json", output)
        for cmb in CMB:
            for rsd in (False, True):
                for prior in PRIORS:
                    grid = {"sn": sn, "cmb": cmb, "rsd": rsd, "prior": prior}
                    for model in ("nonphantom","CPL"):
                        cached = output["base"][sn][model]
                        record, _, _ = fit(like, model, sn, cmb, rsd, prior,
                                           initial=cached["theta"], rounds=5)
                        grid[model] = record
                    grid["q"] = grid["nonphantom"]["chi2"] - grid["CPL"]["chi2"]
                    grid.update(linear_calibration(like, grid))
                    output["grid"].append(grid)
                    print("grid", sn, cmb, rsd, prior, grid["q"], grid["simulation"]["z"], flush=True)
                    save("cosmology_results.json", output)
    output["camb_evaluations"] = like.calls
    output["seconds"] = monotonic() - start
    save("cosmology_results.json", output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--smoke", action="store_true")
    if parser.parse_args().smoke:
        likelihood = Likelihood()
        print(likelihood.planck.reference())
        print(likelihood.evaluate("LambdaCDM", tuple(BASE))[1])
    else:
        profiles()
