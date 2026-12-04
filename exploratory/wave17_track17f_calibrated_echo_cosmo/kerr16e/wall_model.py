# Provenance: verbatim copy of exploratory/wave16_track16e_kerr_wall_response/wall_model.py at commit 7ae8031 (Wave 16 Track 16E, allowed source); only this line was added.
"""Edge-mode reservoir on a corotating stretched horizon: retarded wall impedance and reflectivity.

Model (Lamb / Caldeira-Leggett independent-oscillator boundary bath), one (l, m) channel:

    S = (1/2) Int dt Int_{r* > r*_w} dr* [ (d_t X)^2 - (d_r* X)^2 ]
        + Int dt { Sum_n [ (1/2) qdot_n^2 - (1/2) nu_n^2 q_n^2 ] - X_w Sum_n c_n q_n - (1/2) Sum_n (c_n^2/nu_n^2) X_w^2 }

X is the near-horizon master field of the channel (potential negligible at the wall), t the
corotating Killing time (generator xi = d_t + Omega_H d_phi), so a mode e^{-i w t + i m phi} has
corotating frequency wt = w - m Omega_H.  X_w = X(t, r*_w).  The last term is the usual counterterm.

Equations of motion: qddot_n + nu_n^2 q_n = -c_n X_w and, from the boundary variation,
    d_r* X(r*_w) = Sum_n c_n q_n + (Sum_n c_n^2/nu_n^2) X_w .
With the spectral density J(nu) = (pi/2) Sum_n (c_n^2/nu_n) delta(nu - nu_n) and retarded oscillator
response, the boundary condition is d_r* X = Lambda(wt) X with
    Lambda(wt) = -(2/pi) Int_0^inf dnu J(nu) wt^2 / ( nu (nu^2 - (wt + i0)^2) ).
Writing Z = i Lambda / wt (dimensionless impedance) gives, with g(nu) = J(|nu|)/|nu| (even, >= 0),
    Z(wt) = g(wt) + (i/pi) P Int dnu g(nu)/(wt - nu)        (boundary value of a Herglotz-type function)
    Z(z)  = (i/pi) Int dnu g(nu)/(z - nu),  Im z > 0,  Re Z(z) = (1/pi) Int g(nu) Im z/|z - nu|^2 >= 0.
For X = A e^{-i wt r*} + B e^{+i wt r*} near the wall the reflection referenced at r*_w is
    R_w = B e^{i wt r*_w} / (A e^{-i wt r*_w}) = (i wt + Lambda)/(i wt - Lambda) = (1 - Z)/(1 + Z).

Families (each g >= 0, i.e. each is passive and KMS-consistent; parameters are free):
    A  Ohmic           g = gamma                      Z = gamma
    B  Drude           g = gamma W^2/(W^2 + nu^2)     Z = gamma W/(W - i z)
    C  thermal-Ohmic   g = gamma tanh(|nu|/(4 T_H))   Z = gamma + (i/pi) Int (g - gamma)/(z - nu)
    D  gapped (projector threshold)  g = gamma theta(|nu| - nu_th)
                                     Z = gamma + (i gamma/pi) [Log(z - nu_th) - Log(z + nu_th)]
Family A is the near-horizon (epsilon -> 0) membrane boundary condition of Maggio, Buoninfante,
Mazumdar & Pani 2020 (arXiv:2006.14628, Eq. 11 and Eq. 16) with gamma = eta_BH/eta = 1/(16 pi eta);
gamma = 1 is the classical horizon (R_w = 0).
"""
from __future__ import annotations

import math

import numpy as np
from scipy import integrate


# ----------------------------------------------------------------------------------------------
class WallFamily:
    name = "base"

    def __init__(self, **params):
        self.params = dict(params)

    # real-axis dissipative part g(nu) = Re Z(nu) = J(|nu|)/|nu|
    def g(self, nu):
        raise NotImplementedError

    def g_inf(self):
        return 0.0

    def Z(self, w):
        """Z on the real corotating-frequency axis (boundary value from the upper half plane)."""
        raise NotImplementedError

    def Z_uhp(self, z):
        raise NotImplementedError

    def R(self, w):
        Z = self.Z(w)
        return (1 - Z) / (1 + Z)

    def R_uhp(self, z):
        Z = self.Z_uhp(z)
        return (1 - Z) / (1 + Z)

    def J(self, nu):
        nu = np.asarray(nu, dtype=float)
        return np.abs(nu) * self.g(nu)

    def label(self):
        return self.name + "(" + ", ".join(f"{k}={v:g}" for k, v in self.params.items()) + ")"

    def free_parameters(self):
        return sorted(self.params)


class Ohmic(WallFamily):
    name = "A_ohmic"

    def g(self, nu):
        return self.params["gamma"] * np.ones_like(np.asarray(nu, dtype=float))

    def g_inf(self):
        return self.params["gamma"]

    def Z(self, w):
        return self.params["gamma"] * np.ones_like(np.asarray(w, dtype=float)) + 0j

    def Z_uhp(self, z):
        return self.params["gamma"] + 0 * np.asarray(z, dtype=complex)


class Drude(WallFamily):
    name = "B_drude"

    def g(self, nu):
        gm, W = self.params["gamma"], self.params["W"]
        nu = np.asarray(nu, dtype=float)
        return gm * W * W / (W * W + nu * nu)

    def Z(self, w):
        return self.Z_uhp(np.asarray(w, dtype=float) + 0j)

    def Z_uhp(self, z):
        gm, W = self.params["gamma"], self.params["W"]
        return gm * W / (W - 1j * np.asarray(z, dtype=complex))


class ThermalOhmic(WallFamily):
    """g = gamma tanh(|nu|/(4 T)); with Im Z dropped this would give |R| = exp(-|wt|/(2T)) at gamma = 1
    (the Boltzmann reflectivity of Oshita, Wang & Afshordi 2020), which is not causal (Paley-Wiener)."""
    name = "C_thermal_ohmic"

    def g(self, nu):
        gm, T = self.params["gamma"], self.params["T"]
        return gm * np.tanh(np.abs(np.asarray(nu, dtype=float)) / (4 * T))

    def g_inf(self):
        return self.params["gamma"]

    def _hilbert_dev(self, x):
        """(1/pi) P Int (g(nu) - gamma)/(x - nu) dnu (g - gamma ~ -2 gamma exp(-|nu|/(2T)))."""
        gm, T = self.params["gamma"], self.params["T"]
        f = lambda nu: gm * (math.tanh(abs(nu) / (4 * T)) - 1.0)
        return pv_hilbert(f, x, 200.0 * T, breaks=(0.0,))[0]

    def Z(self, w):
        w = np.atleast_1d(np.asarray(w, dtype=float))
        im = np.array([self._hilbert_dev(float(x)) for x in w])
        out = self.g(w) + 1j * im
        return out

    def Z_uhp(self, z):
        gm, T = self.params["gamma"], self.params["T"]
        z = complex(z)
        L = 200.0 * T
        f = lambda nu: gm * (math.tanh(abs(nu) / (4 * T)) - 1.0)
        re = integrate.quad(lambda nu: (f(nu) * (1j / (z - nu))).real, -L, L, limit=400,
                            points=[0.0, z.real] if abs(z.real) < L else [0.0], epsabs=1e-14, epsrel=1e-12,
                            full_output=1)[0]
        im = integrate.quad(lambda nu: (f(nu) * (1j / (z - nu))).imag, -L, L, limit=400,
                            points=[0.0, z.real] if abs(z.real) < L else [0.0], epsabs=1e-14, epsrel=1e-12,
                            full_output=1)[0]
        return gm + (re + 1j * im) / math.pi


class Gapped(WallFamily):
    """Projector-motivated threshold: edge-mode states below nu_th removed from the bath."""
    name = "D_gapped"

    def g(self, nu):
        gm, nt = self.params["gamma"], self.params["nu_th"]
        return gm * (np.abs(np.asarray(nu, dtype=float)) > nt).astype(float)

    def g_inf(self):
        return self.params["gamma"]

    def Z(self, w):
        gm, nt = self.params["gamma"], self.params["nu_th"]
        w = np.asarray(w, dtype=float)
        ratio = np.abs((w - nt) / (w + nt))
        if np.any(ratio == 0) or np.any(~np.isfinite(ratio)):
            raise ValueError("Gapped.Z evaluated exactly at the threshold, where |Im Z| is infinite")
        im = (gm / math.pi) * np.log(ratio)
        return self.g(w) + 1j * im

    def Z_uhp(self, z):
        gm, nt = self.params["gamma"], self.params["nu_th"]
        z = np.asarray(z, dtype=complex)
        return gm + (1j * gm / math.pi) * (np.log(z - nt) - np.log(z + nt))


# ----------------------------------------------------------------------------------------------
# microscopic check: discrete independent-oscillator bath -> continuum impedance
# ----------------------------------------------------------------------------------------------
def discrete_bath_Z(fam, w, nu_max, n_osc, eta):
    """Z from N discrete oscillators with c_n^2 = (2/pi) J(nu_n) nu_n dnu, retarded with w -> w + i eta.
    Lambda = Sum c_n^2 [1/nu_n^2 - 1/(nu_n^2 - (w + i eta)^2)] (counterterm included); Z = i Lambda / w."""
    dnu = nu_max / n_osc
    nu = (np.arange(n_osc) + 0.5) * dnu
    c2 = (2.0 / math.pi) * fam.J(nu) * nu * dnu
    w = np.atleast_1d(np.asarray(w, dtype=float))
    out = []
    for x in w:
        zc = x + 1j * eta
        lam = np.sum(c2 * (1.0 / nu ** 2 - 1.0 / (nu ** 2 - zc ** 2)))
        out.append(1j * lam / zc)
    return np.array(out)


# ----------------------------------------------------------------------------------------------
# KMS / fluctuation-dissipation for the bath force F = Sum c_n q_n in the Gibbs state exp(-beta K),
# K = H - Omega_H J_z (corotating, sector preserving).  Per unit frequency:
#   G_>(wt) = 2 J(|wt|) sgn(wt) (1 + n(wt)),   G_<(wt) = 2 J(|wt|) sgn(wt) n(wt),   n(x) = 1/(e^{beta x} - 1)
#   rho = G_> - G_< = 2 Im chi_F(wt) = 2 J(|wt|) sgn(wt) = 2 wt Re Z(wt)
# ----------------------------------------------------------------------------------------------
def wightman(fam, wt, T):
    wt = np.asarray(wt, dtype=float)
    beta = 1.0 / T
    x = beta * wt
    # sgn(wt)(1+n(wt)) and sgn(wt) n(wt), written in overflow-safe forms valid for both signs
    one_plus_n_s = np.where(wt > 0, 1.0 / (-np.expm1(-np.abs(x))), np.exp(-np.abs(x)) / (-np.expm1(-np.abs(x))))
    n_s = np.where(wt > 0, np.exp(-np.abs(x)) / (-np.expm1(-np.abs(x))), 1.0 / (-np.expm1(-np.abs(x))))
    Jv = fam.J(wt)
    return 2 * Jv * one_plus_n_s, 2 * Jv * n_s


def kms_fdt_check(fam, T, wgrid):
    Gg, Gl = wightman(fam, wgrid, T)
    mask = fam.J(wgrid) > 0
    if not np.any(mask):
        # J = 0 (e.g. Ohmic gamma = 0, a lossless Neumann wall): both Wightman functions vanish and
        # KMS / FDT hold trivially
        return {"kms_ratio_max_rel_err": 0.0, "fdt_max_rel_err": 0.0, "min_G_greater": float(np.min(Gg)),
                "min_G_lesser": float(np.min(Gl)), "n_superradiant_points": int(np.sum(wgrid < 0)),
                "kms_vacuous": True}
    ratio_err = np.max(np.abs(Gl[mask] / Gg[mask] - np.exp(-wgrid[mask] / T)) / np.exp(-wgrid[mask] / T))
    rho = Gg - Gl
    fdt_err = np.max(np.abs(rho - 2 * wgrid * np.real(fam.Z(wgrid))) / (1e-300 + np.max(np.abs(rho))))
    return {"kms_ratio_max_rel_err": float(ratio_err), "fdt_max_rel_err": float(fdt_err), "kms_vacuous": False,
            "min_G_greater": float(np.min(Gg)), "min_G_lesser": float(np.min(Gl)),
            "n_superradiant_points": int(np.sum(wgrid < 0))}


# ----------------------------------------------------------------------------------------------
# Kramers-Kronig and analyticity checks
# ----------------------------------------------------------------------------------------------
def pv_hilbert(f, x, L, breaks=(), odd_tail_c=None):
    """(1/pi) P Int_{-L}^{L} f(nu)/(x - nu) dnu, robust to cusps/jumps at `breaks`.

    The singular window [x - d, x + d] uses QUADPACK's Cauchy weight; the rest is split at the breaks
    and at log-spaced points.  If f ~ c/nu at large |nu| (odd tail), pass odd_tail_c = c to add the
    exact contribution of c/nu on |nu| > L, (c/pi) (1/x) ln((L - x)/(L + x)) (-> -2c/(pi L) as x -> 0).
    Returns (value, max QUADPACK error estimate)."""
    pts = sorted(set([float(b) for b in breaks if -L < b < L] + [0.0]))
    gaps = [abs(x - b) for b in pts if abs(x - b) > 1e-12]
    d = 0.5 * min([0.1] + gaps)
    err = 0.0
    sing = integrate.quad(f, x - d, x + d, weight="cauchy", wvar=x, limit=400, epsabs=1e-14, epsrel=1e-12,
                          full_output=1)
    total = -sing[0]
    err = max(err, sing[1])
    logs = [s * v for v in (0.3, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0) for s in (-1, 1)]
    cuts = sorted(set([p for p in pts + logs if -L < p < L] + [-L, L, x - d, x + d]))
    for lo, hi in zip(cuts[:-1], cuts[1:]):
        if lo >= x - d and hi <= x + d:
            continue
        r = integrate.quad(lambda nu: f(nu) / (x - nu), lo, hi, limit=400, epsabs=1e-15, epsrel=1e-12,
                           full_output=1)
        total += r[0]
        err = max(err, r[1])
    val = total / math.pi
    if odd_tail_c is not None:
        if abs(x) < 1e-12 * L:
            val += -2.0 * odd_tail_c / (math.pi * L)
        else:
            val += (odd_tail_c / math.pi) * math.log((L - x) / (L + x)) / x
    return val, err


def kk_check(fam, xs, L, breaks=(), inverse_tail_c=None):
    """Forward KK: Im Z = H[g - g_inf].  Inverse KK: Re Z - g_inf = -H[Im Z].  Max abs errors."""
    ginf = fam.g_inf()
    fwd, inv, qerr = 0.0, 0.0, 0.0
    for x in xs:
        Zx = complex(np.atleast_1d(fam.Z(np.array([x])))[0])
        h, e1 = pv_hilbert(lambda nu: float(fam.g(np.array([nu]))[0]) - ginf, x, L, breaks)
        fwd = max(fwd, abs(Zx.imag - h))
        hi, e2 = pv_hilbert(lambda nu: float(np.imag(np.atleast_1d(fam.Z(np.array([nu])))[0])), x, L, breaks,
                            odd_tail_c=inverse_tail_c)
        inv = max(inv, abs((Zx.real - ginf) + hi))
        qerr = max(qerr, e1, e2)
    return {"forward_kk_max_abs_err": fwd, "inverse_kk_max_abs_err": inv, "quad_err_estimate": qerr}


def boundary_limit_check(fam, xs, y=1e-5):
    """|Z_uhp(x + i y) - Z(x)| for small y: the real-axis Z is the boundary value of the UHP function."""
    out = 0.0
    for x in xs:
        zu = complex(np.atleast_1d(fam.Z_uhp(x + 1j * y))[0])
        zb = complex(np.atleast_1d(fam.Z(np.array([x])))[0])
        out = max(out, abs(zu - zb))
    return out


def uhp_check(fam, xs, ys):
    """Min Re Z and max |R_w| on a grid in the upper half plane; boundary-limit consistency."""
    minre, maxR = np.inf, 0.0
    for x in xs:
        for y in ys:
            Zz = complex(np.atleast_1d(fam.Z_uhp(x + 1j * y))[0])
            minre = min(minre, Zz.real)
            maxR = max(maxR, abs((1 - Zz) / (1 + Zz)))
    return {"min_ReZ_uhp": float(minre), "max_absR_uhp": float(maxR)}


def causality_kernel_drude(gamma, W, t):
    """Closed-form time-domain wall kernel for family B: R_w(w) = r_inf + residue term.
    R = (1 - Z)/(1 + Z), Z = gamma W/(W - i w)  =>  R = (W - i w - gamma W)/(W - i w + gamma W)
      = 1 - 2 gamma W/(W(1 + gamma) - i w).
    Inverse transform (1/2pi) Int R e^{-i w t} dw = delta(t) - 2 gamma W theta(t) e^{-W(1+gamma) t}."""
    t = np.asarray(t, dtype=float)
    return np.where(t >= 0, -2 * gamma * W * np.exp(-W * (1 + gamma) * np.clip(t, 0, None)), 0.0)


def paley_wiener_log_integral(T, cut):
    """Int_{-cut}^{cut} |ln|R_B(w)|| /(1 + w^2) dw for the Boltzmann modulus |R_B| = exp(-|w|/(2T)).
    Closed form (1/T) * (1/2) ln(1 + cut^2): diverges logarithmically, so no bounded analytic (causal)
    reflection in the upper half plane can have this modulus on the whole real axis."""
    return (0.5 / T) * math.log(1 + cut * cut)


def family_catalog(T_H):
    """Representative parameter sets per family used for the template (all free parameters listed)."""
    cat = []
    for gm in (0.0, 0.1, 0.5, 1.0, 2.0, 10.0):
        cat.append(Ohmic(gamma=gm))
    for gm, W in ((0.5, 0.1), (0.5, 1.0), (1.0, 0.1), (1.0, 1.0)):
        cat.append(Drude(gamma=gm, W=W))
    for gm in (0.5, 1.0):
        cat.append(ThermalOhmic(gamma=gm, T=T_H))
    for nt in (0.05, 0.2):
        cat.append(Gapped(gamma=1.0, nu_th=nt))
    return cat
