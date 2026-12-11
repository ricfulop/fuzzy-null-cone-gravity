"""Flat FLRW in N = log(a), with densities in 3 M_P^2 H100^2 units."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

C = 299792.458
OG = 2.4728e-5
OR = OG * (1 + .2271 * 3.044)
A_EARLY = 1e-8
CONCEPTS = ("C-I", "C-II", "C-III")


class Background:
    def __init__(self, model, parameters, precise=False):
        self.model = model
        self.oc = parameters["omega_c"]
        self.h = parameters["h"]
        self.ob = parameters.get("omega_b", .02223)
        self.v0 = self.h**2 - self.oc - self.ob - OR
        self.beta = parameters["beta"] if model in CONCEPTS else 0.
        self.w0 = parameters["w0"] if model == "CPL" else -1.
        self.wa = parameters["wa"] if model == "CPL" else 0.
        self.start = np.log(A_EARLY)
        self.solution = None
        if model in CONCEPTS and self.beta:
            # Evolve comoving CDM and ln(V/V0) to avoid large scaling ratios.
            self.solution = solve_ivp(
                self.rhs, (0., self.start), (self.oc, 0.), dense_output=True,
                method="DOP853", rtol=3e-12 if precise else 2e-9,
                atol=2e-13 if precise else 2e-11, max_step=.22 if precise else .75)
            if not self.solution.success:
                raise ValueError(self.solution.message)
        self.early_matter = self.oc + self.ob if self.solution is None else (
            float(self.solution.y[0, -1]) + self.ob)

    def rate(self, q):
        area_rate = 1 + q
        if self.model == "C-II":
            # At common temperature, normalized total entropy production.
            return self.beta * area_rate**2
        if self.model == "C-III":
            return self.beta * area_rate * q
        return self.beta * area_rate

    def rhs(self, n, state):
        a = np.exp(n)
        c, b, r = state[0]/a**3, self.ob/a**3, OR/a**4
        v = self.v0 * np.exp(state[1])
        q = -1 + (1.5*(c+b) + 2*r)/(c+b+r+v)
        rate = self.rate(q)
        return a**3*v*rate, -rate

    def at(self, a):
        a = np.asarray(a)
        c, b, r = self.oc/a**3, self.ob/a**3, OR/a**4
        w = self.w0 + self.wa*(1-a)
        v = self.v0 * np.exp(-3*((1+self.w0+self.wa)*np.log(a) + self.wa*(1-a)))
        if self.solution is not None:
            n = np.log(a)
            x, lv = self.solution.sol(np.clip(n, self.start, 0))
            # Early radiation-era power-law continuation. The CDM transfer
            # approaches zero in comoving units at the matching endpoint.
            early_rate = self.rate(1.)
            c = x/a**3
            v = self.v0 * np.exp(lv - early_rate*np.minimum(0., n-self.start))
        h2 = c+b+r+v
        q = -1 + (1.5*(c+b+(1+w)*v)+2*r)/h2
        j = v*self.rate(q)
        return c, b, r, v, h2, q, j

    def h2(self, z):
        return self.at(1/(1+np.asarray(z)))[4]

    def horizon(self):
        n = np.linspace(-np.log(1101.), 0, 4401)
        c,b,r,v, h2,q,j = self.at(np.exp(n))
        crossing = [float(np.expm1(-brentq(lambda x: self.at(np.exp(x))[5], n[i], n[i+1])))
                    for i in np.flatnonzero(q[1:]*q[:-1] < 0)] if (
                        self.model == "C-III" and self.beta != 0) else []
        # Sdot_total /(2 pi / GH) = (1+q)(1+q/tau).
        min_q = float(q.min())
        return {"gsl_min": float(np.min((1+q)**2)), "density_min": float(np.min([c,b,r,v])),
                "crossings": crossing, "gsl_temperature_ratio_min_sampled": max(0., -min_q),
                "early_vacuum_fraction": float(v[0]/h2[0]), "q0": float(q[-1]),
                "q_max": float(max(q)), "z_gsl_max": 1100}
