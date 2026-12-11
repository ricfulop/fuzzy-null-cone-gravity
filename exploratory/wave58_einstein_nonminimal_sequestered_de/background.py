"""Exact flat scalar-tensor FLRW equations in N=log(a) and H100 units."""
import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

ORH2 = 2.4728e-5 * (1 + .2271 * 3.044)
N_INITIAL = -math.log1p(1e11)
N_BBN = -math.log1p(1e9)
H100_PER_YEAR = 100 / 3.0856775814913673e19 * (365.25 * 86400)


class EvolutionError(ValueError):
    pass


class Background:
    def __init__(self, wm, initial_v, xi, phi_i, fraction, family, precise=False):
        self.wm, self.xi = wm, xi
        self.offset = initial_v * (1 - fraction)
        if family == "pnGB":
            height = initial_v * fraction / (1 + math.cos(phi_i))
            self.potential = lambda p: (self.offset + height*(1+np.cos(p)), -height*np.sin(p))
        else:
            coef = initial_v * fraction / phi_i**2
            self.potential = lambda p: (self.offset + coef*p*p, 2*coef*p)
        self.sol = solve_ivp(self.rhs, (N_INITIAL, 0), (phi_i, 0.), method="DOP853",
                             rtol=2e-10 if precise else 3e-8,
                             atol=6e-12 if precise else 2e-10,
                             dense_output=True, max_step=.45 if precise else 1.6)
        if not self.sol.success:
            raise EvolutionError(self.sol.message)
        self.present = self.point(0.)
        self.F0, self.H0 = float(self.present[2]), float(np.sqrt(self.present[4]))

    def quantities(self, n, p, y, checked=False):
        m = self.wm*np.exp(-3*n)
        r = ORH2*np.exp(-4*n)
        F, Fp, Fpp = 1 + self.xi*p*p, 2*self.xi*p, 2*self.xi
        v, vp = self.potential(p)
        den = F + Fp*y - y*y/6
        h2 = (m+r+v)/den
        if checked and (F <= 0 or den <= .02 or h2 <= 0):
            raise EvolutionError("singular or nonexpanding solution")
        X = -( (3*m+4*r)/h2 + (1+Fpp)*y*y - 4*Fp*y - 3*Fp*vp/h2 + 6*Fp*Fp )/(2*F+3*Fp*Fp)
        dy = -(3+X)*y - 3*vp/h2 + 3*Fp*(2+X)
        return F, Fp, h2, X, dy, m, r, den

    def rhs(self, n, state):
        p, y = state
        return y, self.quantities(n, p, y, checked=True)[4]

    def point(self, n):
        n = np.asarray(n)
        if np.any(n < N_INITIAL) or np.any(n > 1e-14):
            raise EvolutionError("query outside integrated interval")
        p, y = self.sol.sol(n)
        return p, y, *self.quantities(n, p, y)

    def h2(self, z):
        # Frozen radiation-era extension covers the integral from a=0.
        n = -np.log1p(z)
        p, y = self.sol.sol(np.maximum(n, N_INITIAL))
        return self.quantities(n, p, y)[2]

    @staticmethod
    def geff(F, fp):
        return (2*F+4*fp*fp)/(F*(2*F+3*fp*fp))

    def constraints(self):
        p, y, F, fp, h2, _, _, _, _, _ = self.present
        F_n, fp_n = fp*y, 2*self.xi*y
        dA = 2*F_n+8*fp*fp_n
        dB = 2*F_n+6*fp*fp_n
        log_G_n = dA/(2*F+4*fp*fp)-dB/(2*F+3*fp*fp)-F_n/F
        _, _, fb, fpb, *_ = self.point(N_BBN)
        h_early = self.h2(np.array([1090., 1e9]))
        standard = self.wm*(1+np.array([1090., 1e9]))**3+ORH2*(1+np.array([1090., 1e9]))**4
        return np.array([fp*fp/(F+2*fp*fp),
                         log_G_n*np.sqrt(h2)*H100_PER_YEAR,
                         self.geff(fb, fpb)/self.geff(F, fp)-1,
                         F/fb-1, *(h_early*self.F0/standard-1)])

    def local_response(self):
        """Linearized, constant-density Sun in the light exterior limit."""
        _, _, F, fp, *_ = self.present
        fpp = 2*self.xi
        K = (F+1.5*fp*fp)/F**2
        Kp = (fp+3*fp*fpp)/F**2-2*(F+1.5*fp*fp)*fp/F**3
        A = F**(-.5)
        Ap = -.5*fp*F**(-1.5)
        App = .75*fp*fp*F**(-2.5)-.5*fpp*F**(-1.5)
        A_chichi = App/K-.5*Ap*Kp/K**2
        # rho_E = A rho_* and rho_E R_E^2/Mp^2 = 6 Phi_E.
        compactness = 2.12e-6
        mu2 = 6*compactness*A_chichi/A
        if abs(mu2) >= .001:
            raise EvolutionError("linear Sun expansion outside range")
        # Series of 3*(1-tanh(mu)/mu)/mu^2, analytic through mu^2=0.
        charge_ratio = 1-2*mu2/5+17*mu2**2/105
        return {"surface_potential":compactness, "m_density_squared_R_squared":float(mu2),
                "charge_over_unscreened":float(charge_ratio),
                "einstein_dlnA_dchi":float(Ap/(A*np.sqrt(K)))}

    def apparent(self, n):
        _, _, _, _, h2, X, _, m, r, _ = self.point(n)
        rho = self.F0*h2-m-r
        derivative = 2*self.F0*h2*X+3*m+4*r
        return rho, derivative

    def stability(self, trace=False):
        # Check integration knots, a dense redshift grid, and local extrema
        # using stationary points of F (F'=0 or phi_N=0).
        low = -math.log1p(1100.)
        n = np.linspace(low, 0., 1401)
        p, y, F, fp, _, _, _, _, _, den = self.point(n)
        points = [low, 0.]
        for values, index in ((p, 0), (y, 1)):
            for i in np.flatnonzero(values[:-1]*values[1:] < 0):
                points.append(brentq(lambda x: self.sol.sol(x)[index], n[i], n[i+1]))
        fmin = min(float(np.min(F)), float(np.min(self.point(points)[2])))
        # Qs is the specified Einstein-frame positivity combination,
        # not the zeta kinetic normalization at phi_N=0.
        qsmin = min(float(np.min(F+1.5*fp*fp)),
                    float(np.min(self.point(points)[2]+1.5*self.point(points)[3]**2)))
        late = np.linspace(-math.log1p(3.), 0, 501)
        rho, deriv = self.apparent(late)
        roots = []
        for i in np.flatnonzero(deriv[:-1]*deriv[1:] < 0.):
            at = brentq(lambda x: self.apparent(x)[1], late[i], late[i+1], xtol=3e-13)
            if min(rho[i], rho[i+1], self.apparent(at)[0]) > 0:
                roots.append(float(np.expm1(-at)))
        physical = rho > 0
        w = -1-deriv[physical]/(3*rho[physical])
        z = np.array([0., .5, 1., 2., 5., 10., 20., 1100.])
        _, _, fs, fps, *_ = self.point(-np.log1p(z))
        # Light-scalar, high-k limit for Phi/Psi in Jordan Newtonian gauge.
        slip = (fs+fps*fps)/(fs+2*fps*fps)
        out = {"qt_min": fmin, "qs_min": qsmin, "den_min": float(np.min(den)),
               "stable": bool(fmin > 0 and qsmin > 0 and np.min(den) > 0),
               "cs_squared": 1, "ct_squared": 1, "crossings_z": roots,
               "w_min_z_le_3": float(min(w)) if len(w) else None,
               "w0": float(-1-deriv[-1]/(3*rho[-1])) if rho[-1] > 0 else None,
               "offset_H100_squared": self.offset, "H0_km_s_Mpc": 100*self.H0,
               "gamma_abs": float(self.constraints()[0]), "gdot_per_year": float(self.constraints()[1]),
               "bbn_unscreened_shift": float(self.constraints()[2]),
               "bbn_tensor_shift": float(self.constraints()[3]),
               "H2_early_shift": self.constraints()[4:].tolist(),
               "predictions": {"z": z.tolist(), "GW_over_EM": np.sqrt(self.F0/fs).tolist(),
                               "eta_Phi_over_Psi_high_k": slip.tolist()}}
        if trace:
            rho_min = 1e-6*float(rho[-1])
            out["trace"] = {"z": np.expm1(-late).tolist(), "F": self.point(late)[2].tolist(),
                            "w_apparent": [float(-1-d/(3*r)) if r > rho_min else None
                                           for r, d in zip(rho, deriv)]}
        return out


def interpolant_floors(solution):
    # A DOP853 step is nested in x and (1-x), both in [0,1].
    # Its maximum absolute phi cannot exceed the absolute initial
    # value plus the sum of the absolute dense-output coefficients.
    lower = -math.log1p(1100)
    phi_bounds = [abs(step.y_old[0])+sum(abs(step.F[:,0]))
                  for step in solution.sol.sol.interpolants if step.t >= lower]
    phi_max = max(phi_bounds)
    xi = solution.xi
    qs_coefficient = xi+6*xi*xi
    return {"phi_abs_upper": float(phi_max), "qt_lower": float(1+min(0,xi)*phi_max**2),
            "qs_lower": float(1+min(0,qs_coefficient)*phi_max**2)}


def example_grid():
    from verdict import ROOT, load
    d = load(ROOT/"design_gate.json")
    rows = {}
    for model in d["models"]:
        sign, family = model.split("_")
        for mag in (.001, .005, .015, .03):
            for frac in ((1.15, 1.6) if family == "ads" else (.35, .85)):
                for phi in (.6, 1.2, 1.8):
                    label = f"{model}:{mag}:{frac}:{phi}"
                    try:
                        solution = Background(.143, .37, mag if sign == "plus" else -mag, phi, frac, family)
                        rows[label] = solution.stability()
                    except EvolutionError as error:
                        rows[label] = {"failure": str(error)}
    candidates = [key for key in rows if rows[key].get("stable") and rows[key]["crossings_z"]]
    # Plot one reproducible crossing per model, preferring lower couplings.
    traces = {}
    for model in d["models"]:
        labels = [key for key in candidates if key.startswith(model+":")]
        if labels:
            key = labels[0]
            name, mag, frac, phi = key.split(":")
            sign, family = name.split("_")
            sol = Background(.143, .37, float(mag)*(1 if sign == "plus" else -1),
                             float(phi), float(frac), family, precise=True)
            traces[key] = sol.stability(trace=True)
            traces[key]["continuous_interpolant_bounds"] = interpolant_floors(sol)
    return {"grid": rows, "crossing_candidates": candidates, "refined_crossing_traces": traces}
