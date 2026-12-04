"""Reduced dP6 flux and LVS control for arXiv:1312.0014v2."""

from itertools import permutations
from pathlib import Path
import re

import numpy as np
from scipy.optimize import root


HERE = Path(__file__).resolve().parent
ZETA3 = 1.2020569031595942854
TWO_PI_I = 2j*np.pi
CHERN_CUBICS = {
    (0,0,3): 3, (0,1,3): 3, (0,2,3): 3, (1,2,3): 3,
    (0,3,3): 9, (1,3,3): 6, (2,3,3): 6, (3,3,3): 15,
}
K = np.zeros((4,4,4))
for key, value in CHERN_CUBICS.items():
    for perm in set(permutations(key)):
        K[perm] = value
QUAD = np.array([[0,0,0,3], [0,0,0,1.5], [0,0,0,1.5], [3,1.5,1.5,7.5]])
LINEAR = np.array([1.5, 1., 1., 2.75])
CONSTANT = -33j*ZETA3/(4*np.pi**3)
NT = np.array([1,2,0,0,2])
MT = np.array([2,2,0,0,-1])
RR = np.r_[-MT, -NT]
NS = np.r_[NT, -MT]
REDUCED = np.array([[1,0,0],[0,1,0],[0,1,0],[0,0,1]])


def read_invariants():
    row = re.compile(r"nrc\[(\d+), (\d+), (\d+), (\d+)\] = (-?\d+)")
    counts = {}
    path = HERE / "data/nrcExample1/nrcExample1_ord10.dat"
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        d1,d2,d3,d4,n = map(int, row.fullmatch(line.strip()).groups())
        d = d1,d2,d3,d4
        if not 0 < sum(d) <= 10 or d in counts:
            raise ValueError("Invalid curve degree")
        counts[d] = n
    if any(counts.get((a,c,b,d),0) != n for (a,b,c,d), n in counts.items()):
        raise ValueError("Instanton invariants must respect interchange of u2 and u3")
    return counts


COUNTS = read_invariants()


class Periods:
    def __init__(self, degree_cut, convention):
        entries = [(d,n) for d,n in COUNTS.items() if sum(d) <= degree_cut and n]
        self.d = np.array([d for d, _ in entries], dtype=float).reshape(-1,4)
        self.coefficients = np.array([n for _,n in entries],dtype=float)
        self.scale = {"printed": 1, "normalized_gv": 1/TWO_PI_I**3}[convention]

    def prepotential(self, u):
        ku = np.einsum("ijk,k->ij", K, u)
        k2 = ku@u
        classical = -u@k2/6 + u@QUAD@u/2 + LINEAR@u + CONSTANT
        f = classical
        df = -k2/2 + QUAD@u + LINEAR
        ddf = -ku + QUAD
        if len(self.d):
            d = self.d*TWO_PI_I
            q = np.exp(d@u)
            k = np.arange(1, 129)
            series = q[:, None]**k
            poly3, poly2, poly1 = tuple(series@(k.astype(float)**-n)
                                         for n in (3,2,1))
            co = self.coefficients*self.scale
            f += co@poly3
            df += (co*poly2)@d
            ddf += d.T@((co*poly1)[:,None]*d)
        return f, df, ddf, classical

    def evaluate(self, u, tau=None):
        f, df, ddf, classical = self.prepotential(u)
        pi = np.r_[1,u,2*f-u@df,df]
        jac = np.vstack([np.zeros(4),np.eye(4),df-u@ddf,ddf])
        # conj(pi) @ Sigma = (-conj(F),conj(X)).
        symplectic = np.r_[-pi[5:].conj(), pi[:5].conj()]
        norm = (1j*(symplectic@pi)).real
        if tau is None:
            tau = (RR@pi.conj())/(NS@pi.conj())
        flux = RR-tau*NS
        w = flux@pi
        d_w = flux@jac - w*(symplectic@jac)/(symplectic@pi)
        d_tau = -NS@pi-w/(tau-tau.conjugate())
        return d_w, d_tau, tau, w, norm, (f-classical)/f


def unpack(x):
    return REDUCED@(x[:3]+1j*x[3:])


def residual(x, periods):
    if np.min(x[3:]) < 0.02:
        return np.ones(6)*(100+np.linalg.norm(x))
    dw, *_ = periods.evaluate(unpack(x))
    reduced = REDUCED.T@dw
    return np.r_[reduced.real,reduced.imag]


def describe(x, periods, tau=None):
    z = unpack(x)
    dw, dt, tau, w, norm, delta = periods.evaluate(z, tau)
    return {
        "u": [[float(s.real),float(s.imag)] for s in z],
        "tau": [float(tau.real),float(tau.imag)], "g_s": float(1/tau.imag),
        "W0": [float(w.real),float(w.imag)], "W0_abs": float(abs(w)),
        "period_norm": float(norm), "max_F_residual": float(max(np.max(np.abs(dw)),abs(dt))),
        "abs_instanton_fraction": float(abs(delta)),
    }


def scan_classical(trials=4500, seed=2303):
    """Enumerate local roots in a finite seeded start box, not a global flux scan."""
    rng = np.random.default_rng(seed)
    periods = Periods(0, "printed")
    found = []
    for _ in range(trials):
        x0 = np.r_[rng.uniform(-2,2,3), np.exp(rng.uniform(np.log(.12),np.log(2.5),3))]
        s = root(residual, x0, args=(periods,), options={"maxfev": 130, "xtol": 1e-10})
        if np.linalg.norm(s.fun) > 1e-8 or any(np.linalg.norm(s.x-k)<1e-5 for k in found):
            continue
        r = describe(s.x, periods)
        if r["tau"][1] > 0 and r["period_norm"] > 0:
            found.append(s.x)
    return sorted(found,key=lambda x: abs(complex(*describe(x,periods)["W0"])-complex(-120.3,-38.86)))


def try_instantons(trials=320, seed=2303):
    """Direct finite multistart with the two recorded normalizations at degree 2."""
    rng = np.random.default_rng(seed)
    starts = [np.r_[rng.uniform(-1.5, 1.5, 3), np.exp(rng.uniform(-1.4, 0.8, 3))]
              for _ in range(trials)]
    report = {}
    for convention in ("printed", "normalized_gv"):
        periods = Periods(2, convention)
        solutions = []
        for x0 in starts:
            s = root(residual, x0, args=(periods,), options={"maxfev": 150, "xtol": 1e-10})
            if np.linalg.norm(s.fun) > 1e-8 or any(np.linalg.norm(s.x-x)<1e-5 for x in solutions):
                continue
            summary = describe(s.x, periods)
            if summary["period_norm"] > 0 and summary["tau"][1] > 0:
                solutions.append(s.x)
        report[convention] = solutions
    return report


def lvs_control(gs=.29, w=126.5, prefactor=.2):
    """Evaluate Sec. 4.2 using the published flux data as conditional inputs."""
    lam = np.sqrt(2/3)/3
    xi = 132*ZETA3/(2*(2*np.pi)**3)
    a = 2*np.pi
    tau_leading = (xi/(2*lam*gs**1.5))**(2/3)
    volume_leading = 3*lam*w*np.sqrt(tau_leading)*np.exp(a*tau_leading)/(4*a*prefactor)

    def components(tau, logv, p):
        volume = np.exp(logv)
        log_ratio = logv-np.log(w)
        expo = np.exp(-a*tau)
        # Strip w^2/V^3 to avoid underflow and poorly conditioned gradients.
        v = np.array([
            8*(a*prefactor)**2*np.sqrt(tau)*expo**2*volume**2/(3*lam*w**2),
            -4*a*prefactor*tau*expo*volume/w,
            3*xi/(4*gs**1.5),
            p*volume**(1/3)/log_ratio**2,
        ])
        slopes = np.array([[.5/tau-2*a, -1], [1/tau-a, -2], [0, -3],
                           [0, -8/3-2/log_ratio]])
        slope_derivatives = np.array([[-.5/tau**2, 0], [-1/tau**2, 0],
                                      [0, 0], [0, 2/log_ratio**2]])
        return v, slopes, slope_derivatives

    def equation(x):
        v, slopes, _ = components(*x)
        return np.r_[v@slopes, sum(v)]

    s = root(equation, [tau_leading, np.log(volume_leading), .2], options={"xtol": 1e-12})
    if np.linalg.norm(equation(s.x), np.inf) > 1e-10:
        raise ValueError("Reduced Minkowski root was not resolved")
    tau, logv, p = s.x
    v, slopes, slope_derivatives = components(tau, logv, p)
    hessian = slopes.T@(v[:,None]*slopes) + np.diag(v@slope_derivatives)
    return {"inputs": {"g_s": gs, "W0_abs": w, "As": prefactor, "lambda": float(lam),
                       "xi": xi},
            "leading": {"tau_s": float(tau_leading), "volume_times_As": float(volume_leading*prefactor)},
            "tuned_minkowski_reduced": {
                "tau_s": float(tau), "volume": float(np.exp(logv)), "p": float(p),
                "scaled_gradient_and_energy_max": float(np.linalg.norm(equation(s.x), np.inf)),
                "scaled_hessian_eigenvalues": np.linalg.eigvalsh(hessian).tolist(),
            }}


def reduce_dilaton(tau, w):
    """Bring tau to the SL(2,Z) fundamental domain, tracking W and flux transformation."""
    matrix = np.eye(2, dtype=np.int64)
    for _ in range(30):
        shift = int(np.floor(tau.real+.5))
        tau -= shift
        matrix = np.array([[1,-shift], [0,1]])@matrix
        if abs(tau) >= 1-1e-14:
            return tau, w, matrix.tolist()
        w /= tau
        tau = -1/tau
        matrix = np.array([[0,-1],[1,0]])@matrix
    raise ValueError("Dilaton reduction did not terminate")


PAPER_SEED = np.array([1.13,-.327,-.583,.473,2.02,.103])
PAPER_TAU = -1.5+3.44j


def independent_fixed_point(cut, convention, x=PAPER_SEED, tau=PAPER_TAU):
    """Evaluate scalar periods and differentiate independently at fixed tau."""
    import mpmath as mp

    with mp.workdps(30):
        j = mp.j
        a,b,c,d = [mp.mpc(complex(z)) for z in unpack(x)]
        u = (a,b,c,d)
        imag = complex(tau)
        tau = mp.mpc(imag)
        co = 1 if convention == "printed" else (2*mp.pi*j)**-3

        def prepot(a,b,c,d):
            poly = (-mp.mpf("1.5")*a*a*d - 3*(a*b+a*c+b*c)*d
                    -(mp.mpf("4.5")*a+3*b+3*c)*d*d - mp.mpf("2.5")*d*d*d
                    +(3*a+mp.mpf("1.5")*(b+c))*d+mp.mpf("3.75")*d*d
                    +mp.mpf("1.5")*a+b+c+mp.mpf("2.75")*d
                    -33*j*mp.zeta(3)/(4*mp.pi**3))
            return poly + co*mp.fsum(
                int(n)*mp.polylog(3,mp.exp(2*mp.pi*j*(r*a+s*b+t*c+v*d)))
                for (r,s,t,v),n in COUNTS.items() if 0 < r+s+t+v <= cut and n
            )

        def periods(us):
            fd = [mp.diff(prepot,us,tuple(int(i == k) for i in range(4))) for k in range(4)]
            return [1,*us,2*prepot(*us)-sum(x*y for x,y in zip(us,fd)),*fd]

        base = periods(u)
        dual = [-mp.conj(z) for z in base[5:]]+[mp.conj(z) for z in base[:5]]
        norm = j*sum(x*y for x,y in zip(dual,base))
        f = [int(r)-tau*int(h) for r,h in zip(RR,NS)]
        w = sum(x*y for x,y in zip(f,base))
        d_tau = -sum(int(h)*p for h,p in zip(NS,base))-w/(tau-mp.conj(tau))

        def holomorphic_combination(*us):
            p = periods(us)
            return sum((r-w*j*s/norm)*v for r,s,v in zip(f,dual,p))

        dw = [mp.diff(holomorphic_combination,u,tuple(int(i == k) for i in range(4)))
              for k in range(4)]
        return {"W_fixed_tau": [float(w.real),float(w.imag)],
                "period_norm": float(norm.real),
                "max_F_residual_fixed_tau": float(max(abs(d_tau), *(abs(z) for z in dw)))}


def independent_lvs_hessian(result):
    import mpmath as mp
    special = result["tuned_minkowski_reduced"]
    inputs = result["inputs"]
    with mp.workdps(30):
        x = mp.mpf(special["tau_s"])
        y = mp.log(special["volume"])
        p = mp.mpf(special["p"])
        w = mp.mpf(inputs["W0_abs"])
        gs, A, lam, xi = [mp.mpf(inputs[k]) for k in ("g_s", "As", "lambda", "xi")]
        a = 2*mp.pi

        def v(tau, log_volume):
            v = mp.exp(log_volume)
            q = mp.exp(-a*tau)
            return (8*(a*A*q)**2*mp.sqrt(tau)/(3*lam*v) - 4*a*A*w*q*tau/(v*v)
                    + 3*xi*w*w/(4*gs**mp.mpf("1.5")*v**3)
                    + p*w*w/(v**(mp.mpf(8)/3)*(log_volume-mp.log(w))**2))

        hessian = mp.matrix([
            [mp.diff(v,(x,y),(2,0)), mp.diff(v,(x,y),(1,1))],
            [mp.diff(v,(x,y),(1,1)), mp.diff(v,(x,y),(0,2))],
        ])*mp.exp(3*y)/(w*w)
        return [float(eig) for eig in mp.eigsy(hessian,eigvals_only=True)]
