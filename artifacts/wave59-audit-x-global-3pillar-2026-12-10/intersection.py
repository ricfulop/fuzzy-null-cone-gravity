"""Independent running and Sobol predicates for the frozen benchmark."""
from itertools import product
from math import exp, log, pi, sqrt
from pathlib import Path
import json

import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq, minimize_scalar
from scipy.stats import qmc

REPO = Path(__file__).resolve().parents[2]
MP = 2.43536e18
IR = 91.1876
TOP = 172.57
HIGGS = 125.20
AS = .118
LOOP = 16*pi*pi
A48 = 4.732563972775e16
LC = A48*sqrt(292/411)
UC = 4.7600484203797672e16*sqrt(292/411)
NU = sqrt(7.49e-5) + sqrt(2.513e-3)
ORIG_B = np.array([4.1, -19/6, -7.])
ORIG_C = np.array([[199/50, 27/10, 44/5], [9/10, 35/6, 12],
                   [11/10, 9/2, -26]])
YUK = np.array([1.7, 1.5, 2])
ADJ = np.array([0., 2., 3.])


def charged_increment(dim, casimir, dynkin, multiplicity, scalar=False):
    """Dynkin indices include spectator dimensions after this conversion."""
    index = np.array(dynkin) * np.prod(dim) / np.array(dim)
    casimir = np.array(casimir)
    cross = 4*np.outer(index, casimir)
    cross += np.diag(index*ADJ*(2/3 if scalar else 20/3))
    return multiplicity * index * (1/3 if scalar else 4/3), multiplicity*cross


PHI = charged_increment((1,2,1), (.15,.75,0), (.15,.5,0), 1, scalar=True)
D = charged_increment((1,1,3), (1/15,0,4/3), (1/15,0,.5), 2)
Q = charged_increment((1,2,3), (1/60,.75,4/3), (1/60,.5,.5), 2)


def evolve(alpha, md, mt, mh, *, jump=.05, corrected=False, end=MP, catalog=None):
    g = np.sqrt(4*pi*np.array([5/(3*127.95*(1-.23122)), 1/(127.95*.23122), alpha]))
    yt_approx = sqrt(2)*mt/246.22*(1-4*alpha/(3*pi))
    gauge = lambda g, yt, b, c: g**3*(b+(c@(g*g)-YUK*yt*yt)/LOOP)/LOOP
    if catalog is not None:
        yt_approx = .935
    low = solve_ivp(lambda _, gs: gauge(gs,yt_approx,ORIG_B,ORIG_C), (log(IR),log(mt)), g,
                    method="RK45", rtol=3e-11, atol=1e-13)
    y = np.r_[low.y[:,-1],
              .93690+.00556*(mt-173.34)-.00042*(alpha-.1184)/.0007,
              .12604+.00206*(mh-125.15)-.00004*(mt-173.34)]
    tags = [(1e8,"S"), (2e8,"P"), (8e8,"P"), (md,"D"), (12*md,"Q")]
    if catalog is not None:
        tags = [(1e8, "catalog")]
    b, c = ORIG_B.copy(), ORIG_C.copy()
    ymin, amax = float(y[4]), float(max(y[:3]**2)/(4*pi))
    segments = []
    start = log(mt)
    portal = 0.

    def flow(_, z):
        ga = z[:3]
        yt, h = z[3:]
        x, w, s = ga**2
        x *= .6
        t = yt**2
        dy1 = t*4.5 - (8*s+2.25*w+17*x/12)
        dy2 = (-12*t*t + t*(36*s+225*w/16+131*x/16-12*h) + 6*h*h
               -108*s*s + s*(9*w+19*x/9) -23*w*w/4 -3*w*x/4+1187*x*x/216)
        dh1 = 24*h*h + h*(12*t-9*w-3*x)-6*t*t + 3*(2*w*w+(w+x)**2)/8 + portal
        dh2 = (-312*h**3 + h*h*(-144*t+108*w+36*x)
               + h*(-3*t*t+t*(80*s+22.5*w+85*x/6)-73*w*w/8+39*w*x/4+629*x*x/24)
               + t*t*(30*t-32*s-8*x/3) + t*(-9*w*w/4+21*w*x/2-19*x*x/4)
               + (305*w**3-289*w*w*x/3-559*w*x*x/3-379*x**3/3)/16)
        return np.r_[gauge(ga, yt, b, c), yt*(dy1+dy2/LOOP)/LOOP, (dh1+dh2/LOOP)/LOOP]

    for scale, tag in sorted((t for t in tags if t[0] < end)) + [(end, "END")]:
        stop = log(scale)
        if stop > start:
            flow_segment = solve_ivp(flow, (start, stop), y, method="RK45",
                                     rtol=3e-10, atol=2e-12, dense_output=True)
            if not flow_segment.success:
                return None
            sample = flow_segment.sol(np.linspace(start, stop, 65))
            ymin = min(ymin, float(np.min(sample[4])))
            amax = max(amax, float(np.max(sample[:3]**2)/(4*pi)))
            y = flow_segment.y[:,-1]
            segments.append((start, stop, flow_segment.sol))
        start = stop
        if tag == "catalog":
            b, c, has_jump = catalog
            if has_jump:
                y[4] += jump
                portal = 2*5e-7*jump
        if tag == "S":
            y[4] += jump
            portal = 2*5e-7*jump
        if tag in ("P", "D", "Q"):
            db, dc = {"P": PHI, "D": D, "Q": Q}[tag]
            b += db
            c += dc
            if tag == "D" and not corrected:
                c[0,0] -= 2*(4/75-4/150)
    # The reference samples the high-energy flow through the reduced Planck scale.
    if catalog is not None:
        return (None, None, ymin, amax)
    high_sol = segments[-1][2]
    if end < max(12*md, 1e12):
        return (None, None, ymin, amax)
    lo = log(max(12*md, 1e12))
    hi = log(end)
    delta = lambda t: float(high_sol(t)[0]-high_sol(t)[1])
    if delta(lo)*delta(hi) >= 0:
        return (None, None, ymin, amax)
    cross = brentq(delta, lo, hi, xtol=1e-12)
    inv = 4*pi/high_sol(cross)[:3]**2
    return (exp(cross), float(inv[2]-inv[0]), ymin, amax)


def tune(alpha, mt=TOP, mh=HIGGS, **options):
    def trial(logmass):
        return evolve(alpha, 10**logmass, mt, mh, **options)
    interval = (6.5,11.5)
    left, right = (trial(x) for x in interval)
    if left is None or right is None or left[1] is None or right[1] is None or left[1]*right[1] > 0:
        return None, None
    mass = brentq(lambda x: trial(x)[1], *interval, xtol=1e-10)
    return 10**mass, trial(mass)


def plateau(xi, n):
    a = 1+6*xi
    end = 16*xi/(1+sqrt(1+32*a*xi))
    efolds = lambda x: (a*(x-end)+(1-a)*log((1+x)/(1+end)))/(8*xi)
    x = brentq(lambda x: efolds(x)-n, end, 120)
    ep = 8*xi/(x*(1+a*x))
    deriv = -8*xi*(1+x)*(1+2*a*x)/(x*(1+a*x)**2)
    return 1-2*ep+deriv, 16*ep, (5e-7/4)*(x/(xi*(1+x)))**2/(24*pi*pi*ep)


def litim_roots(xi):
    # For t = 1-2 lambda, multiply the fixed-point residual by 12*pi*t.
    coefficient = 31+6*xi
    roots = np.roots([-2*coefficient, 52+2*coefficient-411, -22])
    physical = []
    for t in roots:
        if abs(t.imag) >= 1e-12 or t.real <= 0:
            continue
        beta = (coefficient-26/t.real)/(6*pi)
        if beta < -1e-10:
            physical.append({"lambda":(1-float(t.real))/2, "g":float(-2/beta)})
    return physical


def frg():
    def roots(shape, xi):
        matter = 51+6*xi
        if shape == "Litim":
            return [root["lambda"] for root in litim_roots(xi)]

        def moments(t):
            def integrand(z, dimension):
                denominator = -np.expm1(-z)
                p = z/denominator
                return z**(dimension-1)*p*p*np.exp(-z)/(p+t-1)
            return [quad(integrand, 0, 80, args=(n,), epsabs=2e-9)[0] for n in (1,2)]

        p10, p20 = moments(1)
        def functions(t):
            p1, p2 = moments(t)
            return -26*p1+(matter-20)*p10, 10*p2-137*p20

        def residual(t):
            beta, constant = functions(t)
            return (1-t)*beta+3*constant
        grid = np.geomspace(1e-5, 1000, 220)
        brackets = ((a,b) for a,b in zip(grid[:-1],grid[1:]) if residual(a)*residual(b) < 0)
        cand = (brentq(residual,a,b) for a,b in brackets)
        return [(1-t)/2 for t in cand if functions(t)[0] < 0]
    xi = 60
    n = 55
    ns, tensor, amplitude = plateau(xi-4,n)
    return {"B_tot_canonical": 5+6*38.3,
            "canonical_roots": {shape: roots(shape, 38.3) for shape in ("Litim","exponential")},
            "at_positive_plateau_lower_edge": {s: roots(s,5) for s in ("Litim","exponential")},
            "high_xi_witness": {"xi_inf":xi,"Litim":litim_roots(xi),
                                "exponential":roots("exponential",xi),
                                "lambda_S_for_As_2p1e_9":5e-7*2.1e-9/amplitude,
                                "n_s":ns,"r":tensor,"Lambda_uni_vac_GeV":MP/(xi-4)},
            "Litim_reentry_xi_inf_strict_floor":(26*137/10-31)/6,
            "negative_control": {s: roots(s,-10) for s in ("Litim","exponential")}}


def scan(dim, rg, *, k_limits=(32,512), xi_limits=(-10,100), a_limits=(.114,.122),
         k_floor=128, prior_halfwidth=.0027, mr_factor=0, xi_floor=1., lcdm_cap=.0642,
         audit_as=False):
    low = [LC,14,k_limits[0],xi_limits[0],.04,a_limits[0]]
    high = [UC,17,k_limits[1],xi_limits[1],.25,a_limits[1]]
    if dim == 7:
        low = [292,1e16] + low[1:]
        high = [600,8e16] + high[1:]
    points = qmc.scale(qmc.Sobol(dim, scramble=False).random_base2(16),low,high).T
    lam, lm, k, xi, nu, a = points[-6:]
    mass = 10**lm
    rg = np.array(rg)
    mu, h, worst, ga = (np.interp(a, rg[:,0], rg[:, j]) for j in (1,2,3,4))
    base = ((k>=k_floor)&(mass>=np.maximum(3.29e15,mr_factor*mu))&(mass<=lam)
            &(abs(a-AS)<=prior_halfwidth)&(mu>1.11e16)&(mu<lam)&(h>0)&(worst>0)&(ga<1)
            &(xi>=4+xi_floor)&((xi-4)*lam<MP))
    if dim == 7:
        base &= abs(lam/(A48*np.sqrt(292/points[0]))-1)<=.05
    core = base&(nu>=NU)&(nu<=.1630)
    lcdm = base&(nu>=NU)&(nu<=lcdm_cap)
    result = {"core": int(core.sum()), "lcdm": int(lcdm.sum()),
              "ratio": round(core.sum()/lcdm.sum(),6) if lcdm.any() else None}
    if audit_as:
        result["archived_as_mask"] = int((core & (xi <= -5.765718954248769)).sum())
        roots = [litim_roots(float(value)) for value in xi[core]]
        result["pointwise_litim_as"] = sum(bool(row) for row in roots)
        result["pointwise_litim_g_le_1"] = sum(any(root["g"]<=1 for root in row) for row in roots)
    return result


def intersect():
    table = []
    for a in np.unique(np.r_[np.linspace(.114,.122,41), np.linspace(.111,.125,29)]):
        md, point = tune(float(a))
        if point is None:
            continue
        worst = evolve(float(a), md, TOP+.87, HIGGS-.33)
        table.append([a,point[0],point[2],worst[2],point[3]])
    frozen = [v for v in table if .114-1e-12 <= v[0] <= .122+1e-12
              and abs((v[0]-.114)/.0002-round((v[0]-.114)/.0002))<1e-8]
    central = tune(AS)[1]
    corrected = tune(AS, corrected=True)[1]
    extremes = [tune(AS+a*.0009,TOP+b*.29,HIGGS+c*.11)[1]
                for a,b,c in product((-3,0,3), repeat=3)]
    worst_alpha = min(v[3] for v in table)
    minimum_amplitude_xi = brentq(lambda x: plateau(x,50)[2]*(1e-8/5e-7)-2.30e-9, 1, 30)
    result = {"points": 65536, "M_U_GeV": central[0], "min_lambda": central[2],
              "corrected_D_beta_M_U_GeV": corrected[0],
              "corners_pass": sum(bool(1.11e16<t[0]<LC and t[2]>0 and t[3]<1) for t in extremes),
              "corner_min_lambda": min(t[2] for t in extremes), "floor_eV": NU,
              "continuum_box_neutrino_width_ratio": (.1630-NU)/(.0642-NU),
              "six": scan(6,frozen,audit_as=True), "seven": scan(7,frozen,audit_as=True),
              "six_desert": scan(6,frozen,mr_factor=1), "seven_desert": scan(7,frozen,mr_factor=1),
              "six_alternate_cmb_lcdm": scan(6,frozen,lcdm_cap=.0774),
              "six_amplitude_floor": scan(6,frozen,xi_floor=minimum_amplitude_xi),
              "minimum_xi_s_amplitude": minimum_amplitude_xi,
              "six_half_MU": scan(6,frozen,mr_factor=.5),
              "six_xi_wider": scan(6,frozen,xi_limits=(-30,160)),
              "six_K_wider": scan(6,frozen,k_limits=(16,1024)),
              "six_K_relaxed_unvalidated": scan(6,frozen,k_floor=64),
              "six_alpha_wider_same_gate": scan(6,table,a_limits=(.111,.125)),
              "six_alpha_wider_relaxed_gate": scan(6,table,a_limits=(.111,.125),prior_halfwidth=.007),
              "wide_alpha_tuned_range": [float(table[0][0]),float(table[-1][0])],
              "wide_alpha_min_lambda": worst_alpha,
              "wide_alpha_min_lambda_at": float(min(table,key=lambda v:v[3])[0]),
              "wide_alpha_max_gauge_alpha": max(v[4] for v in table),
              "min_lambda_jump_zero": tune(AS,jump=0.)[1][2],
              "min_lambda_jump_0p02": tune(AS,jump=.02)[1][2],
              "frg": frg()}
    result["plateau_central"] = list(plateau(34.3,55))
    # These two tests use reported model-specific receipts as scalar predicates.
    t1 = json.loads((REPO/"exploratory/wave58_einstein_nonminimal_sequestered_de/results/evidence.json").read_text())
    fits = t1["fits"]
    gaps = [float(fits["plus_quadratic"]["unscreened"]["rd_om"]["delta_chi2"])+14.138,
            float(fits["minus_pnGB"]["unscreened"]["theta_rd"]["delta_chi2"])+15.421]
    lorentz = [205959.074050806,8.194e9,1.046e6]
    walls = {"unscreened_gaps": gaps, "concept_c_joint_gaps": [11.943,13.971],
             "lorentz_residuals": lorentz}
    for dim in ("six","seven"):
        row = result[dim]
        other = [row["core"] * int(all(g <= 1 for g in gaps)),
                 row["core"] * int(all(v <= 1e-5 for v in lorentz))]
        walls[dim+"_counts"] = [row["archived_as_mask"],*other]
        walls[dim+"_pointwise_litim_counts"] = [row["pointwise_litim_as"],*other]
    result["walls"] = walls
    return result


if __name__ == "__main__":
    print(json.dumps(intersect(), indent=2, sort_keys=True))
