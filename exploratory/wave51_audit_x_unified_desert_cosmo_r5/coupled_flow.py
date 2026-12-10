"""Threshold shooting and angular positivity from the coupled tensor flow."""
from functools import lru_cache
from math import exp, hypot, log, pi, sqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root

from decay_audit import ckm

from gauge_sweep import coefficients
from mv_betas import LOOP, rhs
from mv_state import Model, phase

MP = 2.43536e18
HBAR = 6.582119569e-25
# Express the dummy scalar in units of 10^8 GeV during evolution.
DUMMY_SCALE = 1e8
NAMES = ("H", "S", "PQ", "Phi1", "Phi2")
PHYSICAL = ("H", "S", "P", "A", "B")
PAIRS = [(i,j,f"{k}_{l}") for j,l in enumerate(NAMES) for i,k in enumerate(NAMES[:j])]
DIAGONALS = ("lH", "lS", "lPQ", "lP1", "lP2")


def unscale(name):
    if name.startswith("mu"):
        return DUMMY_SCALE
    if name.startswith("m"):
        return DUMMY_SCALE**2
    return DUMMY_SCALE**3 if name == "tS" else 1


@lru_cache(maxsize=None)
def model_for(on, charm=False):
    return Model(on[0], 2*on[1], 2*on[2], on[3], on[4], on[5], charm)


def solve_segment(engine, initial, lo, hi, tol):
    x = np.array([initial.get(key,0) for key in engine.names],dtype=float)
    sol = solve_ivp(lambda _t, y: rhs(engine,y), (lo,hi), x, method="DOP853",
                    atol=tol*2e-4, rtol=tol, dense_output=True)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol


@lru_cache(maxsize=1000)
def sm_start(offsets, charm_seed):
    kt, ks, kh = offsets
    mt = 172.57+0.29*kt
    mh = 125.20+0.11*kh
    da = (0.1180+0.0009*ks-0.1184)/0.0007
    fields = {
        "g3": 1.1666+0.00314*da-0.00046*(mt-173.34),
        "yt": 0.93690+0.00556*(mt-173.34)-0.00042*da,
        "d11": 0.0156, "ytau": 0.0100,
        "lH": 0.12604+0.00206*(mh-125.15)-0.00004*(mt-173.34),
        "mH2": -0.5*(mh/DUMMY_SCALE)**2, "yc": charm_seed,
    }
    engine = model_for((False,)*6, charm=bool(charm_seed))
    if charm_seed:
        fields["Y_H_u_uR_r"] = 6.9e-6
        down = ckm() @ np.diag([1.5e-5,3.0e-4,0.0156])
        for i,left in enumerate(("u","c","t")):
            for j,right in enumerate(("dR","sR","bR")):
                real, imag = engine.y_alias[("H",left,right)]
                fields[real], fields[imag] = down[i,j].real, down[i,j].imag
    target = np.sqrt(4*pi/127.95*np.array([5/(3*(1-0.23122)),1/0.23122]))
    zlo, zhi = log(91.1876), log(mt)
    def electroweak(guess):
        proposal = {**fields,"g1":guess[0],"g2":guess[1]}
        return solve_segment(engine,proposal,zhi,zlo,3e-11).y[:2,-1]-target
    solution = root(electroweak,target, tol=3e-11)
    if np.linalg.norm(electroweak(solution.x)) > 1e-10:
        raise RuntimeError("Electroweak input matching failed")
    fields["g1"],fields["g2"] = solution.x
    return mt, mh, fields


def singlet_match(h, card):
    ls, ms = card["lambda_S"], card["M_S"]
    c, d = card["mu_3"], card["mu_HS"]
    portal = sqrt(4*ls*card["delta_lambda_H_reference"])
    vacuum = -c/(8*ls)-sqrt((c/2)**2+8*ls*ms*ms)/(4*ls)
    kappa_h = portal*vacuum+d
    kappa_s = 6*ls*vacuum+c
    x = (kappa_h/ms)**2
    z = (kappa_s/ms)*(kappa_h/ms)
    shift = x/2+((7*h-3*portal+1.5*ls+z)*x+0.5*portal*z-0.25*z*z)/LOOP
    mass_shift = (0.5*portal*ms**2-0.5*kappa_s*kappa_h+kappa_h**2)/LOOP
    return portal, ls, vacuum, shift, mass_shift


def activate(index, state, card, md, mh):
    y = card["y_mix"]
    if index == 0:
        portal, ls, vacuum, shift, mass_shift = singlet_match(state["lH"],card)
        cubic, trilinear = card["mu_3"], card["mu_HS"]
        state.update(lH=state["lH"]+shift, lHS=portal, lS=ls, mu3=cubic/DUMMY_SCALE,
                     muHS=trilinear/DUMMY_SCALE,
                     mS2=-(ls*vacuum**2+cubic*vacuum/2)/DUMMY_SCALE**2,
                     mH2=(-0.5*portal*vacuum**2-trilinear*vacuum-0.5*mh**2+mass_shift)/DUMMY_SCALE**2)
    elif index == 1:
        state.update(d12=y,yD2=y)
    elif index == 2:
        state.update(yQ1=y,yQ2=y)
    elif index == 3:
        fa = card["f_a"]
        state.update(yPQ=sqrt(2)*md/fa,lPQ=card["lambda_PQ"],mP2=-card["lambda_PQ"]*(fa/DUMMY_SCALE)**2)
    else:
        j = index-4
        nu, quark = card["y_nu_Phi"][j], card["y_u_Phi"][j]
        sine = card["cp_phase_sin_delta_seed"] if j else 0
        tag = str(j+1)
        state.update({f"yu{tag}_r": quark, f"yn{tag}_r": nu*sqrt(1-sine*sine),
                      f"yn{tag}_i": nu*sine, f"lP{tag}":card["lambda_Phi_init"][j],
                      f"mP{tag}2": (card[f"M_Phi{tag}"]/DUMMY_SCALE)**2})


def phases_at_mass(card, md, ratio):
    pq = sqrt(2*card["lambda_PQ"])*card["f_a"]
    return (card["M_S"],md,ratio*md,pq,card["M_Phi1"],card["M_Phi2"])


# Shooting repeatedly traverses the same interval below the singlet threshold.
@lru_cache(maxsize=1000)
def lower_segment(offsets, charm_seed, cutoff, tol):
    mt,mh,fields = sm_start(offsets,charm_seed)
    engine = model_for((False,)*6, charm=bool(charm_seed))
    sol = solve_segment(engine,fields,log(mt),cutoff,tol)
    return (engine,sol),mh


def trajectory(card, offsets, md, ratio, limit, tol, charm_seed=0):
    if limit <= log(card["M_S"]):
        raise ValueError("Upper trajectory endpoint predates the singlet")
    limits = phases_at_mass(card,md,ratio)
    thresholds = sorted((log(m),i) for i,m in enumerate(limits))
    active = [False]*6
    lo = thresholds[0][0]
    old, mh = lower_segment(offsets,charm_seed,lo,tol)
    segments = [old]
    initial = dict(zip(old[0].names,old[1].y[:,-1],strict=True))
    for hi, index in [*thresholds,(limit,None)]:
        if hi > limit:
            break
        if hi > lo:
            engine = model_for(tuple(active),charm=bool(charm_seed))
            sol = solve_segment(engine,initial,lo,hi,tol)
            initial.update(zip(engine.names,sol.y[:,-1],strict=True))
            segments.append((engine,sol))
            lo = hi
        if index is not None:
            activate(index,initial,card,md,mh)
            active[index] = True
    return segments


def record_state(segments, log_mu, *, above=True, units=True):
    order = reversed(segments) if above else iter(segments)
    for engine, solution in order:
        if solution.t[0]-1e-10 <= log_mu <= solution.t[-1]+1e-10:
            return {k: float(v)*(unscale(k) if units else 1)
                    for k,v in zip(engine.names,solution.sol(log_mu),strict=True)}
    raise ValueError(f"Scale {exp(log_mu)} outside trajectory")


def angular(state, active, extra=None):
    d = np.array([state.get(k,0) for k in DIAGONALS])
    def get(k):
        return state.get(k,0)
    def modulus(k):
        return hypot(get(k+"r"),get(k+"i"))
    p = {
        "H_S":get("lHS"), "H_PQ":get("lHPQ"), "S_PQ":get("lSPQ"),
        "H_Phi1":get("lHP1_3")+min(0,get("lHP1_4")),
        "H_Phi2":get("lHP2_3")+min(0,get("lHP2_4")),
        "S_Phi1":get("lSP1"), "S_Phi2":get("lSP2"),
        "PQ_Phi1":get("lPQP1"), "PQ_Phi2":get("lPQP2"),
        "Phi1_Phi2":get("lP12_3")+min(0,get("lP12_4")-modulus("lP12_5")),
    }
    p["Phi1_Phi2"] -= modulus("lP12_6")+modulus("lP12_7")
    d[3] -= modulus("lP12_6")
    d[4] -= modulus("lP12_7")
    for name, cross in (("H",modulus("lHP12_3")+modulus("lHP12_4")),
                        ("S",modulus("lSP12_")),("PQ",modulus("lPQP12_"))):
        p[f"{name}_Phi1"] -= cross
        p[f"{name}_Phi2"] -= cross
    if extra:
        keys = {(i,j):k for i,j,k in PAIRS}
        def deduct(i,j,amplitude):
            if i == j:
                d[i] -= amplitude
            else:
                p[keys[min(i,j),max(i,j)]] -= amplitude
        for field, monomials in extra.items():
            a = abs(get(field))
            for order,bound in monomials.items():
                freq = {i:order.count(i) for i in set(order)}
                square_legs = [i for i,n in freq.items() for _ in range(n//2)]
                remainder = [i for i,n in freq.items() if n%2]
                if not remainder:
                    deduct(*square_legs,a*bound)
                elif len(remainder) == 2:
                    for i in remainder:
                        deduct(square_legs[0],i,a*bound/2)
                else:
                    deduct(*order[:2],a*bound/2)
                    deduct(*order[2:],a*bound/2)
    m = np.diag(np.where(active,d,1.0))
    for i,j,k in PAIRS:
        if active[i] and active[j]:
            m[i,j]=m[j,i]=min(0,p[k])/2
    eigenvalues = np.linalg.eigvalsh(m[np.ix_(active,active)])
    minimum = float(eigenvalues[0])
    rows = m.diagonal()+(m-np.diag(m.diagonal())).sum(axis=1)
    if np.all(m.diagonal()>0):
        norm_m = m/np.sqrt(np.outer(m.diagonal(),m.diagonal()))
        ratio = float(norm_m.sum(axis=1).min())
    else:
        ratio = -1
    envelope = 1/(4*np.linalg.solve(m[np.ix_(active,active)],np.ones(sum(active))).sum()) if minimum > 0 else minimum/4
    determinants = [np.linalg.det(m[:i,:i]) for i in range(1,len(m)+1)]
    return d,p,minimum,ratio,float(min(determinants)),float(envelope),float(min(d[active]))/4


def diagnostics(segments, knots):
    peak_a = peak_y = peak_l = 0
    low = np.full(5, np.inf)
    portals = {k: np.inf for _,_,k in PAIRS}
    pos = [np.inf]*5
    worst = None
    worst_margin = np.inf
    for engine, sol in segments:
        indices = [engine.names.index(k) for k in engine.y_names]
        quart = [engine.names.index(k) for k in engine.q_names if k.startswith("l")]
        grid = sol.sol(np.linspace(sol.t[0],sol.t[-1],knots))
        peak_a = max(peak_a,np.max(grid[:3]**2)/(4*pi))
        yu = grid[indices]
        peak_y = max(peak_y,np.max(abs(yu)**2))
        for name in engine.y_names:
            if name.endswith("_r"):
                i,j = engine.names.index(name),engine.names.index(name[:-1]+"i")
                peak_y = max(peak_y,np.max(grid[i]**2+grid[j]**2))
        peak_l = max(peak_l,np.max(abs(grid[quart])))
        active = np.array([k in engine.labels for k in PHYSICAL])
        for vec in grid.T:
            d,p,margin,ratio,minor,lb,ub = angular(dict(zip(engine.names,vec,strict=True)),active,getattr(engine,"radial_supplement",None))
            low[active] = np.minimum(low[active],d[active])
            for i,j,k in PAIRS:
                if active[i] and active[j]:
                    portals[k] = min(portals[k],float(p[k]))
            pos = [min(a,b) for a,b in zip(pos,(margin,ratio,minor,lb,ub),strict=True)]
            if all(active) and margin < worst_margin:
                worst = (d.tolist(), {k: float(v) for k,v in p.items()})
                worst_margin = margin
    row = {f"min_lambda_{field}":float(value) for field,value in zip(NAMES,low,strict=True)}
    row.update(zip(("min_copositivity_margin","min_gershgorin_ratio","min_sylvester_minor",
                    "min_unit_sphere_V4_lower_bound","min_unit_sphere_V4_upper_bound"),pos,strict=True))
    row.update(max_alpha=float(peak_a), max_yukawa_squared=float(peak_y), max_abs_lambda=float(peak_l),
               min_portals_10=portals, worst_knot_diagonal_5=worst[0], worst_knot_portals_10=worst[1],
               knots_evaluated=knots*len(segments), flow_end_GeV=MP)
    return row


def shoot(card, offsets=(0,0,0), ratio=12, tol=3e-9, charm_seed=0, guess=None, knots=64):
    if guess is None:
        md = 2.3e8*(ratio/12)**(-1.5)*exp(-0.105*offsets[1])
        mu = 1.7e16*(ratio/12)**0.34*exp(0.09*offsets[1])
        guess = (log(md),log(mu))
    def mismatch(x):
        md,t = x
        segments = trajectory(card,offsets,exp(md),ratio,t,tol,charm_seed)
        inv = (4*pi)/segments[-1][1].y[:3,-1]**2
        return (inv[0]-inv[1],inv[0]-inv[2])
    # Start with the analytic gauge threshold slopes and update the
    # Jacobian from both mismatch components after each full coupled shot.
    with_heavy = np.asarray(coefficients(2,2,2)[0],float)
    without_heavy = np.asarray(coefficients(0,0,2)[0],float)
    slopes = np.column_stack((with_heavy-without_heavy,-with_heavy))/(2*pi)
    jac = slopes[0]-slopes[1:]
    point = np.asarray(guess)
    values = np.asarray(mismatch(point))
    for _ in range(12):
        if max(abs(values)) < 4e-11:
            break
        shift = np.linalg.solve(jac,-values)
        updated = point+shift
        response = np.asarray(mismatch(updated))
        jac += np.outer(response-values-jac@shift,shift)/(shift@shift)
        point,values = updated,response
    residual = float(max(abs(values)))
    if residual >= 1e-10:
        raise RuntimeError(f"Unification mismatch {residual} at {offsets}, ratio={ratio}")
    md,t = point
    m = exp(md)
    segments = trajectory(card,offsets,m,ratio,log(MP),tol,charm_seed)
    pivot = record_state(segments,t)
    alpha = pivot["g1"]**2/(4*pi)
    d = diagnostics(segments,knots)
    hbar_over_y2 = HBAR/card["y_mix"]**2
    d.update(offsets=list(offsets), M_U=exp(t), M_D=m, M_Q=ratio*m, r_QD=ratio,
             alpha_U=alpha, inverse_alpha_residual=residual,
             tau_D_s=16*pi*hbar_over_y2/m, tau_Q_s=32*pi*hbar_over_y2/(m*ratio))
    return d,segments
