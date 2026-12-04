"""Independent reconstruction of the illustrative running and two-cycle potential."""
from math import log, pi, sqrt

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from sympy import Rational, symbols, expand


def kinetic_split():
    """DBI trace for an inherited common class orthogonal to the hypercharge root."""
    m, gs, common = symbols("m g_s k")
    root_square = -2
    c3_square = common + (Rational(2,5)*m)**2*root_square
    c2_square = common + (Rational(-3,5)*m)**2*root_square
    difference = expand((c3_square-c2_square)/gs)
    assert difference == 2*m*m/(5*gs)
    y = [Rational(-1,3)]*3+[Rational(1,2)]*2
    assert sum(q*q for q in y[:3])/sum(q*q for q in y)==Rational(2,5)
    return {"Delta_inverse_couplings":str(difference), "weights_alpha1":[0.4,0.6]}


def running():
    beta = ([41/10,-19/6,-7],[33/5,1,-3])
    mixing = ([[199/50,27/10,44/5],[9/10,35/6,12],[11/10,9/2,-26]],
              [[199/25,27/5,88/5],[9/5,25,24],[11/5,9,14]])
    yukawa = ([17/10,3/2,2],[26/5,6,4])
    gaugetop = ([17/20,9/4,8],[13/15,3,16/3])
    mz = 91.1876
    log_susy = log(1000/mz)

    def integrate(alpha_s, scheme=False, top_mass=162.5):
        state = [(3/5)*(1-.23121)*127.951,.23121*127.951,1/alpha_s,
                 (sqrt(2)*top_mass/246.22)**2/(4*pi)]

        def evol(which, a, b, x):
            B, C, h, t = (np.array(seq[which]) for seq in (beta,mixing,yukawa,gaugetop))

            def ode(_, fields):
                g = 1/fields[:3]
                y = fields[3]
                return np.r_[-B/(2*pi) -(C@g-h*y)/(8*pi*pi),
                             y*((4.5,6)[which]*y-t@g)/(2*pi)]

            sol = solve_ivp(ode,(a,b),x,method="DOP853",atol=1e-13,rtol=3e-13,dense_output=True)
            assert sol.success
            return sol

        threshold = evol(0,0,log_susy,state).y[:,-1].copy()
        threshold[3] *= 1.01
        if scheme:
            threshold[:3] -= np.array([0.,2.,3.])/(12*pi)
        sol = evol(1,log_susy,log(1e19/mz),threshold)
        return lambda log10_mu: sol.sol(log(10)*log10_mu-log(mz))[:3]

    def matches(as0, scheme=False, top_mass=162.5):
        f = integrate(as0,scheme,top_mass)
        x = brentq(lambda t: f(t)@[1,-1,0],14,18.5)
        z = brentq(lambda t: f(t)@[1,-.6,-.4],14,18.5)
        return x,f(x),z,f(z)

    x,a,z,b = matches(.118)
    need_as = brentq(lambda y: matches(y)[1]@[-1,0,1],.1,.15)
    _, _, scheme_z, scheme_b = matches(.118,True)
    _, _, _, top_b = matches(.118,False,170.)
    mx = 10**x
    width = (.938272/(32*pi)*(1-(.134977/.938272)**2)**2
             * (2.5*.131*4*pi/(a[0]*mx**2))**2*(1+(1+.9737**2)**2))
    lifetime = 6.582119569e-25/(width*3.15576e7)
    return {"M_GUT":mx,"alpha_GUT_inv":float(a[0]),"alpha_s_required":need_as,
            "tree_relation_log10_Q":z,"required_split":float(b[1]-b[2]),
            "scheme_only_log10_Q":scheme_z,"scheme_only_split":float(scheme_b[1]-scheme_b[2]),
            "alternative_top_boundary_split":float(top_b[1]-top_b[2]),
            "dimension6_years":float(lifetime),"dimension6_min_MX":float(mx*(2.4e34/lifetime)**.25)}


def lvs():
    with mp.workdps(65):
        gs=mp.mpf(".2")
        a=2*mp.pi
        # Relative tangent sequence on P(O+O(1)): L³=56,
        # c1*c2=24, c3=6. Branch cover R in class 2L.
        cover_chi = 2*6-2*24-4*56
        xi = -cover_chi*mp.zeta(3)/(2*(2*mp.pi)**3)/gs**mp.mpf("1.5")
        c = mp.sqrt(2)/3
        planck = mp.mpf("2.435e18")

        def potential(logb, logs, w0):
            tb,ts = mp.exp(logb),mp.exp(logs)
            vol = c*(tb**mp.mpf("1.5")-ts**mp.mpf("1.5"))
            y = vol+xi/2
            ep = mp.exp(-a*ts)
            w = w0-ep
            bder,sder = c*mp.mpf("1.5")*mp.sqrt(tb),-c*mp.mpf("1.5")*mp.sqrt(ts)
            fb,fs = -bder*w/y,a*ep-sder*w/y
            # Sherman-Morrison inverse of K_{i bar j}.
            contracted = -2*y*(2*tb*fb**2/bder+2*ts*fs**2/sder
                               +(2*tb*fb+2*ts*fs)**2/(y-3*vol))
            return gs/(2*y*y)*(contracted-3*w*w),vol,w,y

        def scaled_gradient(b,s,w):
            t = potential(b,s,w)
            normalizer = (gs/2)*(w/t[3])**2/t[1]
            return tuple(mp.diff(lambda bb,ss: potential(bb,ss,w)[0], (b,s), order)/normalizer
                         for order in ((1,0),(0,1)))

        def record(b,s,w):
            val,vol,w_at,y = potential(b,s,w)
            H = mp.matrix(2)
            for i in range(2):
                for j in range(2):
                    n0=int(i==0)+int(j==0)
                    H[i,j] = mp.diff(lambda bb,ss: potential(bb,ss,w)[0],(b,s),(n0,2-n0))/abs(val)
            string_mass = planck*gs**mp.mpf(".25")*mp.sqrt(mp.pi/vol)
            kk_mass = string_mass/vol**(mp.mpf(1)/6)
            return {"tau_b":float(mp.exp(b)), "tau_s":float(mp.exp(s)), "volume":float(vol),
                    "W0":float(w),"xi_hat_over_V":float(xi/vol),"potential":float(val),
                    "relative_gradient":[float(x) for x in scaled_gradient(b,s,w)],
                    "relative_hessian":[float(x) for x in mp.eigsy(H,eigvals_only=True)],
                    "M_s":float(string_mass), "estimated_M_KK":float(kk_mass),
                    "KK_gap_rescaling_of_flat_string_g0":float((kk_mass/string_mass)**6),
                    "m_3_2":float(mp.sqrt(gs/2)*w_at/y*planck)}

        w=mp.mpf(1)
        b,s = mp.findroot(lambda b,s: scaled_gradient(b,s,w),
                          (mp.log(mp.mpf("4.2e6")),mp.log(mp.mpf("3.88"))),tol=mp.mpf("1e-45"))
        large = record(b,s,w)
        fixed_b = mp.log(mp.mpf("12.55"))
        small_s,log_w = mp.findroot(lambda s,lw: scaled_gradient(fixed_b,s,mp.exp(lw)),
                                    (s,mp.log(mp.mpf("5.17e-9"))),tol=mp.mpf("1e-45"))
        big_gut = record(fixed_b,small_s,mp.exp(log_w))
        lower_ratio = xi/(c*mp.exp(fixed_b*mp.mpf("1.5")))
        assert min(large["relative_hessian"]) > 0 and large["potential"] < 0
        assert lower_ratio > mp.mpf(".33")
        return {"cover_chi":cover_chi, "xi_hat":float(xi), "two_saxion_example":large,
                "GUT_on_big_cycle":big_gut,"big_cycle_kinematic_ratio_lower_bound":float(lower_ratio),
                "unlifted_big_axion_in_potential":True}


if __name__ == "__main__":
    print(kinetic_split())
    print(running())
    print(lvs())
