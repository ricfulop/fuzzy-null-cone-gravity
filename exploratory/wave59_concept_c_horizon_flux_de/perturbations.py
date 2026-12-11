"""Newtonian-gauge geodesic vacuum, dust baryons and perfect radiation."""
import numpy as np
from scipy.integrate import solve_ivp

from background import C

# Includes superhorizon, turnover, ISW and RSD scales. Endpoints are exact.
K_GRID = np.array([.0001, .00025, .0005, .001, .002, .005, .01, .02, .05, .1, .2])
A_GRID = np.geomspace(.0001, 1., 241)


def fields(bg, n, modes, y):
    a = np.exp(n)
    c,b,r,v,h2,q,j = bg.at(a)
    hubble = (100/C)*a*np.sqrt(h2)
    ratio2 = (modes*bg.h/hubble)**2
    dc, db, uc, ub, dr, ur, phi = y
    phi_n = -phi + 1.5*(c*uc+b*ub+(4/3)*r*ur)/h2
    delta_c = dc + (-3+j/c)*uc
    delta_b = db - 3*ub
    # Clock perturbation fixes the density. Vacuum carries no velocity.
    delta_v = -j*uc
    dm = (c*dc+b*db)/(c+b)
    return hubble, ratio2, (c,b,r,v,h2,q,j), phi_n, delta_c, delta_b, delta_v, dm


def integrate(bg, modes=K_GRID, refine=False, a_initial=1e-7, output_a=A_GRID):
    modes = np.asarray(modes)
    size = len(modes)
    n0 = np.log(a_initial)
    h0 = np.ones(size)
    initial = np.vstack([h0]*7)
    _, k2, (c,b,r,_,h2,*_), _, *_ = fields(bg, n0, modes, initial)
    # Regular growing adiabatic ICs to leading gradient order, closed by
    # both constraints at finite k. Start before the delivered interval.
    u0 = 2*h2/(3*(c+b)+4*r)
    d0 = -(2/3)*h2*k2/(c+b+4*r/3)
    initial = np.array([d0,d0,u0*h0,u0*h0,4*d0/3-4*u0*h0,u0*h0,h0])

    def rhs(n, state):
        y = state.reshape(7, size)
        dc, db, uc, ub, dr, ur, phi = y
        _, k2, (c,b,r,v,h2,q,j), phin, *_ = fields(bg, n, modes, y)
        ucn = phi-(1+q)*uc
        ubn = phi-(1+q)*ub
        return np.asarray([
            -k2*uc + 3*(phin+ucn) - (j/c)*dc,
            -k2*ub + 3*(phin+ubn),
            ucn, ubn,
            -(4/3)*k2*ur + 4*phin,
            -q*ur + dr/4 + phi,
            phin,
        ]).reshape(-1)

    sol = solve_ivp(rhs, (n0, 0.), initial.reshape(-1), method="DOP853",
                    t_eval=np.log(output_a), rtol=3e-10 if refine else 2e-8,
                    atol=2e-11 if refine else 2e-9, max_step=.08 if refine else .19)
    if not sol.success:
        raise RuntimeError(sol.message)
    y = sol.y.reshape(7, size, -1)
    n = np.log(output_a)
    hubble, k2, (c,b,r,v,h2,q,j), phin, delta_c, delta_b, delta_v, dm = fields(
        bg, n, modes[:, None], y)
    dc,db,uc,ub,dr,ur,phi = y
    momentum = (c*uc+b*ub+(4/3)*r*ur)
    energy = c*delta_c+b*delta_b+r*dr+delta_v
    # H00 using the independently integrated momentum evolution for Phi.
    spatial = k2*phi
    h00 = spatial+1.5*(energy+3*momentum)/h2
    residual = np.max(abs(h00)/(1+abs(spatial)+1.5*(abs(energy)+3*abs(momentum))/h2))
    # Rest-frame momentum vanishes identically for a true vacuum stress.
    return {"delta_c": delta_c, "theta_c": k2*hubble*uc,
            "delta_b": delta_b, "theta_b": k2*hubble*ub,
            "delta_de": delta_v/v, "theta_de": np.zeros_like(delta_v),
            "Phi": phi, "Psi": phi, "d_m": dm, "isw": 2*hubble*phin,
            "constraint": float(residual), "rest_delta_v": delta_v+j*uc,
            "velocity_growth": -k2*(c*uc+b*ub)/(c+b)}


def late_growth(bg, redshifts, initial_a=.02):
    """Subhorizon velocity and density growth, with rest-frame vacuum smooth."""
    start = np.log(initial_a)

    def rhs(n, y):
        c,b,r,_,h2,q,j = bg.at(np.exp(n))
        delta, velocity = y
        return velocity-j/(c+b)*delta, -(1-q)*velocity+1.5*(c+b)/h2*delta

    sol = solve_ivp(rhs, (start,0.), (initial_a,initial_a), dense_output=True,
                    method="DOP853", rtol=4e-8, atol=3e-10, max_step=.65)
    if not sol.success:
        raise RuntimeError(sol.message)
    n = -np.log1p(redshifts)
    delta, velocity = sol.sol(n)
    c,b,_,_,_,_,j = bg.at(np.exp(n))
    d0 = sol.y[0,-1]
    return velocity/d0, (velocity-j/(c+b)*delta)/d0


def doom_control():
    """VMM Eqs. 47-48 in the leading radiation-era entropy subsystem."""
    w = -.99
    eps = 1+w
    ratio = 3*w+2  # Q_DE/(H*rho_DE), for Gamma < 0 in this convention.
    analytic = (-(1+2*w)+np.sqrt(3*w*w-2))/eps
    n = np.linspace(0., .5, 61)

    def integrate_sign(r):
        # y = theta_DE/(k^2 eta); metric/CDM forcing and k^2 eta^2 are
        # subleading in the growing entropy sector as k eta -> 0.
        matrix = np.array([[-3*(1-w)-r, -9*(1-w*w)+3*r*(1-w)],
                           [1/eps, 1-2*r/eps]])
        sol = solve_ivp(lambda _, state: matrix@state, (0.,n[-1]), [1.,0.],
                        t_eval=n, method="DOP853", rtol=2e-11, atol=1e-12)
        if not sol.success:
            raise RuntimeError(sol.message)
        # The source for metric curvature carries rho_DE/rho_rad ~ a^3.
        return np.log(np.linalg.norm(sol.y, axis=0)) + 3*n

    grow = integrate_sign(ratio)
    sign = integrate_sign(-ratio)
    measured = (grow[-1]-grow[-11])/(n[-1]-n[-11])
    return dict(w=w, doom_factor=float(-ratio/(3*eps)), analytic_exponent=float(analytic),
                measured_exponent=float(measured), log_gain=float(grow[-1]),
                stable_sign_log_gain=float(sign[-1]), integrated=True)


def doom_einstein_fluid():
    """Wrong-sign constant-Gamma fluid with finite k and metric feedback."""
    from background import OR

    w, gamma = -.99, -.067
    eps = 1+w
    n = np.linspace(np.log(1e-6),np.log(1e-6)+.5,81)
    k = .0001*.67
    wc, wb = .120, .022
    x0 = gamma*wc/(np.sqrt(OR)*(3*w+2))

    def scalars(x, state):
        a = np.exp(x)
        c,b,r,v = state[0]/a**3,wb/a**3,OR/a**4,state[1]/a
        h2 = c+b+r+v
        q = -1+(1.5*(c+b+eps*v)+2*r)/h2
        k2 = (k*C/100/(a*np.sqrt(h2)))**2
        rate = gamma/np.sqrt(h2)
        return c,b,r,v,h2,q,k2,rate

    def rhs(x,y):
        c,b,r,v,h2,q,k2,rate = scalars(x,y[:2])
        dc,db,uc,dr,ur,dv,uv,phi = y[2:]
        ratio = rate*c/v
        phi_n = -phi+1.5*((c+b)*uc+4*r*ur/3+eps*v*uv)/h2
        return [
            -rate*y[0], (1-3*eps)*y[1]+np.exp(x)*rate*c,
            -k2*uc+3*phi_n-rate*phi, -k2*uc+3*phi_n, phi-(1+q)*uc,
            -4*k2*ur/3+4*phi_n, -q*ur+dr/4+phi,
            -3*(1-w)*dv-eps*k2*uv-9*(1-w*w)*uv+3*eps*phi_n
            + ratio*(dc-dv+3*(1-w)*uv+phi),
            (2-q)*uv+dv/eps+phi+(ratio/eps)*(uc-2*uv), phi_n,
        ]

    c,b,r,v,h2,q,k2,rate = scalars(n[0],(wc,x0))
    initial = [wc,x0,0.,0.,0.,0.,0.,1.,0.,-1.5*v/(h2*k2)]
    sol = solve_ivp(rhs,(n[0],n[-1]),initial,t_eval=n,method="DOP853",
                    rtol=2e-11,atol=1e-35)
    if not sol.success:
        raise RuntimeError(sol.message)
    c,b,r,v,h2,q,k2,rate = scalars(n,sol.y[:2])
    dc,db,uc,dr,ur,dv,uv,phi = sol.y[2:]
    momentum = (c+b)*uc+4*r*ur/3+eps*v*uv
    energy = c*dc+b*db+r*dr+v*dv
    terms = abs(k2*phi)+1.5*(abs(energy)+3*abs(momentum))/h2
    constraint = np.max(abs(k2*phi+1.5*(energy+3*momentum)/h2)/terms)
    entropy_source = np.log(np.hypot(dv,uv)*v/r)
    exponent = (entropy_source[-1]-entropy_source[-11])/(n[-1]-n[-11])
    return {"w":w,"Gamma_over_H100":gamma,"exponent":float(exponent),
            "log_gain":float(entropy_source[-1]-entropy_source[0]),
            "metric_amplitude_log_gain":float(np.log(abs(phi[-1]/phi[0]))),
            "constraint":float(constraint),"a_interval":np.exp(n[[0,-1]]).tolist(),
            "k_h_Mpc":.0001}
