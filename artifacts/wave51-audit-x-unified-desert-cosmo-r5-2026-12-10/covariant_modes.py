"""Independent parallel-frame Einstein-field and Mukhanov–Sasaki integration."""
from math import exp, log, pi, sqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

from coupled_flow import MP

POWERS = np.array(((4,0),(2,2),(0,4),(0,3),(2,1),(2,0),(0,2),(0,1)))
FIELDS = ("lH","lHS","lS","mu3","muHS","mH2","mS2","tS")
CONVERSION = np.array((1/4,1/4,1/4,1/(6*MP),1/(2*MP),0.5/MP**2,0.5/MP**2,1/MP**3))


class Geometry:
    def __init__(self, card, run):
        self.xi = np.array([card["xi_H"],card["xi_S"]])
        self.z2 = np.diag(2*self.xi)
        table = sorted((r for r in run if r["ln_mu"] > log(1e11)-1e-8),key=lambda r:r["ln_mu"])
        self.coeff = CubicSpline([r["ln_mu"] for r in table],
                                 np.array([[r[k] for k in FIELDS] for r in table])*CONVERSION)
        self.powers_first = np.maximum(POWERS[:,None,:]-np.eye(2,dtype=int),0)
        unit = np.eye(2,dtype=int)
        self.powers_second = np.maximum(POWERS[:,None,None,:]-unit[:,None,:]-unit[None,:,:],0)
        self.coeff_second = POWERS[:,:,None]*(POWERS[:,None,:]-unit)

    def metric_connection(self, x):
        f = 1+self.xi @ (x*x)
        df = 2*self.xi*x
        metric = np.eye(2)/f+1.5*np.outer(df,df)/f**2
        derivative = (-np.einsum("ij,k->ijk",np.eye(2),df)/f**2
                      +1.5*(np.einsum("ik,j->ijk",self.z2,df)+np.einsum("i,jk->ijk",df,self.z2))/f**2
                      -3*np.einsum("i,j,k->ijk",df,df,df)/f**3)
        lowered = (derivative.transpose(0,2,1)+derivative-derivative.transpose(2,0,1))/2
        upper = np.linalg.solve(metric,lowered.reshape(2,4)).reshape(2,2,2)
        return metric, upper

    def potential(self, x, second):
        radius2 = x @ x
        f = 1+self.xi @ (x*x)
        df = 2*self.xi*x
        logscale = log(MP)+0.5*(log(radius2)-log(f))
        dc = x/radius2-df/(2*f)
        values = self.coeff(logscale)
        slopes = self.coeff(logscale,1)
        power = (x**POWERS).prod(axis=1)
        d_power = self.powers_first
        d_power = (x**d_power).prod(axis=2)*POWERS
        w = values @ power
        d_w = values @ d_power +(slopes @ power)*dc
        u = w/f**2
        d_u = d_w/f**2-2*w*df/f**3
        if not second:
            return u,d_u
        d2_power = (x**self.powers_second).prod(axis=3)*self.coeff_second
        d2c = (np.eye(2)/radius2-2*np.outer(x,x)/radius2**2
               -0.5*(self.z2/f-np.outer(df,df)/f**2))
        dc_dp = slopes @ d_power
        d2w = (np.einsum("a,aij->ij",values,d2_power)+np.outer(dc,dc_dp)+np.outer(dc_dp,dc)
               +(slopes @ power)*d2c+(self.coeff(logscale,2) @ power)*np.outer(dc,dc))
        d2u = (d2w/f**2-2*(np.outer(d_w,df)+np.outer(df,d_w)+w*self.z2)/f**3
               +6*w*np.outer(df,df)/f**4)
        return u,d_u,d2u

    def acceleration(self,x,v):
        G, gamma = self.metric_connection(x)
        potential, deriv = self.potential(x,False)
        eps = v @ G @ v/2
        cov_acc = -(3-eps)*(v+np.linalg.solve(G,deriv)/potential)
        return G, gamma, eps, potential/(3-eps), cov_acc

    def coefficients(self, variables):
        x,v = variables[:2],variables[2:4]
        frame = variables[4:].reshape(2,2)
        G, gamma, eps, h2, acc = self.acceleration(x,v)
        _,grad,hessian = self.potential(x,True)
        nabla2 = hessian-np.einsum("kij,k->ij",gamma,grad)
        # Complex differentiation differentiates the analytic metric connection.
        delta = np.eye(2,dtype=complex)*1e-24j
        d_gamma = np.stack([self.metric_connection(x+v)[1].imag/1e-24 for v in delta],axis=3)
        r = d_gamma.transpose(0,2,3,1)-d_gamma.transpose(0,2,1,3)
        first = np.einsum("ikm,mlj->ijkl",gamma,gamma)
        riemann = r+first-first.swapaxes(2,3)
        mass = (np.linalg.solve(G,nabla2)/h2-np.einsum("iabj,a,b->ij",riemann,v,v)
                -(3-eps)*np.outer(v,G@v)-np.outer(acc,G@v)-np.outer(v,G@acc))
        frame_mass = frame.T@G@mass@frame
        return h2,eps,(frame_mass+frame_mass.T)/2,np.linalg.norm(frame.T@G@frame-np.eye(2),ord=np.inf)


def background(geo,rtol,angle=0.05):
    def initial(radius):
        x = radius*np.array([np.sin(angle),np.cos(angle)])
        metric, _ = geo.metric_connection(x)
        u, grad = geo.potential(x,False)
        v = -np.linalg.solve(metric,grad)/u
        if 0.5*(v@metric@v)>0.1:
            v.fill(0)
        e = np.linalg.solve(np.linalg.cholesky(metric).T,np.eye(2))
        return np.r_[x,v,e.reshape(-1)]

    def accel(_n,y):
        x,v = y[:2],y[2:4]
        _,gamma,_,_,cov_acc = geo.acceleration(x,v)
        connection = np.einsum("ijk,j->ik",gamma,v)
        return np.r_[v,cov_acc-connection@v,(-connection@y[4:].reshape(2,2)).reshape(-1)]

    def end(n,y):
        if n < 5:
            return -1.0
        G,_ = geo.metric_connection(y[:2])
        return float(y[2:4]@G@y[2:4])/2-1
    end.terminal=True
    end.direction=1
    result = solve_ivp(accel,(0,180),initial(1.72),events=end,method="DOP853",rtol=rtol,
                       atol=rtol*1e-10,max_step=0.08,dense_output=True)
    if not(result.success and result.t_events[0].size):
        raise RuntimeError("Inflation background did not reach epsilon=1")
    return result


def power_spectra(geo, background_run, ratio, rtol):
    n_end = float(background_run.t_events[0][0])
    pivot = n_end-55
    if pivot < 7:
        raise ValueError("Insufficient adiabatic subhorizon history")
    start = pivot-7
    coords = np.linspace(start,n_end,6001)
    table = [geo.coefficients(bg) for bg in background_run.sol(coords).T]
    hp2, eps, matrices, frame_error = zip(*table,strict=True)
    var = CubicSpline(coords,np.column_stack([np.log(hp2),eps,np.asarray(matrices).reshape(-1,4)]))
    h_pivot2 = exp(var(pivot)[0])
    hstar = sqrt(h_pivot2)
    at_end = background_run.sol(n_end)
    g_end, _ = geo.metric_connection(at_end[:2])
    speed = at_end[2:4]
    frame = at_end[4:].reshape(2,2)
    tangent = frame.T @ g_end @ speed / sqrt(2*var(n_end)[1])
    normal = np.array([-tangent[1],tangent[0]])

    def mode(ell):
        def at(n):
            lnh2, eps, *m = var(n)
            xx = exp(2*(ell+pivot-n)+log(h_pivot2)-lnh2)
            return xx, eps, np.array(m).reshape(2,2), lnh2
        n0 = brentq(lambda n: at(n)[0]-ratio**2,start,pivot)
        x2, eps0, m0, h0 = at(n0)
        evalues, eigvec = np.linalg.eigh(m0)
        ws = np.sqrt(x2-(2-eps0)+np.r_[evalues,0])
        derivatives = var(n0,1)
        dx2 = (-2-derivatives[0])*x2
        dw = (dx2+derivatives[1]+np.r_[
            np.diag(eigvec.T@derivatives[2:].reshape(2,2)@eigvec),0])/(2*ws)
        amp = ratio*exp(h0/2)/hstar*np.sqrt(ratio/ws)
        q0 = np.eye(3,dtype=complex)*amp
        q0[:2,:2] = eigvec * amp[:2]
        p0 = q0*(-(3-eps0)/2-dw/(2*ws)-1j*ws)
        def evolve(n,y):
            q, p = y[:9].reshape(3,3),y[9:].reshape(3,3)
            x2, e, m, _ = at(n)
            dq2 = -(3-e)*p-x2*q
            dq2[:2] -= m@q[:2]
            return np.r_[p.flatten(),dq2.flatten()]
        sol = solve_ivp(evolve,(n0,n_end),np.r_[q0.flatten(),p0.flatten()],method="DOP853",
                        rtol=rtol,atol=rtol*1e-24,max_step=0.035)
        if not sol.success:
            raise RuntimeError(sol.message)
        q = sol.y[:9,-1].reshape(3,3)
        factor = h_pivot2/(4*pi*pi)
        curv = factor*np.linalg.norm(tangent @ q[:2,:2])**2/(2*var(n_end)[1])
        ent = factor*np.linalg.norm(normal @ q[:2,:2])**2/(2*var(n_end)[1])
        tensor = 8*factor*abs(q[2,2])**2
        return np.array([curv,ent,tensor])
    delta = 0.015
    minus, base, plus = (mode(sign*delta) for sign in (-1,0,1))
    x = background_run.sol(pivot)[:2]
    omega = 1+geo.xi@(x*x)
    xi = geo.xi[1]
    log_mu = log(MP)+(log(x@x)-log(omega))/2
    parameters = dict(zip(FIELDS,geo.coeff(log_mu)/CONVERSION,strict=True))
    return {"n_s": 1+log(plus[0]/minus[0])/(2*delta), "r":float(base[2]/base[0]),
            "A_s":float(base[0]),"beta_iso":float(base[1]/(base[0]+base[1])),
            "h_star_over_MP":float(x[0]),"s_star_over_MP":float(x[1]),"H_star_GeV":hstar*MP,
            "mu_star_GeV":exp(log_mu),"Omega_star":float(omega),
            "mu_3_at_pivot_GeV":float(parameters["mu3"]),"mu_HS_at_pivot_GeV":float(parameters["muHS"]),
            "mH2_at_pivot_GeV2":float(parameters["mH2"]),"mS2_at_pivot_GeV2":float(parameters["mS2"]),
            "tadpole_at_pivot_GeV3":float(parameters["tS"]),
            "cutoff_vacuum_GeV":MP/xi, "cutoff_background_formal_GeV":float(
                MP*sqrt(omega)*(1+6*xi**2*x[1]**2/omega)/xi),
            "parallel_frame_metric_error":float(max(frame_error)),
            "vacuum_k_over_aH":ratio,"background_efolds":n_end}


def evaluate(card, trajectory):
    geo = Geometry(card,trajectory)
    bg = background(geo,3e-10)
    valley = background(geo,3e-10,angle=0.0)
    return {"baseline":power_spectra(geo,bg,200,4e-8),
            "larger_initial_frequency":power_spectra(geo,bg,300,3e-8),
            "symmetry_valley_control":power_spectra(geo,valley,200,4e-8)}
