"""Streamed Verlinde trace and finite Gibbs diagnostics from the preceding audit."""
import math
import numpy as np
from scipy.optimize import brentq
from scipy.special import digamma, gammaln, logsumexp

def c_log_rows(areas):
    n=np.arange(1.,161.)
    j=n/2
    gamma=brentq(lambda g: (n+1)@np.exp(-2*np.pi*g*np.sqrt(j*(j+1)))-1,.1,.5)
    out=[]
    offset=gammaln(5)-4*digamma(5)
    for area in areas:
        level=round(area/(4*np.pi*gamma))
        theta=np.pi/(level+2)
        dims=np.sin(theta*(n+1))/np.sin(theta)
        area_j=8*np.pi*gamma*np.sqrt(np.sin(theta*j)*np.sin(theta*(j+1)))/np.sin(theta)
        beta=brentq(lambda b: dims@np.exp(-b*area_j)-1,.15,.35,xtol=1e-15)
        weight=np.exp(-beta*area_j)
        mean=(dims*weight)@area_j
        var=(dims*weight)@((area_j-mean)**2)
        punctures=2*round(area/(2*mean))
        # Full Verlinde sum, streamed by angular blocks.
        acc=[]
        for base in range(1,level+2,2048):
            phi=theta*np.arange(base,min(base+2048,level+2))
            z=np.abs((np.sin(phi[:,None]*(n+1))@weight)/np.sin(phi))
            acc.append(logsumexp(2*np.log(np.sin(phi))+punctures*np.log(np.maximum(z,1e-300))))
        ln_z=logsumexp(acc)+math.log(2/(level+2))
        actual=punctures*mean
        gc=ln_z+(beta-.25)*actual-math.log(mean)+offset
        mc=ln_z+(beta-.25)*actual-.5*math.log(2*np.pi*punctures*var)
        out.append([float(actual),float(gc),float(mc)])
    slope=np.polyfit(np.log(np.asarray(out)[:,0]),np.asarray(out)[:,1:],1)[0].tolist()
    return {"rows":out,"gc_mc_slopes":slope,"clock_offset":float(offset)}


def entropy(probs):
    p=np.asarray(probs)
    return float(-p[p>0]@np.log(p[p>0]))


def entropy_controls():
    rng=np.random.default_rng(510205)
    state=rng.normal(size=(8,8))+1j*rng.normal(size=(8,8))
    state/=np.linalg.norm(state)
    page=[]
    for step in range(7):
        # Stop and restart the pure-state split at successive ranks of a
        # single random six-qubit vector. Schmidt spectra certify endpoints.
        m=state.reshape(2**(6-step),2**step)
        page.append(entropy(np.linalg.svd(m,compute_uv=False)**2))
    energies=np.arange(4.)*.7
    beta=.8
    thermal=np.exp(-beta*energies)
    thermal/=sum(thermal)
    cold=np.array([.92,.06,.02,0.])
    d_a=-beta*((thermal-cold)@energies)
    d_bulk=entropy(thermal)-entropy(cold)
    kl=cold[:3]@np.log(cold[:3]/thermal[:3])

    vec=state.flatten()
    def subsystem(axes):
        complement=[i for i in range(3) if i not in axes]
        mat=vec.reshape(4,4,4).transpose(axes+complement).reshape(4**len(axes),-1)
        return entropy(np.linalg.svd(mat,compute_uv=False)**2)
    ssa=subsystem([0,1])+subsystem([1,2])-subsystem([1])-subsystem([0,1,2])
    m,n=[rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)) for _ in range(2)]
    t=.9
    power=lambda x,z: thermal[:,None]**z*x*thermal[None,:]**(-z)
    lhs=np.trace(np.diag(thermal)@m@power(n,1+1j*t))
    rhs=np.trace(np.diag(thermal)@n@power(m,-1j*t))
    return {"pure_partition_entropy":page,"cooled_area":float(d_a),"bulk_entropy":d_bulk,
            "gsl":float(d_a+d_bulk),"kl":float(kl),"ssa":ssa,"kms_abs_residual":float(abs(lhs-rhs))}


