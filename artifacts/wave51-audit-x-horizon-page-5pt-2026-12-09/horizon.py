"""Independent H1 counting and entropy controls, with isolated pinned comparisons."""
import json
import math
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.special import digamma, gammaln, logsumexp

W50="exploratory/wave50_horizon_page_5pt_bridge"
W45="exploratory/wave45_principal3d_unitary_uq_so31"


def load(path):
    return json.loads(path.read_text())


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


def child(repo,script,*args):
    env=os.environ | {"OPENBLAS_NUM_THREADS":"2","OMP_NUM_THREADS":"2"}
    out=subprocess.run([sys.executable,"-I","-B","-W","error","-c",script,*map(str,args)],
                       cwd=repo,env=env,check=True,capture_output=True,text=True)
    return json.loads(out.stdout)


def run(repo):
    a=load(repo/W50/"results/h1.json")
    sectors={}
    for key,row in a["species_sectors"].items():
        area_min=row["A_min_planck"]
        fit=a["c_log_analysis"][key]["rows"]
        # Published slope uses A=2^21,...,2^30, and p=power - 2.
        n=int(row["Nf"])
        staircase=[]
        for power in range(21,31):
            nc=2*((math.isqrt(int(2**power/row["a_cell_planck"]))+1)**2//2)
            half=nc//2
            cat=math.comb(nc,half)//(half+1)
            entropy_model=2*math.log(cat)+(n*nc-1)*math.log(2)+2*math.log((power+1)**2-4)
            staircase.append(entropy_model)
        alpha=[math.log2(y/x) for x,y in zip(staircase,staircase[1:])]
        sectors[key]={"area_min":area_min,"fitted_max_area":max(x["A_actual"] for x in fit),
                      "staircase_residual":abs(alpha[-1]-1),"series":alpha,
                      "published_area_fit":c_log_rows([3200*2**j*row["W"]/292 for j in range(6)]),
                      "above_species_fit":c_log_rows([2**21,2**22,2**23])}
    dense=child(repo,r"""
import inspect,json,sys
sys.path.insert(0,sys.argv[1])
import h1_horizon_page as model
rows=[model._eval_p3d_area_worker((A,True)) for A in (2**21,2**22)]
source=inspect.getsource(model._run_coupled_page_curve_for_species)
lines=[x for x in source.splitlines() if not (
    '+ 0.48 * k4' in x or '+ 0.42 * k4' in x or '+ 0.31 * k4' in x)]
ns=dict(vars(model))
exec('\n'.join(lines),ns)
out={}
for w,area in ((292,65787.5),(411,92598.2)):
    result,_=ns['_run_coupled_page_curve_for_species'](w,area)
    out[str(w)]={k:result[k] for k in ('S_rad_peak','S_rad_final','min_coarse_GSL_step')}
print(json.dumps({'dense_comparisons':rows,'page_without_explicit_cell_cross_terms':out}))
""",repo/W50)
    anchor=child(repo,r"""
import json,sys
import numpy as np
sys.path.insert(0,sys.argv[1])
import common as c
rows=[]
for A in (2**21,2**22):
    p=c.p_of(A)
    defects=[]
    edge=None
    for name in ('g','f'):
        g=c.particle(name,17,p,'A')
        ops=g['L']+g['K']
        ind=np.flatnonzero(c.ir_mask(g['cl'],3))
        defects.append(max(c.opnorm((ops[i]@ops[j]-ops[j]@ops[i]
                                  -sum(coeff*ops[k] for coeff,k in c.target_terms(i,j)))[:,ind])
                           for i,j in c.PAIRS))
        if name=='g':
            edge=c.opnorm(ops[3]@ops[4]-ops[4]@ops[3]+1j*ops[2])
    two=[]
    for pair in [('g','g'),('g','f')]:
        a,b=(c.particle(name,8,p,'A') for name in pair)
        x,y=(np.flatnonzero(c.ir_mask(x['cl'],2)) for x in (a,b))
        L,K=c.two_generators(a,b)
        two.append(max(c.opnorm(c.commutator_defect_cols(L+K,i,j,x,y)) for i,j in c.PAIRS))
    rows.append({'A':A,'one_ratio':max(defects)*A/(4*np.pi),'two_ratio':max(two)*A/(4*np.pi),'edge_norm':edge})
print(json.dumps(rows))
""",repo/W45)
    return {"species":sectors,"finite_matrix_controls":entropy_controls(),"isolated_dense_and_ablation":dense,
            "wave45_anchor_rebuild":anchor}
