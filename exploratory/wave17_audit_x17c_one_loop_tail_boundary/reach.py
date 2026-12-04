"""Frozen C5 controls and a T6-direction lower/upper bracket for the 73-node model."""
from fractions import Fraction as F
from itertools import product
from math import floor, ceil
import json
from pathlib import Path
import sys

import numpy as np

from reproduce import dot, read, witness

sys.set_int_max_str_digits(0)


def main(src, cache):
    sys.path.insert(0,str(src/'vendor16c'))
    import solver
    import exact

    certs=src/'certs'
    c=np.array(list(map(F,read(src/'matching_v2.json')['membership']['center_dyadic'])))
    exact_match=np.array([F(str(v)) for v in read(src/'matching_v2.json')['total_at_gap'].values()])
    h=F(1,4)
    v0=c-h
    v=[v0,*[v0+8*h*e for e in np.eye(4,dtype=int)]]
    assert all(sum((g-v0)/(8*h))<=1 and min(g-v0)>=0
               for g in [c+h*np.array(e) for e in product((-1,1),repeat=4)])
    controls={'origin':c*0,'sign_flip':-c,'scale_10':10*c,'scale_100':100*c,'scale_1000':1000*c,
              'negative_tree_g0':[F(-10),F(0),F(0),F(0)],
              'negative_tree_g0_inside_simplex':[F(-1,8),F(0),F(0),F(0)]}

    out={'simplex':[list(map(str,e)) for e in v],'controls':{}}
    rows=np.load(cache/'states38_b300_j1000.npz')
    models={}
    for mode, power, extension in [('T6_p4',4,True),('T6_p3',3,True),('16C_p4',4,False)]:
        # Preserve exact exported anchor rows for the small probes. Use regenerated rows for larger lower bounds.
        name='islandT6' if mode.startswith('T6') else 'island16C'
        tbl=read(certs/f't6rows_{name}.json')
        gsource=np.array(tbl['source']); gC=np.array(tbl['C'])
        lam=F('0.0012500000000000002') if mode.startswith('T6') else F(0.02173661619638152)
        nodes={n['x']:n['dx'] for n in read(src/'results'/'nodes_b300_j1000.json')}
        small={k:np.array(tbl[k]) for k in ('nn','psd','cn','cp')}
        small.update(meta_n=tbl['meta_n'],meta_b=tbl['meta_b'])
        masks=[]
        for kind in ('sc','bl'):
            _,J,X=rows[f'{kind}_meta'].T
            filt=(J<=100)|((X<8)&(J<=1000)&(J%8<=1))
            masks.append(np.unique(np.r_[np.flatnonzero(filt),tbl['ids'][0 if kind=='sc' else 1]]))
        N,B=masks
        def caps(key,m):
            _,j,x=rows[f'{key}_meta'][m].T
            return 2*(2*j+1)*np.array([nodes[a] for a in x])/(np.pi*float(lam)*x**power)
        def meta(key,m):
            return [(('eq','opp','pair')[int(k)],int(j),float(x)) for k,j,x in rows[f'{key}_meta'][m]]
        wide=dict(nn=rows['sc_rows'][N],psd=rows['bl_rows'][B],
                  cn=caps('sc',N),cp=caps('bl',B),meta_n=meta('sc',N),meta_b=meta('bl',B))
        if power==3:
            small['cn']=small['cn']*np.array([r[2] for r in small['meta_n']])
            small['cp']=small['cp']*np.array([r[2] for r in small['meta_b']])

        def assess(tab,target,repair=True):
            nn,psd,cn,cp=(tab[k] for k in ('nn','psd','cn','cp'))
            b=[F(s)+dot(r,target) for s,r in zip(gsource,gC)]
            info,weights=solver.joint(nn,psd,cn,cp,np.array(list(map(float,b))),
                                      np.empty((len(b),0)),phase=True,max_iter=100)
            got=dict(status=info['status'],phase=info['phase'],residual=info['abs_residual'])
            if repair and abs(info['phase'])<1e-8 and len(nn)+len(psd)>0:
                from reproduce16 import repair as fix
                M=exact.physical_matrix(nn,psd,np.empty((len(b),0)))
                g=list(map(str,target))
                try:
                    q=fix(M,cn,cp,b,weights,0)
                    packet=dict(free=[],screen=False,ids=[list(range(len(nn))),list(range(len(psd)))],
                                fixed=dict(zip(map(str,range(4)),g)),wilson=g,weights=q)
                    got.update(witness(packet,tab,gsource,gC))
                except (AssertionError, ValueError, ZeroDivisionError) as exc:
                    got.update(exact=False,repair_issue=type(exc).__name__)
            return got
        models[mode]={}
        for k,point in controls.items():
            row=assess(small,point)
            if not row.get('exact') and extension and k!='negative_tree_g0_inside_simplex':
                row=assess(wide,point)
            models[mode][k]=row
            print(mode,k,row,file=sys.stderr,flush=True)
        if mode!='16C_p4':
            # This optimum only gives a proposed lower endpoint. It is verified with a feasible target below it.
            nn,psd,cn,cp=(wide[k] for k in ('nn','psd','cn','cp'))
            slope=(gC@c.astype(float))[:,None]
            run,_=solver.joint(nn,psd,cn,cp,gsource,slope,phase=False,
                               objective=np.array([-1.0]),max_iter=150)
            estimate=run['wilson'][0]
            checks={}
            if estimate>1000:
                for relative in (.99,.95,.8):
                    low=floor(relative*estimate)
                    checks[str(low)]=assess(wide,low*c)
                    if checks[str(low)].get('exact'):
                        break
            sep=read(certs/'outside_b300_j1000_b3d_pg0.json')
            y=list(map(F,sep['y']))
            intercept=dot(y,gsource)
            exact_slope=dot([dot(y,gC[:,k]) for k in range(4)],c)
            ratio=F(0.02173661619638152)/lam
            # For x^3, the x^4 support bound can be inflated by max x on this mass grid.
            # The p4 and p3 fits use the same rows but different caps.
            base_bound=(F(sep['sigma_explicit_robust_upper'])+F(sep['tail_upper']))*ratio
            if power==3:
                t=read(certs/'tailcert_b300_j1000_b3d_pg0.json')
                from reproduce import support, PI_LOW
                dense={k:rows[k] for k in rows.files}
                base_bound=ratio*support(y,dense,3,nodes)[1]
                for nd in read(src/'results'/'nodes_b300_j1000.json'):
                    node=t['nodes'].pop(0)
                    x=F(nd['x'])
                    assert x==F(node['x'])
                    base_bound+=2*F(nd['dx'])*sum(F(node[f]['sqrt2N_upper']) for f in ('eq','opp','mix'))/(PI_LOW*lam*x**3*(1+nd['J_A']))
            endpoint=(base_bound-intercept)/exact_slope
            synthetic=ceil(endpoint)+1
            assert intercept+synthetic*exact_slope>base_bound
            models[mode]['direction']=dict(restricted_tmax=estimate,restricted_status=run['status'],
                lower_checks=checks,upper=float(endpoint),synthetic_outside_scale=synthetic,
                upper_actual_modular_direction=float((base_bound-intercept)/dot([dot(y,gC[:,k]) for k in range(4)],exact_match)))
    out['controls']=models
    return out


if __name__=='__main__':
    import importlib.util
    src,cache=[Path(x).resolve() for x in sys.argv[1:3]]
    sys.path.insert(0,str(src/'vendor16c'))
    spec=importlib.util.spec_from_file_location('reproduce16',src/'vendor16c'/'reproduce.py')
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    sys.modules['reproduce16']=module
    print(json.dumps(main(src,cache),indent=2,allow_nan=False))
