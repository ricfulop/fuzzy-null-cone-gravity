"""Independent checks of the frozen 17C packet. Usage: python reproduce.py SOURCE CACHE."""
import csv
from fractions import Fraction as Q
from hashlib import sha256
from math import isqrt, lcm
from pathlib import Path
import json
import subprocess
import sys

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.special import eval_jacobi, roots_legendre

sys.set_int_max_str_digits(0)
P_MIN, P_MAX = Q(1, 100), Q(199, 200)
FAMILIES = ('eq', 'opp', 'mix')
LAM = Q(0.02173661619638152)
PI_LOW = Q('3.141592653589793')
RAYS = (0, 6, 7, 12, 18, 19)
DIRS = ('mg0', 'pg2', 'ppp')


def read(path):
    return json.loads(path.read_text())


def dot(a, b):
    return sum((Q(x) * Q(y) for x, y in zip(a, b) if x and y), Q(0))


def v_polynomials(y):
    p = sp.Symbol('p')
    u = 2*p/P_MAX - 1
    coeffs = [sp.Poly(sum(y[9*k+j]*sp.chebyshevt(j,u) for j in range(9)),p)
              for k in range(4)]
    assert not any(y[36:]) and (coeffs[2] + p**4*coeffs[0]).is_zero
    for idx, order in ((0,2),(1,2),(3,4)):
        for d in range(order):
            assert coeffs[idx].diff((p,d)).eval(P_MIN) == 0
    return [sp.Poly(v*(P_MAX-p)**4,p) for v in coeffs]


def independent_norms(poly, x, fam):
    # Differentiate in z independently, with no reuse of the p-space operator.
    z = sp.Symbol('z', real=True)
    p = poly[0].gen
    r = (1-z)/2
    q = x*r
    if fam == 'eq':
        h, pot = (x/4)*(poly[0].as_expr()/(1-r) - poly[1].as_expr()/x
                        + poly[2].as_expr()/x**2), 0
    elif fam == 'opp':
        h, pot = (x/4)*(poly[0].as_expr()*(1-r)**2 + poly[1].as_expr()/x
                        + poly[2].as_expr()/(x**2*(1-r)))/(1-r)**4, 32/(1+z)
    else:
        h, pot = poly[3].as_expr()*(2-r)/(4*r*(1-r)**2), 16/(1-z*z)
    h = h.subs(p, sp.sqrt(q))
    op = sp.diff((1-z*z)*sp.diff(h,z),z) - pot*h
    evaluate = sp.lambdify(z,op,'mpmath',cse=True)
    mx = mp.mpf(x.numerator)/x.denominator
    endpoints = [mp.mpf(P_MIN.numerator)/P_MIN.denominator, mp.mpf('.03'),
                 mp.mpf('.12'),mp.mpf('.35'),mp.mpf('.7'),mp.mpf('.95'),
                 mp.mpf(P_MAX.numerator)/P_MAX.denominator]
    return mp.quad(lambda p: evaluate(1-2*p*p/mx)**2*4*p/mx,endpoints)


def mantissa_rows(row):
    m,e = np.frexp(row)
    m = (m*2.**53).astype(np.int64)
    e = e-53
    lowest = int(np.min(e[m != 0]))
    return [(int(v) << int(k-lowest) if v else 0) for v,k in zip(m,e)], lowest


def support(y, states, power, widths):
    # Evaluate exact dyadic dot products and enclose the spectral root with ceiling isqrt.
    # Robust radius is computed exactly instead of using floating point inflation.
    D = lcm(*(v.denominator for v in y))
    Y = [int(a*D) for a in y]
    relative = Q(1,10**7)
    sums = [Q(0),Q(0)]
    for kind in ('sc','bl'):
        grouped = states[f'{kind}_rows'].reshape((-1,1 if kind=='sc' else 3,38))
        caps = states[f'{kind}_cap']
        X = states[f'{kind}_meta'][:,2]
        J = states[f'{kind}_meta'][:,1]
        if power == 3:
            caps = (2*(2*J+1)*np.array([widths[x] for x in X]))/(np.pi*float(LAM)*X**3)
        acc = {}
        for data, cap in zip(grouped,caps):
            entries = [mantissa_rows(row) for row in data]
            e = min(k for _, k in entries)
            pairs = []
            radius = 0
            for m,k in entries:
                products = [a*b for a,b in zip(Y,m)]
                pairs.append(sum(products) << (k-e))
                radius += sum(map(abs,products)) << (k-e)
            if kind == 'sc':
                value = 2*max(pairs[0],0)
            else:
                a,b,c = pairs
                disc = (a-b)**2+c*c
                root = isqrt(disc)
                value = 2*max(a+b,0) if 4*a*b>=c*c else a+b+root+(root*root<disc)
            cq = Q(float(cap))
            key = e-(cq.denominator.bit_length()-1)
            exact, robust = acc.get(key,(0,0))
            perturbed = value*10**7+2*radius if kind == 'bl' else max(0,2*(pairs[0]*10**7+radius))
            acc[key] = exact+cq.numerator*value, robust+cq.numerator*perturbed
        sums[0] += sum((Q(a)*Q(2)**k for k,(a,b) in acc.items()),Q(0))/(2*D)
        sums[1] += sum((Q(b)*Q(2)**k for k,(a,b) in acc.items()),Q(0))*relative/(2*D)
    return sums


def independent_rows(x, j, panels=320, order=24):
    # Subdivide uniformly in p, with a separate Jacobi evaluator from the archived recurrence.
    edges = np.linspace(float(P_MIN),float(P_MAX),panels+1)
    g,w = roots_legendre(order)
    p = ((edges[1:]+edges[:-1])/2)[:,None] + np.diff(edges)[:,None]*g/2
    wt = (np.diff(edges)[:,None]*w/2*p).ravel()
    p = p.ravel()
    q = p*p
    phi = np.polynomial.chebyshev.chebvander(2*p/float(P_MAX)-1,8)
    phi = (wt*(float(P_MAX)-p)**4)[:,None]*phi
    q0 = .0004
    z,z0 = 1-2*q/x, 1-2*q0/x
    result = {}
    L,L0 = eval_jacobi(j,0,0,z),eval_jacobi(j,0,0,z0)
    sub = L0/(x*x*(x-q))
    result['eq'] = np.r_[(L*x/(x-q)-q**3*sub)@phi,(-L/x)@phi,
                          (L/x**2-q*sub)@phi,np.zeros(9),L0/x**2,L0/x**4]
    if j>=4:
        O,O0 = eval_jacobi(j-4,0,8,z),eval_jacobi(j-4,0,8,z0)
        c = q0-x
        sub = O0/(x*c*(c-q))
        result['opp'] = np.r_[(O*((x-q)/x)**2+q**3*sub)@phi,(O/x)@phi,
                               (O/(x*(x-q))+q*sub)@phi,np.zeros(9),-O0/(x*c),-O0/(x*c**3)]
        pref = np.sqrt(np.prod([(j+k)/(j-k+1) for k in range(1,5)]))
        M = pref*eval_jacobi(j-4,4,4,z)
        result['mix'] = np.r_[np.zeros(27),(M*q*(2*x-q)/x**3)@phi,0,0]
    return result


def witness(packet, rows, source, contacts):
    ns,nb = len(rows['nn']),len(rows['psd'])
    assert not packet['free'] and not packet['screen']
    assert len(set(packet['ids'][0])) == ns and len(set(packet['ids'][1])) == nb
    assert all(t[0] in ('eq','opp','pair') for ts in (rows['meta_n'],rows['meta_b']) for t in ts)
    v = [Q(s) for s in packet['weights']]
    g = [Q(packet['fixed'][str(i)]) for i in range(4)]
    if 'wilson' in packet:
        assert g == list(map(Q,packet['wilson']))
    assert len(v)==ns+3*nb and all(0<=w<=Q(c) for w,c in zip(v[:ns],rows['cn']))
    blocks = [v[ns+i*nb:ns+(i+1)*nb] for i in range(3)]
    for a,b,w,c in zip(*blocks, map(Q,rows['cp'])):
        assert 0<=a<=c and 0<=b<=c and w*w<=min(a*b,(c-a)*(c-b))
    matrix = np.vstack([rows['nn'],*[np.array(rows['psd'])[:,k] for k in range(3)]])
    residuals = [dot(col,v)-Q(s)-dot(c,g) for col,s,c in zip(matrix.T,source,contacts)]
    return dict(exact=not any(residuals), max_abs_residual=float(max(map(abs,residuals))),
                scalars=ns, blocks=nb)


def manifest(source):
    result={}
    for folder in ('vendor16c','vendor_x16c'):
        with (source/folder/'MANIFEST.tsv').open() as f:
            rows=list(csv.reader(f,delimiter='\t'))[1:]
        for name, commit, path, digest in rows:
            bv=subprocess.check_output(['git','show',f'{commit}:{path}'])
            assert sha256(bv).hexdigest()==digest
            assert bv==(source/folder/name).read_bytes()
        result[folder]=len(rows)
    return result


def select_export(export, packet):
    ids=packet['ids']
    indices=[[export['ids'][k].index(i) for i in ids[k]] for k in (0,1)]
    return {key:[export[key][i] for i in indices[k]]
            for k,keys in enumerate((('nn','cn','meta_n'),('psd','cp','meta_b'))) for key in keys}


def select_cache(states, packet):
    out={}
    for kind, k, label, name in (('sc',0,'nn','n'),('bl',1,'psd','b')):
        ids = packet['ids'][k]
        out[label]=states[f'{kind}_rows'][ids]
        out[f'c{name}']=states[f'{kind}_cap'][ids]
        out[f'meta_{name}']=[(('eq','opp','pair')[int(t)],int(j),float(x))
                             for t,j,x in states[f'{kind}_meta'][ids]]
        assert [list(row) for row in out[f'meta_{name}']]==packet[f'meta_{name}']
    # Historically the name of the block cap is cp.
    out['cp']=out.pop('cb')
    return out


def archive_checks(source, cache):
    sys.path.insert(0,str(source))
    import separator as sep
    source_vec,contacts=sep.source_and_contacts()
    certs=source/'certs'
    center=read(certs/'inside_b300_j1000_center.json')
    # Centre rows are exported, independently of the regenerated bulk cache.
    centre_export=read(certs/'rows_b300_j1000_center.json')
    witnesses={'center':witness(center,centre_export,source_vec,contacts)}
    membership={}
    for model in ('island16C','islandT6'):
        table=read(certs/f't6rows_{model}.json')
        membership[model]=[witness(read(source/n),select_export(table,read(source/n)),table['source'],table['C'])
                           for n in table['witnesses']]
    base=np.load(cache/'states38_b300_j1000.npz')
    for label in ['ray06','ray19',*[f'b3d_{d}' for d in DIRS]]:
        packet=read(certs/f'inside_b300_j1000_{label}.json')
        witnesses[label]=witness(packet,select_cache(base,packet),source_vec,contacts)
    path=cache/'states38_b300_j3000.npz'
    if path.exists():
        packet=read(certs/'inside_b300_j3000_ray00.json')
        with np.load(path) as deep:
            witnesses['deep_ray00']=witness(packet,select_cache(deep,packet),source_vec,contacts)
    nodes=read(source/'results'/'nodes_b300_j1000.json')
    widths={n['x']:n['dx'] for n in nodes}
    print('witnesses',witnesses,flush=True)
    print('T6 vertex witnesses',membership,flush=True)
    outside={}
    states={k:base[k] for k in base.files}
    for suff in [*[f'ray{k:02}' for k in RAYS],*[f'p3_ray{k:02}' for k in RAYS],*[f'b3d_{d}' for d in DIRS]]:
        c=read(certs/f'outside_b300_j1000_{suff}.json')
        t=read(certs/f'tailcert_b300_j1000_{suff}.json')
        y=list(map(Q,c['y']))
        v_polynomials(y)
        power=c['model'].get('cap_power',4)
        tail=Q(0)
        for n,row in zip(nodes,t['nodes'],strict=True):
            x=Q(row['x'])
            assert x==Q(n['x'])
            upper=[Q(row[f]['sqrt2N_upper']) for f in FAMILIES]
            assert all(a*a>=2*Q(row[f]['N_upper']) for a,f in zip(upper,FAMILIES))
            tail+=2*Q(n['dx'])*sum(upper)/(PI_LOW*LAM*x**power*(1+n['J_A']))
        assert tail==Q(c['tail_upper'])
        yc=[dot(y,v) for v in contacts.T]
        slope=dot(yc,c['direction'])
        intercept=dot(y,source_vec)+dot(yc,sep.CENTER)
        orig_intercept,orig_slope=map(Q,(c['y_dot_b_center'],c['y_dot_Cd']))
        orig_sig=list(map(Q,(c['sigma_explicit_upper'],c['sigma_explicit_robust_upper'])))
        assert orig_slope>0 and slope>0
        orig=[Q(c[key]) for key in ('t_out_certified','t_out_robust')]
        def bracket(t,b,d,ss):
            return b+t*d>ss+tail and b+(t-Q(1,2**20))*d<=ss+tail
        reconstructed=support(y,states,power,widths)
        outside[suff]=dict(
            original_grid=[bracket(u,orig_intercept,orig_slope,s) for u,s in zip(orig,orig_sig)],
            rebuilt_grid=[bracket(u,intercept,slope,s) for u,s in zip(orig,reconstructed)],
            rebuilt_thresholds=[float((s+tail-intercept)/slope) for s in reconstructed],
            plain_support_delta=float(reconstructed[0]-orig_sig[0]),
            source_pairing_delta=float(intercept-orig_intercept),
            contact_direction_delta=float(slope-orig_slope),
            robust_upper_delta=float(reconstructed[1]-orig_sig[1]))
        print('outside',suff,outside[suff],flush=True)
    samples=[]
    for pos in [0,1,5,12,20,29,37,45,53,61,68,72]:
        x=nodes[pos]['x']
        for kind in ('sc','bl'):
            idx=np.flatnonzero(states[f'{kind}_meta'][:,2]==x)
            for i in idx[np.linspace(0,len(idx)-1,9,dtype=int)]:
                t,j,_=states[f'{kind}_meta'][i]
                rows=independent_rows(x,int(j))
                keys=FAMILIES if kind=='bl' else (FAMILIES[int(t)],)
                for key,v in zip(keys,states[f'{kind}_rows'][i].reshape(-1,38)):
                    new=rows[key]
                    used=v!=0
                    rel=np.abs((new[used]-v[used])/v[used])
                    samples.append((float(max(rel)),float(x),int(j),key,int(np.flatnonzero(used)[np.argmax(rel)])))
    return dict(manifests=manifest(source),witnesses=witnesses,t6_vertices=membership,outside=outside,
                quadrature=dict(states=216,component_rows=len(samples),worst=sorted(samples,reverse=True)[:10]))


if __name__=='__main__':
    src,cache,out=map(lambda p:Path(p).resolve(),sys.argv[1:4])
    data=archive_checks(src,cache)
    out.write_text(json.dumps(data,allow_nan=False,indent=2)+'\n')
