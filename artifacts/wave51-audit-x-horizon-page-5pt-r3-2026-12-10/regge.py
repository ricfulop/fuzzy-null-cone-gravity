"""Direct disk evaluation and an independent finite-order Gauss connection expansion."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import json
import math
import argparse

from five_tree import (MP, M, P, U, V, D, A, B, PAIRS, adjacent, component, cycle,
                       gamma_ratio, invariant, pair_weights, quadrature, switched)

STATES = {
    "hhhhh":(M,P,M,P,P), "hhh_gg":(M,P,U,V,P), "hhh_psipsi":(M,P,D,A,P),
    "hh_g_psipsi":(M,P,A,B,V), "hh_g_psipsi_central_fermion":(M,P,V,A,B),
}
TRANSFERS = [(-.4,-.3),(-.1,-.075),(-.02,-.015),(-.002,-.0015)]


def geometry(ctx,S,t,u,w):
    t,u = ctx.mpf(t),ctx.mpf(u)
    kappa = -t-u+ctx.sqrt(t*u)
    s = ctx.mpc(S,3*w)
    jet = ctx.mpc(ctx.sqrt(kappa*S),w)
    root = ctx.sqrt(s)
    pp,pm,qp,qm = (s-jet+t)/root,-t/root,-u/root,(s-jet+u)/root
    cp,cm = (jet-t+u)/root,(jet-u+t)/root
    x = ctx.sqrt(pp*pm)
    y = (cp*cm-pp*pm-qp*qm)/(2*x)
    z = ctx.sqrt(qp*qm-y*y)
    momenta = [(-root,0,0,0),(pp,pm,x,x),(0,-root,0,0),
               (qp,qm,y+1j*z,y-1j*z),(cp,cm,-x-y-1j*z,-x-y+1j*z)]
    l,sq = [],[]
    for plus,minus,transverse,bar in momenta:
        if abs(plus)>abs(minus):
            # Fix the little-group phase of the two incoming spinors.
            r = ctx.sqrt(-plus if plus==-root else plus)
            l.append((r,bar*r/plus))
            sq.append((plus/r,transverse/r))
        else:
            r = ctx.sqrt(-minus if minus==-root else minus)
            l.append((transverse*r/minus,r))
            sq.append((bar/r,minus/r))
    inv = invariant(l,sq)
    return inv,l,sq


def direct_series(ctx, a,b,c,d,e):
    """Convergent direct series with an independently expanded tail.

    For t[n] the term ratio is a rational function of h=1/n. Expand the
    normalized tail T(n)=sum(t[k],k>=n)/t[n] from T(n)=1+r(n)T(n+1).
    Require agreement at two successively doubled cutoffs.
    """
    excess = d+e-a-b-c
    if excess.real<=0:
        raise ArithmeticError("Direct cyclic gauge does not converge")
    depth = 22
    top = [ctx.one,a+b+c,a*b+a*c+b*c,a*b*c]
    bottom = [ctx.one,1+d+e,d+e+d*e,d*e]
    rat = []
    for k in range(depth+2):
        rat.append((top[k] if k<len(top) else 0)-
                   sum(bottom[j]*rat[k-j] for j in range(1,min(k,3)+1)))

    def binom(power,k):
        return math.comb(power,k) if power>=0 and k<=power else (
            (-1)**k*math.comb(k-power-1,k) if power<0 else 0)

    tail = []
    for k in range(depth+1):
        convolution = sum(tail[j]*sum(rat[m]*binom(1-j,k+1-j-m)
                                     for m in range(k+2-j)) for j in range(k))
        tail.append(((1 if k==0 else 0)+convolution)/(excess+k))

    # A float check is inadequate because the central gauge individual sums
    # can undergo large cancellation when recombined across the two KLT terms.
    tol = 10**(-(34 if ctx.dps < 110 else 42))
    cutoff = max(512,int(8*max(abs(a),abs(b),abs(c),abs(d),abs(e))))
    term,total,previous = ctx.one,ctx.zero,None
    for n in range(180_000):
        if n==cutoff:
            estimate = total+n*term*ctx.polyval(tail[::-1],ctx.one/n)
            if previous is not None and abs(estimate-previous)<=tol*abs(estimate):
                return estimate,n
            previous = estimate
            cutoff *= 2
        total += term
        term *= (a+n)*(b+n)*(c+n)/((n+1)*(d+n)*(e+n))
    raise ArithmeticError(f"Direct 3F2 tail refinement failed, excess={complex(excess)}")


def central(order):
    for i in range(5):
        o = order[i:]+order[:i]
        if set((o[4],o[0])) in ({0,4},{2,4}):
            return o
    raise ValueError("Missing central-negative cyclic gauge")


def direct(ctx,v):
    a,b,c,d,e = v
    offset,other = e-b-c,d-a-b
    results,terms = [],0
    for shift,prefactor in ((0,a*c),(1,offset*other)):
        j,k,l = offset+shift,-a+shift,1-d
        m,n = 1-a-b+shift,1-c-d+shift
        value,count = direct_series(ctx,j,k,l,m,n)
        results.append(prefactor*gamma_ratio(ctx,(k,m-k,l,n-l),(m,n))*value)
        terms += count
    return [tuple(results)],terms


def gauss_branches(ctx,v,shift,cross):
    a,b,c,d,e = v
    i,j = d-a-b,e-b-c
    if cross:
        h = i-j
        q = 1+a-c-d
        first = (1-d,1-h-q,1-i-shift,1-h,1-a-i)
        second = (1-a-b-j,q+h,i+shift,1+h,1-c-d+shift+h)
        left = ctx.pi/ctx.sinpi(b)*gamma_ratio(ctx,(-a+shift,1-d,h),(second[0],i+shift,first[4]))
        right = gamma_ratio(ctx,(-a+shift,1-b,-c+shift,-h,q+h),(j+shift,q,second[4]))
    else:
        h = a-c
        first = (1-d,e,1+c-shift,1-h,1+c+j)
        second = (1+h-d,1-e,-c+shift,1+h,1-b-c+shift)
        left = gamma_ratio(ctx,(-a+shift,1-b,1-d,h,c+j+d),(second[0],first[4],i+shift))
        right = gamma_ratio(ctx,(1-b,-c+shift,-h,1-e),(1-h-e,second[4]))
    return ((left,first),(right,second))


def daughters(params,order):
    p,q,f,g,r = map(complex,params)
    # Expand the ratio of rising factorials by updating the power-series
    # coefficients of each finite product, rather than its logarithm.
    product = [1+0j]+[0j]*order
    sums = [0j]*(order+1)
    term = 1+0j
    z = p*q/r
    for n in range(220):
        for j in range(order+1):
            sums[j] += product[j]*term
        if n>=14 and max(abs(v*term) for v in product)<1e-32:
            return sums
        a,b,c = n/p,n/q,n/r
        nxt = []
        for j in range(order+1):
            val = product[j]
            if j>0:
                val += (a+b)*product[j-1]-c*nxt[j-1]
            if j>1:
                val += a*b*product[j-2]
            nxt.append(val)
        product = nxt
        term *= z*(f+n)/((g+n)*(n+1))
    raise ArithmeticError("Unconverged daughter expansion")


def expansion(ctx,v,cross,order):
    a,b,c,d,e = v
    all_terms = []
    for shift,prefactor in ((0,a*c),(1,(d-a-b)*(e-b-c))):
        coefficients = [ctx.zero]*(order+1)
        for pref,params in gauss_branches(ctx,v,shift,cross):
            for i,value in enumerate(daughters(params,order)):
                coefficients[i] += pref*value
        all_terms.append([prefactor*v for v in coefficients])
    return list(zip(*all_terms)),0


def amplitude(S,t,u,w,tensions,order=None,dps=50):
    ctx = MP.clone()
    ctx.dps = dps
    inv,l,sq = geometry(ctx,S,t,u,w)
    opened = {label:[component(l,sq,states,i) for i in (0,1)] for label,states in STATES.items()}
    results = {label:[ctx.zero]*(1 if order is None else order+1) for label in STATES}
    terms = 0
    for T,weight in tensions:
        T,weight = ctx.convert(T),ctx.convert(weight)
        for crossed,(left,right) in enumerate(PAIRS):
            sine = pair_weights(ctx,inv,T,left)
            if order is None:
                orders = [central(left),central(right)]
                functions = [direct(ctx,adjacent(inv,o,T)) for o in orders]
            else:
                orders = [left,right]
                functions = [expansion(ctx,adjacent(inv,o,T),crossed,order) for o in orders]
            terms += sum(count for _,count in functions)
            for label,builders in opened.items():
                left_series,right_series = [
                    [a*ym(o)+b*ym(switched(o)) for a,b in series]
                    for o,ym,(series,_) in zip(orders,builders,functions)]
                for i in range(len(left_series)):
                    results[label][i] += weight*sine*sum(left_series[j]*right_series[i-j] for j in range(i+1))
    return results,terms


def slopes(grid,values):
    return [(b-a)/math.log(v/u) for a,b,u,v in zip(values,values[1:],grid,grid[1:])]


def production(args):
    t,u,w,prescription = args
    k = -t-u+math.sqrt(t*u)
    tmax = 1 if prescription=="fixed" else 2.5
    grid = [(1000*tmax)**2/k*10**(j/2) for j in range(5)]
    if prescription=="fixed":
        nodes = [(1,1)]
    else:
        depth = {"source_contour":Fraction(1,5),"alternate_contour":Fraction(7,15)}[prescription]
        nodes = quadrature(48,depth)
    values = {key:[] for key in STATES}
    last = {key:[] for key in STATES}
    for S in grid:
        result,_ = amplitude(S,t,u,w,nodes,order=7)
        for key,series in result.items():
            value = sum(series[:-1])
            values[key].append(float(MP.log(abs(value))))
            last[key].append(float(abs(series[-1]/value)))
    return [{"sector":key,"t":[t,u],"width":w,"prescription":prescription,
             "form":"fixed" if prescription=="fixed" else "smeared",
             "s_grid":grid,"log_abs":value,"next_daughter":last[key],"slopes":slopes(grid,value)}
            for key,value in values.items()]


def check_direct(args):
    S,w,tension,*precision = args
    t,u = TRANSFERS[0]
    ex,count = amplitude(S,t,u,w,[(tension,1)],dps=precision[0] if precision else 92)
    approx,_ = amplitude(S,t,u,w,[(tension,1)],order=6,dps=92)
    return {"s":S,"width":w,"tension":[complex(tension).real,complex(tension).imag],"terms":count,
            "rel_dev":{key:float(abs(sum(approx[key])/series[0]-1)) for key,series in ex.items()},
            "direct_log_abs":{key:float(MP.log(abs(series[0]))) for key,series in ex.items()}}


def integrated_contour(args):
    width, n, depth = args
    t,u = TRANSFERS[0]
    S = 64.
    nodes = quadrature(n,depth)
    ex,terms = amplitude(S,t,u,width,nodes,dps=92)
    expanded,_ = amplitude(S,t,u,width,nodes,order=6)
    return {"s":S,"width":width,"nodes":n,"depth":float(depth),"terms":terms,
            "exact":{label:[float(row[0].real),float(row[0].imag)] for label,row in ex.items()},
            "rel_dev":{label:float(abs(sum(expanded[label])/row[0]-1)) for label,row in ex.items()}}


def production_jobs():
    jobs = [(t,u,w,"fixed") for t,u in TRANSFERS for w in (1,2,3)]
    jobs.extend((t,u,2,"source_contour") for t,u in TRANSFERS)
    jobs.extend((t,u,w,"source_contour") for t,u in (TRANSFERS[-1],) for w in (1,3))
    jobs.extend((t,u,2,"alternate_contour") for t,u in (TRANSFERS[0],TRANSFERS[-1]))
    return jobs


def direct_jobs():
    return [(s,w,T) for s in (100.,250.,625.) for w in (1,2,3) for T in (1.,2.,2.-.15j)]


def direct_secants(direct_rows):
    groups = defaultdict(list)
    for row in direct_rows:
        groups[row["width"],tuple(row["tension"])].append(row)
    result = []
    for (width,tension),rows in groups.items():
        grid = [r["s"] for r in rows]
        for label in STATES:
            values = [r["direct_log_abs"][label] for r in rows]
            result.append({"width":width,"tension":list(tension),"sector":label,"s_grid":grid,
                           "slopes":slopes(grid,values)})
    return result


def run(mode):
    output = {}
    with ProcessPoolExecutor(max_workers=3) as pool:
        if mode in ("all","production"):
            output["rows"] = [row for group in pool.map(production,production_jobs()) for row in group]
        if mode in ("all","direct"):
            output["direct"] = list(pool.map(check_direct,direct_jobs()))
            output["direct_secants"] = direct_secants(output["direct"])
        if mode in ("all","contours"):
            jobs = [(w,n,d) for w in (1,2,3) for n in (12,24) for d in (0,Fraction(1,5))]
            output["integrated_contours"] = list(pool.map(integrated_contour,jobs))
            refined = [(s,1,T,112) for s in (100.,250.,625.) for T in (2.,2.-.15j)]
            output["precision_witnesses"] = list(pool.map(check_direct,refined))
    return output


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--mode",choices=("all","production","direct","contours"),default="all")
    args=parser.parse_args()
    print(json.dumps(run(args.mode),indent=2,allow_nan=False))
