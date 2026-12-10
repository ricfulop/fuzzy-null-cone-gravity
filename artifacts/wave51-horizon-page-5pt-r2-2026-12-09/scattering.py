"""Fresh five-point amplitudes and finite-limit extrapolations."""
from decimal import Decimal as D
from fractions import Fraction as Q

from amplitudes import SECTORS, bracket, builders, contract, four, invariants, kernel, tree_kernel
from kinematics import add, collinear_point, convert, momentum, points, scaled, soft_point, solve


def relative(a,b):
    return float(abs(a-b)/max(abs(b),D("1e-40")))


def leading_factor(l,t,q,r):
    rat = [-bracket(r,t[k])/bracket(q,l[k]) for k in (2,3)]
    ref = [[bracket(l[j],l[k])/bracket(l[j],q) for k in (2,3)] for j in (0,1)]
    return sum(a*b*c for a,b,c in zip(rat,*ref)), [a*(b+c)/2 for a,b,c in zip(rat,*ref)]


def estimate(samples):
    """Intercept and first derivative of a quadratic fit at e, 2e, 3e."""
    h,a,b,c = samples
    return 3*a-3*b+c,(-5*a+8*b-3*c)/(2*h)


def random_checks(seed, *, soft_power=15, soft_terms=164, soft_nodes=48, hard_draws=4, collinear_draws=3):
    hard_rows=[]
    for l,t,_,_ in points(seed,5,hard_draws):
        assert not any(momentum(l,t))
        dl,dt = convert(l),convert(t)
        coarse, fine = kernel(dl,dt,32,88),kernel(dl,dt,48,112)
        rels = {}
        for parity in (False,True):
            for sector in SECTORS:
                left,right=builders(dl,dt,sector,parity)
                a,b=contract(coarse,left,right),contract(fine,left,right)
                rels[f"{sector}/{parity}"]={"amplitude":str(b),"quadrature_relative":relative(a,b)}
        hard_rows.append({"spinors":[[list(map(str,x)) for x in side] for side in (l,t)],"channels":rels})
    soft_rows=[]
    for ix, (l,t,q,r) in enumerate(points(seed+1,4,3)):
        for parity in (False,True):
            angle, square = (t,l) if parity else (l,t)
            q_angle,q_square=(r,q) if parity else (q,r)
            base_a,base_b = map(convert,(angle,square))
            da,db = convert([q_angle,q_square])
            g0, g1 = leading_factor(base_a,base_b,da,db)
            if parity:
                g0, g1 = -g0, [-x for x in g1]
            photon = bracket(base_a[2],base_a[3])/(bracket(base_a[2],da)*bracket(da,base_a[3]))
            if parity:
                photon = -photon
            h = Q(1,10**soft_power)
            sample_values = {}
            modes=[(s,"default",3) for s in SECTORS[:-1]]+[(SECTORS[-1],"grav",3),(SECTORS[-1],"default",2)]
            for step in (1,2,3):
                la,ta = soft_point(angle,square,q_angle,q_square,h*step)
                assert not any(momentum(la,ta))
                dl,dt = map(convert,(ta,la) if parity else (la,ta))
                rows=kernel(dl,dt,soft_nodes,soft_terms)
                for sec,mode,power in modes:
                    left,right=builders(dl,dt,sec,parity,mode)
                    sample_values.setdefault((sec,mode),[]).append(
                        contract(rows,left,right)*(D(step)/10**soft_power)**power)
            for sec,mode,power in modes:
                dl,dt = (base_b,base_a) if parity else (base_a,base_b)
                target4=four(dl,dt,sec,parity,mode,size=soft_nodes)
                lead=(g0 if power==3 else photon)*target4
                measured0,measured1=estimate([D(10)**-soft_power,*sample_values[sec,mode]])
                # Fix the sign of each builder relative to the chosen soft convention.
                sign = 1 if not parity else -1
                if sec == SECTORS[-1]:
                    sign = 1 if (mode == "default" or parity) else -1
                row={"sample":ix,"parity":parity,"sector":sec,"mode":mode,"leading_sign":sign,
                     "s0_rel":relative(measured0,sign*lead)}
                if power==3:
                    for dressed in (True,False):
                        deriv=[]
                        d=D("1e-12")
                        for k in (2,3):
                            vals=[]
                            for step in (d,-d):
                                shifted = list(base_b)
                                shifted[k] = add(shifted[k],scaled(step,db))
                                other = solve(base_a,shifted)
                                x,y=(other,base_a) if parity else (base_a,other)
                                vals.append(four(x,y,sec,parity,mode,dressed=dressed,size=soft_nodes))
                            deriv.append((vals[0]-vals[1])/(2*d))
                        predicted=sign*sum(a*b for a,b in zip(g1,deriv))
                        row["s1_dressed" if dressed else "s1_tree"]=str(predicted)
                        if dressed:
                            row["s1_rel"]=relative(measured1,predicted)
                            row["s1_measured"]=str(measured1)
                soft_rows.append(row)
    coll=[]
    for ix,(l,t,q,r) in enumerate(points(seed+2,4,collinear_draws)):
        a,b = [(Q(3,5),Q(4,5)),(Q(5,13),Q(12,13)),(Q(8,17),Q(15,17))][ix]
        for parity in (False,True):
            left,right,qa,ra = (t,l,r,q) if parity else (l,t,q,r)
            for eps in (Q(1,10**8),Q(1,10**15)):
                ll,tt=collinear_point(left,right,qa,ra,eps,a,b)
                assert not any(momentum(ll,tt))
                dl,dt = map(convert,(tt,ll) if parity else (ll,tt))
                rows=kernel(dl,dt,32,88)
                split = -bracket(tt[0],tt[1])/bracket(ll[0],ll[1])*a**6/b**2
                fac=D(split.numerator)/D(split.denominator)
                for sec in SECTORS:
                    gl,gr=builders(dl,dt,sec,parity)
                    v=contract(rows,gl,gr)
                    target=fac*four(convert(l),convert(t),sec,parity,"collinear",size=32)
                    sign = -1 if sec == SECTORS[-1] else 1
                    coll.append({"sample":ix,"parity":parity,"sector":sec,"eps":str(eps),
                                 "sign":sign,"relative":relative(v,sign*target)})
    return {"fresh":hard_rows,"single_soft":soft_rows,"collinear":coll}


def double_soft(seed):
    import random
    rng=random.Random(seed+7)
    def spinor():
        return tuple(Q(rng.randrange(-10,11),13) for _ in range(2))
    def pair():
        while True:
            x,y=spinor(),spinor()
            if bracket(x,y): return x,y
    out=[]
    for opposite in (False,True):
        for draw in range(2):
            def configuration(u,v):
                if opposite:
                    t=[hard[0],scaled(u,r4),hard[1],hard[2],scaled(v,r5)]
                    l=[eta,scaled(u,q4),eta,eta,scaled(v,q5)]
                    l=solve(t,l,(2,3))
                else:
                    l=hard+[scaled(u,q4),scaled(v,q5)]
                    t=solve(l,paired+[scaled(u,r4),scaled(v,r5)],(1,2))
                return l,t

            scan_roots=(Q(1,10**4),Q(1,10**5))
            while True:
                e,f=pair()
                q4,q5=pair()
                r4,r5=pair()
                eta=spinor()
                if any(not bracket(x,eta) for x in (q4,q5,r4,r5)) or 0 in eta+r4:
                    continue
                if any(not bracket(x,y) for x in (e,f,add(e,f)) for y in (q4,q5,r4,r5)):
                    continue
                hard=[scaled(-1,add(e,f)),e,f]
                paired=[eta]*3
                configs=[configuration(u,v) for root in scan_roots
                         for u,v in ((root,root**3),(root**3,root),(root,root))]
                if all(all(bracket(l[i],l[j])*bracket(t[i],t[j])
                           for i in range(5) for j in range(i)) for l,t in configs):
                    break

            def evaluate(u,v):
                l,t=configuration(u,v)
                assert not any(momentum(l,t))
                pole=invariants(l,t)[1 if opposite else 3][4]
                dl,dt=convert(l),convert(t)
                from amplitudes import parketaylor
                a=parketaylor(dl,((0,1,4),))
                return contract(kernel(dl,dt,24,88),a,a), D(pole.numerator)/D(pole.denominator)
            results=[]
            for u in scan_roots:
                v=u**3
                ma,_=evaluate(u,v)
                mb,_=evaluate(v,u)
                ms,ps=evaluate(u,u)
                norm= v*v if opposite else (u*v)**2
                scale=D(norm.numerator)/D(norm.denominator)
                results.append({"soft_root":str(u),"first":str(scale*ma),"second":str(scale*mb),
                                "commutator":str(scale*(ma-mb)),"double_pole_proxy":str(ps*ps*ms)})
            bms_target=None
            if opposite:
                a,b,c=hard
                m3=bracket(b,c)**6/(bracket(c,a)**2*bracket(a,b)**2)
                tx,ty=(Q(1),Q(0)),(Q(0),Q(1))
                if bracket(tx,r4)*bracket(ty,r4):
                    s0=sum(-bracket(q4,eta)*bracket(tx,k)*bracket(ty,k)
                           /(bracket(r4,k)*bracket(tx,r4)*bracket(ty,r4)) for k in hard)
                    target=-bracket(r5,r4)*bracket(eta,q4)**2/(bracket(q5,q4)*bracket(eta,q5)**2)*s0*m3
                    bms_target=str(D(target.numerator)/D(target.denominator))
            out.append({"opposite":opposite,"draw":draw,"hierarchies":results,"bms_target":bms_target})
    return out
