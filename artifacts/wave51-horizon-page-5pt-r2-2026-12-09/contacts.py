"""Wave 49 linear matter targets and inverse-soft graviton radiation on a chart."""
from decimal import Decimal as D
from fractions import Fraction as Q

from amplitudes import bracket, gamma, invariants, rule
from kinematics import add, convert, momentum, points, scaled, soft_point
from scattering import estimate, leading_factor, relative


def stieltjes(s, nodes):
    return sum(weight/(u-s) for u,weight in rule(nodes))


def strength(sector, nodes):
    return D(2 if sector == "photon" else 1)/(3*stieltjes(D(0),nodes)**2)


def reduced_contact(inv, sector, nodes):
    s,t,u = inv
    a,b,c = (stieltjes(w,nodes) for w in inv)
    return strength(sector,nodes)*s*s*(a*b+a*c+b*c)


def matter4(l, r, sector, nodes):
    p = invariants(l,r)
    s,t,u = (p[0][k] for k in (1,2,3))
    spin = bracket(r[0],r[1])*bracket(l[2],l[3])
    little_group = (spin/s)**(2 if sector == "photon" else 1)
    numerator = s**4 if sector == "photon" else s*s*(s*s-D("1.5")*t*u)
    vs = sum(weight*(gamma(1-s/a)*gamma(1-t/a)*gamma(1-u/a))/
             (gamma(1+s/a)*gamma(1+t/a)*gamma(1+u/a)) for a,weight in rule(nodes))
    regulator = D("1e-12")
    pole = (s-regulator)*(t-regulator)*(u-regulator)
    return little_group*(numerator*(1/pole+(vs-1)/(s*t*u))+
                         reduced_contact((s,t,u),sector,nodes))


def inverse_soft(l, r, sector, nodes):
    """External emissions with symmetric on-shell, momentum-conserving recoil."""
    q, drive = l[4],r[4]
    prefactor, result = bracket(l[0],q)*bracket(l[1],q), D(0)
    for k in (2,3):
        factor = (-bracket(drive,r[k])/bracket(q,l[k]) *
                  bracket(l[0],l[k])*bracket(l[1],l[k])/prefactor)
        for reference in (0,1):
            shifted = r[:4]
            shifted[k] = add(shifted[k],scaled(bracket(l[reference],q)/bracket(l[reference],l[k]),drive))
            shifted[reference] = add(shifted[reference],scaled(bracket(l[k],q)/bracket(l[k],l[reference]),drive))
            if max(map(abs,momentum(l[:4],shifted))) > D("1e-60"):
                raise ArithmeticError("Inverse soft recoil lost momentum")
            result += factor*matter4(l[:4],shifted,sector,nodes)/2
    return result


def run(seed):
    shifts = [reduced_contact(tuple(map(D,(".3","-.1","-.2"))),sec,112)
              for sec in ("photon","fermion")]
    rows = []
    for ix,(l,r,q,d) in enumerate(points(seed+105,4,3)):
        for parity in (False,True):
            angles, squares, soft, drive = (r,l,d,q) if parity else (l,r,q,d)
            a,b=convert(angles),convert(squares)
            qd,dd=convert([soft,drive])
            g0,g1=leading_factor(a,b,qd,dd)
            for sector in ("photon","fermion"):
                samples=[]
                for step in (1,2,3):
                    e=Q(step,10**14)
                    ll,rr=soft_point(angles,squares,soft,drive,e)
                    assert not any(momentum(ll,rr))
                    samples.append((D(step)/10**14)**3*inverse_soft(convert(ll),convert(rr),sector,80))
                observed0,observed1=estimate([D("1e-14"),*samples])
                hard=matter4(a,b,sector,80)
                # Independently differentiate the hard target on its exact conserving chart.
                from kinematics import solve
                h=D("1e-11")
                derivatives=[]
                for k in (2,3):
                    side=[]
                    for sign in (1,-1):
                        shifted=list(b)
                        shifted[k]=add(shifted[k],scaled(sign*h,dd))
                        side.append(matter4(a,solve(a,shifted),sector,80))
                    derivatives.append((side[0]-side[1])/(2*h))
                # The leading soft function on the forward chart also differentiates
                # through the small recoil of the two reference legs. Their g0 weights vanish.
                predicted1=sum(x*y for x,y in zip(g1,derivatives))
                rows.append({"draw":ix,"parity":parity,"sector":sector,"lead_error":relative(observed0,g0*hard),
                             "sublead_error":relative(observed1,predicted1)})
    return {"photon":float(shifts[0]),"fermion":float(shifts[1]),"box_scope":"eikonal",
            "completion":"soft_chart","ward_error":None,"samples":rows,
            "soft_residuals":[r[k] for r in rows for k in ("lead_error","sublead_error")]}
