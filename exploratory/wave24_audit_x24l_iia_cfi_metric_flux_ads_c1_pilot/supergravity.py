"""Independent check of the CFI superpotential, SUSY solution and controls."""
from itertools import product
import numpy as np
import sympy as sp

I = sp.I
FIELDS = sp.symbols("S U1 U2 U3 T1 T2 T3")
B = 4 * (sp.ones(3) - 2 * sp.eye(3))


def matrix(h, h0):
    return sp.Matrix([[-h0, h, h, h]] + [[16, *B.row(i)] for i in range(3)])


def cfi(h, h0, q, e=0, e0=0, m=4):
    t = FIELDS[4:]
    periods = sp.Matrix(FIELDS[:4])
    return (e0 + I * e * sum(t) - q * (t[0]*t[1] + t[0]*t[2] + t[1]*t[2])
            + I * m * sp.prod(t) - (sp.Matrix([[I, *t]]) * matrix(h, h0) * periods)[0])


def potential_at_real(w, fields, weights):
    terms = [2*f*sp.diff(w, f)/k - w for f, k in zip(fields, weights)]
    return sp.expand((sum(k*f**2 for f, k in zip(terms, weights)) - 3*w**2)
                     / sp.prod((2*f)**k for f, k in zip(fields, weights)))


def exact_cfi():
    h, h0, q, e, e0, x, t, sig = sp.symbols("h h0 q e e0 x t sig", real=True)
    a = matrix(h, h0)
    z = sp.Matrix([1, -4, -4, -4])
    w = cfi(h, -12*h, q, e, e0)
    shift = sum(z[i]*sp.diff(w, FIELDS[i]) for i in range(4))
    assert sp.expand(shift) == 0
    assert sp.expand(a.det()+256*(h0+12*h)) == 0
    assert matrix(h, -12*h).nullspace()[0] == -z/4
    # x = h*lambda remains regular when h=0.
    q = h - 2
    v = -(x+q)/4
    s = x*t/8
    u = 12*s
    vacuum = [s+I*sig, u, u, u, *([t+I*v]*3)]
    w = cfi(h, -12*h, q, e, e0)
    at = dict(zip(FIELDS, vacuum))
    fs = [sp.expand(2*sp.re(y)*sp.diff(w,f).subs(at)-w.subs(at))
          for f, y in zip(FIELDS, vacuum)]
    kinetic_relation = 16*t*t - 15*x*(x-2)
    sigma = sp.solve(sp.im(fs[-1]), sig)[0]
    constant_flux = (160*x**3-372*x**2+108*x-8-2*h**3+6*h*h-12*h*e)/16
    for f in fs:
        numerator = sp.fraction(sp.cancel(f.subs(sig, sigma).subs(e0, constant_flux)))[0]
        assert sp.rem(numerator, kinetic_relation, t).expand() == 0
    # The Weyl conversion cancels in the curvature/AdS ratio.
    u0, s0 = sp.symbols("u0 s0", positive=True)
    real_t = [t]*3
    omega_w = -(sp.Matrix([[*FIELDS[4:]]]) * matrix(0,0)[1:,:] * sp.Matrix(FIELDS[:4]))[0]
    vr = potential_at_real(omega_w, FIELDS, [1]*7)
    vr = sp.factor(vr.subs(dict(zip(FIELDS, [s0,*([u0]*3),*real_t]))).subs(u0,12*s0))
    tau = sp.sqrt(12)
    rhat = 640/(tau*t)
    phi4_sq = 1/(tau**3*s0**2)
    assert sp.simplify(vr/(rhat*phi4_sq)) == -sp.Rational(1,16)
    abs_w_squared = 96**2*s0**2*(t*t+(x-2)**2/16)
    v0 = -3*abs_w_squared/(2**7*s0*(12*s0)**3*t**3)
    kk = sp.factor(sp.cancel((sp.Rational(9,5)*vr/v0).subs(s0,s)))
    num, denom = sp.fraction(kk)
    rounded = sp.Rational(60)*x/(16*x-2)
    assert sp.rem(sp.expand(num-rounded*denom).together().as_numer_denom()[0],
                  kinetic_relation,t).expand() == 0
    assert sp.cancel((4-rounded)*(16*x-2)-4*(x-2))==0
    return {"rank": 3, "kernel": list(map(int,z)), "determinant": str(sp.factor(a.det())),
            "f_terms_zero": 14, "curvature_conversion": "-1/16", "spin2_formula": str(rounded),
            "spin2_continuous_supremum":4,
            "sigma": str(sp.factor(sigma))}


def mass_route(w, fields, weights, point):
    at = dict(zip(fields, point))
    ws = complex(w.subs(at).evalf())
    radii = [2*float(sp.re(z)) for z in point]
    f = [complex(sp.diff(w,z).subs(at).evalf()) - k*ws/r
         for z,k,r in zip(fields,weights,radii)]
    assert max(map(abs,f)) < 1e-9
    z = np.empty((len(fields),len(fields)),dtype=complex)
    for i,j in product(range(len(fields)),repeat=2):
        normalized = radii[i]*radii[j]/np.sqrt(weights[i]*weights[j])
        ddw = complex(sp.diff(w,fields[i],fields[j]).subs(at).evalf())
        z[i,j] = normalized*ddw/ws - np.sqrt(weights[i]*weights[j]) + (i==j)
    singular_values = np.linalg.svd(z,compute_uv=False)
    return np.sort(np.concatenate([singular_values**2 + sign*singular_values - 2
                                   for sign in (-1,1)]))


def direct_hessian(w, fields, weights, point, step=2e-4):
    # Differentiate the real scalar potential. Work in orthonormal displacement
    # coordinates and divide by |V0|/3 to compare dimensionless mass squares.
    wd = sp.lambdify([fields], [w, *[sp.diff(w,f) for f in fields]], "numpy")
    radii = 2*np.real(np.asarray(point,dtype=complex))
    weights = np.asarray(weights)
    n = len(fields)
    def potential(delta):
        z = np.asarray(point,dtype=complex)+(delta[:n]+1j*delta[n:])*radii/np.sqrt(2*weights)
        w0, *dw = wd(z)
        k = 2*z.real
        residual = k*np.asarray(dw)/weights-w0
        return (np.dot(weights,np.abs(residual)**2)-3*abs(w0)**2)/np.prod(k**weights)
    center = potential(np.zeros(2*n))
    grid = np.eye(2*n)*step
    hessian = np.empty((2*n,2*n))
    for i,j in product(range(2*n),repeat=2):
        a,b=grid[i],grid[j]
        hessian[i,j] = (potential(a+b)+potential(-a-b)-potential(a-b)-potential(-a+b))/(4*step**2)
    return np.linalg.eigvalsh(hessian)*3/abs(center)


def cfi_point(h, e=0, e0=0, q=None):
    if q is None:
        q=h-2
    y=sp.Symbol("x")
    # This regular x coordinate uses q=h-2 for all literal rows.
    assert q==h-2
    poly = 160*y**3-372*y**2+108*y-8-2*h**3+6*h*h-16*e0-12*h*e
    x, = [sp.re(z) for z in sp.nroots(poly,n=28) if abs(sp.im(z))<1e-20 and sp.re(z)>2]
    t=sp.sqrt(15*x*(x-2))/4
    v=-(x+q)/4
    s=x*t/8
    sigma=sp.Symbol("sigma",real=True)
    pt=[s+I*sigma,12*s,12*s,12*s,*([t+I*v]*3)]
    w=cfi(h,-12*h,q,e,e0)
    eq=2*s*sp.diff(w,FIELDS[0])-w
    val=sp.solve(sp.im(eq.subs(dict(zip(FIELDS,pt))).expand()),sigma)[0]
    return [z.subs(sigma,val) for z in pt], float(x)


def controls():
    s,u,v,w,*ts = FIELDS
    t1,t2,t3=ts
    rigid = I*(48*s-18*t1-9*t2-6*t3+5*t1*t2*t3)
    nonrigid = I*(12*(s+u+v+w)-18*t1-9*t2-6*t3+5*t1*t2*t3)
    p1 = mass_route(rigid,[s,*ts],[4,1,1,1],[1,1,2,3])
    n3 = mass_route(nonrigid,FIELDS,[1]*7,[1,1,1,1,1,2,3])
    # FHI Example 2. c=-2, M=4, a=16, b=4, h0=3*c*a/M, h=-c*b/M.
    # Use only the isotropic fields and their corresponding weights.
    c, m, a, b = -2, 4, 16, 4
    l=sp.real_root(sp.Rational(1,80),3)
    tt=sp.sqrt(15)*abs(c)*l/m
    h0=sp.Rational(3*c*a,m)
    h=sp.Rational(-c*b,m)
    ww=cfi(h,h0,-c).subs({v:u,w:u,t2:t1,t3:t1})
    axion = sp.Symbol("axion",real=True)
    p2point=[-2*sp.Rational(c,a)*l*tt+I*axion,
             -6*sp.Rational(c,b)*l*tt, tt+I*(l+1)*sp.Rational(c,m)]
    ds=2*sp.re(p2point[0])*sp.diff(ww,s)-ww
    sigma=sp.solve(sp.im(ds.subs(dict(zip([s,u,t1],p2point))).expand()),axion)[0]
    p2point[0]=p2point[0].subs(axion,sigma)
    p2=mass_route(ww,[s,u,t1],[1,3,3],p2point)
    point,x=cfi_point(8)
    eq=cfi(8,-96,6)
    mass=mass_route(eq,FIELDS,[1]*7,point)
    check=direct_hessian(eq,FIELDS,[1]*7,[complex(z.evalf()) for z in point])
    rows={}
    for hh in [4,6,8,10,12,16,24,32,48,96,192]:
        pt, xx=cfi_point(hh)
        st,ut,tt=[float(sp.re(pt[i])) for i in (0,1,4)]
        rows[str(hh)]=[tt**1.5/(st*ut**3)**.25,640/(np.sqrt(12)*tt*24*np.pi**2),
                       60*xx/(16*xx-2)]
    _, smallest=cfi_point(2,e=2,e0=-2)
    return {"P1_masses":p1.round(9).tolist(), "P2_masses":p2.round(9).tolist(),
            "P2_sigma":float(sigma), "N3_masses":n3.round(9).tolist(),
            "primary_masses":mass.round(10).tolist(),
            "direct_hessian_max_difference":float(max(abs(check-mass))),"lambda_h8":x/8,
            "discrete_kk_maximum":60*smallest/(16*smallest-2),"rows_gs_curv_spin2":rows}
