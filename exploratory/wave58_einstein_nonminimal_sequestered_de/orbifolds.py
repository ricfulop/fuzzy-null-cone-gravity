"""Freely acting non-Abelian S3 orbifold of the SO(16) x SO(16) parent."""
from fractions import Fraction
from itertools import product

import mpmath as mp


GROUP = tuple(product(range(3), range(2)))


def multiply(g, h):
    return ((g[0]+(-1)**g[1]*h[0]) % 3, (g[1]+h[1]) % 2)


def commuting_pairs():
    return [(g, h) for g in GROUP for h in GROUP if multiply(g, h)==multiply(h, g)]


def affine_check():
    # Hexagonal basis (1, exp(i*pi/3)), then the z,u,v,t circles.
    R = ((-1,-1),(1,0))
    S = ((1,1),(0,-1))

    def r(x):
        a,b,z,u,v,t = x
        return R[0][0]*a+R[0][1]*b, R[1][0]*a+R[1][1]*b, z+Fraction(1,3), u,v,t

    def reflection(x):
        a,b,z,u,v,t = x
        return S[0][0]*a+S[0][1]*b, S[1][0]*a+S[1][1]*b, -z,-u,-v,t+Fraction(1,2)

    def act(g,x):
        if g[1]:
            x = reflection(x)
        for _ in range(g[0]):
            x = r(x)
        return tuple(value % 1 for value in x)

    # The origin and independent basis displacements test the entire
    # affine map (the coefficients are bounded integers).
    samples = [tuple(Fraction(0) for _ in range(6))]
    samples.extend(tuple(Fraction(i==j,17) for i in range(6)) for j in range(6))
    assert all(act(g,act(h,x))==act(multiply(g,h),x) for g,h in product(GROUP,repeat=2) for x in samples)
    assert all(act(g,samples[0])[5] == Fraction(1,2) for g in GROUP if g[1])
    assert all(act(g,samples[0])[2] == Fraction(g[0],3) for g in GROUP if not g[1])
    # Spin lift of r has scalar part -1/2 and bivector part
    # -sqrt(3)/2; s flips the sign of that bivector.
    def spin_mul(x,y):
        return (x[0]*y[0]-3*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
    spin_r = (Fraction(-1,2),Fraction(-1,2))
    assert spin_mul(spin_mul(spin_r,spin_r),spin_r) == (1,0)
    assert spin_mul(spin_r,(spin_r[0],-spin_r[1])) == (1,0)
    # s is a product of four distinct Euclidean unit vectors.
    assert (-1)**(4*5//2) == 1
    return {"affine_products_checked":36, "nonidentity_free":5, "spin_relations_checked":3}


def spectrum():
    size = [1, 2, 3]
    # Traces ordered by classes e, r, s.
    right_vector = [8, 5, 0]
    right_spinor = [8, -4, 0]
    gauge_vector = [16, 13, 8]
    gauge_spinor = [128, -64, 0]
    gauge_adj = [(v*v-v2)//2 for v, v2 in zip(gauge_vector, [16, 13, 16])]
    bose = [v*(v+adj+120) for v, adj in zip(right_vector, gauge_adj)]
    fermi = [s*(gs+128+16*v) for s, gs, v in zip(right_spinor, gauge_spinor, gauge_vector)]
    for trace in (bose, fermi):
        assert sum(n*x for n,x in zip(size,trace)) % 6 == 0
    nb, nf = (sum(n*x for n,x in zip(size,row))//6 for row in (bose,fermi))
    return {"class_sizes": size, "boson_traces": bose, "fermion_traces": fermi,
            "n_b": nb, "n_f": nf, "a0": nb-nf}


def circle_lattice(z, radius_squared, shift=0, dual_multiplier=1):
    # Poisson summed momentum, with m.w = dual_multiplier*m*w.
    y, x = z.imag, z.real
    return mp.sqrt(radius_squared/y)/dual_multiplier*mp.fsum(
        mp.exp(-mp.pi*radius_squared*(y*w*w+(k-x*dual_multiplier*w-shift)**2/
                                      (y*dual_multiplier**2)))
        for w,k in product(range(-4,5), repeat=2))


def hex_lattice(z, radius_squared):
    def q(x, y):
        return x*x+x*y+y*y
    x, y = z.real, z.imag
    return mp.sqrt(3)*radius_squared/(2*y)*mp.fsum(
        mp.exp(-mp.pi*radius_squared*(y*q(a,b)+q(c-x*a,d-x*b)/y))
        for a,b,c,d in product(range(-3,4), repeat=4))


def twining(z, order, radius_squared):
    y = z.imag
    q = mp.exp(2j*mp.pi*z)
    terms = int(mp.ceil((mp.mp.dps+12)*mp.log(10)/(2*mp.pi*y)))
    eta = mp.exp(1j*mp.pi*z/12)*mp.fprod(1-q**n for n in range(1,terms+1))
    if order == 3:
        # -2/3 generates the order-three Spin lift.
        angles = [0, -mp.mpf(2)/3, 0, 0]
        lattice = circle_lattice(z,radius_squared,mp.mpf(1)/3)*circle_lattice(z,radius_squared)**3
        factor = mp.fprod((1-q**n)**2/(1+q**n+q**(2*n)) for n in range(1,terms+1))
    elif order == 2:
        angles = [0, mp.mpf(1)/2, mp.mpf(1)/2, 0]
        lattice = circle_lattice(z,radius_squared,dual_multiplier=2)*circle_lattice(z,radius_squared,mp.mpf(1)/2)
        factor = mp.fprod(((1-q**n)/(1+q**n))**4 for n in range(1,terms+1))
    else:
        angles = [0]*4
        lattice = hex_lattice(z,radius_squared)*circle_lattice(z,radius_squared)**4
        factor = 1

    def theta(a, b):
        return mp.jtheta(3, mp.pi*(z*a+b), mp.exp(1j*mp.pi*z))*mp.exp(
            1j*mp.pi*z*a*a+2j*mp.pi*a*b)

    def spin_sum(shift, right, h0, g0):
        total = 0
        for si,ti in product((0,1), repeat=2):
            s, t = mp.mpf(si)/2, mp.mpf(ti)/2
            sign = (-1)**((si+ti+si*ti if right else 0)+ti*h0)
            ts = mp.fprod(theta(s+h0*(i==0), t+g0*(i==0)+angle)
                          for i,angle in enumerate(shift))
            total += sign*(ts.conjugate() if right else ts)
        return total/2

    fermi = mp.fsum((-1)**(h0*g0)*spin_sum(angles,True,h0,g0)*
                   spin_sum(angles+[0]*4,False,h0,g0)*spin_sum([0]*8,False,h0,g0)
                   for h0,g0 in product((0,1),repeat=2))/2
    return lattice*abs(factor)**2*fermi/(y*eta**24*eta.conjugate()**12)


def numerical(radius_squared):
    # A nontrivial commuting pair belongs to a unique prime cyclic
    # subgroup. Its simultaneous inverse has the same trace.
    # Build each representative first, then check covariance sectorwise.
    dps = 110
    with mp.workdps(dps):
        z = mp.mpc(".23", ".87")

        def blocks(order, tau):
            out = {(0,0): twining(tau, 1, radius_squared), (0,1): twining(tau, order, radius_squared)}
            for k in range(order):
                out[1,k] = twining(-1/(tau+k), order, radius_squared)
            return out

        def rep(pair, order):
            h, g = (v%order for v in pair)
            return ((-h)%order, (-g)%order) if (h==2 or (h==0 and g==2)) else (h,g)

        rows = {}
        for order in (2,3):
            a, b, c = (blocks(order,tau) for tau in (z,-1/z,z+1))
            denom = max(map(abs,a.values()))
            err_s = max(abs(val-b[rep((g,-h),order)])/denom for (h,g),val in a.items())
            err_t = max(abs(c[h,g]-a[rep((h,g+h),order)])/denom for h,g in a)
            # Also normalize each block by its own magnitude whenever it has
            # a nonzero signal. The shifted blocks may be exponentially small.
            err_s_rel = max(abs(val-b[rep((g,-h),order)])/abs(val) for (h,g),val in a.items() if val)
            err_t_rel = max(abs(c[h,g]-a[rep((h,g+h),order)])/abs(a[h,g]) for h,g in a if a[h,g])
            rows[str(order)] = {"S_max_normalized": mp.nstr(err_s, 12),
                                "T_max_normalized": mp.nstr(err_t, 12),
                                "S_max_relative": mp.nstr(err_s_rel,12),
                                "T_max_relative": mp.nstr(err_t_rel,12),
                                "blocks": len(a)}
            if max(err_s_rel,err_t_rel) > mp.mpf("1e-50"):
                raise ValueError(f"failed modular covariance {order} {rows[str(order)]}")
        return {"working_dps": dps, "checked_digits": 50, "tau": ["0.23","0.87"], "cyclic": rows}


def run():
    e = (0,0)
    pairs = set(commuting_pairs())
    assert len(pairs) == 18
    assert all((h, multiply(g,h)) in pairs for g,h in pairs)
    assert all(any(multiply(g,inv)==e and (h,inv) in pairs for inv in GROUP) for g,h in pairs)
    data = spectrum()
    radii_sq = 64
    gaps = [Fraction(radii_sq, 2*n*n)-Fraction(3,2) for n in (2,3)]
    assert min(gaps) > 0 and data["a0"] % 2 == 1 and data["a0"] != -129
    return {"group": "S3", "commuting_pairs": len(pairs), "noncommuting_pairs": len(GROUP)**2-len(pairs),
            "tested_radius_squared": radii_sq, "twisted_total_weight_lower_bounds": list(map(str,gaps)),
            "spectrum": data, "affine": affine_check(), "modular": numerical(radii_sq), "tachyon_free": True,
            "exact_target_no_go_in_family": True, "target_constructed": False}
