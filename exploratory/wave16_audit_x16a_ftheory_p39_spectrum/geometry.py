"""Independent chart, incidence and Cox-grading probes on the archived seed."""
from itertools import combinations
from math import prod

from sage.all__sagemath_singular import GF, PolynomialRing

from flux import BASE, BASE_CONES, FIBRE, FIBRE_CONES, FIBRE_M, dot

CURVES = (('s3','s9'), ('s5','s9'), ('s1','s5'))
NODES = {'H':('s3','s1','s5'), 'd':('s9','s5','s6')}
KEPT = (1,3,6,11)


def section(ring, variables, cone, points, coefficients):
    return sum(ring(c)*prod(x**(1+dot(m,BASE[i-1])) for x,i in zip(variables,cone))
               for m,c in zip(points,coefficients,strict=True))


def smooth_hypersurface(ring, polynomial):
    return ring.ideal([polynomial, *(polynomial.derivative(t) for t in ring.gens())]).is_one()


def minors(f,g,xs):
    return [f.derivative(a)*g.derivative(b)-g.derivative(a)*f.derivative(b)
            for a,b in combinations(xs,2)]


def jacobian(f,g,h,xs):
    a,b,c = xs
    dg = (g.derivative(a),g.derivative(b),g.derivative(c))
    dh = (h.derivative(a),h.derivative(b),h.derivative(c))
    return sum(f.derivative(xs[i])*(dg[(i+1)%3]*dh[(i+2)%3]-
                                   dg[(i+2)%3]*dh[(i+1)%3]) for i in range(3))


def equations(s):
    d = s['s1']*s['s6']-s['s2']*s['s5']
    ph = s['s9']*s['s1']**2-s['s6']*s['s1']*s['s5']+s['s2']*s['s5']**2
    pr = s['s3']*s['s5']**2-s['s2']*s['s5']*s['s6']+s['s1']*s['s6']**2
    y = {
        'Y1':(s['s3'],s['s5'],s['s9']),
        'Y2':(s['s3'],s['s9'],d),
        'Y3':(s['s3'],s['s6'],s['s9']),
        'Y4':(s['s1'],s['s3'],s['s5']),
        'Y5':(s['s5'],s['s6'],s['s9']),
        'Y6':(s['s1'],s['s5'],s['s9']),
    }
    discriminants = {
        'H':s['s6']**2-4*s['s9']*s['s2'],
        'd':s['s2']**2-4*s['s3']*s['s1'],
    }
    return {'H':ph,'d':pr},y,discriminants


def y4_charts(field, seed, all_charts):
    ring = PolynomialRing(field,'a,b,c,y,z',order='degrevlex')
    a,b,c,y,z = ring.gens()
    bs = BASE_CONES if all_charts else BASE_CONES[::6]
    fs = FIBRE_CONES if all_charts else FIBRE_CONES[::3]
    count = 0
    bad = []
    for cone in bs:
        local = {k:section(ring,(a,b,c),cone,seed['M_points'],row)
                 for k,row in seed['coefficients'].items()}
        for fibre in fs:
            f = sum(local[s]*prod(t**(1+dot(m,FIBRE[j])) for t,j in zip((y,z),fibre))
                    for s,m in FIBRE_M.items())
            if not smooth_hypersurface(ring,f):
                bad.append([list(cone),list(fibre)])
            count += 1
    return {'checked':count, 'singular_charts':bad}


def divisor_probes(field, seed):
    pts = seed['M_points']
    coeff = seed['coefficients']
    result = {}
    ring = PolynomialRing(field,'y,z',order='degrevlex')
    for i in (4,5,7,9):
        indices = [j for j,m in enumerate(pts) if dot(m,BASE[i-1])==-1]
        assert len(indices)==1
        result[str(i)] = sum(not smooth_hypersurface(
            ring,sum(coeff[s][indices[0]]*prod(x**(1+dot(m,FIBRE[k]))
                                              for x,k in zip(ring.gens(),cone))
                     for s,m in FIBRE_M.items())) for cone in FIBRE_CONES)
    onevar = PolynomialRing(field,'v')
    v = onevar.gen()
    split_fibres = {}
    for i in (8,10):
        indices = [j for j,m in enumerate(pts) if dot(m,BASE[i-1])==-1]
        assert [pts[j] for j in indices]==[[k,2,1] for k in range(-1,6)]
        for s in ('s3','s9'):
            f = sum(coeff[s][j]*v**k for k,j in enumerate(indices))
            assert f.degree()==6 and f[0] and f.gcd(f.derivative()).degree()==0
            split_fibres[f'D{i}*{s}'] = int(f.degree())
    return {'product_elliptic_bad_charts':result,'split_fibres':split_fibres}


def coefficient_base_points(field, seed):
    ring = PolynomialRing(field,'a,b,c',order='degrevlex')
    return sum(not ring.ideal([section(ring,ring.gens(),cone,seed['M_points'],row)
                              for row in seed['coefficients'].values()]).is_one()
               for cone in BASE_CONES)


def normalization_maps():
    # A common zero must contain one ray from each monomial's support
    # in a single F11 cone. Both pairs have the same divisor class.
    maps = {'H':(('w',), ('u','e2','e3','e4')),
            'd':(('v','e3'), ('u','e1','e4','e4'))}
    chars = {'H':(1,0),'d':(0,1)}
    for k,(a,b) in maps.items():
        assert all(not (set(a).intersection(c) and set(b).intersection(c)) for c in FIBRE_CONES)
        assert all(b.count(j)-a.count(j)==dot(chars[k],r) for j,r in FIBRE.items())
    return {k:[list(a),list(b)] for k,(a,b) in maps.items()}


def probe(seed, prime, all_charts=False):
    field = GF(prime)
    ring = PolynomialRing(field,'a,b,c',order='degrevlex')
    xs = ring.gens()
    checks = {'stack_bad_charts':0,'genus10_bad_charts':0,'genus10_meets_excluded':0,
              'node_on_boundary_charts':0,'bad_discriminant_charts':0,
              'yukawa_nontransverse_charts':0,'yukawa_boundary_charts':0}
    for cone in BASE_CONES:
        s = {k:section(ring,xs,cone,seed['M_points'],row) for k,row in seed['coefficients'].items()}
        h,ys,disc = equations(s)
        for name in ('s3','s9'):
            checks['stack_bad_charts'] += not smooth_hypersurface(ring,s[name])
        for first,second in CURVES:
            f,g = s[first],s[second]
            checks['genus10_bad_charts'] += not ring.ideal([f,g,*minors(f,g,xs)]).is_one()
            excluded_boundary = prod(x for x,i in zip(xs,cone) if i not in KEPT)
            checks['genus10_meets_excluded'] += not ring.ideal([f,g,excluded_boundary]).is_one()
            both_y_zero = [xs[cone.index(i)] if i in cone else ring(1) for i in (6,11)]
            assert ring.ideal([f,g,*both_y_zero]).is_one()
        for (f,g,h_y) in ys.values():
            checks['yukawa_nontransverse_charts'] += not ring.ideal([f,g,h_y,jacobian(f,g,h_y,xs)]).is_one()
            checks['yukawa_boundary_charts'] += not ring.ideal([f,g,h_y,prod(xs)]).is_one()
        for k,(a,b,c) in NODES.items():
            f,g = s[a],h[k]
            checks['node_on_boundary_charts'] += not ring.ideal([f,g,*minors(f,g,xs),prod(xs)]).is_one()
            checks['bad_discriminant_charts'] += not ring.ideal([s[a],s[b],s[c],disc[k]]).is_one()

    torus = PolynomialRing(field,'a,b,c,t',order='degrevlex')
    a,b,c,t = torus.gens()
    ts = (a,b,c)
    s = {k:sum(torus(coef)*prod(x**(m+1) for x,m in zip(ts,point))
               for coef,point in zip(row,seed['M_points'],strict=True))
         for k,row in seed['coefficients'].items()}
    h,ys,_ = equations(s)
    unit = a*b*c*t-1
    lengths = {k:int(torus.ideal([*gens,unit]).vector_space_dimension()) for k,gens in ys.items()}
    singular_lengths = {k:int(torus.ideal([s[a],h[k],*minors(s[a],h[k],ts),unit]).vector_space_dimension())
                        for k,(a,_,_) in NODES.items()}
    return {'base_charts':len(BASE_CONES), **checks,'yukawa_lengths':lengths,
            'singular_lengths':singular_lengths, **divisor_probes(field,seed),
            'all_coefficient_zero_charts':coefficient_base_points(field,seed),
            'fourfold':y4_charts(field,seed,all_charts)}


def cox_dimensions(seed):
    # With the other seven coordinates units, the residual grading is Z × Z/3.
    # The surviving coordinates have weights (1,1,2,2), characters (0,0,1,-1).
    # Both K-sections have degree 6, character 0; no relations occur in degree 4.
    exponents = [tuple(1+dot(m,BASE[i-1]) for i in KEPT) for m in seed['M_points']]
    assert len(set(exponents)) == len(exponents)
    assert all(dot(e,(1,1,2,2))==6 and (e[2]-e[3])%3==0 for e in exponents)
    a,b = (exponents.index(e) for e in ((0,0,3,0),(0,0,0,3)))
    coef = seed['coefficients']
    determinants = {f'{s}*{t}':coef[s][a]*coef[t][b]-coef[s][b]*coef[t][a] for s,t in CURVES}
    assert all(determinants.values())
    from itertools import product
    sections = {str(j): [] for j in range(3)}
    for e in product(range(5),repeat=4):
        if dot(e,(1,1,2,2))==4:
            sections[str((e[2]-e[3])%3)].append(list(e))
    return {'determinants_on_x1_x3_zero':determinants,'basis_exponents_x1_x3_x6_x11':sections,
            'h0_h1':{k:[len(v),len(v)-3] for k,v in sections.items()}}
