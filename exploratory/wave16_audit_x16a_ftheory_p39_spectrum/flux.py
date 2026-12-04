"""Independent integral image calculation by fixed-point localization.

Fan inputs from 2102.10115 (B.46–47), in the character basis used by
the pinned coefficient file, and the F11 Newton polynomial of 1903.00009.
No imports from the audited calculation.
"""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import ceil, floor, prod

from sympy import Matrix, ZZ
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form

BASE = ((1,0,0),(0,1,0),(-1,2,0),(0,0,1),(0,-1,2),(0,-2,3),
        (0,1,-1),(0,-1,1),(0,1,-2),(0,0,-1),(0,1,-3))
NON_EDGES = {(8,11),(7,11),(6,11),(5,11),(4,11),(2,11),(9,10),(7,10),
             (6,10),(5,10),(4,10),(2,10),(8,9),(6,9),(5,9),(4,9),(2,9),
             (7,8),(5,8),(4,8),(2,8),(6,7),(5,7),(4,7),(4,6),(2,6),(2,5),(1,3)}
BASE_CONES = tuple(c for c in combinations(range(1, 12), 3)
                   if NON_EDGES.isdisjoint(combinations(c, 2)))
FIBRE = dict(u=(1,1), v=(0,-1), w=(-1,0), e1=(0,1), e2=(1,0), e3=(1,-1), e4=(1,2))
CYCLE = ('e2', 'u', 'e4', 'e1', 'w', 'v', 'e3')
FIBRE_CONES = tuple(zip(CYCLE, CYCLE[1:] + CYCLE[:1]))
FIBRE_M = dict(s1=(1,1), s2=(1,0), s3=(1,-1), s5=(0,1), s6=(0,0), s9=(-1,0))
NAMES = tuple(range(1, 12)) + tuple(FIBRE)
K = { (i,): Q(1) for i in range(1, 12) }
ANTICANONICAL = {(i,): Q(1) for i in NAMES}


def dot(a, b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def monomial(*names):
    return tuple(sorted(names, key=NAMES.index))


def divisor(name):
    return {(name,): Q(1)}


def scale(a, k):
    return {m: k*c for m,c in a.items() if k*c}


def add(*args):
    out = {}
    for a in args:
        for m,c in a.items():
            out[m] = out.get(m, 0) + c
    return {m:c for m,c in out.items() if c}


def mul(a, b):
    out = {}
    for m,c in a.items():
        for n,d in b.items():
            key = monomial(*m,*n)
            out[key] = out.get(key,0) + c*d
    return {m:c for m,c in out.items() if c}


def localization(rays, cones, weight):
    """Restrictions of D_i are the dual cone weights, zero off the cone."""
    out = []
    for cone in cones:
        basis = Matrix.hstack(*(Matrix(rays[i]) for i in cone))
        assert abs(basis.det()) == 1
        coords = basis.inv() * Matrix(weight)
        assert all(coords)
        out.append((dict(zip(cone, map(int, coords))), prod(map(int,coords))))
    return out


FIXED_B = localization(dict(enumerate(BASE, 1)), BASE_CONES, (13,37,101))
FIXED_F = localization(FIBRE, FIBRE_CONES, (11,29))


@cache
def top_base(m):
    return sum(Q(prod(w.get(i,0) for i in m),e) for w,e in FIXED_B) if len(m)==3 else 0


@cache
def top_fibre(m):
    return sum(Q(prod(w.get(i,0) for i in m),e) for w,e in FIXED_F) if len(m)==2 else 0


def ambient(m):
    return top_base(tuple(i for i in m if isinstance(i,int))) * top_fibre(tuple(i for i in m if isinstance(i,str)))


@cache
def on_y(m):
    return sum(ambient(monomial(*m,i)) for i in NAMES)


def integrate(a, integration):
    return sum(c*integration(m) for m,c in a.items())


def integral_int(x):
    assert x == int(x)
    return int(x)


def base_topology():
    # The exact bounding box follows from the four vertices of the dual tetrahedron.
    dual_vertices = [(-1,-1,-1),(-1,-1,0),(-1,2,1),(5,2,1)]
    assert all(all(dot(m,v)>=-1 for v in BASE) for m in dual_vertices)
    found_vertices = set()
    for rays in combinations(BASE,3):
        a = Matrix(rays)
        if a.det():
            m = tuple(a.inv()*Matrix([-1]*3))
            if all(dot(m,v)>=-1 for v in BASE):
                found_vertices.add(m)
    assert found_vertices == set(dual_vertices)
    points = [m for m in product(range(-1,6),range(-1,3),range(-1,2))
              if all(dot(m,v)>=-1 for v in BASE)]
    restrictions = {i:[m for m in points if dot(m,BASE[i-1])==-1] for i in range(1,12)}
    interior = [i for i,pts in restrictions.items() if len(pts)==1]
    assert interior == [4,5,7,9]
    # The reference volume point is expressed in the (D1,D5,...,D11) basis.
    j = {(i,):c for i,c in zip((1,5,6,7,8,9,10,11),(1,9,27,10,28,29,38,57),strict=True)}
    walls = sorted({wall for cone in BASE_CONES for wall in combinations(cone,2)})
    volume = integrate(mul(j,mul(j,j)),top_base)
    wall_min = min(integrate(mul({wall:1},j),top_base) for wall in walls)
    matrices = [[[integral_int(integrate(mul({monomial(i,k):1},j),top_base)) for k in pair]
                 for i in pair] for pair in [(4,5),(7,9)]]
    assert all(Matrix(m).det()>0 and m[0][0]<0 for m in matrices)
    return {'ample_point_cube':integral_int(volume),'ample_point_min_wall':integral_int(wall_min),
            'H3_gysin_blocks':matrices,'facet_interior_Di':interior,
            'split_fibre_counts':[len(restrictions[i])-1 for i in (8,10)]}


def vertical_divisor_indices(c2, facet_interior):
    # Leray for the elliptic projection gives H^q(O_Dhat) from
    # H^q(O_D) and H^(q-1)(K_B|D). On each smooth toric D, Serre
    # duality reduces h^2(K_B|D) to h^0(N_D).
    result = {}
    for i in range(1,12):
        bounds = [-int(k==i) for k in range(1,12)]
        vertices = set()
        for idx in combinations(range(11),3):
            a = Matrix([BASE[k] for k in idx])
            if a.det():
                point = tuple(a.inv()*Matrix([bounds[k] for k in idx]))
                if all(dot(point,r)>=b for r,b in zip(BASE,bounds,strict=True)):
                    vertices.add(point)
        ranges = [range(ceil(min(c)),floor(max(c))+1) for c in zip(*vertices)]
        h2 = sum(all(dot(m,v)>=b for v,b in zip(BASE,bounds,strict=True)) for m in product(*ranges))-1
        h0 = int(i in facet_interior)
        chi = Q(-integrate(mul(c2,{(i,i):1}),on_y),24)
        # χ(O_Dhat) = 1 - χ(K_B|D).
        h1 = h0+h2-1+integral_int(chi)
        result[f'D{i}'] = {'chi':integral_int(chi),'h0q':[1,h0,h1,h2]}
    return result


def reconstruct():
    products = tuple(combinations_with_replacement(NAMES,2))
    gram = Matrix([[integral_int(on_y(monomial(*a,*b))) for b in products] for a in products])
    image = hermite_normal_form(gram)
    smith = smith_normal_form(gram,domain=ZZ)
    nonunits = [abs(int(smith[j,j])) for j in range(gram.rows) if abs(smith[j,j]) > 1]

    u,v,w,e1,e2,e3,e4 = map(divisor,FIBRE)
    parts = add(scale(e1,Q(1,2)),scale(e2,Q(1,3)),scale(u,Q(2,3)))
    shioda = add(e4,scale(v,-1),scale(K,-1),parts)
    matter_flux = add(mul(e4,add(e4,K)),mul(K,parts))
    g = add(scale(matter_flux,Q(5,6)),scale(mul(K,shioda),Q(1,6)))
    c2 = {m:Q(1) for m in combinations(NAMES,2)}  # adjunction with c1(X) = [Y]
    x = add(g,scale(c2,Q(1,2)))
    vec = lambda a: Matrix([integrate(mul({m:1},a),on_y) for m in products])
    vg,vc,vx = map(vec,(g,c2,x))
    # Solve in the actual image lattice, using pivot rows of its column basis.
    pivots = list(image.T.rref()[1])
    left_inverse = image[pivots,:].inv()
    def coordinates(v):
        coeffs = left_inverse*v[pivots,:]
        assert image*coeffs == v
        return coeffs

    in_lattice = lambda coeffs: all(v.q == 1 for v in coeffs)
    cg,cc,cx = map(coordinates,(vg,vc,vx))
    gg = integrate(mul(g,g),on_y)
    gc = integrate(mul(g,c2),on_y)
    ccsq = integrate(mul(c2,c2),on_y)
    xx = integrate(mul(x,x),on_y)
    xc = integrate(mul(x,c2),on_y)
    aprime = scale(add(scale(mul(e1,e4),5),mul(K,add(scale(e1,-3),scale(e2,-2),
                   scale(e4,-6),K,scale(u,-4),v))),-3)
    b6 = scale(add(scale(mul(e1,e4),5),scale(mul(K,add(scale(e1,3),scale(e2,-2),
                 scale(e4,-6),K,scale(u,-4),v)),-1)),Q(-1,6))

    p1,q1 = add(w,K),add(v,K,e3)
    surfaces = {
        'Q':mul(add(K,scale(e1,-1)),e4),
        'L/H':add(mul(add(K,scale(e1,-1)),p1),scale(mul(K,v),-1)),
        'u':mul(add(K,scale(v,-1)),e3),
        'd':add(mul(K,add(q1,scale(e3,-1))),mul(e2,e3),
                scale(mul(add(scale(e2,2),u),q1),-1)),
        'e':mul(v,add(K,scale(w,-1))),
    }
    chirality = {k:integral_int(integrate(mul(g,s),on_y)) for k,s in surfaces.items()}
    # A Q surface with pairing 3 makes n=3 lambda integral. Period 18 in n follows from 6 G integral.
    assert in_lattice(6*cg)
    accepted_residues = [n for n in range(18) if in_lattice(Q(n,3)*cg+cc/2)]
    # Toric c4(Y) via c(X)/(1+[Y]).
    elementary = lambda d: {m:Q(1) for m in combinations(NAMES,d)}
    c4 = add(elementary(4),scale(mul(elementary(3),ANTICANONICAL),-1),
             mul(c2,mul(ANTICANONICAL,ANTICANONICAL)))
    chi = integral_int(integrate(c4,on_y))
    split = {}
    for i in (8,10):
        for j in ('e1','e2','u'):
            cycle = mul(K,{monomial(i,j):Q(1,6)})
            split[f'D{i}*{j}'] = str(integrate(mul(x,cycle),ambient))
    conditions = [mul(divisor(i),divisor(j)) for i in range(1,12)
                  for j in (*range(1,12),'v','e1','e2','u')]
    conditions += [mul(divisor(i),shioda) for i in range(1,12)]
    condition_rank = len(Matrix.hstack(*map(vec,conditions)).rref()[1])
    # Full smooth-phase primitivity is stronger than the F-theory base-limit pairing test.
    fibre_form = Matrix([[integrate(mul(g,{monomial(i,j):1}),on_y) for j in FIBRE] for i in FIBRE])
    elliptic_areas = Matrix([[sum(top_fibre(monomial(i,j)) for j in FIBRE) for i in FIBRE]])
    fibre_kernel_cols = fibre_form.nullspace()
    area_certificate = Matrix([[0,Q(-1,3),Q(-2,3),Q(-1,3),0,0,0]])
    assert area_certificate*fibre_form == elliptic_areas
    k3 = integral_int(integrate(mul(K,mul(K,K)),top_base))
    kb_c2 = integral_int(integrate(mul(K,{m:1 for m in combinations(range(1,12),2)}),top_base))
    kb2d = [integral_int(integrate(mul(mul(K,K),divisor(i)),top_base)) for i in range(1,12)]

    topology = base_topology()
    h11 = len(NAMES)-5
    h21 = len(topology['facet_interior_Di'])
    h31 = chi//6-8-h11+h21
    h22 = 44+4*h11-2*h21+4*h31
    return {
        'Kbar_cubed':k3, 'base_c1_c2':kb_c2, 'Kbar_squared_Di':kb2d,
        'chi_fourfold':chi, 'hodge':[h11,h21,h31,h22], **topology,
        'vertical_divisors':vertical_divisor_indices(c2,topology['facet_interior_Di']),
        'rank':image.cols, 'nonunit_smith':nonunits,
        'discriminant':prod(nonunits), 'dual_pairings':in_lattice(vx),
        'shifted_order':next(n for n in range(1,7) if in_lattice(n*cx)),
        'unshifted_order':next(n for n in range(1,7) if in_lattice(n*cg)),
        'toric_wu':all((gram[i,i]-vc[i])%2==0 for i in range(gram.rows)),
        'shifted_square':str(xx), 'shifted_c2':str(xc), 'enlarged_wu':(xx-xc)%2==0,
        'G_square':str(gg), 'G_c2':str(gc), 'c2_square':str(ccsq),
        'non_toric_pairings':split, 'chi_matter':chirality,
        'allowed_vertical_dimension':image.cols-condition_rank,
        'physical_pairings_vanish':all(integrate(mul(g,p),on_y)==0 for p in conditions),
        'resolved_phase_fibre_order':list(FIBRE),
        'resolved_phase_area_certificate':[str(v) for v in area_certificate],
        'resolved_phase_generic_fibre_degrees':[int(v) for v in elliptic_areas],
        'resolved_phase_flux_bilinear':[[str(v) for v in row] for row in fibre_form.tolist()],
        'resolved_phase_generic_fibre_area_on_kernel':[str((elliptic_areas*v)[0]) for v in fibre_kernel_cols],
        'resolved_phase_kernel':[[str(x) for x in v] for v in fibre_kernel_cols],
        'B7_equals_18G':vec(aprime)==18*vg,
        'B6_printed_transversality_at_KK':str(integrate(mul(b6,mul(K,K)),on_y)),
        'B6_printed_max_abs_transversality':str(max(abs(integrate(mul(b6,mul(divisor(i),divisor(j))),on_y))
                                                  for i,j in combinations_with_replacement(range(1,12),2))),
        'accepted_n_mod_18_for_lambda_n_over_3':accepted_residues,
        'D3':{str(k):str(Q(chi,24)-k*k*gg/2) for k in (1,3)},
    }
