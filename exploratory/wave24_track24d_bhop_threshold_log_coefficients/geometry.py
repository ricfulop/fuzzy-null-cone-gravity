"""Finite checks for the marked cubic pencils and Spin(10) holonomy."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product

import sympy as sp

GROUP = list(product(range(3), repeat=2))
IDENTITY = (0, 0)
COLOR, WEAK = (2, 2), (0, 2)


def char_sum(*characters):
    return tuple(sum(column) % 3 for column in zip(*characters))


def char_scale(multiplier, character):
    return tuple(multiplier*q % 3 for q in character)


def index(color, weak, hypercharge):
    return (Q(3, 5)*color*weak*hypercharge**2,
            Q(color, 2) if weak == 2 else Q(0),
            Q(weak, 2) if color == 3 else Q(0))


def gauge_data():
    weights = [COLOR]*3 + [WEAK]*2
    hyper = [Q(-1, 3)]*3 + [Q(1, 2)]*2
    x = [-2]*3 + [0]*2
    names = {Q(5, 6): "XY", Q(1, 6): "XpYp", Q(2, 3): "U3", Q(1): "WR"}
    roots = {name: [] for name in names.values()}
    unbroken = 0
    for (i, j), (u, v) in product(combinations(range(5), 2), product((-1, 1), repeat=2)):
        character = char_sum(char_scale(u, weights[i]), char_scale(v, weights[j]))
        if character == IDENTITY:
            unbroken += 1
        else:
            roots[names[abs(u*hyper[i]+v*hyper[j])]].append(character)
    classes = {}
    for y, name in names.items():
        nc, nw = {"XY": (3, 2), "XpYp": (3, 2), "U3": (3, 1), "WR": (1, 1)}[name]
        counts = Counter(roots[name])
        assert list(counts.values()) == [nc*nw]*2
        classes[name] = dict(characters=sorted(counts), dimensions=[nc, nw],
                             generators=len(roots[name]), T=[2*t for t in index(nc,nw,y)])
    spinor_signs = {}
    for plus_count in (0, 2, 4):
        for plus_indices in combinations(range(5), plus_count):
            signs = [1 if i in plus_indices else -1 for i in range(5)]
            y, bl = (sum(Q(s, 2)*w for s,w in zip(signs,column)) for column in (hyper, x))
            phase = char_sum(*(char_scale(2*s, w) for s,w in zip(signs, weights)))
            assert spinor_signs.setdefault((y,bl), phase) == phase
    spinor = {}
    for name, (y, bl) in {"Q": (Q(1,6),1), "u": (Q(-2,3),-1), "d": (Q(1,3),-1),
                            "L": (Q(-1,2),-3), "e": (1,3), "N": (0,3)}.items():
        spinor[name] = dict(Y=y, x=bl, character=spinor_signs[y,bl])
    return dict(classes=classes, broken_T=list(map(sum, zip(*(x["T"] for x in classes.values())))),
                unbroken_roots=unbroken, spinor=spinor,
                vector={"T": COLOR, "Tbar": char_scale(-1,COLOR),
                        "Hu": WEAK, "Hd": char_scale(-1,WEAK)})


def geometry_data():
    # Exact pencil of hep-th/0410055 Eq. 110, with prefactors absorbed into s.
    omega = sp.exp(2*sp.pi*sp.I/3).expand(complex=True)
    K = sp.QQ.algebraic_field(omega)
    w = K.from_sympy(omega)
    P = sp.Matrix([[0,1,0], [0,0,1], [1,0,0]])
    B = sp.diag(1,omega,omega**2)*P
    X,Y,Z,s = sp.symbols("x y z s")
    f_pencil = X**2*Y + omega*Y**2*Z + omega**2*Z**2*X
    g_pencil = X**3 + Y**3 + Z**3 + 6*X*Y*Z
    assert sp.Poly(g_pencil.subs({X:Y,Y:Z,Z:X},simultaneous=True)-g_pencil,X,Y,Z,domain=K).is_zero
    assert sp.Poly(f_pencil.subs({X:Y,Y:Z,Z:X},simultaneous=True)-omega**2*f_pencil,X,Y,Z,domain=K).is_zero
    glue_cube = -sp.Rational(3,3888**2)

    def fixed(a, b):
        A = P**a * B**b
        rows = [list(map(K.from_sympy, A.row(i))) for i in range(3)]
        permutation = [next(j for j,c in enumerate(row) if c) for row in rows]
        output = []
        for k in range(3):
            eig = w**k
            if permutation == [0,1,2]:
                v = [K.one if row[i]==eig else K.zero for i,row in enumerate(rows)]
                assert sum(bool(c) for c in v) == 1
            else:
                v = [K.one,K.zero,K.zero]
                i = 0
                for _ in range(2):
                    j = permutation[i]
                    v[j] = eig*v[i]/rows[i][j]
                    i = j
            assert all(rows[i][j]*v[j] == eig*v[i] for i,j in enumerate(permutation))
            x,y,z = v
            f = x*x*y + w*y*y*z + w*w*z*z*x
            g = x**3 + y**3 + z**3 + 6*x*y*z
            assert f or g
            location = ("infinity" if not g else "zero" if not f else "finite")
            value = None if not g else K.to_sympy(-f/g)
            output.append((location, value, [str(K.to_sympy(c)) for c in (x,y,z)]))
        return output

    fixed_rows = []
    for a,b in GROUP[1:]:
        left, right = fixed(a,b), fixed(-a % 3,-b % 3)
        for location, value, _ in left:
            for other_location, other_value, _ in right:
                assert (location, other_location) not in (("infinity","zero"),("zero","infinity"))
                if location == other_location == "finite":
                    assert K.from_sympy((value*other_value)**3 - glue_cube)
        fixed_rows.append(dict(element=(a,b), base="all" if not a else ["zero","infinity"],
                               B1=[[p,str(s0) if s0 is not None else None,l] for p,s0,l in left],
                               B2=[[p,str(s0) if s0 is not None else None,l] for p,s0,l in right],
                               compatible_pairs=0))
    # Eliminate the affine chart coordinates in the derivative equations.
    crit = sp.Poly(1,s,domain=K)
    gradients = [sp.diff(f_pencil+s*g_pencil,x) for x in (X,Y,Z)]
    for chart in (X,Y,Z):
        other = [x for x in (X,Y,Z) if x != chart]
        basis = sp.groebner([p.subs(chart,1) for p in gradients],*other,s,domain=K)
        projected = [sp.Poly(p,s,domain=K) for p in basis if p.free_symbols <= {s}]
        assert len(projected) == 1
        crit = crit.lcm(projected[0].sqf_part())
    assert crit.degree() == 6 and all(n%3 == 0 for (n,),_ in crit.terms())
    assert crit.eval(0)
    # Reciprocal disjointness of both I1 and I3 critical-value triples.
    poly = sp.Poly.from_dict({(n//3,):c for (n,),c in crit.terms()},s,domain=K)
    reciprocal = sp.Poly(sp.cancel(s**2*poly.as_expr().subs(s,glue_cube/s)),s,domain=K)
    assert poly.gcd(reciprocal).degree() == 0
    return dict(model="F+sG=0; F=x²y+ωy²z+ω²z²x; G=x³+y³+z³+6xyz",
                glue="s1*s2=a², a=-(3+i√3)/(36*cuberoot(2)); (a²)^3=-3/3888²",
                generators={"g1": ["P","P^-1","s1↦ω²s1"], "g2": ["DP","(DP)^-1","base identity"]},
                identity_fixed="all points", fixed=fixed_rows, critical_parameter_polynomial=str(crit.as_expr()), disjoint_critical_values=True,
                generic_fibre_stabilizer=[(0,b) for b in range(3)])
