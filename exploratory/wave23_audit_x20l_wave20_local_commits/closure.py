"""Rebuild the F2 deletion scan and the C04 and F8 charge checks."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product

from sympy import Matrix

from flux import CHARACTERS, FIBRE, TOP2, TOP3, chamber, chart_values, linear, polynomial_support, relative_data, shioda
from toric import add_ray, cross, det, dot, localization, solve3, subdivide

CORNERS = tuple(i for i, m in CHARACTERS.items() if all(abs(x) == 1 for x in m))
D4 = list(product((1, -1), (1, -1), (False, True)))
TRANSPOSE = {m: i for i, m in CHARACTERS.items()}


def move(p, operation):
    sx, sy, swap = operation
    x, y = p[::-1] if swap else p
    return sx*x, sy*y


def canonical(points):
    origin = min(points)
    return tuple(sorted((x-origin[0], y-origin[1]) for x, y in points))


def orbit(points):
    return {canonical([move(p, op) for p in points]) for op in D4}


def catalogue():
    square = {(i, j) for i, j in product(range(2), repeat=2)}
    segments = {canonical(pair) for pair in combinations(square, 2)}
    triangles = {canonical(triple) for triple in combinations(square, 3)}
    return sorted(product(segments, triangles))


def coefficient_inequalities(two, three, removed):
    return {
        i: (1+x+y, -y, -x, min(dot(m, v) for v in two) + min(dot(m, v) for v in three))
        for i, m in CHARACTERS.items() if i not in removed for x, y in (m,)
    }


def minimum(coefficients, objective):
    normal = [tuple(row[:3]) for row in coefficients]
    assert any(det(axes) for axes in combinations(normal, 3))
    vertices = {
        pos for rows in combinations(coefficients, 3)
        if (pos := solve3([a[:3] for a in rows], [-a[3] for a in rows])) is not None
        and all(dot(r[:3], pos) + r[3] >= 0 for r in coefficients)
    }
    directions = {tuple(sign * x for x in cross(a, b))
                  for a,b in combinations(normal, 2) for sign in [-1, 1]}
    rays = {d for d in directions if any(d) and all(dot(n, d) >= 0 for n in normal)}
    if not vertices or any(dot(objective[:3], d) < 0 for d in rays):
        return None, []
    opt = min(dot(objective[:3], v) + objective[3] for v in vertices)
    return opt, sorted(v for v in vertices if dot(objective[:3], v) + objective[3] == opt)


def parent_stack_shifts():
    """Compute separate stack corrections on the F2 parent by localization."""
    cycle = tuple(FIBRE)
    original = [(a, b, "pole") for a, b in zip(cycle, cycle[1:] + cycle[:1], strict=True)]
    out = {}
    for key, centers in [
        ("none", []),
        ("axial", [(("pole", "t"), "E")]),
        ("diagonal", [(("pole", "x", "y"), "E")]),
        ("triangle", [(("pole", "y"), "F"), (("F", "t"), "G")]),
    ]:
        rays = {i: (*r, 0) for i,r in FIBRE.items()} | {"pole": (0, 0, 1)}
        cones = original
        for center, exceptional in centers:
            cones = subdivide(rays, cones, center, exceptional)
        charts = [(w, Q(1, e), sum(w.values())) for w,e in localization(rays, cones, (17,103,1))]
        seed = {"x": 1, "y": -1}
        simple = [{i: 1} for _,i in centers]

        def pairing(a, b):
            return sum(linear(w,a)*linear(w,b)*y*wt for w,wt,y in charts)

        if simple:
            form = Matrix([[pairing(a,b) for b in simple] for a in simple])
            correction = form.inv() * Matrix([-pairing(a,seed) for a in simple])
            seed |= {next(iter(d)):Q(c) for d,c in zip(simple,correction,strict=True)}
        out[key] = -pairing(seed, seed)
    return {k: v-out["none"] for k,v in out.items() if k != "none"}


def deletions():
    tops = catalogue()
    shifts = parent_stack_shifts()
    y31_shape = canonical(TOP2), canonical(TOP3)
    label_rows = []
    orbits = set()
    for two, three in tops:
        images = [
            (canonical([move(p, op) for p in two]), canonical([move(p, op) for p in three]))
            for op in D4
        ]
        orbits.add(tuple(sorted(set(images))))
        a, b = two[1]
        axial = a*b == 0
        correction = shifts["axial" if axial else "diagonal"] + shifts["triangle"]
        for count in (1, 2):
            for removed in combinations(CORNERS, count):
                rows = coefficient_inequalities(two, three, removed)
                ratio, vertices = minimum(list(rows.values()), (Q(12,5), 0, 0, Q(6,5)*correction))
                labels = {tuple(sorted(TRANSPOSE[move(CHARACTERS[r], op)] for r in removed))
                          for op, image in zip(D4, images, strict=True) if image == y31_shape}
                assert (len(labels) == 1) == axial
                label_rows.append({"top": [two, three], "removed": removed, "axial": axial,
                                   "min_inherited_ratio": ratio, "min_vertices": vertices,
                                   "Y31_image": next(iter(labels), None)})
    summaries = {}
    shapes = {removed: classify_polygon(removed) for count in (1, 2)
              for removed in combinations(CORNERS, count)}
    for count in (1, 2):
        rows = [r for r in label_rows if len(r["removed"]) == count]
        reaches = Counter(",".join(map(str,r["Y31_image"]))
                          for r in rows if r["axial"] and r["min_inherited_ratio"] is not None
                          and r["min_inherited_ratio"] <= 1)
        summaries[str(count)] = {"rows": len(rows), "inherited_equality": dict(reaches),
                                 "polygon_counts": dict(Counter(shapes[r["removed"]] for r in rows))}
    canonical_faces = {}
    for k in (1,2):
        for removed in combinations(CORNERS,k):
            rows = coefficient_inequalities(TOP2,TOP3,removed)
            lo, pts = minimum(list(rows.values()), (Q(12,5),0,0,Q(-7,5)))
            canonical_faces[",".join(map(str,removed))] = {
                "min_ratio":lo, "min_vertices":pts, "polygon":shapes[removed],
                "d1_volume_at_minimum": [dot((3,-1,-1),p)-1 for p in pts] if 1 not in removed else None,
            }
    return {"orbits": sorted(map(len,orbits)), "stack_shifts": shifts, "summary":summaries,
            "Y31_faces":canonical_faces, "rows":label_rows}


def classify_polygon(removed):
    # Each new polar ray is minus the deleted square vertex. Read the smooth
    # fan cyclically, retaining rays interior to an edge of the ray polygon.
    compass = [(1,0),(1,1),(0,1),(-1,1),(-1,0),(-1,-1),(0,-1),(1,-1)]
    added = {tuple(-x for x in CHARACTERS[i]) for i in removed}
    cycle = [v for v in compass if v in FIBRE.values() or v in added]
    self_intersections = sorted(-det2(cycle[i-1], cycle[(i+1)%len(cycle)]) for i in range(len(cycle)))
    catalogue = {
        (-1,-1,-1,0,0): "F5",
        (-1,-1,-1,-1,-1,-1): "F7",
        (-2,-1,-1,-1,-1,0): "F9",
    }
    return catalogue[tuple(self_intersections)]


def det2(a,b):
    return a[0]*b[1]-a[1]*b[0]


def published_f9_map(fan):
    # The vectors follow from the monomials of the blow-down (3.115).
    paper_rays = {"u":(1,0), "v":(0,1), "w":(-1,-1),
                  "e1":(0,-1), "e2":(1,1), "e3":(1,2)}
    marking = {"u":"r10","v":"t","w":"s","e1":"x","e2":"y","e3":"r3"}
    assert {marking[name]:(a-b,a) for name,(a,b) in paper_rays.items()} == fan
    return {"matrix": [[1,-1],[1,0]], "marking":marking}


def c04_shioda():
    rays, cones = chamber((8,))
    seeds = ({"x": 1, "y": -1, "r8": 1}, {"x": 1, "r8": -1})
    charts = [(w | {"K":1},wt,y) for w,wt,y in chart_values(rays,cones,1,1,1,1,-1,(17,103))]
    return [shioda(charts, seed, zero="r8") for seed in seeds]


def surface_curve(removed, node, newton=None, boundary=None):
    """Intersection with a Newton factor or a boundary curve in a stack component."""
    rays, cones = chamber(removed)
    level = 2 if node.startswith("e") else 3
    other = 5-level
    star = {tuple(i for i in c if i != node and rays[i][other] == 0) for c in cones if node in c}
    star = {tuple(sorted(c)) for c in star if len(c) == 2}
    q = {i: tuple(rays[i][j] - rays[node][j]*rays[i][level] for j in range(2))
         for i in set().union(*map(set,star))}
    _, _, y, second = relative_data()
    shiodas = c04_shioda() if removed == (8,) else [y,second]
    charge = [Q(0), Q(0)]
    for w,e in localization(q, sorted(star), (17,103)):
        d = w | {node: -sum(w[i] * rays[i][level] for i in q)}
        if boundary:
            factor = d.get(boundary,0)
        else:
            factor = sum(-min(dot(m,v) for m in newton)*w[i] for i,v in q.items())
        for j, coeff in enumerate(shiodas):
            charge[j] += Q(factor, e) * sum(d.get(i,0)*c for i,c in coeff.items())
    return tuple(charge)


def mixes(charges, quark, rows):
    """Use an overinclusive set of both triplet orientations for a safe exclusion."""
    triplets = set(charges)
    triplets |= {tuple(-v for v in c) for c in triplets}
    found = {}
    for uy, up in triplets:
        determinant = quark[0]*up - quark[1]*uy
        if determinant == 0:
            continue
        a = (up/6 + Q(2,3)*quark[1])/determinant
        b = (-Q(2,3)*quark[0] - uy/6)/determinant
        if not any(dot((a,b), c) == Q(1,3) for c in triplets):
            continue
        height = (2*a*a-2*a*b+2*b*b, 2*a*b, 2*a*b+2*b*b,
                  -a*a/2-Q(2,3)*(a+b)**2)
        opt, _ = minimum(list(rows.values()), height)
        found[a,b] = {"mix": (a,b), "ratio": Q(6,5)*opt if opt is not None else None,
                      "sm_doublet": any(abs(dot((a,b),d))==Q(1,2) for d in [(Q(1,2),1),(Q(1,2),0)]),
                      "generic_e_singlet": abs(a)==1 or abs(b)==1}
    return [found[k] for k in sorted(found)]


def c04_operators():
    """Count allowed couplings on explicit flavour triples, with antisymmetric pairs."""
    options = [(0,), (1,), (0,1)]
    summary = Counter()
    fn = {k: Counter() for k in ("plus","minus","both")}
    for da,l0,ec0,hu_choice,hd_choice in product(range(4),range(4),range(4),options,options):
        d = [Q(1,3)]*da+[Q(-2,3)]*(3-da)
        lepton = [-1]*l0+[0]*(3-l0)
        singlet = [0]*ec0+[1]*(3-ec0)
        hu, hd = hu_choice, tuple(-h for h in hd_choice)
        up = [[h-1 for h in hu]]
        down = [[-Q(1,3)+q+h for h in hd] for q in d]
        lm = [[a+b+h for h in hd] for a,b in product(lepton,singlet)]
        yukawa = up+down+[sum(lm[i*3:i*3+3],[]) for i in range(3)]+[sum(lm[i::3],[]) for i in range(3)]
        udd = [a+b-Q(2,3) for a,b in combinations(d,2)]
        lqd = [a+b-Q(1,3) for a,b in product(lepton,d)]
        lle = [a+b+c for (a,b),c in product(combinations(lepton,2),singlet)]
        mu = [a+b for a,b in product(hu,hd)]
        for n in [*range(2,25),0]:
            summary["tuples"] += 1

            def invariant(q):
                return q % n == 0 if n else q == 0

            if all(any(map(invariant,block)) for block in yukawa):
                summary["full"] += 1
                summary["full_with_mu"] += any(map(invariant,mu))
                summary["LQD_free"] += not any(map(invariant,lqd))
                summary["UDD_free"] += not any(map(invariant,udd))
                summary["strict"] += not any(map(invariant,udd+lqd+lle))
        for mode, allowed in [("plus", lambda q:q<=0),("minus",lambda q:q>=0),("both",lambda q:True)]:
            result = fn[mode]
            result["tuples"] += 1
            if all(any(map(allowed,block)) for block in yukawa):
                result["full"] += 1
                p = [min((abs(q) for q in ops if allowed(q)),default=None) for ops in (udd,lqd)]
                result["UDD_free"] += p[0] is None
                result["LQD_free"] += p[1] is None
                if None not in p:
                    result["max_product_exponent"] = max(result["max_product_exponent"],sum(p))
    return {"discrete_continuous":dict(summary),"FN":{i:dict(row) for i,row in fn.items()}}


def charge_checks():
    def charges(removed):
        rays, cones = chamber(removed)
        charts = list(chart_values(rays, cones, 1, 1, 1, 1,
                                   -1 if removed==(8,) else 0,(17,103)))
        charts = [(w | {"K":1},wt,y) for w,wt,y in charts]
        divs = c04_shioda() if removed==(8,) else relative_data()[2:]
        strata = ((("f0", "t"),), (("e1","f1","t"),("e1","f1","r3")))
        if removed == (8,):
            strata = (strata[0], (("e1","f2","y"),))
        results = {
            name: tuple(sum(prod_value(w, factors)*linear(w, div)*wt
                        for w,wt,_ in charts for factors in cycles) for div in divs)
            for name,cycles in zip(("uc_boundary","Q"),strata,strict=True)
        }
        spectra = [("e0",((0,0),(0,1))),("e1",((0,0),(0,1))),
                   ("f0",((0,0),(1,0))),("f1",((0,0),(0,1))),("f2",((0,0),(0,1)))]
        return results | {node: surface_curve(removed,node,newton=p) for node,p in spectra}

    c04 = charges((8,))
    f8 = charges((3,10))
    # The quotient f0 residual d1 component is represented by the t boundary.
    # Singlet factors are Newton supports on the dense torus of the untopped F9.
    rays, cones = chamber()
    fan = {i:v[:2] for i,v in rays.items() if v[2:]==(0,0)}
    fan_cones = sorted({tuple(sorted(i for i in c if i in fan)) for c in cones})
    fan_cones = [c for c in fan_cones if len(c)==2]
    divs = relative_data()[2:]
    for key,support in {
        "ec_factor":[(0,0),(0,1)], "nu_factor":[(1,1),(1,0),(0,1)]
    }.items():
        f8[key] = tuple(sum(
            Q(sum(-min(dot(m,v) for m in support)*w[i] for i,v in fan.items()) *
              sum(w.get(i,0)*a for i,a in d.items()), e)
            for w,e in localization(fan,fan_cones,(17,103))) for d in divs)
    f8_spectrum = {
        "Q": f8["Q"], "u": f8["uc_boundary"], "dA": f8["f1"],
        "dB": tuple(-x for x in f8["f0"]), "L": tuple(-x for x in f8["e0"]),
        "H": f8["e1"], "e": f8["ec_factor"], "nu": tuple(-x for x in f8["nu_factor"]),
    }
    p = {i: q-y for i,(y,q) in f8_spectrum.items()}
    operators = {
        label: sum(p[i] for i in fields)
        for label,fields in {
            "up": ("Q","u","H"), "down": ("Q","dA","H"), "lep": ("L","e","H"),
            "mu": ("H","H"), "dirac_nu": ("L","nu","H"),
            "LQD": ("L","Q","dA"), "LLE": ("L","L","e"), "UDD": ("u","dA","dA"),
            "LHu": ("L","H"), "QQQL": ("Q","Q","Q","L"), "udue": ("u","u","dA","e"),
        }.items()
    }
    return {"C04_charges":c04, "C04_mixes":mixes(
                (c04[i] for i in ("f0","f1","f2")), c04["Q"], coefficient_inequalities(TOP2,TOP3,(8,))),
            "rem310_charges":f8_spectrum, "rem310_operators":operators,
            "rem310_fibre_rays":fan, "catalog_F9_map":published_f9_map(fan),
            "height_C04":height((8,),(1,1,1,1,-1)),
            "height_rem310":height((3,10),(1,1,1,1,0)),
            "rem310_support_at_stack_pairs": {
                e+"_"+f: [i for i,p in polynomial_support((3,10)).items() if not p[e] and not p[f]]
                for e,f in product(("e0","e1"),("f0","f1","f2"))
            }}


def prod_value(weights, factors):
    result = 1
    for i in factors:
        result *= weights[i]
    return result


def height(removed, config):
    rays, cones = chamber(removed)
    divs = c04_shioda() if removed == (8,) else relative_data()[2:]
    def evaluated(t):
        chart = [(w | {"K":t*config[0]}, wt, y)
                 for w,wt,y in chart_values(rays, cones, *(t*c for c in config), (41,181))]
        return Matrix([[-sum(linear(w,a)*linear(w,b)*y*wt for w,wt,y in chart)
                        for b in divs] for a in divs])

    # Relative codimension one. The same equivariant linearization contributes
    # the same additive torus character at the two base-class scales.
    return (evaluated(2) - evaluated(1)).tolist()
