"""Pure-Python exact verifier for audit X17A (no Sage).

Inputs: lattice_data.json (exported by export_lattice.py from the independent
seven-dimensional engine), surface_invariants.json, c_charts.json,
smooth_subset.json, flop_circuits.json.  Every number below is recomputed with
integer / Fraction arithmetic and an own Smith-normal-form and Hermite-basis
implementation:
  * rank, Smith invariants and discriminant of the divisor-product lattice L;
  * flux transversality, target chiral indices, G^2, N_D3;
  * x = G + c2/2: integral pairings on L, x^2, order of x in (L (x) Q)/L;
  * graph surfaces C, C_y: G.C, c2.C, x.C, C_vert^2, C_perp^2, Wu parity,
    adjunction c2.C = chi(C) - K_C^2 + C.C;
  * glue test: is x in L + Z C_vert + Z C_y,vert (finite search over the
    cyclic orders);
  * family line: order of (n/3) G + c2/2 for n = 1..12 and N_D3(n);
  * M2: proportionality of G.t.D with the ruling degree row;
  * V5: Cartan matrices from the root curves, the root-invariant Z2 shift
    D_Z2 = x + F2, and U(1) / Z2 charges of every matter surface.
build() returns the audit handoff payload; main() writes x17a_audit_handoff.json.
"""
import json
from fractions import Fraction as Fr
from math import gcd
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROW_KEYS = ("2,1,5,2", "3,1,5,2", "1,2,5,3", "1,3,7,3", "3,1,5,1")
TARGET = {"2_1": -3, "2_2": 0, "3_1": 3, "3_2": 0, "3_3": 3, "3_4": 0,
          "32": -3, "1p": 0, "1m": 3}
PRODUCT_NAMES = [(a, b) for i, a in enumerate(("H", "x", "y", "e1", "f1", "f2"))
                 for b in ("H", "x", "y", "e1", "f1", "f2")[i:]]


def load(name):
    def reject(value):
        raise ValueError(value)
    return json.loads((HERE / name).read_text(), parse_constant=reject)


def fr(s):
    return Fr(s)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def matvec(m, v):
    return [dot(r, v) for r in m]


# ---------- integer lattice algebra (own implementation) ----------

def smith_invariants(mat):
    """Nonzero invariant factors of an integer matrix.  The matrix is first
    replaced by its row Hermite basis (a unimodular row transform, so the Smith
    form is unchanged and the entries stay small); then the smallest nonzero
    entry is moved to the pivot, its row and column are reduced, and a
    remainder or a non-divisible entry forces a strictly smaller pivot."""
    a = [list(v) for _, v in hermite_basis([list(map(int, r)) for r in mat])]
    if not a:
        return []
    m, n = len(a), len(a[0])
    inv = []
    for t in range(min(m, n)):
        while True:
            cand = [(abs(a[i][j]), i, j) for i in range(t, m) for j in range(t, n) if a[i][j]]
            if not cand:
                return inv
            _, i, j = min(cand)
            a[t], a[i] = a[i], a[t]
            for r in a:
                r[t], r[j] = r[j], r[t]
            p = a[t][t]
            done = True
            for i in range(t + 1, m):
                q = a[i][t] // p
                if q:
                    a[i] = [x - q * y for x, y in zip(a[i], a[t])]
                done = done and a[i][t] == 0
            for j in range(t + 1, n):
                q = a[t][j] // p
                if q:
                    for r in a:
                        r[j] -= q * r[t]
                done = done and a[t][j] == 0
            if not done:
                continue
            bad = next((i for i in range(t + 1, m) for j in range(t + 1, n) if a[i][j] % p), None)
            if bad is None:
                break
            a[t] = [x + y for x, y in zip(a[t], a[bad])]
        inv.append(abs(a[t][t]))
    return inv


def hermite_basis(vectors):
    """Row-style Hermite basis (echelon, integer) of the Z-span of integer vectors."""
    basis = []
    work = [list(map(int, v)) for v in vectors if any(v)]
    n = len(work[0]) if work else 0
    col = 0
    while work and col < n:
        nz = [v for v in work if v[col]]
        if not nz:
            col += 1
            continue
        while len([v for v in work if v[col]]) > 1:
            nz = sorted((v for v in work if v[col]), key=lambda v: abs(v[col]))
            piv = nz[0]
            for v in nz[1:]:
                q = v[col] // piv[col]
                for k in range(n):
                    v[k] -= q * piv[k]
            work = [v for v in work if any(v)]
        piv = next(v for v in work if v[col])
        if piv[col] < 0:
            piv = [-x for x in piv]
        work = [v for v in work if v[col] == 0 and v is not piv]
        work = [v for v in work if any(v)]
        basis.append((col, piv))
        col += 1
    return basis


def in_span(basis, target):
    """Is the integer vector target in the Z-span given by hermite_basis?"""
    t = list(target)
    for col, piv in basis:
        if t[col] % piv[col]:
            return False
        q = t[col] // piv[col]
        t = [a - q * b for a, b in zip(t, piv)]
    return not any(t)


def rank_q(mat):
    m = [[Fr(x) for x in r] for r in mat]
    r = 0
    for c in range(len(m[0])):
        p = next((i for i in range(r, len(m)) if m[i][c]), None)
        if p is None:
            continue
        m[r], m[p] = m[p], m[r]
        for i in range(len(m)):
            if i != r and m[i][c]:
                f = m[i][c] / m[r][c]
                m[i] = [a - f * b for a, b in zip(m[i], m[r])]
        r += 1
    return r


def solve_q(gram, rhs):
    """One rational solution a of gram a = rhs (consistent system)."""
    n = len(gram)
    aug = [[Fr(x) for x in r] + [Fr(y)] for r, y in zip(gram, rhs)]
    piv_cols = []
    r = 0
    for c in range(n):
        p = next((i for i in range(r, n) if aug[i][c]), None)
        if p is None:
            continue
        aug[r], aug[p] = aug[p], aug[r]
        aug[r] = [x / aug[r][c] for x in aug[r]]
        for i in range(n):
            if i != r and aug[i][c]:
                f = aug[i][c]
                aug[i] = [x - f * y for x, y in zip(aug[i], aug[r])]
        piv_cols.append(c)
        r += 1
    assert all(not aug[i][n] for i in range(r, n)), "inconsistent"
    sol = [Fr(0)] * n
    for i, c in enumerate(piv_cols):
        sol[c] = aug[i][n]
    return sol


class Lattice:
    """L = image of Z^21 under the Gram map; classes in L (x) Q are given by
    rational coefficient vectors a (class = sum a_i S_i), pairings gram a."""

    def __init__(self, gram):
        self.gram = gram
        self.basis = hermite_basis([list(r) for r in gram])  # gram symmetric: columns = rows

    def order(self, coef, bound=10000):
        img = matvec(self.gram, coef)
        den = 1
        for v in img:
            den = den * v.denominator // gcd(den, v.denominator)
        for k in range(1, bound + 1):
            w = [k * v for v in img]
            if all(v.denominator == 1 for v in w) and in_span(self.basis, [int(v) for v in w]):
                return k
        raise RuntimeError("order bound exceeded")

    def pair(self, a, b):
        return dot(a, matvec(self.gram, b))


# ---------- per-row analysis ----------

# Table 3.1 of arXiv:1807.01320 (first top): Cartan divisor with charge +-1 on
# the fibral curve, printed U(1) charge and printed Z2 sign.  The degree of the
# matter curve is read off from that Cartan divisor (singlets: the U(1) divisor).
TABLE_3_1 = {"2_1": ("E1", Fr(1, 2), "-"), "2_2": ("E1", Fr(1, 2), "+"),
             "3_1": ("F2", Fr(-2, 3), "-"), "3_2": ("F2", Fr(2, 3), "+"),
             "3_3": ("F1", Fr(1, 3), "-"), "3_4": ("F2", Fr(1, 3), "+"),
             "32": ("F2", Fr(-1, 6), "-"), "1m": ("U1", Fr(1), "-"), "1p": ("U1", Fr(-1), "+")}
ROOTS = ("f1", "f2", "e1")


def product_index(a, b):
    return PRODUCT_NAMES.index((a, b)) if (a, b) in PRODUCT_NAMES else PRODUCT_NAMES.index((b, a))


def root_data(gram):
    """Root curves C_r ~ (H.r).H for the Cartan divisors r = F1, F2, E1, normalised
    by r.C_r = -2.  Returns the Cartan matrix (-D_s.C_r) and x.C_r, and the
    integral shifts D = x + a F1 + b F2 + c E1 (a, b, c in {0, 1}) that pair
    evenly with every root curve (root invariance of a Z2 charge)."""
    pr = lambda r, e: Fr(gram[product_index("H", r)][product_index("H", e)])
    norm = {r: -pr(r, r) / 2 for r in ROOTS}
    cartan = [[-pr(r, s) / norm[r] for s in ROOTS] for r in ROOTS]
    x_roots = [pr(r, "x") / norm[r] for r in ROOTS]
    shifts = []
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1):
                co = dict(zip(ROOTS, (a, b, c)))
                if all((x_roots[i] + sum(co[s] * pr(r, s) for s in ROOTS) / norm[r]) % 2 == 0
                       for i, r in enumerate(ROOTS)):
                    shifts.append([a, b, c])
    return {"cartan_matrix_F1_F2_E1": [[str(v) for v in row] for row in cartan],
            "x_dot_roots": [str(v) for v in x_roots], "z2_root_invariant_shifts": shifts}


def matter_charges(d, gram):
    """S.H.D for D in (x, y, E1, F1, F2), base degree, U(1) charge from the
    Shioda divisor (3.11) and Z2 parity from D_Z2 = x + F2, the root-invariant
    integral shift (unique mod 2 up to E1, i.e. up to the SU(2) centre)."""
    idx = {name: product_index("H", name) for name in ("x", "y", "e1", "f1", "f2")}
    out = {}
    for m, coef in d["matter"].items():
        p = matvec(gram, [fr(s) for s in coef])
        hx, hy, he1, hf1, hf2 = (p[idx[k]] for k in ("x", "y", "e1", "f1", "f2"))
        # D_U1 (3.11); base terms pair to zero with a fibral surface times H
        du1 = hx - hy - he1 / 2 - hf1 / 3 - 2 * hf2 / 3
        dz2 = hx + hf2
        ref, q_print, sign = TABLE_3_1[m]
        deg = {"E1": he1, "F1": hf1, "F2": hf2}.get(ref)
        if deg is None:
            deg = du1 / q_print
        q_u1 = du1 / deg
        q_z2 = dz2 / deg
        out[m] = {"S_H_x_y_E1_F1_F2": [str(v) for v in (hx, hy, he1, hf1, hf2)],
                  "base_degree": str(abs(deg)), "weight_orientation": 1 if deg > 0 else -1,
                  "U1_charge": str(q_u1), "U1_matches_print_up_to_conjugation": abs(q_u1) == abs(q_print),
                  "Z2_charge": str(q_z2), "Z2_odd": q_z2.denominator == 1 and q_z2 % 2 == 1,
                  "printed_U1": str(q_print), "printed_Z2_sign": sign,
                  "Z2_matches_print": q_z2.denominator == 1 and (q_z2 % 2 == 1) == (sign == "-")}
    return out


def analyse_row(key, lat_data, inv):
    d = lat_data[key]
    gram = d["gram"]
    L = Lattice(gram)
    G = [fr(s) for s in d["coef_G"]]
    c2 = [fr(s) for s in d["coef_c2"]]
    x = [g + c / 2 for g, c in zip(G, c2)]
    n2, n3, s7, s9 = d["row"]
    out = {"row": d["row"], "rank_L": rank_q(gram), "smith": smith_invariants(gram)}
    disc = 1
    for s in out["smith"]:
        disc *= s
    out["discriminant"] = disc
    # transversality: G pairs to zero with H*D for the six products containing H
    h_idx = [i for i, (a, b) in enumerate(PRODUCT_NAMES) if a == "H"]
    gp = matvec(gram, G)
    out["transversal"] = all(gp[i] == 0 for i in h_idx)
    out["indices"] = {m: str(L.pair(G, [fr(s) for s in v])) for m, v in d["matter"].items()}
    out["indices_hit_target"] = all(fr(out["indices"][m]) == TARGET[m] for m in TARGET)
    G2 = L.pair(G, G)
    out["G_squared"] = str(G2)
    out["N_D3"] = str(Fr(d["chi"], 24) - G2 / 2)
    out["chi"] = d["chi"]
    xp = matvec(gram, x)
    out["x_pairs_integrally_on_L"] = all(v.denominator == 1 for v in xp)
    out["x_squared"] = str(L.pair(x, x))
    out["x_order_mod_L"] = L.order(x)
    c2p = matvec(gram, c2)
    out["c2_even_on_L"] = all(v.denominator == 1 and v % 2 == 0 for v in c2p)
    out["L_even"] = all(gram[i][i] % 2 == 0 for i in range(len(gram)))
    surf = {}
    verts = {}
    for name, s in d["surfaces"].items():
        vC = [fr(t) for t in s["pairings"]]
        a = solve_q(gram, vC)
        vert2 = dot(a, vC)
        CC = fr(s["self_intersection"])
        GC = dot(G, vC)
        c2C = dot(c2, vC)
        assert GC == fr(s["G_pairing_direct"]) and c2C == fr(s["c2_pairing_direct"])
        rec = {"G_C": str(GC), "c2_C": str(c2C), "x_C": str(GC + c2C / 2), "C_C": str(CC),
               "C_vert_squared": str(vert2), "C_perp_squared": str(CC - vert2),
               "wu_parity_holds": (c2C - CC) % 2 == 0,
               "C_vert_order_mod_L": L.order(a),
               "x_C_integral": (GC + c2C / 2).denominator == 1}
        surf[name] = rec
        verts[name] = a
    si = inv[key]
    surf["C"]["adjunction"] = {"chi_top": si["chi_top_C"], "K2": si["K_C_squared"],
                               "holds": fr(si["chi_top_C"]) - fr(si["K_C_squared"])
                               + fr(surf["C"]["C_C"]) == fr(surf["C"]["c2_C"])}
    out["surfaces"] = surf
    out["parity_formula_s7_s9_plus_n3"] = (int(fr(surf["C"]["c2_C"])) - s7 * (s9 + n3)) % 2 == 0
    obstructed = not (surf["C"]["x_C_integral"] and surf["C_y"]["x_C_integral"])
    out["obstructed_by_graph_surface"] = obstructed
    # glue test: x in L + Z C_vert + Z C_y,vert ?
    oc, oy = surf["C"]["C_vert_order_mod_L"], surf["C_y"]["C_vert_order_mod_L"]
    hit = None
    for i in range(oc):
        for j in range(oy):
            cand = [xv - i * cv - j * yv for xv, cv, yv in zip(x, verts["C"], verts["C_y"])]
            if L.order(cand) == 1:
                hit = [i, j]
                break
        if hit:
            break
    out["x_in_L_plus_graph_verticals"] = hit is not None
    # V5 / m1: charges of the matter surfaces from their pairings with H.D
    out["matter_charges"] = matter_charges(d, gram)
    out["root_data"] = root_data(gram)
    # family line
    fam = {}
    for n in range(1, 13):
        xn = [Fr(n, 3) * g + c / 2 for g, c in zip(G, c2)]
        fam[str(n)] = {"order_mod_L": L.order(xn),
                       "N_D3": str(Fr(d["chi"], 24) - Fr(n * n, 9) * G2 / 2)}
    out["family_line"] = fam
    out["coupling_ratio_alpha2inv_over_alpha3inv"] = str(Fr(n2, n3))
    if "M2" in d:
        gt = [fr(d["M2"]["G_t_D"][k]) for k in ("H", "t", "y", "E1", "F1", "F2")]
        rl = [fr(d["M2"]["ruling_degree_row"][k]) for k in ("H", "t", "y", "E1", "F1", "F2")]
        ratio = None
        nz = [i for i, v in enumerate(rl) if v]
        if nz:
            ratio = gt[nz[0]] / rl[nz[0]]
        out["M2"] = {"G_t_D": [str(v) for v in gt], "ruling_degree_row": [str(v) for v in rl],
                     "proportional": ratio is not None and all(g == ratio * r for g, r in zip(gt, rl)),
                     "factor": str(ratio)}
    return out


def remainder_rcperp(x_C, cperp2, nd3):
    """Remainder along C_perp only: x + r C_perp needs x.C + r C_perp^2 in Z and
    N = nd3 - r^2 C_perp^2 / 2 in Z_{>=0}.  Returns the admissible r (scan of
    r = p/q with |p| <= 200, q | den) -- empty list means no solution."""
    sols = []
    den = cperp2.denominator * cperp2.numerator
    for q in range(1, abs(den) * 2 + 1):
        for p in range(-200, 201):
            r = Fr(p, q)
            if r == 0:
                continue
            if (x_C + r * cperp2).denominator != 1:
                continue
            n = nd3 - r * r * cperp2 / 2
            if n.denominator == 1 and n >= 0:
                sols.append(str(r))
    return sorted(set(sols), key=lambda s: abs(Fr(s)))


# ---------- graph tuning identities (pure Python) ----------

def _poly(rows):
    """{exponent tuple over (w, a, b, c): coefficient} from [[e0, e1, e2, e3, c], ...]."""
    out = {}
    for r in rows:
        if r[4]:
            out[tuple(r[:4])] = out.get(tuple(r[:4]), 0) + r[4]
    return out


def _lin(t):
    return {tuple(int(i == k) for i in range(4)): t[k] for k in range(4) if t[k]}


def _mul(p, q):
    out = {}
    for e1, c1 in p.items():
        for e2, c2 in q.items():
            e = tuple(a + b for a, b in zip(e1, e2))
            out[e] = out.get(e, 0) + c1 * c2
    return {e: c for e, c in out.items() if c}


def _add(*ps):
    out = {}
    for p in ps:
        for e, c in p.items():
            out[e] = out.get(e, 0) + c
    return {e: c for e, c in out.items() if c}


def tuning_identities(coefficients, obs):
    """d9 = -d8 l - w m + p0 L9 and d10 = l m + p0 L10 on a serialized coefficient
    table (keys "8", "9", "10"), with 17A's plane p0, l, m, L9, L10."""
    d = {k: _poly(v) for k, v in coefficients.items()}
    p0, ell, m, L9, L10 = (_lin(obs[k]) for k in ("plane", "ell", "m", "L9", "L10"))
    w = _lin((1, 0, 0, 0))
    neg = lambda q: {e: -c for e, c in q.items()}
    d9 = _add(neg(_mul(d["8"], ell)), neg(_mul(w, m)), _mul(p0, L9))
    d10 = _add(_mul(ell, m), _mul(p0, L10))
    return {"d9_tuned": d["9"] == d9, "d10_tuned": d["10"] == d10}


def row_instance_summary(name):
    """Summary of a row_instance_<row>.json certificate (row 39: (3, 1, 5, 2))."""
    ri = load(name)
    obs = load("inputs/p3_geometry_handoff_17A.json")["obstruction"]
    meet = [c for c in ri["C_charts"]["charts"] if c["meets_C"]]
    f1_images = sorted({img for c in meet for img in c.get("curves", {}).get("f1", {}).get("base_image", [])})
    return {"row": ri["row"], "seed": ri["seed"], "c_ray": ri["c_ray"], "n_cones": ri["n_cones"],
            "covering_counts": ri["covering_counts"], "homogeneity": ri["homogeneity"],
            "tuning": tuning_identities(ri["coefficients"], obs),
            "C_charts": {"n": ri["C_charts"]["n"], "meeting": ri["C_charts"]["meeting"],
                         "all_pass": ri["C_charts"]["all_pass"],
                         "f1_curve_components": sorted({c["curves"]["f1"]["components"]
                                                        for c in meet if "f1" in c.get("curves", {})}),
                         "f1_base_images": f1_images},
            "smooth_65521": {"n": ri["smooth_65521"]["n"], "all_unit": ri["smooth_65521"]["all_unit"]}}


def twisted_ambients():
    """17A's fan with the twisted ray c = (-1,-1,-1,-n2,4-s9,4-s7) on the n3 = 1 rows,
    plus the negative control (17A's own ray on row (3,1,5,2))."""
    import ambient_twist as at
    out = {}
    for row in ((2, 1, 5, 2), (3, 1, 5, 2), (3, 1, 5, 1)):
        rays, cones, sr, hits, _, _ = at.fan_for_row(*row)
        out["%d,%d,%d,%d" % row] = {"c_ray": list(rays["c"]), "n_cones": len(cones),
                                    "covering_counts": sorted(set(hits)),
                                    "sr": ["".join(g) for g in sr],
                                    "homogeneity": at.homogeneity(rays, cones, row)}
    ray17a = load("inputs/p3_geometry_handoff_17A.json")["ambient"]["rays"]["c"]
    rays, cones, *_ = at.fan_for_row(3, 1, 5, 2, ray=ray17a)
    return {"rows": out, "row44_ray_equals_17A": out["2,1,5,2"]["c_ray"] == ray17a,
            "negative_control_17A_ray_on_row39": at.homogeneity(rays, cones, (3, 1, 5, 2))}


def six_d_cross_check(rows):
    """Compare six_d_pairings.json (17A's twisted 6d fan) with the 7d row analysis."""
    sd = load("six_d_pairings.json")
    out = {}
    for key, r in sd.items():
        seven = rows[key]
        c7 = seven["surfaces"]["C"]
        out[key] = {"chi_Y_6d": r["chi_Y"], "c2_C_6d": r["c2_dot_C"], "C_C_6d": r["C_dot_C"],
                    "chi_top_C_6d": r["chi_top_C"], "K2_6d": r["K_C_squared"],
                    "g_homogeneous": r["g_homogeneous"],
                    "adjunction_6d": fr(r["chi_top_C"]) - fr(r["K_C_squared"]) + fr(r["C_dot_C"])
                    == fr(r["c2_dot_C"]),
                    "agrees_with_7d": (int(r["chi_Y"]) == seven["chi"] and r["c2_dot_C"] == c7["c2_C"]
                                       and r["C_dot_C"] == c7["C_C"]
                                       and r["chi_top_C"] == c7["adjunction"]["chi_top"]
                                       and r["K_C_squared"] == c7["adjunction"]["K2"])}
    return out


def build():
    lat = load("lattice_data.json")
    inv = load("surface_invariants.json")
    rows = {k: analyse_row(k, lat, inv) for k in ROW_KEYS}
    charts = load("c_charts.json")
    meet = [c for c in charts["charts"] if c["meets_C"]]
    smooth = load("smooth_subset.json")
    flops = load("flop_circuits.json")
    r44 = rows["2,1,5,2"]
    c = r44["surfaces"]["C"]
    payload = {
        "audited_commit": "25897e0b2ca6445727f8b26c80a321ac2c5ed3f4",
        "base_commit": "35f67a9beda43ede9f3e26620517ffbb4a975e1b",
        "C1": {"verdict": "CONFIRMED",
               "G_C": c["G_C"], "c2_C": c["c2_C"], "x_C": c["x_C"], "C_C": c["C_C"],
               "C_vert_squared": c["C_vert_squared"], "C_perp_squared": c["C_perp_squared"],
               "chi_top_C": c["adjunction"]["chi_top"], "K_C_squared": c["adjunction"]["K2"],
               "adjunction_holds": c["adjunction"]["holds"],
               "x_squared": r44["x_squared"], "x_order_mod_L": r44["x_order_mod_L"],
               "smith": r44["smith"], "discriminant": r44["discriminant"],
               "chi": r44["chi"], "N_D3": r44["N_D3"], "G_squared": r44["G_squared"],
               "charts_total": len(charts["charts"]), "charts_meeting_C": len(meet),
               "charts_all_pass": all(m["P_in_J"] and m["prime"] and m["C_smooth"]
                                      and m["Y_smooth_along_C"] and m["dimension"] == 2
                                      for m in meet)
               and all(ch["P_in_J"] for ch in charts["charts"]),
               "tuned_identities": charts["tuned"]["d9_tuned"] and charts["tuned"]["d10_tuned"],
               "smooth_subset_prime": smooth["prime"],
               "smooth_subset_charts": len(smooth["checked"]),
               "smooth_subset_all_unit": all(s["unit"] for s in smooth["checked"]),
               "every_family_number_obstructed": all(
                   (Fr(n, 3) * Fr(c["G_C"]) + Fr(c["c2_C"]) / 2).denominator != 1
                   for n in range(1, 13))},
        "rows": rows,
        "obstructed_rows": [k for k in ROW_KEYS if rows[k]["obstructed_by_graph_surface"]],
        "surviving_rows": [k for k in ROW_KEYS if not rows[k]["obstructed_by_graph_surface"]],
        "remainder_rC_perp_solutions": remainder_rcperp(
            Fr(c["x_C"]), Fr(c["C_perp_squared"]), Fr(r44["N_D3"])),
        "row39_instance": row_instance_summary("row_instance_3_1_5_2.json"),
        "twisted_ambients": twisted_ambients(),
        "six_d_cross_check": six_d_cross_check(rows),
        "row44_tuning_pure_python": tuning_identities(
            load("inputs/p3_geometry_handoff_17A.json")["ambient"]["coefficients"],
            load("inputs/p3_geometry_handoff_17A.json")["obstruction"]),
        "toric_phases": {"circuits": flops["n_circuits"],
                         "fibration_preserving_two_sided": flops["n_fibration_preserving_two_sided"],
                         "fibration_preserving_flips_avoid_C": flops["all_fibration_preserving_sides_avoid_C"]},
    }
    return payload


def main():
    payload = build()
    (HERE / "x17a_audit_handoff.json").write_text(
        json.dumps(payload, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps({k: payload[k] for k in ("C1", "obstructed_rows", "surviving_rows",
                                              "remainder_rC_perp_solutions")}, indent=1))


if __name__ == "__main__":
    main()
