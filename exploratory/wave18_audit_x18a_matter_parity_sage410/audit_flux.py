"""Audit X18A probes 1, 2 and 4 (exact): independent vertical flux space,
unique three-family flux, toric (graph-free) and graph integral witnesses,
remainder-lift bounds, family congruences, interior primitivity and forced
singular strata, for Sage 410 (D4,D6), (D2,D3) and the fallbacks Sage 356
(D1,D0) and Sage 420 (D0,D4).  Writes audit_flux.json.
"""
import json
import sys
from fractions import Fraction as Fr
from itertools import product
from math import gcd
from pathlib import Path

from core import CHARGE, DIM, MATTER, TARGET, Core
from fivefold import Model
from linalg import int_solve, lcm_den, nullspace, rank, rref, smith_diagonal, solve
from ring import add, lin, mul, one, scale

HERE = Path(__file__).resolve().parent
# graph surfaces C_i = V(u_i, x, y f1 f2 - s) used by 18A (tuned members)
GRAPH_RAYS = {(410, 4, 6): ("u1", "u5"), (410, 2, 3): ("u1",)}
CASES = ((410, 4, 6), (410, 2, 3), (356, 1, 0), (420, 0, 4))


def T(*n):
    return mul(*(lin({a: 1}) for a in n))


def S(x):
    return None if x is None else str(Fr(x))


def anomaly_weights():
    su3 = {"3_1": 1, "3_2": -1, "3_3": 1, "3_4": 1, "32": 2}  # Table 3.1: 3_2 is a 3, the rest 3bar
    return {
        "SU3^3": {k: su3.get(k, 0) for k in MATTER},
        "SU3^2-U1": {k: (CHARGE[k] if k.startswith("3_") else 2 * CHARGE[k] if k == "32" else 0) for k in MATTER},
        "SU2^2-U1": {k: (CHARGE[k] if k.startswith("2_") else 3 * CHARGE[k] if k == "32" else 0) for k in MATTER},
        "U1^3": {k: DIM[k] * CHARGE[k] ** 3 for k in MATTER},
        "U1-grav": {k: DIM[k] * CHARGE[k] for k in MATTER},
    }


def congruence(pairs):
    """All integers n with a_i n + b_i in Z for every rational pair (a_i, b_i):
    returns (r, M) meaning n = r mod M, or None if there is no solution."""
    N = lcm_den([v for p in pairs for v in p])
    r, M = 0, 1
    for a, b in pairs:
        A, B = int(a * N), int(b * N)
        AM = (A * M) % N
        g = gcd(AM, N)
        rhs = (-B - A * r) % N
        if rhs % g:
            return None
        if g == N:
            continue
        k = (rhs // g) * pow(AM // g, -1, N // g) % (N // g)
        r, M = r + M * k, M * (N // g)
        r %= M
    return r, M


def strata_screen(m):
    """Faces V(sigma) on which every anticanonical monomial vanishes: order >= 1
    means V(sigma) lies in every member; order >= 2 means every member is singular
    along V(sigma)."""
    exps = [m.cox_exponents(p) for p in m.anticanonical_points()]
    contained, singular = {}, []
    for f in m.fan.faces:
        if not f:
            continue
        order = min(sum(e[n] for n in f) for e in exps)
        if order >= 1:
            contained.setdefault(len(f), []).append(sorted(f))
        if order >= 2:
            singular.append(sorted(f))
    minimal = [f for f in singular if not any(set(g) < set(f) for g in singular)]
    return contained, sorted(minimal)


def excess(c, f, g):
    """Intersection number in Y of toric strata V(f), V(g) contained in Y."""
    f, g = set(f), set(g)
    u, i = f | g, f & g
    if frozenset(u) not in c.m.fan.faces:
        return Fr(0)
    cl = one()
    for n in sorted(i):
        cl = mul(cl, add(one(), lin({n: 1})))
    K = c.K
    inv = add(one(), scale(-1, K), mul(K, K), scale(-1, mul(K, K, K)))
    part = {k: v for k, v in mul(cl, inv).items() if len(k) == len(i) - 1}
    return c.amb.integrate_X(mul(T(*sorted(u)), part))


def min_remainder(Mp, xS, fixed):
    """Minimum of R^2 over remainder fluxes R in the span of the witness remainders
    with x.S_i + R.S_i = m_i in Z (m_i = fixed[i] where given).  Exact enumeration
    over nearby integers; Mp is positive definite by Hodge-Riemann."""
    k = len(xS)
    if rank(Mp) < k:
        return None
    aug = [list(r) + [Fr(int(i == j)) for j in range(k)] for i, r in enumerate(Mp)]
    R, _ = rref(aug)
    inv = [row[k:] for row in R]
    ranges = []
    for i in range(k):
        f = xS[i].numerator // xS[i].denominator
        ranges.append([fixed[i]] if i in fixed else [Fr(f + d) for d in range(-2, 4)])
    best = None
    for ms in product(*ranges):
        v = [ms[i] - xS[i] for i in range(k)]
        val = sum(v[i] * inv[i][j] * v[j] for i in range(k) for j in range(k))
        best = val if best is None or val < best else best
    return best


def surface_data(c, G, ch, cls, normals, kind, rays):
    """Pairings of a surface with class cls in X, complete intersection of the
    divisors `normals` inside Y (normal bundle sum O(normals) minus O(Y))."""
    vs = c.pair_vec_X(cls)
    e1 = add(*normals)
    e2 = add(*(mul(normals[i], normals[j]) for i in range(3) for j in range(i + 1, 3)))
    SS = c.amb.integrate_X(mul(cls, add(e2, scale(-1, mul(c.K, e1)), mul(c.K, c.K))))
    gS = c.pair(G, vs)
    c2S = c.amb.integrate_X(mul(cls, ch[2]))
    sc = c.coords(vs)
    pr = c.pair(sc, vs)
    return {"kind": kind, "rays": rays, "G": S(gS), "c2": S(c2S), "x": S(gS + c2S / 2),
            "x_integral": (gS + c2S / 2).denominator == 1, "self_intersection": S(SS),
            "vertical_projection_square": S(pr), "remainder_square": S(SS - pr),
            "non_vertical": SS != pr, "_vec": vs, "_proj": sc}


def analyze(index, w2, w3, full=True):
    c = Core(w2, w3, index)
    m = c.m
    out = {"base": index, "W2_W3": [w2, w3]}
    contained, sing = strata_screen(m)
    out["forced_singular_strata"] = sing
    ch = c.amb.chern_Y()
    chi = c.amb.on_Y(ch[4])
    out["chi"], out["c2_squared"] = int(chi), int(c.amb.on_Y(ch[2], ch[2]))
    out["rank_L"] = c.build_lattice()
    sm = smith_diagonal(c.gram)
    disc = 1
    for s_ in sm:
        disc *= s_
    out["smith_L_ones"] = sum(1 for s_ in sm if s_ == 1)
    out["smith_L_nontrivial"] = sorted(s_ for s_ in sm if s_ != 1)
    out["abs_disc_L"] = disc
    # G . D_base . D = 0 for every base generator and every toric divisor D (this
    # contains transversality, Cartan and all massless-U(1) Stueckelberg rows)
    cons = []
    for a in range(9):
        for nu in c.names:
            v = c.pair_vec_Y(mul(m.D(a), lin({nu: 1})))
            cons.append([v[i] for i in c.basis_idx])
    r0 = rank(cons)
    du1 = c.d_u1()
    for a in range(9):
        v = c.pair_vec_Y(mul(du1, m.D(a)))
        cons.append([v[i] for i in c.basis_idx])
    out["symmetric_constraint_rank"] = rank(cons)
    out["U1_rows_redundant"] = out["symmetric_constraint_rank"] == r0
    Nsym = nullspace(cons)
    out["symmetric_flux_dim"] = len(Nsym)
    surf = c.matter()
    fun = {k: c.pair_vec_Y(surf[k]) for k in list(MATTER) + ["1p_literal"]}
    M = [[c.pair(g, fun[k]) for g in Nsym] for k in MATTER]
    out["index_rank_on_symmetric"] = rank(M)
    rel = nullspace([list(col) for col in zip(*M)])
    out["index_relations"] = [[S(x) for x in r] for r in rel]
    out["target_satisfies_relations"] = all(sum(r[i] * TARGET[k] for i, k in enumerate(MATTER)) == 0 for r in rel)
    out["anomalies_vanish_identically"] = {
        name: all(sum(w[k] * M[i][j] for i, k in enumerate(MATTER)) == 0 for j in range(len(Nsym)))
        for name, w in anomaly_weights().items()}
    out["1p_literal_equals_residual_on_symmetric"] = all(
        c.pair(g, fun["1p"]) == c.pair(g, fun["1p_literal"]) for g in Nsym)
    out["S31_is_toric_V(f0,t)"] = c.pair_vec_Y(T("f0", "t")) == fun["3_1"]
    out["S32_is_toric_V(e1,f0)"] = c.pair_vec_Y(T("e1", "f0")) == fun["32"]
    rows, rhs = list(cons), [Fr(0)] * len(cons)
    for k in MATTER:
        rows.append([fun[k][i] for i in c.basis_idx])
        rhs.append(Fr(TARGET[k]))
    G, ker = solve(rows, rhs)
    out["target_reachable"] = G is not None
    if G is None:
        return out
    out["target_solution_kernel_dim"] = len(ker)
    gv = c.full_vec(G)
    G2 = c.pair(G, gv)
    out["G_squared"], out["formal_N_D3"] = S(G2), S(chi / 24 - G2 / 2)
    out["chiralities"] = {k: S(c.pair(G, fun[k])) for k in MATTER}
    vc2 = c.pair_vec_Y(ch[2])
    xv = [a + b / 2 for a, b in zip(gv, vc2)]
    out["x_integral_on_L"] = all(t.denominator == 1 for t in xv)
    out["x_squared_vertical"] = S(c.pair(c.coords(xv), xv))
    out["G_lcm_denominator_on_products"] = lcm_den(gv)
    if out["x_integral_on_L"]:
        bi = c.basis_idx
        A = [[c.gram[p][i] for p in range(len(c.pairs))] + [-int(xv[i])] for i in bi]
        _, kern = int_solve(A, [0] * len(bi))
        o = 0
        for kv in kern:
            o = gcd(o, abs(kv[-1]))
        out["order_x_mod_L"] = o
    # interior primitivity: J (ray coordinates) with G.J.D = 0 for all divisors D
    Jrows = [[c.pair(G, c.pair_vec_Y(mul(lin({a: 1}), lin({nu: 1})))) for a in c.names] for nu in c.names]
    kerJ = nullspace(Jrows)
    linrel = [[Fr(m.fan.rays[n][k]) for n in c.names] for k in range(5)]
    basev = [[Fr(int(n in m.pull[i])) for n in c.names] for i in range(9)]
    # effective toric curves of Y on which every kernel class has zero area: then no
    # interior (Kahler) class is primitive for G
    flat_curves = []
    for tau in sorted(contained.get(4, [])):
        areas = {a: c.amb.integrate_X(mul(lin({a: 1}), T(*tau))) for a in c.names}
        if any(areas.values()) and all(sum(J[i] * areas[a] for i, a in enumerate(c.names)) == 0 for J in kerJ):
            flat_curves.append(tau)
    # 18A M1 curve: the ruling of V(e1, f0, t) over the points W2 = W3 = d1 = 0.  On that
    # surface only the b1 x^2 y^2 e0 f1 term survives and x, y, e0, f1 are units (SR xe1,
    # yf0, te0, tf1), so Y contains exactly these rulings; the class is V(e1,f0,t,u_b) with
    # D_b . W2 . W3 = 1 on the base.
    ruling = None
    for b in c.names:
        tau = frozenset(("e1", "f0", "t", b))
        if b.startswith("u") and tau in m.fan.faces:
            areas = {a: c.amb.integrate_X(mul(lin({a: 1}), T(*sorted(tau)))) for a in c.names}
            sY_ = c.symbols()
            ruling = {"class": sorted(tau),
                      "areas_nonzero": {a: S(v) for a, v in areas.items() if v},
                      "zero_area_on_kernel": all(sum(J[i] * areas[a] for i, a in enumerate(c.names)) == 0
                                                 for J in kerJ),
                      "d1_W2_W3_base_degree": S(c.amb.integrate_X(mul(c.d_class(1), sY_["W2"], sY_["W3"],
                                                                      lin({"x": 1}), lin({"s": 1}))))}
            break
    if ruling is not None and ruling["zero_area_on_kernel"] and Fr(ruling["d1_W2_W3_base_degree"]) > 0:
        flat_curves.append("ruling of V(e1,f0,t) over W2=W3=d1=0")
    out["m1_ruling_curve"] = ruling
    out["primitivity"] = {"kernel_dim_ray_coords": len(kerJ),
                          "kernel_dim_modulo_linear_equivalence": len(kerJ) - 5,
                          "base_pullbacks_in_kernel": rank(kerJ + linrel + basev) == len(kerJ),
                          "kernel_equals_base_pullbacks":
                              rank(kerJ + linrel + basev) == rank(linrel + basev) == len(kerJ),
                          "effective_curves_with_zero_area_on_kernel": flat_curves,
                          "interior_primitivity_excluded": bool(flat_curves)}
    # Z2 parity residues (18A V5): 3 D_Z2 = 3[x] + 2 F1 + F2 against an ample base class H,
    # divided by the base degree C_R.H = (S_R . D_U1 . H)/q_R
    H = {}
    for i, j in enumerate((0, 0, 0, 1, Fr(3, 2), Fr(5, 2), Fr(5, 2), 3, Fr(7, 2))):
        if index == 410 and j:
            H = add(H, scale(Fr(j), m.D(i)))
    if H:
        z2 = add(scale(3, lin({"x": 1})), scale(2, lin({"f1": 1})), lin({"f2": 1}))
        du1 = c.d_u1()
        par = {}
        for k in MATTER:
            A_ = c.amb.on_Y(surf[k], z2, H)
            B_ = c.amb.on_Y(surf[k], du1, H)
            r = A_ * CHARGE[k] / B_ if B_ else None
            par[k] = {"z2_pairing_per_base_degree": S(r),
                      "residue_mod_2": (int(r) % 2) if r is not None and r.denominator == 1 else None}
        out["z2_parity"] = par
        out["z2_parity_residues"] = [par[k]["residue_mod_2"] for k in MATTER]
    wit = {}
    for f in sorted(contained.get(3, [])):
        d = surface_data(c, G, ch, T(*f), [lin({a: 1}) for a in f], "toric", f)
        nstar = sum(1 for cone in m.fan.cones if set(f) <= cone)
        d["base_image_codim"] = sum(1 for n in f if n.startswith("u") or n in ("e0", "f0"))
        d["adjunction_ok"] = Fr(d["c2"]) == nstar - (12 - nstar) + Fr(d["self_intersection"])
        wit["V(" + ",".join(f) + ")"] = d
    sY = add(lin({"y": 1}), lin({"f1": 1}), lin({"f2": 1}))
    for ui in GRAPH_RAYS.get((index, w2, w3), ()):
        C = mul(lin({ui: 1}), lin({"x": 1}), sY)
        wit[f"C_{ui}"] = surface_data(c, G, ch, C, [lin({ui: 1}), lin({"x": 1}), sY], "graph", [ui])
    toric = [k for k in wit if wit[k]["kind"] == "toric"]
    graph = [k for k in wit if wit[k]["kind"] == "graph"]
    out["n_toric_witnesses"] = len(toric)
    out["n_toric_nonintegral"] = sum(1 for k in toric if not wit[k]["x_integral"])
    out["n_toric_nonvertical"] = sum(1 for k in toric if wit[k]["non_vertical"])
    if full and toric:
        sets = {"toric": toric}
        if all("t" in wit[k]["rays"] for k in toric):
            for gk in graph:
                sets["toric+" + gk] = toric + [gk]  # C lies in x = 0, where t is a unit (SR xt)
        glue = {}
        for label, names in sets.items():
            Sint = [[(Fr(wit[a]["self_intersection"]) if a == b else Fr(0))
                     if "graph" in (wit[a]["kind"], wit[b]["kind"])
                     else excess(c, wit[a]["rays"], wit[b]["rays"]) for b in names] for a in names]
            assert all(Sint[i][i] == Fr(wit[a]["self_intersection"]) for i, a in enumerate(names))
            Pv = [[c.pair(wit[a]["_proj"], wit[b]["_vec"]) for b in names] for a in names]
            Mp = [[Sint[i][j] - Pv[i][j] for j in range(len(names))] for i in range(len(names))]
            xS = [Fr(wit[a]["x"]) for a in names]
            bi = c.basis_idx
            A = [[c.gram[p][i] for p in range(len(c.pairs))] + [int(wit[a]["_vec"][i]) for a in names]
                 for i in bi]
            z, _ = int_solve(A, [int(xv[i]) for i in bi])
            k = len(names)
            N = lcm_den([v for r in Pv for v in r] + xS)
            A2 = [[int(N * Pv[r][j]) for j in range(k)] + [-N * int(r == i) for i in range(k)] for r in range(k)]
            z2, _ = int_solve(A2, [int(N * v) for v in xS])
            split = {i: Fr(wit[a]["c2"]) / 2 for i, a in enumerate(names)
                     if wit[a]["kind"] == "toric" and wit[a]["base_image_codim"] == 2}
            glue[label] = {
                "witnesses": names,
                "intersection_matrix_in_Y": [[S(v) for v in r] for r in Sint],
                "remainder_gram": [[S(v) for v in r] for r in Mp],
                "remainder_gram_rank": rank(Mp),
                "vertical_part_of_x_in_L_plus_Z_witness_projections": z is not None,
                "integer_coefficient_witness_lift_exists": z2 is not None,
                "min_remainder_square_integrality_only": S(min_remainder(Mp, xS, {})),
                "min_remainder_square_zero_chirality_on_split_components": S(min_remainder(Mp, xS, split)),
                "tadpole_budget_2N0": S(2 * (chi / 24 - G2 / 2))}
        out["glue"] = glue
    cL = [(gv[i] / 3, vc2[i] / 2) for i in c.basis_idx]
    cT = [(Fr(wit[a]["G"]) / 3, Fr(wit[a]["c2"]) / 2) for a in toric]
    cG = [(Fr(wit[a]["G"]) / 3, Fr(wit[a]["c2"]) / 2) for a in graph]
    fam = {}
    for label, pairs in (("L", cL), ("L+toric", cL + cT), ("L+graph", cL + cG), ("L+toric+graph", cL + cT + cG)):
        sol = congruence(pairs)
        fam[label] = None if sol is None else {"n_mod": sol[1], "smallest_positive_n": sol[0] or sol[1]}
    nmax = 0
    while chi / 24 - Fr(nmax + 1, 3) ** 2 * G2 / 2 >= 0:
        nmax += 1
    fam["max_n_nonnegative_tadpole"] = nmax
    out["family_line_n_over_3_times_target"] = fam
    for k in wit:
        wit[k].pop("_vec")
        wit[k].pop("_proj")
    out["witnesses"] = wit
    return out


def orientation_screen():
    """18A M2: forced singular strata for both orientations on Sage 410."""
    res = {}
    for index, w2, w3 in ((410, 4, 6), (410, 6, 4), (410, 5, 6), (410, 6, 5), (410, 2, 3), (410, 3, 2)):
        _, sing = strata_screen(Model(w2, w3, index))
        res[f"{index}_{w2}_{w3}"] = sing
    return res


if __name__ == "__main__":
    which = sys.argv[1:] or [f"{a}_{b}_{c}" for a, b, c in CASES] + ["orientations"]
    path = HERE / "audit_flux.json"
    res = json.loads(path.read_text()) if path.exists() else {}
    for key in which:
        if key == "orientations":
            res[key] = orientation_screen()
            print(key, res[key], flush=True)
        else:
            index, w2, w3 = map(int, key.split("_"))
            res[key] = analyze(index, w2, w3, full=(index == 410))
            print(key, json.dumps({k: v for k, v in res[key].items()
                                   if k not in ("witnesses", "glue", "index_relations")}), flush=True)
        path.write_text(json.dumps(res, indent=1, allow_nan=False, sort_keys=True) + "\n")
