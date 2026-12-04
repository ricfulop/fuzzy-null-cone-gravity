"""Row (3, 1, 5, 1): intersection ring, unique flux and surface pairings (passagemath-singular).

Writes geometry43.json (strict JSON; rationals as strings, integers as ints):
  * chi(Y), c2^2, Todd check 3 c2^2 - chi = 1440;
  * the 21 x 21 Gram matrix of the products of (H, x, y, e1, f1, f2) on Y;
  * pairing vectors of c2, of the unique flux G and of every matter surface;
  * the flux in the (3.19) basis of arXiv:1807.01320: the corrected vector
    (1/24, 1/3, -1/24, -2/3, 1/24, 0), the printed vector, and the kernel of the
    (3.19) basis on this row;
  * for every surface in SURFACES: pushforward class, pairing vector with the
    21 products, S.S from c2(N_{S/Y}), c2.S, G.S, chi_top(S), K_S^2.
Surfaces are entered as complete intersections V(g1, ..., g4) in X whose
generator classes are listed; residual ("other sheet") surfaces are entered
as a difference of such classes.  The membership S in Y, irreducibility and
smoothness are certified separately on explicit members (members43.py,
surfaces43.py).
"""
import json
import sys
from pathlib import Path

from sage.all__sagemath_singular import QQ, ZZ, matrix, vector

from chow43 import Row43, chern_parts
from paper_data import MATTER, TABLE_A1, TARGET, EXOTICS, d_u1, flux_basis, parse
from toric43 import DEGREES

HERE = Path(__file__).resolve().parent
ROW = (3, 1, 5, 1)
CORRECTED_FLUX = ("1/24", "1/3", "-1/24", "-2/3", "1/24", "0")   # X17A erratum (18)
PRINTED_FLUX = ("0", "-5/12", "-1/12", "-2/3", "1/12", "-1/2")    # Table 3.2 as printed


def classes(g):
    v = g.v
    H = g.H
    return {"H": H, "X": v["x"], "T": v["t"], "Yd": v["y"], "S": v["s"], "E0": v["e0"],
            "E1": v["e1"], "F0": v["f0"], "F1": v["f1"], "F2": v["f2"], "Z": v["z"],
            "Q": g.Q, "P": g.P}


def surfaces(c):
    """name -> (list of CI generator-class lists, note).  Generators match
    surfaces43.SPECS term by term; every surface is certified there over QQ as a
    smooth complete intersection contained in Y."""
    H, X, T, Yd, S = c["H"], c["X"], c["T"], c["Yd"], c["S"]
    E0, E1, F0, F1, F2, Q, P = c["E0"], c["E1"], c["F0"], c["F1"], c["F2"], c["Q"], c["P"]
    return {
        # x-bisection graph over p0 (tuning T_x): y f1 f2 = l s, other sheet d8 y = m f0 s
        "C_x": ([[Q, H, X, Yd + F1 + F2]], "graph y f1 f2 = l s over p0 (X17A's C)"),
        "C_x_sheet2": ([[Q, H, X, Yd]], "other sheet d8 y = m f0 s over p0"),
        # t-bisection graph over pt (tuning T_t)
        "C_t": ([[Q, H, T, Yd]], "graph y = lam f0 s over pt"),
        "C_t_sheet2": ([[Q, H, T, Yd + 3 * H]], "other sheet d1 y + (lam d1 + d2) f0 s = 0 over pt"),
        # s-bisection graph over ps (tuning T_s)
        "C_s": ([[Q, H, S, E0 + X]], "graph e0 x = mu z f2 t over ps"),
        "C_s_sheet2": ([[Q, H, S, 3 * H + X]], "other sheet d1 x = mu d8 e1 f2 t over ps"),
        # y-bisection graph over py (tuning T_y, l' = d10)
        "C_y": ([[Q, H, Yd, E0 + F0 + F1 + X]], "graph e0 f0 f1 x = d10 z t over py"),
        "C_y_sheet2": ([[Q, H, Yd, 3 * H + X]], "other sheet d3 x = e1 f2 t over py"),
        # fibral surfaces over the rational line {L1 = L2 = 0} of the cubic surface W2
        "E1_line": ([[E1, H, H, P]], "E1 restricted over a line of the cubic surface W2"),
        "E0_line": ([[E0, H, H, P]], "E0 restricted over a line of the cubic surface W2"),
        # split single-weight 3_2 matter surfaces over g32 = d6 d10 - d7 d9 on W3
        "S32_xline": ([[Q, F1, 4 * H + X, 4 * H + X]], "{f1 = 0, d6 x + d9 e1 f2 t = d7 x + d10 e1 f2 t = 0}"),
        "S32_yline": ([[Q, F1, 4 * H + Yd, H + Yd]], "{f1 = 0, d6 y + d7 f0 s = d9 y + d10 f0 s = 0}"),
        # section surfaces inside fibral divisors over the line l of W2 (members e1s, e0y)
        "E1s_section": ([[E1, H, H, S]], "{e1 = 0, s = 0} over l; needs d1 = d5 = 0 on l"),
        "E1s_residual": ([[E1, H, H, E0 + F0 + F1 + X + 3 * H + Yd]],
                         "residual e0 f0 f1 x (d2 y + d3 f0 s) + z t (d6 y + d7 f0 s) = 0 over l"),
        "E0y_section": ([[E0, H, H, Yd]], "{e0 = 0, y = 0} over l; needs d7 = d10 = 0 on l"),
        "E0y_residual": ([[E0, H, H, X + 3 * H + F1 + F2 + Yd]],
                         "residual x (d5 f1 f2 y + d6 s) + e1 f2 t (d8 f1 f2 y + d9 s) = 0 over l"),
    }


# (S, S', h1, h2 classes): [S] + [S'] = Q P h1 h2 (certified as ideals in surfaces43.py)
SPLIT_CLASSES = {
    "C_x+C_x_sheet2": ("H", "X"), "C_t+C_t_sheet2": ("H", "T"), "C_s+C_s_sheet2": ("H", "S"),
    "C_y+C_y_sheet2": ("H", "Yd"), "E1_line+E0_line": ("H", "H"),
}
# [S] + [S'] = [whole fibral surface over l] (certified as ideals in surfaces43.py)
SUM_IDENTITIES = {"E1s_section+E1s_residual": "E1_line", "E0y_section+E0y_residual": "E0_line"}


def normalize(spec):
    """spec: list of gens-lists (each a CI with coefficient 1) or (sign, gens) pairs."""
    out = []
    for item in spec:
        if isinstance(item, tuple):
            out.append(item)
        else:
            out.append((1, item))
    return out


def main():
    out = compute(Row43())
    (HERE / "geometry43.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
    print(json.dumps({k: out[k] for k in ("chi", "c2_squared", "todd_check", "rank_L_sage", "smith_sage",
                                          "G_squared", "N_D3", "x_squared", "flux_conditions_rank",
                                          "flux_kernel_beyond_L", "basis_3_19_rank",
                                          "corrected_flux_reproduces_G", "printed_flux_reproduces_G")}))


def compute(g, verbose=True):
    """All row-43 lattice, flux and surface data for the Row43 instance g (any phase)."""
    ch = g.ch
    c = classes(g)
    H = g.H
    cY = g.cY
    chi = g.onY(cY[4])
    c2 = cY[2]
    c2sq = g.onY(ch.mul(c2, c2))
    gram = matrix(QQ, [g.vec(p) for p in g.prods])
    rank = gram.rank()
    D, U, V = gram.change_ring(ZZ).smith_form()
    smith = [int(D[i, i]) for i in range(rank)]
    sym = {"K": 4 * H, "S7": 5 * H, "S9": 1 * H, "W2": 3 * H, "W3": 1 * H,
           "E1": c["E1"], "F1": c["F1"], "F2": c["F2"], "F0": c["F0"], "X": c["X"], "Y": c["Yd"]}
    surf = {k: ch.nf(parse(e, sym)) for k, e in TABLE_A1.items()}
    a_cls = DEGREES[1] * H + c["E0"] + 2 * c["X"]
    c_cls = DEGREES[7] * H + c["X"] + c["T"]
    surf["1p_literal"] = surf["1p"]
    surf["1p"] = ch.nf(a_cls * c_cls - c["Yd"] * a_cls - c["S"] * c_cls - c["T"] * c["F0"])
    # unique flux
    cond_names = list(g.basis_names)
    cond = [ch.mul(H, g.basis[d]) for d in cond_names]
    rows_ = [g.vec(cc) for cc in cond] + [g.vec(surf[m]) for m in MATTER]
    rhs = [0] * len(cond) + [TARGET[m] for m in MATTER]
    A = matrix(QQ, rows_)
    sol = A.solve_right(vector(QQ, rhs))
    kernel_extra = A.right_kernel().dimension() - gram.right_kernel().dimension()
    G = ch.nf(sum(s * p for s, p in zip(sol, g.prods)))
    gG = g.vec(G)
    idx = {m: g.onY(ch.mul(G, surf[m])) for m in MATTER}
    assert idx == {m: TARGET[m] for m in MATTER}
    assert all(g.onY(ch.mul(G, cc)) == 0 for cc in cond)
    G2 = g.onY(ch.mul(G, G))
    # (3.19) basis
    gcls = {"g32": (5 + 1 - 1) * H, "g34": (12 + 1 - 5) * H}
    basis319 = flux_basis(sym, surf, gcls, lambda a, b: QQ(a) / QQ(b)) + [
        ch.mul(d_u1(sym, lambda a, b: QQ(a) / QQ(b)), H)]
    B = matrix(QQ, [g.vec(b) for b in basis319])
    rank319 = B.rank()
    kernel319 = [[str(t) for t in k] for k in B.left_kernel().basis()]
    corrected = vector(QQ, [QQ(s) for s in CORRECTED_FLUX])
    printed = vector(QQ, [QQ(s) for s in PRINTED_FLUX])
    corr_vec = corrected * B
    print_vec = printed * B
    corrected_ok = list(corr_vec) == gG
    printed_ok = list(print_vec) == gG
    Gp = ch.nf(sum(QQ(s) * b for s, b in zip(printed, basis319)))
    printed_idx = {m: str(g.onY(ch.mul(Gp, surf[m]))) for m in MATTER}
    printed_transversal = [str(g.onY(ch.mul(Gp, cc))) for cc in cond]
    # c2 and x
    vc2 = g.vec(c2)
    x = G + c2 / 2
    vx = g.vec(x)
    x2 = g.onY(ch.mul(x, x))
    # zero-exotic family line
    T = matrix(QQ, [g.vec(cc) for cc in cond])
    E = matrix(QQ, [g.vec(surf[m]) for m in EXOTICS])
    zero_exotic = T.stack(E).right_kernel().dimension() - gram.right_kernel().dimension()
    out = {"row": list(ROW), "chi": int(chi), "c2_squared": int(c2sq), "todd_check": int(3 * c2sq - chi),
           "product_names": ["%s*%s" % p for p in g.product_names],
           "gram": [[int(a) for a in r] for r in gram.rows()], "rank_L_sage": int(rank),
           "smith_sage": smith,
           "c2_pairings": [str(a) for a in vc2], "G_pairings": [str(a) for a in gG],
           "G_coefficients": [str(a) for a in sol], "x_pairings": [str(a) for a in vx],
           "G_squared": str(G2), "x_squared": str(x2), "N_D3": str(chi / 24 - G2 / 2),
           "flux_conditions_rank": int(A.rank()), "flux_kernel_beyond_L": int(kernel_extra),
           "zero_exotic_dimension": int(zero_exotic),
           "matter_pairings": {m: [str(a) for a in g.vec(surf[m])] for m in
                               list(MATTER) + ["1p_literal"]},
           "indices": {m: str(v) for m, v in idx.items()},
           "basis_3_19_rank": int(rank319), "basis_3_19_kernel": kernel319,
           "corrected_flux_3_19": list(CORRECTED_FLUX), "corrected_flux_reproduces_G": bool(corrected_ok),
           "printed_flux_3_19": list(PRINTED_FLUX), "printed_flux_reproduces_G": bool(printed_ok),
           "printed_flux_indices": printed_idx, "printed_flux_G_H_D": printed_transversal,
           "c2Y_monomials": str(c2)}
    # intersection ring of Y on the divisor basis (H, x, y, e1, f1, f2): all quartic numbers
    from itertools import combinations_with_replacement
    names = list(g.basis_names)
    out["quartic_intersections"] = {
        "*".join(q): int(g.onY(ch.mul(*[g.basis[n] for n in q])))
        for q in combinations_with_replacement(names, 4)}
    out["stanley_reisner"] = [list(s) for s in ch.sr]
    out["c2_coefficients"] = [str(a) for a in gram.solve_right(vector(QQ, vc2))]
    # surfaces
    res = {}
    for name, (spec, note) in surfaces(c).items():
        terms = normalize(spec)
        cls = ch.R.zero()
        for sgn, gens in terms:
            cls += sgn * ch.mul(*gens)
        cls = ch.nf(cls)
        rec = {"note": note, "terms": [[sgn, len(gens)] for sgn, gens in terms]}
        rec["pairings"] = [str(a) for a in g.svec(cls)]
        rec["c2_S"] = str(ch.integrate(ch.mul(cls, c2)))
        rec["G_S"] = str(ch.integrate(ch.mul(cls, G)))
        rec["x_S"] = str(ch.integrate(ch.mul(cls, x)))
        if len(terms) == 1:
            gens = terms[0][1]
            nY = chern_parts(ch, gens, [g.Q, g.P], 2)
            rec["S_S"] = str(ch.integrate(ch.mul(cls, nY[2])))
            tS = chern_parts(ch, g.divisors, gens, 2)
            rec["chi_top"] = str(ch.integrate(ch.mul(cls, tS[2])))
            rec["K_S_squared"] = str(ch.integrate(ch.mul(cls, tS[1], tS[1])))
        res[name] = rec
        res[name]["_cls"] = cls
        if verbose:
            print(name, json.dumps({k: v for k, v in rec.items() if k != "_cls"}), flush=True)
    split_ok = {}
    for key, (h1, h2) in SPLIT_CLASSES.items():
        s1, s2 = key.split("+")
        split_ok[key] = bool(ch.nf(res[s1]["_cls"] + res[s2]["_cls"]
                                   - ch.mul(g.Q, g.P, c[h1], c[h2])) == 0)
    for key, whole in SUM_IDENTITIES.items():
        s1, s2 = key.split("+")
        split_ok[key] = bool(ch.nf(res[s1]["_cls"] + res[s2]["_cls"] - res[whole]["_cls"]) == 0)
    for rec in res.values():
        rec.pop("_cls")
    out["surfaces"] = res
    out["split_class_identities"] = split_ok
    assert all(split_ok.values()), split_ok
    return out


if __name__ == "__main__":
    main()
