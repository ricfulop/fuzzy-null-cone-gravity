"""Two-prime smoothness certificates (run under passagemath-singular 10.8.15).

    uv run --isolated --no-project --with passagemath-singular==10.8.15 \
        python -I -B src/smooth_singular.py

Reads results/singular_systems.json (written by geometry.py) and, for each
prime in (32003, 32009), computes Groebner bases over GF(p):
  unit        -> the ideal is (1): the variety is smooth in that chart over F_p
  support_in  -> V(I) is contained in V(g) for each support polynomial g
                 (Rabinowitsch: 1 in I + (1 - TT g)); also reports dim/degree
  count       -> number of points of V(I) over the algebraic closure (radical degree)

Properness lift: each variety is projective over Z_(p); its singular locus is
closed and proper over Spec Z_(p), so smoothness of the special fibre implies
smoothness of the generic fibre over Q (and over C).
"""
import json
import os
import sys

sys.dont_write_bytecode = True
from sage.all__sagemath_singular import GF, QQ, PolynomialRing  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(os.path.dirname(HERE), "results")
PRIMES = (32003, 32009)


def run(infile="singular_systems.json", outfile="t1_smoothness_raw.json", fields=PRIMES):
    with open(os.path.join(RES, infile), "r", encoding="utf-8") as fh:
        systems = json.load(fh)
    out = {}
    for member, lst in sorted(systems.items()):
        out[member] = {}
        for p in fields:
            rows = {}
            for sysd in lst:
                names = list(sysd["vars"]) + ["TT"]
                base_field = QQ if p == 0 else GF(p)
                Rg = PolynomialRing(base_field, names=names, order="degrevlex")
                polys = [Rg(e) for e in sysd["polys"]]
                I = Rg.ideal(polys)
                gb = I.groebner_basis()
                is_unit = len(gb) == 1 and gb[0] == 1
                row = {"unit": bool(is_unit)}
                if sysd["test"] == "support_in":
                    TT = Rg.gens()[-1]
                    inside = True
                    for g in sysd["support"]:
                        J = I + Rg.ideal([1 - TT * Rg(g)])
                        gbj = J.groebner_basis()
                        if not (len(gbj) == 1 and gbj[0] == 1):
                            inside = False
                    row["support_contained"] = bool(inside)
                    if not is_unit:
                        Ir = I.radical()
                        row["dim"] = int(Ir.dimension()) - 1  # TT is a free variable
                        if row["dim"] == 0:
                            Ie = Ir.elimination_ideal([TT]) + Rg.ideal([TT])
                            row["n_points"] = int(Ie.vector_space_dimension())
                if sysd["test"] == "fibre":
                    # first poly is F; the rest of "polys" are its partials
                    fib = [Rg(e) for e in sysd["fibre"]]
                    Ifib = Rg.ideal([polys[0]] + fib)
                    gbf = Ifib.groebner_basis()
                    if len(gbf) == 1 and gbf[0] == 1:
                        row["fibre_dim"] = -1
                    else:
                        row["fibre_dim"] = int(Ifib.dimension()) - 1  # TT free
                    Ising = I + Rg.ideal(fib)
                    gbs = Ising.groebner_basis()
                    row["smooth_along_fibre"] = bool(len(gbs) == 1 and gbs[0] == 1)
                if sysd["test"] == "count":
                    if is_unit:
                        row["n_points"] = 0
                    else:
                        Ir = (I + Rg.ideal([Rg.gens()[-1]])).radical()
                        row["n_points"] = int(Ir.vector_space_dimension())
                rows[sysd["name"]] = row
            out[member][str(p)] = rows
    with open(os.path.join(RES, outfile), "w", encoding="utf-8") as fh:
        fh.write(json.dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n")
    return out


if __name__ == "__main__":
    # the local resolution model is affine (no properness lift), so it is also
    # checked over Q (field label "0")
    rr = run("resolution_systems.json", "t1_resolution_smooth_raw.json", fields=PRIMES + (0,))
    for member, by_p in rr.items():
        for p, rows in by_p.items():
            print(member, p, "non-smooth resolution charts:", [k for k, v in rows.items() if not v["unit"]])
    rn = run("nonminimal_systems.json", "t2_nonminimal_fibre_raw.json", fields=PRIMES + (0,))
    for member, by_p in rn.items():
        for p, rows in by_p.items():
            print(member, p, "fibre dims:", sorted({v["fibre_dim"] for v in rows.values()}),
                  "non-smooth along fibre:", [k for k, v in rows.items() if not v["smooth_along_fibre"]])
    r = run()
    for member, by_p in r.items():
        for p, rows in by_p.items():
            bad = [k for k, v in rows.items() if k.startswith(("R_", "B3_", "S_", "C10_", "C41_")) and not v["unit"]]
            print(member, p, "non-smooth charts:", bad)
            for k, v in rows.items():
                if k.startswith(("Higgs", "skew")) and (not v["unit"]):
                    print("  ", k, v)
