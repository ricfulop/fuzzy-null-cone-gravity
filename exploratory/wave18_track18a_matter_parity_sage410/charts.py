"""Full chart smoothness replay. Hypersurface adaptation of X17A 1ab4db9 smooth_subset.py."""
import argparse

from sage.all__sagemath_singular import GF, PolynomialRing

from geometry import Geometry, dump

PRIMES = (32003, 1000003)


def certify(geometry, coeff, quiet=False):
    results = []
    for prime in PRIMES:
        charts = []
        covered = []
        pending = list(enumerate(geometry.cones))
        while pending:
            def boundary(cone):
                return set().union(*(cone-c for c in covered if len(cone-c)==1))
            ids, cone = max(pending,key=lambda row:len(boundary(row[1])))
            pending.remove((ids,cone))
            names = sorted(cone)
            r = PolynomialRing(GF(prime), names, order="degrevlex")
            zero = sorted(boundary(cone))
            v = dict(zip(names,r.gens(),strict=True))
            p = geometry.polynomial(r,v,coeff)
            z = {v[n]:r.zero() for n in zero}
            polynomials = [*z, *(f.subs(z) if z else f for f in
                                  [p, *(p.derivative(t) for t in r.gens())])]
            if not quiet:
                print(prime,ids,names,zero,"started",flush=True)
            gb = r.ideal(polynomials).groebner_basis(algorithm="libsingular:slimgb")
            row = {"index":ids,"cone":names,"forced_zero":zero,"unit":list(gb)==[1]}
            if not row["unit"]:
                row["groebner_basis"] = list(map(str,gb))
            else:
                covered.append(cone)
            if not quiet:
                print(prime,ids,row["unit"],flush=True)
            charts.append(row)
        results.append({"prime":prime,"charts":charts,"passed":sum(t["unit"] for t in charts)})
        if not quiet:
            print(prime,results[-1]["passed"],len(charts),flush=True)
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("row",nargs=3,type=int)
    parser.add_argument("--seed",type=int,default=18)
    parser.add_argument("--graph",type=int)
    args = parser.parse_args()
    geom = Geometry(*args.row)
    coeff = geom.coefficients(args.seed) if args.graph is None else geom.graph_coefficients(args.graph,args.seed)
    slug = "_".join(map(str,args.row))
    if args.graph is not None:
        slug += f"_graph{args.graph}"
    dump(f"geometry_{slug}.json", geom.data(coeff))
    dump(f"charts_{slug}.json",certify(geom,coeff))
