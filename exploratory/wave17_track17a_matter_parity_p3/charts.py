"""Exact full chart Jacobian checks.

Chart substitution and unit-ideal test adapted from ddc1b73,
exploratory/wave16_track16a_ftheory_p39_spectrum/smoothness_check.py.
"""
import json
import sys
from math import prod
from pathlib import Path

from sage.all__sagemath_singular import GF, PolynomialRing, matrix

from geometry import BASE, CONES, MONOMIALS, section_terms

PRIMES = (32003, 1000003)


def sections(ring, base):
    return {index: sum(ring(coeff)*prod(u**exp for u, exp in zip(base, powers, strict=True))
                       for powers, coeff in terms.items())
            for index, terms in section_terms().items()}


def is_unit(ring, polys):
    basis = ring.ideal(polys).groebner_basis()
    return len(basis) == 1 and basis[0] == 1


def check_fourfold(prime):
    result = []
    ring = PolynomialRing(GF(prime), [f"u{i}" for i in range(6)], order="degrevlex")
    assert all("e0" not in c and "e1" not in c for c in CONES if "z" in c)
    pending = [c for c in CONES if "z" not in c]
    covered = []
    while pending:
        def boundary_vars(cone):
            diffs = [set(cone)-set(pre) for pre in covered]
            return sorted(set.union(set(), *(d for d in diffs if len(d) == 1)))

        # The intersection U_cone ∩ U_previous inverts the coordinates
        # cone\previous. Once U_previous is certified, a single inverted
        # coordinate is therefore forced to zero on any remaining singularity.
        cone = max(pending, key=lambda c: len(boundary_vars(c)))
        pending.remove(cone)
        gens = ring.gens()
        coordinates = dict(zip(cone, gens, strict=True))
        zero = {coordinates[n]: ring.zero() for n in boundary_vars(cone)}
        v = lambda name: coordinates.get(name, ring.one())
        w = v("f0")*v("f1")*v("f2")
        q = v("e0")*v("e1") - (w*v("a") + v("a")**2 + v("b")*v("c"))
        d = sections(ring, (w, *(v(i) for i in BASE[1:])))
        f = sum(d[i]*prod(v(n) for n in m.split()) for i, m in MONOMIALS.items())
        linear = next((x for x in gens if x not in zero and q.derivative(x).is_constant()
                       and q.derivative(x) != 0), None)
        if linear is not None:
            replacement = linear-q/q.derivative(linear)
            f = f.subs({linear: replacement})
            equations = [f, *(f.derivative(x) for x in gens if x != linear)]
        else:
            jac = matrix(ring, [[h.derivative(x) for x in gens] for h in (q, f)])
            equations = [q, f, *jac.minors(2)]
        unit = is_unit(ring, [*zero, *(f.subs(zero) if zero else f for f in equations)])
        result.append({"cone": cone, "forced_zero": boundary_vars(cone), "unit": unit})
        print(prime, len(result), cone, boundary_vars(cone), unit, flush=True)
        if not unit:
            raise RuntimeError(f"Singular or unexpected codimension on {cone} modulo {prime}")
        covered.append(cone)
    return result


def check_base(prime):
    """Reduced up/down incidence on W2∩W3, plus the graph boundary point."""
    from geometry import GRAPH, PLANE

    ring = PolynomialRing(GF(prime), ["u0", "u1", "u2"], order="degrevlex")
    variables = ring.gens()
    result = []
    for i, name in enumerate(BASE):
        base = list(variables)
        base.insert(i, ring.one())
        w, a, b, c = base
        quadric = w*a+a**2+b*c
        d = sections(ring, base)
        g33 = d[3]*d[6]**2-d[2]*d[6]*d[7]+d[1]*d[7]**2
        plane = sum(coeff*v for coeff, v in zip(PLANE, base, strict=True))
        ell = sum(coeff*v for coeff, v in zip(GRAPH, base, strict=True))
        roots = {
            "Y7": (w, quadric, g33),
            "Y8": (w, quadric, d[1]),
            "graph_boundary": (w, plane, ell),
        }
        values = {}
        for key, equations in roots.items():
            jac = matrix(ring, [[f.derivative(v) for v in variables] for f in equations])
            values[key] = is_unit(ring, [*equations, jac.det()])
        # Distinguish the odd triplets from the LQ enhancements on W2∩W3.
        for key, p in {
            "Y7_Y8_disjoint": g33,
            "Y5_Y8_disjoint": d[6]*d[8]-d[5]*d[9],
            "Y6_Y8_disjoint": d[6]*d[10]-d[7]*d[9],
        }.items():
            values[key] = is_unit(ring, [w, quadric, d[1], p])
        for key, p in {
            "Y5_Y7_disjoint": d[6]*d[8]-d[5]*d[9],
            "Y6_Y7_disjoint": d[6]*d[10]-d[7]*d[9],
        }.items():
            values[key] = is_unit(ring, [w, quadric, g33, p])
        # On top coordinates the common-root incidence can acquire extra
        # components. These dimension bounds isolate the t=f0 residual.
        e0_rank = matrix(ring, [[d[5], d[8]], [d[6], d[9]], [d[7], d[10]]])
        e1_rank = matrix(ring, [[d[1], w*d[5]], [d[2], d[6]], [d[3], d[7]]])
        bb = d[10]*d[6] - d[7]*d[9]
        aa6 = d[1]*quadric*d[9]**2 - d[5]*d[6]*d[9] + d[8]*d[6]**2
        aa7 = d[1]*quadric*d[10]**2 - d[5]*d[7]*d[10] + d[8]*d[7]**2
        bounds = {
            "singlet_x_boundary_finite": [d[8], d[9], d[10]],
            "singlet_t_boundary_finite_off_W3": [d[1], d[2], d[3]],
            "singlet_e0_boundary_finite": [quadric, *e0_rank.minors(2)],
            "singlet_e1_boundary_finite_off_residual": [quadric, *e1_rank.minors(2)],
            "singlet_f0_f1_boundary_finite_off_residual": [w, bb, aa6, aa7],
            "singlet_f2_boundary_finite_off_residual": [w, d[1], d[2]*d[7]-d[3]*d[6]],
        }
        for key, equations in bounds.items():
            values[key] = ring.ideal(equations).dimension() <= 0
        result.append({"chart": name, **values})
    return result


if __name__ == "__main__":
    base_only = "--base-only" in sys.argv
    primes = [int(arg) for arg in sys.argv[1:] if not arg.startswith("--")] or PRIMES
    for prime in primes:
        if not base_only:
            charts = check_fourfold(prime)
            Path(f"charts_{prime}.json").write_text(json.dumps(charts, indent=2, allow_nan=False)+"\n")
        base = check_base(prime)
        Path(f"base_{prime}.json").write_text(json.dumps(base, indent=2, allow_nan=False)+"\n")
        print(prime, base, flush=True)
