"""Why the zero-deficit rho = r candidates are NOT_BIG in their published chamber.

For each zero-generalized-deficit, weak-dP mark on a phase with nonnegative
literal margin (deduplicated by fan alias), rebuild the phase, take the
ambient-nef divisor J that contraction_cert finds (phase 1 maximizes the set of
positive walls, so J sits in the relative interior of the face of the ambient
nef cone on which J|S = 0), and report in exact arithmetic for that J:

  killed_surfaces  rays x != s with J|S_x numerically trivial
                   (J.D_j.D_x = 0 for x and every neighbour j of x);
  killed_curves    2-cones {a, b} with s not in {a, b} whose CY curve
                   D_a.D_b.X is nonzero and has J-degree 0 (curves of X
                   outside S that phi_J also contracts);
  failing_orbits   for each orbit the certificate rejects: the dimension of
                   the minimal face, the rank of the dual face of P_J, the
                   rank needed.

The zero set of walls comes from a floating LP (threshold 1e-7), so "every
ambient-nef J killing S also kills these" is Numerical; J itself and every
degree reported for it are exact.

forced_surfaces_exact / forced_curves_outside_S_exact: the subset whose curve
classes lie, exactly, in the linear span of the classes of curves in S. On a
favorable phase the toric divisors span H^{1,1}(X), so any divisor class on X
that is trivial on S is trivial on these as well: no Kaehler-cone face of X can
shrink S without shrinking them (Certified, independent of the ambient fan).

Usage: python -I contraction_probe.py RUN_DIR LEDGER       (driver; one guarded job per target)
       python -I contraction_probe.py --one LABEL RAY OUTFILE
"""

import json
import sys
from fractions import Fraction
from itertools import combinations
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from audit_rank import contraction_cert, load_phases  # noqa: E402
from toric_x import Reflexive, Ring, rank_q, solve_q, star_triangulation  # noqa: E402


def targets(run_dir):
    seen, out = set(), []
    for path in sorted(Path(run_dir).glob("phase_*.json")):
        ph = json.loads(path.read_text())
        if Fraction(ph["L_budget"]) - Fraction(ph["Q_flux"]) < 0:
            continue
        key = (ph["record"], ph["fan"]["sha256"])
        if key in seen:
            continue
        seen.add(key)
        for m in ph["marks"]:
            if m["deficit_generalized"] <= 0 and m["weak_dP_filter"]:
                out.append((ph["label"], m["ray"], m["gram_rays"]))
    return out


def probe(label, ray):
    (ph,) = list(load_phases({label}))
    P = Reflexive(ph["points"], ph["dual"])
    active = [i for i in range(1, len(P.points)) if P.face_dim[i] <= 2]
    cones, walls, _, _ = star_triangulation(P.points, ph["heights"], active, P.normals)
    ring = Ring(P.points, cones)
    wall_face_dim = {}
    for w in walls:
        common = P.tight[w[0]] & P.tight[w[1]] & P.tight[w[2]]
        wall_face_dim[w] = 4 - (rank_q([P.normals[k] for k in common]) if common else 0)
    s = ray
    nb = ring.neighbours(s)
    idx = [s] + nb
    gram_rays = [a for a in idx if any(ring.kappa(a, b, s) for b in idx)]
    cert = contraction_cert(ring, P, cones, walls, active, s, wall_face_dim, gram_rays, want_psi=True)
    out = {"label": label, "ray": s, "face_dim_s": P.face_dim[s], "status": cert["status"],
           "zero_walls": cert.get("zero_walls"), "walls": cert.get("walls")}
    if "psi" not in cert:
        return out
    psi = {r: Fraction(x) for r, x in zip(active, cert["psi"])}

    def jdd(a, b):
        sup = {a, b} | ring.link.get(frozenset((a, b)), set())
        return sum((psi[r] * ring.kappa(r, a, b) for r in sup), Fraction(0))

    pos = {r: k for k, r in enumerate(active)}

    def functional(a, b):
        """Exact numerical class of the CY curve D_a.D_b.X as a functional on toric divisors."""
        row = [Fraction(0)] * len(active)
        for r in {a, b} | ring.link.get(frozenset((a, b)), set()):
            row[pos[r]] += ring.kappa(r, a, b)
        return row

    s_rows = [functional(j, s) for j in gram_rays]
    s_rank = rank_q(s_rows)

    def forced(rows):
        """True iff every row lies in the span of S's curve classes: then every divisor
        class trivial on S is trivial on these curves too (exact, no nefness used)."""
        return rank_q(s_rows + rows) == s_rank

    killed_surfaces, forced_surfaces = [], []
    for x in active:
        if x == s:
            continue
        nbx = [x] + ring.neighbours(x)
        if all(jdd(j, x) == 0 for j in nbx):
            killed_surfaces.append(x)
            if forced([functional(j, x) for j in nbx]):
                forced_surfaces.append(x)
    killed_curves, x_curves = [], 0
    for a in active:
        for b in ring.neighbours(a):
            if b <= a or s in (a, b):
                continue
            common = P.tight[a] & P.tight[b]
            if 4 - (rank_q([P.normals[k] for k in common]) if common else 0) > 2:
                continue
            if all(ring.kappa(a, b, c) == 0 for c in {a, b} | ring.link[frozenset((a, b))]):
                continue  # D_a.D_b.X is numerically zero
            x_curves += 1
            if jdd(a, b) == 0:
                killed_curves.append([a, b])
    forced_curves = [c for c in killed_curves if forced([functional(*c)])]
    mC = {cone: solve_q([P.points[i] for i in cone], [-psi[i] for i in cone]) for cone in cones}
    fails = []
    for sigma in cert.get("not_big_examples", []):
        cs = [c for c in cones if set(sigma) <= set(c)]
        common = frozenset.intersection(*(P.tight[i] for i in sigma)) if sigma else frozenset()
        fdim = 4 - rank_q([P.normals[k] for k in common]) if common else 4
        diffs = [[x - y for x, y in zip(mC[c], mC[cs[0]])] for c in cs[1:]]
        fails.append({"sigma": sigma, "minimal_face_dim": fdim, "dual_face_rank": rank_q(diffs) if diffs else 0,
                      "needed": 4 - len(sigma)})
    same_face = [x for x in killed_surfaces if P.face_dim[s] == 2 and P.tight[x] == P.tight[s]]
    out.update({"favorable": not any(P.face_dim[i] == 2 and P.dual_interior_count(i) > 0 for i in active),
                "killed_surfaces": killed_surfaces, "killed_surfaces_in_same_2face": same_face,
                "forced_surfaces_exact": forced_surfaces, "forced_curves_outside_S_exact": len(forced_curves),
                "forced_curve_examples": forced_curves[:8],
                "x_curves_outside_S": x_curves, "killed_curves_outside_S": len(killed_curves),
                "killed_curve_examples": killed_curves[:8], "failing_orbits": fails})
    return out


def main(run_dir, ledger):
    from jobguard import job
    work = Path(run_dir) / "probe"
    work.mkdir(exist_ok=True)
    rows = []
    for label, ray, _ in targets(run_dir):
        f = work / f"{label.replace('/', '_')}_{ray}.json"
        if not f.exists():
            proc, _, _ = job(ledger, f"probe:{label}:{ray}",
                             [sys.executable, "-I", str(HERE / "contraction_probe.py"), "--one", label, str(ray), str(f)],
                             str(HERE))
            if proc.returncode != 0:
                raise SystemExit(f"probe {label} {ray} failed: {proc.stderr[-2000:]}")
        rows.append(json.loads(f.read_text()))
    (Path(run_dir) / "contraction_probe.json").write_text(json.dumps(rows, indent=1, allow_nan=False))


if __name__ == "__main__":
    if sys.argv[1] == "--one":
        res = probe(sys.argv[2], int(sys.argv[3]))
        Path(sys.argv[4]).write_text(json.dumps(res, allow_nan=False))
    else:
        main(sys.argv[1], sys.argv[2])
