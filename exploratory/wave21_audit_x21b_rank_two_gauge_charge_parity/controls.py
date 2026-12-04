"""Positive controls for the Probe 6 vertical screen (auditor's computation).

Every tested row fails the screen at some prime, most of them at p = 2.  These controls test
that the failures are not artefacts of the machinery:
  1. Wu parity on M: every integral class x satisfies x.x = x.c2 mod 2 on a spin eightfold
     (w4 = c2 mod 2 on a Calabi-Yau fourfold).  x.x mod 2 is additive on M, so checking each
     M basis vector checks all of M, and checks the parity of the computed c2.
  2. Planted flux: for an integral lambda in M, set the row targets to the values that lambda
     produces; the screen must then report a vertical integral candidate.
  3. Method agreement: the exact lifting search (used when a residue box is too large to
     enumerate) must give the same per-prime existence as full enumeration on every system
     here, real and planted.
Usage: python3 controls.py [--ks410]   (P^3 about 2 s; adding Sage 410 T2 a few minutes)
"""
import json
import os
import sys
from fractions import Fraction as Fr

from chow import P3
from probe6 import FluxLattice, int_affine_solutions, ks410_analysis, vertical_screen

HERE = os.path.dirname(os.path.abspath(__file__))


def wu_on_basis(L):
    c2m = L.mcoords(L.c2)
    bad = []
    for i in range(L.r):
        xx = L.GM[i][i]
        xc = sum(Fr(L.GM[i][j]) * c2m[j] for j in range(L.r))
        assert xc.denominator == 1
        if (xx + int(xc)) % 2:
            bad.append(i)
    return {"basis_size": L.r, "violations": len(bad)}


def agreement(L, sol):
    """Per-prime existence by enumeration versus by lifting (enum_limit = 0 forces lifting)."""
    a = vertical_screen(L, sol)
    b = vertical_screen(L, sol, enum_limit=0)
    ea = {p: (v["passing"] > 0) if v.get("passing") is not None else v.get("exists") for p, v in a["local"].items()}
    eb = {p: v.get("exists") for p, v in b["local"].items()}
    return {"primes": sorted(ea), "enumeration": ea, "lifting": eb, "agree": ea == eb,
            "overall": [a["vertical_integral_candidate_exists"], b["vertical_integral_candidate_exists"]]}


def planted(L, branch, lam):
    rows = L.constraint_rows(branch)
    A = [r[1] for r in rows]
    AG = [[sum(Fr(a[k]) * L.GM[k][j] for k in range(L.r)) for j in range(L.r)] for a in A]
    g = [sum(AG[i][j] * lam[j] for j in range(L.r)) for i in range(len(A))]
    dual = int_affine_solutions(A, g)
    sol = (A, g, dual, None)
    scr = vertical_screen(L, sol)
    return {"branch": branch, "lambda": lam, "dual_found": dual is not None,
            "vertical_integral_candidate_exists": scr["vertical_integral_candidate_exists"],
            "family_rank": scr["family_rank"], "lifting_agreement": agreement(L, sol)}


def main(ks=False):
    out = {}
    L = FluxLattice(P3(), {"H": 3}, {"H": 3}, {"H": 2}, {})
    lam = [0] * L.r
    lam[0], lam[-1] = 1, -2
    L.analyse("massless")
    out["P3"] = {"wu": wu_on_basis(L), "planted_massless": planted(L, "massless", lam),
                 "lifting_agreement_massless": agreement(L, L._last)}
    if ks:
        L2, res = ks410_analysis(0, os.path.join(HERE, "ks410_rows.json"))
        lam2 = [0] * L2.r
        lam2[1], lam2[7], lam2[-1] = 1, -1, 3
        out["KS410"] = {"wu": wu_on_basis(L2), "planted_massless": planted(L2, "massless", lam2),
                        "planted_massive": planted(L2, "massive", lam2),
                        "lifting_agreement_massless": agreement(L2, res["massless"]["_sol"]),
                        "lifting_agreement_massive": agreement(L2, res["massive"]["_sol"])}
    return out


if __name__ == "__main__":
    ks = "--ks410" in sys.argv
    r = main(ks)
    if ks:
        with open(os.path.join(HERE, "controls.json"), "w") as fh:
            json.dump(r, fh, indent=1, allow_nan=False)
    print(json.dumps(r, indent=1))
