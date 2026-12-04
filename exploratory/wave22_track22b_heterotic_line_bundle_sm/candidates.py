"""Frozen Track 22B candidate list (Task 0), transcribed before any spectrum was computed.

Selection rule (stated before looking at any spectrum):
  (i)  the Buchbinder-Constantin-Lukas B-L model, arXiv:1404.2767, at its Abelian locus V0
       (Eq. 4.20/5.5) and at its S(U(4) x U(1)) monad locus (Eqs. 4.6-4.9, 5.10-5.13);
  (ii) every model listed in arXiv:1106.4804v2, Appendix A, under "CICY 7862" with symmetry
       "Z2 x Z2" (page 15): the quotient on which (i) lives.  Ten models, named m1..m10 in the
       order printed (row by row, left then right).
Each line bundle is O_X(k^1, k^2, k^3, k^4) on the tetraquadric [P1 P1 P1 P1 | 2 2 2 2].
Provenance of the transcription: alphaXiv text extraction of the arXiv PDFs (1106.4804v2 p.15,
1404.2767v2 pp.10, 12, 14-16), read on 2026-12-03/04.
Pre-look transcription checks (no cohomology): every row sums to zero (c1 = 0), every line
bundle lies in D4 (even total degree, i.e. admits a Z2 x Z2 equivariant structure), and m2
equals the BCL V0 after swapping the second and fourth P1 factors (an automorphism of X that
commutes with Gamma).
"""
from __future__ import annotations

import json
import os
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))

CICY = {"number": 7862, "ambient": ["P1", "P1", "P1", "P1"], "configuration": [[2], [2], [2], [2]],
        "gamma": "Z2 x Z2", "gamma_generators": "g1 = diag(1,-1), g2 = [[0,1],[1,0]] on every P1"}

AGLP_7862_Z2Z2 = {
    "m1": [(1, -3, 0, 2), (0, 1, 0, -1), (0, 1, 0, -1), (0, 0, -1, 1), (-1, 1, 1, -1)],
    "m2": [(1, -1, -1, 1), (1, -2, 0, 1), (0, 0, -1, 1), (-1, 2, 2, -3), (-1, 1, 0, 0)],
    "m3": [(1, -1, -1, 1), (1, -1, -1, 1), (0, 1, 2, -3), (-1, 1, -1, 1), (-1, 0, 1, 0)],
    "m4": [(1, 0, -2, -1), (1, -2, 1, 2), (0, 0, 1, -1), (-1, 1, 0, 0), (-1, 1, 0, 0)],
    "m5": [(1, 0, -2, -1), (1, -2, 2, 1), (0, 0, 1, -1), (-1, 1, 0, 0), (-1, 1, -1, 1)],
    "m6": [(1, 0, -2, 1), (1, -2, 0, 1), (0, 1, 1, -2), (-1, 1, 1, -1), (-1, 0, 0, 1)],
    "m7": [(1, 0, -2, 1), (1, -2, 1, 0), (0, 1, 1, -2), (-1, 1, 0, 0), (-1, 0, 0, 1)],
    "m8": [(1, 0, -1, 0), (1, -3, 2, 0), (0, 1, 0, -1), (0, 1, 0, -1), (-2, 1, -1, 2)],
    "m9": [(1, 0, -3, 0), (1, -2, 3, 0), (0, 0, 1, -1), (0, 0, 1, -1), (-2, 2, -2, 2)],
    "m10": [(1, 0, -1, 0), (1, -1, 2, -2), (1, -2, 1, 0), (0, 1, -1, 0), (-3, 2, -1, 2)],
}

# BCL Abelian locus, Eq. (4.20) / (5.5): L1..L5, all with the trivial equivariant structure (0,0).
BCL_V0 = [(-1, 0, 0, 1), (-1, -3, 2, 2), (0, 1, -1, 0), (1, 1, 0, -2), (1, 1, -1, -1)]
BCL_V0_PUBLISHED_TWIST = [(0, 0)] * 5
BCL_PUBLISHED_WILSON = {"W2": (0, 1), "W3": (0, 0)}            # Eq. (5.8)

# BCL S(U(4) x U(1)) locus: V = U + L, L = O(1,1,-1,-1), 0 -> U -> B -> C -> 0  (Eqs. 4.6-4.8),
# with the equivariant structures of Eqs. (5.10)-(5.12).
BCL_L = (1, 1, -1, -1)
BCL_B = [((-1, 0, 0, 1), (0, 0)), ((-1, -1, 2, 2), (1, 0)), ((-1, -1, 2, 2), (0, 0)),
         ((0, 1, -1, 0), (0, 0)), ((1, 1, 0, 0), (1, 0)), ((1, 1, 0, 0), (0, 0))]
BCL_C = [((-1, 1, 2, 2), (1, 0)), ((1, 1, 0, 2), (1, 0))]
# Monad map pattern, Eq. (4.9): rows = C summands, columns = B summands, entries = multidegree or None.
BCL_F_PATTERN = [[(0, 1, 2, 1), (0, 2, 0, 0), (0, 2, 0, 0), None, None, None],
                 [(2, 1, 0, 1), None, None, (1, 0, 1, 2), (0, 0, 0, 2), (0, 0, 0, 2)]]
# Abelian-locus condition, Eq. (4.18): f_(0,1,2,1) = f_(2,1,0,1) = f_(1,0,1,2) = 0.


def swap24(k):
    return (k[0], k[3], k[2], k[1])


def transcription_checks():
    out = {}
    models = dict(AGLP_7862_Z2Z2)
    models["bcl_v0"] = BCL_V0
    for name, ks in models.items():
        c1 = tuple(sum(k[i] for k in ks) for i in range(4))
        d4 = all(sum(k) % 2 == 0 for k in ks)
        out[name] = {"c1_zero": c1 == (0, 0, 0, 0), "all_in_D4": d4, "n_line_bundles": len(ks)}
    m2s = sorted(swap24(k) for k in AGLP_7862_Z2Z2["m2"])
    out["m2_equals_bcl_v0_after_swap24"] = (m2s == sorted(BCL_V0))
    # monad pattern degrees: gamma_c - beta_b
    pat_ok = True
    for r, (gc, _) in enumerate(BCL_C):
        for c, (bb, _) in enumerate(BCL_B):
            deg = tuple(g - b for g, b in zip(gc, bb))
            expected = BCL_F_PATTERN[r][c]
            if expected is None:
                pat_ok = pat_ok and any(x < 0 for x in deg)
            else:
                pat_ok = pat_ok and deg == expected
    out["monad_pattern_matches_degrees"] = pat_ok
    cb = tuple(sum(b[0][i] for b in BCL_B) - sum(c[0][i] for c in BCL_C) for i in range(4))
    out["c1_U_plus_c1_L_zero"] = all(x + y == 0 for x, y in zip(cb, BCL_L))
    return out


def frozen_json():
    return {
        "rule": ("(i) BCL B-L model arXiv:1404.2767 (Abelian locus V0 and S(U(4)xU(1)) monad locus); "
                 "(ii) every model of arXiv:1106.4804v2 App. A listed under CICY 7862 with Z2 x Z2."),
        "cicy": CICY,
        "aglp_models": {k: [list(x) for x in v] for k, v in AGLP_7862_Z2Z2.items()},
        "bcl": {
            "v0": [list(x) for x in BCL_V0],
            "v0_published_twist": [list(x) for x in BCL_V0_PUBLISHED_TWIST],
            "published_wilson": {k: list(v) for k, v in BCL_PUBLISHED_WILSON.items()},
            "monad": {"L": list(BCL_L),
                      "B": [{"k": list(k), "rep": list(r)} for k, r in BCL_B],
                      "C": [{"k": list(k), "rep": list(r)} for k, r in BCL_C],
                      "f_pattern": [[list(e) if e else None for e in row] for row in BCL_F_PATTERN]},
        },
        "transcription_checks": transcription_checks(),
    }


if __name__ == "__main__":
    data = frozen_json()
    path = os.path.join(HERE, "candidates_frozen.json")
    with open(path, "w") as fh:
        json.dump(data, fh, indent=1, sort_keys=True, allow_nan=False)
    print(json.dumps(data["transcription_checks"], sort_keys=True))
