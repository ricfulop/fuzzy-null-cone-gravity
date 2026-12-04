"""Lead spot-checks of the imported Gate 4 sub-audit headlines.

Reads Gate 4's published data (results.json at 4d63c022) through git show and
recomputes, without Gate 4's or the sub-audit's code:

* the order of the deck action on H2 and the Smith invariants of g - I via
  determinantal divisors (gcd of k x k minors), so H2 coinvariants = Z, no torsion;
* the E8 -> D8 split under the order-2 shift (0,...,0,1): 112 surviving roots, 128 projected;
* the twist arithmetic on the (3,4,4) branch: the determinant twist, the raw
  characters of the wedge^2 V* sector and the two candidate shifts +2n and -2n;
* an internal-consistency test: Gate 4's own H1(V*) characters equal the
  negatives of its H1(V) vector-like characters, i.e. Gate 4's 10 sector already
  uses "dualising negates characters"; the same rule on wedge^2 V* gives -2n.

Writes spotcheck_gate4_results.json.
"""

import json
import subprocess
from itertools import combinations
from math import gcd
from pathlib import Path

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
REPO = subprocess.run(["git", "-C", str(HERE), "rev-parse", "--show-toplevel"], capture_output=True, text=True,
                      check=True).stdout.strip()
GATE4 = "4d63c022111e30aba61ed7f966c549e4509c4330"


def gate4_results():
    out = subprocess.run(["git", "-C", REPO, "show", f"{GATE4}:exploratory/wave14_gate4_heterotic_z12_ftheory/results.json"],
                         capture_output=True, text=True, check=True).stdout
    return json.loads(out)


def determinantal_invariants(M):
    n = M.shape[0]
    D = [1]
    for k in range(1, n + 1):
        g = 0
        for rows in combinations(range(n), k):
            for cols in combinations(range(n), k):
                g = gcd(g, int(M.extract(list(rows), list(cols)).det()))
                if g == 1:
                    break
            if g == 1:
                break
        D.append(g)
    inv = []
    for k in range(1, n + 1):
        inv.append(0 if D[k] == 0 else D[k] // D[k - 1])
    return D, inv


def e8_roots():
    roots = []
    for i, j in combinations(range(8), 2):
        for si in (1, -1):
            for sj in (1, -1):
                v = [0.0] * 8
                v[i], v[j] = si, sj
                roots.append(v)
    for bits in range(256):
        signs = [(-1) ** ((bits >> k) & 1) for k in range(8)]
        if signs.count(-1) % 2 == 0:
            roots.append([0.5 * s for s in signs])
    return np.array(roots)


def main():
    d = gate4_results()
    s = d["spectrum"]
    A = sp.Matrix(s["toric_h2_action"])
    order = next(k for k in range(1, 25) if A ** k == sp.eye(8))
    D, inv = determinantal_invariants(A - sp.eye(8))
    rank = (A - sp.eye(8)).rank()

    R = e8_roots()
    shift = np.array(d["hidden"]["d8_wilson_shift_in_orthonormal_coordinates"], float)
    dots = R @ shift
    surviving = int(np.sum(np.isclose(dots, np.round(dots))))

    n1, n2 = s["branch"][0], s["branch"][1]
    ntilde = (7 * (n1 + n2)) % 12
    published_w2 = s["h1_wedge2_v_dual"]
    raw = sorted((c - 2 * ntilde) % 12 for c in published_w2)
    minus = sorted((c - 2 * ntilde) % 12 for c in raw)
    serre = sorted((-c) % 12 for c in s["h1_v_extra_characters"])

    res = {
        "audited_commit": GATE4,
        "action_order": order,
        "action_det": int(A.det()),
        "rank_g_minus_I": int(rank),
        "determinantal_divisors": [int(x) for x in D],
        "smith_invariants_from_divisors": [int(x) for x in inv],
        "smith_matches_gate4": sorted(int(x) for x in inv) == sorted(s["coinvariant_smith_diagonal"]),
        "coinvariants": "Z" if rank == 7 and D[7] == 1 else "other",
        "e8_root_count": len(R),
        "d8_surviving_roots": surviving,
        "projected_roots": len(R) - surviving,
        "twist": {
            "branch": s["branch"], "ntilde_from_5n_plus_n1_plus_n2_eq_0": ntilde,
            "su5_condition_holds": (5 * ntilde + n1 + n2) % 12 == 0,
            "gate4_determinant_twist": s["determinant_twist"],
            "gate4_published_wedge2_dual_with_plus2": published_w2,
            "raw_characters_before_twist": raw,
            "with_minus2": minus,
            "gate4_h1_v_dual": s["h1_v_dual"],
            "negated_h1_v_extra": serre,
            "gate4_ten_sector_uses_dual_negates_rule": serre == sorted(s["h1_v_dual"]),
        },
        "lead_position_on_twist": "-2 ntilde: V = V_u (x) chi(ntilde) with the SU(5) condition fixing ntilde; "
                                  "dualising negates characters (as Gate 4's own 10 sector does), and wedge^2 doubles, "
                                  "so wedge^2 V* carries chi(-2 ntilde). The sign of det V_u (n1 + n2) is taken from the "
                                  "sub-audit's defining-sequence computation and not recomputed here.",
    }
    (HERE / "spotcheck_gate4_results.json").write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
