"""Known-answer controls for the independent engine.

* quintic in P^4: h11=1, h21=101, kappa_HHH=5, c2.H=50;
* the degree-18 hypersurface in resolved P(1,1,1,6,9): h11=2, h21=272; the
  exceptional P^2 has S^3 = 9, chi(O)=1, restriction rank 1, and contracts to a
  point (C^3/Z_3), so the exact contraction LP must certify it;
* the generic toric fibre class there has restriction rank 1 but is not a
  point contraction candidate (S^3 = 0), so it must fail the weak-dP filter.
"""

from fractions import Fraction

from audit_rank import audit_phase

QUINTIC = [(0, 0, 0, 0), (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (-1, -1, -1, -1)]
P11169 = [(0, 0, 0, 0), (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1),
          (-1, -1, -6, -9), (0, 0, -2, -3),
          (0, 0, -1, -2), (0, 0, -1, -1), (0, 0, 0, -1)]  # last three: facet interiors


def _phase(points, heights, h11, h21, label):
    return {"slot": "CTRL", "record": label, "phase": "control", "label": f"{label}/control",
            "h11": h11, "h21": h21, "points": points, "heights": heights, "dual": None,
            "op": list(range(1, len(heights))), "so8": None, "o7": None, "o3_given": None,
            "M": [0] * h21, "K": [0] * h21}


def run():
    quintic = audit_phase(_phase(QUINTIC, [Fraction(0)] * 6, 1, 101, "quintic"))
    p11169 = audit_phase(_phase(P11169, [Fraction(x) for x in (0, 0, 0, 0, 0, 0, -1)], 2, 272, "P11169"))
    return {"quintic": quintic, "P11169": p11169}


if __name__ == "__main__":
    import json
    import sys
    res = run()
    for name, ph in res.items():
        print(name, ph["hodge_recomputed"], ph["fan"], ph["nonintegral_rays"], ph["chi_vs_braun_mismatch"])
        for m in ph["marks"]:
            print("  ", {k: m[k] for k in ("ray", "braun", "S3", "c2S", "chi_O", "rank", "inertia",
                                          "weak_dP_filter", "contraction", "gram")})
    if len(sys.argv) > 1:
        with open(sys.argv[1], "w") as handle:
            json.dump(res, handle, allow_nan=False, separators=(",", ":"))
