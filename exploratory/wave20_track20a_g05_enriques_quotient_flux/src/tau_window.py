"""Task 4: GUT-divisor volume on the quotient base and the coupling window.

B3 = P1 x dP2, h = class of {pt} x dP2 (h^2 = 0), k = -K_dP2 pulled back
(k^2 h = 2, k^3 = 0), S = -K_B3 = 2h + k.  The class J = a h + t k is
invariant under beta3 (h and -K_dP2 are fixed by any automorphism) and ample
for a, t > 0.  Exact rationals:
    tau_S      = 1/2 S.J^2 = 2 t^2 + 2 a t,
    tau_Sv     = tau_S / 2  = t^2 + a t        (S -> Sv is 2:1),
Curve areas on the cover: P1 fibre a, a curve C in dP2 has t (k.C) >= t.  A
curve on the quotient has area >= (cover area)/2, so the unit-stretch
condition (every quotient curve area >= c) holds when min(a, t) >= 2c.

The window alpha^-1 = tau in [24, 26] (erratum 19 normalization alpha^-1 = tau)
is reached on the ray t = 2: tau_Sv = 4 + 2a, a in [10, 11].
Erratum 10 (tau_K >= 84 c^2) is a P39 statement and is not applied here.
"""
from fractions import Fraction as Fr

from common import write_json


def tau_S(a, t):
    # S.J^2 = (2h + k)(a h + t k)^2 = (2h + k)(2 a t h k + t^2 k^2)
    #       = 2 t^2 (h k^2) + 2 a t (h k^2) = 4 t^2 + 4 a t      (h k^2 = 2)
    hk2 = 2
    SJ2 = 2 * t * t * hk2 + 2 * a * t * hk2
    return Fr(SJ2, 2)


def tau_Sv(a, t):
    return tau_S(a, t) / 2


def min_quotient_area(a, t):
    return Fr(min(a, t)) / 2


def main(c=1):
    a_min = t_min = 2 * c
    tmin = tau_Sv(Fr(a_min), Fr(t_min))
    # points on the t = 2 ray hitting the window edges and the centre
    pts = {}
    for target in (24, 25, 26):
        tt = Fr(2 * c)
        aa = (Fr(target) - tt * tt) / tt
        pts[str(target)] = {"a": str(aa), "t": str(tt), "tau_Sv": str(tau_Sv(aa, tt)),
                            "min_quotient_curve_area": str(min_quotient_area(aa, tt)),
                            "unit_stretch_ok": min_quotient_area(aa, tt) >= c}
    res = {"conventions": "tau = Vol(S) = (1/2) S.J^2 in string units; alpha^-1 = tau "
                          "(erratum 19); tau_Sv = tau_S / 2",
           "stretch_c": c,
           "tau_Sv_on_anticanonical_ray_at_min_stretch": str(tmin),
           "tau_Sv_min_bound_type": "upper bound on the unit-stretch minimum over the invariant "
                                    "cone (only the ray a h + t k was searched)",
           "window": [24, 26], "window_points": pts,
           "window_reachable_inside_invariant_kahler_cone": all(v["unit_stretch_ok"] for v in pts.values()),
           "erratum10_scope": "tau_K >= 84 c^2 is proved on the P39 triangulation only; it is "
                              "not used here and nothing here says C1 fails in general",
           "coupling_meaning": "on the quotient the 7-brane algebra is sp(2) (t2_flux.json), so "
                               "tau_Sv sets the sp(2) coupling up to an embedding-index factor; "
                               "there is no SU(5) or SM coupling to compare with the window",
           "thresholds": "not computed.  For an inner hypercharge Wilson line the KK threshold "
                         "is a twisted analytic-torsion term on Sv; 1908.01913 lines 108-112 "
                         "cite orbifold-GUT threshold work (Krippendorf:2013dqa, Raby:2009sf, "
                         "Ross:2004mi, Hebecker:2004ce, Trapletti:2006xv). Moot for the outer twist"}
    write_json("t4_tau_window.json", res)
    return res


if __name__ == "__main__":
    import json
    print(json.dumps(main(), indent=1, sort_keys=True))
