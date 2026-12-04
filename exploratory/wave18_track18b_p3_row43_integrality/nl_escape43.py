"""Can a flux component outside L rescue row 43 on the obstruction member? (pure Python, exact).

On the explicit member e1s the surface S = E1s_section is algebraic and its
class is NOT in L (x) Q: S = pi(S) + S_perp with S_perp^2 = 88/9 (analysis43).
S_perp is orthogonal to L, hence to every matter surface of Table A.1, to
every H.D and to c2(Y) (c2 is a restricted ambient class, so c2 lies in L (x) Q).
A flux G' = G + a S_perp (a rational) therefore keeps all chiral indices,
transversality, massless hypercharge and F-theory-limit primitivity, and it is
of Hodge type (2,2) on this member.  We test the two necessary conditions
for x' = G' + c2/2 to be integral:
  (i)  x'.S = x.S + a S_perp^2 is an integer;
  (ii) N_D3' = chi/24 - G'^2/2 is a nonnegative integer
       (G.S_perp = 0, so G'^2 = G^2 + a^2 S_perp^2; integrality of N_D3 follows
       from the Wu identity x'^2 = x'.c2 mod 2 and 3 c2^2 - chi = 1440).
(i) forces a = (n - x.S) / S_perp^2 for an integer n; we scan every n whose
a satisfies N_D3' >= 0.  For each survivor we report G'.S, which counts the
chiral index of the extra matter localised on the line l over which S is
swept (inference: S is a split fibre component of E1 over l).
Writes nl_escape43.json.
"""
import json
from fractions import Fraction as Fr
from math import ceil, floor, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def scan(xS, gS, perp2, G2, chi):
    """All a in Q with x'.S in Z and N_D3' a nonnegative integer."""
    amax2 = (Fr(chi, 12) - G2) / perp2                     # a^2 <= amax2 from N_D3' >= 0
    # |n - x.S| = |a| perp2 <= B with B^2 = perp2^2 amax2; integer over-estimate of B
    bound = isqrt(ceil(perp2 * perp2 * amax2)) + 1
    out = []
    for n in range(floor(xS) - bound, ceil(xS) + bound + 1):
        a = (n - xS) / perp2
        if a * a > amax2:
            continue
        nd3 = Fr(chi, 24) - (G2 + a * a * perp2) / 2
        if nd3.denominator == 1 and nd3 >= 0:
            out.append({"a": str(a), "x_S": str(xS + a * perp2), "N_D3": str(nd3),
                        "G_S": str(gS + a * perp2)})
    return out


def main():
    ana = json.loads((HERE / "analysis43.json").read_text())["row43_six_dim"]
    geo = json.loads((HERE / "geometry43.json").read_text())
    s = ana["surfaces"]["E1s_section"]
    gs = geo["surfaces"]["E1s_section"]
    xS, perp2, gS = Fr(s["x_S"]), Fr(s["perp_squared"]), Fr(gs["G_S"])
    G2, chi = Fr(geo["G_squared"]), geo["chi"]
    assert perp2 == Fr(s["S_S"]) - Fr(s["pi_squared"]) > 0
    survivors = scan(xS, gS, perp2, G2, chi)
    a0 = -gS / perp2                                        # zero chirality on l
    nd3_a0 = Fr(chi, 24) - (G2 + a0 * a0 * perp2) / 2
    out = {"surface": "E1s_section", "member": "e1s", "S_perp_squared": str(perp2),
           "x_S": str(xS), "G_S": str(gS), "G_squared": str(G2), "chi": chi,
           "a_bound_squared": str((Fr(chi, 12) - G2) / perp2),
           "survivors": survivors, "n_survivors": len(survivors),
           "zero_chirality_on_line": {"a": str(a0), "x_S": str(xS + a0 * perp2),
                                      "N_D3": str(nd3_a0),
                                      "passes_necessary_conditions": bool(
                                          (xS + a0 * perp2).denominator == 1 and nd3_a0.denominator == 1)},
           "exact_mssm_escape_along_S_perp": any(Fr(v["G_S"]) == 0 for v in survivors)}
    (HERE / "nl_escape43.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
