"""Wave 25 lane C1, stage P4: explicit global base for the dP2 split-Higgs witness.

Construction (non-toric): B1 = Bl_p P^3 with exceptional plane E_p; Gamma a plane nodal cubic
with its node at p, so its strict transform Gamma~ is a smooth rational curve meeting E_p in
two points (the two branch tangents). B = Bl_{Gamma~} B1, exceptional divisor G (ruled over
Gamma~). GUT divisor S = pi^* E_p = Bl_2 P^2 = dP2, rigid, normal bundle -h.
The exceptional curves E1, E2 of S are fibres of the irreducible ruled surface G, so they are
algebraically equivalent in B: c = E1 - E2 lies in ker(iota_*).
Pic(B) basis (H, S, G); restrictions to S: H -> 0, S -> -h, G -> E1 + E2.
Triple intersections (exact): H^3 = 1, S^3 = 1, G^3 = -deg N = -6 (deg N = -K_B1.Gamma~ + 2g - 2,
-K_B1.Gamma~ = 4*3 - 2*2 = 8, g = 0), S G^2 = (E1 + E2)^2 = -2, H G^2 = -3 (plane meets Gamma
in 3 points), all mixed terms containing H with S, and H^2 G, S^2 G, vanish.
Choice L = Kbar - H, so b2 has class H, disjoint from S (flat, option A), gamma4 = 2(H - S).
"""
import itertools
import json

BASIS = ("H", "S", "G")
TRIPLE = {("H", "H", "H"): 1, ("S", "S", "S"): 1, ("G", "G", "G"): -6,
          ("G", "G", "S"): -2, ("G", "G", "H"): -3}


def triple(x, y, z):
    tot = 0
    for i, j, k in itertools.product(range(3), repeat=3):
        key = tuple(sorted((BASIS[i], BASIS[j], BASIS[k])))
        tot += x[i] * y[j] * z[k] * TRIPLE.get(key, 0)
    return tot


def lin(*terms):
    out = [0, 0, 0]
    for k, v in terms:
        for i in range(3):
            out[i] += k * v[i]
    return tuple(out)


H, S, G = (1, 0, 0), (0, 1, 0), (0, 0, 1)
KBAR = lin((4, H), (-2, S), (-1, G))
L = lin((1, KBAR), (-1, H))

# effective generators: S, G, H, H - S (planes through p), P = H - S - G (the plane of Gamma)
GENS = {"S": S, "G": G, "H": H, "H-S": lin((1, H), (-1, S)), "P": lin((1, H), (-1, S), (-1, G))}

COEFF = {
    "b1": KBAR, "b2": lin((1, KBAR), (-1, L)),
    "beta0": lin((1, KBAR), (1, L), (-1, S)),
    "gamma0": lin((2, KBAR), (2, L), (-3, S)),
    "gamma1": lin((2, KBAR), (1, L), (-2, S)),
    "gamma2": lin((2, KBAR), (-2, S)),
    "gamma3": lin((2, KBAR), (-1, L), (-2, S)),
    "gamma4": lin((2, KBAR), (-2, L), (-2, S)),
}


def decompose(D, bound=12):
    """Nonnegative integer combination of GENS equal to D (exact search), or None."""
    names = list(GENS)
    for coeffs in itertools.product(range(bound + 1), repeat=len(names)):
        v = lin(*[(k, GENS[n]) for k, n in zip(coeffs, names)])
        if v == tuple(D):
            return {n: k for n, k in zip(names, coeffs) if k}
    return None


def restrict(D):
    """Class on S = dP2 in tuple convention (a, b1, b2) = a h - b1 E1 - b2 E2."""
    # H -> 0, S -> -h, G -> E1 + E2
    return (-D[1], -D[2], -D[2])


def dot2(x, y):
    return x[0] * y[0] - x[1] * y[1] - x[2] * y[2]


def run():
    res = {}
    # ring consistency: restriction pairing on S equals triple products with S
    checks = []
    for X, Y in itertools.product((H, S, G), repeat=2):
        checks.append(triple(S, X, Y) == dot2(restrict(X), restrict(Y)))
    res["ring_restriction_consistent"] = all(checks)
    res["Kbar3"] = triple(KBAR, KBAR, KBAR)
    res["Kbar_restricted"] = list(restrict(KBAR))
    res["L_restricted"] = list(restrict(L))
    res["N_restricted"] = list(restrict(S))
    c = (0, 1, -1)  # -E1 + E2 in (a, b1, b2) convention
    res["c_orthogonal_to_image"] = all(dot2(c, restrict(X)) == 0 for X in (H, S, G))
    dec = {}
    for k, D in COEFF.items():
        d = decompose(D)
        dec[k] = {"class_HSG": list(D), "decomposition": d, "effective": d is not None,
                  "restricted_to_S": list(restrict(D))}
    res["coefficients"] = dec
    res["gamma4_nonzero"] = COEFF["gamma4"] != (0, 0, 0)
    res["b2_meets_S"] = triple(COEFF["b2"], S, S) != 0 or triple(COEFF["b2"], S, KBAR) != 0
    res["flat_S_Kbar_X"] = triple(S, KBAR, COEFF["b2"])
    # Kbar on curve classes: G-fibre f (H.f = 0, S.f = 0, G.f = -1), lines in S, E_i, h - E1 - E2
    res["Kbar_on_G_fibre"] = KBAR[0] * 0 + KBAR[1] * 0 + KBAR[2] * (-1)  # H.f = S.f = 0, G.f = -1
    res["Kbar_on_curves_in_S"] = {
        "h": dot2(restrict(KBAR), (1, 0, 0)), "E1": dot2(restrict(KBAR), (0, -1, 0)),
        "h-E1-E2": dot2(restrict(KBAR), (1, 1, 1))}
    res["local_witness_match"] = (restrict(S) == (-1, 0, 0) and restrict(L) == (2, 1, 1))
    return res


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
