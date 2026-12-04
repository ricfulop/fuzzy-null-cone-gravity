"""Discrete remnants of the survivors in the Dreiner-Luhn-Thormeier basis (hep-ph/0512163).

Fields are ordered (Q, u^c, d^c, L, e^c, H_u, H_d).  Survivor charges are given in sixths of
the operator unit (as in lean/X21B.lean).  A Z_N remnant acts on field charges defined up to
a hypercharge shift; we shift by t * 6Y until every charge is a multiple of six and Q = 0 mod N,
then reduce mod N.  DLT generators: R_N = (0, -1, 1, 0, 1, 1, -1), L_N = (0, 0, 0, -1, 1, 0, 0);
every Z_N allowing the Yukawas and mu is R_N^m L_N^p.  Baryon triality B_3 = R_3 L_3; proton
hexality P_6 = R_6^5 L_6^2.
"""
FIELDS = ("Q", "u", "d", "L", "e", "Hu", "Hd")
SIXY = (1, -4, 2, -3, 6, 3, -3)
R_GEN = (0, -1, 1, 0, 1, 1, -1)
L_GEN = (0, 0, 0, -1, 1, 0, 0)
OPERATORS = {"LQD": (1, 0, 1, 1, 0, 0, 0), "LLE": (0, 0, 0, 2, 1, 0, 0), "UDD": (0, 1, 2, 0, 0, 0, 0),
             "LHu": (0, 0, 0, 1, 0, 1, 0), "QQQL": (3, 0, 0, 1, 0, 0, 0), "uude": (0, 2, 1, 0, 1, 0, 0),
             "LHuLHu": (0, 0, 0, 2, 0, 2, 0), "LQD^3": (3, 0, 3, 3, 0, 0, 0),
             "up": (1, 1, 0, 0, 0, 1, 0), "down": (1, 0, 1, 0, 0, 0, 1), "lepton": (0, 0, 0, 1, 1, 0, 1),
             "mu": (0, 0, 0, 0, 0, 1, 1)}


def remnant_charges(raw_sixths, N):
    """Field charges mod N of the Z_N remnant, normalized to Q = 0 by a hypercharge shift."""
    for t in range(6 * N):
        v = [r + t * s for r, s in zip(raw_sixths, SIXY)]
        if all(x % 6 == 0 for x in v) and (v[0] // 6) % N == 0:
            return tuple((x // 6) % N for x in v)
    return None


def dlt_mp(z, N):
    """(m, p) with z = m R_N + p L_N mod N, or None."""
    for m in range(N):
        for p in range(N):
            if all((m * a + p * b - c) % N == 0 for a, b, c in zip(R_GEN, L_GEN, z)):
                return m, p
    return None


def charges_of(m, p, N):
    return tuple((m * a + p * b) % N for a, b in zip(R_GEN, L_GEN))


def allowed(z, N):
    return {k: sum(a * b for a, b in zip(op, z)) % N == 0 for k, op in OPERATORS.items()}


def same_group(mp1, mp2, N):
    """True if R^m1 L^p1 and R^m2 L^p2 generate the same subgroup of Z_N x Z_N."""
    gen = lambda mp: {((k * mp[0]) % N, (k * mp[1]) % N) for k in range(N)}
    return gen(mp1) == gen(mp2)


def survivors_z3(lean_tuples):
    """lean_tuples: {name: raw sixths}.  Returns the Z3 data for each, plus B3 and P6 tables."""
    out = {}
    for name, raw in lean_tuples.items():
        z = remnant_charges(raw, 3)
        mp = dlt_mp(z, 3)
        out[name] = {"z3_charges": dict(zip(FIELDS, z)), "dlt_mp": list(mp), "allowed": allowed(z, 3),
                     "same_group_as_R3L3^2": same_group(mp, (1, 2), 3),
                     "same_group_as_B3": same_group(mp, (1, 1), 3)}
    out["B3"] = {"dlt_mp": [1, 1], "allowed": allowed(charges_of(1, 1, 3), 3)}
    out["P6"] = {"dlt_mp_Z6": [5, 2], "allowed": allowed(charges_of(5, 2, 6), 6)}
    return out


if __name__ == "__main__":
    import json
    data = {"IIIBa": (-2, -4, 8, 0, 6, 6, -6), "IIIBb": (4, -4, -4, -6, 6, 0, 0)}
    print(json.dumps(survivors_z3(data), indent=1))
