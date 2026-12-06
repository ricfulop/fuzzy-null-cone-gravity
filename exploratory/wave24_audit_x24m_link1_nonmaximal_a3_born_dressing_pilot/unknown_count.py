"""Probe 4: erratum 65 unknown count for the graviton-photon rows, computed exactly.

Local contact counts.  For each helicity configuration (all incoming) of four photons and of
two photons + two gravitons, the space of local four-point contact amplitudes with P spinor
brackets (amplitude ~ momentum^P) is spanned by Bose-symmetrized products of reduced bracket
monomials and Mandelstam monomials.  Its dimension is the rank of their values at random
momentum-conserving spinor points over the prime field F_p, p = 2^61 - 1 (exact up to a
probability ~ 1e-15 of an unlucky point set; two independent point sets must agree).
The truncation P <= 16 is the momentum power of the highest frozen MHV contact
(<12>^4 [34]^4 sigma_2^2, i.e. g4 at mass power 14 in 24E's normalization).
Parity-even theory: one representative per parity orbit; real coefficients.

The a3 entry.  In (gamma1+, gamma3-, h2+, h4+) the t13-channel graviton exchange glues the
minimal <3P>^4/<13>^2 vertex to the R^3 vertex [24]^2[4P]^2[P2]^2.  On the factorization branch
[13] = 0 (which forces <24> = 0) the glued residue is computed numerically and compared with
Res = [24]^2 <13>^2 [12]^2 [14]^2.

Validation: four-photon counts at P = 4 (2: (F^2)^2, (F Ftilde)^2) and P = 6 (3: g3, f3, h3) as in
Henriksson et al. 2203.08164, eq. (2.12) and Table 3.
"""
from itertools import permutations, product
import random

import common as c

PRIME = 2**61 - 1
PAIRS = [(i, j) for i in range(4) for j in range(i + 1, 4)]
P_MAX = 16

CONFIGS = {
    "4gamma_(++++)": ("gggg", (1, 1, 1, 1)),
    "4gamma_(+++-)": ("gggg", (1, 1, 1, -1)),
    "4gamma_(++--)": ("gggg", (1, 1, -1, -1)),
    "A_gamma++_h++": ("gghh", (1, 1, 2, 2)),
    "B_gamma++_h--": ("gghh", (1, 1, -2, -2)),
    "C_gamma++_h+-": ("gghh", (1, 1, 2, -2)),
    "D_gamma+-_h++": ("gghh", (1, -1, 2, 2)),
    "E_gamma+-_h+-": ("gghh", (1, -1, 2, -2)),
}


def inv(x):
    return pow(x % PRIME, PRIME - 2, PRIME)


def br(a, b):
    return (a[0] * b[1] - a[1] * b[0]) % PRIME


def kinematics(rng):
    while True:
        lam = [(rng.randrange(PRIME), rng.randrange(PRIME)) for _ in range(4)]
        lt = [(rng.randrange(PRIME), rng.randrange(PRIME)) for _ in range(2)]
        d32, d23 = br(lam[3], lam[2]), br(lam[2], lam[3])
        if d32 == 0:
            continue
        a30, a31, a20, a21 = br(lam[3], lam[0]), br(lam[3], lam[1]), br(lam[2], lam[0]), br(lam[2], lam[1])
        lt2 = tuple((-(a30 * lt[0][k] + a31 * lt[1][k]) * inv(d32)) % PRIME for k in range(2))
        lt3 = tuple((-(a20 * lt[0][k] + a21 * lt[1][k]) * inv(d23)) % PRIME for k in range(2))
        return lam, lt + [lt2, lt3]


def check_momentum(lam, lt):
    return all(sum(lam[i][a] * lt[i][b] for i in range(4)) % PRIME == 0 for a in range(2) for b in range(2))


def graphs(deg):
    """Multigraphs on 4 vertices with the given degree sequence: edge multiplicities per PAIRS."""
    out = []
    d0, d1, d2, d3 = deg
    for e01 in range(d0 + 1):
        for e02 in range(d0 - e01 + 1):
            e03 = d0 - e01 - e02
            r1, r2, r3 = d1 - e01, d2 - e02, d3 - e03
            twice = r1 + r2 - r3
            if twice < 0 or twice % 2:
                continue
            e12 = twice // 2
            e13, e23 = r1 - e12, r2 - e12
            if min(e13, e23) < 0:
                continue
            out.append((e01, e02, e03, e12, e13, e23))
    return out


def reduced_monomials(hel, p_max):
    """(angle edges, square edges, P) with no pair carrying both an angle and a square bracket."""
    out = []
    sh = sum(hel)
    lo = [max(0, -2 * h) for h in hel]
    for p in range(p_max + 1):
        na = p - sh
        if na < 0 or na % 2 or (p + sh) % 2:
            continue
        for alpha in product(*(range(lo[i], na + 1) for i in range(4))):
            if sum(alpha) != na:
                continue
            beta = tuple(alpha[i] + 2 * hel[i] for i in range(4))
            for ga in graphs(alpha):
                for gs in graphs(beta):
                    if all(not (x and y) for x, y in zip(ga, gs)):
                        out.append((ga, gs, p))
    return out


def residual_group(species, hel):
    return [s for s in permutations(range(4))
            if all(species[s[i]] == species[i] and hel[s[i]] == hel[i] for i in range(4))]


def mono_value(ga, gs, a, b, lam, lt, perm):
    v = 1
    for (i, j), e in zip(PAIRS, ga):
        if e:
            v = v * pow(br(lam[perm[i]], lam[perm[j]]), e, PRIME) % PRIME
    for (i, j), e in zip(PAIRS, gs):
        if e:
            v = v * pow(br(lt[perm[j]], lt[perm[i]]), e, PRIME) % PRIME
    s = br(lam[perm[0]], lam[perm[1]]) * br(lt[perm[1]], lt[perm[0]]) % PRIME
    t = br(lam[perm[0]], lam[perm[2]]) * br(lt[perm[2]], lt[perm[0]]) % PRIME
    return v * pow(s, a, PRIME) % PRIME * pow(t, b, PRIME) % PRIME


def rank_mod(rows):
    m = [list(r) for r in rows]
    rank, ncol = 0, len(m[0]) if m else 0
    for col in range(ncol):
        piv = next((r for r in range(rank, len(m)) if m[r][col] % PRIME), None)
        if piv is None:
            continue
        m[rank], m[piv] = m[piv], m[rank]
        iv = inv(m[rank][col])
        m[rank] = [x * iv % PRIME for x in m[rank]]
        for r in range(len(m)):
            if r != rank and m[r][col]:
                f = m[r][col]
                m[r] = [(x - f * y) % PRIME for x, y in zip(m[r], m[rank])]
        rank += 1
    return rank


def count(species, hel, seed, npts=48):
    rng = random.Random(seed)
    pts = [kinematics(rng) for _ in range(npts)]
    assert all(check_momentum(*k) for k in pts)
    group = residual_group(species, hel)
    reds = reduced_monomials(hel, P_MAX)
    per_p = {}
    for p in range(P_MAX + 1):
        gens = []
        for ga, gs, pr in reds:
            if pr > p or (p - pr) % 2:
                continue
            m = (p - pr) // 2
            for a in range(m + 1):
                gens.append((ga, gs, a, m - a))
        if not gens:
            per_p[p] = 0
            continue
        cols = [[sum(mono_value(ga, gs, a, b, lam, lt, g) for g in group) % PRIME for (lam, lt) in pts]
                for ga, gs, a, b in gens]
        r = rank_mod(cols)
        assert r < npts - 4, "increase the number of points"
        per_p[p] = r
    return per_p, len(group)


def a3_residue(seed):
    """Glued t13-channel residue on the branch [13] = 0, <24> = 0 versus Res."""
    rng = random.Random(seed)
    r = lambda: rng.randrange(1, PRIME)  # noqa: E731
    l3, l4 = (r(), r()), (r(), r())
    a, b, cc = r(), r(), r()
    l2 = tuple((-b * x) % PRIME for x in l4)
    l1 = tuple((-cc * x - a * y) % PRIME for x, y in zip(l3, l4))
    t1, t2 = (r(), r()), (r(), r())
    t3 = tuple(cc * x % PRIME for x in t1)
    t4 = tuple((a * x + b * y) % PRIME for x, y in zip(t1, t2))
    lam, lt = [l1, l2, l3, l4], [t1, t2, t3, t4]
    assert check_momentum(lam, lt)
    ang = lambda i, j: br(lam[i - 1], lam[j - 1])  # noqa: E731
    sq = lambda i, j: br(lt[j - 1], lt[i - 1])  # noqa: E731
    lp, ltp = tuple((-a * x) % PRIME for x in l4), t1          # P = p1 + p3 = (-a l4) (t1)
    ang_p = lambda i: br(lam[i - 1], lp)  # noqa: E731
    sq_p = lambda i: br(ltp, lt[i - 1])   # [iP] with the same orientation as sq(i, P)
    vertex_a = pow(ang_p(3), 4, PRIME) * inv(pow(ang(1, 3), 2, PRIME)) % PRIME
    vertex_b = pow(sq(2, 4), 2, PRIME) * pow(sq_p(4), 2, PRIME) * pow(sq_p(2), 2, PRIME) % PRIME
    res = pow(sq(2, 4), 2, PRIME) * pow(ang(1, 3), 2, PRIME) * pow(sq(1, 2), 2, PRIME) * pow(sq(1, 4), 2, PRIME) % PRIME
    return {"t13_zero": ang(1, 3) * sq(3, 1) % PRIME == 0, "square13_zero": sq(1, 3) == 0,
            "angle24_zero": ang(2, 4) == 0, "Res_nonzero": res != 0,
            "glued_over_Res_is_one": vertex_a * vertex_b % PRIME == res}


def main():
    out = {"prime": "2^61-1", "P_max": P_MAX, "configs": {}}
    for name, (species, hel) in CONFIGS.items():
        c.wait_load()
        a, g = count(species, hel, seed=11)
        b, _ = count(species, hel, seed=29)
        assert a == b, (name, a, b)
        out["configs"][name] = {"helicities_all_incoming": list(hel), "residual_bose_group_order": g,
                                "local_contacts_by_P": {str(k): v for k, v in a.items() if v},
                                "total_P_le_16": sum(a.values()),
                                "total_P_le_12": sum(v for k, v in a.items() if k <= 12),
                                "minimal_P": min((k for k, v in a.items() if v), default=None)}
    four = [k for k in CONFIGS if k.startswith("4gamma")]
    mixed = [k for k in CONFIGS if not k.startswith("4gamma")]
    tot = lambda ks, key: sum(out["configs"][k][key] for k in ks)  # noqa: E731
    out["validation_four_photon"] = {
        "P4": sum(out["configs"][k]["local_contacts_by_P"].get("4", 0) for k in four),
        "P6": sum(out["configs"][k]["local_contacts_by_P"].get("6", 0) for k in four),
        "expected_P4_P6": [2, 3], "source": "2203.08164 eq. (2.12): g2, f2 at four derivatives; g3, f3, h3 next"}
    out["a3_residue_D"] = [a3_residue(s) for s in (3, 5, 7)]
    three_point = {"R^3 even (a3)": 1, "R^3 odd": 1, "RFF even (beta / kappa_1)": 1, "RFF odd": 1}
    out["unknowns"] = {
        "new_four_photon_contacts_P_le_16": tot(four, "total_P_le_16"),
        "new_graviton_photon_contacts_P_le_16": tot(mixed, "total_P_le_16"),
        "new_four_photon_contacts_P_le_12": tot(four, "total_P_le_12"),
        "new_graviton_photon_contacts_P_le_12": tot(mixed, "total_P_le_12"),
        "three_point_couplings": three_point,
        "three_point_parity_even": 2,
        "light_spectrum_inputs": [
            "SM charged-particle one-loop photon amplitudes (gamma gamma -> gamma gamma, gamma gamma -> h h, gamma h -> gamma h) below M_gap: the whole SM is light at M_gap ~ 3e17-1.2e18 GeV",
            "graviton-photon loops of Einstein-Maxwell (four-photon MHV with a graviton and N_V vectors: 2603.15755 eq. (D.4))",
            "graviton loops in the mixed amplitudes (one-loop gamma h -> gamma h in GR; not located in verified sources)",
            "the IR scheme: a common finite-transfer conversion of every channel to 24E's ln E window",
        ],
        "mixed_rows_contain_MHV_g_k": False,
    }
    return out


if __name__ == "__main__":
    c.write_json("results/unknown_count.json", main())
