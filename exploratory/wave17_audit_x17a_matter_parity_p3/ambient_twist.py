"""17A's six-dimensional toric ambient, twisted for other n3 = 1 rows (pure Python).

For rows with W3 a plane (n3 = 1), 17A's fan carries over with only the twist
ray changed: c = (-1, -1, -1, -n2, 4 - s9, 4 - s7), derived from the linear
relations Z = E0 + E1 - n2 H, [t] = [x] - E1 - F2 + K - S9 and
[s] = [y] + F1 + F2 + K - S7.  fan_for_row checks the fan (unimodular, closed
pseudomanifold with opposite-sign walls), counts the cones containing 200
generic vectors (completeness: every count must be 1) and lists the SR
ideal; homogeneity checks that Q and every monomial of P (all base monomials of
the right degree, eq. (3.7) of arXiv:1807.01320) have one class in Cl(X).
17A's handoff is read as data only.
"""
import json
import random
from fractions import Fraction
from itertools import combinations_with_replacement
from pathlib import Path

from paper_data import coefficient_degrees
from toric_fan import check_fan, stanley_reisner

HERE = Path(__file__).resolve().parent
MONOMIALS = {  # eq. (3.7) of arXiv:1807.01320 in the fibre coordinates
    1: "x x y y e0 f1", 2: "x x s y e0 f0 f1", 3: "x x s s e0 f0 f0 f1",
    5: "x t y y f1 f2", 6: "x t s y", 7: "x t s s f0",
    8: "t t y y e1 f1 f2 f2", 9: "t t s y e1 f2", 10: "t t s s e1 f0 f2"}


def load():
    h = json.loads((HERE / "inputs" / "p3_geometry_handoff_17A.json").read_text())
    amb = h["ambient"]
    coeffs = {int(k): {tuple(r[:4]): r[4] for r in rows} for k, rows in amb["coefficients"].items()}
    obs = h["obstruction"]
    return amb, coeffs, obs


def c_ray(n2, n3, s7, s9):
    assert n3 == 1, "the toric-plane ambient needs W3 = H"
    return (-1, -1, -1, -n2, 4 - s9, 4 - s7)


def fan_for_row(n2, n3, s7, s9, ray=None):
    amb, _, obs = load()
    rays = {k: tuple(v) for k, v in amb["rays"].items()}
    rays["c"] = tuple(ray) if ray is not None else c_ray(n2, n3, s7, s9)
    cones = [frozenset(c) for c in amb["maximal_cones"]]
    check_fan(rays, cones)
    rng = random.Random(7)
    names = sorted(rays)
    hits = []
    for _ in range(200):
        vec = [rng.randint(-10**6, 10**6) for _ in range(6)]
        count = 0
        for c in cones:
            # solve vec = sum lambda_r v_r over the cone's basis, check lambda >= 0
            m = [[Fraction(rays[r][i]) for r in sorted(c)] + [Fraction(vec[i])] for i in range(6)]
            for col in range(6):
                piv = next(i for i in range(col, 6) if m[i][col] != 0)
                m[col], m[piv] = m[piv], m[col]
                m[col] = [x / m[col][col] for x in m[col]]
                for i in range(6):
                    if i != col and m[i][col]:
                        f = m[i][col]
                        m[i] = [x - f * y for x, y in zip(m[i], m[col])]
            if all(m[i][6] >= 0 for i in range(6)):
                count += 1
        hits.append(count)
    sr = stanley_reisner(rays, cones)
    return rays, cones, sr, hits, obs, names


RAY_ORDER = ("a", "b", "c", "f0", "f1", "f2", "e0", "e1", "z", "x", "t", "y", "s")


def base_monomials(degree):
    for combo in combinations_with_replacement(range(4), degree):
        e = [0, 0, 0, 0]
        for i in combo:
            e[i] += 1
        yield tuple(e)


def cox_exponent(base_e, fibre):
    """Cox exponent vector of w^e0 a^e1 b^e2 c^e3 * fibre, with w = f0 f1 f2."""
    e = dict.fromkeys(RAY_ORDER, 0)
    for n, k in zip(("a", "b", "c"), base_e[1:]):
        e[n] += k
    for n in ("f0", "f1", "f2"):
        e[n] += base_e[0]
    for n in fibre:
        e[n] += 1
    return [e[n] for n in RAY_ORDER]


def homogeneity(rays, cones, row):
    """Every Cox monomial of Q and of P (all base monomials of the right degree)
    has one class in Cl(X): exponent differences lie in the image of M = Z^6,
    solved on a unimodular cone and checked on all 13 rays."""
    n2 = row[0]
    deg = coefficient_degrees(*row)
    basis = sorted(next(iter(cones)))
    A = [[Fraction(rays[r][i]) for i in range(6)] for r in basis]

    def in_image(e):
        # solve <m, v_r> = e_r for r in basis, then check every ray
        m_aug = [A[k] + [Fraction(e[RAY_ORDER.index(basis[k])])] for k in range(6)]
        for col in range(6):
            piv = next(i for i in range(col, 6) if m_aug[i][col] != 0)
            m_aug[col], m_aug[piv] = m_aug[piv], m_aug[col]
            m_aug[col] = [x / m_aug[col][col] for x in m_aug[col]]
            for i in range(6):
                if i != col and m_aug[i][col]:
                    f = m_aug[i][col]
                    m_aug[i] = [x - f * y for x, y in zip(m_aug[i], m_aug[col])]
        m = [m_aug[i][6] for i in range(6)]
        if any(x.denominator != 1 for x in m):
            return False
        return all(sum(m[i] * rays[r][i] for i in range(6)) == e[RAY_ORDER.index(r)]
                   for r in RAY_ORDER)

    def same_class(exps):
        ref = exps[0]
        return all(in_image([a - b for a, b in zip(e, ref)]) for e in exps[1:])

    q_exps = [cox_exponent((0, 0, 0, 0), ["e0", "e1"])] + [
        cox_exponent(b, ["z"]) for b in base_monomials(n2)]
    p_exps = []
    for i, mono in MONOMIALS.items():
        fib = mono.split() + ([] if "e0" in mono.split() else ["z"])
        p_exps += [cox_exponent(b, fib) for b in base_monomials(deg[i])]
    return {"Q_homogeneous": same_class(q_exps), "P_homogeneous": same_class(p_exps),
            "n_Q_monomials": len(q_exps), "n_P_monomials": len(p_exps)}
