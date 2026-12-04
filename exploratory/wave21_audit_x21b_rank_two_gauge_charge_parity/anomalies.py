"""Anomalies of the four charge survivors (operator units, auditor's sign convention).

Normalization: T(fundamental) = 1/2 for SU(3) and SU(2) (so 'doubled fundamental index'
values are twice these). Fields are left-handed Weyl: Q, u^c, d^c, L, e^c per family (x3)
plus one H_u and one H_d.
"""
from fractions import Fraction as Fr

from scan import scan

FIELDS = {"Q": (3, 2, Fr(1, 6)), "u": (3, 1, Fr(-2, 3)), "d": (3, 1, Fr(1, 3)),
          "L": (1, 2, Fr(-1, 2)), "e": (1, 1, Fr(1)), "Hu": (1, 2, Fr(1, 2)), "Hd": (1, 2, Fr(-1, 2))}


def content(a):
    rows = []
    for k in ("Q", "u", "d", "L", "e"):
        nc, nw, y = FIELDS[k]
        rows += [(nc, nw, y, x[2], k) for x in a[k]]
    for k in ("Hu", "Hd"):
        nc, nw, y = FIELDS[k]
        rows.append((nc, nw, y, a[k][2], k))
    return rows


def anomalies(rows):
    h = Fr(1, 2)
    return {
        "SU3^2 q": sum(h * nw * q for nc, nw, y, q, _ in rows if nc == 3),
        "SU2^2 q": sum(h * nc * q for nc, nw, y, q, _ in rows if nw == 2),
        "Y^2 q": sum(nc * nw * y * y * q for nc, nw, y, q, _ in rows),
        "Y q^2": sum(nc * nw * y * q * q for nc, nw, y, q, _ in rows),
        "grav q": sum(nc * nw * q for nc, nw, y, q, _ in rows),
        "q^3": sum(nc * nw * q ** 3 for nc, nw, y, q, _ in rows),
        "SU3^2 Y": sum(h * nw * y for nc, nw, y, q, _ in rows if nc == 3),
        "SU2^2 Y": sum(h * nc * y for nc, nw, y, q, _ in rows if nw == 2),
        "Y^3": sum(nc * nw * y ** 3 for nc, nw, y, q, _ in rows),
        "grav Y": sum(nc * nw * y for nc, nw, y, q, _ in rows),
    }


def fit_BL(rows):
    """Return (a, b) with q' = a (B-L) + b Y on every field, or None."""
    BL = {"Q": Fr(1, 3), "u": Fr(-1, 3), "d": Fr(-1, 3), "L": Fr(-1), "e": Fr(1), "Hu": Fr(0), "Hd": Fr(0)}
    q = {r[4]: r[3] for r in rows}
    y = {r[4]: r[2] for r in rows}
    # Solve on e and Hu: q_e = a + b, q_Hu = b/2.
    b = 2 * q["Hu"]
    a = q["e"] - b
    return (a, b) if all(q[k] == a * BL[k] + b * y[k] for k in q) else None


def discrete_orders(an, nmax=12):
    """Orders n >= 2 with both mixed non-Abelian anomalies = 0 mod n in the T = 1/2 normalization
    doubled to integers (the Ibanez-Ross linear conditions without a GS shift)."""
    a3, a2 = 2 * an["SU3^2 q"], 2 * an["SU2^2 q"]
    return [n for n in range(2, nmax + 1) if a3 % n == 0 and a2 % n == 0]


def survivors_table():
    out = []
    for s in scan()["survivors"]:
        rows = content(s["assignment"])
        an = anomalies(rows)
        out.append({"model": s["model"], "Y": s["Y"], "anomalies": an, "BL_fit": fit_BL(rows),
                    "discrete_n_mixed": discrete_orders(an)})
    return out


if __name__ == "__main__":
    for r in survivors_table():
        print(r["model"], tuple(str(x) for x in r["Y"]), {k: str(v) for k, v in r["anomalies"].items()},
              "q'=a(B-L)+bY:", r["BL_fit"] and tuple(str(x) for x in r["BL_fit"]), "n:", r["discrete_n_mixed"])
