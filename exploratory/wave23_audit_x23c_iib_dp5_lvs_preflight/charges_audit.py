"""Probe 2: D3 tadpole and Freed-Witten lifts for Model I of arXiv:2106.11964 (exact).

Conventions: covering-space (upstairs) charges, as in the source's Eqs. (4.28)-(4.30), where
each D7 and its image are counted and a mobile D3 with its image counts 2. The quotient
(downstairs) normalization halves every term.
"""

from fractions import Fraction
import json
from pathlib import Path

from geometry_audit import N, divisor_polys, chern, space
from toric_core import Poly, exp_series

HERE = Path(__file__).resolve().parent
F = Fraction


def setup():
    Y = space()
    D, L, J = divisor_polys()
    c2, _ = chern(D, L)
    L2 = L * L
    Db, D2, D3, D4 = J
    D5 = D[4]
    return Y, D, L2, c2, Db, D2, D3, D4, D5


def six_form(Y, L2, poly):
    return Y.integrate(poly.degree_part(3) * L2)


def so8_tadpole(nb, n2, n3, n4):
    """Covering Q_D3 = -int_X (Gamma_D7 + Gamma_O7)_6 for Eqs. (4.15), (4.16), (4.26)-(4.29)."""
    Y, D, L2, c2, Db, D2, D3, D4, D5 = setup()
    B = (Db - D3 - D4).scale(F(1, 2))
    calF = Db.scale(F(nb) - F(1, 2)) + D2.scale(F(n2) - F(1, 2)) + D3.scale(n3) + D4.scale(n4)
    Fl = calF + B
    half5 = D5.scale(F(1, 2))
    two_b = B.scale(2)
    E = lambda x: exp_series(x, N, 3)
    dom = (E(-half5 - Fl + two_b) + E(-half5 + Fl)).scale(4)
    cod = (E(half5 - Fl + two_b) + E(half5 + Fl)).scale(4)
    td = Poly.const(N, 1) + c2.scale(F(1, 24))
    gamma_d7 = (E(-B) * (cod - dom)).truncate(3) * td
    gamma_o7 = D5.scale(-8) + (D5 * (D5 * D5 + c2)).scale(F(1, 6))
    total = (gamma_d7 + gamma_o7).truncate(3)
    q3 = -six_form(Y, L2, total)
    # lower-degree charges must vanish in cohomology: pair with the J basis
    _, _, J = divisor_polys()
    d7_charge = [Y.integrate(total.degree_part(1) * a * b * L2) for a in J for b in J]
    d5_charge = [Y.integrate(total.degree_part(2) * a * L2) for a in J]
    # brane-by-brane: O7 -chi/6, eight D7s each -chi/24 - (1/2) int calF^2
    chi_d5 = Y.integrate((D5 * D5 * D5 + c2 * D5) * L2)
    f2 = Y.integrate(D5 * calF * calF * L2)
    by_brane = -chi_d5 / 6 - 8 * (chi_d5 / 24) - 8 * f2 / 2
    return {"Q_D3_covering": q3, "brane_by_brane": by_brane, "int_D5_calF2": f2,
            "d7_charge_zero": all(x == 0 for x in d7_charge),
            "d5_charge_zero": all(x == 0 for x in d5_charge),
            "source_formula": -(48 + 16 * n2 - 16 * n2 * n2) if (n3, n4) == (0, 0) else None}


def sp1_tadpole(mb, m2):
    """Covering Q_D3 for the Sp(1) configuration, Eq. (4.38)-(4.39), B = 0."""
    Y, D, L2, c2, Db, D2, D3, D4, D5 = setup()
    Fl = Db.scale(mb) + D2.scale(m2)
    E = lambda x: exp_series(x, N, 3)
    dom = E(D5.scale(-2) - Fl) + E(D5.scale(-2) + Fl)
    cod = E(D5.scale(2) - Fl) + E(D5.scale(2) + Fl)
    td = Poly.const(N, 1) + c2.scale(F(1, 24))
    gamma_d7 = (cod - dom).truncate(3) * td
    gamma_o7 = D5.scale(-8) + (D5 * (D5 * D5 + c2)).scale(F(1, 6))
    total = (gamma_d7 + gamma_o7).truncate(3)
    return {"Q_D3_covering": -six_form(Y, L2, total),
            "source_formula": -(144 + 32 * mb * mb - 16 * m2 * m2)}


# Eq. (2.13): (rank, c1 coefficients on (H, E1..E5), ch2) for F_1..F_8 of the dP5 collection
FRACTIONAL = [
    (1, (1, -1, 0, 0, 0, 0), F(0)),
    (1, (1, 0, -1, 0, 0, 0), F(0)),
    (-1, (-2, 1, 1, 0, 1, 0), F(-1, 2)),
    (-1, (-2, 1, 1, 0, 0, 1), F(-1, 2)),
    (-1, (-1, 0, 0, 1, 0, 0), F(0)),
    (-1, (0, 0, 0, 0, -1, -1), F(1)),
    (1, (1, 0, 0, 0, 0, 0), F(1, 2)),
    (1, (2, -1, -1, -1, 0, 0), F(1, 2)),
]
LARGE_MULTIPLICITIES = (12, 8, 13, 7, 12, 8, 7, 13)  # App. C.2, = (12,8,10+N,6+M,12,8,6+M,10+N), N=3, M=1


def visible_sector():
    rank = sum(n * f[0] for n, f in zip(LARGE_MULTIPLICITIES, FRACTIONAL))
    c1 = [sum(n * f[1][k] for n, f in zip(LARGE_MULTIPLICITIES, FRACTIONAL)) for k in range(6)]
    ch2 = sum(n * f[2] for n, f in zip(LARGE_MULTIPLICITIES, FRACTIONAL))
    K = (-3, 1, 1, 1, 1, 1)  # K = -3H + sum E_i ; pairing diag(1,-1,-1,-1,-1,-1)
    deg = K[0] * c1[0] - sum(K[k] * c1[k] for k in range(1, 6))
    nm = (12, 8, 10 + 3, 6 + 1, 12, 8, 6 + 1, 10 + 3)
    return {"rank": rank, "c1_H_E1_to_E5": c1, "K_dot_c1": deg, "ch2_sum": ch2,
            "multiplicities_match_N3_M1": nm == LARGE_MULTIPLICITIES}


def restriction_degree(coeffs_on_J, divisor):
    """Degree (in units of H) of the restriction of t_b D_b + t_2 D_2 + t_3 D_3 + t_4 D_4 to D3 or D4."""
    tb, t2, t3, t4 = coeffs_on_J
    # D_b|_S = D_2|_S = 0 (disjoint or trivial), D_3|_{D3} = -H, D_4|_{D3} = 0 and symmetric
    if divisor == 3:
        return -t3
    if divisor == 4:
        return -t4
    raise ValueError


def freed_witten():
    half = F(1, 2)
    B = (half, 0, -half, -half)  # (D_b - D_3 - D_4)/2 on the J basis
    out = {}
    for S in (3, 4):
        b = restriction_degree(B, S)
        c1 = 1  # c1(S) = -S|_S = H
        out["E3_on_D%d" % S] = {"B_restricted_H": str(b), "c1_S_H": c1,
                                "F_eq_B_gives_F_plus_c1_over_2": str(b + F(c1, 2)),
                                "integral": (b + F(c1, 2)).denominator == 1,
                                "odd_root_flux_F_plus_c1_over_2": "H + f (integral for every integral f)"}
    # D7 stack on D5: F + c1(D5)/2 = F - D5/2 must be an integral ambient class (sufficient)
    rows = []
    for nb in (0, 1):
        for n2 in (-1, 0, 1, 2):
            calF = (F(nb) - half, F(n2) - half, F(0), F(0))
            Fl = tuple(x + y for x, y in zip(calF, B))
            d5 = (F(2), F(-1), F(-1), F(-1))  # D5 = 2 D_b - D_2 - D_3 - D_4
            lift = tuple(x - y / 2 for x, y in zip(Fl, d5))
            img = tuple(-x + y for x, y in zip(calF, B))
            lift_img = tuple(x - y / 2 for x, y in zip(img, d5))
            rows.append({"n_b": nb, "n_2": n2, "D7_lift": [str(x) for x in lift],
                         "image_lift": [str(x) for x in lift_img],
                         "integral": all(x.denominator == 1 for x in lift + lift_img)})
    out["D7_stack"] = rows
    out["Sp1_B0"] = "D7 on 4 D5 is even (spin); F = m_b D_b + m_2 D_2 integral, as Eq. (4.36)"
    return out


def compute():
    so8 = {"n=(%d,%d,%d,%d)" % k: so8_tadpole(*k)
           for k in [(1, 0, 0, 0), (0, 0, 0, 0), (1, 1, 0, 0), (1, 2, 0, 0), (1, -1, 0, 0), (1, 0, 1, 0)]}
    sp1 = {"m=(%d,%d)" % k: sp1_tadpole(*k) for k in [(1, 0), (2, 0), (1, 1), (2, 2)]}
    vis = visible_sector()
    hidden = so8["n=(1,0,0,0)"]["Q_D3_covering"]
    net = hidden + vis["ch2_sum"]
    budget = {"hidden_covering": hidden, "visible_covering": vis["ch2_sum"],
              "net_covering": net, "flux_plus_mobile_D3_covering": -net,
              "flux_plus_mobile_D3_quotient": -net / 2,
              "normalization": "covering (upstairs): int H3^F3 over the double cover plus every D3 "
                               "and image; the source adds the visible +8 to its covering -48"}
    sp1_room = {k: -v["Q_D3_covering"] + vis["ch2_sum"] for k, v in sp1.items()}
    out = {"so8": so8, "sp1": sp1, "visible": vis, "budget": budget,
           "sp1_flux_room_covering": sp1_room, "freed_witten": freed_witten()}
    return _strings(out)


def _strings(obj):
    if isinstance(obj, dict):
        return {k: _strings(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_strings(v) for v in obj]
    if isinstance(obj, Fraction):
        return int(obj) if obj.denominator == 1 else str(obj)
    return obj


def main():
    out = compute()
    (HERE / "outputs" / "charges_audit.json").write_text(
        json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    return out


if __name__ == "__main__":
    print(json.dumps(main(), indent=1)[:3000])
