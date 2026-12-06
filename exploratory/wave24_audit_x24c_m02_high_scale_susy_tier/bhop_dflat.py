"""BHOP U(1)_{B-L} D-flatness, FI, soft-breaking and triality checks (main probe B).

Charges x = 3(B-L) and 6Y are read from the frozen 24C sheet (copied from 22A/X22A) and checked
against the standard Spin(10) 16; multiplicities from the 22A handoff (59057df) H^1(V), H^1(V^*),
H^1(wedge^2 V) per Z3 x Z3 character and the X22A (e61f87c) Leray data.  All arithmetic is exact.
"""
from __future__ import annotations

from fractions import Fraction as Fr

import common as C

DIM = {"Q": 6, "u": 3, "d": 3, "L": 2, "e": 1, "N": 1, "Hu": 2, "Hd": 2}
TRIALITY = {"Q": 1, "u": 2, "d": 2, "L": 0, "e": 0, "N": 0, "Hu": 0, "Hd": 0}   # 3 -> 1, 3bar -> 2


def probe():
    inp = C.load_inputs()
    b = inp["BHOP"]
    x = b["q3BL"]
    y6 = b["q6Y"]
    light = b["light"]
    t22a = inp["t22a"]
    fam = ("Q", "u", "d", "L", "e", "N")
    tr16_x = sum(DIM[f] * x[f] for f in fam)
    tr16_x3 = sum(DIM[f] * x[f] ** 3 for f in fam)
    tr16_y6x = sum(DIM[f] * y6[f] * x[f] for f in fam)
    n16 = sum(t22a["H1_V"]) // 9                    # 27 = 3 families x 9 characters on the cover
    n16bar = sum(t22a["H1_V_dual"])
    massless = {f: light[f] for f in fam} | {"Hu": light["Hu"], "Hd": light["Hd"]}
    tr_massless_x = sum(DIM[f] * x[f] * massless[f] for f in massless)
    singlets = {f: (x[f], massless[f]) for f in fam if y6[f] == 0 and f in ("N",)}
    charged_singlet_signs = sorted({(1 if v[0] > 0 else -1) for v in singlets.values() if v[0] != 0 and v[1] > 0})
    # gauge-invariant monomials containing N (all need SM-charged fields)
    ops = {"N L Hu": ("N", "L", "Hu"), "N L Q d": ("N", "L", "Q", "d"), "N L L e": ("N", "L", "L", "e"),
           "N u d d": ("N", "u", "d", "d"), "L Hu": ("L", "Hu"), "L Q d": ("L", "Q", "d"),
           "L L e": ("L", "L", "e"), "u d d": ("u", "d", "d"), "Q Q Q L": ("Q", "Q", "Q", "L"),
           "u u d e": ("u", "u", "d", "e")}
    opx = {k: (sum(y6[f] for f in v), sum(x[f] for f in v)) for k, v in ops.items()}
    frozen_ops = t22a["operators_y6_and_x3"]
    op_agree = all(tuple(frozen_ops[k]) == opx[m] for k, m in
                   (("LHu", "L Hu"), ("LLe", "L L e"), ("LQd", "L Q d"), ("udd", "u d d"),
                    ("QQQL", "Q Q Q L"), ("uude", "u u d e"), ("Nudd", "N u d d")))
    triality_ok = all((x[f] - TRIALITY[f]) % 3 == 0 for f in fam + ("Hu", "Hd"))
    # soft breaking: V = m_N^2 |N|^2 + (g^2/2) x_N^2 |N|^4 with m_N^2 < 0
    xN = Fr(x["N"])
    shifts = {f: -Fr(x[f]) / xN for f in fam + ("Hu", "Hd")}     # Delta m_f^2 in units of m_N^2 (< 0)
    stability = {f: ("needs m_f^2 > %s |m_N^2|" % (-s) if s > 0 else "positive shift")
                 for f, s in shifts.items() if f != "N"}
    # (Delta m^2 = -(x_f/x_N) m_N^2 = (x_f/x_N)|m_N^2|; negative for x_f/x_N < 0)
    stability = {f: (f"m_{f}^2 > {abs(Fr(x[f]) / xN)} |m_N^2|" if Fr(x[f]) / xN < 0 else "positive or zero shift")
                 for f in fam + ("Hu", "Hd") if f != "N"}
    rows = []
    for ms in C.MS_POINTS:
        mz = 2 ** 0.5 * ms                         # M_Z' = sqrt(2)|m_N| with |m_N| = M_S
        vN = ms                                    # |<N>| ~ M_S / (g x_N) up to O(1)
        lam = vN / C.m_str()                       # non-renormalizable N.LQd/M_str, N.udd/M_str
        rows.append({"MS_GeV": ms, "MZp_GeV_for_mN_eq_MS": mz, "lambda_from_N_over_Mstr": lam,
                     "lambda_prime_lambda_dprime_estimate": lam * lam})
    return {
        "x_charges": x, "y6_charges": y6, "Tr16_x": tr16_x, "Tr16_x3": tr16_x3, "Tr16_y6x": tr16_y6x,
        "n_16_families": n16, "n_16bar": n16bar, "massless_trace_x": tr_massless_x,
        "FI_absent": tr_massless_x == 0 and tr16_x == 0 and tr16_x3 == 0 and n16bar == 0,
        "charged_singlets": singlets, "charged_singlet_sign_set": charged_singlet_signs,
        "same_sign_singlets": charged_singlet_signs == [1],
        "neutral_state_x_values_X22A": inp["x22a"]["neutral_state_x_values"],
        "SM_preserving_Dflat_direction_exists": False if charged_singlet_signs == [1] else None,
        "operators_y6_x3": {k: list(v) for k, v in opx.items()}, "operators_agree_with_22A": op_agree,
        "Z3_remnant_is_colour_centre": triality_ok,
        "soft_shift_units_mN2": {k: str(v) for k, v in shifts.items()}, "soft_stability": stability,
        "MZp_over_mN": 2 ** 0.5,
        "rows": rows,
    }


if __name__ == "__main__":
    import json
    print(json.dumps(C.rnd(probe(), 4), indent=1))
