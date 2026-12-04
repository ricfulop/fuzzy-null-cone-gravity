"""Symbolic invariants of the resolved U(1)-restricted SU(5) x U(1)_X Tate model.

Every number is an exact rational computed by pushforward intersection theory
(pushforward.py).  Base classes are kept symbolic: L = c1(B), S = GUT divisor,
c2, c3 = Chern classes of B, A and B2 = arbitrary base divisors.  The zero
section is Z = [z]/3 on Y (z = 0 cuts y^2 = x^3, a triple point of the fibre).
Outputs fourfold_invariants.json.
"""
from __future__ import annotations

import json
import os
from fractions import Fraction as Fr

from pushforward import TateResolution

HERE = os.path.dirname(os.path.abspath(__file__))
SEQUENCE = [(["x", "y", "e0"], "e1", 2), (["y", "e1"], "e2", 1), (["x", "e2"], "e3", 1),
            (["y", "e3"], "e4", 1), (["x", "y"], "s", 1)]
CARTAN_WEIGHTS = {"e1": 2, "e2": 3, "e3": 4, "e4": 6}   # w_X = 5(s - Z - L) + sum t_i e_i


def build(base_gens=None, base_dim=3):
    gens = base_gens or {"L": 1, "S": 1, "c2": 2, "c3": 3, "A": 1, "B2": 1}
    T = TateResolution(gens, base_dim, len(SEQUENCE), {})
    for center, new, mult in SEQUENCE:
        T.blowup(center, new, mult)
    return T


def to_dict(P):
    R = P.R
    out = {}
    for m, c in sorted(P.t.items()):
        name = "*".join(f"{n}^{e}" if e > 1 else n for n, e in zip(R.names, m) if e) or "1"
        out[name] = str(c)
    return out


def divisors(T):
    R = T.R
    D = {"Z": T.cls["z"] * Fr(1, 3), "s": T.cls["s"]}
    for k in ("e0", "e1", "e2", "e3", "e4"):
        D[k] = T.cls[k]
    D["L"] = R.gen("L")
    return D


def w_X(T):
    D = divisors(T)
    w = (D["s"] - D["Z"] - D["L"]) * 5
    for k, t in CARTAN_WEIGHTS.items():
        w = w + D[k] * t
    return w


def compute():
    T = build()
    R = T.R
    pb = lambda P: T.push_to_B(P * T.Y)
    cY = T.chern_Y()
    c2 = cY.part(2)
    D = divisors(T)
    A, B2 = R.gen("A"), R.gen("B2")
    out = {}
    out["euler_chi_Y4"] = to_dict(pb(cY.part(4)).part(3))
    out["int_c2_squared"] = to_dict(pb(c2 * c2).part(3))
    out["pushforward_c2"] = to_dict(pb(c2).part(1))
    out["c1_Y_vanishes"] = cY.part(1).is_zero()
    names = ["Z", "s", "e0", "e1", "e2", "e3", "e4"]
    out["pi_star_DaDb_times_A_B2"] = {f"{a}.{b}": to_dict(pb(D[a] * D[b] * A * B2).part(3))
                                    for i, a in enumerate(names) for b in names[i:]}
    w = w_X(T)
    out["w_X"] = "5(s - Z - c1) + 2 e1 + 3 e2 + 4 e3 + 6 e4"
    out["w_X_orthogonality"] = {k: to_dict(pb(w * D[k] * A * B2).part(3)) for k in ("Z", "e1", "e2", "e3", "e4")}
    out["w_X_dot_A_B2_cube"] = to_dict(pb(w * A * B2 * A).part(3))
    out["height_pairing_b_XX"] = to_dict((-pb(w * w)).part(1))
    out["pi_star_wX_s"] = to_dict(pb(w * D["s"]).part(1))
    out["pi_star_wX_c2"] = to_dict(pb(w * c2).part(2))
    # c2 pairings with divisor x divisor and divisor x base divisor (needed for G4 + c2/2 integrality)
    out["c2_dot_D_dot_B2"] = {k: to_dict(pb(c2 * D[k] * B2).part(3)) for k in names}
    out["c2_dot_A_dot_B2"] = to_dict(pb(c2 * A * B2).part(3))
    out["c2_dot_Da_Db"] = {f"{a}.{b}": to_dict(pb(c2 * D[a] * D[b]).part(3))
                           for i, a in enumerate(names) for b in names[i:]}
    out["wX_dot_Da_Db_cubic"] = {f"{a}.{b}": to_dict(pb(w * D[a] * D[b]).part(2))
                                 for i, a in enumerate(names) for b in names[i:]}
    out["wX_squared_dot_D"] = {k: to_dict(pb(w * w * D[k]).part(2)) for k in names}
    out["wX_cubed"] = to_dict(pb(w * w * w).part(2))
    # Todd/Noether check 3 int c2^2 - chi = 1440 chi(O_B)  (c1(Y)=0, chi(O_Y)=2)
    todd = (pb(c2 * c2) * 3 - pb(cY.part(4))).part(3)
    out["todd_3c2sq_minus_chi"] = to_dict(todd)
    return out, T


def validate_6d():
    """6D check: SU(5) x U(1) restricted Tate on base surfaces; chi(Y3) vs gravitational anomaly H - V = 273 - 29T."""
    T = TateResolution({"L": 1, "S": 1, "c2": 2}, 2, len(SEQUENCE), {})
    for center, new, mult in SEQUENCE:
        T.blowup(center, new, mult)
    chi3 = T.push_to_B(T.chern_Y().part(3) * T.Y).part(2)
    return to_dict(chi3)


def main():
    out, _ = compute()
    out["chi_Y3_6d_symbolic"] = validate_6d()
    out["conventions"] = {
        "zero_section": "Z = [z]/3 restricted to Y",
        "cartan_chain": "e1(2) - e3(4) - e4(6) - e2(3); s meets e4; affine e0 meets e1 and e2",
        "source": "pushforward.py (Esole-Jefferson-Kang 1703.00905 pushforward; Aluffi blow-up Chern class)",
    }
    with open(os.path.join(HERE, "fourfold_invariants.json"), "w") as f:
        json.dump(out, f, indent=1, allow_nan=False, sort_keys=True)
    for k in ("euler_chi_Y4", "int_c2_squared", "pushforward_c2", "height_pairing_b_XX", "pi_star_wX_s",
              "pi_star_wX_c2", "todd_3c2sq_minus_chi", "chi_Y3_6d_symbolic"):
        print(k, out[k])


if __name__ == "__main__":
    main()
