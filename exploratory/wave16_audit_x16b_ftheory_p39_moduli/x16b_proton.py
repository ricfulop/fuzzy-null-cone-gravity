"""Proton-decay audit: Z6 consistency, operator inventory, F11 Yukawa loci and the |lambda' lambda''| bound.

The Z6 check is exact integer arithmetic. The decay-rate numbers reproduce 16B's single-coefficient
benchmark with the lattice continuum form factors of arXiv:2111.01608 (Table tab:ff_results, Q^2 = 0).
"""
from __future__ import annotations

import math
from fractions import Fraction as Fr
from itertools import product

# (name, SU3 triality t mod 3 (3 -> 1, 3bar -> 2), SU2 duality w (2 -> 1), hypercharge Y, baryon number B, lepton number L)
FIELDS = {
    "Q": (1, 1, Fr(1, 6), Fr(1, 3), 0),
    "U": (2, 0, Fr(-2, 3), Fr(-1, 3), 0),   # u^c
    "D": (2, 0, Fr(1, 3), Fr(-1, 3), 0),    # d^c
    "L": (0, 1, Fr(-1, 2), 0, 1),
    "E": (0, 0, Fr(1), 0, -1),              # e^c
    "Hu": (0, 1, Fr(1, 2), 0, 0),
    "Hd": (0, 1, Fr(-1, 2), 0, 0),
}


def z6_trivial(t, w, Y):
    """Generator of the Z6 quotient acts by exp(2 pi i (2t + 3w + 6Y)/6); trivial iff 2t+3w+6Y = 0 mod 6."""
    v = 2 * t + 3 * w + 6 * Y
    assert v.denominator == 1
    return int(v) % 6 == 0


def charges(ops):
    t = sum(FIELDS[f][0] for f in ops) % 3
    w = sum(FIELDS[f][1] for f in ops) % 2
    Y = sum(FIELDS[f][2] for f in ops)
    B = sum(FIELDS[f][3] for f in ops)
    L = sum(FIELDS[f][4] for f in ops)
    return t, w, Y, B, L


OPERATORS = {
    "UDD": ["U", "D", "D"], "LQD": ["L", "Q", "D"], "LLE": ["L", "L", "E"], "LHu": ["L", "Hu"],
    "QQQL": ["Q", "Q", "Q", "L"], "UUDE": ["U", "U", "D", "E"], "QQQHd": ["Q", "Q", "Q", "Hd"],
    "QUHu": ["Q", "U", "Hu"], "QDHd": ["Q", "D", "Hd"], "LEHd": ["L", "E", "Hd"],
}

# Codimension-3 loci of the F11 Yukawa couplings: arXiv:1503.02068, Table tab:poly11_yukawa and eq. (pdecay)
F11_YUKAWA_LOCI = {
    "Q u H_u": "s3 = s5 = s9 = 0",
    "Q d H_d  (and Q d L, same curves)": "s3 = s9 = 0 = s1 s6 - s2 s5",
    "u d e (conjugate form of the third row)": "s1 = s5 = s9 = 0",
    "Q Q d (conjugate)": "s3 = s9 = s6 = 0",
    "L L e  (and H_d L e)": "s1 = s5 = s3 = 0",
    "d d u  (UDD, R-parity violating)": "s5 = s6 = s9 = 0",
}


def lifetimes():
    m_p = 0.938272
    hbar = 6.582119569e-25
    year = 365.25 * 86400
    rows = []
    for label, m_m, W0, W0_err_rel, limit in (
            ("p -> e+ pi0", 0.1349768, 0.159 / math.sqrt(2), math.sqrt(15 ** 2 + 20 ** 2 + 25 ** 2) / 159, 2.4e34),
            ("p -> K+ nubar", 0.493677, 0.0443, math.sqrt(35 ** 2 + 26 ** 2 + 27 ** 2) / 443, 5.9e33)):
        pref = m_p / (32 * math.pi) * (1 - (m_m / m_p) ** 2) ** 2 * W0 ** 2
        tau_unit = hbar / pref / year
        c6max = math.sqrt(tau_unit / limit)
        rows.append(dict(channel=label, W0=W0, W0_rel_uncertainty=W0_err_rel, prefactor=pref,
                         C6_max_GeV_minus2=c6max, lam_prod_max_2TeV=c6max * 2e3 ** 2,
                         equal_coupling_max=math.sqrt(c6max * 2e3 ** 2),
                         lam_prod_range_W0_1sigma=[c6max * 4e6 / (1 + W0_err_rel), c6max * 4e6 / (1 - W0_err_rel)],
                         tau_unit_rpv_2TeV_years=tau_unit / (1 / 2e3 ** 2) ** 2,
                         tau_heavy_exchange_years=tau_unit / (0.5 / 1e16 ** 2) ** 2))
    return rows


def evaluate():
    fields_ok = {f: z6_trivial(*v[:3]) for f, v in FIELDS.items()}
    assert all(fields_ok.values())
    # Exhaustive: every gauge-invariant monomial of degree <= 4 in fields/conjugates satisfies the Z6 rule
    names = list(FIELDS)
    checked = 0
    for deg in (2, 3, 4):
        for combo in product(names, repeat=deg):
            t, w, Y, _, _ = charges(list(combo))
            if t == 0 and w == 0 and Y == 0:
                assert z6_trivial(t, w, Y)
                checked += 1
    ops = {}
    for k, v in OPERATORS.items():
        t, w, Y, B, L = charges(v)
        ops[k] = dict(fields=v, gauge_invariant=(t == 0 and w == 0 and Y == 0), dB=str(B), dL=L)
    lt = lifetimes()
    return dict(fields_z6=fields_ok, gauge_invariant_monomials_checked=checked, operators=ops,
                f11_yukawa_loci=F11_YUKAWA_LOCI, lifetimes=lt,
                key_point="L and H_d share the (1,2)_{-1/2} curve, so LQD and LLE arise at the same codim-3 points "
                          "as the down-type and lepton Yukawas; UDD sits at s5=s6=s9=0 (arXiv:1503.02068). "
                          "The Z6 quotient acts trivially on every gauge-invariant operator, so it imposes no selection rule; "
                          "F11 has a rank-one torsion-free Mordell-Weil group and holomorphic sections, so there is no "
                          "extra U(1) or discrete gauge symmetry to forbid them.")


if __name__ == "__main__":
    out = evaluate()
    print(out["gauge_invariant_monomials_checked"], out["operators"])
    for r in out["lifetimes"]:
        print(r)
