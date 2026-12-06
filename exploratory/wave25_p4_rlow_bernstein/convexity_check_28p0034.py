"""Exact convexity check for the finite window at c1 = 28.0034 (calcite #1198).

Claim. On [28.0033, 28.01] the coefficients of phi are affine in c1 (phi = (1-p)^3 p (c1 + pA + p^2 B) with A and
B affine in c1). So each moment mu_k is affine, and so are Q1_l and the lower polynomial Q2cert_l (K = 200): the
bound Psi uses |c1| + |A| + |B|, whose signs are constant there (c1 > 0, A > 0, B < 0). With the weight
w = (28.0034 - 28.0033) / (28.01 - 28.0033) = 1/67, every coefficient satisfies
    P(28.0034) = (1 - w) P(28.0033) + w P(28.01)    exactly.
Both endpoint polynomials are strictly positive on [0, 1] for l <= 200 (P4 certificates), so the combination is too.

This script checks the identity exactly for a sample of spins, checks the sign conditions at the endpoints, and runs a
mutation (a wrong weight) to show the check can fail. It does not replace the certificates. Read-only; exact Fractions
via p4_core. Usage: python3 -B convexity_check_28p0034.py
"""
import json
import pathlib
import sys
from fractions import Fraction as F

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import p4_core as core  # noqa: E402

C_LO = F(280033, 10000)  # 28.0033
C_HI = F(2801, 100)      # 28.01
C_MID = F(280034, 10000)  # 28.0034
W = (C_MID - C_LO) / (C_HI - C_LO)
SPINS_Q1 = [0, 2, 100, 200]
SPINS_Q2 = [2, 3, 100, 199, 200]


def poly(functional, l, c1):
    if functional == "Q1":
        return list(core.Q1_coeffs(l, c1))
    return list(core.Q2_bounds(l, c1)[0])  # lower polynomial Q2cert, K = 200


def identity_holds(pa, pb, pm, weight):
    n = max(len(pa), len(pb), len(pm))
    pad = lambda p: list(p) + [F(0)] * (n - len(p))
    pa, pb, pm = pad(pa), pad(pb), pad(pm)
    return all(pm[k] == (1 - weight) * pa[k] + weight * pb[k] for k in range(n))


def sign_conditions(c1):
    A, B = core.AB(c1)
    return {"c1_positive": c1 > 0, "A_positive": A > 0, "B_negative": B < 0}


def main():
    checked = {"Q1": [], "Q2": []}
    all_ok = True
    for functional, spins in (("Q1", SPINS_Q1), ("Q2", SPINS_Q2)):
        for l in spins:
            pa = poly(functional, l, C_LO)
            pb = poly(functional, l, C_HI)
            pm = poly(functional, l, C_MID)
            ok = identity_holds(pa, pb, pm, W)
            all_ok = all_ok and ok
            checked[functional].append({"l": l, "identity_exact": ok, "degree": len(pm) - 1})
    # Mutation: the identity must fail with a wrong weight, otherwise the check is vacuous.
    mutant_fails = not identity_holds(poly("Q1", 100, C_LO), poly("Q1", 100, C_HI),
                                      poly("Q1", 100, C_MID), F(1, 2))
    out = {
        "schema": "wave25_p4_convexity_28p0034_v1",
        "weight": str(W),
        "endpoints": {"c1_lo": str(C_LO), "c1_hi": str(C_HI), "c1_mid": str(C_MID)},
        "sign_conditions": {"lo": sign_conditions(C_LO), "hi": sign_conditions(C_HI)},
        "sampled": checked,
        "all_sampled_identities_exact": all_ok,
        "mutation_wrong_weight_fails": mutant_fails,
    }
    sys.stdout.write(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    return 0 if (all_ok and mutant_fails) else 1


if __name__ == "__main__":
    raise SystemExit(main())
