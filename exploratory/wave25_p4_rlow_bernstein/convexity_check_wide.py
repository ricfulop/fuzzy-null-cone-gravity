"""Exact convexity check on the closed interval [27.9, 30] for the finite window (calcite #1210).

Endpoints: c1 = 27.9 (control C1, 300 of 300 CERTIFIED) and c1 = 30 (ladder, 300 of 300 CERTIFIED), with K = 200
and l <= 200. A and B are affine in c1. Their signs are fixed on the interval when they hold at both ends:
A(27.9) = 6771/80 > 0, B(27.9) = -20223/80 < 0, A(30) = 285/4 > 0, B(30) = -945/4 < 0. So for c1 in [27.9, 30],
each Q1_l and Q2cert_l satisfies P(c1) = (1 - w) P(27.9) + w P(30), exactly, with w = (c1 - 27.9) / 2.1.

The script checks the identity exactly on sampled spins at c1 = 28.0034 (w = 517/10500), 28.5 and 29.3, checks the
sign conditions at both ends, and shows that a wrong weight fails. It imports the helpers in
convexity_check_28p0034.py. It is a finite-spin statement only. Usage: python3 -B convexity_check_wide.py
"""
import json
import pathlib
import sys
from fractions import Fraction as F

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import convexity_check_28p0034 as narrow  # noqa: E402
import p4_core as core  # noqa: E402

LO = F(279, 10)  # 27.9, control C1
HI = F(30)       # 30, ladder
SAMPLES = [F(280034, 10000), F(285, 10), F(293, 10)]  # 28.0034, 28.5, 29.3
SPINS_Q1 = [0, 2, 100, 200]
SPINS_Q2 = [2, 3, 100, 199, 200]


def weight(c1):
    return (c1 - LO) / (HI - LO)


def main():
    samples = []
    identities_ok = True
    for c in SAMPLES:
        w = weight(c)
        n = 0
        ok_count = 0
        for functional, spins in (("Q1", SPINS_Q1), ("Q2", SPINS_Q2)):
            for l in spins:
                pa = narrow.poly(functional, l, LO)
                pb = narrow.poly(functional, l, HI)
                pm = narrow.poly(functional, l, c)
                ok = narrow.identity_holds(pa, pb, pm, w)
                identities_ok = identities_ok and ok
                n += 1
                ok_count += int(ok)
        samples.append({"c1": str(c), "weight": str(w), "checked": n, "exact": ok_count})
    mutant_fails = not narrow.identity_holds(
        narrow.poly("Q1", 100, LO), narrow.poly("Q1", 100, HI), narrow.poly("Q1", 100, SAMPLES[1]), F(1, 2))
    signs = {"lo": narrow.sign_conditions(LO), "hi": narrow.sign_conditions(HI)}
    signs_ok = all(v for side in signs.values() for v in side.values())
    out = {
        "schema": "wave25_p4_convexity_wide_v1",
        "endpoints": {"c1_lo": str(LO), "c1_hi": str(HI)},
        "A_B_at_endpoints": {str(c): {"A": str(core.AB(c)[0]), "B": str(core.AB(c)[1])} for c in (LO, HI)},
        "sign_conditions": signs,
        "samples": samples,
        "all_sampled_identities_exact": identities_ok,
        "mutation_wrong_weight_fails": mutant_fails,
    }
    sys.stdout.write(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    return 0 if (identities_ok and mutant_fails and signs_ok) else 1


if __name__ == "__main__":
    raise SystemExit(main())
