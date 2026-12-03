"""Audit X18A cross-check with the Track 18B method (commit 159077e, itself under audit):
fibral-section and other toric-class surfaces V(sigma) that lie in Y only on tuned
members.  For every toric 3-face sigma of the Sage 410 fivefold, record x.V(sigma) for
the unique three-family flux, its odd-primary denominator part, and the tuning cost:
the anticanonical monomials that do not vanish on V(sigma) (their coefficients must be
switched off for V(sigma) to lie in Y).  V(sigma) is a witness only on a smooth tuned
member; smoothness of tuned members is tested separately (smooth_check.py --tune).
Writes fibral.json.
"""
import json
from fractions import Fraction as Fr
from pathlib import Path

from audit_flux import T, strata_screen
from core import Core
from fivefold import B_EXC, B_FIBER
from lift import unique_flux
from ring import mul

HERE = Path(__file__).resolve().parent


def odd_part(n):
    while n % 2 == 0:
        n //= 2
    return n


def factor(n):
    out, p = [], 2
    while p * p <= n:
        while n % p == 0:
            out.append(p)
            n //= p
        p += 1
    if n > 1:
        out.append(n)
    return out


def bi_of(e):
    fib = (e["x"], e["t"], e["y"], e["s"])
    hits = [i for i, f in B_FIBER.items() if f == fib]
    return hits[0]


def run(w2=4, w3=6):
    c = Core(w2, w3, 410)
    G = unique_flux(c)
    ch = c.amb.chern_Y()
    m = c.m
    exps = [m.cox_exponents(p) for p in m.anticanonical_points()]
    faces3 = sorted(sorted(f) for f in m.fan.faces if len(f) == 3)
    rows = []
    for f in faces3:
        live = [e for e in exps if sum(e[n] for n in f) == 0]
        cls = T(*f)
        x = c.pair(G, c.pair_vec_X(cls)) + c.amb.integrate_X(mul(cls, ch[2])) / 2
        kind = ("fibral-section" if ("e1" in f or "f1" in f or "f2" in f) and ("s" in f or "x" in f or "y" in f)
                else "other")
        rows.append({"face": f, "kind": kind, "x": str(x), "x_integral": x.denominator == 1,
                     "denominator_factors": factor(x.denominator), "odd_primary_denominator": odd_part(x.denominator),
                     "n_monomials_to_switch_off": len(live),
                     "coefficients_to_switch_off": sorted({bi_of(e) for e in live})})
    frac = [r for r in rows if not r["x_integral"]]
    out = {"W2_W3": [w2, w3], "n_toric_3faces": len(rows),
           "n_fractional": len(frac),
           "n_fractional_contained_generically": sum(1 for r in frac if r["n_monomials_to_switch_off"] == 0),
           "fibral_section_fractional": [r for r in frac if r["kind"] == "fibral-section"],
           "odd_primary_detected_by_fibral_section": sorted({r["odd_primary_denominator"] for r in frac
                                                              if r["kind"] == "fibral-section"} - {1}),
           "cheapest_tuned_fibral_section": sorted([r for r in frac if r["kind"] == "fibral-section"],
                                                   key=lambda r: r["n_monomials_to_switch_off"])[:5],
           "faces": rows}
    return out


if __name__ == "__main__":
    res = {"410_4_6": run(4, 6), "410_2_3": run(2, 3),
           "method_source": "Track 18B commit 159077e (fibral-section surfaces; under audit X18B)"}
    (HERE / "fibral.json").write_text(json.dumps(res, indent=1, allow_nan=False, sort_keys=True) + "\n")
    for k in ("410_4_6", "410_2_3"):
        r = res[k]
        print(k, r["n_toric_3faces"], "fractional", r["n_fractional"], "generic", r["n_fractional_contained_generically"],
              "odd primary via fibral-section", r["odd_primary_detected_by_fibral_section"])
        for row in r["cheapest_tuned_fibral_section"]:
            print("   ", row["face"], row["x"], row["denominator_factors"], "switch off", row["n_monomials_to_switch_off"],
                  row["coefficients_to_switch_off"])
