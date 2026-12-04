"""Independent gain-disk derivation and D_need table (Probe 4, V1).

The wall Cayley map is R_w = (1 - Z)/(1 + Z). A loop with exterior gain G > 1
is stable at one frequency iff G |R_w(Z)| <= 1. This file derives the disk in
the Z plane with SymPy, inverts every archived X19E MST gain with 50-digit
arithmetic, and compares the result with the 84 rows Track 20E froze.
"""

import csv
import io
from fractions import Fraction

import mpmath as mp
import sympy as sp

from common import F19E, F20E, FX19E, PRE_20E, T19E, X19E, blob, pinned_json

mp.mp.dps = 50

SPIN_LABEL = {
    ("GW150914", "median"): "GW150914",
    ("GW190519_153544", "median"): "GW190519_153544",
    ("GW250114_082203", "median"): "GW250114_median",
    ("GW250114_082203", "spin_hi_mass_hi"): "GW250114_spin_hi",
    ("GW250114_082203", "spin_hi_mass_lo"): "GW250114_spin_hi",
    ("GW250114_082203", "spin_lo_mass_hi"): "GW250114_spin_lo",
    ("GW250114_082203", "spin_lo_mass_lo"): "GW250114_spin_lo",
}
PROXY = 0.9704954694189286  # 20E frozen historical comparison proxy (floor section)


def symbolic():
    """Return the exact identities behind the gain disk and the Lambda window."""
    G = sp.symbols("G", positive=True)
    x, y, lam, a, b, d = sp.symbols("x y Lambda a b d", real=True)
    r = 1 / G
    lhs = ((1 - x)**2 + y**2) - r**2 * ((1 + x)**2 + y**2)
    C = (G**2 + 1) / (G**2 - 1)
    disk = (1 - r**2) * ((x - C)**2 + y**2 - (C**2 - 1))
    D = (G - 1) / (G + 1)
    radius = sp.sqrt(C**2 - 1)
    checks = {
        "modulus_condition_equals_disk": sp.simplify(sp.expand(lhs - disk)) == 0,
        "radius_squared_is_4G2_over_(G2-1)2": sp.simplify(C**2 - 1 - 4*G**2/(G**2 - 1)**2) == 0,
        "left_end_is_D": sp.simplify(sp.radsimp(C - 2*G/(G**2 - 1) - D)) == 0,
        "right_end_is_1_over_D": sp.simplify(C + 2*G/(G**2 - 1) - 1/D) == 0,
        "C_from_D": sp.simplify(C - (1 + D**2)/(2*D)) == 0,
        "radius_from_D": sp.simplify(2*G/(G**2 - 1) - (1 - D**2)/(2*D)) == 0,
    }
    # Minimal real part needed at reactance y: x_min = C - sqrt(C^2 - 1 - y^2).
    Dsym = sp.symbols("D", positive=True)
    Cd = (1 + Dsym**2) / (2*Dsym)
    xmin = Cd - sp.sqrt(Cd**2 - 1 - y**2)
    ok = True
    for value in (sp.Rational(1, 3), sp.Rational(1, 1000), sp.Rational(3, 1000000)):
        series = sp.series(xmin.subs(Dsym, value), y, 0, 4).removeO()
        ok = ok and sp.simplify(series - (value + value*y**2/(1 - value**2))) == 0
    checks["xmin_small_reactance"] = ok
    # Lambda window for Z = d + Lambda (a + i b): (d + Lambda a - C)^2 + Lambda^2 b^2 <= C^2 - 1.
    quad = sp.expand((d + lam*a - Cd)**2 + lam**2*b**2 - (Cd**2 - 1))
    coeffs = sp.Poly(quad, lam).all_coeffs()
    checks["lambda_window_quadratic"] = [sp.simplify(c) for c in coeffs] == [
        a**2 + b**2, sp.simplify(2*a*(d - Cd)), sp.simplify(d**2 - 2*d*Cd + 1)]
    # Cayley difference: R(z1) - R(z2) = -2 (z1 - z2)/((1 + z1)(1 + z2)).
    z1, z2 = sp.symbols("z1 z2")
    R = lambda z: (1 - z)/(1 + z)  # noqa: E731
    checks["cayley_difference_identity"] = sp.simplify(
        R(z1) - R(z2) + 2*(z1 - z2)/((1 + z1)*(1 + z2))) == 0
    return {k: bool(v) for k, v in checks.items()}


@mp.workdps(50)
def d_need(gain):
    g = mp.mpf(gain)
    return (g - 1) / (g + 1)


def exact_d_need(gain):
    """Exact rational inversion of the binary64 gain."""
    g = Fraction(gain)
    return (g - 1) / (g + 1)


@mp.workdps(50)
def triangle_hilbert_max():
    """Maximum of |PV int tri(s)/(u - s) ds| over real u (normalized height-1 triangle)."""
    f = lambda u: (u + 1)*mp.log(abs(u + 1)) - 2*u*mp.log(abs(u)) + (u - 1)*mp.log(abs(u - 1))  # noqa: E731
    u0 = 1 / mp.sqrt(2)
    fprime = lambda u: mp.log(abs(u*u - 1)) - 2*mp.log(abs(u))  # noqa: E731
    return {"argmax": float(u0), "derivative_at_argmax": float(fprime(u0)),
            "max": float(f(u0)), "bound_used_by_20E_over_h": 2.0,
            "ratio_to_real_peak_pi": float(f(u0) / mp.pi)}


def tables():
    gains = pinned_json(X19E, FX19E + "kerr_gains_own.json")
    pre = pinned_json(PRE_20E, F20E + "prereg_20e.json")
    per_mode = {}
    for label, spin in gains["spins"].items():
        for mode, rec in spin["modes"].items():
            sampled = [s for s in rec["samples"]] + [rec["band_max"], rec["near_bottom"],
                                                    rec["near_corotation"]]
            per_mode[(label, mode)] = {
                "spin": spin["a"], "Omega_H": spin["Omega_H"],
                "gain_witness": rec["best_gain"], "fraction_witness": rec["best_fraction"],
                "gain_band": rec["band_max"]["gain"], "fraction_band": rec["band_max"]["fraction"],
                "D_witness": float(d_need(rec["best_gain"])),
                "D_band": float(d_need(rec["band_max"]["gain"])),
                "D_sampled_max": float(max(d_need(s["gain"]) for s in sampled)),
                "sampled": sorted((s["fraction"], s["gain"]) for s in sampled),
            }
    # Compare with the 84 frozen rows.
    worst = {"D_need_witness": 0.0, "D_need_band_estimate": 0.0, "D_need_guarded_fail": 0.0,
             "gain_witness": 0.0, "gain_band_estimate": 0.0}
    rows = pre["D_need"]["rows"]
    for row in rows:
        mine = per_mode[(SPIN_LABEL[(row["event"], row["draw"])], f"{row['ell']},{row['m']}")]
        pairs = {"D_need_witness": mine["D_witness"], "D_need_band_estimate": mine["D_band"],
                 "D_need_guarded_fail": float(d_need(mine["gain_witness"] - 5e-10)),
                 "gain_witness": mine["gain_witness"], "gain_band_estimate": mine["gain_band"]}
        for key, value in pairs.items():
            worst[key] = max(worst[key], abs(value - row[key]) / abs(value))
    # 19E ODE witness gains: with Re Z = 0 at the witness, |R_w| = 1 and the loop is the barrier.
    text = blob(T19E, F19E + "response.csv").decode()
    ode = {}
    for r in csv.DictReader(io.StringIO(text)):
        if float(r["witness_ReZ"]) == 0.0:
            key = (SPIN_LABEL[(r["event"], r["draw"])], f"{r['ell']},{r['m']}")
            ode.setdefault(key, set()).add(float(r["witness_loop_gain"]))
    ode_delta = max(abs(g - per_mode[k]["gain_witness"]) for k, vals in ode.items() for g in vals)
    medians = []
    for event in ("GW150914", "GW190519_153544", "GW250114_median"):
        for mode in ("2,2", "2,1", "3,3"):
            rec = per_mode[(event, mode)]
            medians.append({"event": event, "mode": mode, "gain_witness": rec["gain_witness"],
                            "D_witness": rec["D_witness"], "gain_band": rec["gain_band"],
                            "D_band": rec["D_band"], "D_sampled_max": rec["D_sampled_max"]})
    weakest = min(per_mode.items(), key=lambda kv: kv[1]["D_witness"])
    largest = max(per_mode.items(), key=lambda kv: kv[1]["D_band"])
    proxy_window_top = (1 - PROXY) / (1 + PROXY)
    return {
        "per_mode": {f"{k[0]}|{k[1]}": {kk: vv for kk, vv in v.items() if kk != "sampled"}
                     for k, v in sorted(per_mode.items())},
        "sampled_gains": {f"{k[0]}|{k[1]}": v["sampled"] for k, v in sorted(per_mode.items())},
        "nine_medians": medians,
        "weakest_witness": {"key": "|".join(weakest[0]), "D": weakest[1]["D_witness"]},
        "largest_band": {"key": "|".join(largest[0]), "D": largest[1]["D_band"]},
        "frozen_rows_compared": len(rows),
        "max_relative_difference_vs_20E_rows": worst,
        "ode_rows_with_zero_witness_ReZ_keys": len(ode),
        "max_abs_witness_gain_difference_vs_19E_ode": ode_delta,
        "exact_rational_check_weakest": float(exact_d_need(weakest[1]["gain_witness"])),
        "weak_absorber_proxy_top": proxy_window_top,
        "contact_0.003_abs_R": (1 - 0.003) / (1 + 0.003),
        "all_sampled_gains_above_one": all(g > 1 for v in per_mode.values() for _, g in v["sampled"]),
    }


def run():
    return {"symbolic": symbolic(), "triangle_hilbert": triangle_hilbert_max(), **tables()}


if __name__ == "__main__":
    from common import dumps
    print(dumps(run()))
