"""Erratum-20 independent cross-checks (X008) -> xcheck.json.

1. Rates: a second implementation in mpmath (50 digits), organized by amplitudes as in X15D
   (2d9ff53 low_energy_audit.py lines 67-70: width = m_p/(32 pi) (1 - r^2)^2 * sum |amplitude|^2),
   with constants typed independently. Agreement required: 1e-9 relative on every BU row and a
   TD sample at identical inputs.
2. Running: running.unification (scipy DOP853, event crossing) versus the verbatim X16B copy
   (fixed-step RK4 plus bisection) at identical inputs; agreement required 1e-6 relative on M_GUT
   and 1e-6 absolute on alpha_GUT^-1.
3. Lattice: own Smith form invariants versus sympy smith_normal_form for P0, B45, C45.
4. Intersection ring: Stanley-Reisner fan reduction versus projective-bundle relations (geometry).
5. Kill reach: Poisson exclusion solved in mpmath (find mu with exp(-mu) = alpha) versus proton.kill_reach.
"""
from __future__ import annotations

import json
import random

import mpmath as mp
import sympy
from sympy.matrices.normalforms import smith_normal_form

import flux as fx
import geometry as geo
import lattice as lt
import proton as pr
import running as rn
import tier_a as ta
import x16b_running_copy as x16

mp.mp.dps = 50

# independently typed constants (PDG 2024 / R006)
MP_ = mp.mpf("0.938272")
MPI0_ = mp.mpf("0.134977")
MK_ = mp.mpf("0.493677")
VUD_ = mp.mpf("0.97373")
VUS_ = mp.mpf("0.2243")
HBAR_ = mp.mpf("6.582119569e-25")
YEAR_ = mp.mpf(31557600)


def lifetime_from_amplitudes(r_meson, amps):
    width = MP_ / (32 * mp.pi) * (1 - r_meson ** 2) ** 2 * sum(a * a for a in amps)
    return HBAR_ / width / YEAR_


def tau_epi_mp(mx, alpha_inv, a_s1, a_s2, w_pi, a_l):
    g2 = 4 * mp.pi / mp.mpf(alpha_inv)
    common = mp.mpf(a_l) * mp.mpf(w_pi) * g2 / mp.mpf(mx) ** 2
    amp_l = common * mp.mpf(a_s1)                       # (e^c)-type operator
    amp_r = common * mp.mpf(a_s2) * (1 + VUD_ ** 2)    # (e)-type operator with the CKM sum
    return lifetime_from_amplitudes(MPI0_ / MP_, (amp_l, amp_r))


def tau_nuk_mp(mx, alpha_inv, a_s1, w1, w2, a_l):
    g2 = 4 * mp.pi / mp.mpf(alpha_inv)
    common = mp.mpf(a_l) * mp.mpf(a_s1) * g2 / mp.mpf(mx) ** 2
    return lifetime_from_amplitudes(MK_ / MP_, (common * VUS_ * mp.mpf(w1), common * VUD_ * mp.mpf(w2)))


def rate_check(rows):
    worst = 0.0
    for r in rows:
        lab = r["hadronic"]
        corner = {c[0]: c for c in pr.hadronic_corners()}[lab]
        _, wpi, w1, w2, al = corner
        a = tau_epi_mp(r["M_X"], r["alpha_inv"], r["A_S1"], r["A_S2"], wpi, al)
        b = tau_nuk_mp(r["M_X"], r["alpha_inv"], r["A_S1"], w1, w2, al)
        worst = max(worst, float(abs(a / mp.mpf(r["tau_epi"]) - 1)), float(abs(b / mp.mpf(r["tau_nuk"]) - 1)))
    return worst


def running_check():
    out = []
    for ms in (1e3, 2e3, 1e4, 1e5):
        mg, ag, a3g, _ = rn.unification(ms)
        b = x16.benchmark(msusy=ms, steps_per_unit=400)
        out.append({"msusy": ms, "M_GUT_own": mg, "M_GUT_x16b": b["M12_GeV"], "rel": abs(mg / b["M12_GeV"] - 1),
                    "alpha_inv_own": ag, "alpha_inv_x16b": b["inv_alpha"][0], "abs": abs(ag - b["inv_alpha"][0])})
    return out


def snf_check():
    out = {}
    for name, spec in (("P0", dict(fx.P0, copy="A")), ("B45", ta.B45), ("C45", ta.C45)):
        gens = lt.lattice_generators(fx.flux_matrix(**{k: spec[k] for k in ("n", "phi5", "phi6")}))
        own = lt.ChargeLattice(gens)
        A = sympy.Matrix([[gens[k][i] for k in range(5)] for i in range(3)])
        D = smith_normal_form(A, domain=sympy.ZZ)
        inv = sorted(abs(int(D[i, i])) for i in range(3))
        own_inv = sorted(abs(int(x)) for x in own.invariants)
        out[name] = {"own": own_inv, "own_order": int(own.order), "sympy_diag": inv,
                     "match": own_inv == inv and int(own.order) == inv[0] * inv[1] * inv[2]}
    return out


def kill_check():
    out = {}
    for k, t90 in (("HK_epi", pr.HK_EPI_90), ("HK_nuk", pr.HK_NUK_90), ("DUNE_nuk", pr.DUNE_NUK_90)):
        alpha = mp.mpf("0.0027") / 30
        mu_kill = mp.findroot(lambda m: mp.e ** (-m) - alpha, 9)
        mu_90 = mp.findroot(lambda m: mp.e ** (-m) - mp.mpf("0.1"), 2)
        ind = mp.mpf(t90) * mu_90 / mu_kill
        own = pr.kill_reach(t90, 0.0027 / 30)
        out[k] = {"own": own, "mp": float(ind), "rel": float(abs(ind / own - 1))}
    return out


def main(path="xcheck.json"):
    bu = pr.route_bu()
    rnd = random.Random(21)
    td = pr.route_td("P0", nrho=4) + pr.route_td("B45", nrho=4)
    sample = bu + rnd.sample(td, min(200, len(td)))
    ring = geo.summary()
    res = {"rates_rows_checked": len(sample), "rates_max_rel_diff": rate_check(sample),
           "running": running_check(), "snf": snf_check(), "kill_reach": kill_check()}
    res["running_max_rel_MGUT"] = max(r["rel"] for r in res["running"])
    res["running_max_abs_alpha_inv"] = max(r["abs"] for r in res["running"])
    res["ring_mismatches"] = ring["ring_mismatches"]
    res["gram_bundle_route_equal"] = ring["gram_M_bundle_route_equal"]
    res["pass"] = (res["rates_max_rel_diff"] < 1e-9 and res["running_max_rel_MGUT"] < 1e-6
                   and res["running_max_abs_alpha_inv"] < 1e-6 and all(v["match"] for v in res["snf"].values())
                   and all(v["rel"] < 1e-12 for v in res["kill_reach"].values())
                   and res["ring_mismatches"] == 0 and res["gram_bundle_route_equal"])
    with open(path, "w") as f:
        json.dump(res, f, indent=1, sort_keys=True, allow_nan=False)
        f.write("\n")
    return res


if __name__ == "__main__":
    r = main()
    print({k: v for k, v in r.items() if k not in ("running",)})
    for x in r["running"]:
        print(x)
