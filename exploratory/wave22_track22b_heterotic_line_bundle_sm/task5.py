"""Task 5 and amendment A03: Yukawa ranks, minimal instanton classes, proton-lifetime conditions, moduli.

Reads results/scan.json, results/task4.json, results/tasks12.json; writes results/task5.json.

Minimal instanton class (amendment A03).  An operator O of S(U(1)^5) charge q that is EXACT-allowed
but PERTP-forbidden can appear in W only multiplied by a worldsheet-instanton factor exp(-T.w) for an
effective curve class w of X/Gamma.  That factor carries charge sigma * (k_a . w)_a, where
sigma = +1 is the convention of arXiv:2507.03076 Table I (Phi^i = exp(-T^i) has charge
(k^i_1..k^i_5) when 10_{e_a} <- H^1(L_a), the sector map used here) and sigma = -1 is reported
as a sign-convention sensitivity check.  We search
    w in D4* intersected with the closed orthant  (H_2(X/Gamma,Z)_free in upstairs coordinates;
    the Mori cone of X/Gamma is the orthant because the upstairs Mori cone is),
with  q + sigma (k.w)  PERTP-allowed by the vacuum's VEV set, and minimise  t.w  at the vacuum's
Kahler point t.  Classes with integer w are images of upstairs curves; half-integer classes need a
Gamma-invariant curve and are flagged.  Charges reachable only with the universal-axion vector A
(gauge or NS5 instantons, action 2 pi / alpha_GUT ~ 157) are flagged "dilaton-suppressed".
Pfaffians are assumed non-vanishing (as in 2507.03076); a vanishing Pfaffian only helps proton
stability.
"""
from __future__ import annotations

import json
import math
import os
import sys
from fractions import Fraction
from itertools import product

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from candidates import AGLP_7862_Z2Z2, BCL_V0  # noqa: E402
from exact_linalg import in_lattice  # noqa: E402
from geometry import dijk_full, slope_vector  # noqa: E402
from selection import (anomaly_vector, bipartite_rank, collect, expand_fields, hd_scenarios,  # noqa: E402
                       instanton_lattice_rows, lattice, operator_instances, pert_allowed)
from task4 import singlet_edges  # noqa: E402
from task4b import edge_charge  # noqa: E402

NMAX = 12          # search 2 w_i in [0, NMAX]
OPS = ("QLd", "LLe", "udd", "LHu", "QQQL", "udue", "Yu", "Yd", "Ye", "mu")
DFULL = dijk_full({(0, 1, 2): 2, (0, 1, 3): 2, (0, 2, 3): 2, (1, 2, 3): 2}, 4)

# ---- labelled physical inputs (assumptions are named; see report.md) -------------------------
SK_EPI0_YR = 2.4e34       # Super-K p -> e+ pi0, 90% CL, arXiv:2010.16098
SK_NUK_YR = 5.9e33        # Super-K p -> nu K+, 90% CL, arXiv:1408.1195
# hep-ph/0406039 eq. (6.110): |lambda'_{l1k} lambda''_{11k}| < (2-3)e-27 (m_dR/100 GeV)^2 (p -> pi0 l+)
#                                   |lambda'_{i2k} lambda''_{11k}| < 3e-27   (m_dR/100 GeV)^2 (p -> K+ nu)
RPV_PRODUCT_BOUND_100GEV = 2e-27
# hep-ph/0406039 p.49: QQQL coefficient (kappa_1)_{112l} < O(1e-7) for TeV superpartners, cutoff 1e19 GeV
QQQL_COEFF_BOUND_PLANCK = 1e-7
PLANCK_CUTOFF_GEV = 1e19
ALPHA_GUT = 1.0 / 25.0    # assumption A-alpha
M_PROTON_GEV = 0.938272
HBAR_GEV_S = 6.582119569e-25
SEC_PER_YR = 3.15576e7


def kappa_point_slopes(ks, t):
    s = slope_vector(DFULL, t)
    return [sum(x * y for x, y in zip(s, k)) for k in ks]


def lattice_classes(t, nmax=NMAX):
    """All w in D4* with 0 <= 2 w_i <= nmax, sorted by t.w (exact)."""
    out = []
    for n in product(range(nmax + 1), repeat=4):
        if len({x % 2 for x in n}) != 1:
            continue
        if not any(n):
            continue
        w = tuple(Fraction(x, 2) for x in n)
        out.append((sum(Fraction(a) * b for a, b in zip(t, w)) if all(isinstance(a, Fraction) for a in t)
                    else sum(float(a) * float(b) for a, b in zip(t, w)), w))
    out.sort(key=lambda x: (x[0], x[1]))
    return out


def inst_charge(ks, w, sigma):
    v = []
    for k in ks:
        x = sum(Fraction(ki) * wi for ki, wi in zip(k, w))
        if x.denominator != 1:
            return None
        v.append(sigma * int(x))
    return tuple(v)


def minimal_class(q, ks, vevs, classes, A):
    """Minimal-t.w effective class making q + sigma k.w PERTP-allowed, both signs; dilaton flag."""
    res = {}
    if pert_allowed(q, vevs):
        return {"perturbative": True}
    for sigma in (1, -1):
        best = None
        for tw, w in classes:
            c = inst_charge(ks, w, sigma)
            if c is None:
                continue
            if pert_allowed(tuple(a + b for a, b in zip(q, c)), vevs):
                best = {"w": [str(x) for x in w], "t_dot_w": str(tw), "integer_class": all(x.denominator == 1 for x in w)}
                break
        if best is None:
            # dilaton-suppressed?  allow m A, |m| <= 2, with the worldsheet class
            for m in (1, -1, 2, -2):
                for tw, w in classes[:400]:
                    c = inst_charge(ks, w, sigma)
                    if c is None:
                        continue
                    qq = tuple(a + b + m * x for a, b, x in zip(q, c, A))
                    if pert_allowed(qq, vevs):
                        best = {"w": [str(x) for x in w], "t_dot_w": str(tw), "dilaton_power": m,
                                "note": "needs universal-axion factor exp(-|m| S), action ~ 2 pi |m| / alpha_GUT"}
                        break
                if best:
                    break
        res["sigma_plus" if sigma == 1 else "sigma_minus"] = best
    res["perturbative"] = False
    return res


def exact_rank(pattern):
    return bipartite_rank(pattern)


def yukawa_tables(fields, hd, vevs, hnf):
    tens, fivebars, fives, _ = collect(fields)
    Q = expand_fields({s: d["Q"] for s, d in tens.items() if d["Q"]})
    U = expand_fields({s: d["u"] for s, d in tens.items() if d["u"]})
    D = expand_fields({s: d["T"] for s, d in fivebars.items() if d["T"]})
    HU = [s for s, d in fives.items() if d["D"]]

    def add(*vs):
        return tuple(sum(x) for x in zip(*vs))

    out = {}
    for h in HU:
        out["Yu_pert"] = exact_rank([[pert_allowed(add(q, u, h), vevs) for u in U] for q in Q])
        out["Yu_exact"] = exact_rank([[in_lattice(list(add(q, u, h)), hnf) for u in U] for q in Q])
    out["Yd_pert"] = exact_rank([[pert_allowed(add(q, hd, d), vevs) for d in D] for q in Q])
    out["Yd_exact"] = exact_rank([[in_lattice(list(add(q, hd, d)), hnf) for d in D] for q in Q])
    return out


def analyse_vacuum(name, ks, fields, hd, vev_edges, t, label):
    vevs = tuple(edge_charge(*e) for e in vev_edges)
    inst = instanton_lattice_rows(ks)
    A = anomaly_vector(fields)
    hnf = lattice(inst + [A] + list(vevs))
    ops = operator_instances(fields, hd)
    classes = lattice_classes(t)
    per_op = {}
    for op in OPS:
        rows = []
        seen = set()
        for sec, q in ops[op]:
            if q in seen:
                continue
            seen.add(q)
            if not in_lattice(list(q), hnf):
                rows.append({"charge": list(q), "exact_allowed": False})
                continue
            mc = minimal_class(q, ks, vevs, classes, A)
            rows.append({"charge": list(q), "exact_allowed": True, **mc})
        per_op[op] = rows
    return {"model": name, "label": label, "vev_edges_0indexed": [list(e) for e in vev_edges],
            "vev_charges": [list(v) for v in vevs], "hd": list(hd),
            "kahler_point": [str(x) for x in t], "slopes_at_point": [str(x) for x in kappa_point_slopes(ks, t)],
            "operators": per_op, "yukawa": yukawa_tables(fields, hd, vevs, hnf)}


def min_tw(rows, sigma_key):
    """Smallest t.w over the instances of one operator class (None if none needs/admits one)."""
    vals = []
    for r in rows:
        if not r.get("exact_allowed"):
            continue
        if r.get("perturbative"):
            return Fraction(0)
        b = r.get(sigma_key)
        if b and "dilaton_power" not in b:
            vals.append(Fraction(b["t_dot_w"]))
    return min(vals) if vals else None


def proton_conditions(vac, m_squark_gev=1000.0, cutoff_gev=1.0e16):
    """Required overall Kahler scale lambda (t_string = lambda * t_hat) from Super-K, per sign convention.

    Assumptions (labelled in report.md): A-P1 Pfaffian and Kahler-normalisation factors O(1);
    A-P2 singlet-VEV insertion factors set to 1 (worst case); A-P3 squark mass m_squark;
    A-P4 dimension-5 cutoff = compactification scale cutoff_gev; A-P5 worldsheet action of class w
    is  lambda * t_hat . w  in string units.
    """
    bound_dim4 = RPV_PRODUCT_BOUND_100GEV * (m_squark_gev / 100.0) ** 2
    S_dim4 = -math.log(bound_dim4)
    bound_dim5 = QQQL_COEFF_BOUND_PLANCK * cutoff_gev / PLANCK_CUTOFF_GEV
    S_dim5 = -math.log(bound_dim5)
    out = {"m_squark_GeV": m_squark_gev, "dim5_cutoff_GeV": cutoff_gev,
           "required_action_dim4_product": S_dim4, "required_action_dim5": S_dim5}
    for key in ("sigma_plus", "sigma_minus"):
        ops = vac["operators"]
        lq = min_tw(ops["QLd"], key)
        lu = min_tw(ops["udd"], key)
        l5 = min_tw(ops["QQQL"], key)
        r = {"tw_QLd": None if lq is None else str(lq), "tw_udd": None if lu is None else str(lu),
             "tw_QQQL": None if l5 is None else str(l5)}
        if lq is not None and lu is not None:
            tot = float(lq + lu)
            r["dim4_channel"] = "tree-level d_R-squark exchange, p -> e+ pi0 / K+ nubar (lambda' lambda'')"
            r["lambda_min_dim4"] = (S_dim4 / tot) if tot > 0 else math.inf
        else:
            r["dim4_channel"] = "QLd x udd product not generated by effective worldsheet instantons"
            r["lambda_min_dim4"] = 0.0
        if l5 is not None:
            r["lambda_min_dim5"] = (S_dim5 / float(l5)) if l5 > 0 else math.inf
        else:
            r["lambda_min_dim5"] = 0.0
        out[key] = r
    return out


def dim6_lifetime_years(m_x_gev):
    """Order-of-magnitude gauge-mediated p -> e+ pi0: tau ~ M_X^4 / (alpha_GUT^2 m_p^5); hadronic and RG factors = 1."""
    inv_gev = m_x_gev ** 4 / (ALPHA_GUT ** 2 * M_PROTON_GEV ** 5)
    return inv_gev * HBAR_GEV_S / SEC_PER_YR


def m_x_min_gev(tau_yr):
    return (tau_yr * SEC_PER_YR / HBAR_GEV_S * ALPHA_GUT ** 2 * M_PROTON_GEV ** 5) ** 0.25


def moduli_counts(fields):
    n_sing = sum(f["mult"] for f in fields if f["kind"] == "1")
    sectors = sorted({tuple(f["charge"]) for f in fields if f["kind"] == "1" and f["mult"] > 0})
    return {"h11_down": 4, "h21_down": 20, "bundle_singlets_downstairs": n_sing,
            "singlet_sectors": [list(s) for s in sectors]}


def main():
    with open(os.path.join(HERE, "results", "scan.json")) as fh:
        scan = json.load(fh)
    with open(os.path.join(HERE, "results", "task4.json")) as fh:
        t4 = json.load(fh)
    models = dict(AGLP_7862_Z2Z2)
    models["bcl_v0"] = BCL_V0
    one = [Fraction(1)] * 4
    res = {"conventions": __doc__.strip().splitlines()[0], "yukawa_frozen_rule": {}, "moduli": {}, "vacua": {}}
    # (1) frozen Task 5 rule: Yukawa ranks under PERT0 and PERTP(P_max) for every C2-PASS model
    for name, ks in models.items():
        passes = scan[name]["c2_pass_configs"]
        if not passes:
            res["yukawa_frozen_rule"][name] = "no C2-PASS configuration"
            continue
        spec = t4[name]["specified_vacuum"]["config_index"]
        fields = passes[spec]["fields"]
        tens, fivebars, fives, singlets = collect(fields)
        entry = {}
        pmax = [tuple(p) for p in t4[name]["specified_detail"]["P_max"]]
        inst = instanton_lattice_rows(ks)
        A = anomaly_vector(fields)
        for hd in sorted(hd_scenarios(fivebars)):
            hnf0 = lattice(inst + [A])
            hnfm = lattice(inst + [A] + pmax)
            y0 = yukawa_tables(fields, hd, (), hnf0)
            ym = yukawa_tables(fields, hd, tuple(pmax), hnfm)
            entry[str(list(hd))] = {"PERT0": y0, "PERTP_Pmax": ym}
        res["yukawa_frozen_rule"][name] = entry
        res["moduli"][name] = moduli_counts(fields)
    # (2) instanton classes and proton conditions in the vacua of interest
    pub = scan["bcl_v0"]["published_config"]["fields"]
    t_bcl = [Fraction(2), Fraction(1), Fraction(3), Fraction(2, 3)]
    vac_list = [
        ("bcl_na_monad", "bcl_v0", BCL_V0, pub, (0, 1, 0, 1, 0), [(1, 0), (3, 0), (3, 2)], t_bcl,
         "BCL S(U(4)xU(1)) locus, monad VEVs 1_{2,1},1_{4,1},1_{4,3} (BCL labels)"),
        ("bcl_v0_P0", "bcl_v0", BCL_V0, pub, (0, 1, 0, 1, 0), [], one,
         "BCL-V0 Abelian locus, P = empty (massless U(1)_theta; not realistic)"),
    ]
    m8_spec = t4["m8"]["specified_vacuum"]["config_index"]
    m8_fields = scan["m8"]["c2_pass_configs"][m8_spec]["fields"]
    t_m8 = [Fraction(1), Fraction(1), Fraction(1), Fraction(1, 2)]
    vac_list.append(("m8_theta_broken", "m8", AGLP_7862_Z2Z2["m8"], m8_fields, (0, 0, 1, 1, 0), [(2, 4), (3, 4)],
                     t_m8, "m8 theta-broken vacuum S = {e3-e5, e4-e5} (1-indexed), the only tier-A PASS of the A02 scan"))
    vac_list.append(("m8_P0", "m8", AGLP_7862_Z2Z2["m8"], m8_fields, (0, 0, 1, 1, 0), [], one,
                     "m8 Abelian locus, P = empty (massless U(1)_theta; not realistic)"))
    for key, name, ks, fields, hd, edges, t, label in vac_list:
        v = analyse_vacuum(name, ks, fields, hd, edges, t, label)
        v["proton"] = proton_conditions(v)
        res["vacua"][key] = v
    # m8 theta-broken D-flatness at t_m8: mu = -c1 q(e3-e5) - c2 q(e4-e5) with c > 0
    mu = kappa_point_slopes(AGLP_7862_Z2Z2["m8"], t_m8)
    res["vacua"]["m8_theta_broken"]["dflat_at_point"] = {
        "mu": [str(x) for x in mu], "c": [str(-mu[2]), str(-mu[3])],
        "ok": mu[0] == 0 and mu[1] == 0 and mu[2] < 0 and mu[3] < 0 and mu[4] == -(mu[2] + mu[3])}
    # (3) dimension-6 gauge channel (order of magnitude)
    res["dim6"] = {"formula": "tau ~ M_X^4 / (alpha_GUT^2 m_p^5), hadronic matrix element and RG factors = 1",
                   "alpha_GUT": ALPHA_GUT, "M_X_min_GeV_for_SK_epi0": m_x_min_gev(SK_EPI0_YR),
                   "tau_yr_at_M_X_1e16": dim6_lifetime_years(1e16), "SK_epi0_yr": SK_EPI0_YR, "SK_nuK_yr": SK_NUK_YR}
    res["unification_thresholds"] = [
        "Wilson-line splitting: X/Y and triplet KK towers split from doublets at the compactification scale 1/R",
        "hidden-sector bundle and M5-brane moduli (c2(TX) - c2(V) > 0 must be filled; threshold depends on that choice)",
        "singlet VEVs of the theta-breaking vacuum (scale set by FI/D-terms at the Kahler point; unknown)",
        "massive S(U(1)^5) vector multiplets at the Green-Schwarz mass scale",
        "heavy vector-like pairs lifted by singlet VEVs (none required in C2-PASS configurations)",
        "Kahler-moduli dependent one-loop threshold (Kaplunovsky-Louis type); no numerical claim made",
    ]
    res["stabilization_literature"] = {
        "1102.0011": "three-stage heterotic moduli stabilization scenario; no complete example; bundle moduli not addressed",
        "1304.2704": "vacuum varieties: holomorphic bundles fix complex-structure moduli (verified ID)",
        "1107.5076": "stabilizing complex structure moduli with holomorphic bundles (verified ID)",
        "1906.09373": "jumping spectra and topological vanishing of Yukawa couplings (17.9% of allowed couplings vanish)",
        "1512.05322": "holomorphic Yukawas on the tetraquadric; type-1 x type-1 x type-1 couplings vanish (Sec. 2.4)",
        "2402.01615": "numerical physical up-Yukawas for a tetraquadric Z2xZ2 line bundle model; ~half a day per moduli point on one 12-core CPU",
    }
    with open(os.path.join(HERE, "results", "task5.json"), "w") as fh:
        json.dump(res, fh, indent=0, sort_keys=True, allow_nan=False)
    for k, v in res["vacua"].items():
        print(k, v["label"])
        print("   yukawa", v["yukawa"], "slopes", v["slopes_at_point"])
        for op in ("QLd", "udd", "LLe", "QQQL", "udue", "Yu", "Yd", "mu"):
            rows = v["operators"][op]
            print("   ", op, [(r["charge"], r.get("perturbative"), (r.get("sigma_plus") or {}).get("w"),
                               (r.get("sigma_minus") or {}).get("w")) for r in rows if r["exact_allowed"]][:4])
        print("   proton", json.dumps(v["proton"]))
    print("dflat m8", res["vacua"]["m8_theta_broken"]["dflat_at_point"])
    print("dim6", res["dim6"])
    for n, e in res["yukawa_frozen_rule"].items():
        print(n, e)
    for n, e in res["moduli"].items():
        print(n, e["bundle_singlets_downstairs"], e["singlet_sectors"])


if __name__ == "__main__":
    main()
