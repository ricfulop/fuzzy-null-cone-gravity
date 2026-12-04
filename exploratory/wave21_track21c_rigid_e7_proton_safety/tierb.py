"""Tier B assembly (Tasks 2 and 3): routes B1-B5 for P0, B45, C45 (AMD001) -> tier_b.json.

Rules applied verbatim from decisions.tsv: S005 (triplet masses), S006 (mu spurions), R009 (band),
R010 (dimension-4 coefficient model, prefactor band), R011 (dimension 5), M001/M002 (region),
X001 (tier B), X004/X005 (observable map, kill reach), X006 (recommendations).
"""
from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction as Fr

import flux as fx
import geometry as geo
import instantons as ins
import lattice as lt
import moduli as md
import proton as pr
import running as rn
import tier_a as ta

COSETS = {"P0": dict(fx.P0, copy="A"), "B45": ta.B45, "C45": ta.C45}
A_BAND = (1e-3, 1e3)                          # R010 prefactor band (ASSUMPTION)
NRHO = 24                                     # interior shape grid k/25, plus the closure points 0 and 1
DIM4 = ("QLd", "LLe", "udd", "LHu")
TARGETS = DIM4 + ("mu_HuHd", "QQQL", "uude", "TuTd", "TuTdp", "TupTd", "TupTdp")
K_MAX = 10                                    # spurion monomials S1^k1 S2^k2 with k1 + k2 <= K_MAX (S006)
D_PROG, N_LOOKS, FAMILYWISE = 10, 3, 0.0027   # D004, X005
ALPHA_LOCAL = FAMILYWISE / (D_PROG * N_LOOKS)


def flux_of(spec):
    return {k: spec[k] for k in ("n", "phi5", "phi6")}


def charges(spec):
    ops = lt.operators(spec["copy"])
    return {k: lt.dynkin456(v) for k, v in ops.items()}


def monomials(a, lat, op, kmax=K_MAX):
    """Spurion monomials (k1, k2) with q = a(op) + k1 a(S1) + k2 a(S2) in L, k1 + k2 <= kmax."""
    out = []
    for K in range(kmax + 1):
        for k1 in range(K + 1):
            q = tuple(a[op][i] + k1 * a["S1"][i] + (K - k1) * a["S2"][i] for i in range(3))
            if lat.contains(q):
                out.append(((k1, K - k1), q))
    return out


def rho_points():
    return [Fr(0)] + md.rho_grid(NRHO) + [Fr(1)]


def instanton_scan(name):
    """Exact LB (all closure points) and ILP UB (interior points) per distinct required charge."""
    spec = COSETS[name]
    gens = ins.generators(flux_of(spec))
    lat = lt.ChargeLattice(gens)
    a = charges(spec)
    zero = (0, 0, 0)
    # S006: spurions are switched on only when class(mu) != 0 (they are needed to make mu); a coset
    # with class(mu) = 0 uses none, and its singlets keep zero VEV (a VEV would break the remnant).
    spurions_on = any(int(x) != 0 for x in lat.cls(a["mu_HuHd"]))
    kmax = K_MAX if spurions_on else 0
    targets = {"_spurions_on": spurions_on}
    for op in TARGETS:
        if a[op] == zero:
            targets[op] = {"charge": list(a[op]), "status": "PERTURBATIVE (charge exactly zero)", "monomials": []}
            continue
        mons = monomials(a, lat, op, kmax)
        pert = [m for m, q in mons if q == zero]
        if pert:                                   # perturbative term dominates; no instanton needed
            mons = [(m, q) for m, q in mons if q == zero]
        targets[op] = {"charge": list(a[op]), "class": [int(x) for x in lat.cls(a[op])],
                       "exactly_forbidden": not mons,
                       "perturbative_with_spurions": [list(m) for m in pert],
                       "monomials": [(m, q) for m, q in mons if q != zero]}
        if not spurions_on:
            vev = [list(m) for m, q in monomials(a, lat, op, 2) if sum(m) > 0]
            targets[op]["if_singlet_vevs"] = {"monomials_k_le_2_in_L": vev,
                                              "perturbative": [list(m) for m, q in monomials(a, lat, op, 2) if q == zero and sum(m) > 0]}
        if not mons:
            targets[op]["status"] = "EXACTLY FORBIDDEN (class nonzero, discrete remnant)"
        elif pert:
            targets[op]["status"] = "PERTURBATIVE WITH SPURIONS %s" % pert
        else:
            targets[op]["status"] = "INSTANTON (spurion x E3)" if spurions_on else "INSTANTON (E3, no spurion)"
    # instanton bounds, cached by charge
    cache_lb, cache_ub = {}, {}
    rows = []
    for rho in rho_points():
        t = md.t_point(md.U_HAT[name], rho)
        tau_s = geo.volumes(t)[0]
        interior = 0 < rho < 1
        row = {"rho": str(rho), "tau_sigma_raw": str(tau_s), "ops": {}}
        for op, info in targets.items():
            if op == "_spurions_on" or not info["monomials"] or info["monomials"][0][1] == zero:
                continue
            best_lb, best_ub = None, None
            for m, q in info["monomials"]:
                for sgn in (1, -1):
                    qq = tuple(sgn * x for x in q)
                    key = (str(rho), qq)
                    if key not in cache_lb:
                        cache_lb[key] = ins.lp_lower_bound(gens, qq, t)[0]
                    lb = cache_lb[key]
                    if lb is not None and (best_lb is None or lb < best_lb[0]):
                        best_lb = (lb, list(m), sgn)
                    if interior and sum(m) == sum(info["monomials"][0][0]):
                        if key not in cache_ub:
                            cache_ub[key] = ins.ilp_upper_bound(gens, qq, t)
                        ub = cache_ub[key]
                        if ub is not None and (best_ub is None or ub[0] < best_ub[0]):
                            best_ub = (ub[0], list(m), sgn, {str(k): v for k, v in ub[1].items()})
            row["ops"][op] = {
                "lb_tau_raw": str(best_lb[0]) if best_lb else None,
                "lb_monomial": best_lb[1] if best_lb else None, "lb_sign": best_lb[2] if best_lb else None,
                "ub_tau_raw": str(best_ub[0]) if best_ub else None,
                "ub_monomial": best_ub[1] if best_ub else None, "ub_sign": best_ub[2] if best_ub else None,
                "ub_divisor_rays": best_ub[3] if best_ub else None}
        if interior:
            nub = ins.neutral_meeting_sigma(gens, t)
            row["neutral_meeting_sigma"] = {"lb_tau_raw": str(ins.neutral_lower_bound(gens, t)),
                                            "ub_tau_raw": str(nub[0]) if nub else None,
                                            "ub_divisor_rays": {str(k): v for k, v in nub[1].items()} if nub else None}
        rows.append(row)
    for k, info in targets.items():
        if k != "_spurions_on":
            info["monomials"] = [[list(m), list(q)] for m, q in info["monomials"]]
    return targets, rows


def normalized_tau(raw, tau_s_raw, alpha_inv):
    return float(Fr(raw)) * alpha_inv / float(Fr(tau_s_raw))


def action_summary(rows, op):
    """Least LB action (alpha^-1 = 23, smallest) and the UB range over the interior grid."""
    lbs, ubs = [], []
    for r in rows:
        o = r["ops"].get(op)
        if not o:
            continue
        for a_inv in md.ALPHA_INV_BAND:
            if o["lb_tau_raw"] is not None:
                lbs.append((2 * math.pi * normalized_tau(o["lb_tau_raw"], r["tau_sigma_raw"], a_inv), r["rho"], a_inv))
            if o["ub_tau_raw"] is not None:
                ubs.append((2 * math.pi * normalized_tau(o["ub_tau_raw"], r["tau_sigma_raw"], a_inv), r["rho"], a_inv))
    if not lbs:
        return None
    lo = min(lbs)
    return {"S_LB_min": lo[0], "S_LB_min_at_rho": lo[1], "S_LB_min_alpha_inv": lo[2],
            "S_LB_max": max(lbs)[0],
            "S_UB_min": min(ubs)[0] if ubs else None, "S_UB_max": max(ubs)[0] if ubs else None,
            "S_LB_interior_min": min(x for x in lbs if x[1] not in ("0", "1"))[0]}


def region(name):
    pts = [md.normalized(md.U_HAT[name], rho, a) for rho in md.rho_grid(99) for a in md.ALPHA_INV_BAND]
    return {"n_points": len(pts),
            "vol_range": [min(p["vol"] for p in pts), max(p["vol"] for p in pts)],
            "M_s_range": [min(p["M_s"] for p in pts), max(p["M_s"] for p in pts)],
            "M_KK_range": [min(p["M_KK"] for p in pts), max(p["M_KK"] for p in pts)],
            "control_frozen_M002_points": sum(p["control_frozen_M002"] for p in pts),
            "control_b_curves_points": sum(p["control_b_curves"] for p in pts),
            "min_tau_div": min(p["min_tau_div"] for p in pts),
            "zero_volume_divisors": pts[0]["zero_volume_divisors"],
            "M002_verdict": "CONTROL-FAIL" if not any(p["control_frozen_M002"] for p in pts) else "NONEMPTY"}


def dim4_p0(acts, reg):
    """R010 coefficient bound for P0 and the implied minimum dimension-4 lifetime."""
    out = {}
    for op in DIM4:
        s = acts[op]
        lam_max = A_BAND[1] * math.exp(-s["S_LB_min"])
        lam_toric = A_BAND[1] * math.exp(-s["S_UB_min"]) if s["S_UB_min"] is not None else 0.0
        if op == "LHu":
            out[op] = {"kappa_max_GeV": lam_max * reg["M_s_range"][1], "kappa_toric_max_GeV": lam_toric * reg["M_s_range"][1],
                       "note": "bilinear: kappa = A M_star prod eps^k exp(-S), M_star <= M_s; rate via sneutrino/lepton mixing NOT-COMPUTED"}
        else:
            out[op] = {"lambda_max": lam_max, "lambda_toric_ub_instanton_max": lam_toric}
    lp = out["QLd"]["lambda_max"] * out["udd"]["lambda_max"]
    lpt = out["QLd"]["lambda_toric_ub_instanton_max"] * out["udd"]["lambda_toric_ub_instanton_max"]
    m_sq_worst = 1.0                                         # TeV; tau_4 grows as m^4
    out["lambda_prime_lambda_dprime_max"] = lp
    out["log10_lambda_prime_lambda_dprime_toric_max"] = math.log10(lpt) if lpt > 0 else None
    out["tau4_min_epi"] = pr.tau_dim4(lp, m_sq_worst, "pi")
    out["tau4_min_nuk"] = pr.tau_dim4(lp, m_sq_worst, "K")
    out["log10_tau4_toric_epi"] = pr.log10_tau_dim4(lpt, m_sq_worst, "pi") if lpt > 0 else None
    out["log10_tau4_toric_nuk"] = pr.log10_tau_dim4(lpt, m_sq_worst, "K") if lpt > 0 else None
    # least LB action that would make the R010 maximum safe at both SK bounds (m_sq = 1 TeV, A = 1e3)
    need = []
    for bound, tref, sk in ((3.506e-25, pr.SK_EPI, pr.SK_EPI), (2.43e-24, pr.SK_NUK, pr.SK_NUK)):
        b = bound * (m_sq_worst / 2.0) ** 2
        need.append(math.log(A_BAND[1] / math.sqrt(b)))
    out["S_LB_needed_for_SK_safety"] = max(need)
    out["status"] = "COMPUTED (upper bound on |lambda| only; lower end unbounded because eps and zero modes are free)"
    return out


def safe_float(x):
    if x is None:
        return None
    if math.isinf(x):
        return "inf"
    return x


def dim6(name):
    td = pr.route_td(name, nrho=NRHO)
    return td


def band(rows):
    return {"tau_epi": list(pr.envelope(rows, "tau_epi")), "tau_nuk": list(pr.envelope(rows, "tau_nuk"))}


def bu_tension(bu):
    c = [r for r in bu if r["hadronic"] == "central" and r["kappa"] == 1.0]
    out = []
    for r in c:
        out.append({"msusy": r["msusy"], "alpha_s": r["alpha_s"], "M_GUT": r["M_GUT"], "alpha_inv": r["alpha_inv"],
                    "inside_23_26": md.ALPHA_INV_BAND[0] <= r["alpha_inv"] <= md.ALPHA_INV_BAND[1],
                    "tau_epi": r["tau_epi"], "tau_nuk": r["tau_nuk"]})
    return out


def decide(tau_lo, tau_hi):
    """X001 per channel pair."""
    if tau_lo["epi"] > pr.SK_EPI and tau_lo["nuk"] > pr.SK_NUK:
        return "PASS"
    if tau_hi["epi"] < pr.SK_EPI or tau_hi["nuk"] < pr.SK_NUK:
        return "FAIL"
    return "UNDECIDED"


def observable_map(tau_lo, tau_hi):
    exps = {"HK_epi": ("epi", pr.HK_EPI_90), "HK_nuk": ("nuk", pr.HK_NUK_90), "DUNE_nuk": ("nuk", pr.DUNE_NUK_90)}
    res = {}
    ready = False
    for k, (ch, t90) in exps.items():
        kill = pr.kill_reach(t90, ALPHA_LOCAL)
        signal = tau_hi[ch] < kill
        nosignal = tau_lo[ch] > t90
        ready = ready or signal or nosignal
        res[k] = {"tau90": t90, "kill_reach": kill, "tau_hi_below_kill": signal, "tau_lo_above_tau90": nosignal}
    return ("READY-CONDITIONAL" if ready else "NOT-READY"), res


def main(path="tier_b.json"):
    t0 = time.process_time()
    out = {"alpha_local": ALPHA_LOCAL, "A_band": list(A_BAND), "nrho_interior": NRHO, "K_max_spurion": K_MAX}
    bu = pr.route_bu()
    out["dim6_BU"] = {"band": band(bu), "n_rows": len(bu), "central_alpha_s": [r for r in bu_tension(bu) if abs(r["alpha_s"] - rn.ALPHA_S) < 1e-12]}
    out["dim6_BU"]["alpha_inv_outside_band_msusy"] = sorted({r["msusy"] for r in out["dim6_BU"]["central_alpha_s"] if not r["inside_23_26"]})
    out["dim6_BU"]["central_below_SK_epi_msusy"] = sorted({r["msusy"] for r in out["dim6_BU"]["central_alpha_s"] if r["tau_epi"] < pr.SK_EPI})
    out["cosets"] = {}
    for name in COSETS:
        reg = region(name)
        targets, rows = instanton_scan(name)
        acts = {op: action_summary(rows, op) for op in TARGETS if any(op in r["ops"] for r in rows)}
        neutral = [(normalized_tau(r["neutral_meeting_sigma"]["lb_tau_raw"], r["tau_sigma_raw"], a) * 2 * math.pi,
                    normalized_tau(r["neutral_meeting_sigma"]["ub_tau_raw"], r["tau_sigma_raw"], a) * 2 * math.pi)
                   for r in rows if "neutral_meeting_sigma" in r for a in md.ALPHA_INV_BAND]
        td = dim6(name)
        c = {"region": reg, "targets": targets, "actions": acts, "instanton_rows": rows,
             "neutral_E3_meeting_Sigma": {"S_LB_range": [min(x[0] for x in neutral), max(x[0] for x in neutral)],
                                          "S_UB_range": [min(x[1] for x in neutral), max(x[1] for x in neutral)]},
             "gauge_instanton_S": [2 * math.pi * a for a in md.ALPHA_INV_BAND],
             "dim6_TD": {"band": band(td), "n_rows": len(td),
                         "M_X_range": [min(r["M_X"] for r in td), max(r["M_X"] for r in td)]}}
        env = td + bu
        c["dim6_envelope"] = band(env)
        forb = {op: targets[op].get("exactly_forbidden", False) for op in DIM4}
        if all(forb.values()):
            c["dim4"] = {"status": "EXACTLY FORBIDDEN (tier A remnant, conditional on the tier A conditions)", "forbidden": forb}
            dim4_tau = {"epi": math.inf, "nuk": math.inf}
        else:
            c["dim4"] = dim4_p0(acts, reg)
            dim4_tau = {"epi": c["dim4"]["tau4_min_epi"], "nuk": c["dim4"]["tau4_min_nuk"]}
        mu = targets["mu_HuHd"]
        if acts.get("mu_HuHd") and not mu["status"].startswith("PERTURBATIVE"):
            s = acts["mu_HuHd"]
            c["mu"] = {"status": mu["status"],
                       "mu_max_GeV": A_BAND[1] * reg["M_s_range"][1] * math.exp(-s["S_LB_min"]),
                       "log10_mu_toric_range_GeV": [math.log10(A_BAND[0] * reg["M_s_range"][0]) - s["S_UB_max"] / math.log(10),
                                                    math.log10(A_BAND[1] * reg["M_s_range"][1]) - s["S_UB_min"] / math.log(10)],
                       "S_needed_for_mu_1_to_100_TeV": [math.log(A_BAND[0] * reg["M_s_range"][0] / 1e5),
                                                        math.log(A_BAND[1] * reg["M_s_range"][1] / 1e3)],
                       "note": "mu = A M_s exp(-S); the toric range assumes the ILP divisor carries the E3 (zero modes unchecked)"}
        else:
            c["mu"] = {"status": mu["status"], "note": "mu S1 S2 has charge exactly zero: mu = c <S1><S2>/M_star with no instanton (S006); c NOT-COMPUTED"}
        trip = {}
        for op in ("TuTd", "TuTdp", "TupTd", "TupTdp"):
            trip[op] = {"status": targets[op]["status"], "mass": "NOT-COMPUTED (S005: no mechanism fixes it)"}
            if acts.get(op):
                trip[op]["S_LB_min"] = acts[op]["S_LB_min"]
                trip[op]["S_UB_range"] = [acts[op]["S_UB_min"], acts[op]["S_UB_max"]]
        c["triplets"] = trip
        c["dim5"] = {"status": "NOT-COMPUTED", "reason": "colour-triplet masses NOT-COMPUTED (S005); R011 then sets dimension 5 NOT-COMPUTED",
                     "direct_QQQL": acts.get("QQQL"), "direct_uude": acts.get("uude"),
                     "direct_QQQL_C5_max_per_GeV": (A_BAND[1] * math.exp(-acts["QQQL"]["S_LB_min"]) / reg["M_s_range"][0]) if acts.get("QQQL") else None}
        tau_hi = {"epi": c["dim6_envelope"]["tau_epi"][1], "nuk": c["dim6_envelope"]["tau_nuk"][1]}
        tau_lo = {"epi": 0.0, "nuk": 0.0}          # R009: dimension 5 NOT-COMPUTED
        c["band"] = {"tau_lo": tau_lo, "tau_hi": tau_hi, "tau_lo_rule": "R009: dimension 5 NOT-COMPUTED -> tau_lo = 0",
                     "dim4_tau_min": {k: safe_float(v) for k, v in dim4_tau.items()}}
        c["tier_B"] = decide(tau_lo, tau_hi)
        om, omd = observable_map(tau_lo, tau_hi)
        c["observable_map"] = om
        c["observable_map_detail"] = omd
        c["route_alone"] = {}
        for lab, rws in (("TD", td), ("BU", bu)):
            b = band(rws)
            hi = {"epi": b["tau_epi"][1], "nuk": b["tau_nuk"][1]}
            lo6 = {"epi": b["tau_epi"][0], "nuk": b["tau_nuk"][0]}
            c["route_alone"][lab] = {"dim6_only_lo": lo6, "dim6_only_hi": hi,
                                     "informational_if_dim4_dim5_were_absent_X001_logic": decide(lo6, hi),
                                     "informational_if_dim4_dim5_were_absent_X004_logic": observable_map(lo6, hi)[0],
                                     "note": "not a tier B verdict: R009 uses the envelope of both routes and tau_lo = 0"}
        c["MKK_over_MGUT_BU"] = [reg["M_KK_range"][0] / max(r["M_GUT"] for r in bu),
                                 reg["M_KK_range"][1] / min(r["M_GUT"] for r in bu)]
        out["cosets"][name] = c
        print(name, "done", c["tier_B"], c["observable_map"], file=sys.stderr)
    out["tier_B_overall"] = "UNDECIDED" if all(v["tier_B"] == "UNDECIDED" for v in out["cosets"].values()) else "MIXED"
    out["observable_map_overall"] = "NOT-READY" if all(v["observable_map"] == "NOT-READY" for v in out["cosets"].values()) else "READY-CONDITIONAL"
    out["kill_reach"] = {k: pr.kill_reach(v, ALPHA_LOCAL) for k, v in
                         (("HK_epi", pr.HK_EPI_90), ("HK_nuk", pr.HK_NUK_90), ("DUNE_nuk", pr.DUNE_NUK_90))}
    out["cpu_seconds"] = time.process_time() - t0

    def clean(o):
        if type(o).__module__ == "numpy":
            o = o.item()
        if isinstance(o, float):
            return "inf" if math.isinf(o) else o
        if isinstance(o, dict):
            return {str(k): clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        if isinstance(o, Fr):
            return str(o)
        return o
    with open(path, "w") as f:
        json.dump(clean(out), f, indent=1, sort_keys=True, allow_nan=False)
        f.write("\n")
    return out


if __name__ == "__main__":
    main()
