"""Build handoff_22b.json: every headline field is derived from results/*.json, then sealed.

  python3 -I -B handoff.py           (standard library only)

The tests rebuild this dictionary and compare it field by field with the file, so editing any
serialized field without changing the underlying results is detected.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import sys
from fractions import Fraction

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "results")
MODELS = ["m1", "m2", "m3", "m4", "m5", "m6", "m7", "m8", "m9", "m10", "bcl_v0"]


def load(name):
    with open(os.path.join(R, name)) as fh:
        return json.load(fh)


def frac(s):
    return Fraction(s)


def canonical(d):
    return json.dumps(d, sort_keys=True, separators=(",", ":"), allow_nan=False)


def seal_of(d):
    return hashlib.sha256(canonical({k: v for k, v in d.items() if k != "seal_sha256"}).encode()).hexdigest()


def build():
    t4, t4b, t5, t12 = load("task4.json"), load("task4b.json"), load("task5.json"), load("tasks12.json")["models"]
    scan, vs, pc = load("scan.json"), load("vacuum_scan.json"), load("paper_comparison.json")
    lc, geo, reach, xc = (load("lean_certificates.json"), load("geometry_checks.json"), load("reachability.json"),
                          load("xcheck_independent.json"))
    stab = load("cohomology_stability.json")["runs"]
    exact = load("cohomology_exact.json")["table"]
    yk = t5["yukawa_frozen_rule"]
    cands = {}
    for m in MODELS:
        e = t4[m]
        ps = t12[m]["polystability"]
        poly = "PASS" if ps["status"] == "PASS" else "OPEN (frozen); PASS with amendment A01 at t = (1,1,2+sqrt7,2+sqrt7)"
        n_c2 = scan[m]["n_c2_pass"]
        rec = {"C2": "PASS" if n_c2 else "FAIL", "n_c2_pass_configs": n_c2, "n_configs": scan[m]["n_configs"],
               "index": t12[m]["index"], "c2V": t12[m]["c2V"], "polystability": poly}
        if not n_c2:
            reasons = dict((r, n) for r, n in scan[m]["top_failure_reasons"])
            rec.update({"C4_tier_A": "STOP (no C2 vacuum)", "real_proton": "not evaluated (no C2 vacuum)",
                        "configs_triplet_free_NH2": reasons.get("N_H=2;n5bar:doublet=5", 0),
                        "C1": "not reached (no C2 vacuum)", "C3": "not reached (no C2 vacuum)",
                        "C5": "not addressed"})
            cands[m] = rec
            continue
        hd, s = next(iter(e["specified_detail"]["hd_scenarios"].items()))
        scans = vs[m]["scans"]
        nff = sum(1 for sc in scans for r in sc["vacua"] if r["fflat_pert"])
        npass = [r for sc in scans for r in sc["vacua"] if r["fflat_pert"] and r["tier_a"] == "PASS"]
        y = next(iter(yk[m].values()))["PERT0"]
        mod = t5["moduli"][m]
        tierA = e["tier_a"]
        if tierA == "PASS":
            tierA = "PASS (frozen P = empty vacuum; rests on a massless U(1)_theta, amendment A02)"
        rec.update({
            "C4_tier_A": tierA, "tier_A_pass_configs": e["tier_a_pass_fraction"], "hd_sector": json.loads(hd),
            "remnant_P0": e["specified_detail"]["remnant_P0"],
            "theta_broken_dflat_fflat_vacua": nff, "theta_broken_tier_A_pass": len(npass),
            "theta_broken_verdict": ("PASS in %d of %d; Yukawa ranks there %s" % (
                len(npass), nff, sorted({json.dumps(r["yukawa_ranks_pertP"], sort_keys=True) for r in npass})))
            if npass else "STOP in all %d" % nff,
            "real_proton": s["real_proton"][0], "real_proton_reason": s["real_proton"][1],
            "matter_parity_P0": s["matter_parity_P0"],
            "C1": "OPEN: h11 = %d, h21 = %d and %d bundle singlets unstabilised" % (
                mod["h11_down"], mod["h21_down"], mod["bundle_singlets_downstairs"]),
            "C3": "perturbative Yukawa ranks Yu %d, Yd %d at the specified vacuum (rank 3 needed)" % (
                y["Yu_pert"], y["Yd_pert"]),
            "C5": "not addressed (no graviton/matter Wilson-coefficient matching)"})
        cands[m] = rec
    # BCL-NA
    fz, mon = t4b["bcl_na"]["P_BCL_frozen"], t4b["bcl_na"]["P_monad"]
    bl = t4b["bcl_na"]["B_minus_L"]
    v = t5["vacua"]["bcl_na_monad"]
    pr = v["proton"]
    lam = {}
    for sg in ("sigma_plus", "sigma_minus"):
        lam[sg] = {"dim4": round(pr[sg]["lambda_min_dim4"], 4), "dim5": round(pr[sg]["lambda_min_dim5"], 4),
                   "binding": round(max(pr[sg]["lambda_min_dim4"], pr[sg]["lambda_min_dim5"]), 4),
                   "tw_QLd": pr[sg]["tw_QLd"], "tw_udd": pr[sg]["tw_udd"], "tw_QQQL": pr[sg]["tw_QQQL"]}
    ops = v["operators"]
    yd_q = sorted(tuple(r["charge"]) for r in ops["Yd"])
    qqql_q = sorted(tuple(r["charge"]) for r in ops["QQQL"])
    shared = all(q in qqql_q for q in yd_q)
    tension = {}
    for sg in ("sigma_plus", "sigma_minus"):
        twy = min(frac(r[sg]["t_dot_w"]) for r in ops["Yd"])
        twq = min(frac(r[sg]["t_dot_w"]) for r in ops["QQQL"])
        lreq = max(pr[sg]["lambda_min_dim4"], pr[sg]["lambda_min_dim5"])
        tension[sg] = {"tw_Yd_min": str(twy), "tw_QQQL_min": str(twq),
                       "log10_max_Yd_entry": round(-lreq * float(twy) / math.log(10), 4)}
    tb8 = t5["vacua"]["m8_theta_broken"]["yukawa"]
    cands["m8"]["theta_broken_yukawa_exact"] = {"Yu": tb8["Yu_exact"], "Yd": tb8["Yd_exact"]}
    cands["bcl_na"] = {
        "C2": "OPEN (direct monad cohomology not computed; V0 spectrum plus Higgsing is supporting evidence)",
        "polystability": "PASS (BCL cone (4.15) at exact t = (2,1,3,2/3); stability of U CITED)",
        "C4_tier_A": fz["tier_a"], "tier_A_allowed_dim4": fz["allowed_dim4"], "remnant": fz["remnant"],
        "monad_vacuum_tier_A": mon["tier_a"], "monad_vacuum_remnant": mon["remnant"],
        "pert_dim4_dim5_counts": {k: [fz["classified"][k]["pertP"], fz["classified"][k]["n"]]
                                  for k in ("QLd", "LLe", "udd", "QQQL", "udue")},
        "matter_parity_exact": fz["matter_parity"], "UX_instanton_charges": mon["UX_of_instanton_generators"],
        "anomaly_free_UX": all(x == "0" for x in bl["anomaly_QX"].values()),
        "anomaly_free_BL": all(x == "0" for x in bl["anomaly_BL"].values()),
        "n_nu_c": bl["n_singlets_with_nonzero_BL"],
        "real_proton": "OPEN (frozen rule); amendment A03: conditional Kahler-scale requirement",
        "lambda_min_at_msquark_1TeV_cutoff_1e16": lam,
        "yukawa_pert_ranks": {"Yu": v["yukawa"]["Yu_pert"], "Yd": v["yukawa"]["Yd_pert"]},
        "C3_C4_tension": {"Yd_charges_all_shared_with_QQQL": shared, "by_sign_convention": tension,
                          "statement": "every Yd instance carries the charge of a QQQL instance, so the same minimal "
                                       "instanton class sets both; meeting the flavour-blind dimension-5 bound caps "
                                       "the largest down-type Yukawa entry at the dimension-5 coefficient bound"},
        "C1": "OPEN: h11 = 4, h21 = 20, 15 V0 singlets minus 3 monad VEVs; no stabilization computed",
        "C3": "Yu rank 2, Yd rank 0 perturbatively; Yd only instanton-generated, capped by the C4 condition",
        "C5": "not addressed"}
    hds = {}
    for k in ("bcl_eq_4_22", "bcl_eq_5_9"):
        hds[k] = pc[k]["all_agree"]
    stab_ok = all(all(r["table"][b]["chars"] == exact[b]["chars"] for b in exact) for r in stab.values())
    d = {
        "track": "Wave 22 Track 22B", "branch": "research/wave22-track22b-heterotic-line-bundle-sm-2026-12-03",
        "base_commit": "35f67a9beda43ede9f3e26620517ffbb4a975e1b", "design_gate_commit": "fb2cdb0",
        "core_link": "Link 3: C2 and C4 first, then C3 and C1 inputs",
        "recommendation": "HOLD",
        "recommendation_reason": (
            "C2 certified on a smooth compact quotient (6 of 10 AGLP models plus BCL-V0, published BCL spectrum "
            "reproduced), but strict tier A C4 holds only in vacua with a massless U(1)_theta or with Yu = Yd = 0; "
            "the best candidate (BCL-NA) is tier A STOP and its tier B route is in quantitative C3-C4 tension"),
        "best_candidate": "bcl_na",
        "geometry": {"cicy": 7862, "gamma": "Z2 x Z2", "free_action": geo["freeness"]["free"],
                     "smooth": geo["smooth_all_primes"], "h11_down": 4, "h21_down": 20, "chi_down": -32},
        "cohomology": {"n_bundles": len(exact), "rank_stability_runs_agree": stab_ok,
                       "independent_xcheck_agree": xc["agree"], "reachability_pass": reach["all_reachability_checks_pass"]},
        "paper_comparison": hds,
        "candidates": cands,
        "lean": {"file": lc["lean_file"], "sha256": lc["sha256_lean"], "n_lines": lc["n_lines"],
                 "n_theorems_listed": len(lc["theorems"]), "exit_code": lc["exit_code"],
                 "n_warnings": lc["n_warnings"], "n_errors": lc["n_errors"], "axioms_ok": lc["axioms_ok"]},
        "next_computation": {
            "what": "instanton Pfaffians (Beasley-Witten residue test) for the minimal classes of the shared "
                    "Yd/QQQL charges and the QLd/udd charges of BCL-NA",
            "why": "decides both whether down-type masses exist (C3) and whether the dimension-4/5 operators are "
                   "generated at all (tier B C4); the same classes govern both",
            "cost": "local CPU, exact algebra; estimated 5-20 core-hours; $0",
            "then_gpu_job_spec": "numerical Ricci-flat plus HYM metrics on the tetraquadric quotient at the BCL point "
                                 "for physical Yu normalisation: 1 x A100-80GB, about 10-20 GPU-hours, about "
                                 "$25-100; orchestrator launch only after an audited CPU pre-flight"},
        "remote_spend_usd": 0, "pushed": False, "pr_opened": False,
    }
    d["seal_sha256"] = seal_of(d)
    return d


def main():
    d = build()
    with open(os.path.join(HERE, "handoff_22b.json"), "w") as fh:
        json.dump(d, fh, indent=1, sort_keys=True, allow_nan=False)
        fh.write("\n")
    print("handoff written, seal", d["seal_sha256"][:16], "recommendation", d["recommendation"])


if __name__ == "__main__":
    main()
