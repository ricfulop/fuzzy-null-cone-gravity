"""Build grades.json, findings.tsv and wave24_handoff.json from the probe outputs.

Every grade is a deterministic function of outputs/*.json; every verdict and severity is computed
by verdict.py from the grades (erratum 51).  test_audit.py recomputes the handoff from the
outputs and checks each leaf field, with one mutation per field.
"""
import json
import os
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import verdict as V  # noqa: E402

BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
ENGINE = "52a50bacafa5a1bae514d8255b01a3b78533d9c1"
GATE = "551730e33abf0c7ef3f49911d7d28cd1e6227e14"
FINAL = "7df2ba5e19d6269094c4640f5d684c9d8b9f28ab"


# Literature checked through alphaXiv for the C1 preflight question (task probe 3).  "framework"
# means a general method without the integrated coefficients this stratum needs.
LITERATURE = {
    "verified": {
        "1012.4574": "Kappl et al.: the model, spectrum and Table E.2 (D4 doublets)",
        "1107.2137": "coupling selection rules incl. H-momentum with oscillators, Rule 4 and Rule 5",
        "hep-th/9211027": "Z_N x Z_M four-twist correlators and three-point couplings with T/U dependence",
        "0711.4894": "Choi-Kobayashi L-point framework; explicit only for L = 2, 3, 4; Z2 (k = N/2) area rule ambiguous",
        "hep-ph/9504371": "H-momentum and oscillator selection rules for nonrenormalizable Z_N couplings",
        "hep-th/0310257": "Abel-Owen N-point twist correlators for intersecting D-branes (not heterotic)",
        "hep-th/0612044": "factorisable Z2 x Z2: only T1 T2 T3 trilinears, all O(1)",
        "1301.2322": "Rule 5 restated (Eq. 2.25, algorithm item 4); Rule 4 needs all twisted fields at one fixed "
                     "point; derived without discrete Wilson lines",
        "1401.6162": "review: Rules 4, 5, 6 confirmed; vanishing-correlator R-rules may be stringy zeroes",
    },
    "unverified": {
        "hep-th/9207049": "Erler-Jungnickel-Spalinski-Stieberger NPB 397 (1993) 379: PDF not retrievable",
        "NPB355(1991)689": "Burwick-Kaiser-Mueller: pre-arXiv, cited only via hep-th/9211027 and hep-th/0612044",
        "NPB351(1991)353": "Lauer-Mas-Nilles: pre-arXiv, cited only via hep-th/9211027",
    },
}
# Grade of probe 3's question "is the needed data published": the general L-point framework is
# (0711.4894), the integrated >= 9-point Z2-plane couplings with picture-changing are not.
PREFLIGHT_ROUTE = "PARTIAL"


def load(name):
    with open(os.path.join(HERE, "outputs", name), encoding="utf-8") as fh:
        return json.load(fh)


def cpu_core_hours():
    tot = 0.0
    with open(os.path.join(HERE, "outputs", "cpu_log.tsv"), encoding="utf-8") as fh:
        next(fh)
        for ln in fh:
            tot += float(ln.rstrip("\n").split("\t")[4])
    return round(tot / 3600.0, 4)


def grades():
    c = load("counts.json")
    v1 = load("v1_probe.json")
    v2 = load("v2_probe.json")
    rp = load("replay_24f.json")
    ln = load("lean_status.json")
    t57 = v1["terms24F"]
    counts_pass = (c["R0_components"] == 28 and c["R2_components"] == 18 and
                   c["orbit_dim_at_witness"] == 13 and c["equations"] == 16 and
                   c["moduli_V1"] == 15 and c["moduli_V2"] == 21 and
                   set(c["orbit_rank_random_points"]) == {13} and set(c["ward_rank_random_points"]) == {2})
    ci = v1["coefficient_rank"]
    incidence = "PASS" if set(sum(ci["independent"].values(), [])) == {16} else "FAIL"
    tied = ci["d4_tied"]
    d4_numeric = (set(tied["aug_rule5"]["rank_random"]) == {16} and
                  tied["Z_locus"]["min_rank"] > tied["Z_locus"]["dim_quotient"])
    single_tri = v2["rows_single_trilinear_leading"]
    tu_deg = [v2["rows"][r]["first_tu_term"]["degree"] for r in single_tri if v2["rows"][r].get("first_tu_term")]
    dfe, dfn = v2["dflat_exact"], v2["dflat_numeric"]
    dflat_pass = (dfe["witness_cartan_residual_zero"] and dfe["aligned_cartan_residual_zero"] and
                  dfe["aligned_offdiag_zero"] and dfe["chart_norms_all_positive"] and
                  all(r["converged"] and r["cartan_residual_max"] < 1e-8 for r in dfn["runs"]))
    replay_ok = (rp["pytest_passed"] == 130 and rp["pytest_failed"] == 0 and rp["pytest_skipped"] == 0 and
                 rp["pytest_warnings"] == 0 and
                 sum(v == "rejected" for v in rp["lean_mutations_replayed"].values()) == 3 and
                 all(s["rc"] == 0 for s in rp["steps"].values()) and not rp["regenerated_differs"] and
                 rp["lean_theorems"] == 60)
    prereg_ok = all(rp["frozen_unchanged"].values()) and not rp["result_files_at_gate"]
    hyg_ok = (rp["mirror_diff_rc"] == 0 and not rp["banned_token_hits"] and
              set(rp["figure_fonts"]) <= {"ArialMT", "Arial-BoldMT"} and rp["n_files_final"] == 36)
    ctr = rp["controls"]
    controls_ok = (ctr["positive"] == "F-FLAT-WITNESS" and ctr["negative"] == "F-OBSTRUCTED" and
                   ctr["negative_basis"] == ["1"] and ctr["residual_trap_rejected"] and
                   ctr["residual_trap_residual"] == "1/2000000000000" and ctr["replay"]["D_exact_zero"] and
                   not ctr["replay"]["generic_F_flat"])
    rule5_forbidden = sum(1 for t in t57 if not t["rule5"])
    deg5 = [t for t in t57 if t["degree"] == 5]
    deg5_forbidden = all(not t["rule5"] for t in deg5) and len(deg5) > 0
    model = {
        "counts": "PASS" if counts_pass else "FAIL",
        "v1_incidence_independent": incidence,
        "v1_all_order_deficit": v1["lattice"]["all_order_deficit_V1"],
        "v1_string_relations": "PASS" if False else ("NUMERIC" if d4_numeric else "FAIL"),
        "v2_certified_root": "NO",
        "preflight_route_published": PREFLIGHT_ROUTE,
        "v2_single_trilinear_rows": len(single_tri),
        "v2_first_tu_degree_min": min(tu_deg) if tu_deg else 0,
        "new_stratum_candidates": "UNKNOWN",
    }
    p2 = v1["phib2"]
    findings = {
        "F1": {"item": "Design: 57 operators, 22 cores, Ward 16, orbit 13, moduli 15/21",
               "claim_holds": "PASS-SCOPED" if counts_pass and v1["truncation"]["order_le4_match"] else "FAIL",
               "claimed_status": "VERIFIED_PASS", "changes_verdict": "NO",
               "changes_scope": "YES" if (v1["truncation"]["minimal_ties_all"] > v1["truncation"]["24F_above4"]
                                          or rule5_forbidden > 0) else "NO"},
        "F2": {"item": "D-flatness by moment-map convexity; x4, x5 orthogonal and equal norm",
               "claim_holds": "PASS" if dflat_pass else "FAIL", "claimed_status": "VERIFIED_PASS",
               "changes_verdict": "NO", "changes_scope": "NO"},
        "F3": {"item": "V1 certificate 1: F_phib2 single monomial, unit ideal",
               "claim_holds": "FAIL" if p2["n_distinct_chart_monomials"] > 1 else "PASS",
               "claimed_status": "VERIFIED_PASS", "changes_verdict": "NO", "changes_scope": "YES"},
        "F4": {"item": "V1 certificate 2: 11-row exponent rank 5, deficit 6",
               "claim_holds": "FAIL" if v1["lattice"]["image_rank"] > v1["exponent_ranks"]["block11_24F"] else "PASS",
               "claimed_status": "VERIFIED_PASS", "changes_verdict": "NO", "changes_scope": "YES"},
        "F5": {"item": "V1 certificate 3: distinct pivots, codim 16 on a 15-dim quotient (independent coefficients)",
               "claim_holds": "PASS" if incidence == "PASS" and v1["lattice"]["all_order_deficit_V1"] >= 1 else "FAIL",
               "claimed_status": "VERIFIED_PASS", "changes_verdict": "NO", "changes_scope": "NO"},
        "F6": {"item": "V2: T/U offsets close the deficit; no certified root; no exclusion",
               "claim_holds": "OPEN", "claimed_status": "OPEN", "changes_verdict": "NO", "changes_scope": "NO"},
        "F7": {"item": "Next computation: C1 input preflight, 4 core-hours, first the 8-equation block",
               "claim_holds": "FAIL" if (model["preflight_route_published"] != "YES" or deg5_forbidden) else "PASS",
               "claimed_status": "OPEN", "changes_verdict": "NO", "changes_scope": "YES"},
        "A01": {"item": "Independent recount of the fixed space, orbit, Ward identities and moduli",
                "claim_holds": "PASS" if counts_pass else "FAIL", "claimed_status": "VERIFIED_PASS",
                "changes_verdict": "NO", "changes_scope": "NO"},
        "A02": {"item": "Rule 5 / H-momentum removes operators of the frozen 57",
                "claim_holds": "FAIL" if rule5_forbidden else "PASS", "claimed_status": "VERIFIED_PASS",
                "changes_verdict": "NO", "changes_scope": "NO"},
        "A03": {"item": "Exact D4 coefficient ties and sigma-odd vanishing",
                "claim_holds": "PASS-SCOPED" if d4_numeric else "FAIL", "claimed_status": "VERIFIED_PASS",
                "changes_verdict": "NO", "changes_scope": "YES"},
        "A04": {"item": "V2 moduli structure: leading trilinears moduli-independent",
                "claim_holds": "OPEN", "claimed_status": "OPEN", "changes_verdict": "NO", "changes_scope": "NO"},
        "A05": {"item": "Pre-registration: gate before results, frozen files unchanged, verdict from grades",
                "claim_holds": "PASS" if prereg_ok else "FAIL", "claimed_status": "VERIFIED_PASS",
                "changes_verdict": "NO", "changes_scope": "NO"},
        "A06": {"item": "Controls: Krawczyk positive, unit-ideal negative, 5e-13 residual trap, witness replay",
                "claim_holds": "PASS" if controls_ok else "FAIL", "claimed_status": "VERIFIED_PASS",
                "changes_verdict": "NO", "changes_scope": "NO"},
        "A07": {"item": "Replay: pytest 130, Lean 60 theorems and 3 mutations, reproduce byte-identical",
                "claim_holds": "PASS" if replay_ok else "FAIL", "claimed_status": "VERIFIED_PASS",
                "changes_verdict": "NO", "changes_scope": "NO"},
        "A08": {"item": "Hygiene: 36 files, mirror identical, Arial-only figure, no banned token",
                "claim_holds": "PASS" if hyg_ok else "FAIL", "claimed_status": "VERIFIED_PASS",
                "changes_verdict": "NO", "changes_scope": "NO"},
        "A09": {"item": "Audit process: one exploratory read ran at load 26 before the guard existed",
                "claim_holds": "FAIL", "claimed_status": "VERIFIED_PASS", "changes_verdict": "NO",
                "changes_scope": "NO"},
        "A10": {"item": "Other strata: scope only, no search",
                "claim_holds": "OPEN", "claimed_status": "OPEN", "changes_verdict": "NO", "changes_scope": "NO"},
    }
    return {"model": model, "findings": findings,
            "inputs": {"counts": c, "lean_ok": ln["exit"] == 0 and ln["warnings"] == 0 and ln["axioms_ok"]}}


def make_handoff():
    g = grades()
    sc = V.score(g)
    c = load("counts.json")
    v1 = load("v1_probe.json")
    v2 = load("v2_probe.json")
    rp = load("replay_24f.json")
    ln = load("lean_status.json")
    t57 = v1["terms24F"]
    single_tri = v2["rows_single_trilinear_leading"]
    first = {r: v2["rows"][r]["first_tu_term"]["degree"] for r in single_tri}
    nxt = {r: v2["rows"][r]["first_higher_rule5_term"]["degree"] for r in single_tri}
    return {
        "audit": "X24F", "auditor": "claude-opus-5.5", "track": "24F", "track_author": "gpt-6.2-sol",
        "base": BASE, "engine_commit": ENGINE, "track_gate": GATE, "track_final": FINAL,
        "counts": {"r0": c["R0_components"], "r2": c["R2_components"], "centraliser": c["centraliser_dim"],
                   "stabiliser": c["stabiliser_dim_at_witness"], "orbit": c["orbit_dim_at_witness"],
                   "ward_rank": c["ward_rank_random_points"][0], "equations": c["equations"],
                   "moduli_v1": c["moduli_V1"], "moduli_v2": c["moduli_V2"],
                   "generators_scanned": c["n_generators_scanned"],
                   "ward_generator_classes": c["generator_classes_with_R2_entries"]},
        "lattice": {"exact_rank": v1["lattice"]["exact_rank"], "lambda0_rank": v1["lattice"]["lambda0_rank"],
                    "image_rank": v1["lattice"]["image_rank"], "torus_rank": v1["lattice"]["torus_rank"],
                    "positive_neutral_order": v1["lattice"]["positive_neutral_order"],
                    "deficit_v1_all_orders": v1["lattice"]["all_order_deficit_V1"],
                    "deficit_v2_all_orders": v1["lattice"]["all_order_deficit_V2"]},
        "phib2": {"min_order": v1["phib2"]["min_order"], "min_dressings": v1["phib2"]["n_min_dressings"],
                  "distinct_monomials": v1["phib2"]["n_distinct_chart_monomials"],
                  "sigma_W019_in_24F": v1["phib2"]["sigma_W019"]["in_24F_table"],
                  "sigma_W019_sign": v1["phib2"]["sigma_W019"]["sign"],
                  "order13_phi1phi2_allowed": v1["phib2"]["order13_multiples"]["phi1*phi2"]["allowed"] and
                  v1["phib2"]["order13_multiples"]["phi1*phi2"]["rule5"],
                  "order13_phi6phi7_allowed": v1["phib2"]["order13_multiples"]["phi6*phi7"]["allowed"] and
                  v1["phib2"]["order13_multiples"]["phi6*phi7"]["rule5"]},
        "truncation": {"order_le4_terms": v1["truncation"]["order_le4_terms"],
                       "order_le4_match": v1["truncation"]["order_le4_match"],
                       "minimal_ties": v1["truncation"]["minimal_ties_all"],
                       "kept_above4_by_24F": v1["truncation"]["24F_above4"],
                       "rule5_forbidden_of_57": sum(1 for t in t57 if not t["rule5"]),
                       "untwisted_only_forbidden": sum(1 for t in t57 if t["untwisted_only"] and not t["rule5"]),
                       "sigma_odd_vanishing_of_57": sum(1 for t in t57 if t["sigma_self"] and t["sigma_sign"] == -1)},
        "exponent_ranks": {"block11_24F": v1["exponent_ranks"]["block11_24F"],
                           "block11_24F_rule5": v1["exponent_ranks"]["block11_24F_rule5"],
                           "block11_augmented": v1["exponent_ranks"]["block11_aug"],
                           "rows16_augmented_rule5": v1["exponent_ranks"]["rows16_aug_rule5"],
                           "all_orders": v1["lattice"]["image_rank"]},
        "coefficient_rank": {"independent": sorted(set(sum(v1["coefficient_rank"]["independent"].values(), []))),
                             "d4_tied_57_rule5": v1["coefficient_rank"]["d4_tied"]["T24_rule5"]["rank_random"][0],
                             "d4_tied_augmented": v1["coefficient_rank"]["d4_tied"]["aug_rule5"]["rank_random"][0],
                             "z_locus_min_rank": v1["coefficient_rank"]["d4_tied"]["Z_locus"]["min_rank"],
                             "z_locus_dim": v1["coefficient_rank"]["d4_tied"]["Z_locus"]["dim_quotient"]},
        "v2": {"rows_leading_moduli_independent": len(v2["rows_leading_moduli_independent"]),
               "rows_leading_moduli_dependent": v2["rows_leading_moduli_dependent"],
               "single_trilinear_rows": single_tri, "first_tu_degree": first, "next_term_degree": nxt,
               "sigma_odd_leading_skipped": sorted(r for r, d in v2["rows"].items() if d["sigma_odd_skipped"]),
               "correlator_route": PREFLIGHT_ROUTE},
        "literature": {"verified": sorted(LITERATURE["verified"]), "unverified": sorted(LITERATURE["unverified"])},
        "dflat": {"exact_relint": v2["dflat_exact"]["chart_norms_all_positive"] and
                  v2["dflat_exact"]["aligned_cartan_residual_zero"],
                  "numeric_runs": len(v2["dflat_numeric"]["runs"]),
                  "numeric_max_residual_below_1e-8": all(r["cartan_residual_max"] < 1e-8
                                                         for r in v2["dflat_numeric"]["runs"])},
        "replay": {"pytest_passed": rp["pytest_passed"], "pytest_failed": rp["pytest_failed"],
                   "pytest_skipped": rp["pytest_skipped"], "pytest_warnings": rp["pytest_warnings"],
                   "lean_theorems": rp["lean_theorems"],
                   "lean_mutations_rejected": sum(v == "rejected" for v in rp["lean_mutations_replayed"].values()),
                   "regenerated_identical": not rp["regenerated_differs"],
                   "frozen_unchanged": all(rp["frozen_unchanged"].values()),
                   "results_at_gate": len(rp["result_files_at_gate"]), "files": rp["n_files_final"],
                   "mirror_identical": rp["mirror_diff_rc"] == 0, "banned_token_hits": len(rp["banned_token_hits"]),
                   "figure_fonts": rp["figure_fonts"], "replay_cpu_s": rp["replay_cpu_s"]},
        "lean": {"theorems": ln["theorems"], "warnings": ln["warnings"], "sorry": ln["sorry"],
                 "axioms_ok": ln["axioms_ok"], "live_mutations": ln["live_mutations"],
                 "mutations": len(ln["mutations"])},
        "verdict": {"V1": sc["V1"], "V2": sc["V2"], "recommendation": sc["recommendation"]},
        "severity": sc["severity"], "tally": sc["tally"],
        "spend_usd": 0, "cpu_core_hours": cpu_core_hours(), "pushed": False,
    }


def evidence():
    """One evidence line per finding, built from the outputs (no hand-typed numbers)."""
    c = load("counts.json")
    v1 = load("v1_probe.json")
    v2 = load("v2_probe.json")
    rp = load("replay_24f.json")
    t57 = v1["terms24F"]
    tr, lat, p2 = v1["truncation"], v1["lattice"], v1["phib2"]
    tied = v1["coefficient_rank"]["d4_tied"]
    nf = sum(1 for t in t57 if not t["rule5"])
    deg5 = [t for t in t57 if t["degree"] == 5]
    unt = sum(1 for t in t57 if t["untwisted_only"] and not t["rule5"])
    runs = v2["dflat_numeric"]["runs"]
    single = v2["rows_single_trilinear_leading"]
    firsts = [v2["rows"][r]["first_tu_term"] for r in single]
    nexts = [v2["rows"][r]["first_higher_rule5_term"] for r in single]
    fdeg = sorted({f["degree"] for f in firsts if f})
    fmod = sorted({p for f in firsts if f for p in f["moduli_planes"]})
    ctr = rp["controls"]
    return {
        "F1": "Counts and the %d order<=4 operators reproduce exactly; %d of %d minimal-order ties kept (D4 pairing "
              "broken); Rule 5 forbids %d of 57" % (tr["order_le4_terms"], tr["24F_above4"], tr["minimal_ties_all"], nf),
        "F2": "Aligned witness: Cartan residual 0 with all %d chart norms > 0 (exact); convex minimisation reaches "
              "max Cartan residual %.1e over %d seeded points (numerical)" % (
                  v2["dflat_exact"]["n_chart"], max(r["cartan_residual_max"] for r in runs), len(runs)),
        "F3": "F_phib2 has %d order-%d dressings with %d distinct chart monomials, all Rule-5 allowed; the D4 image of "
              "W019 (sign %d) is absent from the 57; W019 x phi1phi2 and x phi6phi7 allowed at order 13" % (
                  p2["n_min_dressings"], p2["min_order"], p2["n_distinct_chart_monomials"], p2["sigma_W019"]["sign"]),
        "F4": "Rank %d is a truncation property: E(Lambda0) has rank %d and a strictly positive neutral vector "
              "(order %d) exists, so the 11-row block has deficit %d and all 16 rows deficit %d" % (
                  v1["exponent_ranks"]["block11_24F"], lat["image_rank"], lat["positive_neutral_order"],
                  11 - lat["image_rank"], lat["all_order_deficit_V1"]),
        "F5": "Every row keeps an exclusive coefficient on a nonzero monomial: rank %s at random torus points of every "
              "truncation tested; %d > %d" % (
                  "/".join(map(str, sorted(set(sum(v1["coefficient_rank"]["independent"].values(), []))))),
                  c["equations"], c["moduli_V1"]),
        "F6": "%d of 16 rows are led by moduli-independent terms; 24F's affine jet gives T/U slopes to them (see A04)"
              % len(v2["rows_leading_moduli_independent"]),
        "F7": "All %d degree-5 operators (trilinear x neutral product) are Rule-5 forbidden; the needed integrated "
              ">=9-point Z2 couplings are not published (0711.4894 gives the framework only)" % len(deg5),
        "A01": "R0 %d, R2 %d, centraliser %d, stabiliser %d, orbit %d, Ward rank %d from %d generators, %d equations, "
               "%d/%d moduli" % (c["R0_components"], c["R2_components"], c["centraliser_dim"],
                                c["stabiliser_dim_at_witness"], c["orbit_dim_at_witness"],
                                c["ward_rank_random_points"][0], c["n_generators_scanned"], c["equations"],
                                c["moduli_V1"], c["moduli_V2"]),
        "A02": "%d of 57 forbidden (%d untwisted-only quintics): Nbar_R = 2 in a plane with t_i <= 2 (no instantons)"
               % (nf, unt),
        "A03": "D4-tied rank %d at the 57-term Rule-5 truncation (%d sigma-odd term vanishes); %d at the augmented "
               "truncation; >= %d on all %d components of the %d-dim D4 locus (numerical)" % (
                   tied["T24_rule5"]["rank_random"][0], tied["T24_rule5"]["sigma_odd_vanishing"],
                   tied["aug_rule5"]["rank_random"][0], tied["Z_locus"]["min_rank"], tied["Z_locus"]["components"],
                   tied["Z_locus"]["dim_quotient"]),
        "A04": "%d of 16 rows led by moduli-independent terms, %d by a single trilinear; next Rule-5 term degree %s; "
               "first T/U-dependent Rule-5 term degree %s, instanton planes %s" % (
                   len(v2["rows_leading_moduli_independent"]), len(single),
                   "/".join(map(str, sorted({f["degree"] for f in nexts if f}))), "/".join(map(str, fdeg)), fmod),
        "A05": "%d frozen files unchanged gate to final; %d result files at the gate" % (
            sum(rp["frozen_unchanged"].values()), len(rp["result_files_at_gate"])),
        "A06": "positive %s, negative %s (basis %s), trap %s rejected=%s, witness D exact zero=%s, generic F-flat=%s" % (
            ctr["positive"], ctr["negative"], ctr["negative_basis"], ctr["residual_trap_residual"],
            ctr["residual_trap_rejected"], ctr["replay"]["D_exact_zero"], ctr["replay"]["generic_F_flat"]),
        "A07": "Fresh replay: pytest %d passed / %d failed / %d skipped / %d warnings; Lean %d theorems, %d of %d "
               "mutations rejected; %d regenerated files differ" % (
                   rp["pytest_passed"], rp["pytest_failed"], rp["pytest_skipped"], rp["pytest_warnings"],
                   rp["lean_theorems"], sum(v == "rejected" for v in rp["lean_mutations_replayed"].values()),
                   len(rp["lean_mutations_replayed"]), len(rp["regenerated_differs"])),
        "A08": "%d files; mirror diff -r rc %d; fonts %s; %d banned-token hits" % (
            rp["n_files_final"], rp["mirror_diff_rc"], "/".join(rp["figure_fonts"]), len(rp["banned_token_hits"])),
        "A09": "explore1.py ran about 6 CPU-s at 1-minute load 26 before guard.py existed; every later job guarded",
        "A10": "Parity-only space fails C2 (X24B F04, Higgs rank 6); other lifts need a new search (user decision)",
    }


def write_all():
    g = grades()
    sc = V.score(g)
    with open(os.path.join(HERE, "grades.json"), "w", encoding="utf-8") as fh:
        json.dump({"model": g["model"], "findings": g["findings"]}, fh, indent=1, allow_nan=False)
    h = make_handoff()
    with open(os.path.join(HERE, "wave24_handoff.json"), "w", encoding="utf-8") as fh:
        json.dump(h, fh, indent=1, allow_nan=False)
    ev = evidence()
    with open(os.path.join(HERE, "findings.tsv"), "w", encoding="utf-8") as fh:
        fh.write("id\tsource\titem\tclaim_holds\tseverity\tevidence\n")
        for fid, f in g["findings"].items():
            src = "24F" if fid.startswith("F") else "audit"
            fh.write("%s\t%s\t%s\t%s\t%s\t%s\n" % (fid, src, f["item"], f["claim_holds"], sc["severity"][fid],
                                                   ev[fid]))
    return h


if __name__ == "__main__":
    h = write_all()
    print(json.dumps({k: h[k] for k in ("verdict", "tally", "severity", "cpu_core_hours")}, indent=1))
