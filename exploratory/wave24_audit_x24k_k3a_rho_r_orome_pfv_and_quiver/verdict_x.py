"""Grades, verdicts and handoff for audit X24K, computed from the committed outputs.

Every verdict field is a function of the per-item grades (erratum 51); the
tests mutate an item grade and check that the verdict flips. Item grades are
computed from the exact outputs of stencil_x, quiver_x, pfv_x, chambers_x and
the 24K rerun record, never typed in by hand.
"""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
H11 = 93
L = 50
TRACK = {"branch": "research/wave24-track24k-k3a-rho-r-orome-pfv-and-quiver-2026-12-04",
         "commit": "94c337ce0703dd5b7a8ac676de6c5f223de20c14", "author_family": "gpt-6.2-sol"}
BRANCH = "research/wave24-audit-x24k-k3a-rho-r-orome-pfv-and-quiver-2026-12-04"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
PROVENANCE = {"predecessor_chat": "chat_ed6a7e55-4d79-e975-cab5-66bb4a032634",
              "continued_in": "chat_e89e05ec-cbd7-2a81-c8cb-f3ae30a1ae04",
              "note": "predecessor stalled mid-rerun; its uncommitted draft was copied read-only, every output "
                      "regenerated and every claim re-checked here (decisions X24-X27)"}
SEVERITIES = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")
HANDOFF_FILES = ("stencil_x.py", "quiver_x.py", "pfv_x.py", "cone_x.py", "chambers_x.py", "toric_x.py",
                 "src_x.py", "guard_x.py", "rerun_x.py", "verdict_x.py", "lean_x.py", "Audit.lean", "x24g_cross_x.py",
                 "outputs/stencil_ranks.json", "outputs/quiver_lemma.json", "outputs/pfv_replay.json",
                 "outputs/pfv_bruteforce.json", "outputs/route_a2_chambers.json", "outputs/track_rerun.json",
                 "outputs/lean_status.json", "outputs/x24g_cf_rescreen.json", "sources.tsv", "figure_x.py", "reproduce.py", "decisions.tsv",
                 "figures/stencil_and_fi_cap.png", "figures/stencil_and_fi_cap.pdf", "test_audit.py", "conftest.py")


def load(name):
    with (OUT / name).open() as handle:
        return json.load(handle)


def evidence():
    return {"stencil": load("stencil_ranks.json"), "quiver": load("quiver_lemma.json"),
            "pfv": load("pfv_replay.json"), "bf": load("pfv_bruteforce.json"),
            "chambers": load("route_a2_chambers.json"), "rerun": load("track_rerun.json"),
            "x24g": load("x24g_cf_rescreen.json")}


def _g(ok, yes="VERIFIED_PASS", no="MAJOR"):
    return yes if ok else no


# ------------------------------------------------------------------ items
def items(ev):
    st, q, pfv, bf, ch, rr = ev["stencil"], ev["quiver"], ev["pfv"], ev["bf"], ev["chambers"], ev["rerun"]
    targets = [t for blk in st["stencil"].values() for t in blk["targets"].values()]
    rank = lambda t, k: t["ranks"][k]["neutral_rank"]
    out = {}
    # probe 1
    out["P1_h11"] = _g(all(v["h11"] == H11 for v in st["h11"].values()), no="CRITICAL")
    out["P1_all_three_88"] = _g(all(rank(t, "all_three") == 88 for t in targets))
    out["P1_per_target_saturates"] = _g(all(rank(t, "per_target") == t["required_neutral"] for t in targets))
    marks = {int(s): t for s, t in st["stencil"]["orome_AdS"]["targets"].items()}
    # a mark disjoint from S keeps its condensate under the per-target stencil
    disjoint = [m for m in marks if any(o not in marks[m]["neighbours"] for o in marks if o != m)]
    out["P1_disjoint_marks_exist"] = _g(bool(disjoint))
    out["P1_cf_deletion_short"] = _g(all(rank(t, "per_target_cf_deleted") < t["required_neutral"] for t in targets),
                                    yes="OBSTRUCTED", no="NOT-OBSTRUCTED")
    # probe 2
    # Lefschetz on the recomputed O-plane data: chi(Fix) = 4 + 2 (h11_+ - h11_-) + 2 (h21_- - h21_+) needs h11_- = 0
    out["P2_parity_h11_minus_zero"] = _g(all(
        v["N_O3"] + v["sum_chi_O7"] == 4 + 2 * st["h11"][k.split("_")[0]]["h11"] + 2 * st["h11"][k.split("_")[0]]["h21"]
        for k, v in st["tadpole"].items()))
    out["P2_cap_lemma"] = _g(q["allowed_by_cap"] == ["P2", "F0", "dP1"], yes="CERTIFIED", no="REFUTED")
    # a counterexample among torus-element (sigma^* = id) orientifolds refutes the trace step as an obstruction
    if q["trace_claim_counterexamples"]:
        out["P2_trace_subclaim"] = ("REFUTED-AS-OBSTRUCTION" if q["controls_are_torus_involutions"]
                                    else "NOT-ESTABLISHED")
    else:
        out["P2_trace_subclaim"] = "PLAUSIBLE"
    out["P2_fi_cap_short"] = _g(all(v["fi_cap_obstructed"] for v in q["targets"].values()),
                               yes="OBSTRUCTED", no="NOT-OBSTRUCTED")
    # probe 3
    tp = st["tadpole"]
    out["P3_L"] = _g(all(v["L"] == str(L) and v["O7_matches_MMNS"] and v["O3_rows_match_MMNS_one_based_shift"]
                         for v in tp.values()), no="CRITICAL")
    orome, aule = pfv["seeds"]["orome"], pfv["seeds"]["aule"]
    pub_o = orome["replays"]["published"]
    out["P3_published"] = _g(
        pub_o["Q"] == "51" and pub_o["grade"] == "FAIL" and orome["replays"]["published_at_L_plus_1"]["grade"] == "PASS"
        and aule["replays"]["published"]["Q"] == "51" and aule["replays"]["published_at_L_plus_1"]["grade"] == "PASS"
        and pub_o["det_N"] == 179200 and pub_o["p"] == ["0", "1/40", "1/40", "0", "1/8"]
        and pub_o["cone_margin"] == "1/40" and pub_o["K_prime"] == "29/10")
    witnesses = [s["replays"][w] for s in (orome, aule) for w in ("minimum_Q", "all_even_minimum_Q")]
    out["P3_witnesses"] = _g(all(r["grade"] == "PASS" for r in witnesses)
                             and [r["Q"] for r in witnesses] == ["10", "24", "11", "24"])
    dk = pfv["dkmmr"]
    out["P3_dkmmr_control"] = _g(dk["Q"] == "56" and any(m["det_N"] == 107648 for m in dk["bases_matching_det_and_orthogonality"]))
    cmp = bf["comparison_with_track"]["seeds"]
    out["P3_bruteforce_identical"] = _g(all(v["identical_sets_with_grades"] and v["track_rows_in_box"] > 0
                                            for v in cmp.values()), no="CRITICAL")
    out["P3_F10"] = "MINOR" if (aule["F10"]["exact_K_prime"] == "17/6" and not aule["F10"]["printed_in_lattice"]) else "OPEN"
    out["P3_D12"] = _g(rr["d12"]["same_filters"] and rr["d12"]["no_stage1_output_before_change"]
                       and out["P3_bruteforce_identical"] == "VERIFIED_PASS")
    out["P3_D11"] = _g(rr["d11"]["control_scope_inherited"] and out["P3_witnesses"] == "VERIFIED_PASS")
    # A M / 2 (unreduced) is integral but nonzero; 24K prints it reduced mod 2 (presentational only)
    lin = [Fraction(x) for x in pub_o["period_linear_shifts"]]
    out["P3_period_shift"] = "MINOR" if all(x.denominator == 1 for x in lin) and any(lin) else "VERIFIED_PASS"
    # probe 4
    alt = {}
    for seed, blk in ch["seeds"].items():
        alt[seed] = sorted({c["S"] for c in blk["candidates"]
                            if c["rank_slack"] >= 0 and c["global_extension"] and c["surface"] in ("P2", "F0", "dP1")})
    out["P4_alt_loci"] = "OPEN" if any(alt.values()) else "NONE"
    # probe 5
    out["P5_rerun"] = _g(rr["pytest"]["passed"] == 9 and rr["pytest"]["failed"] == 0
                         and rr["lean"]["theorems"] == 38 and rr["lean"]["mutations_rejected"] == 4
                         and rr["reproduce"]["byte_identical"] and rr["figures_arial_only"], no="MINOR")
    out["P5_input_licence"] = "MINOR" if rr["licence"]["dkmmr_derived_block_committed"] else "VERIFIED_PASS"
    out["P5_D15"] = "MINOR" if rr["d15"]["overlap_seconds"] > 0 else "VERIFIED_PASS"
    # X24G's rho = r zero-deficit count used the support with D_cf still in it
    xs = ev["x24g"]["summary"]
    out["P4_x24g_rescreen"] = ("MINOR" if xs["survivors"] < xs["mmns_marks_rescreened"]
                               and xs["d_pub_agreement"] == xs["mmns_marks_rescreened"] else
                               "VERIFIED_PASS" if xs["d_pub_agreement"] == xs["mmns_marks_rescreened"] else "OPEN")
    return out, alt


# ------------------------------------------------------------------ verdicts
def verdicts(g, alt):
    exclusion = ("ORCHESTRATOR-WORDING-ARTIFACT"
                 if g["P1_per_target_saturates"] == "VERIFIED_PASS" and g["P1_disjoint_marks_exist"] == "VERIFIED_PASS"
                 else "PHYSICALLY-REQUIRED")
    rank_obs = g["P1_cf_deletion_short"] == "OBSTRUCTED"
    cap_obs = g["P2_fi_cap_short"] == "OBSTRUCTED" and g["P2_cap_lemma"] == "CERTIFIED"
    if rank_obs or cap_obs:
        stencil = "QUIVER-OBSTRUCTED (certified, scoped)"
    elif g["P2_fi_cap_short"] == "OBSTRUCTED":
        stencil = "QUIVER-OBSTRUCTED (conditional)"
    else:
        stencil = "OPEN"
    lemma = ("CERTIFIED (scoped: sigma(S) = S, quiver nodes = rank K0(S), FI only from unitary image pairs, "
             f"no D7 U(1) acting on S; trace step {g['P2_trace_subclaim']} and unused)"
             if g["P2_cap_lemma"] == "CERTIFIED" else "REFUTED")
    stage1_ok = all(g[k] == "VERIFIED_PASS" for k in ("P3_L", "P3_published", "P3_witnesses",
                                                       "P3_bruteforce_identical", "P3_D12", "P3_D11"))
    stage1 = "A2-PFV-FOUND CONFIRMED" if stage1_ok else "A2-PFV-FOUND AMENDED"
    route = {}
    for seed in ("orome", "aule"):
        parts = []
        if seed == "orome":
            parts.append("STOP (scoped: rays 82/86/87, published AdS and dS chambers)" if stencil.startswith("QUIVER-OBSTRUCTED")
                         else "LIVE (rays 82/86/87)")
        if alt.get(seed):
            parts.append("LIVE-CONDITIONAL (D1-adjacent P2/F0/dP1 loci " + ",".join(map(str, alt[seed]))
                         + "; open: exact point contraction and an orientifold quiver with r FI pairs)")
        elif seed == "aule":
            parts.append("HOLD (no frozen collapse mark)")
        route[seed] = "; ".join(parts)
    retired = stencil.startswith("QUIVER-OBSTRUCTED") and not any(alt.values()) and not stage1_ok
    if any(alt.values()):
        nxt = {"choice": "(ii) P2/F0/dP1 point-contraction pilot in other 2-face triangulations",
               "steps": ["exact point-contraction certificate (Kahler-cone wall of the new chamber where S shrinks to a point)",
                         "local orientifold quiver at the contracted point: count unitary image pairs, need pairs = r",
                         "reuse Stage 1 PFVs (mirror side, chamber-independent); retest Q <= L only"],
               "pilot_gate": "at least one locus passes both certificates; only then open the GV pilot (iii)",
               "cost_core_hours": 0.5, "remote_usd": 0}
    else:
        nxt = {"choice": "(i) route b catalog scan restricted to P2/F0/dP1 loci", "pilot_gate": "first 100 polytopes",
               "cost_core_hours": 1.0, "remote_usd": 0}
    parity = ("sigma* = id on H11(X): h11_- = h21_+ = 0 by Lefschetz (CERTIFIED); bulk divisors even; "
              "(+,-,+) on (D7,D5,D3) standard for O3/O7" if g["P2_parity_h11_minus_zero"] == "VERIFIED_PASS"
              else "h11_- > 0 possible: sigma* on Pic(S) not fixed by the bulk data")
    return {"exclusion": exclusion, "parity": parity, "dpn_fi_lemma": lemma, "trace_subclaim": g["P2_trace_subclaim"],
            "per_target_stencil_82_86_87": stencil, "stage1": stage1, "route_a2": route,
            "other_retirement_condition": "none" if not retired else "K3a seeds retire",
            "next_c1": nxt}


# ------------------------------------------------------------------ findings
def findings(g):
    """24K's F01-F10 regraded, then the audit's own findings A01-A09."""
    f = [
        ("F01", "L = 50 on both seeds and chambers; Q = -M.K/2; h11 = 93",
         "VERIFIED_PASS" if g["P3_L"] == "VERIFIED_PASS" and g["P1_h11"] == "VERIFIED_PASS" else "CRITICAL"),
        ("F02", "published pairs Q = 51, reject at 50, accept at 51; DKMMR control at inherited scope",
         "VERIFIED_PASS" if g["P3_published"] == g["P3_dkmmr_control"] == "VERIFIED_PASS" else "MAJOR"),
        ("F03", "bounded exact scan and minimum-Q witnesses",
         "VERIFIED_PASS" if g["P3_witnesses"] == g["P3_bruteforce_identical"] == "VERIFIED_PASS" else "MAJOR"),
        ("F04", "compact rank obstruction (stands with corrected cause: MMNS 4.3 D_cf deletion, not the all-three wording)",
         "MAJOR" if g["P1_cf_deletion_short"] == "OBSTRUCTED" else "OPEN"),
        ("F05", f"FI image-pair caps 3/3/2 below r = 4/4/3 (counting lemma certified; trace sub-claim {g['P2_trace_subclaim']})",
         "MAJOR" if g["P2_fi_cap_short"] == "OBSTRUCTED" else "OPEN"),
        ("F06", "flux quantization with mixed K parity", "OPEN"),
        ("F07", "projected gauge group, flavour branes, anomalies, FW lift, compact charge", "OPEN"),
        ("F08", "g_s, W0, Hessian and C1 open", "OPEN"),
        ("F09", "finite flux window; aule has no frozen collapse mark", "OPEN"),
        ("F10", "aule K' = 17/6 exactly; MMNS prints 17/5, off the (1/48)Z lattice", g["P3_F10"]),
        ("A01", "D_cf (orome D13) must leave the condenser supply (MMNS 4.3, fn 45); per-target stencil then 1 short",
         "MAJOR" if g["P1_cf_deletion_short"] == "OBSTRUCTED" else "VERIFIED_PASS"),
        ("A02", "trace step (fixed nodes = 1 - n < 0) fails as an obstruction: torus-element orientifolds "
                "PdP3c (2 fixed vs -2) and C2/Z2 x C (2 or 0 fixed vs 0); counting cap unaffected",
         "MINOR" if g["P2_trace_subclaim"] != "PLAUSIBLE" else "VERIFIED_PASS"),
        ("A03", "all-three exclusion is a brief-wording artifact; per-target ranks 89/89/90 reproduce",
         "MINOR" if g["P1_per_target_saturates"] == "VERIFIED_PASS" else "VERIFIED_PASS"),
        ("A04", "D12 post-gate change keeps filters and domain; independent brute force identical", g["P3_D12"]),
        ("A05", "D11 control scope inherited; new fluxes carry an exact cone certificate (audit covering test)", g["P3_D11"]),
        ("A06", "24K prints period linear shifts with A reduced mod 2; unreduced A M / 2 is integral but nonzero",
         g["P3_period_shift"]),
        ("A07", "D1-adjacent P2/F0/dP1 loci with zero rank slack in other chambers on both seeds",
         "OPEN" if g["P4_alt_loci"] == "OPEN" else "VERIFIED_PASS"),
        ("A08", "derived DKMMR block committed in inputs/period_geometry.json from arXiv-licensed ancillary data",
         g["P5_input_licence"]),
        ("A09", "24K rerun: pytest 9/9, Lean 38 theorems 4/4 mutations, reproduce byte-identical, Arial only; D15 overlap",
         "VERIFIED_PASS" if g["P5_rerun"] == "VERIFIED_PASS" else "MINOR"),
        ("A10", "X24G's rho = r zero-deficit marks used a support still holding D_cf; with D_cf deleted only "
                "marks whose S meets D1 or D_cf can survive, and none with a certified contraction does "
                "(re-screened here)", g["P4_x24g_rescreen"]),
    ]
    return [{"id": i, "subject": s, "grade": gr} for i, s, gr in f]


def tally(rows):
    return {s: sum(1 for r in rows if r["grade"] == s) for s in SEVERITIES}


def sha(path):
    return hashlib.sha256((HERE / path).read_bytes()).hexdigest()


def headline_numbers(ev):
    st, pfv, bf, q = ev["stencil"], ev["pfv"], ev["bf"], ev["quiver"]
    t = st["stencil"]["orome_AdS"]["targets"]
    rk = lambda k: [t[s]["ranks"][k]["neutral_rank"] for s in ("82", "86", "87")]
    orome, aule = pfv["seeds"]["orome"], pfv["seeds"]["aule"]
    alt = items(ev)[1]
    return {
        "h11": H11, "L": {k: v["L"] for k, v in st["tadpole"].items()},
        "N_O3": {k: v["N_O3"] for k, v in st["tadpole"].items()},
        "sum_chi_O7": {k: v["sum_chi_O7"] for k, v in st["tadpole"].items()},
        "required_neutral_82_86_87": [t[s]["required_neutral"] for s in ("82", "86", "87")],
        "neutral_all_three": rk("all_three"), "neutral_per_target": rk("per_target"),
        "neutral_per_target_cf_deleted": rk("per_target_cf_deleted"),
        "neutral_all_three_cf_deleted": rk("all_three_cf_deleted"),
        "image_pair_cap_82_86_87": [q["targets"][f"orome_AdS:{s}"]["image_pair_cap"] for s in ("82", "86", "87")],
        "coupled_bound_per_target": [q["targets"][f"orome_AdS:{s}"]["coupled_bound_per_target"] for s in ("82", "86", "87")],
        "allowed_surfaces": q["allowed_by_cap"],
        "orome_published": {k: orome["replays"]["published"][k] for k in ("Q", "det_N", "p", "K_prime", "cone_margin")},
        "aule_published": {k: aule["replays"]["published"][k] for k in ("Q", "det_N", "p", "K_prime", "cone_margin")},
        "minimum_Q": {"orome": orome["replays"]["minimum_Q"]["Q"], "aule": aule["replays"]["minimum_Q"]["Q"]},
        "all_even_minimum_Q": {"orome": orome["replays"]["all_even_minimum_Q"]["Q"],
                               "aule": aule["replays"]["all_even_minimum_Q"]["Q"]},
        "chambers_2face_equivalent": {"orome": orome["two_face_equivalent_chambers"],
                                      "aule": aule["two_face_equivalent_chambers"]},
        "bruteforce_box": bf["box"],
        "bruteforce_rows": {s: v["audit_rows_in_box"] for s, v in bf["comparison_with_track"]["seeds"].items()},
        "bruteforce_passes": {s: v["audit_passes_in_box"] for s, v in bf["comparison_with_track"]["seeds"].items()},
        "bruteforce_all_even_passes": {s: sum(1 for r in v["rows"] if r["grade"] == "PASS" and r["all_even_K"])
                                       for s, v in bf["seeds"].items()},
        "F10_K_prime_aule": aule["F10"]["exact_K_prime"],
        "dkmmr_det_N": 107648, "dkmmr_Q": pfv["dkmmr"]["Q"],
        "x24g_zero_deficit_marks": ev["x24g"]["summary"]["x24g_zero_deficit_marks"],
        "x24g_rescreened": ev["x24g"]["summary"]["mmns_marks_rescreened"],
        "x24g_survivors_cf_deleted": ev["x24g"]["summary"]["survivors"],
        "x24g_survivor_rays": ev["x24g"]["summary"]["survivor_rays"],
        "x24g_survivors_certified_contraction": ev["x24g"]["summary"]["survivors_certified_contraction"],
        "x24g_survivors_contain_alt_loci": {
            seed: sorted(set(alt[seed]) - set(ev["x24g"]["summary"]["survivor_rays"].get(f"{seed}/AdS", []))) == []
            for seed in alt},
        "trace_counterexamples": q["trace_claim_counterexamples"],
    }


def build_handoff(ev=None):
    ev = ev or evidence()
    g, alt = items(ev)
    v = verdicts(g, alt)
    rows = findings(g)
    led = (OUT / "compute_ledger.tsv").read_text().splitlines()[1:]
    cpu = sum(float(r.split("\t")[1]) for r in led if r.strip())
    return {
        "schema_version": 1, "audit": "X24K", "auditor_family": "claude-opus-5.5", "audited": TRACK,
        "branch": BRANCH, "base": BASE, "provenance": PROVENANCE,
        "item_grades": g, "verdicts": v, "findings": rows, "severity_tally": tally(rows),
        "headline": headline_numbers(ev),
        "alternative_loci": alt,
        "overall": ("CONFIRMED-WITH-CORRECTIONS" if v["stage1"].endswith("CONFIRMED") else "AMENDED"),
        "recommendation": "STOP the frozen orome stencil (82/86/87); keep K3a seeds on HOLD; run pilot (ii) next",
        "dod_gates": {"C1": "not met; route a2 narrowed to D1-adjacent P2/F0/dP1 loci in other chambers",
                      "Gate_ii_retirement": "not fired: PFVs with Q <= L confirmed"},
        "cpu_core_hours_ledger": round(cpu / 3600, 4), "remote_usd": 0, "push_or_pr": False,
        "files": {p: sha(p) for p in HANDOFF_FILES},
    }


def write_all():
    h = build_handoff()
    with (HERE / "wave24_handoff.json").open("w") as handle:
        json.dump(h, handle, indent=1, sort_keys=True, allow_nan=False)
        handle.write("\n")
    with (HERE / "findings.tsv").open("w") as handle:
        handle.write("id\tgrade\tsubject\n")
        for r in h["findings"]:
            handle.write(f"{r['id']}\t{r['grade']}\t{r['subject']}\n")
    return h


if __name__ == "__main__":
    out = write_all()
    print(json.dumps(out["verdicts"], indent=1))
    print(out["severity_tally"], out["overall"])
