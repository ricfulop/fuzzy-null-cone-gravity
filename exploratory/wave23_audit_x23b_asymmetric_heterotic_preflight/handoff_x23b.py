"""Build the X23B Wave 24 handoff from x23b_results.json (no other inputs).

Every numeric field is a pure function of the results dict; verdict strings
are the audit's recorded recommendations (VERDICTS below).  test_x23b.py
rebuilds this dict and mutates each leaf.
"""

META = {
    "audit": "X23B",
    "auditor": "claude-opus-5.5",
    "audited_track": "23B",
    "audited_commit": "a1c112b0ba2416b094043be42872e62e97914bc6",
    "branch": "research/wave23-audit-x23b-asymmetric-heterotic-preflight-2026-12-04",
    "base_commit": "35f67a9beda43ede9f3e26620517ffbb4a975e1b",
    "brief_sha256": "c50c49a60d73a113a00ad78ad662df25281b7e9a1b4a18f05911a431488bd79f",
    "source": "arXiv:2604.07950v2 Sec. 11, Eq. (11.5), Tables 14-15",
    "core_link": 3,
    "remote_usd": 0,
}

VERDICTS = {
    "family_count_first_matrix": "CONFIRMED six",
    "family_count_second_matrix": "six",
    "starting_point": "CORRECT",
    "route": "KILL",
    "C1_dilaton": "KILL in the one-loop origin patch (23B reading upheld); corrected potential OPEN",
    "C2": "FAIL for every GGSO matrix of the Eq. (11.5) basis",
    "M1_marginal_directions": "CONFIRMED, MAJOR, basis-wide",
    "M2_vacuum_energy": "CONFIRMED, downgraded to MINOR",
    "C4_spot_checks": "VERIFIED",
    "strike_recommendation": "bank one certified structural strike against the Eq. (11.5) Class 3 sub-family",
}

PER_23B_FINDING = {
    "V1": "VERIFIED_PASS", "V2": "VERIFIED_PASS", "C1": "CRITICAL", "V3": "VERIFIED_PASS",
    "M1": "MAJOR", "M2": "MINOR", "V4": "VERIFIED_PASS", "O1": "OPEN", "V5": "VERIFIED_PASS",
    "m1": "VERIFIED_PASS", "O2": "OPEN", "O3": "OPEN",
}

NEW_FINDINGS = {
    "N1": "CRITICAL", "N2": "MAJOR", "N3": "MINOR", "N4": "MINOR",
    "N5": "VERIFIED_PASS", "N6": "OPEN", "N7": "VERIFIED_PASS", "N8": "VERIFIED_PASS",
}

SEVERITY_TALLY = {"CRITICAL": 2, "MAJOR": 2, "MINOR": 3, "VERIFIED_PASS": 9, "OPEN": 4}


def _mat(results, label):
    return next(m for m in results["matrices"] if m["label"] == label)


def build_handoff(results):
    mats = results["matrices"]
    t1 = _mat(results, "T14-1")
    lam = results["Lambda_T14_1"]
    c4 = results["c4"]
    sc = results["scan"]
    a0 = results["a00_scan"]
    ho = dict(META)
    ho["verdicts"] = dict(VERDICTS)
    ho["per_23B_finding"] = dict(PER_23B_FINDING)
    ho["new_findings"] = dict(NEW_FINDINGS)
    ho["severity_tally"] = dict(SEVERITY_TALLY)
    ho["triplet_free_rows"] = sorted(m["label"] for m in mats if not any(m["V_triplet_states"].values()))
    ho["families"] = {m["label"]: m["families"] for m in mats}
    ho["tachyon_free"] = {m["label"]: len(m["tachyon_sectors"]) == 0 for m in mats}
    ho["gauge"] = {m["label"]: {"n_vectors": m["n_vectors"], "nonabelian": m["nonabelian"],
                                "n_abelian": m["n_abelian"]} for m in mats}
    ho["hidden_enhanced_rows"] = sorted(m["label"] for m in mats if m["n_vectors"] > 51)
    ho["massless_NB_NF"] = {m["label"]: [m["NB"], m["NF"]] for m in mats}
    ho["printed_Z_reproduced"] = sorted(m["label"] for m in mats if m.get("Z_printed_match"))
    ho["three_family_matrix_found"] = any(abs(m["families"][0]) == 3 for m in mats)
    ho["zero_mode_rank_eq11_5"] = [results["zero_mode_rank"]["eq11_5"][k][1] for k in ("b1", "b2", "b3")]
    ho["zero_mode_rank_eq11_1"] = [results["zero_mode_rank"]["eq11_1"][k][1] for k in ("b1", "b2", "b3")]
    ho["scan_net_histogram"] = sc["net_histogram"]
    ho["scan_any_odd_net"] = any(k % 2 for k, _ in sc["net_histogram"]) or a0["any_odd_net"]
    ho["a00_scan_N0_tachyon_free_a00_zero"] = a0["n_N0_tachyon_free_a00_zero"]
    ho["vacuum_energy"] = {
        "Lambda_over_M4_T14_1": lam["Lambda_cut10"],
        "Lambda_display_truncated_T14_1": round(lam["display_truncated_Lambda"], 7),
        "printed_T14_1": t1["printed_Lambda"],
        "printed_reproduced_by_display_truncation": sorted(
            m["label"] for m in mats if "Lambda_display_truncated" in m
            and abs(round(m["Lambda_display_truncated"]["Lambda"], 4) - m["printed_Lambda"]) < 1e-9),
        "row1_printed_value_explained": bool(lam["printed_row1_subset_hits"] or lam["printed_row1_signflip_hits"]),
        "truncation_minus_printed": {m["label"]: round(m["Lambda_display_truncated"]["Lambda"] - m["printed_Lambda"], 6)
                                     for m in mats},
        "m_ne_n_raw_contribution_T14_1": lam["m_ne_n_raw_contribution"],
        "negative_exponent_raw_contribution_T14_1": lam["offshell_raw_contribution"],
        "sign_negative_all_evaluations": all(float(v["Lambda"]) < 0 for v in lam["convergence"].values())
        and lam["display_truncated_Lambda"] < 0 and t1["printed_Lambda"] < 0,
    }
    ho["neutral_marginal_scalars"] = {
        "count_excluding_dilaton_axion": sum(1 for s in t1["neutral_scalars"] if "chi" in s),
        "phase_independent": results["ns_phase_independence"]["distinct_ns_signatures"] == 1,
    }
    ho["u1_traces_all_zero"] = all(all(v == "0" for v in m["u1_traces"].values()) for m in mats)
    ho["hidden_su2_b0_T14_1"] = sorted(set(t1["hidden_su2_b0"].values()))
    ho["c4"] = {"vev_set_equal_23B": c4["vev_set_equal_23B"], "vev_rank": c4["vev_rank"],
                "smith_in_23B_lattice": c4["smith_in_23B_lattice"],
                "smith_in_massless_lattice": c4["smith_in_massless_lattice"],
                "remaining_cartan_rank": c4["remaining_cartan_rank"],
                "witnesses_zero_sum": all(w["sum_is_zero"] for w in c4["witnesses"].values()),
                "yukawa_rank_per_charge_class": sorted({r["rank"] for rows in c4["yukawa_support_by_bidoublet_charge"].values() for r in rows if r["rank"]}),
                "yukawa_block_rank_all_bidoublets": c4["yukawa_block_rank_all_bidoublets"]}
    ho["next_computation"] = None
    ho["deliverables"] = ["report.md", "findings.tsv", "decisions.tsv", "wave24_handoff.json",
                          "x23b_results.json", "reproduce.py", "X23B.lean", "test_x23b.py",
                          "data/track23b_breaking_data.json", "data/track23b_replay_crosscheck.json"]
    return ho
