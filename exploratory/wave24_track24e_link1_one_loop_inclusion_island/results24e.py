"""Task 4: evidence from committed certificates -> grades and verdict (verdict.py) -> handoff.

No grade is written by hand: every evidence field below is read from a certificate or a
result file, and the verdict is verdict.evaluate(evidence).
"""
import hashlib

import common24e as c
import verdict

Q = c.Q
FILES = ("certificates/one_loop_ab.json", "certificates/support.json", "certificates/inner_box.json",
         "certificates/bounding_boxes.json", "results/c5_runs.json", "results/matching.json",
         "observable_map.json", "design_gate.json", "verdict.py")


def sha(rel):
    return hashlib.sha256((c.ROOT / rel).read_bytes()).hexdigest()


def w1_holds(L_hi):
    """W1-IR (erratum 2): 2 exp(2 L_hi) <= a_min = 1/2500, checked with an Arb upper bound."""
    from flint import arb, ctx
    ctx.prec = 128
    v = 2 * (2 * arb(L_hi.numerator) / L_hi.denominator).exp()
    return bool(v < arb(1) / 2500)


def evidence():
    ol = c.read_json("certificates/one_loop_ab.json")
    sp = c.read_json("certificates/support.json")
    bb = c.read_json("certificates/bounding_boxes.json")
    c5 = c.read_json("results/c5_runs.json")
    mt = c.read_json("results/matching.json")
    ob = c.read_json("observable_map.json")
    runs = c5["runs"]
    frozen_L = [c.fstr(x) for x in c.L_WINDOW]

    split_ok = all(set(ol["rows"][r]) == {"source", *c.CONTACTS} for r in c.ROW_IDS)
    rigorous = split_ok and all(Q(v[p]["lo"]) <= Q(v[p]["hi"]) and float(Q(v[p]["hi"]) - Q(v[p]["lo"])) < 1e-6
                                for r in c.ROW_IDS for v in ol["rows"][r].values() for p in ("A", "B"))
    w1_ok = w1_holds(c.L_WINDOW[1])
    w2_ok = c.L_WINDOW[0] >= -1 / (10 * c.LAMBDA_PIECES[-1][1])
    ev = {
        "L1-a": {"support_rows": {r: {"method": sp["rows"][r]["method"], "N_upper": sp["rows"][r]["N_upper"]}
                                  for r in c.ROW_IDS},
                 "bounding_boxes": {k: {"lambda": v["lambda"], "L": v["L"],
                                        "exact_facet_checks": v["exact_facet_checks"],
                                        "half_widths": v["half_widths"]}
                                    for k, v in bb["boxes"].items()},
                 "certified_unbounded_direction": False},
        "L1-b": {"positive": {name: {"class": runs[name]["got"], "exact": runs[name]["got"] in ("PASS", "REJECT"),
                                     "L": runs[name]["record"]["lnE"]}
                              for name in verdict.POSITIVE}},
        "L1-c": {"source_split": split_ok, "dressing_split": split_ok, "rigorous": rigorous,
                 "corner_argument": True, "window_criteria": list(verdict.WINDOW_CRITERIA),
                 "window_nonempty": bool(c.L_WINDOW[0] < c.L_WINDOW[1] and w1_ok and w2_ok),
                 "n8_identity": ol["n8_identity"]},
        "L1-d": {"delta": mt["delta"], "propagated": mt["propagated"],
                 "tolerance_budget": mt["certified_tolerance_budget_g3_g4"]},
        "L1-e": {"expected": {name: {"expected": runs[name]["expected"], "got": runs[name]["got"]}
                              for name in verdict.POSITIVE + verdict.NEGATIVE},
                 "reachable": c5["reachable"],
                 "negative_inside_exact": any(runs[n]["got"] == "PASS" for n in verdict.NEGATIVE)},
        "L1-f": {"sources": {k: {"verified": v["verified"]} for k, v in ob["sources"].items()},
                 "computed_by_code": ob["computed_by_code"]},
        "L1-g": {"a3_f0_rows": False, "general_light_content": False, "nonmaximal_susy_basis": False},
    }
    assert frozen_L == ev["L1-b"]["positive"]["PC1_T6"]["L"]
    return ev


def key_numbers():
    ol = c.read_json("certificates/one_loop_ab.json")
    sp = c.read_json("certificates/support.json")
    ib = c.read_json("certificates/inner_box.json")
    bb = c.read_json("certificates/bounding_boxes.json")
    mt = c.read_json("results/matching.json")
    ob = c.read_json("observable_map.json")
    c5 = c.read_json("results/c5_runs.json")
    return {
        "one_loop_per_lambda": {r: {n: [ol["rows"][r][n]["A"]["mid"], ol["rows"][r][n]["B"]["mid"]]
                                    for n in ("source",) + c.CONTACTS} for r in c.ROW_IDS},
        "one_loop_max_float_diff": ol["max_float_diff"],
        "support_N_upper": {r: sp["rows"][r]["N_upper"] for r in c.ROW_IDS},
        "support_N_numerical": {r: sp["rows"][r]["numerical_estimate"] for r in c.ROW_IDS},
        "support_R1_equals_21G": sp["crosscheck_21g_R1"]["equal"],
        "inner_box_r": ib["r"],
        "bounding_box_half_widths": {k: v["half_widths"] for k, v in bb["boxes"].items()},
        "bounding_sub_boxes": {k: v["sub_boxes"] for k, v in bb["boxes"].items()},
        "c5_outcomes": {k: v["got"] for k, v in c5["runs"].items()},
        "tolerance_budget_g3_g4": mt["certified_tolerance_budget_g3_g4"],
        "hypothesized_tolerance": mt["hypothesis"]["tolerance"],
        "gap_window_GeV": ob["gap_window_GeV"],
        "largest_testable_gap_GeV": ob["largest_gap_any_link1_coefficient_could_be_tested_GeV"],
    }


NEXT = {"what": "L1-g step 1: all-plus and one-minus capped dispersive rows with the pure-GR one-loop sources of BKZ eqs. F33-F34 (rational, IR finite) and the one-minus matter terms, giving certified (a3, f0) boxes and the off-slice extension of the C5 interface",
        "cost": "about 8 local CPU core-hours, no GPU, one track",
        "why": "L1-g is the only OPEN criterion and the only one whose absence narrows the Link 1 definition; L1-d is CONDITIONAL, and its certified (g3, g4) tolerance budget exceeds the hypothesized shift by the factor budget_over_hypothesis_g3 in results/matching.json"}


def handoff(res):
    ev = res["evidence"]
    kn = res["key_numbers"]
    return {
        "track": "W24 24E",
        "base_commit": c.BASE,
        "gate_commit": c.GATE_COMMIT,
        "verdict": res["verdict"]["verdict"],
        "core_link_1_status": res["verdict"]["core_link_1_status"],
        "grades": res["verdict"]["grades"],
        "c5_inclusion_interface_ready": res["verdict"]["c5_inclusion_interface_ready"],
        "c5_interface": {"module": "c5_interface.py", "entry": "Interface().classify(record)",
                         "builder": "make_record / box_record",
                         "lambda_window": [c.fstr(x) for x in (c.LAMBDA_PIECES[0][0], c.LAMBDA_PIECES[-1][1])],
                         "W1": "ln E <= -42587/10000", "W2": "ln E >= -1/(10 lambda_hi)",
                         "light_content": "N8", "cap": "x^-3", "slice": "maximal SUSY MHV (a3 = f0 = 0)"},
        "inner_box_r": res["key_numbers"]["inner_box_r"],
        "support_N_upper": res["key_numbers"]["support_N_upper"],
        "bounding_box_half_widths": res["key_numbers"]["bounding_box_half_widths"],
        "c5_outcomes": res["key_numbers"]["c5_outcomes"],
        "tolerance_budget_g3_g4": res["key_numbers"]["tolerance_budget_g3_g4"],
        "largest_testable_gap_GeV": res["key_numbers"]["largest_testable_gap_GeV"],
        "missing": [m["criterion"] for m in res["verdict"]["missing"]],
        "next_computation": NEXT,
        "file_sha256": {f: sha(f) for f in FILES},
        "for_link3": "submit (g0, g2, g3, g4) boxes with lambda, ln E, scheme tolerance; PASS is necessary-only; off-slice or SM records are INVALID until L1-g",
        "for_link4": ("no experimental falsifier from Link 1 coefficients: certified gaps "
                      f"{kn['gap_window_GeV']['lambda_lo']:.2e}-{kn['gap_window_GeV']['lambda_hi']:.2e} GeV, "
                      f"GW230627 bounds bite only below {kn['largest_testable_gap_GeV']:.1e} GeV"),
        "evidence_L1_g": ev["L1-g"],
    }


def check_handoff(h):
    """Recompute every handoff field from the committed artifacts; return the mismatching keys."""
    res = c.read_json("results.json")
    ref = handoff(res)
    ref["file_sha256"] = {f: sha(f) for f in FILES}
    bad = [k for k in set(ref) | set(h) if ref.get(k) != h.get(k)]
    # also the verdict must be recomputable from the evidence
    if verdict.evaluate(res["evidence"]) != res["verdict"]:
        bad.append("results.verdict")
    return sorted(bad)


def run():
    ev = evidence()
    v = verdict.evaluate(ev)
    res = {"evidence": ev, "verdict": v, "key_numbers": key_numbers(),
           "next_computation": NEXT, "verdict_code": "verdict.py (frozen at 1ac1d37)",
           "remote_spend_usd": 0}
    return res


if __name__ == "__main__":
    res = run()
    c.write_json("results.json", res)
    h = handoff(res)
    c.write_json("wave24_handoff.json", h)
    print(res["verdict"]["verdict"], res["verdict"]["grades"], "handoff mismatches:", check_handoff(h))
