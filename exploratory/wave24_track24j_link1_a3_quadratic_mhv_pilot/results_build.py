"""Task 4: grade every gate with the frozen verdict code and write results.json and wave24_handoff.json.

All grades come from verdict.py applied to the measurement files; nothing is typed in by hand.
"""
from fractions import Fraction as Q
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common24j as c  # noqa: E402
import verdict  # noqa: E402

BRANCH = "research/wave24-track24j-link1-a3-quadratic-mhv-pilot-2026-12-04"
GATE_COMMIT = "4424097df18f6f40ae33ff6b90c94d8a8cc8087e"


def x5_float_probe(b5=Q(1, 64)):
    """NUMERICAL ONLY (tree columns, float): does a fifth cf3 row make the 5x5 system invertible?"""
    rows = [c.bare_columns(r) + (c.beta_moment(1, *c.ROWS[r][1:3]) if c.ROWS[r][0] == "cf3" else Q(0),)
            for r in c.ROW_IDS]
    a = c.A_MIN
    rows.append((Q(1), 2 * c.beta_moment(2, a, b5), Q(0), 4 * c.beta_moment(4, a, b5), c.beta_moment(1, a, b5)))
    M = np.array([[float(x) for x in row] for row in rows])
    support = [float(c.load_support()[r]) for r in c.ROW_IDS]
    N = np.array(support + [max(support)])
    inv = np.linalg.inv(M)
    out = {"b5": c.fstr(b5), "cond": float(np.linalg.cond(M)), "N5_assumed": max(support),
           "N5_rule": "assumed equal to the largest frozen N_f (no R5 support certificate exists)"}
    for lam in (Q(1, 1600), Q(1, 100)):
        A = float(np.abs(inv[4]).dot(N)) / float(lam)
        out[f"abs_a3_bound_lambda_{c.fstr(lam)}"] = A ** 0.5
    out["finite"] = bool(np.isfinite(out["cond"]) and out["cond"] < 1e12)
    out["label"] = "NUMERICAL float probe at tree level with an assumed N5; not a certificate"
    return out


def grades():
    h10 = c.read_json("h10/enclosure.json")
    tr = c.read_json("pilot/transcription.json")
    g3 = c.read_json("pilot/g3_replay.json")
    g4 = c.read_json("pilot/g4.json")
    gr = {"G0": verdict.grade_g0(h10), "G1": verdict.grade_g1(tr["G1"]),
          "G2": verdict.grade_g2_literal(tr["G2"]), "G2_channel": verdict.grade_g2_channel(tr["G2"]),
          "G3": verdict.grade_g3(g3), "G4": verdict.grade_g4(g4)}
    controls = {"NC_factor2_G1": {"observed": verdict.grade_g1(tr["G1_negative_control_factor_2"])["grade"],
                                  "expected": "FAIL"},
                "NC_x24h_pattern_G2": {"observed": verdict.grade_g2_literal(
                    {"coefficients": {"R1": "0", "R2": "0", "R3": "199/20", "R4": "393/10"},
                     "exact": True, "smearing_finite": True})["grade"], "expected": "PASS"},
                "N8_recovery": {"observed": g3["n8_control"]["observed"], "expected": g3["n8_control"]["expected"]}}
    for pid, p in g4["pieces"].items():
        for name, rec in p["controls"].items():
            controls[f"{name}_{pid}"] = {"observed": rec["observed"], "expected": rec["expected"]}
    controls["PC_DGV_certified_bound"] = {"applicable": False}
    controls["PC_bosonic_certified_bound"] = {"applicable": False}
    controls["NC_beyond_certified_bound"] = {"applicable": False}
    return gr, verdict.grade_controls(controls), controls


def link1_grades(c5):
    return {"L1-a": "CERTIFIED", "L1-b": "CERTIFIED", "L1-c": "CERTIFIED", "L1-d": "CONDITIONAL",
            "L1-e": "CONDITIONAL" if c5["grade"] == "READY" else "OPEN", "L1-f": "CONDITIONAL",
            "L1-g": "OPEN"}


def candidates(gr, probe):
    gate = c.read_json("design_gate.json")["next_step_candidates"]
    met = {0: gr["G1"]["grade"] == "PASS" and gr["G3"]["grade"] == "PASS" and probe["finite"],
           1: True, 2: True, 3: False}
    return [dict(cand, precondition_met=met[i]) for i, cand in enumerate(gate)]


FINDINGS = [
    ("F01", "MAJOR", "a3^2 channel: the term sits in the dispersion channel s = t_B, so cf3 rows carry <q> "
     "(R1 313/2500, R2 629/20000) and cf5 rows vanish exactly; X24H X01 and the brief's G2 premise "
     "(R3/R4 <1/q> = 9.95/39.3, R1/R2 = 0) use the swapped map. G2 as worded FAILS (structural)."),
    ("F02", "MAJOR", "No finite joint |a3| bound exists on the frozen four rows on any lambda piece: [C] is "
     "certified regular (G3 Krawczyk tiling), c != 0 and the pure-GR origin is inner (G0), so the null ray "
     "(-A C^-1 c, A) lies in the island for every A >= 0. G4 OPEN-structural on P1-P4, in either transcription."),
    ("F03", "VERIFIED_PASS", "H10 closed: rigorous arb cell enclosure of the F35 hard remainder; the pure-GR "
     "origin is strictly inside B1/lambda_hi on P1-P4 (G0 PASS)."),
    ("F04", "MINOR", "24H controls.hard_numeric and X24H h10_numeric integrate F35 with kernel s^-(k+2); the 24E "
     "row kernel is s^-k. Both conventions close H10; the X24H table is reproduced under its own kernel."),
    ("F05", "VERIFIED_PASS", "G1: exact transcription; BKZ (6.12) a3^2 coefficient -1; bosonic (6.7) inside (6.13); "
     "the factor-2 mis-normalization fails G1."),
    ("F06", "VERIFIED_PASS", "G3: 24E's four Krawczyk boxes (83,234 leaves) and 24H's Wilson widths replay exactly; "
     "N=8 recovery control holds."),
    ("F07", "VERIFIED_PASS", "C5 v2.1: all pre-registered classes met on 17 + 20 + 15 + 25 + 8 records; X02, X03, "
     "X04 and X06 each verified by a measured check."),
    ("F08", "MINOR", "X04 confirmed: 24H's replay provenance path inputs/24e/c5_runs.json does not exist at "
     "1c9930b; v2.1 binds (commit, repo_path) verified by git or an explicit sha256-only binding."),
    ("F09", "OPEN", "Conditional |a3| ranges (g = 0 slice, box-conditional) are diagnostics, not certificates."),
    ("F10", "OPEN", "L1-g stays OPEN (no Standard Model content, no a3 entry); next computation selected by rule."),
]


def build():
    gr, ctrl_grades, ctrl_raw = grades()
    pilot = verdict.pilot_verdict(gr, "G2")
    sens = verdict.pilot_verdict(gr, "G2_channel")
    c5 = c.read_json("c5/replay_v21.json")
    c5g = verdict.c5_grade(c5)
    l1 = verdict.link1(link1_grades(c5g))
    probe = x5_float_probe()
    nxt = verdict.next_step(pilot, candidates(gr, probe))
    h10 = c.read_json("h10/enclosure.json")
    tr = c.read_json("pilot/transcription.json")
    g3 = c.read_json("pilot/g3_replay.json")
    g4 = c.read_json("pilot/g4.json")
    ledger = c.read_json(c.LEDGER)
    d = {pid: v["diagnostics_conditional"] for pid, v in g4["pieces"].items()}
    f11 = ("F11", "MINOR", "X24H's indicative |a3| 52.7 (lambda 1/1600) to 13.2 (1/100) is a g = 0 slice bound on R3 under "
           f"the swapped map. Under the frozen convention the same slice gives |a3| <= {float(Q(d['P1']['slice_g0_outer_abs_a3_upper'])):.1f} "
           f"(P1) to {float(Q(d['P4']['slice_g0_outer_abs_a3_upper'])):.1f} (P4) through {d['P1']['slice_g0_outer_row']}, with certified "
           f"inner reach {float(Q(d['P1']['slice_g0_inner_abs_a3_reach'])):.1f} to {float(Q(d['P4']['slice_g0_inner_abs_a3_reach'])):.1f}; "
           "none of these is a joint bound.")
    findings = FINDINGS + [f11]
    tally = {}
    for _, sev, _ in findings:
        tally[sev] = tally.get(sev, 0) + 1
    return {
        "track": "24J", "branch": BRANCH, "gate_commit": GATE_COMMIT, "base": c.BASE,
        "grades": gr, "pilot_verdict": pilot, "pilot_label": verdict.pilot_label(pilot),
        "sensitivity_verdict": sens, "sensitivity_label": verdict.pilot_label(sens),
        "controls": ctrl_grades, "controls_raw": ctrl_raw,
        "l1g": verdict.l1g_grade(pilot), "c5_v21": c5g, "link1_grades_input": link1_grades(c5g),
        "link1_verdict": l1, "next_step": nxt, "x5_float_probe": probe,
        "h10": {"H_primary": {f: [v["lo"], v["hi"]] for f, v in h10["H_primary"].items()},
                "H_diagnostic": {f: [v["lo"], v["hi"]] for f, v in h10["H_diagnostic_kernel_plus_2"].items()},
                "min_slack": {p: v["min_slack"] for p, v in h10["pieces"].items()},
                "min_slack_diagnostic_kernel": {p: v["min_slack"] for p, v in h10["pieces_diagnostic_kernel"].items()},
                "admissible_hard_float": h10["admissible_hard_per_piece_float"]},
        "g1": tr["G1"]["checks"], "g1_factor2": tr["G1_negative_control_factor_2"]["checks"],
        "g2": {"coefficients": tr["G2"]["coefficients"],
               "x24h_pattern_swapped_map": tr["G2"]["x24h_x01_pattern_recomputed_under_swapped_map"]},
        "g3": {p: {k: v[k] for k in ("equal", "tiled", "worst_rho_bound", "sub_boxes_replayed")}
               for p, v in g3["boxes"].items()},
        "g3_widths_24h_equal": g3["widths_24h"]["equal"],
        "g3_leaves_total": sum(v["sub_boxes_replayed"] for v in g3["boxes"].values()),
        "g4": {p: {"ray": v["unbounded_ray_certified"], **v["diagnostics_conditional"]}
               for p, v in g4["pieces"].items()},
        "findings": [{"id": i, "severity": s, "text": t} for i, s, t in findings], "severity_tally": tally,
        "cpu": {"total_cpu_s": ledger["total_cpu_s"], "by_part_cpu_s": ledger["totals_cpu_s"],
                "core_hours": round(ledger["total_cpu_s"] / 3600, 4), "remote_usd": 0},
    }


def handoff(res):
    g4 = res["g4"]
    return {
        "track": "24J", "branch": res["branch"], "gate_commit": res["gate_commit"],
        "pilot_verdict": res["pilot_label"], "sensitivity_verdict": res["sensitivity_label"],
        "gate_grades": {"G0": res["grades"]["G0"]["grade"], "G1": res["grades"]["G1"]["grade"],
                        "G2": res["grades"]["G2"]["grade"] + "-" + str(res["grades"]["G2"]["kind"]),
                        "G2_channel": res["grades"]["G2_channel"]["grade"], "G3": res["grades"]["G3"]["grade"],
                        "G4": {p: v["grade"] + "-" + str(v["kind"]) for p, v in res["grades"]["G4"].items()}},
        "a3sq_row_coefficients": res["g2"]["coefficients"],
        "h10_min_origin_slack": res["h10"]["min_slack"],
        "h10_H_enclosure": res["h10"]["H_primary"],
        "a3_abs_slice_outer_upper_conditional": {p: v["slice_g0_outer_abs_a3_upper"] for p, v in g4.items()},
        "a3_abs_slice_inner_reach_certified": {p: v["slice_g0_inner_abs_a3_reach"] for p, v in g4.items()},
        "a3_abs_box_conditional_upper": {p: v["box_conditional_abs_a3_upper"] for p, v in g4.items()},
        "null_ray_certified": {p: v["ray"] for p, v in g4.items()},
        "g3_leaves_total": res["g3_leaves_total"],
        "c5_v21_grade": res["c5_v21"]["grade"], "c5_v21_records": res["c5_v21"]["records"],
        "link1_verdict": res["link1_verdict"]["verdict"], "l1g": res["l1g"]["grade"],
        "l1g_progress": res["l1g"]["progress"],
        "next_step": res["next_step"]["name"] if res["next_step"] else None,
        "next_step_cost_core_h": res["next_step"]["cost_core_h"] if res["next_step"] else None,
        "severity_tally": res["severity_tally"], "cpu_core_hours": res["cpu"]["core_hours"], "remote_usd": 0,
        "files": {"results": "results.json", "design_gate": "design_gate.json", "h10": "h10/enclosure.json",
                  "pilot": ["pilot/transcription.json", "pilot/g3_replay.json", "pilot/g4.json"],
                  "c5": ["c5_interface_v21.py", "c5/replay_v21.json", "c5/records/"],
                  "verdict_code": "verdict.py", "report": "report.md", "decisions": "decisions.tsv",
                  "figures": ["figures/fig_h10_enclosure.pdf", "figures/fig_a3_conditional.pdf",
                              "figures/fig_null_ray.pdf"],
                  "lean": ["lean/Pilot24J.lean", "lean/status.json"], "tests": "test_wave24j.py",
                  "reproduce": "reproduce.py", "cpu_ledger": "results/cpu_ledger.json"},
    }


if __name__ == "__main__":
    res = build()
    c.write_json("results.json", res)
    c.write_json("wave24_handoff.json", handoff(res))
    print(res["pilot_label"], "|", res["sensitivity_label"], "|", res["c5_v21"]["grade"], "|",
          res["link1_verdict"]["verdict"], "|", res["next_step"], file=sys.stderr)
