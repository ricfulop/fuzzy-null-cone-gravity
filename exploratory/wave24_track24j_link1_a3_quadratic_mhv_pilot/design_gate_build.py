"""Write design_gate.json (Task 0). Run once, before any new certificate; the gate commit freezes it.

Expected C5 classes are pre-registered here from the pinned archives: the 24E reviewed classes,
24H's expected v2 classes for the X24E records and its 15 adversaries, X24H's 25 expected
classes, plus this track's V-series for the v2.1 fixes.
"""
import common24j as c

GATE_FILES = ("common24j.py", "verdict.py", "design_gate_build.py", "fetch_inputs.py")


def expected_classes():
    runs = c.read_json("inputs/24e/c5_runs.json")["runs"]
    replay = c.read_json("inputs/24h/replay_results.json")
    own = c.read_json("inputs/x24h/c5_own.json")
    e24 = {n: {"reviewed": d["got"], "raw": "INVALID" if d["got"] == "INVALID" else "UNDECIDED"}
           for n, d in runs.items()}
    x24e = {n: {"reviewed": v["expected_v2"], "raw": v["raw"]} for n, v in replay["X24E"].items()}
    adv24h = {a["name"]: a["expected"] for a in replay["24H_adversarial"]}
    advx24h = {a["name"]: a["expected"] for a in own["adversarial"]}
    vseries = {
        "V01_legacy_v2_provenance_path_absent_at_commit": "UNDECIDED",
        "V02_sha256_only_binding_replay": "PASS",
        "V03_repo_path_at_wrong_commit": "UNDECIDED",
        "V04_conversion_without_declared_shift": "UNDECIDED",
        "V05_E_interior": "PASS",
        "V06_E_far_below_window": "INVALID",
        "V07_replay_scope_in_class_result": "PASS",
        "V08_admission_scope_in_class_result": "PASS",
    }
    return {"24E": e24, "X24E": x24e, "24H_adversarial": adv24h, "X24H_adversarial": advx24h,
            "V_series": vseries}


def gate():
    exp = expected_classes()
    rows = {r: {"moment": m, "q_interval": [c.fstr(a), c.fstr(b)], "kernel_power": k,
                "smearing": "normalized Beta(3,3): 30 t^2 (1-t)^2 dt, q = a + (b - a) t"}
            for r, (m, a, b, k) in c.ROWS.items()}
    return {
        "schema": 1,
        "track": "Wave 24 Track 24J: Link 1 a3-quadratic MHV pilot, H10 closure, C5 v2.1",
        "base": c.BASE,
        "frozen": "2026-12-04, committed before any new certificate (Task 0)",
        "inputs": {"24E": c.C24E, "24H": c.C24H, "X24E": c.CX24E, "X24H": c.CX24H,
                   "manifest_sha256": c.sha256_file("inputs/manifest.tsv")},
        "rows": {
            "inherited_from": f"{c.C24E}:{c.DIR24E}/common24e.py (ROWS, beta_moment, bare_columns)",
            "rows": rows,
            "lambda_pieces": [[c.fstr(a), c.fstr(b)] for a, b in c.LAMBDA_PIECES],
            "lnE_window": [c.fstr(x) for x in c.L_WINDOW],
            "model": "t_f = lambda (S_A + l S_B + H_f) + sum_k [C0 + lambda (D_A + l D_B)]_fk g_k + c_f a3^2, "
                     "l = 2 ln E; H_f = 0 on the N=8 slice (hard remainder cancelled by N=8 matter), "
                     "H_f = pure-GR F35 hard remainder off it",
            "outer_set": "|t_f| <= N_f / lambda (24E support.json, reflection lemma)",
            "inner_set": "B1 / lambda_hi on a piece (24E inner_box.json r_f)",
        },
        "channel_convention": {
            "label_map": "BKZ t_B -> s (equal-helicity channel, the dispersion variable), s_B -> t = -q, u_B -> u",
            "sources": [f"{c.C24E}:{c.DIR24E}/vendor/16c/ircore.py gr_one_loop_parts docstring",
                        f"{c.C24E}:{c.DIR24E}/vendor/16c/ircore.py module docstring ('s joins the equal-helicity legs')",
                        "BKZ 2103.12728 (4.1), (5.4)-(5.7), (6.11)-(6.13), App. F eq. (F35)"],
            "a3sq_term": "BKZ (4.1) |beta_R3|^2 s_B u_B / t_B; stripped by (kappa/2)^2 = 8 pi G with "
                         "a3 = beta_R3/(kappa/2): a3^2 t u / s in 24E labels",
            "pre_freeze_expectation": "cf3 rows: oint a3^2 t u/s^2 = a3^2 q, smeared <q>: R1 313/2500, R2 629/20000; "
                                      "cf5 rows: oint a3^2 t u/s^4 = 0 exactly. This is the opposite of the X24H X01 "
                                      "pattern (R3/R4 <1/q>, R1/R2 = 0) quoted by the brief's G2.",
        },
        "gates": {
            "G0": {"statement": "H10 closed: rigorous arb interval enclosure of the F35 hard remainder H_f per row on "
                                "sub-arcs (q x theta cells); pure-GR origin target lambda (S_A + l S_B + H_f) strictly "
                                "inside B1/lambda_hi at every (lambda, l) of P1-P4",
                   "primary_kernel": "s^-k with k = 1 (cf3), 3 (cf5): the 24E row kernel applied to the stripped f",
                   "diagnostic_kernel": "s^-(k+2): the convention of 24H controls.hard_numeric and X24H h10_numeric, "
                                        "reported for comparison with X24H's table (does not grade)",
                   "corner_argument": "|lambda X(l)| is increasing in lambda and convex in l, so the maximum over a "
                                      "piece is attained at (lambda_hi, l_lo) or (lambda_hi, l_hi)",
                   "measurement": {"rigorous": "bool", "pieces": {"Pk": {"min_slack": "rational string"}}},
                   "pass": "rigorous and min_slack > margin on P1-P4"},
            "G1": {"statement": "exact transcription of the a3^2 term; normalization reproduces BKZ (6.12)'s a3^2 "
                                "coefficient -1; bosonic string (6.7) inside (6.13) with a rational zeta(3) enclosure",
                   "measurement": {"checks": ["unit_coefficient", "label_map_24e_bkz", "row_residue_identity",
                                              "n8_slice_a3_zero", "bkz_612_a3sq_coefficient",
                                              "bosonic_613_slack_lower"]},
                   "pass": "all boolean checks true, coefficient exactly -1, bosonic slack > margin"},
            "G2": {"statement": "brief wording, graded literally: exact nonzero a3^2 coefficients in R3 and R4 at the "
                                "frozen q with finite smearing; R1 and R2 exactly 0",
                   "failure_kinds": {"structural": "measured pattern is the channel swap (R3 = R4 = 0, R1, R2 nonzero)",
                                     "data": "any other mismatch"},
                   "diagnostic_G2_channel": "exact, finite smearing, nonzero in at least one frozen row; "
                                            "used only for the sensitivity verdict"},
            "G3": {"statement": "a3 = 0: 24E's four Krawczyk boxes (verbatim island24e.piece_box) and 24H's Wilson "
                                "widths (verbatim wilson.solve_piece) reproduced exactly; N=8 recovery is a separate "
                                "control (archived N8 C5 records at a3 = 0 replay to their classes)",
                   "pass": "every replayed half-width string equal, tiled, and 24H widths equal"},
            "G4": {"statement": "certified two-sided |a3| bound on every lambda piece over the full ln E window, "
                                "joint in (g0, g2, g3, g4, a3^2) through the row system and the outer set",
                   "pass": "finite certified joint bound with exclusion margin > margin",
                   "open_structural": "certified unbounded null ray: [C] regular on the piece (Krawczyk rho <= 1/4 "
                                      "from the G3 replay), c != 0, origin inner (G0): for every A >= 0 the point "
                                      "(-A C^-1 c, A) is in the island at each (lambda, l)",
                   "open_data": "neither a finite bound nor a certified obstruction",
                   "diagnostics_never_pass": ["g = 0 slice outer bound A <= min_f (N_f/lambda - lambda T_f)/c_f",
                                              "g = 0 slice inner reach (r_f/lambda_hi - lambda |T_f|)/c_f",
                                              "box-conditional bound with g in 24E's a3 = 0 boxes (circular)"]},
        },
        "margin_rule": {"tolerance": "1/10000000000", "factor": 100, "margin": c.fstr(c.MARGIN),
                        "applies_to": "every certified slack, coefficient magnitude and exclusion margin"},
        "stop_rule": "if G0 or G1 fails, stop and report (no G2-G4 grading beyond recording)",
        "verdict_classes": {
            "A3-BOUND-CERTIFIED": "G0-G4 pass on all pieces",
            "A3-BOUND-PARTIAL": "G0-G3 pass and G4 passes on a named subset",
            "PILOT-FAIL": "failed gates named, each structural or data",
            "INCOMPLETE": "a gate lacks its measurement",
            "sensitivity_verdict": "same rule with G2 replaced by the G2_channel diagnostic; reported, never headline",
        },
        "controls": {
            "PC_DGV": "type-II tree point (D'Hoker-Green-Vanhove 1502.06698 via 24E PC3_string_tree_box), a3 = 0: "
                      "satisfies every certified bound and every conditional diagnostic",
            "PC_bosonic": "BKZ (6.7): a3^2 = 1 with f00 = 3 + 2 zeta(3): inside (6.13); inside each conditional bound",
            "NC_beyond": "on the g = 0 slice, A = 2 x the outer slice bound is excluded at every corner with margin; "
                         "the same A on the null ray is NOT excluded (structural witness)",
            "NC_factor2": "a3^2 coefficient doubled: G1 must FAIL (BKZ (6.12) coefficient becomes -2)",
            "NC_x24h_pattern": "the X24H X01 pattern fed to grade_g2_literal passes, the measured one fails "
                               "(grade-flip on the measured coefficients)",
        },
        "c5_v21": {
            "fixes": {
                "X02": "conversion admission requires a declared shift and containment of the submitted box plus "
                       "shift in the reviewed converted box; else UNDECIDED (A08 -> UNDECIDED)",
                "X03": "E endpoints decided by rigorous exp enclosures of e^-10 and e^-4.2587 at 256 bits; records "
                       "just inside either edge classify without crashing (A14, A25 -> PASS)",
                "X04": "replay attestations derived from the pinned archive bytes; the class result carries "
                       "'scope' (REPLAY-BENCHMARK or REVIEWED-ADMISSION); provenance (commit, repo_path) must "
                       "exist at the commit with matching sha256, or be declared sha256-only",
                "X06": "PASS definition pinned by sha256; empty role table fails closed; one IR scheme is a "
                       "single-string, single-value check across roles",
            },
            "expected": exp,
            "expected_count": sum(len(v) for v in exp.values()),
            "grade": "READY iff all records meet expected, no crash, X02/X03/X04/X06 verified; else NOT-READY",
        },
        "budget": {"cpu_core_hours_cap": 2, "part_A": 0.25, "part_B": 1, "part_C": 0.25,
                   "load_rule": "one compute process, <= 2 threads, <= 30 core-min per job, back off while "
                                "1-min load > 16 (checked in-process before each job)", "remote_usd": 0},
        "optional_extension_X5": {
            "status": "pre-registered optional; run only if reserve >= 0.5 core-h remains after Parts A-C; "
                      "never changes the frozen-rows pilot verdict",
            "row": {"R5": {"moment": "cf3", "q_interval": ["1/2500", "1/64"], "kernel_power": 1}},
            "rule_for_b5": "geometric continuation of the frozen stencil 1/4, 1/16 -> 1/64; float probe of "
                           "1/64, 1/8, 1/2 disclosed in decisions.tsv",
        },
        "next_step_candidates": [
            {"name": "R5 lift: one more cf3 row on [1/2500, 1/64], 5x5 joint Krawczyk with the a3^2 column",
             "cost_core_h": ["3/10", "1/2"], "addresses": ["G4"], "precondition": "G1, G3 pass; float probe finite"},
            {"name": "24H route (a): nonmaximal contacts and Born dressings", "cost_core_h": ["4", "8"],
             "addresses": ["L1-g", "G4"], "precondition": "always"},
            {"name": "graviton-photon rows", "cost_core_h": ["6", "12"], "addresses": ["L1-g"],
             "precondition": "always"},
            {"name": "L1-d finite parts", "cost_core_h": ["2", "6"], "addresses": ["L1-d"],
             "precondition": "compatible amplitudes exist (not met)"},
        ],
        "verdict_code": {"file": "verdict.py", "rule": "erratum 51: grades from measured checks; grade-flip tests"},
        "gate_file_sha256": {f: c.sha256_file(f) for f in GATE_FILES},
    }


if __name__ == "__main__":
    c.write_json("design_gate.json", gate())
    print("design_gate.json written")
