"""Reproduce every number of Audit X21A.

    python3 reproduce.py            # recompute, write audit_handoff.json and results/*.json
    python3 upstream_check.py DIR   # (separately) rerun Track 21A in a fresh clone under DIR

All mathematics is exact (sympy over QQ, Python integers and fractions) and runs on local CPU.
Track 21A's code is never imported; upstream_check.py runs it as a subprocess in a clone.
"""

import sys

sys.dont_write_bytecode = True

import json  # noqa: E402
import os  # noqa: E402
import re  # noqa: E402
import subprocess  # noqa: E402
from pathlib import Path  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import probe2_cr1  # noqa: E402
import probe3_geometry  # noqa: E402
import probe4_cr2  # noqa: E402
import probe5_m  # noqa: E402

LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
LEAN_FILE = HERE / "lean" / "X21A.lean"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
LEAN_MUTATIONS = {
    "printed_sign_in_cr1_forced": ("theorem cr1_forced (i j k : Sgn) : forcedC i j k = opp (i * j * k)",
                                   "theorem cr1_forced (i j k : Sgn) : forcedC i j k = (i * j * k)"),
    "printed_6_1_reading_of_M": ("def Mfive : List Int := [0, 0, -2, 0, -1]",
                                 "def Mfive : List Int := [0, -2, 0, 0, -1]"),
    "anomaly_entry": ("A11 = -18 ∧", "A11 = -17 ∧"),
    "uniform_chi_Y_on_type_A": ("def chiA : List Int := [1, 1, 1, -1, -1, -1, 1, -1]",
                                "def chiA : List Int := [1, 1, 1, 1, 1, 1, 1, 1]"),
    "effectivity_q_8": ("p = 8 ∧ q = 7 ∧ r = 4 ∧ r' = 4 := by", "p = 8 ∧ q = 8 ∧ r = 4 ∧ r' = 4 := by"),
    "odd_section_of_O20_under_second_flip": ("def charsO20 (eu : Sgn) : List Sgn := [pos, eu, pos]",
                                             "def charsO20 (eu : Sgn) : List Sgn := [pos, neg, pos]"),
}
ENV = {**os.environ, "ELAN_OFFLINE": "1", "OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2",
       "MKL_NUM_THREADS": "2", "TORCH_NUM_THREADS": "4", "PYTHONDONTWRITEBYTECODE": "1"}


def strip_lean_comments(src):
    src = re.sub(r"/-.*?-/", "", src, flags=re.S)
    return re.sub(r"--[^\n]*", "", src)


def lean_compile(source=None):
    if source is None:
        p = subprocess.run([LEAN, str(LEAN_FILE)], capture_output=True, text=True, env=ENV)
    else:
        p = subprocess.run([LEAN, "--stdin"], input=source, capture_output=True, text=True, env=ENV)
    return p.returncode, p.stdout + p.stderr


def lean_status():
    src = LEAN_FILE.read_text()
    code = strip_lean_comments(src)
    rc, out = lean_compile()
    axioms = set()
    for line in out.splitlines():
        m = re.search(r"depends on axioms: \[(.*)\]", line)
        if m:
            axioms |= {a.strip() for a in m.group(1).split(",") if a.strip()}
    muts = {}
    for name, (old, new) in LEAN_MUTATIONS.items():
        assert src.count(old) == 1, name
        mrc, mout = lean_compile(src.replace(old, new))
        muts[name] = {"compile_fails": mrc != 0 and "error" in mout}
    return {
        "file": "lean/X21A.lean", "lean_version": "4.36.0", "imports": re.findall(r"^import .*", src, re.M),
        "returncode": rc, "errors": out.count("error:"), "warnings": out.count("warning:"),
        "theorems": len(re.findall(r"^theorem ", code, re.M)),
        "sorry": len(re.findall(r"\bsorry\b", code)), "native_decide": len(re.findall(r"native_decide", code)),
        "axioms_union": sorted(axioms), "axioms_allowed": axioms <= ALLOWED_AXIOMS,
        "print_axioms_lines": sum(1 for line in out.splitlines() if "axioms" in line),
        "mutations": muts, "live_mutations": sum(1 for m in muts.values() if m["compile_fails"]),
    }


UPSTREAM_KEYS = ("ancestry", "clean_pytest", "commit_times", "control_bytes", "decisions_appended_ids",
                 "decisions_gate_rows", "decisions_gate_rows_unchanged_in_results", "decisions_results_rows",
                 "gate_to_results_changed_files", "handoff_restored", "handoff_sha256", "mirror_extra_files",
                 "mirror_identical", "mutations", "post_restore_pytest", "reproduce_byte_identical",
                 "reproduce_returncode", "upstream_files")


def upstream_summary():
    u = json.loads((HERE / "upstream_integrity.json").read_text())
    out = {k: u[k] for k in UPSTREAM_KEYS}
    out["clean_pytest"] = {k: v for k, v in u["clean_pytest"].items() if k != "seconds"}
    out["all_mutations_caught"] = all(m["caught"] for m in u["mutations"].values())
    return out


SEVERITY_21A = [
    # claim, 21A label, audit outcome, audit severity, note
    ("V1 kernel, pairings, acyclicity", "VERIFIED_PASS", "CONFIRMED", "VERIFIED_PASS",
     "Smith row (1 0), kernel (1,-1) = -F_Y, F_Y^2 = -2, pairings 0, bulk cohomology [0,0,0]"),
    ("V2 unique effective row", "VERIFIED_PASS", "CONFIRMED", "VERIFIED_PASS",
     "complete box search: 9 effective rows, unique row for N = (1,0); three inequalities suffice"),
    ("CR1 printed p(c) contradicts tracelessness", "CRITICAL", "CONFIRMED", "MAJOR",
     "exact; a one-sign repair keeps every Table 10 matter label, so it alone does not stop the route"),
    ("V3 repaired member: Klein V4, Tate lift, split I5", "VERIFIED_PASS", "CONFIRMED", "VERIFIED_PASS",
     "21A witness plus 5 random members of lift types A, C, D"),
    ("M1 eight (4,6,12) points, six 5_13 nodes", "MAJOR", "CONFIRMED", "MAJOR",
     "the eight points are exactly the fixed points of the involution on the ten-curves"),
    ("V4 target index arithmetic", "VERIFIED_PASS", "CONFIRMED", "VERIFIED_PASS",
     "F_Y restrictions match Table 6 at (N1,N2) = (1,0); three families, two Higgs pairs"),
    ("M2 5_3 four components (-1,-1,+1,+1)", "MAJOR", "CONFIRMED", "MINOR",
     "forced in every type-A member (a5 = u0 u1 q2); two components are the fixed lines"),
    ("CR2 ordinary 10_5 equivariant-index obstruction", "CRITICAL", "CONFIRMED (scope widened)", "CRITICAL",
     "global Lefschetz bound 4 (A), 2 (C, D) < 6 for every lift, flux, linearization and assignment"),
    ("M3 conditional mixed anomaly", "MAJOR", "CONFIRMED", "MINOR",
     "-2[[9,6],[6,4]], rank 1, null (2,-3); bears on continuous U(1)s only"),
    ("m1 volume ray tau_S = j^2", "MINOR", "CONFIRMED", "MINOR", "(1/2)[S].J^2 = j^2"),
    ("m2 Eq. (6.1) repair", "MINOR", "CONFIRMED", "MINOR", "M_{5_15} = -2, M_{5_13} = 0 reproduces Table 10"),
    ("O1 parity-preserving singlet vacuum", "OPEN", "AGREED", "OPEN", "no compact F- and D-flat vacuum"),
    ("O2 next computation: 10_5 complex at two points plus gluing", "OPEN", "RE-SCOPED", "OPEN",
     "10_1 meet 10_5 is two free orbits (trace 0); the only loophole is the eight non-minimal fixed points"),
    ("O3 compact resolution, shifted flux, point surfaces", "OPEN", "AGREED", "OPEN", "not attempted"),
    ("O4 flux-sensitive unification", "OPEN", "AGREED", "OPEN", "not attempted"),
]

NEW_FINDINGS = [
    ("N1", "MINOR", "21A's lift classification omits flip-both lifts (types C and D). Both are admissible "
     "(Klein V4, equivariant Tate, split I5) but obstructed by the Lefschetz bound (2 < 6). 'Exactly one "
     "ruling flips' holds only for the non-R lift with s -> -s."),
    ("N2", "VERIFIED_PASS", "Global holomorphic-Lefschetz obstruction: sum over ten-curves of |Tr_Q| + |Tr_u| "
     "is at most max(F+, F-) per curve, giving 4 (type A) and 2 (types C, D) against the 6 needed for three "
     "uniform-parity Q and u^c families. Independent of flux, linearization, spin and ramification twists, "
     "gauge-centre composition and the assignment of Table 10 fields to curves."),
    ("N3", "MINOR", "21A's proposed next computation includes gluing at 10_5 meet 10_1. In 21A's lift (type A) those four "
     "points are two free orbits, so no module there changes a trace. The only loophole is point-supported modes at the "
     "non-minimal fixed points (8 in type A, 2 in type D, none in type C)."),
    ("N4", "VERIFIED_PASS", "Outer lifts (composition with the elliptic inversion) swap the node branches of "
     "the I5 fibre, reverse the A4 chain and do not commute with SU(5); the R-parity lift exists inner only "
     "for flip-both (type C) and is obstructed."),
    ("N5", "OPEN", "General screen for other GUT divisors: N_nm = [a1].[c] + [a7].[a8] forced (4,6,12) "
     "points in every 2+2+1 traceless model, positive on every quadric row with N != 0. At an isolated fixed "
     "point (tangent action -1, normal eigenvalue nu) b_k has fibre character nu but must carry lambda rho^(5-k), "
     "so it vanishes there whenever nu != lambda rho^(5-k). With rho = lambda (flip-both lifts of the quadric) a "
     "non-R lift with nu = -1 forces all b_k = 0, an R lift with nu = +1 forces b5 = b3 = 0 (type C) and an R lift "
     "with nu = -1 forces b4 = b2 = b0 = 0. Other divisors are not screened."),
]

ESCAPES = [
    ("Ruling exchange", "excluded by certificate", "sends F_Y to -F_Y and (8,7) to (7,8)"),
    ("Second-ruling flip (id, flip)", "excluded by certificate",
     "O(2,0) has no odd section, so c = 0, a2 = a3 = 0, b0 = 0; non-coprime solutions merge matter curves"),
    ("R-parity lift lambda = -1, first ruling (type B)", "excluded by certificate",
     "every b_k vanishes along u0 u1 = 0: codimension-two (4,6,12)"),
    ("R-parity lift lambda = -1, both rulings (type C)", "excluded by certificate",
     "admissible member exists; Lefschetz bound 2 < 6; fixed points are SO(12) points; non-minimal points are free orbits"),
    ("Z4^R", "excluded by argument",
     "its order-two element is a non-R involution of type A or D (bound 4 or 2), or a fibre inversion that does not commute with SU(5)"),
    ("Non-R lift on both rulings (type D)", "excluded by certificate",
     "admissible member exists; Lefschetz bound 2 < 6; its fixed points on both ten-curves are the same two (4,6,12) "
     "points of V(a1, a7, a8), which fall under the open row below"),
    ("Non-diagonal Tate lift or fibre automorphism", "excluded by certificate and argument",
     "j is not identically 0 or 1728 and the generic Tate SU(5) model has no Mordell-Weil sections, so the only "
     "zero-section-preserving lifts are the diagonal one and its composite with the elliptic inversion (outer, folds SU(5))"),
    ("Composition with a U(1)_perp, hypercharge or SU(2)-centre element", "excluded by certificate",
     "acts by a sign per curve or flips Q against u^c, e^c; |Tr_Q| + |Tr_u| is invariant"),
    ("Spin, ramification or flux twist of L_u^c", "excluded by certificate", "the Lefschetz number does not depend on the degree"),
    ("Different assignment of Table 10 fields to curves", "excluded by certificate", "the bound sums over all ten-curves"),
    ("Gluing or point modes at the ordinary points of 10_5 meet 10_1", "excluded by certificate",
     "types A and C: two free orbits, so every module there has trace 0; type D: one free orbit, and its two fixed "
     "points are the non-minimal points of the next row"),
    ("Point-supported modes at the non-minimal fixed points (a7 = a8 = 0 and a1 = c = 0)", "genuinely open",
     "8 fixed (4,6,12) points in type A, 2 in type D, 0 in type C; in types A and D every fixed point on a ten-curve is "
     "one of them; needs at least 2 extra trace units (A) or 4 (D); one analysed SU(5) example "
     "(arXiv:1806.05612) finds higher-order couplings, not extra chiral matter, at codimension-three non-flat points"),
    ("Base blow-up of the non-minimal points", "outside the quadric (open)",
     "changes S to a blow-up of P1 x P1 with K^2 <= 0 and changes eta, c1 and the kernel"),
    ("Other GUT divisors with ker(i_*) != 0", "genuinely open",
     "the (1,1) split is specific to a rational ten-curve with two fixed points; the general requirement is "
     "sum max(F+, F-) >= 6 over ten-curves (F <= 2g + 2) or a pointwise-fixed ten-curve component, together with N_nm"),
]

ROUTES = [
    # rank, route, mechanism, one-wave chance C2 + strict C4, decisive computation, CPU
    (1, "Rank-two U(1)^2 or U(1) x Z2 (gauge-charge parity)", "discrete gauge charge, uniform on each curve",
     "3-7%", "effective compact charge/height assignment at tree equality with both Higgs curves, all three "
     "dimension-four exclusions and an integral three-index flux witness", "4-16 core-hours"),
    (2, "Rigid E7 with an exact discrete remnant (2401.00040)", "Stuckelberg/centre remnant",
     "3-6%", "primitive Stuckelberg and instanton charge lattice with marked 56 and 133 charges, Smith normal "
     "form across the shifted flux options", "2-8 core-hours"),
    (3, "G01 SU(5) x Z2 on a non-nef movable or non-toric divisor", "genus-one Z2 charge",
     "2-5%", "nonzero integral GUT-kernel class with family and Higgs pairings on a flat-compatible non-nef "
     "candidate, plus the point-fibre screen", "4-12 core-hours"),
    (4, "Non-minimal F2 tops", "genus-one Z2 charge", "2-4%",
     "saturated top and height pairing with simultaneous normalized equality, charge and point-fibre conditions",
     "4-12 core-hours"),
    (5, "Split inner Enriques Wilson line", "free quotient plus Wilson line", "1-3%",
     "equivariant mass matrix lifting the bulk exotic pair on an actual split I5", "2-6 core-hours"),
    (6, "Semi-local D4 geometric parity", "geometric involution with fixed points", "0.5-2%",
     "Lefschetz fixed-point screen on a compact lift: sum max(F+, F-) >= 6 over ten-curves", "about 1 core-hour"),
    (7, "Generalized Klein 2+2+1 (other divisors or bases)", "geometric involution with fixed points", "0.5-2%",
     "three-line screen: nonzero kernel class with N = (1,0); fixed points on ten-curves with sum max(F+, F-) >= 6 "
     "away from N_nm non-minimal points; then the Klein and Tate checks", "under 1 core-hour per candidate"),
]


def build():
    p2 = probe2_cr1.run()
    p3 = probe3_geometry.run()
    p4 = probe4_cr2.run()
    p5 = probe5_m.run()
    lean = lean_status()
    up = upstream_summary()

    cr1_ok = (p2["paper_5_17_gives_minus_ijk"] and p2["printed_fails_all_8"] and p2["forced_passes_all_8"]
              and p2["table5_matches_forced_sign"])
    v1 = p3["V1"]
    v2 = p3["V2"]
    v3_ok = all(m["klein"]["klein_V4"] and m["tate"]["equivariant_A_n_eq_lambda_n"] and m["tate"]["split_I5"]
                for m in p3["V3"].values())
    v4 = p5["V4_M3"]
    cr2_ok = (p4["every_member_obstructed"] and p4["p1_lefschetz"]["index_2_splits"] == [(1, 1)]
              and p4["lift_summary"]["admissible_types"] == ["A", "C", "D"])
    gate_clean = (up["decisions_gate_rows_unchanged_in_results"] and up["ancestry"]["gate_is_ancestor_of_results"]
                  and up["ancestry"]["results_parent_is_gate"])
    fpd = p4["fixed_point_data"]

    handoff = {
        "audit": "X21A", "audited_commits": {"gate": "e5b9434", "results": "18958160920e221f2de68a97f4c4afd126867b79"},
        "verdicts": {
            "a_design_gate": "CLEAN" if gate_clean else "COMPROMISED",
            "b_CR1": "CONFIRMED" if cr1_ok else "REFUTED",
            "c_V1_V4": "CONFIRMED" if (v1["kernel_is_pm_FY"] and len(v2["rows_N1_1_N2_0"]) == 1 and v3_ok
                                       and v4["three_families"]) else "CORRECTED",
            "d_CR2": "CONFIRMED (scope widened)" if cr2_ok else "REFUTED",
            "e_Klein_route": "STOP (quadric in P3, every lift, ordinary rank-one matter)",
            "f_recommendation_Klein": "KILL scoped to the quadric embedding; wider Klein route HOLD at <= 2%, no Wave 22 compute before its screen passes",
            "program": "record the scoped obstruction and put the broadening of C4 to the user; at most one bounded strict-C4 stop/go (rank-two gauge-charge route) in Wave 22",
        },
        "design_gate": {k: up[k] for k in ("decisions_gate_rows", "decisions_results_rows",
                                           "decisions_gate_rows_unchanged_in_results", "decisions_appended_ids",
                                           "commit_times")},
        "CR1": {
            "paper_5_17_gives_minus_ijk": p2["paper_5_17_gives_minus_ijk"],
            "printed_fails_all_8": p2["printed_fails_all_8"], "forced_passes_all_8": p2["forced_passes_all_8"],
            "table5_matches_forced_sign": p2["table5_matches_forced_sign"],
            "curves_not_eigen_with_printed_sign": p2["curves_not_eigen_with_printed_sign"],
            "table7_rows_changed_by_repair": p2["table7_rows_changed_by_repair"],
            "table10_odd_singlets_printed": p2["table10_odd_singlets_printed"],
            "table10_odd_singlets_repaired": p2["table10_odd_singlets_repaired"],
            "table10_curve_labels_repaired": p2["table10_curve_labels_repaired"],
            "appendixA_terms": p2["appendixA_terms"],
            "appendixA_forbidden_after_repair_count": len(p2["appendixA_forbidden_after_repair"]),
            "phi_zero_reading": p2["alternative_readings"]["phi_zero"],
            "any_relabeling_rescues_printed": p2["alternative_readings"]["any_relabeling_keeps_5_22_and_table5"],
            "P0_equals_5_24": p2["P0_5_23_over_5_24_ratios"] == ["1"] and p2["disc_s_over_5_24_ratios"] == ["1"],
        },
        "V1": {k: v1[k] for k in ("pushforward_row", "smith", "unimodular_det", "kernel_generator",
                                  "kernel_is_pm_FY", "FY_square", "FY_dot_c1", "FY_dot_eta", "FY_dot_H",
                                  "bulk_cohomology_O(FY)", "bulk_cohomology_O(-FY)")},
        "V2": {"rows_N1_1_N2_0": v2["rows_N1_1_N2_0"], "rows_flipped_orientation": v2["rows_flipped_orientation"],
               "all_effective_rows_count": v2["all_effective_rows_count"],
               "eigen_dims_typeA": {n: v2["bundle_table"][n]["eigen_dim_typeA"] for n in v2["bundle_table"]}},
        "V3": {name: {"klein_V4": m["klein"]["klein_V4"], "odd_part_degrees": m["klein"]["odd_part_degrees"],
                      "tate_degrees": m["tate"]["degrees_A1_A2_A3_A4_A6"],
                      "equivariant": m["tate"]["equivariant_A_n_eq_lambda_n"], "split_I5": m["tate"]["split_I5"],
                      "minimal_orders_all_b_zero": m["tate"]["minimal_orders_all_b_zero"]}
               for name, m in p3["V3"].items()},
        "V4": {"FY_restrictions": v4["FY_restrictions"], "FY_matches_table6": v4["FY_matches_table6"],
               "totals": v4["totals"], "index_rows": v4["index_rows"]},
        "CR2": {
            "lift_summary": p4["lift_summary"],
            "lift_rows": [{k: r[k] for k in ("base", "lambda", "rho", "mu3", "type", "status")}
                          for r in p4["lift_classification"]],
            "inner_outer": {k: v for k, v in p4["inner_outer"].items() if k != "conclusion"},
            "p1_index_2_splits": [list(t) for t in p4["p1_lefschetz"]["index_2_splits"]],
            "p1_lefschetz_holds": p4["p1_lefschetz"]["lefschetz_holds"],
            "p1_max_abs_trace": p4["p1_lefschetz"]["max_abs_trace"],
            "required_trace_sum": p4["required_trace_sum"],
            "max_total_bound_by_type": p4["max_total_bound_by_type"],
            "members": {n: {"fixed_points_per_curve": d["fixed_points_per_curve"],
                            "per_curve_bound": d["per_curve_bound_max_Fplus_Fminus"],
                            "total_bound": d["total_bound"],
                            "brute_force_max": d["brute_force_max_abs_TrQ_plus_abs_Tru"],
                            "three_families_reachable": d["three_uniform_parity_families_reachable"],
                            "euler_check": d["equivariant_euler_matches_fixed_points_m_n_in_-3..5"],
                            "fixed_point_types": sorted({row["type"] for rows in d["curves"].values() for row in rows}),
                            "orbits": d["orbits"], "10_1_smooth": d["10_1_smooth"],
                            "every_ten_curve_fixed_point_nonminimal": all(
                                row["type"].startswith("all b_k vanish") for rows in d["curves"].values() for row in rows)}
                        for n, d in fpd.items()},
            "selection_rules": {k: v for k, v in p4["selection_rules"].items() if k != "singlets_repaired"},
            "general_screen_rows": p4["general_screen"]["quadric_rows"],
            "isolated_fixed_point_lemma": p4["general_screen"]["isolated_fixed_point_lemma_on_quadric"],
            "escapes": [{"escape": e, "outcome": o, "evidence": ev} for e, o, ev in ESCAPES],
        },
        "M1": {k: p5["M1"][k] for k in ("nonminimal_point_count", "eight_points_distinct", "no_other_all_b_zero_points",
                                        "six_ordinary_nodes", "5_13_is_the_quadratic_form", "c_is_multiple_of_u0u1",
                                        "a8_is_multiple_of_u0u1", "a5_is_multiple_of_u0u1")},
        "M1_ruling_polynomials": [p5["M1"]["V(a1,c)_points"][k]["a1_restricted_affine_y"] for k in ("L0", "L1")],
        "M2": {k: p5["M2"][k] for k in ("a5_divisible_by_u0u1_in_whole_family", "q2", "q2_distinct_roots",
                                        "restrictions_sorted", "total_restriction")},
        "M3": {k: v4[k] for k in ("mixed_anomaly_matrix", "matrix_equals_minus2_9664", "anomaly_rank", "null_vector")},
        "upstream": up,
        "lean": lean,
        "severity_21A_claims": [{"claim": c, "21A": a, "audit_outcome": o, "audit_severity": s, "note": n}
                                for c, a, o, s, n in SEVERITY_21A],
        "audit_new_findings": [{"id": i, "label": lab, "finding": f} for i, lab, f in NEW_FINDINGS],
        "audit_tally": {lab: sum(1 for _, _, _, s, _ in SEVERITY_21A if s == lab) +
                        sum(1 for _, l2, _ in NEW_FINDINGS if l2 == lab)
                        for lab in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")},
        "routes": [{"rank": r, "route": n, "mechanism": m, "one_wave_chance": c, "decisive_computation": d, "cpu": cpu}
                   for r, n, m, c, d, cpu in ROUTES],
    }
    details = {"probe2_cr1": p2, "probe3_geometry": p3, "probe4_cr2": p4, "probe5_m": p5}
    return handoff, details


def dump(obj):
    return json.dumps(obj, indent=1, sort_keys=True, allow_nan=False, default=str) + "\n"


def main():
    handoff, details = build()
    (HERE / "audit_handoff.json").write_text(dump(handoff))
    (HERE / "results").mkdir(exist_ok=True)
    for name, obj in details.items():
        (HERE / "results" / f"{name}.json").write_text(dump(obj))
    print(dump(handoff["verdicts"]))


if __name__ == "__main__":
    main()
