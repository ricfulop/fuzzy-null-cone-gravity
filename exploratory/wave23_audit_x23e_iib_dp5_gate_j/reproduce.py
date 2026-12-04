"""Reproduce every number of the X23E audit.

    python3 reproduce.py                        # exact + numerical parts; keeps archive/clone records
    python3 -I reproduce.py --archive SRC.tar   # also re-solve the 2107.09064 control from its anc data
    python3 reproduce.py --clone DIR            # also rerun 23E's pytest/Lean in a clone at 69abfc4

The arXiv source tar is untrusted data: it is hash-checked and read with tarfile, never extracted or run.
"""
import argparse
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from audit_common import AUDITED_COMMIT, BASE_COMMIT, DESIGN_COMMIT, HERE, OUT, dump, load  # noqa: E402
import control_audit  # noqa: E402
import e3_audit  # noqa: E402
import pfv_budget  # noqa: E402
import solver_audit  # noqa: E402

LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
LABELS = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")

# id, subject, 23E label, audit label, evidence kind, one-line statement
FINDINGS = [
    ("J00", "design gate and reachability", "VERIFIED_PASS", "VERIFIED_PASS", "certified",
     "Frozen gate unchanged 96276c1..69abfc4; synthetic PASS/FAIL/OPEN/GO/STOP all reachable."),
    ("J01", "smooth dP5 slices", "VERIFIED_PASS", "VERIFIED_PASS", "certified",
     "Inherited from X23C 985ce89 (independent); Picard/involution data recomputed here."),
    ("J02", "root sum", "OPEN", "OPEN", "heuristic",
     "Still OPEN; sharpened by A03 (3 x 8 spin-structure split, Jacobi cancellation risk)."),
    ("J03", "Junghans bound for Model I", "MAJOR", "VERIFIED_PASS", "certified",
     "Eq. (3.1) replayed: V_s < 0.0085962 / 4.4013 (|chi-hat| 56), 0.014736 / 7.5450 (|chi| 96)."),
    ("J04", "Table 4 replay and Eq. (5.48)", "MINOR", "VERIFIED_PASS", "numerical",
     "All 10 Table 4 rows replayed from the explicit potential; (5.48) symbolic F_up is low by sqrt 2."),
    ("J05", "AdS stationarity and Hessian", "VERIFIED_PASS", "VERIFIED_PASS", "numerical",
     "tau_E 2.80154 / 3.98829; scaled Hessian diag 121.79 / 211.41, Schur 0.8147 / 0.9840, all eigenvalues > 0."),
    ("J06", "AdS control grading", "MAJOR", "MAJOR", "certified",
     "Numbers verified, grading wrong: W0-inherited FAIL is self-inflicted (V ~ W0); the parametric "
     "stretch failure is decisive and meets the frozen ads_control FAIL text, yet was rolled to OPEN."),
    ("J07", "published hidden-sector Hessian", "MAJOR", "VERIFIED_PASS", "certified",
     "FI ~ (2 n_b - 1) t_b never vanishes for integral n_b; brane moduli flat (Junghans Sec. 7)."),
    ("J08", "D-flat alternative B' = D5/2", "OPEN", "OPEN", "certified",
     "Genuine (gauge-invariant worldvolume flux changes), costs 4 covering units, inherits the stretch FAIL."),
    ("J09", "PFV conditions and reach", "OPEN", "OPEN", "estimate",
     "Conditions correctly stated; reach uncertified; see A02 for the quantitative estimate."),
    ("J10", "2107.09064 control", "VERIFIED_PASS", "VERIFIED_PASS", "numerical",
     "Exact PFV data, Lean-checked; one-field solve reproduces 23E's |W0| to 1e-7 and anc W_0 to 7.7e-7."),
    ("J11", "housekeeping and C4 tiers", "MINOR", "VERIFIED_PASS", "certified",
     "15 committed files, no ancillary data or PDFs; C4 tiers A/B OPEN; caps stated."),
    ("A01", "target-b rollup and GO", "-", "CRITICAL", "certified",
     "ads_verdict 'OPEN' is a hard-coded literal; under the frozen criteria target b is FAIL, and FAIL/FAIL "
     "gives STOP, so the GO recommendation contradicts 23E's own stop rule."),
    ("A02", "PFV reachability estimate", "-", "MAJOR", "estimate",
     "Best published rho = r1/Q = 2.16e-3 gives r1 <= 0.086 at Q <= 40; the AdS branch needs r1 >= 0.48 "
     "(g_s <= 0.3): 5.5x-15x beyond every comparator. 23E's 'weak evidence for reachability' is inverted."),
    ("A03", "root-sum cancellation risk", "-", "OPEN", "heuristic",
     "Roots split 8:8:8 onto the three nontrivial 2-torsion points of C (even spin structures); "
     "Jacobi's identity cancels GSO-signed theta^4 sums and no nonzero combination is SL(2,Z)-covariant."),
    ("A04", "2107.09064 second-vacuum charge", "-", "MINOR", "certified",
     "Printed -M.K/2 = 83/2 is a misprint; the vectors give 85/2 (17 mobile + half D3). 23E copied 83."),
    ("A05", "ancillary W_0 / g_s convention", "-", "MINOR", "numerical",
     "W_0.dat and g_s.dat equal the dW = 0 flux solve (7.7e-7, 0.0111191); the 1.03e-4 offset is the "
     "Kaehler-derivative convention, not a KKLT shift as 23E states."),
    ("A06", "Model I Table 4 rounding", "-", "MINOR", "numerical",
     "Row chi = -96, g_s = 0.05 prints W0/A = 1.05e-19; replay gives 1.041e-19 (all other entries <= 0.19%)."),
    ("A07", "integral monodromy of the control frame", "-", "VERIFIED_PASS", "certified",
     "T_b in Sp(12, Z) for b = 1..5 with a_ab, c_a/24 of Eq. (2.5); exact, about 1 CPU-second."),
]


def tally():
    labels = [f[3] for f in FINDINGS]
    return {k: labels.count(k) for k in LABELS}


def sig(x, digits=10):
    if isinstance(x, float):
        return float(f"{x:.{digits}g}")
    if isinstance(x, dict):
        return {k: sig(v, digits) for k, v in x.items()}
    if isinstance(x, list):
        return [sig(v, digits) for v in x]
    return x


def rerun_23e(clone, archive=None):
    """Rerun 23E's own pytest, Lean and (with the archive) its full control solve in a clone at 69abfc4."""
    folder = Path(clone) / "exploratory" / "wave23_track23e_iib_dp5_gate_j"
    head = subprocess.run(["git", "-C", str(clone), "rev-parse", "HEAD"], capture_output=True, text=True,
                          check=True).stdout.strip()
    gate_diff = subprocess.run(["git", "-C", str(clone), "diff", "--stat", DESIGN_COMMIT, AUDITED_COMMIT, "--",
                                "exploratory/wave23_track23e_iib_dp5_gate_j/design_gate.json"],
                               capture_output=True, text=True, check=True).stdout.strip()
    outside = [p for p in subprocess.run(["git", "-C", str(clone), "diff", "--name-only", BASE_COMMIT, AUDITED_COMMIT],
                                         capture_output=True, text=True, check=True).stdout.split()
               if not p.startswith("exploratory/wave23_track23e_iib_dp5_gate_j/")]
    files = subprocess.run(["git", "-C", str(clone), "ls-files", "exploratory/wave23_track23e_iib_dp5_gate_j"],
                           capture_output=True, text=True, check=True).stdout.split()
    tests = subprocess.run([sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v"],
                           cwd=folder, capture_output=True, text=True)
    summary = tests.stdout.strip().splitlines()[-1]
    counts = {k: int(m.group(1)) if (m := re.search(rf"(\d+) {k}", summary)) else 0
              for k in ("passed", "failed", "skipped", "warnings")}
    mutation_tests = len(re.findall(r"test_handoff_mutation\[.*PASSED", tests.stdout))
    lean = subprocess.run([LEAN, "GateJ.lean"], cwd=folder, capture_output=True, text=True)
    identical = None
    if archive is not None:
        subprocess.run([sys.executable, "reproduce.py", "--control-archive", str(archive)], cwd=folder, check=True,
                       capture_output=True)
        identical = subprocess.run(["git", "-C", str(clone), "status", "--porcelain"], capture_output=True,
                                   text=True, check=True).stdout.strip() == ""
    return {"clone_head": head, "design_gate_changed": bool(gate_diff), "files_outside_folder": outside,
            "committed_files": len(files), "largest_file_bytes": max((folder.parent.parent / Path(f)).stat().st_size
                                                                     for f in files),
            "pytest": counts, "handoff_mutation_tests_passed": mutation_tests,
            "handoff_leaves_23e": 58, "lean_returncode": lean.returncode,
            "lean_axiom_lines": lean.stdout.strip().splitlines(),
            "lean_mutations_checked_in_pytest": 3,
            "full_control_replay_outputs_byte_identical": identical}


def build(archive=None, clone=None):
    e3 = e3_audit.audit()
    control = control_audit.audit()
    solver = solver_audit.audit(archive)
    if archive is None and (OUT / "solver.json").is_file():
        solver["numeric_main"] = load(OUT / "solver.json")["numeric_main"]
    budget = pfv_budget.budget(control)
    replay = rerun_23e(clone, archive) if clone else load(OUT / "replay_23e.json")
    return e3, control, solver, budget, replay


def handoff(e3, control, solver, budget, replay):
    ads, unit = control["ads"], control["unit_stretch"]
    num = solver["numeric_main"]
    return sig({
        "schema": 1, "audit": "X23E", "audited_track": "23E", "audited_commit": AUDITED_COMMIT,
        "design_commit": DESIGN_COMMIT, "base_commit": BASE_COMMIT, "core_link": 3, "criterion": "C1",
        "C1_status_link3": "OPEN (Model I recommended for scoped KILL; no other C1-first route named here)",
        "verdicts": {
            "fluxed_e3": "CONFIRMED", "root_sum": "OPEN",
            "ds_endpoint": "SCOPED_KILL_CONFIRMED",
            "ds_scope": "published symmetric SO(8) T-brane uplift of Model I (dS or Minkowski), both chi conventions",
            "ads_target": "FAIL",
            "ads_decisive_reason": "leading-order g_s tau_s = (xi/(4d))^(2/3) is fixed by chi-hat alone "
                                   "(0.275 / 0.393), independent of flux, W0, g_s and a; unit stretch needs "
                                   "|chi-hat| >= 1100.6; frozen ads_control FAIL text is met on the whole branch",
            "pilot": "NO-GO", "route_recommendation": "KILL_SCOPED",
            "route_scope": "Model I of 2106.11964 (its CY, O7 locus, chi-hat = -56): LVS with dP5 E3 terms for "
                           "either published hidden stack; KKLT variant disfavoured by the same slope estimate",
            "reopen_conditions": [
                "an alpha-prime-complete treatment of E3 actions and dP5 curves at string-frame tau ~ 0.3",
                "a geometry with |chi-hat| >= 550 per small cycle (1100.6 for the symmetric pair)",
                "a non-pullback worldvolume-flux superpotential lifting the Model I brane moduli (J07 only)"],
            "decision_owner": "user (recommend, do not decide)",
        },
        "e3": {"roots_per_divisor": e3["odd_lattice"]["root_count"], "ext_fluxed": e3["ext_fluxed_each_root"][0],
               "ext_unfluxed": e3["ext_unfluxed"], "class_sizes": e3["root_classes"]["class_sizes"],
               "roots_restrict_nontrivially": e3["line_cohomology"]["all_roots_f_plus_K_acyclic"],
               "flux_weight_gs_0p1": e3["flux_weight"]["at_gs_0p1"]},
        "ds": {"Vs_ceiling_chi_hat": [control["junghans"]["chi_hat_56"]["corrected_convention"],
                                      control["junghans"]["chi_hat_56"]["source_convention_times_N3"]],
               "Vs_ceiling_chi_full": [control["junghans"]["chi_96"]["corrected_convention"],
                                       control["junghans"]["chi_96"]["source_convention_times_N3"]],
               "table4_V_string_range": control["table4_replay"]["V_string_range"],
               "table4_max_rel_dev": control["table4_replay"]["max_rel_dev"],
               "F_up": control["F_up"]["eq_5_14_5_29"]},
        "ads": {
            "tau_string_gs_0p1": [ads["chi_hat_56"]["gs_0p1"]["tau3_string"], ads["chi_96"]["gs_0p1"]["tau3_string"]],
            "tau_string_leading": [ads["chi_hat_56"]["tau_string_leading"], ads["chi_96"]["tau_string_leading"]],
            "max_tau_string_scanned": [ads["chi_hat_56"]["max_tau_string_over_scans"],
                                       ads["chi_96"]["max_tau_string_over_scans"]],
            "minus_one_curve_area_gs_0p1": [next(s["minus_one_curve_area"] for s in ads[k]["gs_scan"] if s["gs"] == 0.1)
                                            for k in ("chi_hat_56", "chi_96")],
            "curvature_over_tree_gs_0p1": [next(s["curvature_over_tree"] for s in ads[k]["gs_scan"] if s["gs"] == 0.1)
                                           for k in ("chi_hat_56", "chi_96")],
            "chi_hat_needed_symmetric": unit["chi_hat_abs_needed_symmetric"],
            "chi_hat_needed_single": unit["chi_hat_abs_needed_single"],
            "hessian_min_eigen_scaled": [min(ads[k]["gs_0p1"]["scaled_hessian_eigenvalues"]) for k in ("chi_hat_56", "chi_96")],
            "inherited_V_string": [ads["chi_hat_56"]["inherited_V_string"], ads["chi_96"]["inherited_V_string"]],
            "log10_W0_over_Aeff_V_string_100": [ads["chi_hat_56"]["log10_W0_over_A_for_V_string_100"],
                                                ads["chi_96"]["log10_W0_over_A_for_V_string_100"]],
            "M_s_GeV_W0_1_dressed": [ads["chi_hat_56"]["W0_1_dressed"]["M_s_GeV"], ads["chi_96"]["W0_1_dressed"]["M_s_GeV"]],
            "Bprime_covering_room": pfv_budget.COVERING_CAP_BPRIME,
        },
        "pfv": {"rho_max": budget["rho_max"], "r1_max_cap40": budget["cap40"]["r1_max"],
                "r1_needed_min_gs_le_0p3": budget["required"]["min_r1_gs_le_0p3"],
                "rho_factor_needed": [budget["required"]["rho_needed_factor_over_best"]["most_favourable"],
                                      budget["required"]["rho_needed_factor_over_best"]["brief_window_high"]],
                "log10_W0_reachable_gs_0p1": budget["cap40"]["log10_W0_unit_amplitude"]["0.1"],
                "alt_vacuum_minus_M_dot_K": int(solver["vacua"]["alternative"]["minus_M_dot_K_covering"]),
                "verdict": "OPEN_DISFAVOURED"},
        "solver_control": {"abs_W0_dW": num["two_term_dW"]["abs_W0"], "abs_W0_DtauW": num["all_rows_DtauW"]["abs_W0"],
                           "gs_DtauW": num["all_rows_DtauW"]["gs"], "rel_dev_anc_dW": num["all_rows_dW"]["rel_dev_W0_file"],
                           "gv_rows": num["gv_rows"],
                           "monodromy_integral_symplectic": all(m["integral"] and m["symplectic"] for m in solver["monodromy"]),
                           "model_I_validation_cost": "compute < 1 core-hour; blocked by data: BB mirror of the "
                                                      "codim-2 CICY (h21 = 52), odd sublattice (h21- = 45) and GV "
                                                      "invariants, no PALP/CYTools/cohomCalg installed"},
        "replay_23e": {"pytest": replay["pytest"], "lean_returncode": replay["lean_returncode"],
                       "design_gate_changed": replay["design_gate_changed"],
                       "files_outside_folder": len(replay["files_outside_folder"]),
                       "committed_files": replay["committed_files"],
                       "handoff_mutation_tests": replay["handoff_mutation_tests_passed"],
                       "full_control_replay_identical": replay["full_control_replay_outputs_byte_identical"]},
        "severity_tally": tally(),
        "remote_spend_usd": 0, "push": False, "pull_request": False,
    })


def write_findings():
    lines = ["id\tsubject\tlabel_23E\taudit_label\tevidence\tstatement"]
    lines += ["\t".join(f) for f in FINDINGS]
    (HERE / "findings.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="hash-locked arXiv:2107.09064 source tar")
    parser.add_argument("--clone", type=Path, help="clone of the repository checked out at 69abfc4")
    args = parser.parse_args()
    e3, control, solver, budget, replay = build(args.archive, args.clone)
    dump(OUT / "e3.json", e3)
    dump(OUT / "control.json", control)
    dump(OUT / "solver.json", solver)
    dump(OUT / "pfv_budget.json", budget)
    if args.clone:
        dump(OUT / "replay_23e.json", replay)
    dump(HERE / "wave24_handoff.json", handoff(e3, control, solver, budget, replay))
    write_findings()


if __name__ == "__main__":
    main()
