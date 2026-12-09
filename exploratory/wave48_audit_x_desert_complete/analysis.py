"""W48-XDESERT analysis: trigger evaluation, Wave 47 reducer replays and the frozen W48 verdict.

Reads the archived Spark results (results/spark/*.json with results/spark_ledger.json), the
Probe 2c / Probe 3 / custody / report-audit records in results/, and the audited Wave 47
results.json as data.  It then:

* evaluates every refute and amend trigger of design_gate.json from that evidence;
* rebuilds Wave 47's reducer inputs for repair sets F0, F1, F2, F3 and F123 exactly as W47
  reproduce.py lines 77-154 derive them, substitutes only the repaired values, and runs W47's
  unchanged verdict.py in isolated child processes ([python, -I, -B, -c, driver] with the W47
  lane as working directory);
* applies the frozen Task-0 reducer (verdict.py in this lane) and writes results/verdict.json
  and results/analysis.json.

A few deterministic local computations use this lane's RGE engine (rge2l.py): the alpha_s
values where the A7 crossings happen and a KSVZ-type axion-completion diagnostic.  Nothing is
imported from the Wave 47 lane.

Scope: limited perturbative EFT/RGE and Boltzmann checks of one benchmark family.  Nothing
here bears on full nonperturbative 4D quantum-gravity consistency.

Usage:
    python3 -B analysis.py            # write results/analysis.json and results/verdict.json
    python3 -B analysis.py --check    # recompute and compare with the committed files
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import subprocess
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
W47 = REPO / "exploratory" / "wave47_desert_complete_stability_unification_neutrinos"
W46_SM = REPO / "exploratory" / "wave46_desert_bridge_gluons_to_planck" / "sm.py"
RES = HERE / "results"
SPARK = RES / "spark"
OUT_ANALYSIS = RES / "analysis.json"
OUT_VERDICT = RES / "verdict.json"
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

FOUR_PI = 4.0 * math.pi
SPARK_FILES = ("admission.json", "f1_flags.json", "p1a_box.json", "p1a_fine.json", "p1a_full_n1.json",
               "p1b_portal.json", "p1c_decay.json", "p1d_pati_salam.json", "p1e_flavon.json",
               "p2_benchmarks.json", "p2a_corridor.json", "p2b_corridor.json", "snapshot_custody.json")
ROWS = ("C1a_N1_unbroken_Z3lep", "C1a_N2_broken_Z3lep_flavon", "C1b_PatiSalam")


def load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def rel(a: float, b: float) -> float:
    return abs(a - b) / abs(b)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ---------------------------------------------------------------------------
# W47 reducer in an isolated child process
# ---------------------------------------------------------------------------
W47_VERDICT_DRIVER = r"""
import json, sys
sys.path.insert(0, '.')
from verdict import verdict
cases = json.loads(sys.stdin.read())
out = []
for c in cases:
    try:
        lab = verdict(c["candidates"], c["global_checks"], c["exact_nogo_proven"], c["controls_resolved"])
        out.append({"label": lab, "raised": None})
    except Exception as exc:
        out.append({"label": None, "raised": type(exc).__name__ + ": " + str(exc)})
print(json.dumps(out))
"""


def w47_labels(cases: list[dict]) -> list[dict]:
    env = {"PATH": os.environ.get("PATH", "/usr/bin:/bin"), "PYTHONDONTWRITEBYTECODE": "1"}
    proc = subprocess.run([sys.executable, "-I", "-B", "-c", W47_VERDICT_DRIVER], cwd=str(W47),
                          input=json.dumps(cases, allow_nan=False), capture_output=True, text=True,
                          env=env, check=False, timeout=600)
    if proc.returncode != 0:
        raise RuntimeError(f"W47 verdict child failed rc={proc.returncode}: {proc.stderr[-2000:]}")
    return json.loads(proc.stdout)


# ---------------------------------------------------------------------------
# evidence
# ---------------------------------------------------------------------------
def spark_evidence() -> dict:
    ledger = load(RES / "spark_ledger.json")
    hashes_ok = all(sha256(SPARK / n) == ledger["files"][n]["sha256"] for n in SPARK_FILES)
    return {
        "ledger": ledger,
        "complete": ledger.get("summary") == "complete",
        "hashes_ok": bool(hashes_ok and set(ledger["files"]) == set(SPARK_FILES)),
        "task_errors": ledger.get("task_errors"),
        "data": {n: load(SPARK / n) for n in SPARK_FILES},
    }


def a1_check() -> dict:
    import group_theory as gt

    vals = gt.a1_rule_values()
    text = W46_SM.read_text(encoding="utf-8").splitlines()
    l66_67 = "\n".join(text[65:67])
    l69_70 = "\n".join(text[68:70])
    yb_row = re.search(r"\[\s*1/90\s*,\s*1/2\s*,\s*40/9\s*\]", l66_67) is not None
    lin = re.search(r"\(2\*a\*a\*sa\s*\+\s*10\*b\*b\*sb\)\*lam", l69_70) is not None
    cub = re.search(r"\(\(24/25\*a\*\*3\+8/5\*a\*a\*b\)\*sa\s*\+\s*\(8\*b\*\*3\+8/5\*a\*b\*b\)\*sb\)/2", l69_70) is not None
    # W46 values implied by those lines, against the exact per-Weyl rules
    w46_lin = (Fr(2), Fr(10))
    w46_cub = (Fr(24, 25) / 2, Fr(8, 5) / 2, Fr(8) / 2, Fr(8, 5) / 2)
    exact_lin = (Fr(vals["lambda_linear_per_weyl_S2"][0]), Fr(vals["lambda_linear_per_weyl_S2"][1]))
    exact_cub = (-Fr(vals["lambda_cubic_per_weyl_S2_U1"]["g1^6"]), -Fr(vals["lambda_cubic_per_weyl_S2_U1"]["g1^4 g2^2"]),
                 -Fr(vals["lambda_cubic_per_weyl_S2_SU2"]["g2^6"]), -Fr(vals["lambda_cubic_per_weyl_S2_SU2"]["g2^4 g1^2"]))
    ratio_lin = [str(w / e) for w, e in zip(w46_lin, exact_lin)]
    ratio_cub = [str(w / e) for w, e in zip(w46_cub, exact_cub)]
    w46_carried = bool(yb_row and lin and cub and set(ratio_lin) == {"2"} and set(ratio_cub) == {"2"})
    fired = not (vals["claim_i_holds"] and vals["claim_ii_holds"] and w46_carried)
    return {"fired": bool(fired), "claim_i_yb_U1_entry": vals["yb_U1_fermion_entry"],
            "claim_i_holds": vals["claim_i_holds"], "claim_ii_holds": vals["claim_ii_holds"],
            "exact_lambda_linear_per_weyl": [str(x) for x in exact_lin],
            "exact_lambda_cubic_per_weyl": [str(x) for x in exact_cub],
            "w46_sm_py_lines_66_67_yb_row_plus_1_90": yb_row, "w46_sm_py_lines_69_70_linear_2_10": lin,
            "w46_sm_py_lines_69_70_cubic_pattern": cub, "w46_over_exact_linear": ratio_lin,
            "w46_over_exact_cubic": ratio_cub, "w46_carried_attributed_errors": w46_carried,
            "sm_ng_slope_consistency": vals["sm_ng_slope_consistency"]}


def a2_check(f1: dict, w47: dict) -> dict:
    tol = DESIGN["tolerances"]
    out: dict = {"rows": {}}
    fired = False
    for arch, key in (("N1", "C1a_N1_benchmark"), ("N2", "C1a_N2_benchmark")):
        mine = f1[f"{arch}_w47"]
        u = mine["unification"]
        wu = w47["C1"][key]["unification"]
        wt = w47["C1"][key]["stress_tests"]["top_sigma_rows"]["2"]
        row = {
            "M_U_rel": rel(u["M_U_GeV"], wu["M_U_GeV"]),
            "M_VL_rel": rel(u["M_VL_GeV"], wu["M_VL_GeV"]),
            "alpha_U_rel": rel(u["alpha_U"], wu["alpha_U"]),
            "lH_min_central_abs": abs(u["flow"]["lH_min"] - wu["lH_min_central"]),
            "lH_MP_central_abs": abs(u["lH_at_MP"] - wu["lH_at_MP"]),
            "lH_min_top_plus2_abs": abs(mine["top_rows"]["2"]["lH_min"] - wt["lH_min"]),
            "lH_MP_top_plus2_abs": abs(mine["top_rows"]["2"]["lH_at_MP"] - wt["lH_MP"]),
            "w48": {"M_U_GeV": u["M_U_GeV"], "M_VL_GeV": u["M_VL_GeV"], "alpha_U": u["alpha_U"],
                    "lH_min": u["flow"]["lH_min"], "lH_MP": u["lH_at_MP"],
                    "lH_min_top_plus2": mine["top_rows"]["2"]["lH_min"], "lH_MP_top_plus2": mine["top_rows"]["2"]["lH_at_MP"]},
            "w47": {"M_U_GeV": wu["M_U_GeV"], "M_VL_GeV": wu["M_VL_GeV"], "alpha_U": wu["alpha_U"],
                    "lH_min": wu["lH_min_central"], "lH_MP": wu["lH_at_MP"],
                    "lH_min_top_plus2": wt["lH_min"], "lH_MP_top_plus2": wt["lH_MP"]},
        }
        bad = (row["M_U_rel"] > tol["c1_MU_rel"] or row["M_VL_rel"] > tol["c1_MVL_rel"]
               or row["alpha_U_rel"] > tol["c1_alphaU_rel"]
               or max(row["lH_min_central_abs"], row["lH_MP_central_abs"], row["lH_min_top_plus2_abs"],
                      row["lH_MP_top_plus2_abs"]) > tol["c1_lambda_abs"])
        row["outside_tolerance"] = bool(bad)
        fired = fired or bad
        out["rows"][arch] = row
    out["fired"] = bool(fired)
    return out


def a7_check(data: dict) -> dict:
    tol = DESIGN["tolerances"]
    box = data["p1a_box.json"]
    out: dict = {"box": {}, "decay": {}}
    box_fired = False
    for arch, s in sorted(box["summary"].items()):
        recs = [r for r in box["records"] if r["arch"] == arch]
        sub = [r for r in recs if max(abs(r["kt"]), abs(r["ks"]), abs(r["kh"])) <= 2]
        fails = [r for r in sub if not r.get("a7_pass")]
        reasons = sorted({x for r in fails for x in r["a7_reasons"]})
        recount = len(fails)
        assert recount == len(s["a7_failures_2sigma"]), "summary and records disagree"
        mu = [r["unification"]["M_U_GeV"] for r in sub if r["unification"].get("found")]
        out["box"][arch] = {
            "points_2sigma": len(sub), "failures_2sigma": recount, "failure_reasons": reasons,
            "failing_alpha_s_offsets": sorted({r["ks"] for r in fails}),
            "M_U_min_GeV": min(mu), "M_U_max_GeV": max(mu),
            "ceiling_100p5_GeV": recs[0]["species"]["ceiling_100p5_GeV"],
            "ceiling_20p5_GeV": recs[0]["species"]["ceiling_20p5_GeV"],
            "lH_min_min": min(r["unification"]["flow"]["lH_min"] for r in sub),
            "fixed_mvl_all_stable": all(r["fixed_mvl"]["stable_and_perturbative"] for r in sub),
            "errors": sum(1 for r in recs if "error" in r),
            "points_3sigma": len(recs), "failures_3sigma": sum(1 for r in recs if not r.get("a7_pass")),
            "failure_reasons_3sigma": sorted({x for r in recs if not r.get("a7_pass") for x in r["a7_reasons"]}),
            "failing_alpha_s_offsets_3sigma": sorted({r["ks"] for r in recs if not r.get("a7_pass")}),
        }
        box_fired = box_fired or recount > 0
    dec = data["p1c_decay.json"]
    dec_fired = False
    for arch in ("N1", "N2"):
        for kt in (0, 2):
            rs = sorted([r for r in dec["records"] if r["arch"] == arch and r["kt"] == kt], key=lambda r: r["y"])
            base = rs[0]
            assert base["y"] == 0.0
            small = [r for r in rs if 0.0 < r["y"] <= 1e-2 * (1 + 1e-12)]
            d_lmin = max(abs(r["lH_min"] - base["lH_min"]) for r in small)
            d_lmp = max(abs(r["lH_at_MP"] - base["lH_at_MP"]) for r in small)
            d_mu = max(abs(r["M_U_GeV"] / base["M_U_GeV"] - 1.0) for r in small)
            bbn_min = max(r["y_bbn_min_16pi"] for r in small)
            tau_max = max(r["tau_s_16pi"] for r in small)
            bad = (d_lmin > tol["decay_yukawa_lambda_tolerance"] or d_lmp > tol["decay_yukawa_lambda_tolerance"]
                   or d_mu > tol["decay_yukawa_MU_rel_tolerance"] or not all(r["pass"] for r in small))
            bnd = [b for b in dec["boundaries"] if b["arch"] == arch and b["kt"] == kt]
            out["decay"][f"{arch}_kt{kt}"] = {
                "y_points_le_1e-2": len(small), "y_min": small[0]["y"], "y_max": small[-1]["y"],
                "max_abs_dlH_min": d_lmin, "max_abs_dlH_MP": d_lmp, "max_rel_dM_U": d_mu,
                "all_pass": all(r["pass"] for r in small), "y_bbn_min_16pi": bbn_min,
                "tau_max_s_16pi": tau_max, "bbn_safe": bool(tau_max < tol["bbn_lifetime_max_s"]),
                "large_y_boundary": {"y_last_pass": bnd[0]["y_last_pass"], "y_first_fail": bnd[0]["y_first_fail"],
                                     "reasons": bnd[0]["fail_reasons_at_boundary"]} if bnd else None,
                "outside_tolerance": bool(bad),
            }
            dec_fired = dec_fired or bad
    out["box_fired"] = bool(box_fired)
    out["decay_fired"] = bool(dec_fired)
    out["fired"] = bool(box_fired or dec_fired)
    return out


def majorana_check() -> dict:
    mp = DESIGN["majorana_perturbativity"]
    kappas = {"1": 1.0, "sqrt(2)": math.sqrt(2.0), "2": 2.0}
    vev = mp["literal_flavon_vev_GeV"]
    table = {}
    for name, k in kappas.items():
        y = [m / (k * vev) for m in mp["masses_GeV"]]
        table[name] = {"y": y, "max_y2": max(v * v for v in y), "within_4pi": max(v * v for v in y) <= FOUR_PI}
    passes = any(t["within_4pi"] for t in table.values())
    v_sigma = 3.0e11 / math.sqrt(2.0 * 0.04)
    radial_vev = v_sigma / math.sqrt(2.0)
    radial = {}
    for name, k in kappas.items():
        y = [m / (k * radial_vev) for m in mp["masses_GeV"]]
        radial[name] = {"max_y2": max(v * v for v in y), "within_4pi": max(v * v for v in y) <= FOUR_PI}
    return {"literal_vev_GeV": vev, "by_kappa": table, "passes": bool(passes), "four_pi": FOUR_PI,
            "diagnostic_radial_vev_GeV": radial_vev, "diagnostic_radial_by_kappa": radial}


def flavon_map(data: dict) -> dict:
    recs = data["p1e_flavon.json"]["records"]
    grid = [r for r in recs if r["label"] == "grid"]
    stable = [r for r in grid if r["stable_and_perturbative"]]
    pert = [r for r in grid if r["perturbative_to_MP"]]
    lit = next(r for r in recs if r["label"] == "literal_w47")
    rad = next(r for r in recs if r["label"] == "radial_reading")
    vevs = sorted({r["vev_GeV"] for r in grid})
    lsg = sorted({r["lambda_sigma"] for r in grid})
    first_vev_any = min((r["vev_GeV"] for r in stable), default=None)
    all_but_smallest = None
    for v in vevs:
        row = [r for r in grid if r["vev_GeV"] == v and r["lambda_sigma"] > lsg[0]]
        if row and all(r["stable_and_perturbative"] for r in row):
            all_but_smallest = v
            break
    return {"grid_points": len(grid), "stable_points": len(stable), "perturbative_points": len(pert),
            "smallest_vev_with_a_stable_point_GeV": first_vev_any,
            "lambda_sigma_needed_at_that_vev": min((r["lambda_sigma"] for r in stable if r["vev_GeV"] == first_vev_any), default=None),
            "smallest_vev_stable_for_all_lambda_sigma_above_grid_min_GeV": all_but_smallest,
            "smallest_lambda_sigma_column_ever_stable": any(r["stable_and_perturbative"] for r in grid if r["lambda_sigma"] == lsg[0]),
            "literal_w47_point": {k: lit[k] for k in ("vev_GeV", "lambda_sigma", "perturbative_to_MP", "stable_and_perturbative",
                                                       "max_majorana_h2", "lsig_min", "flow_end_GeV")},
            "radial_reading_point": {k: rad[k] for k in ("vev_GeV", "lambda_sigma", "perturbative_to_MP", "stable_and_perturbative",
                                                          "max_majorana_h2", "lsig_min", "flow_end_GeV")}}


def a9_check(data: dict, maj: dict, f1: dict) -> dict:
    lit = next(r for r in data["p1e_flavon.json"]["records"] if r["label"] == "literal_w47")
    n1 = f1["N1_full"]
    checks = {
        "N2_majorana_yukawas_literal_vev_violate_4pi": not maj["passes"],
        "N2_flavon_quartic_with_majorana_yukawas_unstable_or_nonperturbative": bool(
            (lit["lsig_min"] is not None and lit["lsig_min"] <= 0.0) or not lit["perturbative_to_MP"]),
        "N1_phi_quartics_and_portals_violate": not bool(
            n1["phi_sector_bounded_below_nonstrict"] and n1["every_coupling_perturbative_central"]
            and n1["global_2loop_higgs_stability_2sigma_and_perturbative"]),
    }
    return {"checks": checks, "fired": bool(any(checks.values())),
            "N2_literal_point": {"max_majorana_h2": lit["max_majorana_h2"], "lsig_min": lit["lsig_min"],
                                 "flow_end_GeV": lit["flow_end_GeV"]},
            "N1_full_spectrum": {"phi_sector_bounded_below_nonstrict": n1["phi_sector_bounded_below_nonstrict"],
                                 "every_coupling_perturbative_central": n1["every_coupling_perturbative_central"],
                                 "stability_flag": n1["global_2loop_higgs_stability_2sigma_and_perturbative"]},
            "axion_completion": "diagnostic only (see diagnostics.ksvz_axion_completion); W47 declares f_a = 1e12 GeV but no completion fields, and a KSVZ Yukawa y = sqrt(2) m_Q / f_a is perturbative for m_Q <= f_a"}


def f2_flags(data: dict, ops: dict, maj: dict) -> dict:
    bm = data["p2_benchmarks.json"]["boltz_selftest"]
    n1 = bm["n1"]["standard"]
    n2 = bm["n2"]["standard"]
    f2c = ops["f2_conditions"]
    n1_pass = bool(0.01 <= n1["sin_delta_root"] <= 0.99 and n1["Delta_Neff_at_root"] <= DESIGN["inputs"]["delta_Neff_max"]
                   and f2c["N1_no_dB1_U1xZ3_any_dim"])
    root = n2["at_root"]
    n2_parts = {
        "z13_im_root_in_bracket": bool(-0.35 <= n2["z13_im_root"] <= -0.01),
        "seesaw_err_lt_1e-13": bool(root["seesaw_err"] < 1e-13),
        "Tr_lt_4pi": bool(root["Tr_YdagY"] < FOUR_PI),
        "majorana_perturbativity": bool(maj["passes"]),
        "sigma_nucnuc_dim4_allowed": bool(f2c["N2_sigma_nucnuc_dim4_allowed"]),
        "weinberg_postvev_dim5_allowed": bool(f2c["N2_weinberg_postvev_dim5_allowed"]),
        "no_dB12_le15_both_regimes": bool(f2c["N2_no_dB12_le15_both_regimes"]),
    }
    n2_pass = all(n2_parts.values())
    return {"N1_pass": n1_pass, "N1": {"sin_delta_root": n1["sin_delta_root"], "Delta_Neff_at_root": n1["Delta_Neff_at_root"],
                                       "boltz_passes_N1": n1["passes_N1"], "no_dB1_U1xZ3": f2c["N1_no_dB1_U1xZ3_any_dim"]},
            "N2_pass": bool(n2_pass), "N2_parts": n2_parts,
            "N2": {"z13_im_root": n2["z13_im_root"], "seesaw_err": root["seesaw_err"],
                   "seesaw_err_vs_U_m_UT": root.get("seesaw_err_vs_U_m_UT"), "Tr_YdagY": root["Tr_YdagY"],
                   "boltz_passes_N2_without_majorana_clause": n2["passes_N2"]},
            "both": bool(n1_pass and n2_pass)}


# ---------------------------------------------------------------------------
# repair sets (W47 reproduce.py lines 77-154 mapping, repaired values substituted)
# ---------------------------------------------------------------------------
def repair_sets(w47: dict, f1: dict, ps: dict, f2: dict, c3: dict, cust: dict, f2_radial: dict) -> dict:
    f0 = {"candidates": json.loads(json.dumps(w47["candidates"])), "global_checks": dict(w47["global_checks"]),
          "exact_nogo_proven": w47["exact_nogo_proven"], "controls_resolved": w47["controls_resolved"]}

    def clone(base):
        return json.loads(json.dumps(base))

    def apply_f1(s):
        n1, n2 = f1["N1_full"], f1["N2_full"]
        n2_gauge = f1["N2_w47"]
        s["candidates"][ROWS[0]]["full_2loop_consistent_rges"] = bool(n1["full_2loop_consistent_rges"])
        s["candidates"][ROWS[0]]["joint_gauge_unification_proton_and_species_safe"] = bool(n1["joint_gauge_unification_proton_and_species_safe"])
        s["candidates"][ROWS[0]]["global_2loop_higgs_stability_2sigma_and_perturbative"] = bool(n1["global_2loop_higgs_stability_2sigma_and_perturbative"])
        s["candidates"][ROWS[1]]["full_2loop_consistent_rges"] = bool(n2["full_2loop_consistent_rges"])
        # Gauge-singlet Majorana couplings and the flavon quartic do not enter two-loop gauge running, so
        # the unification flag (W47 definition: gauge crossing, floor, ceilings) is the gauge-sector value.
        s["candidates"][ROWS[1]]["joint_gauge_unification_proton_and_species_safe"] = bool(n2_gauge["joint_gauge_unification_proton_and_species_safe"])
        s["candidates"][ROWS[1]]["global_2loop_higgs_stability_2sigma_and_perturbative"] = bool(n2["global_2loop_higgs_stability_2sigma_and_perturbative"])
        s["candidates"][ROWS[2]]["joint_gauge_unification_proton_and_species_safe"] = bool(ps["c1b_flags"]["joint_gauge_unification_proton_and_species_safe"])
        s["candidates"][ROWS[2]]["global_2loop_higgs_stability_2sigma_and_perturbative"] = bool(ps["c1b_flags"]["global_2loop_higgs_stability_2sigma_and_perturbative"])
        s["global_checks"]["pati_salam_2loop_audit_resolved"] = bool(ps["executed_all_7"])
        return s

    def apply_f2(s, faithful=False, flags=None):
        fl = flags or f2
        s["candidates"][ROWS[0]]["neutrino_fork_resolved_masses_baryogenesis_proton_safe"] = bool(fl["N1_pass"])
        s["candidates"][ROWS[1]]["neutrino_fork_resolved_masses_baryogenesis_proton_safe"] = bool(fl["N2_pass"])
        s["global_checks"]["both_neutrino_fork_options_analyzed"] = True if faithful else bool(fl["both"])
        return s

    def apply_f3(s):
        s["candidates"][ROWS[0]]["live_w261r2_1loop_threshold_matched_admissible"] = bool(c3["f3_flags"]["C1a_N1"])
        s["candidates"][ROWS[1]]["live_w261r2_1loop_threshold_matched_admissible"] = bool(c3["f3_flags"]["C1a_N2"])
        return s

    a10 = cust["a10"]
    replays_ok = not a10["fired"]
    sets = {"F0": clone(f0)}
    sets["F1"] = apply_f1(clone(f0))
    sets["F2"] = apply_f2(clone(f0))
    sets["F3"] = apply_f3(clone(f0))
    f123 = apply_f3(apply_f2(apply_f1(clone(f0))))
    f123["global_checks"]["lean_certificate_and_reproducibility_verified"] = bool(replays_ok)
    f123["controls_resolved"] = bool(f0["controls_resolved"] and ps["executed_all_7"] and c3["a12"]["all_controls_pass"] and replays_ok)
    sets["F123"] = f123
    diag = {"F2_name_faithful": apply_f2(clone(f0), faithful=True)}
    d123 = apply_f3(apply_f2(apply_f1(clone(f0)), faithful=True))
    d123["global_checks"]["lean_certificate_and_reproducibility_verified"] = bool(replays_ok)
    d123["controls_resolved"] = f123["controls_resolved"]
    diag["F123_name_faithful"] = d123
    strict = apply_f1(clone(f0))
    strict["candidates"][ROWS[1]]["joint_gauge_unification_proton_and_species_safe"] = bool(
        f1["N2_full"]["joint_gauge_unification_proton_and_species_safe"])
    diag["F1_strict_N2_full_flow_unification"] = strict
    diag["F2_radial_vev_reading"] = apply_f2(clone(f0), flags=f2_radial)
    r123 = apply_f3(apply_f2(apply_f1(clone(f0)), flags=f2_radial))
    r123["global_checks"]["lean_certificate_and_reproducibility_verified"] = bool(replays_ok)
    r123["controls_resolved"] = f123["controls_resolved"]
    diag["F123_radial_vev_reading"] = r123
    return {"sets": sets, "diagnostic_sets": diag}


# ---------------------------------------------------------------------------
# local deterministic diagnostics with this lane's RGE engine
# ---------------------------------------------------------------------------
def crossings() -> dict:
    import rge2l as R
    from scipy.optimize import brentq

    def mu(arch, ks):
        return R.evaluate(arch, ks=ks, mode="w47")["unification"]["M_U_GeV"]

    c100 = R.species_ceiling(R.weight_of("N2"), R.ANCHOR_100P5)
    ks_n2 = brentq(lambda k: mu("N2", k) - c100, 1.0, 2.0, xtol=1e-6)
    ks_n1 = brentq(lambda k: mu("N1", k) - R.MU_MIN_ABS, -3.0, -2.0, xtol=1e-6)
    return {"N2_ceiling_100p5_GeV": c100, "N2_alpha_s_offset_sigma_at_ceiling": ks_n2,
            "N2_alpha_s_at_ceiling": R.ALPHAS + R.ALPHAS_SIG * ks_n2,
            "N1_fixed_floor_GeV": R.MU_MIN_ABS, "N1_alpha_s_offset_sigma_at_floor": ks_n1,
            "N1_alpha_s_at_floor": R.ALPHAS + R.ALPHAS_SIG * ks_n1,
            "method": "brentq on M_U(alpha_s) with M_VL re-solved, m_t and m_h central, W47 spectrum, rtol 1e-10"}


def ksvz_diagnostic() -> dict:
    import rge2l as R

    out = {}
    for arch in ("N1", "N2"):
        r = R.evaluate(arch, mode="w47", extra_vl={"D": 1}, extra_vl_mass=1e12)
        u = r["unification"]
        out[arch] = {"W": r["species"]["W"], "found": bool(u.get("found")),
                     "M_VL_GeV": u.get("M_VL_GeV"), "M_U_GeV": u.get("M_U_GeV"), "alpha_U": u.get("alpha_U"),
                     "ceiling_100p5_GeV": r["species"]["ceiling_100p5_GeV"],
                     "joint_unification_flag": u.get("joint_unification_flag"),
                     "stable_and_perturbative": u.get("stable_and_perturbative")}
    return {"assumption": "one KSVZ quark in (3,1,-1/3) at m_Q = f_a = 1e12 GeV, W47 spectrum otherwise, M_VL re-solved",
            "results": out}


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
DESIGN = load(HERE / "design_gate.json")


def build() -> tuple[dict, dict]:
    import verdict as w48

    sp = spark_evidence()
    data = sp["data"]
    w47 = load(W47 / "results.json")
    c3 = load(RES / "c3_audit.json")
    ops = load(RES / "operator_scan.json")
    cust = load(RES / "custody.json")
    rep = load(RES / "report_audit.json")
    lean = load(RES / "lean_status.json")
    f1 = data["f1_flags.json"]
    ps = data["p1d_pati_salam.json"]

    a1 = a1_check()
    a2 = a2_check(f1, w47)
    a7 = a7_check(data)
    maj = majorana_check()
    a9 = a9_check(data, maj, f1)
    f2 = f2_flags(data, ops, maj)
    maj_radial = {"passes": any(v["within_4pi"] for v in maj["diagnostic_radial_by_kappa"].values())}
    f2_radial = f2_flags(data, ops, maj_radial)
    a6 = data["p2_benchmarks.json"]["boltz_selftest"]["A6"]
    a11 = ps["A11"]
    rs = repair_sets(w47, f1, ps, f2, c3, cust, f2_radial)
    names = ["F0", "F1", "F2", "F3", "F123"]
    dnames = sorted(rs["diagnostic_sets"])
    labels = w47_labels([rs["sets"][n] for n in names] + [rs["diagnostic_sets"][n] for n in dnames])
    lab = dict(zip(names + dnames, labels))
    frozen = DESIGN["audit_target"]["frozen_label"]

    def flips(name):
        r = lab[name]
        return bool(r["raised"] is not None or r["label"] != frozen)

    r1 = cust["r1"]
    r1_parts = {k: bool(r1[k]) for k in ("a", "b", "c", "d", "e")}
    r1_parts["f"] = flips("F0")
    refute = {
        "R1_custody_provenance_broken": bool(any(r1_parts.values())),
        "R2_w47_reducer_flips_under_F1": flips("F1"),
        "R3_w47_reducer_flips_under_F2": flips("F2"),
        "R4_w47_reducer_flips_under_F3": flips("F3"),
        "R5_w47_reducer_flips_under_F123": flips("F123"),
    }
    amend = {
        "A1_w46_correction_claim_wrong": bool(a1["fired"]),
        "A2_c1_benchmark_not_reproduced": bool(a2["fired"]),
        "A3_report_number_mismatch": bool(rep["a3_fired"]),
        "A4_tautological_certification_flag": bool(rep["a4_fired"]),
        "A5_c3_threshold_matching_invalid": bool(c3["a5"]["cond_i"] or c3["a5"]["cond_ii"] or c3["a5"]["cond_iii"]),
        "A6_boltzmann_benchmark_not_reproduced": bool(a6["A6_fires"]),
        "A7_dense_sweep_robustness_failure": bool(a7["fired"]),
        "A8_operator_claim_not_reproduced": bool(ops["a8"]["fired"]),
        "A9_untracked_coupling_inconsistency": bool(a9["fired"]),
        "A10_replay_or_portability_failure": bool(cust["a10"]["fired"]),
        "A11_pati_salam_claim_not_reproduced": bool(a11["A11_fires"]),
        "A12_negative_controls_not_reproduced": bool(not c3["a12"]["all_controls_pass"]),
    }
    controls = {
        "spark_summary_complete": bool(sp["complete"]),
        "spark_hashes_verified": bool(sp["hashes_ok"]),
        "spark_task_errors_zero": sp["task_errors"] == 0,
        "spark_host_and_arch": bool(sp["ledger"]["host"] == DESIGN["spark_contract"]["host_name"]
                                    and sp["ledger"]["arch"] == DESIGN["spark_contract"]["arch"]),
        "spark_paid_usd_zero": sp["ledger"]["paid_usd"] == 0,
        "w47_reducer_children_ran": all(lab[n]["label"] is not None or lab[n]["raised"] is not None for n in names),
        "probe_records_present": all(k in c3 for k in ("a5", "a12", "f3_flags")) and "a8" in ops and "r1" in cust
                                  and "a3_fired" in rep,
        "w48_lean_certificate_clean": bool(lean["sorry"] == 0 and lean["warnings"] == 0 and lean["import_statements"] == 0
                                           and lean["all_mutations_rejected"] is True
                                           and lean["mutations_killed"] == lean["mutations_total"]),
    }
    controls_resolved = bool(all(controls.values()))
    label = w48.verdict(refute, amend, controls_resolved)

    diagnostics = {
        "name_faithful": {"F2": lab["F2_name_faithful"], "F123": lab["F123_name_faithful"],
                          "rule": DESIGN["repair_sets"]["diagnostic_name_faithful"]},
        "F1_strict_N2_full_flow_unification": lab["F1_strict_N2_full_flow_unification"],
        "radial_vev_reading": {"F2": lab["F2_radial_vev_reading"], "F123": lab["F123_radial_vev_reading"],
                               "majorana_threshold_rule_passes": maj_radial["passes"],
                               "F2_flags": f2_radial,
                               "rule": DESIGN["majorana_perturbativity"]["diagnostic_radial_reading"]},
        "a7_crossings": crossings(),
        "flavon_map": flavon_map(data),
        "majorana_perturbativity": maj,
        "ksvz_axion_completion": ksvz_diagnostic(),
    }
    analysis = {
        "track": DESIGN["track"],
        "audit_target": DESIGN["audit_target"]["commit"],
        "frozen_w47_label": frozen,
        "spark": {"host": sp["ledger"]["host"], "arch": sp["ledger"]["arch"], "expId": sp["ledger"]["expId"],
                  "runId": sp["ledger"]["runId"], "experiment_commit": sp["ledger"]["experiment_commit"],
                  "complete": sp["complete"], "hashes_ok": sp["hashes_ok"], "task_errors": sp["task_errors"]},
        "controls": controls,
        "r1_parts": r1_parts,
        "A1": a1, "A2": a2, "A7": a7, "A9": a9,
        "A3": {"fired": rep["a3_fired"], "counts": rep["counts"]},
        "A4": {"fired": rep["a4_fired"], "flag_counts": rep["flag_counts"]},
        "A5": {k: c3["a5"][k] for k in ("cond_i", "cond_ii", "cond_iii")},
        "A6": a6, "A8": ops["a8"], "A10": {"fired": cust["a10"]["fired"]}, "A11": a11,
        "A12": {"all_controls_pass": c3["a12"]["all_controls_pass"]},
        "F2_flags": f2,
        "f3_flags": c3["f3_flags"],
        "f1_flags": {k: {kk: f1[k][kk] for kk in ("joint_gauge_unification_proton_and_species_safe",
                                                  "global_2loop_higgs_stability_2sigma_and_perturbative",
                                                  "full_2loop_consistent_rges", "every_coupling_perturbative_central",
                                                  "phi_sector_bounded_below_nonstrict")}
                     for k in sorted(f1)},
        "repair_sets": rs["sets"],
        "diagnostic_repair_sets": rs["diagnostic_sets"],
        "w47_labels": {n: lab[n] for n in names},
        "diagnostics": diagnostics,
        "sigma3_answer": ops["sigma3_answer"]["answer"],
        "scope": "Limited perturbative EFT/RGE and Boltzmann checks of the W47 benchmark family; no statement about full nonperturbative 4D quantum-gravity consistency.",
    }
    verdict_rec = {
        "track": DESIGN["track"],
        "label": label,
        "refute_triggers": refute,
        "amend_triggers": amend,
        "controls_resolved": controls_resolved,
        "fired_refute": w48.fired(refute),
        "fired_amend": w48.fired(amend),
        "w47_labels": {n: lab[n]["label"] if lab[n]["raised"] is None else "RAISED" for n in names},
        "diagnostic_w47_labels": {n: lab[n]["label"] if lab[n]["raised"] is None else "RAISED" for n in dnames},
        "reducer": "verdict.py (Task-0 freeze 4f154ff0, unchanged)",
        "evidence": "results/analysis.json",
    }
    return analysis, verdict_rec


def dumps(obj) -> str:
    return json.dumps(obj, sort_keys=True, indent=1, allow_nan=False) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    analysis, verdict_rec = build()
    texts = {OUT_ANALYSIS: dumps(analysis), OUT_VERDICT: dumps(verdict_rec)}
    if a.check:
        bad = [p.name for p, t in texts.items() if not p.exists() or p.read_text(encoding="utf-8") != t]
        if bad:
            print("CHECK FAILED: " + ", ".join(bad))
            return 1
        print(f"CHECK OK: {verdict_rec['label']}")
        return 0
    for p, t in texts.items():
        p.write_text(t, encoding="utf-8")
    print(f"label={verdict_rec['label']} refute={verdict_rec['fired_refute']} amend={verdict_rec['fired_amend']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
