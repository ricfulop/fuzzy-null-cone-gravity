"""Track 21E: assemble power_results.json from the stage outputs (cells, joint, sens, crosscheck, dr2 check).

Adds what the stages do not store directly: familywise bounds for mode U (independent per-cell streams:
[max over cells, min(1, sum)] as frozen), the critical-value-uncertainty spread for modes C and F (recomputed
from the cached per-draw statistics at the ends of each cell's 95% order-statistic band), and the Task 3 DR2
status with provenance. Everything here is CONDITIONAL and carries no derived Gate 5 credit.
"""
import json

import emu21e as E  # thread caps first

import numpy as np

from power21e import CELLS, LEVELS, cp, rate, truths

CPL_TRUTHS = ("T_Union3", "T_DES", "T_PantheonPlus")
NULL_TRUTHS = ("N_Lambda", "N_face_sum", "N_face_w0", "N_constrained_Union3", "N_constrained_DES",
               "N_constrained_PantheonPlus")
DEC = [c for c in CELLS if c[0] in E.DECISION]
X17F_AUDIT = "scratch-db17dab4/wave17-track17f-cache or X17F ef74368 cosmo_sim_audit.json (sha256 52367ec6...)"


def ck(c):
    return f"{c[0]}|{c[1]}"


def u_family(cells, name, lv, members, stat="Q"):
    ps = [cells[ck(c)]["U"][name][stat][lv]["rate"] for c in members]
    return {"lower_max": max(ps), "upper_min1_sum": min(1.0, sum(ps))}


def band_rates(mode, name, cells, n):
    """Joint frequencies at the low and high ends of every cell's critical-value band (K8)."""
    z = np.load(E.CACHE / "joint" / f"{mode}_{name}.npz")
    out = {}
    for end, idx in (("crit_low", 0), ("crit_high", 1)):
        rn = {c: z[f"q_{c[0]}_{c[1]}"] > cells[ck(c)]["calibration"]["Q"]["K8"]["q_crit_95"][idx] for c in CELLS}
        rl = {c: z[f"ql_{c[0]}_{c[1]}"] > cells[ck(c)]["calibration"]["Q_Lambda"]["K8"]["q_crit_95"][idx] for c in CELLS}
        anyn = np.any([rn[c] for c in DEC], axis=0)
        anyl = np.any([rl[c] for c in DEC], axis=0)
        fam = {sn: float(np.mean(np.any([rn[c] for c in DEC if c[1] == sn], axis=0))) for sn in E.SN_SAMPLES}
        out[end] = {"program_Q": float(anyn.mean()), "program_Q_Lambda": float(anyl.mean()),
                    "KILL_BRIDGE": float((anyn & anyl).mean()), "family_Q": fam}
    return out


def main():
    cells = E.load("cells_results.json")["cells"]
    joint = E.load("joint_results.json")
    tr = truths()
    out = {"label": {"status": "CONDITIONAL", "derived_gate5_credit": False,
                     "statement": "Power analysis of the frozen CONDITIONAL falsifier of the added axioms B1-B3 with M. "
                                  "It earns no derived Gate 5 credit. DR3 BAO is not public; the falsifier is DORMANT."},
           "prereg": {"file": "prereg_21e.json", "sha256": E.sha256(E.HERE / "prereg_21e.json"),
                      "freeze_commit": "366e2db1e02376aaad0ffcec3e2d5c3bc359c03d"},
           "settings": {"V3_over_V2_central": 5 / 3, "f": 0.6, "levels": LEVELS, "truths": tr,
                        "decision_cells": [ck(c) for c in DEC], "reference_cells": [ck(c) for c in CELLS if c[0] == "C1"]}}
    # ---- calibration --------------------------------------------------------------------------------
    cal = {}
    for c in CELLS:
        r = cells[ck(c)]
        other = r["other_nulls"]
        cal[ck(c)] = {
            "reduced_dimension": r["reduced_dimension"], "cone_angle_dr3": r["cone_angle_dr3"],
            "n_calibration": r["calibration"]["n"],
            "q_crit_mc": {lv: r["calibration"]["Q"][lv]["q_crit"] for lv in LEVELS},
            "q_crit_mc_95": {lv: r["calibration"]["Q"][lv]["q_crit_95"] for lv in LEVELS},
            "q_crit_chibar": r["chibar_crit"],
            "q_lambda_crit_mc": {lv: r["calibration"]["Q_Lambda"][lv]["q_crit"] for lv in LEVELS},
            "q_lambda_crit_mc_95": {lv: r["calibration"]["Q_Lambda"][lv]["q_crit_95"] for lv in LEVELS},
            "q_lambda_crit_chi2_2": r["chi2_2_crit"],
            "size_corner_independent_stream": {lv: r["size_corner"]["Q"][lv] for lv in LEVELS},
            "size_lambda_independent_stream": {lv: r["size_corner"]["Q_Lambda"][lv] for lv in LEVELS},
            "corner_0999_exceedance_independent": r["size_corner"]["Q_above_corner_0.999_quantile"]["rate"],
            "other_nulls_max_0999_exceedance": max(v["Q_above_corner_0.999_quantile"]["rate"] for v in other.values()),
            "other_nulls_argmax": max(other, key=lambda k: other[k]["Q_above_corner_0.999_quantile"]["rate"]),
            "other_nulls_K8_rejections": {k: v["Q"]["K8"]["k"] for k, v in other.items()},
            "edge_fraction_corner": r["calibration"]["edge_fraction"]}
        o = cal[ck(c)]
        o["corner_is_sup_null"] = bool(o["other_nulls_max_0999_exceedance"] <=
                                       o["corner_0999_exceedance_independent"] +
                                       3 * np.sqrt(0.001 * 0.999 / 100_000) + 3 * np.sqrt(0.001 * 0.999 / 1e6))
    out["calibration"] = cal
    # ---- mode U -------------------------------------------------------------------------------------
    U = {}
    for name in tr:
        rec = {"cells": {ck(c): {"Q": cells[ck(c)]["U"][name]["Q"], "Q_Lambda": cells[ck(c)]["U"][name]["Q_Lambda"],
                                 "both": cells[ck(c)]["U"][name]["both"],
                                 "Q_K8_at_crit_band": cells[ck(c)]["U"][name]["Q_at_crit_interval_K8"],
                                 "edge_fraction": cells[ck(c)]["U"][name]["edge_fraction"]} for c in CELLS}}
        for lv in LEVELS:
            rec[lv] = {"family": {sn: u_family(cells, name, lv, [c for c in DEC if c[1] == sn]) for sn in E.SN_SAMPLES},
                       "program_Q": u_family(cells, name, lv, DEC),
                       "program_Q_Lambda": u_family(cells, name, lv, DEC, "Q_Lambda"),
                       "KILL_BRIDGE": {"lower_max_cell_both": max(cells[ck(c)]["U"][name]["both"][lv]["rate"] for c in DEC),
                                       "upper": min(u_family(cells, name, lv, DEC)["upper_min1_sum"],
                                                    u_family(cells, name, lv, DEC, "Q_Lambda")["upper_min1_sum"])}}
        U[name] = rec
    out["mode_U"] = U
    # ---- modes C and F ------------------------------------------------------------------------------
    for mode in ("C", "F"):
        M = {}
        for name in tr:
            j = joint[mode][name]
            M[name] = {lv: {"program_Q": j[lv]["program"]["Q"], "program_Q_Lambda": j[lv]["program"]["Q_Lambda"],
                            "KILL_BRIDGE": j[lv]["program"]["KILL_BRIDGE"],
                            "KILL_LAMBDA_ONLY": j[lv]["program"]["KILL_LAMBDA_ONLY"],
                            "family_Q": {sn: j[lv][f"family|{sn}"]["Q"] for sn in E.SN_SAMPLES},
                            "family_Q_Lambda": {sn: j[lv][f"family|{sn}"]["Q_Lambda"] for sn in E.SN_SAMPLES},
                            "cells_Q": {k: v["Q"] for k, v in j[lv]["cells"].items()},
                            "cells_Q_Lambda": {k: v["Q_Lambda"] for k, v in j[lv]["cells"].items()}}
                       for lv in LEVELS}
            M[name]["K8_crit_band"] = band_rates(mode, name, cells, None)
            M[name]["median_Q"] = j["median_Q"]
            M[name]["median_Q_Lambda"] = j["median_Q_Lambda"]
        out[f"mode_{mode}"] = M
    # ---- headline -----------------------------------------------------------------------------------
    C = out["mode_C"]
    head = {"mode_C_K8": {name: {"KILL_BRIDGE": C[name]["K8"]["KILL_BRIDGE"]["rate"],
                                 "KILL_BRIDGE_cp95": C[name]["K8"]["KILL_BRIDGE"]["cp95"],
                                 "program_Q": C[name]["K8"]["program_Q"]["rate"],
                                 "program_Q_Lambda": C[name]["K8"]["program_Q_Lambda"]["rate"],
                                 "family_Q": {sn: C[name]["K8"]["family_Q"][sn]["rate"] for sn in E.SN_SAMPLES},
                                 "crit_band_KILL_BRIDGE": [C[name]["K8_crit_band"]["crit_low"]["KILL_BRIDGE"],
                                                           C[name]["K8_crit_band"]["crit_high"]["KILL_BRIDGE"]]}
                          for name in tr}}
    head["max_mode_C_K8_KILL_BRIDGE_at_CPL_truths"] = max(head["mode_C_K8"][t]["KILL_BRIDGE"] for t in CPL_TRUTHS)
    head["max_mode_C_K8_program_Q_at_CPL_truths"] = max(head["mode_C_K8"][t]["program_Q"] for t in CPL_TRUTHS)
    head["max_mode_C_K8_false_kill_at_nulls"] = max(head["mode_C_K8"][t]["KILL_BRIDGE"] for t in NULL_TRUTHS)
    head["max_mode_C_K8_program_Q_at_nulls"] = max(head["mode_C_K8"][t]["program_Q"] for t in NULL_TRUTHS)
    head["max_size_corner_K8_decision_cells"] = max(cal[ck(c)]["size_corner_independent_stream"]["K8"]["rate"] for c in DEC)
    head["alpha_prime_K8"] = LEVELS["K8"]
    head["underpowered"] = bool(head["max_mode_C_K8_KILL_BRIDGE_at_CPL_truths"] < 0.5)
    head["underpowered_N_alone"] = bool(head["max_mode_C_K8_program_Q_at_CPL_truths"] < 0.5)
    head["mode_U_K8_program_Q_bounds"] = {t: out["mode_U"][t]["K8"]["program_Q"] for t in tr}
    out["headline"] = head
    # ---- sensitivity, cross-check, Task 3 -------------------------------------------------------------
    if (E.HERE / "sens_results.json").exists():
        s = E.load("sens_results.json")
        out["sensitivity"] = {k: {name: {lv: {"KILL_BRIDGE": v["C"][name][lv]["program"]["KILL_BRIDGE"]["rate"],
                                              "program_Q": v["C"][name][lv]["program"]["Q"]["rate"],
                                              "program_Q_Lambda": v["C"][name][lv]["program"]["Q_Lambda"]["rate"]}
                                         for lv in LEVELS} for name in v["C"]}
                              for k, v in s.items() if k.startswith("V3_over_V2=")}
    if (E.HERE / "crosscheck_results.json").exists():
        out["crosscheck_file_sha256"] = E.sha256(E.HERE / "crosscheck_results.json")
    d = E.load("dr2_check.json")
    out["task3_dr2_status"] = {
        "role": "consistency check only, NOT a test: the statistic was frozen after DR2 was seen",
        "provenance": {"17F_calibration": "wave17-track17f-calibrated-echo-cosmo-2026-12-03/cosmo_calibration_results.json "
                                          f"sha256 {d['calibration_17f_sha256']} (17F 7623682)",
                       "17F_fits": f"cosmo_fit_results.json sha256 {E.FITS_SHA}",
                       "X17F_familywise": "X17F ef74368 cosmo_sim_audit.json sha256 52367ec6..."},
        "cells": d["cells"],
        "X17F_familywise_p_0_50_90_percent_sharing": {"Union3": [0.003096, 0.002613, 0.002217],
                                                       "DES-SN5YR": [0.003782, 0.003199, 0.002759],
                                                       "Pantheon+": [0.04806, 0.04077, 0.03610]}}
    sup = {sn: min(d["cells"][f"{c}|{sn}"]["sup_p_20000_17f"] for c in E.DECISION) for sn in E.SN_SAMPLES}
    p_s = {sn: min(1.0, 5 * sup[sn]) for sn in E.SN_SAMPLES}
    p_track = min(1.0, 3 * min(p_s.values()))
    out["task3_dr2_status"]["under_this_freeze_arithmetic_context_only"] = {
        "min_decision_sup_p_17f": sup, "p_s_union_bound": p_s, "p_track": p_track,
        "p_prog_K8": min(1.0, 8 * p_track), "meets_0.0027": bool(min(1.0, 8 * p_track) <= 0.0027),
        "note": "17F sup p from 20,000 simulations each; context only, never a verdict."}
    # ---- cache record: hashes of the per-draw arrays and the K8 program counts recomputed from them -----
    rec = {}
    for mode in ("C", "F"):
        for name in tr:
            path = E.CACHE / "joint" / f"{mode}_{name}.npz"
            z = np.load(path)
            rn = np.any([z[f"q_{c[0]}_{c[1]}"] > cells[ck(c)]["calibration"]["Q"]["K8"]["q_crit"] for c in DEC], axis=0)
            rl = np.any([z[f"ql_{c[0]}_{c[1]}"] > cells[ck(c)]["calibration"]["Q_Lambda"]["K8"]["q_crit"] for c in DEC],
                        axis=0)
            rec[f"{mode}|{name}"] = {"file": str(path.relative_to(E.CACHE)), "sha256": E.sha256(path),
                                     "program_Q_k": int(rn.sum()), "program_Q_Lambda_k": int(rl.sum()),
                                     "KILL_BRIDGE_k": int((rn & rl).sum()), "n": int(rn.size)}
    out["cache_record"] = {"cache_dir": str(E.CACHE), "note": "float32 per-draw arrays; counts may differ from the "
                           "float64 in-run counts only for draws within float32 rounding of a critical value",
                           "files": rec}
    E.save("power_results.json", out)
    print(json.dumps(head, indent=1))


if __name__ == "__main__":
    main()
