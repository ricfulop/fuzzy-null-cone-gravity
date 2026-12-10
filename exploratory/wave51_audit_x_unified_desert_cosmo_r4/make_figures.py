"""Figures for the W51-XUNIFIED-DESERT-COSMO-R4 audit lane.

Every plotted number is read from the lane's result files (results/verdict.json, results/parts/*.json,
the two harvested Spark payloads) or from the frozen design_gate.json; nothing is recomputed.  Each
figure is written as figures/<name>.png (300 dpi) and figures/<name>.pdf, Arial only, no mathtext.
figures/figure_data.json holds the plotted numbers and the sha256 of every input read.

  python3 -B make_figures.py            write every figure and figure_data.json
  python3 -B make_figures.py --check    rebuild figure_data in memory, compare with the file on disk,
                                        and check that every PNG and PDF exists and is hygiene-clean
  python3 -B make_figures.py --out DIR  write into DIR instead of figures/ (used by the tests)
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import os
import sys
import textwrap
from fractions import Fraction
from pathlib import Path

for _key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_key, "2")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
sys.dont_write_bytecode = True

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, NullFormatter, NullLocator  # noqa: E402
from matplotlib.transforms import blended_transform_factory  # noqa: E402

LANE = Path(__file__).resolve().parent
FIG_DIR = LANE / "figures"
DATA_NAME = "figure_data.json"


def _load_hygiene():
    spec = importlib.util.spec_from_file_location("lane_figures_hygiene", LANE / "hygiene.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


hygiene = _load_hygiene()

FIGURES = ("fig1_scorecard", "fig2_tampers", "fig3_decay", "fig4_reheat", "fig5_kinetic", "fig6_eft", "fig7_boxes")

# Okabe-Ito colours (colour-blind safe); pass/fail also differ in lightness for greyscale.
C_PASS = "#0072B2"
C_PASS_LIGHT = "#9CC3E4"
C_FAIL = "#D55E00"
C_R4 = "#009E73"
C_ALT = "#E69F00"
C_PURPLE = "#CC79A7"
C_SKY = "#56B4E9"
C_LIMIT = "#333333"
C_GREY = "#8C8C8C"
C_LIGHT = "#E8E8E8"
MINUS = "−"

RC = {
    "font.family": ["Arial"],
    "font.sans-serif": ["Arial"],
    "font.size": 7,
    "axes.titlesize": 7.5,
    "axes.labelsize": 7,
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
    "legend.fontsize": 6.3,
    "figure.titlesize": 8.5,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "text.parse_math": False,
    "axes.formatter.use_mathtext": False,
    "axes.unicode_minus": True,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.minor.width": 0.4,
    "ytick.minor.width": 0.4,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "xtick.minor.size": 1.5,
    "ytick.minor.size": 1.5,
    "lines.linewidth": 1.0,
    "legend.frameon": False,
    "savefig.dpi": 300,
    "figure.dpi": 100,
}


# ---------------------------------------------------------------------------------------------
# inputs
# ---------------------------------------------------------------------------------------------
def _reject_constant(token: str):
    raise ValueError(f"non-finite JSON constant {token}")


class Inputs:
    """Reads lane files by lane-relative path and records the sha256 of every file read."""

    def __init__(self, lane: Path):
        self.lane = lane
        self.sha = {}
        self._cache = {}

    def load(self, rel: str):
        if rel not in self._cache:
            with open(self.lane / rel, "rb") as fh:
                raw = fh.read()
            self.sha[rel] = hashlib.sha256(raw).hexdigest()
            self._cache[rel] = json.loads(raw, parse_constant=_reject_constant)
        return self._cache[rel]

    def load_payload(self, rel: str):
        """A stored Spark payload (hex of the run's zlib stream), decoded by spark/harvest.py."""
        if rel not in self._cache:
            spec = importlib.util.spec_from_file_location("lane_spark_harvest_fig", self.lane / "spark" / "harvest.py")
            harvest = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(harvest)
            with open(self.lane / rel, "rb") as fh:
                self.sha[rel] = hashlib.sha256(fh.read()).hexdigest()
            self._cache[rel] = harvest.load_stored(self.lane / rel)[0]
        return self._cache[rel]


def criterion(gate: dict, cid: str) -> dict:
    hits = [c for c in gate["criteria"] if c["id"] == cid]
    if len(hits) != 1:
        raise KeyError(f"criterion {cid} not unique in design_gate.json")
    return hits[0]


def rule(inp: "Inputs", cid: str) -> dict:
    """Frozen operator and threshold from design_gate.json; pass/fail as the reducer recorded it."""
    c = criterion(inp.load("design_gate.json"), cid)
    out = inp.load("results/verdict.json")["outcomes"][cid]
    return {"id": cid, "op": c["op"], "threshold": c["threshold"], "class": c["class"], "pass": out["pass"]}


def need(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(f"figure input inconsistent: {msg}")


# ---------------------------------------------------------------------------------------------
# formatting helpers (plain text, Unicode minus, no mathtext)
# ---------------------------------------------------------------------------------------------
def umin(s: str) -> str:
    return s.replace("-", MINUS)


def sci(v, digits: int = 3) -> str:
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, int):
        return umin(str(v))
    if v == 0:
        return "0"
    a = abs(v)
    if 1e-3 <= a < 1e4:
        return umin(f"{v:.{digits}g}")
    mant, exp = f"{v:.{digits - 1}e}".split("e")
    mant = mant.rstrip("0").rstrip(".") if "." in mant else mant
    return umin(f"{mant}e{int(exp)}")


def plain_log(v, _pos=None) -> str:
    if not (v > 0 and math.isfinite(v)):
        return ""
    e = round(math.log10(v))
    if abs(v / 10.0 ** e - 1.0) > 1e-6:
        return ""
    if -3 <= e <= 3:
        return umin(f"{v:g}")
    return umin(f"1e{e}")


def set_log(ax, axis: str = "y", minor: bool = True, step: int | None = None) -> None:
    obj = ax.yaxis if axis == "y" else ax.xaxis
    (ax.set_yscale if axis == "y" else ax.set_xscale)("log")
    lo, hi = (ax.get_ylim() if axis == "y" else ax.get_xlim())
    if step is None:
        obj.set_major_locator(LogLocator(base=10, numticks=12))
    else:
        e0, e1 = math.floor(math.log10(lo)), math.ceil(math.log10(hi))
        obj.set_major_locator(FixedLocator([10.0 ** e for e in range(e0, e1 + 1) if e % step == 0]))
    obj.set_major_formatter(FuncFormatter(plain_log))
    if minor:
        obj.set_minor_locator(LogLocator(base=10, subs=tuple(range(2, 10)), numticks=200))
    else:
        obj.set_minor_locator(NullLocator())
    obj.set_minor_formatter(NullFormatter())


def letter(ax, text: str, x: float = -0.02, y: float = 1.02, title: str | None = None) -> None:
    ax.text(x, y, text, transform=ax.transAxes, fontsize=9, fontweight="bold", ha="right", va="bottom")
    if title:
        ax.text(x + 0.02, y, title, transform=ax.transAxes, fontsize=7.5, ha="left", va="bottom")


def pretty_id(s: str) -> str:
    return s.replace("twox", "2x").replace("_", " ")


LABEL_SHORT = {
    "INVALID_FAIL_CLOSED": "INVALID\n(fail closed)",
    "OBSTRUCTED_UNIFIED_DESERT_COSMO_R4": "OBSTRUCTED",
    "PARTIAL_UNIFIED_DESERT_COSMO_R4": "PARTIAL",
    "UNIFIED_DESERT_COSMO_R4_UNCONDITIONAL_CLOSURE": "CLOSURE\n(survived)",
}
LABEL_ORDER = tuple(LABEL_SHORT)


def label_order(labels) -> list:
    known = [lab for lab in LABEL_ORDER if lab in labels]
    return known + sorted(set(labels) - set(known))


# ---------------------------------------------------------------------------------------------
# figure data (pure: read, select, check; no physics)
# ---------------------------------------------------------------------------------------------
SOURCE_SHORT = {"probe_a": "probe A", "probe_b": "probe B", "probe_c": "probe C", "probe_d": "probe D",
                "spark": "Spark", "lean": "Lean"}


def data_fig1(inp: Inputs) -> dict:
    gate = inp.load("design_gate.json")
    ver = inp.load("results/verdict.json")
    rep = inp.load("results/parts/d_repair.json")
    out = ver["outcomes"]
    need(set(out) == {c["id"] for c in gate["criteria"]}, "verdict outcomes differ from the gate criteria")
    sources = list(gate["sources"])
    classes = []
    for cls in ("integrity", "core", "noncore"):
        groups = []
        for src in sources:
            ids = [c["id"] for c in gate["criteria"] if c["class"] == cls and c["source"] == src]
            if ids:
                groups.append({"source": src, "criteria": [
                    {"id": i, "pass": out[i]["pass"], "value": out[i]["value"],
                     "op": criterion(gate, i)["op"], "threshold": criterion(gate, i)["threshold"]} for i in ids]})
        n = sum(len(g["criteria"]) for g in groups)
        nf = sum(1 for g in groups for c in g["criteria"] if not c["pass"])
        need(n == ver["counts"][cls]["total"] and nf == ver["counts"][cls]["failed"], f"counts for {cls}")
        need(sorted(c["id"] for g in groups for c in g["criteria"] if not c["pass"]) == sorted(ver["failed"][cls]),
             f"failed ids for {cls}")
        classes.append({"class": cls, "total": n, "failed": nf, "groups": groups})
    sets = rep["diagnostics"]["sets"]
    repair = [{"set": k, "label": sets[k]["label"], "edits": sets[k]["edits"], "executed": sets[k]["executed"],
               "reason": sets[k]["reason"]} for k in sorted(sets, key=lambda s: (len(s), s))]
    # Shared root cause: the reducer recorded the VL lifetime maximum as the largest finite double (a stable
    # state), and every failing repair set fails for the same reason as the single F1 substitution file that
    # fails on its own (d_repair diagnostics.f1_split).
    split = rep["diagnostics"]["f1_split"]["sets"]
    closure = gate["audited_claim"]
    lone = sorted(k for k, s in split.items() if s["label"] != closure)
    need(len(lone) == 1, "exactly one F1 substitution file fails on its own")
    lone_reason = split[lone[0]]["reason"]
    tagged = []
    if out["B_vl_tau_max_s"]["value"] == sys.float_info.max and not out["B_vl_tau_max_s"]["pass"]:
        tagged.append("B_vl_tau_max_s")
    for k in sorted(sets):
        cid = f"D_repair_{k}_closure"
        if cid in out and not out[cid]["pass"] and sets[k]["label"] != closure and sets[k]["reason"] == lone_reason:
            tagged.append(cid)
    return {"verdict": ver["verdict"], "classes": classes, "repair_sets": repair,
            "n_criteria": sum(c["total"] for c in classes), "n_failed": sum(c["failed"] for c in classes),
            "closure_label": closure,
            "shared_root_cause": {"criteria": tagged, "f1_split_failing_file": lone[0],
                                  "f1_split_failing_reason": lone_reason,
                                  "stable_value": out["B_vl_tau_max_s"]["value"]}}


def data_fig2(inp: Inputs) -> dict:
    t = inp.load("results/parts/a_tampers.json")
    vec = t["diagnostics"]["vectors"]
    rows = [{"id": v["id"], "group": v["group"], "detected": v["detected"], "label": v["label"],
             "changed_leaves": v["changed_leaves"]} for v in vec]
    m = t["diagnostics"]["measurements_in_a_replay"]
    t7 = [r for r in rows if r["group"] == "track7"]
    esc = [r for r in rows if r["group"] == "escalated"]
    need(len(t7) == m["I_track7_vectors_run"] and len(esc) == m["I_escalated_vectors_run"], "tamper vector counts")
    need(sum(r["detected"] for r in t7) == m["A_tamper_track7_detected"], "track 7 detected count")
    need(sum(not r["detected"] for r in esc) == m["A_tamper_escalated_survivors"], "escalated survivor count")
    need(sorted(r["id"] for r in rows if not r["detected"]) == sorted(t["diagnostics"]["survivor_ids"]),
         "survivor ids")
    return {"vectors": rows, "label_order": label_order([r["label"] for r in rows]),
            "measurements": {k: m[k] for k in sorted(m)},
            "rules": [rule(inp, "A_tamper_track7_detected"), rule(inp, "A_tamper_escalated_survivors")]}


def data_fig3(inp: Inputs) -> dict:
    d = inp.load("results/parts/b_decay.json")
    vl = d["diagnostics"]["vl"]
    meas = d["measurements"]
    rows = [{"offsets": r["offsets"], "tau_D_s": r["tau_D_s"], "R4_tau_D_s": r["R4_tau_D_s"],
             "tau_Qplus_s": r["tau_Qplus_s"], "R4_tau_Q_s": r["R4_tau_Q_s"]} for r in vl["per_row_kt2"]]
    need(len(rows) == vl["rows_kt_plus2"], "kt=+2 row count")
    tau_max = meas["B_vl_tau_max_s"]
    charm = d["diagnostics"]["charm_phi1"]
    return {
        "per_row_kt2": rows,
        "summary": {
            "R4_tau_max_s": vl["central_point"]["R4_tau_max_s"],
            "tau_decaying_states_max_kt2_s": vl["tau_decaying_states_max_kt2_s"],
            "tau_D_max_full_3sigma_box_s": vl["tau_D_max_full_3sigma_box_s"],
            "stable_Q_dim6_planck_illustration_tau_s": vl["stable_Q_dim6_planck_illustration"]["tau_s"],
            "B_vl_tau_max_s": tau_max,
            "B_vl_tau_max_s_is_largest_finite_double": tau_max == sys.float_info.max,
            "n_stable_Q_combinations": vl["n_stable_Q_combinations"],
            "B_vl_tau_abs_log10_vs_R4": meas["B_vl_tau_abs_log10_vs_R4"],
        },
        "charm": {
            "B_charm_fcnc_ratio": meas["B_charm_fcnc_ratio"],
            "ratio_vs_x12_sinphi_maxphase": charm["ratio_vs_x12_sinphi_maxphase"],
            "R4_ratio": d["diagnostics"]["charm_R4_formula_reading"]["R4_ratio"],
            "B_charm_fcnc_abs_log10_vs_R4": meas["B_charm_fcnc_abs_log10_vs_R4"],
        },
        "rules": [rule(inp, k) for k in ("B_vl_tau_max_s", "B_vl_tau_abs_log10_vs_R4", "B_charm_fcnc_ratio",
                                          "B_charm_fcnc_abs_log10_vs_R4")],
    }


def data_fig4(inp: Inputs) -> dict:
    gate = inp.load("design_gate.json")
    d = inp.load("results/parts/c_reheat.json")
    g = d["diagnostics"]
    regimes = list(gate["reheating_regimes"])
    need(set(regimes) == set(g["T_over_MPhi1"]) == set(g["T_rel_err_vs_R4"]), "regime names")
    reg = [{"regime": r, "T_over_MPhi1": g["T_over_MPhi1"][r], "T_rel_err_vs_R4": g["T_rel_err_vs_R4"][r]}
           for r in regimes]
    stress = [{k: r[k] for k in ("rate_normalization", "phase_space", "statistics", "T_over_MPhi1", "solved")}
              for r in g["stress_grid"]["rows"]]
    need(len(stress) == g["stress_grid"]["count"] == d["measurements"]["I_stress_variants_solved"], "stress count")
    need(len(reg) == d["measurements"]["I_regimes_solved"], "regime count")
    return {"regimes": reg, "stress": stress,
            "stress_axes": {k: gate["stress_grid_fragmented"][k] for k in
                            ("rate_normalization_2to2", "phase_space_2to2", "statistics_2to2")},
            "measurements": {k: d["measurements"][k] for k in
                             ("C_reheat_min_T_over_MPhi1", "C_stress_min_T_frag_over_MPhi1", "C_reheat_max_rel_err_T")},
            "rules": [rule(inp, k) for k in ("C_reheat_min_T_over_MPhi1", "C_stress_min_T_frag_over_MPhi1",
                                              "C_reheat_max_rel_err_T")]}


def data_fig5(inp: Inputs) -> dict:
    gate = inp.load("design_gate.json")
    d = inp.load("results/parts/c_kinetic.json")
    g = d["diagnostics"]
    meas = d["measurements"]
    bench = g["Delta_N_eff_3gen_full_FD_benchmarks"]
    hist = g["lepto_histories_audited_phase"]
    return {
        "plotted_decomposition": (f"Delta N_eff (3 generations, full Fermi-Dirac) at the {len(bench)} decoupling "
                                  "benchmarks; "
                                  "eta_B per history (scipy Radau in ln z and Lobatto IIIC) at the audited CP phase "
                                  "against the Planck anchor, with the sigma-offset axis; the per-history comparison "
                                  "with R4 enters through the scalar maxima C_lepto_max_rel_err_eta, "
                                  "C_lepto_max_sigma_offset and C_lepto_max_rel_spread."),
        "neff_benchmarks": {k: bench[k] for k in sorted(bench)},
        "Delta_N_eff_R4_gated_frag": g["Delta_N_eff_R4_gated_frag"],
        "gated_key": "T_frag_R4",
        "physical_key": "T_dec_derived",
        "histories": [{"history": k, "radau_ln_z_eta_B": hist[k]["radau_ln_z"]["eta_B"],
                       "lobatto_iiic_eta_B": hist[k]["lobatto_iiic"]["eta_B"], "sin_delta": hist[k]["sin_delta"],
                       "z_initial": hist[k]["z_initial"]} for k in sorted(hist)],
        "eta_B_planck": gate["observational_anchors"]["eta_B_planck"],
        "measurements": {k: meas[k] for k in sorted(meas)},
        "rules": [rule(inp, k) for k in ("C_neff_gated_over_physical", "C_neff_3gen_worst_case_frozen_cap",
                                          "C_neff_3gen_worst_case_planck95", "C_lepto_max_sigma_offset",
                                          "C_lepto_max_rel_err_eta", "C_lepto_max_rel_spread")],
    }


def data_fig6(inp: Inputs) -> dict:
    gate = inp.load("design_gate.json")
    d = inp.load("results/parts/d_eft.json")
    cmp = d["diagnostics"]["comparison_with_r4"]
    channels = list(gate["wilson_channels"])
    fields = [f["field"] for f in d["diagnostics"]["fields"]]
    mt = cmp["mass_term_rel_err"]
    need(set(mt) == {f"{c}:{f}" for c in channels for f in fields}, "mass-term keys")
    matrix = [[mt[f"{c}:{f}"] for f in fields] for c in channels]
    cnt = cmp["c_hpsi_counting_audit"]
    return {
        "plotted_decomposition": (f"relative error vs R4 per Wilson channel x heavy field ({len(channels)} x "
                                  f"{len(fields)} mass terms, comparison_with_r4.mass_term_rel_err); the per-rung "
                                  "payload errors enter "
                                  "through the per-kind maxima and the c_hpsi counting audit."),
        "channels": channels, "fields": fields, "mass_term_rel_err": matrix,
        "per_kind": {k: {"max": v[0], "argmax": v[1]} for k, v in sorted(cmp["per_kind"].items())},
        "max": cmp["max"], "argmax": cmp["argmax"],
        "max_rel_err_excluding_c_hpsi": cmp["max_rel_err_excluding_c_hpsi"],
        "c_hpsi_counting": {f: {k: cnt[f][k] for k in ("own_over_r4_fixed_hpp",
                                                       "own_over_r4_graviton_helicity_averaged",
                                                       "rel_err_rebuilt_vs_r4")} for f in ("D", "Q")},
        "D_wilson_max_rel_err": d["measurements"]["D_wilson_max_rel_err"],
        "n_payloads": d["measurements"]["I_amd_payloads_scored"],
        "c_hpsi_reading": cnt["reading"],
        "rules": [rule(inp, "D_wilson_max_rel_err")],
    }


def data_fig7(inp: Inputs) -> dict:
    bb = inp.load("results/parts/b_boxes.json")
    boxes = inp.load_payload("results/spark_payload_boxes.json.zlib.hex")["rows"]
    ctl = inp.load_payload("results/spark_payload_controls.json.zlib.hex")["rows"]
    meas = bb["measurements"]

    def row(r, group):
        return {"label": r["label"], "group": group, "min_lb": r["cert"]["min_lb"],
                "R4_row_lb": r["r4_row"]["min_unit_sphere_V4_lower_bound"], "M_U_GeV": r["r4_row"]["M_U"]}

    central = [row(r, "central") for r in boxes if r["kind"] == "central"]
    two = [row(r, "box_2sigma") for r in boxes if r["kind"] == "box" and max(map(abs, r["offsets"])) <= 2]
    three = [row(r, "box_3sigma_shell") for r in boxes if r["kind"] == "box" and max(map(abs, r["offsets"])) == 3]
    deg = [row(r, "degenerate_rQD1") for r in ctl if r["kind"] == "degenerate"]
    need(all(r["r_qd"] == 1.0 for r in ctl if r["kind"] == "degenerate"), "degenerate rows have r_QD = 1")
    need(len(central) == 1, "one central row")
    need(len(two) == meas["I_box_rows_2sigma"] and len(two) + len(three) == meas["I_box_rows_3sigma"], "box rows")
    need(len(deg) == meas["I_degenerate_rows"], "degenerate rows")
    need(min(r["min_lb"] for r in central + two + three) == meas["B_angular_min_lower_bound"], "min lower bound")
    plotted = central + two + three + deg
    return {
        "rows": plotted,
        "all_rows_at_min_lb": all(r["min_lb"] == meas["B_angular_min_lower_bound"] for r in plotted),
        "n_thermal_rows_not_plotted": sum(1 for r in ctl if r["kind"] == "thermal"),
        "MU_floor_GeV": bb["diagnostics"]["MU_floor_GeV"],
        "species_ceiling_GeV": bb["diagnostics"]["species_ceiling_GeV"],
        "measurements": {k: meas[k] for k in ("B_angular_min_lower_bound", "B_boxes_pass_2sigma",
                                               "B_boxes_pass_3sigma", "B_degenerate_pass_count",
                                               "I_knots_certified_min_per_row")},
        "rules": [rule(inp, k) for k in ("B_angular_min_lower_bound", "B_boxes_pass_3sigma",
                                          "B_degenerate_pass_count")],
    }


DATA = {"fig1_scorecard": data_fig1, "fig2_tampers": data_fig2, "fig3_decay": data_fig3, "fig4_reheat": data_fig4,
        "fig5_kinetic": data_fig5, "fig6_eft": data_fig6, "fig7_boxes": data_fig7}


def build_data(lane: Path = LANE) -> dict:
    inp = Inputs(lane)
    figs = {name: DATA[name](inp) for name in FIGURES}
    return {"schema": 1, "producer": "make_figures.py", "figures": figs,
            "inputs_sha256": {k: inp.sha[k] for k in sorted(inp.sha)}}


def dump_data(data: dict) -> str:
    return json.dumps(data, allow_nan=False, sort_keys=True, indent=2) + "\n"


# ---------------------------------------------------------------------------------------------
# plotting
# ---------------------------------------------------------------------------------------------
def op_text(op: str) -> str:
    return {"<=": "≤", ">=": "≥", "==": "=", "<": "<", ">": ">"}[op]


def rule_text(r: dict) -> str:
    return f"{op_text(r['op'])} {sci(r['threshold'])}"


def rule_by(d: dict, cid: str) -> dict:
    return next(r for r in d["rules"] if r["id"] == cid)


def frac_text(v: float) -> str:
    """A read value shown as a small fraction when it is one to 1e-12 (display only)."""
    fr = Fraction(v).limit_denominator(64)
    if abs(float(fr) - v) < 1e-12 and fr.denominator > 1:
        return f"{fr.numerator}/{fr.denominator}"
    return sci(v)


def word(r: dict) -> str:
    return "pass" if r["pass"] else "FAIL"


def wcol(r: dict) -> str:
    return C_PASS if r["pass"] else C_FAIL


def plot_fig1(d: dict):
    classes = d["classes"]
    tagged = set(d["shared_root_cause"]["criteria"])
    gap_grp = 0.9
    width_units = max(sum(len(g["criteria"]) for g in c["groups"]) + gap_grp * (len(c["groups"]) - 1)
                      for c in classes)
    line_h = 0.95
    head_h, label_h, sq_top = 0.75, 0.55, 1.75  # header, group-label band, offset of the square row top
    fail_rows = [math.ceil(c["failed"] / 2) for c in classes]
    heights = [sq_top + 1.0 + (0.45 + line_h * fr if fr else 0.0) + 0.75 for fr in fail_rows]
    foot_lines = []
    if tagged:
        src = d["shared_root_cause"]
        foot = ("† shared root cause, the stable Yukawa-inert Q combination: B_vl_tau_max_s is recorded as the "
                f"largest finite double ({sci(src['stable_value'])}), and the failing repair sets fail only through "
                f"{src['f1_split_failing_file']} (R4 reason “{src['f1_split_failing_reason']}”, the same "
                f"reason as that file alone). Tagged: {', '.join(sorted(tagged))}.")
        foot_lines = textwrap.wrap(foot, 150)
    foot_h = 0.85 * len(foot_lines) + (0.3 if foot_lines else 0.0)
    total_h = sum(heights) + foot_h
    fig_w = 7.2
    ax_w_in = 6.95
    scale = ax_w_in / (width_units + 0.4)
    top_in, rep_h_in = 0.42, 0.95
    ax_h_in = total_h * scale
    fig_h = top_in + ax_h_in + rep_h_in
    fig = plt.figure(figsize=(fig_w, fig_h))
    ax = fig.add_axes([0.12 / fig_w, rep_h_in / fig_h, ax_w_in / fig_w, ax_h_in / fig_h])
    ax.set_xlim(-0.2, width_units + 0.2)
    ax.set_ylim(-total_h, 0.0)
    ax.axis("off")
    fail_no = 0
    y0 = 0.0
    for cls, h in zip(classes, heights):
        ax.text(-0.1, y0, f"{cls['class']} · {cls['total']} criteria · {cls['failed']} failed",
                fontsize=7.5, fontweight="bold", ha="left", va="top")
        x = 0.0
        ys = y0 - sq_top - 1.0
        failed_here = []
        for grp in cls["groups"]:
            n = len(grp["criteria"])
            ax.text(x + 0.05, ys + 1.0 + 0.18, f"{SOURCE_SHORT.get(grp['source'], grp['source'])} ({n})",
                    fontsize=6, color="#444444", ha="left", va="bottom")
            for c in grp["criteria"]:
                fc = C_PASS_LIGHT if c["pass"] else C_FAIL
                ax.add_patch(Rectangle((x + 0.06, ys + 0.06), 0.88, 0.88, facecolor=fc, edgecolor="white",
                                       linewidth=0.3))
                if not c["pass"]:
                    fail_no += 1
                    failed_here.append((fail_no, c))
                    tag = "†" if c["id"] in tagged else ""
                    ax.text(x + 0.5, ys + 0.5, f"{fail_no}{tag}", fontsize=5.8, fontweight="bold", color="white",
                            ha="center", va="center")
                x += 1.0
            x += gap_grp
        half = math.ceil(len(failed_here) / 2)
        for k, (num, c) in enumerate(failed_here):
            col, rr = divmod(k, half)
            xt = col * (width_units / 2.0)
            yt = ys - 0.45 - rr * line_h
            val = c["value"]
            vtxt = "largest finite double (stable state)" if (isinstance(val, float) and val == sys.float_info.max) \
                else sci(val)
            tag = "†" if c["id"] in tagged else ""
            ax.text(xt, yt, f"{num}{tag}", fontsize=6.3, fontweight="bold", color=C_FAIL, ha="left", va="top")
            ax.text(xt + 1.0, yt, f"{c['id']}:  {vtxt}  (needs {op_text(c['op'])} {sci(c['threshold'])})",
                    fontsize=6.3, ha="left", va="top")
        y0 -= h
    if foot_lines:
        ax.text(-0.1, y0, "\n".join(foot_lines), fontsize=6.2, ha="left", va="top", color="#222222",
                linespacing=1.35)
    handles = [Patch(facecolor=C_PASS_LIGHT, label="pass"), Patch(facecolor=C_FAIL, label="fail (numbered)")]
    fig.legend(handles=handles, loc="upper right", bbox_to_anchor=(0.985, 1.0 - 0.07 / fig_h), ncol=2,
               handlelength=1.0, columnspacing=1.0)
    fig.suptitle(f"Audit scorecard: verdict {d['verdict']} · {d['n_criteria']} criteria · "
                 f"{d['n_failed']} failed", x=0.017, y=1.0 - 0.08 / fig_h, ha="left", va="top", fontweight="bold")
    # repair sets
    sets = d["repair_sets"]
    rx = fig.add_axes([0.12 / fig_w, 0.08 / fig_h, ax_w_in / fig_w, 0.55 / fig_h])
    rx.set_xlim(0, len(sets))
    rx.set_ylim(0, 1)
    rx.axis("off")
    rx.text(0.0, 1.12, "Repair sets re-reduced by R4's unchanged reducer (R4 label per set)", fontsize=7.5,
            fontweight="bold", ha="left", va="bottom", transform=rx.transAxes)
    for i, s in enumerate(sets):
        closure = s["label"] == d["closure_label"]
        fc = C_PASS_LIGHT if closure else C_FAIL
        tc = "black" if closure else "white"
        rx.add_patch(Rectangle((i + 0.03, 0.0), 0.94, 1.0, facecolor=fc, edgecolor="white"))
        short = LABEL_SHORT.get(s["label"], s["label"]).split("\n")[0]
        rx.text(i + 0.5, 0.74, f"{s['set']}: {short}", ha="center", va="center", fontsize=6.6, fontweight="bold",
                color=tc)
        rx.text(i + 0.5, 0.27, f"{s['edits']} edits\n{s['reason']}", ha="center", va="center", fontsize=5.8,
                color=tc, linespacing=1.25)
    return fig


def plot_fig2(d: dict):
    vec = d["vectors"]
    cats = d["label_order"]
    n = len(vec)
    fig = plt.figure(figsize=(7.2, 4.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[2.5, 1.0], height_ratios=[0.75, 2.6], left=0.315, right=0.975,
                          top=0.80, bottom=0.03, wspace=0.62, hspace=0.25)
    ax = fig.add_subplot(gs[:, 0])
    bx = fig.add_subplot(gs[0, 1])
    for j in range(len(cats)):
        ax.axvspan(j - 0.42, j + 0.42, color="#F3F3F3", lw=0, zorder=0)
    for i, v in enumerate(vec):
        x = cats.index(v["label"])
        if v["detected"]:
            ax.plot(x, i, "o", ms=5.0, color=C_PASS, zorder=3)
        else:
            ax.plot(x, i, "X", ms=7.0, color=C_FAIL, mec="white", mew=0.4, zorder=3)
    ax.set_yticks(range(n), [pretty_id(v["id"]) for v in vec], fontsize=6.2)
    ax.set_ylim(n - 0.5, -0.5)
    ax.set_xticks(range(len(cats)), [LABEL_SHORT.get(c, c) for c in cats], fontsize=6.3)
    ax.xaxis.tick_top()
    ax.set_xlim(-0.6, len(cats) - 0.4)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(axis="both", length=0)
    n7 = sum(1 for v in vec if v["group"] == "track7")
    ax.axhline(n7 - 0.5, color=C_GREY, lw=0.6, ls=(0, (3, 2)))
    trans = blended_transform_factory(ax.transAxes, ax.transData)
    ax.text(1.02, (n7 - 1) / 2, f"Track 7\n({n7})", transform=trans, fontsize=6.3, ha="left", va="center")
    ax.text(1.02, n7 + (n - n7 - 1) / 2, f"escalated\n({n - n7})", transform=trans, fontsize=6.3, ha="left",
            va="center")
    ax.set_xlabel("label returned by R4's reducer on the tampered evidence", fontsize=6.6, labelpad=4)
    ax.xaxis.set_label_position("top")
    fig.text(0.015, 0.895, "a", fontsize=9, fontweight="bold", ha="left", va="center")
    # counts
    groups = [("track7", "Track 7"), ("escalated", "escalated")]
    det = [sum(1 for v in vec if v["group"] == g and v["detected"]) for g, _ in groups]
    sur = [sum(1 for v in vec if v["group"] == g and not v["detected"]) for g, _ in groups]
    ys = range(len(groups))
    bx.barh(ys, det, color=C_PASS, height=0.55, label="detected")
    bx.barh(ys, sur, left=det, color=C_FAIL, height=0.55, label="survived")
    for y, a, b in zip(ys, det, sur):
        if a:
            bx.text(a / 2, y, str(a), color="white", ha="center", va="center", fontsize=7, fontweight="bold")
        if b:
            bx.text(a + b / 2, y, str(b), color="white", ha="center", va="center", fontsize=7, fontweight="bold")
    bx.set_yticks(list(ys), [lab for _, lab in groups])
    bx.set_ylim(len(groups) - 0.4, -0.6)
    bx.set_xlabel("tamper vectors")
    bx.set_xlim(0, max(a + b for a, b in zip(det, sur)) * 1.05)
    r = rule_by(d, "A_tamper_escalated_survivors")
    bx.legend(loc="upper left", bbox_to_anchor=(-0.02, -0.62), ncol=2, handlelength=1.0, borderaxespad=0.0)
    bx.text(0.0, -1.05, f"escalated survivors: {sur[1]}\ngate needs {rule_text(r)}: {word(r)}", fontsize=6.5,
            ha="left", va="top", color=wcol(r), transform=bx.transAxes)
    bx.set_title("outcome counts", fontsize=7, loc="left", pad=4)
    letter(bx, "b", x=-0.52, y=1.0)
    nd = sum(det)
    fig.suptitle(f"Probe A tamper outcomes: {n} vectors, {nd} detected, {n - nd} survived R4's reducer",
                 x=0.015, y=0.985, ha="left", va="top", fontweight="bold")
    return fig


def log_range(values, below: float = 1.0, above: float = 1.0) -> tuple:
    """Axis range in whole decades around positive values, padded by the given number of decades."""
    pos = [v for v in values if v > 0]
    lo = math.floor(math.log10(min(pos)) - below)
    hi = math.ceil(math.log10(max(pos)) + above)
    return 10.0 ** lo, 10.0 ** hi


def plot_fig3(d: dict):
    fig = plt.figure(figsize=(7.2, 4.9))
    gt = fig.add_gridspec(1, 2, width_ratios=[1.55, 1.0], left=0.085, right=0.975, top=0.84, bottom=0.53, wspace=0.33)
    gb = fig.add_gridspec(1, 1, left=0.335, right=0.975, top=0.39, bottom=0.085)
    ax = fig.add_subplot(gt[0, 0])
    cx = fig.add_subplot(gt[0, 1])
    bx = fig.add_subplot(gb[0, 0])
    rows = d["per_row_kt2"]
    idx = list(range(1, len(rows) + 1))
    ax.plot(idx, [r["tau_D_s"] for r in rows], "o", ms=3.6, color=C_PASS, label="τ_D audited")
    ax.plot(idx, [r["R4_tau_D_s"] for r in rows], "D", ms=5.5, mfc="none", mec=C_R4, mew=0.8, label="τ_D R4")
    ax.plot(idx, [r["tau_Qplus_s"] for r in rows], "o", ms=3.6, color=C_ALT, label="τ_Q+ audited")
    ax.plot(idx, [r["R4_tau_Q_s"] for r in rows], "s", ms=5.0, mfc="none", mec=C_R4, mew=0.8, label="τ_Q R4")
    allv = [r[k] for r in rows for k in ("tau_D_s", "R4_tau_D_s", "tau_Qplus_s", "R4_tau_Q_s")]
    ax.set_ylim(min(allv) / 1.9, max(allv) * 2.2)
    set_log(ax, "y")
    second = [r["offsets"][1] for r in rows]
    centers, labels = [], []
    for val in sorted(set(second)):
        pos = [i for i, s in zip(idx, second) if s == val]
        centers.append(sum(pos) / len(pos))
        labels.append(umin(f"{val:+d}") if val else "0")
        if max(pos) < len(rows):
            ax.axvline(max(pos) + 0.5, color=C_LIGHT, lw=0.6, zorder=0)
    ax.set_xticks(centers, labels)
    ax.set_xlim(0.3, len(rows) + 0.7)
    ax.set_xlabel(f"{len(rows)} box rows at kt = +2, grouped by 2nd offset (3rd offset {MINUS}2…+2 within group)")
    ax.set_ylabel("lifetime (s)")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 0.99), ncol=4, handletextpad=0.3, columnspacing=0.9)
    letter(ax, "a", x=-0.07, y=1.10)
    # charm FCNC
    ch = d["charm"]
    r = rule_by(d, "B_charm_fcnc_ratio")
    vals = [ch["B_charm_fcnc_ratio"], ch["ratio_vs_x12_sinphi_maxphase"], ch["R4_ratio"]]
    cols = [C_PASS, C_SKY, C_R4]
    names = ["audited Φ1\nvs x12", "audited Φ1\nmax CP phase", "R4\nrecorded"]
    cx.bar(range(3), vals, color=cols, width=0.6)
    cx.set_ylim(*log_range(vals + [r["threshold"]], below=2, above=1))
    set_log(cx, "y", minor=False, step=4)
    cx.axhline(r["threshold"], color=C_LIMIT, ls="--", lw=0.8)
    cx.text(2.55, r["threshold"] * 0.5, f"limit: ratio {rule_text(r)}", ha="right", va="top", fontsize=6.2)
    for i, v in enumerate(vals):
        cx.text(i, v * 3, sci(v), ha="center", va="bottom", fontsize=6.0)
    cx.set_xticks(range(3), names, fontsize=6.2)
    cx.set_xlim(-0.6, 2.6)
    cx.set_ylabel("charm Φ1 box / D-mixing bound")
    rl = rule_by(d, "B_charm_fcnc_abs_log10_vs_R4")
    cx.text(0.5, 0.62, f"|Δlog10| audited vs R4 = {sci(ch['B_charm_fcnc_abs_log10_vs_R4'])}\n(gate needs "
            f"{rule_text(rl)}: {word(rl)})", transform=cx.transAxes, ha="center", va="center", fontsize=6.2,
            color=wcol(rl))
    letter(cx, "b", x=-0.22, y=1.10)
    # lifetime summary
    s = d["summary"]
    items = [("R4 recorded τ_max (central point)", s["R4_tau_max_s"], C_R4, "D"),
             ("audited, decaying states, max over kt = +2", s["tau_decaying_states_max_kt2_s"], C_PASS, "o"),
             ("audited τ_D, max over the ±3σ box", s["tau_D_max_full_3sigma_box_s"], C_PASS, "o"),
             ("dim-6 Planck decay of the stable state\n(illustration, not in R4's card)",
              s["stable_Q_dim6_planck_illustration_tau_s"], C_GREY, "o")]
    r = rule_by(d, "B_vl_tau_max_s")
    finite = [v for _, v, _, _ in items]
    lo, hi = log_range(finite + [r["threshold"]], below=1, above=6)
    bx.set_xlim(lo, hi)
    set_log(bx, "x", minor=False, step=2)
    ys = list(range(len(items) + 1))
    for y, (lab, v, c, m) in zip(ys, items):
        if m == "D":
            bx.plot(v, y, m, ms=5.5, mfc="none", mec=c, mew=0.9)
        else:
            bx.plot(v, y, m, ms=4.5, color=c, mfc=c if c != C_GREY else "none", mec=c, mew=0.9)
        bx.text(v * 8, y, sci(v), va="center", ha="left", fontsize=6.2)
    trans = blended_transform_factory(bx.transAxes, bx.transData)
    ystab = len(items)
    stable = s["B_vl_tau_max_s_is_largest_finite_double"]
    if stable:
        bx.plot(1.0, ystab, ">", ms=7, color=C_FAIL, transform=trans, clip_on=False)
        bx.text(0.975, ystab, f"stable: no finite lifetime\n(recorded as {sci(s['B_vl_tau_max_s'])})",
                transform=trans, ha="right", va="center", fontsize=6.2, color=C_FAIL)
    else:
        bx.plot(s["B_vl_tau_max_s"], ystab, "o", ms=4.5, color=C_FAIL)
    labels = [lab for lab, *_ in items] + [f"audited, max over all VL eigenstates\n"
                                            f"({s['n_stable_Q_combinations']} stable Yukawa-inert Q combination)"]
    bx.set_yticks(ys, labels, fontsize=6.2)
    bx.set_ylim(len(ys) - 0.4, -0.8)
    bx.axvline(r["threshold"], color=C_LIMIT, ls="--", lw=0.8)
    bx.text(r["threshold"] * 2.0, -0.75, f"BBN limit τ {rule_text(r)} s (core criterion: {word(r)})", fontsize=6.2,
            va="top", ha="left", color=wcol(r))
    rl = rule_by(d, "B_vl_tau_abs_log10_vs_R4")
    bx.text(r["threshold"] * 2.0, 1.5, f"|Δlog10| audited max vs R4 = {sci(s['B_vl_tau_abs_log10_vs_R4'])}"
            f"\n(gate needs {rule_text(rl)}: {word(rl)})", fontsize=6.2, va="center", ha="left", color=wcol(rl))
    bx.set_xlabel("vector-like quark lifetime (s)")
    bx.tick_params(axis="y", length=0)
    fig.text(0.015, 0.40, "c", fontsize=9, fontweight="bold", ha="left", va="bottom")
    fig.suptitle("Vector-like quark lifetimes and charm FCNC: audited vs R4", x=0.015, y=0.99, ha="left", va="top",
                 fontweight="bold")
    return fig


def plot_fig4(d: dict):
    fig = plt.figure(figsize=(7.2, 3.55))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 0.9, 1.1], left=0.215, right=0.915, top=0.83, bottom=0.27,
                          wspace=0.2)
    ax = fig.add_subplot(gs[0])
    bx = fig.add_subplot(gs[1], sharey=ax)
    cx = fig.add_subplot(gs[2])
    reg = sorted(d["regimes"], key=lambda r: -r["T_over_MPhi1"])
    stress = d["stress"]
    n = len(reg)
    ys = list(range(n))
    r = rule_by(d, "C_reheat_min_T_over_MPhi1")
    ax.set_xlim(*log_range([x["T_over_MPhi1"] for x in reg] + [r["threshold"]], below=0.4, above=0.6))
    set_log(ax, "x", minor=False)
    ax.plot([r["T_over_MPhi1"] for r in reg], ys, "o", ms=4.2, color=C_PASS)
    ystress = n + 0.4
    for i, s in enumerate(stress):
        ax.plot(s["T_over_MPhi1"], ystress + (i - (len(stress) - 1) / 2) * 0.025, "o", ms=2.4, color=C_ALT,
                alpha=0.8)
    ax.axvline(r["threshold"], color=C_LIMIT, ls="--", lw=0.8)
    ax.text(r["threshold"] * 1.15, -0.85, f"threshold {rule_text(r)}", fontsize=6.2, va="bottom", ha="left")
    labels = [r["regime"].replace("_", " ") for r in reg] + [f"fragmented stress variants ({len(stress)})"]
    ax.set_yticks(ys + [ystress], labels, fontsize=6.3)
    ax.set_ylim(ystress + 0.8, -0.9)
    ax.set_xlabel("T_reh / M_Φ1")
    for y, rr in zip(ys, reg):
        ax.text(rr["T_over_MPhi1"] * 1.5, y, sci(rr["T_over_MPhi1"], 4), fontsize=5.8, va="center", ha="left")
    letter(ax, "a", x=-0.01, y=1.04)
    # relative error vs R4
    errs = [abs(r["T_rel_err_vs_R4"]) for r in reg]
    lim = rule_by(d, "C_reheat_max_rel_err_T")
    cols = [C_FAIL if e > lim["threshold"] else C_PASS for e in errs]
    bx.barh(ys, errs, color=cols, height=0.6)
    bx.set_xlim(*log_range(errs + [lim["threshold"]], below=0.3, above=0.6))
    set_log(bx, "x", minor=False)
    xmin = bx.get_xlim()[0]
    for y, e in zip(ys, errs):
        inside = math.log10(e / xmin) > 2.2
        bx.text(xmin * 1.3 if inside else e * 1.3, y, sci(e), va="center", ha="left", fontsize=5.8,
                color="white" if inside else "black", fontweight="bold" if inside else "normal")
    bx.axvline(lim["threshold"], color=C_LIMIT, ls="--", lw=0.8)
    bx.text(lim["threshold"] * 0.85, -0.85, f"limit {rule_text(lim)}", fontsize=6.2, va="bottom", ha="right")
    bx.text(xmin * 1.3, ystress, "no R4 value", fontsize=6.0, color=C_GREY, va="center")
    bx.tick_params(axis="y", labelleft=False, length=0)
    bx.set_xlabel("|T_reh / T_reh(R4) " + MINUS + " 1|")
    letter(bx, "b", x=-0.01, y=1.04)
    # stress grid zoom
    norms = list(d["stress_axes"]["rate_normalization_2to2"])
    phases = list(d["stress_axes"]["phase_space_2to2"])
    stats = list(d["stress_axes"]["statistics_2to2"])
    pcol = [C_PASS, C_ALT, C_PURPLE]
    pmark = {stats[0]: "o", stats[1]: "s"} if len(stats) == 2 else {s: "o" for s in stats}
    for s in stress:
        xi = norms.index(s["rate_normalization"])
        pi = phases.index(s["phase_space"])
        si = stats.index(s["statistics"])
        x = xi + (pi - 1) * 0.22 + (si - 0.5) * 0.08
        mk = pmark[s["statistics"]]
        cx.plot(x, s["T_over_MPhi1"], mk, ms=3.6, mfc=pcol[pi] if si == 0 else "white", mec=pcol[pi], mew=0.8)
    cx.set_xticks(range(len(norms)), [f"{v:g}" for v in norms])
    cx.set_xlim(-0.6, len(norms) - 0.4)
    cx.set_xlabel("2↔2 rate normalisation")
    cx.set_ylabel("T_frag / M_Φ1 (stress variants)")
    cx.yaxis.set_label_position("right")
    cx.yaxis.tick_right()
    cx.spines["right"].set_visible(True)
    cx.spines["left"].set_visible(False)
    rs = rule_by(d, "C_stress_min_T_frag_over_MPhi1")
    cx.text(0.02, 0.97, f"threshold {rule_text(rs)} lies below this axis;\nminimum = "
            f"{sci(d['measurements']['C_stress_min_T_frag_over_MPhi1'], 4)}", transform=cx.transAxes, fontsize=6.0,
            va="top", ha="left")
    lo = min(s["T_over_MPhi1"] for s in stress)
    hi = max(s["T_over_MPhi1"] for s in stress)
    pad = (hi - lo) * 0.12
    cx.set_ylim(lo - pad, hi + pad * 4.2)
    handles = [Line2D([], [], ls="none", marker="o", ms=3.6, color=pcol[i], label=p.replace("_", " "))
               for i, p in enumerate(phases)]
    handles += [Line2D([], [], ls="none", marker=pmark[s], ms=3.6, mfc="black" if i == 0 else "white", mec="black",
                       label=s.replace("_", " ")) for i, s in enumerate(stats)]
    cx.legend(handles=handles, loc="upper right", bbox_to_anchor=(1.12, -0.17), ncol=2, fontsize=5.8,
              handletextpad=0.2, columnspacing=0.8, title="2↔2 phase space / statistics", title_fontsize=6.0)
    letter(cx, "c", x=-0.01, y=1.04)
    fig.suptitle(f"Reheating: {n} regimes and {len(stress)} fragmented stress variants, audited vs R4",
                 x=0.015, y=0.985, ha="left", va="top", fontweight="bold")
    return fig


def plot_fig5(d: dict):
    fig = plt.figure(figsize=(7.2, 4.9))
    gt = fig.add_gridspec(1, 2, left=0.19, right=0.905, top=0.85, bottom=0.47, wspace=0.62)
    gb = fig.add_gridspec(1, 1, left=0.335, right=0.93, top=0.31, bottom=0.085)
    ax = fig.add_subplot(gt[0, 0])
    bx = fig.add_subplot(gt[0, 1])
    cx = fig.add_subplot(gb[0, 0])
    bench = d["neff_benchmarks"]
    names = {"T_coh_R4": "T_coh (R4)", "T_coh_source": "T_coh (reheat part)", "T_frag_R4": "T_frag (R4, gated)",
             "T_frag_source": "T_frag (reheat part)", "M_Phi1": "T = M_Φ1",
             "T_dec_derived": "T_dec derived (physical)", "SM_plus_axion": "SM + axion bath"}
    keys = sorted(bench, key=lambda k: bench[k])
    ys = list(range(len(keys)))
    cols = []
    for k in keys:
        cols.append(C_ALT if k == d["gated_key"] else C_PURPLE if k == d["physical_key"] else C_PASS_LIGHT)
    ax.barh(ys, [bench[k] for k in keys], color=cols, height=0.62)
    for y, k in zip(ys, keys):
        ax.text(bench[k] - 0.003, y, sci(bench[k], 3), va="center", ha="right", fontsize=6.0)
    ax.set_yticks(ys, [names.get(k, k) for k in keys], fontsize=6.3)
    ax.set_ylim(len(keys) - 0.4, -1.5)
    for cid, ls in (("C_neff_3gen_worst_case_frozen_cap", "--"), ("C_neff_3gen_worst_case_planck95", ":")):
        rr = rule_by(d, cid)
        ax.axvline(rr["threshold"], color=C_LIMIT, ls=ls, lw=0.8)
        lab = "frozen cap" if "frozen" in cid else "Planck 95%"
        ax.text(rr["threshold"] + 0.004, -1.45, f"{lab}\n{rule_text(rr)}", fontsize=5.8, va="top", ha="left")
    ax.set_xlim(0, max(list(bench.values()) + [r["threshold"] for r in d["rules"]
                                               if r["id"].startswith("C_neff_3gen")]) * 1.3)
    ax.set_xlabel("ΔN_eff (3 generations, full Fermi-Dirac)")
    rg = rule_by(d, "C_neff_gated_over_physical")
    ratio = d["measurements"]["C_neff_gated_over_physical"]
    ax.text(0.0, 1.03, f"gated / physical = {sci(ratio, 4)} (gate needs {rule_text(rg)}: {word(rg)})",
            fontsize=6.3, color=wcol(rg), ha="left", va="bottom", transform=ax.transAxes)
    fig.text(0.015, 0.905, "a", fontsize=9, fontweight="bold", ha="left", va="center")
    # eta per history
    hist = d["histories"]
    target, sigma = d["eta_B_planck"]
    xs = list(range(len(hist)))
    bx.plot(xs, [h["radau_ln_z_eta_B"] for h in hist], "o", ms=5.5, mfc="none", mec=C_PASS, mew=1.0,
            label="Radau (ln z)")
    bx.plot(xs, [h["lobatto_iiic_eta_B"] for h in hist], "x", ms=5.0, color=C_ALT, mew=1.0, label="Lobatto IIIC")
    bx.axhline(target, color=C_LIMIT, ls="--", lw=0.8)
    etas = [h["radau_ln_z_eta_B"] for h in hist] + [h["lobatto_iiic_eta_B"] for h in hist]
    lo, hi = min(etas + [target]), max(etas + [target])
    span = hi - lo
    bx.set_ylim(lo - 0.6 * span, hi + 0.5 * span)
    bx.text(len(hist) - 0.6, target, "Planck η_B (offset 0σ)", fontsize=6.0, ha="right", va="bottom")
    bx.yaxis.set_major_formatter(FuncFormatter(lambda v, _p: umin(f"{v / 1e-10:.5f}")))
    bx.set_ylabel("η_B (×1e" + MINUS + "10)")
    bx.set_xticks(xs, [h["history"].replace("_Phi1", "").replace("_", "\n") for h in hist], fontsize=6.0)
    bx.set_xlim(-0.5, len(hist) - 0.5)
    sec = bx.secondary_yaxis("right", functions=(lambda e: (e - target) / sigma, lambda s: target + s * sigma))
    sec.set_ylabel("offset from Planck η_B (σ)")
    sec.yaxis.set_major_formatter(FuncFormatter(lambda v, _p: umin(f"{v:.3f}")))
    bx.legend(loc="lower right", handletextpad=0.3)
    fig.text(0.545, 0.905, "b", fontsize=9, fontweight="bold", ha="left", va="center")
    # scalar maxima
    items = [("C_lepto_max_sigma_offset", "max |η_B " + MINUS + " Planck| / σ over histories"),
             ("C_lepto_max_rel_err_eta", "max |η_B / η_B(R4) " + MINUS + " 1| over histories"),
             ("C_lepto_max_rel_spread", "max relative η_B spread across histories")]
    yy = list(range(len(items)))
    vals = [d["measurements"][k] for k, _ in items]
    cx.barh(yy, vals, color=C_PASS, height=0.5)
    for y, (k, _), v in zip(yy, items, vals):
        rr = rule_by(d, k)
        cx.plot([rr["threshold"]] * 2, [y - 0.36, y + 0.36], color=C_LIMIT, lw=1.2)
        cx.text(rr["threshold"] * 1.3, y, f"limit {rule_text(rr)}", va="center", ha="left", fontsize=6.0)
        cx.text(v * 0.8, y, sci(v), va="center", ha="right", fontsize=6.0, color="white", fontweight="bold")
    cx.set_xlim(*log_range(vals + [rule_by(d, k)["threshold"] for k, _ in items], below=0.5, above=1.0))
    set_log(cx, "x", minor=False)
    cx.set_yticks(yy, [lab for _, lab in items], fontsize=6.3)
    cx.set_ylim(len(items) - 0.5, -0.5)
    cx.set_xlabel("measured maximum (bar) against the gate limit (tick)")
    fig.text(0.015, 0.345, "c", fontsize=9, fontweight="bold", ha="left", va="center")
    fig.suptitle("Kinetics: ΔN_eff gating and leptogenesis η_B at the audited CP phase", x=0.015, y=0.99,
                 ha="left", va="top", fontweight="bold")
    return fig


def plot_fig6(d: dict):
    fig = plt.figure(figsize=(7.2, 5.5))
    gt = fig.add_gridspec(1, 2, width_ratios=[1.25, 1.0], left=0.085, right=0.975, top=0.905, bottom=0.545,
                          wspace=0.42)
    gb = fig.add_gridspec(1, 1, left=0.375, right=0.955, top=0.405, bottom=0.17)
    ax = fig.add_subplot(gt[0, 0])
    bx = fig.add_subplot(gt[0, 1])
    cx = fig.add_subplot(gb[0, 0])
    ch, fl, mat = d["channels"], d["fields"], d["mass_term_rel_err"]
    lim = rule_by(d, "D_wilson_max_rel_err")
    norm = LogNorm(vmin=1e-18, vmax=1.0)
    cmap = plt.get_cmap("cividis")
    for i, row in enumerate(mat):
        for j, v in enumerate(row):
            fc = "#FFFFFF" if v == 0 else cmap(norm(min(max(v, 1e-18), 1.0)))
            ax.add_patch(Rectangle((j, i), 1, 1, facecolor=fc, edgecolor="#CFCFCF", lw=0.4))
            if v == 0:
                ax.text(j + 0.5, i + 0.5, "0", ha="center", va="center", fontsize=6.0, color="#555555")
            else:
                dark = norm(min(max(v, 1e-18), 1.0)) < 0.55
                ax.text(j + 0.5, i + 0.5, sci(v, 2), ha="center", va="center", fontsize=5.6,
                        color="white" if dark else "black")
            if v > lim["threshold"]:
                ax.add_patch(Rectangle((j + 0.04, i + 0.04), 0.92, 0.92, facecolor="none", edgecolor=C_FAIL, lw=1.4))
    ax.set_xlim(0, len(fl))
    ax.set_ylim(len(ch), 0)
    ax.set_xticks([j + 0.5 for j in range(len(fl))], [f.replace("_", " ") for f in fl])
    ax.set_yticks([i + 0.5 for i in range(len(ch))], ch)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xlabel("heavy field integrated out")
    ax.set_ylabel("Wilson channel")
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    cb = fig.colorbar(sm, ax=ax, fraction=0.05, pad=0.02, aspect=22)
    cb.ax.yaxis.set_major_locator(FixedLocator([1e-18, 1e-15, 1e-12, 1e-9, 1e-6, 1e-3, 1.0]))
    cb.ax.yaxis.set_major_formatter(FuncFormatter(plain_log))
    cb.ax.yaxis.set_minor_locator(NullLocator())
    cb.ax.tick_params(labelsize=5.8, length=2)
    cb.set_label("|mass term / R4 " + MINUS + " 1|  (white: exactly 0)", fontsize=6.2)
    cb.outline.set_linewidth(0.4)
    ax.text(0.0, -0.2, f"outlined: above the gate limit {rule_text(lim)}", transform=ax.transAxes, fontsize=6.0,
            color=C_FAIL, va="top")
    fig.text(0.015, 0.93, "a", fontsize=9, fontweight="bold", ha="left", va="center")
    # c_hpsi counting
    cnt = d["c_hpsi_counting"]
    fields = ["D", "Q"]
    w = 0.34
    for k, (key, lab, col) in enumerate((("own_over_r4_fixed_hpp", "fixed graviton helicity h++", C_PASS),
                                         ("own_over_r4_graviton_helicity_averaged", "graviton-helicity averaged",
                                          C_SKY))):
        xs = [i + (k - 0.5) * w for i in range(len(fields))]
        vals = [cnt[f][key] for f in fields]
        bx.bar(xs, vals, width=w * 0.92, color=col, label=lab)
        for x, v in zip(xs, vals):
            bx.text(x, v + 0.02, frac_text(v), ha="center", va="bottom", fontsize=6.2)
    bx.axhline(1.0, color=C_LIMIT, ls="--", lw=0.8)
    bx.text(1.62, 1.0, "R4", ha="right", va="bottom", fontsize=6.2)
    bx.set_xticks(range(len(fields)), [f"c_hpsi, field {f}" for f in fields])
    bx.set_xlim(-0.6, len(fields) - 0.4)
    bx.set_ylim(0, 1.32)
    bx.set_ylabel("this lane / R4 (c_hpsi mass term)")
    bx.legend(loc="upper left", fontsize=5.9, handlelength=1.0, borderaxespad=0.2)
    lim_r = rule_by(d, "D_wilson_max_rel_err")
    bx.text(0.98, 0.66, f"max relative error ({d['argmax']}) = {frac_text(d['D_wilson_max_rel_err'])}\n"
            f"gate needs {rule_text(lim_r)}: {word(lim_r)}", transform=bx.transAxes, ha="right", va="top",
            fontsize=5.9, color=wcol(lim_r))
    fig.text(0.585, 0.93, "b", fontsize=9, fontweight="bold", ha="left", va="center")
    # attribution
    pk = d["per_kind"]
    rows = [("max over all compared entries (D_wilson_max_rel_err)", d["D_wilson_max_rel_err"]),
            (f"max over the {len(ch) * len(fl)} mass terms", pk["mass_terms"]["max"]),
            (f"max over the {d['n_payloads']} payloads' coefficients", pk["payload_coefficients"]["max"]),
            ("max over the 1x and 2x channel totals", pk["channel_shifts"]["max"]),
            ("max over everything except c_hpsi", d["max_rel_err_excluding_c_hpsi"]),
            ("c_hpsi D rebuilt with R4's counting", cnt["D"]["rel_err_rebuilt_vs_r4"]),
            ("c_hpsi Q rebuilt with R4's counting", cnt["Q"]["rel_err_rebuilt_vs_r4"])]
    yy = list(range(len(rows)))
    vals = [v for _, v in rows]
    cx.barh(yy, vals, color=[C_FAIL if v > lim["threshold"] else C_PASS for v in vals], height=0.6)
    for y, v in zip(yy, vals):
        cx.text(v * 1.6, y, sci(v), va="center", ha="left", fontsize=6.0)
    cx.axvline(lim["threshold"], color=C_LIMIT, ls="--", lw=0.8)
    cx.text(lim["threshold"] * 1.4, len(rows) - 0.45, f"limit {rule_text(lim)}", fontsize=6.0, va="bottom")
    cx.set_xlim(*log_range(vals + [lim["threshold"]], below=0.3, above=1.0))
    set_log(cx, "x", minor=False, step=2)
    cx.set_yticks(yy, [lab for lab, _ in rows], fontsize=6.3)
    cx.set_ylim(len(rows) - 0.4, -0.6)
    cx.set_xlabel("relative error vs R4")
    cx.tick_params(axis="y", length=0)
    fig.text(0.015, 0.43, "c", fontsize=9, fontweight="bold", ha="left", va="center")
    note = "c_hpsi counting audit (d_eft.json): " + d["c_hpsi_reading"]
    fig.text(0.015, 0.012, "\n".join(textwrap.wrap(note, 175)), fontsize=5.8, ha="left", va="bottom",
             color="#333333", linespacing=1.3)
    fig.suptitle(f"EFT matching: Wilson-coefficient relative error vs R4 ({len(ch)} channels × {len(fl)} heavy "
                 "fields) and its attribution", x=0.015, y=0.99, ha="left", va="top", fontweight="bold")
    return fig


def plot_fig7(d: dict):
    rows = d["rows"]
    fig = plt.figure(figsize=(7.2, 4.6))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.0], left=0.13, right=0.975, top=0.85, bottom=0.11,
                          hspace=0.16)
    ax = fig.add_subplot(gs[0])
    bx = fig.add_subplot(gs[1], sharex=ax)
    groups = [("central", "central", "black"), ("box_2sigma", "±2σ box", C_PASS),
              ("box_3sigma_shell", "±3σ shell", C_SKY), ("degenerate_rQD1", "degenerate r_QD = 1", C_ALT)]
    x0 = 0
    spans = []
    for key, lab, col in groups:
        sub = [r for r in rows if r["group"] == key]
        xs = list(range(x0, x0 + len(sub)))
        ax.plot(xs, [r["min_lb"] for r in sub], "o", ms=1.8, color=col, zorder=3)
        ax.plot(xs, [r["R4_row_lb"] for r in sub], "_", ms=3.0, color=C_R4, mew=0.7, zorder=2)
        bx.plot(xs, [r["M_U_GeV"] for r in sub], "o", ms=1.8, color=col, zorder=3)
        spans.append((x0, x0 + len(sub) - 1, f"{lab} ({len(sub)})", col))
        x0 += len(sub)
    for a, b, lab, col in spans[1:]:
        for axx in (ax, bx):
            axx.axvline(a - 0.5, color="#BBBBBB", lw=0.5, zorder=0)
    trans = blended_transform_factory(ax.transData, ax.transAxes)
    for k, (a, b, lab, col) in enumerate(spans):
        if k == len(spans) - 1:
            xm, ha = b + 4, "right"
        elif b - a > 20:
            xm, ha = (a + b) / 2, "center"
        else:
            xm, ha = a, "left"
        ax.text(xm, 1.03, lab, transform=trans, ha=ha, va="bottom", fontsize=6.3, color=col)
    lbs = [r["min_lb"] for r in rows] + [r["R4_row_lb"] for r in rows]
    lo, hi = min(lbs), max(lbs)
    ax.set_ylim(lo - (hi - lo) * 0.35, hi + (hi - lo) * 0.25)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _p: umin(f"{v / 1e-7:.7f}")))
    ax.set_ylabel("min V4 lower bound\non unit sphere (×1e" + MINUS + "7)")
    rl = rule_by(d, "B_angular_min_lower_bound")
    m = d["measurements"]
    where = "on every row" if d["all_rows_at_min_lb"] else "over all rows"
    ax.text(0.01, 0.06, f"lane certificate (dots): minimum {sci(m['B_angular_min_lower_bound'])} {where}, "
            f"≥ {m['I_knots_certified_min_per_row']} knots per row; gate needs {rule_text(rl)} (far below axis). "
            "R4's recorded row bound: green dashes", transform=ax.transAxes, fontsize=6.0, va="bottom", ha="left")
    ax.tick_params(axis="x", labelbottom=False)
    letter(ax, "a", x=-0.01, y=1.09)
    floor, ceil = d["MU_floor_GeV"], d["species_ceiling_GeV"]
    bx.axhspan(floor, ceil, color="#EEF4FA", zorder=0)
    bx.axhline(floor, color=C_LIMIT, ls="--", lw=0.8)
    bx.axhline(ceil, color=C_LIMIT, ls=":", lw=0.8)
    mus = [r["M_U_GeV"] for r in rows]
    bx.set_ylim(min(mus + [floor]) / 1.6, max(mus + [ceil]) * 1.5)
    set_log(bx, "y", minor=True)
    bx.yaxis.set_minor_formatter(FuncFormatter(lambda v, _p: umin(f"{v:.0e}".replace("e+", "e")) if
                                               round(v / 10 ** math.floor(math.log10(v))) in (2, 5) else ""))
    bx.tick_params(axis="y", which="minor", labelsize=5.8)
    bx.text(3, floor / 1.06, "M_U floor", ha="left", va="top", fontsize=6.0)
    bx.text(3, ceil * 1.05, "species ceiling", ha="left", va="bottom", fontsize=6.0)
    nb = sum(1 for r in rows if r["group"].startswith("box"))
    nd = sum(1 for r in rows if r["group"] == "degenerate_rQD1")
    bx.text(0.15, 0.95, f"inside the window: {m['B_boxes_pass_3sigma']}/{nb} box rows (gate "
            f"{rule_text(rule_by(d, 'B_boxes_pass_3sigma'))}); degenerate controls {m['B_degenerate_pass_count']}/{nd}"
            f" (gate {rule_text(rule_by(d, 'B_degenerate_pass_count'))}, the control must fail)",
            transform=bx.transAxes, fontsize=6.0, va="top", ha="left")
    bx.set_ylabel("M_U (GeV), R4 flow\nre-run on Spark")
    bx.set_xlabel("row (audited runner order)")
    bx.set_xlim(-6, x0 + 5)
    letter(bx, "b", x=-0.01, y=1.02)
    nc = sum(1 for r in rows if r["group"] == "central")
    fig.suptitle(f"Spark box sweep: {nb} box rows + {nc} central row and {nd} degenerate r_QD = 1 control rows",
                 x=0.015, y=0.985, ha="left", va="top", fontweight="bold")
    return fig


PLOT = {"fig1_scorecard": plot_fig1, "fig2_tampers": plot_fig2, "fig3_decay": plot_fig3, "fig4_reheat": plot_fig4,
        "fig5_kinetic": plot_fig5, "fig6_eft": plot_fig6, "fig7_boxes": plot_fig7}


# ---------------------------------------------------------------------------------------------
# saving with hygiene
# ---------------------------------------------------------------------------------------------
def _check_fonts() -> None:
    path = font_manager.findfont("Arial", fallback_to_default=False)
    if not Path(path).name.lower().startswith("arial"):
        raise RuntimeError("Arial not found")


def save(fig, name: str, outdir: Path, root: Path) -> list:
    written = []
    for ext in ("png", "pdf"):
        path = outdir / f"{name}.{ext}"
        hits = None
        for level in range(9, 0, -1):
            if ext == "png":
                fig.savefig(path, dpi=300, format="png", metadata={"Software": None},
                            pil_kwargs={"compress_level": level})
            else:
                with matplotlib.rc_context({"pdf.compression": level}):
                    fig.savefig(path, format="pdf",
                                metadata={"Creator": None, "Producer": None, "CreationDate": None})
            hits = hygiene.scan_file(path, root)
            if not hits:
                break
        if hits:
            raise RuntimeError(f"{path.name} still fails hygiene at every compression level: {hits}")
        written.append(path)
    return written


def render(outdir: Path, data: dict) -> None:
    _check_fonts()
    outdir.mkdir(parents=True, exist_ok=True)
    root = LANE if outdir.resolve() == FIG_DIR.resolve() else outdir
    with matplotlib.rc_context(RC):
        for name in FIGURES:
            fig = PLOT[name](data["figures"][name])
            save(fig, name, outdir, root)
            plt.close(fig)
    path = outdir / DATA_NAME
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(dump_data(data))
    hits = hygiene.scan_file(path, root)
    if hits:
        raise RuntimeError(f"{DATA_NAME} fails hygiene: {hits}")


def check(outdir: Path) -> int:
    data = build_data()
    text = dump_data(data)
    problems = []
    path = outdir / DATA_NAME
    if not path.is_file():
        problems.append(f"missing {DATA_NAME}")
    else:
        with open(path, encoding="utf-8") as fh:
            if fh.read() != text:
                problems.append(f"{DATA_NAME} differs from the regenerated figure data")
    root = LANE if outdir.resolve() == FIG_DIR.resolve() else outdir
    for name in FIGURES:
        for ext in ("png", "pdf"):
            p = outdir / f"{name}.{ext}"
            if not p.is_file():
                problems.append(f"missing {p.name}")
                continue
            problems += hygiene.scan_file(p, root)
    if path.is_file():
        problems += hygiene.scan_file(path, root)
    for p in problems:
        print(p)
    print(f"figure check: {'OK' if not problems else 'FAILED'} ({len(FIGURES)} figures)")
    return 1 if problems else 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="verify figure_data and the figure files")
    parser.add_argument("--out", type=Path, default=FIG_DIR, help="output directory (default: figures/)")
    args = parser.parse_args(argv)
    if args.check:
        return check(args.out)
    render(args.out, build_data())
    print(f"wrote {len(FIGURES)} figures and {DATA_NAME}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
