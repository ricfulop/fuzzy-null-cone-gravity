"""Frozen W45-PRINCIPAL3D reducer (Task-0).

The stages compute a numerical summary; this module alone turns it into a verdict.
Thresholds are read from design_gate.json, which is frozen with this file; the flags and
label rules below implement its 'flags' and 'rules' sections.
Any malformed summary (missing key, wrong type, wrong length, non-finite number) gives HOLD_INCONCLUSIVE.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

with open(Path(__file__).with_name("design_gate.json"), "r", encoding="utf-8") as _handle:
    DESIGN = json.loads(_handle.read())
THR = DESIGN["thresholds"]
AREAS = DESIGN["scales"]["areas_planck"]
N_AREA = len(AREAS)
DESIGNS = ("A", "B")

BREAKTHROUGH = "PRINCIPAL3D_UNITARY_BREAKTHROUGH"
PARTIAL = "PARTIAL_PRINCIPAL3D_SINGLE_OR_NONHOPF"
NOGO = "OBSTRUCTED_PRINCIPAL3D_EXACT_NOGO"
HOLD = "HOLD_INCONCLUSIVE"

RUNG_SERIES = {
    "unitarity": ("single_herm_by_rung", "two_herm_by_rung", "ir_boost_single_by_rung", "ir_boost_two_by_rung",
                  "ir_spectral_lb_by_rung"),
    "comm15": ("single_worst_by_rung", "two_worst_by_rung", "exact_pairs_single_by_rung", "exact_pairs_two_by_rung",
               "closed_form_single_by_rung", "closed_form_two_by_rung", "cutoff_dependence_by_rung"),
    "hopf": ("closure_by_rung", "r_matrix_by_rung", "qybe_by_rung", "star_compat_by_rung"),
}


class Malformed(ValueError):
    pass


def _num(x) -> float:
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        raise Malformed(f"not a number: {x!r}")
    v = float(x)
    if not math.isfinite(v):
        raise Malformed("non-finite number")
    return v


def _int(x) -> int:
    if isinstance(x, bool) or not isinstance(x, int):
        raise Malformed(f"not an int: {x!r}")
    return x


def _bool(x) -> bool:
    if not isinstance(x, bool):
        raise Malformed(f"not a bool: {x!r}")
    return x


def _list(x, conv, length=None) -> list:
    if not isinstance(x, list) or not x:
        raise Malformed("expected a non-empty list")
    out = [conv(v) for v in x]
    if length is not None and len(out) != length:
        raise Malformed("list length mismatch")
    return out


def _dict(x, name) -> dict:
    if not isinstance(x, dict):
        raise Malformed(f"{name} is not a dict")
    return x


def _theorem_a_block(t: dict, name: str) -> dict:
    t = _dict(t, name)
    out = {
        "identity_residual_max": _num(t["identity_residual_max"]),
        "d_norm_by_instance": _list(t["d_norm_by_instance"], _num),
        "l_norm_by_instance": _list(t["l_norm_by_instance"], _num),
        "transverse_sq_by_single_entry": _list(t["transverse_sq_by_single_entry"], _num),
        "transverse_floor_by_single_entry": _list(t["transverse_floor_by_single_entry"], _num),
        "stationarity_max": _num(t["stationarity_max"]),
        "kms_residual_max": _num(t["kms_residual_max"]),
        "direction_spread_max": _num(t["direction_spread_max"]),
    }
    if len(out["d_norm_by_instance"]) != len(out["l_norm_by_instance"]):
        raise Malformed(f"{name} instance lists must be paired")
    if len(out["transverse_sq_by_single_entry"]) != len(out["transverse_floor_by_single_entry"]):
        raise Malformed(f"{name} floor lists must be paired")
    return out


def _design_block(blk: dict, name: str) -> dict:
    blk = _dict(blk, name)
    uni = _dict(blk["unitarity"], name + ".unitarity")
    comm = _dict(blk["comm15"], name + ".comm15")
    hopf = _dict(blk["hopf"], name + ".hopf")
    chi = _dict(blk["chirality"], name + ".chirality")
    sew = _dict(blk["sewing"], name + ".sewing")
    area = _dict(blk["area"], name + ".area")
    out = {
        "unitarity": {k: _list(uni[k], _num, N_AREA) for k in RUNG_SERIES["unitarity"]},
        "comm15": {k: _list(comm[k], _num, N_AREA) for k in RUNG_SERIES["comm15"]},
        "hopf": {k: _list(hopf[k], _num, N_AREA) for k in RUNG_SERIES["hopf"]},
        "chirality": {
            "mirror_components_total": _int(chi["mirror_components_total"]),
            "centrality_residual_max": _num(chi["centrality_residual_max"]),
            "weyl_intertwiner_dim": _int(chi["weyl_intertwiner_dim"]),
            "control_intertwiner_dim": _int(chi["control_intertwiner_dim"]),
            "casimir_gap_min": _num(chi["casimir_gap_min"]),
            "anomaly_sums_zero": _bool(chi["anomaly_sums_zero"]),
        },
        "sewing": {
            "outgoing_ghosts_total": _int(sew["outgoing_ghosts_total"]),
            "charged_gff_outgoing_ghosts": _int(sew["charged_gff_outgoing_ghosts"]),
            "charged_gff_norm_rel_err": _num(sew["charged_gff_norm_rel_err"]),
            "chain_min_rel_eig": _num(sew["chain_min_rel_eig"]),
            "koszul_identity_residual_max": _num(sew["koszul_identity_residual_max"]),
            "inherited_prediction_mismatches": _int(sew["inherited_prediction_mismatches"]),
        },
        "area": {k: _num(area[k]) for k in ("alpha_local_top", "subdivision_max_dev_nats")},
        "theorem_a": _theorem_a_block(blk["theorem_a"], name + ".theorem_a"),
    }
    out["unitarity"]["herm_exact_zero"] = _bool(uni["herm_exact_zero"])
    out["comm15"]["asymptotic_single_rel_top"] = _num(comm["asymptotic_single_rel_top"])
    out["comm15"]["asymptotic_two_rel_top"] = _num(comm["asymptotic_two_rel_top"])
    out["hopf"]["coassociativity_max"] = _num(hopf["coassociativity_max"])
    out["hopf"]["noncocommutative_min"] = _num(hopf["noncocommutative_min"])
    return out


def validate(summary) -> dict:
    s = _dict(summary, "summary")
    common = _dict(s["common"], "common")
    lean = _dict(s["lean"], "lean")
    designs = _dict(s["designs"], "designs")
    edge = _dict(s["uv_edge_B"], "uv_edge_B")
    clean = {
        "common": {k: _num(common[k]) for k in ("w44_floor_reproduction_max_abs", "audit_charged_reproduction_max_abs",
                                                  "construction_validity_max_rel")},
        "lean": {k: _int(lean[k]) for k in ("errors", "warnings", "sorry", "theorems", "mutations_total",
                                             "mutations_killed", "nogo_theorems")},
        "uv_edge_B": {"edge_law_residual_max": _num(edge["edge_law_residual_max"]),
                      "edge_norm_by_rung": _list(edge["edge_norm_by_rung"], _num, N_AREA)},
        "designs": {d: _design_block(designs[d], "designs." + d) for d in DESIGNS},
    }
    return clean


def tail(values: list) -> list:
    return values[-THR["monotone_rungs"]:]


def scaling_slope(values: list) -> float:
    """Least-squares slope of log(value) against log(A) over the top monotone_rungs rungs.

    A zero value at the top rung counts as a perfect decay (slope -inf); any other non-positive
    value in the tail makes the slope undefined, which is reported as +inf (fails the bound).
    """
    n = THR["monotone_rungs"]
    t = values[-n:]
    xs = [math.log(a) for a in AREAS[-n:]]
    if min(t) <= 0.0:
        return -math.inf if t[-1] <= 0.0 else math.inf
    ys = [math.log(v) for v in t]
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    return sxy / sxx


def monotone(values: list) -> bool:
    t = tail(values)
    return all(b <= a + THR["monotone_slack"] for a, b in zip(t, t[1:]))


def zero_or_decays(values: list, top_abs: float, zero_abs: float) -> tuple:
    """(passes, slope): the tail is at the zero level, or the series decays with slope <= scaling_slope_max."""
    slope = scaling_slope(values)
    if max(tail(values)) <= zero_abs:
        return True, slope
    ok = values[-1] <= top_abs and slope <= THR["scaling_slope_max"] and monotone(values)
    return bool(ok), slope


def _finite_or_none(x: float):
    return x if math.isfinite(x) else None


def theorem_a_ok(t: dict, design: str) -> bool:
    rel = THR["floor_rel"]
    ok = (t["identity_residual_max"] <= THR["theorem_a_identity_rel"]
          and all(d >= l * (1.0 - rel) for d, l in zip(t["d_norm_by_instance"], t["l_norm_by_instance"]))
          and all(s >= f * (1.0 - rel) for s, f in zip(t["transverse_sq_by_single_entry"],
                                                        t["transverse_floor_by_single_entry"]))
          and t["stationarity_max"] <= THR["stationarity"]
          and t["kms_residual_max"] <= THR["kms_residual"])
    if design == "B":
        ok = ok and t["direction_spread_max"] <= THR["direction_spread_rel"]
    return bool(ok)


def design_flags(b: dict, design: str) -> dict:
    u, c, h = b["unitarity"], b["comm15"], b["hopf"]
    herm = THR["herm_abs"]
    ir_single, s_ir_single = zero_or_decays(u["ir_boost_single_by_rung"], THR["ir_herm_top_abs"], herm)
    ir_two, s_ir_two = zero_or_decays(u["ir_boost_two_by_rung"], THR["ir_herm_top_abs"], herm)
    single_unitary = (all(v <= herm for v in u["single_herm_by_rung"])
                      and all(v <= herm for v in u["ir_spectral_lb_by_rung"]) and ir_single)
    two_unitary = all(v <= herm for v in u["two_herm_by_rung"]) and ir_two
    exact = THR["exact_commutator_abs"]
    s_ok, s_slope = zero_or_decays(c["single_worst_by_rung"], THR["comm15_top_abs"], exact)
    t_ok, t_slope = zero_or_decays(c["two_worst_by_rung"], THR["comm15_top_abs"], exact)
    comm_single = (s_ok and max(tail(c["exact_pairs_single_by_rung"])) <= exact
                   and max(tail(c["closed_form_single_by_rung"])) <= THR["closed_form_rel"]
                   and c["asymptotic_single_rel_top"] <= THR["asymptotic_law_rel"])
    comm_two = (t_ok and max(tail(c["exact_pairs_two_by_rung"])) <= exact
                and max(tail(c["closed_form_two_by_rung"])) <= THR["closed_form_rel"]
                and max(tail(c["cutoff_dependence_by_rung"])) <= THR["cutoff_abs"]
                and c["asymptotic_two_rel_top"] <= THR["asymptotic_law_rel"])
    hr = THR["hopf_rel"]
    clos, s_clos = zero_or_decays(h["closure_by_rung"], hr, hr)
    rmat, s_r = zero_or_decays(h["r_matrix_by_rung"], hr, hr)
    qybe, s_q = zero_or_decays(h["qybe_by_rung"], hr, hr)
    hopf = (clos and rmat and qybe and h["coassociativity_max"] <= THR["coassociativity_abs"]
            and all(v <= herm for v in h["star_compat_by_rung"]))
    deformed = h["noncocommutative_min"] >= THR["noncocommutative_min"]
    ch = b["chirality"]
    chiral = (ch["mirror_components_total"] == 0 and ch["centrality_residual_max"] <= THR["centrality_abs"]
              and ch["weyl_intertwiner_dim"] == 0 and ch["control_intertwiner_dim"] == 1
              and ch["casimir_gap_min"] >= THR["casimir_gap_min"] and ch["anomaly_sums_zero"])
    sw = b["sewing"]
    sew = (sw["outgoing_ghosts_total"] == 0 and sw["charged_gff_outgoing_ghosts"] == 0
           and sw["charged_gff_norm_rel_err"] <= THR["charged_norm_rel"]
           and sw["chain_min_rel_eig"] >= THR["sew_rel"]
           and sw["koszul_identity_residual_max"] <= THR["koszul_identity_abs"]
           and sw["inherited_prediction_mismatches"] == 0)
    ar = b["area"]
    area = (abs(ar["alpha_local_top"] - 1.0) <= THR["alpha_abs"]
            and ar["subdivision_max_dev_nats"] <= THR["subdivision_nats"])
    tha = theorem_a_ok(b["theorem_a"], design)
    single = single_unitary and comm_single
    return {
        "SINGLE_UNITARY": bool(single_unitary), "TWO_UNITARY": bool(two_unitary),
        "COMM15_SINGLE": bool(comm_single), "COMM15_TWO": bool(comm_two), "HOPF": bool(hopf),
        "DEFORMED": bool(deformed), "CHIRAL": bool(chiral), "SEW": bool(sew), "AREA": bool(area),
        "THEOREM_A": bool(tha), "SINGLE": bool(single), "HERM_EXACT_ZERO": bool(u["herm_exact_zero"]),
        "slopes": {"single_worst": _finite_or_none(s_slope), "two_worst": _finite_or_none(t_slope),
                   "ir_boost_single": _finite_or_none(s_ir_single), "ir_boost_two": _finite_or_none(s_ir_two),
                   "closure": _finite_or_none(s_clos), "r_matrix": _finite_or_none(s_r),
                   "qybe": _finite_or_none(s_q)},
    }


def flags_of(c: dict) -> dict:
    com = c["common"]
    common_ok = (com["w44_floor_reproduction_max_abs"] <= THR["w44_floor_abs"]
                 and com["audit_charged_reproduction_max_abs"] <= THR["audit_charged_abs"]
                 and com["construction_validity_max_rel"] <= THR["construction_validity_rel"])
    ln = c["lean"]
    lean_ok = (ln["errors"] == 0 and ln["warnings"] == 0 and ln["sorry"] == 0 and ln["theorems"] > 0
               and ln["mutations_total"] > 0 and ln["mutations_killed"] == ln["mutations_total"])
    per = {d: design_flags(c["designs"][d], d) for d in DESIGNS}
    flags = {"COMMON": bool(common_ok), "LEAN_OK": bool(lean_ok)}
    for d in DESIGNS:
        for key, val in per[d].items():
            flags[f"{key}_{d}"] = val
    edge = c["uv_edge_B"]
    en = edge["edge_norm_by_rung"]
    edge_ok = (edge["edge_law_residual_max"] <= THR["edge_law_rel"] and min(en) > 0.0
               and all(b >= a for a, b in zip(en, en[1:])))
    pa, pb = per["A"], per["B"]
    flags["UV_EDGE_B"] = bool(edge_ok)
    flags["CONTROL_B"] = bool(pb["SINGLE"] and pb["TWO_UNITARY"] and pb["COMM15_TWO"] and pb["THEOREM_A"]
                              and pb["HERM_EXACT_ZERO"] and edge_ok)
    flags["CORE_A"] = bool(pa["SINGLE"] and pa["TWO_UNITARY"] and pa["COMM15_TWO"] and pa["HOPF"]
                           and pa["DEFORMED"] and pa["CHIRAL"] and pa["SEW"] and pa["AREA"] and pa["THEOREM_A"])
    flags["NOGO_CERT"] = bool(lean_ok and ln["nogo_theorems"] > 0)
    return flags


def reduce(summary) -> dict:
    """Return {'label', 'flags', 'reason'} for a summary dict, following rules.label_order."""
    try:
        clean = validate(summary)
    except (Malformed, KeyError, TypeError) as exc:
        return {"label": HOLD, "flags": {}, "reason": f"malformed summary: {exc}"}
    f = flags_of(clean)
    if not f["COMMON"]:
        return {"label": HOLD, "flags": f, "reason": "common checks failed"}
    if f["LEAN_OK"] and f["CORE_A"] and f["CONTROL_B"]:
        return {"label": BREAKTHROUGH, "flags": f,
                "reason": "design A passed every single-particle, two-particle, Hopf, chirality, sewing, area and "
                          "Theorem A criterion and the q = 1 control isolated exact Hermiticity from the UV edge"}
    if f["LEAN_OK"] and (f["SINGLE_A"] or f["SINGLE_B"]):
        return {"label": PARTIAL, "flags": f,
                "reason": "a single-particle unitary principal series with decaying IR commutators exists, but the "
                          "q-deformed multi-particle Hopf layer or the control failed"}
    if f["NOGO_CERT"]:
        return {"label": NOGO, "flags": f,
                "reason": "no design is single-particle unitary with decaying IR commutators; the certificate holds "
                          "machine-checked obstruction statements"}
    return {"label": HOLD, "flags": f, "reason": "no rule of design_gate.json applies"}
