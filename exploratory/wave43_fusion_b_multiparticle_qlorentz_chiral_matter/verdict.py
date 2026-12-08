"""Frozen W43-FUSION-B reducer (Task-0).

The stages compute a numerical summary; this module alone turns it into a verdict.
Thresholds and rules are read from design_gate.json, which is frozen with this file.
Any malformed summary (missing key, wrong type, non-finite number) gives HOLD_INCONCLUSIVE.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text(encoding="utf-8"))
THR = DESIGN["thresholds"]
AREAS = DESIGN["scales"]["areas_planck"]
N_AREA = len(AREAS)

FUSION = "FUSION_CONSTRUCTIVE_BRIDGE"
PARTIAL = "PARTIAL_HOPF_ONLY"
NOGO = "OBSTRUCTED_EXACT_NOGO"
HOLD = "HOLD_INCONCLUSIVE"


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


def validate(summary) -> dict:
    s = _dict(summary, "summary")
    common = _dict(s["common"], "common")
    lean = _dict(s["lean"], "lean")
    b1 = _dict(s["b1"], "b1")
    b2 = _dict(s["b2"], "b2")
    hopf = _dict(b1["hopf"], "b1.hopf")
    sew = _dict(b1["sewing"], "b1.sewing")
    area = _dict(b1["area"], "b1.area")
    tha = _dict(b1["theorem_a"], "b1.theorem_a")
    clean = {
        "common": {k: _num(common[k]) for k in ("inv2_probe_closed_form_max_abs", "construction_validity_max_rel",
                                                  "inv3_euclidean_root_abs_err")},
        "lean": {k: _int(lean[k]) for k in ("errors", "warnings", "sorry", "theorems", "mutations_total",
                                             "mutations_killed")},
        "hopf": {
            "probe_defect_by_rung": _list(hopf["probe_defect_by_rung"], _num, N_AREA),
            "ir_defect_by_rung": _list(hopf["ir_defect_by_rung"], _num, N_AREA),
            "closure_residual_max": _num(hopf["closure_residual_max"]),
            "coassociativity_residual_max": _num(hopf["coassociativity_residual_max"]),
            "full_hopf_indefinite_by_rung": _list(hopf["full_hopf_indefinite_by_rung"], _bool, N_AREA),
        },
        "sewing": {
            "graded_ghosts_total": _int(sew["graded_ghosts_total"]),
            "graded_chain_min_rel_eig": _num(sew["graded_chain_min_rel_eig"]),
            "mixed_graded_ghosts_total": _int(sew["mixed_graded_ghosts_total"]),
            "f_orth_max_dev": _num(sew["f_orth_max_dev"]),
            "koszul_identity_residual_max": _num(sew["koszul_identity_residual_max"]),
        },
        "area": {k: _num(area[k]) for k in ("alpha_local_top", "subdivision_max_dev_nats")},
        "theorem_a": {
            "identity_residual_max": _num(tha["identity_residual_max"]),
            "k_bw_by_rung": _list(tha["k_bw_by_rung"], _num),
            "l_rms_by_rung": _list(tha["l_rms_by_rung"], _num),
            "floor_by_rung": _list(tha["floor_by_rung"], _num),
            "stationarity_max": _num(tha["stationarity_max"]),
            "kms_residual_max": _num(tha["kms_residual_max"]),
        },
        "b2": {
            "ghost_count_by_rung": _list(b2["ghost_count_by_rung"], _int, N_AREA),
            "n_levels_by_rung": _list(b2["n_levels_by_rung"], _int, N_AREA),
            "max_ghost_residue": _num(b2["max_ghost_residue"]),
            "residue_sum_rule_rel_max": _num(b2["residue_sum_rule_rel_max"]),
            "ir_log_slope_ratio_top": _num(b2["ir_log_slope_ratio_top"]),
            "weight_above_edge": _num(b2["weight_above_edge"]),
            "angular_channel_weight_dev_max": _num(b2["angular_channel_weight_dev_max"]),
        },
    }
    t = clean["theorem_a"]
    if not (len(t["k_bw_by_rung"]) == len(t["l_rms_by_rung"]) == len(t["floor_by_rung"])):
        raise Malformed("theorem_a lists must be paired")
    return clean


def scaling_slope(values: list) -> float:
    """Least-squares slope of log(value) against log(A) over the top monotone_rungs rungs.

    A zero value at the top rung counts as a perfect decay (slope -inf); any other non-positive
    value in the tail makes the slope undefined, which is reported as +inf (fails the bound).
    """
    n = THR["monotone_rungs"]
    tail = values[-n:]
    xs = [math.log(a) for a in AREAS[-n:]]
    if min(tail) <= 0.0:
        return -math.inf if tail[-1] <= 0.0 else math.inf
    ys = [math.log(v) for v in tail]
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    return sxy / sxx


def monotone(values: list) -> bool:
    tail = values[-THR["monotone_rungs"]:]
    return all(b <= a + THR["monotone_slack"] for a, b in zip(tail, tail[1:]))


def flags_of(c: dict) -> dict:
    com = c["common"]
    common_ok = (com["inv2_probe_closed_form_max_abs"] <= THR["inv2_closed_form_abs"]
                 and com["construction_validity_max_rel"] <= THR["construction_validity_rel"]
                 and com["inv3_euclidean_root_abs_err"] <= THR["inv3_root_abs"])
    h = c["hopf"]
    probe, ir = h["probe_defect_by_rung"], h["ir_defect_by_rung"]
    slope_probe, slope_ir = scaling_slope(probe), scaling_slope(ir)
    hopf_scaling = (probe[-1] <= THR["probe_top_abs"] and ir[-1] <= THR["ir_top_abs"]
                    and slope_probe <= THR["scaling_slope_max"] and slope_ir <= THR["scaling_slope_max"]
                    and monotone(probe) and monotone(ir))
    closure = (h["closure_residual_max"] <= THR["closure_rel"]
               and h["coassociativity_residual_max"] <= THR["coassociativity_abs"])
    sw = c["sewing"]
    sew_ok = (sw["graded_ghosts_total"] == 0 and sw["graded_chain_min_rel_eig"] >= THR["sew_rel"]
              and sw["mixed_graded_ghosts_total"] == 0 and sw["f_orth_max_dev"] <= THR["f_orth_abs"]
              and sw["koszul_identity_residual_max"] <= THR["koszul_identity_abs"])
    ar = c["area"]
    area_ok = (abs(ar["alpha_local_top"] - 1.0) <= THR["alpha_abs"]
               and ar["subdivision_max_dev_nats"] <= THR["subdivision_nats"])
    t = c["theorem_a"]
    rel = THR["floor_rel"]
    tha_ok = (t["identity_residual_max"] <= THR["theorem_a_identity_rel"]
              and all(k >= l * (1.0 - rel) for k, l in zip(t["k_bw_by_rung"], t["l_rms_by_rung"]))
              and all(l >= f * (1.0 - rel) for l, f in zip(t["l_rms_by_rung"], t["floor_by_rung"]))
              and t["stationarity_max"] <= THR["stationarity"]
              and t["kms_residual_max"] <= THR["kms_residual"])
    b1_pass = hopf_scaling and closure and sew_ok and area_ok and tha_ok
    b2 = c["b2"]
    b2_pass = (all(g == 0 for g in b2["ghost_count_by_rung"])
               and abs(b2["ir_log_slope_ratio_top"] - 1.0) <= THR["ir_log_ratio_abs"]
               and b2["weight_above_edge"] <= THR["weight_above_edge_abs"])
    o1 = (all(g == n and n >= 1 for g, n in zip(b2["ghost_count_by_rung"], b2["n_levels_by_rung"]))
          and b2["max_ghost_residue"] < 0.0
          and b2["residue_sum_rule_rel_max"] <= THR["residue_sum_rule_rel"])
    o2 = all(h["full_hopf_indefinite_by_rung"])
    o3 = b2["angular_channel_weight_dev_max"] <= THR["angular_channel_abs"]
    ln = c["lean"]
    lean_ok = (ln["errors"] == 0 and ln["warnings"] == 0 and ln["sorry"] == 0 and ln["theorems"] > 0
               and ln["mutations_total"] > 0 and ln["mutations_killed"] == ln["mutations_total"])
    nogo = lean_ok and (o1 or o2)
    return {
        "COMMON": bool(common_ok), "B1_HOPF_SCALING": bool(hopf_scaling), "B1_CLOSURE": bool(closure),
        "B1_SEW_OK": bool(sew_ok), "B1_AREA_OK": bool(area_ok), "B1_THEOREM_A_OK": bool(tha_ok),
        "B1_PASS": bool(b1_pass), "B2_PASS": bool(b2_pass), "O1_B2_INTERLACING": bool(o1),
        "O2_B1_FULL_HOPF": bool(o2), "O3_B2_ANGULAR": bool(o3), "LEAN_OK": bool(lean_ok),
        "NOGO_EXACT": bool(nogo),
        "slopes": {"probe": slope_probe if math.isfinite(slope_probe) else None,
                   "ir": slope_ir if math.isfinite(slope_ir) else None},
    }


def reduce(summary) -> dict:
    """Return {'label', 'labels', 'flags', 'reason'} for a summary dict."""
    try:
        clean = validate(summary)
    except (Malformed, KeyError, TypeError) as exc:
        return {"label": HOLD, "labels": [HOLD], "flags": {}, "reason": f"malformed summary: {exc}"}
    flags = flags_of(clean)
    if not flags["COMMON"]:
        return {"label": HOLD, "labels": [HOLD], "flags": flags, "reason": "common checks failed"}
    if flags["B1_PASS"] and flags["B2_PASS"]:
        return {"label": FUSION, "labels": [FUSION], "flags": flags,
                "reason": "B1 and B2 passed every constructive criterion"}
    labels = []
    if flags["B1_PASS"] and not flags["B2_PASS"]:
        labels.append(PARTIAL)
    if flags["NOGO_EXACT"]:
        labels.append(NOGO)
    if not labels:
        labels = [HOLD]
    return {"label": " + ".join(labels), "labels": labels, "flags": flags,
            "reason": "rules of design_gate.json applied in label_order"}
