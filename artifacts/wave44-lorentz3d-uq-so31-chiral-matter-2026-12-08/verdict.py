"""Frozen W44-LORENTZ3D reducer (Task-0).

The stages compute a numerical summary; this module alone turns it into a verdict.
Thresholds are read from design_gate.json, which is frozen with this file; the flags and
label rules below implement its 'flags' and 'rules' sections.
Any malformed summary (missing key, wrong type, wrong length, non-finite number) gives HOLD_INCONCLUSIVE.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text(encoding="utf-8"))
THR = DESIGN["thresholds"]
AREAS = DESIGN["scales"]["areas_planck"]
N_AREA = len(AREAS)
DESIGNS = ("A", "B")

BREAKTHROUGH = "LORENTZ3D_CONSTRUCTIVE_BREAKTHROUGH"
PARTIAL = "PARTIAL_3D_IR_UNITARY_WITH_EXACT_FINITE_NOGO"
NOGO = "OBSTRUCTED_3D_EXACT_NOGO"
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


def _design_block(blk: dict, name: str) -> dict:
    blk = _dict(blk, name)
    hopf = _dict(blk["hopf"], name + ".hopf")
    comm = _dict(blk["comm15"], name + ".comm15")
    chi = _dict(blk["chirality"], name + ".chirality")
    sew = _dict(blk["sewing"], name + ".sewing")
    area = _dict(blk["area"], name + ".area")
    uni = _dict(blk["unitarity"], name + ".unitarity")
    return {
        "hopf": {k: _num(hopf[k]) for k in ("closure_residual_max", "coassociativity_residual_max",
                                            "r_matrix_residual_max", "qybe_residual_max", "star_hopf_residual")},
        "comm15": {
            "gg_worst_by_rung": _list(comm["gg_worst_by_rung"], _num, N_AREA),
            "gf_worst_by_rung": _list(comm["gf_worst_by_rung"], _num, N_AREA),
            "exact_commutators_max_abs": _num(comm["exact_commutators_max_abs"]),
            "closed_form_max_abs": _num(comm["closed_form_max_abs"]),
        },
        "chirality": {
            "mirror_components_total": _int(chi["mirror_components_total"]),
            "centrality_residual_max": _num(chi["centrality_residual_max"]),
            "weyl_intertwiner_dim": _int(chi["weyl_intertwiner_dim"]),
            "casimir_gap_min": _num(chi["casimir_gap_min"]),
            "anomaly_sums_zero": _bool(chi["anomaly_sums_zero"]),
        },
        "sewing": {
            "graded_ghosts_total": _int(sew["graded_ghosts_total"]),
            "graded_chain_min_rel_eig": _num(sew["graded_chain_min_rel_eig"]),
            "koszul_identity_residual_max": _num(sew["koszul_identity_residual_max"]),
        },
        "area": {k: _num(area[k]) for k in ("alpha_local_top", "subdivision_max_dev_nats")},
        "unitarity": {
            "posdef_by_rung": _list(uni["posdef_by_rung"], _bool, N_AREA),
            "certificate_by_rung": _list(uni["certificate_by_rung"], _bool, N_AREA),
            "ir_herm_lb_by_rung": _list(uni["ir_herm_lb_by_rung"], _num, N_AREA),
        },
    }


def validate(summary) -> dict:
    s = _dict(summary, "summary")
    common = _dict(s["common"], "common")
    lean = _dict(s["lean"], "lean")
    tha = _dict(s["theorem_a_3d"], "theorem_a_3d")
    designs = _dict(s["designs"], "designs")
    clean = {
        "common": {k: _num(common[k]) for k in ("w43_ir_reproduction_max_rel", "inv2_qgn_closed_form_max_abs",
                                                  "construction_validity_max_rel")},
        "lean": {k: _int(lean[k]) for k in ("errors", "warnings", "sorry", "theorems", "mutations_total",
                                             "mutations_killed")},
        "theorem_a_3d": {
            "identity_residual_max": _num(tha["identity_residual_max"]),
            "d_norm_by_instance": _list(tha["d_norm_by_instance"], _num),
            "l_norm_by_instance": _list(tha["l_norm_by_instance"], _num),
            "transverse_sq_by_single_rung": _list(tha["transverse_sq_by_single_rung"], _num),
            "transverse_floor_by_single_rung": _list(tha["transverse_floor_by_single_rung"], _num),
            "stationarity_max": _num(tha["stationarity_max"]),
            "kms_residual_max": _num(tha["kms_residual_max"]),
            "direction_spread_max": _num(tha["direction_spread_max"]),
        },
        "designs": {d: _design_block(designs[d], "designs." + d) for d in DESIGNS},
    }
    t = clean["theorem_a_3d"]
    if len(t["d_norm_by_instance"]) != len(t["l_norm_by_instance"]):
        raise Malformed("theorem_a_3d instance lists must be paired")
    if len(t["transverse_sq_by_single_rung"]) != len(t["transverse_floor_by_single_rung"]):
        raise Malformed("theorem_a_3d floor lists must be paired")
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


def decays(values: list, top_abs: float) -> tuple:
    """(passes, slope): top rung <= top_abs, slope <= scaling_slope_max, non-increasing tail."""
    slope = scaling_slope(values)
    ok = values[-1] <= top_abs and slope <= THR["scaling_slope_max"] and monotone(values)
    return bool(ok), slope


def _finite_or_none(x: float):
    return x if math.isfinite(x) else None


def theorem_a_ok(t: dict) -> bool:
    rel = THR["floor_rel"]
    return bool(t["identity_residual_max"] <= THR["theorem_a_identity_rel"]
                and all(d >= l * (1.0 - rel) for d, l in zip(t["d_norm_by_instance"], t["l_norm_by_instance"]))
                and all(s >= f * (1.0 - rel) for s, f in zip(t["transverse_sq_by_single_rung"],
                                                              t["transverse_floor_by_single_rung"]))
                and t["stationarity_max"] <= THR["stationarity"]
                and t["kms_residual_max"] <= THR["kms_residual"]
                and t["direction_spread_max"] <= THR["direction_spread_rel"])


def design_flags(b: dict, tha_ok: bool) -> dict:
    h = b["hopf"]
    hopf6 = (h["closure_residual_max"] <= THR["closure_rel"]
             and h["coassociativity_residual_max"] <= THR["coassociativity_abs"]
             and h["r_matrix_residual_max"] <= THR["r_matrix_rel"]
             and h["qybe_residual_max"] <= THR["qybe_rel"]
             and h["star_hopf_residual"] <= THR["star_hopf_abs"])
    c = b["comm15"]
    gg_ok, gg_slope = decays(c["gg_worst_by_rung"], THR["comm15_top_abs"])
    gf_ok, gf_slope = decays(c["gf_worst_by_rung"], THR["comm15_top_abs"])
    comm15 = (gg_ok and gf_ok and c["exact_commutators_max_abs"] <= THR["exact_commutator_abs"]
              and c["closed_form_max_abs"] <= THR["closed_form_abs"])
    ch = b["chirality"]
    chiral = (ch["mirror_components_total"] == 0 and ch["centrality_residual_max"] <= THR["centrality_abs"]
              and ch["weyl_intertwiner_dim"] == 0 and ch["casimir_gap_min"] >= THR["casimir_gap_min"]
              and ch["anomaly_sums_zero"])
    sw = b["sewing"]
    sew = (sw["graded_ghosts_total"] == 0 and sw["graded_chain_min_rel_eig"] >= THR["sew_rel"]
           and sw["koszul_identity_residual_max"] <= THR["koszul_identity_abs"])
    ar = b["area"]
    area = (abs(ar["alpha_local_top"] - 1.0) <= THR["alpha_abs"]
            and ar["subdivision_max_dev_nats"] <= THR["subdivision_nats"])
    u = b["unitarity"]
    uv = all(u["posdef_by_rung"])
    ir, ir_slope = decays(u["ir_herm_lb_by_rung"], THR["ir_herm_top_abs"])
    cert = all(u["certificate_by_rung"]) and not any(u["posdef_by_rung"])
    constructive = hopf6 and comm15 and chiral and sew and area and tha_ok
    return {
        "HOPF6": bool(hopf6), "COMM15": bool(comm15), "CHIRAL": bool(chiral), "SEW": bool(sew),
        "AREA": bool(area), "CONSTRUCTIVE": bool(constructive), "UV_UNITARY": bool(uv),
        "IR_UNITARY": bool(ir), "NOGO_CERT": bool(cert),
        "slopes": {"gg": _finite_or_none(gg_slope), "gf": _finite_or_none(gf_slope),
                   "ir_herm_lb": _finite_or_none(ir_slope)},
    }


def flags_of(c: dict) -> dict:
    com = c["common"]
    common_ok = (com["w43_ir_reproduction_max_rel"] <= THR["w43_reproduction_rel"]
                 and com["inv2_qgn_closed_form_max_abs"] <= THR["inv2_closed_form_abs"]
                 and com["construction_validity_max_rel"] <= THR["construction_validity_rel"])
    ln = c["lean"]
    lean_ok = (ln["errors"] == 0 and ln["warnings"] == 0 and ln["sorry"] == 0 and ln["theorems"] > 0
               and ln["mutations_total"] > 0 and ln["mutations_killed"] == ln["mutations_total"])
    tha = theorem_a_ok(c["theorem_a_3d"])
    per = {d: design_flags(c["designs"][d], tha) for d in DESIGNS}
    flags = {"COMMON": bool(common_ok), "LEAN_OK": bool(lean_ok), "THEOREM_A_3D_OK": tha}
    for d in DESIGNS:
        for key, val in per[d].items():
            flags[f"{key}_{d}"] = val
    flags["NOGO_EXACT"] = bool(lean_ok and per["A"]["NOGO_CERT"] and per["B"]["NOGO_CERT"])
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
    if any(f[f"CONSTRUCTIVE_{d}"] and f[f"UV_UNITARY_{d}"] and f[f"IR_UNITARY_{d}"] for d in DESIGNS):
        return {"label": BREAKTHROUGH, "flags": f,
                "reason": "a design passed every constructive, UV-unitarity and IR-unitarity criterion"}
    if f["NOGO_EXACT"] and any(f[f"CONSTRUCTIVE_{d}"] and f[f"IR_UNITARY_{d}"] and not f[f"UV_UNITARY_{d}"]
                               for d in DESIGNS):
        return {"label": PARTIAL, "flags": f,
                "reason": "exact finite no-go certified while a constructive design is unitary in the IR"}
    if f["NOGO_EXACT"]:
        return {"label": NOGO, "flags": f,
                "reason": "exact finite no-go certified in both designs; no constructive design is unitary in the IR"}
    return {"label": HOLD, "flags": f, "reason": "no rule of design_gate.json applies"}
