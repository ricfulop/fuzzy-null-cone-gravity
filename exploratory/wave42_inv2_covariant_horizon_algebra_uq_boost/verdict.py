"""Frozen W42-INV2 reducer (Task-0).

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
INVENTIONS = ("2A", "2B", "2C")

WALL = "WALL_BROKEN_CONSTRUCTIVE"
PARTIAL = "PARTIAL_BREAKTHROUGH"
NOGO = "STRONGER_NOGO_PROVED"
HOLD = "HOLD_INCONCLUSIVE"

FLOAT_LIST_KEYS = (
    "probe_op_by_rung", "probe_diag_by_rung", "ir_leak_by_rung",
    "k_bw_by_numeric_rung", "l_rms_bw_by_numeric_rung", "ir_floor_l_rms_by_numeric_rung",
)
FLOAT_KEYS = (
    "eps_desc_top", "delta_top", "w34b_slack_top", "sew_min_rel_eig", "f_orth_max_dev",
    "alpha_local_top", "subdivision_max_dev_nats", "kms_residual_max",
    "stationarity_residual_max", "signaling_max", "theorem_a_identity_residual_max",
)
OPTIONAL_FLOAT_KEYS = ("scalar_stress_modular_residual_max",)
OPTIONAL_LIST_KEYS = ("k_probe_stationary_by_rung", "k_probe_stationary_mirror_by_rung")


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


def _flist(x, length=None) -> list:
    if not isinstance(x, list) or not x:
        raise Malformed("expected a non-empty list")
    out = [_num(v) for v in x]
    if length is not None and len(out) != length:
        raise Malformed("list length mismatch")
    return out


def _validate_invention(name: str, inv: dict) -> dict:
    if not isinstance(inv, dict):
        raise Malformed(f"{name} is not a dict")
    clean = {}
    for key in FLOAT_LIST_KEYS:
        length = len(AREAS) if key in ("probe_op_by_rung", "probe_diag_by_rung", "ir_leak_by_rung") else None
        clean[key] = _flist(inv[key], length)
    if len(clean["k_bw_by_numeric_rung"]) != len(clean["l_rms_bw_by_numeric_rung"]):
        raise Malformed("k_bw and l_rms_bw must be paired")
    for key in FLOAT_KEYS:
        clean[key] = _num(inv[key])
    clean["sew_ghosts_total"] = _int(inv["sew_ghosts_total"])
    for key in OPTIONAL_FLOAT_KEYS:
        clean[key] = None if inv[key] is None else _num(inv[key])
    for key in OPTIONAL_LIST_KEYS:
        clean[key] = None if inv[key] is None else _flist(inv[key], len(AREAS))
    return clean


def invention_flags(name: str, inv: dict) -> dict:
    """Binary flags of design_gate.json 'flags' for one validated invention record."""
    n_mono = THR["probe_monotone_rungs"]
    tail = inv["probe_op_by_rung"][-n_mono:]
    monotone = all(b <= a + THR["probe_monotone_slack"] for a, b in zip(tail, tail[1:]))
    probe_break = (inv["probe_op_by_rung"][-1] <= THR["probe_top_abs"]
                   and inv["probe_diag_by_rung"][-1] <= THR["probe_top_abs"]
                   and monotone
                   and inv["eps_desc_top"] <= THR["eps_desc_abs"]
                   and inv["delta_top"] <= THR["delta_top_abs"]
                   and inv["w34b_slack_top"] < 0.0)
    ir_clean = inv["ir_leak_by_rung"][-1] <= THR["ir_top_abs"]
    sew_ok = (inv["sew_ghosts_total"] == 0
              and inv["sew_min_rel_eig"] >= THR["sew_rel"]
              and inv["f_orth_max_dev"] <= THR["f_orth_abs"])
    area_ok = (abs(inv["alpha_local_top"] - 1.0) <= THR["alpha_abs"]
               and inv["subdivision_max_dev_nats"] <= THR["subdivision_nats"])
    kms_exact = (inv["kms_residual_max"] <= THR["kms_residual"]
                 and inv["stationarity_residual_max"] <= THR["stationarity"])
    no_signal = inv["signaling_max"] <= THR["signaling_abs"]
    if inv["scalar_stress_modular_residual_max"] is None:
        scalar_ok = True
    else:
        scalar_ok = inv["scalar_stress_modular_residual_max"] <= THR["scalar_modular_abs"]
    kms_defect_ok = inv["k_bw_by_numeric_rung"][-1] <= THR["k_defect_top_abs"]
    if inv["k_probe_stationary_by_rung"] is not None:
        kms_defect_ok = kms_defect_ok and inv["k_probe_stationary_by_rung"][-1] <= THR["k_defect_top_abs"]
    partial = probe_break and ir_clean and sew_ok and area_ok and kms_exact and no_signal and scalar_ok
    return {
        "PROBE_BREAK": bool(probe_break), "IR_CLEAN": bool(ir_clean), "SEW_OK": bool(sew_ok),
        "AREA_OK": bool(area_ok), "KMS_EXACT": bool(kms_exact), "NO_SIGNAL": bool(no_signal),
        "SCALAR_OK": bool(scalar_ok), "KMS_DEFECT_OK": bool(kms_defect_ok),
        "PARTIAL": bool(partial), "WALL": bool(partial and kms_defect_ok),
    }


def common_ok(common: dict) -> bool:
    if not isinstance(common, dict):
        raise Malformed("common is not a dict")
    b_err = _num(common["baseline_b_abs_err"])
    profile = common["baseline_profile_exact"]
    if not isinstance(profile, bool):
        raise Malformed("baseline_profile_exact must be bool")
    cross = _num(common["paper2_crosscheck_max_abs"])
    validity = _num(common["construction_validity_max_rel"])
    return bool(b_err <= THR["baseline_abs"] and profile
                and cross <= THR["paper2_crosscheck_abs"]
                and validity <= THR["construction_validity_rel"])


def lean_ok(lean: dict) -> bool:
    if not isinstance(lean, dict):
        raise Malformed("lean is not a dict")
    errors, warnings, sorry = _int(lean["errors"]), _int(lean["warnings"]), _int(lean["sorry"])
    total, killed, theorems = _int(lean["mutations_total"]), _int(lean["mutations_killed"]), _int(lean["theorems"])
    return bool(errors == 0 and warnings == 0 and sorry == 0 and theorems > 0
                and total > 0 and killed == total)


def floor_ok(inv: dict, name: str) -> bool:
    rel = THR["floor_rel"]
    ok = inv["theorem_a_identity_residual_max"] <= THR["theorem_a_identity_rel"]
    ok = ok and all(k >= l * (1.0 - rel) for k, l in zip(inv["k_bw_by_numeric_rung"],
                                                       inv["l_rms_bw_by_numeric_rung"]))
    ok = ok and all(v >= THR["ir_floor_value"] * (1.0 - rel) for v in inv["ir_floor_l_rms_by_numeric_rung"])
    if name == "2A":
        for key in ("k_probe_stationary_by_rung", "k_probe_stationary_mirror_by_rung"):
            series = inv[key]
            if series is None:
                return False
            ok = ok and all(v >= THR["mirror_floor_value"]
                            for a, v in zip(AREAS, series) if a >= 256)
    return bool(ok)


def reduce(summary) -> dict:
    """Return {'label', 'labels', 'common', 'nogo', 'flags', 'reason'} for a summary dict."""
    try:
        if not isinstance(summary, dict):
            raise Malformed("summary is not a dict")
        invs = summary["inventions"]
        if not isinstance(invs, dict) or set(invs) != set(INVENTIONS):
            raise Malformed("inventions must be exactly 2A, 2B, 2C")
        clean = {name: _validate_invention(name, invs[name]) for name in INVENTIONS}
        common = common_ok(summary["common"])
        lean = lean_ok(summary["lean"])
    except (Malformed, KeyError, TypeError) as exc:
        return {"label": HOLD, "labels": [HOLD], "common": False, "nogo": False,
                "flags": {}, "reason": f"malformed summary: {exc}"}
    flags = {name: invention_flags(name, clean[name]) for name in INVENTIONS}
    any_wall = any(f["WALL"] for f in flags.values())
    any_partial = any(f["PARTIAL"] for f in flags.values())
    nogo = bool(lean and all(floor_ok(clean[n], n) for n in INVENTIONS) and not any_wall)
    if not common:
        return {"label": HOLD, "labels": [HOLD], "common": False, "nogo": nogo,
                "flags": flags, "reason": "common checks failed"}
    if any_wall:
        return {"label": WALL, "labels": [WALL], "common": True, "nogo": False,
                "flags": flags, "reason": "an invention passed every constructive criterion"}
    labels = []
    if any_partial:
        labels.append(PARTIAL)
    if nogo:
        labels.append(NOGO)
    if not labels:
        labels = [HOLD]
    return {"label": " + ".join(labels), "labels": labels, "common": True, "nogo": nogo,
            "flags": flags, "reason": "rules of design_gate.json applied in label_order"}
