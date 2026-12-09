"""Probe 2 of W47-XEIKONAL: dense exterior grid, resolution rule and regime-boundary one-sided values.

Dense grid (frozen in design_gate.json, probes.P2_dense): b / R_s in 22 values from 1 to 10, sqrt(s) at 25
log-spaced points in [0.01, 10] plus the W46 grid and the regime-boundary neighbours m sqrt(alpha_b) (1 -/+ 1e-7),
on the four W46 rungs. Every point is evaluated by the W46 evaluator (child replay, W46 step and forced-mode rules)
and by the audit rebuild with node doubling (variants w46, repaired = F3, repaired_a = F3a). The W46 primary and
cross-rung grid points are re-evaluated by both evaluators too, so that F2 covers the W46 grids and the dense grid.

Regime boundaries: one-sided W46-evaluator values at alpha = 1 and alpha = 25 (sqrt(s) = m sqrt(alpha_b)(1 -/+ 1e-9))
and at the large-b tail switch b = 9 b_I_max, at every dense b in [R_s, 10 R_s], with the rebuild as cross-check.
Writes results/p2_dense.json.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Any

import numpy as np

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import audit_common as AC  # noqa: E402
import e1_rebuild as E1R  # noqa: E402
import e_model as M  # noqa: E402

DENSE = AC.GATE["probes"]["P2_dense"]
B_OVER_RS = [float(x) for x in DENSE["b_over_Rs"]]
RUNGS_GEV = [float(x) for x in DENSE["rungs_GeV"]]
LOG_SQS = [10.0 ** (-2.0 + 3.0 * k / 24.0) for k in range(25)]
BOUNDARY_ALPHAS = (1.0, 25.0)
JUMP_REL, JUMP_ABS, DROP_ABS = 0.02, 1e-9, 1e-9
VARIANTS = ("w46", "repaired", "repaired_a")


def sqs_list(m_uv: float) -> list[float]:
    xs = set(LOG_SQS) | set(E1R.SQS_GRID)
    for ab in BOUNDARY_ALPHAS:
        sb = m_uv * math.sqrt(ab)
        for f in (1.0 - 1e-7, 1.0 + 1e-7):
            if 0.01 <= sb * f <= 10.0:
                xs.add(sb * f)
    return sorted(xs)


def dense_points() -> list[dict[str, Any]]:
    pts = []
    for m_gev in RUNGS_GEV:
        m_uv = m_gev / M.M_P_GEV
        for sqs in sqs_list(m_uv):
            r_s = M.r_s(sqs)
            for f in B_OVER_RS:
                pts.append({"sweep": "dense", "M_UV_GeV": m_gev, "sqrt_s": sqs, "b": f * r_s, "b_over_Rs": f})
    return pts


def grid_points() -> list[dict[str, Any]]:
    pts = []
    m_p = E1R.PRIMARY_GEV / M.M_P_GEV
    for sqs in E1R.SQS_GRID:
        for b in E1R.b_candidates(sqs, m_p):
            pts.append({"sweep": "primary", "M_UV_GeV": E1R.PRIMARY_GEV, "sqrt_s": sqs, "b": b, "b_over_Rs": b / M.r_s(sqs)})
    for m_gev in E1R.RUNGS_GEV:
        m_uv = m_gev / M.M_P_GEV
        for sqs in E1R.CROSS_SQS:
            for b in E1R.cross_b_points(sqs, m_uv):
                pts.append({"sweep": "cross", "M_UV_GeV": m_gev, "sqrt_s": sqs, "b": b, "b_over_Rs": b / M.r_s(sqs)})
    return pts


def child_metrics(pts: list[dict[str, Any]]) -> list[dict[str, Any]]:
    rows = [{"sqs": p["sqrt_s"], "b": p["b"], "m_uv": p["M_UV_GeV"] / M.M_P_GEV} for p in pts]
    return AC.run_child([{"op": "metrics", "rows": rows}])[0]["values"]


def rebuild_metrics(p: dict[str, Any], variant: str) -> dict[str, Any]:
    r = E1R.metrics_with_error(p["sqrt_s"], p["b"], p["M_UV_GeV"] / M.M_P_GEV, M.Variant(variant), True)
    return {k: r[k] for k in ("mode", "max_sds", "min_im", "min_delay", "max_born", "err")}


def w46_violation(c: dict[str, Any]) -> dict[str, bool]:
    thr = E1R.THR
    return {"unitarity": bool(c["max_sds"] > 1.0 + thr["unitarity_contraction_tol"] or c["min_im"] < thr["im_delta_neg_tol"]),
            "causality": bool(not (c["min_delay"] > thr["cemz_time_delay_min_strict"]))}


def resolved(r: dict[str, Any]) -> dict[str, bool]:
    v = E1R.resolved_violation(r)
    return {"unitarity": bool(v["unitarity"] or v["im_delta"]), "causality": bool(v["causality"])}


# ------------------------------------------------------------------------------------------------ boundaries
def eig_parts(mat: list[list[list[float]]] | np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    a = np.array([[complex(*x) if isinstance(x, list) else complex(x) for x in row] for row in mat])
    re = 0.5 * (a.real + a.real.T)
    im = 0.5 * (a.imag + a.imag.T)
    return np.linalg.eigvalsh(re), np.linalg.eigvalsh(im)


def compare_sides(lo: dict[str, Any], hi: dict[str, Any]) -> dict[str, Any]:
    """lo / hi: {"channels": {ch: [re, im]}, "matrix_3x3": ...} at sqrt(s)(1 - 1e-9) and (1 + 1e-9)."""
    jumps, drops = [], []
    for ch in M.CHANNELS:
        a, b = lo["channels"][ch], hi["channels"][ch]
        for part, x, y in (("re", a[0], b[0]), ("im", a[1], b[1])):
            if abs(x - y) > max(JUMP_REL * max(abs(x), abs(y)), JUMP_ABS):
                jumps.append({"quantity": f"{ch}.{part}", "lower_side": x, "upper_side": y})
        if b[0] - a[0] < -DROP_ABS:
            drops.append({"quantity": f"{ch}.re", "lower_side": a[0], "upper_side": b[0], "drop": a[0] - b[0]})
    re_lo, im_lo = eig_parts(lo["matrix_3x3"])
    re_hi, im_hi = eig_parts(hi["matrix_3x3"])
    for i in range(3):
        for part, x, y in (("re_eig", re_lo[i], re_hi[i]), ("im_eig", im_lo[i], im_hi[i])):
            if abs(x - y) > max(JUMP_REL * max(abs(x), abs(y)), JUMP_ABS):
                jumps.append({"quantity": f"3x3.{part}{i}", "lower_side": float(x), "upper_side": float(y)})
    if re_hi[0] - re_lo[0] < -DROP_ABS:
        drops.append({"quantity": "3x3.re_eig0", "lower_side": float(re_lo[0]), "upper_side": float(re_hi[0]),
                      "drop": float(re_lo[0] - re_hi[0])})
    return {"jumps": jumps, "drops": drops}


def rebuild_side(sqs: float, b: float, m_uv: float, force: str | None = None) -> dict[str, Any]:
    ev = M.evaluate(sqs, b, m_uv, M.Variant("w46"), force_mode=force)
    return {"mode": ev["mode"], "channels": {k: [v.real, v.imag] for k, v in ev["channels"].items()},
            "matrix_3x3": [[[z.real, z.imag] for z in row] for row in ev["matrix_3x3"]]}


def boundaries() -> dict[str, Any]:
    reqs, meta = [], []
    for m_gev in RUNGS_GEV:
        m_uv = m_gev / M.M_P_GEV
        for ab in BOUNDARY_ALPHAS:
            sb = m_uv * math.sqrt(ab)
            if not (0.01 <= sb <= 10.0):
                continue
            for f in B_OVER_RS:
                b = f * M.r_s(sb)
                for side, x in (("lower", sb * (1.0 - 1e-9)), ("upper", sb * (1.0 + 1e-9))):
                    reqs.append({"sqs": x, "b": b, "m_uv": m_uv, "include_3pm": True})
                    meta.append({"kind": f"alpha_{int(ab)}", "M_UV_GeV": m_gev, "b_over_Rs": f, "b": b, "side": side,
                                 "sqrt_s": x, "sqrt_s_boundary": sb})
    # tail switch b = 9 b_I_max inside [R_s, 10 R_s] on the dense sqrt(s) lists
    tail_candidates = []
    for m_gev in RUNGS_GEV:
        m_uv = m_gev / M.M_P_GEV
        for sqs in sqs_list(m_uv):
            alpha = (sqs / m_uv) ** 2
            if alpha < M.ALPHA_SPH:
                continue
            b_sw = 9.0 * M.b_i_max_def(alpha, m_uv * m_uv)
            ratio = b_sw / M.r_s(sqs)
            tail_candidates.append({"M_UV_GeV": m_gev, "sqrt_s": sqs, "b_switch_over_Rs": ratio})
            if 1.0 <= ratio <= 10.0:
                for side, bb in (("lower", b_sw * (1.0 - 1e-9)), ("upper", b_sw * (1.0 + 1e-9))):
                    reqs.append({"sqs": sqs, "b": bb, "m_uv": m_uv, "include_3pm": True})
                    meta.append({"kind": "tail_switch", "M_UV_GeV": m_gev, "b_over_Rs": bb / M.r_s(sqs), "b": bb,
                                 "side": side, "sqrt_s": sqs, "sqrt_s_boundary": sqs})
    vals = AC.run_child([{"op": "points", "rows": reqs}])[0]["values"] if reqs else []
    pairs = []
    for i in range(0, len(meta), 2):
        lo_m, hi_m = meta[i], meta[i + 1]
        lo_v, hi_v = vals[i], vals[i + 1]
        w46_cmp = compare_sides(lo_v, hi_v)
        m_uv = lo_m["M_UV_GeV"] / M.M_P_GEV
        rb_lo = rebuild_side(lo_m["sqrt_s"], lo_m["b"], m_uv)
        rb_hi = rebuild_side(hi_m["sqrt_s"], hi_m["b"], m_uv)
        rb_cmp = compare_sides(rb_lo, rb_hi)
        pairs.append({"kind": lo_m["kind"], "M_UV_GeV": lo_m["M_UV_GeV"], "b_over_Rs": lo_m["b_over_Rs"],
                      "sqrt_s_boundary": lo_m["sqrt_s_boundary"], "w46_modes": [lo_v["mode"], hi_v["mode"]],
                      "rebuild_modes": [rb_lo["mode"], rb_hi["mode"]],
                      "w46_jumps": w46_cmp["jumps"], "w46_drops": w46_cmp["drops"],
                      "rebuild_jumps": len(rb_cmp["jumps"]), "rebuild_drops": len(rb_cmp["drops"]),
                      "hh_pm_lower": lo_v["channels"]["hh_pm"], "hh_pm_upper": hi_v["channels"]["hh_pm"]})
    with_jump = [p for p in pairs if p["w46_jumps"]]
    with_drop = [p for p in pairs if p["w46_drops"]]
    worst_drop = max((d for p in pairs for d in p["w46_drops"]), key=lambda d: d["drop"], default=None)
    return {"pairs": pairs, "n_pairs": len(pairs), "n_pairs_with_jump": len(with_jump),
            "n_pairs_with_re_drop": len(with_drop), "worst_re_drop": worst_drop,
            "tail_switch_candidates": tail_candidates,
            "tail_switch_inside_R_s_10R_s": sum(1 for c in tail_candidates if 1.0 <= c["b_switch_over_Rs"] <= 10.0),
            "min_tail_switch_over_Rs": min((c["b_switch_over_Rs"] for c in tail_candidates), default=None),
            "rebuild_agrees_on_jump_points": all((p["rebuild_jumps"] > 0) == bool(p["w46_jumps"]) for p in pairs),
            "fires": bool(with_jump or with_drop)}


# ------------------------------------------------------------------------------------------------ main sweep
def evaluate_all(pts: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Child (W46 evaluator) values under "w46_eval"; rebuild values under "rb_<variant>" with "res_<variant>"."""
    child = child_metrics(pts)
    out = []
    for p, c in zip(pts, child):
        rec = dict(p)
        rec["w46_eval"] = {k: c[k] for k in ("mode", "max_sds", "min_im", "min_delay", "max_born", "worst_channel_im",
                                             "worst_channel_delay")}
        rec["w46_violation"] = w46_violation(c)
        for v in VARIANTS:
            r = rebuild_metrics(p, v)
            rec[f"rb_{v}"] = r
            rec[f"res_{v}"] = resolved(r)
        out.append(rec)
    return out


def flags(records: list[dict[str, Any]], variant: str, confirm_with_w46: bool) -> dict[str, bool]:
    """E1 outcome flags; a point lowers a flag only on a resolved rebuild violation, confirmed by the W46 evaluator
    when confirm_with_w46 (F2). For the repaired model (F3) the W46 evaluator cannot evaluate the model; the
    resolved-violation lists are returned so that confirmation can be supplied by the patched child replay."""
    def bad(r: dict[str, Any], kind: str) -> bool:
        res = r[f"res_{variant}"][kind]
        return bool(res and (r["w46_violation"][kind] if confirm_with_w46 else True))

    ge2 = [r for r in records if r["b"] >= 2.0 * M.r_s(r["sqrt_s"]) - 1e-15]
    return {"E1_UNITARITY_EXTERIOR_GE_RS": not any(bad(r, "unitarity") for r in records),
            "E1_CAUSALITY_EXTERIOR_GE_RS": not any(bad(r, "causality") for r in records),
            "E1_UNITARITY_OUTER_GE_2RS": not any(bad(r, "unitarity") for r in ge2),
            "E1_CAUSALITY_OUTER_GE_2RS": not any(bad(r, "causality") for r in ge2)}


def key(r: dict[str, Any]) -> dict[str, Any]:
    return {"sweep": r["sweep"], "M_UV_GeV": r["M_UV_GeV"], "sqrt_s": r["sqrt_s"], "b_over_Rs": r["b_over_Rs"]}


def summarize(records: list[dict[str, Any]]) -> dict[str, Any]:
    one_sided, confirmed = [], []
    res_lists: dict[str, list[dict[str, Any]]] = {v: [] for v in VARIANTS}
    for r in records:
        for kind in ("unitarity", "causality"):
            a, b = r["w46_violation"][kind], r["res_w46"][kind]
            if a != b:
                one_sided.append({**key(r), "kind": kind, "w46_evaluator_violation": a, "rebuild_resolved_violation": b,
                                  "w46_eval": r["w46_eval"], "rb_w46": r["rb_w46"]})
            if a and b:
                confirmed.append({**key(r), "kind": kind})
            for v in VARIANTS:
                if r[f"res_{v}"][kind]:
                    res_lists[v].append({**key(r), "kind": kind, "metrics": r[f"rb_{v}"]})
    dev = {"max_sds_abs": 0.0, "min_im_abs": 0.0, "min_delay_rel": 0.0, "mode_mismatch": 0}
    for r in records:
        a, b = r["w46_eval"], r["rb_w46"]
        dev["max_sds_abs"] = max(dev["max_sds_abs"], abs(a["max_sds"] - b["max_sds"]))
        dev["min_im_abs"] = max(dev["min_im_abs"], abs(a["min_im"] - b["min_im"]))
        dev["min_delay_rel"] = max(dev["min_delay_rel"], AC.rel_dev(a["min_delay"], b["min_delay"]))
    ext = {"w46_evaluator": {"max_sds": max(r["w46_eval"]["max_sds"] for r in records),
                             "min_im": min(r["w46_eval"]["min_im"] for r in records),
                             "min_delay": min(r["w46_eval"]["min_delay"] for r in records)}}
    for v in VARIANTS:
        ext[f"rebuild_{v}"] = {"max_sds": max(r[f"rb_{v}"]["max_sds"] for r in records),
                               "min_im": min(r[f"rb_{v}"]["min_im"] for r in records),
                               "min_delay": min(r[f"rb_{v}"]["min_delay"] for r in records)}
    return {"one_sided": one_sided, "confirmed": confirmed, "resolved_by_variant": res_lists,
            "evaluator_agreement": dev, "extrema": ext}


def compact(records: list[dict[str, Any]]) -> list[dict[str, Any]]:
    out = []
    for r in records:
        row = {**key(r), "b": r["b"], "w46_eval": r["w46_eval"], "w46_violation": r["w46_violation"]}
        for v in VARIANTS:
            row[f"rb_{v}"] = r[f"rb_{v}"]
            row[f"res_{v}"] = r[f"res_{v}"]
        out.append(row)
    return out


def run() -> dict[str, Any]:
    pts = grid_points() + dense_points()
    recs = evaluate_all(pts)
    summ = summarize(recs)
    bnd = boundaries()
    return {
        "schema_version": "w47_xeikonal_p2_dense_v1",
        "n_points": len(recs), "n_grid_points": sum(1 for r in recs if r["sweep"] != "dense"),
        "n_dense_points": sum(1 for r in recs if r["sweep"] == "dense"),
        "F2_flags": flags(recs, "w46", True),
        "F2_flags_rebuild_only": flags(recs, "w46", False),
        "F3_flags_rebuild_resolved": flags(recs, "repaired", False),
        "F3a_flags_rebuild_resolved": flags(recs, "repaired_a", False),
        "summary": summ,
        "A_evaluator_dense_artifact": bool(summ["one_sided"]),
        "boundaries": bnd,
        "A_regime_boundary_discontinuity": bnd["fires"],
        "records": compact(recs),
    }


def main() -> int:
    doc = run()
    AC.write_json(AC.RESULTS / "p2_dense.json", doc)
    s = doc["summary"]
    print(AC.dumps_strict({"n": [doc["n_points"], doc["n_grid_points"], doc["n_dense_points"]], "F2": doc["F2_flags"],
                           "F3": doc["F3_flags_rebuild_resolved"], "F3a": doc["F3a_flags_rebuild_resolved"],
                           "one_sided": len(s["one_sided"]), "confirmed": len(s["confirmed"]),
                           "resolved": {k: len(v) for k, v in s["resolved_by_variant"].items()},
                           "agree": s["evaluator_agreement"], "ext": s["extrema"],
                           "bnd": {k: v for k, v in doc["boundaries"].items() if k not in ("pairs", "tail_switch_candidates")}}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
