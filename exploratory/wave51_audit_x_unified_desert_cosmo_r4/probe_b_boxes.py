"""Probe B (boxes): analyse the harvested Spark re-integration payload into pre-registered keys.

Inputs (read only): results/spark_payload_boxes.json.zlib.hex and
results/spark_payload_controls.json.zlib.hex (this lane's Spark payloads, harvested and stored by
spark/harvest.py, decoded with its load_stored), and the audited lane's archived
results/spark_boxes.json, results/spark_controls.json, results/evidence.json, design_gate.json and
parameters.json (the stated card and gate constants).

Outputs: results/parts/b_boxes.json (measurements + diagnostics) and
results/parts/subs_F1_boxes.json (repair-set F1 substitutions).  --smoke writes to --out-dir and
accepts an incomplete row set.

Independent (lane) quantities: the angular certificate bounds (angular.py), the backward SM run
(sm_backward.py), the threshold-sequence and handoff checks, the re-evaluation of the box criteria
and the species ceiling.  Audited (object under test) quantities: M_U, M_D, M_Q, alpha_U and the
inverse-alpha residual come from the audited flow solve re-run on Spark; the m_t boundary values of
the backward run come from the audited matching.
"""
from __future__ import annotations

import argparse
import base64
from fractions import Fraction
from itertools import product
import json
import math
from pathlib import Path

import numpy as np

LANE = Path(__file__).resolve().parent
REPO = LANE.parents[1]
R4 = REPO / "exploratory" / "wave51_unified_desert_cosmo_r4"
BASELINE = "13da79c2f7c572b31acecbc4225a4e1188e9d71d"
PRODUCER = "probe_b_boxes.py"
BACKWARD_RECORD_QUOTED = 0.126174  # six-figure display of the audited record (diagnostics only)
INVARIANT_TOL = 1e-5  # relative tolerance on the D / Q Yukawa-trace jump (hypot rounding alone ~3e-6)
KEYS = (
    "I_box_rows_2sigma", "I_box_rows_3sigma", "I_degenerate_rows", "I_knots_certified_min_per_row",
    "B_threshold_sequence_errors", "B_threshold_handoff_errors", "B_boxes_pass_2sigma",
    "B_boxes_pass_3sigma", "B_angular_min_lower_bound", "B_angular_R4_lb_above_ub_count",
    "B_boxes_max_rel_err_M_U", "B_backward_sm_min_lambda_H", "B_backward_sm_rel_err",
    "B_degenerate_pass_count",
)
FLAG = {"S": 0, "D": 1, "Q": 2, "PQ": 3, "PHI1": 4, "PHI2": 5}
FLAG_VALUE = {"S": True, "D": 2, "Q": 2, "PQ": True, "PHI1": True, "PHI2": True}
OWN = {
    "S": {"lH", "lHS", "lS"},
    "D": {"d11", "d12"},
    "Q": {"yQ"},
    "PQ": {"yPQ", "lPQ"},
    "PHI1": {"yu1_r", "yu1_i", "yn1_r", "yn1_i", "lP1"},
    "PHI2": {"yu2_r", "yu2_i", "yn2_r", "yn2_i", "lP2"},
    "CHECKPOINT": set(),
}
OWN_LITERAL = dict(OWN, D={"d12"})  # earlier literal reading: d11 (= yb) not owned by the D event
SPEC_SOURCES = {
    "S": "report.md card (lambda_S, delta_lambda_H^tree = 0.05, delta_lambda_H^1-loop = +6.399e-5 central) "
         "and tensor_rge.singlet_threshold_matching docstring (v_S, kappa_H): lambda_HS = sqrt(4 lambda_S "
         "delta_ref), lambda_S = card, lambda_H jumps by kappa_H^2/(2 M_S^2) plus a small 1-loop remainder; "
         "activates S only",
    "PHI1": "report.md card: y_uPhi[0] = 1.5e-3 (charm), y_nuPhi[0] = 1e-4, lambda_Phi1 = 0.05; activates Phi1 only",
    "PHI2": "report.md card: y_uPhi[1] = 0.1, |y_nuPhi[1]| = 0.1 with the single CP phase sin(delta) = 0.468946, "
            "lambda_Phi2 = 0.05; activates Phi2 only",
    "PQ": "report.md card: lambda_PQ = 0.1, PQ_A D mass M_D = y_PQ f_a / sqrt2; activates PQ only",
    "D": "two Dirac D with q_L couplings y_mix each to D_1R and D_2R (audited decay.py lines 18-21), encoded "
         "in the rotated_VL_Yukawas basis (tensor_rge docstring): D_2R folded into b_R (d11), D_1R explicit "
         "(d12). Consistent iff only d11 and d12 change and (d11_after^2 - d11_before^2) + d12_after^2 = "
         "2 y_mix^2 to 1e-5 relative (exact rationals from the float values); activates the two D only",
    "Q": "two Dirac Q in the rotated basis: consistent iff only yQ changes and yQ^2 = 2 y_mix^2 to 1e-5 "
         "relative (exact rationals from the float values); activates the two Q only",
    "CHECKPOINT": "flow.solve checkpoint at 1e17 GeV: no coupling or phase change",
}


def _dec(s: str, dtype: str) -> np.ndarray:
    return np.frombuffer(base64.b64decode(s), dtype=dtype)


def _load(path: Path):
    return json.loads(path.read_text())


def _harvest_module():
    import importlib.util
    spec = importlib.util.spec_from_file_location("lane_spark_harvest_boxes", LANE / "spark" / "harvest.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def load_payload(payload_dir: Path, name: str, smoke: bool):
    """A harvested payload from its stored hex(zlib) form; a smoke directory may hold plain JSON."""
    harvest = _harvest_module()
    stored = payload_dir / harvest.stored_name(name)
    if stored.is_file():
        return harvest.load_stored(stored)[0]
    if smoke and (payload_dir / name).is_file():
        return _load(payload_dir / name)
    raise FileNotFoundError(f"missing stored Spark payload {stored.name}")


def _rel(a: float, b: float) -> float:
    return abs(a / b - 1.0) if b != 0.0 else abs(a - b)


def card() -> dict:
    return _load(R4 / "parameters.json")


def species_ceiling() -> float:
    gate = _load(R4 / "design_gate.json")
    anchors = gate["Lambda_sp_anchors"]
    return min(float(anchors["W48"]), float(anchors["W49_CINF"])) * math.sqrt(float(anchors["base_W"]) / float(gate["W"]))


# ---------------------------------------------------------------------------
# threshold sequence and handoff
# ---------------------------------------------------------------------------
def expected_steps(row: dict, P: dict) -> list[list[tuple[str, float]]]:
    """Thresholds of the row sorted by mass; equal masses form one simultaneous step."""
    m_phi1 = float(P["M_Phi1"]) if row["m_phi1"] is None else float(row["m_phi1"])
    m_phi2 = float(P["M_Phi2"]) if row["m_phi2"] is None else float(row["m_phi2"])
    r4 = row["r4_row"]
    masses = {"S": float(P["M_S"]), "D": float(r4["M_D"]), "Q": float(r4["M_Q"]), "PHI1": m_phi1,
              "PHI2": m_phi2, "PQ": math.sqrt(2.0 * float(P["lambda_PQ"])) * float(P["f_a"])}
    t_end = float(row["flow_end_t"])
    items = sorted(((math.log(m), k) for k, m in masses.items() if math.log(m) < t_end + 1e-9))
    steps: list[list[tuple[str, float]]] = []
    for t, k in items:
        if steps and abs(t - steps[-1][0][1]) <= 1e-12 * max(1.0, abs(t)):
            steps[-1].append((k, t))
        else:
            steps.append([(k, t)])
    return steps


def sequence_check(row: dict, P: dict, t_mt: float, t_mp: float) -> list[str]:
    errs: list[str] = []
    if "error" in row or row.get("r4_row", {}).get("M_D") is None:
        return ["re-integration failed or unification root missing"]
    if not row["perturbative"] or abs(row["flow_end_t"] - t_mp) > 1e-9:
        errs.append("trajectory does not reach M_P")
    segs = row["segments"]
    if abs(segs[0]["t0"] - t_mt) > 1e-9:
        errs.append("trajectory does not start at m_t")
    for a, b in zip(segs, segs[1:]):
        if abs(a["t1"] - b["t0"]) > 1e-9:
            errs.append("gap between segments")
    realised = []
    for s in segs:
        ph = tuple(s["ph"])
        if not realised or realised[-1] != ph:
            realised.append(ph)
    steps = expected_steps(row, P)
    ph = [False, 0, 0, False, False, False]
    expected = [tuple(ph)]
    for step in steps:
        for k, _t in step:
            ph[FLAG[k]] = FLAG_VALUE[k]
        expected.append(tuple(ph))
    if realised != expected:
        errs.append(f"phase sequence {realised} != expected {expected}")
    ev = [e for e in row["events"] if e["kind"] != "CHECKPOINT"]
    kinds = [e["kind"] for e in ev]
    exp_kinds = [k for step in steps for k, _t in step]
    if sorted(kinds) != sorted(exp_kinds) or len(set(kinds)) != len(kinds):
        errs.append(f"omitted or duplicated transitions: {kinds} vs {exp_kinds}")
    else:
        pos = {k: i for i, k in enumerate(kinds)}
        order_ok = all(pos[a[0]] < pos[b[0]] for i, sa in enumerate(steps) for sb in steps[i + 1:]
                       for a in sa for b in sb)
        if not order_ok:
            errs.append(f"transition order {kinds} differs from sorted masses")
        want_t = {k: t for step in steps for k, t in step}
        for e in ev:
            if e["t"] is None or abs(e["t"] - want_t[e["kind"]]) > 1e-9 * max(1.0, abs(want_t[e["kind"]])):
                errs.append(f"{e['kind']} applied at t={e['t']} instead of {want_t[e['kind']]}")
    return errs


def trace_jump_rel_err(e: dict, P: dict) -> float | None:
    """Relative error of the D / Q event's Yukawa-trace jump against 2 y_mix^2 (exact rationals)."""
    ch = e["changed"]
    target = 2 * Fraction(float(P["y_mix"])) ** 2
    if e["kind"] == "D":
        if "d12" not in ch or not all(math.isfinite(float(v)) for pair in ch.values() for v in pair):
            return None
        jump = Fraction(float(ch["d12"][1])) ** 2
        if "d11" in ch:
            jump += Fraction(float(ch["d11"][1])) ** 2 - Fraction(float(ch["d11"][0])) ** 2
    elif e["kind"] == "Q":
        if "yQ" not in ch or not math.isfinite(float(ch["yQ"][1])):
            return None
        jump = Fraction(float(ch["yQ"][1])) ** 2
    else:
        return None
    return float(abs(jump / target - 1))


def handoff_check(e: dict, row: dict, P: dict, *, literal: bool = False) -> tuple[list[str], list[str]]:
    """Return (counted violations, report-only notes) for one applied threshold event.

    literal=False is the audited rotated-basis specification for D and Q (trace jump 2 y_mix^2);
    literal=True is the earlier reading (D owns only d12 and must set d12 = y_mix), kept for diagnostics.
    """
    bad: list[str] = []
    notes: list[str] = []
    kind = e["kind"]
    ch = e["changed"]
    before, after = e["ph_before"], e["ph_after"]
    if kind == "CHECKPOINT":
        if ch or before != after:
            bad.append("checkpoint changed state or phase")
        return bad, notes
    if kind not in FLAG:
        return [f"unknown threshold {kind}"], notes
    i = FLAG[kind]
    exp_after = list(before)
    exp_after[i] = FLAG_VALUE[kind]
    if before[i] == FLAG_VALUE[kind]:
        bad.append(f"{kind} flag already active before the event (re-activation)")
    if list(after) != exp_after:
        bad.append(f"phase flags after {kind}: {after} != {exp_after}")
    foreign = sorted(set(ch) - (OWN_LITERAL if literal else OWN)[kind])
    if foreign:
        bad.append(f"{kind} event resets couplings of other fields: {foreign}")

    def val(name: str) -> float:
        return float(ch[name][1]) if name in ch else float("nan")

    def need(name: str, target: float, tol: float = 1e-12) -> None:
        v = val(name)
        if not (math.isfinite(v) and abs(v - target) <= tol * max(abs(target), 1e-300)):
            bad.append(f"{kind}: {name} = {v} != spec {target}")

    if kind == "S":
        lS, dref = float(P["lambda_S"]), float(P["delta_lambda_H_reference"])
        mS, mu3, muHS = float(P["M_S"]), float(P["mu_3"]), float(P["mu_HS"])
        lhs = math.sqrt(4.0 * lS * dref)
        need("lHS", lhs)
        need("lS", lS)
        v_s = (-mu3 / 2.0 - math.sqrt((mu3 / 2.0) ** 2 + 8.0 * lS * mS ** 2)) / (4.0 * lS)
        kap = lhs * v_s + muHS
        tree = kap * kap / (2.0 * mS * mS)
        if "lH" not in ch:
            bad.append("S: lambda_H not matched")
        else:
            rem = ch["lH"][1] - ch["lH"][0] - tree
            if abs(tree / dref - 1.0) > 1e-9:
                bad.append(f"S: tree jump {tree} != delta_ref {dref}")
            if not (0.0 < rem < 1e-3):
                bad.append(f"S: 1-loop remainder {rem} outside (0, 1e-3)")
            notes.append(f"S 1-loop remainder {rem:.6e}")
    elif kind == "PHI1":
        need("yu1_r", float(P["y_u_Phi"][0]))
        need("yn1_r", float(P["y_nu_Phi"][0]))
        need("lP1", float(P["lambda_Phi_init"][0]))
    elif kind == "PHI2":
        need("yu2_r", float(P["y_u_Phi"][1]))
        need("lP2", float(P["lambda_Phi_init"][1]))
        mod = math.hypot(val("yn2_r"), val("yn2_i"))
        if not abs(mod - float(P["y_nu_Phi"][1])) <= 1e-12 * float(P["y_nu_Phi"][1]):
            bad.append(f"PHI2: |y_nu2| = {mod}")
        elif not abs(val("yn2_i") / mod - float(P["cp_phase_sin_delta_seed"])) <= 1e-12:
            bad.append("PHI2: CP phase differs from the single canonical sin(delta)")
    elif kind == "PQ":
        need("lPQ", float(P["lambda_PQ"]))
        need("yPQ", math.sqrt(2.0) * float(row["r4_row"]["M_D"]) / float(P["f_a"]), 1e-9)
    elif kind in ("D", "Q") and literal:
        if kind == "D":
            need("d12", float(P["y_mix"]))
        else:
            v = val("yQ")
            ym = float(P["y_mix"])
            if not (math.isfinite(v) and (abs(v - ym) <= 1e-12 * ym or abs(v - math.sqrt(2.0) * ym) <= 1e-12 * ym)):
                bad.append(f"Q: yQ = {v} matches neither y_mix nor sqrt2 y_mix")
    elif kind in ("D", "Q"):
        rel = trace_jump_rel_err(e, P)
        if rel is None or not rel <= INVARIANT_TOL:
            bad.append(f"{kind}: Yukawa-trace jump differs from 2 y_mix^2 (rel err {rel})")
        else:
            notes.append(f"{kind}: trace jump rel err {rel:.3e}")
    return bad, notes


# ---------------------------------------------------------------------------
# box criteria (lane re-evaluation with the lane certificate)
# ---------------------------------------------------------------------------
def box_pass(row: dict, ceiling: float, floor: float, r_qd: float, gate: dict) -> tuple[bool, list[str]]:
    why: list[str] = []
    if "error" in row:
        return False, ["re-integration error"]
    r4 = row["r4_row"]
    need = ("M_U", "M_D", "M_Q", "inverse_alpha_residual")
    if any(not isinstance(r4.get(k), (int, float)) for k in need):
        return False, ["missing unification output"]
    if not row["perturbative"]:
        why.append("non-perturbative flow")
    if not floor < r4["M_U"] < ceiling:
        why.append("M_U outside (floor, species ceiling)")
    if not (r4["M_D"] > 0 and r4["M_Q"] > 0 and abs(r4["M_Q"] / r4["M_D"] / r_qd - 1.0) <= 1e-9):
        why.append("M_Q/M_D != r_QD")
    md = row["lane_min_diag"]
    if any(v is None or not v > 0.0 for v in md.values()):
        why.append("a diagonal quartic is not positive")
    c = row["cert"]
    if not c["min_lb"] > 0.0:
        why.append("lane angular lower bound not positive")
    if c["lb_gt_ub_knots"] != 0 or c["min_lb"] > c["min_ub"]:
        why.append("lane certificate inconsistent (lb > ub)")
    if not 0.0 <= row["lane_max_alpha"] < float(gate["alpha_limit"]):
        why.append("alpha limit")
    if not 0.0 <= row["lane_max_yukawa_squared"] < float(gate["perturbative_limit"]):
        why.append("Yukawa perturbativity")
    if not 0.0 <= row["lane_max_abs_lambda"] < float(gate["perturbative_limit"]):
        why.append("quartic perturbativity")
    if not 0.0 <= r4["inverse_alpha_residual"] <= float(gate["inv_alpha_residual_max"]):
        why.append("unification residual")
    return not why, why


def knot_arrays(row: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    k = row["knots"]
    return _dec(k["t_f8"], "<f8"), _dec(k["lb_f8"], "<f8"), _dec(k["ub_f8"], "<f8")


# ---------------------------------------------------------------------------
def analyse(payload_dir: Path, smoke: bool = False) -> tuple[dict, dict]:
    P = card()
    gate = _load(R4 / "design_gate.json")
    boxes = load_payload(payload_dir, "spark_payload_boxes.json", smoke)["rows"]
    ctl = load_payload(payload_dir, "spark_payload_controls.json", smoke)["rows"]
    arch_boxes = _load(R4 / "results" / "spark_boxes.json")
    arch_ctl = _load(R4 / "results" / "spark_controls.json")
    evidence = _load(R4 / "results" / "evidence.json")
    floor = float(gate["MU_floor_GeV"])
    ceiling = species_ceiling()
    r_qd = float(P["r_QD"])
    t_mp = math.log(float(gate["MP_GeV"]))

    central = [r for r in boxes if r["kind"] == "central"]
    box = {tuple(r["offsets"]): r for r in boxes if r["kind"] == "box"}
    deg = {tuple(r["offsets"]): r for r in ctl if r["kind"] == "degenerate"}
    thermal = [r for r in ctl if r["kind"] == "thermal"]
    off2 = set(product(range(-2, 3), repeat=3))
    off3 = set(product(range(-3, 4), repeat=3))
    offd = set(product((-3, 0, 3), repeat=3))

    def ok(r: dict) -> bool:
        return "error" not in r and "cert" in r and r.get("knots", {}).get("n", 0) > 0

    meas: dict = {}
    diag: dict = {"mode": "smoke" if smoke else "spark", "payload_dir_name": payload_dir.name}
    meas["I_box_rows_2sigma"] = sum(1 for o in off2 if o in box and ok(box[o]))
    meas["I_box_rows_3sigma"] = sum(1 for o in off3 if o in box and ok(box[o]))
    meas["I_degenerate_rows"] = sum(1 for o in offd if o in deg and ok(deg[o]))
    all_rows = central + list(box.values()) + list(deg.values()) + thermal
    cert_counts = []
    for r in all_rows:
        if ok(r):
            _t, lb, ub = knot_arrays(r)
            cert_counts.append(int(np.sum(np.isfinite(lb) & np.isfinite(ub))))
        else:
            cert_counts.append(0)
    meas["I_knots_certified_min_per_row"] = int(min(cert_counts)) if cert_counts else 0
    diag["knots_per_row_min_max"] = [int(min(cert_counts)), int(max(cert_counts))] if cert_counts else []
    diag["rows_present"] = {"central": len(central), "box": len(box), "degenerate": len(deg),
                            "thermal": len(thermal)}

    # threshold sequence and handoff over central + 343 box rows + 27 degenerate rows
    seq_set = [("central", r) for r in central] + [("box", box[o]) for o in sorted(box)] \
        + [("degenerate", deg[o]) for o in sorted(deg)]
    seq_err_rows = []
    hand_bad = []
    hand_notes: dict[str, int] = {}
    by_kind: dict[str, int] = {}
    literal_bad = 0
    literal_by_kind: dict[str, int] = {}
    jump_err = {"D": 0.0, "Q": 0.0}
    md_lt_mphi1 = []
    swap_rows = []
    s_missing = []
    for tag, r in seq_set:
        t_mt = r["segments"][0]["t0"] if "segments" in r else float("nan")
        mt_expected = None
        if tag in ("central", "box") and "backward_sm" in r:
            mt_expected = math.log(r["backward_sm"]["scale_max_GeV"])
        errs = sequence_check(r, P, mt_expected if mt_expected is not None else t_mt, t_mp)
        if errs:
            seq_err_rows.append({"label": r["label"], "errors": errs[:4]})
        if "events" not in r:
            continue
        if not any(e["kind"] == "S" for e in r["events"]):
            s_missing.append(r["label"])
        m_phi1 = float(P["M_Phi1"]) if r["m_phi1"] is None else float(r["m_phi1"])
        lt = r["r4_row"].get("M_D") is not None and r["r4_row"]["M_D"] < m_phi1
        if lt:
            md_lt_mphi1.append(r["label"])
        row_swap = False
        for e in r["events"]:
            bad, notes = handoff_check(e, r, P)
            if handoff_check(e, r, P, literal=True)[0]:
                literal_bad += 1
                literal_by_kind[e["kind"]] = literal_by_kind.get(e["kind"], 0) + 1
            if e["kind"] in jump_err:
                rel = trace_jump_rel_err(e, P)
                jump_err[e["kind"]] = max(jump_err[e["kind"]], float("inf") if rel is None else rel)
            for n in notes:
                key = n.split(":")[0] if ":" in n else " ".join(n.split()[:3])
                hand_notes[key] = hand_notes.get(key, 0) + 1
            if bad:
                hand_bad.append({"label": r["label"], "kind": e["kind"], "violations": bad})
                by_kind[e["kind"]] = by_kind.get(e["kind"], 0) + 1
                if e["kind"] in ("D", "PHI1") and any(
                        ("PHI1" in b and ("d1" in b or "yQ" in b)) or ("D event" in b and ("yu1" in b or "yn1" in b or "lP1" in b))
                        for b in bad):
                    row_swap = True
        if lt and row_swap:
            swap_rows.append(r["label"])
    meas["B_threshold_sequence_errors"] = len(seq_err_rows)
    meas["B_threshold_handoff_errors"] = len(hand_bad)
    diag["sequence"] = {
        "rows_checked": len(seq_set), "rows_with_errors": seq_err_rows[:20],
        "rows_missing_S_event": s_missing,
        "reading": "realised phase list (segments, consecutive duplicates collapsed) and applied event kinds "
                   "(base S event + final flow events, checkpoint excluded) versus the sequence implied by "
                   "sorting M_S, M_D, M_Q, M_Phi1, M_PQ_radial, M_Phi2 of the row (equal masses = one step); "
                   "event scales within 1e-9; trajectory m_t .. M_P without gaps. M_sub_S = 5e7 GeV is an EFT "
                   "matching rung (design_gate rungs), not an RGE threshold, so it is not part of the sequence.",
    }
    diag["handoff"] = {
        "events_checked": sum(len(r.get("events", [])) for _t, r in seq_set),
        "violating_events_by_kind": by_kind,
        "violating_events_sample": hand_bad[:12],
        "max_trace_jump_rel_err": jump_err,
        "literal_change_count": literal_bad,
        "literal_change_count_by_kind": literal_by_kind,
        "literal_change_note": "earlier literal reading (D owns only d12, so the d11 update counts as a "
                               "wrong-field reset); superseded because the two-D content (decay.py 18-21) in "
                               "the rotated basis makes the d11 update the specified matching",
        "report_only_notes": hand_notes,
        "rows_with_M_D_below_M_Phi1": len(md_lt_mphi1),
        "rows_with_M_D_below_M_Phi1_and_D_PHI1_swap": swap_rows,
        "specification_checked": SPEC_SOURCES,
        "own_field_couplings": {k: sorted(v) for k, v in OWN.items()},
        "reading": "an event is counted once if any of: its phase flags change other than activating its own "
                   "field; it changes a coupling outside its own field's set (wrong-field reset); or a stated "
                   "card value is not reproduced (D and Q: the rotated-basis Yukawa-trace jump 2 y_mix^2, see "
                   "specification_checked).",
    }

    # box criteria and angular bounds
    pass_rows = {o: box_pass(box[o], ceiling, floor, r_qd, gate) for o in box}
    meas["B_boxes_pass_2sigma"] = sum(1 for o in off2 if o in pass_rows and pass_rows[o][0])
    meas["B_boxes_pass_3sigma"] = sum(1 for o in off3 if o in pass_rows and pass_rows[o][0])
    diag["box_fail_reasons"] = {"%d:%d:%d" % o: v[1] for o, v in pass_rows.items() if not v[0]}
    lbs = [box[o]["cert"]["min_lb"] for o in off3 if o in box and ok(box[o])]
    bws = [box[o]["backward_sm"]["min_knot_lb"] for o in off3 if o in box and "backward_sm" in box[o]]
    meas["B_angular_min_lower_bound"] = float(min(lbs + bws)) if (lbs or bws) else 0.0
    diag["angular"] = {
        "min_lb_trajectory_rows": float(min(lbs)) if lbs else None,
        "min_lb_backward_sm": float(min(bws)) if bws else None,
        "max_ub_minus_lb_at_row_minimum": float(max(box[o]["cert"]["min_ub"] - box[o]["cert"]["min_lb"]
                                                    for o in box if ok(box[o]))) if box else None,
        "lb_gt_ub_knots_total": int(sum(r["cert"]["lb_gt_ub_knots"] for r in all_rows if ok(r))),
        "r4_knot_lb_gt_lane_ub_strict_total": int(sum(r["cert"]["r4_knot_lb_gt_lane_ub"] for r in all_rows if ok(r))),
        "r4_knot_lb_gt_lane_ub_rel1e12_total": int(sum(r["cert"]["r4_knot_lb_gt_lane_ub_rel1e12"] for r in all_rows if ok(r))),
        "r4_knot_max_rel_excess_over_lane_ub": float(max(r["cert"]["r4_knot_max_rel_excess_over_lane_ub"]
                                                         for r in all_rows if ok(r))) if all_rows else None,
        "argmin_row": None,
    }
    if lbs:
        o_min = min((o for o in off3 if o in box and ok(box[o])), key=lambda o: box[o]["cert"]["min_lb"])
        a = box[o_min]["cert"]["argmin_lb"]
        diag["angular"]["argmin_row"] = {"offsets": list(o_min), "mu_GeV": math.exp(a["t"]), "face": a["face"],
                                         "active": a["active"], "lb": a["lb"], "ub": a["ub"]}

    # audited row LB versus lane row UB (archived audited values)
    arch3 = {tuple(r["offsets"]): r for r in arch_boxes["3"]}
    arch_deg = {tuple(r["offsets"]): r for r in arch_ctl["degenerate_rQD1_cube"]}
    arch_th = {float(r["M_Phi1_GeV"]): r for r in arch_ctl["thermal_MPhi1_scan"]}
    above = []
    compared = 0
    pairs = [(f"box:{o}", arch3.get(o), box.get(o)) for o in off3] \
        + [(f"deg:{o}", arch_deg.get(o), deg.get(o)) for o in offd] \
        + [(f"thermal:{r['m_phi1']}", arch_th.get(float(r["m_phi1"])), r) for r in thermal]
    cp = evidence["rge"].get("central_point", {})
    if central and isinstance(cp.get("min_unit_sphere_V4_lower_bound"), (int, float)):
        pairs.append(("central", cp, central[0]))
    for lab, a_row, l_row in pairs:
        if a_row is None or l_row is None or not ok(l_row):
            continue
        compared += 1
        if a_row["min_unit_sphere_V4_lower_bound"] > l_row["cert"]["min_ub"]:
            above.append(lab)
    meas["B_angular_R4_lb_above_ub_count"] = len(above)
    diag["angular"]["R4_row_lb_vs_lane_row_ub"] = {"rows_compared": compared, "rows_above": above}

    # M_U agreement with the audited archive
    errs = [_rel(box[o]["r4_row"]["M_U"], arch3[o]["M_U"]) for o in off3
            if o in box and o in arch3 and isinstance(box[o].get("r4_row", {}).get("M_U"), (int, float))]
    meas["B_boxes_max_rel_err_M_U"] = float(max(errs)) if errs else 1.0
    derr = [_rel(deg[o]["r4_row"]["M_U"], arch_deg[o]["M_U"]) for o in offd
            if o in deg and o in arch_deg and isinstance(deg[o].get("r4_row", {}).get("M_U"), (int, float))]
    if central and isinstance(central[0].get("r4_row", {}).get("M_U"), (int, float)):
        c4 = central[0]["r4_row"]
        g0 = next((a for a in arch3.values() if a["offsets"] == [0, 0, 0]), None)
        diag["central_vs_archive"] = {
            "rel_err_M_U_vs_grid_origin_row": _rel(c4["M_U"], g0["M_U"]) if g0 else None,
            "rel_err_M_D_vs_grid_origin_row": _rel(c4["M_D"], g0["M_D"]) if g0 else None,
            "rel_err_M_U_vs_evidence_central_point": _rel(c4["M_U"], cp["M_U"]) if "M_U" in cp else None,
            "rel_err_M_D_vs_evidence_central_point": _rel(c4["M_D"], cp["M_D"]) if "M_D" in cp else None,
        }
    diag["M_U_rel_err"] = {"box_rows_compared": len(errs), "degenerate_max": float(max(derr)) if derr else None,
                           "box_max_rel_err_M_D": float(max((_rel(box[o]["r4_row"]["M_D"], arch3[o]["M_D"])
                                                             for o in off3 if o in box and o in arch3
                                                             and "r4_row" in box[o]), default=0.0))}

    # backward SM extension
    bmins = [box[o]["backward_sm"]["min_lambda_H"] for o in off3 if o in box and "backward_sm" in box[o]]
    meas["B_backward_sm_min_lambda_H"] = float(min(bmins)) if bmins else 0.0
    c_bw = None
    if central and "backward_sm" in central[0]:
        c_bw = central[0]["backward_sm"]
    elif (0, 0, 0) in box and "backward_sm" in box[(0, 0, 0)]:
        c_bw = box[(0, 0, 0)]["backward_sm"]
    rec = evidence["rge"]["backward_sm_mz_extension"]
    if c_bw is not None:
        meas["B_backward_sm_rel_err"] = abs(c_bw["min_lambda_H"] / rec["min_lambda_H_MZ_to_mt"] - 1.0)
        diag["backward_sm"] = {
            "central_min_lambda_H": c_bw["min_lambda_H"], "central_argmin_mu_GeV": c_bw["argmin_mu_GeV"],
            "central_lambda_H_at_MZ": c_bw["lambda_H_at_MZ"],
            "audited_record_min_lambda_H": rec["min_lambda_H_MZ_to_mt"],
            "audited_record_lambda_H_at_MZ": rec["lambda_H_at_MZ"],
            "rel_err_vs_six_figure_display_0p126174": abs(c_bw["min_lambda_H"] / BACKWARD_RECORD_QUOTED - 1.0),
            "rel_err_lambda_H_at_MZ_vs_record": abs(c_bw["lambda_H_at_MZ"] / rec["lambda_H_at_MZ"] - 1.0),
            "rel_err_g_at_MZ_vs_record": max(abs(c_bw[f"g{i}_at_MZ"] / rec[f"g{i}_at_MZ"] - 1.0) for i in (1, 2, 3)),
            "reading": "B_backward_sm_rel_err = |central min / record - 1| with the full-precision audited "
                       "record rge.backward_sm_mz_extension.min_lambda_H_MZ_to_mt (results/evidence.json), of "
                       "which 0.126174 is the six-figure display; the comparison with 0.126174 is kept here",
            "offsets_compared": len(bmins),
        }
    else:
        meas["B_backward_sm_rel_err"] = 1.0
    meas["B_degenerate_pass_count"] = sum(
        1 for o in offd if o in deg and isinstance(deg[o].get("r4_row", {}).get("M_U"), (int, float))
        and floor < deg[o]["r4_row"]["M_U"] < ceiling)
    diag["degenerate_M_U_range"] = [
        float(min(deg[o]["r4_row"]["M_U"] for o in deg if isinstance(deg[o]["r4_row"].get("M_U"), (int, float)))),
        float(max(deg[o]["r4_row"]["M_U"] for o in deg if isinstance(deg[o]["r4_row"].get("M_U"), (int, float))))
    ] if deg else []
    diag["species_ceiling_GeV"] = ceiling
    diag["MU_floor_GeV"] = floor
    diag["box_criteria_reading"] = (
        "lane re-evaluation of the audited grid criteria on the re-integration: perturbative flow to M_P; "
        "floor < M_U < species ceiling (min of the two stated anchors x sqrt(292/411)); M_Q/M_D = r_QD; all "
        "active diagonal quartics positive at every knot; lane angular lower bound > 0 at every knot and "
        "lb <= ub (replaces the audited Sylvester, Gershgorin, copositivity-margin and unit-sphere checks); "
        "max alpha < 1, max Yukawa^2 and max |lambda| < 4 pi over the knots; inverse-alpha residual <= 1e-10")
    for k in KEYS:
        if k not in meas:
            raise RuntimeError(f"missing {k}")
    return meas, {"diag": diag, "rows": {"box": box, "deg": deg, "central": central}}


def substitutions(rows: dict) -> list[dict]:
    """F1 edits in the audited schema from this lane's re-integration and certificate."""
    arch = _load(R4 / "results" / "spark_boxes.json")
    arch_ctl = _load(R4 / "results" / "spark_controls.json")
    ev = _load(R4 / "results" / "evidence.json")
    edits: list[dict] = []
    fields = ("M_U", "M_D", "M_Q", "alpha_U", "inverse_alpha_residual")
    for grid in ("2", "3"):
        for i, a in enumerate(arch[grid]):
            o = tuple(a["offsets"])
            r = rows["box"].get(o)
            if r is None or "r4_row" not in r or "cert" not in r:
                continue
            vals = {f: r["r4_row"][f] for f in fields}
            vals["min_unit_sphere_V4_lower_bound"] = r["cert"]["min_lb"]
            vals["min_unit_sphere_V4_upper_bound"] = r["cert"]["min_ub"]
            for f, v in vals.items():
                edits.append({"file": "results/evidence.json", "path": ["rge", "grids", grid, i, f], "value": v})
                edits.append({"file": "results/spark_boxes.json", "path": [grid, i, f], "value": v})
            assert ev["rge"]["grids"][grid][i]["offsets"] == a["offsets"]
    for i, a in enumerate(arch_ctl["degenerate_rQD1_cube"]):
        r = rows["deg"].get(tuple(a["offsets"]))
        if r is None or "r4_row" not in r:
            continue
        v = r["r4_row"]["M_U"]
        edits.append({"file": "results/evidence.json",
                      "path": ["rge", "controls", "degenerate_rQD1_cube", i, "M_U"], "value": v})
        edits.append({"file": "results/spark_controls.json", "path": ["degenerate_rQD1_cube", i, "M_U"], "value": v})
    c = rows["central"][0] if rows["central"] else rows["box"].get((0, 0, 0))
    if c is not None and "backward_sm" in c:
        bw = c["backward_sm"]
        for f_ev, v in (("min_lambda_H_MZ_to_mt", bw["min_lambda_H"]), ("lambda_H_at_MZ", bw["lambda_H_at_MZ"]),
                        ("knots", bw["knots"]), ("scale_min_GeV", bw["scale_min_GeV"]),
                        ("g1_at_MZ", bw["g1_at_MZ"]), ("g2_at_MZ", bw["g2_at_MZ"]), ("g3_at_MZ", bw["g3_at_MZ"])):
            edits.append({"file": "results/evidence.json",
                          "path": ["rge", "backward_sm_mz_extension", f_ev], "value": v})
    return edits


def write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--payload-dir", type=Path, default=LANE / "results")
    ap.add_argument("--out-dir", type=Path, default=LANE / "results" / "parts")
    ap.add_argument("--smoke", action="store_true")
    args = ap.parse_args()
    if not args.smoke and args.out_dir.resolve() != (LANE / "results" / "parts").resolve():
        raise SystemExit("non-smoke output goes to results/parts")
    meas, extra = analyse(args.payload_dir, smoke=args.smoke)
    write_json(args.out_dir / "b_boxes.json", {
        "schema": 1, "baseline": BASELINE, "producer": PRODUCER,
        "measurements": {k: meas[k] for k in KEYS}, "diagnostics": extra["diag"],
    })
    write_json(args.out_dir / "subs_F1_boxes.json", {
        "schema": 1, "baseline": BASELINE, "set": "F1", "producer": PRODUCER,
        "edits": substitutions(extra["rows"]), "rehash": ["spark_manifest"],
    })
    print(json.dumps({k: meas[k] for k in KEYS}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
