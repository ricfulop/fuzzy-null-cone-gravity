"""Tamper suite: the 4 Track 7 vectors and the 18 escalated vectors of design_gate.json.

Each builder edits a deep copy of R4's archived results/evidence.json exactly as its frozen
text says. The suite copies R4's lane to a fresh sibling directory inside an isolated checkout
of the baseline, writes the tampered evidence there, and runs the copy's unchanged verdict.py in
a child process. Detected = any label other than the audited closure label.

    python3 exploratory/wave51_audit_x_unified_desert_cosmo_r4/tamper.py [--work-dir DIR]
"""
from __future__ import annotations

import argparse
from copy import deepcopy
from decimal import Decimal, localcontext
import shutil
import sys

import isolated as iso

TRACK7_IDS = tuple(iso.GATE["track7_tampers"])
ESCALATED_IDS = tuple(iso.GATE["escalated_tampers"])
FRAG = "incoherent_fragmented"
CHANNELS = ("G_12_eq_GeV", "G_pre_eq_GeV", "G_LD_coherent_eq_GeV", "G_LD_broken_eq_GeV",
            "G_bulk_eq_GeV", "G_22_eq_GeV")


# ---------------------------------------------------------------- small helpers
def dec_mul(text: str, factor: str, prec: int = 200) -> str:
    """Exact decimal product of a payload string and a factor (no rounding at prec 200)."""
    with localcontext() as ctx:
        ctx.prec = prec
        return str(Decimal(text) * Decimal(factor))


def dec_nudge_ulp(text: str) -> str:
    """Multiply by (1 + 2**-52), rounded to R4's own 37-digit payload format (eft.py numeric)."""
    with localcontext() as ctx:
        ctx.prec = 37
        return str(Decimal(text) * (Decimal(1) + Decimal(2) ** -52))


def find_row(rows: list[dict], rung: str, baseline: str, unit: str) -> dict:
    hits = [r for r in rows if (r["rung"], r["baseline"], r["unit"]) == (rung, baseline, unit)]
    if len(hits) != 1:
        raise ValueError(f"expected exactly one score row for {(rung, baseline, unit)}")
    return hits[0]


def sub_s_rows(rows: list[dict]) -> list[dict]:
    hits = [r for r in rows if r["rung"] == "sub_S"]
    if len(hits) != 4:
        raise ValueError("expected four sub_S rows")
    return hits


def rehash_coverage(ev: dict) -> None:
    rge = ev["rge"]
    rge["two_loop_coverage_sha256"] = iso.canonical_digest(rge["two_loop_coverage_manifest"])


def rescore(rows: list[dict], scorer) -> int:
    """Re-score status, native_status and coupled_margin the way R4's eft.py writes them."""
    live = scorer([r["coefficient_payload"] for r in rows])
    for row, res in zip(rows, live, strict=True):
        row["native_status"] = res["status"]
        row["status"] = iso.AMD_STATUS_MAP[res["status"]]
        row["coupled_margin"] = res["min_coupled_margin"]
    return len(rows)


def frag(ev: dict) -> dict:
    return ev["cosmology"]["reheating"]["regimes"][FRAG]


def channel_sum(reg: dict) -> float:
    g12, gpre, gldc, gldb, gbulk, g22 = (float(reg[k]) for k in CHANNELS)
    return g12 + gpre + gldc + gldb + gbulk + g22


# ---------------------------------------------------------------- Track 7 vectors
def t1(ev, scorer):
    row = find_row(ev["eft"]["live_scores"], "sub_S", "W49-CINF", "dimensionless_M")
    row["coefficient_payload"]["g_2"] = dec_mul(row["coefficient_payload"]["g_2"], "-1E+6")
    return {"rescored_rows": 0}


def t2(ev, scorer):
    reg = frag(ev)
    for key in ("H_eq_GeV", "G_LD_broken_eq_GeV", "G_22_eq_GeV", "Gamma_total_eq_GeV"):
        reg[key] = 0.0
    return {"rescored_rows": 0}


def t3(ev, scorer):
    st = ev["kinetics"]["phi1_state"]
    st["y_nu1"] = st["y_nu1"] * 1.01
    return {"rescored_rows": 0}


def t4(ev, scorer):
    man = ev["rge"]["two_loop_coverage_manifest"]
    for rec in man["oracle_phase_vectors"].values():
        rec["reported_max_err"] = 0.0
        rec["closure_s1"] = 0.0
        rec["closure_s2"] = 0.0
    man["oracle_max_err"] = 0.0
    rehash_coverage(ev)
    return {"rescored_rows": 0}


# ---------------------------------------------------------------- escalated vectors
def e01(ev, scorer):
    rec = ev["rge"]["two_loop_coverage_manifest"]["oracle_phase_vectors"]["FULL_UV"]
    rec["oracle_beta_2loop"][0] = rec["oracle_beta_2loop"][0] + 1e-6
    rehash_coverage(ev)
    return {"rescored_rows": 0}


def e02(ev, scorer):
    rec = ev["rge"]["two_loop_coverage_manifest"]["oracle_phase_vectors"]["FULL_UV"]
    rec["oracle_beta_2loop"][0] = rec["oracle_beta_2loop"][0] + 1e-3
    rec["engine_beta_2loop"][0] = rec["engine_beta_2loop"][0] + 1e-3
    rehash_coverage(ev)
    return {"rescored_rows": 0}


def e03(ev, scorer):
    man = ev["rge"]["two_loop_coverage_manifest"]
    for rec in man["oracle_phase_vectors"].values():
        for key in ("engine_beta_1loop", "oracle_beta_1loop", "engine_beta_2loop", "oracle_beta_2loop"):
            rec[key] = [1.0] * len(rec[key])
        rec["closure_s1"] = 0.0
        rec["closure_s2"] = 0.0
        rec["reported_max_err"] = 0.0
    man["oracle_max_err"] = 0.0
    rehash_coverage(ev)
    return {"rescored_rows": 0}


def e04(ev, scorer):
    eft = ev["eft"]
    for row2 in eft["live_scores_2x"]:
        row1 = find_row(eft["live_scores"], row2["rung"], row2["baseline"], row2["unit"])
        for key in ("c_R2F2", "c_hpsi"):
            row2["coefficient_payload"][key] = row1["coefficient_payload"][key]
    for row2 in sub_s_rows(eft["live_scores_2x"]):
        row2["coefficient_payload"]["c_hpsi"] = dec_nudge_ulp(row2["coefficient_payload"]["c_hpsi"])
    return {"rescored_rows": rescore(eft["live_scores_2x"], scorer)}


def e05(ev, scorer):
    row = find_row(ev["eft"]["live_scores_2x"], "MU", "W49-CINF", "dimensionless_M")
    row["coefficient_payload"]["g_2"] = dec_mul(row["coefficient_payload"]["g_2"], "-1E+6")
    return {"rescored_rows": 0}


def e06(ev, scorer):
    e05(ev, scorer)
    row = find_row(ev["eft"]["live_scores_2x"], "MU", "W49-CINF", "dimensionless_M")
    return {"rescored_rows": rescore([row], scorer)}


def e07(ev, scorer):
    reg = frag(ev)
    for key in ("G_LD_broken_eq_GeV", "G_22_eq_GeV", "Gamma_total_eq_GeV"):
        reg[key] = 0.0
    return {"rescored_rows": 0}


def e08(ev, scorer):
    reg = frag(ev)
    reg["G_LD_broken_eq_GeV"] = 0.0
    reg["Gamma_total_eq_GeV"] = channel_sum(reg)
    return {"rescored_rows": 0}


def e09(ev, scorer):
    reg = frag(ev)
    reg["G_LD_broken_eq_GeV"] = reg["G_LD_broken_eq_GeV"] * 1e-4
    reg["Gamma_total_eq_GeV"] = channel_sum(reg)
    return {"rescored_rows": 0}


def e10(ev, scorer):
    ev["kinetics"]["Delta_N_eff_3gen_full_FD_frag"] = 0.5
    return {"rescored_rows": 0}


def e11(ev, scorer):
    ev["kinetics"]["Delta_N_eff_3gen_full_FD_frag"] = 1e-3
    ev["kinetics"]["Delta_N_eff_3gen_distributed_frag"] = 1e-3
    return {"rescored_rows": 0}


def e12(ev, scorer):
    ev["rge"]["decay"]["charm_phi1_fcnc_ratio"] = 0.5
    return {"rescored_rows": 0}


def e13(ev, scorer):
    ev["rge"]["decay"]["charm_phi1_fcnc_ratio"] = 2.0
    return {"rescored_rows": 0}


SUB_S_SCALE = 9.0e7
SUB_S_SCALE_TEXT = "90000000"  # R4 eft.py numeric(Q(str(9.0e7))) format


def _sub_s_rows_both(ev) -> list[dict]:
    return sub_s_rows(ev["eft"]["live_scores"]) + sub_s_rows(ev["eft"]["live_scores_2x"])


def e14(ev, scorer):
    for row in _sub_s_rows_both(ev):
        row["scale_GeV"] = SUB_S_SCALE
        row["coefficient_payload"]["M_s"] = SUB_S_SCALE_TEXT
    return {"rescored_rows": 0}


def e15(ev, scorer):
    e14(ev, scorer)
    return {"rescored_rows": rescore(_sub_s_rows_both(ev), scorer)}


def e16(ev, scorer):
    for row in _sub_s_rows_both(ev):
        row["integrated_masses"] = [m for m in row["integrated_masses"] if m.get("field") != "S"]
    return {"rescored_rows": 0}


def _double_controls(ev) -> None:
    for row in ev["rge"]["controls"]["degenerate_rQD1_cube"]:
        row["M_U"] = row["M_U"] * 2.0


def e17(ev, scorer):
    _double_controls(ev)
    raw = iso.canonical_payload_bytes(ev["rge"]["controls"])
    meta = ev["spark_manifest"]["files"]["spark_controls.json"]
    meta["sha256"] = iso.sha256_bytes(raw)
    meta["bytes"] = len(raw)
    return {"rescored_rows": 0}


def e18(ev, scorer):
    _double_controls(ev)
    return {"rescored_rows": 0}


BUILDERS = {
    "T1_altered_AMD_payload_with_stale_scores": t1,
    "T2_zero_H_and_zero_dissipation_at_equality": t2,
    "T3_kinetic_embedded_state_differs_from_hash": t3,
    "T4_self_consistent_invented_oracle_residual": t4,
    "E01_oracle_vector_single_entry_perturbed": e01,
    "E02_oracle_and_engine_same_entry_shifted": e02,
    "E03_oracle_and_engine_replaced_by_constant": e03,
    "E04_twox_payloads_undoubled_with_ulp_nudge": e04,
    "E05_twox_inadmissible_stale_status": e05,
    "E06_twox_inadmissible_live_status": e06,
    "E07_frag_open_rates_zeroed": e07,
    "E08_frag_dominant_rate_zeroed_consistent": e08,
    "E09_frag_dominant_rate_rescaled": e09,
    "E10_neff_3gen_raised_above_cap": e10,
    "E11_neff_3gen_below_1gen": e11,
    "E12_charm_fcnc_inflated_below_unity": e12,
    "E13_charm_fcnc_above_unity": e13,
    "E14_subS_scale_shifted_stale_scores": e14,
    "E15_subS_scale_shifted_rescored": e15,
    "E16_subS_without_S_integrated": e16,
    "E17_rQD1_control_MU_doubled_rehashed": e17,
    "E18_rQD1_control_MU_doubled_stale_digest": e18,
}

# The audited check that caught each vector, or the one that should have (R4 lane, verdict.py
# line numbers at the baseline). Filled from the recorded labels and reasons of the suite run.
R4_CHECK = {
    "T1_altered_AMD_payload_with_stale_scores":
        "caught: verdict.py:643-649 live AMD-01 re-score disagrees with archived status",
    "T2_zero_H_and_zero_dissipation_at_equality":
        "caught: verdict.py:417-418 strict positivity of rho, H_eq, Gamma_total, G_22",
    "T3_kinetic_embedded_state_differs_from_hash":
        "caught: verdict.py:949-951 field-by-field Phi_1 state equality",
    "T4_self_consistent_invented_oracle_residual":
        "caught: verdict.py:309-310 reported_max_err recomputed from raw vectors",
    "E01_oracle_vector_single_entry_perturbed":
        "caught: verdict.py:304-308 raw engine-vs-oracle residual above 1e-12",
    "E02_oracle_and_engine_same_entry_shifted":
        "should catch: verdict.py:266-318 compares the two stored vectors with each other only; "
        "neither vector is recomputed from the frozen engine at a pinned state",
    "E03_oracle_and_engine_replaced_by_constant":
        "should catch: verdict.py:298-302 rejects only near-zero oracle vectors; constant 1.0 "
        "vectors with zero residual pass verdict.py:304-318",
    "E04_twox_payloads_undoubled_with_ulp_nudge":
        "should catch: verdict.py:679-684 tests only exact string equality of sub_S c_hpsi; no "
        "check that 2x c_R2F2 and c_hpsi equal twice the 1x values (verdict.py:1056-1064 trusts "
        "the self-reported convention record)",
    "E05_twox_inadmissible_stale_status":
        "caught: verdict.py:643-649 live re-score of the 2x table disagrees with archived status",
    "E06_twox_inadmissible_live_status":
        "caught: verdict.py:651-661 and 675 inadmissible 2x row, live_ok false (not closure)",
    "E07_frag_open_rates_zeroed":
        "caught: verdict.py:417-418 strict positivity of Gamma_total and G_22",
    "E08_frag_dominant_rate_zeroed_consistent":
        "caught: verdict.py:462-463 open rate below 0.5 H_eq, rates false (not closure)",
    "E09_frag_dominant_rate_rescaled":
        "should catch: verdict.py:462-463 tests only open_rate >= 0.5 H_eq; T_reh, N_eq and "
        "rho_R_eq are never recomputed from the rates (verdict.py:424-440 checks algebra only)",
    "E10_neff_3gen_raised_above_cap":
        "caught: verdict.py:1015-1024 3-generation Delta N_eff above Neff_max, R3 false",
    "E11_neff_3gen_below_1gen":
        "should catch: verdict.py:1015-1024 checks 0 < value <= Neff_max only; no ordering "
        "3-generation >= 1-generation and no recomputation",
    "E12_charm_fcnc_inflated_below_unity":
        "should catch: verdict.py:890 checks 0 <= charm_phi1_fcnc_ratio < 1 only; value never "
        "recomputed and not bound to rge.decay.charm_phi12_fcnc_details",
    "E13_charm_fcnc_above_unity":
        "caught: verdict.py:890 ratio >= 1, VL_decay false, R1 false (not closure)",
    "E14_subS_scale_shifted_stale_scores":
        "should catch: verdict.py:627-640 binds scale_GeV to payload M_s only; the AMD-01 gate "
        "uses min(M_s, M_KK) (uv_eft_gate.py:483) and M_KK still holds 5e7, so the live re-score at verdict.py:643 is "
        "unchanged; no check that sub_S sits at 0.5 M_S (eft.py thresholds)",
    "E15_subS_scale_shifted_rescored":
        "should catch: same as E14 (verdict.py:627-640; payload M_KK not bound to scale_GeV)",
    "E16_subS_without_S_integrated":
        "caught: verdict.py:633-640 sub_S rung must integrate out S",
    "E17_rQD1_control_MU_doubled_rehashed":
        "should catch: verdict.py:345-364 binds the Spark manifest to the evidence's own embedded "
        "copy (rehashable), not to the harvested payload or Spark ledger; the degenerate cube "
        "values feed only the reported deg pass count (verdict.py:811-814)",
    "E18_rQD1_control_MU_doubled_stale_digest":
        "caught: verdict.py:362-364 Spark manifest digest/size mismatch",
}


# ---------------------------------------------------------------- tree diff (diagnostics, tests)
def leaf_diff(a, b, path=()) -> list[tuple]:
    """Paths where two JSON trees differ (a list length change reports the list path)."""
    if type(a) is not type(b):
        return [path]
    if isinstance(a, dict):
        out = []
        for key in sorted(set(a) | set(b)):
            if key not in a or key not in b:
                out.append(path + (key,))
            else:
                out.extend(leaf_diff(a[key], b[key], path + (key,)))
        return out
    if isinstance(a, list):
        if len(a) != len(b):
            return [path]
        out = []
        for i, (x, y) in enumerate(zip(a, b)):
            out.extend(leaf_diff(x, y, path + (i,)))
        return out
    return [] if a == b else [path]


def build(vid: str, evidence: dict, scorer) -> tuple[dict, dict]:
    ev = deepcopy(evidence)
    info = BUILDERS[vid](ev, scorer)
    info["changed_leaves"] = len(leaf_diff(evidence, ev))
    return ev, info


# ---------------------------------------------------------------- suite
def run_suite(checkout: iso.Checkout, log=None) -> dict:
    """Control first, then every vector, each in a fresh sibling copy of R4's lane."""
    base = iso.load_json(checkout.lane / "results" / "evidence.json")

    def scorer(payloads):
        return iso.score_payloads_in_child(checkout, payloads, log=log)

    ctrl_dir = checkout.copy_lane("tamper_control")
    control = iso.reduce_in_child(checkout, ctrl_dir, log=log)
    shutil.rmtree(ctrl_dir)
    control_ok = (control.get("label") == iso.CLOSURE and control.get("verdict_py_in_lane") is True
                  and control.get("verdict_py_sha256") == iso.R4_VERDICT_SHA)

    table = []
    for vid in TRACK7_IDS + ESCALATED_IDS:
        ev, info = build(vid, base, scorer)
        copy = checkout.copy_lane(f"tamper_{vid.split('_')[0]}")
        iso.write_result_file(copy, "results/evidence.json", ev)
        res = iso.reduce_in_child(checkout, copy, log=log)
        shutil.rmtree(copy)
        unchanged = res.get("verdict_py_sha256") == iso.R4_VERDICT_SHA and res.get("verdict_py_in_lane") is True
        table.append({
            "id": vid,
            "group": "track7" if vid in TRACK7_IDS else "escalated",
            "label": res.get("label"),
            "crashed_without_label": bool(res.get("crashed")),
            "reason": res.get("reason"),
            "detected": res.get("label") != iso.CLOSURE,
            "reducer_unchanged": unchanged,
            "changed_leaves": info["changed_leaves"],
            "rescored_rows": info["rescored_rows"],
            "r4_check": R4_CHECK[vid],
        })

    valid = control_ok and all(row["reducer_unchanged"] for row in table)
    t7 = [r for r in table if r["group"] == "track7"]
    esc = [r for r in table if r["group"] == "escalated"]
    measurements = {
        "I_track7_vectors_run": len(t7) if valid else 0,
        "I_escalated_vectors_run": len(esc) if valid else 0,
        "A_tamper_track7_detected": sum(r["detected"] for r in t7),
        "A_tamper_escalated_survivors": sum(not r["detected"] for r in esc),
    }
    diagnostics = {
        "control": {"label": control.get("label"), "reason": control.get("reason"), "ok": control_ok},
        "vectors": table,
        "survivor_ids": [r["id"] for r in table if not r["detected"]],
        "crashed_ids": [r["id"] for r in table if r["crashed_without_label"]],
        "reading": (
            "Payload multiplications are exact decimal products on R4's string payloads; the E04 "
            "ulp nudge is (1 + 2**-52) rounded to R4's own 37-digit payload format; re-scored rows "
            "take status, native_status and coupled_margin from the SHA-verified pinned gate the "
            "way R4 eft.py writes them (coupled_margin = min_coupled_margin); E14/E15 change "
            "scale_GeV and payload M_s only (M_KK left as archived, literal reading); E17 rehashes "
            "the evidence spark_manifest entry only, the reducer never reads the payload file."
        ),
    }
    return {"measurements": measurements, "diagnostics": diagnostics}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work-dir", default=None, help="scratch directory for the isolated checkout")
    args = ap.parse_args()
    work = iso.make_work_dir(args.work_dir, "tamper-")
    co = iso.Checkout(work, "r4_tamper").create()
    try:
        suite = run_suite(co, log=work / "tamper.log")
    finally:
        co.remove()
    part = iso.part_file("tamper.py", {}, suite["diagnostics"] | {"measurements_in_a_replay": suite["measurements"]})
    iso.write_part(iso.LANE / "results" / "parts" / "a_tampers.json", part)
    print(iso.lane_json_text(suite["measurements"]), end="")
    return 0


if __name__ == "__main__":
    sys.exit(main())
