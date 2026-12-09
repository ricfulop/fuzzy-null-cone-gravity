"""Probe 3 of W47-XEIKONAL: the tightened SM48 species ceiling alpha_max = 100.5 (input set F4).

lambda_SM48 = 4.732563972775e16 GeV = 0.01943270798886 M_P and lambda_Nf48 = 2.576499422589e17 GeV come from the
predecessor audit's p2_species_audit.json (extensions.horizon_full.alpha_max_100_5 and alpha_max_100_5_Nf48),
read as a pinned blob. F4 recomputes E1 (primary rung and the 4.01e17 cross rung replaced), E2 (4.01e17 rung and
species-exact rung replaced, W46's increasing-M_UV order) and E3 (both species ceilings replaced), runs the W46 frozen
reducer on the result and records the derived checks: ell_UV, sqrt(s) at R_s = ell_UV, A_min = 32 pi^2 / lambda^2
and its level, sqrt(s)_BH, 8 pi / lambda^2 against 200 ln 2, the M_cell bound, the vacuity of the E3 subdominance
set and the coarse-grained alpha series up to A = 2^40. Writes results/p3_ceiling.json.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import audit_common as AC  # noqa: E402
import e1_rebuild as E1R  # noqa: E402
import e2_rebuild as E2R  # noqa: E402
import e3_rebuild as E3R  # noqa: E402
import e_model as M  # noqa: E402

P3 = AC.GATE["probes"]["P3_tightened_ceiling"]
XF_P2 = f"{AC.XF_REL}/results/p2_species_audit.json"


def source_ceilings() -> dict[str, Any]:
    """The tightened ceilings as recorded by the predecessor audit (pinned blob), against the frozen gate values."""
    blob = AC.git_blob(AC.MAIN, XF_P2)
    if AC.sha256_bytes(blob) != AC.GATE["read_only_inputs_sha256"][XF_P2]:
        raise AC.IncompleteAuditError("predecessor p2_species_audit.json differs from its pin")
    doc = AC.load_strict_json_text(blob.decode("utf-8"))
    hf = doc["extensions"]["horizon_full"]
    return {"sm48": hf["alpha_max_100_5"], "nf48": hf["alpha_max_100_5_Nf48"]}


def matches_gate(src: dict[str, Any]) -> dict[str, Any]:
    def find(d: Any, pred) -> list[float]:
        out = []
        if isinstance(d, dict):
            for k, v in d.items():
                if isinstance(v, (int, float)) and not isinstance(v, bool) and pred(k):
                    out.append(float(v))
                else:
                    out.extend(find(v, pred))
        elif isinstance(d, list):
            for v in d:
                out.extend(find(v, pred))
        return out

    sm_gev = find(src["sm48"], lambda k: "GeV" in k and "lambda" in k.lower())
    nf_gev = find(src["nf48"], lambda k: "GeV" in k and "lambda" in k.lower())
    ok_sm = any(abs(x - P3["lambda_SM48_GeV"]) <= 1e-12 * x for x in sm_gev)
    ok_nf = any(abs(x - P3["lambda_Nf48_GeV"]) <= 1e-12 * x for x in nf_gev)
    return {"sm48_values_GeV": sm_gev, "nf48_values_GeV": nf_gev, "sm48_matches_gate": ok_sm, "nf48_matches_gate": ok_nf,
            "M_P_conversion_ok": abs(P3["lambda_SM48_GeV"] / M.M_P_GEV - P3["lambda_SM48_over_M_P"]) < 1e-12 * P3["lambda_SM48_over_M_P"]
            and abs(P3["lambda_Nf48_GeV"] / M.M_P_GEV - P3["lambda_Nf48_over_M_P"]) < 1e-12 * P3["lambda_Nf48_over_M_P"]}


def list_order_flags(e2: dict[str, Any], order_gev: list[float]) -> tuple[dict[str, bool], bool]:
    """E2 flags with the W46 list-order monotonicity (e2_tidal_horizon_crossover.py) applied to the given rung order."""
    by = {r["M_UV_GeV"]: r for r in e2["rungs"]}
    rows = [by[g] for g in order_gev]
    luv = [r["sqrt_s_Rs_eq_ell_UV_M_P"] for r in rows]
    bh = [r["sqrt_s_BH_Im1_M_P"] for r in rows]
    mono = (all(luv[i] > luv[i + 1] for i in range(len(rows) - 1))
            and all(bh[i] > bh[i + 1] for i in range(len(rows) - 1)))
    f = dict(e2["gate_flags"])
    acc = f["E2.b_abs_vs_Rs_and_lUV_certified"]
    above = e2["all_sqrt_s_BH_exceed_Rs_eq_ell_UV"]
    f["E2.s_bh_dominance_scale_bracketed"] = bool(mono and above and acc)
    f["E2_CROSSOVER_PASS"] = bool(f["E2.four_muv_rungs_evaluated"] and acc and mono and above
                                  and f["E2.classical_breakdown_boundary_quantified"])
    return f, bool(mono)


def run() -> dict[str, Any]:
    src = source_ceilings()
    gate_match = matches_gate(src)
    lam_gev = float(P3["lambda_SM48_GeV"])
    lam_mp = float(P3["lambda_SM48_over_M_P"])
    lam_nf_mp = float(P3["lambda_Nf48_over_M_P"])
    v = M.Variant("w46")
    committed_e1 = E1R.committed_e1()

    # ---------------- E1 under F4
    rungs_e1 = [lam_gev if g == E1R.PRIMARY_GEV else g for g in E1R.RUNGS_GEV]
    sw = E1R.sweep(v, primary_gev=lam_gev, rungs_gev=rungs_e1)
    ov = E1R.overlap(v)
    mp50 = E1R.mp50_reference(committed_e1)
    pm = E1R.pm_checks(v, m_gev=lam_gev)
    el = E1R.elastic_and_controls(v, m_gev=lam_gev)
    e1_flags = E1R.gate_flags(sw, ov, pm, el, mp50)

    # ---------------- E2 under F4 (the W46 gate lists the rungs by increasing M_UV; F4 keeps that order)
    rungs_e2 = sorted(lam_gev if g == 4.01e17 else g for g in E2R.RUNGS_GEV)
    e2 = E2R.run_e2(rungs_e2, lam_gev, True, None)
    rungs_e2_inplace = [lam_gev if g == 4.01e17 else g for g in E2R.RUNGS_GEV]
    inplace_flags, inplace_mono = list_order_flags(e2, rungs_e2_inplace)

    # ---------------- E3 under F4
    e3 = E3R.run_e3(lam_mp, lam_nf_mp, "F4")

    # ---------------- W46 frozen reducer
    inputs = AC.build_w46_inputs(e1_flags, e2["gate_flags"], e3["gate_flags"])
    out = AC.run_w46_verdict(inputs)
    pair = (out["verdict"], out["sub_verdict"])
    committed = AC.w46_committed_pair()
    sens_inputs = AC.build_w46_inputs(e1_flags, inplace_flags, e3["gate_flags"])
    sens_out = AC.run_w46_verdict(sens_inputs)

    # ---------------- derived checks
    row = [r for r in e2["rungs"] if r["M_UV_GeV"] == lam_gev][0]
    a_min = 32.0 * math.pi ** 2 / lam_mp ** 2
    a_cell = 8.0 * math.pi / lam_mp ** 2
    a_bh = 4.0 * 50 * math.log(2.0)
    m_cell = math.sqrt(8.0 * math.pi / a_bh)
    derived = {
        "ell_UV_M_P_inv": 1.0 / lam_mp,
        "sqrt_s_Rs_eq_ell_UV_M_P": 4.0 * math.pi / lam_mp,
        "sqrt_s_Rs_eq_ell_UV_inside_E1_window": 4.0 * math.pi / lam_mp <= 10.0,
        "A_min_32pi2_over_lambda2": a_min, "k_at_A_min": math.floor(a_min / 4.0),
        "sqrt_s_onset_Im1_M_P": row["sqrt_s_onset_Im1_M_P"], "sqrt_s_BH_Im1_M_P": row["sqrt_s_BH_Im1_M_P"],
        "sqrt_s_BH_full_gamma_Im1_M_P": row.get("sqrt_s_BH_full_gamma_Im1_M_P"),
        "A_Pl_at_BH_Im1": row["A_Pl_at_BH_Im1"], "k_at_BH_Im1": row["k_at_BH_Im1"],
        "b_abs_over_ell_UV_at_BH_Im1": row["b_abs_over_ell_UV_at_BH_Im1"],
        "species_cell_area_8pi_over_lambda2": a_cell, "bound_200ln2": a_bh,
        "species_cell_below_200ln2": a_cell < a_bh, "area_headroom": a_cell / a_bh,
        "M_cell_max_M_P": m_cell, "lambda_below_M_cell_max": lam_mp < m_cell, "mass_headroom": m_cell / lam_mp,
        "Nf48_cell_area": 8.0 * math.pi / lam_nf_mp ** 2, "Nf48_lambda_below_M_cell_max": lam_nf_mp < m_cell,
        "subdominance_set_size": e3["ladder"]["subdominance_set_size"],
        "subdominance_set_empty": e3["ladder"]["subdominance_set_empty"],
        "largest_W45_ladder_area": max(E3R.AREAS),
        "alpha_cg_SM48_at_2_24": e3["species"]["alpha_cg_SM48_at_2_24"],
        "n_cell_SM48_at_2_24_and_2_23": [e3["species"]["n_cell_SM48_at_2_24"], e3["species"]["n_cell_SM48_at_2_23"]],
        "alpha_cg_series": e3["species"]["large_area_series"],
        "alpha_cg_within_0p02_for_all_k_from": min((s["k"] for s in e3["species"]["large_area_series"]
                                                    if all(t["alpha_cg_SM48"] is not None and abs(t["alpha_cg_SM48"] - 1.0) < 0.02
                                                           for t in e3["species"]["large_area_series"] if t["k"] >= s["k"])),
                                                   default=None),
    }
    fires = bool(pair != committed or derived["subdominance_set_empty"] or derived["species_cell_below_200ln2"])
    return {
        "schema_version": "w47_xeikonal_p3_ceiling_v1",
        "source_ceilings": src, "gate_match": gate_match,
        "lambda_SM48_GeV": lam_gev, "lambda_SM48_over_M_P": lam_mp, "lambda_Nf48_over_M_P": lam_nf_mp,
        "F4_E1_flags": e1_flags, "F4_E1_extrema": E1R.extrema(sw["points"]),
        "F4_E1_resolved_violations": [dict(point_key=list(E1R.point_key(p)), **E1R.resolved_violation(p))
                                      for p in sw["points"] if any(E1R.resolved_violation(p).values())],
        "F4_E1_primary_rows": sw["primary_energy_sweep"],
        "F4_E2_flags": e2["gate_flags"], "F4_E2_rungs": e2["rungs"], "F4_E2_species": e2["species_exact_crosscheck"],
        "F4_E2_inplace_order": {"rungs_GeV": rungs_e2_inplace, "list_order_monotone": inplace_mono,
                                "flags": inplace_flags},
        "F4_E3_flags": e3["gate_flags"], "F4_E3": {k: v2 for k, v2 in e3.items() if k != "collision_map"},
        "w46_reducer_F4": {"verdict": out["verdict"], "sub_verdict": out["sub_verdict"], "reasons": out["reasons"]},
        "w46_reducer_F4_inplace_order_sensitivity": {"verdict": sens_out["verdict"], "sub_verdict": sens_out["sub_verdict"],
                                                     "reasons": sens_out["reasons"]},
        "committed_pair": list(committed), "F4_pair_differs": pair != committed,
        "derived": derived,
        "A_ceiling_horizon_conditional_bridge": fires,
    }


def main() -> int:
    doc = run()
    AC.write_json(AC.RESULTS / "p3_ceiling.json", doc)
    print(AC.dumps_strict({k: doc[k] for k in ("gate_match", "F4_E1_flags", "F4_E2_flags", "F4_E2_inplace_order",
                                                 "F4_E3_flags", "w46_reducer_F4", "w46_reducer_F4_inplace_order_sensitivity",
                                                 "A_ceiling_horizon_conditional_bridge")}
                          | {"derived": {k: v for k, v in doc["derived"].items() if k != "alpha_cg_series"},
                             "E1_ext": doc["F4_E1_extrema"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
