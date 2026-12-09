"""Static evidence of W47-XEIKONAL: file:line findings in the W46 lane (f84ba1e7) and the W45 lanes (56500fcf).

Each finding is an exact source snippet that must occur in the named file (read as a pinned git blob, never
imported); its line numbers are recorded. Feeds A.hardcoded_or_tautological_certification, A.ceiling_horizon_
conditional_bridge (the E3 vacuous filter), N.attestation_literals, N.arb_check_scope, N.lean_scope,
N.model_jmin_clamp and N.principal3d_counting_model_not_dynamics. Writes results/s_static.json.
"""
from __future__ import annotations

import math
import re
import sys
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import audit_common as AC  # noqa: E402

E1F = "e1_acv_eikonal_resummation.py"
E2F = "e2_tidal_horizon_crossover.py"
E3F = "e3_principal3d_horizon_bridge.py"
REPRO = "reproduce.py"
LEANF = "lean/W46EikonalBridge.lean"


def w46_text(name: str) -> str:
    return AC.git_text(AC.W46_FINAL, f"{AC.W46_LANE_REL}/{name}")


def locate(text: str, snippet: str) -> list[int]:
    lines = text.splitlines()
    return [i + 1 for i, ln in enumerate(lines) if snippet in ln]


def finding(fid: str, rel: str, text: str, snippets: list[str], claim: str, flag: str | None = None,
            min_hits: int = 1) -> dict[str, Any]:
    hits = {s: locate(text, s) for s in snippets}
    ok = all(len(v) >= min_hits for v in hits.values())
    if not ok:
        raise AC.IncompleteAuditError(f"static finding {fid}: snippet not found in {rel}")
    return {"id": fid, "file": rel, "lines": sorted({n for v in hits.values() for n in v}), "snippets": snippets,
            "claim": claim, "flag": flag}


def hardcoded(e1: str, e2: str, e3: str, rp: str) -> list[dict[str, Any]]:
    R = AC.W46_LANE_REL
    return [
        finding("H1.shapiro_same_formula", f"{R}/{E1F}", e1,
                ["d_gr = C.G_N_IN_MP * s * float(sps.k0(mu * b_far))", "delta_1pm_gr = gs * float(sps.k0(mu * b))",
                 "rel = abs(d_code - d_gr) / abs(d_gr)"],
                "the 1PM Shapiro reference is the evaluator's own K_0 phase; at b = 200 ell_UV no UV phase enters "
                "(beyond the partial-wave table or in the large-b tail), so rel_err is 0.0 by construction",
                "E1.shapiro_1pm_2pm_3pm_certified"),
        finding("H2.two_pm_literal", f"{R}/{E1F}", e1, ["delta_2pm_cl = 0.0", "\"delta_2pm_massless_classical\": 0.0"],
                "the massless 2PM classical phase is a literal 0.0, not computed", "E1.shapiro_1pm_2pm_3pm_certified"),
        finding("H3.elastic_identity", f"{R}/{E1F}", e1,
                ["t_sub = complex(sd * cd, sd * sd)", "el_err = abs(t_sub.imag - (abs(t_sub) ** 2))"],
                "Im T - |T|^2 with T = (sin d cos d, sin^2 d) vanishes for every real d: the elastic-cut check is an "
                "algebraic identity", "E1.born_violation_and_elastic_iteration_certified"),
        finding("H4.four_rungs_count", f"{R}/{E2F}", e2, ["four_ok = len(rung_rows) == 4"],
                "counts a fixed four-element list", "E2.four_muv_rungs_evaluated"),
        finding("H5.breakdown_formula", f"{R}/{E2F}", e2,
                ["pm_param = 1.0 / (eta * eta)", "th_1pm = 2.0 / eta", "ratio_3_1 = (2.0 / 3.0) / (eta * eta)",
                 "abs(at_rs_row[\"Theta_3PM_over_Theta_1PM\"] - thr[\"breakdown_theta_3pm_ratio_at_Rs\"]) < 1e-12"],
                "compares the closed-form rows at b = R_s with the same closed-form constants",
                "E2.classical_breakdown_boundary_quantified"),
        finding("H6.honest_literal", f"{R}/{E3F}", e3,
                ["\"classical_collapse_boundary_b_lt_Rs\": True,", "\"black_hole_interior_dynamics_claimed\": False,",
                 "honest_ok = bool("],
                "the honest-boundary flag is computed from a literal dictionary", "E3.honest_bh_interior_boundary_enforced"),
        finding("H7.area_map_by_construction", f"{R}/{E3F}", e3,
                ["area_map_ok = bool(hits_a128_at_8mp and hits_a200_at_10mp and len(ladder_rows) == 10)"],
                "A = 2 s evaluated at sqrt(s) = 8 and 10 compared with 128 and 200 (the formula it was built from) and "
                "a count of the fixed ten-rung list", "E3.area_level_map_certified"),
        finding("H8.zero_remote_literal", f"{R}/{REPRO}", rp, ["\"D.zero_remote_compute\": True,"],
                "deliverable set from a literal, no scan", "D.zero_remote_compute"),
        finding("H9.reproduce_pass_literal", f"{R}/{REPRO}", rp, ["reproduce_check_pass=True,"],
                "D.reproduce_check_pass is passed as the literal True in finalize (both assemblies), standing in for "
                "the replay check", "D.reproduce_check_pass"),
    ]


def run() -> dict[str, Any]:
    R = AC.W46_LANE_REL
    e1, e2, e3, rp = (w46_text(n) for n in (E1F, E2F, E3F, REPRO))
    lean = w46_text(LEANF)
    hard = hardcoded(e1, e2, e3, rp)
    attest = [
        finding("L1.scope_literals", f"{R}/{REPRO}", rp,
                ["\"S.no_refuted_w26_1_citation\": True,", "\"S.no_full_consistency_or_bh_interior_claim\": True,",
                 "\"S.regulators_not_equated\": True,"],
                "three W46 scope invariants are literals, not computed scans"),
        finding("L2.honest_boundary_literals", f"{R}/{E3F}", e3,
                ["\"full_4d_qg_consistency_claimed\": False,", "\"paper1_paper2_regulators_equated\": False,",
                 "\"regulators_identified_with_k\": False,"],
                "honest-boundary entries are literals"),
    ]
    arb = finding("A1.arb_reuses_float_nodes", f"{R}/{E2F}", e2,
                  ["for u_val, wt in zip(E1.U_NODES, E1.U_WTS):", "ua = flint.arb(repr(float(u_val)))",
                   "ar_a = (2 / (ua * m2_a)) * (xa.log() + gamma_e)"],
                  "the 55-digit Arb check re-evaluates the same 64-node float quadrature of the same Gaussian ACV "
                  "model at the float root; it certifies root residuals, not the quadrature or the model")
    lean_tokens = {t: bool(re.search(rf"\b{t}\b", lean)) for t in ("Real", "Float", "Complex", "besselK", "Gamma", "K0")}
    lean_imports = [ln for ln in lean.splitlines() if ln.startswith("import ")]
    lean_f = finding("LN1.rational_integer_only", f"{R}/{LEANF}", lean,
                     ["def ratPow (x : Rat) : Nat → Rat", "def expPoly : Nat → Rat → Rat", "structure RatC where"],
                     "the certificate works over Nat, Int, Rat and a rational complex type and uses no Real, Float, "
                     "Complex, Gamma or Bessel token; pure Init has no real numbers, Gamma or Bessel functions (its "
                     "Float is opaque to proofs), so no lemma reaches the eikonal phases, the K_0 transform or the "
                     "Regge kernel it is cited for")
    lean_f["tokens_present"] = lean_tokens
    lean_f["imports"] = lean_imports
    clamp = finding("J1.jmin_clamp", f"{R}/{E1F}", e1,
                    ["j_eff = max(0.5 * b * sqrt_s - 0.5, 0.0)", "if j_eff <= j_grid[0]:"],
                    "in the spherical regime the partial-wave index is clamped at the lowest tabulated wave")
    rungs = [float(x) for x in AC.GATE["probes"]["P2_dense"]["rungs_GeV"]]
    clamp_rows = []
    for g in rungs:
        m = g / 2.43536e18
        s_max = 25.0 * m * m
        j_max = 0.5 * (10.0 * math.sqrt(s_max) / (4.0 * math.pi)) * math.sqrt(s_max) - 0.5
        clamp_rows.append({"M_UV_GeV": g, "sqrt_s_at_alpha_25": math.sqrt(s_max), "max_j_eff_at_b_10Rs": j_max,
                           "clamped": j_max <= 0.0})
    clamp["rows"] = clamp_rows
    clamp["all_rungs_clamped_for_b_in_Rs_10Rs"] = all(r["clamped"] for r in clamp_rows)
    vac = finding("V1.e3_vacuous_filter", f"{R}/{E3F}", e3,
                  ["subdom_above_sm48_bh = all(", "if r[\"above_SM48_BH_threshold\"]"],
                  "the subdominance check is all() over the W45 ladder rows at or above the SM48 black-hole area "
                  "A_min = 32 pi^2 / lambda^2; when no rung reaches A_min (F4: A_min = 836,340 > 65,536) it is True "
                  "by vacuity")
    p3d_report = AC.git_text(AC.MAIN, f"{AC.P3D_REL}/report.md")
    count_model = finding("P1.counting_model_statement", f"{AC.P3D_REL}/report.md", p3d_report,
                          ["The area law is a counting model.", "It is not a dynamical entropy computation."],
                          "W45-PRINCIPAL3D itself calls the area law a counting model, not a dynamical entropy")
    flags_hit = sorted({f["flag"] for f in hard if f["flag"]})
    reducer_inputs = AC.load_strict_json_text(AC.git_text(AC.W46_FINAL, f"{R}/results/verdict_inputs.json"))
    consumed = set(reducer_inputs["deliverables"]) | set(reducer_inputs["pillar_E1"]) | set(reducer_inputs["pillar_E2"]) \
        | set(reducer_inputs["pillar_E3"])
    return {
        "schema_version": "w47_xeikonal_static_v1",
        "commits": {"w46": AC.W46_FINAL, "w45_read_at": AC.MAIN},
        "hardcoded_or_tautological": hard,
        "flags_hit": flags_hit,
        "flags_hit_consumed_by_w46_reducer": sorted(f for f in flags_hit if f in consumed),
        "A_hardcoded_or_tautological_certification": bool([f for f in flags_hit if f in consumed]),
        "attestation_literals": attest, "N_attestation_literals": True,
        "arb_check_scope": arb, "N_arb_check_scope": True,
        "lean_scope": lean_f,
        "N_lean_scope": bool(not any(lean_tokens.values()) and not lean_imports),
        "model_jmin_clamp": clamp, "N_model_jmin_clamp": bool(clamp["all_rungs_clamped_for_b_in_Rs_10Rs"]),
        "e3_vacuous_filter": vac,
        "principal3d_counting_model": count_model, "N_principal3d_counting_model_not_dynamics": True,
    }


def main() -> int:
    doc = run()
    AC.write_json(AC.RESULTS / "s_static.json", doc)
    print(AC.dumps_strict({k: doc[k] for k in ("flags_hit", "flags_hit_consumed_by_w46_reducer",
                                                 "A_hardcoded_or_tautological_certification", "N_lean_scope",
                                                 "N_model_jmin_clamp")}
                          | {"lines": {f["id"]: f["lines"] for f in doc["hardcoded_or_tautological"]},
                             "clamp": doc["model_jmin_clamp"]["rows"], "lean_tokens": doc["lean_scope"]["tokens_present"],
                             "vacuous": doc["e3_vacuous_filter"]["lines"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
