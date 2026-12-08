"""Static evidence from the audited W45-FERMIONSCAT sources and report (W46-XFERMIONSCAT audit).

The audited lane is read only as committed bytes (git show <final commit>:<path>); nothing from it is imported
or executed here. Every evidence site is located by an exact substring and its line number is checked against
the line number recorded below, so the file:line references in the report are machine-verified.

Sections
  hardcoded_certification   literals that set a flag the W45 reducer consumes (A.hardcoded_certification)
  attestation_literals      scope invariants set from literals (N.attestation_literals)
  report_statements         report.md statements contradicted by the W45 source, the W45 committed JSON or
                            the audit's recomputation, plus headline numbers checked at relative 1e-3
                            (A.report_number_mismatch)
  notes                     N.lean_scope, N.h_sector_amplitude, N.regge_ir_shift_asymptotic,
                            N.gate_ir_log_dominance, N.check_not_portable_to_main
  w45_recomputed_scope_and_deliverables
                            the W45 S.* and D.* reducer inputs recomputed by this audit (used for the F1, F2
                            and F3 input sets of the W45 verdict replay)

Writes results/s_static_evidence.json.
"""
from __future__ import annotations

import ast
import hashlib
import json
import math
import re
import struct
import subprocess
import sys
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True

import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402

import hygiene as H  # noqa: E402  (this lane's own module)

LANE = Path(__file__).resolve().parent
ROOT = LANE.parents[1]
RES = LANE / "results"
GATE = json.loads((LANE / "design_gate.json").read_text(encoding="utf-8"))
AUD = GATE["audited"]
FINAL = AUD["final_commit"]
BASE_W45 = AUD["author_base_commit"]
W45 = AUD["lane_relpath"].rstrip("/")
BOUNDS_REL = "exploratory/wave43_w26_1r2_uv_gate_patch/results/gate_bounds.json"
AMD01_REL = "artifacts/wave43-w26-1r2-amd01-acceptance-2026-12-08.json"


def git(*args: str) -> str:
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, check=True).stdout


def git_bytes(commit: str, rel: str) -> bytes:
    return subprocess.run(["git", "show", f"{commit}:{rel}"], cwd=ROOT, capture_output=True, check=True).stdout


def w45_text(name: str) -> str:
    return git_bytes(FINAL, f"{W45}/{name}").decode("utf-8")


def load(name: str) -> Any:
    return json.loads((RES / name).read_text(encoding="utf-8"))


def site(name: str, needle: str, expected_line: int, occurrence: int = 1, **extra: Any) -> dict[str, Any]:
    """Locate the occurrence-th line of W45 file `name` holding `needle`; check the recorded line number."""
    lines = w45_text(name).splitlines()
    hits = [i + 1 for i, ln in enumerate(lines) if needle in ln]
    line = hits[occurrence - 1] if len(hits) >= occurrence else None
    row = {
        "file": f"{W45}/{name}",
        "line": line,
        "expected_line": expected_line,
        "line_ok": line == expected_line,
        "text": lines[line - 1].strip()[:200] if line else None,
    }
    row.update(extra)
    return row


# ---------------------------------------------------------------------------
# A.hardcoded_certification and N.attestation_literals
# ---------------------------------------------------------------------------
def hardcoded_certification() -> dict[str, Any]:
    sites = [
        site("sm48_chiral_content.py", "chiral_selection_ok = True", 125,
             consumed_flag="pillar_P1 / P1.zero_proton_dim6_and_chiral_selection_certified",
             chain=[site("sm48_chiral_content.py", "qqql_all_violate_triality and uude_all_violate_triality "
                         "and inv1_proton_zero and chiral_selection_ok", 189),
                    site("sm48_chiral_content.py", '"P1.zero_proton_dim6_and_chiral_selection_certified": sm48[',
                         376),
                    site("p1_chiral_5channel_smatrix.py", '"P1.zero_proton_dim6_and_chiral_selection_certified": '
                         'sm48_doc', 1593)],
             stands_in_for="the chiral helicity-selection property of the amplitude; no amplitude is evaluated",
             counted=True),
        site("reproduce.py", '"D.zero_remote_compute": True,', 138,
             consumed_flag="deliverables / D.zero_remote_compute",
             stands_in_for="a compute-policy scan; no network or remote-call check is run",
             counted=True),
        site("sm48_chiral_content.py", '"smatrix_dim6_QQQL_projection": 0,', 177,
             consumed_flag=None, stands_in_for="a dimension-6 projection of the S-matrix",
             counted=False, note="recorded in sm48_chiral_content.json only; the reducer does not read it"),
        site("sm48_chiral_content.py", '"smatrix_dim6_uude_projection": 0,', 178,
             consumed_flag=None, stands_in_for="a dimension-6 projection of the S-matrix",
             counted=False, note="recorded in sm48_chiral_content.json only; the reducer does not read it"),
        site("p1_chiral_5channel_smatrix.py", '"local_graviton_pole_v_coeff_zero": True,', 1553,
             consumed_flag=None, stands_in_for="the A3g local-pole criterion",
             counted=False, note="recorded in a3g_hpsi_corridor_check; a3g_consistent (p1:1503-1511) does not read it"),
        site("p1_chiral_5channel_smatrix.py", '"pole_free_continuum": True,', 945,
             consumed_flag="pillar_P1 / mechanisms.mech_b_sm48_pole_free.pole_free_continuum",
             stands_in_for="absence of poles in the mech_b continuum",
             counted=False, note="a model declaration of the C^2 weight on [1, 2]; the audit's first-sheet circle "
                                 "integrals find no singularity at its four centres, so it is not counted"),
    ]
    counted = [s for s in sites if s["counted"]]
    return {
        "sites": sites,
        "counted_sites": len(counted),
        "all_lines_ok": all(s["line_ok"] for s in sites) and all(c["line_ok"] for s in sites for c in s.get("chain", [])),
        "trigger": len(counted) > 0,
    }


def attestation_literals() -> dict[str, Any]:
    sites = [
        site("reproduce.py", '"S.no_refuted_w26_1_citation": True,', 125),
        site("reproduce.py", '"S.no_full_consistency_claim": True,', 126),
        site("reproduce.py", '"S.regulators_not_equated": True,', 127),
    ]
    return {"sites": sites, "all_lines_ok": all(s["line_ok"] for s in sites), "note": len(sites) > 0}


# ---------------------------------------------------------------------------
# A.report_number_mismatch
# ---------------------------------------------------------------------------
def hw_committed_matrix() -> dict[str, Any]:
    sm = json.loads(git_bytes(FINAL, f"{W45}/results/sm48_chiral_content.json").decode("utf-8"))
    hw = sm["han_willenbrock_j2"]
    diag = [float(sp.Rational(hw["T_J2_over_GN_s"][k])) for k in ("real_scalar", "chiral_weyl_fermion",
                                                                     "massless_vector")]
    r1 = hw["cross_channel_rank1_factorization"]
    t_sf = float(sp.sympify(r1["t_sf_over_GN_s"]))
    t_sv = float(sp.sympify(r1["t_sv_over_GN_s"]))
    t_vf = float(sp.sympify(r1["t_vf_over_GN_s"]))
    # basis order (scalar, Weyl fermion, vector)
    m = np.array([[diag[0], t_sf, t_sv], [t_sf, diag[1], t_vf], [t_sv, t_vf, diag[2]]])
    ev = np.linalg.eigvalsh(m) * 120.0
    scale = float(np.max(np.abs(ev)))
    rank = int(sum(abs(e) > 1e-9 * scale for e in ev))
    return {
        "source": f"{W45}/results/sm48_chiral_content.json (han_willenbrock_j2)",
        "diag_times_120": [d * 120.0 for d in diag],
        "offdiag_times_120": {"t_sf": t_sf * 120.0, "t_sv": t_sv * 120.0, "t_vf": t_vf * 120.0},
        "eigenvalues_times_120": [float(e) for e in ev],
        "numerical_rank": rank,
        "three_cycle_product_times_120_cubed": t_sf * t_vf * t_sv * 120.0 ** 3,
        "pairwise_square_checks_hold": bool(r1["scalar_vector_sq_exact"] and r1["scalar_weyl_sq_exact"]
                                            and r1["vector_weyl_sq_exact"]),
    }


def m3_rows() -> int:
    tree = ast.parse(w45_text("p2_species_scale_unitarity.py"))
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "M3" for t in node.targets):
            call = node.value
            if isinstance(call, ast.Call) and call.args and isinstance(call.args[0], ast.List):
                return len(call.args[0].elts)
    return -1


def report_statements() -> dict[str, Any]:
    p1 = load("p1_rebuild.json")
    p2 = load("p2_species_audit.json")
    p3 = load("p3_taylor_gate_audit.json")
    bounds = json.loads(git_bytes(AUD["merged_main_commit"], BOUNDS_REL).decode("utf-8"))
    bound_names = sorted(list(bounds["single_channel"]) + [f"W26_1R_witness_{k}" for k in bounds["coupled_multichannel"]])
    items: list[dict[str, Any]] = []

    hw = hw_committed_matrix()
    items.append({
        "id": "rank1_factorization",
        "report": site("report.md", "exact rank-1 cross-channel factorization", 60),
        "claim": "exact rank-1 cross-channel factorization of the J = 2 annihilation matrix",
        "evidence": {
            "w45_committed_matrix": hw,
            "source_sites": [site("sm48_chiral_content.py", "d2_0m1 = sp.sqrt(6) * zv * sp.sqrt(1 - zv ** 2) / 2",
                                  301, note="sign of d^2_{0,-1}; the standard element is -sqrt(3/2) sin cos"),
                             site("sm48_chiral_content.py", "rank1_sv = sp.simplify(t_sv_gn ** 2", 315,
                                  note="squares only (lines 315-317): blind to the off-diagonal signs")],
            "audit_matrix": {"eigenvalues_times_120": p2["hw"]["eigenvalues_times_120"],
                             "rank_one": p2["hw"]["rank_one"]},
        },
        "contradicted": hw["numerical_rank"] != 1,
        "contradicted_by": "W45 committed JSON (matrix of rank 3) and the W45 source (sign of d2_0m1)",
    })

    rows = m3_rows()
    items.append({
        "id": "higher_spin_block_size",
        "report": site("report.md", "Higher-spin coupled $4 \\times 4$ blocks", 73),
        "claim": "higher-spin coupled 4 x 4 blocks {h+h-, V_sing, Psi_sing, H_sing}",
        "evidence": {"source_sites": [
            site("p2_species_scale_unitarity.py", "Verify full coupled 4x4 {h+h-, V_sing(12), Psi_sing(48), "
                 "H_sing(4)}", 320),
            site("p2_species_scale_unitarity.py", "M3 = np.array([[t44, t42_uv, t41_uv]", 358,
                 note="the matrix that is tested")],
            "rows_of_tested_matrix": rows},
        "contradicted": rows == 3,
        "contradicted_by": "W45 source: the tested matrix is 3 x 3 (h+h-, V_sing, Psi_sing); H_sing is absent",
    })

    has_a2d = any("A2d" in b for b in bound_names)
    has_a3g = any("A3g" in b for b in bound_names)
    items.append({
        "id": "four_link1_sectors_scored_live",
        "report": site("report.md", "across all four Link 1", 15),
        "also_at": [site("report.md", "Scored Live on `W26-1R2` (`A5`, `A1c`, `A2d`, `A3g`)", 1),
                    site("report.md", "`W26_1R_witness_rn_wgc_5x5` (`A3g` + `c_4psi`)", 129)],
        "claim": "Taylor-extracted coefficients scored live through W26-1R2 across A5, A1c, A2d and A3g",
        "evidence": {
            "gate_bounds_file": BOUNDS_REL,
            "gate_bound_names": bound_names,
            "gate_has_A2d_bound": has_a2d,
            "gate_has_A3g_bound": has_a3g,
            "w45_a2d_check": site("p3_live_w261r2_scoring.py", '"a2d_positivity_and_moment_bounds_pass": bool(', 337,
                                  note="an in-script inequality check, not a W26-1R2 sector"),
            "w45_a3g_check": site("p1_chiral_5channel_smatrix.py", "and max_spec_b_tilde < b_tilde_max_a3g", 1510,
                                  note="an impact-parameter comparison inside P1, not a W26-1R2 sector"),
            "audit_gate_sectors_scored": p3["gate_sectors_scored"],
        },
        "contradicted": not (has_a2d and has_a3g),
        "contradicted_by": "the read-only W26-1R2 gate holds no A2d or A3g sector; W45 checks them outside the gate",
    })

    mc = p1["child_replay"]["mech_c_sm48_hybrid"]["dense_linear_violation_window"]["rows"]
    neg = [r for r in mc if r["w45_lin"] < 0 and r["audit_class_lin"] == "resolved_negative"]
    mb = p1["scan"]["per_mech"]["mech_b_sm48_pole_free"]["lane"]["violations_dense_on_w45_spins"]
    items.append({
        "id": "pass_all_p1_checks_across_interval",
        "report": site("report.md", "both mechanisms pass all P1 checks across", 37),
        "claim": "both mechanisms pass all P1 checks across alpha in [1e-8, 100.5]",
        "evidence": {
            "w45_evaluator_child_replay_mech_c_gg_parity_J2": [
                {k: r[k] for k in ("alpha", "twoJ", "w45_lin", "audit_lin", "audit_err_lin", "audit_class_lin")}
                for r in neg],
            "audit_evaluator_mech_b_dense_on_w45_spins": mb,
            "w45_alpha_grid": GATE["w45_declared_domain"]["p1_alphas"],
        },
        "contradicted": len(neg) > 0,
        "contradicted_by": "the W45 evaluator itself (child replay) gives resolved negative J = 2 linear partial "
                           "waves for mech_c at alpha in [1.004, 1.09], inside the stated interval",
    })

    items.append({
        "id": "all_nine_couplings_extracted",
        "report": site("report.md", "All 9 `W26-1R2` couplings plus `A2d`", 22),
        "also_at": [site("report.md", "All 9 `W26-1R2` inputs plus `A2d`", 98)],
        "claim": "all 9 W26-1R2 couplings are extracted directly by Cauchy contour derivatives",
        "evidence": {"source_sites": [
            site("p3_live_w261r2_scoring.py", '"c_R2": mp.mpf(0),', 259),
            site("p3_live_w261r2_scoring.py", '"c_R2": mp.mpf(0),', 273, occurrence=2)]},
        "contradicted": True,
        "contradicted_by": "W45 source: c_R2 is declared 0 for both mechanisms, not extracted (the zero is "
                           "physically motivated; the statement is what is contradicted)",
    })

    # Headline numbers at the same point, relative 1e-3 for rounded values.
    ceil = p2["ceilings_J2_w45def"]
    numbers = []

    def num(nid: str, rep: dict[str, Any], printed: str, audit_value: float, source: str) -> None:
        # Tolerance: the printed precision (half a unit in the last printed digit), never below relative 1e-3.
        val = float(printed)
        mant, _, ex = printed.lower().partition("e")
        decimals = len(mant.split(".")[1]) if "." in mant else 0
        half_unit = 0.5 * 10.0 ** (-decimals) * 10.0 ** (int(ex) if ex else 0)
        tol = max(1e-3 * abs(audit_value), half_unit)
        dev = abs(val - audit_value)
        numbers.append({"id": nid, "report": rep, "printed": printed, "audit_value": audit_value,
                        "audit_source": source, "rel_dev": dev / max(abs(audit_value), 1e-300),
                        "abs_tolerance": tol, "ok": dev <= tol})

    num("SM48_ceiling_GeV", site("report.md", "The full coupled SM48 ceiling (`4.010e17 GeV`)", 73), "4.010e17",
        ceil["SM48"]["lambda_GeV"], "p2_species_audit.json ceilings_J2_w45def.SM48")
    num("Nf48_ceiling_GeV", site("report.md", "$\\Lambda_{\\rm sp}^{\\rm exact}(N_f = 48)$ | `4.810e+17`", 70),
        "4.810e17", ceil["Nf48"]["lambda_GeV"], "p2_species_audit.json ceilings_J2_w45def.Nf48")
    num("ceiling_ratio_pure_annihilation", site("report.md", "= 0.702246883177$ matches", 73), "0.702246883177",
        math.sqrt(36.0 / 73.0), "sqrt(36/73)")
    num("tightening_vs_weak_coupling_guard", site("report.md", "is `3.04x` tighter", 73), "3.04",
        1217680000000000000.0 / ceil["SM48"]["lambda_GeV"], "0.5 M_P / audit SM48 ceiling")
    num("tradeoff_slope", site("report.md", "780.0000000005", 134), "780.0000000005", 780.0,
        "exact rational slope (1/25)/(1/19500)")
    lb = p3["live"]["mech_b_sm48_pole_free"]["audit_inputs"]
    lc = p3["live"]["mech_c_sm48_hybrid"]["audit_inputs"]
    key5 = "W26_1R_witness_rn_wgc_5x5"
    rep129 = site("report.md", "`W26_1R_witness_rn_wgc_5x5` (`A3g` + `c_4psi`)", 129)
    num("rn_wgc_5x5_mech_b_strict", rep129, "939.505",
        lb["Lambda_SMG|strict|dimensionless_M"]["coupled_multichannel_margins"][key5], "p3 live strict")
    num("rn_wgc_5x5_mech_b_matched", rep129, "939.599",
        lb["Lambda_SMG|matched|dimensionless_M"]["coupled_multichannel_margins"][key5], "p3 live matched")
    num("rn_wgc_5x5_mech_c_strict", rep129, "937.926",
        lc["Lambda_SMG|strict|dimensionless_M"]["coupled_multichannel_margins"][key5], "p3 live strict")
    rows_x = p3["extraction"]
    rep107 = site("report.md", "| `c_hpsi` ($\\hat{c}_{h\\psi}$, `A3g`) |", 107)
    num("c_hpsi_mech_b", rep107, "0.787107866019",
        float(rows_x["mech_b_sm48_pole_free"]["rows"]["c_hpsi"]["audit_reference_closed_form"]), "p3 reference")
    num("c_hpsi_mech_c", rep107, "1.005162919936",
        float(rows_x["mech_c_sm48_hybrid"]["rows"]["c_hpsi"]["audit_reference_closed_form"]), "p3 reference")
    reg = p1["w45_definitions"]["per_mech"]["mech_b_sm48_pole_free"]["lane"]["regge"]["max_exponent"]
    num("regge_max_mech_b", site("report.md", "(`max = 1.402` on `mech_b`", 22), "1.402", reg,
        "p1_rebuild.json w45_definitions mech_b regge max_exponent")
    contradicted = [i["id"] for i in items if i["contradicted"]]
    bad_numbers = [n["id"] for n in numbers if not n["ok"]]
    all_lines = [i["report"] for i in items] + [x for i in items for x in i.get("also_at", [])] + \
                [n["report"] for n in numbers]
    return {
        "items": items,
        "numbers": numbers,
        "contradicted_statements": contradicted,
        "numbers_beyond_printed_precision": bad_numbers,
        "all_report_lines_ok": all(r["line_ok"] for r in all_lines),
        "trigger": bool(contradicted or bad_numbers),
    }


# ---------------------------------------------------------------------------
# Notes
# ---------------------------------------------------------------------------
def lean_scope() -> dict[str, Any]:
    src = w45_text("lean/W45FermionScat.lean")
    stripped = re.sub(r"/-.*?-/", "", re.sub(r"--[^\n]*", "", src), flags=re.DOTALL)
    theorems = re.findall(r"^\s*theorem\s+([A-Za-z0-9_'.]+)", stripped, flags=re.MULTILINE)
    carriers = sorted(set(re.findall(r"\b(Rat|Int|Nat|Real|Complex|Float)\b", stripped)))
    misapplied = [
        {"theorem": site("lean/W45FermionScat.lean", "theorem han_willenbrock_j2_ratios_and_ceiling_ratio", 274),
         "doc": site("lean/W45FermionScat.lean", "exact rank-1 cross-channel products", 273),
         "checked": site("lean/W45FermionScat.lean", "((-1 : Rat) / 20) ^ 2 = t_v * t_f", 282),
         "issue": "cited for exact rank-1 factorization; checks one sign-blind square, while the committed matrix "
                  "has rank 3 (report_statements.rank1_factorization)"},
        {"theorem": site("lean/W45FermionScat.lean", "theorem w26_1r2_c_hh_monotonicity", 334),
         "doc": site("lean/W45FermionScat.lean", "strictly larger margin at any matched c_hh >= 0", 333),
         "checked": site("lean/W45FermionScat.lean", "0 ≤ base + ((3 : Rat) / 25) * c_hh", 336),
         "issue": "the docstring promises a strictly larger margin; the statement is non-strict and says nothing "
                  "about the matched input's dimension (P3 F2 flip)"},
        {"theorem": site("lean/W45FermionScat.lean", "theorem chiral_helicity_selection_rule", 146),
         "checked": site("lean/W45FermionScat.lean", "(h_conserved : dN_L - dN_R = 0)", 147),
         "issue": "helicity conservation enters as a hypothesis on two integers; no amplitude is involved"},
    ]
    return {
        "theorem_count": len(theorems),
        "number_carriers_mentioned": carriers,
        "real_or_complex_analysis_present": any(c in carriers for c in ("Real", "Complex", "Float")),
        "misapplied": misapplied,
        "all_lines_ok": all(v["line_ok"] for m in misapplied for k, v in m.items() if isinstance(v, dict)),
        "note": (not any(c in carriers for c in ("Real", "Complex", "Float"))) and len(misapplied) > 0,
    }


def h_sector_amplitude() -> dict[str, Any]:
    s1 = site("p2_species_scale_unitarity.py", "t_hh_lin = P1.N_IDENT_T * 0.5 * complex(np.dot(w, d2_00 * "
              "((s ** 4) * f_lin)))", 157)
    s2 = site("p2_species_scale_unitarity.py", 'sectors.append(("H", math.sqrt(1.0 * n_s / 120.0)))', 191)
    return {"sites": [s1, s2], "note": bool(s1["line"] and s2["line"]),
            "detail": "the real-scalar (Higgs) flavour-diagonal J = 2 entry projects the graviton-like s^4 f_lin "
                      "structure with d^2_00, not a scalar-scalar graviton-exchange matrix element"}


def regge_ir_shift() -> dict[str, Any]:
    s, t, mu2 = sp.symbols("s t mu2", positive=True)
    u = -s - t
    delta = s ** 4 * (1 / ((s - mu2) * (t - mu2) * (u - mu2)) - 1 / (s * t * u))
    lead = sp.limit(sp.simplify(delta / s ** 2), s, sp.oo)
    p1 = load("p1_rebuild.json")["regge"]
    return {
        "difference": "s^4 [1/((s-mu^2)(t-mu^2)(u-mu^2)) - 1/(s t u)], u = -s - t",
        "limit_over_s2_at_fixed_t": str(sp.simplify(lead)),
        "grows_as_s2": bool(sp.simplify(lead) != 0),
        "audit_points_max_exponent_shifted": p1["max_shifted"]["value"],
        "audit_points_max_exponent_unshifted": p1["max_unshifted"]["value"],
        "audit_points_s_over_M2": p1["s_over_M2"],
        "note": bool(sp.simplify(lead) != 0),
        "detail": "the IR shift leaves -mu^2 s^2 / t^2 at fixed t (exponent 2), invisible at s <= 400 M^2 where "
                  "mu^2 = 1e-12 M^2 makes it negligible",
    }


def gate_ir_log_dominance() -> dict[str, Any]:
    ld = load("p3_taylor_gate_audit.json")["log_dominance_at_mech_b_point"]
    shares = {k: v["log_share"] for k, v in ld.items()}
    return {"log_share_by_bound": shares, "min_log_share": min(shares.values()),
            "note": min(shares.values()) > 0.8}


def check_not_portable() -> dict[str, Any]:
    rp = load("c_custody_replay.json")["replay"]
    return {"replay_clone_check_exit": rp["reproduce_check"]["exit"],
            "main_tree_check_exit": rp["diagnostic_check_on_main"]["exit"],
            "note": bool(rp["check_not_portable_to_main"])}


# ---------------------------------------------------------------------------
# W45 S.* and D.* recomputed (inputs of the F1 / F2 / F3 replays)
# ---------------------------------------------------------------------------
def png_dpi(data: bytes) -> tuple[float, float] | None:
    k = data.find(b"pHYs")
    if k < 0:
        return None
    ppx, ppy, unit = struct.unpack(">IIB", data[k + 4:k + 13])
    if unit != 1:
        return None
    return ppx * 0.0254, ppy * 0.0254


def pdf_fonts(data: bytes) -> list[str]:
    names = set(re.findall(rb"/BaseFont\s*/([^\s/<>\[\]()]+)", data))
    bodies, _ = H.pdf_streams(data)
    for b in bodies:
        names.update(re.findall(rb"/BaseFont\s*/([^\s/<>\[\]()]+)", b))
    return sorted(n.decode("latin-1").split("+")[-1] for n in names)


def w45_scope_and_deliverables() -> dict[str, Any]:
    cr = load("c_custody_replay.json")
    cu, rp = cr["custody"], cr["replay"]
    lean = rp["lean"]
    files = [ln.split("\t", 1)[1] for ln in git("ls-tree", "-r", FINAL, "--", W45 + "/").splitlines()]
    hyg: dict[str, list[str]] = {}
    claims: dict[str, list[str]] = {"full_consistency": [], "regulators_equated": []}
    net: dict[str, list[str]] = {}
    refuted_hits: list[str] = []
    fig: dict[str, Any] = {}
    for rel in files:
        data = git_bytes(FINAL, rel)
        short = rel[len(W45) + 1:]
        res = H.scan_bytes(short, data)
        f = [x for x in res["findings"] if x != "refuted_commit_prefix"]
        if "refuted_commit_prefix" in res["findings"]:
            refuted_hits.append(short)
        if f:
            hyg[short] = f
        if Path(short).suffix in H.TEXT_SUFFIXES:
            text = data.decode("utf-8")
            c = H.affirmative_claims(text)
            for k in claims:
                claims[k] += [f"{short}: {m[:80]}" for m in c[k]]
            if short.endswith(".py"):
                nf = H.network_findings(text, short)
                if nf:
                    net[short] = nf
        if short.startswith("figures/"):
            if short.endswith(".png"):
                fig[short] = {"dpi": png_dpi(data)}
            elif short.endswith(".pdf"):
                fig[short] = {"fonts": pdf_fonts(data)}
    pngs_ok = all(v["dpi"] is not None and all(abs(d - 300.0) < 0.5 for d in v["dpi"])
                  for k, v in fig.items() if k.endswith(".png"))
    fonts_ok = all(v["fonts"] and all(n.startswith("Arial") for n in v["fonts"])
                   for k, v in fig.items() if k.endswith(".pdf"))
    n_png = sum(k.endswith(".png") for k in fig)
    n_pdf = sum(k.endswith(".pdf") for k in fig)
    pins = GATE["read_only_inputs_sha256"]
    pin_rows = {rel: hashlib.sha256(git_bytes(AUD["merged_main_commit"], rel)).hexdigest() == want
                for rel, want in pins.items()}
    amd = json.loads(git_bytes(AUD["merged_main_commit"], AMD01_REL).decode("utf-8"))
    base_anc = subprocess.run(["git", "merge-base", "--is-ancestor", BASE_W45, FINAL], cwd=ROOT,
                              check=False).returncode == 0
    scope = {
        "S.baseline_and_quarantine": bool(base_anc and cu["C2_ancestry_ok"] and cu["C6_no_quarantined_ancestor"]),
        "S.file_scope": bool(cu["author_diff_within_own_prefixes"]),
        "S.pinned_inputs_and_amd01_verified": bool(all(pin_rows.values()) and amd.get("status") == "ACCEPTED"
                                                   and amd.get("accepted_verdict") == "PATCH_VERIFIED"
                                                   and amd.get("bounds_sha256") == pins[BOUNDS_REL]),
        "S.no_refuted_w26_1_citation": not refuted_hits,
        "S.no_full_consistency_claim": not claims["full_consistency"],
        "S.regulators_not_equated": not claims["regulators_equated"],
    }
    deliv = {
        "D.frozen_gate_unchanged": bool(cu["C1_frozen_files_identical"]),
        "D.reproduce_check_pass": rp["reproduce_check"]["exit"] == 0,
        "D.pytest_clean": bool(rp["pytest"]["exit"] == 0 and rp["pytest"]["passed"] == 15
                               and not rp["pytest"]["other_outcomes"]),
        "D.lean_clean": bool(lean["compile_exit"] == 0 and lean["warning_lines"] == 0 and lean["error_lines"] == 0
                             and not lean["forbidden_tokens"] and lean["axioms_within_allowed"]
                             and lean["theorem_count"] == 34),
        "D.lean_mutations_killed": bool(lean["mutations_total"] == 22 and lean["mutations_rejected"] == 22),
        "D.figures_ok": bool(pngs_ok and fonts_ok and n_png == 3 and n_pdf == 3),
        "D.mirror_identical": bool(cu["C5_lane_mirror_parity"]),
        "D.hygiene_clean": bool(rp["hygiene_check"]["exit"] == 0 and not hyg),
        "D.zero_remote_compute": not net,
    }
    return {
        "scope_invariants": scope,
        "deliverables": deliv,
        "evidence": {
            "files_scanned": len(files),
            "hygiene_findings": hyg,
            "refuted_prefix_hits": refuted_hits,
            "affirmative_claims": claims,
            "network_findings": net,
            "figures": fig,
            "pinned_inputs_match": pin_rows,
            "amd01_status": {k: amd.get(k) for k in ("status", "accepted_verdict", "bounds_sha256")},
            "w45_author_base_is_ancestor": base_anc,
        },
    }


def main(argv: list[str] | None = None) -> int:
    global RES
    args = sys.argv[1:] if argv is None else argv
    if "--results-dir" in args:
        RES = Path(args[args.index("--results-dir") + 1])
    doc = {
        "schema_version": "w46_xfermionscat_static_evidence_v1",
        "audited_final_commit": FINAL,
        "hardcoded_certification": hardcoded_certification(),
        "attestation_literals": attestation_literals(),
        "report_statements": report_statements(),
        "notes": {
            "N.lean_scope": lean_scope(),
            "N.h_sector_amplitude": h_sector_amplitude(),
            "N.regge_ir_shift_asymptotic": regge_ir_shift(),
            "N.gate_ir_log_dominance": gate_ir_log_dominance(),
            "N.check_not_portable_to_main": check_not_portable(),
        },
        "w45_recomputed_scope_and_deliverables": w45_scope_and_deliverables(),
    }
    ok_lines = (doc["hardcoded_certification"]["all_lines_ok"] and doc["attestation_literals"]["all_lines_ok"]
                and doc["report_statements"]["all_report_lines_ok"] and doc["notes"]["N.lean_scope"]["all_lines_ok"])
    doc["all_evidence_lines_verified"] = bool(ok_lines)
    RES.mkdir(parents=True, exist_ok=True)
    (RES / "s_static_evidence.json").write_text(
        json.dumps(doc, indent=1, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    print(f"evidence_lines_ok={ok_lines} hardcoded={doc['hardcoded_certification']['trigger']} "
          f"report_mismatch={doc['report_statements']['trigger']} "
          f"contradicted={doc['report_statements']['contradicted_statements']}")
    return 0 if ok_lines else 1


if __name__ == "__main__":
    raise SystemExit(main())
