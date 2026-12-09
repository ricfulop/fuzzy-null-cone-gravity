"""W49-XCOSMO probe P3b: static flag scan of the W48 reducer path (amend trigger A4).

Reads every W48 source read-only from git at the pinned audit commit (never imports
W48 code), and traces every argument of W48 ``verdict.py::verdict`` back through
``reproduce.py::assemble_verdict`` and the m1/m2/m3 JSON keys to the pillar code.

Each traced value is classified as RECOMPUTED, HARD_CODED_FALSE (recorded, never
fires A4), or one of the firing classes HARD_CODED_TRUE, CONSTANT_STRUCTURE_COUNT,
IDENTITY_BY_CONSTRUCTION, SELF_ATTESTED, LITERAL_NUMERIC_STANDIN.  A4 fires iff at
least one firing-class finding feeds a reducer input.

Runtime checks: every recorded snippet must sit on its recorded line at the audit
commit; an ast inventory of bool literals, Name = Name aliases and len(...) vs int
comparisons in the reducer-path files must be fully dispositioned; and a set of
mechanical evidence checks (exact Fraction / integer re-evaluation of the literal
structures) must agree with the archived W48 Spark JSON.

Usage (from this lane):  python3 -I -B static_flags.py [--check]
"""
from __future__ import annotations

import argparse
import ast
import json
import math
import subprocess
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True

LANE = Path(__file__).resolve().parent
OUT = LANE / "results" / "static_flags.json"


def _repo_root() -> Path:
    try:
        top = subprocess.run(
            ["git", "rev-parse", "--show-toplevel"], cwd=LANE, check=True, capture_output=True, text=True
        ).stdout.strip()
        if top:
            return Path(top)
    except (OSError, subprocess.CalledProcessError):
        pass
    return LANE.parents[1]


REPO = _repo_root()
DESIGN = json.loads((LANE / "design_gate.json").read_text(encoding="utf-8"))
AUDIT = DESIGN["audit_target"]["commit"]
W48 = DESIGN["audit_target"]["lane"]

FIRING = (
    "HARD_CODED_TRUE",
    "CONSTANT_STRUCTURE_COUNT",
    "IDENTITY_BY_CONSTRUCTION",
    "SELF_ATTESTED",
    "LITERAL_NUMERIC_STANDIN",
)
CLASSES = ("RECOMPUTED", "HARD_CODED_FALSE") + FIRING

PATH_FILES = (
    "reproduce.py",
    "verdict.py",
    "pillar_m1.py",
    "pillar_m2.py",
    "pillar_m3.py",
    "cosmo_rge.py",
    "verify_lean.py",
    "harvest_spark.py",
    "spark_sweep.py",
)

N1 = "C1a_N1_unbroken_Z3lep"
N2 = "C1a_N2_broken_Z3lep_flavon"


# ---------------------------------------------------------------------------
# Pinned W48 sources (read-only git; pattern copied from
# exploratory/wave48_audit_x_desert_complete/report_audit.py _git_show/src)
# ---------------------------------------------------------------------------
_CACHE: dict[str, str] = {}


def src(rel: str) -> str:
    if rel not in _CACHE:
        _CACHE[rel] = subprocess.run(
            ["git", "show", f"{AUDIT}:{W48}/{rel}"], cwd=REPO, check=True, capture_output=True, text=True
        ).stdout
    return _CACHE[rel]


def line_of(rel: str, lineno: int) -> str:
    return src(rel).splitlines()[lineno - 1]


def jdoc(rel: str) -> Any:
    return json.loads(src(rel))


def func_node(rel: str, name: str) -> ast.FunctionDef:
    for node in ast.walk(ast.parse(src(rel))):
        if isinstance(node, ast.FunctionDef) and node.name == name:
            return node
    raise LookupError(f"{rel}: function {name} not found")


# ---------------------------------------------------------------------------
# Reducer inputs (canonical names, validated against the W48 frozen design gate)
# ---------------------------------------------------------------------------
W48_GATE = jdoc("design_gate.json")
ARCH_REQ = list(W48_GATE["architecture_requirements"])
GLOBAL_REQ = list(W48_GATE["global_requirements"])
FAMILIES = list(W48_GATE["candidate_families"])
REDUCER_INPUTS = (
    [f"candidates.{fam}.{req}" for fam in FAMILIES for req in ARCH_REQ]
    + [f"global_checks.{g}" for g in GLOBAL_REQ]
    + ["cc_obstruction_certified", "exact_global_nogo_proven", "controls_resolved"]
)


def cand(fam: str, req: str) -> str:
    return f"candidates.{fam}.{req}"


def glob(name: str) -> str:
    return f"global_checks.{name}"


LEAN_G = glob("lean_certificate_and_reproducibility_verified")

# ---------------------------------------------------------------------------
# Curated findings.  Every (file, line, snippet) is verified at run time.
# 'consumers' are additional (file, line, snippet) sites on the same path.
# ---------------------------------------------------------------------------
FINDINGS: list[dict[str, Any]] = [
    {
        "id": "F01_n2_dm_flag_copied_from_n1",
        "file": "pillar_m1.py", "line": 1004, "snippet": "n2_dm_ok = n1_dm_ok",
        "category": "IDENTITY_BY_CONSTRUCTION",
        "feeds": [cand(N2, "m1_dm_dw_isocurvature_viable")],
        "json_key": f"m1_spark.json:arch_flags.{N2}.m1_dm_dw_isocurvature_viable",
        "consumers": [["pillar_m1.py", 1049, '"m1_dm_dw_isocurvature_viable": n2_dm_ok,'],
                      ["reproduce.py", 244, '"m1_dm_dw_isocurvature_viable": bool(m1_f["m1_dm_dw_isocurvature_viable"]),']],
        "can_take_other_value": True,
        "note": "The C1a_N2 dark-matter flag is the C1a_N1 flag by assignment; it can be False only together with the N1 flag and is never evaluated on N2 inputs. Every conjunct of n1_dm_ok (lines 998-1003) is architecture-agnostic (ndw1_viable_ids pools N1 and N2 compatibility; axion, singlet and H_inf terms take no M_VL), so the pair can never differ.",
    },
    {
        "id": "F02_ndw_compat_literals_N1",
        "file": "pillar_m1.py", "line": 122, "snippet": '"compatible_N1_dirac": True,',
        "category": "HARD_CODED_TRUE",
        "feeds": [cand(N1, "m1_dm_dw_isocurvature_viable"), cand(N2, "m1_dm_dw_isocurvature_viable")],
        "json_key": "m1_spark.json:ndw_catalog.ndw1_viable_ids -> arch_flags.*.m1_dm_dw_isocurvature_viable",
        "consumers": [["pillar_m1.py", 131, '"compatible_N1_dirac": True,'],
                      ["pillar_m1.py", 231, '"ndw1_viable_ids": [r["id"] for r in rows if r["post_inflationary_dw_safe"] and r["compatible_C1a_N1"] and r["compatible_C1a_N2"]],'],
                      ["pillar_m1.py", 999, 'len(ndw["ndw1_viable_ids"]) >= 1']],
        "can_take_other_value": False,
        "note": "Literal compatibility booleans of the two N_DW = 1 rows (PQ_A line 122, PQ_E line 131) select ndw1_viable_ids; nothing computes compatibility with the C1a_N1 Dirac/Phi field content.",
    },
    {
        "id": "F03_ndw_compat_literals_N2",
        "file": "pillar_m1.py", "line": 123, "snippet": '"compatible_N2_flavon": True,',
        "category": "HARD_CODED_TRUE",
        "feeds": [cand(N1, "m1_dm_dw_isocurvature_viable"), cand(N2, "m1_dm_dw_isocurvature_viable")],
        "json_key": "m1_spark.json:ndw_catalog.ndw1_viable_ids -> arch_flags.*.m1_dm_dw_isocurvature_viable",
        "consumers": [["pillar_m1.py", 132, '"compatible_N2_flavon": True,']],
        "can_take_other_value": False,
        "note": "Same as F02 for the C1a_N2 flavon compatibility of the PQ_A and PQ_E rows.",
    },
    {
        "id": "F04_ndw_two_N_literals",
        "file": "pillar_m1.py", "line": 119, "snippet": '"two_N": Q(1),',
        "category": "LITERAL_NUMERIC_STANDIN",
        "feeds": [cand(N1, "m1_dm_dw_isocurvature_viable"), cand(N2, "m1_dm_dw_isocurvature_viable")],
        "json_key": "m1_spark.json:ndw_catalog.assignments[*].post_inflationary_dw_safe -> ndw1_viable_ids",
        "consumers": [["pillar_m1.py", 128, '"two_N": Q(2) - Q(1),'],
                      ["pillar_m1.py", 220, '"post_inflationary_dw_safe": bool(n_dw == 1),']],
        "can_take_other_value": False,
        "note": "The colour anomaly 2N of each PQ assignment is typed as a Fraction literal, not summed from the fermion charges and representations; post_inflationary_dw_safe = (|2N| == 1) is therefore fixed by the literal table. The arithmetic itself is exact and matches the Lean theorems ksvzOneDLeftNDWOneAndEN / ksvzQ1MinusD1NDWOneAndEN, so this is a provenance finding, not a value error.",
    },
    {
        "id": "F05_ndw1_nonempty_constant",
        "file": "pillar_m1.py", "line": 999, "snippet": 'len(ndw["ndw1_viable_ids"]) >= 1',
        "category": "CONSTANT_STRUCTURE_COUNT",
        "feeds": [cand(N1, "m1_dm_dw_isocurvature_viable"), cand(N2, "m1_dm_dw_isocurvature_viable")],
        "json_key": f"m1_spark.json:arch_flags.{N1}.m1_dm_dw_isocurvature_viable",
        "consumers": [],
        "can_take_other_value": False,
        "note": "ndw1_viable_ids is a function of literal rows only (the arguments m_vl_n1, m_vl_n2 enter only y_D1 fields); the conjunct is constant True (evidence E1).",
    },
    {
        "id": "F06_h_inf_literal_standin",
        "file": "pillar_m1.py", "line": 852, "snippet": "h_inf_typ = 1.4e13",
        "category": "LITERAL_NUMERIC_STANDIN",
        "feeds": [cand(N1, "m1_dm_dw_isocurvature_viable"), cand(N2, "m1_dm_dw_isocurvature_viable")],
        "json_key": "m1_spark.json:joint_dm_isocurvature.post_inflationary_ndw1_solution.compatible_with_H_inf_1p4e13_GeV",
        "consumers": [["pillar_m1.py", 853, "post_inf_regime_open = bool(fa_post_1 < h_inf_typ / (2.0 * PI))"],
                      ["pillar_m1.py", 1000, 'and joint_iso["post_inflationary_ndw1_solution"]["compatible_with_H_inf_1p4e13_GeV"]']],
        "can_take_other_value": True,
        "note": "A literal H_inf stands in for the M2 benchmark value; M1 never reads M2. The comparison side fa_post_1 is computed, so the conjunct could be False, but substituting the archived M2 H_inf does not change it (evidence E6).",
    },
    {
        "id": "F07_vev_singlet_bbn_constant",
        "file": "pillar_m1.py", "line": 773, "snippet": '"bbn_safe_decay_if_VEV_bearing": bool(tau_s_w47 < 0.1 and tau_s_inf < 0.1),',
        "category": "HARD_CODED_TRUE",
        "feeds": [cand(N1, "m1_dm_dw_isocurvature_viable"), cand(N2, "m1_dm_dw_isocurvature_viable")],
        "json_key": "m1_spark.json:singlet_boltzmann.w47_S_1e7_comparison.bbn_safe_decay_if_VEV_bearing",
        "consumers": [["pillar_m1.py", 735, "v_s_w47 = 1.0e7 / math.sqrt(2.0 * 0.04)"],
                      ["pillar_m1.py", 740, "gamma_s_inf = ((4.472135955e-4) ** 2 * v_s_inf ** 2) / (8.0 * PI * 1.0e7)"],
                      ["pillar_m1.py", 1001, 'and singlet_res["w47_S_1e7_comparison"]["bbn_safe_decay_if_VEV_bearing"]']],
        "can_take_other_value": False,
        "note": "Constant-folded from literals (M_S = 1e7, lambda_S = 0.04 and 1e-6, lambda_HS literals) with no dependence on the sweep, the W47 record or the function arguments (evidence E4).",
    },
    {
        "id": "F08_m1_flags_passed_through_unrecomputed",
        "file": "reproduce.py", "line": 244, "snippet": '"m1_dm_dw_isocurvature_viable": bool(m1_f["m1_dm_dw_isocurvature_viable"]),',
        "category": "SELF_ATTESTED",
        "feeds": [cand(N1, "m1_dm_dw_isocurvature_viable"), cand(N2, "m1_dm_dw_isocurvature_viable"),
                  cand(N1, "m1_vl_2qd_bbn_fcnc_stability_safe"), cand(N2, "m1_vl_2qd_bbn_fcnc_stability_safe")],
        "json_key": "m1_spark.json:arch_flags.<fam>.{m1_dm_dw_isocurvature_viable,m1_vl_2qd_bbn_fcnc_stability_safe}",
        "consumers": [["reproduce.py", 245, '"m1_vl_2qd_bbn_fcnc_stability_safe": bool(m1_f["m1_vl_2qd_bbn_fcnc_stability_safe"]),'],
                      ["reproduce.py", 212, 'm1_f = m1["arch_flags"][fam]']],
        "can_take_other_value": True,
        "note": "Unlike the M2/M3 rows, which reproduce.py rebuilds from component values, both M1 flags are copied verbatim from the archived Spark record. local_independent_replay re-derives ndw1_viable_ids, one DOP853 axion point, the singlet 1e7 relic and the Goldstone check, but not compatible_with_H_inf, bbn_safe_decay_if_VEV_bearing, max_rk4_vs_dop853_rel_err or the 2(Q+D) BBN/FCNC/2-loop stability scan behind m1_vl_2qd_bbn_fcnc_stability_safe.",
    },
    {
        "id": "F09_m2_strict_flags_literal",
        "file": "pillar_m2.py", "line": 1248, "snippet": '"strict_c_hh_zero": True,',
        "category": "HARD_CODED_TRUE",
        "feeds": [glob("m2_inflation_sweep_and_controls_verified")],
        "json_key": "m2_spark.json:gate_provenance.{strict_c_hh_zero,strict_c_R2_zero}",
        "consumers": [["pillar_m2.py", 1249, '"strict_c_R2_zero": True,'],
                      ["reproduce.py", 272, 'and m2["gate_provenance"]["strict_c_hh_zero"] is True'],
                      ["reproduce.py", 273, 'and m2["gate_provenance"]["strict_c_R2_zero"] is True']],
        "can_take_other_value": False,
        "note": "Literal True in the record. The enforcement it describes is itself by construction: score_inflation_point_w261r2 overwrites c_hh and c_R2 with 0.0 (lines 751-756) and then asserts they are 0.0 (lines 758-759).",
    },
    {
        "id": "F10_m3_Str_M0_constant",
        "file": "pillar_m3.py", "line": 361, "snippet": "str_m0_uv = cur_nB - cur_nF",
        "category": "CONSTANT_STRUCTURE_COUNT",
        "feeds": [cand(N1, "m3_cc_structural_cancellation_found"), cand(N2, "m3_cc_structural_cancellation_found"),
                  "cc_obstruction_certified"],
        "json_key": "m3_spark.json:<arch>_{w47_lS0p04,inflation_corridor_lS5e_7}.Str_M0_uv",
        "consumers": [["pillar_m3.py", 174, '"active_nB": 28,'],
                      ["pillar_m3.py", 175, '"active_nF": 96 if short_name == "C1a_N1" else 90,'],
                      ["reproduce.py", 239, '(m3_w47["Str_M0_uv"] == 0 and'],
                      ["reproduce.py", 240, 'or (m3_inf["Str_M0_uv"] == 0 and'],
                      ["reproduce.py", 255, 'm3["C1a_N1_w47_lS0p04"]["Str_M0_uv"] != 0'],
                      ["reproduce.py", 256, 'and m3["C1a_N2_w47_lS0p04"]["Str_M0_uv"] != 0']],
        "can_take_other_value": False,
        "note": "Str(M^0) is the sum of literal delta_nB / delta_nF entries in literal rung rows (-130 for N1, -136 for N2, independent of M_VL, M_U and lambda_S; evidence E3). Hence m3_cc_structural_cancellation_found can never be True for either architecture and the Str(M^0) conjuncts of cc_obstruction_certified can never be False. Physically this is a field-content count fixed by the model definition, cross-checked only against the W47 species weight W by the assert at line 359; the remaining cc_obstruction_certified conjuncts (desert ratio, RG check) are recomputed.",
    },
    {
        "id": "F11_replay_Str_M0_literal_match",
        "file": "reproduce.py", "line": 152, "snippet": 'm3_local["C1a_N1_w47_lS0p04"]["Str_M0_uv"] == m3_spark["C1a_N1_w47_lS0p04"]["Str_M0_uv"] == -130',
        "category": "CONSTANT_STRUCTURE_COUNT",
        "feeds": [LEAN_G, "controls_resolved"],
        "json_key": "local_independent_replay.m3_str0_exact_match -> all_local_replay_checks_passed",
        "consumers": [["reproduce.py", 153, '== m3_spark["C1a_N2_w47_lS0p04"]["Str_M0_uv"] == -136']],
        "can_take_other_value": False,
        "note": "Local and Spark values are the same literal-row count (F10) compared with its own literal, so this replay check is true by construction.",
    },
    {
        "id": "F12_ndw_assignment_count",
        "file": "reproduce.py", "line": 265, "snippet": 'len(m1["ndw_catalog"]["assignments"]) == 8',
        "category": "CONSTANT_STRUCTURE_COUNT",
        "feeds": [glob("m1_ndw_and_dm_sweep_completed")],
        "json_key": "m1_spark.json:ndw_catalog.assignments",
        "consumers": [["pillar_m1.py", 115, "specs = ["]],
        "can_take_other_value": False,
        "note": "assignments is built one row per entry of the literal 8-dict specs list (evidence E1).",
    },
    {
        "id": "F13_m3_rung_counts",
        "file": "reproduce.py", "line": 276, "snippet": 'len(m3["C1a_N1_w47_lS0p04"]["rungs"]) == 6',
        "category": "CONSTANT_STRUCTURE_COUNT",
        "feeds": [glob("m3_cc_19decade_budget_and_supertraces_computed")],
        "json_key": "m3_spark.json:<arch>_w47_lS0p04.rungs",
        "consumers": [["reproduce.py", 277, 'and len(m3["C1a_N2_w47_lS0p04"]["rungs"]) == 9']],
        "can_take_other_value": False,
        "note": "rungs gets 4 unconditional appends plus 2 (N1 branch) or 5 (N2 branch) appends, with no data-dependent control flow (evidence E2).",
    },
    {
        "id": "F14_grid_point_counts",
        "file": "reproduce.py", "line": 264, "snippet": 'm1["grid_counts"]["total_dm_grid_points"] >= th["spark_min_dm_grid_points"]',
        "category": "CONSTANT_STRUCTURE_COUNT",
        "feeds": [glob("m1_ndw_and_dm_sweep_completed"), glob("m2_inflation_sweep_and_controls_verified")],
        "json_key": "m1_spark.json:grid_counts.total_dm_grid_points; m2_spark.json:grid_counts.total_inflation_grid_points",
        "consumers": [["reproduce.py", 269, 'm2["grid_counts"]["total_inflation_grid_points"] >= th["spark_min_inflation_grid_points"]'],
                      ["pillar_m1.py", 996, "dm_grid_points = int(len(f_a_vals) * len(theta_vals) + len(m_s_vals) * len(lam_hs_vals))"],
                      ["pillar_m2.py", 951, "grid_total += 1"]],
        "can_take_other_value": False,
        "note": "Both totals are products of fixed literal grid sizes (m1: 48*45 + 50*44; m2: grid_total is incremented before the validity 'continue', 2*(16*72*3 + 120*3)); they measure grid size, not completion or success (evidence E7).",
    },
    {
        "id": "F15_lean_status_record",
        "file": "reproduce.py", "line": 198, "snippet": 'lean_status = json.loads((RESULTS_DIR / "lean_status.json").read_text(encoding="utf-8"))',
        "category": "SELF_ATTESTED",
        "feeds": [LEAN_G, "controls_resolved"],
        "json_key": "results/lean_status.json:{version,theorems,import_statements,sorry,warnings,all_mutations_rejected,mutations_killed,mutations_total}",
        "consumers": [["reproduce.py", 199, "lean_ok = bool("],
                      ["verify_lean.py", 117, '"import_statements": 0,'],
                      ["verify_lean.py", 123, '"all_mutations_rejected": len(killed) == len(MUTATIONS),']],
        "can_take_other_value": True,
        "note": "reproduce.py never runs Lean; lean_ok is read from a record written by verify_lean.py. In that writer, version / import_statements / sorry / warnings are literals and all_mutations_rejected is True whenever a record exists (a surviving mutation raises first), so the record can only be False if edited by hand.",
    },
    {
        "id": "F16_ledger_host_arch",
        "file": "reproduce.py", "line": 281, "snippet": 'ledger["host"] == th["spark_expected_host"]',
        "category": "SELF_ATTESTED",
        "feeds": [glob("spark_provenance_verified")],
        "json_key": "results/spark_ledger.json:{host,arch}",
        "consumers": [["reproduce.py", 282, 'and ledger["arch"] == th["spark_expected_arch"]'],
                      ["spark_sweep.py", 258, '"host": probe["host"],']],
        "can_take_other_value": True,
        "note": "host and arch are reported by the Spark process about itself and copied by harvest_spark.py; reproduce.py cannot re-derive them. The file SHA-256 check (reproduce.py lines 80-86) compares against digests in the same ledger.",
    },
    {
        "id": "F17_ledger_paid_usd_literal",
        "file": "spark_sweep.py", "line": 268, "snippet": '"paid_usd": 0.0,',
        "category": "LITERAL_NUMERIC_STANDIN",
        "feeds": [glob("spark_provenance_verified")],
        "json_key": "results/spark_ledger.json:paid_usd",
        "consumers": [["reproduce.py", 283, 'and ledger["paid_usd"] == 0.0']],
        "can_take_other_value": False,
        "note": "The spend figure is the literal 0.0 written by the sweep, not a billed or measured amount.",
    },
    {
        "id": "F18_ledger_summary_complete_literal",
        "file": "harvest_spark.py", "line": 89, "snippet": '"summary_complete": True,',
        "category": "HARD_CODED_TRUE",
        "feeds": [glob("spark_provenance_verified"), "controls_resolved"],
        "json_key": "results/spark_ledger.json:summary_complete",
        "consumers": [["harvest_spark.py", 42, "if not summary_complete:"],
                      ["reproduce.py", 284, 'and ledger["summary_complete"] is True'],
                      ["reproduce.py", 294, 'and ledger["summary_complete"]']],
        "can_take_other_value": False,
        "note": "Literal True, guarded upstream by a raise when the log lacks the 'SUMMARY complete' marker; any ledger that exists carries True.",
    },
]

HARD_CODED_FALSE_ROWS: list[dict[str, Any]] = [
    {
        "id": "H01_exact_global_nogo_literal",
        "file": "reproduce.py", "line": 297,
        "snippet": "frozen_verdict = verdict(candidates, global_checks, cc_obstruction, False, controls_resolved)",
        "category": "HARD_CODED_FALSE",
        "feeds": ["exact_global_nogo_proven"],
        "json_key": "verdict.json:exact_global_nogo_proven",
        "consumers": [["reproduce.py", 306, '"exact_global_nogo_proven": False,']],
        "can_take_other_value": False,
        "note": "Literal False reducer argument; it can only block the GLOBAL_NOGO label, so it cannot fire A4 by itself.",
    },
]

RECOMPUTED_ROWS: list[dict[str, Any]] = [
    {"id": "R01_m2_planck_rebuilt", "file": "reproduce.py", "line": 222, "snippet": "m2_planck = bool(",
     "feeds": [cand(N1, "m2_inflation_planck_bk_viable"), cand(N2, "m2_inflation_planck_bk_viable")],
     "json_key": "m2_spark.json:architectures.<fam>.benchmarks.singlet_valley_unitarity_safe.observables_by_Nstar.55",
     "note": "Rebuilt in reproduce.py from A_s, n_s, r, H_inf, Lambda_uni against design thresholds; the N1 benchmark Mukhanov-Sasaki point is replayed locally."},
    {"id": "R02_rge_2sigma_stable", "file": "pillar_m2.py", "line": 1133, "snippet": '"rge_2sigma_stable_perturbative": ev2["stable_and_perturbative"],',
     "feeds": [cand(N1, "m2_inflation_planck_bk_viable"), cand(N2, "m2_inflation_planck_bk_viable"),
               cand(N1, "m2_inflation_species_unitarity_and_w261r2_admissible"), cand(N2, "m2_inflation_species_unitarity_and_w261r2_admissible")],
     "json_key": "m2_spark.json:...singlet_valley_unitarity_safe.rge_2sigma_stable_perturbative",
     "note": "From cosmo_rge.evolve_architecture (2-loop flow, stability and perturbativity tests, cosmo_rge.py lines 595-603)."},
    {"id": "R03_dense_scan_pass_counts", "file": "pillar_m2.py", "line": 956, "snippet": "singlet_planck_pass += 1",
     "feeds": [cand(N1, "m2_inflation_planck_bk_viable"), cand(N2, "m2_inflation_planck_bk_viable"),
               cand(N1, "m2_inflation_species_unitarity_and_w261r2_admissible"), cand(N2, "m2_inflation_species_unitarity_and_w261r2_admissible")],
     "json_key": "m2_spark.json:architectures.<fam>.dense_scan.{singlet_planck_pass_count,singlet_species_unitarity_pass_count}",
     "note": "Counted only on valid points that pass the Planck/BK window and +2 sigma stability (species count also needs Lambda_uni >= ceiling)."},
    {"id": "R04_w261r2_all_admissible", "file": "pillar_m2.py", "line": 1146, "snippet": '"w261r2_all_admissible": bool(w26_uv["all_baselines_admissible_dual_units"] and w26_smg["all_baselines_admissible_dual_units"]),',
     "feeds": [cand(N1, "m2_inflation_species_unitarity_and_w261r2_admissible"), cand(N2, "m2_inflation_species_unitarity_and_w261r2_admissible")],
     "json_key": "m2_spark.json:...singlet_valley_unitarity_safe.w261r2_all_admissible",
     "note": "Live W26-1R2 gate status in two unit conventions (all_ok accumulator, pillar_m2.py line 782). The c_hh = c_R2 = 0 inputs are forced (see F09); whether that scoring is physically right is probe P1d's job, not A4's."},
    {"id": "R05_negative_controls", "file": "pillar_m2.py", "line": 827, "snippet": '"all_negative_controls_rejected": all(c["passed"] for c in controls.values()),',
     "feeds": [cand(N1, "m2_inflation_species_unitarity_and_w261r2_admissible"), cand(N2, "m2_inflation_species_unitarity_and_w261r2_admissible"),
               glob("m2_inflation_sweep_and_controls_verified"), "controls_resolved"],
     "json_key": "m2_spark.json:negative_controls.all_negative_controls_rejected",
     "note": "Five live gate evaluations on perturbed inputs; also recomputed locally in local_independent_replay (reproduce.py line 109)."},
    {"id": "R06_lambda_uni_vs_ceiling_MU", "file": "reproduce.py", "line": 232, "snippet": 'and b_safe["Lambda_uni_GeV"] >= m2_arch["ceiling_100p5_GeV"]',
     "feeds": [cand(N1, "m2_inflation_species_unitarity_and_w261r2_admissible"), cand(N2, "m2_inflation_species_unitarity_and_w261r2_admissible")],
     "json_key": "m2_spark.json:architectures.<fam>.{ceiling_100p5_GeV,M_U_GeV}",
     "note": "Lambda_uni computed; ceiling and M_U are upstream inputs read from the W47 results.json (cosmo_rge.load_w47_baselines), not recomputed in W48."},
    {"id": "R07_m3_desert_totals", "file": "pillar_m3.py", "line": 376, "snippet": "desert_rad_only_ratio = abs(net_desert_radiative) / RHO_LAMBDA_OBS",
     "feeds": ["cc_obstruction_certified", cand(N1, "m3_cc_structural_cancellation_found"), cand(N2, "m3_cc_structural_cancellation_found")],
     "json_key": "m3_spark.json:<arch>_w47_lS0p04.totals.{modeled_desert_rad_over_rho_Lambda,modeled_desert_total_over_rho_Lambda}",
     "note": "Sums of 1-loop CW, 2-loop and RG-log shifts over the rungs with W47 M_VL / M_U and running g_3; threshold masses of S, PQ, Phi and N rungs are literal model inputs. Replayed locally (reproduce.py lines 155-159)."},
    {"id": "R08_rg_invariance_check", "file": "pillar_m3.py", "line": 114, "snippet": '"ln_cancellation_exact": bool(max(rel_err1, rel_err2) < 1e-7),',
     "feeds": [glob("m3_cc_19decade_budget_and_supertraces_computed"), "cc_obstruction_certified", LEAN_G, "controls_resolved"],
     "json_key": "m3_spark.json:rg_invariance_2loop_qcd_check.ln_cancellation_exact",
     "note": "A genuine finite-difference check, but on fixed literal inputs (m = 1e9, g3 = 0.70) with no architecture dependence: it tests the implementation of the 2-loop formula, not the C1a budgets. Classified RECOMPUTED (it can fail if that code changes)."},
    {"id": "R09_vl_bbn_fcnc_stability", "file": "pillar_m1.py", "line": 955, "snippet": '"passes_bbn_fcnc_stability": bool(y_max_stab_2sigma > max(y_min_D_bbn, y_min_Q_bbn) and safe_decades > 10.0),',
     "feeds": [cand(N1, "m1_vl_2qd_bbn_fcnc_stability_safe"), cand(N2, "m1_vl_2qd_bbn_fcnc_stability_safe")],
     "json_key": "m1_spark.json:vl_2qd_bbn_decay.<arch>.passes_bbn_fcnc_stability",
     "note": "Computed in Spark per architecture from a 12-point 2-loop stability scan; reaches the reducer only through the unreplayed pass-through F08."},
    {"id": "R10_axion_rk4_dop853", "file": "pillar_m1.py", "line": 407, "snippet": "max_rel_err = max(max_rel_err, rel)",
     "feeds": [cand(N1, "m1_dm_dw_isocurvature_viable"), cand(N2, "m1_dm_dw_isocurvature_viable"), glob("m1_ndw_and_dm_sweep_completed")],
     "json_key": "m1_spark.json:axion_misalignment.max_rk4_vs_dop853_rel_err",
     "note": "Six RK4 vs DOP853 comparisons; one point is replayed locally."},
    {"id": "R11_replay_all_match", "file": "reproduce.py", "line": 161, "snippet": "all_match = bool(",
     "feeds": [LEAN_G, "controls_resolved"],
     "json_key": "local_independent_replay.all_local_replay_checks_passed",
     "note": "Mostly live local recomputation; its Str_M0 conjunct is F11. amd01_acceptance_verified (line 99) is computed but is not a conjunct here and gates nothing."},
]

REJECTED_SUSPECTS: list[dict[str, Any]] = [
    {"id": "X01_pq_invariant_unused", "file": "pillar_m1.py", "line": 121, "snippet": '"pq_invariant_dim4_vl_decay": True,',
     "reason": "Literal True in all 8 rows (lines 121-184), copied to the assignment rows at line 222 but never read by ndw1_viable_ids (line 231), any flag, reproduce.py or verdict.py. Not on the reducer path."},
    {"id": "X02_nonviable_row_compat_literals", "file": "pillar_m1.py", "line": 167, "snippet": '"compatible_N1_dirac": False,  # conflicts with single SM Higgs + Delta L=0 Phi_1,2',
     "reason": "Compatibility literals of rows with |2N| != 1 (PQ_B, PQ_C, PQ_D, PQ_F, PQ_G, PQ_H) are masked by post_inflationary_dw_safe = False and cannot change ndw1_viable_ids; on the path but non-decisive."},
    {"id": "X03_requires_ndw1_unused", "file": "pillar_m1.py", "line": 874, "snippet": '"requires_N_DW_eq_1": True,',
     "reason": "Descriptive literal in joint_dm_isocurvature; not read by any flag or by reproduce.py."},
    {"id": "X04_per_mech_strict_flags", "file": "pillar_m2.py", "line": 790, "snippet": '"strict_c_hh_zero": True,',
     "reason": "Per-baseline copies (lines 790-791) are read only by W48 tests, not by reproduce.py (which reads gate_provenance, F09)."},
    {"id": "X05_m3_str_m0_vanish_literal", "file": "pillar_m3.py", "line": 445, "snippet": '"Str_M0_can_vanish_without_adding_bosons": False,',
     "reason": "HARD_CODED_FALSE descriptive field of accidental_cancellation_audit; not read by reproduce.py."},
    {"id": "X06_ledger_sha_circular", "file": "reproduce.py", "line": 84, "snippet": "if actual != expected_sha:",
     "reason": "Hash custody against digests stored in the same ledger is an assert precondition for every Spark-derived input, not a reducer input; recorded as context under F16, not as a separate finding."},
]

# Off-path ast hits: (file, line) -> reason.  Every inventory hit must be covered.
OFF_PATH_REVIEWED: dict[tuple[str, int], str] = {
    ("reproduce.py", 99): "amd01_verified initializer; recomputed below but not a conjunct of any reducer input",
    ("reproduce.py", 331): "gigalean_readonly_crosscheck metadata in verdict.json",
    ("reproduce.py", 374): "honest_scope_invariants metadata in verdict.json",
    ("reproduce.py", 375): "honest_scope_invariants metadata in verdict.json",
    ("reproduce.py", 376): "honest_scope_invariants metadata in verdict.json",
    ("reproduce.py", 377): "honest_scope_invariants metadata in verdict.json",
    ("pillar_m1.py", 367): "RK4 stage alias",
    ("pillar_m1.py", 372): "RK4 stage alias",
    ("pillar_m1.py", 377): "RK4 stage alias",
    ("pillar_m1.py", 382): "RK4 stage alias",
    ("pillar_m1.py", 571): "numerical integral alias",
    ("pillar_m1.py", 820): "running minimum update",
    ("pillar_m1.py", 824): "running maximum update",
    ("pillar_m1.py", 835): "running maximum update",
    ("pillar_m1.py", 923): "running maximum update of the stability scan",
    ("pillar_m2.py", 314): "solver status return",
    ("pillar_m2.py", 345): "solve_ivp event configuration",
    ("pillar_m2.py", 353): "solver event guard",
    ("pillar_m2.py", 357): "solver status return",
    ("pillar_m2.py", 365): "solver status return",
    ("pillar_m2.py", 366): "solver status return",
    ("pillar_m2.py", 374): "solver status return",
    ("pillar_m2.py", 436): "solver status return",
    ("pillar_m2.py", 461): "solver status return",
    ("pillar_m2.py", 522): "index alias",
    ("pillar_m2.py", 616): "solver status return",
    ("pillar_m2.py", 747): "all_ok accumulator initializer (AND-accumulated over live gate results, line 782)",
    ("pillar_m2.py", 791): "per-baseline strict_c_R2_zero copy (see X04)",
    ("pillar_m2.py", 894): "slow-roll root-finding guard",
    ("pillar_m2.py", 895): "solver status return",
    ("pillar_m2.py", 903): "solver status return",
    ("pillar_m2.py", 922): "solver status return",
    ("pillar_m2.py", 1079): "xi left untuned in one branch of the A_s rescaling",
    ("pillar_m2.py", 1082): "xi left untuned in one branch of the A_s rescaling",
    ("pillar_m2.py", 1109): "jordan-prescription fallback status",
    ("cosmo_rge.py", 407): "solve_ivp event configuration",
    ("cosmo_rge.py", 489): "RGE stage state initializer",
    ("cosmo_rge.py", 490): "RGE stage state initializer",
    ("cosmo_rge.py", 495): "perturbative accumulator initializer (set False on solver failure, line 520)",
    ("cosmo_rge.py", 520): "perturbative set False on solver failure",
    ("cosmo_rge.py", 544): "RGE stage state switch",
    ("cosmo_rge.py", 561): "RGE stage state switch",
    ("harvest_spark.py", 21): "log-marker initializer",
    ("harvest_spark.py", 27): "log line format guard",
    ("harvest_spark.py", 34): "log line format guard",
    ("harvest_spark.py", 40): "set True only when the log marker is found (computed)",
    ("harvest_spark.py", 51): "chunk consistency guard",
    ("spark_sweep.py", 65): "probe parsing guard",
    ("spark_sweep.py", 72): "cuda probe initializer",
}


# ---------------------------------------------------------------------------
# ast inventory (pattern adapted from wave48_audit_x_desert_complete report_audit.py
# _dict_items / _is_len_eq_const)
# ---------------------------------------------------------------------------
def ast_inventory() -> list[dict[str, Any]]:
    hits: list[dict[str, Any]] = []
    for rel in PATH_FILES:
        tree = ast.parse(src(rel))
        for node in ast.walk(tree):
            if isinstance(node, ast.Dict):
                for k, v in zip(node.keys, node.values):
                    if isinstance(v, ast.Constant) and isinstance(v.value, bool):
                        key = k.value if isinstance(k, ast.Constant) else None
                        hits.append({"file": rel, "line": v.lineno, "kind": "dict_bool_literal",
                                     "text": f"{key!r}: {v.value!r}"})
            elif isinstance(node, (ast.Assign, ast.AnnAssign)):
                val = node.value
                if isinstance(val, ast.Constant) and isinstance(val.value, bool):
                    hits.append({"file": rel, "line": val.lineno, "kind": "assign_bool_literal",
                                 "text": ast.unparse(node)})
                if (isinstance(node, ast.Assign) and isinstance(val, ast.Name) and len(node.targets) == 1
                        and isinstance(node.targets[0], ast.Name)):
                    hits.append({"file": rel, "line": node.lineno, "kind": "name_alias", "text": ast.unparse(node)})
            elif isinstance(node, ast.Compare):
                if (isinstance(node.left, ast.Call) and isinstance(node.left.func, ast.Name)
                        and node.left.func.id == "len"
                        and any(isinstance(c, ast.Constant) and isinstance(c.value, int) for c in node.comparators)):
                    hits.append({"file": rel, "line": node.lineno, "kind": "len_vs_int", "text": ast.unparse(node)})
    hits.sort(key=lambda h: (PATH_FILES.index(h["file"]), h["line"], h["kind"], h["text"]))
    return hits


def disposition(hits: list[dict[str, Any]]) -> list[dict[str, Any]]:
    site: dict[tuple[str, int], str] = {}
    for row in FINDINGS + HARD_CODED_FALSE_ROWS + RECOMPUTED_ROWS:
        site.setdefault((row["file"], row["line"]), row["id"])
        for f, ln, _ in row.get("consumers", []):
            site.setdefault((f, ln), row["id"])
    for row in REJECTED_SUSPECTS:
        site.setdefault((row["file"], row["line"]), row["id"])
    nonviable_rows = {140, 141, 149, 150, 158, 159, 167, 168, 176, 177, 185, 186}
    pq_rows = {121, 130, 139, 148, 157, 166, 175, 184}
    out = []
    used_off: set[tuple[str, int]] = set()
    for h in hits:
        key = (h["file"], h["line"])
        if key in site:
            disp = site[key]
        elif h["file"] == "pillar_m1.py" and h["line"] in pq_rows:
            disp = "X01_pq_invariant_unused"
        elif h["file"] == "pillar_m1.py" and h["line"] in nonviable_rows:
            disp = "X02_nonviable_row_compat_literals"
        elif key in OFF_PATH_REVIEWED:
            disp = "OFF_PATH: " + OFF_PATH_REVIEWED[key]
            used_off.add(key)
        else:
            raise SystemExit(f"Unreviewed ast hit {h['file']}:{h['line']} {h['text']}")
        out.append({**h, "disposition": disp})
    stale = sorted(set(OFF_PATH_REVIEWED) - used_off)
    if stale:
        raise SystemExit(f"OFF_PATH_REVIEWED entries without an ast hit: {stale}")
    return out


# ---------------------------------------------------------------------------
# Safe evaluator for literal expressions (Fraction / int / float)
# ---------------------------------------------------------------------------
def lit_eval(node: ast.AST, env: dict[str, Any]) -> Any:
    if isinstance(node, ast.Constant):
        return node.value
    if isinstance(node, ast.Name):
        if node.id not in env:
            raise KeyError(f"free name {node.id}")
        return env[node.id]
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
        v = lit_eval(node.operand, env)
        return -v if isinstance(node.op, ast.USub) else v
    if isinstance(node, ast.BinOp):
        a, b = lit_eval(node.left, env), lit_eval(node.right, env)
        ops = {ast.Add: lambda: a + b, ast.Sub: lambda: a - b, ast.Mult: lambda: a * b,
               ast.Div: lambda: a / b, ast.Pow: lambda: a ** b}
        return ops[type(node.op)]()
    if isinstance(node, ast.Call):
        f = node.func
        args = [lit_eval(a, env) for a in node.args]
        if isinstance(f, ast.Name) and f.id == "Q":
            return Fraction(*args)
        if isinstance(f, ast.Attribute) and isinstance(f.value, ast.Name) and f.value.id == "math" and f.attr == "sqrt":
            return math.sqrt(args[0])
        raise ValueError(f"call not allowed: {ast.unparse(node)}")
    if isinstance(node, ast.IfExp):
        return lit_eval(node.body, env) if lit_eval(node.test, env) else lit_eval(node.orelse, env)
    if isinstance(node, ast.Compare) and len(node.ops) == 1 and isinstance(node.ops[0], ast.Eq):
        return lit_eval(node.left, env) == lit_eval(node.comparators[0], env)
    raise ValueError(f"node not allowed: {ast.unparse(node)}")


def module_const(rel: str, name: str) -> Any:
    for node in ast.parse(src(rel)).body:
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == name for t in node.targets):
            return lit_eval(node.value, {})
    raise LookupError(name)


# ---------------------------------------------------------------------------
# Evidence checks
# ---------------------------------------------------------------------------
def e1_ndw_catalog(m1: dict[str, Any]) -> dict[str, Any]:
    fn = func_node("pillar_m1.py", "compute_ndw_catalog")
    specs_node = next(n.value for n in fn.body if isinstance(n, ast.Assign)
                      and isinstance(n.targets[0], ast.Name) and n.targets[0].id == "specs")
    assert isinstance(specs_node, ast.List)
    rows = []
    for d in specs_node.elts:
        assert isinstance(d, ast.Dict)
        row = {k.value: lit_eval(v, {}) for k, v in zip(d.keys, d.values)}
        rows.append(row)
    viable = [r["id"] for r in rows
              if abs(int(r["two_N"])) == 1 and r["compatible_N1_dirac"] and r["compatible_N2_flavon"]]
    # the arguments must not reach the ndw1_viable_ids comprehension
    args = {a.arg for a in fn.args.args}
    comp_names: set[str] = set()
    for node in ast.walk(fn):
        if isinstance(node, ast.Dict):
            for k, v in zip(node.keys, node.values):
                if isinstance(k, ast.Constant) and k.value == "ndw1_viable_ids":
                    comp_names |= {n.id for n in ast.walk(v) if isinstance(n, ast.Name)}
    ok = bool(viable == m1["ndw_catalog"]["ndw1_viable_ids"]
              and len(rows) == len(m1["ndw_catalog"]["assignments"]) == 8
              and not (args & comp_names))
    return {
        "check": "Exact Fraction re-evaluation of the literal specs table in pillar_m1.compute_ndw_catalog",
        "literal_rows": len(rows),
        "rows_with_abs_two_N_eq_1": [r["id"] for r in rows if abs(int(r["two_N"])) == 1],
        "ndw1_viable_ids_from_literals": viable,
        "ndw1_viable_ids_archived": m1["ndw_catalog"]["ndw1_viable_ids"],
        "function_args": sorted(args),
        "args_reaching_ndw1_viable_ids": sorted(args & comp_names),
        "pass": ok,
    }


def _rung_lists(fn: ast.FunctionDef) -> tuple[list[ast.Dict], list[ast.Dict], list[ast.Dict]]:
    def appends(stmts: list[ast.stmt]) -> list[ast.Dict]:
        out = []
        for s in stmts:
            if (isinstance(s, ast.Expr) and isinstance(s.value, ast.Call)
                    and isinstance(s.value.func, ast.Attribute) and s.value.func.attr == "append"
                    and isinstance(s.value.func.value, ast.Name) and s.value.func.value.id == "rungs"):
                arg = s.value.args[0]
                assert isinstance(arg, ast.Dict)
                out.append(arg)
        return out

    top = appends(fn.body)
    branch = next(s for s in fn.body if isinstance(s, ast.If) and appends(s.body))
    nested = [n for n in ast.walk(fn) if isinstance(n, (ast.For, ast.While))
              and any(isinstance(c, ast.Call) and isinstance(c.func, ast.Attribute)
                      and c.func.attr == "append" and getattr(c.func.value, "id", "") == "rungs"
                      for c in ast.walk(n))]
    assert not nested, "rungs appended inside a loop"
    return top, appends(branch.body), appends(branch.orelse)


def e2_e3_rungs(m3: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    fn = func_node("pillar_m3.py", "compute_architecture_cc_budget")
    top, n1_extra, n2_extra = _rung_lists(fn)
    counts = {"C1a_N1": len(top) + len(n1_extra), "C1a_N2": len(top) + len(n2_extra)}
    e2 = {
        "check": "Count of rungs.append calls in pillar_m3.compute_architecture_cc_budget (no loop appends)",
        "unconditional_appends": len(top),
        "C1a_N1_branch_appends": len(n1_extra),
        "C1a_N2_branch_appends": len(n2_extra),
        "rungs_by_construction": counts,
        "archived_rung_lengths": {k: len(m3[f"{k}_w47_lS0p04"]["rungs"]) for k in ("C1a_N1", "C1a_N2")},
        "reproduce_literals": {"C1a_N1": 6, "C1a_N2": 9},
    }
    e2["pass"] = bool(counts == e2["archived_rung_lengths"] == e2["reproduce_literals"])

    str_m0: dict[str, int] = {}
    for short, extra in (("C1a_N1", n1_extra), ("C1a_N2", n2_extra)):
        env = {"short_name": short}
        rows = top + extra
        first = {k.value: v for k, v in zip(rows[0].keys, rows[0].values)}
        nb, nf = lit_eval(first["active_nB"], env), lit_eval(first["active_nF"], env)
        for idx, d in enumerate(rows):
            if idx >= 2:
                kv = {k.value: v for k, v in zip(d.keys, d.values)}
                nb += lit_eval(kv["delta_nB"], env)
                nf += lit_eval(kv["delta_nF"], env)
        str_m0[short] = int(nb - nf)
    archived = {k: sorted({int(m3[f"{k}_{tag}"]["Str_M0_uv"]) for tag in ("w47_lS0p04", "inflation_corridor_lS5e_7")})
                for k in ("C1a_N1", "C1a_N2")}
    e3 = {
        "check": "Integer re-evaluation of the literal delta_nB / delta_nF rung entries (loop rule idx >= 2)",
        "Str_M0_uv_from_literals": str_m0,
        "archived_Str_M0_uv_at_lambda_S_0p04_and_5e_7": archived,
        "independent_of_lambda_S_M_VL_M_U": True,
        "m3_cc_structural_cancellation_found_can_be_True": False,
    }
    e3["pass"] = bool(all(archived[k] == [str_m0[k]] for k in str_m0) and str_m0 == {"C1a_N1": -130, "C1a_N2": -136})
    return e2, e3


def e4_vev_singlet(m1: dict[str, Any]) -> dict[str, Any]:
    fn = func_node("pillar_m1.py", "sweep_singlet_boltzmann")
    names = ("v_s_w47", "gamma_s_w47", "tau_s_w47", "v_s_inf", "gamma_s_inf", "tau_s_inf")
    env: dict[str, Any] = {"PI": math.pi, "HBAR_GEV_S": module_const("pillar_m1.py", "HBAR_GEV_S")}
    args = {a.arg for a in fn.args.args}
    free: set[str] = set()
    for node in fn.body:
        if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name) and node.targets[0].id in names:
            used = {n.id for n in ast.walk(node.value) if isinstance(n, ast.Name)} - {"math"}
            free |= used - set(env)
            env[node.targets[0].id] = lit_eval(node.value, env)
    flag = bool(env["tau_s_w47"] < 0.1 and env["tau_s_inf"] < 0.1)
    archived = m1["singlet_boltzmann"]["w47_S_1e7_comparison"]["bbn_safe_decay_if_VEV_bearing"]
    return {
        "check": "Constant-fold of the six literal assignments behind bbn_safe_decay_if_VEV_bearing",
        "tau_s_w47_s": float(f"{env['tau_s_w47']:.6g}"),
        "tau_s_inf_s": float(f"{env['tau_s_inf']:.6g}"),
        "free_names_outside_literals": sorted(free),
        "function_args_used": sorted(free & args),
        "flag_from_literals": flag,
        "flag_archived": archived,
        "pass": bool(not free and flag is True and archived is True),
    }


def e5_identity() -> dict[str, Any]:
    fn = func_node("pillar_m1.py", "run_pillar_m1")
    alias = [n for n in ast.walk(fn) if isinstance(n, ast.Assign) and isinstance(n.value, ast.Name)
             and n.value.id == "n1_dm_ok" and isinstance(n.targets[0], ast.Name) and n.targets[0].id == "n2_dm_ok"]
    n1_assign = next(n for n in ast.walk(fn) if isinstance(n, ast.Assign)
                     and isinstance(n.targets[0], ast.Name) and n.targets[0].id == "n1_dm_ok")
    srcs = sorted({n.id for n in ast.walk(n1_assign.value) if isinstance(n, ast.Name)} - {"bool", "len"})
    arch_specific = sorted({"m_vl_n1", "m_vl_n2", "vl_bbn"} & set(srcs))
    return {
        "check": "ast: n2_dm_ok assigned from n1_dm_ok; n1_dm_ok conjunct sources",
        "alias_lines": [a.lineno for a in alias],
        "n1_dm_ok_sources": srcs,
        "architecture_specific_sources": arch_specific,
        "pass": bool(len(alias) == 1 and alias[0].lineno == 1004 and not arch_specific),
    }


def e6_h_inf(m1: dict[str, Any], m2: dict[str, Any]) -> dict[str, Any]:
    fn = func_node("pillar_m1.py", "analyze_joint_dm_isocurvature")
    lit = next(lit_eval(n.value, {}) for n in ast.walk(fn) if isinstance(n, ast.Assign)
               and isinstance(n.targets[0], ast.Name) and n.targets[0].id == "h_inf_typ")
    fa = m1["axion_misalignment"]["post_inf_fa_xi1_GeV"]
    m2_h = {fam: m2["architectures"][fam]["benchmarks"]["singlet_valley_unitarity_safe"]["observables_by_Nstar"]["55"]["slow_roll"]["H_inf_GeV"]
            for fam in (N1, N2)}
    with_lit = bool(fa < lit / (2.0 * math.pi))
    with_m2 = {fam: bool(fa < h / (2.0 * math.pi)) for fam, h in m2_h.items()}
    return {
        "check": "Literal h_inf_typ versus the archived M2 benchmark H_inf at N_* = 55",
        "h_inf_literal_GeV": lit,
        "m2_benchmark_H_inf_GeV": {k: float(f"{v:.6g}") for k, v in m2_h.items()},
        "post_inf_fa_xi1_GeV": float(f"{fa:.6g}"),
        "threshold_literal_GeV": float(f"{lit / (2.0 * math.pi):.6g}"),
        "flag_with_literal": with_lit,
        "flag_with_m2_value": with_m2,
        "outcome_changing": bool(any(v != with_lit for v in with_m2.values())),
        "flag_archived": m1["joint_dm_isocurvature"]["post_inflationary_ndw1_solution"]["compatible_with_H_inf_1p4e13_GeV"],
        "pass": bool(with_lit is True and all(with_m2.values())),
    }


def e7_grid_counts(m1: dict[str, Any], m2: dict[str, Any]) -> dict[str, Any]:
    g1 = m1["grid_counts"]
    m1_formula = g1["axion_fa_points"] * g1["axion_theta_points"] + g1["singlet_mS_points"] * g1["singlet_lamHS_points"]
    fn = func_node("pillar_m2.py", "_fast_valley_scan_analytic_2loop")
    n_star = len(lit_eval(fn.args.defaults[-1], {}) if not isinstance(fn.args.defaults[-1], ast.Tuple)
                 else [lit_eval(e, {}) for e in fn.args.defaults[-1].elts])
    incs = sorted(n.lineno for n in ast.walk(fn) if isinstance(n, ast.AugAssign)
                  and isinstance(n.target, ast.Name) and n.target.id == "grid_total")
    conts = sorted(n.lineno for n in ast.walk(fn) if isinstance(n, ast.Continue))
    g2 = m2["grid_counts"]
    m2_formula = 2 * (g2["lambda_S_points"] * g2["xi_points"] * n_star + 120 * n_star)
    return {
        "check": "Grid totals equal products of fixed grid sizes; m2 counter increments precede the validity continue",
        "m1_total_archived": g1["total_dm_grid_points"],
        "m1_product_formula": m1_formula,
        "m2_total_archived": g2["total_inflation_grid_points"],
        "m2_product_formula": m2_formula,
        "m2_grid_total_increment_lines": incs,
        "m2_continue_lines": conts,
        "pass": bool(m1_formula == g1["total_dm_grid_points"] and m2_formula == g2["total_inflation_grid_points"]
                     and len(incs) == 2 and all(any(c > i for c in conts) for i in incs)),
    }


def e8_records() -> dict[str, Any]:
    rep = src("reproduce.py")
    vl = func_node("verify_lean.py", "verify")
    ret = next(n.value for n in ast.walk(vl) if isinstance(n, ast.Return))
    assert isinstance(ret, ast.Dict)
    literal_fields = sorted(k.value for k, v in zip(ret.keys, ret.values) if isinstance(v, ast.Constant))
    ss = ast.parse(src("spark_sweep.py"))
    paid = [v.value for n in ast.walk(ss) if isinstance(n, ast.Dict)
            for k, v in zip(n.keys, n.values)
            if isinstance(k, ast.Constant) and k.value == "paid_usd" and isinstance(v, ast.Constant)]
    hv = ast.parse(src("harvest_spark.py"))
    summ = [v.value for n in ast.walk(hv) if isinstance(n, ast.Dict)
            for k, v in zip(n.keys, n.values)
            if isinstance(k, ast.Constant) and k.value == "summary_complete" and isinstance(v, ast.Constant)]
    m2p = ast.parse(src("pillar_m2.py"))
    strict = sorted({(k.value, v.value) for n in ast.walk(m2p) if isinstance(n, ast.Dict)
                     for k, v in zip(n.keys, n.values)
                     if isinstance(k, ast.Constant) and k.value in ("strict_c_hh_zero", "strict_c_R2_zero")
                     and isinstance(v, ast.Constant)})
    out = {
        "check": "Record writers: literal fields and whether reproduce.py re-runs Lean",
        "reproduce_runs_lean": bool("verify_lean" in rep or "subprocess" in rep),
        "verify_lean_literal_fields": literal_fields,
        "spark_sweep_paid_usd_literals": paid,
        "harvest_summary_complete_literals": summ,
        "pillar_m2_strict_flag_literals": [list(t) for t in strict],
    }
    out["pass"] = bool(not out["reproduce_runs_lean"] and paid == [0.0] and summ == [True]
                       and literal_fields == ["import_statements", "sorry", "version", "warnings"]
                       and out["pillar_m2_strict_flag_literals"] == [["strict_c_R2_zero", True], ["strict_c_hh_zero", True]])
    return out


# ---------------------------------------------------------------------------
# Assembly
# ---------------------------------------------------------------------------
def verify_sites(rows: list[dict[str, Any]]) -> None:
    for row in rows:
        sites = [(row["file"], row["line"], row["snippet"])] + [tuple(c) for c in row.get("consumers", [])]
        for f, ln, snip in sites:
            got = line_of(f, ln)
            if snip not in got:
                raise SystemExit(f"Snippet not on recorded line: {row['id']} {f}:{ln}\n  want: {snip}\n  got:  {got.strip()}")
        for fd in row.get("feeds", []):
            if fd not in REDUCER_INPUTS:
                raise SystemExit(f"{row['id']}: unknown reducer input {fd}")
        if "category" in row and row["category"] not in CLASSES:
            raise SystemExit(f"{row['id']}: bad category {row['category']}")


def build() -> dict[str, Any]:
    verify_sites(FINDINGS + HARD_CODED_FALSE_ROWS + RECOMPUTED_ROWS + REJECTED_SUSPECTS)
    m1 = jdoc("results/m1_spark.json")
    m2 = jdoc("results/m2_spark.json")
    m3 = jdoc("results/m3_spark.json")
    e2, e3 = e2_e3_rungs(m3)
    evidence = {
        "E1_ndw_catalog_constant": e1_ndw_catalog(m1),
        "E2_rung_count_constant": e2,
        "E3_Str_M0_constant": e3,
        "E4_vev_singlet_bbn_constant": e4_vev_singlet(m1),
        "E5_n2_flag_identity": e5_identity(),
        "E6_h_inf_literal_standin": e6_h_inf(m1, m2),
        "E7_grid_counts_constant": e7_grid_counts(m1, m2),
        "E8_record_writers": e8_records(),
    }
    failed = sorted(k for k, v in evidence.items() if not v["pass"])
    if failed:
        raise SystemExit(f"Evidence checks failed: {failed}")

    findings = []
    for row in FINDINGS + HARD_CODED_FALSE_ROWS:
        q = bool(row["category"] in FIRING and row["feeds"])
        findings.append({**row, "qualifying": q})
    qualifying = [f for f in findings if f["qualifying"]]

    fed: dict[str, list[str]] = {k: [] for k in REDUCER_INPUTS}
    for f in qualifying:
        for k in f["feeds"]:
            fed[k].append(f["id"])
    rec_fed: dict[str, list[str]] = {k: [] for k in REDUCER_INPUTS}
    for r in RECOMPUTED_ROWS:
        for k in r["feeds"]:
            rec_fed[k].append(r["id"])
    per_input = {k: {"qualifying_findings": fed[k], "recomputed_traces": rec_fed[k],
                     "hard_coded_false": [h["id"] for h in HARD_CODED_FALSE_ROWS if k in h["feeds"]]}
                 for k in REDUCER_INPUTS}
    untraced = sorted(k for k, v in per_input.items()
                      if not (v["qualifying_findings"] or v["recomputed_traces"] or v["hard_coded_false"]))
    if untraced:
        raise SystemExit(f"Reducer inputs with no trace: {untraced}")

    inventory = disposition(ast_inventory())
    by_cat: dict[str, int] = {c: 0 for c in CLASSES}
    for f in findings:
        by_cat[f["category"]] += 1
    by_cat["RECOMPUTED"] += len(RECOMPUTED_ROWS)

    return {
        "probe": "P3b_static_flag_scan",
        "probe_text": DESIGN["probes"]["P3b_static_flag_scan"],
        "amend_trigger": "A4_tautological_certification_flag",
        "trigger_text": DESIGN["amend_triggers"]["A4_tautological_certification_flag"],
        "audit_commit": AUDIT,
        "audit_lane": W48,
        "method": "Read-only git show of W48 sources at the audit commit; ast inventory over the reducer-path files plus manual trace of every verdict() argument through reproduce.assemble_verdict and the m1/m2/m3 JSON keys; every snippet verified on its line at run time; no W48 code imported or executed.",
        "classes": list(CLASSES),
        "firing_classes": list(FIRING),
        "reducer_inputs": REDUCER_INPUTS,
        "a4_fired": bool(qualifying),
        "qualifying_finding_count": len(qualifying),
        "qualifying_finding_ids": [f["id"] for f in qualifying],
        "category_counts": by_cat,
        "findings": findings,
        "recomputed_traces": RECOMPUTED_ROWS,
        "rejected_suspects": REJECTED_SUSPECTS,
        "per_reducer_input": per_input,
        "reducer_inputs_with_only_recomputed_traces": sorted(
            k for k, v in per_input.items() if v["recomputed_traces"] and not v["qualifying_findings"] and not v["hard_coded_false"]),
        "evidence": evidence,
        "ast_inventory_files": list(PATH_FILES),
        "ast_inventory": inventory,
        "scope_note": "A4 is a provenance finding about how W48 reducer inputs are produced. It does not by itself show that any physics value is wrong; several constants (N_DW, Str(M^0)) are exact properties of the declared field content. The W48 checks are limited EFT/RGE checks and do not establish full nonperturbative 4D quantum-gravity consistency.",
    }


def _banned() -> str:
    return bytes([111, 114, 120]).decode()


def encode(doc: dict[str, Any]) -> bytes:
    text = json.dumps(doc, allow_nan=False, sort_keys=True, indent=1) + "\n"
    low = text.lower()
    for bad in (_banned(), *("/" + w + "/" for w in ("us" "ers", "ho" "me", "pri" "vate", "t" "mp", "var" "/fol" "ders"))):
        if bad in low:
            raise SystemExit("Hygiene failure in output: forbidden token or host path")
    return text.encode("utf-8")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="recompute and compare byte-exactly")
    a = ap.parse_args()
    data = encode(build())
    if a.check:
        if not OUT.is_file() or OUT.read_bytes() != data:
            print("MISMATCH results/static_flags.json")
            return 1
        print("OK results/static_flags.json reproduces byte-exactly")
        return 0
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_bytes(data)
    doc = json.loads(data)
    print(f"a4_fired={doc['a4_fired']} qualifying={doc['qualifying_finding_count']} -> results/static_flags.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
