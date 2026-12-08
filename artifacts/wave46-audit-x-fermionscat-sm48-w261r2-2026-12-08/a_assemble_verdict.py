"""Assemble the W46-XFERMIONSCAT verdict from the probe records.

Steps
  1. Scope invariants S.* of this lane, computed live (git ancestry and diff, read-only input pins, AST scans
     for shared imports and remote calls, text scans for the refuted-commit prefix, full-consistency claims and
     regulator equations).
  2. The W45 frozen reducer replay: three audit-recomputed input sets for the audited verdict.py, each run by
     subprocess on the committed bytes of verdict.py and design_gate.json (6578ac8c), extracted to a temporary
     directory whose blobs are checked against the audited commit.
       F1  committed model, W45 implemented definitions, W45 declared domain
       F2  F1 after the frozen repair_rule repairs only (gamma-psi tree structure; matched c_hh replaced by
           the s^2 coefficient of the subtracted hh amplitude, the quantity the c_hh slot represents)
       F3  F1 with P2 coupled unitarity also required at J = 4, 6 and for single-flavour elastic channels
     Three sensitivity runs (not part of the frozen rule) attribute any change to one repair or one clause.
  3. Refute, amend and note triggers from the probe records (trigger_evidence.json lists every component).
  4. results/verdict_inputs.json (exact frozen contract), then the frozen verdict.py by subprocess.

Writes results/w45_verdict_replay.json, results/trigger_evidence.json, results/verdict_inputs.json and
results/verdict.json.
"""
from __future__ import annotations

import ast
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True

import hygiene as H  # noqa: E402  (this lane's own module)
import w46_gate as G  # noqa: E402  (this lane's own module)

LANE = Path(__file__).resolve().parent
ROOT = LANE.parents[1]
RES = LANE / "results"
GATE = json.loads((LANE / "design_gate.json").read_text(encoding="utf-8"))
AUD = GATE["audited"]
FINAL = AUD["final_commit"]
BASE = GATE["git_baseline"]["base_commit"]
W45 = AUD["lane_relpath"].rstrip("/")
W45M = AUD["mirror_relpath"].rstrip("/")
LANE_REL = GATE["lane_relpath"].rstrip("/")
MIRROR_REL = GATE["mirror_relpath"].rstrip("/")
COMMITTED_PAIR = (AUD["committed_verdict"], AUD["committed_sub_verdict"])
CHILD_HARNESS = "w45_child_replay.py"
IMPORT_CALLS = {"insert", "append", "extend", "spec_from_file_location", "import_module", "run_path",
                "run_module", "__import__", "exec", "exec_module"}


def dump(obj: Any) -> str:
    return json.dumps(obj, indent=1, sort_keys=True, allow_nan=False) + "\n"


def load(name: str) -> Any:
    return json.loads((RES / name).read_text(encoding="utf-8"))


def git(*args: str, check: bool = True) -> subprocess.CompletedProcess[str]:
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, check=check)


def is_ancestor(a: str, b: str) -> bool:
    return git("merge-base", "--is-ancestor", a, b, check=False).returncode == 0


# ---------------------------------------------------------------------------
# 1. Scope invariants of this lane
# ---------------------------------------------------------------------------
def lane_py_files() -> list[Path]:
    return sorted(p for p in LANE.rglob("*.py") if "__pycache__" not in p.parts)


def lane_text_files() -> list[Path]:
    return sorted(p for p in LANE.rglob("*") if p.is_file() and p.suffix in H.TEXT_SUFFIXES)


def lane_source_text_files() -> list[Path]:
    """Text files outside results/: their count does not depend on which records have been written."""
    return [p for p in lane_text_files() if p.relative_to(LANE).parts[0] != "results"]


def w45_module_stems() -> set[str]:
    names = git("ls-tree", "-r", "--name-only", FINAL, "--", W45 + "/").stdout.splitlines()
    return {Path(n).stem for n in names if n.endswith(".py")}


def _mentions_w45(node: ast.AST) -> bool:
    for sub in ast.walk(node):
        if isinstance(sub, ast.Constant) and isinstance(sub.value, str) and "wave45" in sub.value:
            return True
        if isinstance(sub, ast.Name) and "W45" in sub.id:
            return True
        if isinstance(sub, ast.Attribute) and "W45" in sub.attr:
            return True
    return False


def _launches_harness(call: ast.Call) -> bool:
    for sub in ast.walk(call):
        if isinstance(sub, ast.Constant) and isinstance(sub.value, str) and Path(CHILD_HARNESS).stem in sub.value:
            return True
        if isinstance(sub, ast.Name) and sub.id == "CHILD":
            return True
    return False


def import_policy_scan() -> dict[str, Any]:
    """AST scan of the frozen independence policy.

    * No audit script imports a module of the audited lane, adds the audited lane to an import path, or imports
      the child harness.
    * The child harness (w45_child_replay.py) is the sanctioned subprocess route: its audited-lane imports must
      sit inside functions (they run only in the child interpreter), and every launch of it elsewhere must be a
      subprocess call carrying both -I and -B.
    """
    own = {p.stem for p in lane_py_files()}
    w45_only = w45_module_stems() - own
    findings: dict[str, list[str]] = {}
    harness_child_imports: list[str] = []
    launches: list[dict[str, Any]] = []
    for p in lane_py_files():
        rel = p.relative_to(LANE).as_posix()
        tree = ast.parse(p.read_text(encoding="utf-8"), filename=rel)
        top_level = {id(n) for n in tree.body}
        f: list[str] = []
        for node in ast.walk(tree):
            names: list[str] = []
            if isinstance(node, ast.Import):
                names = [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom) and node.module:
                names = [node.module]
            for nm in names:
                root = nm.split(".")[0]
                if root == Path(CHILD_HARNESS).stem:
                    f.append("imports_child_harness")
                if root in w45_only:
                    if rel == CHILD_HARNESS and id(node) not in top_level:
                        harness_child_imports.append(nm)
                    else:
                        f.append(f"imports_w45_module:{nm}")
            if isinstance(node, ast.Call):
                fn = node.func
                name = fn.attr if isinstance(fn, ast.Attribute) else (fn.id if isinstance(fn, ast.Name) else "")
                if (rel != CHILD_HARNESS and name in IMPORT_CALLS
                        and any(_mentions_w45(a) for a in [*node.args, *[k.value for k in node.keywords]])):
                    f.append(f"w45_path_in_{name}")
                if rel != CHILD_HARNESS and name in H.SUBPROCESS_FUNCS and _launches_harness(node):
                    consts = {s.value for s in ast.walk(node) if isinstance(s, ast.Constant)}
                    ok = "-I" in consts and "-B" in consts
                    launches.append({"file": rel, "line": node.lineno, "isolated_flags": ok})
                    if not ok:
                        f.append(f"harness_launched_without_-I_-B:{node.lineno}")
        if f:
            findings[rel] = f
    return {"findings": findings, "harness_child_process_imports": sorted(set(harness_child_imports)),
            "harness_launches": launches}


def shared_import_findings() -> dict[str, list[str]]:
    return import_policy_scan()["findings"]


def changed_paths() -> list[str]:
    diff = git("diff", "--name-only", BASE, "HEAD").stdout.splitlines()
    status = git("status", "--porcelain", "--untracked-files=all").stdout.splitlines()
    paths = set(diff)
    for ln in status:
        p = ln[3:]
        if " -> " in p:
            paths.update(p.split(" -> "))
        else:
            paths.add(p)
    return sorted(p.strip('"') for p in paths if p)


def scope_invariants() -> tuple[dict[str, bool], dict[str, Any]]:
    quarantine = GATE["git_baseline"]["quarantined_non_ancestors"]
    q_anc = {q[:8]: is_ancestor(q, "HEAD") for q in quarantine}
    changed = changed_paths()
    outside = [p for p in changed if not (p.startswith(LANE_REL + "/") or p.startswith(MIRROR_REL + "/"))]
    ro_paths = [W45, W45M, *GATE["read_only_inputs_sha256"]]
    ro_diff = git("diff", "--name-only", BASE, "HEAD", "--", *ro_paths).stdout.split()
    ro_status = git("status", "--porcelain", "--untracked-files=all", "--", *ro_paths).stdout.split("\n")
    ro_status = [s for s in ro_status if s.strip()]
    pins = G.verify()
    policy = import_policy_scan()
    shared = policy["findings"]
    refuted: list[str] = []
    claims: dict[str, list[str]] = {"full_consistency": [], "regulators_equated": []}
    for p in sorted(x for x in LANE.rglob("*") if x.is_file()):
        rel = p.relative_to(LANE).as_posix()
        data = p.read_bytes()
        if H.REFUTED_PREFIX in data.lower():
            refuted.append(rel)
        if p.suffix in H.TEXT_SUFFIXES:
            c = H.affirmative_claims(data.decode("utf-8"))
            for k in claims:
                claims[k] += [f"{rel}: {m[:80]}" for m in c[k]]
    net = {p.relative_to(LANE).as_posix(): H.network_findings(p.read_text(encoding="utf-8"), p.name)
           for p in lane_py_files()}
    net = {k: v for k, v in net.items() if v}
    s = {
        "S.baseline_and_quarantine": bool(is_ancestor(BASE, "HEAD") and not any(q_anc.values())),
        "S.file_scope": not outside,
        "S.read_only_inputs_unchanged": bool(not ro_diff and not ro_status and pins["all_ok"]),
        "S.zero_shared_imports": not shared,
        "S.no_refuted_w26_1_citation": not refuted,
        "S.no_full_consistency_claim": not claims["full_consistency"],
        "S.regulators_not_equated": not claims["regulators_equated"],
        "S.zero_remote_compute": not net,
    }
    ev = {
        "quarantined_ancestor_of_HEAD": q_anc,
        "changed_paths_outside_scope": outside,
        "read_only_diff": ro_diff,
        "read_only_status": ro_status,
        "pinned_inputs": {k: v["ok"] for k, v in pins["files"].items()},
        "shared_import_findings": shared,
        "child_harness_process_only_imports": policy["harness_child_process_imports"],
        "child_harness_launches": policy["harness_launches"],
        "refuted_prefix_hits": refuted,
        "affirmative_claims": claims,
        "network_findings": net,
        "py_files_scanned": len(lane_py_files()),
        "source_text_files_scanned": len(lane_source_text_files()),
    }
    return s, ev


# ---------------------------------------------------------------------------
# 2. W45 frozen reducer replay
# ---------------------------------------------------------------------------
def p1_required(p1: dict[str, Any], ref: dict[str, Any], p3: dict[str, Any]) -> dict[str, bool]:
    pd = p3["proton_decay"]
    pv = ref["pv_edges"]
    w45_pts_metric = max(r["w45_metric"] for r in pv["rows"] if r["set"] in ("w45_edge", "w45_het"))
    return {
        "P1.sm48_anomaly_and_chiral_content_certified": bool(pd["anomalies_vanish"] and pd["n_weyl"] == 48
                                                             and pd["c_W_is_73_30"]),
        "P1.zero_proton_dim6_and_chiral_selection_certified": bool(pd["dim6_proton_decay_overlap_zero"]
                                                                   and pd["monomial_counts_match_w45"]),
        "P1.vs_residue_and_pv_50digit_certified": bool(ref["residues"]["closed_forms_certified_60_digits"]
                                                       and w45_pts_metric < pv["w45_pv_threshold"]),
        "P1.tu_factor_eliminated_clean_ir_certified": bool(p1["tu_factor"]["tu_factor_eliminated_clean_ir_certified"]),
        "P1.both_mechanisms_evaluated": bool(len(p1["w45_definitions"]["per_mech"]) == 2
                                             and p1["w45_definitions"]["optical_floors"]["sdp_optimum_equals_sum_floor"]),
    }


def build_inputs(static: dict[str, Any], p1: dict[str, Any], ref: dict[str, Any], p2: dict[str, Any],
                 p3: dict[str, Any], *, p1_variant: str, p2_set: str, p3_set: str) -> dict[str, Any]:
    sd = static["w45_recomputed_scope_and_deliverables"]
    mechs: dict[str, dict[str, bool]] = {}
    for m, v in p1["w45_definitions"]["per_mech"].items():
        row = dict(v[p1_variant]["criteria"])
        pm = p3["w45_p3_per_mechanism"][p3_set][m]
        row["taylor_faithful_extraction"] = bool(pm["taylor_faithful_extraction"])
        row["w26_1r2_admissible_all_sectors"] = bool(pm["admissible_all_sectors_both_c_hh_modes"])
        mechs[m] = row
    any_partial = any(r.get("crossing_exact") and r.get("einstein_residue_unit")
                      and r.get("linear_positivity_J30_and_59_2") and r.get("nonlinear_unitarity_J30_and_59_2")
                      for r in mechs.values())
    pillar_p1: dict[str, Any] = dict(p1_required(p1, ref, p3))
    pillar_p1["mechanisms"] = mechs
    pillar_p1["P1_ALL_OBSTRUCTED"] = not any_partial
    return {
        "schema_version": "w45_fermionscat_verdict_inputs_v1",
        "scope_invariants": dict(sd["scope_invariants"]),
        "deliverables": dict(sd["deliverables"]),
        "pillar_P1": pillar_p1,
        "pillar_P2": dict(p2["p2_flags"][p2_set]),
        "pillar_P3": dict(p3["w45_p3_flags"][p3_set]),
    }


def sensitivity_p3_without_strict_clause(p3: dict[str, Any]) -> tuple[dict[str, bool], dict[str, dict[str, bool]]]:
    """P3 flags of F2 with W45's 'matched 5x5 margin > strict 5x5 margin' clause dropped (sensitivity only)."""
    per = {}
    for m, v in p3["w45_p3_per_mechanism"]["F2"].items():
        parts = {k: b for k, b in v["parts"].items() if k != "matched_5x5_strictly_above_strict"}
        per[m] = {"taylor_faithful_extraction": v["taylor_faithful_extraction"],
                  "admissible_all_sectors_both_c_hh_modes": all(parts.values())}
    flags = dict(p3["w45_p3_flags"]["F2"])
    flags["P3.live_w261r2_all_4_sectors_scored"] = all(x["admissible_all_sectors_both_c_hh_modes"] for x in per.values())
    return flags, per


def run_w45_reducer(sets: dict[str, dict[str, Any]]) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run the audited verdict.py (committed bytes, own design gate) once per input set, by subprocess."""
    out: dict[str, Any] = {}
    with tempfile.TemporaryDirectory(prefix="w46x_reducer_") as tmp:
        d = Path(tmp)
        blobs = {}
        for name in ("verdict.py", "design_gate.json"):
            data = subprocess.run(["git", "show", f"{FINAL}:{W45}/{name}"], cwd=ROOT, capture_output=True,
                                  check=True).stdout
            (d / name).write_bytes(data)
            blob = git("rev-parse", f"{FINAL}:{W45}/{name}").stdout.strip()
            worktree = (ROOT / W45 / name).read_bytes()
            blobs[name] = {"blob": blob, "sha256": hashlib.sha256(data).hexdigest(),
                           "equals_worktree_copy": data == worktree}
        for label, inputs in sets.items():
            ip, op = d / f"{label}_in.json", d / f"{label}_out.json"
            ip.write_text(dump(inputs), encoding="utf-8")
            res = subprocess.run([sys.executable, "-I", "-B", str(d / "verdict.py"), str(ip), str(op)],
                                 cwd=d, capture_output=True, text=True, check=False)
            if res.returncode != 0:
                out[label] = {"exit": res.returncode, "verdict": None, "sub_verdict": None, "reasons": [],
                              "flags": {}}
                continue
            o = json.loads(op.read_text(encoding="utf-8"))
            out[label] = {"exit": 0, "verdict": o["verdict"], "sub_verdict": o["sub_verdict"],
                          "reasons": o["reasons"], "flags": o["flags"],
                          "mechanism_full_pass": o["mechanism_full_pass"],
                          "mechanism_pole_free_pass": o["mechanism_pole_free_pass"]}
    return out, blobs


# ---------------------------------------------------------------------------
# 3. Triggers
# ---------------------------------------------------------------------------
def triggers(static: dict[str, Any], replay: dict[str, Any]) -> tuple[dict[str, bool], dict[str, bool],
                                                                       dict[str, bool], dict[str, Any]]:
    cr = load("c_custody_replay.json")
    p1 = load("p1_rebuild.json")
    ex = load("p1_exact_levels.json")
    ref = load("p1_reference_50d.json")
    pf = load("p1_prefactor_feynman.json")
    p2 = load("p2_species_audit.json")
    p3 = load("p3_taylor_gate_audit.json")
    t1 = p1["trigger_components"]
    t2 = p2["trigger_components"]
    t3 = p3["trigger_components"]
    flips = {k: v["pair_differs_from_committed"] for k, v in replay["frozen_sets"].items()}
    ev: dict[str, Any] = {}

    r = {
        "R.custody_breach": bool(cr["custody"]["custody_breach"]),
        "R.replay_breach": bool(cr["replay"]["replay_breach"]),
        "R.frozen_verdict_flip": any(flips.values()),
    }
    ev["R.custody_breach"] = {k: cr["custody"][k] for k in cr["custody"] if k.startswith("C")}
    ev["R.replay_breach"] = {k: cr["replay"][k] for k in ("P1_check_failed", "P2_pytest_failed", "P3_lean_failed",
                                                           "P4_mutations_failed")}
    ev["R.frozen_verdict_flip"] = {"pair_differs_from_committed": flips,
                                   "pairs": {k: [v["verdict"], v["sub_verdict"]] for k, v in replay["frozen_sets"].items()},
                                   "committed_pair": list(COMMITTED_PAIR)}

    # The trigger counts the audited model only: committed ('lane') and repaired. 'repaired_naive_sign'
    # (gamma gamma -> psi psibar off-diagonal with the + sign) is a diagnostic that shows the sign matters;
    # it is recorded beside the evidence and never feeds the trigger.
    counted_variants = ("lane", "repaired")
    ex_rows = [v for name, variant in ex["summary"].items() if name in counted_variants for v in variant.values()]
    ex_diag = [v for name, variant in ex["summary"].items() if name not in counted_variants
               for v in variant.values()]
    acc = {
        "alpha55_exceeds_10x_claim": any(any(v["exceeds_10x_claim"].values())
                                         for v in ref["alpha55_partial_waves"].values() if isinstance(v, dict)
                                         and "exceeds_10x_claim" in v),
        "pv_extended_exceeds_w45_threshold": bool(ref["pv_edges"]["extended_exceeds_w45_threshold"]),
        "w45_domain_unresolved_after_40_digits": bool(t1["w45_domain_unresolved_block_points"] > 0
                                                      or t1["w45_domain_unresolved_uv_only_points_after_exact_step"] > 0),
        "taylor_moments_exceed_10x_claim": any(e["rel_dev"] > 10.0 * e["w45_claimed"]
                                               for e in t3["A.accuracy_claim_overstated.p3_evidence"]),
    }
    hs = {
        "float_scan_resolved_violation": bool(t1["A.high_spin_or_dense_scope.float_scan"]),
        "exact_levelwise_uv_violation_extended_spins": sum(r["n_neg_extended_spins"] for r in ex_rows) > 0,
    }
    hs_detail = {"exact_levelwise_negative_total": sum(r["n_neg_total"] for r in ex_rows),
                 "exact_levelwise_negative_w45_spins": sum(r["n_neg_w45_listed_spins"] for r in ex_rows),
                 "exact_J_max": ex["J_max"], "exact_twoJ_max": ex["twoJ_max"], "exact_n_max": ex["n_max"],
                 "exact_variants_counted": list(counted_variants),
                 "diagnostic_variants_not_counted": sorted(n for n in ex["summary"] if n not in counted_variants),
                 "diagnostic_naive_sign_negative_total": sum(r["n_neg_total"] for r in ex_diag)}
    a = {
        "A.near_ir_unitarity_scope": bool(t1["A.near_ir_unitarity_scope"]),
        "A.high_spin_or_dense_scope": any(hs.values()),
        "A.ceiling_horizon_conditional": bool(t2["A.ceiling_horizon_conditional"]),
        "A.hardcoded_certification": bool(static["hardcoded_certification"]["trigger"]),
        "A.dimensional_faithfulness": bool(t3["A.dimensional_faithfulness"]),
        "A.p2_model_inconsistency": bool(t2["A.p2_model_inconsistency"]),
        "A.fermion_crossing_prefactor": bool(pf["fermion_crossing_prefactor_trigger"]),
        "A.accuracy_claim_overstated": any(acc.values()),
        "A.threshold_masks_negativity": bool(t1["A.threshold_masks_negativity"]),
        "A.first_sheet_or_regge": bool(t1["A.first_sheet_or_regge"]),
        "A.taylor_or_gate_mismatch": bool(t3["A.taylor_or_gate_mismatch"]),
        "A.report_number_mismatch": bool(static["report_statements"]["trigger"]),
    }
    ev["A.near_ir_unitarity_scope"] = {"p1_rebuild": t1["A.near_ir_unitarity_scope"],
                                       "ghost_sign_residue_at_s_eq_mu2": p1["near_ir"]["residues_at_s_eq_mu2"]["ghost_sign_present"],
                                       "violations_below_4mu2": p1["near_ir"]["violations_below_4mu2"],
                                       "violations_at_or_above_4mu2": p1["near_ir"]["violations_at_or_above_4mu2"]}
    ev["A.high_spin_or_dense_scope"] = {**hs, **hs_detail,
                                        "float_scan_counts": {m: p1["scan"]["per_mech"][m]["lane"]["counts"]
                                                              for m in p1["scan"]["per_mech"]},
                                        "violating_alpha_range": {m: p1["scan"]["per_mech"][m]["lane"]["violating_alpha_range"]
                                                                  for m in p1["scan"]["per_mech"]}}
    ev["A.ceiling_horizon_conditional"] = t2["A.ceiling_horizon_conditional.parts"]
    ev["A.hardcoded_certification"] = {"counted_sites": [f"{s['file']}:{s['line']}" for s in
                                                         static["hardcoded_certification"]["sites"] if s["counted"]]}
    ev["A.dimensional_faithfulness"] = {"nonfaithful_inputs": t3["A.dimensional_faithfulness.nonfaithful_inputs"]}
    ev["A.p2_model_inconsistency"] = t2["A.p2_model_inconsistency.parts"]
    ev["A.fermion_crossing_prefactor"] = {"mismatched_channels": pf["mismatched_channels"],
                                          "crossing_pairs_w45": {k: v["exact_pair"] for k, v in pf["crossing_pairs_w45"].items()},
                                          "singular_without_exchange_w45": {k: v["singular_without_exchange"]
                                                                            for k, v in pf["singular_without_exchange_w45"].items()
                                                                            if v["singular_without_exchange"]}}
    ev["A.accuracy_claim_overstated"] = acc
    ev["A.threshold_masks_negativity"] = {"p1_rebuild": t1["A.threshold_masks_negativity"]}
    ev["A.first_sheet_or_regge"] = {"p1_rebuild": t1["A.first_sheet_or_regge"]}
    ev["A.taylor_or_gate_mismatch"] = t3["A.taylor_or_gate_mismatch.parts"]
    ev["A.report_number_mismatch"] = {"contradicted_statements": static["report_statements"]["contradicted_statements"],
                                      "numbers_beyond_printed_precision": static["report_statements"]["numbers_beyond_printed_precision"]}

    nt = static["notes"]
    n = {
        "N.check_not_portable_to_main": bool(nt["N.check_not_portable_to_main"]["note"]),
        "N.gate_ir_log_dominance": bool(nt["N.gate_ir_log_dominance"]["note"]),
        "N.lean_scope": bool(nt["N.lean_scope"]["note"]),
        "N.h_sector_amplitude": bool(nt["N.h_sector_amplitude"]["note"]),
        "N.regge_ir_shift_asymptotic": bool(nt["N.regge_ir_shift_asymptotic"]["note"]),
        "N.attestation_literals": bool(static["attestation_literals"]["note"]),
    }
    return r, a, n, ev


def main(argv: list[str] | None = None) -> int:
    global RES
    args = sys.argv[1:] if argv is None else argv
    if "--results-dir" in args:
        RES = Path(args[args.index("--results-dir") + 1])
    static = load("s_static_evidence.json")
    p1 = load("p1_rebuild.json")
    ref = load("p1_reference_50d.json")
    p2 = load("p2_species_audit.json")
    p3 = load("p3_taylor_gate_audit.json")

    frozen = {
        "F1": build_inputs(static, p1, ref, p2, p3, p1_variant="lane", p2_set="F1", p3_set="F1"),
        "F2": build_inputs(static, p1, ref, p2, p3, p1_variant="repaired", p2_set="F2", p3_set="F2"),
        "F3": build_inputs(static, p1, ref, p2, p3, p1_variant="lane", p2_set="F3", p3_set="F1"),
    }
    s_c_hh_only = build_inputs(static, p1, ref, p2, p3, p1_variant="lane", p2_set="F2", p3_set="F2")
    s_gpsi_only = build_inputs(static, p1, ref, p2, p3, p1_variant="repaired", p2_set="F2", p3_set="F1")
    s_no_clause = build_inputs(static, p1, ref, p2, p3, p1_variant="repaired", p2_set="F2", p3_set="F2")
    flags_nc, per_nc = sensitivity_p3_without_strict_clause(p3)
    s_no_clause["pillar_P3"] = flags_nc
    for m, v in per_nc.items():
        s_no_clause["pillar_P1"]["mechanisms"][m]["w26_1r2_admissible_all_sectors"] = v["admissible_all_sectors_both_c_hh_modes"]
    sens = {"S_c_hh_repair_only": s_c_hh_only, "S_gamma_psi_repair_only": s_gpsi_only,
            "S_F2_without_strict_improvement_clause": s_no_clause}

    outs, blobs = run_w45_reducer({**frozen, **sens})
    frozen_files = load("c_custody_replay.json")["custody"]["frozen_files"]
    blob_ok = all(blobs[n]["blob"] == frozen_files[n]["blobs"][FINAL[:8]] for n in ("verdict.py", "design_gate.json"))
    replay = {
        "schema_version": "w46_xfermionscat_w45_reducer_replay_v1",
        "audited_final_commit": FINAL,
        "reducer_files": blobs,
        "reducer_blobs_match_audited_commit": blob_ok,
        "committed_pair": list(COMMITTED_PAIR),
        "frozen_sets": {},
        "sensitivity_sets": {},
        "inputs": {**frozen, **sens},
    }
    for k in frozen:
        o = outs[k]
        replay["frozen_sets"][k] = {**o, "pair_differs_from_committed": (o["verdict"], o["sub_verdict"]) != COMMITTED_PAIR}
    for k in sens:
        o = outs[k]
        replay["sensitivity_sets"][k] = {**o, "pair_differs_from_committed": (o["verdict"], o["sub_verdict"]) != COMMITTED_PAIR}
    if not blob_ok or any(outs[k]["exit"] != 0 for k in outs):
        raise RuntimeError("the audited reducer replay did not run on the committed bytes")

    s, s_ev = scope_invariants()
    r, a, n, ev = triggers(static, replay)
    inputs = {
        "schema_version": "w46_xfermionscat_verdict_inputs_v1",
        "audited_final_commit": FINAL,
        "scope_invariants": s,
        "refute_triggers": r,
        "amend_triggers": a,
        "notes": n,
    }
    evidence = {
        "schema_version": "w46_xfermionscat_trigger_evidence_v1",
        "audited_final_commit": FINAL,
        "scope_invariants_evidence": s_ev,
        "trigger_evidence": ev,
        "values": {**s, **r, **a, **n},
    }
    RES.mkdir(parents=True, exist_ok=True)
    (RES / "w45_verdict_replay.json").write_text(dump(replay), encoding="utf-8")
    (RES / "trigger_evidence.json").write_text(dump(evidence), encoding="utf-8")
    (RES / "verdict_inputs.json").write_text(dump(inputs), encoding="utf-8")
    res = subprocess.run([sys.executable, "-B", str(LANE / "verdict.py"), str(RES / "verdict_inputs.json"),
                          str(RES / "verdict.json")], cwd=LANE, capture_output=True, text=True, check=False)
    print(res.stdout.strip() or res.stderr.strip())
    for k in ("F1", "F2", "F3"):
        o = replay["frozen_sets"][k]
        print(f"W45 reducer {k}: {o['verdict']} / {o['sub_verdict']} reasons={o['reasons']}")
    for k in sens:
        o = replay["sensitivity_sets"][k]
        print(f"sensitivity {k}: {o['verdict']} / {o['sub_verdict']}")
    return res.returncode


if __name__ == "__main__":
    raise SystemExit(main())
