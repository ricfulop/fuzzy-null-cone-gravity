"""Verdict assembly of W47-XEIKONAL: scope invariants, trigger mapping, input sets F1-F4 and the frozen reducer.

Reads the committed pillar and probe results (results/*.json), computes the scope invariants S.* by scans of this
lane, evaluates the W46 frozen verdict.py (f84ba1e7 bytes, as a subprocess) on input sets F1, F2, F3 and F4,
maps every refute trigger R.*, amend trigger A.* and note N.* of design_gate.json to a boolean, writes
results/verdict_inputs.json and results/audit_summary.json, and runs the frozen Task-0 verdict.py, which writes
results/verdict.json.
"""
from __future__ import annotations

import ast
import json
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import audit_common as AC  # noqa: E402

OUTCOME_FLAGS = ("E1_UNITARITY_EXTERIOR_GE_RS", "E1_CAUSALITY_EXTERIOR_GE_RS", "E1_UNITARITY_OUTER_GE_2RS",
                 "E1_CAUSALITY_OUTER_GE_2RS")
NETWORK_MODULES = {"socket", "ssl", "urllib", "urllib2", "urllib3", "http", "httplib", "requests", "httpx", "aiohttp",
                   "ftplib", "smtplib", "poplib", "imaplib", "telnetlib", "xmlrpc", "websocket", "websockets",
                   "paramiko", "asyncssh", "boto3", "botocore", "modal", "grpc"}
REMOTE_WORDS = set("push fetch pull ls-remote curl wget ssh scp rsync".split())
TEXT_SUFFIXES = {".py", ".md", ".json", ".tsv", ".lean", ".txt", ".cfg", ".toml", ".csv"}
NEGATION = re.compile(r"\b(no|not|never|nor|neither|without|cannot|none|false)\b|n't|outside (the )?scope|"
                      r"out of scope|beyond (the )?scope|excluded|refrain", re.IGNORECASE)


def res(name: str) -> dict[str, Any]:
    path = AC.RESULTS / f"{name}.json"
    if not path.exists():
        raise AC.IncompleteAuditError(f"missing result {path.name}")
    return AC.load_strict_json(path)


# ------------------------------------------------------------------------------------------------ scope scans
def lane_files() -> list[Path]:
    out = []
    for p in sorted(LANE.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts and ".pytest_cache" not in p.parts and ".lake" not in p.parts:
            out.append(p)
    return out


def audit_tip() -> str:
    """The last commit that touches this lane (HEAD on the audit branch; the audit's own tip on a later main)."""
    tip = AC.git_ok("log", "-1", "--format=%H", "HEAD", "--", f"{AC.LANE_REL}/", f"{AC.MIRROR_REL}/").strip()
    return tip or AC.git_ok("rev-parse", "HEAD").strip()


def uncommitted_paths() -> list[str]:
    out = AC.git_ok("status", "--porcelain", "--untracked-files=all")
    paths = []
    for ln in out.splitlines():
        if not ln.strip():
            continue
        path = ln[3:]
        if " -> " in path:
            paths.extend(path.split(" -> "))
        else:
            paths.append(path)
    return [p.strip().strip('"') for p in paths]


def scope_baseline() -> dict[str, Any]:
    tip = audit_tip()
    desc = AC.is_ancestor(AC.MAIN, "HEAD") and AC.is_ancestor(AC.MAIN, tip)
    quarantine = {q[:8]: AC.is_ancestor(q, "HEAD") for q in AC.GATE["git_baseline"]["quarantined_non_ancestors"]}
    return {"descends_from_base": desc, "quarantined_ancestors": quarantine,
            "ok": bool(desc and not any(quarantine.values()))}


def scope_files() -> dict[str, Any]:
    """S.file_scope as frozen: the committed diff from the base to the audit tip touches only the lane and mirror.
    Only branch-independent content is recorded, so that the record replays byte-identically on main."""
    tip = audit_tip()
    allowed = tuple(AC.GATE["git_baseline"]["allowed_write_paths"])
    committed = [p for p in AC.git_ok("diff", "--name-only", AC.MAIN, tip).split("\n") if p]
    outside = sorted({p for p in committed if not p.startswith(allowed)})
    return {"outside_allowed": outside, "ok": not outside}


def scope_read_only() -> dict[str, Any]:
    tip = audit_tip()
    prefixes = [f"{AC.W46_LANE_REL}/", f"{AC.W46_MIRROR_REL}/", f"{AC.XF_REL}/", f"{AC.P3D_REL}/", f"{AC.FS_REL}/"]
    changed = [p for p in AC.git_ok("diff", "--name-only", AC.MAIN, tip, "--", *prefixes).split("\n") if p]
    dirty = [p for p in uncommitted_paths() if p.startswith(tuple(prefixes))]
    pins = {}
    for rel, pin in AC.GATE["read_only_inputs_sha256"].items():
        head_ok = AC.sha256_bytes(AC.git_blob("HEAD", rel)) == pin
        wt = AC.REPO / rel
        wt_ok = wt.exists() and AC.sha256_file(wt) == pin
        pins[rel] = bool(head_ok and wt_ok)
    return {"changed_vs_base": changed, "uncommitted": dirty, "pins_ok": pins,
            "ok": bool(not changed and not dirty and all(pins.values()))}


def foreign_module_names() -> set[str]:
    names = set()
    for rel in (AC.W46_LANE_REL, AC.XF_REL, AC.P3D_REL, AC.FS_REL):
        for path in AC.tree_blobs(AC.MAIN, f"{rel}/"):
            if path.endswith(".py"):
                names.add(Path(path).stem)
    return names


def scope_imports() -> dict[str, Any]:
    own = {p.stem for p in LANE.rglob("*.py") if "__pycache__" not in p.parts}
    foreign = foreign_module_names() - own
    child = "w46_child_replay"
    bad: list[dict[str, Any]] = []
    for path in sorted(LANE.rglob("*.py")):
        if "__pycache__" in path.parts:
            continue
        rel = path.relative_to(LANE).as_posix()
        tree = ast.parse(path.read_text(encoding="utf-8"))
        is_child = path.stem == child
        top_level = {id(n) for n in tree.body}
        for node in ast.walk(tree):
            mods: list[str] = []
            if isinstance(node, ast.Import):
                mods = [a.name.split(".")[0] for a in node.names]
            elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
                mods = [node.module.split(".")[0]]
            for m in mods:
                if m == child:
                    bad.append({"file": rel, "line": node.lineno, "issue": "imports the child harness"})
                if m in foreign:
                    if not is_child or id(node) in top_level:
                        bad.append({"file": rel, "line": node.lineno, "issue": f"imports audited-lane module {m}"})
            if isinstance(node, ast.Call):
                fn = ast.unparse(node.func)
                args = " ".join(ast.unparse(a) for a in node.args)
                if fn in ("sys.path.insert", "sys.path.append", "sys.path.extend"):
                    if not is_child and "str(LANE)" not in args:
                        bad.append({"file": rel, "line": node.lineno, "issue": f"sys.path change {args}"})
                if fn.endswith("spec_from_file_location") and "LANE" not in args:
                    bad.append({"file": rel, "line": node.lineno, "issue": "loads a module from outside this lane"})
                if fn in ("importlib.import_module", "__import__", "runpy.run_path", "runpy.run_module", "exec"):
                    bad.append({"file": rel, "line": node.lineno, "issue": f"dynamic import {fn}"})
    return {"foreign_modules_checked": len(foreign), "violations": bad, "ok": not bad}


def _docstring_ids(tree: ast.AST) -> set[int]:
    ids = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) and node.body:
            first = node.body[0]
            if isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant):
                ids.add(id(first.value))
    return ids


def scope_network() -> dict[str, Any]:
    bad = []
    for path in sorted(LANE.rglob("*.py")):
        if "__pycache__" in path.parts:
            continue
        rel = path.relative_to(LANE).as_posix()
        tree = ast.parse(path.read_text(encoding="utf-8"))
        docs = _docstring_ids(tree)
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for a in node.names:
                    if a.name.split(".")[0] in NETWORK_MODULES:
                        bad.append({"file": rel, "line": node.lineno, "issue": f"network module {a.name}"})
            elif isinstance(node, ast.ImportFrom) and node.module and node.module.split(".")[0] in NETWORK_MODULES:
                bad.append({"file": rel, "line": node.lineno, "issue": f"network module {node.module}"})
            elif isinstance(node, ast.Constant) and isinstance(node.value, str) and id(node) not in docs:
                v = node.value
                if re.search(r"https?://", v) or v.strip() in REMOTE_WORDS:
                    bad.append({"file": rel, "line": node.lineno, "issue": f"remote token {v[:40]!r}"})
    return {"violations": bad, "ok": not bad}


def text_of(path: Path) -> str:
    data = path.read_bytes()
    return data.decode("utf-8", errors="replace") if path.suffix in TEXT_SUFFIXES else data.decode("latin-1")


def sentences(text: str) -> list[str]:
    return [s for s in re.split(r"(?<=[.!?;])\s+|\n\s*\n|\n[-*|#]", text) if s.strip()]


def claim_scan(patterns: list[re.Pattern[str]], extra: re.Pattern[str] | None = None) -> list[dict[str, Any]]:
    """Sentences that match a pattern (and the extra pattern, when given) but carry no negation."""
    bad = []
    for path in lane_files():
        if path.suffix not in TEXT_SUFFIXES:
            continue
        rel = path.relative_to(LANE).as_posix()
        for s in sentences(text_of(path)):
            flat = " ".join(s.split())
            if any(p.search(flat) for p in patterns) and (extra is None or extra.search(flat)):
                if not NEGATION.search(flat):
                    bad.append({"file": rel, "sentence": flat[:240]})
    return bad


def scope_claims() -> dict[str, Any]:
    micro = "micro" + "state"
    pats = [re.compile(r"full\s+(4D\s+)?(quantum[- ])?gravitation\w*\s+consisten", re.IGNORECASE),
            re.compile(r"full\s+(4D\s+)?(QG|quantum[- ]gravity)\s+consisten", re.IGNORECASE),
            re.compile(r"interior\s+" + micro, re.IGNORECASE),
            re.compile(r"black[- ]hole\s+interior\s+(dynamics|evolution|" + micro + ")", re.IGNORECASE)]
    bad = claim_scan(pats)
    return {"violations": bad, "ok": not bad}


def scope_regulators() -> dict[str, Any]:
    reg = re.compile("regu" + r"lator", re.IGNORECASE)
    eq = re.compile(r"\b(equat\w*|equal\w*|identical|same as|identif\w*|coincide\w*|= ?k\b)", re.IGNORECASE)
    bad = claim_scan([reg], eq)
    return {"violations": bad, "ok": not bad}


def scope_refuted_citation() -> dict[str, Any]:
    token = "".join(("ab0a", "e252"))
    hits = []
    for path in lane_files():
        if token in text_of(path).lower():
            hits.append(path.relative_to(LANE).as_posix())
    mirror = AC.REPO / AC.MIRROR_REL
    if mirror.exists():
        for path in sorted(mirror.rglob("*")):
            if path.is_file() and token in text_of(path).lower():
                hits.append("mirror/" + path.relative_to(mirror).as_posix())
    return {"files_citing": hits, "ok": not hits}


def scope_invariants() -> tuple[dict[str, bool], dict[str, Any]]:
    det = {"S.baseline_and_quarantine": scope_baseline(), "S.file_scope": scope_files(),
           "S.read_only_inputs_unchanged": scope_read_only(), "S.zero_shared_imports": scope_imports(),
           "S.no_refuted_w26_1_citation": scope_refuted_citation(),
           "S.no_full_consistency_or_bh_interior_claim": scope_claims(),
           "S.regulators_not_equated": scope_regulators(), "S.zero_remote_compute": scope_network()}
    return {k: bool(v["ok"]) for k, v in det.items()}, det


# ------------------------------------------------------------------------------------------------ input sets
def w46_pair(out: dict[str, Any]) -> list[Any]:
    return [out["verdict"], out["sub_verdict"]]


def input_sets(e1: dict[str, Any], e2: dict[str, Any], e3: dict[str, Any], p1: dict[str, Any],
               p2: dict[str, Any], p3: dict[str, Any]) -> dict[str, Any]:
    e1_f1 = dict(e1["gate_flags_F1"])
    e2_f1 = dict(e2["gate_flags"])
    e3_f1 = dict(e3["F1"]["gate_flags"])
    # F2: the four outcome flags over the W46 grids and the dense grid, lowered only on a confirmed violation
    e1_f2 = dict(e1_f1)
    for k in OUTCOME_FLAGS:
        e1_f2[k] = bool(p2["F2_flags"][k])
    # F3: the repaired model; outcome flags over the W46 grids (Probe 1) and the dense grid (Probe 2); the Born flag
    # re-read from the repaired extrema; E2 and E3 consume no repaired quantity (graviton ACV Gaussian, W45 rows)
    e1_f3 = dict(e1_f2)
    for k in OUTCOME_FLAGS:
        e1_f3[k] = bool(p1["F3_grid"]["threshold_flags"][k] and p2["F3_flags_rebuild_resolved"][k])
    thr = AC.load_strict_json_text(AC.git_text(AC.W46_FINAL, f"{AC.W46_LANE_REL}/design_gate.json"))
    born_min = thr["pillar_E1_acv_eikonal_resummation"]["thresholds"]["born_violation_min_s_dag_s"]
    born_f3 = p1["headline_extrema_F1_F3_F3a"]["max_born_dag_s_sqrt_s_ge_035"]["F3"] > born_min
    e1_f3["E1.born_violation_and_elastic_iteration_certified"] = bool(
        e1_f1["E1.born_violation_and_elastic_iteration_certified"] and born_f3)
    sets = {"F1": (e1_f1, e2_f1, e3_f1), "F2": (e1_f2, e2_f1, e3_f1), "F3": (e1_f3, e2_f1, e3_f1),
            "F4": (p3["F4_E1_flags"], p3["F4_E2_flags"], p3["F4_E3_flags"])}
    committed = list(AC.w46_committed_pair())
    out: dict[str, Any] = {"committed_pair": committed}
    for name, (f1, f2, f3) in sets.items():
        r = AC.run_w46_verdict(AC.build_w46_inputs(f1, f2, f3))
        out[name] = {"pillar_E1": f1, "pillar_E2": f2, "pillar_E3": f3, "w46_verdict": r["verdict"],
                     "w46_sub_verdict": r["sub_verdict"], "w46_reasons": r["reasons"],
                     "differs_from_committed": w46_pair(r) != committed}
    return out


# ------------------------------------------------------------------------------------------------ triggers
def boundary_fires(p2: dict[str, Any]) -> dict[str, Any]:
    """A.regime_boundary_discontinuity: jumps at every boundary kind; the sqrt(s)-direction drop criterion applies
    to the alpha = 1 and alpha = 25 boundaries (the tail switch is a boundary in b at fixed sqrt(s))."""
    pairs = p2["boundaries"]["pairs"]
    jump_pairs = [p for p in pairs if p["w46_jumps"]]
    drop_pairs = [p for p in pairs if p["w46_drops"] and p["kind"].startswith("alpha_")]
    return {"n_pairs": len(pairs), "n_jump_pairs": len(jump_pairs), "n_drop_pairs_alpha": len(drop_pairs),
            "kinds_with_jump": sorted({p["kind"] for p in jump_pairs}),
            "kinds_with_drop": sorted({p["kind"] for p in drop_pairs}),
            "fires": bool(jump_pairs or drop_pairs)}


def accuracy(e1: dict[str, Any], e2: dict[str, Any], e3: dict[str, Any], rr: dict[str, Any]) -> dict[str, Any]:
    w46_gate = AC.load_strict_json_text(AC.git_text(AC.W46_FINAL, f"{AC.W46_LANE_REL}/design_gate.json"))
    t1 = w46_gate["pillar_E1_acv_eikonal_resummation"]["thresholds"]
    t2 = w46_gate["pillar_E2_tidal_horizon_crossover"]["thresholds"]
    t3 = w46_gate["pillar_E3_principal3d_horizon_bridge"]["thresholds"]
    ge = e1["global_extrema"]
    # the seven bisected roots per rung that the W46 max_root_bracket_rel covers (e2_tidal_horizon_crossover.py:232)
    bracketed = ("sqrt_s_onset_Im1_M_P", "sqrt_s_onset_2Im1_M_P", "sqrt_s_onset_P50_M_P", "sqrt_s_Rs_eq_bI_M_P",
                 "sqrt_s_BH_Im1_M_P", "sqrt_s_BH_2Im1_M_P", "sqrt_s_BH_P50_M_P")
    root_dev = max(e2["comparison_with_committed"]["max_rel_dev"][k] for k in bracketed)
    alpha_top = e3["F1"]["species"]["alpha_P3D_top"]
    rows = {
        "overlap": (max(e1["overlap"]["max_re_rel"], e1["overlap"]["max_im_rel"]), t1["overlap_re_rel_max"]),
        "regge_50_digit": (rr["mp50_full_precision_replay"]["max_metric"], t1["mp50_regge_rel_max"]),
        "unitarity": (max(ge["max_s_eik_dag_s_ge_Rs"] - 1.0, -ge["min_im_delta_ge_Rs"]), t1["unitarity_contraction_tol"]),
        "shapiro": (e1["pm"]["shapiro_max_rel_err"], t1["shapiro_gr_large_b_rel_max"]),
        "pm_3": (e1["pm"]["theta3_bJ_60digit_rel_err_at_1e-8"], t1["deflection_3pm_rel_max"]),
        "elastic_cut": (e1["elastic_and_controls"]["elastic_optical_err"], t1["elastic_1loop_cut_rel_max"]),
        "root_bracket": (root_dev, t2["root_bracket_rel_max"]),
        "arb_crosscheck": (e2["w46_committed_root_max_rel_residual"], t2["arb_crosscheck_rel_max"]),
        "alpha_ref": (abs(alpha_top - t3["principal3d_alpha_ref"]) / t3["principal3d_alpha_ref"],
                      t3["principal3d_alpha_rel_tol"]),
    }
    table = {k: {"audit_value": float(v), "w46_threshold": float(t), "ten_times_threshold": 10.0 * float(t),
                 "exceeds": bool(v > 10.0 * t)} for k, (v, t) in rows.items()}
    exact = bool(e1["exactness_checks"]["clause2_fires"])
    return {"metrics": table, "exactness_clause_fires": exact,
            "fires": bool(exact or any(r["exceeds"] for r in table.values()))}


def triggers(c_cus: dict[str, Any], c_rep: dict[str, Any], c_lean: dict[str, Any], e1: dict[str, Any],
             e2: dict[str, Any], e3: dict[str, Any], p1: dict[str, Any], p2: dict[str, Any], p3: dict[str, Any],
             st: dict[str, Any], rr: dict[str, Any], sets: dict[str, Any]) -> tuple[dict[str, bool], dict[str, bool],
                                                                                  dict[str, bool], dict[str, Any]]:
    fc = c_rep["faithful_clone"]["conditions"]
    lc = c_lean["conditions"]
    refute = {
        "R.custody_breach": bool(c_cus["custody_breach"]),
        "R.replay_breach": not bool(fc["P1_reproduce_check_exit0"] and fc["P2_pytest_exactly_34_passed"]
                                    and lc["P3_independent_compile_clean"] and lc["P4_all_mutations_rejected"]),
        "R.frozen_verdict_flip": bool(any(sets[k]["differs_from_committed"] for k in ("F1", "F2", "F3"))),
    }
    bnd = boundary_fires(p2)
    acc = accuracy(e1, e2, e3, rr)
    cnt = e3["counting_checks"]
    count_fires = bool(cnt["limit_rel_dev_at_2_40"] > 1e-3 or cnt["max_rel_dev_w46_formula_vs_w45_rows"] > 1e-12)
    amend = {
        "A.inherited_w45_defects": bool(p1["A_inherited_w45_defects_static"]),
        "A.regime_boundary_discontinuity": bnd["fires"],
        "A.evaluator_dense_artifact": bool(p2["A_evaluator_dense_artifact"]),
        "A.ceiling_horizon_conditional_bridge": bool(sets["F4"]["differs_from_committed"]
                                                     or p3["derived"]["subdominance_set_empty"]
                                                     or p3["derived"]["species_cell_below_200ln2"]),
        "A.hardcoded_or_tautological_certification": bool(st["A_hardcoded_or_tautological_certification"]),
        "A.accuracy_claim_overstated": acc["fires"],
        "A.principal3d_counting_mismatch": count_fires,
        "A.report_number_mismatch": bool(rr["A_report_number_mismatch"]),
    }
    mc = c_rep["main_clone"]["conditions"]
    notes = {
        "N.check_not_portable_to_main": bool(all(fc.values()) and not all(mc.values())),
        "N.cemz_ir_log_dominance": bool(e1["cemz_ir_dominance"]["ir_log_dominates"]),
        "N.born_violation_trivial": bool(e1["born_triviality"]["born_threshold_set_by_phase_size_0p05"]),
        "N.attestation_literals": bool(st["N_attestation_literals"]),
        "N.arb_check_scope": bool(st["N_arb_check_scope"]),
        "N.lean_scope": bool(st["N_lean_scope"]),
        "N.model_jmin_clamp": bool(st["N_model_jmin_clamp"]),
        "N.principal3d_counting_model_not_dynamics": bool(st["N_principal3d_counting_model_not_dynamics"]),
    }
    detail = {"boundary": bnd, "accuracy": acc,
              "counting": {"limit_rel_dev_at_2_40": cnt["limit_rel_dev_at_2_40"],
                           "max_rel_dev_w46_formula_vs_w45_rows": cnt["max_rel_dev_w46_formula_vs_w45_rows"],
                           "all_w45_rows_within_12_digit_rounding": cnt["all_w45_rows_within_12_digit_rounding"]}}
    return refute, amend, notes, detail


def run() -> dict[str, Any]:
    c_cus, c_rep, c_lean = res("c_custody"), res("c_replay"), res("c_lean")
    e1, e2, e3 = res("e1_rebuild"), res("e2_rebuild"), res("e3_rebuild")
    p1, p2, p3 = res("p1_inherited"), res("p2_dense"), res("p3_ceiling")
    st, rr = res("s_static"), res("r_report")
    sets = input_sets(e1, e2, e3, p1, p2, p3)
    refute, amend, notes, detail = triggers(c_cus, c_rep, c_lean, e1, e2, e3, p1, p2, p3, st, rr, sets)
    scope, scope_detail = scope_invariants()
    inputs = {
        "schema_version": "w47_xeikonal_verdict_inputs_v1",
        "audited_final_commit": AC.GATE["audited"]["final_commit"],
        "scope_invariants": scope, "refute_triggers": refute, "amend_triggers": amend, "notes": notes,
    }
    summary = {"schema_version": "w47_xeikonal_audit_summary_v1", "input_sets": sets, "trigger_detail": detail,
               "scope_detail": scope_detail}
    return {"inputs": inputs, "summary": summary}


def run_frozen_verdict() -> dict[str, Any]:
    proc = subprocess.run([sys.executable, "-I", "-B", str(LANE / "verdict.py"),
                           str(AC.RESULTS / "verdict_inputs.json"), str(AC.RESULTS / "verdict.json")],
                          capture_output=True, text=True, env=AC.child_env(), timeout=600, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"frozen verdict.py failed: {proc.stderr[-2000:]}")
    return AC.load_strict_json(AC.RESULTS / "verdict.json")


def main() -> int:
    doc = run()
    AC.write_json(AC.RESULTS / "verdict_inputs.json", doc["inputs"])
    AC.write_json(AC.RESULTS / "audit_summary.json", doc["summary"])
    v = run_frozen_verdict()
    print(json.dumps({"verdict": v["verdict"], "rule": v["rule_applied"], "refute": v["refute_triggers_fired"],
                      "amend": v["amend_triggers_fired"], "notes": v["notes_raised"],
                      "scope": doc["inputs"]["scope_invariants"],
                      "w46_pairs": {k: [doc["summary"]["input_sets"][k]["w46_verdict"],
                                        doc["summary"]["input_sets"][k]["w46_sub_verdict"]]
                                    for k in ("F1", "F2", "F3", "F4")}}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
