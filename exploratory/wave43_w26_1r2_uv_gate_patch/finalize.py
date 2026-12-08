"""Finalize the lane: scope invariants, patch checks, deliverables, the frozen verdict, the proposed
amendment AMD-01, the manifest and the byte-identical mirror.

One round:
  1. pytest -W error -p no:cacheprovider       -> results/pytest.json (counts only, no timings)
  2. hygiene.py                                 -> results/hygiene.json
  3. reproduce.py --check --pre-verdict         -> D.reproduce_check_pass
  4. scope invariants (git and file scans), patch checks (from the records), deliverables
                                                -> results/verdict_inputs.json, results/deliverables.json
     the frozen verdict.py on those checks      -> results/verdict.json
     the same rules with AMD-01's M3 criterion  -> results/amendment_01.json (proposed, not accepted here)
  5. results/manifest.json (SHA-256 of every lane file but itself)
  6. mirror: artifacts/wave43-w26-1r2-uv-gate-patch-2026-12-07/ := the lane, byte for byte
Rounds repeat until a round changes no lane file and the mirror equals the lane, so every record
describes the final tree (the mirror's own scan and the mirror check settle after two or three rounds).

    python finalize.py
"""
from __future__ import annotations

import ast
import hashlib
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True
LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import w43_common as W  # noqa: E402

LATE = ("deliverables.json", "verdict_inputs.json", "verdict.json", "amendment_01.json")
CONSISTENCY_SENTENCE = "This is not a proof of full gravitational consistency."
REGULATOR_SENTENCE = "The Paper I and Paper II regulators are not equated"
NETWORK_MODULES = {"requests", "httpx", "urllib", "urllib3", "aiohttp", "websockets", "socket", "http", "ftplib",
                   "smtplib", "boto3", "botocore", "modal", "runpod", "paramiko", "fabric", "ray", "dask", "torch",
                   "jax", "cupy", "tensorflow", "google", "azure", "grpc"}
NETWORK_COMMANDS = re.compile(r"""["'](ssh|scp|rsync|curl|wget|gcloud|aws|kubectl|sbatch|nvidia-smi)["']""")


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def git_rc(*args: str) -> int:
    return subprocess.run(["git", "-C", str(W.REPO), *args], capture_output=True, text=True).returncode


def git_blob_sha1(data: bytes) -> str:
    return hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()


def run_py(args: list[str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run([sys.executable, "-B", *args], cwd=LANE, env=W.child_env(), capture_output=True, text=True,
                          timeout=7200)


def run_pytest() -> dict[str, Any]:
    proc = subprocess.run([sys.executable, "-B", "-m", "pytest", "-W", "error", "-p", "no:cacheprovider", "-q", "tests"],
                          cwd=LANE, env=W.child_env(), capture_output=True, text=True, timeout=3600)
    lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
    last = lines[-1] if lines else ""
    counts = dict.fromkeys(("passed", "failed", "errors", "skipped", "warnings", "deselected", "xfailed", "xpassed"), 0)
    for n, word in re.findall(r"(\d+) (passed|failed|errors?|skipped|warnings?|deselected|xfailed|xpassed)", last):
        counts[{"error": "errors", "warning": "warnings"}.get(word, word)] = int(n)
    clean = (proc.returncode == 0 and counts["passed"] >= 1
             and all(counts[k] == 0 for k in counts if k != "passed"))
    return {"command": "python -B -m pytest -W error -p no:cacheprovider -q tests", **counts,
            "exit_code": proc.returncode, "D.pytest_clean": clean}


def mirror_identical() -> bool:
    mirror = W.REPO / W.MIRROR_REL
    if not mirror.exists():
        return False
    proc = subprocess.run(["diff", "-r", str(W.LANE), str(mirror)], capture_output=True, text=True)
    return proc.returncode == 0 and proc.stdout == "" and proc.stderr == ""


def lane_files() -> list[Path]:
    return sorted(p for p in LANE.rglob("*") if p.is_file())


def manifest() -> dict[str, Any]:
    files = {p.relative_to(LANE).as_posix(): W.sha256_file(p) for p in lane_files()
             if p.relative_to(LANE).as_posix() != "results/manifest.json"}
    return {"lane": W.LANE_REL, "count": len(files), "sha256": files}


def snapshot() -> dict[str, str]:
    return {p.relative_to(LANE).as_posix(): W.sha256_file(p) for p in lane_files()}


def sync_mirror() -> None:
    dst = W.REPO / W.MIRROR_REL
    src_files = {p.relative_to(LANE) for p in lane_files()}
    dst_files = {p.relative_to(dst) for p in dst.rglob("*") if p.is_file()} if dst.exists() else set()
    extra = dst_files - src_files
    if extra:
        raise RuntimeError(f"the mirror holds {len(extra)} file(s) the lane lacks; inspect before deleting anything")
    for rel in sorted(src_files):
        target = dst / rel
        data = (LANE / rel).read_bytes()
        if not target.exists() or target.read_bytes() != data:
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(data)


# ---------------------------------------------------------------------------
# Scope invariants
# ---------------------------------------------------------------------------
def scope_invariants() -> tuple[dict[str, bool], dict[str, Any]]:
    gate = W.load_strict_json(LANE / "design_gate.json")
    detail: dict[str, Any] = {}

    base_ok = git_rc("merge-base", "--is-ancestor", W.BASE_COMMIT, "HEAD") == 0
    quarantined_ancestors = [c for c in W.QUARANTINED if git_rc("merge-base", "--is-ancestor", c, "HEAD") == 0]
    detail["baseline"] = {"base_is_ancestor_of_HEAD": base_ok, "quarantined_ancestors_of_HEAD": quarantined_ancestors}

    changed = set(W.git("diff", "--name-only", W.BASE_COMMIT, "HEAD").splitlines())
    for line in W.git("status", "--porcelain", "--untracked-files=all").splitlines():
        path = line[3:]
        changed |= set(path.split(" -> ")) if " -> " in path else {path}
    allowed = (W.LANE_REL + "/", W.MIRROR_REL + "/")
    outside = sorted(p.strip('"') for p in changed if not p.strip('"').startswith(allowed))
    detail["file_scope"] = {"paths_changed_since_base": len(changed), "paths_outside_lane_or_mirror": outside}

    lanes_ok = True
    lane_detail = {}
    for rel, commit, count in ((W.W29_REL, W.TARGET_COMMIT, gate["pinned_inputs"]["target"]["files"]),
                               (W.X26_REL, W.AUDIT_COMMIT, gate["pinned_inputs"]["audit"]["files"])):
        pinned = W.tree_files(commit, rel)
        root = W.REPO / rel
        present = {p.relative_to(root).as_posix(): git_blob_sha1(p.read_bytes()) for p in root.rglob("*") if p.is_file()}
        same = present == pinned and len(pinned) == count
        lanes_ok &= same
        lane_detail[rel] = {"pinned_files": len(pinned), "files_on_disk": len(present), "identical": same}
    sha_ok = {path: W.sha256_file(W.REPO / path) == sha for path, sha in gate["pinned_inputs"]["sha256"].items()}
    detail["read_only_inputs"] = {"lanes": lane_detail, "pinned_sha256_hold": sum(sha_ok.values()),
                                  "pinned_sha256_total": len(sha_ok)}

    report = (LANE / "report.md").read_text(encoding="utf-8") if (LANE / "report.md").exists() else ""
    cons_lines = [ln for ln in report.splitlines() if "gravitational consistency" in ln.lower()]
    cons_negated = all(re.search(r"\b(not|no|never|without)\b", ln.lower()) for ln in cons_lines)
    gate_mod = W.load_patched_gate()
    gate_flag = gate_mod.HONEST_OPEN_ASSUMPTIONS.get("full_gravitational_consistency_claimed") is False
    reg_lines = [ln for ln in report.splitlines() if "regulator" in ln.lower()]
    reg_negated = all(re.search(r"\b(not|no|never|without)\b", ln.lower()) for ln in reg_lines)
    detail["prose"] = {"consistency_sentence_present": CONSISTENCY_SENTENCE in report,
                       "consistency_lines_all_negated": cons_negated, "gate_flag_false": gate_flag,
                       "regulator_sentence_present": REGULATOR_SENTENCE in report,
                       "regulator_lines_all_negated": reg_negated}

    imports: set[str] = set()
    commands = []
    for p in sorted(LANE.rglob("*.py")):
        src = p.read_text(encoding="utf-8")
        for node in ast.walk(ast.parse(src)):
            if isinstance(node, ast.Import):
                imports |= {a.name.split(".")[0] for a in node.names}
            elif isinstance(node, ast.ImportFrom) and node.module:
                imports.add(node.module.split(".")[0])
        commands += NETWORK_COMMANDS.findall(src)
    detail["compute"] = {"network_or_gpu_imports": sorted(imports & NETWORK_MODULES),
                         "remote_commands": sorted(set(commands))}

    checks = {
        "S.baseline_and_quarantine": base_ok and not quarantined_ancestors,
        "S.file_scope": len(changed) > 0 and not outside,
        "S.read_only_inputs_pinned": lanes_ok and all(sha_ok.values()) and len(sha_ok) == 9,
        "S.no_full_consistency_claim": CONSISTENCY_SENTENCE in report and cons_negated and gate_flag,
        "S.regulators_not_equated": REGULATOR_SENTENCE in report and reg_negated,
        "S.zero_remote_compute": not (imports & NETWORK_MODULES) and not commands,
    }
    return checks, detail


# ---------------------------------------------------------------------------
# Patch checks (from the committed records)
# ---------------------------------------------------------------------------
def patch_checks() -> tuple[dict[str, bool], dict[str, str]]:
    r = {name: W.load_strict_json(W.RESULTS / f"{name}.json")
         for name in ("static_checks", "boundary_table", "x26_replay", "w26_rows", "fuzz", "mutants")}
    sc, bt, rx, wr, fz, mu = (r[k]["checks"] for k in r)
    rows = r["boundary_table"]["rows"]
    checks = {
        "P.bounds_pinned_eef277c3": sc["P.bounds_pinned_eef277c3"],
        "P.math_path_ast_identical": sc["P.math_path_ast_identical"],
        "P.float_conversions_bounded": sc["P.float_conversions_bounded"],
        "P.contract_boundary_table": bt["P.contract_boundary_table"],
        "P.x26_1_historical_21_of_21": rx["P.x26_1_historical_21_of_21"],
        "P.x26_1r_216_of_216": rx["P.x26_1r_216_of_216"],
        "P.x26_1r_expectations_match_record": rx["P.x26_1r_expectations_match_record"],
        "P.x26_1r_four_discrepancies_fixed": rx["x26_1r_four_cases_pass"] and bt["x_rows_pass"],
        "P.w26_1r_guard_and_subnormal_rows": wr["P.w26_1r_guard_and_subnormal_rows"],
        "P.fuzz_w26_1r_generator_clean": fz["P.fuzz_w26_1r_generator_clean"],
        "P.fuzz_boundary_generator_clean": fz["P.fuzz_boundary_generator_clean"],
        "P.fuzz_isolated_clean": fz["P.fuzz_isolated_clean"],
        "P.differential_in_contract_identical": (
            r["boundary_table"]["admitted_rows_differential_identical"] == r["boundary_table"]["admitted_rows"] > 0
            and rx["x26_cases_differential_identical"] and wr["w26_rows_differential_identical"]
            and fz["differential_all_identical"]),
        "P.reverted_fix_mutants_detected": mu["P.reverted_fix_mutants_detected"],
        "P.no_internal_error_or_exception": (
            all(row["checks"]["no_internal_error"] for row in rows)
            and rx["x26_cases_no_internal_error_or_exception"] and rx["x26_w26_probe_gate_no_exception"]
            and wr["w26_rows_no_internal_error"] and fz["no_exception_or_internal_error"]),
    }
    sources = {
        "P.bounds_pinned_eef277c3": "results/static_checks.json", "P.math_path_ast_identical": "results/static_checks.json",
        "P.float_conversions_bounded": "results/static_checks.json", "P.contract_boundary_table": "results/boundary_table.json",
        "P.x26_1_historical_21_of_21": "results/x26_replay.json", "P.x26_1r_216_of_216": "results/x26_replay.json",
        "P.x26_1r_expectations_match_record": "results/x26_replay.json",
        "P.x26_1r_four_discrepancies_fixed": "results/x26_replay.json + results/boundary_table.json (rows X1-X4)",
        "P.w26_1r_guard_and_subnormal_rows": "results/w26_rows.json",
        "P.fuzz_w26_1r_generator_clean": "results/fuzz.json", "P.fuzz_boundary_generator_clean": "results/fuzz.json",
        "P.fuzz_isolated_clean": "results/fuzz.json",
        "P.differential_in_contract_identical": "boundary_table, x26_replay, w26_rows and fuzz records",
        "P.reverted_fix_mutants_detected": "results/mutants.json",
        "P.no_internal_error_or_exception": "boundary_table, x26_replay, w26_rows and fuzz records",
    }
    return {k: bool(v) for k, v in checks.items()}, sources


# ---------------------------------------------------------------------------
# Deliverables, verdict, amendment
# ---------------------------------------------------------------------------
def deliverables(reproduce_pass: bool) -> dict[str, bool]:
    import reproduce as R  # noqa: PLC0415
    lean = W.load_strict_json(W.RESULTS / "lean.json")
    return {
        "D.freeze_unchanged": R.check_freeze(),
        "D.reproduce_check_pass": reproduce_pass,
        "D.pytest_clean": W.load_strict_json(W.RESULTS / "pytest.json")["D.pytest_clean"],
        "D.lean_clean": lean["D.lean_clean"],
        "D.lean_mutations_killed": lean["D.lean_mutations_killed"],
        "D.figures_ok": W.load_strict_json(W.RESULTS / "figures.json")["D.figures_ok"],
        "D.mirror_identical": mirror_identical(),
        "D.hygiene_clean": W.load_strict_json(W.RESULTS / "hygiene.json")["D.hygiene_clean"],
    }


def amended_mutant_check(mu: dict[str, Any]) -> tuple[bool, dict[str, bool]]:
    """AMD-01 (proposed): M3 is judged on boundary row X4 (the same X26-1R case); the other four as frozen."""
    per = {}
    for name, m in mu["mutants"].items():
        per[name] = ("X4_direct_oversize_units" in m["boundary_rows_failed"]) if name == "M3_plain_repr" else m["detected"]
    return all(per.values()), per


def compute(reproduce_pass: bool) -> dict[str, Any]:
    gate = W.load_strict_json(LANE / "design_gate.json")
    V = W.load_by_path("w43_frozen_verdict", LANE / "verdict.py")
    S, s_detail = scope_invariants()
    P, p_sources = patch_checks()
    D = deliverables(reproduce_pass)
    checks = {**S, **P, **D}
    ev = V.evaluate({"checks": checks}, gate)
    mu = W.load_strict_json(W.RESULTS / "mutants.json")
    surviving = mu["surviving_under_frozen_rule"]
    frozen_rules = {"freeze_commit": W.FREEZE_COMMIT,
                    "design_gate_sha256": W.sha256_file(LANE / "design_gate.json"),
                    "verdict_py_sha256": W.sha256_file(LANE / "verdict.py")}
    verdict = {"verdict": ev["verdict"], "evaluation": ev, "frozen_rules": frozen_rules,
               "mutants_surviving_the_frozen_rule": surviving,
               "every_other_check_true": all(v for k, v in checks.items() if k != "P.reverted_fix_mutants_detected")}
    amd_value, per = amended_mutant_check(mu)
    ev_amd = V.evaluate({"checks": checks | {"P.reverted_fix_mutants_detected": amd_value}}, gate)
    m3 = mu["mutants"]["M3_plain_repr"]
    amendment = {
        "id": "AMD-01",
        "status": ("proposed after the freeze by this track; not accepted here; the frozen verdict in "
                   "results/verdict.json stands unless a reviewer accepts this amendment"),
        "frozen_rule": gate["reverted_fix_mutants"]["rule"],
        "frozen_m3": gate["reverted_fix_mutants"]["mutants"]["M3_plain_repr"],
        "observation": ("M3 (the pinned _short, repr then truncate) raises ValueError on units = 10^5000 inside the "
                        "evaluator; the patch's fail-closed wrapper, which M3 keeps, turns it into FAIL_CLOSED_INVALID "
                        "with internal_error:ValueError, and X26-1R's probe checks only the status and the corridor "
                        "flags, so the case passes"),
        "m3_x26_probe_failed_cases": m3["x26_probe_failed_cases"],
        "m3_boundary_rows_failed": m3["boundary_rows_failed"],
        "proposed_m3_rule": ("M3 must fail boundary-table row X4_direct_oversize_units, the frozen row for the same "
                             "X26-1R case, whose criteria require the error code invalid_units:<int with 16610 bits> "
                             "and no internal_error"),
        "amended_per_mutant": per,
        "amended_check": {"P.reverted_fix_mutants_detected": amd_value},
        "amended_evaluation": ev_amd,
    }
    inputs = {"checks": checks, "scope_detail": s_detail, "patch_check_sources": p_sources,
              "rules": "design_gate.json and verdict.py, frozen at " + W.FREEZE_COMMIT}
    return {"deliverables.json": D, "verdict_inputs.json": inputs, "verdict.json": verdict,
            "amendment_01.json": amendment}


def main() -> int:
    for round_no in range(1, 7):
        before = snapshot()
        W.write_json(W.RESULTS / "pytest.json", run_pytest())
        hyg = run_py(["hygiene.py"])
        pre = run_py(["reproduce.py", "--check", "--pre-verdict"])
        if pre.returncode != 0:
            print(pre.stdout[-3000:], pre.stderr[-3000:])
        for name, doc in compute(pre.returncode == 0).items():
            W.write_json(W.RESULTS / name, doc)
        W.write_json(W.RESULTS / "manifest.json", manifest())
        after = snapshot()
        identical_before_sync = mirror_identical()
        sync_mirror()
        v = W.load_strict_json(W.RESULTS / "verdict.json")
        print(f"round {round_no}: hygiene exit {hyg.returncode}, reproduce --pre-verdict exit {pre.returncode}, "
              f"verdict {v['verdict']}, lane changed {before != after}, mirror identical before sync {identical_before_sync}",
              flush=True)
        if before == after and identical_before_sync:
            print(f"fixed point after {round_no} rounds; mirror identical {mirror_identical()}")
            return 0
    print("no fixed point after 6 rounds")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
