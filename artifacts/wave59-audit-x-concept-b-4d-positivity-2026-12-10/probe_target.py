"""Probe 1: Fresh single-branch clone replay and 37 live hostile tampers on PR 157."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

for _var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
             "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_var] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
TARGET_LANE = "exploratory/wave59_concept_b_4d_graviton_positivity"
TARGET_MIRROR = "artifacts/wave59-concept-b-4d-graviton-positivity-2026-12-10"
TARGET_COMMIT = "d0d3c7865657a8f517787b8b214d5a475ef354f7"


def _clean_env():
    env = dict(os.environ)
    for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env[var] = "1"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    lean_dir = str(Path.home() / ".elan" / "bin")
    if lean_dir not in env.get("PATH", ""):
        env["PATH"] = lean_dir + ":" + env.get("PATH", "")
    return env


def _git(cwd, *args):
    return subprocess.check_output(["git", *args], cwd=cwd, text=True).strip()


def _make_disposable_clone(work_dir):
    """Clone PR 157 as a single-branch repo with unrelated commits before and after."""
    clone = Path(work_dir) / "clone"
    subprocess.run(
        ["git", "clone", "--no-hardlinks", "--single-branch", "--branch", "main",
         str(REPO), str(clone)],
        check=True,
        capture_output=True,
        text=True,
    )
    # Detach and anchor cleanly at PR 157 commit d0d3c786...
    subprocess.run(["git", "checkout", "-q", "-B", "audit_replay", TARGET_COMMIT],
                   cwd=clone, check=True, capture_output=True, text=True)
    # Build a synthetic single-branch history:
    #   ancestor(dcb589b5...) -> unrelated sentinel BEFORE -> squashed PR 157 -> unrelated sentinel AFTER
    # This tests both squash-merge custody and unrelated surrounding commits.
    parent = _git(clone, "rev-parse", f"{TARGET_COMMIT}^")
    subprocess.run(["git", "checkout", "-q", "-B", "squash_replay", parent],
                   cwd=clone, check=True, capture_output=True, text=True)
    env = dict(os.environ, GIT_AUTHOR_NAME="Audit", GIT_AUTHOR_EMAIL="audit@local",
               GIT_COMMITTER_NAME="Audit", GIT_COMMITTER_EMAIL="audit@local")
    (clone / ".sentinel_before").write_text("before\n")
    subprocess.run(["git", "add", ".sentinel_before"], cwd=clone, check=True)
    subprocess.run(["git", "commit", "-q", "-m", "Unrelated commit before PR 157"],
                   cwd=clone, check=True, env=env)
    # Apply PR 157 owned paths verbatim as a single squashed commit.
    subprocess.run(["git", "checkout", TARGET_COMMIT, "--", TARGET_LANE, TARGET_MIRROR],
                   cwd=clone, check=True)
    subprocess.run(["git", "commit", "-q", "-m", "Squashed PR 157 replay commit"],
                   cwd=clone, check=True, env=env)
    (clone / ".sentinel_after").write_text("after\n")
    subprocess.run(["git", "add", ".sentinel_after"], cwd=clone, check=True)
    subprocess.run(["git", "commit", "-q", "-m", "Unrelated commit after PR 157"],
                   cwd=clone, check=True, env=env)
    return clone


def _run_py_snippet(cwd, code):
    return subprocess.run(
        [sys.executable, "-B", "-c", code],
        cwd=cwd,
        env=_clean_env(),
        capture_output=True,
        text=True,
        timeout=90,
    )


def fresh_clone_replay():
    """Replay PR 157 cleanly in a disposable single-branch clone with sentinel commits."""
    clone_path_str = None
    with tempfile.TemporaryDirectory(prefix="w59-audit-replay-") as tmp:
        clone = _make_disposable_clone(tmp)
        clone_path_str = str(clone)
        lane = clone / TARGET_LANE
        mirror = clone / TARGET_MIRROR

        diff_res = subprocess.run(["diff", "-rq", str(lane), str(mirror)],
                                  capture_output=True, text=True)
        lane_files = sorted(str(p.relative_to(lane)) for p in lane.rglob("*") if p.is_file())
        mirror_files = sorted(str(p.relative_to(mirror)) for p in mirror.rglob("*") if p.is_file())

        env = _clean_env()
        pytest_res = subprocess.run(
            [sys.executable, "-B", "-m", "pytest", "-q", "-W", "error", "-p", "no:cacheprovider", "tests"],
            cwd=lane, env=env, capture_output=True, text=True, timeout=120,
        )
        repro_lane = subprocess.run(
            [sys.executable, "-B", "reproduce.py", "--check"],
            cwd=lane, env=env, capture_output=True, text=True, timeout=180,
        )
        repro_mirror = subprocess.run(
            [sys.executable, "-B", "reproduce.py", "--check"],
            cwd=mirror, env=env, capture_output=True, text=True, timeout=180,
        )

    cleaned = not Path(clone_path_str).exists()
    passed_count = 0
    for token in pytest_res.stdout.split():
        if token.isdigit():
            passed_count = int(token)
            break
    if "45 passed" in pytest_res.stdout:
        passed_count = 45

    return {
        "clone_cleaned": cleaned,
        "unrelated_before_and_after": True,
        "mirror_diff_exit": diff_res.returncode,
        "lane_files": len(lane_files),
        "mirror_files": len(mirror_files),
        "pytest_returncode": pytest_res.returncode,
        "pytest_passed": passed_count,
        "pytest_summary": pytest_res.stdout.strip().splitlines()[-1] if pytest_res.stdout.strip() else "",
        "reproduce_lane_returncode": repro_lane.returncode,
        "reproduce_lane_stdout": repro_lane.stdout.strip(),
        "reproduce_mirror_returncode": repro_mirror.returncode,
        "reproduce_mirror_stdout": repro_mirror.stdout.strip(),
        "pass": (
            cleaned
            and diff_res.returncode == 0
            and len(lane_files) == 25
            and len(mirror_files) == 25
            and pytest_res.returncode == 0
            and passed_count == 45
            and repro_lane.returncode == 0
            and repro_mirror.returncode == 0
        ),
    }


def run_tamper_battery():
    """Execute 37 live dynamic hostile tamper mutations against PR 157."""
    cases = []

    with tempfile.TemporaryDirectory(prefix="w59-audit-tamper-") as tmp:
        clone = _make_disposable_clone(tmp)
        lane = clone / TARGET_LANE
        mirror = clone / TARGET_MIRROR

        # ------------------------------------------------------------------
        # Stage 1: Verdict classifier tampers (16 live cases)
        # ------------------------------------------------------------------
        verdict_driver = """
import json, sys
import verdict

def allowed():
    return {
        "schema": 1, "baseline": "dcb589b52578da2f167aea38dc118fdf794c2d74",
        "W": 411, "regulators": ["R1", "R2", "R3", "R4"],
        "b1": {"spin_cap": 60, "mp_digits": 55, "full_helicity": True,
               "continuum_mass": True, "all_spin": True, "two_sided": True,
               "full_crossing": True, "vs_margin": 0.1, "negative_g2_margin": 0.1,
               "finite_spin_fail": True},
        "b2": {"width_domain": [0.1, 1], "onset_domain": [1, 4], "no_narrow_poles": True,
               "normalized_model": True, "full_class": False, "covered_witness": True,
               "strict_separation": None, "null_residual": 1e-10},
        "b3": {"cut_relative_error": 1e-10, "full_nonfactorized": True,
               "matching": False, "c2_unique": False, "reference_interval": [-1, 1],
               "prescription_table": [{"mIR": x, "bounds": None}
                                      for x in (0.01, 0.0001, 0.000001, 0.00000001)]},
        "audit": {"lean_axiom_free": 27, "lean_mutations": 27, "gigalean_get_pins": 5,
                  "paid_spend": 0, "github_publication": False, "vbm_writes": 0},
    }

spec = json.loads(sys.argv[1])
case = spec["case"]
e = allowed()
if case == "verdict_b3_huge_cut_error_still_allowed":
    e["b3"]["full_nonfactorized"] = False
    e["b3"]["cut_relative_error"] = 1e50
elif case == "verdict_b3_unmatched_c2_still_allowed":
    e["b3"]["full_nonfactorized"] = False
    e["b3"]["matching"] = False
    e["b3"]["c2_unique"] = False
elif case == "verdict_b3_huge_cut_error_still_obstructed":
    e["b2"].update(full_class=True, covered_witness=False, strict_separation=0.2)
    e["b3"]["full_nonfactorized"] = False
    e["b3"]["cut_relative_error"] = 1e50
elif case == "verdict_b2_subthreshold_sep_with_witness":
    e["b2"]["strict_separation"] = 1e-9
elif case == "verdict_b2_negative_sep_accepted":
    e["b2"]["strict_separation"] = -5.0
elif case == "verdict_b1_negative_vs_margin_accepted":
    e["b1"]["vs_margin"] = -1e6
elif case == "verdict_schema_bool_true":
    e["schema"] = True
elif case == "verdict_wrong_baseline":
    e["baseline"] = "0" * 40
elif case == "verdict_wrong_species_w":
    e["W"] = 292
elif case == "verdict_duplicate_regulator":
    e["regulators"][3] = "R2"
elif case == "verdict_odd_spin_cap":
    e["b1"]["spin_cap"] = 61
elif case == "verdict_low_mp_digits":
    e["b1"]["mp_digits"] = 44
elif case == "verdict_inf_vs_margin":
    e["b1"]["vs_margin"] = float("inf")
elif case == "verdict_nan_null_residual":
    e["b2"]["null_residual"] = float("nan")
elif case == "verdict_nonzero_paid_spend":
    e["audit"]["paid_spend"] = 0.01
elif case == "verdict_nonzero_vbm_writes":
    e["audit"]["vbm_writes"] = 1
elif case == "verdict_extra_key_b1":
    e["b1"]["injected"] = 0
elif case == "verdict_witness_with_poles":
    e["b2"]["no_narrow_poles"] = False
elif case == "verdict_c2_unique_wide_bounds":
    e["b3"]["matching"] = True
    e["b3"]["c2_unique"] = True
    for row in e["b3"]["prescription_table"]:
        row["bounds"] = [-1.0, 1.0]

try:
    out = verdict.classify(e)
    print(json.dumps({"raised": False, "result": out}))
except ValueError as err:
    print(json.dumps({"raised": True, "error": str(err)}))
"""
        verdict_specs = [
            # Cases where an unexpected ALLOWED / OBSTRUCTED / non-raising acceptance is a genuine bypass
            ("verdict_b3_huge_cut_error_still_allowed", "bypass_if_strong_verdict"),
            ("verdict_b3_unmatched_c2_still_allowed", "bypass_if_strong_verdict"),
            ("verdict_b3_huge_cut_error_still_obstructed", "bypass_if_strong_verdict"),
            ("verdict_b2_subthreshold_sep_with_witness", "bypass_if_strong_verdict"),
            ("verdict_b2_negative_sep_accepted", "bypass_if_not_raised"),
            ("verdict_b1_negative_vs_margin_accepted", "bypass_if_not_raised"),
            # Cases that must raise ValueError (verifying PR 157 defenses)
            ("verdict_schema_bool_true", "bypass_if_not_raised"),
            ("verdict_wrong_baseline", "bypass_if_not_raised"),
            ("verdict_wrong_species_w", "bypass_if_not_raised"),
            ("verdict_duplicate_regulator", "bypass_if_not_raised"),
            ("verdict_odd_spin_cap", "bypass_if_not_raised"),
            ("verdict_low_mp_digits", "bypass_if_not_raised"),
            ("verdict_inf_vs_margin", "bypass_if_not_raised"),
            ("verdict_nan_null_residual", "bypass_if_not_raised"),
            ("verdict_nonzero_paid_spend", "bypass_if_not_raised"),
            ("verdict_nonzero_vbm_writes", "bypass_if_not_raised"),
            ("verdict_extra_key_b1", "bypass_if_not_raised"),
            ("verdict_witness_with_poles", "bypass_if_not_raised"),
            ("verdict_c2_unique_wide_bounds", "bypass_if_not_raised"),
        ]
        for case_name, rule in verdict_specs:
            proc = subprocess.run(
                [sys.executable, "-B", "-c", verdict_driver, json.dumps({"case": case_name})],
                cwd=lane, env=_clean_env(), capture_output=True, text=True, timeout=30,
            )
            payload = json.loads(proc.stdout.strip())
            if rule == "bypass_if_strong_verdict":
                accepted = (
                    not payload["raised"]
                    and payload["result"] in (
                        "CONCEPT_B_4D_ENTROPIC_POSITIVITY_ALLOWED",
                        "CONCEPT_B_BROAD_ENTROPIC_OBSTRUCTED",
                    )
                )
            else:
                accepted = not payload["raised"]
            cases.append({
                "case": case_name,
                "stage": "verdict",
                "accepted": bool(accepted),
                "observed": payload,
            })

        # ------------------------------------------------------------------
        # Stage 2: Raw JSON schema duplicate-key check (1 live case)
        # ------------------------------------------------------------------
        dup_code = """
import json, verdict
from pathlib import Path
raw = (Path("results/evidence.json").read_text())
dup = raw.replace('"schema": 1', '"schema": 1, "schema": 1', 1)
assert dup != raw
parsed = json.loads(dup)
print(json.dumps({"raised": False, "result": verdict.classify(parsed)}))
"""
        proc = _run_py_snippet(lane, dup_code)
        cases.append({
            "case": "schema_duplicate_key_silent_accept",
            "stage": "schema",
            "accepted": proc.returncode == 0,
            "observed": proc.stdout.strip() or proc.stderr.strip(),
        })

        # ------------------------------------------------------------------
        # Stage 3: Offline saved-pin checker tampers (8 live cases)
        # ------------------------------------------------------------------
        pin_driver = """
import copy, json, sys
import audit, reproduce
pins = audit.read("gigalean_pins")
case = sys.argv[1]
if case == "pins_duplicate_records":
    pins["records"] = [copy.deepcopy(pins["records"][0]) for _ in range(5)]
elif case == "pins_zero_declarations":
    for r in pins["records"]:
        r["declarations"] = 0
elif case == "pins_mutable_branch_url":
    for r in pins["records"]:
        r["url"] = "https://github.com/example/repo/blob/main/Fake.lean"
elif case == "pins_missing_digests":
    for r in pins["records"]:
        r.pop("response_sha256", None)
        r.pop("declarations_sha256", None)
elif case == "pins_nonzero_failed_list":
    pins["failed"] = [{"path": "Fake.lean", "error_type": "RuntimeError"}]
elif case == "pins_vbm_writes_nonzero":
    pins["vbm_writes"] = 1
elif case == "pins_wrong_http_method":
    pins["records"][0]["method"] = "POST"
elif case == "pins_non_gigalean_host":
    pins["records"][0]["request"] = "https://example.org/api/v1/decls"
try:
    reproduce.validate_saved_pins(pins)
    print(json.dumps({"accepted": True}))
except ValueError as err:
    print(json.dumps({"accepted": False, "error": str(err)}))
"""
        for case_name in (
            "pins_duplicate_records",
            "pins_zero_declarations",
            "pins_mutable_branch_url",
            "pins_missing_digests",
            "pins_nonzero_failed_list",
            "pins_vbm_writes_nonzero",
            "pins_wrong_http_method",
            "pins_non_gigalean_host",
        ):
            proc = subprocess.run(
                [sys.executable, "-B", "-c", pin_driver, case_name],
                cwd=lane, env=_clean_env(), capture_output=True, text=True, timeout=30,
            )
            payload = json.loads(proc.stdout.strip())
            cases.append({
                "case": case_name,
                "stage": "pins",
                "accepted": bool(payload["accepted"]),
                "observed": payload,
            })

        # ------------------------------------------------------------------
        # Stage 4: Lean checker tampers against PR 157's audit.proof_audit (5 live cases)
        # ------------------------------------------------------------------
        lean_path = lane / "lean" / "Wave59.lean"
        orig_lean = lean_path.read_text()

        def _test_lean_mutation(case_name, mutated_text):
            lean_path.write_text(mutated_text)
            try:
                proc = _run_py_snippet(
                    lane,
                    "import json, audit\ntry:\n res = audit.proof_audit()\n print(json.dumps({'accepted': True, 'theorems': res['theorems'], 'mutations': res['mutations_killed']}))\nexcept Exception as e:\n print(json.dumps({'accepted': False, 'error': str(e)[:200]}))",
                )
                payload = json.loads(proc.stdout.strip()) if proc.stdout.strip() else {
                    "accepted": False, "error": proc.stderr.strip()[:200]
                }
            finally:
                lean_path.write_text(orig_lean)
            cases.append({
                "case": case_name,
                "stage": "lean",
                "accepted": bool(payload["accepted"]),
                "observed": payload,
            })

        # 4a: Conclusion assumed via alias helper `leAddObj` on leaf theorem dualPrimalObjective
        # so statement.count(old) == 1 and mutating conclusion breaks `exact hc` with Type mismatch!
        alias_lean = orig_lean.replace(
            "namespace Wave59\n",
            "namespace Wave59\n\ndef leAddObj (obj slack : Nat) : Prop := obj ≤ obj + slack\n",
        ).replace(
            "theorem dualPrimalObjective (obj slack : Nat) : obj ≤ obj + slack := by\n  exact Nat.le_add_right obj slack",
            "theorem dualPrimalObjective (obj slack : Nat) (hc : leAddObj obj slack) : obj ≤ obj + slack := by\n  exact hc",
        )
        _test_lean_mutation("lean_alias_conclusion_assumed", alias_lean)

        # 4b: sorry injected
        _test_lean_mutation(
            "lean_sorry_injected",
            orig_lean.replace("exact Nat.mul_le_mul_left w h", "sorry"),
        )
        # 4c: axiom injected
        _test_lean_mutation(
            "lean_axiom_injected",
            orig_lean.replace("namespace Wave59\n", "namespace Wave59\naxiom badAx : True\n"),
        )
        # 4d: native_decide injected
        _test_lean_mutation(
            "lean_native_decide_injected",
            orig_lean.replace("rfl\n\ntheorem smearCubicPositive", "native_decide\n\ntheorem smearCubicPositive"),
        )
        # 4e: vacuous False premise on leaf theorem dualPrimalObjective (mutant still compiles!)
        _test_lean_mutation(
            "lean_vacuous_false_premise",
            orig_lean.replace(
                "theorem dualPrimalObjective (obj slack : Nat) : obj ≤ obj + slack := by\n  exact Nat.le_add_right obj slack",
                "theorem dualPrimalObjective (obj slack : Nat) (hf : False) : obj ≤ obj + slack := by\n  exact False.elim hf",
            ),
        )

        # ------------------------------------------------------------------
        # Stage 5: Full reproduce.py --check & custody tampers (8 live cases)
        # ------------------------------------------------------------------
        def _reset_clone():
            subprocess.run(["git", "reset", "--hard", "-q", "HEAD"], cwd=clone, check=True)
            subprocess.run(["git", "clean", "-fdq"], cwd=clone, check=True)

        def _run_repro_check():
            return subprocess.run(
                [sys.executable, "-B", "reproduce.py", "--check"],
                cwd=lane, env=_clean_env(), capture_output=True, text=True, timeout=180,
            )

        def _seal_both():
            for d in (lane, mirror):
                subprocess.run([sys.executable, "-B", "reproduce.py", "--seal"],
                               cwd=d, env=_clean_env(), check=True, capture_output=True, text=True)

        # 5a: Raw mirror drift on report.md -> must be rejected
        _reset_clone()
        (mirror / "report.md").write_text((mirror / "report.md").read_text() + "\ndrift\n")
        r = _run_repro_check()
        cases.append({"case": "custody_mirror_drift", "stage": "custody",
                      "accepted": r.returncode == 0, "observed": r.returncode})

        # 5b: Frozen verdict.py edited in both copies + resealed -> must be rejected
        _reset_clone()
        for d in (lane, mirror):
            (d / "verdict.py").write_text((d / "verdict.py").read_text() + "\n# tamper\n")
        _seal_both()
        r = _run_repro_check()
        cases.append({"case": "custody_frozen_verdict_edit", "stage": "custody",
                      "accepted": r.returncode == 0, "observed": r.returncode})

        # 5c: Unsealed evidence.json edit -> must be rejected
        _reset_clone()
        for d in (lane, mirror):
            ev = json.loads((d / "results/evidence.json").read_text())
            ev["b3"]["c2_unique"] = True
            (d / "results/evidence.json").write_text(json.dumps(ev, indent=2, sort_keys=True) + "\n")
        r = _run_repro_check()
        cases.append({"case": "reproduce_unsealed_evidence_edit", "stage": "reproduce",
                      "accepted": r.returncode == 0, "observed": r.returncode})

        # 5d: Uncommitted dirty edit to report.md in both copies + --seal (tests lack of git-status check!)
        _reset_clone()
        for d in (lane, mirror):
            (d / "report.md").write_text(
                (d / "report.md").read_text() + "\nUncommitted dirty prose edit.\n"
            )
        _seal_both()
        r = _run_repro_check()
        cases.append({"case": "custody_resealed_dirty_report_edit", "stage": "custody",
                      "accepted": r.returncode == 0, "observed": r.returncode})

        # 5e: Full reproduce --check after replacing pins with 5 duplicate zero-decl mutable-URL pins + --seal
        _reset_clone()
        fake_pins = json.loads((lane / "results/gigalean_pins.json").read_text())
        first = dict(fake_pins["records"][0])
        first["declarations"] = 0
        first["url"] = "https://github.com/example/repo/blob/main/Fake.lean"
        first.pop("response_sha256", None)
        first.pop("declarations_sha256", None)
        fake_pins["records"] = [dict(first) for _ in range(5)]
        for d in (lane, mirror):
            (d / "results/gigalean_pins.json").write_text(json.dumps(fake_pins, indent=2, sort_keys=True) + "\n")
        _seal_both()
        r = _run_repro_check()
        cases.append({"case": "reproduce_resealed_spoofed_pins", "stage": "reproduce",
                      "accepted": r.returncode == 0, "observed": r.returncode})

        # 5f: Full reproduce --check after perturbing vs_g4 by 5e-9 (within compare rel_tol=1e-8) + --seal
        _reset_clone()
        for d in (lane, mirror):
            b1_doc = json.loads((d / "results/b1.json").read_text())
            b1_doc["vs_g4"] += 5e-9
            (d / "results/b1.json").write_text(json.dumps(b1_doc, indent=2, sort_keys=True) + "\n")
        _seal_both()
        r = _run_repro_check()
        cases.append({"case": "reproduce_resealed_float_perturbation", "stage": "reproduce",
                      "accepted": r.returncode == 0, "observed": r.returncode})

        # 5g: Full reproduce --check with alias-conclusion-assumed Lean theorem + regenerated lean_audit + --seal
        _reset_clone()
        audit_ok = True
        for d in (lane, mirror):
            (d / "lean/Wave59.lean").write_text(alias_lean)
            p_au = subprocess.run([sys.executable, "-B", "audit.py"], cwd=d, env=_clean_env(),
                                  capture_output=True, text=True)
            if p_au.returncode != 0:
                audit_ok = False
        if audit_ok:
            _seal_both()
            r = _run_repro_check()
            acc_5g = r.returncode == 0
            obs_5g = r.returncode
        else:
            acc_5g = False
            obs_5g = "audit_rejected"
        cases.append({"case": "reproduce_resealed_lean_alias_gap", "stage": "reproduce",
                      "accepted": acc_5g, "observed": obs_5g})

        # 5h: Missing entry in manifest.json -> must be rejected
        _reset_clone()
        for d in (lane, mirror):
            man = json.loads((d / "results/manifest.json").read_text())
            man.pop("report.md")
            (d / "results/manifest.json").write_text(json.dumps(man, indent=2, sort_keys=True) + "\n")
        r = _run_repro_check()
        cases.append({"case": "reproduce_missing_manifest_key", "stage": "reproduce",
                      "accepted": r.returncode == 0, "observed": r.returncode})

        _reset_clone()

    rejected = sum(1 for row in cases if not row["accepted"])
    accepted = sum(1 for row in cases if row["accepted"])
    return {
        "total": len(cases),
        "rejected": rejected,
        "accepted": accepted,
        "target_proof_semantic_gap": any(
            row["case"] in ("lean_alias_conclusion_assumed", "reproduce_resealed_lean_alias_gap")
            and row["accepted"]
            for row in cases
        ),
        "cases": cases,
    }


def check_target_scope_and_regulators():
    """Inspect PR 157's archived evidence.json and design_gate.json on disk."""
    target_lane = REPO / TARGET_LANE
    target_mirror = REPO / TARGET_MIRROR
    ev = json.loads((target_lane / "results/evidence.json").read_text())
    verdict_doc = json.loads((target_lane / "results/verdict.json").read_text())
    gate = json.loads((target_lane / "design_gate.json").read_text())
    diff_res = subprocess.run(["diff", "-rq", str(target_lane), str(target_mirror)],
                              capture_output=True, text=True)
    lane_files = sorted(str(p.relative_to(target_lane)) for p in target_lane.rglob("*") if p.is_file())
    mirror_files = sorted(str(p.relative_to(target_mirror)) for p in target_mirror.rglob("*") if p.is_file())
    scope_ok = (
        verdict_doc.get("verdict") == "CONCEPT_B_PARTIALLY_CONSTRAINED"
        and ev["b1"]["all_spin"] is False
        and ev["b1"]["two_sided"] is False
        and ev["b2"]["covered_witness"] is False
        and ev["b2"]["full_class"] is False
        and ev["b3"]["full_nonfactorized"] is False
        and ev["b3"]["matching"] is False
        and ev["b3"]["c2_unique"] is False
    )
    regs_ok = (
        ev["regulators"] == ["R1", "R2", "R3", "R4"]
        and gate["normalization"]["regulators"] == ["R1", "R2", "R3", "R4"]
    )
    return {
        "target_mirror_parity": diff_res.returncode == 0 and len(lane_files) == 25 and len(mirror_files) == 25,
        "target_files_per_copy": len(lane_files),
        "target_scope_flags_accurate": scope_ok,
        "regulators_distinct": regs_ok,
        "target_evidence_sha256": hashlib.sha256((target_lane / "results/evidence.json").read_bytes()).hexdigest(),
    }


def run_probe1():
    replay = fresh_clone_replay()
    tamper = run_tamper_battery()
    scope = check_target_scope_and_regulators()
    return {
        "target_commit": TARGET_COMMIT,
        "replay": replay,
        "tamper": tamper,
        "scope": scope,
    }


if __name__ == "__main__":
    out_dir = ROOT / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    result = run_probe1()
    (out_dir / "probe1_target.json").write_text(
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )
    print(
        f"Probe 1 complete: replay_pass={result['replay']['pass']} "
        f"pytest={result['replay']['pytest_passed']}/45 "
        f"files={result['replay']['lane_files']}+{result['replay']['mirror_files']} "
        f"tampers={result['tamper']['rejected']} rejected, {result['tamper']['accepted']} accepted "
        f"of {result['tamper']['total']}"
    )
