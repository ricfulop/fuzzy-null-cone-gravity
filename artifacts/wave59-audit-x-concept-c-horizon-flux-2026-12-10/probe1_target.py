"""Probe 1: Fresh-clone replay and live dynamic hostile tamper battery on PR 158."""
from copy import deepcopy
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[var] = "1"
sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
TARGET_LANE = "exploratory/wave59_concept_c_horizon_flux_de"
TARGET_MIRROR = "artifacts/wave59-concept-c-horizon-flux-de-2026-12-10"
TARGET_BASE = "dcb589b52578da2f167aea38dc118fdf794c2d74"
TARGET_COMMIT = "0a9f436c0fc95a47e1457c5ef081d0466b3b4a5b"
TARGET_VERDICT = "CONCEPT_C_PARTIALLY_VIABLE"


def _clean_env():
    env = os.environ.copy()
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    env["VECLIB_MAXIMUM_THREADS"] = "1"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    elan = str(Path.home() / ".elan/bin")
    if elan not in env.get("PATH", ""):
        env["PATH"] = elan + ":" + env.get("PATH", "")
    return env


def _load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _parse_pytest_passed(output):
    match = re.search(r"(\d+)\s+passed", output)
    return int(match.group(1)) if match else 0


def run_fresh_clone_replay():
    env = _clean_env()
    clone_root = Path(TemporaryDirectory(prefix="w59-p1-clone-").name)
    clone_root.mkdir(parents=True, exist_ok=True)
    try:
        src_clone = clone_root / "pr158_single"
        subprocess.run(
            ["git", "clone", "--quiet", "--shared", "--no-tags", "--no-checkout", str(REPO), str(src_clone)],
            check=True,
        )
        subprocess.run(
            ["git", "-C", str(src_clone), "sparse-checkout", "set", "--no-cone",
             f"/{TARGET_LANE}/", f"/{TARGET_MIRROR}/"],
            check=True,
        )
        subprocess.run(
            ["git", "-C", str(src_clone), "checkout", "--quiet", TARGET_COMMIT],
            check=True,
        )
        lane_dir = src_clone / TARGET_LANE
        mirror_dir = src_clone / TARGET_MIRROR
        lane_files = sorted(p.relative_to(lane_dir).as_posix() for p in lane_dir.rglob("*") if p.is_file())
        mirror_files = sorted(p.relative_to(mirror_dir).as_posix() for p in mirror_dir.rglob("*") if p.is_file())
        diff_res = subprocess.run(["diff", "-rq", str(lane_dir), str(mirror_dir)], capture_output=True, text=True)
        mirror_ok = (diff_res.returncode == 0 and len(lane_files) == len(mirror_files))

        repro = subprocess.run(
            [sys.executable, "-B", "reproduce.py", "--check"],
            cwd=lane_dir,
            env=env,
            capture_output=True,
            text=True,
            timeout=600,
        )
        pytest_res = subprocess.run(
            [sys.executable, "-B", "-m", "pytest", "-q", "-W", "error", "-p", "no:cacheprovider"],
            cwd=lane_dir,
            env=env,
            capture_output=True,
            text=True,
            timeout=120,
        )
        pytest_passed = _parse_pytest_passed(pytest_res.stdout)
        repro_ok = (
            repro.returncode == 0
            and TARGET_VERDICT in repro.stdout
            and "task0_reachable=False" in repro.stdout
        )
        fresh_ok = (
            repro_ok
            and pytest_res.returncode == 0
            and pytest_passed == 59
            and mirror_ok
            and len(lane_files) == 57
        )

        # Synthetic single-branch clone with unrelated commits BEFORE and AFTER PR 158.
        work_repo = clone_root / "pr158_perturbed"
        subprocess.run(
            ["git", "clone", "--quiet", "--shared", "--no-tags", "--no-checkout", str(REPO), str(work_repo)],
            check=True,
        )
        subprocess.run(
            ["git", "-C", str(work_repo), "sparse-checkout", "set", "--no-cone",
             f"/{TARGET_LANE}/", f"/{TARGET_MIRROR}/", "/audit_unrelated_sentinel.txt"],
            check=True,
        )
        subprocess.run(["git", "-C", str(work_repo), "config", "user.name", "Audit Replay"], check=True)
        subprocess.run(["git", "-C", str(work_repo), "config", "user.email", "audit@example.invalid"], check=True)
        subprocess.run(
            ["git", "-C", str(work_repo), "-c", "core.hooksPath=/dev/null",
             "switch", "-q", "-c", "perturbed-pr158", TARGET_BASE],
            check=True,
        )
        (work_repo / "audit_unrelated_sentinel.txt").write_text("before-pr158\n")
        subprocess.run(["git", "-C", str(work_repo), "add", "audit_unrelated_sentinel.txt"], check=True)
        subprocess.run(
            ["git", "-C", str(work_repo), "-c", "core.hooksPath=/dev/null",
             "commit", "-q", "-m", "Unrelated pre-PR158 commit"],
            check=True,
        )
        patch = subprocess.check_output(
            ["git", "-C", str(REPO), "diff", "--binary", TARGET_BASE, TARGET_COMMIT,
             "--", TARGET_LANE, TARGET_MIRROR]
        )
        subprocess.run(
            ["git", "-C", str(work_repo), "apply", "--index"],
            input=patch,
            check=True,
        )
        subprocess.run(
            ["git", "-C", str(work_repo), "-c", "core.hooksPath=/dev/null",
             "commit", "-q", "-m", "Replayed PR158 squashed payload"],
            check=True,
        )
        (work_repo / "audit_unrelated_sentinel.txt").write_text("before-pr158\nafter-pr158\n")
        subprocess.run(["git", "-C", str(work_repo), "add", "audit_unrelated_sentinel.txt"], check=True)
        subprocess.run(
            ["git", "-C", str(work_repo), "-c", "core.hooksPath=/dev/null",
             "commit", "-q", "-m", "Unrelated post-PR158 commit"],
            check=True,
        )
        sq_clone = clone_root / "pr158_single_branch_perturbed"
        subprocess.run(
            ["git", "clone", "--quiet", "--shared", "--no-tags", "--single-branch",
             "--branch", "perturbed-pr158", "--no-checkout", str(work_repo), str(sq_clone)],
            check=True,
        )
        subprocess.run(
            ["git", "-C", str(sq_clone), "sparse-checkout", "set", "--no-cone",
             f"/{TARGET_LANE}/", f"/{TARGET_MIRROR}/"],
            check=True,
        )
        subprocess.run(["git", "-C", str(sq_clone), "checkout", "--quiet", "perturbed-pr158"], check=True)
        sq_lane = sq_clone / TARGET_LANE
        sq_repro = subprocess.run(
            [sys.executable, "-B", "reproduce.py", "--check"],
            cwd=sq_lane,
            env=env,
            capture_output=True,
            text=True,
            timeout=600,
        )
        sq_pytest = subprocess.run(
            [sys.executable, "-B", "-m", "pytest", "-q", "-W", "error", "-p", "no:cacheprovider"],
            cwd=sq_lane,
            env=env,
            capture_output=True,
            text=True,
            timeout=120,
        )
        sq_passed = _parse_pytest_passed(sq_pytest.stdout)
        squash_ok = (
            sq_repro.returncode == 0
            and TARGET_VERDICT in sq_repro.stdout
            and "task0_reachable=False" in sq_repro.stdout
            and sq_pytest.returncode == 0
            and sq_passed == 59
        )

        # Custody and verdict.txt live tamper checks inside the disposable clone.
        custody_tamper_rejected = False
        verdict_tamper_rejected = False
        orig_design = (sq_lane / "design_gate.json").read_bytes()
        try:
            (sq_lane / "design_gate.json").write_bytes(orig_design + b" ")
            c_res = subprocess.run(
                [sys.executable, "-B", "-c",
                 "from pathlib import Path; from custody import custody; custody(Path('.'))"],
                cwd=sq_lane,
                env=env,
                capture_output=True,
                text=True,
                timeout=30,
            )
            custody_tamper_rejected = (c_res.returncode != 0)
        finally:
            (sq_lane / "design_gate.json").write_bytes(orig_design)

        orig_verdict_txt = (sq_lane / "results/verdict.txt").read_bytes()
        try:
            (sq_lane / "results/verdict.txt").write_text("CONCEPT_C_VIABLE_NO_FIFTH_FORCE\n")
            v_res = subprocess.run(
                [sys.executable, "-B", "reproduce.py", "--check"],
                cwd=sq_lane,
                env=env,
                capture_output=True,
                text=True,
                timeout=600,
            )
            verdict_tamper_rejected = (v_res.returncode != 0)
        finally:
            (sq_lane / "results/verdict.txt").write_bytes(orig_verdict_txt)

        summary = {
            "fresh_clone_passed": fresh_ok,
            "target_pytest_passed": pytest_passed,
            "target_reproduce_passed": repro_ok,
            "target_reproduce_stdout": repro.stdout.strip().splitlines(),
            "target_mirror_files": len(lane_files),
            "target_mirror_identical": mirror_ok,
            "squash_clone_passed": squash_ok,
            "squash_pytest_passed": sq_passed,
            "squash_reproduce_stdout": sq_repro.stdout.strip().splitlines(),
            "custody_tamper_rejected": custody_tamper_rejected,
            "verdict_tamper_rejected": verdict_tamper_rejected,
        }
    finally:
        shutil.rmtree(clone_root, ignore_errors=True)
    summary["clone_removed"] = not clone_root.exists()
    return summary


def run_tamper_battery(clone_summary):
    target_dir = REPO / TARGET_LANE
    verdict_mod = _load_module("target_verdict_mod", target_dir / "verdict.py")
    base_evidence = json.loads((target_dir / "results/evidence.json").read_text())
    base_design = json.loads((target_dir / "design_gate.json").read_text())
    assert verdict_mod.classify(base_evidence, base_design) == TARGET_VERDICT

    records = []

    def check_verdict(case, mutator, surface="verdict.py", note=""):
        ev = deepcopy(base_evidence)
        dg = deepcopy(base_design)
        mutator(ev, dg)
        out = verdict_mod.classify(ev, dg)
        bypassed = (out == TARGET_VERDICT or out == verdict_mod.FULL)
        records.append({
            "case": case,
            "surface": surface,
            "outcome": out,
            "bypassed": bypassed,
            "note": note,
        })

    # 1-22: Live mutations against PR 158 verdict.py.
    def m_bg_unconv(ev, _):
        ev["panel"]["DESY5"]["background"]["C-I"]["converged"] = False
    check_verdict(
        "verdict_bg_unconverged_surviving_model", m_bg_unconv,
        note="Set DESY5 background C-I converged=False; partial branch ignores background convergence.",
    )

    def m_bg_huge_chi2(ev, _):
        row = ev["panel"]["DESY5"]["background"]["C-I"]
        row["components"]["sn"] += 1e6
        row["chi2"] += 1e6
        row["aic"] = row["chi2"] + 2 * row["k"]
        row["bic"] = row["chi2"] + row["k"] * math.log(row["n"])
    check_verdict(
        "verdict_bg_huge_chi2_surviving_model", m_bg_huge_chi2,
        note="Inflated DESY5 background C-I chi2 by +1e6; partial ignores background competitiveness.",
    )

    def m_neg_h(ev, _):
        ev["panel"]["DESY5"]["joint"]["C-I"]["parameters"]["h"] = -0.674
    check_verdict(
        "verdict_negative_h_parameter", m_neg_h,
        note="Negative Hubble parameter h=-0.674 accepted by row_check().",
    )

    def m_neg_oc(ev, _):
        ev["panel"]["DESY5"]["joint"]["C-I"]["parameters"]["omega_c"] = -0.12
    check_verdict(
        "verdict_negative_omega_c_parameter", m_neg_oc,
        note="Negative CDM density omega_c=-0.12 accepted by row_check().",
    )

    def m_neg_s8(ev, _):
        ev["panel"]["DESY5"]["joint"]["C-I"]["parameters"]["sigma8"] = -0.79
    check_verdict(
        "verdict_negative_sigma8_parameter", m_neg_s8,
        note="Negative amplitude sigma8=-0.79 accepted by row_check().",
    )

    def m_neg_rd(ev, _):
        ev["panel"]["DESY5"]["background"]["C-I"]["parameters"]["rd"] = -147.0
    check_verdict(
        "verdict_negative_rd_parameter", m_neg_rd,
        note="Negative drag sound horizon rd=-147.0 accepted by row_check().",
    )

    def m_design_extra(ev, dg):
        dg["injected_override"] = "bypass"
    check_verdict(
        "verdict_design_extra_key", m_design_extra,
        note="Injected extra top-level key in design_gate.json accepted by frozen_design().",
    )

    def m_design_bool_zero(ev, dg):
        dg["thresholds"]["gsl_floor"] = False
        dg["thresholds"]["density_min"] = False
    check_verdict(
        "verdict_design_bool_threshold_zero", m_design_bool_zero,
        note="Boolean False == 0.0 in design thresholds accepted by frozen_design().",
    )

    def m_design_bool_one(ev, dg):
        dg["thresholds"]["transition_z"] = [0.3, True]
    check_verdict(
        "verdict_design_bool_transition_z", m_design_bool_one,
        note="Boolean True == 1.0 in design transition_z accepted by frozen_design().",
    )

    def m_n_joint_small(ev, _):
        for row in ev["panel"]["DESY5"]["joint"].values():
            row["n"] = 25
            row["bic"] = row["chi2"] + row["k"] * math.log(25)
    check_verdict(
        "verdict_n_joint_less_than_bg", m_n_joint_small,
        note="Joint n=25 < background n=1842 accepted because n is not checked across modes.",
    )

    def m_doom_tiny(ev, _):
        ev["doom"]["doom_factor"] = 1e-12
    check_verdict(
        "verdict_doom_factor_tiny", m_doom_tiny,
        note="Inconsistent doom_factor=1e-12 for w=-0.99 accepted because only > 0 is checked.",
    )

    def m_zero_beta(ev, _):
        ev["panel"]["DESY5"]["joint"]["C-I"]["parameters"]["beta"] = 0.0
        ev["physics"]["DESY5"]["C-I"]["beta"] = 0.0
    check_verdict("verdict_zero_beta_relabeled", m_zero_beta, note="Zero beta must be blocked.")

    def m_nan_chi2(ev, _):
        ev["panel"]["DESY5"]["joint"]["C-I"]["chi2"] = float("nan")
    check_verdict("verdict_nan_chi2", m_nan_chi2, note="NaN chi2 must be blocked.")

    def m_bool_schema(ev, _):
        ev["schema"] = True
    check_verdict("verdict_bool_schema", m_bool_schema, note="Boolean schema must be blocked.")

    def m_gsl_neg(ev, _):
        for m in ("C-I", "C-II", "C-III"):
            ev["physics"]["DESY5"][m]["gsl_min"] = -0.01
    check_verdict("verdict_gsl_negative_all", m_gsl_neg, note="Negative GSL on all models must block.")

    def m_gamma_all(ev, _):
        for m in ("C-I", "C-II", "C-III"):
            ev["physics"]["DESY5"][m]["gamma"] = 0.999
    check_verdict("verdict_fifth_force_gamma_all", m_gamma_all, note="gamma_PPN!=1 on all models must block.")

    def m_aic_bad(ev, _):
        ev["panel"]["DESY5"]["joint"]["C-I"]["aic"] += 0.01
    check_verdict("verdict_aic_inconsistent", m_aic_bad, note="Inconsistent AIC must block.")

    def m_bic_bad(ev, _):
        ev["panel"]["DESY5"]["joint"]["C-I"]["bic"] += 0.01
    check_verdict("verdict_bic_inconsistent", m_bic_bad, note="Inconsistent BIC must block.")

    def m_lean_mut(ev, _):
        ev["integrity"]["lean_mutations"] = 27
    check_verdict("verdict_lean_mutation_deficit", m_lean_mut, note="Lean mutation deficit must block.")

    def m_pin_def(ev, _):
        ev["integrity"]["live_pins"] = 3
    check_verdict("verdict_pin_deficit", m_pin_def, note="Pin count < 4 must block.")

    def m_c3_nocross(ev, _):
        ev["physics"]["DESY5"]["C-III"]["crossings"] = []
        ev["physics"]["DESY5"]["C-I"]["constraint"] = 1.0
        ev["physics"]["DESY5"]["C-II"]["constraint"] = 1.0
    check_verdict("verdict_c3_missing_crossing_all", m_c3_nocross, note="Missing C-III crossing + failing C-I/II must block.")

    def m_comp_sum(ev, _):
        ev["panel"]["DESY5"]["joint"]["C-I"]["components"]["bao"] += 1e-4
    check_verdict("verdict_component_sum_mismatch", m_comp_sum, note="Component sum mismatch must block.")

    # 23-24: JSON loader (experiment.load) duplicate-key checks via subprocess.
    env = _clean_env()
    for case, payload, note in (
        ("json_duplicate_key_accepted", '{"schema": 99, "schema": 1}',
         "experiment.load() uses bare json.loads without duplicate-key rejection."),
        ("json_duplicate_key_unicode_escape", '{"schema": 99, "\\u0073chema": 1}',
         "experiment.load() silently accepts unicode-escaped duplicate JSON keys."),
    ):
        with TemporaryDirectory(prefix="w59-json-") as tmp:
            p = Path(tmp) / "dup.json"
            p.write_text(payload)
            res = subprocess.run(
                [sys.executable, "-B", "-c",
                 f"import sys; sys.path.insert(0, {str(target_dir)!r}); "
                 f"from pathlib import Path; from experiment import load; "
                 f"d = load(Path({str(p)!r})); assert d['schema'] == 1"],
                env=env,
                capture_output=True,
                text=True,
                timeout=30,
            )
            bypassed = (res.returncode == 0)
            records.append({
                "case": case,
                "surface": "experiment.load",
                "outcome": "accepted" if bypassed else "rejected",
                "bypassed": bypassed,
                "note": note,
            })

    # 25-30: reproduce.py pin_count() live mutations on temp copies of results/pins.json.
    base_pins = json.loads((target_dir / "results/pins.json").read_text())

    def check_pins(case, mutator, note):
        pins = deepcopy(base_pins)
        mutator(pins)
        with TemporaryDirectory(prefix="w59-pins-") as tmp:
            troot = Path(tmp)
            (troot / "inputs").mkdir()
            (troot / "results").mkdir()
            shutil.copy2(target_dir / "inputs/pins.json", troot / "inputs/pins.json")
            (troot / "results/pins.json").write_text(json.dumps(pins))
            res = subprocess.run(
                [sys.executable, "-B", "-c",
                 f"import sys; sys.path.insert(0, {str(target_dir)!r}); "
                 f"from pathlib import Path; import reproduce; "
                 f"reproduce.ROOT = Path({str(troot)!r}); reproduce.pin_count()"],
                env=env,
                capture_output=True,
                text=True,
                timeout=30,
            )
            bypassed = (res.returncode == 0)
            records.append({
                "case": case,
                "surface": "reproduce.pin_count",
                "outcome": "accepted" if bypassed else "rejected",
                "bypassed": bypassed,
                "note": note,
            })

    check_pins(
        "pins_url_spoofed",
        lambda d: d["records"][0].update(url="http://spoofed.invalid/not-gigalean"),
        "pin_count() does not verify record URL matches inputs/pins.json repo/path.",
    )
    check_pins(
        "pins_bool_sorries_axioms",
        lambda d: d["records"][0].update(sorries=False, axioms=False),
        "pin_count() uses == 0 without type check; False == 0 bypasses sorry/axiom check.",
    )
    check_pins(
        "pins_bool_vbm_writes",
        lambda d: d.update(vbm_writes=False),
        "pin_count() checks vbm_writes != 0; False != 0 is False so boolean bypasses check.",
    )
    check_pins("pins_nonzero_vbm_writes", lambda d: d.update(vbm_writes=1), "Nonzero VBM writes must fail.")
    check_pins(
        "pins_bad_digest",
        lambda d: d["records"][0].update(signature_digest="0" * 64),
        "Mismatched signature digest must fail.",
    )
    check_pins(
        "pins_http_500",
        lambda d: d["records"][0].update(http_status=500),
        "Non-200 HTTP status must fail.",
    )

    # 31-35: lean_verify.py live mutations on temp copies of lean/HorizonFlux.lean.
    orig_lean = (target_dir / "lean/HorizonFlux.lean").read_text()

    def check_lean_tamper(case, mutator, note):
        mutated = mutator(orig_lean)
        with TemporaryDirectory(prefix="w59-leantamp-") as tmp:
            troot = Path(tmp)
            (troot / "lean").mkdir()
            (troot / "lean/HorizonFlux.lean").write_text(mutated)
            res = subprocess.run(
                [sys.executable, "-B", "-c",
                 f"import sys; sys.path.insert(0, {str(target_dir)!r}); "
                 f"from pathlib import Path; import lean_verify; "
                 f"lean_verify.ROOT = Path({str(troot)!r}); lean_verify.run()"],
                env=env,
                capture_output=True,
                text=True,
                timeout=180,
            )
            bypassed = (res.returncode == 0)
            records.append({
                "case": case,
                "surface": "lean_verify.run",
                "outcome": "accepted" if bypassed else "rejected",
                "bypassed": bypassed,
                "note": note,
            })

    check_lean_tamper(
        "lean_indented_uncertified_theorem",
        lambda s: s.replace("end HorizonFlux", "  theorem uncertifiedHelper (n : Nat) : n = n := rfl\nend HorizonFlux"),
        "Indented theorem bypasses ^theorem regex and skips witness/axiom/mutation checks.",
    )
    check_lean_tamper(
        "lean_sorry_rejected",
        lambda s: s.replace("exact Nat.mul_le_mul h h", "sorry", 1),
        "Injected sorry must be rejected.",
    )
    check_lean_tamper(
        "lean_axiom_rejected",
        lambda s: s.replace("namespace HorizonFlux", "namespace HorizonFlux\naxiom fakeAx : False"),
        "Injected axiom must be rejected.",
    )
    check_lean_tamper(
        "lean_import_rejected",
        lambda s: "import Init\n" + s,
        "Injected import must be rejected.",
    )
    check_lean_tamper(
        "lean_broken_proof_rejected",
        lambda s: s.replace("exact Nat.mul_le_mul h h", "exact Nat.zero_le 0", 1),
        "Broken proof must be rejected.",
    )

    # 36-37: Clone custody and verdict.txt mismatch checks from fresh clone run.
    records.append({
        "case": "custody_modified_frozen_file",
        "surface": "custody.custody",
        "outcome": "rejected" if clone_summary["custody_tamper_rejected"] else "accepted",
        "bypassed": not clone_summary["custody_tamper_rejected"],
        "note": "Modifying frozen design_gate.json in clone must be rejected by custody().",
    })
    records.append({
        "case": "reproduce_tampered_verdict_txt",
        "surface": "reproduce.py",
        "outcome": "rejected" if clone_summary["verdict_tamper_rejected"] else "accepted",
        "bypassed": not clone_summary["verdict_tamper_rejected"],
        "note": "Altering results/verdict.txt in clone must be rejected by reproduce.py --check.",
    })

    bypasses = sum(1 for r in records if r["bypassed"])
    return {
        "tamper_cases": len(records),
        "tamper_rejected": len(records) - bypasses,
        "tamper_bypasses": bypasses,
        "bypassed_cases": [r["case"] for r in records if r["bypassed"]],
        "tamper_records": records,
    }


def run():
    clone_summary = run_fresh_clone_replay()
    tamper_summary = run_tamper_battery(clone_summary)
    return {"clone": clone_summary, "tamper": tamper_summary}


if __name__ == "__main__":
    out = run()
    results_dir = ROOT / "results"
    results_dir.mkdir(exist_ok=True)
    (results_dir / "probe1.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "fresh_clone_passed": out["clone"]["fresh_clone_passed"],
        "squash_clone_passed": out["clone"]["squash_clone_passed"],
        "clone_removed": out["clone"]["clone_removed"],
        "target_pytest_passed": out["clone"]["target_pytest_passed"],
        "target_mirror_files": out["clone"]["target_mirror_files"],
        "tamper_cases": out["tamper"]["tamper_cases"],
        "tamper_rejected": out["tamper"]["tamper_rejected"],
        "tamper_bypasses": out["tamper"]["tamper_bypasses"],
        "bypassed_cases": out["tamper"]["bypassed_cases"],
    }, indent=2))
