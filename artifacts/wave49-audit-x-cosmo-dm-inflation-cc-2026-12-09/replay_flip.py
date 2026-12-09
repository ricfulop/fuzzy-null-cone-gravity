"""W49-XCOSMO replay-flip harness (probe P3d): W48 verdict.py, unchanged, on repair sets.

The W48 reducer is ``verdict(candidates, global_checks, cc_obstruction_certified,
exact_global_nogo_proven, controls_resolved)`` (W48 verdict.py:22-74).  W48
reproduce.py ``assemble_verdict`` (reproduce.py:192-297 at the audit commit) derives
its five inputs as follows; this module transcribes that derivation in
``derive_from_records`` and checks it against the committed results/verdict.json.

* Archive: ``verify_spark_archive`` (reproduce.py:70-87) loads results/m1_spark.json,
  m2_spark.json, m3_spark.json and spark_summary.json after checking each SHA-256
  against results/spark_ledger.json.
* ``replay`` = ``local_independent_replay`` (reproduce.py:90-189); only its
  ``all_local_replay_checks_passed`` bool (reproduce.py:161-173) reaches the reducer.
* ``lean_ok`` (reproduce.py:198-207) reads results/lean_status.json (written by
  verify_lean.py) and requires version 4.36.0, 20 theorems, 0 imports, 0 sorry,
  0 warnings, all_mutations_rejected and 20 == 20 mutations.
* ``candidates[fam]`` for fam in (C1a_N1_unbroken_Z3lep, C1a_N2_broken_Z3lep_flavon)
  (reproduce.py:210-249):
    - m1_dm_dw_isocurvature_viable, m1_vl_2qd_bbn_fcnc_stability_safe: copied from
      m1_spark.json ``arch_flags[fam]`` (reproduce.py:244-245);
    - m2_inflation_planck_bk_viable (reproduce.py:222-229): benchmark
      ``singlet_valley_unitarity_safe`` at N_* = 55: |A_s_ms / 2.10e-9 - 1| <= 0.05,
      0.9607 <= n_s_ms <= 0.9691, r_ms < 0.036, slow-roll H_inf < Lambda_uni,
      ``rge_2sigma_stable_perturbative`` and dense_scan singlet_planck_pass_count > 0;
    - m2_inflation_species_unitarity_and_w261r2_admissible (reproduce.py:230-237):
      the Planck flag and Lambda_uni >= ceiling_100p5 and Lambda_uni >= M_U and
      ``w261r2_all_admissible`` and m2 ``negative_controls.all_negative_controls_rejected``
      and dense_scan singlet_species_unitarity_pass_count > 0;
    - m3_cc_structural_cancellation_found (reproduce.py:238-241): Str_M0_uv == 0 and
      modeled_desert_total_over_rho_Lambda <= 10 for the lambda_S = 0.04 or the 5e-7 record.
* ``cc_obstruction_certified`` (reproduce.py:254-260): Str_M0_uv != 0 for both
  lambda_S = 0.04 records, modeled_desert_rad_over_rho_Lambda > 1e40 for both, and
  ``rg_invariance_2loop_qcd_check.ln_cancellation_exact``.
* ``global_checks`` (reproduce.py:262-287): m1 grid >= 2000 and len(assignments) == 8
  and RK4/DOP853 error < 1e-2; m2 grid >= 2000, controls, bounds SHA, strict c_hh and
  c_R2 flags; len(rungs) == 6 and == 9 plus the QCD RG flag; ledger host/arch/paid/
  summary; lean_ok and replay.
* ``exact_global_nogo_proven``: the literal False (reproduce.py:297).
* ``controls_resolved`` (reproduce.py:290-295): replay and controls and lean_ok and
  ledger summary_complete.

Repair sets: ``build_inputs(overrides)`` starts from F0 (the committed reducer inputs
of W48 results/verdict.json at the audit commit) and substitutes only the repaired
values: per-architecture flags, global checks, cc_obstruction_certified and
controls_resolved.  exact_global_nogo_proven stays the literal False W48 uses.
Overrides are validated strictly (unknown keys raise ValueError, non-bool values raise
TypeError).  ``run_w48_verdict(inputs)`` runs W48 verdict.py unchanged, read-only, in an
isolated child process (python -I -B, working directory = the W48 lane) after checking
that the working-tree verdict.py and design_gate.json are byte-identical to the audit
commit blobs.

``python3 -I -B replay_flip.py`` runs the self-test and prints a JSON summary;
``--check`` runs the same self-test and exits 1 on any failure.  Stdlib only.
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Any, Mapping

sys.dont_write_bytecode = True

LANE = Path(__file__).resolve().parent
REPO = LANE.parents[1]
DESIGN = json.loads((LANE / "design_gate.json").read_text(encoding="utf-8"))
TGT = DESIGN["audit_target"]
AUDIT = TGT["commit"]
W48_LANE = TGT["lane"]
FROZEN_LABEL = TGT["frozen_label"]

ARCHS = ("C1a_N1_unbroken_Z3lep", "C1a_N2_broken_Z3lep_flavon")
SHORT = {"C1a_N1_unbroken_Z3lep": "C1a_N1", "C1a_N2_broken_Z3lep_flavon": "C1a_N2"}
ARCH_FLAGS = (
    "m1_dm_dw_isocurvature_viable",
    "m1_vl_2qd_bbn_fcnc_stability_safe",
    "m2_inflation_planck_bk_viable",
    "m2_inflation_species_unitarity_and_w261r2_admissible",
    "m3_cc_structural_cancellation_found",
)
GLOBAL_KEYS = (
    "m1_ndw_and_dm_sweep_completed",
    "m2_inflation_sweep_and_controls_verified",
    "m3_cc_19decade_budget_and_supertraces_computed",
    "spark_provenance_verified",
    "lean_certificate_and_reproducibility_verified",
)
OVERRIDE_TOP = ("candidates", "global_checks", "cc_obstruction_certified", "controls_resolved")
INPUT_KEYS = ("candidates", "global_checks", "cc_obstruction_certified", "exact_global_nogo_proven", "controls_resolved")
CHILD_ENV_KEYS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")

VERDICT_DRIVER = r"""
import json, sys
sys.path.insert(0, '.')
d = json.loads(sys.stdin.read())
try:
    import verdict as v
    lab = v.verdict(d["candidates"], d["global_checks"], d["cc_obstruction_certified"],
                    d["exact_global_nogo_proven"], d["controls_resolved"])
    out = {"label": lab, "error": None}
except Exception as exc:
    out = {"label": None, "error": type(exc).__name__ + ": " + str(exc)}
print(json.dumps(out, sort_keys=True))
"""


# ---------------------------------------------------------------------------
# Pinned W48 sources (read from git at the audit commit)
# ---------------------------------------------------------------------------
_CACHE: dict[str, Any] = {}


def git_show(rel: str, commit: str = AUDIT) -> bytes:
    key = f"{commit}:{rel}"
    if key not in _CACHE:
        _CACHE[key] = subprocess.run(["git", "show", f"{commit}:{W48_LANE}/{rel}"], cwd=REPO, check=True,
                                     capture_output=True).stdout
    return _CACHE[key]


def w48_json(rel: str) -> Any:
    return json.loads(git_show(rel).decode("utf-8"))


def f0_inputs() -> dict[str, Any]:
    """F0: W48's committed reducer inputs from results/verdict.json, unchanged."""
    doc = w48_json("results/verdict.json")
    return {k: copy.deepcopy(doc[k]) for k in INPUT_KEYS}


def derive_from_records() -> dict[str, Any]:
    """Transcription of W48 reproduce.py:192-297 on the committed records (no recomputation).

    ``replay_all_passed`` is read from the committed verdict.json block
    ``local_replay_verification.all_local_replay_checks_passed`` (the value W48's
    local_independent_replay returned when verdict.json was written).
    """
    th = w48_json("design_gate.json")["thresholds"]
    ledger = w48_json("results/spark_ledger.json")
    files = {}
    for fname, sha in ledger["file_sha256"].items():
        raw = git_show(f"results/{fname}")
        if hashlib.sha256(raw).hexdigest() != sha:
            raise RuntimeError(f"Spark SHA-256 mismatch for {fname}")
        files[fname] = json.loads(raw.decode("utf-8"))
    m1, m2, m3 = files["m1_spark.json"], files["m2_spark.json"], files["m3_spark.json"]
    lean = w48_json("results/lean_status.json")
    replay_ok = w48_json("results/verdict.json")["local_replay_verification"]["all_local_replay_checks_passed"]
    bounds_sha = w48_expected_bounds_sha()
    lean_ok = bool(
        lean["version"] == "4.36.0" and lean["theorems"] == 20 and lean["import_statements"] == 0
        and lean["sorry"] == 0 and lean["warnings"] == 0 and lean["all_mutations_rejected"] is True
        and lean["mutations_killed"] == lean["mutations_total"] == 20
    )
    cands: dict[str, dict[str, bool]] = {}
    for fam in ARCHS:
        short = SHORT[fam]
        m1_f = m1["arch_flags"][fam]
        arch = m2["architectures"][fam]
        m3_w47, m3_inf = m3[f"{short}_w47_lS0p04"], m3[f"{short}_inflation_corridor_lS5e_7"]
        b = arch["benchmarks"]["singlet_valley_unitarity_safe"]
        ms, sr = b["observables_by_Nstar"]["55"]["mukhanov_sasaki"], b["observables_by_Nstar"]["55"]["slow_roll"]
        planck = bool(
            abs(ms["A_s_ms"] / th["planck_As_target"] - 1.0) <= th["planck_As_rel_tol"]
            and th["planck_ns_min"] <= ms["n_s_ms"] <= th["planck_ns_max"]
            and ms["r_ms"] < th["bicep_keck_r_max"]
            and sr["H_inf_GeV"] < sr["Lambda_uni_GeV"]
            and b["rge_2sigma_stable_perturbative"]
            and arch["dense_scan"]["singlet_planck_pass_count"] > 0
        )
        species = bool(
            planck and b["Lambda_uni_GeV"] >= arch["ceiling_100p5_GeV"] and b["Lambda_uni_GeV"] >= arch["M_U_GeV"]
            and b["w261r2_all_admissible"] and m2["negative_controls"]["all_negative_controls_rejected"]
            and arch["dense_scan"]["singlet_species_unitarity_pass_count"] > 0
        )
        cancel = bool(
            (m3_w47["Str_M0_uv"] == 0 and m3_w47["totals"]["modeled_desert_total_over_rho_Lambda"] <= th["cc_untuned_max_ratio"])
            or (m3_inf["Str_M0_uv"] == 0 and m3_inf["totals"]["modeled_desert_total_over_rho_Lambda"] <= th["cc_untuned_max_ratio"])
        )
        cands[fam] = {
            "m1_dm_dw_isocurvature_viable": bool(m1_f["m1_dm_dw_isocurvature_viable"]),
            "m1_vl_2qd_bbn_fcnc_stability_safe": bool(m1_f["m1_vl_2qd_bbn_fcnc_stability_safe"]),
            "m2_inflation_planck_bk_viable": planck,
            "m2_inflation_species_unitarity_and_w261r2_admissible": species,
            "m3_cc_structural_cancellation_found": cancel,
        }
    n1, n2 = m3["C1a_N1_w47_lS0p04"], m3["C1a_N2_w47_lS0p04"]
    qcd = m3["rg_invariance_2loop_qcd_check"]["ln_cancellation_exact"]
    cc_obs = bool(
        n1["Str_M0_uv"] != 0 and n2["Str_M0_uv"] != 0
        and n1["totals"]["modeled_desert_rad_over_rho_Lambda"] > th["cc_obstruction_min_ratio"]
        and n2["totals"]["modeled_desert_rad_over_rho_Lambda"] > th["cc_obstruction_min_ratio"]
        and qcd
    )
    glob = {
        "m1_ndw_and_dm_sweep_completed": bool(
            m1["grid_counts"]["total_dm_grid_points"] >= th["spark_min_dm_grid_points"]
            and len(m1["ndw_catalog"]["assignments"]) == 8
            and m1["axion_misalignment"]["max_rk4_vs_dop853_rel_err"] < 1e-2
        ),
        "m2_inflation_sweep_and_controls_verified": bool(
            m2["grid_counts"]["total_inflation_grid_points"] >= th["spark_min_inflation_grid_points"]
            and m2["negative_controls"]["all_negative_controls_rejected"]
            and m2["gate_provenance"]["bounds_sha256"] == bounds_sha
            and m2["gate_provenance"]["strict_c_hh_zero"] is True
            and m2["gate_provenance"]["strict_c_R2_zero"] is True
        ),
        "m3_cc_19decade_budget_and_supertraces_computed": bool(len(n1["rungs"]) == 6 and len(n2["rungs"]) == 9 and qcd),
        "spark_provenance_verified": bool(
            ledger["host"] == th["spark_expected_host"] and ledger["arch"] == th["spark_expected_arch"]
            and ledger["paid_usd"] == 0.0 and ledger["summary_complete"] is True
        ),
        "lean_certificate_and_reproducibility_verified": bool(lean_ok and replay_ok),
    }
    controls = bool(replay_ok and m2["negative_controls"]["all_negative_controls_rejected"] and lean_ok
                    and ledger["summary_complete"])
    return {
        "candidates": cands,
        "global_checks": glob,
        "cc_obstruction_certified": cc_obs,
        "exact_global_nogo_proven": False,
        "controls_resolved": controls,
    }


def w48_expected_bounds_sha() -> str:
    """W48 pillar_m2.py:42 EXPECTED_BOUNDS_SHA256, read from the source text (not imported)."""
    for ln in git_show("pillar_m2.py").decode("utf-8").splitlines():
        if ln.startswith("EXPECTED_BOUNDS_SHA256 = "):
            return ln.split("=", 1)[1].strip().strip('"')
    raise LookupError("EXPECTED_BOUNDS_SHA256 not found in W48 pillar_m2.py")


# ---------------------------------------------------------------------------
# Repair-set builder
# ---------------------------------------------------------------------------
def _strict_bool(value: object, label: str) -> bool:
    if type(value) is not bool:
        raise TypeError(f"override {label} must be strict bool, got {type(value).__name__}")
    return value


def build_inputs(overrides: Mapping[str, Any]) -> dict[str, Any]:
    """F0 with only the repaired values substituted (fail closed on malformed overrides)."""
    if not isinstance(overrides, Mapping):
        raise TypeError("overrides must be a mapping")
    extra = sorted(set(overrides) - set(OVERRIDE_TOP))
    if extra:
        raise ValueError(f"unknown override keys: {extra}")
    inputs = f0_inputs()
    cands = overrides.get("candidates", {})
    if not isinstance(cands, Mapping):
        raise TypeError("overrides['candidates'] must be a mapping")
    for fam, row in cands.items():
        if fam not in ARCHS:
            raise ValueError(f"unknown architecture in overrides: {fam}")
        if not isinstance(row, Mapping):
            raise TypeError(f"overrides['candidates'][{fam}] must be a mapping")
        for key, val in row.items():
            if key not in ARCH_FLAGS:
                raise ValueError(f"unknown architecture flag in overrides: {key}")
            inputs["candidates"][fam][key] = _strict_bool(val, f"candidates[{fam}][{key}]")
    glob = overrides.get("global_checks", {})
    if not isinstance(glob, Mapping):
        raise TypeError("overrides['global_checks'] must be a mapping")
    for key, val in glob.items():
        if key not in GLOBAL_KEYS:
            raise ValueError(f"unknown global check in overrides: {key}")
        inputs["global_checks"][key] = _strict_bool(val, f"global_checks[{key}]")
    for key in ("cc_obstruction_certified", "controls_resolved"):
        if key in overrides:
            inputs[key] = _strict_bool(overrides[key], key)
    return inputs


# ---------------------------------------------------------------------------
# Isolated child run of W48 verdict.py
# ---------------------------------------------------------------------------
def _blob_sha(data: bytes) -> str:
    return hashlib.sha1(b"blob " + str(len(data)).encode("ascii") + b"\0" + data).hexdigest()


def verify_w48_reducer_files() -> dict[str, Any]:
    """Working-tree W48 verdict.py and design_gate.json must equal the audit-commit blobs."""
    out = {}
    for rel in ("verdict.py", "design_gate.json"):
        wt = (REPO / W48_LANE / rel).read_bytes()
        committed = subprocess.run(["git", "rev-parse", f"{AUDIT}:{W48_LANE}/{rel}"], cwd=REPO, check=True,
                                   capture_output=True, text=True).stdout.strip()
        out[rel] = {"audit_blob": committed, "worktree_blob": _blob_sha(wt), "equal": _blob_sha(wt) == committed}
    if not all(v["equal"] for v in out.values()):
        raise RuntimeError(f"W48 reducer files differ from the audit commit: {out}")
    return out


def run_w48_verdict(inputs: Mapping[str, Any]) -> dict[str, Any]:
    """Run W48 verdict.py unchanged in an isolated child (cwd = W48 lane); return label or error."""
    verify_w48_reducer_files()
    env = {"PATH": os.environ.get("PATH", ""), "PYTHONDONTWRITEBYTECODE": "1", **dict.fromkeys(CHILD_ENV_KEYS, "1")}
    proc = subprocess.run(
        [sys.executable, "-I", "-B", "-c", VERDICT_DRIVER], cwd=str(REPO / W48_LANE),
        input=json.dumps(dict(inputs), allow_nan=False), capture_output=True, text=True, env=env, timeout=1800,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"W48 verdict child failed rc={proc.returncode}: {proc.stderr[-2000:]}")
    res = json.loads(proc.stdout)
    return {"label": res["label"], "error": res["error"]}


# ---------------------------------------------------------------------------
# Self-test
# ---------------------------------------------------------------------------
def self_test() -> dict[str, Any]:
    f0 = build_inputs({})
    derived = derive_from_records()
    r_f0 = run_w48_verdict(f0)
    all_m2_false = {"candidates": {fam: {"m2_inflation_planck_bk_viable": False,
                                         "m2_inflation_species_unitarity_and_w261r2_admissible": False}
                                   for fam in ARCHS}}
    r_flip = run_w48_verdict(build_inputs(all_m2_false))
    malformed = {}
    for name, bad in (("non_bool_flag", {"candidates": {ARCHS[0]: {"m2_inflation_planck_bk_viable": 1}}}),
                      ("none_global", {"global_checks": {"spark_provenance_verified": None}}),
                      ("unknown_top", {"exact_global_nogo_proven": True}),
                      ("unknown_flag", {"candidates": {ARCHS[1]: {"m9_extra": False}}}),
                      ("unknown_arch", {"candidates": {"C1b": {"m2_inflation_planck_bk_viable": False}}})):
        try:
            build_inputs(bad)
            malformed[name] = "ACCEPTED"
        except (TypeError, ValueError) as exc:
            malformed[name] = type(exc).__name__
    res = {
        "frozen_label": FROZEN_LABEL,
        "f0_inputs": f0,
        "f0_equals_committed_verdict_json": f0 == f0_inputs(),
        "f0_equals_reproduce_derivation_from_records": f0 == derived,
        "f0_label": r_f0["label"],
        "f0_error": r_f0["error"],
        "f0_reproduces_frozen_label": r_f0["label"] == FROZEN_LABEL and r_f0["error"] is None,
        "synthetic_all_m2_false_label": r_flip["label"],
        "synthetic_all_m2_false_error": r_flip["error"],
        "harness_can_flip": r_flip["label"] is not None and r_flip["label"] != FROZEN_LABEL,
        "malformed_override_outcomes": malformed,
        "malformed_overrides_all_rejected": all(v != "ACCEPTED" for v in malformed.values()),
        "w48_reducer_files": verify_w48_reducer_files(),
    }
    res["self_test_passed"] = bool(
        res["f0_equals_reproduce_derivation_from_records"] and res["f0_reproduces_frozen_label"]
        and res["harness_can_flip"] and res["malformed_overrides_all_rejected"]
    )
    return res


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="run the self-test and exit 1 on failure")
    ap.parse_args()
    res = self_test()
    print(json.dumps(res, sort_keys=True, indent=1, allow_nan=False))
    return 0 if res["self_test_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
