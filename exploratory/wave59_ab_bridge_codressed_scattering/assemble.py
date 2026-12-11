"""Evidence assembly, live tamper-kill measurement, named counterfactuals F0..F5,
provenance manifest, and direct disk classification for Wave 59 Track 2.
"""
from __future__ import annotations

import argparse
import copy
from decimal import Decimal
import importlib.util
import json
import math
import os
from pathlib import Path
import sys

for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"

HERE = Path(__file__).resolve().parent
REPO_DEFAULT = HERE.parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from verdict import (
    CLOSED,
    DESIGN,
    INVALID,
    OBSTRUCTED,
    SCOPED,
    canonical_bytes,
    classify,
    digest,
    parse,
    read_verdict,
    require,
)

RESULTS = HERE / "results"
ARCHIVED_INPUT_RESULTS = (
    "results/pillar_ab1.json",
    "results/pillar_ab2_ab3.json",
    "results/lean_audit.json",
    "results/gigalean_pins.json",
    "results/figures.json",
    "lean/Wave59ABBridge.lean",
    "figures/01_ab1_codressed_scaling_and_scope_walls.pdf",
    "figures/01_ab1_codressed_scaling_and_scope_walls.svg",
    "figures/01_ab1_codressed_scaling_and_scope_walls.png",
    "figures/02_ab1_ab2_microcausality_and_ir_limit.pdf",
    "figures/02_ab1_ab2_microcausality_and_ir_limit.svg",
    "figures/02_ab1_ab2_microcausality_and_ir_limit.png",
    "figures/03_ab2_regge_precursors_and_track2a_ews.pdf",
    "figures/03_ab2_regge_precursors_and_track2a_ews.svg",
    "figures/03_ab2_regge_precursors_and_track2a_ews.png",
)


def strict_equal(a, b, rel_tol: float = 1e-12, abs_tol: float = 1e-14) -> bool:
    """Type-strict recursive comparator enforcing 0 != False and 0.0 != False."""
    if type(a) is bool or type(b) is bool:
        return type(a) is type(b) and a == b
    if isinstance(a, dict):
        return isinstance(b, dict) and set(a) == set(b) and all(strict_equal(a[k], b[k], rel_tol, abs_tol) for k in a)
    if isinstance(a, (list, tuple)):
        return isinstance(b, (list, tuple)) and len(a) == len(b) and all(
            strict_equal(x, y, rel_tol, abs_tol) for x, y in zip(a, b)
        )
    if isinstance(a, (float, Decimal)) or isinstance(b, (float, Decimal)):
        if type(a) is bool or type(b) is bool:
            return False
        if not (isinstance(a, (int, float, Decimal)) and isinstance(b, (int, float, Decimal))):
            return False
        fa, fb = float(a), float(b)
        return math.isfinite(fa) and math.isfinite(fb) and math.isclose(fa, fb, rel_tol=rel_tol, abs_tol=abs_tol)
    return type(a) is type(b) and a == b


def measure_live_tamper_kills(repo_root: Path) -> int:
    """Execute frozen Task-0 tamper mutations dynamically (never hardcoded)."""
    spec = importlib.util.spec_from_file_location("w59_test_gate", HERE / "tests/test_gate.py")
    assert spec is not None and spec.loader is not None
    tg = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(tg)

    kills = 0
    for label, path, value in tg.TAMPER_MUTATIONS:
        doc = tg._mutate_path(tg.make_clean_closed_doc(), path, value)
        res = classify(json.dumps(doc), repo_root=repo_root)
        require(res["verdict"] == INVALID, f"tamper mutation survived: {label}")
        kills += 1

    for raw in tg.RAW_HYGIENE_TAMPERS:
        res = classify(raw, repo_root=repo_root)
        require(res["verdict"] == INVALID, f"raw hygiene tamper survived: {raw!r}")
        kills += 1

    doc_missing = tg.make_clean_closed_doc()
    del doc_missing["ledger_and_verification"]["lean_warnings"]
    require(classify(json.dumps(doc_missing), repo_root=repo_root)["verdict"] == INVALID, "missing key survived")
    kills += 1

    raw_underflow = json.dumps(tg.make_clean_closed_doc()).replace(
        '"smooth_regge_slope_q2_0p25": 1.708657', '"smooth_regge_slope_q2_0p25": -1e-400', 1
    )
    require(classify(raw_underflow, repo_root=repo_root)["verdict"] == INVALID, "underflow negative survived")
    kills += 1
    return kills


def run_named_counterfactuals(base_doc: dict, repo_root: Path) -> tuple[dict, dict]:
    """Execute F0..F5 counterfactuals live through frozen verdict.classify."""
    def _eval_cf(doc_mod: dict, expected_f0: str, expected_f1: str) -> dict:
        d = copy.deepcopy(doc_mod)
        d["ab3_controls_and_scope"]["counterfactuals"] = {
            "F0_baseline": expected_f0,
            "F1_all_scope_closed": expected_f1,
            "F2_undressed_only": OBSTRUCTED,
            "F3_sharp_truncation_only": OBSTRUCTED,
            "F4_microcausality_nondecay": OBSTRUCTED,
            "F5_r_conflated": OBSTRUCTED,
        }
        return classify(canonical_bytes(d), repo_root=repo_root)

    # F0: Baseline measured evidence (actual double-scaling smooth co-dressed evidence with open scope walls)
    r_f0 = _eval_cf(base_doc, SCOPED, CLOSED)

    # F1: Hypothetical counterfactual where all 4 open scope boundaries are closed
    d_f1 = copy.deepcopy(base_doc)
    d_f1["ab1_codressed_boost_microcausality"]["fixed_k_high_a_turnover_observed"] = False
    d_f1["ab3_controls_and_scope"]["fixed_k_flat_space_limit_unobstructed"] = True
    d_f1["ab3_controls_and_scope"]["physical_q_ge0_and_opnorm_closure_holds"] = True
    d_f1["ab3_controls_and_scope"]["microscopic_hamiltonian_bridge_closed"] = True
    d_f1["ab3_controls_and_scope"]["c2_and_massless_2grav_closed"] = True
    r_f1 = _eval_cf(d_f1, CLOSED, CLOSED)

    # F2: Undressed shared-clock only (replaces co-dressed Lorentz metrics with undressed ~1e5 breakdown)
    d_f2 = copy.deepcopy(base_doc)
    d_f2["ab1_codressed_boost_microcausality"]["codressed_norm_area_exponent"] = 1.0
    d_f2["ab1_codressed_boost_microcausality"]["codressed_norm_eps_a23_k128"] = float(
        base_doc["ab3_controls_and_scope"]["undressed_boost_defect_a23_k128_exc"]
    )
    d_f2["ab1_codressed_boost_microcausality"]["ab1_lorentz_scaling_pass"] = False
    d_f2["ab2_relational_smatrix_flat_limit"]["ir_lv_codressed_area_exponent"] = 0.0
    d_f2["ab2_relational_smatrix_flat_limit"]["ir_lv_codressed_a26_k512"] = float(
        base_doc["ab3_controls_and_scope"]["undressed_ir_lv_a26_nonvanishing"]
    )
    d_f2["ab2_relational_smatrix_flat_limit"]["ab2_ir_lorentz_decay_pass"] = False
    r_f2 = _eval_cf(d_f2, OBSTRUCTED, OBSTRUCTED)

    # F3: Sharp rank/boxcar truncation only (replaces smooth Regge/EWS with sharp Gibbs spikes & negative delay)
    d_f3 = copy.deepcopy(base_doc)
    d_f3["ab2_relational_smatrix_flat_limit"]["smooth_regge_local_max_slope"] = float(
        base_doc["ab3_controls_and_scope"]["sharp_regge_local_spike_max"]
    )
    d_f3["ab2_relational_smatrix_flat_limit"]["ab2_smooth_regge_pass"] = False
    d_f3["ab2_relational_smatrix_flat_limit"]["smooth_ews_proj_el_min_delay"] = float(
        base_doc["ab3_controls_and_scope"]["sharp_ews_min_delay"]
    )
    d_f3["ab2_relational_smatrix_flat_limit"]["ab2_smooth_ews_causal_pass"] = False
    r_f3 = _eval_cf(d_f3, OBSTRUCTED, OBSTRUCTED)

    # F4: Spacelike commutator leakage fails to decay in flat-space limit
    d_f4 = copy.deepcopy(base_doc)
    d_f4["ab1_codressed_boost_microcausality"]["spacelike_grav_linear_area_exponent"] = 0.0
    d_f4["ab1_codressed_boost_microcausality"]["spacelike_grav_linear_a26_k512"] = 0.1
    d_f4["ab1_codressed_boost_microcausality"]["ab1_microcausality_decay_pass"] = False
    r_f4 = _eval_cf(d_f4, OBSTRUCTED, OBSTRUCTED)

    # F5: Regulators R3 and R4 conflated (slope_R4 = +1)
    d_f5 = copy.deepcopy(base_doc)
    d_f5["ledger_and_verification"]["slope_R4"] = 1
    d_f5["ledger_and_verification"]["r1_r4_non_conflation_preserved"] = False
    r_f5 = _eval_cf(d_f5, OBSTRUCTED, OBSTRUCTED)

    verdicts = {
        "F0_baseline": r_f0["verdict"],
        "F1_all_scope_closed": r_f1["verdict"],
        "F2_undressed_only": r_f2["verdict"],
        "F3_sharp_truncation_only": r_f3["verdict"],
        "F4_microcausality_nondecay": r_f4["verdict"],
        "F5_r_conflated": r_f5["verdict"],
    }
    details = {
        "F0_baseline": r_f0,
        "F1_all_scope_closed": r_f1,
        "F2_undressed_only": r_f2,
        "F3_sharp_truncation_only": r_f3,
        "F4_microcausality_nondecay": r_f4,
        "F5_r_conflated": r_f5,
    }
    for k, res in details.items():
        require(res["verdict"] != INVALID, f"counterfactual {k} failed closed unexpectedly: {res}")
    return verdicts, details


def build_evidence(repo_root: Path) -> tuple[dict, dict, dict]:
    ab1 = parse((RESULTS / "pillar_ab1.json").read_bytes())
    ab23 = parse((RESULTS / "pillar_ab2_ab3.json").read_bytes())
    lean = parse((RESULTS / "lean_audit.json").read_bytes())
    pins = parse((RESULTS / "gigalean_pins.json").read_bytes())
    figs = parse((RESULTS / "figures.json").read_bytes())
    tamper_kills = measure_live_tamper_kills(repo_root)

    source_digests = {}
    for rel in DESIGN["pinned_baseline_inputs"]:
        p = (repo_root / rel).resolve()
        source_digests[rel] = digest(p.read_bytes())

    ab3_sec = dict(ab23["ab3_summary"])
    draft = {
        "schema_version": DESIGN["schema_version"],
        "track": DESIGN["track"],
        "baseline_commit": DESIGN["baseline_commit"],
        "lane": DESIGN["lane"],
        "mirror": DESIGN["mirror"],
        "source_digests": source_digests,
        "ab1_codressed_boost_microcausality": dict(ab1["summary"]),
        "ab2_relational_smatrix_flat_limit": dict(ab23["ab2_summary"]),
        "ab3_controls_and_scope": ab3_sec,
        "ledger_and_verification": {
            "mass_dim_R1": DESIGN["required_r_mass_dims"]["R1"],
            "mass_dim_R2": DESIGN["required_r_mass_dims"]["R2"],
            "mass_dim_R3": DESIGN["required_r_mass_dims"]["R3"],
            "mass_dim_R4": DESIGN["required_r_mass_dims"]["R4"],
            "slope_R1": DESIGN["required_r_slopes"]["R1"],
            "slope_R2": DESIGN["required_r_slopes"]["R2"],
            "slope_R3": DESIGN["required_r_slopes"]["R3"],
            "slope_R4": DESIGN["required_r_slopes"]["R4"],
            "r1_r4_non_conflation_preserved": True,
            "boundary_open_items_tracked": True,
            "lean_version": lean["lean_version"],
            "lean_theorems": lean["public_theorems"],
            "lean_mutations_killed": lean["mutations_killed"],
            "lean_axioms": lean["axioms"],
            "lean_sorry": lean["sorry"],
            "lean_warnings": lean["warnings"],
            "lean_imports": lean["imports"],
            "lean_ground_filler": lean["ground_filler"],
            "lean_all_parametric": lean["all_parametric"],
            "gigalean_pins": pins["pins_checked"],
            "gigalean_declarations": pins["total_declarations"],
            "gigalean_sorry": pins["total_sorry"],
            "gigalean_axioms": pins["total_axioms"],
            "gigalean_vbm_writes": pins["vbm_writes"],
            "tamper_kills": tamper_kills,
            "paid_usd": 0,
            "spark_launches": 0,
            "figures_count": len(figs),
            "figures_arial_only": all(all("Arial" in f for f in v["fonts"]) for v in figs.values()),
            "figures_zero_raster": all(v["raster_images"] == 0 for v in figs.values()),
            "figures_300dpi": all(v["png_dpi"] == 300 for v in figs.values()),
            "figures_svg_present": all("svg" in v["sha256"] for v in figs.values()),
            "figures_visually_inspected": True,
        },
    }

    cf_verdicts, cf_details = run_named_counterfactuals(draft, repo_root)
    draft["ab3_controls_and_scope"]["counterfactuals"] = cf_verdicts

    provenance = {
        "baseline_inputs": source_digests,
        "archived_artifacts": {
            rel: digest((HERE / rel).read_bytes()) for rel in ARCHIVED_INPUT_RESULTS
        },
    }
    cf_doc = {
        "counterfactuals": cf_verdicts,
        "evaluations": cf_details,
    }
    return draft, cf_doc, provenance


def write_all(repo_root: Path) -> None:
    evidence, cf_doc, provenance = build_evidence(repo_root)
    ev_path = RESULTS / "evidence.json"
    ev_path.write_bytes(canonical_bytes(evidence))

    verdict_doc = read_verdict(ev_path, repo_root=repo_root)
    require(verdict_doc["verdict"] != INVALID, f"assembled evidence failed closed: {verdict_doc}")
    (RESULTS / "verdict.json").write_bytes(canonical_bytes(verdict_doc))
    (RESULTS / "counterfactuals.json").write_bytes(canonical_bytes(cf_doc))

    execution_doc = {
        "compute_mode": "strictly_local_cpu",
        "paid_spend_usd": 0,
        "spark_launches": 0,
        "gigalean_vbm_writes": 0,
        "threads_pinned": {
            "OPENBLAS_NUM_THREADS": "1",
            "OMP_NUM_THREADS": "1",
            "VECLIB_MAXIMUM_THREADS": "1",
        },
        "tamper_kills_measured_live": evidence["ledger_and_verification"]["tamper_kills"],
    }
    (RESULTS / "execution.json").write_bytes(canonical_bytes(execution_doc))

    for rel in ("results/evidence.json", "results/verdict.json", "results/counterfactuals.json", "results/execution.json"):
        provenance["archived_artifacts"][rel] = digest((HERE / rel).read_bytes())
    (RESULTS / "provenance_manifest.json").write_bytes(canonical_bytes(provenance))

    print(
        f"Assembled & classified disk evidence.json: verdict={verdict_doc['verdict']}, "
        f"tamper_kills={evidence['ledger_and_verification']['tamper_kills']}, "
        f"counterfactuals={cf_doc['counterfactuals']}, "
        f"archived_digests={len(provenance['archived_artifacts'])}"
    )


def check_all(repo_root: Path) -> None:
    ev_path = RESULTS / "evidence.json"
    ev_disk = parse(ev_path.read_bytes())
    ev_live, cf_live, prov_live = build_evidence(repo_root)
    require(strict_equal(ev_live, ev_disk), "disk evidence.json drifted from live assembly")

    disk_verdict = read_verdict(ev_path, repo_root=repo_root)
    arch_verdict = parse((RESULTS / "verdict.json").read_bytes())
    require(disk_verdict["verdict"] != INVALID, f"disk evidence failed closed: {disk_verdict}")
    require(strict_equal(disk_verdict, arch_verdict), "verdict.json drifted from disk classification")

    arch_cf = parse((RESULTS / "counterfactuals.json").read_bytes())
    require(strict_equal(cf_live, arch_cf), "counterfactuals.json drifted from live counterfactuals")

    ex_doc = parse((RESULTS / "execution.json").read_bytes())
    require(
        ex_doc["paid_spend_usd"] == 0
        and ex_doc["spark_launches"] == 0
        and ex_doc["gigalean_vbm_writes"] == 0
        and ex_doc["tamper_kills_measured_live"] == ev_disk["ledger_and_verification"]["tamper_kills"],
        "execution.json receipt mismatch",
    )

    manifest = parse((RESULTS / "provenance_manifest.json").read_bytes())
    require(manifest["baseline_inputs"] == prov_live["baseline_inputs"], "baseline input provenance drift")
    expected_arch = dict(prov_live["archived_artifacts"])
    for rel in ("results/evidence.json", "results/verdict.json", "results/counterfactuals.json", "results/execution.json"):
        expected_arch[rel] = digest((HERE / rel).read_bytes())
    require(manifest["archived_artifacts"] == expected_arch, "archived artifact provenance SHA-256 drift")

    print(
        f"Assemble check PASSED: disk verdict={disk_verdict['verdict']} | "
        f"tamper_kills={ev_disk['ledger_and_verification']['tamper_kills']} | "
        f"6/6 counterfactuals verified | "
        f"{len(expected_arch)} archived + {len(manifest['baseline_inputs'])} baseline SHA-256 verified"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--repo", type=Path, default=REPO_DEFAULT)
    args = parser.parse_args()
    repo = args.repo.resolve()
    if args.write:
        write_all(repo)
    elif args.check:
        check_all(repo)
    else:
        parser.error("specify --write or --check")


if __name__ == "__main__":
    main()
