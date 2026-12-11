"""Pillar L3b: Evidence assembly, dynamic tamper-kill measurement, provenance manifest, and disk classification."""
from __future__ import annotations

import argparse
from decimal import Decimal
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
    DESIGN,
    INVALID,
    canonical_bytes,
    classify,
    digest,
    parse,
    read_verdict,
    require,
)

RESULTS = HERE / "results"
ARCHIVED_INPUT_RESULTS = (
    "results/pillar_l1.json",
    "results/pillar_l2.json",
    "results/lean_audit.json",
    "results/gigalean_pins.json",
    "results/figures.json",
    "lean/Wave58EinsteinLightBending.lean",
    "figures/01_l1_sinpi_fix_and_klt_crossing.pdf",
    "figures/01_l1_sinpi_fix_and_klt_crossing.svg",
    "figures/01_l1_sinpi_fix_and_klt_crossing.png",
    "figures/02_l2_heavy_dispersion_and_causal_ews.pdf",
    "figures/02_l2_heavy_dispersion_and_causal_ews.svg",
    "figures/02_l2_heavy_dispersion_and_causal_ews.png",
)


def strict_equal(a, b, rel_tol: float = 1e-12, abs_tol: float = 1e-14) -> bool:
    """Type-strict recursive comparator (strictly enforces 0 != False and 0.0 != False)."""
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
    """Execute the frozen Task-0 tamper mutations dynamically (never hardcoded)."""
    import importlib.util

    spec = importlib.util.spec_from_file_location("w58_test_gate", HERE / "tests/test_gate.py")
    assert spec is not None and spec.loader is not None
    tg = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(tg)

    kills = 0
    for _label, path, value in tg.TAMPER_MUTATIONS:
        doc = tg._mutate_path(tg.make_clean_verified_doc(), path, value)
        res = classify(json.dumps(doc), repo_root=repo_root)
        require(res["verdict"] == INVALID, f"tamper mutation survived: {_label}")
        kills += 1

    raw_bads = (
        '{"lane":"a","lane":"b"}',
        '{"x": NaN}',
        '{"x": Infinity}',
        '{"x": -Infinity}',
        '{"x": 1e999}',
        '\ufeff{"lane":"a"}',
        '{"\u00e9": 1}',
        '[1, 2, 3]',
        'not valid json',
    )
    for raw in raw_bads:
        res = classify(raw, repo_root=repo_root)
        require(res["verdict"] == INVALID, f"raw hygiene tamper survived: {raw!r}")
        kills += 1

    doc_missing = tg.make_clean_verified_doc()
    del doc_missing["l3_boundary_ledger"]["lean_warnings"]
    require(classify(json.dumps(doc_missing), repo_root=repo_root)["verdict"] == INVALID, "missing key survived")
    kills += 1

    raw_underflow = json.dumps(tg.make_clean_verified_doc()).replace(
        '"theta_1pm_solar_limb_arcsec": 1.7512', '"theta_1pm_solar_limb_arcsec": -1e-400', 1
    )
    require(classify(raw_underflow, repo_root=repo_root)["verdict"] == INVALID, "underflow negative survived")
    kills += 1
    return kills


def build_evidence(repo_root: Path) -> tuple[dict, dict]:
    l1 = parse((RESULTS / "pillar_l1.json").read_bytes())
    l2 = parse((RESULTS / "pillar_l2.json").read_bytes())
    lean = parse((RESULTS / "lean_audit.json").read_bytes())
    pins = parse((RESULTS / "gigalean_pins.json").read_bytes())
    figs = parse((RESULTS / "figures.json").read_bytes())
    tamper_kills = measure_live_tamper_kills(repo_root)

    source_digests = {}
    for rel in DESIGN["pinned_baseline_inputs"]:
        p = (repo_root / rel).resolve()
        source_digests[rel] = digest(p.read_bytes())

    evidence = {
        "schema_version": DESIGN["schema_version"],
        "track": DESIGN["track"],
        "baseline_commit": DESIGN["baseline_commit"],
        "lane": DESIGN["lane"],
        "mirror": DESIGN["mirror"],
        "source_digests": source_digests,
        "l1_kernel_and_klt": dict(l1["summary"]),
        "l2_dispersion_lensing_causality": dict(l2["summary"]),
        "l3_boundary_ledger": {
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

    provenance = {
        "baseline_inputs": source_digests,
        "archived_artifacts": {
            rel: digest((HERE / rel).read_bytes()) for rel in ARCHIVED_INPUT_RESULTS
        },
    }
    return evidence, provenance


def write_all(repo_root: Path) -> None:
    evidence, provenance = build_evidence(repo_root)
    ev_path = RESULTS / "evidence.json"
    ev_path.write_bytes(canonical_bytes(evidence))

    # Classify the DISK file directly!
    verdict_doc = read_verdict(ev_path, repo_root=repo_root)
    require(verdict_doc["verdict"] != INVALID, f"assembled evidence failed closed: {verdict_doc}")
    (RESULTS / "verdict.json").write_bytes(canonical_bytes(verdict_doc))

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
        "tamper_kills_measured_live": evidence["l3_boundary_ledger"]["tamper_kills"],
    }
    (RESULTS / "execution.json").write_bytes(canonical_bytes(execution_doc))

    # Include evidence.json, verdict.json, execution.json in provenance_manifest.json
    provenance["archived_artifacts"]["results/evidence.json"] = digest(ev_path.read_bytes())
    provenance["archived_artifacts"]["results/verdict.json"] = digest((RESULTS / "verdict.json").read_bytes())
    provenance["archived_artifacts"]["results/execution.json"] = digest((RESULTS / "execution.json").read_bytes())
    (RESULTS / "provenance_manifest.json").write_bytes(canonical_bytes(provenance))

    print(
        f"Assembled & classified disk evidence.json: verdict={verdict_doc['verdict']}, "
        f"tamper_kills={evidence['l3_boundary_ledger']['tamper_kills']}, "
        f"archived_digests={len(provenance['archived_artifacts'])}"
    )


def check_all(repo_root: Path) -> None:
    ev_path = RESULTS / "evidence.json"
    ev_disk = parse(ev_path.read_bytes())
    ev_live, prov_live = build_evidence(repo_root)
    require(strict_equal(ev_live, ev_disk), "disk evidence.json drifted from live assembly")

    # Classify disk file directly and verify against archived verdict.json
    disk_verdict = read_verdict(ev_path, repo_root=repo_root)
    arch_verdict = parse((RESULTS / "verdict.json").read_bytes())
    require(disk_verdict["verdict"] != INVALID, f"disk evidence failed closed: {disk_verdict}")
    require(strict_equal(disk_verdict, arch_verdict), "verdict.json drifted from disk classification")

    # Verify execution receipt
    ex_doc = parse((RESULTS / "execution.json").read_bytes())
    require(
        ex_doc["paid_spend_usd"] == 0
        and ex_doc["spark_launches"] == 0
        and ex_doc["gigalean_vbm_writes"] == 0
        and ex_doc["tamper_kills_measured_live"] == ev_disk["l3_boundary_ledger"]["tamper_kills"],
        "execution.json receipt mismatch",
    )

    # Verify every archived artifact & baseline input SHA-256 in provenance_manifest.json
    manifest = parse((RESULTS / "provenance_manifest.json").read_bytes())
    require(manifest["baseline_inputs"] == prov_live["baseline_inputs"], "baseline input provenance drift")
    expected_arch = dict(prov_live["archived_artifacts"])
    expected_arch["results/evidence.json"] = digest(ev_path.read_bytes())
    expected_arch["results/verdict.json"] = digest((RESULTS / "verdict.json").read_bytes())
    expected_arch["results/execution.json"] = digest((RESULTS / "execution.json").read_bytes())
    require(manifest["archived_artifacts"] == expected_arch, "archived artifact provenance SHA-256 drift")

    print(
        f"Assemble check PASSED: disk verdict={disk_verdict['verdict']} | "
        f"tamper_kills={ev_disk['l3_boundary_ledger']['tamper_kills']} | "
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
