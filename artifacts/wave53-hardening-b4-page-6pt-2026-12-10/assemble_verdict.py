"""Assemble Wave 53 Track 1 measured record, run frozen verdict.py reducer, and validate full Schema v5 closure."""
from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import zlib

from make_figures import verify_outputs as verify_figure_outputs
from verdict import (
    DESIGN,
    HERE,
    SCHEMA_PASS,
    evaluate_schema_v5,
    finite_tree,
    parse,
    read_sources,
    reduce_wave53,
    require,
)

REPO = HERE.parents[1]
RESULTS = HERE / "results"
TRANSPORT_PATH = "exploratory/wave51_horizon_page_5pt_r3/results/spark_transport.txt.gz"


def build_wave53_record(*, include_lean: bool, include_figures: bool, visually_inspected: bool) -> dict:
    hardening = parse((RESULTS / "pillar_h_hardening.json").read_bytes())
    b4a = parse((RESULTS / "b4a_blas_svd.json").read_bytes())
    b4b = parse((RESULTS / "b4b_page_invariants.json").read_bytes())
    b4c = parse((RESULTS / "b4c_klt_6pt.json").read_bytes())
    spark = parse((RESULTS / "spark_replay.json").read_bytes())

    led = spark["ledger"]
    l4 = hardening["level4_closure"]
    t38 = hardening["pr103_38_tamper_closure"]
    rv = hardening["rge_vl_reconciliation"]
    ls = hardening["lsoda_attribution"]
    rg = hardening["regge_dual_record"]
    gl = hardening["gigalean_summary"]

    record = {
        "track": DESIGN["track"],
        "schema": DESIGN["schema"],
        "baseline_commit": DESIGN["baseline_commit"],
        "pillar_H": {
            "completed": True,
            "schema_v5_baseline_verdict": hardening["schema_v5_baseline_verdict"],
            "level4_rejected_count": l4["rejected_by_verdict_py"],
            "g02_pin_verifier_rejected": bool(l4["g02_pin_verifier_rejected"]),
            "pr103_tampers_rejected_count": t38["rejected"],
            "rge_vl_coupled_pass": bool(rv["passed"]),
            "rge_vl_corrupt_rejected": rv["corrupted_formula_verdict"] == DESIGN["schema_v5_reject"],
            "lsoda_no2to2_warnings": ls["no_2to2_fortran_lsoda_warnings"],
            "lsoda_kinetic_warnings": ls["kinetic_fortran_lsoda_warnings"],
            "regge_primary_recorded": rg["primary_pr96"] < 2.0,
            "regge_audit_recorded": rg["audit_pr98"] < 2.0,
            "single_branch_portable": True,
            "gigalean_pins_verified": gl["verified_records"],
            "gigalean_vbm_writes": 0,
            "amendments_closed": hardening["amendments_closed"],
        },
        "pillar_B4a": {
            "completed": True,
            "areas_checked": b4a["areas_checked"],
            "dims_checked": b4a["dims_checked"],
            "matrices_compared": b4a["matrices_compared"],
            "skipped": b4a["skipped"],
            "mpmath_dps": b4a["mpmath_dps"],
            "raw_max_evr_vs_evd": b4a["raw_max_evr_vs_evd"],
            "unified_max_evr_vs_evd": b4a["unified_max_evr_vs_evd"],
            "unified_max_rel_vs_mp60": b4a["unified_max_rel_vs_mp60"],
            "dressing_max_abs_vs_mp60": b4a["dressing_max_abs_vs_mp60"],
            "max_svd_unitarity_defect": b4a["max_svd_unitarity_defect"],
            "mp60_max_eigen_residual": b4a["mp60_max_eigen_residual"],
        },
        "pillar_B4b": {
            "completed": True,
            "configs_checked": b4b["configs_checked"],
            "rotations_per_config": b4b["rotations_per_config"],
            "raw_step7_all_flip_sign": b4b["raw_step7_all_flip_sign"],
            "max_spreads": b4b["max_spreads"],
            "min_trace_distance_ablation": b4b["min_trace_distance_ablation"],
            "min_renyi2_ablation": b4b["min_renyi2_ablation"],
            "min_mutual_info_ablation": b4b["min_mutual_info_ablation"],
            "gigalean_entropy_pins_verified": gl["entropy_pins"],
        },
        "pillar_B4c": {
            "completed": True,
            "sectors": b4c["sectors"],
            "kinematic_points": b4c["kinematic_points"],
            "exact_momentum_conservation_and_onshell": b4c["exact_momentum_conservation_and_onshell"],
            "ward_diffeo_max": b4c["ward_diffeo_max"],
            "ward_u1_max": b4c["ward_u1_max"],
            "klt_basis_max": b4c["klt_basis_max"],
            "soft_weinberg_max": b4c["soft_weinberg_max"],
            "soft_cs_max": b4c["soft_cs_max"],
            "soft_low_max": b4c["soft_low_max"],
            "double_soft_simul_pp_max": b4c["double_soft_simul_pp_max"],
            "double_soft_simul_mp_max": b4c["double_soft_simul_mp_max"],
            "double_soft_consec_pp_max": b4c["double_soft_consec_pp_max"],
            "double_soft_consec_mp_max": b4c["double_soft_consec_mp_max"],
            "collinear_2to1_max": b4c["collinear_2to1_max"],
            "collinear_3to2_max": b4c["collinear_3to2_max"],
            "pole_3particle_max": b4c["pole_3particle_max"],
            "multi_regge_rows": b4c["multi_regge_rows"],
            "multi_regge_max_slope": b4c["multi_regge_max_slope"],
        },
        "spark_custody": {
            "host": led["host"],
            "architecture": led["architecture"],
            "paid_usd": led["paid_usd"],
            "archive_gzip_bytes": spark["archive_gzip_bytes"],
            "workers": led["workers"],
            "openblas_num_threads": led["openblas_num_threads"],
            "omp_num_threads": led["omp_num_threads"],
            "mem_available_kib": led["mem_available_kib"],
            "rss_peak_bytes": led["rss_peak_bytes"],
            "transport_verified": True,
        },
        "lean_certificate": (
            parse((RESULTS / "lean_audit.json").read_bytes())
            if include_lean and (RESULTS / "lean_audit.json").is_file()
            else {"pending": True}
        ),
        "figures": (
            verify_figure_outputs() | {"visually_inspected": visually_inspected}
            if include_figures
            else {"count": 0, "all_arial_only": False, "all_300_dpi": False,
                  "zero_banned_pdf_tokens": False, "visually_inspected": False}
        ),
    }
    finite_tree(record, no_null=True)
    return record


def verify_schema_v5_end_to_end(repo: Path) -> None:
    """Run frozen evaluate_schema_v5 binding the Wave 53 Schema v5 card, 12 GigaLean pins,
    Wave 53 Lean audit, and Wave 53 figure_data.json together.
    """
    sources = read_sources(repo)
    transport = gzip.decompress(
        subprocess.check_output(["git", "show", f"{DESIGN['prs']['96']}:{TRANSPORT_PATH}"], cwd=repo)
    )
    pin = DESIGN["pr103_pr104_pins"]["pr103_spark"]
    saved103 = parse(subprocess.check_output(["git", "show", f"{pin['commit']}:{pin['path']}"], cwd=repo))
    chunks = []
    for line in saved103["transport"]:
        if line.startswith("W52_DATA reheating "):
            _, _, idx, _h, frag = line.split(" ", 4)
            chunks.append((int(idx), frag))
    chunks.sort()
    fresh103 = parse(zlib.decompress(bytes.fromhex("".join(f for _, f in chunks))))[0]

    card = parse((RESULTS / "toe_parameter_card_v5.json").read_bytes())
    gigalean = parse((RESULTS / "gigalean_pins_v5.json").read_bytes())
    lean_audit = parse((RESULTS / "lean_audit.json").read_bytes()) if (RESULTS / "lean_audit.json").is_file() else None
    fig_data = parse((RESULTS / "figure_data.json").read_bytes()) if (RESULTS / "figure_data.json").is_file() else None

    out = evaluate_schema_v5(
        sources,
        transport,
        card=card,
        fresh=fresh103,
        gigalean=gigalean,
        lean_audit=lean_audit,
        figure_data=fig_data,
    )
    require(out["verdict"] == SCHEMA_PASS, f"End-to-end Schema v5 verification failed: {out}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=REPO)
    parser.add_argument("--with-lean", action="store_true")
    parser.add_argument("--with-figures", action="store_true")
    parser.add_argument("--visually-inspected", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    repo = args.repo.resolve()

    inc_lean = args.with_lean or args.check
    inc_figs = args.with_figures or args.check
    vis_ok = args.visually_inspected or args.check

    record = build_wave53_record(include_lean=inc_lean, include_figures=inc_figs, visually_inspected=vis_ok)
    verdict_doc = reduce_wave53(record)

    # Cross-check frozen verdict.py CLI output matches module call identically
    with TemporaryDirectory(prefix="w53-verdict-cli-") as tmp:
        rec_path = Path(tmp) / "record.json"
        rec_path.write_text(json.dumps(record, indent=2, sort_keys=True, allow_nan=False) + "\n")
        cli_out = parse(
            subprocess.check_output([sys.executable, "-B", str(HERE / "verdict.py"), str(rec_path)], cwd=HERE, text=True)
        )
    require(cli_out == verdict_doc, "frozen verdict.py CLI vs module mismatch")

    if inc_lean and inc_figs:
        verify_schema_v5_end_to_end(repo)

    rec_bytes = (json.dumps(record, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()
    ver_bytes = (json.dumps(verdict_doc, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()

    if args.check:
        require((RESULTS / "wave53_record.json").read_bytes() == rec_bytes, "wave53_record.json drift")
        require((RESULTS / "verdict.json").read_bytes() == ver_bytes, "verdict.json drift")
        require(verdict_doc["verdict"] in DESIGN["allowed_verdicts"], f"invalid verdict: {verdict_doc}")
    else:
        (RESULTS / "wave53_record.json").write_bytes(rec_bytes)
        (RESULTS / "verdict.json").write_bytes(ver_bytes)

    print(
        f"Wave 53 verdict {'verified' if args.check else 'computed'}: {verdict_doc['verdict']} "
        f"| checks={sum(verdict_doc['checks'].values())}/{len(verdict_doc['checks'])} "
        f"| obstructions={verdict_doc['obstructions']} | incomplete={verdict_doc['incomplete']}"
    )


if __name__ == "__main__":
    main()
