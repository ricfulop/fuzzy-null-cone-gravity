"""Assemble Wave 53 Track 1R3 record, run frozen verdict.py, and verify native 18/18 L5 + 36/36 L6 closure."""
from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import zlib

from make_figures_r3 import verify_outputs as verify_figure_outputs
from schema_v5_verifier_v3 import (
    build_upgraded_record,
    run_level5_18_closure,
    run_level6_39_closure,
)
from verdict import (
    DESIGN,
    HERE,
    SCHEMA_PASS,
    evaluate_schema_v5_r3,
    finite_tree,
    parse,
    read_pinned_blob,
    read_sources,
    reduce_wave53_r3,
    require,
)

REPO = HERE.parents[1]
RESULTS = HERE / "results"
TRANSPORT_PATH = "exploratory/wave51_horizon_page_5pt_r3/results/spark_transport.txt.gz"


def build_track1r3_record(repo: Path, *, visually_inspected: bool) -> dict:
    audit = parse((RESULTS / "schema_v5_r3_audit.json").read_bytes())
    lean_r3 = parse((RESULTS / "lean_audit.json").read_bytes())
    gl_summary = audit["gigalean_summary"]
    figs = verify_figure_outputs() | {"visually_inspected": visually_inspected}
    record = build_upgraded_record(
        repo,
        source="pr107",
        lean_audit=lean_r3,
        gl_summary=gl_summary,
        figures=figs,
    )
    finite_tree(record, no_null=True)
    return record


def verify_end_to_end(repo: Path, record: dict) -> tuple[dict, dict]:
    """Verify Track 1R3 native artifacts pass Schema v5 v3 AND reject all native Level-5 (18) + Level-6 (36)."""
    sources = read_sources(repo)
    transport = gzip.decompress(
        subprocess.check_output(["git", "show", f"{DESIGN['prs']['96']}:{TRANSPORT_PATH}"], cwd=repo)
    )
    saved103 = parse(read_pinned_blob(repo, "pr103_pr104_pins", "pr103_spark"))
    chunks = []
    for line in saved103["transport"]:
        if line.startswith("W52_DATA reheating "):
            _, _, idx, _h, frag = line.split(" ", 4)
            chunks.append((int(idx), frag))
    chunks.sort()
    fresh103 = parse(zlib.decompress(bytes.fromhex("".join(f for _, f in chunks))))[0]

    card = parse((RESULTS / "toe_parameter_card_v5.json").read_bytes())
    gigalean = parse((RESULTS / "gigalean_pins_v5.json").read_bytes())
    lean_r3 = parse((RESULTS / "lean_audit.json").read_bytes())
    fig_r3 = parse((RESULTS / "figure_data.json").read_bytes())
    b4a107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_b4a"))
    b4b107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_b4b"))
    b4c107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_b4c"))
    sc109 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr109_spark_core"))
    cf109 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr109_counterfactuals"))
    b4a109 = sc109["data"]["horizon"]
    b4b109 = sc109["data"]["page"]
    b4c109 = cf109["substituted_b4c"]
    audit = parse((RESULTS / "schema_v5_r3_audit.json").read_bytes())
    lean_src_path = HERE / DESIGN["lean"]["source_relpath"]

    # Clean Control 1: PR #107 full bundle with native Track 1R3 artifacts
    out_107 = evaluate_schema_v5_r3(
        sources,
        transport,
        card=card,
        fresh=fresh103,
        gigalean=gigalean,
        lean_audit=lean_r3,
        lean_source_path=lean_src_path,
        figure_data=fig_r3,
        b4a=b4a107,
        b4b=b4b107,
        b4c=b4c107,
        record=record,
    )
    require(out_107["verdict"] == SCHEMA_PASS, f"Native PR #107 bundle failed Schema v5 v3: {out_107}")

    # Clean Control 2: PR #109 full bundle with native Track 1R3 artifacts
    rec_pr109 = build_upgraded_record(
        repo,
        source="pr109",
        lean_audit=lean_r3,
        gl_summary=audit["gigalean_summary"],
        figures=record["figures"],
    )
    out_109 = evaluate_schema_v5_r3(
        sources,
        transport,
        card=card,
        fresh=fresh103,
        gigalean=gigalean,
        lean_audit=lean_r3,
        lean_source_path=lean_src_path,
        figure_data=fig_r3,
        b4a=b4a109,
        b4b=b4b109,
        b4c=b4c109,
        record=rec_pr109,
    )
    require(out_109["verdict"] == SCHEMA_PASS, f"Native PR #109 bundle failed Schema v5 v3: {out_109}")

    # Native 18/18 Level-5 replay directly on Track 1R3 artifacts
    native_l5 = run_level5_18_closure(
        repo,
        sources,
        transport,
        card,
        fresh103,
        gigalean,
        audit["gigalean_summary"],
        record_override=record,
        lean_audit_override=lean_r3,
        lean_source_path_override=lean_src_path,
        figure_data_override=fig_r3,
    )
    require(native_l5["rejected"] == 18 and native_l5["survived"] == 0,
            f"Native Track 1R3 Level-5 closure failed: {native_l5['rejected']}/18")

    # Native 36/36 hostile Level-6 + 3/3 spelling contracts directly on Track 1R3 artifacts
    native_l6 = run_level6_39_closure(
        repo,
        sources,
        transport,
        card,
        fresh103,
        gigalean,
        lean_r3,
        lean_src_path,
        fig_r3,
        record,
    )
    require(
        native_l6["hostile_rejected"] == 36
        and native_l6["hostile_survived"] == 0
        and native_l6["spelling_contracts_verified"] == 3,
        f"Native Track 1R3 Level-6 closure failed: {native_l6['hostile_rejected']}/36",
    )
    return native_l5, native_l6


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=REPO)
    parser.add_argument("--visually-inspected", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    repo = args.repo.resolve()

    vis_ok = args.visually_inspected or args.check
    record = build_track1r3_record(repo, visually_inspected=vis_ok)
    verdict_doc = reduce_wave53_r3(record, lean_source_path=HERE / DESIGN["lean"]["source_relpath"])

    with TemporaryDirectory(prefix="w53-r3-verdict-cli-") as tmp:
        rec_path = Path(tmp) / "record.json"
        rec_path.write_text(json.dumps(record, indent=2, sort_keys=True, allow_nan=False) + "\n")
        cli_out = parse(
            subprocess.check_output([sys.executable, "-B", str(HERE / "verdict.py"), str(rec_path)],
                                    cwd=HERE, text=True)
        )
    require(cli_out == verdict_doc, "frozen verdict.py CLI vs module mismatch")
    require(verdict_doc["verdict"] == SCHEMA_PASS, f"Unexpected Track 1R3 verdict: {verdict_doc}")

    native_l5, native_l6 = verify_end_to_end(repo, record)

    rec_bytes = (json.dumps(record, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")
    ver_bytes = (json.dumps(verdict_doc, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")
    if args.check:
        require((RESULTS / "wave53_record.json").read_bytes() == rec_bytes, "wave53_record.json drift")
        require((RESULTS / "verdict.json").read_bytes() == ver_bytes, "verdict.json drift")
    else:
        (RESULTS / "wave53_record.json").write_bytes(rec_bytes)
        (RESULTS / "verdict.json").write_bytes(ver_bytes)

    print(
        f"Wave 53 Track 1R3 verdict {'verified' if args.check else 'computed'}: {verdict_doc['verdict']} "
        f"| checks={sum(verdict_doc['checks'].values())}/{len(verdict_doc['checks'])} "
        f"| native Level-5={native_l5['rejected']}/18 "
        f"| native Level-6={native_l6['hostile_rejected']}/36 (+{native_l6['spelling_contracts_verified']}/3 spellings) "
        f"| schema_errors={verdict_doc['schema_errors']} | obstructions={verdict_doc['obstructions']}"
    )


if __name__ == "__main__":
    main()
