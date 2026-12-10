"""Assemble Wave 55 Track 4 record and final verdict, verifying native end-to-end PR #107 and PR #109 bundles."""
from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import zlib

from make_figures_v4 import verify_outputs as verify_figure_outputs
from schema_v5_verifier_v4 import build_v4_record
from verdict import (
    DESIGN,
    HERE,
    ROLLUP_PASS,
    SCHEMA_PASS,
    dump_json,
    evaluate_schema_v5_v4,
    finite_tree,
    parse,
    read_pinned_blob,
    read_sources,
    reduce_wave55_v4,
    require,
)

REPO = HERE.parents[1]
RESULTS = HERE / "results"
TRANSPORT_PATH = "exploratory/wave51_horizon_page_5pt_r3/results/spark_transport.txt.gz"


def build_track4_record(repo: Path, *, visually_inspected: bool) -> dict:
    audit = parse((RESULTS / "schema_v5_v4_audit.json").read_bytes())
    lean_v4 = parse((RESULTS / "lean_audit.json").read_bytes())
    gl_bytes = (RESULTS / "gigalean_pins_v5.json").read_bytes()
    gl_summary = audit["gigalean_summary"]
    figs = verify_figure_outputs() | {"visually_inspected": visually_inspected}
    record = build_v4_record(
        repo,
        source="pr107",
        lean_audit=lean_v4,
        gl_summary=gl_summary,
        gl_bytes=gl_bytes,
        figures=figs,
    )
    finite_tree(record, no_null=True)
    return record


def verify_native_bundles(repo: Path, record: dict) -> None:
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
    gl_bytes = (RESULTS / "gigalean_pins_v5.json").read_bytes()
    gigalean = parse(gl_bytes)
    lean_v4 = parse((RESULTS / "lean_audit.json").read_bytes())
    fig_v4 = parse((RESULTS / "figure_data.json").read_bytes())
    audit = parse((RESULTS / "schema_v5_v4_audit.json").read_bytes())
    lean_src_path = HERE / DESIGN["lean"]["source_relpath"]

    b4a107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_b4a"))
    b4b107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_b4b"))
    b4c107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_b4c"))
    sc109 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr109_spark_core"))
    cf109 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr109_counterfactuals"))
    b4a109 = sc109["data"]["horizon"]
    b4b109 = sc109["data"]["page"]
    b4c109 = cf109["substituted_b4c"]

    out_107 = evaluate_schema_v5_v4(
        sources, transport, card=card, fresh=fresh103, gigalean=gigalean, gigalean_bytes=gl_bytes,
        lean_audit=lean_v4, lean_source_path=lean_src_path, figure_data=fig_v4,
        b4a=b4a107, b4b=b4b107, b4c=b4c107, record=record, repo=repo,
    )
    require(out_107["verdict"] == SCHEMA_PASS, f"Native PR #107 bundle failed Schema v5 v4: {out_107}")

    rec_pr109 = build_v4_record(
        repo, source="pr109", lean_audit=lean_v4, gl_summary=audit["gigalean_summary"],
        gl_bytes=gl_bytes, figures=record["figures"],
    )
    out_109 = evaluate_schema_v5_v4(
        sources, transport, card=card, fresh=fresh103, gigalean=gigalean, gigalean_bytes=gl_bytes,
        lean_audit=lean_v4, lean_source_path=lean_src_path, figure_data=fig_v4,
        b4a=b4a109, b4b=b4b109, b4c=b4c109, record=rec_pr109, repo=repo,
    )
    require(out_109["verdict"] == SCHEMA_PASS, f"Native PR #109 bundle failed Schema v5 v4: {out_109}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=REPO)
    parser.add_argument("--visually-inspected", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    repo = args.repo.resolve()

    vis_ok = args.visually_inspected or args.check
    record = build_track4_record(repo, visually_inspected=vis_ok)
    lean_src_path = HERE / DESIGN["lean"]["source_relpath"]
    gl_path = RESULTS / "gigalean_pins_v5.json"
    card_path = RESULTS / "toe_parameter_card_v5.json"

    verdict_doc = reduce_wave55_v4(
        record,
        lean_source_path=lean_src_path,
        gigalean_path=gl_path,
        card_path=card_path,
        repo=repo,
    )
    rollup_card = parse((RESULTS / "toe_master_card_waves1_55_v4.json").read_bytes())
    require(rollup_card["rollup_verdict"] == ROLLUP_PASS, f"Rollup not verified: {rollup_card['rollup_verdict']}")

    with TemporaryDirectory(prefix="w55-v4-cli-") as tmp:
        rec_path = Path(tmp) / "record.json"
        rec_path.write_bytes(dump_json(record))
        cli_out = parse(
            subprocess.check_output(
                [
                    sys.executable, "-B", str(HERE / "verdict.py"),
                    str(rec_path),
                    "--lean-source", str(lean_src_path),
                    "--gigalean-pins", str(gl_path),
                    "--card", str(card_path),
                ],
                cwd=HERE,
                text=True,
            )
        )
    require(cli_out == verdict_doc, "frozen verdict.py CLI vs module mismatch")
    require(verdict_doc["verdict"] == SCHEMA_PASS, f"Unexpected Schema v5 v4 verdict: {verdict_doc}")

    verify_native_bundles(repo, record)

    combined_verdict = verdict_doc | {
        "rollup_verdict": rollup_card["rollup_verdict"],
        "verified_prs_count": len(rollup_card["verified_prs"]),
        "lean_source_census": {
            "before_103": rollup_card["lean_ledger"]["before_103"],
            "at_120": rollup_card["lean_ledger"]["at_120"],
            "at_122_base": rollup_card["lean_ledger"]["base"],
            "historical_unmerged_entry_delta": rollup_card["lean_ledger"]["historical_unmerged_entry_delta"],
            "historical_ledger_tally": rollup_card["lean_ledger"]["historical_ledger_tally"],
            "new_theorems": rollup_card["lean_ledger"]["new"],
            "final_verified_total": rollup_card["lean_ledger"]["total"],
        },
    }

    rec_bytes = dump_json(record)
    ver_bytes = dump_json(combined_verdict)
    if args.check:
        require((RESULTS / "wave55_record.json").read_bytes() == rec_bytes, "wave55_record.json drift")
        require((RESULTS / "verdict.json").read_bytes() == ver_bytes, "verdict.json drift")
    else:
        (RESULTS / "wave55_record.json").write_bytes(rec_bytes)
        (RESULTS / "verdict.json").write_bytes(ver_bytes)

    print(
        f"Wave 55 Track 4 verdict {'verified' if args.check else 'computed'}: "
        f"schema={verdict_doc['verdict']}, rollup={rollup_card['rollup_verdict']} "
        f"| checks={sum(verdict_doc['checks'].values())}/{len(verdict_doc['checks'])} "
        f"| Lean={rollup_card['lean_ledger']['base']}+{rollup_card['lean_ledger']['new']}={rollup_card['lean_ledger']['total']}"
    )


if __name__ == "__main__":
    main()
