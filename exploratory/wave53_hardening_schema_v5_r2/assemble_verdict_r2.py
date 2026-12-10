"""Assemble Wave 53 Track 1R record, run frozen verdict.py, and verify native 18/18 Level-5 closure."""
from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import zlib

from make_figures_r2 import verify_outputs as verify_figure_outputs
from schema_v5_verifier_v2 import build_upgraded_record, run_level5_18_closure
from verdict import (
    DESIGN,
    HERE,
    SCHEMA_PASS,
    evaluate_schema_v5_r2,
    finite_tree,
    parse,
    read_pinned_blob,
    read_sources,
    reduce_wave53_r2,
    require,
)

REPO = HERE.parents[1]
RESULTS = HERE / "results"
TRANSPORT_PATH = "exploratory/wave51_horizon_page_5pt_r3/results/spark_transport.txt.gz"


def build_track1r_record(repo: Path, *, visually_inspected: bool) -> dict:
    audit = parse((RESULTS / "schema_v5_r2_audit.json").read_bytes())
    lean_r2 = parse((RESULTS / "lean_audit.json").read_bytes())
    gl_summary = audit["gigalean_summary"]
    figs = verify_figure_outputs() | {"visually_inspected": visually_inspected}
    record = build_upgraded_record(
        repo,
        source="pr107",
        lean_audit=lean_r2,
        gl_summary=gl_summary,
        figures=figs,
    )
    finite_tree(record, no_null=True)
    return record


def verify_end_to_end(repo: Path, record: dict) -> dict:
    """Verify Track 1R native artifacts pass Schema v5 v2 AND reject all 18/18 Level-5 vectors."""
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
    lean_r2 = parse((RESULTS / "lean_audit.json").read_bytes())
    fig_r2 = parse((RESULTS / "figure_data.json").read_bytes())
    b4a107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_b4a"))
    b4b107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_b4b"))
    b4c107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_b4c"))
    audit = parse((RESULTS / "schema_v5_r2_audit.json").read_bytes())

    out = evaluate_schema_v5_r2(
        sources,
        transport,
        card=card,
        fresh=fresh103,
        gigalean=gigalean,
        lean_audit=lean_r2,
        lean_source_path=HERE / DESIGN["lean"]["source_relpath"],
        figure_data=fig_r2,
        b4a=b4a107,
        b4b=b4b107,
        b4c=b4c107,
        record=record,
    )
    require(out["verdict"] == SCHEMA_PASS, f"End-to-end Schema v5 v2 native verification failed: {out}")

    # Confirm PR #109 independent B4a/B4b/B4c record ALSO passes with Track 1R's own Lean cert & figures
    rec_pr109 = build_upgraded_record(
        repo,
        source="pr109",
        lean_audit=lean_r2,
        gl_summary=audit["gigalean_summary"],
        figures=record["figures"],
    )
    res_pr109 = reduce_wave53_r2(rec_pr109, lean_source_path=HERE / DESIGN["lean"]["source_relpath"])
    require(res_pr109["verdict"] == SCHEMA_PASS, f"PR #109 cross-family record failed v2 gate: {res_pr109}")

    # Replay ALL 18/18 Level-5 vectors directly against Track 1R's OWN native artifacts
    native_l5 = run_level5_18_closure(
        repo,
        card,
        gigalean,
        audit["gigalean_summary"],
        record_override=record,
        lean_audit_override=lean_r2,
        lean_source_path_override=HERE / DESIGN["lean"]["source_relpath"],
        figure_data_override=fig_r2,
    )
    require(native_l5["rejected"] == 18 and native_l5["survived"] == 0,
            f"Native Track 1R Level-5 closure failed: {native_l5['rejected']}/18")
    return native_l5


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=REPO)
    parser.add_argument("--visually-inspected", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    repo = args.repo.resolve()

    vis_ok = args.visually_inspected or args.check
    record = build_track1r_record(repo, visually_inspected=vis_ok)
    verdict_doc = reduce_wave53_r2(record, lean_source_path=HERE / DESIGN["lean"]["source_relpath"])

    # Cross-check frozen verdict.py CLI output matches module call identically
    with TemporaryDirectory(prefix="w53-r2-verdict-cli-") as tmp:
        rec_path = Path(tmp) / "record.json"
        rec_path.write_text(json.dumps(record, indent=2, sort_keys=True, allow_nan=False) + "\n")
        cli_out = parse(
            subprocess.check_output([sys.executable, "-B", str(HERE / "verdict.py"), str(rec_path)],
                                    cwd=HERE, text=True)
        )
    require(cli_out == verdict_doc, "frozen verdict.py CLI vs module mismatch")
    require(verdict_doc["verdict"] == SCHEMA_PASS, f"Unexpected Track 1R verdict: {verdict_doc}")

    native_l5 = verify_end_to_end(repo, record)

    rec_bytes = (json.dumps(record, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()
    ver_bytes = (json.dumps(verdict_doc, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()
    if args.check:
        require((RESULTS / "wave53_record.json").read_bytes() == rec_bytes, "wave53_record.json drift")
        require((RESULTS / "verdict.json").read_bytes() == ver_bytes, "verdict.json drift")
    else:
        (RESULTS / "wave53_record.json").write_bytes(rec_bytes)
        (RESULTS / "verdict.json").write_bytes(ver_bytes)

    print(
        f"Wave 53 Track 1R verdict {'verified' if args.check else 'computed'}: {verdict_doc['verdict']} "
        f"| checks={sum(verdict_doc['checks'].values())}/{len(verdict_doc['checks'])} "
        f"| native Level-5={native_l5['rejected']}/18 rejected "
        f"| schema_errors={verdict_doc['schema_errors']} | obstructions={verdict_doc['obstructions']}"
    )


if __name__ == "__main__":
    main()
