"""Write sources.tsv from the pinned Hugging Face tree (inputs/hf_tree_polytopes4d.json)."""

from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import census_stage0 as cs  # noqa: E402
import crosscheck_external as xc  # noqa: E402
import replay_b2_stage1 as rb  # noqa: E402


def main() -> int:
    lines = ["key\turl\tsha256\tsize_bytes\tuse"]
    lines.append(
        "tree\thttps://huggingface.co/api/datasets/calabi-yau-data/polytopes-4d/tree/main?recursive=true&expand=true"
        "\tsee inputs/hf_tree_polytopes4d.json\t-\tpinned file listing with LFS sha256"
    )
    for entry in cs.load_tree():
        key = entry["name"].replace("polytopes-4d-", "").replace("-vertices.parquet", "")
        url = cs.BASE_URL + entry["name"]
        lines.append(
            "%s\t%s\t%s\t%d\tread h11 and h12 columns only (range requests)"
            % (key, url, entry["lfs_sha256"], entry["size"])
        )
    lines.append(
        "alltoric\thttps://hep.itp.tuwien.ac.at/~kreuzer/pub/misc/alltoric.spec.gz"
        "\t%s\t%d\tpublished list of 30108 Hodge pairs (cross-check, set equality); copy in inputs/alltoric.spec.gz"
        % (xc.ALLTORIC_SHA256, os.path.getsize(xc.ALLTORIC))
    )
    lines.append(
        "x23g\tsource: files/scratch-db17dab4/wave23-track23g-iib-lvs-control-screen-2026-12-04/ks_count.json"
        "\t%s\t%d\taudited 23G count record (112 pairs, 429 polytopes); copy in inputs/x23g_ks_count.json"
        % (xc.X23G_SHA256, os.path.getsize(xc.X23G))
    )
    lines.append(
        "b2_export\tgit show e0375d0:exploratory/wave25_B2_ks_pfv_chirality/stage1_pfv_results.json"
        "\t%s\t%d\tB2 Stage 1 export (pulsar); git blob %s; copy in inputs/"
        % (rb.EXPECTED_INPUT_SHA256, os.path.getsize(rb.INPUT), rb.EXPECTED_GIT_BLOB)
    )
    lines.append(
        "licence\thttps://huggingface.co/datasets/calabi-yau-data/polytopes-4d"
        "\t-\t-\tCC-BY-SA-4.0; cite hep-th/0002240 (Kreuzer and Skarke)"
    )
    with open(os.path.join(HERE, "sources.tsv"), "w", encoding="utf-8") as handle:
        handle.write("\n".join(lines) + "\n")
    print("wrote", len(lines) - 1, "source rows")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
