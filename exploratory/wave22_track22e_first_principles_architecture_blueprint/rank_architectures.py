"""Build the architecture ranking from the frozen rubric and declared evidence grades."""
import csv
import json
from pathlib import Path

from rubric_reachability import evaluate, rank_key, RUBRIC

FOLDER = Path(__file__).resolve().parent
ADDED = ["IIB-dP6-global", "IIB-dP5-global"]


def ranking():
    rows = json.loads((FOLDER/"architecture_inputs.json").read_text())
    assert sorted(row["id"] for row in rows) == sorted(RUBRIC["candidates"]+ADDED)
    return [dict(rank=i, **row, **evaluate(row))
            for i,row in enumerate(sorted(rows,key=rank_key),1)]


if __name__ == "__main__":
    rows = ranking()
    with (FOLDER/"architectures.tsv").open("w", newline="") as output:
        fields = ["rank","id","score","verdict","eligible","C1","C2","C3","C4","C5",
                  "tier_A","tier_B","L4","L4_best","L4_significance","L4_date","compact",
                  "cpu_hours","modal_total","modal_job","strikes","structural_stop","new_handle","source_ids","condition"]
        writer = csv.DictWriter(output, fields, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
