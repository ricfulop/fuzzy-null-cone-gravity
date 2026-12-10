"""Verify the five immutable Spark log payloads and combine all coupled rows."""
import argparse
from hashlib import sha256
from itertools import product
import json
from math import isfinite
from pathlib import Path
from zlib import decompress

from probe_a import RESULTS, read, write


def parse(log):
    text = log.read_text().splitlines()
    chunks = {}
    records = None
    for line in text:
        if line.startswith("COUPLED_DATA "):
            _, position, chunk = line.split()
            k = int(position)
            if k in chunks:
                raise ValueError(f"Duplicate transported coefficient block {k}")
            chunks[k] = chunk
        elif line.startswith("COUPLED_DIGEST "):
            _, checksum, pieces, size = line.split()
            if records is not None:
                raise ValueError("Duplicate transport manifest")
            records = checksum,int(pieces),int(size)
    if records is None:
        raise ValueError("Run payload is incomplete")
    checksum, pieces, size = records
    if sorted(chunks) != list(range(pieces)):
        raise ValueError("Transport chunks are incomplete")
    raw = decompress(bytes.fromhex("".join(chunks[k] for k in range(pieces))))
    if len(raw)!=size or sha256(raw).hexdigest()!=checksum:
        raise ValueError("Transport digest mismatch")
    payload = json.loads(raw)
    if payload["host"]!="spark-0808" or payload["paid_usd"]!=0 or payload["workers"]!=3:
        raise ValueError("Run provenance differs from the compute design")
    if payload["peak_tree_RSS_upper_KiB"]>2_500_000 or payload["mem_available_KiB"]<4_194_304:
        raise ValueError("Run provenance breaches the memory guardrail")
    return payload,{"payload_sha256":checksum,"chunks":pieces,"bytes":size}


def check_grid(mass_split,controls):
    for grid, extent, size, ratio in ((mass_split,range(-3,4),343,12),(controls,(-3,0,3),27,1)):
        if len(grid)!=size or {tuple(row["offsets"]) for row in grid}!=set(product(extent,repeat=3)):
            raise ValueError("Unexpected offset coverage")
        for row in grid:
            required = ("M_D", "M_Q", "M_U", "alpha_U", "min_lambda_H", "max_yukawa_squared",
                        "min_copositivity_margin", "min_unit_sphere_V4_lower_bound", "inverse_alpha_residual")
            if not all(isfinite(row[key]) for key in required) or row["r_QD"] != ratio:
                raise ValueError("Coupled row has invalid diagnostic values")
            if not 0 <= row["inverse_alpha_residual"] < 1e-10 or row["M_Q"] != ratio*row["M_D"]:
                raise ValueError("Coupled row fails the crossing or threshold condition")


def verify_combined(result, plan, pinned_rge):
    """Reassemble each logged canonical payload and authenticate the nested grid."""
    check_grid(result["grids"]["3"], result["degenerate"])
    subset = [row for row in result["grids"]["3"] if max(map(abs,row["offsets"])) <= 2]
    if subset != result["grids"]["2"]:
        raise ValueError("The nested grid differs from its transported rows")
    groups = {"mass_split": (pinned_rge["grids"]["3"], result["grids"]["3"]),
              "control": (pinned_rge["controls"]["degenerate_rQD1_cube"], result["degenerate"])}
    order = [(group,tuple(row["offsets"])) for group,(pinned,_) in groups.items() for row in pinned]
    by_offset = {(group,tuple(row["offsets"])):row for group,(_,computed) in groups.items() for row in computed}
    for i,(record,planned) in enumerate(zip(result["shards"],plan,strict=True)):
        if any(record[k]!=v for k,v in planned.items()) or record["stripe"]!=i+1:
            raise ValueError("Compute source differs from the stripe plan")
        body = {k:record[k] for k in ("mem_available_KiB","peak_tree_RSS_upper_KiB","workers","host","paid_usd")}
        body["shard"] = record["stripe"]
        for group in groups:
            body[group] = sorted((by_offset[g,o] for g,o in order[i::5] if g==group),key=lambda r:r["offsets"])
        if ("mass_split",(0,0,0)) in order[i::5]:
            body["central_trajectory"] = result["central_trajectory"]
        raw = json.dumps(body,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
        if len(raw)!=record["bytes"] or sha256(raw).hexdigest()!=record["payload_sha256"]:
            raise ValueError(f"Archived result differs from transported stripe {i+1}")


def combine(plan, logs):
    rows = {"mass_split":[],"control":[]}
    summaries = []
    central = None
    for item,log in zip(plan,logs,strict=True):
        body,transport = parse(log)
        if body["shard"] != item["stripe"] or sum(len(body[k]) for k in rows)!=74:
            raise ValueError("Shard identifier or row count mismatch")
        for key in rows:
            rows[key].extend(body[key])
        if "central_trajectory" in body:
            if central is not None:
                raise ValueError("Two central trajectories in partitioned run")
            central = body["central_trajectory"]
        summaries.append({**item,**transport, "host":body["host"],"workers":body["workers"],
                          "mem_available_KiB":body["mem_available_KiB"],
                          "peak_tree_RSS_upper_KiB":body["peak_tree_RSS_upper_KiB"],
                          "paid_usd":body["paid_usd"]})
    if central is None:
        raise ValueError("Central trajectory unavailable")
    check_grid(rows["mass_split"],rows["control"])
    for grid in rows.values():
        grid.sort(key=lambda r:r["offsets"])
    subset = [r for r in rows["mass_split"] if max(map(abs,r["offsets"]))<=2]
    return {"grids":{"2":subset,"3":rows["mass_split"]},"degenerate":rows["control"],
            "central_trajectory":central,"shards":summaries}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("logs",type=Path,nargs=5)
    args = parser.parse_args()
    write(RESULTS/"spark_coupled.json", combine(read(RESULTS/"spark_shard_plan.json"),args.logs))
