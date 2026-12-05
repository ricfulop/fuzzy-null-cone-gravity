"""Stage 0 census of the Kreuzer-Skarke 4D reflexive polytope catalogue (lane B).

Reads only the h11 and h12 columns of each pinned Parquet file. Two sources are
supported. `http` issues HTTP range requests against the pinned Hugging Face
files, so the 15.8 GB catalogue is never downloaded in full. `local` reads
copies that are already on disk. Both paths use the same code, and the
validation step compares them on the files that exist locally.

Outputs (RFC-8259 JSON, written with allow_nan=False):
  census_stage0.json        summary, checks, decision
  census_hodge_pairs.json   the full nonzero (h11, h12) table with counts
"""

from __future__ import annotations

import argparse
import io
import json
import os
import sys
import time
import urllib.request

import numpy as np
import pyarrow.parquet as pq

HERE = os.path.dirname(os.path.abspath(__file__))
INPUTS = os.path.join(HERE, "inputs")
TREE_PATH = os.path.join(INPUTS, "hf_tree_polytopes4d.json")
BASE_URL = "https://huggingface.co/datasets/calabi-yau-data/polytopes-4d/resolve/main/"

if HERE not in sys.path:
    sys.path.insert(0, HERE)

import strict_json as sj  # noqa: E402

KS_TOTAL_ROWS = 473800776
SIDE = 1024  # the catalogue has h11, h12 <= 491; SIDE guards against silent overflow
COLUMNS = ["h11", "h12"]
PRIMARY_WINDOW = {"h12_max": 5, "h11_min": 2}
SENSITIVITY_WINDOWS = [{"h12_max": 10, "h11_min": 2}, {"h12_max": 20, "h11_min": 2}]
CONTROL_PAIRS = [(93, 5), (101, 1), (1, 101)]


class RangeReader(io.RawIOBase):
    """Read-only file object backed by HTTP range requests.

    A response that is not 206 Partial Content is refused, because a plain
    200 would download the whole file.
    """

    def __init__(self, url: str, size: int, timeout: float = 180.0):
        self._url = url
        self._size = int(size)
        self._pos = 0
        self._timeout = timeout
        self.bytes_fetched = 0
        self.requests = 0

    def readable(self) -> bool:
        return True

    def seekable(self) -> bool:
        return True

    def seek(self, offset: int, whence: int = io.SEEK_SET) -> int:
        if whence == io.SEEK_SET:
            self._pos = offset
        elif whence == io.SEEK_CUR:
            self._pos += offset
        elif whence == io.SEEK_END:
            self._pos = self._size + offset
        else:
            raise ValueError("bad whence")
        return self._pos

    def tell(self) -> int:
        return self._pos

    def readinto(self, buffer) -> int:
        want = len(buffer)
        if want == 0 or self._pos >= self._size:
            return 0
        end = min(self._pos + want, self._size) - 1
        request = urllib.request.Request(self._url, headers={"Range": "bytes=%d-%d" % (self._pos, end)})
        with urllib.request.urlopen(request, timeout=self._timeout) as response:
            if response.status != 206:
                raise RuntimeError("range request refused with status %s" % response.status)
            data = response.read()
        expected = end - self._pos + 1
        if len(data) != expected:
            raise RuntimeError("short range read: got %d, expected %d" % (len(data), expected))
        buffer[: len(data)] = data
        self._pos += len(data)
        self.bytes_fetched += len(data)
        self.requests += 1
        return len(data)


def load_tree(path: str = TREE_PATH) -> list[dict]:
    tree = sj.load(path)
    entries = []
    for item in tree:
        if item.get("type") != "file" or not item["path"].endswith(".parquet"):
            continue
        lfs = item.get("lfs") or {}
        entries.append(
            {
                "name": item["path"],
                "size": int(item["size"]),
                "lfs_sha256": lfs.get("oid"),
            }
        )
    entries.sort(key=lambda e: e["name"])
    return entries


def census_of(fileobj) -> dict:
    """Return the (h11, h12) count table of one Parquet file, read column by column."""
    parquet = pq.ParquetFile(fileobj)
    names = parquet.schema_arrow.names
    for column in COLUMNS:
        if column not in names:
            raise ValueError("missing column %s" % column)
    meta_rows = int(parquet.metadata.num_rows)
    table = np.zeros((SIDE, SIDE), dtype=np.int64)
    rows = 0
    h11_max = 0
    h12_max = 0
    for batch in parquet.iter_batches(batch_size=1 << 20, columns=COLUMNS):
        h11 = batch.column("h11").to_numpy(zero_copy_only=False).astype(np.int64)
        h12 = batch.column("h12").to_numpy(zero_copy_only=False).astype(np.int64)
        if h11.size == 0:
            continue
        if h11.min() < 0 or h12.min() < 0:
            raise ValueError("negative Hodge number")
        h11_max = max(h11_max, int(h11.max()))
        h12_max = max(h12_max, int(h12.max()))
        if h11_max >= SIDE or h12_max >= SIDE:
            raise ValueError("Hodge number exceeds SIDE=%d" % SIDE)
        codes = h11 * SIDE + h12
        counts = np.bincount(codes, minlength=SIDE * SIDE)
        table += counts.reshape(SIDE, SIDE)
        rows += int(h11.size)
    if rows != meta_rows:
        raise ValueError("counted %d rows but the Parquet footer says %d" % (rows, meta_rows))
    return {"rows": rows, "table": table, "h11_max": h11_max, "h12_max": h12_max}


def window_rows(table: np.ndarray, window: dict) -> int:
    return int(table[window["h11_min"]:, 0 : window["h12_max"] + 1].sum())


def window_pairs(table: np.ndarray, window: dict) -> int:
    return int(np.count_nonzero(table[window["h11_min"]:, 0 : window["h12_max"] + 1]))


def window_odd_share(table: np.ndarray, window: dict) -> dict:
    sub = table[window["h11_min"]:, 0 : window["h12_max"] + 1]
    h11_idx = np.arange(window["h11_min"], SIDE)[:, None]
    h12_idx = np.arange(0, window["h12_max"] + 1)[None, :]
    odd = (h11_idx + h12_idx) % 2 == 1
    return {"odd_sum_rows": int(sub[odd].sum()), "total_rows": int(sub.sum())}


def summarise(table: np.ndarray, total: int) -> dict:
    checks = {}
    checks["C0_total_rows"] = {
        "observed": total,
        "expected": KS_TOTAL_ROWS,
        "pass": total == KS_TOTAL_ROWS,
    }
    checks["C1_distinct_hodge_pairs"] = {"observed": int(np.count_nonzero(table))}
    seed = int(table[93, 5])
    checks["C2_positive_control_seed_93_5"] = {"observed_rows": seed, "pass": seed >= 1}
    mirror = {"(101,1)": int(table[101, 1]), "(1,101)": int(table[1, 101])}
    checks["C3_positive_control_mirror_quintic"] = {
        "observed_rows": mirror,
        "pass": mirror["(101,1)"] >= 1 and mirror["(1,101)"] >= 1,
    }
    decision = "PASS" if (checks["C0_total_rows"]["pass"] and checks["C2_positive_control_seed_93_5"]["pass"]
                          and checks["C3_positive_control_mirror_quintic"]["pass"]) else "HOLD"
    windows = {
        "primary": dict(PRIMARY_WINDOW, rows=window_rows(table, PRIMARY_WINDOW),
                        distinct_pairs=window_pairs(table, PRIMARY_WINDOW),
                        parity=window_odd_share(table, PRIMARY_WINDOW)),
        "sensitivity": [
            dict(w, rows=window_rows(table, w), distinct_pairs=window_pairs(table, w))
            for w in SENSITIVITY_WINDOWS
        ],
    }
    return {"total_rows": total, "checks": checks, "decision": decision, "windows": windows}


def run(source: str, local_dir: str | None, only: list[str] | None) -> dict:
    entries = load_tree()
    if only:
        entries = [e for e in entries if e["name"] in only]
    table = np.zeros((SIDE, SIDE), dtype=np.int64)
    total = 0
    per_file = []
    for entry in entries:
        started = time.time()
        if source == "http":
            raw = RangeReader(BASE_URL + entry["name"], entry["size"])
            reader = io.BufferedReader(raw, buffer_size=1 << 22)
            result = census_of(reader)
            fetched = raw.bytes_fetched
            requests = raw.requests
        elif source == "local":
            path = os.path.join(local_dir, entry["name"])
            with open(path, "rb") as handle:
                result = census_of(handle)
            fetched = os.path.getsize(path)
            requests = 0
        else:
            raise ValueError("unknown source")
        table += result["table"]
        total += result["rows"]
        per_file.append(
            {
                "name": entry["name"],
                "rows": result["rows"],
                "lfs_sha256": entry["lfs_sha256"],
                "size": entry["size"],
                "bytes_fetched": fetched,
                "range_requests": requests,
                "seconds": round(time.time() - started, 3),
            }
        )
    summary = summarise(table, total)
    return {"per_file": per_file, "table": table, "summary": summary}


def write_outputs(result: dict, out_dir: str, source: str) -> None:
    summary = result["summary"]
    table = result["table"]
    pairs = []
    for h11, h12 in np.argwhere(table > 0):
        pairs.append([int(h11), int(h12), int(table[h11, h12])])
    pairs.sort()
    pair_doc = {"schema": "wave25_B_census_pairs/1", "source": source, "pairs": pairs}
    doc = {
        "schema": "wave25_B_census_stage0/1",
        "source": source,
        "catalogue": "Kreuzer-Skarke 4D reflexive polytopes, calabi-yau-data/polytopes-4d (CC-BY-SA-4.0)",
        "files": result["per_file"],
        "total_rows": summary["total_rows"],
        "checks": summary["checks"],
        "windows": summary["windows"],
        "decision": summary["decision"],
        "notes": [
            "Counts are rows of the catalogue; each row is one polytope Delta_ds with its Hodge pair (h11, h12).",
            "Window counts are rows with h11 >= h11_min and h12 <= h12_max.",
            "An odd h11 + h12 gives a half-integer L; such rows are reported, not gated (design_gate.json, L_parity).",
        ],
    }
    with open(os.path.join(out_dir, "census_hodge_pairs.json"), "w", encoding="utf-8") as handle:
        json.dump(pair_doc, handle, indent=1, allow_nan=False)
        handle.write("\n")
    with open(os.path.join(out_dir, "census_stage0.json"), "w", encoding="utf-8") as handle:
        json.dump(doc, handle, indent=1, allow_nan=False)
        handle.write("\n")


def table_from_pairs(pairs_doc: dict) -> np.ndarray:
    table = np.zeros((SIDE, SIDE), dtype=np.int64)
    for h11, h12, count in pairs_doc["pairs"]:
        table[int(h11), int(h12)] += int(count)
    return table


def verify_document(doc: dict, pairs_doc: dict) -> list[str]:
    """Recompute every headline field of a census document from its pair table.

    Returns the list of mismatches. An empty list means the headline fields
    agree with the pair table they were written from.
    """
    table = table_from_pairs(pairs_doc)
    total = int(table.sum())
    recomputed = summarise(table, total)
    problems = []
    if doc.get("total_rows") != total:
        problems.append("total_rows: document %s, table %d" % (doc.get("total_rows"), total))
    if doc.get("decision") != recomputed["decision"]:
        problems.append("decision: document %s, recomputed %s" % (doc.get("decision"), recomputed["decision"]))
    if doc.get("windows") != recomputed["windows"]:
        problems.append("windows differ from the pair table")
    if doc.get("checks") != recomputed["checks"]:
        problems.append("checks differ from the pair table")
    return problems


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--source", choices=["http", "local"], default="http")
    parser.add_argument("--local-dir", default=None)
    parser.add_argument("--only", nargs="*", default=None)
    parser.add_argument("--out-dir", default=HERE)
    parser.add_argument("--write", action="store_true", help="write census_stage0.json and census_hodge_pairs.json")
    args = parser.parse_args(argv)
    if args.source == "local" and not args.local_dir:
        parser.error("--source local needs --local-dir")
    result = run(args.source, args.local_dir, args.only)
    summary = result["summary"]
    print("rows", summary["total_rows"], "decision", summary["decision"])
    print("primary window rows", summary["windows"]["primary"]["rows"],
          "distinct pairs", summary["windows"]["primary"]["distinct_pairs"])
    if args.write:
        write_outputs(result, args.out_dir, args.source)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
