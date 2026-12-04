"""Dump the timestream provenance JSON (footer key-value metadata) of a remote parquet file."""
import json
import sys

import fsspec
import pyarrow.parquet as pq

url, out = sys.argv[1], sys.argv[2]
fs = fsspec.filesystem("http")
with fs.open(url, "rb", block_size=1 << 20) as fh:
    pf = pq.ParquetFile(fh)
    md = pf.metadata
    ts = json.loads(md.metadata[b"timestream"].decode())
    sizes = [md.row_group(i).column(0).total_compressed_size for i in range(md.num_row_groups)]
    ts["_row_group_compressed_sizes"] = sizes
    ts["_field_metadata"] = {k.decode(): v.decode() for k, v in (pf.schema_arrow.field("Strain").metadata or {}).items()}
json.dump(ts, open(out, "w"), indent=1)
print("keys", list(ts.keys()))
