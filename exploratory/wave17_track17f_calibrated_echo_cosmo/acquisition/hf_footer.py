"""Read only the parquet footer (schema, row groups) of a remote HF dataset file via HTTP range requests."""
import sys

import fsspec
import pyarrow.parquet as pq

url = sys.argv[1]
fs = fsspec.filesystem("http")
with fs.open(url, "rb", block_size=1 << 20) as fh:
    pf = pq.ParquetFile(fh)
    md = pf.metadata
    print("schema", pf.schema_arrow)
    print("rows", md.num_rows, "row_groups", md.num_row_groups, "kv", {k: v[:300] for k, v in (md.metadata or {}).items()})
    for i in list(range(min(3, md.num_row_groups))) + [md.num_row_groups - 1]:
        rg = md.row_group(i)
        cols = []
        for j in range(rg.num_columns):
            c = rg.column(j)
            st = c.statistics
            cols.append((c.path_in_schema, c.compression, c.total_compressed_size,
                         (st.min, st.max) if st is not None and st.has_min_max else None))
        print("rg", i, rg.num_rows, cols)
