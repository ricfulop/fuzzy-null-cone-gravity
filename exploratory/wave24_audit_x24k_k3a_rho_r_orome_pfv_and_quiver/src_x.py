"""Pinned public inputs for audit X24K (independent of Track 24K's code).

Every byte is checked against sources.tsv before use. Nothing downloaded is
committed: the cache lives outside the repository (X24K_CACHE). The MMNS
table is a gzipped pandas pickle; it is decoded by a restricted unpickler
that admits only the twelve array, index and frame constructors it needs.
"""

import csv
import gzip
import hashlib
import io
import os
import pickle
import tarfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
LAYOUT = {"mmns": "mmns/data.p", "dkmmr": "dkmmr/source.tar.gz"}

ALLOWED_GLOBALS = {
    ("pandas.core.frame", "DataFrame"),
    ("pandas.core.internals.managers", "BlockManager"),
    ("pandas._libs.internals", "_unpickle_block"),
    ("numpy.core.numeric", "_frombuffer"),
    ("numpy", "dtype"),
    ("builtins", "slice"),
    ("numpy.core.multiarray", "_reconstruct"),
    ("numpy", "ndarray"),
    ("builtins", "complex"),
    ("pandas.core.indexes.base", "_new_Index"),
    ("pandas.core.indexes.base", "Index"),
    ("pandas.core.indexes.range", "RangeIndex"),
}


def cache_root():
    root = os.environ.get("X24K_CACHE")
    if not root:
        raise RuntimeError("set X24K_CACHE to the directory holding the pinned inputs")
    return Path(root)


def pinned():
    with (HERE / "sources.tsv").open() as handle:
        return {row["key"]: row for row in csv.DictReader(handle, delimiter="\t")}


def checked_bytes(key, root=None):
    row = pinned()[key]
    path = (root or cache_root()) / LAYOUT[key]
    with path.open("rb") as handle:
        data = handle.read()
    if hashlib.sha256(data).hexdigest() != row["sha256"]:
        raise ValueError(f"sha256 mismatch for {key}")
    return data


class _Restricted(pickle.Unpickler):
    def find_class(self, module, name):
        key = (module, name)
        if key not in ALLOWED_GLOBALS:
            raise pickle.UnpicklingError(f"global {module}.{name} refused")
        if module.startswith("numpy.core"):
            module = module.replace("numpy.core", "numpy._core")
        return super().find_class(module, name)


def mmns_frame(root=None):
    raw = gzip.decompress(checked_bytes("mmns", root))
    return _Restricted(io.BytesIO(raw)).load()


def _plain(value):
    import numpy as np
    if isinstance(value, np.ndarray):
        return [_plain(v) for v in value.tolist()] if value.dtype == object else value.tolist()
    if isinstance(value, (list, tuple)):
        return [_plain(v) for v in value]
    if isinstance(value, np.generic):
        return value.item()
    return value


def mmns_record(name, root=None):
    """Return the row of the MMNS dS table whose alias is `name` as plain Python."""
    frame = mmns_frame(root)
    rows = frame[frame["name"] == name]
    if len(rows) != 1:
        raise KeyError(name)
    row = rows.iloc[0]
    return {key: _plain(row[key]) for key in frame.columns}


def dkmmr_rows(record, member, cast=int, root=None):
    data = checked_bytes("dkmmr", root)
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as archive:
        text = archive.extractfile(f"anc/paper_data/{record}/{member}.dat").read().decode("ascii")
    return [[cast(x) for x in line.split(",")] for line in text.splitlines() if line.strip()]
