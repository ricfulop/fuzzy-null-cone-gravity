"""Pinned public inputs for the X24G audit.

Bytes are checked against sources.tsv before use. Archive members are read in
memory and never extracted. The MMNS table is decoded by a restricted
unpickler that admits only array and frame constructors. Nothing here is
committed: the cache lives outside the repository (X24G_AUDIT_CACHE).
"""

import csv
import gzip
import hashlib
import io
import os
import pickle
import tarfile
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
CACHE_LAYOUT = {"dkmmr": "dkmmr/source.tar.gz", "mmns": "mmns/data.p"}


def cache_root():
    root = os.environ.get("X24G_AUDIT_CACHE")
    if not root:
        raise RuntimeError("set X24G_AUDIT_CACHE to the directory holding the pinned inputs")
    return Path(root)


def pinned():
    with (HERE / "sources.tsv").open() as handle:
        return {row["key"]: row for row in csv.DictReader(handle, delimiter="\t")}


def checked_path(key, root=None, download=False):
    row = pinned()[key]
    path = (root or cache_root()) / CACHE_LAYOUT[key]
    if not path.exists() and download:
        from urllib.request import urlopen
        path.parent.mkdir(parents=True, exist_ok=True)
        with urlopen(row["url"], timeout=120) as response:
            data = response.read()
        if hashlib.sha256(data).hexdigest() != row["sha256"]:
            raise ValueError(f"sha256 mismatch on download of {key}")
        path.write_bytes(data)
    if hashlib.sha256(path.read_bytes()).hexdigest() != row["sha256"]:
        raise ValueError(f"sha256 mismatch for {key} at {path}")
    return path


class Dkmmr:
    """Ancillary tables of arXiv:2107.09064, read from the source tarball."""

    def __init__(self, path):
        self.archive = tarfile.open(path, "r:gz")

    def rows(self, record, name, cast=int):
        member = self.archive.extractfile(f"anc/paper_data/{record}/{name}.dat")
        text = member.read().decode("ascii")
        return [[cast(x) for x in line.split(",")] for line in text.splitlines() if line.strip()]


def exact_decimal(text):
    return Fraction(text.strip())


_ALLOWED = {
    ("builtins", "complex"), ("builtins", "slice"),
    ("numpy", "dtype"), ("numpy", "ndarray"),
    ("numpy._core.multiarray", "_reconstruct"), ("numpy._core.multiarray", "scalar"),
    ("numpy._core.numeric", "_frombuffer"),
    ("pandas.core.frame", "DataFrame"),
    ("pandas.core.internals.managers", "BlockManager"),
    ("pandas._libs.internals", "_unpickle_block"),
    ("pandas.core.indexes.base", "_new_Index"), ("pandas.core.indexes.base", "Index"),
    ("pandas.core.indexes.range", "RangeIndex"),
}


class _Restricted(pickle.Unpickler):
    def find_class(self, module, name):
        module = module.replace("numpy.core.", "numpy._core.")
        if (module, name) not in _ALLOWED:
            raise pickle.UnpicklingError(f"refused constructor {module}.{name}")
        return super().find_class(module, name)


def mmns_table(path):
    return _Restricted(io.BytesIO(gzip.decompress(Path(path).read_bytes()))).load()


def mmns_row(table, name):
    return table.loc[table["name"] == name].iloc[0]
