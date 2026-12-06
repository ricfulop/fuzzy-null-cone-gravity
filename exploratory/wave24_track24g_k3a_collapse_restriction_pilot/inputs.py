"""Pinned external sources. Archive members are read, never extracted or run."""

import csv
import gzip
import hashlib
import io
import pickle
import tarfile
from pathlib import Path
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
SOURCE_FILES = {
    "dkmmr": "dkmmr/source.tar.gz",
    "mmns": "mmns/data.p",
    "mmns_extra": "mmns-extra/data.p",
}


def sources(cache, download):
    cache = Path(cache)
    paths = {}
    with (HERE / "sources.tsv").open() as file:
        for row in csv.DictReader(file, delimiter="\t"):
            key = row["key"]
            if key not in SOURCE_FILES:
                continue
            path = cache / SOURCE_FILES[key]
            if not path.exists() and download:
                path.parent.mkdir(parents=True, exist_ok=True)
                with urlopen(row["url"], timeout=60) as response:
                    data = response.read()
                if hashlib.sha256(data).hexdigest() != row["sha256_or_version"]:
                    raise ValueError(f"checksum mismatch for {key}")
                path.write_bytes(data)
            if hashlib.sha256(path.read_bytes()).hexdigest() != row["sha256_or_version"]:
                raise ValueError(f"checksum mismatch for {key}")
            paths[key] = path
    return paths


# Serialization allowlist checked against these pinned bytes. Provenance:
# d0aa3378eabb349b8297217608cb8682d1051bb6,
# exploratory/wave24_audit_x24a_c1_first_moduli_stabilization_blueprint/mmns.py.
GLOBALS = {
    "builtins": {"complex", "slice"},
    "numpy": {"dtype", "ndarray"},
    "numpy._core.multiarray": {"_reconstruct", "scalar"},
    "numpy._core.numeric": {"_frombuffer"},
    "pandas.core.frame": {"DataFrame"},
    "pandas.core.internals.managers": {"BlockManager"},
    "pandas._libs.internals": {"_unpickle_block"},
    "pandas.core.indexes.base": {"_new_Index", "Index"},
    "pandas.core.indexes.range": {"RangeIndex"},
}


class RecordReader(pickle.Unpickler):
    def find_class(self, module, name):
        module = module.replace("numpy.core.", "numpy._core.")
        if name not in GLOBALS.get(module, set()):
            raise pickle.UnpicklingError(f"Unexpected record type {module}.{name}")
        return super().find_class(module, name)


def read_mmns(path):
    return RecordReader(io.BytesIO(gzip.decompress(path.read_bytes()))).load()


class Ancillary:
    def __init__(self, path):
        self.archive = tarfile.open(path, "r:gz")

    def table(self, record, name, cast=int):
        member = f"anc/paper_data/{record}/{name}.dat"
        with self.archive.extractfile(member) as file:
            return [[cast(item) for item in line.split(",")]
                    for line in file.read().decode("ascii").splitlines()]
