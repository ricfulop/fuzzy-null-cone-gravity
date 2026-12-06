"""Public data used by Track 24A: URL, sha256, licence, cache and safe loaders.

Nothing downloaded is committed.  Files live in an external cache
(W24A_CACHE, default ~/.cache/wave24_track24a_data), are verified by sha256
and are only parsed as data: tar members are read as text, pickles are opened
with a whitelisting unpickler, nothing from a download is executed.
"""
from __future__ import annotations

import gzip
import hashlib
import io
import os
import pickle
import tarfile
import urllib.request
from pathlib import Path

CACHE = Path(os.environ.get("W24A_CACHE", str(Path.home() / ".cache" / "wave24_track24a_data")))

MMNS_COMMIT = "83c2eb2e24fddad696424cf851fb130c67321ffa"
MMNS_RAW = f"https://raw.githubusercontent.com/AndreasSchachner/kklt_de_sitter_vacua/{MMNS_COMMIT}"

SOURCES = {
    "dkmmr_src": {
        "url": "https://arxiv.org/src/2107.09064",
        "path": "dkmmr/arxiv_src_2107.09064.tar.gz",
        "sha256": "03c7d9d76e04f4bb294503043b1ef0d64ef458465ff0af2a0f8e9e0b8862e92b",
        "licence": "arXiv source; ancillary data read in place, not redistributed",
        "paper": "arXiv:2107.09064 (Demirtas, Kim, McAllister, Moritz, Rios-Tascon)",
    },
    "mmns_dS": {
        "url": f"{MMNS_RAW}/data/dS_examples/data.p",
        "path": "mmns/data/dS_examples/data.p",
        "sha256": "2c1e8871bbcc6c2636599060b4ab11c1082b58a88d75db74633f1ea2c6632b84",
        "licence": "Apache-2.0 (repository LICENSE); not redistributed",
        "paper": "arXiv:2406.13751 (McAllister, Moritz, Nally, Schachner)",
    },
    "mmns_dS_extra": {
        "url": f"{MMNS_RAW}/data/dS_examples/data_extra_dS.p",
        "path": "mmns/data/dS_examples/data_extra_dS.p",
        "sha256": "2238ab1461534f1fa316ce6ac78f34c67ba61b10c29cda110eee0ba80cd47252",
        "licence": "Apache-2.0 (repository LICENSE); not redistributed",
        "paper": "arXiv:2406.13751",
    },
    "mmns_nonsusy_AdS": {
        "url": f"{MMNS_RAW}/data/nonSUSY_AdS_examples/data.p",
        "path": "mmns/data/nonSUSY_AdS_examples/data.p",
        "sha256": "12d5457869e7d84a8ed26388be26d1528d0f8d33748393c6fb5ae3ca10cc74b8",
        "licence": "Apache-2.0 (repository LICENSE); not redistributed",
        "paper": "arXiv:2406.13751",
    },
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(key: str, download: bool = True) -> Path:
    """Return the verified cached file, downloading it if absent."""
    s = SOURCES[key]
    p = CACHE / s["path"]
    if not p.exists():
        if not download:
            raise FileNotFoundError(p)
        p.parent.mkdir(parents=True, exist_ok=True)
        req = urllib.request.Request(s["url"], headers={"User-Agent": "research-data-client"})
        with urllib.request.urlopen(req, timeout=120) as r:
            p.write_bytes(r.read())
    got = sha256(p)
    if got != s["sha256"]:
        raise ValueError(f"sha256 mismatch for {key}: {got}")
    return p


# ---------------------------------------------------------------- DKMMR
def dkmmr_member(example: str, name: str) -> str:
    """Text of anc/paper_data/<example>/<name>.dat from the verified tarball."""
    with tarfile.open(fetch("dkmmr_src"), "r:gz") as tf:
        m = tf.getmember(f"anc/paper_data/{example}/{name}.dat")
        if not m.isfile():
            raise ValueError("not a regular file")
        return tf.extractfile(m).read().decode("ascii")


def dkmmr_rows(example: str, name: str, cast=float):
    txt = dkmmr_member(example, name).strip()
    return [[cast(x) for x in line.split(",")] for line in txt.splitlines() if line.strip()]


def dkmmr_vec(example: str, name: str, cast=float):
    rows = dkmmr_rows(example, name, cast)
    return [x for r in rows for x in r]


# ---------------------------------------------------------------- MMNS
_ALLOWED = {
    ("pandas.core.frame", "DataFrame"),
    ("pandas.core.internals.managers", "BlockManager"),
    ("pandas._libs.internals", "_unpickle_block"),
    ("numpy._core.numeric", "_frombuffer"),
    ("numpy", "dtype"),
    ("numpy._core.multiarray", "_reconstruct"),
    ("numpy", "ndarray"),
    ("builtins", "slice"),
    ("builtins", "complex"),
    ("pandas.core.indexes.base", "Index"),
    ("pandas.core.indexes.base", "_new_Index"),
    ("pandas.core.indexes.range", "RangeIndex"),
}
_RENAME = {"numpy.core.numeric": "numpy._core.numeric", "numpy.core.multiarray": "numpy._core.multiarray"}


class _SafeUnpickler(pickle.Unpickler):
    def find_class(self, module, name):
        module = _RENAME.get(module, module)
        if (module, name) not in _ALLOWED:
            raise pickle.UnpicklingError(f"blocked global {module}.{name}")
        return super().find_class(module, name)


def mmns_frame(key: str):
    raw = fetch(key).read_bytes()
    data = gzip.decompress(raw) if raw[:2] == b"\x1f\x8b" else raw
    return _SafeUnpickler(io.BytesIO(data)).load()


def manifest():
    return [
        {"key": k, "url": v["url"], "sha256": v["sha256"], "licence": v["licence"], "paper": v["paper"]}
        for k, v in SOURCES.items()
    ]
