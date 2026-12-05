"""Pinned public input fetcher and parser for Wave 25 Lane B1.

All external downloads live strictly outside the Git repository under cache_dir
and are verified by SHA-256 against sources.tsv (or recorded in manifest.json
for TU Wien cydata.cgi responses).
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import pickle
import re
import tarfile
import time
import urllib.request
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load_sources_table() -> dict[str, dict[str, str]]:
    with (HERE / "sources.tsv").open(encoding="utf-8") as fh:
        return {row["key"]: row for row in csv.DictReader(fh, delimiter="\t")}


B1_SHARED_CACHE = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave25-B1-ks-cache")


def fetch_pinned(key: str, cache_dir: Path) -> Path:
    row = load_sources_table()[key]
    rel = {
        "alltoric": "tuwien/alltoric.spec.gz",
        "mmns": "mmns/data.p",
        "dkmmr": "dkmmr/source.tar.gz",
    }[key]
    dest = cache_dir / rel
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists():
        shared = B1_SHARED_CACHE / rel
        if shared.exists() and hashlib.sha256(shared.read_bytes()).hexdigest() == row["sha256"]:
            dest.write_bytes(shared.read_bytes())
        else:
            req = urllib.request.Request(row["url"], headers={"User-Agent": "Wave25-B1b-KS-Pipeline/1.0"})
            with urllib.request.urlopen(req, timeout=120) as resp:
                data = resp.read()
            digest = hashlib.sha256(data).hexdigest()
            if digest != row["sha256"]:
                raise ValueError(f"SHA-256 mismatch for {key}: got {digest}, expected {row['sha256']}")
            dest.write_bytes(data)
    actual = hashlib.sha256(dest.read_bytes()).hexdigest()
    if actual != row["sha256"]:
        raise ValueError(f"Cached SHA-256 mismatch for {key} at {dest}")
    return dest


def load_hodge_pairs(cache_dir: Path) -> list[tuple[int, int, int]]:
    path = fetch_pinned("alltoric", cache_dir)
    rows: list[tuple[int, int, int]] = []
    for line in gzip.decompress(path.read_bytes()).decode("ascii").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        a, b, c = (int(tok) for tok in s.split())
        if c != 2 * (a - b):
            raise ValueError(f"Euler relation failed on ({a}, {b}, {c})")
        rows.append((a, b, c))
    return rows


def fetch_cgi_pair(
    h11: int,
    h21: int,
    limit: int,
    cgi_template: str,
    cache_dir: Path,
    manifest: dict[str, dict[str, object]],
    sleep_sec: float = 0.35,
) -> bytes:
    cgi_dir = cache_dir / "tuwien" / "cgi"
    cgi_dir.mkdir(parents=True, exist_ok=True)
    fname = f"cgi_{h11}_{h21}_L{limit}.html"
    dest = cgi_dir / fname
    url = cgi_template.format(h11=h11, h21=h21, limit=limit)
    if not dest.exists():
        req = urllib.request.Request(url, headers={"User-Agent": "Wave25-B1-KS-Pipeline/1.0"})
        with urllib.request.urlopen(req, timeout=90) as resp:
            raw = resp.read()
        dest.write_bytes(raw)
        if sleep_sec > 0:
            time.sleep(sleep_sec)
    raw = dest.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    manifest[fname] = {"url": url, "sha256": sha, "bytes": len(raw), "h11": h11, "h21": h21, "limit": limit}
    return raw


_HDR_RE = re.compile(
    r"^\s*(\d+)\s+(\d+)\s+M:(\d+)\s+(\d+)\s+N:(\d+)\s+(\d+)\s+H:(\d+),(\d+)\s+\[(-?\d+)\]"
)


def parse_cgi_polytopes(raw: bytes, expected_h11: int, expected_h21: int) -> list[dict[str, object]]:
    """Parse TU Wien cydata.cgi HTML/pre response into raw vertex matrices."""
    text = raw.decode("latin-1")
    lines = text.splitlines()
    entries: list[dict[str, object]] = []
    idx = 0
    nf_declared: int | None = None
    while idx < len(lines):
        line = lines[idx]
        m_nf = re.match(r"^\s*#NF:\s*(\d+)", line)
        if m_nf:
            nf_declared = int(m_nf.group(1))
            idx += 1
            continue
        m = _HDR_RE.match(line)
        if m:
            nrows, ncols = int(m.group(1)), int(m.group(2))
            lM, vM = int(m.group(3)), int(m.group(4))
            lN, vN = int(m.group(5)), int(m.group(6))
            h11, h21, chi = int(m.group(7)), int(m.group(8)), int(m.group(9))
            if (h11, h21) != (expected_h11, expected_h21):
                raise ValueError(f"Foreign Hodge pair ({h11},{h21}) != ({expected_h11},{expected_h21})")
            mat: list[list[int]] = []
            for r in range(nrows):
                idx += 1
                row_vals = [int(tok) for tok in lines[idx].split()]
                if len(row_vals) != ncols:
                    raise ValueError(f"Expected {ncols} ints on row {r}, got {len(row_vals)}")
                mat.append(row_vals)
            if nrows == 4:
                verts = [tuple(mat[r][c] for r in range(4)) for c in range(ncols)]
            elif ncols == 4:
                verts = [tuple(row) for row in mat]
            else:
                raise ValueError(f"Unexpected polytope matrix shape ({nrows}, {ncols})")
            entries.append(
                {
                    "index_in_pair": len(entries),
                    "h11": h11,
                    "h21": h21,
                    "chi": chi,
                    "lM": lM,
                    "vM": vM,
                    "lN": lN,
                    "vN": vN,
                    "raw_vertices": verts,
                }
            )
        idx += 1
    if nf_declared is not None and len(entries) > nf_declared:
        raise ValueError(f"Parsed {len(entries)} entries > #NF {nf_declared}")
    return entries


# ---------------------------------------------------------------- audited controls

_ALLOWED_PICKLE = {
    ("builtins", "complex"),
    ("builtins", "slice"),
    ("numpy", "dtype"),
    ("numpy", "ndarray"),
    ("numpy._core.multiarray", "_reconstruct"),
    ("numpy._core.multiarray", "scalar"),
    ("numpy._core.numeric", "_frombuffer"),
    ("pandas.core.frame", "DataFrame"),
    ("pandas.core.internals.managers", "BlockManager"),
    ("pandas._libs.internals", "_unpickle_block"),
    ("pandas.core.indexes.base", "_new_Index"),
    ("pandas.core.indexes.base", "Index"),
    ("pandas.core.indexes.range", "RangeIndex"),
}


class _RestrictedUnpickler(pickle.Unpickler):
    def find_class(self, module: str, name: str):
        module = module.replace("numpy.core.", "numpy._core.")
        if (module, name) not in _ALLOWED_PICKLE:
            raise pickle.UnpicklingError(f"refused constructor {module}.{name}")
        return super().find_class(module, name)


def load_mmns_control(cache_dir: Path, name: str) -> dict[str, object]:
    path = fetch_pinned("mmns", cache_dir)
    table = _RestrictedUnpickler(io.BytesIO(gzip.decompress(path.read_bytes()))).load()
    row = table.loc[table["name"] == name].iloc[0]
    return {
        "name": name,
        "h11": int(row["h11"]),
        "h21": int(row["h21"]),
        "points": [tuple(int(x) for x in p) for p in row["points"]],
        "dual_points": [tuple(int(x) for x in p) for p in row["dual points"]],
        "heights_AdS": [Fraction(int(x)) for x in row["heights AdS"]],
        "pure_rigids_AdS": sorted(int(i) for i in row["pure rigids AdS"]),
        "o7_rays": sorted(int(i) for i in row["O7s"]),
        "o3_count": sum(int(a[3]) for a in row["O3s"]),
    }


def load_dkmmr_control(cache_dir: Path, record: str, h11: int, h21: int) -> dict[str, object]:
    path = fetch_pinned("dkmmr", cache_dir)
    with tarfile.open(path, "r:gz") as arc:
        def _rows(fname: str, cast=int):
            member = arc.extractfile(f"anc/paper_data/{record}/{fname}.dat")
            assert member is not None
            txt = member.read().decode("ascii")
            return [[cast(tok) for tok in ln.split(",")] for ln in txt.splitlines() if ln.strip()]

        points = [tuple(r) for r in _rows("points", int)]
        dual = [tuple(r) for r in _rows("dual_points", int)]
        kklt_basis = _rows("kklt_basis", int)[0]
        heights = _rows("corrected_heights", Fraction)[0]
    return {
        "name": record,
        "h11": h11,
        "h21": h21,
        "points": points,
        "dual_points": dual,
        "heights": heights,
        "op_rays": sorted(int(i) for i in kklt_basis),
    }


def save_manifest(cache_dir: Path, manifest: dict[str, dict[str, object]]) -> Path:
    mpath = cache_dir / "download_manifest.json"
    mpath.parent.mkdir(parents=True, exist_ok=True)
    mpath.write_text(json.dumps(manifest, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    return mpath
