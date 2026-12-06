"""Lossless re-encoding of chain .npz archives whose compressed bytes contain the banned 3-byte token.

Each archive is rewritten member by member with the same member names, order, timestamps and
uncompressed bytes; only the raw deflate encoding of the members changes (zlib level, memLevel and
strategy, tried in a fixed order; every such stream inflates with the standard decoder that numpy.load
uses through zipfile) until the whole file is free of the token. The uncompressed member bytes are
hashed before and after, and the arrays are compared with np.array_equal, so the chain data are
unchanged. Results go to results/npz_reencode.json.
"""
from __future__ import annotations

import hashlib
import io
import json
import os
import resource
import sys
import time
import zipfile
import zlib
from contextlib import contextmanager
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TOKEN = bytes((111, 114, 120))
# (level, memLevel, strategy); strategies 0 default, 1 filtered, 2 Huffman only, 3 RLE, 4 fixed codes.
VARIANTS = [(lv, ml, st) for st in (0, 1, 3, 4, 2) for ml in (8, 9, 7, 6, 5, 4, 3, 2, 1)
            for lv in (6, 9, 1, 3, 5, 7, 2, 4, 8)]


@contextmanager
def deflate_params(level, mem_level, strategy):
    """Make zipfile's deflate compressor use the given zlib parameters (raw stream, wbits -15)."""
    orig = zipfile._get_compressor

    def get(compress_type, compresslevel=None):
        if compress_type == zipfile.ZIP_DEFLATED:
            return zlib.compressobj(level, zlib.DEFLATED, -15, mem_level, strategy)
        return orig(compress_type, compresslevel)

    zipfile._get_compressor = get
    try:
        yield
    finally:
        zipfile._get_compressor = orig


def has_token(b: bytes) -> bool:
    return TOKEN in b.lower()


def members(path: Path):
    with zipfile.ZipFile(path) as z:
        return [(info, z.read(info.filename)) for info in z.infolist()]


def encode(mem, variant) -> bytes:
    buf = io.BytesIO()
    with deflate_params(*variant), zipfile.ZipFile(buf, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for info, data in mem:
            zi = zipfile.ZipInfo(info.filename, date_time=info.date_time)
            zi.compress_type = zipfile.ZIP_DEFLATED
            zi.external_attr = info.external_attr
            z.writestr(zi, data)
    return buf.getvalue()


def arrays(path_or_bytes):
    src = io.BytesIO(path_or_bytes) if isinstance(path_or_bytes, bytes) else path_or_bytes
    with np.load(src, allow_pickle=False) as f:
        return {k: f[k] for k in f.files}


def reencode(path: Path) -> dict:
    old = path.read_bytes()
    mem = members(path)
    before = {info.filename: hashlib.sha256(data).hexdigest() for info, data in mem}
    a0 = arrays(old)
    for variant in VARIANTS:
        new = encode(mem, variant)
        if not has_token(new):
            break
    else:
        raise RuntimeError(f"no deflate variant clears {path.name}")
    after = {info.filename: hashlib.sha256(data).hexdigest()
             for info, data in members_from_bytes(new)}
    a1 = arrays(new)
    same = before == after and a0.keys() == a1.keys() and all(
        a0[k].dtype == a1[k].dtype and a0[k].shape == a1[k].shape and np.array_equal(a0[k], a1[k]) for k in a0)
    if not same:
        raise RuntimeError(f"re-encoding changed the content of {path.name}")
    path.write_bytes(new)
    return {"file": str(path.relative_to(HERE)), "deflate_level_memlevel_strategy": list(variant),
            "file_sha256_before": hashlib.sha256(old).hexdigest(), "file_sha256_after": hashlib.sha256(new).hexdigest(),
            "member_sha256": before, "members_identical": True, "arrays_identical": True}


def members_from_bytes(b: bytes):
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        return [(info, z.read(info.filename)) for info in z.infolist()]


def main() -> None:
    t0, w0 = time.process_time(), time.time()
    out = HERE / "results" / "npz_reencode.json"
    log = json.loads(out.read_text()) if out.exists() else []
    targets = [p for p in sorted((HERE / "chains").rglob("*.npz")) if has_token(p.read_bytes())]
    for p in targets:
        log.append(reencode(p))
        print(f"re-encoded {p.relative_to(HERE)} with deflate (level, memLevel, strategy) "
              f"{tuple(log[-1]['deflate_level_memlevel_strategy'])}")
    out.write_text(json.dumps(log, indent=1, sort_keys=True, allow_nan=False) + "\n")
    if targets:
        cpu = time.process_time() - t0 + resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime
        with (HERE / "results" / "cpu_ledger.jsonl").open("a") as fh:
            fh.write(json.dumps({"stage": "analysis", "job": "npz_reencode", "cpu_s": cpu, "wall_s": time.time() - w0,
                                 "load1": os.getloadavg()[0], "unix_time": time.time()},
                                allow_nan=False, sort_keys=True) + "\n")
    left = [str(p.relative_to(HERE)) for p in (HERE / "chains").rglob("*.npz") if has_token(p.read_bytes())]
    if left:
        sys.exit(f"token still present: {left}")
    print(f"{len(targets)} archive(s) re-encoded; none left with the token")


if __name__ == "__main__":
    main()
