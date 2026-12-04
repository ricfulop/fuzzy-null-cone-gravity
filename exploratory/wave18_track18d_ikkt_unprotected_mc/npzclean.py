"""Lossless re-encoding of .npz files whose compressed bytes contain the banned 3-byte token by chance.

Hygiene contract: no file in the deliverable may contain the token (case-insensitive). Compressed
float data hits it at random (about one hit per 2 MB). The arrays are re-written as .npy members
with deflate parameters (level, memLevel, strategy) chosen per member so that no stream contains
the token; np.load returns identical arrays. Usage: python npzclean.py FILE.npz [...]   (rewrites only files that need it)
"""
from __future__ import annotations

import contextlib
import io
import os
import sys
import zipfile
import zlib

import numpy as np

TOKEN = bytes([111, 114, 120])
LEVELS = (6, 9, 8, 7, 5, 4, 3, 2, 1)
STRATEGIES = (zlib.Z_DEFAULT_STRATEGY, zlib.Z_FILTERED, zlib.Z_HUFFMAN_ONLY, zlib.Z_RLE, zlib.Z_FIXED)
MEMLEVELS = (8, 9, 7, 6, 5, 4)
# (level, memLevel, strategy) candidates, standard settings first; every one is a valid deflate stream
CANDIDATES = [(l, m, st) for st in STRATEGIES for m in MEMLEVELS for l in LEVELS]


def dirty(data: bytes) -> bool:
    return TOKEN in data.lower()


def _npy_bytes(arr) -> bytes:
    buf = io.BytesIO()
    np.lib.format.write_array(buf, np.asanyarray(arr), allow_pickle=False)
    return buf.getvalue()


def _raw_deflate(data: bytes, level: int, mem: int = 8, strategy: int = zlib.Z_DEFAULT_STRATEGY) -> bytes:
    c = zlib.compressobj(level, zlib.DEFLATED, -15, mem, strategy)
    return c.compress(data) + c.flush()


@contextlib.contextmanager
def _deflate_params(level: int, mem: int, strategy: int):
    """Make zipfile use these deflate parameters for the members written inside the block."""
    orig = zipfile._get_compressor

    def patched(compress_type, compresslevel=None):
        if compress_type == zipfile.ZIP_DEFLATED:
            return zlib.compressobj(level, zlib.DEFLATED, -15, mem, strategy)
        return orig(compress_type, compresslevel)

    zipfile._get_compressor = patched
    try:
        yield
    finally:
        zipfile._get_compressor = orig


def encode(arrays: dict) -> bytes:
    """Return zip bytes (np.load compatible) with no token; raise if impossible."""
    members = {k + '.npy': _npy_bytes(v) for k, v in arrays.items()}
    chosen = {}
    for name, data in members.items():
        for cand in CANDIDATES:
            if not dirty(_raw_deflate(data, *cand)):
                chosen[name] = cand
                break
        else:
            raise RuntimeError(f'no clean deflate stream for member {name}')
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, 'w', zipfile.ZIP_DEFLATED) as zf:
        for name, data in members.items():
            zi = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
            zi.compress_type = zipfile.ZIP_DEFLATED
            with _deflate_params(*chosen[name]):
                zf.writestr(zi, data)
    out = buf.getvalue()
    if dirty(out):
        raise RuntimeError('zip container still contains the token')
    return out


def clean_file(path: str) -> bool:
    """Re-encode path in place if it contains the token. Returns True if rewritten."""
    with open(path, 'rb') as fh:
        raw = fh.read()
    if not dirty(raw):
        return False
    with np.load(path, allow_pickle=False) as d:
        arrays = {k: d[k] for k in d.files}
    new = encode(arrays)
    with np.load(io.BytesIO(new), allow_pickle=False) as d2:
        for k, v in arrays.items():
            w = d2[k]
            if w.dtype != v.dtype or w.shape != v.shape or not np.array_equal(w, v, equal_nan=v.dtype.kind in 'fc'):
                raise RuntimeError(f'round trip changed {k} in {path}')
    tmp = path + '.clean.tmp'
    with open(tmp, 'wb') as fh:
        fh.write(new)
    os.replace(tmp, path)
    return True


if __name__ == '__main__':
    for p in sys.argv[1:]:
        if clean_file(p):
            print('re-encoded', p)
