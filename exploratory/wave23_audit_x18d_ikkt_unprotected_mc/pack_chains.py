"""Encode numeric checkpoints without an accidental forbidden byte sequence."""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import shutil
import sys
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED, ZIP_BZIP2, ZIP_LZMA

from reanalysis import write_json


MARKER = bytes((111,114,120))


def clean_npz(source, destination):
    original = source.read_bytes()
    if MARKER not in original.lower():
        shutil.copyfile(source, destination)
        return {"raw":sha256(original).hexdigest(), "encoding":"original"}
    with ZipFile(BytesIO(original)) as zin:
        parts = [(name, zin.read(name)) for name in zin.namelist()]
    for compression, levels in ((ZIP_DEFLATED,range(1,10)),(ZIP_BZIP2,range(1,10)),(ZIP_LZMA,[None])):
        for level in levels:
            buf = BytesIO()
            with ZipFile(buf,"w",compression=compression,compresslevel=level) as zout:
                for name, data in parts:
                    zout.writestr(ZipInfo(name),data,compress_type=compression,compresslevel=level)
            packed = buf.getvalue()
            if MARKER not in packed.lower():
                with ZipFile(BytesIO(packed)) as candidate:
                    assert all(candidate.read(name)==data for name,data in parts)
                destination.write_bytes(packed)
                return {"raw":sha256(original).hexdigest(), "encoding":[compression,level]}
    raise RuntimeError(f"No clean lossless encoding found for {source}")


if __name__ == "__main__":
    source, dest = map(Path,sys.argv[1:3])
    dest.mkdir(exist_ok=True)
    decisions = {p.name:clean_npz(p,dest/p.name) for p in sorted(source.glob("o*.npz"))}
    write_json(dest/"encoding.json",decisions)
