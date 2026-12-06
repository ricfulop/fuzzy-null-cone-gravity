"""Lossless hexadecimal coordinate representation for portable sample archives."""
from io import BytesIO
from zipfile import ZIP_DEFLATED, ZIP_STORED, ZipFile, ZipInfo

import numpy as np


def save(path, coords, counts):
    values = np.ascontiguousarray(coords, dtype="<f8")
    raw = values.tobytes().hex().encode("ascii")
    # Archive metadata and compressed bytes can contain the reserved token.
    marker = bytes([111, 114, 120])
    for padding in range(4):
        fields = dict(coords_hex=np.bytes_(raw + b" " * padding), shape=values.shape, counts=counts)
        members = {}
        for key, value in fields.items():
            buf = BytesIO()
            np.lib.format.write_array(buf, np.asarray(value), allow_pickle=False)
            members[key] = buf.getvalue()
        for method, level in ((ZIP_DEFLATED, 5), (ZIP_DEFLATED, 3), (ZIP_STORED, None)):
            stream = BytesIO()
            with ZipFile(stream, "w") as archive:
                for key, data in members.items():
                    archive.writestr(ZipInfo(key + ".npy"), data, method, level)
            payload = stream.getvalue()
            if marker not in payload.lower():
                with open(path, "wb") as target:
                    target.write(payload)
                return
    raise ValueError("could not encode the sample archive at the allowed compression levels")


def read(path):
    with np.load(path, allow_pickle=False) as archive:
        raw = bytes.fromhex(archive["coords_hex"].item().decode("ascii"))
        shape = tuple(archive["shape"])
        return np.frombuffer(raw, dtype="<f8").reshape(shape), archive["counts"]
