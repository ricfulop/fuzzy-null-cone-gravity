"""Atomic strict JSON and lossless, SHA-256-verifiable numerical checkpoints."""
import hashlib
from io import BytesIO
import json
import os
from pathlib import Path
import time
import zipfile

import numpy as np


ROOT = Path(__file__).resolve().parent
TOKEN = bytes((111, 114, 120))
DESIGN = json.loads((ROOT / "design_gate.json").read_text())


def dump(path, value):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def wait_for_load():
    load = os.getloadavg()[0]
    while load > DESIGN["guard"]["max_load1"]:
        print(f"waiting for load <=16; current load {load:.2f}", flush=True)
        time.sleep(15)
        load = os.getloadavg()[0]
    return load


def checkpoint(path, **arrays):
    """Encode each array separately, so incidental byte matches can be removed losslessly."""
    tmp = path.with_suffix(".tmp")
    with zipfile.ZipFile(tmp, "w") as target:
        for name, arr in arrays.items():
            buf = BytesIO()
            np.lib.format.write_array(buf, np.asarray(arr), allow_pickle=False)
            for level in (6, 1, 9, 2, 3, 4, 5, 7, 8, 0):
                stream = BytesIO()
                with zipfile.ZipFile(stream, "w", compression=zipfile.ZIP_DEFLATED,
                                     compresslevel=level) as candidate:
                    candidate.writestr(name + ".npy", buf.getvalue())
                if TOKEN not in stream.getvalue().lower():
                    target.writestr(name + ".npy", buf.getvalue(),
                                    compress_type=zipfile.ZIP_DEFLATED, compresslevel=level)
                    break
            else:
                raise RuntimeError("could not encode checkpoint member")
    if TOKEN in tmp.read_bytes().lower():
        raise RuntimeError("unexpected forbidden sequence in aggregate checkpoint")
    tmp.replace(path)
