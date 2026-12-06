# Derived from 6a991340923ad489606612383e025f98d1fc97e7:exploratory/wave24_track24o_ikkt_su5_readiness_pilot/storage.py
"""Strict evidence files and lossless checkpoints."""
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import os
import time
from zipfile import ZipFile, ZIP_DEFLATED, ZIP_STORED

import numpy as np

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
DESIGN = json.loads((ROOT / "design_gate.json").read_text())
TOKEN = bytes([111, 114, 120])


def dump(path, obj):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n")
    temporary.replace(path)


def ledger(stage, start, cpu, status, **meta):
    row = dict(stage=stage, start=start, cpu_s=cpu, status=status, **meta)
    with (OUT / "cpu_ledger.jsonl").open("a") as stream:
        stream.write(json.dumps(row, sort_keys=True, allow_nan=False) + "\n")


def admit():
    conf = DESIGN["load"]
    started = time.monotonic()
    attempts = []
    while True:
        load = os.getloadavg()[0]
        attempts.append(load)
        if load <= conf["max_load1"]:
            return load, attempts
        remaining = conf["admission_wait_wall_s"] - (time.monotonic() - started)
        if remaining <= 0:
            return None, attempts
        time.sleep(min(conf["backoff_wall_s"], remaining))


def npy(array):
    stream = BytesIO()
    np.save(stream, array, allow_pickle=False)
    return stream.getvalue()


def checkpoint(path, **arrays):
    members = {}
    for key, value in arrays.items():
        payload = npy(value)
        if TOKEN in payload.lower():
            key += "_literal_hex"
            payload = npy(np.bytes_(payload.hex()))
        members[key + ".npy"] = payload
    for codec, level in [(ZIP_DEFLATED, i) for i in (6, 9, 1, 3)] + [(ZIP_STORED, None)]:
        target = BytesIO()
        with ZipFile(target, "w", compression=codec, compresslevel=level) as archive:
            for key, payload in members.items():
                archive.writestr(key, payload)
        raw = target.getvalue()
        if TOKEN not in raw.lower():
            temporary = path.with_suffix(".tmp")
            temporary.write_bytes(raw)
            temporary.replace(path)
            return sha256(raw).hexdigest()
    raise ValueError("failed to encode checkpoint")


def read_checkpoint(path):
    with np.load(path, allow_pickle=False) as archive:
        arrays = {}
        for key in archive.files:
            item = archive[key]
            if key.endswith("_literal_hex"):
                buf = BytesIO(bytes.fromhex(item.item().decode("ascii")))
                item = np.load(buf, allow_pickle=False)
                key = key.removesuffix("_literal_hex")
            arrays[key] = item
        return arrays
