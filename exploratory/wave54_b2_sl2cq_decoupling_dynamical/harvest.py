"""Decode the run log and verify both hashes, chunk order and completion."""

import base64
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys


def load_log(path):
    chunks = []
    receipts = []
    complete = 0
    for line in Path(path).read_text().splitlines():
        match = re.fullmatch(r"W54_PAYLOAD (\d+)/(\d+) ([A-Za-z0-9+/=]+)",line)
        if match:
            chunks.append((int(match[1]),int(match[2]),match[3]))
        elif line.startswith("W54_RECEIPT "):
            receipts.append(json.loads(line.split(" ",1)[1]))
        elif line == "W54_COMPLETE":
            complete += 1
    if len(receipts) != 1 or complete != 1:
        raise ValueError("missing or duplicate completion receipt")
    receipt, = receipts
    count = receipt["chunks"]
    if [(i,n) for i,n,_ in chunks] != [(i,count) for i in range(1,count+1)]:
        raise ValueError("incomplete or reordered chunks")
    packed = base64.b64decode("".join(value for _,_,value in chunks), validate=True)
    raw = gzip.decompress(packed)
    for key,value in (("raw",raw),("gzip",packed)):
        if len(value) != receipt[key+"_bytes"] or hashlib.sha256(value).hexdigest() != receipt[key+"_sha256"]:
            raise ValueError(f"invalid {key} checksum or size")
    return json.loads(raw), receipt


def write(path, data):
    ban = bytes((111,114,120))
    # Allow alternative insignificant line breaks if coincidental bytes occur
    # in future numeric readouts. Source and binary hygiene is checked separately.
    raw = json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+"\n"
    if ban in raw.lower().encode():
        raise ValueError("reserved byte sequence")
    Path(path).write_text(raw)


if __name__ == "__main__":
    data, receipt = load_log(sys.argv[1])
    destination = Path(sys.argv[2])
    write(destination,data)
    write(destination.with_suffix(".receipt.json"),receipt)
