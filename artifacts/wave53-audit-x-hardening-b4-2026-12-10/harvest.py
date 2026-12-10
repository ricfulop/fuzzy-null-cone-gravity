"""Verify Spark stdout chunk order, lengths and SHA-256 before reading results."""
import argparse
from base64 import b64decode
from hashlib import sha256
import json
from pathlib import Path
from zlib import decompress

from audit_target import save

RUNS = {
    "core":{
        "experiment_id":"76f218ea-f7f6-4cc5-b84d-44dfdbf93cc3",
        "run_id":"b16f2cdf-3441-4ea1-a8fe-90ddccb9fa49",
        "commit":"00bf9162b45e81c4c4cb55fcbe96fb9c8fced6df",
        "archive_gzip_bytes":22761,
        "archive_sha256":"4287824e6f774fade655f51e267157c5cb22f971ed3eebc59d548e27a6d10565",
        "packets":["horizon","page","amplitudes"]
    },
    "supplement":{
        "experiment_id":"acef7af1-a758-46f2-b6a6-df0517e9698d",
        "run_id":"be6a1cd0-b143-4022-8425-32d0c8379808",
        "commit":"bd5220dfbfc450bcbb8d310145e53be70fe0f0e1",
        "archive_gzip_bytes":23350,
        "archive_sha256":"19cdec363964b5103e6aeffbebb62c64b05240292c779528e87e678000f8446b",
        "packets":["components_and_limits","regge"]
    }
}


def validate(raw_log, kind):
    metadata = RUNS[kind]
    headers, chunks = {}, {}
    custody = None
    transport = []
    for line in raw_log.splitlines():
        if line.startswith(b"PACKET "):
            _, key, count, length, digest = line.decode().split()
            assert key not in headers
            headers[key] = {"chunks":int(count),"bytes":int(length),"sha256":digest}
            chunks[key] = []
        elif line.startswith(b"CHUNK "):
            _,key,num,blob = line.decode().split()
            assert int(num)==len(chunks[key])
            chunks[key].append(blob)
        elif line.startswith(b"CUSTODY "):
            assert custody is None
            custody = json.loads(line.split(b" ",1)[1])
        else:
            continue
        transport.append(line)
    assert list(headers)==metadata["packets"] and custody is not None
    assert custody["host"].split(".")[0]=="spark-0808" and custody["architecture"]=="aarch64"
    assert custody["mem_available_kib"]>=4*1024**2
    assert 0<custody["rss_peak_bytes"]<=2_500_000_000 and 1<=custody["workers"]<=3
    assert custody["openblas_num_threads"]==custody["omp_num_threads"]==2
    assert custody["paid_usd"]==0 and metadata["archive_gzip_bytes"]<2_500_000
    data = {}
    for key,packet in headers.items():
        raw = decompress(b64decode("".join(chunks[key]),validate=True))
        assert len(chunks[key])==packet["chunks"] and len(raw)==packet["bytes"]
        assert sha256(raw).hexdigest()==packet["sha256"]
        data[key] = json.loads(raw)
    saved_transport = b"\n".join(transport)+b"\n"
    return {"identity":metadata,"custody":custody,"headers":headers,
            "transport_sha256":sha256(saved_transport).hexdigest(),
            "transport":saved_transport.decode(),"data":data}


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kind",choices=list(RUNS))
    parser.add_argument("log",type=Path)
    args = parser.parse_args()
    save("spark_"+args.kind,validate(args.log.read_bytes(),args.kind))
