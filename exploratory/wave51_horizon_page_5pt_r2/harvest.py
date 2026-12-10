"""Recover an exact Spark payload from the committed runner's transport."""
import argparse
import base64
import gzip
import json
from pathlib import Path
import subprocess
import zlib

from verdict import digest, evaluate, parse

HERE = Path(__file__).resolve().parent


def write_json(path,value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False)+"\n")


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("log",type=Path)
    parser.add_argument("experiment")
    parser.add_argument("run")
    parser.add_argument("--out", type=Path, default=HERE/"results")
    args=parser.parse_args()
    raw=args.log.read_bytes()
    lines=[line for line in raw.splitlines() if line.startswith((b"R2_ADMITTED ",b"R2_DATA ",b"R2_LEDGER "))]
    transport=b"\n".join(lines)+b"\n"
    completion,=(line.split(b" ",1)[1] for line in lines if line.startswith(b"R2_LEDGER "))
    ledger=parse(completion)
    if ledger["runId"] != args.run:
        raise ValueError("Unexpected Spark run")
    encoded=sorted((int(i),v) for _,i,v in (line.split(b" ",2) for line in lines if line.startswith(b"R2_DATA ")))
    payload=zlib.decompress(base64.b64decode(b"".join(v for _,v in encoded),validate=True))
    snapshot=ledger["commit"]
    repo=subprocess.check_output(["git","rev-parse","--show-toplevel"],cwd=HERE,text=True).strip()
    archive=subprocess.check_output(["git","archive","--format=tar.gz",snapshot],cwd=repo)
    ledger.update({"expId":args.experiment,"raw_log_sha256":digest(raw),"raw_log_bytes":len(raw),
                   "transport_sha256":digest(transport),"archive_gzip_bytes":len(archive)})
    card=(HERE/"inputs/toe_parameter_card.json").read_bytes()
    decision=evaluate(payload,ledger,transport,card)
    print(json.dumps(decision,sort_keys=True))
    results=args.out
    results.mkdir(parents=True,exist_ok=True)
    (results/"spark_payload.json").write_bytes(payload)
    (results/"spark_transport.txt.gz").write_bytes(gzip.compress(transport,mtime=0))
    write_json(results/"spark_ledger.json",ledger)
    write_json(results/"verdict.json",decision)


if __name__=="__main__":
    main()
