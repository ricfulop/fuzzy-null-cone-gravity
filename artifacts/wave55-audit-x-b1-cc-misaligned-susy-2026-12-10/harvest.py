"""Decode Spark stdout, verify all chunk and packet digests, and retain results."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from zlib import decompressobj

HERE=Path(__file__).resolve().parent
STAGES={"spectrum","expansion"}


def decode(text, snapshot, supplemental=False):
    stages = STAGES | ({"supplement"} if supplemental else set())
    chunks={s:{} for s in stages}
    ledger=None
    for line in text.splitlines():
        if line.startswith("W55_DATA "):
            _,stage,index,digest,fragment=line.split()
            i=int(index)
            if i in chunks[stage] or sha256(fragment.encode()).hexdigest()!=digest:
                raise ValueError("Spark chunk custody failure")
            chunks[stage][i]=fragment
        if line.startswith("W55_LEDGER "):
            if ledger is not None:
                raise ValueError("duplicate Spark ledger")
            ledger=json.loads(line.split(" ",1)[1])
    if ledger is None or set(ledger["packets"])!=stages:
        raise ValueError("Spark result is incomplete")
    if not (ledger["commit"]==snapshot["commit"] and ledger["paid_usd"]==0
            and ledger["arch"]=="aarch64" and ledger["host"]=="spark-0808"
            and 1<=ledger["workers"]<=3 and ledger["mem_available_kib"]>=4194304
            and 0<ledger["rss_peak_bytes"]<=2500000000
            and ledger["threads"]=={"OPENBLAS_NUM_THREADS":2,"OMP_NUM_THREADS":2}
            and snapshot["archive_gzip_bytes"]<2500000):
        raise ValueError("Spark admission mismatch")
    outputs={}
    for stage in sorted(stages):
        packet=ledger["packets"][stage]
        parts=chunks[stage]
        if sorted(parts)!=list(range(packet["chunks"])):
            raise ValueError(f"Spark coverage mismatch for {stage}")
        stream=decompressobj()
        raw=stream.decompress(bytes.fromhex("".join(parts[i] for i in sorted(parts))),4_000_000)
        if not stream.eof or stream.unused_data or len(raw)!=packet["bytes"] or sha256(raw).hexdigest()!=packet["sha256"]:
            raise ValueError(f"Spark packet mismatch for {stage}")
        outputs[stage]=json.loads(raw)
    return dict(snapshot=snapshot,ledger=ledger,payload=outputs)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("log",type=Path)
    parser.add_argument("--supplement",action="store_true")
    args=parser.parse_args()
    raw=args.log.read_text()
    lines=[l for l in raw.splitlines() if l.startswith(("W55_DATA ","W55_LEDGER "))]
    text="\n".join(lines)+"\n"
    dest=HERE/"results"
    suffix = "_supplement" if args.supplement else ""
    obj=decode(text,json.loads((dest/f"snapshot{suffix}.json").read_text()),args.supplement)
    (dest/f"spark_transport{suffix}.txt").write_text(text)
    (dest/f"spark_results{suffix}.json").write_text(json.dumps(obj,indent=2,sort_keys=True)+"\n")
    print(json.dumps(obj["ledger"],indent=2))
