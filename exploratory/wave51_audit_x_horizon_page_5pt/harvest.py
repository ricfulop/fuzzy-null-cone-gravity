"""Recover the Spark payload byte-for-byte and preserve its custody record."""
import argparse
import base64
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import zlib

HERE=Path(__file__).resolve().parent
RUNS={
    "22ee784b-2620-4c83-9add-fa1e89bc4914":(
        "014d0bc2-3f6f-4475-bb43-7fd80586f91d","4870cc3ae21af6b67ef95958dda7304ada24005f",
        "w51-xhorizon-5pt-spark-audit","_initial"),
    "2202bf98-13b0-482d-be82-148c578fdcda":(
        "17309062-70c6-4d51-870c-fcb47c502d91","c27cc607048797abe1dfbd672e9de3b353ae6384",
        "w51-xhorizon-5pt-converged-spark-audit",""),
}
SPARK_BASE="1f63a926e7cb3d70c21635b74ee96f8847aefbf9"


def decode(raw, repo):
    chunks={}
    records=[]
    admissions=[]
    for line in raw.splitlines():
        if line.startswith(b"W51_DATA "):
            _,index,part=line.split(b" ",2)
            index=int(index)
            if index in chunks:
                raise ValueError("Duplicate chunk")
            chunks[index]=part
        if line.startswith(b"W51_LEDGER "):
            records.append(json.loads(line.split(b" ",1)[1]))
        if line.startswith(b"W51_ADMITTED "):
            admissions.append(json.loads(line.split(b" ",1)[1]))
    ledger,=records
    admission,=admissions
    if any(ledger[k]!=v for k,v in admission.items()):
        raise ValueError("Admission disagrees with final resource record")
    if sorted(chunks)!=list(range(ledger["chunks"])):
        raise ValueError("Incomplete Spark payload")
    raw_payload=zlib.decompress(base64.b64decode(b"".join(chunks[i] for i in sorted(chunks)),validate=True))
    if ledger["sha256"]!=sha256(raw_payload).hexdigest() or ledger["bytes"]!=len(raw_payload):
        raise ValueError("Spark payload digest mismatch")
    experiment,snapshot,slug,_=RUNS[ledger["runId"]]
    src=len(subprocess.check_output(["git","archive","--format=tar.gz",snapshot],cwd=repo))
    parent=subprocess.check_output(["git","rev-parse",snapshot+"^"],cwd=repo,text=True).strip()
    if parent!=SPARK_BASE or src>=2_500_000:
        raise ValueError("Wrong Spark branch parent or oversize archive")
    if not (ledger["host"].split(".")[0]=="spark-0808" and ledger["arch"]=="aarch64"
            and (ledger["runId"],ledger["commit"],ledger["expId"])==(ledger["runId"],snapshot,slug)
            and ledger["mem_available_KiB"]>=4*1024**2
            and 0<ledger["rss_peak_KiB"]<=2_500_000_000//1024
            and 1<=ledger["workers"]<=3
            and ledger["openblas_num_threads"]==ledger["omp_num_threads"]==2
            and ledger["paid_usd"]==0):
        raise ValueError("Spark custody thresholds failed")
    ledger.update({"runner_exp_ref":ledger["expId"],"expId":experiment,"archive_gzip_bytes":src,
                   "raw_log_sha256":sha256(raw).hexdigest(),"raw_log_bytes":len(raw)})
    return raw_payload,ledger


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("log",type=Path)
    args=parser.parse_args()
    raw=args.log.read_bytes()
    payload,ledger=decode(raw,HERE.parents[1])
    results=HERE/"results"
    suffix=RUNS[ledger["runId"]][3]
    (results/f"spark_payload{suffix}.json").write_bytes(payload)
    (results/f"spark_ledger{suffix}.json").write_text(json.dumps(ledger,indent=2,sort_keys=True)+"\n")
    # Keep only transport and admission lines, plus the raw log digest. The
    # archived payload and per-chunk integrity are verified from these records.
    kept=[s for s in raw.splitlines() if s.startswith((b"W51_ADMITTED ",b"W51_LEDGER ",b"W51_DATA "))]
    (results/f"spark_transport{suffix}.txt").write_bytes(b"\n".join(kept)+b"\n")


if __name__=="__main__":
    main()
