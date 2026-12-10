"""Admit one Spark worker, enforce summed RSS and transport the exact output."""
import base64
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import socket
import subprocess
import sys
import time
import zlib

HERE = Path(__file__).resolve().parent
LIMIT_KIB = 2_500_000_000 // 1024


def event(phase, **kwargs):
    print("::" + chr(111)+chr(114)+chr(120) + ":: " + json.dumps({"phase":phase,**kwargs}),flush=True)


def resources():
    available = int(next(r.split()[1] for r in Path("/proc/meminfo").read_text().splitlines()
                         if r.startswith("MemAvailable:")))
    if available < 4*1024**2 or socket.gethostname().split(".")[0] != "spark-0808":
        raise RuntimeError(f"Spark admission failed: {available} KiB on {socket.gethostname()}")
    return available


def tree_rss(pid):
    paths=[pid]
    total=0
    for p in paths:
        proc=Path(f"/proc/{p}")
        try:
            paths.extend(map(int,(proc/"task"/str(p)/"children").read_text().split()))
            status=(proc/"status").read_text()
        except (FileNotFoundError, ProcessLookupError):
            continue
        total += sum(int(line.split()[1]) for line in status.splitlines() if line.startswith("VmRSS:"))
    return total


def worker():
    from regge import scan
    from scattering import double_soft, random_checks
    from singularities import thresholds
    seed=json.loads((HERE/"design_gate.json").read_text())["seed"]
    result={}
    for phase,fn in (("five_point",lambda:random_checks(seed)),("double_soft",lambda:double_soft(seed)),
                     ("thresholds",lambda:thresholds(seed)),("regge",scan)):
        event(phase,step=0,of=1)
        result[phase]=fn()
        metric = {}
        if phase=="five_point":
            metric["s0_max"]=max(x["s0_rel"] for x in result[phase]["single_soft"])
        if phase=="regge":
            metric["proxy_max"]=max(v[1] for row in result[phase] for v in row["tree_proxy_slopes"].values())
        event(phase,step=1,of=1,**({"m":metric} if metric else {}))
    (HERE/"spark_payload.tmp").write_text(json.dumps(result,sort_keys=True,indent=2,allow_nan=False)+"\n")


def supervise():
    prefix = "".join(map(chr,(79,82,88))) + "_"
    event("admission",step=0,of=1)
    available=resources()
    if any(os.environ.get(k)!="2" for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS")):
        raise RuntimeError("Missing BLAS thread limits")
    begin=time.monotonic()
    meta={"host":socket.gethostname(),"arch":platform.machine(),"mem_available_KiB":available,
          "runId":os.environ[prefix+"RUN_ID"],"expId":os.environ[prefix+"EXPERIMENT"],
          "commit":os.environ[prefix+"COMMIT"],"workers":1,"paid_usd":0,
          "openblas_num_threads":int(os.environ["OPENBLAS_NUM_THREADS"]),
          "omp_num_threads":int(os.environ["OMP_NUM_THREADS"])}
    print("W51_ADMITTED " + json.dumps(meta),flush=True)
    event("admission",step=1,of=1)
    proc=subprocess.Popen([sys.executable,"-I","-B","-W","error",__file__,"--worker"])
    peak=0
    while proc.poll() is None:
        peak=max(peak,tree_rss(os.getpid()))
        if peak > LIMIT_KIB:
            proc.kill()
            proc.wait()
            raise RuntimeError(f"Summed RSS exceeded: {peak} KiB")
        try:
            proc.wait(timeout=0.1)
        except subprocess.TimeoutExpired:
            continue
    if proc.returncode != 0:
        raise RuntimeError(f"Worker exit {proc.returncode}")
    event("export",step=0,of=1)
    tmp=HERE/"spark_payload.tmp"
    payload=tmp.read_bytes()
    tmp.unlink()
    enc=base64.b64encode(zlib.compress(payload,9)).decode("ascii")
    chunks=[enc[i:i+2048] for i in range(0,len(enc),2048)]
    for ix,chunk in enumerate(chunks):
        print(f"W51_DATA {ix} {chunk}")
    meta.update({"rss_peak_KiB":peak,"wall_s":time.monotonic()-begin,
                 "chunks":len(chunks),"bytes":len(payload),"sha256":sha256(payload).hexdigest()})
    print("W51_LEDGER " + json.dumps(meta))
    event("export",step=1,of=1)


if __name__=="__main__":
    if "--worker" in sys.argv:
        sys.path.insert(0,str(HERE))
        worker()
    else:
        supervise()
