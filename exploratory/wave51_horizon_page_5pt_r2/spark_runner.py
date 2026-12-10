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
LIMIT_KIB = 2_399_000_000 // 1024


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
    from decimal import Decimal as D
    import horizon
    import contacts
    import partial_waves
    import regge
    from scale import scale
    from scattering import double_soft, random_checks, relative
    from singularities import massive_soft, thresholds

    seed=json.loads((HERE/"design_gate.json").read_text())["seed"]
    event("horizon",step=0,of=1)
    scales=scale()
    h=horizon.run(scales)
    event("horizon",step=1,of=1,m={"dense_max":max(x["max_error"] for x in h["dense"])})
    event("five_point",step=0,of=1)
    tree=random_checks(seed)
    tree_errors=[v for row in tree["single_soft"] for k,v in row.items() if k in ("s0_rel","s1_rel")]
    coll=[row["relative"] for row in tree["collinear"] if row["eps"]=="1/1000000000000000"]
    c=contacts.run(seed)
    double=double_soft(seed)
    double_errors=[relative(D(row["hierarchies"][-1]["commutator"]),D(row["bms_target"]))
                   if row["opposite"] else float(abs(D(row["hierarchies"][-1]["commutator"])))
                   for row in double]
    event("five_point",step=1,of=1,m={"contact_soft_max":max(c["soft_residuals"])})
    event("residues",step=0,of=1)
    elastic,coupled,contours=partial_waves.run()
    fixed=thresholds(seed)
    massive=massive_soft(seed)
    event("residues",step=1,of=1,m={"coupled_min":min(min(x["minima"]) for x in coupled)})
    event("regge",step=0,of=1)
    reference=regge.run()
    event("regge",step=1,of=1,m={"benchmark_alpha":reference["rows"][-1]["alpha"]})
    scattering={"tree_soft":tree_errors,"collinear":coll,"double_soft":double_errors,
                "contour":[max(x["relative"] for x in row) for row in contours],
                "elastic":elastic,"coupled":coupled,"contacts":c,
                "regge":{"method":"unresolved","rows":[]},"central_production_benchmark":reference,
                "tree_kinematics":tree,"double_soft_detail":double,"contour_detail":contours,
                "fixed_tension_five_point":fixed,"massive_soft":massive}
    result={"horizon":h,"scattering":scattering,"scale":scales}
    (HERE/"spark_payload.tmp").write_text(json.dumps(result,sort_keys=True,indent=2,allow_nan=False)+"\n")


def supervise():
    prefix = "".join(map(chr,(79,82,88))) + "_"
    event("admission",step=0,of=1)
    available=resources()
    if any(os.environ.get(k)!="2" for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS")):
        raise RuntimeError("Missing BLAS thread limits")
    begin=time.monotonic()
    meta={"host":socket.gethostname().split(".")[0],"arch":platform.machine(),"mem_available_KiB":available,
          "runId":os.environ[prefix+"RUN_ID"],"runner_exp_ref":os.environ[prefix+"EXPERIMENT"],
          "commit":os.environ[prefix+"COMMIT"],"workers":1,"paid_usd":0,
          "openblas_num_threads":int(os.environ["OPENBLAS_NUM_THREADS"]),
          "omp_num_threads":int(os.environ["OMP_NUM_THREADS"])}
    print("R2_ADMITTED " + json.dumps(meta),flush=True)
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
        print(f"R2_DATA {ix} {chunk}")
    meta.update({"rss_peak_KiB":peak,"wall_s":time.monotonic()-begin,
                 "chunks":len(chunks),"bytes":len(payload),"sha256":sha256(payload).hexdigest()})
    print("R2_LEDGER " + json.dumps(meta))
    event("export",step=1,of=1)


if __name__=="__main__":
    if "--worker" in sys.argv:
        sys.path.insert(0,str(HERE))
        worker()
    else:
        supervise()
