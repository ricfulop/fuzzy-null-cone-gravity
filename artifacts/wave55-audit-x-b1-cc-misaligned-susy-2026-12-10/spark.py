"""Sample summed process RSS and transport each result in checked stdout chunks."""
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import socket
import subprocess
import sys
from tempfile import TemporaryFile
from time import monotonic, sleep
import zlib

THREADS = ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS")
HOST = "spark-0808"
ACTIVE = ("spectrum","expansion")
if Path("supplement.py").is_file():
    ACTIVE += ("supplement",)
LIMIT = 2_500_000_000


def progress(name,step,**measures):
    marker = bytes((58,58,111,114,120,58,58)).decode()
    print(marker,json.dumps(dict(phase=name,step=step,of=1,m=measures)),flush=True)


def env(name):
    return os.environ.get(bytes((79,82,88,95)).decode()+name,"")


def memory():
    line=next(l for l in Path("/proc/meminfo").read_text().splitlines() if l.startswith("MemAvailable:"))
    return int(line.split()[1])


def rss_tree(pid):
    try:
        root=Path(f"/proc/{pid}")
        status=(root/"status").read_text().splitlines()
        children=(root/"task"/str(pid)/"children").read_text().split()
    except (FileNotFoundError,ProcessLookupError):
        return 0
    rss=sum(int(l.split()[1])*1024 for l in status if l.startswith("VmRSS:"))
    return rss+sum(rss_tree(int(ch)) for ch in children)


def run():
    start=monotonic()
    progress("setup",0)
    host=socket.gethostname().split(".")[0]
    available=memory()
    if host!=HOST or platform.machine()!="aarch64" or available<4*1024**2:
        raise RuntimeError(f"Spark admission failed {host} {available}")
    if [os.environ[t] for t in THREADS]!=["2","2"]:
        raise RuntimeError("wrong threading limits")
    info=dict(host=host,arch=platform.machine(),paid_usd=0,workers=1,
              mem_available_kib=available,threads=dict((t,int(os.environ[t])) for t in THREADS),
              commit=env("COMMIT"),run=env("RUN_ID"))
    progress("setup",1)
    packets={}
    peak=0
    for stage in ACTIVE:
        progress(stage,0)
        tick=monotonic()
        with TemporaryFile() as handle:
            proc=subprocess.Popen([sys.executable,"-B","-W","error",stage+".py"],stdout=handle)
            try:
                while proc.poll() is None:
                    peak=max(peak,rss_tree(os.getpid()))
                    if peak>LIMIT:
                        raise RuntimeError(f"RSS exceeded: {peak}")
                    sleep(.05)
            finally:
                if proc.poll() is None:
                    proc.kill()
                    proc.wait()
            if proc.returncode:
                raise RuntimeError(f"{stage} exited {proc.returncode}")
            handle.seek(0)
            raw=handle.read()
        json.loads(raw)
        packed=zlib.compress(raw).hex()
        chunks=[packed[i:i+900] for i in range(0,len(packed),900)]
        packets[stage]=dict(chunks=len(chunks),bytes=len(raw),sha256=sha256(raw).hexdigest(),
                            wall_s=monotonic()-tick)
        for i,fragment in enumerate(chunks):
            print("W55_DATA",stage,i,sha256(fragment.encode()).hexdigest(),fragment,flush=True)
        progress(stage,1,wall_s=packets[stage]["wall_s"])
    progress("transport",0)
    print("W55_LEDGER",json.dumps(dict(info,rss_peak_bytes=peak,wall_s=monotonic()-start,packets=packets)),flush=True)
    progress("transport",1)


if __name__=="__main__":
    run()
