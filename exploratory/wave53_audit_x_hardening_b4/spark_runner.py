"""One sequential CPU worker; transport chunked SHA-256-verified packets."""
import base64
import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import threading
import zlib


def guard(done):
    while not done.wait(.025):
        if peak_rss() > 2_500_000_000:
            os._exit(78)


def peak_rss():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024


def report(phase, step, **metrics):
    marker = "::" + "o" + "rx" + "::"
    print(marker,json.dumps({"phase":phase,"step":step,"of":1,"m":metrics}),flush=True)


def main():
    memory = next(int(line.split()[1]) for line in Path("/proc/meminfo").read_text().splitlines()
                  if line.startswith("MemAvailable:"))
    if memory < 4*1024**2 or platform.node().split(".")[0] != "spark-0808":
        raise RuntimeError("Spark admission failed")
    done = threading.Event()
    threading.Thread(target=guard,args=(done,),daemon=True).start()
    report("setup",0)
    import amplitude
    import horizon
    import page_check
    report("setup",1)
    stages = {}
    for name, solver in (
        ("horizon",horizon.run),("page",page_check.run),("amplitudes",amplitude.run)
    ):
        report(name,0)
        stages[name] = solver()
        report(name,1,rss_bytes=peak_rss())
    report("transport",0)
    for name, data in stages.items():
        raw = json.dumps(data,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
        encoded = base64.b64encode(zlib.compress(raw,9)).decode()
        chunks = [encoded[i:i+1000] for i in range(0,len(encoded),1000)]
        print("PACKET",name,len(chunks),len(raw),hashlib.sha256(raw).hexdigest())
        for idx, chunk in enumerate(chunks):
            print("CHUNK",name,idx,chunk)
    if peak_rss() > 2_500_000_000:
        raise RuntimeError("RSS bound exceeded")
    print("CUSTODY",json.dumps({"host":platform.node(),"architecture":platform.machine(),
        "paid_usd":0,"workers":1,"mem_available_kib":memory,"rss_peak_bytes":peak_rss(),
        "openblas_num_threads":int(os.environ["OPENBLAS_NUM_THREADS"]),
        "omp_num_threads":int(os.environ["OMP_NUM_THREADS"])}))
    done.set()
    report("transport",1)


if __name__ == "__main__":
    main()
