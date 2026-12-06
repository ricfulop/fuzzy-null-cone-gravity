"""Guard lightweight local verification before importing numerical libraries."""
import os
import resource
import signal
import sys

if __name__ == "__main__":
    load = os.getloadavg()[0]
    print(f"Starting 1-minute load: {load:.2f}", flush=True)
    if load > 16:
        sys.exit(75)
    resource.setrlimit(resource.RLIMIT_CPU, (850, 900))
    signal.alarm(850)
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "2"
    os.environ.update(TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")
    os.execvpe(sys.argv[1], sys.argv[1:], os.environ)
