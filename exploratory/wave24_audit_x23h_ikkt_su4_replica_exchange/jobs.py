"""Run local audit jobs with the brief's load, process and chunk limits."""
import os
import resource
import sys
import time

for name, value in {
    "OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
    "TORCH_NUM_THREADS": "4", "VECLIB_MAXIMUM_THREADS": "2",
    "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1",
}.items():
    os.environ[name] = value
sys.dont_write_bytecode = True


def wait_for_load():
    while os.getloadavg()[0] > 16:
        print(f"Load {os.getloadavg()[0]:.2f}; backing off", flush=True)
        time.sleep(20)
    return os.getloadavg()[0]


if __name__ == "__main__":
    import fcntl
    from pathlib import Path
    import subprocess

    with Path(__file__).with_name(".compute.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        load = wait_for_load()
        resource.setrlimit(resource.RLIMIT_CPU, (1600, 1750))
        print(f"Start load {load:.2f}: {' '.join(sys.argv[1:])}", flush=True)
        result = subprocess.run(sys.argv[1:])
        cpu = resource.getrusage(resource.RUSAGE_CHILDREN)
        print(f"Exit {result.returncode}; CPU {cpu.ru_utime + cpu.ru_stime:.3f} s", flush=True)
        raise SystemExit(result.returncode)
