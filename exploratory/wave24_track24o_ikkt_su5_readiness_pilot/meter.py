"""Serial process accounting for analysis, verification, and debugging."""
import os
import resource
import subprocess
import sys
import time

from storage import ledger, ROOT


def cpu(resource_group):
    r = resource.getrusage(resource_group)
    return r.ru_utime + r.ru_stime


def main():
    script, args = sys.argv[1], sys.argv[2:]
    status = "error"
    load = os.getloadavg()[0]
    children = cpu(resource.RUSAGE_CHILDREN)
    path = ROOT / "results" / (script.replace(".", "_") + ".log")
    proc = None
    try:
        proc = subprocess.run(args, cwd=ROOT, check=False, text=True, capture_output=True)
        path.write_text(proc.stdout + proc.stderr)
        print(proc.stdout, proc.stderr, sep="", end="")
        status = "complete" if proc.returncode == 0 else "error"
    finally:
        spent = cpu(resource.RUSAGE_CHILDREN) - children + time.process_time()
        ledger("analysis", None, spent, status, job=script, load1=load)
    return proc.returncode


if __name__ == "__main__":
    sys.exit(main())
