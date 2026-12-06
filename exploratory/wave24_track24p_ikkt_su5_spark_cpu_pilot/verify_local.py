"""Meter local verification and record strict process-tree CPU accounting."""
import argparse
import json
import os
import platform
import resource
import subprocess
import time

from storage import OUT, ROOT


def run(name, argv):
    def child():
        usage = resource.getrusage(resource.RUSAGE_CHILDREN)
        return usage.ru_utime + usage.ru_stime

    base = child()
    then = time.monotonic()
    result = subprocess.run(argv, cwd=ROOT, capture_output=True, text=True)
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    rss = usage.ru_maxrss * (1024 if platform.system() == "Linux" else 1) / 1e6
    ledger = OUT / "cpu_ledger.jsonl"
    row = dict(stage="analysis", status="complete" if result.returncode == 0 else "error",
               host=platform.node(), arch=platform.machine(), threads=1, paid_usd=0,
               load1=os.getloadavg()[0], mem_avail_gb=None, exp_run_id=None,
               wall_s=time.monotonic()-then, core_s=child()-base, peak_rss_mb=rss,
               job=name)
    with ledger.open("a") as stream:
        stream.write(json.dumps(row, allow_nan=False, sort_keys=True) + "\n")
    (OUT / f"{name}.log").write_text(result.stdout + result.stderr)
    print(result.stdout, result.stderr, sep="", end="")
    return result.returncode


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("name")
    parser.add_argument("argv", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    raise SystemExit(run(args.name, args.argv))
