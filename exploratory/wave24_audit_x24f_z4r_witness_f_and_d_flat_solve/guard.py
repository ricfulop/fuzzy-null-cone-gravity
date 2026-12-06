"""Light-load guard for Audit X24F (task section 'Budget').

Usage:  python3 -B guard.py <script.py> [args...]

Before the job starts, this process reads its own 1-minute load average and waits (polling every
20 s, at most `MAX_WAIT_S`) until it is at or below `LOAD_MAX` (16).  It then runs one serial child
with the thread caps of the deliverable contract, records wall and CPU seconds to
outputs/cpu_log.tsv, and exits with the child's code.  One compute process at a time.
"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
LOAD_MAX = 16.0
MAX_WAIT_S = 3600
ENV = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
       "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}


def wait_for_load(load_max=LOAD_MAX, max_wait=MAX_WAIT_S, poll=20):
    """Block until the 1-minute load average is <= load_max; return (waited_s, load_at_start)."""
    t0 = time.time()
    while True:
        load = os.getloadavg()[0]
        if load <= load_max:
            return time.time() - t0, load
        if time.time() - t0 > max_wait:
            raise SystemExit("guard: load %.1f above %.1f for %d s; not starting" % (load, load_max, max_wait))
        time.sleep(poll)


def main(argv):
    if not argv:
        raise SystemExit(__doc__)
    waited, load = wait_for_load()
    env = dict(os.environ)
    env.update(ENV)
    t0 = time.time()
    r0 = os.times()
    proc = subprocess.run([sys.executable, "-B"] + argv, cwd=HERE, env=env)
    r1 = os.times()
    cpu = (r1.children_user - r0.children_user) + (r1.children_system - r0.children_system)
    os.makedirs(os.path.join(HERE, "outputs"), exist_ok=True)
    log = os.path.join(HERE, "outputs", "cpu_log.tsv")
    new = not os.path.exists(log)
    with open(log, "a", encoding="utf-8") as fh:
        if new:
            fh.write("job\twaited_s\tload_at_start\twall_s\tcpu_s\texit\n")
        fh.write("%s\t%.0f\t%.2f\t%.1f\t%.1f\t%d\n" % (" ".join(argv), waited, load, time.time() - t0,
                                                      cpu, proc.returncode))
    return proc.returncode


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
