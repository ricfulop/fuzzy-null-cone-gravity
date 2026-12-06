"""Reproduce every Audit X24F output, one guarded serial job at a time.

Usage: python3 -B reproduce.py <scratch_dir_for_the_24F_replay>
Each step runs through guard.py (1-minute load <= 16, two-thread caps, CPU logged).
"""
import subprocess
import sys

STEPS = [
    ["fixed_space.py"],
    ["fsystem.py"],
    ["probe_v1.py"],
    ["probe_v2.py"],
    ["lean_gen.py"],
    ["lean_run.py"],
    ["figures/plot_ranks.py"],
    ["replay_24f.py", None],
    ["handoff.py"],
    ["-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v"],
]


def main(scratch):
    for st in STEPS:
        args = [scratch if a is None else a for a in st]
        rc = subprocess.run([sys.executable, "-B", "guard.py"] + args).returncode
        print("step", " ".join(args), "exit", rc, flush=True)
        if rc != 0:
            return rc
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    sys.exit(main(sys.argv[1]))
