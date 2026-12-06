"""Reproduce Track 24J from this folder (run with ./py.sh reproduce.py [--full]).

Default (--verify, about one CPU-minute): check the pinned inputs and gate files, rebuild results.json and
wave24_handoff.json from the stored measurements, redraw the figures, recompile the Lean file, run pytest.
--full additionally reruns every measurement first, one process at a time under the in-process load guard:
G0 enclosure (about 260 s), G1/G2 transcription, G3 replay (about 470 s), G4, C5 v2.1 replay.
"""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FULL = [
    ["h10/h10_enclosure.py"],
    ["pilot/transcription.py"],
    ["pilot/replay_g3.py", "P1", "P2", "P3", "P4", "widths", "n8"],
    ["pilot/g4_bounds.py"],
    ["c5_replay_v21.py"],
]
VERIFY = [
    ["-c", "import common24j as c; c.verified_inputs(); print('inputs ok')"],
    ["lean_check.py"],
    ["results_build.py"],
    ["figures.py"],
    ["-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v", "test_wave24j.py"],
]


def main():
    steps = (FULL if "--full" in sys.argv else []) + VERIFY
    for step in steps:
        print("==>", " ".join(step), flush=True)
        code = subprocess.run([sys.executable, "-B", *step], cwd=HERE, check=False).returncode
        if code != 0:
            sys.exit(f"step failed with exit {code}: {' '.join(step)}")


if __name__ == "__main__":
    main()
