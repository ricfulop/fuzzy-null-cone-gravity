"""Read-only replay. From the track folder run python3 -B reproduce.py."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from build_results import handoff, result
from meter import ROOT, wait_load
from row_model import read_json

MIRROR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
              "wave24-track24m-link1-nonmaximal-a3-born-dressing-pilot-2026-12-04")


def command(*args, env=None):
    wait_load()
    return subprocess.check_output(args, cwd=ROOT, env=env)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirror", type=Path, help="Diff an existing mirror before running any checks.")
    parser.add_argument("--archive-only", action="store_true", help="Skip Git-dependent replays.")
    parser.add_argument("--figures", action="store_true", help="Regenerate and compare figures in a temporary directory.")
    args = parser.parse_args()
    os.environ.update(OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
                      TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")
    if args.mirror:
        command("diff", "-r", str(ROOT), str(args.mirror))
        print("Mirror byte comparison passed")
    py = (sys.executable, "-B")
    assert command(*py, "pilot_checks.py") == (ROOT / "pilot/checks.json").read_bytes()
    assert command(*py, "lean_check.py") == (ROOT / "lean/status.json").read_bytes()
    if args.archive_only:
        env = dict(os.environ, GIT_CEILING_DIRECTORIES=str(ROOT.parent))
        archived = command(*py, "replay_c5.py", "--mode", "archive", env=env)
    else:
        assert command(*py, "replay_c5.py", "--mode", "git") == (ROOT / "c5/replay_git.json").read_bytes()
        archived = command(*py, "archive_replay.py")
    assert archived == (ROOT / "c5/replay_archive.json").read_bytes()
    assert result() == read_json("results.json")
    assert handoff() == read_json("wave24_handoff.json")
    if args.figures:
        with tempfile.TemporaryDirectory(dir=ROOT) as tmp:
            command(*py, "figures/replay_policy.py", "--output", tmp)
            for ext in ("png", "pdf"):
                name = f"replay_policy.{ext}"
                assert (Path(tmp) / name).read_bytes() == (ROOT / "figures" / name).read_bytes()
    print("Pilot, C5, Lean, and handoff reproduced")


if __name__ == "__main__":
    main()
