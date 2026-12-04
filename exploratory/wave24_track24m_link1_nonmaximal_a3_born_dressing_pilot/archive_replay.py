"""Replay from a genuine git archive below a repository discovery ceiling."""
import io
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile

from meter import ROOT, wait_load


def archived_replay(revision="HEAD"):
    wait_load()
    slug = "exploratory/" + ROOT.name
    snapshot = subprocess.check_output(["git", "archive", revision, slug], cwd=ROOT.parent.parent)
    with tempfile.TemporaryDirectory(prefix="archive-", dir=ROOT) as scratch:
        with tarfile.open(fileobj=io.BytesIO(snapshot)) as bundle:
            bundle.extractall(scratch, filter="data")
        cwd = Path(scratch) / slug
        env = {key: value for key, value in os.environ.items() if not key.startswith("GIT_")}
        env.update(GIT_CEILING_DIRECTORIES=scratch, PYTHONDONTWRITEBYTECODE="1")
        wait_load()
        probe = subprocess.run(["git", "rev-parse", "--is-inside-work-tree"], capture_output=True, cwd=cwd, env=env)
        if probe.returncode == 0:
            raise RuntimeError("archive can discover a Git repository")
        wait_load()
        return subprocess.check_output([sys.executable, "-B", "replay_c5.py", "--mode", "archive"], cwd=cwd, env=env)


if __name__ == "__main__":
    sys.stdout.buffer.write(archived_replay(sys.argv[1] if len(sys.argv) > 1 else "HEAD"))
