"""Exercise target custody in disposable history, with the audited stack."""
from pathlib import Path
import os
import subprocess
import sys
from tempfile import TemporaryDirectory

REPO = Path(__file__).resolve().parents[2]
BASE = "da887bc83992d6abdea8715dc00328cbd439f77b"
TARGET = "exploratory/wave59_global_3pillar_lock_2030_forecast"
MIRROR = "artifacts/wave59-global-3pillar-lock-2030-forecast-2026-12-10"
ENV = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OPENBLAS_NUM_THREADS="1",
           OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1",
           GIT_AUTHOR_NAME="Audit Replay", GIT_AUTHOR_EMAIL="audit@example.invalid",
           GIT_COMMITTER_NAME="Audit Replay", GIT_COMMITTER_EMAIL="audit@example.invalid")


def run(*args, cwd, check=True, env=ENV):
    return subprocess.run(args, cwd=cwd, env=env, check=check, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)


def replay_target():
    with TemporaryDirectory(prefix="target-replay-") as tmp:
        clone = Path(tmp) / "clone"
        branch = run("git", "branch", "--show-current", cwd=REPO).stdout.strip()
        clone_args = ("--branch", branch) if branch else ("--branch", "HEAD")
        run("git", "clone", "--quiet", "--single-branch", "--no-tags", "--shared",
            *clone_args, str(REPO), str(clone), cwd=REPO)
        previous = run("git", "rev-parse", BASE + "^1", cwd=clone).stdout.strip()
        run("git", "switch", "--quiet", "--detach", previous, cwd=clone)
        # Carry any non-target paths delivered by the baseline into its predecessor.
        run("git", "read-tree", "--reset", "-u", BASE, cwd=clone)
        run("git", "restore", "--source", previous, "--staged", "--worktree", "--",
            TARGET, MIRROR, cwd=clone, check=False)
        marker = clone / "audit-replay-marker.txt"
        marker.write_text("before\n")
        run("git", "add", marker.name, cwd=clone)
        run("git", "commit", "-qm", "Unrelated before target delivery", cwd=clone)
        run("git", "restore", "--source", BASE, "--staged", "--worktree", "--",
            TARGET, MIRROR, cwd=clone)
        run("git", "commit", "-qm", "Recreate target lane squash", cwd=clone)
        marker.write_text("after\n")
        run("git", "commit", "-qam", "Unrelated after target delivery", cwd=clone)
        lane = clone / TARGET
        parity = run("diff", "-rq", TARGET, MIRROR, cwd=clone).returncode == 0
        files = [sum(p.is_file() for p in (clone / rel).rglob("*"))
                 for rel in (TARGET, MIRROR)]
        pytest = run(sys.executable, "-B", "-m", "pytest", "-q", "-W", "error",
                     "-p", "no:cacheprovider", cwd=lane, check=False)
        print(pytest.stdout, flush=True)
        # Apply stack restriction to the target verifier and its child interpreters.
        guard = Path(tmp) / "sitecustomize.py"
        guard.write_text(
            "import sys, concurrent.futures\n"
            "class StackGuard:\n"
            "    def find_spec(self, name, *args):\n"
            "        if name.split('.')[0] in {'matplotlib', 'PIL'}:\n"
            "            raise ImportError('Outside authorized Python stack: ' + name)\n"
            "sys.meta_path.insert(0, StackGuard())\n"
            "executor = concurrent.futures.ThreadPoolExecutor\n"
            "class SerialExecutor(executor):\n"
            "    def __init__(self, max_workers=None, **kwargs):\n"
            "        super().__init__(max_workers=1, **kwargs)\n"
            "concurrent.futures.ThreadPoolExecutor = SerialExecutor\n")
        replay = run(sys.executable, "-B", "reproduce.py", "--check", cwd=lane,
                     check=False, env=dict(ENV, PYTHONPATH=tmp))
        print(replay.stdout, flush=True)
        assembly = run(sys.executable, "-B", "assemble.py", "--check", cwd=lane,
                       check=False, env=dict(ENV, PYTHONPATH=tmp))
        print(assembly.stdout, flush=True)
        archived_figures = []
        for pdf in sorted((lane/"figures").glob("*.pdf")):
            fonts = run("pdffonts", pdf.name, cwd=pdf.parent).stdout.splitlines()[2:]
            images = run("pdfimages", "-list", pdf.name, cwd=pdf.parent).stdout.splitlines()[2:]
            archived_figures.append({"name":pdf.stem,
                                     "arial_fonts":bool(fonts) and all(
                                         "Arial" in line.split()[0] for line in fonts),
                                     "raster_images":len(images)})
    return {"target_pytest_status": pytest.returncode,
            "target_check_status": replay.returncode, "target_assembly_status":assembly.returncode,
            "archived_figures":archived_figures, "files": files,
            "parity": parity, "clone_removed": not Path(tmp).exists(),
            "pytest_summary": pytest.stdout.strip().splitlines()[-1].split(" in ")[0],
            "target_check_last_stage": [line for line in replay.stdout.splitlines()
                                        if "PASS" in line or line.startswith("ImportError:")],
            "target_assembly":assembly.stdout.strip()}


if __name__ == "__main__":
    import json
    print(json.dumps(replay_target(), indent=2))
