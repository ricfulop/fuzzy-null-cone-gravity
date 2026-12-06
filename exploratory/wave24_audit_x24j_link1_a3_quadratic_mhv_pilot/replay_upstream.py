"""Run upstream commands as subprocesses against an ephemeral Git archive."""
from collections import Counter
import io
import json
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory

from audit_io import HERE, TRACK, TRACK_PATH, digest, guarded, read, write

PYTEST = ["-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v", "test_wave24j.py"]


def command(args, directory, env=None):
    proc = subprocess.Popen(args, cwd=directory, env=env, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, start_new_session=True)
    try:
        output, _ = proc.communicate(timeout=820)
    except BaseException:
        os.killpg(proc.pid, signal.SIGKILL)
        proc.communicate()
        raise
    return proc.returncode, output


def snapshot(dest):
    data = subprocess.check_output(["git", "archive", TRACK, "--", TRACK_PATH], cwd=HERE.parents[1])
    with tarfile.open(fileobj=io.BytesIO(data)) as archive:
        archive.extractall(dest, filter="data")
    return Path(dest) / TRACK_PATH


def pytest_status(result):
    code, output = result
    summaries = [line for line in output.splitlines() if re.search(r"\d+ (passed|failed|skipped) in ", line)]
    summary = summaries[-1].replace("=", "").strip() if summaries else output.splitlines()[-1]
    counts = {key: int(re.search(fr"(\d+) {key}", summary)[1]) if re.search(fr"(\d+) {key}", summary) else 0
              for key in ("passed", "failed", "skipped", "warning")}
    return {"exit": code, "summary": summary, **counts}


def main():
    with TemporaryDirectory(prefix="upstream-", dir=HERE) as tmp:
        root = snapshot(tmp)
        baseline_env = dict(os.environ, TMPDIR=tmp, MPLCONFIGDIR=str(Path(tmp) / "matplotlib"))
        off_git = dict(baseline_env, GIT_CEILING_DIRECTORIES=tmp)
        # Save the unmodified archive test before replay tasks create outputs.
        pytest = guarded("upstream_pytest_git", lambda: command([sys.executable, "-B", *PYTEST], root, baseline_env))
        archive_pytest = guarded("upstream_pytest_archive", lambda: command([sys.executable, "-B", *PYTEST], root, off_git))
        status, output = guarded("upstream_c5_git", lambda: command(
            [sys.executable, "-B", "c5_replay_v21.py"], root, baseline_env))
        if status:
            raise RuntimeError(output)
        result = json.loads((root / "c5/replay_v21.json").read_text())
        write("upstream_c5_git.json", result)
        archive_c5 = guarded("upstream_c5_archive_cli", lambda: command(
            [sys.executable, "-B", "c5_replay_v21.py"], root, off_git))

        def signatures(directory):
            return {str(path.relative_to(directory)): digest(path.read_bytes()) for path in directory.rglob("*")
                    if path.is_file()}

        with TemporaryDirectory(prefix="reproduction-", dir=HERE) as pristine:
            reproduction_root = snapshot(pristine)
            before = signatures(reproduction_root)
            reproduction = guarded("upstream_reproduce", lambda: command(
                [sys.executable, "-B", "reproduce.py"], reproduction_root, baseline_env))
            lean = json.loads((reproduction_root / "lean/status.json").read_text())
            after = signatures(reproduction_root)
            changed = sorted(name for name in before.keys() | after.keys() if before.get(name) != after.get(name))
        transcript = "\n".join(output.replace(tmp, "<archive>")
                               for _, output in (pytest, archive_pytest, archive_c5, reproduction))
        (HERE / "upstream_replay.txt").write_text("\n".join(line.rstrip() for line in transcript.splitlines()) + "\n")
        live = read("upstream_c5_git.json")
        write("upstream_status.json", {
            "pytest": pytest_status(pytest), "archive_pytest": pytest_status(archive_pytest),
            "reproduce": pytest_status(reproduction),
            "reproduce_changed_files": changed,
            "archive_c5_cli": {"exit": archive_c5[0], "last_line": archive_c5[1].splitlines()[-1]},
            "reproduce_figures_pass": all(re.search(rf"test_figures_arial_only_and_300dpi\[{stem}\] PASSED", reproduction[1])
                                          for stem in ("fig_h10_enclosure", "fig_a3_conditional", "fig_null_ray")),
            "lean": {key: lean[key] for key in ("theorems", "lean_version", "exit_code", "warnings",
                                                 "sorry_free", "axioms", "mutations_killed")},
            "raw_counts": dict(Counter(r["got"] for r in live["raw_unreviewed"])),
        })


if __name__ == "__main__":
    main()
