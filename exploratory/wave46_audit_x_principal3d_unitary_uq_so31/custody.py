"""Provenance checks and exact-commit baseline replay through subprocesses."""
import argparse
import io
import json
import os
import subprocess
import sys
import tarfile
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DESIGN = json.loads((HERE/"design_gate.json").read_text())
SOURCE = Path("exploratory/wave45_principal3d_unitary_uq_so31")
MIRROR = Path("artifacts/wave45-principal3d-unitary-uq-so31-2026-12-08")
QUARANTINED = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
)
FREEZE = "d0ed1a4f1795fdc67637ee7f677eb0f3c3cd6335"
NAMES = ("design_gate.json", "verdict.py", "test_gate.py", "conftest.py")
THREADS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")


def git(*args, cwd=ROOT, check=True, **kwargs):
    return subprocess.run(["git", *map(str, args)], cwd=cwd, capture_output=True, check=check, **kwargs)


def check_custody():
    pinned, frozen, base = [DESIGN[k] for k in ("source_commit", "source_freeze", "base")]
    parity = {name: git("show", f"{frozen}:{SOURCE/name}").stdout ==
                    git("show", f"{pinned}:{SOURCE/name}").stdout for name in NAMES}
    files = {Path(p).relative_to(SOURCE) for p in
             git("ls-tree", "-r", "--name-only", pinned, SOURCE).stdout.decode().splitlines()}
    mirrors = {Path(p).relative_to(MIRROR) for p in
               git("ls-tree", "-r", "--name-only", pinned, MIRROR).stdout.decode().splitlines()}
    matched = 0
    for name in files & mirrors:
        raw = git("show", f"{pinned}:{SOURCE/name}").stdout
        matched += raw == (ROOT/SOURCE/name).read_bytes() == (ROOT/MIRROR/name).read_bytes()
    unchanged_tree = all(not git("diff", "--name-only", pinned, pointer, "--", SOURCE, MIRROR).stdout
                         for pointer in (base, "HEAD"))
    lineage = all(git("merge-base", "--is-ancestor", a, b, check=False).returncode == 0
                  for a, b in ((frozen, pinned), (pinned, base), (base, FREEZE), (FREEZE, "HEAD")))
    ancestry = {bad: git("merge-base", "--is-ancestor", bad, "HEAD", check=False).returncode
                for bad in QUARANTINED}
    own_freeze = all(git("show", f"{FREEZE}:{HERE.relative_to(ROOT)/name}").stdout == (HERE/name).read_bytes()
                     for name in ("design_gate.json", "verdict.py"))
    return dict(freeze=FREEZE, source_freeze_parity=parity, source_files=len(files), source_mirror_files=len(mirrors),
                source_worktree_and_mirror_matches=matched, source_tree_unchanged=unchanged_tree,
                lineage_verified=lineage, ancestry_exit=ancestry, own_freeze_parity=own_freeze)


def pinned_replay(mode):
    pinned = DESIGN["source_commit"]
    with TemporaryDirectory(prefix=".pinned-", dir=HERE) as location:
        work = Path(location)
        snapshot = work/"snapshot"
        snapshot.mkdir()
        env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", ELAN_OFFLINE="1", TMPDIR=str(work),
                   MPLCONFIGDIR=str(work/"mpl"))
        env.update(dict.fromkeys(THREADS, "1"))
        env["GIT_ALTERNATE_OBJECT_DIRECTORIES"] = git("rev-parse", "--path-format=absolute", "--git-path", "objects").stdout.decode().strip()
        git("init", "-q", cwd=snapshot, env=env)
        git("update-ref", "--no-deref", "HEAD", pinned, cwd=snapshot, env=env)
        git("read-tree", pinned, cwd=snapshot, env=env)
        tracked = git("ls-files", "-z", cwd=snapshot, env=env).stdout
        git("update-index", "--skip-worktree", "-z", "--stdin", cwd=snapshot, env=env, input=tracked)
        source_spec = json.loads(git("show", f"{pinned}:{SOURCE/'sources.json'}").stdout)
        reads = [Path(variant["path"])/name for variant in source_spec["prior_tracks_read_only"]
                 for name in variant["files_read"]]
        archive = git("archive", pinned, SOURCE, MIRROR, *reads).stdout
        with tarfile.open(fileobj=io.BytesIO(archive)) as bundle:
            bundle.extractall(snapshot, filter="data")
        if mode == "pytest":
            cmd = ["-m", "pytest", "-W", "error", "-p", "no:cacheprovider", "-q"]
        elif mode == "lean":
            env["W45_RESULTS_DIR"] = str(work/"lean-results")
            env["W45_DECISIONS"] = str(work/"lean-decisions.tsv")
            (work/"lean-results").mkdir()
            cmd = ["-W", "error", "lean_verify.py"]
        else:
            cmd = ["-W", "error", "reproduce.py", "--check"]
        result = subprocess.run([sys.executable, "-B", *cmd], cwd=snapshot/SOURCE, env=env, check=False)
        if mode == "lean" and result.returncode == 0:
            status = json.loads((work/"lean-results/lean_status.json").read_text())
            print(json.dumps({k:status[k] for k in ("lean_version", "theorem_count", "warnings", "sorry_count",
                                                   "mutations_total", "mutations_killed", "axioms_clean")}, sort_keys=True))
        return result.returncode


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--replay", choices=["pytest", "lean", "full"])
    mode = parser.parse_args().replay
    if mode:
        raise SystemExit(pinned_replay(mode))
    print(json.dumps(check_custody(), sort_keys=True, indent=2))
