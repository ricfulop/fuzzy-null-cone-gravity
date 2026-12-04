"""Rerun the pinned audit in a nested Git archive using only its own folder."""

import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile


HERE = Path(__file__).resolve().parent
AUDIT = "exploratory/wave21_audit_x21d_kerr_boundary_postulate_pilot"
COMMIT = "c2682f335f6e88d227ae24684f6c16e28403ee19"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
QUARANTINE = ("c3c4dca", "a0a5f68", "417c8be")
AUDIT_MIRROR = (Path.home() / ".local/share/openresearch/files/scratch-db17dab4"
                / "wave21-audit-x21d-kerr-boundary-postulate-pilot-2026-12-03")
LEAN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
CAPS = dict(OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
            TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")
GENERATED = ("audit_results.json", "probe4_rows.json", "wave22_audit_handoff.json",
             "fig_probe4_fn_conversion.pdf", "fig_probe4_fn_conversion.png")


def execute(args, cwd=HERE, check=True, input_bytes=None):
    run = subprocess.run(args, cwd=cwd, env={**os.environ, **CAPS}, input=input_bytes,
                         capture_output=True, check=False)
    if check and run.returncode:
        raise RuntimeError(f"{args}: {run.stdout.decode()}\n{run.stderr.decode()}")
    return run


def verify():
    ancestry = {
        rev: execute(["git", "merge-base", "--is-ancestor", rev, COMMIT], check=False).returncode
        for rev in (BASE, *QUARANTINE)
    }
    assert list(ancestry.values()) == [0, 1, 1, 1]
    assert os.getloadavg()[0] <= 24
    common = Path(execute(["git", "rev-parse", "--path-format=absolute",
                           "--git-common-dir"]).stdout.decode().strip())
    top = Path(execute(["git", "rev-parse", "--show-toplevel"]).stdout.decode().strip())
    content = execute(["git", "archive", COMMIT, "--", AUDIT], cwd=top).stdout
    with tempfile.TemporaryDirectory(prefix=".archive-", dir=HERE) as scratch:
        root = Path(scratch)
        archived = root / AUDIT
        execute(["tar", "-xf", "-"], cwd=root, input_bytes=content)
        mirror = execute(["diff", "-r", str(archived), str(AUDIT_MIRROR)])
        execute(["git", "init", "-q"], cwd=root)
        (root / ".git/objects/info/alternates").write_text(str(common / "objects") + "\n")
        execute(["git", "update-ref", "HEAD", COMMIT], cwd=root)
        execute(["git", "read-tree", "HEAD"], cwd=root)
        other_paths = execute(["git", "ls-files", "-z", "--", f":!{AUDIT}/"], cwd=root).stdout
        execute(["git", "update-index", "--skip-worktree", "-z", "--stdin"],
                cwd=root, input_bytes=other_paths)
        assert execute(["git", "status", "--porcelain"], cwd=root).stdout == b""
        tests = execute([sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider",
                         "-W", "error", "-v"], cwd=archived)
        test_output = tests.stdout.decode()
        assert re.search(r"=+ 39 passed in [\d.]+s =+", test_output) and not tests.stderr
        mutation_count = len(re.findall(r"test_lean_live_mutations\[.*\] PASSED", test_output))
        lean_version = execute([str(LEAN), "--version"], cwd=archived).stdout.decode().strip()
        lean = execute([str(LEAN), "AuditX21D.lean"], cwd=archived)
        lean_text = lean.stdout.decode()
        lean_source = (archived / "AuditX21D.lean").read_text()
        assert "warning:" not in lean_text and not lean.stderr and mutation_count == 5
        assert not re.search(r"^import |\bsorry\b|native_decide", lean_source, re.MULTILINE)
        axiom_reports = re.findall(r"depends on axioms: \[([^]]*)\]", lean_text)
        axioms = sorted({name.strip() for report in axiom_reports for name in report.split(",")})
        theorems = len(re.findall(r"^theorem ", lean_source, re.MULTILINE))
        assert theorems == 18 and set(axioms) <= {"Classical.choice", "Quot.sound", "propext"}
        reproduction = execute([sys.executable, "-B", "reproduce.py"], cwd=archived)
        post = execute(["diff", "-r", str(archived), str(AUDIT_MIRROR)])
        assert execute(["git", "status", "--porcelain"], cwd=root).stdout == b""
        return {
            "audit_commit": COMMIT,
            "ancestor_exit_codes": ancestry,
            "archive_vs_audit_mirror_diff": {"exit": mirror.returncode, "output": mirror.stdout.decode()},
            "pytest": {"passed": 39, "failed": 0, "skipped": 0, "warnings": 0},
            "lean": {"version": lean_version, "theorems": theorems, "warnings": 0,
                     "sorry": 0, "axioms": axioms, "live_mutations_rejected": mutation_count,
                     "axiom_checks": lean_text.splitlines()},
            "reproduce_exit": reproduction.returncode,
            "reproduced_audit_vs_mirror_diff": {"exit": post.returncode, "output": post.stdout.decode()},
            "byte_identical_regenerated_sha256": {
                path: hashlib.sha256((archived / path).read_bytes()).hexdigest() for path in GENERATED
            },
        }


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2, allow_nan=False))
