"""Summarize frozen-package pytest replays and capture interpreter exits."""

import argparse
import ast
import json
import os
from pathlib import Path
import platform
from importlib.metadata import version
import re
import subprocess
import sys


TARGET = "exploratory/wave14_gate1_audit_and_lattice_v2"


def run(repo, seed, log, strict):
    cmd = [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider"]
    if strict:
        cmd += ["-W", "error"]
    env = {**os.environ, "PYTHONHASHSEED": str(seed), "PYTHONFAULTHANDLER": "1"}
    with log.open("w") as out:
        proc = subprocess.run([*cmd, TARGET], cwd=repo, env=env, stdout=out, stderr=out)
        out.write(f"\nexit={proc.returncode}\n")


def summarize(log, strict):
    contents = log.read_text(errors="replace")
    summary = {}
    for term in ("passed", "failed", "skipped", "warnings", "errors"):
        counts = re.findall(rf"(\d+) {term.rstrip('s')}s?(?=,| in | =|$)", contents, re.M)
        summary[term] = int(counts[-1]) if counts else 0
    rc = re.findall(r"^exit=(-?\d+)$", contents, re.M)
    fatal = bool(re.search(r"Fatal Python error|Abort trap|Segmentation fault", contents, re.I))
    markers = "".join(re.findall(r"^([.FsExX]+)(?=Fatal Python|\s*\[|\s*$)", contents, re.M))
    return {"seed": int(log.stem.rsplit("-", 1)[1]), "strict_warnings": strict,
            "exit_code": int(rc[-1]) if rc else None, **summary,
            "fatal_interpreter_message": fatal,
            "test_markers_before_abort": ({k: markers.count(v) for k, v in
                                           (("passed", "."), ("failed", "F"), ("skipped", "s"))}
                                          if fatal else None),
            "failing_tests": [line.split("::")[-1].split(" - ")[0] for line in contents.splitlines()
                              if line.startswith(("FAILED ", "ERROR "))],
            "reported_duration_seconds": next((float(seconds) for seconds in reversed(
                re.findall(r"in (\d+\.\d+)s", contents))), None)}


def guard_portability(package):
    area = package / "audit_revphys_paper2"
    recipe = (area / "paper2_only_cherry_pick_recipe.sh").read_text()
    probe_file = area / "probes_revphys_paper2.py"
    tree = ast.parse(probe_file.read_text())
    marker_builder = next(node for node in ast.walk(tree)
                          if isinstance(node, ast.Assign) and
                          any(isinstance(t, ast.Name) and t.id == "marker" for t in node.targets)
                          and "SHARED_WORKTREE" in ast.unparse(node.value))
    clone_root = area.parent.parent.parent
    candidate = f'SHARED_WORKTREE="{clone_root}"'
    changed = recipe.replace(candidate, 'SHARED_WORKTREE="/standalone-probe"')
    baked = re.search(r'^SHARED_WORKTREE="([^"]+)"', recipe, re.M)
    assert baked and "SHARED_WORKTREE" in ast.unparse(marker_builder.value)
    return {"recipe_bakes_absolute_author_path": Path(baked[1]).is_absolute(),
            "marker_uses_checkout_path": "str(SHARED_WORKTREE)" in ast.unparse(marker_builder.value),
            "marker_matches_detached_checkout": candidate in recipe,
            "guard_patch_changes_copied_recipe": changed != recipe}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkout", type=Path)
    parser.add_argument("--strict-seed", type=int, action="append", default=[])
    parser.add_argument("--run-seed", type=int)
    parser.add_argument("--isolated-log", type=Path, action="append", default=[])
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("suite_results.json"))
    parser.add_argument("logs", nargs="+", type=Path)
    args = parser.parse_args()
    if args.run_seed is not None:
        if args.checkout is None or len(args.logs) != 1:
            parser.error("one log and a detached checkout are required when running a seed")
        run(args.checkout, args.run_seed, args.logs[0], args.run_seed in args.strict_seed)
    result = {"python": platform.python_version(), "platform": platform.platform(),
              "packages": {name: version(name) for name in ("numpy", "scipy", "pytest")},
              "source_commit": "08845d8", "faulthandler": True,
              "runs": [summarize(log, int(log.stem.rsplit("-", 1)[1]) in args.strict_seed)
                       for log in args.logs],
              "isolated_supernova_test": [summarize(log, True) for log in args.isolated_log]}
    if args.checkout is not None:
        result["guard_portability"] = guard_portability(args.checkout/TARGET)
    for log, run_result in zip(args.logs, result["runs"]):
        if run_result["fatal_interpreter_message"]:
            frames = []
            for line in log.read_text().splitlines():
                match = re.search(r'File ".*?((?:scipy/|audit_track4_front_bc/).+?)", line (.+)', line)
                if match:
                    frames.append(f"{match[1]}:{match[2]}")
            run_result["relevant_crash_frames"] = frames
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
