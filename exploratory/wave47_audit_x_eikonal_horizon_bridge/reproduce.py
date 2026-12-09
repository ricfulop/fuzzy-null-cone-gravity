"""Reproduce the W47-XEIKONAL audit of W46-EIKONAL-BRIDGE.

    python reproduce.py            full pipeline, one core (about 2.5 h; Probe 2 takes most of it): every stage
                                   rewrites its results/*.json, then the verdict, the figures and the mirror,
                                   and finally the check below
    python reproduce.py --check    deterministic check (a few minutes), writes nothing in the lane:
                                   1. design_gate.json, verdict.py and tests/test_gate.py equal their Task-0 bytes;
                                   2. the cheap stages (custody, static scan, E3 rebuild, Probe 3, report audit,
                                      Lean certificate) are re-run in memory and compared byte for byte with
                                      results/;
                                   3. the verdict assembly is re-run on the committed results and compared byte for
                                      byte with verdict_inputs.json and audit_summary.json, and the frozen
                                      verdict.py is re-run into a temporary file and compared with verdict.json;
                                   4. every figure is re-rendered into a temporary directory and compared byte for
                                      byte;
                                   5. hygiene (banned bytes, host paths, strict JSON, fonts, dpi, mirror identity).

Environment (compute policy of design_gate.json): OMP/OPENBLAS/MKL/VECLIB threads = 1, ELAN_OFFLINE=1, Lean 4.36.0,
and `uv run --offline --isolated --no-project --python 3.12 --with python-flint==0.9.0 --with sympy==1.14.0
--with mpmath --with numpy --with scipy --with cvxpy --with matplotlib --with pillow --with pytest python -B`.
The expensive stages (W46 clone replays, E1 and E2 rebuilds, Probes 1 and 2) are not re-run by --check; their
committed results feed step 3.
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any, Callable

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import a_assemble_verdict as ASM  # noqa: E402
import audit_common as AC  # noqa: E402
import c_custody_replay as CC  # noqa: E402
import e3_rebuild as E3R  # noqa: E402
import hygiene as HY  # noqa: E402
import l_lean as LL  # noqa: E402
import make_figures as MF  # noqa: E402
import p3_ceiling as P3  # noqa: E402
import r_report as RR  # noqa: E402
import s_static as SS  # noqa: E402

FROZEN = ("design_gate.json", "verdict.py", "tests/test_gate.py")
FULL_STAGES: list[list[str]] = [
    ["c_custody_replay.py", "custody"],
    ["c_custody_replay.py", "replay"],
    ["c_custody_replay.py", "lean"],
    ["e1_rebuild.py"],
    ["e2_rebuild.py"],
    ["e3_rebuild.py"],
    ["p1_inherited.py"],
    ["p2_dense.py"],
    ["p3_ceiling.py"],
    ["s_static.py"],
    ["r_report.py"],
    ["l_lean.py"],
    ["a_assemble_verdict.py"],
    ["make_figures.py"],
]
# (result name, function): re-run in memory by --check
CHEAP_STAGES: list[tuple[str, Callable[[], Any]]] = [
    ("c_custody", CC.custody),
    ("s_static", SS.run),
    ("e3_rebuild", E3R.run),
    ("p3_ceiling", P3.run),
    ("r_report", RR.run),
    ("l_lean", LL.certificate),
]
RESULT_FILES = sorted(["c_custody", "c_replay", "c_lean", "e1_rebuild", "e2_rebuild", "e3_rebuild", "p1_inherited",
                       "p2_dense", "p3_ceiling", "s_static", "r_report", "l_lean", "verdict_inputs", "audit_summary",
                       "verdict"])


def _stage(args: list[str]) -> None:
    proc = subprocess.run([sys.executable, "-B", str(LANE / args[0]), *args[1:]], cwd=str(LANE), env=AC.child_env(),
                          check=False)
    if proc.returncode != 0:
        raise SystemExit(f"stage {' '.join(args)} failed with exit code {proc.returncode}")


def sync_mirror() -> None:
    """Make the mirror a byte-identical copy of the lane (caches excluded)."""
    mirror = AC.REPO / AC.MIRROR_REL
    mirror.mkdir(parents=True, exist_ok=True)
    skip = {"__pycache__", ".pytest_cache", ".lake"}
    lane_files = {p.relative_to(LANE).as_posix() for p in LANE.rglob("*") if p.is_file() and not (skip & set(p.parts))}
    for p in sorted(mirror.rglob("*"), reverse=True):
        rel = p.relative_to(mirror).as_posix()
        if p.is_file() and rel not in lane_files:
            p.unlink()
        elif p.is_dir() and not any(p.iterdir()):
            p.rmdir()
    for rel in sorted(lane_files):
        dst = mirror / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(LANE / rel, dst)


def full() -> int:
    for args in FULL_STAGES:
        print("stage", " ".join(args), flush=True)
        _stage(args)
    sync_mirror()
    return check()


def _bytes_equal(name: str, text: str) -> bool:
    path = AC.RESULTS / f"{name}.json"
    return path.exists() and path.read_text(encoding="utf-8") == text


def check() -> int:
    out: dict[str, Any] = {}

    out["1_frozen_task0_bytes"] = {rel: AC.git_blob(AC.TASK0_FREEZE, f"{AC.LANE_REL}/{rel}") == (LANE / rel).read_bytes()
                                   for rel in FROZEN}

    present = sorted(p.stem for p in AC.RESULTS.glob("*.json"))
    out["2_result_files_exact"] = present == RESULT_FILES
    replays: dict[str, bool] = {}
    for name, func in CHEAP_STAGES:
        replays[name] = _bytes_equal(name, AC.dumps_strict(func()))
    out["2_cheap_stage_replay"] = replays

    doc = ASM.run()
    asm = {"verdict_inputs": _bytes_equal("verdict_inputs", AC.dumps_strict(doc["inputs"])),
           "audit_summary": _bytes_equal("audit_summary", AC.dumps_strict(doc["summary"]))}
    with tempfile.TemporaryDirectory() as tmp:
        tdir = Path(tmp)
        (tdir / "verdict_inputs.json").write_text(AC.dumps_strict(doc["inputs"]), encoding="utf-8")
        proc = subprocess.run([sys.executable, "-I", "-B", str(LANE / "verdict.py"), str(tdir / "verdict_inputs.json"),
                               str(tdir / "verdict.json")], capture_output=True, text=True, env=AC.child_env(),
                              check=False)
        asm["frozen_verdict_exit0"] = proc.returncode == 0
        asm["verdict"] = proc.returncode == 0 and _bytes_equal("verdict", (tdir / "verdict.json").read_text(encoding="utf-8"))
    out["3_verdict_assembly"] = asm

    fig_eq: dict[str, bool] = {}
    with tempfile.TemporaryDirectory() as tmp:
        tdir = Path(tmp)
        for builder in MF.BUILDERS.values():
            for path in builder(tdir):
                ref = LANE / "figures" / path.name
                fig_eq[path.name] = ref.exists() and ref.read_bytes() == path.read_bytes()
    committed_figs = sorted(p.name for p in (LANE / "figures").glob("*") if p.is_file())
    out["4_figures_rerendered_identical"] = fig_eq
    out["4_figure_set_exact"] = committed_figs == sorted(fig_eq)

    hyg = HY.check(include_mirror=True)
    out["5_hygiene"] = hyg["checks"]

    def all_true(v: Any) -> bool:
        return all(all_true(x) for x in v.values()) if isinstance(v, dict) else bool(v)

    verdict = AC.load_strict_json(AC.RESULTS / "verdict.json")
    ok = all_true(out)
    print(json.dumps({"check_pass": ok, "verdict": verdict["verdict"], "rule": verdict["rule_applied"], **out},
                     indent=2, sort_keys=True))
    return 0 if ok else 1


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    if args == ["--check"]:
        return check()
    if not args:
        return full()
    raise SystemExit("usage: python reproduce.py [--check]")


if __name__ == "__main__":
    raise SystemExit(main())
