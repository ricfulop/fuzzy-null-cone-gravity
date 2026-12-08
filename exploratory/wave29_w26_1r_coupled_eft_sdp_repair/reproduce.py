"""Replay this lane on local CPU, single-threaded.

    python reproduce.py --check            fast replay, about a minute
    python reproduce.py --full             rerun every stage and compare, about 35 CPU-minutes
    python reproduce.py --write-manifest   record the SHA-256 of every result file

--check
  1. design_gate.json and verdict.py equal their bytes at the freeze commit; the verdict self-test passes;
  2. the generators confirm their outputs: make_core.py, gate_bounds.py, make_lean.py, make_figures.py;
  3. recomputed in memory: the C1 exact layer and the m2 citation checks;
  4. every result file parses as strict JSON and matches results/manifest.json;
  5. cross-file facts: the gate pins the SHA-256 of results/gate_bounds.json, every resolved weight
     follows the frozen rule, and every finding check is true except C2.unconditional_all_J_positivity;
  6. results/verdict_inputs.json and results/verdict.json match a fresh build.
--full
  reruns every stage in dependency order and compares each output with its committed copy byte for byte;
  only the records that hold timing fields (sample_blocks, m1_gate, m2_seams) are compared without those
  fields.  The committed copies are restored afterwards, so a full replay never edits results.
"""
from __future__ import annotations

import hashlib
import os
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))
sys.dont_write_bytecode = True

import verdict as V  # noqa: E402

RESULTS = LANE / "results"
FREEZE = "3807f3d8c7ffe8664ef6215c6ecb236c96a4a6e3"
LANE_REL = "exploratory/wave29_w26_1r_coupled_eft_sdp_repair"
FINALIZE_OUTPUTS = {"manifest.json", "deliverables.json", "verdict_inputs.json", "verdict.json"}
RUNTIME_KEYS = {"runtime_seconds", "seconds", "max_seconds"}
STAGES = ["w2r_engine.py", "c1_exact.py", "c2_finite_ir.py", "gate_bounds.py", "exact_checks.py", "sample_blocks.py",
          "m1_gate_checks.py", "m2_seams.py", "m2_literature.py", "make_lean.py", "lean_verify.py", "make_figures.py"]
GENERATED = ["lean/W26_1R_Certificate.lean", "figures/c2_corridor.pdf", "figures/c2_corridor.png",
             "figures/m2_seam_points.pdf", "figures/m2_seam_points.png"]


def env() -> dict[str, str]:
    e = dict(os.environ)
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
        e[k] = "1"
    e.update(PYTHONDONTWRITEBYTECODE="1", ELAN_OFFLINE="1", LEAN_NUM_THREADS="1")
    return e


def run(script: str, *args: str) -> tuple[int, str]:
    p = subprocess.run([sys.executable, "-B", str(LANE / script), *args], cwd=LANE, env=env(), capture_output=True, text=True)
    return p.returncode, (p.stdout + p.stderr).strip()


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def result_files() -> list[Path]:
    return sorted(p for p in RESULTS.glob("*.json") if p.name not in FINALIZE_OUTPUTS)


def manifest() -> dict[str, Any]:
    return {"files": {f"results/{p.name}": sha256(p) for p in result_files()}}


def strip_runtime(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {k: strip_runtime(v) for k, v in obj.items() if k not in RUNTIME_KEYS}
    if isinstance(obj, list):
        return [strip_runtime(v) for v in obj]
    return obj


# ---------------------------------------------------------------------------------------------- --check

def check_frozen() -> dict[str, bool]:
    top = subprocess.run(["git", "-C", str(LANE), "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
    out = {}
    for name in ("design_gate.json", "verdict.py"):
        blob = subprocess.run(["git", "-C", top, "show", f"{FREEZE}:{LANE_REL}/{name}"], capture_output=True).stdout
        out[f"frozen.{name}"] = bool(blob) and blob == (LANE / name).read_bytes()
    V.selftest()
    out["frozen.verdict_selftest"] = True
    return out


def check_generators() -> dict[str, bool]:
    out = {}
    for script in ("make_core.py", "gate_bounds.py", "make_lean.py", "make_figures.py"):
        rc, text = run(script, "--check")
        out[f"generator.{script}"] = rc == 0
        if rc:
            print(text)
    return out


def check_recomputed() -> dict[str, bool]:
    import c1_exact
    import m2_literature as ML
    fresh = strip_runtime(c1_exact.build())
    disk = strip_runtime(V.load_strict_json(RESULTS / "c1_exact.json"))
    report = (LANE / "report.md").read_text(encoding="utf-8")
    theorem = (LANE / "c2_nogo_theorem.md").read_text(encoding="utf-8")
    cc = ML.citation_checks(report, theorem)
    lit = V.load_strict_json(RESULTS / "m2_literature.json")
    return {"recomputed.c1_exact": fresh == disk,
            "recomputed.m2_citations": cc == lit["citation_checks"] and all(cc.values()) and all(lit["checks"].values())}


def check_manifest() -> dict[str, bool]:
    path = RESULTS / "manifest.json"
    if not path.exists():
        return {"manifest.present": False}
    rec = V.load_strict_json(path)
    for p in result_files():
        V.load_strict_json(p)
    return {"manifest.present": True, "manifest.matches": rec == manifest()}


def check_cross_file() -> dict[str, bool]:
    import uv_eft_gate as G
    gate = V.load_strict_json(LANE / "design_gate.json")
    engine = V.load_strict_json(RESULTS / "w2r_engine.json")["witnesses"]
    weights_ok = True
    for wid, ws in gate["witnesses"].items():
        want = V.resolve_w_hg(Q(ws["gamma_gg"]), Q(ws["w26_1_weights"]["w_hg"]))
        weights_ok &= Q(engine[wid]["weights_resolved"]["w_hg"]) == want
    import build_verdict_inputs as B
    checks = B.collect_checks(gate)
    expected_false = {gate["findings"]["C2"]["unconditional_check"]}
    checks_ok = all(v is (k not in expected_false) for k, v in checks.items())
    return {"cross.bounds_sha_pinned": sha256(RESULTS / "gate_bounds.json") == G.BOUNDS_SHA256,
            "cross.weights_follow_frozen_rule": weights_ok,
            "cross.finding_checks_as_expected": checks_ok}


def check_verdict() -> dict[str, bool]:
    import build_verdict_inputs as B
    record, evaluation = B.build()
    same = (V.load_strict_json(RESULTS / "verdict_inputs.json") == record
            and V.load_strict_json(RESULTS / "verdict.json") == evaluation)
    return {"verdict.files_match_fresh_build": same}


def do_check() -> int:
    results: dict[str, bool] = {}
    for step in (check_frozen, check_generators, check_recomputed, check_manifest, check_cross_file, check_verdict):
        part = step()
        results.update(part)
        for k, v in part.items():
            print(f"{k}: {v}", flush=True)
    ok = all(results.values())
    print(f"reproduce --check: {'PASS' if ok else 'FAIL'} ({sum(results.values())}/{len(results)})")
    return 0 if ok else 1


# ---------------------------------------------------------------------------------------------- --full

def do_full() -> int:
    tracked = result_files() + [LANE / g for g in GENERATED]
    snapshot = {p: p.read_bytes() for p in tracked}
    failures = []
    try:
        for script in STAGES:
            rc, text = run(script)
            print(f"{script}: exit {rc}", flush=True)
            if rc:
                failures.append(f"{script} exit {rc}: {text[-400:]}")
                break
        for p, old in snapshot.items():
            new = p.read_bytes() if p.exists() else b""
            same = new == old or (p.suffix == ".json" and _has_runtime(old) and _json_same(old, new))
            if not same:
                failures.append(f"differs: {p.relative_to(LANE)}")
    finally:
        for p, old in snapshot.items():
            p.write_bytes(old)
    for f in failures:
        print(f)
    print(f"reproduce --full: {'PASS' if not failures else 'FAIL'} ({len(snapshot)} outputs compared)")
    return 0 if not failures else 1


def _has_runtime(raw: bytes) -> bool:
    """True when a JSON record holds timing fields; only such records are compared without them."""
    import json

    def walk(o: Any) -> bool:
        if isinstance(o, dict):
            return any(k in RUNTIME_KEYS or walk(v) for k, v in o.items())
        return isinstance(o, list) and any(walk(v) for v in o)

    try:
        return walk(json.loads(raw.decode("utf-8")))
    except ValueError:
        return False


def _json_same(old: bytes, new: bytes) -> bool:
    """Equal after removing runtime fields; a file that no longer parses strictly counts as different."""
    import json

    def reject(token: str) -> Any:
        raise ValueError(f"non-finite JSON constant {token}")

    try:
        a = json.loads(old.decode("utf-8"), parse_constant=reject)
        b = json.loads(new.decode("utf-8"), parse_constant=reject)
    except ValueError:
        return False
    return strip_runtime(a) == strip_runtime(b)


def main(argv: list[str]) -> int:
    if "--write-manifest" in argv:
        (RESULTS / "manifest.json").write_text(V.dump_strict_json(manifest()), encoding="utf-8")
        print(f"wrote results/manifest.json ({len(result_files())} files)")
        return 0
    if "--full" in argv:
        return do_full()
    if "--check" in argv:
        return do_check()
    sys.stderr.write(__doc__)
    return 2


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
