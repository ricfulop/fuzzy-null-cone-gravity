"""Replay this audit lane, or check that the committed outputs replay byte for byte.

Write mode (default) reruns every deterministic step in dependency order.  With
--check each step's outputs are snapshotted, the step is rerun, the new bytes are
compared with the snapshot and the snapshot is restored on any difference, so a check
never leaves the tree changed.  The check also verifies the Task-0 pins, the Spark
payload digests against the ledger, a recount of the probe-A tamper table, the frozen
reducer's verdict and the hygiene scan.

Not rerun here (recorded once, verified by digest and recount): the isolated replay and
tamper suite of probe_a.py (temporary checkout of the baseline, about 20 minutes) and the
Spark re-integration (tracked run; its payloads are bound by results/spark_ledger.json).
"""
import argparse
import hashlib
import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path
import zlib

HERE = Path(__file__).resolve().parent
GATE = json.loads((HERE / "design_gate.json").read_text())

TASK0_SHA256 = {
    "design_gate.json": "4c0ba51c5ab287600d5ceac2502718aa4f3d831ddf85b8b20005ab3817fee872",
    "verdict.py": "eb76ab5ccad99fdf91a2d55e712241edfba9b538b2d25b84a32a400dcecfe610",
    "tests/test_gate.py": "c413f5e038bf850263f9f0060b64c7fdaeb93cac6f0da341cf706698ef988d42",
}
TASK0_FREEZE_COMMIT = "48554796143633df77b8bf7c099d6bdbd19a0d54"

# (name, command relative to this lane, outputs relative to this lane), in dependency order.
STEPS = [
    ("decay", ["decay_audit.py"], ["results/parts/b_decay.json", "results/parts/subs_F1_decay.json"]),
    ("eft", ["eft_audit.py"], ["results/parts/d_eft.json", "results/parts/subs_F3_eft.json"]),
    ("reheat", ["reheat_audit.py"], ["results/parts/c_reheat.json", "results/parts/subs_F2_reheat.json"]),
    ("kinetic", ["kinetic_audit.py"], ["results/parts/c_kinetic.json", "results/parts/subs_F2_kinetic.json"]),
    ("oracle", ["oracle_audit.py"], ["results/parts/b_oracle.json"]),
    ("boxes", ["probe_b_boxes.py"], ["results/parts/b_boxes.json", "results/parts/subs_F1_boxes.json"]),
    ("lean", ["lean_check.py"], ["results/parts/lean.json"]),
    ("repair", ["repair_sets.py"], ["results/parts/d_repair.json"]),
    ("assemble", ["assemble.py"], sorted({*[v for k, v in GATE["sources"].items() if k != "spark"],
                                          GATE["manifest"]})),
    ("verdict", ["verdict.py", "--write"], ["results/verdict.json"]),
    ("figures", ["make_figures.py"], ["figures/figure_data.json"]),
]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def child_env() -> dict:
    env = dict(os.environ)
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        env[key] = "2"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["ELAN_OFFLINE"] = "1"
    return env


def run_step(cmd: list) -> None:
    subprocess.run([sys.executable, "-B", str(HERE / cmd[0]), *cmd[1:]], cwd=HERE.parents[1],
                   env=child_env(), check=True, stdout=subprocess.DEVNULL)


def check_task0() -> list:
    bad = [name for name, digest in TASK0_SHA256.items() if sha256(HERE / name) != digest]
    return [f"task0 digest differs: {name}" for name in bad]


def _harvest_module():
    spec = importlib.util.spec_from_file_location("lane_spark_harvest_check", HERE / "spark" / "harvest.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def check_spark_payloads() -> list:
    ledger = json.loads((HERE / GATE["sources"]["spark"]).read_text())
    harvest = _harvest_module()
    errors = []
    if sorted(meta.get("stored") for meta in ledger["payloads"].values()) != sorted(
            harvest.stored_name(n) for n in harvest.EXPECTED):
        errors.append("ledger does not list exactly the expected stored payloads")
    for rel, meta in ledger["payloads"].items():
        path = HERE / rel
        if not path.is_file():
            errors.append(f"missing Spark payload {rel}")
            continue
        try:
            _, raw = harvest.load_stored(path)
        except (ValueError, zlib.error) as exc:
            errors.append(f"Spark payload {rel} does not decode: {exc}")
            continue
        if hashlib.sha256(raw).hexdigest() != meta["sha256"] or len(raw) != meta["bytes"]:
            errors.append(f"Spark payload {rel} does not match the run's SHA-256")
        if sha256(path) != meta["file_sha256"]:
            errors.append(f"Spark payload file {rel} differs from the harvest")
    return errors


def check_snapshot_code() -> list:
    """The Spark code in this lane, and the audited files it ran, equal the slim snapshot's bytes."""
    ledger = json.loads((HERE / GATE["sources"]["spark"]).read_text())
    files = ledger["run"].get("snapshot_files_sha256") or {}
    lane_prefix = "exploratory/wave51_audit_x_unified_desert_cosmo_r4/"
    errors = [] if files else ["ledger records no snapshot file digests"]
    for name, digest in sorted(files.items()):
        path = HERE / name[len(lane_prefix):] if name.startswith(lane_prefix) else HERE.parents[1] / name
        if not path.is_file() or sha256(path) != digest:
            errors.append(f"snapshot file differs or is missing: {name}")
    return errors


def check_probe_a_recount() -> list:
    rows = json.loads((HERE / "results/parts/a_tampers.json").read_text())["diagnostics"]["vectors"]
    meas = json.loads((HERE / "results/parts/a_replay.json").read_text())["measurements"]
    t7 = [r for r in rows if r["group"] == "track7"]
    esc = [r for r in rows if r["group"] != "track7"]
    recount = {
        "I_track7_vectors_run": len(t7),
        "A_tamper_track7_detected": sum(1 for r in t7 if r["detected"]),
        "I_escalated_vectors_run": len(esc),
        "A_tamper_escalated_survivors": sum(1 for r in esc if not r["detected"]),
    }
    return [f"probe A recount differs for {k}: {v} vs {meas[k]}" for k, v in recount.items() if meas[k] != v]


def check_verdict() -> list:
    sys.path.insert(0, str(HERE))
    import verdict as frozen  # the frozen reducer of this lane
    live = frozen.reduce_dir(HERE)
    stored = json.loads((HERE / "results/verdict.json").read_text())
    return [] if live == stored else ["frozen reducer output differs from results/verdict.json"]


def check_hygiene() -> list:
    sys.path.insert(0, str(HERE))
    import hygiene
    return [f"hygiene: {hit}" for hit in hygiene.scan(HERE)]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="rerun, compare bytes, restore, report")
    ap.add_argument("--steps", default="", help="comma-separated subset of step names")
    args = ap.parse_args(argv)
    wanted = {s for s in args.steps.split(",") if s}
    steps = [s for s in STEPS if not wanted or s[0] in wanted]
    errors = check_task0() if args.check else []
    for name, cmd, outputs in steps:
        before = {rel: (HERE / rel).read_bytes() for rel in outputs if (HERE / rel).is_file()}
        try:
            run_step(cmd)
        except subprocess.CalledProcessError as exc:
            errors.append(f"step {name} failed with exit code {exc.returncode}")
            if args.check:
                for rel, raw in before.items():
                    (HERE / rel).write_bytes(raw)
            continue
        if args.check:
            changed = [rel for rel in outputs
                       if rel not in before or (HERE / rel).read_bytes() != before[rel]]
            if changed:
                errors.append(f"step {name} changed {', '.join(changed)}")
                for rel, raw in before.items():
                    (HERE / rel).write_bytes(raw)
        print(f"step {name}: ok" if not args.check or not errors or not errors[-1].startswith(f"step {name}")
              else f"step {name}: DIFFERS", flush=True)
    if args.check:
        for check in (check_spark_payloads, check_snapshot_code, check_probe_a_recount, check_verdict,
                      check_hygiene):
            errors += check()
    verdict = json.loads((HERE / "results/verdict.json").read_text()).get("verdict")
    print(json.dumps({"check": bool(args.check), "errors": errors, "verdict": verdict}, indent=2))
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
