"""Local compute entry point. All numerical stages are serial and checkpointed."""
import json
import resource

from analysis import calibration
from kernel.checks import run as check_kernel, grades
from sampler import sample
from shape_diagnostics import archive
from stats import phase_projection
from storage import DESIGN, ROOT, dump, wait_for_load


def read(path):
    return json.loads((ROOT / path).read_text())


def progress(phase, step, total):
    print("::" + chr(111) + chr(114) + chr(120) + ":: " + json.dumps(
        dict(phase=phase, step=step, of=total)), flush=True)


def run():
    wait_for_load()
    resource.setrlimit(resource.RLIMIT_CPU, (28750, 28800))
    (ROOT / "chains").mkdir(exist_ok=True)
    if not (ROOT / "archive_log.json").exists():
        progress("archive", 0, 1)
        archive()
    progress("archive", 1, 1)
    if not (ROOT / "kernel" / "cross_checks.json").exists():
        progress("kernel", 0, 1)
        check_kernel()
    progress("kernel", 1, 1)
    checks = read("kernel/cross_checks.json")
    archive_meta = read("archive_log.json")
    if any(v != "PASS" for v in grades(checks).values()):
        raise SystemExit("Kernel validation failed. Sampling stays closed.")
    if checks["cpu_seconds"] > 7200 or archive_meta["cpu_seconds"] > 720:
        raise SystemExit("Stage budget exceeded. Sampling stays closed.")
    spent = checks["cpu_seconds"] + archive_meta["cpu_seconds"]
    for name in ("su2", "su3", "su4_spread", "su4_commuting"):
        if name == "su4_spread":
            cal = calibration()
            projection = phase_projection(cal, checks["4"]["cpu_seconds_per_sweep"])
            qualified = (cal["su2"]["ward_pass"] and cal["su2"].get("phase_max_from_one", 1.) <= 2e-9
                         and cal["negative_truncation"] is True)
            dump(ROOT / "runtime_projection.json", projection)
            print("Projection", json.dumps(projection, allow_nan=False), flush=True)
            if projection["grade"] == "STOP" and qualified:
                return
        total = DESIGN["chains"][name]["target"]
        progress(name, 0, total)
        cpu = 0.
        for count, cpu in sample(name, spent):
            progress(name, count, total)
        # Include already-completed checkpoint data when this process resumes at a completed stage.
        from analysis import read_chain
        _, metas = read_chain(name, burn=False)
        spent += metas[-1]["total_cpu"] if metas else cpu
    print(f"preflight ended, measured numerical stages: {spent:.3f} CPU s", flush=True)


if __name__ == "__main__":
    run()
