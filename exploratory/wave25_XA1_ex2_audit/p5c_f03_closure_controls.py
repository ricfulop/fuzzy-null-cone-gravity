"""X-A1-Ex2 audit P5c: F03 closure controls, ready to run on a future @vertex D07 commit.

F03 (report.md) says the producer's handoff neither binds nor replays the T3 remainder evidence. P5c turns the F03
peer controls into one harness:
- @swift-vertex #5426: K_tot_ub set to 0, and the K4 block deleted.
- #5440: B_cut 500 -> 501.
- #5456: B_cut 500 -> 1000.
- #5447: x0 1/10 -> 1/5.
- #5462: L_cut 200 -> 199, and L_cut -> true.
- P5b: certified_C_J1_ub -> 0.1.

Each control starts from a fresh git archive of the target folder at TARGET_COMMIT and edits one E2 result field. It
then runs the target's own `reproduce.py --write-handoff` and `--check`. Target code runs only inside the scratch copy.
A control is DETECTED if either call fails or the regenerated overall verdict is no longer the PASS string.

F03 closes when the baseline passes and every control is detected. At 6503cf13 the expected result is
baseline_ok = true with all eight controls undetected; that is the F03 evidence this harness reproduces.

Run: PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 nice -n 19 uv run --isolated --no-project python \
         p5c_f03_closure_controls.py <scratch_dir> [TARGET_COMMIT] [results_name]
"""
import io
import json
import os
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
TOP = Path(subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True, text=True,
                          check=True).stdout.strip())
TP = "exploratory/wave25_XA1_ex2_beta_g2_cert"
E2 = "results/e2_allspin_certification.json"
UV = ["uv", "run", "-q", "--isolated", "--no-project", "--with", "python-flint==0.9.0", "--with", "mpmath",
      "--with", "numpy", "python", "-B", "-E", "-s", "-W", "error", "reproduce.py"]
PASS = "EX2_UNCONDITIONAL_CERTIFIED_G3_PASS"
RAY, CH = "pi/2", "ig1"


def fresh(root, tag, commit):
    d = root / tag
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    raw = subprocess.run(["git", "archive", commit, TP], cwd=TOP, capture_output=True, check=True).stdout
    with tarfile.open(fileobj=io.BytesIO(raw)) as tf:
        tf.extractall(d, filter="data")
    return d / TP


def edit_e2(t, fn):
    p = t / E2
    data = json.loads(p.read_text())
    fn(data)
    p.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def t3(d):
    return d["rays"][RAY]["T3"][CH]


def ktot_zero(d):
    t3(d)["K4_and_growth"]["K_tot_ub"] = 0.0


def k4_deleted(d):
    del t3(d)["K4_and_growth"]


def bcut(v):
    def f(d):
        for ch in ("ig1", "ig2"):
            d["rays"][RAY]["T3"][ch]["tail_ge_Bcut"]["B_cut"] = v
    return f


def x0_fifth(d):
    d["rays"][RAY]["T2"]["x0_ig1"] = "1/5"


def lcut(v):
    def f(d):
        d["L_cut"] = v
        d["rays"][RAY]["R_low"]["L_cut"] = v
    return f


def cj1(d):
    d["certified_C_J1_ub"] = 0.1


CONTROLS = {"baseline": None,
            "5426_K_tot_ub_zero": ktot_zero, "5426_K4_deleted": k4_deleted,
            "5440_B_cut_501": bcut(501), "5456_B_cut_1000": bcut(1000),
            "5447_x0_one_fifth": x0_fifth,
            "5462_L_cut_199": lcut(199), "5462_L_cut_true": lcut(True),
            "p5b_certified_C_J1_ub_0p1": cj1}


def main():
    root = Path(sys.argv[1]).resolve()
    commit = sys.argv[2] if len(sys.argv) > 2 else "6503cf13"
    name = sys.argv[3] if len(sys.argv) > 3 else "p5c_results.json"
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1")
    rows = {}
    for tag, fn in CONTROLS.items():
        t = fresh(root, tag, commit)
        if fn:
            edit_e2(t, fn)
        w = subprocess.run(UV + ["--write-handoff"], cwd=t, capture_output=True, text=True, env=env)
        c = subprocess.run(UV + ["--check"], cwd=t, capture_output=True, text=True, env=env) if w.returncode == 0 else None
        verdict = None
        if w.returncode == 0:
            verdict = json.loads((t / "wave25_handoff.json").read_text())["verdict"]["overall_verdict"]
        tail = (w.stderr if w.returncode else (c.stderr if c is not None and c.returncode else "")) or ""
        detected = w.returncode != 0 or (c is not None and c.returncode != 0) or verdict != PASS
        rows[tag] = {"write_rc": w.returncode, "check_rc": c.returncode if c is not None else None,
                     "verdict": verdict, "detected": bool(detected),
                     "error_tail": [e[:200] for e in tail.strip().splitlines()[-1:]]}
        print(tag, rows[tag], flush=True)
    base = rows["baseline"]
    baseline_ok = base["write_rc"] == 0 and base["check_rc"] == 0 and base["verdict"] == PASS
    undetected = sorted(k for k, v in rows.items() if k != "baseline" and not v["detected"])
    out = {"schema": "wave25_XA1_ex2_audit_p5c_v1", "target_commit": commit, "controls": rows,
           "baseline_ok": baseline_ok, "undetected": undetected,
           "f03_closed": baseline_ok and not undetected}
    (HERE / name).write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "controls"}, indent=1))


if __name__ == "__main__":
    main()
