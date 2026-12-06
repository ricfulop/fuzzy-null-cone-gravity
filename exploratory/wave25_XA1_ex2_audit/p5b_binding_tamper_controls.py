"""X-A1-Ex2 audit P5b: result-to-verdict binding controls on isolated 6503cf13 copies (@krypton #3552, @pumice #5404).

Each control starts from a fresh git archive of the target folder, mutates one results JSON, then runs the target's own
`reproduce.py --write-handoff` followed by `--check` (target code runs only inside the scratch copy). A control is
DETECTED if either call fails or the regenerated overall verdict is no longer the full PASS string.
Controls: baseline; #3552(1) E3 conservative N_SM -> 0; #3552(2) E2 t3 flag -> string "false"; #5404 doubled pi
b_hmrv/nu ceilings; tail floor c0_eff x10 on pi; E2 finite-T3 margin -> -1 with flags unchanged; E2 certified_C_J1_ub
-> 0.1; and #3625's inward decimal (does the copy still carry 69.45664269384976 for pi/2 ig2).
Run: PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project python p5b_binding_tamper_controls.py <scratch>
     [TARGET_COMMIT (default 6503cf13)] [results_name (default p5b_results.json)]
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
TC, TP = "6503cf13", "exploratory/wave25_XA1_ex2_beta_g2_cert"
UV = ["uv", "run", "-q", "--isolated", "--no-project", "--with", "python-flint==0.9.0", "--with", "mpmath",
      "--with", "numpy", "python", "-B", "-E", "-s", "-W", "error", "reproduce.py"]
PASS = "EX2_UNCONDITIONAL_CERTIFIED_G3_PASS"


def fresh(root, tag):
    d = root / tag
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    raw = subprocess.run(["git", "archive", TC, TP], cwd=TOP, capture_output=True, check=True).stdout
    with tarfile.open(fileobj=io.BytesIO(raw)) as tf:
        tf.extractall(d, filter="data")
    return d / TP


def edit(path, fn):
    data = json.loads(path.read_text())
    fn(data)
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def t_nsm0(t):
    e = t / "results/e3_g3_sm_upgrade.json"

    def f(d):
        g = d["scales"]["M_eq_me_primary"]["g3_certified_pi2"]
        g["N_SM_max_conservative_upper"] = 0.0
        g["species_bounds"]["conservative_g2_total_beta_lo"]["N_SM_max_upper"] = 0.0
    edit(e, f)


def t_strflag(t):
    edit(t / "results/e2_allspin_certification.json", lambda d: d["rays"]["pi/2"].__setitem__("t3_ig1_certified", "false"))


def t_double_bhmrv(t):
    def f(d):
        ir = d["g1c_ir_cutoffs_H0_over_me"]["pi"]
        for ch in ("ig1", "ig2"):
            ir["channels"][ch]["b_hmrv_max_lb"] *= 2
            ir["channels"][ch]["nu_all_x_ceiling_lb"] *= 2
        ir["min_b_hmrv_max_lb"] *= 2
        ir["min_nu_all_x_ceiling_lb"] *= 2
    edit(t / "results/e3_g3_sm_upgrade.json", f)


def t_c0x10(t):
    def f(d):
        for ch in ("ig1", "ig2"):
            d["rays"]["pi"]["T3"][ch]["tail_ge_Bcut"]["c0_eff_quadratic_lb"] *= 10
    edit(t / "results/e2_allspin_certification.json", f)


def t_finite_neg(t):
    def f(d):
        d["rays"]["pi/2"]["T3"]["ig1"]["finite_0_18"]["min_full_expr_lb"] = -1.0
    edit(t / "results/e2_allspin_certification.json", f)


def t_cj1(t):
    edit(t / "results/e2_allspin_certification.json", lambda d: d.__setitem__("certified_C_J1_ub", 0.1))


CONTROLS = {"baseline": None, "3552_1_nsm_zero": t_nsm0, "3552_2_string_false": t_strflag,
            "5404_double_pi_bhmrv": t_double_bhmrv, "tail_c0_eff_x10_pi": t_c0x10,
            "finite_T3_margin_negative": t_finite_neg, "certified_C_J1_ub_0p1": t_cj1}


def main():
    global TC
    root = Path(sys.argv[1]).resolve()
    TC = sys.argv[2] if len(sys.argv) > 2 else TC
    name = sys.argv[3] if len(sys.argv) > 3 else "p5b_results.json"
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1")
    rows = {}
    for tag, fn in CONTROLS.items():
        t = fresh(root, tag)
        if fn:
            fn(t)
        w = subprocess.run(UV + ["--write-handoff"], cwd=t, capture_output=True, text=True, env=env)
        c = subprocess.run(UV + ["--check"], cwd=t, capture_output=True, text=True, env=env) if w.returncode == 0 else None
        verdict = None
        if w.returncode == 0:
            verdict = json.loads((t / "wave25_handoff.json").read_text())["verdict"]["overall_verdict"]
        err = (w.stderr or "").strip().splitlines()[-1:] if w.returncode else []
        detected = w.returncode != 0 or (c is not None and c.returncode != 0) or verdict != PASS
        rows[tag] = {"write_rc": w.returncode, "check_rc": c.returncode if c else None, "verdict": verdict,
                     "detected": bool(detected), "error_tail": [e[:200] for e in err]}
        print(tag, rows[tag], flush=True)
    e2 = json.loads((root / "baseline" / TP / "results/e2_allspin_certification.json").read_text())
    shipped = e2["rays"]["pi/2"]["T3"]["ig2"]["tail_ge_Bcut"]["c0_eff_quadratic_lb"]
    out = {"schema": "wave25_XA1_ex2_audit_p5b_v1", "target_commit": TC, "controls": rows,
           "baseline_ok": rows["baseline"]["write_rc"] == 0 and rows["baseline"]["check_rc"] == 0
           and rows["baseline"]["verdict"] == PASS,
           "undetected": sorted(k for k, v in rows.items() if k != "baseline" and not v["detected"]),
           "issue_3625_pi2_ig2_c0_eff_shipped": repr(shipped),
           "issue_3625_inward_decimal_still_shipped": repr(shipped) == "69.45664269384976"}
    (HERE / name).write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "controls"}, indent=1))


if __name__ == "__main__":
    main()
