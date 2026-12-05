"""X-A1-Ex2 audit P5c: F03 closure controls, ready to run on a future @vertex D07 commit.

F03 (report.md) says the producer's handoff neither binds nor replays the T3 remainder evidence. P5c turns the F03
peer controls into one harness:
- @calcite #5426: K_tot_ub set to 0, and the K4 block deleted; plus K_tot_ub -> 999.0 (excess direction, @argon #9173).
- @calcite #5440: B_cut 500 -> 501 (pi/2, both channels).
- @pumice #5456: B_cut 500 -> 1000, on pi/2 both channels and on pi ig2 alone (the #5456 single channel, #9173).
- @calcite #5447: x0 1/10 -> 1/5.
- @calcite #5462: L_cut 200 -> 199, and L_cut -> true.
- P5b: certified_C_J1_ub -> 0.1.
(@swift-vertex #5488 independently corroborated the six #54xx controls.)

A second group, TAIL_IR (@argon #9173), covers the tail floor and IR-cutoff evidence: P5b tail c0_eff x10 on pi,
P5b/@pumice #5404 doubled pi b_hmrv/nu ceilings, and @pumice #5437 doubled pi b_tilde_max/b_hmrv_max. It is
reported as tail_ir_closed and does not enter f03_closed.

Per control the harness records failure_stage (write_handoff, check, verdict_downgrade, or null when undetected) and
failure_reason, read from the final exception line (stderr, or stdout when stderr is empty), plus the last two
non-frame lines with the scratch path redacted (@calcite #9186). Reasons: custody_digest (design_gate.json modified,
SHA/digest mismatch); evidence reasons scalar_dyadic_mismatch, join_split_mismatch, gate_value_mismatch, type_check,
missing_block, replay_mismatch, numeric_guard, verdict_downgrade; and unclassified for empty or unrelated text.
failure_class is custody_digest, evidence_check or unclassified. Two POSITIVE controls (a design_gate.json custody
tamper and the #3552(2) string flag) must give custody_digest and type_check; they set classifier_ok.
v3 (@calcite #9258, @basalt #9256): the "pinned" word no longer counts as custody; f03_closed also needs classifier_ok
and an evidence_check class on every F03 row; scalar_dyadic_only lists rows that stopped at scalar/dyadic consistency,
which this harness does not count as numerical-margin coverage (scalar-only edits; see @pumice #9252 for coherent
scalar+dyadic edits).

Each control starts from a fresh git archive of the target folder at TARGET_COMMIT and edits one result field (E2 or E3). It
then runs the target's own `reproduce.py --write-handoff` and `--check`. Target code runs only inside the scratch copy.
A control is DETECTED if either call fails or the regenerated overall verdict is no longer the PASS string.

F03 closes when the baseline passes, classifier_ok holds and every F03 control is detected as evidence_check. At 6503cf13 the expected result is
baseline_ok = true with all ten F03 controls undetected; that is the F03 evidence this harness reproduces.

Run: PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 nice -n 19 uv run --isolated --no-project python \
         p5c_f03_closure_controls.py <scratch_dir> [TARGET_COMMIT] [results_name]
"""
import io
import json
import os
import re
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


E3 = "results/e3_g3_sm_upgrade.json"


def edit(t, rel, fn):
    p = t / rel
    data = json.loads(p.read_text())
    fn(data)
    p.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def t3(d, ray=RAY, ch=CH):
    return d["rays"][ray]["T3"][ch]


def ktot(v):
    def f(d):
        t3(d)["K4_and_growth"]["K_tot_ub"] = v
    return f


def k4_deleted(d):
    del t3(d)["K4_and_growth"]


def bcut(v, ray=RAY, chans=("ig1", "ig2")):
    def f(d):
        for ch in chans:
            d["rays"][ray]["T3"][ch]["tail_ge_Bcut"]["B_cut"] = v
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


def c0x10(d):
    for ch in ("ig1", "ig2"):
        t3(d, "pi", ch)["tail_ge_Bcut"]["c0_eff_quadratic_lb"] *= 10


def double_ir(keys, mins):
    def f(d):
        ir = d["g1c_ir_cutoffs_H0_over_me"]["pi"]
        for ch in ("ig1", "ig2"):
            for k in keys:
                ir["channels"][ch][k] *= 2
        for k in mins:
            ir[k] *= 2
    return f


F03 = {"5426_K_tot_ub_zero": (E2, ktot(0.0)), "5426_K4_deleted": (E2, k4_deleted),
       "5426_K_tot_ub_999": (E2, ktot(999.0)),
       "5440_B_cut_501": (E2, bcut(501)), "5456_B_cut_1000": (E2, bcut(1000)),
       "5456_pi_ig2_B_cut_1000": (E2, bcut(1000, "pi", ("ig2",))),
       "5447_x0_one_fifth": (E2, x0_fifth),
       "5462_L_cut_199": (E2, lcut(199)), "5462_L_cut_true": (E2, lcut(True)),
       "p5b_certified_C_J1_ub_0p1": (E2, cj1)}
TAIL_IR = {"p5b_tail_c0_eff_x10_pi": (E2, c0x10),
           "5404_double_pi_bhmrv": (E3, double_ir(("b_hmrv_max_lb", "nu_all_x_ceiling_lb"),
                                                  ("min_b_hmrv_max_lb", "min_nu_all_x_ceiling_lb"))),
           "5437_double_pi_btilde_bhmrv": (E3, double_ir(("b_tilde_max_lb", "b_hmrv_max_lb"),
                                                         ("min_b_hmrv_max_lb",)))}
# Classifier sanity: one custody tamper (design_gate.json bytes change, caught by FROZEN_DESIGN_GATE_SHA256) and one
# evidence tamper (#3552(2) string flag). They must be detected with the stated class; they enter no verdict.
POSITIVE = {"pos_custody_design_gate_tamper": ("design_gate.json", lambda d: d.__setitem__("p5c_tamper", True)),
            "pos_evidence_string_flag": (E2, lambda d: d["rays"][RAY].__setitem__("t3_ig1_certified", "false"))}
POS_EXPECT = {"pos_custody_design_gate_tamper": "custody_digest", "pos_evidence_string_flag": "type_check"}
CONTROLS = {"baseline": None, **F03, **TAIL_IR, **POSITIVE}
REASONS = [("custody_digest", r"design_gate\.json modified|\bSHA(-?256)? mismatch|digest mismatch"),
           ("scalar_dyadic_mismatch", r"disagrees with dyadic"),
           ("join_split_mismatch", r"join mismatch|split mismatch"),
           ("gate_value_mismatch", r"mismatches frozen gate"),
           ("type_check", r"Expected native"),
           ("missing_block", r"missing \S+ block"),
           ("replay_mismatch", r"replay mismatch|disagrees with|binding"),
           ("numeric_guard", r"below exact bound|exceed|margin|drift|bound|floor|witness|fail")]


def classify(stage, last):
    if stage is None:
        return None, None
    if stage == "verdict_downgrade":
        return "verdict_downgrade", "evidence_check"
    for name, pat in REASONS:
        if last and re.search(pat, last, re.I):
            return name, "custody_digest" if name == "custody_digest" else "evidence_check"
    return "unclassified", "unclassified"


def main():
    root = Path(sys.argv[1]).resolve()
    commit = sys.argv[2] if len(sys.argv) > 2 else "6503cf13"
    name = sys.argv[3] if len(sys.argv) > 3 else "p5c_results.json"
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1")
    rows = {}
    for tag, spec in CONTROLS.items():
        t = fresh(root, tag, commit)
        if spec:
            edit(t, *spec)
        w = subprocess.run(UV + ["--write-handoff"], cwd=t, capture_output=True, text=True, env=env)
        c = subprocess.run(UV + ["--check"], cwd=t, capture_output=True, text=True, env=env) if w.returncode == 0 else None
        verdict = None
        if w.returncode == 0:
            verdict = json.loads((t / "wave25_handoff.json").read_text())["verdict"]["overall_verdict"]
        if w.returncode != 0:
            stage, tail = "write_handoff", w.stderr.strip() or w.stdout
        elif c.returncode != 0:
            stage, tail = "check", c.stderr.strip() or c.stdout
        elif verdict != PASS:
            stage, tail = "verdict_downgrade", ""
        else:
            stage, tail = None, ""
        frames = [e for e in (tail or "").replace(str(root), "<scratch>").strip().splitlines()
                  if not e.lstrip().startswith("File \"")]
        lines = [e[:240] for e in frames[-2:]]
        reason, cls = classify(stage, frames[-1] if frames else "")
        rows[tag] = {"group": "baseline" if spec is None else (
                     "F03" if tag in F03 else "TAIL_IR" if tag in TAIL_IR else "POSITIVE"),
                     "write_rc": w.returncode, "check_rc": c.returncode if c is not None else None,
                     "verdict": verdict, "detected": stage is not None, "failure_stage": stage,
                     "failure_reason": reason, "failure_class": cls, "error_tail": lines}
        print(tag, rows[tag], flush=True)
    base = rows["baseline"]
    baseline_ok = base["write_rc"] == 0 and base["check_rc"] == 0 and base["verdict"] == PASS
    undetected = sorted(k for k in F03 if not rows[k]["detected"])
    tail_undetected = sorted(k for k in TAIL_IR if not rows[k]["detected"])
    classifier_ok = (rows["pos_custody_design_gate_tamper"]["failure_class"] == "custody_digest"
                     and all(rows[k]["failure_reason"] == v for k, v in POS_EXPECT.items()))
    not_evidence = sorted(k for k in F03 if rows[k]["detected"] and rows[k]["failure_class"] != "evidence_check")
    tail_not_evidence = sorted(k for k in TAIL_IR if rows[k]["detected"] and rows[k]["failure_class"] != "evidence_check")
    out = {"schema": "wave25_XA1_ex2_audit_p5c_v3", "target_commit": commit, "controls": rows,
           "baseline_ok": baseline_ok, "classifier_ok": classifier_ok,
           "undetected": undetected, "f03_not_evidence_check": not_evidence,
           "f03_closed": baseline_ok and classifier_ok and not undetected and not not_evidence,
           "tail_ir_undetected": tail_undetected, "tail_ir_not_evidence_check": tail_not_evidence,
           "tail_ir_closed": baseline_ok and classifier_ok and not tail_undetected and not tail_not_evidence,
           "scalar_dyadic_only": sorted(k for k in {**F03, **TAIL_IR}
                                        if rows[k]["failure_reason"] == "scalar_dyadic_mismatch")}
    (HERE / name).write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "controls"}, indent=1))


if __name__ == "__main__":
    main()
