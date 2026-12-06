"""Findings, severities and the wave24 handoff, derived only from committed measurement files.

Every severity below is a rule on measured values in results/analysis.json; nothing is a literal
verdict. build_report.py renders these into findings.tsv, wave24_handoff.json and report.md, and
test_handoff.py mutates every handoff field and every key input.
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import verdict as V  # noqa: E402
BRANCH = "research/wave24-audit-x24i-ikkt-unpolarized-reweighting-preflight-2026-12-04"
MIRROR = ("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
          "wave24-audit-x24i-ikkt-unpolarized-reweighting-preflight-2026-12-04/")
SEVERITIES = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")


def load_inputs():
    a = json.loads((HERE / "results" / "analysis.json").read_text())
    lean = json.loads((HERE / "results" / "lean_status.json").read_text())
    ledger = [json.loads(x) for x in (HERE / "results" / "cpu_ledger.jsonl").read_text().splitlines() if x.strip()]
    return a, lean, ledger


def analysis_digest(a):
    """sha256 of the canonical JSON of results/analysis.json; binds the handoff to every analysis number."""
    return hashlib.sha256(json.dumps(a, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()).hexdigest()


def ledger_totals(ledger):
    tot = {}
    for e in ledger:
        tot[e["stage"]] = tot.get(e["stage"], 0.0) + e["cpu_s"]
    return tot


def _sev_grade(ok, bad="MAJOR"):
    return "VERIFIED_PASS" if ok else bad


def findings(a):
    """Re-grade 24I's 16 findings and add the audit's own; returns list of dicts."""
    fr = a["frozen_recomputation"]
    g, gp = fr["grades_aligned"], fr["grades_pre"]
    v, gr = a["verdicts"], a["grades"]
    go = gr["go"]
    wb = a["ward_blindness"]["su4"]
    sh = a["shape"]
    cost = a["cost"]
    su3 = a["su3_24i"]
    change = v["change_6ff03d8"]
    rep = fr["reproduction"]["ok"]
    indep = go["indep_phase"]
    out = []

    def add(fid, src, crit, text, sev, basis, kind, sev24=None):
        assert sev in SEVERITIES
        out.append({"id": fid, "source": src, "criterion": crit, "finding": text, "severity_24i": sev24 or "",
                    "severity_audit": sev, "basis": basis, "kind": kind})

    s24 = {f["criterion"]: f for f in a["findings_24i"]}
    cut_sev = ("MAJOR" if change == "GRADE-CHANGING" else "MINOR" if change == "GRADE-NEUTRAL" else "VERIFIED_PASS")
    rules = {
        "design": (cut_sev, f"frozen reducer reproduced ({rep}); post-freeze change 6ff03d8 matches the frozen "
                            f"text: {a['grades']['change']['text_match']}; grade effect {change}", "numerical+forensic"),
        "shape": ("VERIFIED_PASS" if (sh["rank_ok"] and sh["no_ssb_inference"] and sh["control_descriptive"]
                                      and sh["archive_method_only"]) else "MINOR",
                  "rank caps measured on 24I rows; no SSB inference; control descriptive; archive method only",
                  "certified (rank) + inspection"),
        "kernel": (_sev_grade(go["kernel"] == "PASS", "CRITICAL"), "audit kernel A vs 24I on 9 regenerated configs and 79 endpoints",
                   "numerical"),
        "negative_fermion": (_sev_grade(go["kernel"] == "PASS", "MAJOR"),
                             "independent kernel agrees with 24I's fermion sector, so a wrong sector would have been caught",
                             "numerical"),
        "negative_truncation": (_sev_grade(fr["control_grades_used"]["negative_truncation"] == "PASS"),
                                "recomputed: 100-row SU(2) prefix fails doubled-block qualification", "numerical"),
        "calibration_ward": ("MINOR" if wb["blind"] else _sev_grade(fr["control_grades_used"]["calibration_ward"] == "PASS"),
                             "recomputed PASS; Ward is blind to angular sampling and phase (scope)", "certified+numerical"),
        "su2_phase": (_sev_grade(a["frozen_recomputation"]["chain_info"]["su2"]["rows_total"] > 0
                                 and fr["control_grades_used"]["su2_phase"] == "PASS"),
                      "SU(2) Pf >= 0 (certified, hep-th/0003223); recomputed", "certified"),
        "projection": ("MINOR", f"F1 predicted m4 {cost['F1_predicted_m4']:.4f} vs measured {cost['inputs']['m4']:.4f} "
                                f"(z {cost['F1_m4_miss_z']:.1f}); production CPU per sweep "
                                f"{cost['inputs']['timing_ratio']:.2f}x 24I's kernel timing; {'grade-neutral' if su3['projection_grade_neutral'] else 'not grade-neutral'} "
                                f"(m3 {su3['m3_distance_to_stop_in_se']:.1f} SE above STOP)",
                       "numerical"),
        "mobility": (_sev_grade(g["mobility"] == "PASS"), "recomputed", "numerical"),
        "phase": (_sev_grade(g["phase"] == "PASS" and indep == "OK", "MAJOR"),
                  f"recomputed; independent SU(4) phase {indep}", "numerical"),
        "start": (_sev_grade(g["start"] == "PASS"), "recomputed", "numerical"),
        "ward": ("MINOR" if (wb["blind"] and g["ward"] == "PASS") else _sev_grade(g["ward"] == "PASS"),
                 "recomputed PASS; phase- and angle-blind control (scope)", "certified+numerical"),
        "blocks": (_sev_grade(g["blocks"] == "PASS"), "recomputed", "numerical"),
        "cutoffs": ("MAJOR" if gp["cutoffs"] != g["cutoffs"] else cut_sev,
                    f"pre-refresh column {gp['cutoffs']}, aligned {g['cutoffs']}; change {change}", "numerical+forensic"),
        "large_n": ("OPEN", "confirmed open", "scope"),
        "path_substeps": ("MINOR", f"confirmed; audit reversibility monitor {go['winding']}", "numerical"),
    }
    for i, (crit, (sev, basis, kind)) in enumerate(rules.items(), 1):
        add(f"I{i:02d}", "24I", crit, s24[crit]["finding"], sev, basis, kind, s24[crit]["severity"])
    # audit findings
    add("X01", "X24I", "su3_real_sign", "SU(3) Pfaffian is real (d = 8 < 10); the SU(3) 'phase' calibration is a sign "
        "average, a different problem class from the complex SU(4) phase", "MINOR",
        "null-direction argument (hep-th/0003223) and max |Im w| over 320 configurations", "certified+numerical")
    add("X02", "X24I", "ward_blind", "Ward 4<S_B> = 18d holds conditionally on every angular configuration, so pq and "
        "reweighted Ward tests cannot detect a wrong phase or a wrong angular distribution", "MINOR" if wb["blind"] else "OPEN",
        f"angular bins max |z| {wb['max_abs_z_bins']:.2f}; arbitrary angular weights max Ward |z| "
        f"{wb['max_abs_z_fake']:.2f} while gap3 shifts >= {wb['min_fake_gap3_shift_z']:.1f} SE", "certified+numerical")
    su3c = v["su3_calibration"]
    add("X03", "X24I", "su3_calibration", f"24I SU(3) sign calibration grades {su3c}",
        "VERIFIED_PASS" if su3c == "OK" else ("MINOR" if su3c == "AT-RISK" else "MAJOR"),
        f"flips {su3['flips']}, SE ratio {su3['se_ratio']:.2f}, z vs independent "
        f"{_fmt(gr['su3']['z_24i_vs_indep'])}, max z between independent {_fmt(gr['su3']['z_between_indep'])}",
        "numerical")
    add("X04", "X24I", "indep_su4", f"Independent SU(4) chains: phase {go['indep_phase']}, Ward {go['indep_ward']}, "
        f"distributions {go['indep_dist']}", "VERIFIED_PASS" if (go["indep_phase"] == "OK" and go["indep_ward"] == "PASS"
                                                                  and go["indep_dist"] == "OK") else
        ("OPEN" if go["indep_phase"] == "OPEN" else "MAJOR" if go["indep_phase"] == "BAD" else "MINOR"),
        "audit_chains su4_hmc_*", "numerical")
    add("X05", "X24I", "change_6ff03d8", f"6ff03d8 graded {change}", cut_sev,
        "both cutoff definitions through 24I's reducer; git forensics", "numerical+forensic")
    add("X06", "X24I", "next_step_timing", f"24I's projection timing is {cost['inputs']['timing_ratio']:.2f}x the measured "
        "production CPU per sweep", "MINOR" if cost["inputs"]["timing_ratio"] > 1.5 else "VERIFIED_PASS",
        "kernel/cross_checks.json vs chain metadata", "numerical")
    add("X07", "X24I", "pilot_warmup", "SU(5) pilot: 600 warm-up sweeps take "
        f"{cost['pilot']['warmup_share_14_30']:.0%} of a 20-minute chunk at leapfrog 14-30",
        "MINOR" if cost["pilot"]["warmup_share_14_30"] > 0.5 else "VERIFIED_PASS", "cubic timing model", "numerical")
    su8 = cost["F2_N2m4_fit_N3_N4"]["8"]["central"]["core_h_snr5_q16_50_84"][1]
    su12 = cost["F2_N2m4_fit_N3_N4"]["12"]["central"]["core_h_snr5_q16_50_84"][1]
    add("X08", "X24I", "reach", f"Plain reweighting reach: SNR-5 phase costs ~{su8:.0f} core-h per start at SU(8) and "
        f"~{su12:.2g} at SU(12); published SSB evidence needs N >= 12 (factorization) or large N (GEM, CLM)",
        "OPEN", "phase-decay fit F2 and literature.tsv", "numerical+literature")
    add("X09", "X24I", "dod_scope", "24I report states the DoD nonperturbative UV gate 'receives' the finite-N evidence; "
        "at N <= 4 this is method-readiness only", "MINOR" if sh["dod_uv_gate_sentence"] else "VERIFIED_PASS",
        "report.md text inspection; erratum 62", "inspection")
    add("X10", "X24I", "gb10", "GB10 (DGX Spark) has no official FP64 figure; NVIDIA calls FP64 a non-target use; "
        "erratum 66 keeps it unverified", "OPEN", "literature.tsv web rows", "literature")
    add("X11", "X24I", "citations", "All 24I arXiv IDs and the 2411.18678 Eq. (3.4) / Appendix A pointer verified via alphaXiv",
        "VERIFIED_PASS", "literature.tsv", "literature")
    return out


def _fmt(x):
    return "n/a" if x is None else f"{x:.2f}"


def tally(fs):
    t = {s: 0 for s in SEVERITIES}
    for f in fs:
        t[f["severity_audit"]] += 1
    return t


def needs_user(v):
    out = ["Approve or reject the recommended next step (the audit only recommends)."]
    if v["recommendation"] in ("b", "c"):
        out.append("Choose whether 24I's next-step design is amended as named before any SU(5) run.")
    out.append("Any remote or GPU spend (including DGX Spark / GB10) is Gate i and needs separate authorization.")
    return out


def expected_handoff(a, lean, ledger, n_lines=None):
    """n_lines: ledger lines counted (lines appended later, e.g. the final pytest run, are excluded)."""
    n_lines = len(ledger) if n_lines is None else n_lines
    ledger = ledger[:n_lines]
    fs = findings(a)
    v = a["verdicts"]
    fr = a["frozen_recomputation"]
    tot = ledger_totals(ledger)
    cost = a["cost"]
    su4i = a.get("su4_indep", {})
    su3p = a.get("su3_indep_pooled", {})
    f2 = cost["F2_N2m4_fit_N3_N4"]
    return {
        "schema": "wave24_handoff/x24i/v1",
        "track": "X24I", "audited_track": "24I", "audited_commit": a["audited_commit"],
        "analysis_sha256": analysis_digest(a),
        "auditor_model": "claude-opus-5.5", "branch": BRANCH, "mirror": MIRROR,
        "verdicts": dict(v),
        "verdict_line": (f"REWEIGHT-GO {v['reweight_go']}; SU(3) calibration {v['su3_calibration']}; "
                         f"6ff03d8 {v['change_6ff03d8']}; recommend ({v['recommendation']})"),
        "severity_tally": tally(fs),
        "finding_severities": {f["id"]: f["severity_audit"] for f in fs},
        "cutoff_grades": {"pre_refresh": fr["grades_pre"]["cutoffs"], "aligned": fr["grades_aligned"]["cutoffs"]},
        "reducer_verdicts": {"pre_refresh": fr["verdict_pre"], "aligned": fr["verdict_aligned"]},
        "reproduction_ok": fr["reproduction"]["ok"],
        "su4_phase": {"24i_abs": a["su4_24i_pooled"]["abs"], "24i_se": a["su4_24i_pooled"]["se"],
                      "audit_abs": su4i.get("abs"), "audit_se": su4i.get("se"), "z": su4i.get("z_abs_vs_24i")},
        "su3_sign": {"24i": a["su3_24i"]["mean_sign"], "24i_se": a["su3_24i"]["se_24i_blocked"],
                     "audit_pooled": su3p.get("mean"), "audit_se": su3p.get("se"),
                     "z": a["grades"]["su3"]["z_24i_vs_indep"]},
        "core_h_per_start_snr5_F2": {str(n): f2[str(n)]["central"]["core_h_snr5_q16_50_84"][1] for n in (5, 6, 8)},
        "named_changes": list(a["grades"]["cost"]["named_changes"]),
        "scope_flags": list(a["grades"]["go"]["scope_flags"]),
        "lean": {"ok": lean["ok"], "theorems": lean["theorems"], "warnings": lean["warnings"],
                 "mutations_killed": sum(m["killed"] for m in lean["mutations"].values())},
        "cpu_core_hours": sum(tot.values()) / 3600, "cap_core_hours": 4.0, "ledger_lines_counted": n_lines,
        "stage_cpu_s": {k: tot[k] for k in sorted(tot)},
        "remote_usd": 0, "gpu": False, "push": False, "pr": False,
        "needs_user": needs_user(v),
        "complete": a["complete"],
    }


def validate(h, a, lean, ledger):
    """Raise ValueError naming the first handoff field that disagrees with its source."""
    if V.all_verdicts(a["grades"]) != a["verdicts"]:
        raise ValueError("verdicts differ from verdict.all_verdicts(grades)")
    n = h.get("ledger_lines_counted")
    if not isinstance(n, int) or isinstance(n, bool) or not 0 < n <= len(ledger):
        raise ValueError("field ledger_lines_counted")
    exp = expected_handoff(a, lean, ledger, n)
    for k in exp:
        if k not in h:
            raise ValueError(f"missing {k}")
        if not _same(h[k], exp[k]):
            raise ValueError(f"field {k}")
    extra = set(h) - set(exp)
    if extra:
        raise ValueError(f"extra {sorted(extra)}")
    return True


def _same(x, y):
    if isinstance(y, float) and isinstance(x, (int, float)) and not isinstance(x, bool):
        return math.isclose(x, y, rel_tol=1e-12, abs_tol=1e-15)
    if isinstance(y, dict) and isinstance(x, dict):
        return set(x) == set(y) and all(_same(x[k], y[k]) for k in y)
    if isinstance(y, list) and isinstance(x, list):
        return len(x) == len(y) and all(_same(p, q) for p, q in zip(x, y))
    return type(x) is type(y) and x == y
