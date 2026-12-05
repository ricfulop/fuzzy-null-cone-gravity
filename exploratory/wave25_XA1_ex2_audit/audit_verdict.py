"""X-A1-Ex2 audit closeout: evidence reducer, severity ledger and verdict under the frozen design_gate rules.

Verdict classes are the frozen ones (design_gate.json verdict_rules):
  any CRITICAL -> AUDIT_REFUTED; else any MAJOR -> AUDIT_FINDINGS_MAJOR; else any MINOR or INFO -> AUDIT_CONFIRMED_WITH_NOTES;
  else AUDIT_CONFIRMED. If any required evidence check fails, the verdict is AUDIT_INCOMPLETE and nothing is graded.
Evidence is read from the committed probe results (strict JSON, native bools required). Peer board posts are cited
in the ledger as corroboration; the verdict depends only on the audit's own results files.
Run: PYTHONDONTWRITEBYTECODE=1 uv run --isolated --no-project python audit_verdict.py
"""
import json
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
FROZEN = ("AUDIT_CONFIRMED", "AUDIT_CONFIRMED_WITH_NOTES", "AUDIT_FINDINGS_MAJOR", "AUDIT_REFUTED")
SEVERITIES = ("CRITICAL", "MAJOR", "MINOR", "INFO")
P3E2B_KEYS = {"pi/2:ig1", "pi/2:ig2", "pi:ig1", "pi:ig2"}
P3E2E_ROWS = {"s1_th0_19/50": (Fraction(7, 240), Fraction(35, 1000)), "s1_th0_2/3": (Fraction(7, 240), Fraction(35, 1000)),
              "s2_th0_19/50": (Fraction(3367, 240), Fraction(163, 10)), "s2_th0_2/3": (Fraction(3367, 240), Fraction(163, 10))}
E3_COVER_KEYS = {"N_cons", "N_tight", "kstar", "neg"}
E3_REL_KEYS = E3_COVER_KEYS | {"ratio"}
P5B_CONTROLS = {"baseline", "3552_1_nsm_zero", "3552_2_string_false", "5404_double_pi_bhmrv", "tail_c0_eff_x10_pi",
                "finite_T3_margin_negative", "certified_C_J1_ub_0p1"}
P5B_PASS = "EX2_UNCONDITIONAL_CERTIFIED_G3_PASS"
EXPECTED_UNDETECTED = ["5404_double_pi_bhmrv", "certified_C_J1_ub_0p1", "tail_c0_eff_x10_pi"]


def strict_load(path):
    def hook(pairs):
        keys = [k for k, _ in pairs]
        if len(keys) != len(set(keys)):
            raise ValueError(f"duplicate key in {path.name}")
        return dict(pairs)

    def bad(c):
        raise ValueError(f"non-finite {c} in {path.name}")

    def finite_float(tok):
        v = float(tok)
        if v in (float("inf"), float("-inf")):
            raise ValueError(f"non-finite overflowing number {tok[:40]} in {path.name}")
        if v == 0 and Decimal(tok) != 0:
            raise ValueError(f"nonzero number {tok[:40]} underflows to zero in {path.name}")
        return v
    return json.loads(path.read_text(), object_pairs_hook=hook, parse_constant=bad, parse_float=finite_float)


def keyed_all(d, keys, pred):
    """Non-vacuous all(): the map must have exactly the expected keys and every value must pass."""
    return isinstance(d, dict) and set(d) == keys and all(pred(v) for v in d.values())


def is_true(v):
    return v is True


def lg_row_ok(row, r0, cap):
    """sup|r/u| over [0, theta0] must be a native finite float with exact r/u(0) <= M < cap (u = 0 is in the range)."""
    m = row.get("M_r_over_u_ub")
    return (type(m) is float and m == m and abs(m) != float("inf") and row.get("r_over_u_at_0") == str(r0)
            and r0 <= Fraction(m) < cap)


def _rc(v):
    return isinstance(v, int) and not isinstance(v, bool)


def p5b_raw_consistent(row):
    """Re-derive P5b's `detected` from the recorded exit codes and verdict with the producer's own predicate
    (p5b_binding_tamper_controls.py: detected = write_rc != 0 or check_rc != 0 or verdict != PASS; --check runs only
    after a successful --write-handoff, and the verdict is read only then)."""
    w, c, v = row.get("write_rc"), row.get("check_rc"), row.get("verdict")
    if not _rc(w):
        return False
    if w == 0:
        if not (_rc(c) and isinstance(v, str)):
            return False
    elif not (c is None and v is None):
        return False
    return row["detected"] is (w != 0 or (c is not None and c != 0) or v != P5B_PASS)


def p5b_baseline_ok(row):
    return row.get("write_rc") == 0 and row.get("check_rc") == 0 and row.get("verdict") == P5B_PASS \
        and row["detected"] is False


def _d(x):
    """Structural accessor: a results node must be a JSON object, else the check fails closed."""
    if not isinstance(x, dict):
        raise TypeError("expected a JSON object")
    return x


def _flag(R, stem, key):
    return is_true(_d(R[stem]).get(key))


def _p3e2e(R):
    doc = _d(R["p3e2e_results"])
    rows = _d(doc["rows"])
    return (set(rows) == set(P3E2E_ROWS) and all(lg_row_ok(_d(rows[k]), *P3E2E_ROWS[k]) for k in P3E2E_ROWS)
            and is_true(doc.get("pumice_5265_floor_matches")) and is_true(doc.get("pumice_5265_shift_matches")))


def _p4(R):
    p4 = _d(R["p4_results"])
    return (keyed_all(p4["E3_upper_bounds_cover_replay"], E3_COVER_KEYS, is_true)
            and keyed_all(p4["E3_vs_replay_rel"], E3_REL_KEYS, lambda v: type(v) is float and 0 <= v < 1e-14))


def _p5b(R):
    p5b = _d(R["p5b_results"])
    ctl = _d(p5b["controls"])
    if set(ctl) != P5B_CONTROLS or not all(isinstance(_d(v).get("detected"), bool) for v in ctl.values()):
        return False
    if not all(p5b_raw_consistent(v) for v in ctl.values()):
        return False
    derived = sorted(k for k, v in ctl.items() if k != "baseline" and v["detected"] is False)
    return (is_true(p5b.get("baseline_ok")) and p5b_baseline_ok(ctl["baseline"])
            and derived == p5b.get("undetected") == EXPECTED_UNDETECTED)


CHECKS = [("P1", "provenance", lambda R: _flag(R, "p1_results", "P1_pass")),
          ("P2", "table2_eq3p54", lambda R: _flag(R, "p2a_results", "all_rows_satisfy_3p54_to_print_precision")),
          ("P2", "e1_exact_layer", lambda R: _flag(R, "p2b_results", "P2b_pass")),
          ("P2", "e1_witnesses_numerical", lambda R: _flag(R, "p2c_results", "P2c_pass"))]
CHECKS += [("P3", k, (lambda k: lambda R: _flag(R, f"{k}_results", f"{k[:2].upper()}{k[2:]}_pass"))(k))
           for k in ("p3a", "p3b", "p3c0", "p3c", "p3d", "p3f", "p3e1", "p3e2a")]
CHECKS += [("P3", "p3e2b_probe_within", lambda R: keyed_all(_d(R["p3e2b_probe_results"])["summary"], P3E2B_KEYS,
                                                            lambda v: is_true(_d(v).get("within")))),
           ("P3", "p3e2c_lg_finding", lambda R: _flag(R, "p3e2c_results", "finding")),
           ("P3", "p3e2e_lg_constants", _p3e2e),
           ("P4", "e3_replay", _p4),
           ("P4", "b_hmrv_rounding_finding",
            lambda R: _d(R["p4_results"]).get("report_claim_b_hmrv_ge_3p649e25_holds") is False),
           ("P4", "tail_floors_b500", lambda R: _flag(R, "p4b_results", "P4b_pass")),
           ("P5", "target_isolated_6503cf13", lambda R: _flag(R, "p5a_results", "P5a_pass")),
           ("P5", "binding_controls", _p5b)]


def evidence(R):
    """Each entry: (probe, check name, bool). R maps results file stem -> parsed JSON. A missing file, missing key or
    wrong JSON type anywhere in a check fails that check closed instead of raising."""
    out = []
    for probe, name, fn in CHECKS:
        try:
            ok = fn(R) is True
        except (KeyError, TypeError, AttributeError, IndexError):
            ok = False
        out.append((probe, name, ok))
    return out


LEDGER = [
    {"id": "F01", "severity": "MAJOR", "probe": "P3", "status": "REPAIRED_BY_AUDIT",
     "title": "E2 T3 Liouville-Green series (_make_Q_series_coeffs) is not the channel-ODE potential",
     "detail": "s=1 drops (2k-1) and flips sign; s=2 uses (1-64/4^k) for (64/4^k-63). K_LG and K_Psi bounded the wrong "
               "functions. Corrected clean-room K_tot < 102.5 (K_LG < 34.76, K_Phi < 37.81, K_Psi < 29.93) clears 185.",
     "evidence": ["p3e2c_results.json", "p3e2d_kpsi_float_estimate.txt", "p3e2e_results.json", "#5090", "#5108", "#5124",
                  "#5128", "#5148", "#5157", "#5168", "#5218", "#5241", "#5275", "#5319", "#5337"]},
    {"id": "F02", "severity": "MAJOR", "probe": "P3", "status": "REPAIRED_BY_AUDIT",
     "title": "E2 LG residual sign at certify_ex2_allspin.py:1176 (lin - qv*Qv with stored -Q)",
     "detail": "The true residual is (Q''-Q'/u+Q/u^2)+qQ for either sign of Q; r/u(0) = 7/240 and 3367/240.",
     "evidence": ["p3e2e_results.json", "#5168", "#5184"]},
    {"id": "F03", "severity": "MAJOR", "probe": "P5", "status": "OPEN",
     "title": "Verdict grades T3 from E2 booleans without replaying or binding the remainder evidence",
     "detail": "Rebuild + --check pass with certified_C_J1_ub = 0.1, K_tot_ub = 0, the K4_and_growth record removed, or "
               "B_cut 500 -> 501 or 1000 (gap over the [18,500] finite band), pi/2 T2.x0_ig1 1/10 -> 1/5 or deleted, or "
               "L_cut 199 / true (spin 200 uncovered); the handoff records no K_tot. The grade can falsely pass on mutated "
               "coverage claims (no positivity counterexample at the archived partition).",
     "evidence": ["p5a_results.json", "p5b_results.json", "#5419", "#5426", "#5430", "#5440", "#5447", "#5456", "#5462"]},
    {"id": "F04", "severity": "MINOR", "probe": "P4", "status": "OPEN",
     "title": "report.md:74 rounds lower bounds up",
     "detail": "b_HMRV_max >= 3.649e25 printed; computed lower bound 3.648739e25 (pi). pi/2 7.124e25 vs 7.123571e25.",
     "evidence": ["p4_results.json", "#5339", "#5394"]},
    {"id": "F05", "severity": "MINOR", "probe": "P5", "status": "OPEN",
     "title": "Exported IR ceilings and E3 tail inputs are not bound to their derivation",
     "detail": "Doubled pi b_hmrv/nu (and b_tilde) exports and E2 c0_eff x10 rebuild to PASS; the overall verdict is "
               "unaffected but headline metrics are.",
     "evidence": ["p5b_results.json", "#5404", "#5437"]},
    {"id": "F06", "severity": "MINOR", "probe": "P5", "status": "OPEN",
     "title": "E2 -> E3 float serialization not directed",
     "detail": "pi/2 ig2 c0_eff 69.45664269384976 is 3.6e-15 above the Arb endpoint; plain float exports. No numerical "
               "impact (P4b floors exceed by ~7.7%).",
     "evidence": ["p5b_results.json", "p4b_results.json", "#3579", "#3625"]},
    {"id": "F07", "severity": "MINOR", "probe": "P2", "status": "OPEN",
     "title": "E1 attributes the psi_p4 drift (bug2) to print rounding",
     "detail": "psi4 of the printed rows is 11.6x-841x the print-rounding bound, so 'rounding' misattributes it.",
     "evidence": ["p2b_results.json"]},
    {"id": "I01", "severity": "INFO", "probe": "P4", "status": "NOTE",
     "title": "Stale comment 4 mu1 = +0.672540 (certify_g3_sm_and_ir.py:403); true value 463/700", "evidence": ["#5339", "#5394"]},
    {"id": "I02", "severity": "INFO", "probe": "P5", "status": "NOTE",
     "title": "Two target tests fall back without .git (gate show, ancestry); ancestry checked from the repo",
     "evidence": ["p5a_results.json"]},
    {"id": "I03", "severity": "INFO", "probe": "P2", "status": "NOTE",
     "title": "P2c witnesses are NUMERICAL (two routes); spread gate amended and disclosed; bug6 print-cell sensitivity",
     "evidence": ["p2c_results.json"]},
    {"id": "I04", "severity": "INFO", "probe": "P3", "status": "NOTE",
     "title": "Audit-side notes: P3b spot check casts to binary64 (#4229); r(1,1) := 1/2 scope (#4224); unitarity lemma "
              "|J| <= s^-2 for all l (#4594); key naming (#3839)", "evidence": ["p3b_results.json", "p3c_results.json"]},
    {"id": "I05", "severity": "INFO", "probe": "P3", "status": "NOTE",
     "title": "Audit self-corrections: tail bound a_k < 4/pi^(2k) (not 2/pi^(2k), #5090); pi b^3 C_inf reported 1.83; "
              "p3e2e float max should be exported outward if reused (#5319)", "evidence": ["#5124", "#5157", "#4875"]},
    {"id": "I06", "severity": "INFO", "probe": "P4", "status": "NOTE",
     "title": "Audit-supported stronger candidates (not target claims): b_HMRV >= 3.74e25 / 3.808e25 at H0/m_e; "
              "peer finite-spin K1 obstructions bracket the sufficient pi-ray cutoffs from above at b_tilde 3.8136e25 / "
              "3,527,000 / 7,599 (gap <= 0.15%)",
     "evidence": ["#5359", "#5363", "#5391", "#5448", "#5458", "#5467"]},
]


def verdict_from(ledger):
    sev = {s: sum(1 for f in ledger if f["severity"] == s) for s in SEVERITIES}
    if sev["CRITICAL"]:
        v = "AUDIT_REFUTED"
    elif sev["MAJOR"]:
        v = "AUDIT_FINDINGS_MAJOR"
    elif sev["MINOR"] or sev["INFO"]:
        v = "AUDIT_CONFIRMED_WITH_NOTES"
    else:
        v = "AUDIT_CONFIRMED"
    assert v in FROZEN
    return v, sev


def build(results_dir=HERE, ledger=LEDGER):
    gate = strict_load(results_dir / "design_gate.json")
    assert tuple(gate["verdict_rules"]) == FROZEN
    for f in ledger:
        assert f["severity"] in SEVERITIES and f["status"] in ("OPEN", "REPAIRED_BY_AUDIT", "NOTE")
    R = {p.stem: strict_load(p) for p in sorted(results_dir.glob("p*_results.json"))}
    ev = evidence(R)
    failed = [f"{p}:{n}" for p, n, ok in ev if not ok]
    out = {"schema": "wave25_XA1_ex2_audit_verdict_v1", "target_commit": gate["target"]["commit"], "p5_commit": "6503cf13",
           "evidence_checks": [{"probe": p, "check": n, "ok": ok} for p, n, ok in ev], "evidence_failed": failed,
           "ledger": ledger, "link1_pass_claimed": False, "tracked_runs": 0, "remote_spend_usd": 0}
    if failed:
        out["verdict"], out["severity_counts"] = "AUDIT_INCOMPLETE", None
        return out
    v, sev = verdict_from(ledger)
    majors_open = [f["id"] for f in ledger if f["severity"] == "MAJOR" and f["status"] == "OPEN"]
    out.update({"verdict": v, "severity_counts": sev, "majors_open": majors_open,
                "claims_hold_after_audit_repair": True,
                "summary": "E1 forensic classes, E2 repaired functionals (R_low, T2 on 5/5 rays, T3) and E3 numbers "
                           "hold. T3 as shipped is not certified (F01, F02); it is repaired by audit with K_tot < 102.5. "
                           "The handoff verdict binding (F03) remains open for a D07."})
    return out


def main():
    out = build()
    (HERE / "audit_verdict.json").write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(out["verdict"], out["severity_counts"], out.get("majors_open"), out["evidence_failed"])


if __name__ == "__main__":
    main()
