"""Compute the verdict for every check in checks_r2_input.json and write checks_r2.json.

Run from this folder:  PYTHONDONTWRITEBYTECODE=1 python3 -B run_checks_r2.py
Verdicts come only from verdict_r2.classify. Output is RFC-8259 JSON
(allow_nan=False, ASCII). Reproduction checks REP-01..REP-09 are recomputed
here with the stdlib. REP-07 and REP-08 are text checks and are recorded as such.
"""

import json
import math
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from verdict_r2 import VERDICTS, classify, validate  # noqa: E402

HBAR_GEV_S = 6.582119569e-25
JULIAN_YEAR_S = 3.15576e7


def _reject(constant):
    raise ValueError("non-RFC-8259 constant %s" % constant)


def load_strict_text(text):
    """Parse JSON text, rejecting NaN, Infinity and -Infinity."""
    return json.loads(text, parse_constant=_reject)


def load_strict(path):
    return load_strict_text(path.read_text(encoding="utf-8"))


def width_gev(tau_yr):
    """Partial width Gamma = hbar / tau for a lifetime in years."""
    return HBAR_GEV_S / (tau_yr * JULIAN_YEAR_S)


def nu_m1_meV(sum_ev, dm21, dm31):
    """Lightest NO mass in meV whose normal-ordered spectrum sums to sum_ev (bisection)."""
    def total(m1):
        return m1 + math.sqrt(m1 * m1 + dm21) + math.sqrt(m1 * m1 + dm31)
    lo, hi = 0.0, 0.2
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if total(mid) > sum_ev:
            hi = mid
        else:
            lo = mid
    return 1000.0 * lo


def reproduction_checks(text_status=None):
    """Recompute REP-01..REP-06 and REP-09; REP-07 and REP-08 report their text-check status."""
    text_status = text_status or {}
    rows = []

    def add(rid, claim, computed, stated, rel_tol):
        ok = math.isclose(computed, stated, rel_tol=rel_tol, abs_tol=0.0)
        rows.append({"id": rid, "claim": claim, "computed": repr(computed), "stated": repr(stated),
                     "status": "reproduced" if ok else "NOT reproduced"})

    add("REP-01", "SK tau 5.9e33 yr -> width 3.535165811948e-66 GeV",
        width_gev(5.9e33), 3.535165811948e-66, 1e-11)
    add("REP-02a", "HK tau 3.2e34 yr -> width 6.517961965778e-67 GeV",
        width_gev(3.2e34), 6.517961965778e-67, 1e-11)
    add("REP-02b", "DUNE tau 8.7e33 yr -> width 2.397411297758e-66 GeV",
        width_gev(8.7e33), 2.397411297758e-66, 1e-11)
    add("REP-02c", "DUNE tau 1.1e34 yr -> width 1.896134390045e-66 GeV",
        width_gev(1.1e34), 1.896134390045e-66, 1e-11)
    add("REP-02d", "DUNE tau 1.3e34 yr -> width 1.604421406961e-66 GeV",
        width_gev(1.3e34), 1.604421406961e-66, 1e-11)
    add("REP-03a", "xenon ratio HK 3.2e34 / SK 5.9e33 = 5.423728813559",
        3.2e34 / 5.9e33, 5.423728813559, 1e-11)
    add("REP-03b", "xenon ratio DUNE 8.7e33 / SK 5.9e33 = 1.474576271186",
        8.7e33 / 5.9e33, 1.474576271186, 1e-11)
    add("REP-03c", "xenon ratio DUNE 1.1e34 / SK 5.9e33 = 1.864406779661",
        1.1e34 / 5.9e33, 1.864406779661, 1e-11)
    add("REP-03d", "xenon ratio DUNE simplified 1.3e34 / SK 5.9e33 = 2.203389830508",
        1.3e34 / 5.9e33, 2.203389830508, 1e-11)
    add("REP-04a", "reach factor (7.8e34/2.4e34)^(1/4) = 1.3426748071",
        (7.8e34 / 2.4e34) ** 0.25, 1.3426748071, 1e-9)
    add("REP-04b", "reach factor (1.0e35/2.4e34)^(1/4) = 1.4287202149",
        (1.0e35 / 2.4e34) ** 0.25, 1.4287202149, 1e-9)
    add("REP-05", "NO floor sum of masses sqrt(dm21) + sqrt(dm3l NO) = 0.058784 eV",
        round(math.sqrt(7.49e-5) + math.sqrt(2.513e-3), 6), 0.058784, 0.0)
    add("REP-06", "IO floor sum of masses = 0.098922 eV",
        round(math.sqrt(2.484e-3) + math.sqrt(2.484e-3 - 7.49e-5), 6), 0.098922, 0.0)
    add("REP-09a", "NO m1 bound under LCDM (Sigma <= 0.0642 eV) = 4.25 meV (3 s.f.)",
        round(nu_m1_meV(0.0642, 7.49e-5, 2.513e-3), 2), 4.25, 0.0)
    add("REP-09b", "NO m1 bound under w0waCDM (Sigma <= 0.163 eV) = 46.8 meV (3 s.f.)",
        round(nu_m1_meV(0.163, 7.49e-5, 2.513e-3), 1), 46.8, 0.0)
    rows.append({"id": "REP-07", "claim": "HK Fig. 149 caption: 'for a single detector after 10 years. (a 1.9 Mton-year exposure)'",
                 "computed": None, "stated": None,
                 "status": "text check TC-14 %s (saved RR01 text)" % text_status.get("TC-14", "MISSING")})
    rows.append({"id": "REP-08", "claim": "ULA: 2.7 sigma preference at m_a = 1e-26 eV; chi-squared reduced by -7.7 (RR16)",
                 "computed": None, "stated": None,
                 "status": "text checks TC-15 %s and TC-16 %s (saved RR16 text)"
                 % (text_status.get("TC-15", "MISSING"), text_status.get("TC-16", "MISSING"))})
    return rows


def main():
    data = load_strict(HERE / "checks_r2_input.json")
    log = load_strict(HERE / "sources_r2.json")
    quote = load_strict(HERE / "quote_check_r2.json")
    text_status = {row["id"]: row["status"] for row in quote["text_checks"]}
    logged = {row["id"] for row in log["retrievals"]}
    results = []
    for rec in data["checks"]:
        validate(rec)
        for rid in rec["retrieval_ids"]:
            if rid not in logged:
                raise ValueError("%s cites a retrieval not in sources_r2.json: %s" % (rec["check_id"], rid))
        verdict, findings = classify(rec)
        assert verdict in VERDICTS, verdict
        results.append(dict(rec, verdict=verdict, findings=findings))
    counts = Counter(item["verdict"] for item in results)
    out = {
        "schema": "wave25-v-link4-r2-checks/v1",
        "verdict_classes": list(VERDICTS),
        "precedence": "UNSOURCED > AMBIGUOUS > MISMATCH > VERIFIED (design_gate.json, commit a34874f)",
        "counts": {name: counts.get(name, 0) for name in VERDICTS},
        "checks": results,
        "reproduction_checks": reproduction_checks(text_status),
    }
    text = json.dumps(out, indent=2, ensure_ascii=True, allow_nan=False) + "\n"
    (HERE / "checks_r2.json").write_text(text, encoding="utf-8")
    for item in results:
        kinds = ", ".join(f["kind"] for f in item["findings"]) or "-"
        print("%-6s %-10s %s" % (item["check_id"], item["verdict"], kinds))
    print("counts:", out["counts"])
    for row in out["reproduction_checks"]:
        print(row["id"], row["status"])


if __name__ == "__main__":
    main()
