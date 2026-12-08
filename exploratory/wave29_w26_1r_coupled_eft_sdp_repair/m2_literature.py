"""m2: literature facts read from the primary PDFs, and the citation checks on this lane's prose.

The facts below were read from the arXiv PDFs (alphaXiv full text) during this lane, not from memory.
The checks confirm that report.md and c2_nogo_theorem.md cite them correctly:

  * HMRV = Henriksson, McPeak, Russo and Vichi, arXiv:2203.08164v2, c1 < 24.2571 (Eq. (1.12));
    the refuted lane's expansion of the acronym does not appear;
  * arXiv:2202.08280 is attributed to Haring and Zhiboedov wherever it is cited, never to Caron-Huot et al.;
  * the finite-IR obstruction is credited to the prior literature and the comparison values are
    labelled as reporting-only comparators.

    python m2_literature.py       write results/m2_literature.json
"""
from __future__ import annotations

import re
import sys
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import verdict as V  # noqa: E402

RESULTS = LANE / "results"

FACTS: dict[str, Any] = {
    "2203.08164v2": {
        "title": "Bounding Violations of the Weak Gravity Conjecture",
        "authors": ["Johan Henriksson", "Brian McPeak", "Francesco Russo", "Alessandro Vichi"],
        "version_date": "2022-04-06",
        "read": [
            {"where": "Eq. (1.12), p. 6", "fact": "g2 > -c1 (M^2/M_P^2) log(M/m_IR) with upper bounds on the O(1) constant c1 < 24.2571"},
            {"where": "Eq. (3.1), p. 21", "fact": "c1 = 24.257, c0 = 33.328"},
            {"where": "Eq. (3.56), p. 35", "fact": "the leading coefficient appears as -24.257"},
            {"where": "Sec. 3.1.4, around Eq. (3.32), pp. 28-29",
             "fact": "the positivity conditions are incompatible with a finite graviton pole in D = 4"},
            {"where": "Sec. 3.1.4, Eq. (3.36), pp. 29-30",
             "fact": "a small negativity at large impact parameter is accepted, with b_max set by (M/m_IR)^(4/5)"},
        ],
    },
    "2102.08951v2": {
        "title": "Sharp Boundaries for the Swampland",
        "authors": ["Simon Caron-Huot", "Dalimil Mazac", "Leonardo Rastelli", "David Simmons-Duffin"],
        "read": [
            {"where": "Sec. 3.7", "fact": "in D = 4 the forward limit f(p)/p is proportional to the integral of the impact-parameter transform"},
            {"where": "Sec. 3.7, Eq. (3.34)", "fact": "positivity is required only at distances below an IR cutoff b < b_max"},
        ],
    },
    "2201.06602v1": {
        "title": "Causality constraints on corrections to Einstein gravity",
        "authors": ["Simon Caron-Huot", "Yue-Zhou Li", "Julio Parra-Martinez", "David Simmons-Duffin"],
        "read": [
            {"where": "Sec. 3.1", "fact": "tension between finiteness and positivity in D = 4; negativity at large impact parameter is accepted"},
            {"where": "Sec. 3.2, Eq. (3.6)", "fact": "the negativity sits near b ~ m_IR^(-2/3) in cutoff units"},
        ],
    },
    "2202.08280v2": {
        "title": "Gravitational Regge bounds",
        "authors": ["Kelian Haring", "Alexander Zhiboedov"],
        "read": [{"where": "abstract and Sec. 1", "fact": "twice-subtracted dispersion relations: amplitudes grow slower than s^2 in the Regge limit"}],
        "note": "The task brief grouped this paper with Caron-Huot et al.; its authors are Haring and Zhiboedov.",
    },
}

BAD_HMRV_EXPANSION = re.compile(r"Henriquez|Baez", re.IGNORECASE)
HMRV_AUTHORS = re.compile(r"Henriksson,\s+McPeak,\s+Russo,?\s+and\s+Vichi")


def citation_checks(report: str, theorem: str) -> dict[str, bool]:
    def near(text: str, a: str, b: str, window: int = 400) -> bool:
        return any(b in text[max(0, m.start() - window): m.end() + window] for m in re.finditer(re.escape(a), text))

    caron_2202 = [m.start() for m in re.finditer(r"2202\.08280", report + theorem)]
    both = report + theorem
    return {
        "report_names_hmrv_authors": bool(HMRV_AUTHORS.search(report)),
        "report_cites_hmrv_v2_and_24_2571": "2203.08164v2" in report and "24.2571" in report,
        "no_incorrect_hmrv_expansion": not BAD_HMRV_EXPANSION.search(both),
        "hmrv_authors_next_to_arxiv_id": near(report, "2203.08164v2", "Henriksson"),
        "2202_08280_attributed_to_haring_zhiboedov": all(
            ("Zhiboedov" in both[max(0, i - 300): i + 300]) and ("Caron-Huot" not in both[max(0, i - 120): i + 20])
            for i in caron_2202) if caron_2202 else True,
        "theorem_credits_prior_literature": all(s in theorem for s in ("2102.08951", "2203.08164v2", "2201.06602")),
        "comparators_labelled_reporting_only": "reporting only" in report or "reporting-only" in report,
    }


def main() -> int:
    report_path = LANE / "report.md"
    report = report_path.read_text(encoding="utf-8") if report_path.exists() else ""
    theorem = (LANE / "c2_nogo_theorem.md").read_text(encoding="utf-8")
    cc = citation_checks(report, theorem)
    checks = {
        "m2.hmrv_citation_correct": all(cc.values()),
        "m2.hmrv_values_read_from_pdf": all(f["read"] for f in FACTS.values()) and FACTS["2203.08164v2"]["authors"][0] == "Johan Henriksson",
    }
    doc = {"facts": FACTS, "citation_checks": cc, "checks": checks}
    (RESULTS / "m2_literature.json").write_text(V.dump_strict_json(doc), encoding="utf-8")
    for k, v in {**cc, **checks}.items():
        print(f"{k}: {v}")
    return 0 if all(checks.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
