"""Compute the verdict for every check in checks_input.json and write checks.json.

Run from this folder:  PYTHONDONTWRITEBYTECODE=1 python3 -B run_checks.py
Verdicts come only from verdict.classify. Output is RFC-8259 JSON (allow_nan=False).
"""

import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from verdict import VERDICTS, classify, validate  # noqa: E402


def load_strict(path):
    """Load JSON, rejecting NaN, Infinity and -Infinity."""

    def reject(constant):
        raise ValueError("non-RFC-8259 constant %s in %s" % (constant, path.name))

    with path.open(encoding="utf-8") as handle:
        return json.load(handle, parse_constant=reject)


def main():
    data = load_strict(HERE / "checks_input.json")
    results = []
    for rec in data["checks"]:
        validate(rec)
        verdict = classify(rec)
        assert verdict in VERDICTS, verdict
        results.append(dict(rec, verdict=verdict))
    counts = Counter(item["verdict"] for item in results)
    out = {
        "schema": "wave25-v-link4-checks/v1",
        "verdict_classes": list(VERDICTS),
        "precedence": "UNSOURCED > AMBIGUOUS > MISMATCH > VERIFIED (design_gate.json, commit 6bcab82)",
        "counts": {name: counts.get(name, 0) for name in VERDICTS},
        "checks": results,
    }
    text = json.dumps(out, indent=2, ensure_ascii=True, allow_nan=False) + "\n"
    (HERE / "checks.json").write_text(text, encoding="utf-8")
    for item in results:
        print("%-3s %-10s builder=%s source=%s" % (item["check_id"], item["verdict"], item["builder_value"], item["source_id"]))
    print("counts:", out["counts"])


if __name__ == "__main__":
    main()
