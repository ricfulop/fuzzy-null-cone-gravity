"""Index every numeric token in the source report against the pinned JSON."""
from bisect import bisect_left, bisect_right
from decimal import Decimal
import json
from pathlib import Path
import re

TOKEN = re.compile(r"(?<![\w.])[-+]?(?:[0-9]+(?:,[0-9]{3})*(?:\.[0-9]+)?|\.[0-9]+)(?:[eE][-+]?[0-9]+)?(?![\w.])")
MEASURE_RECORDS = ("evidence", "toe_parameter_card", "lean_audit", "spark_ledger",
                   "verdict", "spark_boxes", "spark_controls", "custody")


def audit(lane):
    index = []
    def flatten(item, key):
        if type(item) in (int,float):
            index.append((Decimal(str(item)), key))
        elif isinstance(item, str) and TOKEN.fullmatch(item) and "," not in item:
            index.append((Decimal(item), key))
        elif isinstance(item, dict):
            for k,v in item.items():
                flatten(v, f"{key}.{k}")
        elif isinstance(item, list):
            for i,v in enumerate(item):
                flatten(v, f"{key}[{i}]")

    for name in MEASURE_RECORDS:
        flatten(json.loads((lane/f"results/{name}.json").read_text()), name)
    index.sort()
    values = [n for n, _ in index]
    results = []
    for i, line in enumerate((lane/"report.md").read_text().splitlines(), 1):
        # Remove source IDs and hashes before extracting candidates. Line
        # numbers map back to the pinned Markdown for contextual adjudication.
        line = re.sub(r"[a-f0-9]{8}-[a-f0-9-]{27}|\b[a-f0-9]{40,64}\b", "", line)
        entries = []
        for match in TOKEN.finditer(line):
            printed = match[0]
            d = Decimal(printed.replace(",", ""))
            places = d.as_tuple().exponent
            tolerance = Decimal(5).scaleb(places-1) if places < 0 or "e" in printed.lower() else Decimal(0)
            lo, hi = bisect_left(values, d-tolerance), bisect_right(values, d+tolerance)
            candidates = sorted((abs(d-v), key) for v,key in index[lo:hi])
            entries.append({"token":printed, "candidates":[key for _, key in candidates[:8]],
                            "candidate_count":len(candidates)})
        if entries:
            results.append({"line":i, "tokens":entries})
    return results
