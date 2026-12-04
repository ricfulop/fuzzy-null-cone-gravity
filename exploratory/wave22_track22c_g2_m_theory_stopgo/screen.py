"""Frozen Wave 22C decision rule. Evidence flags refer to one candidate each."""


def verdict(rows, *, search_closed):
    for row in rows:
        if all(row[criterion] for criterion in ("a", "b", "c")):
            return "GO"
    if not search_closed or any(row["a"] for row in rows):
        return "OPEN"
    return "STOP"
