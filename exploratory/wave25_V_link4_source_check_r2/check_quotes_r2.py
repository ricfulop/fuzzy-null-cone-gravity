"""Check quoted source text and the text checks against the saved retrieval files.

Run from this folder, naming the two saved-text roots:
  python3 -I check_quotes_r2.py --tool-results DIR --scratchpad DIR
It reads sources_r2.json, checks_r2_input.json and text_checks_r2.json, checks each saved
file's size and sha256 against sources_r2.json, and writes quote_check_r2.json.
Stdlib only. The saved texts are untrusted data: they are read and matched, never executed.
Inline segments (marked '[inline]') are reported as INLINE and not checked.
"""

import argparse
import hashlib
import html
import json
import re
import unicodedata
from pathlib import Path

HERE = Path(__file__).resolve().parent
SEP = " ... "
INLINE = "[inline]"
SWAP = {
    "‐": "-", "‑": "-", "‒": "-", "–": "-", "—": "-", "−": "-",
    "∆": "Δ", "⋅": "·",
}
DROP = set("\"'‘’“”^_{}")


def _reject(constant):
    raise ValueError("non-RFC-8259 constant %s" % constant)


def load_json(path):
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def normalise(text):
    """NFKC; dash variants and the Delta variant mapped; quote, caret, underscore and brace marks
    dropped; all whitespace dropped. Matching is case-sensitive."""
    text = unicodedata.normalize("NFKC", text)
    text = "".join(SWAP.get(ch, ch) for ch in text)
    text = "".join(ch for ch in text if ch not in DROP)
    return re.sub(r"\s+", "", text)


def text_of(path):
    raw = path.read_bytes().decode("utf-8", errors="replace")
    if path.suffix == ".json":
        parts = []

        def walk(node):
            if isinstance(node, str):
                parts.append(node)
            elif isinstance(node, dict):
                for value in node.values():
                    walk(value)
            elif isinstance(node, list):
                for value in node:
                    walk(value)

        walk(json.loads(raw))
        return "\n".join(parts)
    if path.suffix in (".html", ".htm"):
        raw = re.sub(r"(?is)<(script|style)\b.*?</\1>", " ", raw)
        raw = re.sub(r"<[^>]+>", " ", raw)
        return html.unescape(raw)
    return raw


def load_texts(log, roots):
    """Map each retrieval id to its saved files, after checking size and sha256 against the log."""
    texts, inventory = {}, []
    for row in log["retrievals"]:
        files = []
        for fetch in row["fetches"]:
            if fetch["inline"]:
                continue
            label = "%s/%s" % (fetch["root"], fetch["file"])
            path = roots[fetch["root"]] / fetch["file"]
            data = path.read_bytes()
            digest = hashlib.sha256(data).hexdigest()
            if len(data) != fetch["bytes"] or digest != fetch["sha256"]:
                raise SystemExit("saved file does not match sources_r2.json: %s %s" % (row["id"], label))
            files.append({"file": label, "norm": normalise(text_of(path))})
            inventory.append({"retrieval": row["id"], "file": label, "bytes": len(data), "sha256": digest})
        texts[row["id"]] = files
    return texts, inventory


def ordered(needles, norm):
    """Start positions of the needles in norm, each found after the previous one, or None."""
    pos, found = 0, []
    for needle in needles:
        at = norm.find(needle, pos)
        if at < 0:
            return None
        found.append(at)
        pos = at + len(needle)
    return found


def unordered(needles, norm):
    found = []
    for needle in needles:
        at = norm.find(needle)
        if at < 0:
            return None
        found.append(at)
    return found


def first_hit(needle, files):
    for entry in files:
        at = entry["norm"].find(needle)
        if at >= 0:
            return entry["file"], at
    return None, None


def locate(raw_segments, files, order):
    """Find every checked segment in one saved file, in order when order is 'sequence'.

    Returns (rows, ok). A segment found only across different files, or out of order, gives ok False
    and is reported with the file where it was found.
    """
    checked = [normalise(raw) for raw in raw_segments if not raw.startswith(INLINE)]
    if not checked or not all(checked):
        rows = [{"index": i, "text": raw, "status": "EMPTY", "file": None, "position": None}
                for i, raw in enumerate(raw_segments, 1)]
        return rows, False
    for entry in files:
        if order == "sequence":
            found = ordered(checked, entry["norm"])
        else:
            found = unordered(checked, entry["norm"])
        if found is not None:
            positions = iter(found)
            rows = []
            for i, raw in enumerate(raw_segments, 1):
                if raw.startswith(INLINE):
                    rows.append({"index": i, "text": raw, "status": "INLINE", "file": None, "position": None})
                else:
                    rows.append({"index": i, "text": raw, "status": "FOUND",
                                 "file": entry["file"], "position": next(positions)})
            return rows, True
    rows = []
    for i, raw in enumerate(raw_segments, 1):
        if raw.startswith(INLINE):
            rows.append({"index": i, "text": raw, "status": "INLINE", "file": None, "position": None})
            continue
        file, at = first_hit(normalise(raw), files)
        rows.append({"index": i, "text": raw, "status": "FOUND" if file else "NOT_FOUND",
                     "file": file, "position": at})
    return rows, False


def check_quotes(data, texts):
    out = []
    for rec in data["checks"]:
        src = rec["source"]
        files = [entry for rid in rec["retrieval_ids"] for entry in texts[rid]]
        order = src.get("quote_order", "sequence")
        rows, ok = locate([part.strip() for part in src["quote"].split(SEP)], files, order)
        journal = None
        if src.get("journal_line"):
            jrows, jok = locate([src["journal_line"]], files, "any")
            journal = {"status": jrows[0]["status"], "file": jrows[0]["file"]}
            ok = ok and jok
        out.append({"check_id": rec["check_id"], "retrieval_ids": rec["retrieval_ids"],
                    "quote_order": order, "segments": rows, "journal_line": journal,
                    "status": "OK" if ok else "CHECK"})
    return out


def check_text(item, texts):
    files = texts[item["retrieval"]]
    if item["mode"] == "absent":
        needle = normalise(item["text"])
        hits = [entry["file"] for entry in files if needle and needle in entry["norm"]]
        return {"id": item["id"], "supports": item["supports"], "retrieval": item["retrieval"],
                "mode": "absent", "status": "ABSENT_CONFIRMED" if not hits else "PRESENT_UNEXPECTED",
                "files_with_text": hits}
    rows, ok = locate([part.strip() for part in item["text"].split(SEP)], files, "sequence")
    return {"id": item["id"], "supports": item["supports"], "retrieval": item["retrieval"],
            "mode": "found", "status": "LOCATED" if ok else "NOT_LOCATED", "segments": rows}


def main():
    parser = argparse.ArgumentParser(description="Check quoted source text against the saved retrieval files.")
    parser.add_argument("--tool-results", type=Path, required=True)
    parser.add_argument("--scratchpad", type=Path, required=True)
    args = parser.parse_args()
    roots = {"tool-results": args.tool_results, "scratchpad": args.scratchpad}
    log = load_json(HERE / "sources_r2.json")
    data = load_json(HERE / "checks_r2_input.json")
    tc = load_json(HERE / "text_checks_r2.json")
    texts, inventory = load_texts(log, roots)
    quotes = check_quotes(data, texts)
    text_rows = [check_text(item, texts) for item in tc["checks"]]
    segs = [row for q in quotes for row in q["segments"]]
    summary = {
        "quote_segments_found": sum(1 for row in segs if row["status"] == "FOUND"),
        "quote_segments_inline": sum(1 for row in segs if row["status"] == "INLINE"),
        "quote_segments_not_found": sum(1 for row in segs if row["status"] not in ("FOUND", "INLINE")),
        "quote_checks_ok": sum(1 for q in quotes if q["status"] == "OK"),
        "quote_checks_flagged": sum(1 for q in quotes if q["status"] != "OK"),
        "text_checks_located": sum(1 for t in text_rows if t["status"] == "LOCATED"),
        "text_checks_absent_confirmed": sum(1 for t in text_rows if t["status"] == "ABSENT_CONFIRMED"),
        "text_checks_failed": sum(1 for t in text_rows if t["status"] not in ("LOCATED", "ABSENT_CONFIRMED")),
    }
    out = {
        "schema": "wave25-v-link4-r2-quote-check/v1",
        "normalisation": "NFKC; dash variants and U+2212 to '-'; U+2206 to U+0394; U+22C5 to U+00B7; quote marks, carets, underscores and braces removed; all whitespace removed; case-sensitive",
        "segment_separator": SEP,
        "saved_texts": inventory,
        "quote_checks": quotes,
        "text_checks": text_rows,
        "summary": summary,
    }
    text = json.dumps(out, indent=2, ensure_ascii=True, allow_nan=False) + "\n"
    (HERE / "quote_check_r2.json").write_text(text, encoding="utf-8")
    for q in quotes:
        if q["status"] != "OK":
            print("CHECK", q["check_id"], q["quote_order"])
            for row in q["segments"]:
                if row["status"] != "FOUND" or row["file"] is None:
                    print("   ", row["status"], repr(row["text"][:120]))
    for t in text_rows:
        if t["status"] not in ("LOCATED", "ABSENT_CONFIRMED"):
            print("TEXT", t["id"], t["status"], t["mode"])
    print(summary)


if __name__ == "__main__":
    main()
