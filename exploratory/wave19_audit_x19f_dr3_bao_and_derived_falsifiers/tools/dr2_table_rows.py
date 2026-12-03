"""Extract table rows mentioning the LRG3+ELG1 bin (z_eff 0.934) from DESI DR2 paper HTML files.

Usage: python -I dr2_table_rows.py <html> [<html> ...]
Prints table captions and row texts that contain 0.934 or LRG3, plus the V_eff row context.
"""
import html
import re
import sys
from html.parser import HTMLParser


class Tables(HTMLParser):
    def __init__(self):
        super().__init__()
        self.tables = []
        self.depth = 0
        self.row = None
        self.cell = None
        self.caption = None
        self.in_caption = False

    def handle_starttag(self, tag, attrs):
        if tag in ("table",):
            self.depth += 1
            if self.depth == 1:
                self.tables.append({"caption": "", "rows": []})
        elif tag == "tr" and self.depth:
            self.row = []
        elif tag in ("td", "th") and self.row is not None:
            self.cell = []
        elif tag == "figcaption" or tag == "caption":
            self.in_caption = True
            self.caption = []
        elif tag == "math":
            pass

    def handle_endtag(self, tag):
        if tag == "table" and self.depth:
            self.depth -= 1
        elif tag == "tr" and self.row is not None:
            if self.tables:
                self.tables[-1]["rows"].append(self.row)
            self.row = None
        elif tag in ("td", "th") and self.cell is not None and self.row is not None:
            self.row.append(" ".join("".join(self.cell).split()))
            self.cell = None
        elif tag in ("figcaption", "caption") and self.in_caption:
            self.in_caption = False
            text = " ".join("".join(self.caption).split())
            if self.tables:
                self.tables[-1]["caption"] += text
            else:
                self.pending = text

    def handle_data(self, data):
        if self.cell is not None:
            self.cell.append(data)
        if self.in_caption and self.caption is not None:
            self.caption.append(data)

    def handle_starttag_annotation(self, *a):
        pass


def visible(row):
    # MathML in arXiv HTML carries both rendered text and an annotation; keep short tokens
    return " | ".join(re.sub(r"\s+", " ", c)[:80] for c in row)


for path in sys.argv[1:]:
    raw = open(path, encoding="utf-8", errors="replace").read()
    # drop LaTeX annotation payloads to keep cells readable
    raw = re.sub(r"<annotation[^>]*>.*?</annotation>", "", raw, flags=re.S)
    p = Tables()
    p.feed(raw)
    print("=====", path, "tables:", len(p.tables))
    for ti, t in enumerate(p.tables):
        hits = [r for r in t["rows"] if any(k in " ".join(r) for k in ("0.934","LRG","BGS","QSO","ELG2","Lyα","Ly"))]
        if hits:
            print("-- table", ti, "caption:", t["caption"][:300])
            print("   header:", visible(t["rows"][0]) if t["rows"] else "")
            for r in hits:
                print("   row:", visible(r))
