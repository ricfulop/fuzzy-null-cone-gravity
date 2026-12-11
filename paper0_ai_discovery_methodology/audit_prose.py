"""Editorial, jargon, and hygiene scanner for Paper 0.

Enforces the same editorial rules as exploratory/ncqg_papers_v2_staging/audit_prose.py
across Markdown, TeX, BibTeX, SVG, and compiled PDF text, plus repository-wide
hygiene rules forbidding private host paths, IP addresses, and the reserved
three-letter platform token across every text and PDF file in this folder.
"""

from __future__ import annotations

from collections import Counter
from pathlib import Path
import re
import subprocess
import sys

sys.dont_write_bytecode = True

BANNED = re.compile(
    r"\b(?:delv(?:e\w*|ing)|crucial\w*|pivotal\w*|landscape\w*|underscor\w*|"
    r"showcas\w*|testament\w*|foster\w*|enhanc\w*|additionally|vibrant\w*|"
    r"seamless\w*|scaffold\w*|paradigm\w*|ratchet\w*|leverag\w*|utiliz\w*|"
    r"not\s+(?:just|only)\b[^.!?]{0,160}\bbut\b|it is (?:worth noting|important to note)|"
    r"paves the way|serves as|stands as|boasts|in order to)\b",
    re.IGNORECASE,
)
JARGON = re.compile(
    r"\b(?:wave\s+\d+|track\s+\d+|sprint\b|attack\b|pr\s*#\s*\d+|"
    r"finish\s+line|rad\b|task-\d+)",
    re.IGNORECASE,
)
SHORT_TOKEN = re.compile(r"\b" + "".join(["o", "r", "x"]) + r"\b", re.IGNORECASE)
DASHES = re.compile(r"[\u2013\u2014]")
INVISIBLE = re.compile(r"[\u00ad\u200b-\u200f\u202a-\u202e\u2060\ufeff]")
TEX_LISTS = re.compile(r"\\begin\{(?:itemize|enumerate|description)\}|\\item\b")
PRIVATE_PATH = re.compile(
    r"(?:"
    + "/" + "Users" + "/"
    + "|"
    + "/" + "home" + "/"
    + "|"
    + "ricfulop" + "dgx"
    + "|"
    + "spark" + r"-[0-9a-z]{4}\b"
    + ")",
    re.IGNORECASE,
)
IPV4_ADDR = re.compile(r"\b(?:\d{1,3}\.){3}\d{1,3}\b")

CATEGORIES = (
    "prose",
    "jargon",
    "short_token",
    "markdown_dashes",
    "invisible",
    "tex_lists",
    "private_path",
    "ip_address",
)

PROSE_SUFFIXES = {".md", ".tex", ".bib", ".pdf"}
HYGIENE_SUFFIXES = {".py", ".json", ".tex", ".bib", ".md", ".svg", ".pdf", ".txt"}


def findings(content: str, suffix: str):
    """Yield (category, line_number, matched_text) tuples for a single file."""
    rules = {
        "short_token": SHORT_TOKEN,
        "invisible": INVISIBLE,
        "private_path": PRIVATE_PATH,
        "ip_address": IPV4_ADDR,
    }
    if suffix in PROSE_SUFFIXES:
        rules["prose"] = BANNED
        rules["jargon"] = JARGON
    if suffix == ".md":
        rules["markdown_dashes"] = DASHES
    if suffix == ".tex":
        rules["tex_lists"] = TEX_LISTS
    for category, pattern in rules.items():
        for match in pattern.finditer(content):
            yield category, content.count("\n", 0, match.start()) + 1, match.group()


def scan(directory: Path, include_pdfs: bool = True):
    """Scan every relevant file under directory and return (totals, problems)."""
    totals = Counter(dict.fromkeys(CATEGORIES, 0))
    problems: list[str] = []
    for path in sorted(directory.rglob("*")):
        if not path.is_file():
            continue
        if any(part == "__pycache__" or part.startswith(".build-") for part in path.parts):
            continue
        suffix = path.suffix.lower()
        if suffix not in HYGIENE_SUFFIXES:
            continue
        if suffix == ".pdf":
            if not include_pdfs:
                continue
            content = subprocess.check_output(
                ["pdftotext", str(path), "-"], encoding="utf-8"
            )
        else:
            content = path.read_text(encoding="utf-8")
        for category, line, match in findings(content, suffix):
            totals[category] += 1
            problems.append(
                f"{path.relative_to(directory).as_posix()}:{line}: {category}: {match!r}"
            )
    return totals, problems


def main() -> int:
    totals, problems = scan(Path(__file__).resolve().parent)
    for problem in problems:
        print(problem)
    print(
        "Editorial & hygiene scan "
        + ", ".join(f"{name}={totals[name]}" for name in CATEGORIES)
    )
    return int(bool(problems))


if __name__ == "__main__":
    raise SystemExit(main())
