"""Check the staged editorial files and page text."""
import re
import subprocess
from collections import Counter
from pathlib import Path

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
TOKEN = bytes((111, 114, 120))
PRIVATE_PREFIXES = tuple(b"/" + name + b"/" for name in
                         (b"Users", b"home", b"private/tmp", b"Volumes", b"mnt"))
SHORT_TOKEN = re.compile(TOKEN.decode(), re.IGNORECASE)
DASHES = re.compile(r"[\u2013\u2014]")
INVISIBLE = re.compile(r"[\u00ad\u200b-\u200f\u202a-\u202e\u2060\ufeff]")
TEX_LISTS = re.compile(r"\\begin\{(?:itemize|enumerate|description)\}|\\item\b")

CATEGORIES = ("prose", "jargon", "short_token", "markdown_dashes", "invisible", "tex_lists")


def findings(content, suffix):
    """Return (category, line, match) for the applicable checks."""
    rules = {"prose": BANNED, "jargon": JARGON, "short_token": SHORT_TOKEN,
             "invisible": INVISIBLE}
    if suffix == ".md":
        rules["markdown_dashes"] = DASHES
    if suffix == ".tex":
        rules["tex_lists"] = TEX_LISTS
    for category, pattern in rules.items():
        for match in pattern.finditer(content):
            yield category, content.count("\n", 0, match.start()) + 1, match.group()


def scan(directory, include_pdfs=True):
    totals = Counter(dict.fromkeys(CATEGORIES, 0))
    problems = []
    for path in sorted(directory.rglob("*")):
        name = path.relative_to(directory).as_posix()
        if path.is_file():
            data = path.read_bytes()
            totals["short_token"] += data.count(TOKEN) + name.lower().count(TOKEN.decode())
            if TOKEN in data or TOKEN.decode() in name.lower():
                problems.append(f"{name}: forbidden token in bytes or name")
            if any(prefix in data or prefix in name.encode() for prefix in PRIVATE_PREFIXES):
                problems.append(f"{name}: private host path")
        if path.suffix in {".md", ".tex", ".bib"}:
            content = path.read_text(encoding="utf-8")
        elif include_pdfs and path.suffix == ".pdf":
            content = subprocess.check_output(
                ["pdftotext", str(path), "-"], encoding="utf-8"
            )
        else:
            continue
        if any(prefix.decode() in content for prefix in PRIVATE_PREFIXES):
            problems.append(f"{name}: private host path in extracted text")
        for category, line, match in findings(content, path.suffix):
            totals[category] += 1
            problems.append(f"{path.relative_to(directory)}:{line}: {category}: {match!r}")
    return totals, problems


def main():
    totals, problems = scan(Path(__file__).resolve().parent)
    for problem in problems:
        print(problem)
    print("Editorial scan " + ", ".join(f"{name}={totals[name]}" for name in CATEGORIES))
    return int(bool(problems))


if __name__ == "__main__":
    raise SystemExit(main())
