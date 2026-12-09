"""W47-XEIKONAL hygiene checks over this lane and its mirror.

* no banned byte pattern (case-insensitive) in any file, and none in any relative path, directories included;
* no host or temporary path in any text file;
* strict RFC 8259 JSON (no NaN or Infinity) everywhere, and no timing keys in results/;
* figures: every stem has a PDF and a PNG; PDF fonts are ArialMT or Arial-BoldMT only, PDF metadata is absent,
  and PNGs are 300 dpi;
* Lean certificate: no sorry or admit outside comments, and no imports;
* decisions.tsv: equal column counts and no duplicate rows; report.md has an Honest Open Limits section;
* the mirror is byte-identical to the lane.

check() returns {name: bool} plus the offending items; main() exits 1 if any check fails.
"""
from __future__ import annotations

import json
import re
import struct
import sys
import zlib
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import audit_common as AC  # noqa: E402

BANNED = bytes((111, 114, 120))
HOST_PATHS = tuple(s.encode() for s in ("/" + "Users" + "/", "/" + "home" + "/", "/" + "private" + "/",
                                         "/" + "tmp" + "/", "/var/" + "folders" + "/"))
TEXT_SUFFIXES = {".py", ".md", ".json", ".tsv", ".lean", ".txt"}
TIMING_KEY = re.compile(r"(runtime|elapsed|seconds|duration|timestamp|wall_?time|wallclock|started_at|finished_at)",
                        re.IGNORECASE)
ALLOWED_FONTS = {"ArialMT", "Arial-BoldMT"}
SKIP_PARTS = {"__pycache__", ".pytest_cache", ".lake"}


def files_under(root: Path) -> list[Path]:
    return sorted(p for p in root.rglob("*") if p.is_file() and not (SKIP_PARTS & set(p.parts)))


def _json_keys(obj: Any) -> list[str]:
    out: list[str] = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            out.append(str(k))
            out.extend(_json_keys(v))
    elif isinstance(obj, list):
        for v in obj:
            out.extend(_json_keys(v))
    return out


def _strict_json(path: Path) -> Any:
    def bad(token: str) -> Any:
        raise ValueError(f"non-finite JSON constant {token}")
    with path.open(encoding="utf-8") as fh:
        return json.load(fh, parse_constant=bad)


def pdf_fonts(data: bytes) -> set[str]:
    names = set()
    for m in re.finditer(rb"/BaseFont\s*/([A-Za-z0-9+\-_.]+)", data):
        name = m.group(1).decode("ascii")
        names.add(name.split("+", 1)[1] if re.match(r"^[A-Z]{6}\+", name) else name)
    return names


def pdf_has_metadata(data: bytes) -> bool:
    return any(k in data for k in (b"/Producer", b"/Creator", b"/CreationDate", b"/ModDate"))


def png_dpi(data: bytes) -> tuple[float, float] | None:
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        return None
    pos = 8
    while pos + 8 <= len(data):
        (length,) = struct.unpack(">I", data[pos:pos + 4])
        ctype = data[pos + 4:pos + 8]
        body = data[pos + 8:pos + 8 + length]
        if ctype == b"pHYs" and length == 9:
            px, py, unit = struct.unpack(">IIB", body)
            if unit == 1:
                return px * 0.0254, py * 0.0254
            return None
        if ctype == b"IDAT":
            return None
        pos += 12 + length
    return None


def png_ok(data: bytes) -> bool:
    try:
        pos, idat = 8, b""
        while pos + 8 <= len(data):
            (length,) = struct.unpack(">I", data[pos:pos + 4])
            if data[pos + 4:pos + 8] == b"IDAT":
                idat += data[pos + 8:pos + 8 + length]
            pos += 12 + length
        zlib.decompress(idat)
        return True
    except (zlib.error, struct.error):
        return False


def strip_lean_comments(src: str) -> str:
    out = re.sub(r"/-.*?-/", "", src, flags=re.S)
    return re.sub(r"--[^\n]*", "", out)


def check(include_mirror: bool = True) -> dict[str, Any]:
    roots = [LANE]
    mirror = AC.REPO / AC.MIRROR_REL
    if include_mirror and mirror.exists():
        roots.append(mirror)
    banned_files, banned_paths, host_hits, json_bad, timing_keys = [], [], [], [], []
    for root in roots:
        tag = "lane" if root == LANE else "mirror"
        root_rel = AC.LANE_REL if root == LANE else AC.MIRROR_REL
        for p in files_under(root):
            rel = p.relative_to(root).as_posix()
            data = p.read_bytes()
            if BANNED in data.lower():
                banned_files.append(f"{tag}/{rel}")
            if BANNED in f"{root_rel}/{rel}".lower().encode():
                banned_paths.append(f"{tag}/{rel}")
            if p.suffix in TEXT_SUFFIXES and any(h in data for h in HOST_PATHS):
                host_hits.append(f"{tag}/{rel}")
            if p.suffix == ".json":
                try:
                    obj = _strict_json(p)
                except ValueError:
                    json_bad.append(f"{tag}/{rel}")
                    continue
                if rel.startswith("results/"):
                    timing_keys.extend(f"{tag}/{rel}:{k}" for k in _json_keys(obj) if TIMING_KEY.search(k))

    fig_dir = LANE / "figures"
    stems = sorted({p.stem for p in fig_dir.glob("*") if p.suffix in (".pdf", ".png")}) if fig_dir.exists() else []
    fig_problems: list[str] = []
    fonts_seen: set[str] = set()
    for stem in stems:
        pdf, png = fig_dir / f"{stem}.pdf", fig_dir / f"{stem}.png"
        if not (pdf.exists() and png.exists()):
            fig_problems.append(f"{stem}: missing pdf or png")
            continue
        pdata, gdata = pdf.read_bytes(), png.read_bytes()
        fonts = pdf_fonts(pdata)
        fonts_seen |= fonts
        if not fonts or not fonts <= ALLOWED_FONTS:
            fig_problems.append(f"{stem}.pdf fonts {sorted(fonts)}")
        if pdf_has_metadata(pdata):
            fig_problems.append(f"{stem}.pdf carries metadata")
        dpi = png_dpi(gdata)
        if dpi is None or abs(dpi[0] - 300.0) > 0.5 or abs(dpi[1] - 300.0) > 0.5:
            fig_problems.append(f"{stem}.png dpi {dpi}")
        if not png_ok(gdata):
            fig_problems.append(f"{stem}.png does not decode")

    lean_src = (LANE / "lean" / "W47XEikonalAudit.lean").read_text(encoding="utf-8")
    lean_code = strip_lean_comments(lean_src)
    lean_ok = not re.search(r"\b(sorry|admit)\b", lean_code) and not re.search(r"^\s*import\s", lean_code, re.M)

    tsv_problems: list[str] = []
    tsv = LANE / "decisions.tsv"
    if tsv.exists():
        rows = [ln for ln in tsv.read_text(encoding="utf-8").splitlines() if ln.strip()]
        widths = {len(r.split("\t")) for r in rows}
        if len(widths) != 1:
            tsv_problems.append(f"column counts {sorted(widths)}")
        if len(rows) != len(set(rows)):
            tsv_problems.append("duplicate rows")
    else:
        tsv_problems.append("missing")

    report = LANE / "report.md"
    report_ok = report.exists() and "## Honest Open Limits" in report.read_text(encoding="utf-8")

    mirror_diff: list[str] = []
    if include_mirror:
        if not mirror.exists():
            mirror_diff.append("mirror missing")
        else:
            lane_set = {p.relative_to(LANE).as_posix(): p for p in files_under(LANE)}
            mir_set = {p.relative_to(mirror).as_posix(): p for p in files_under(mirror)}
            for rel in sorted(set(lane_set) | set(mir_set)):
                if rel not in lane_set or rel not in mir_set:
                    mirror_diff.append(f"{rel}: only in {'lane' if rel in lane_set else 'mirror'}")
                elif lane_set[rel].read_bytes() != mir_set[rel].read_bytes():
                    mirror_diff.append(f"{rel}: bytes differ")

    checks = {
        "H1_no_banned_bytes": not banned_files,
        "H2_no_banned_paths": not banned_paths,
        "H3_no_host_paths": not host_hits,
        "H4_strict_json": not json_bad,
        "H5_no_timing_keys": not timing_keys,
        "H6_figures_arial_300dpi_no_metadata": bool(stems) and not fig_problems,
        "H7_lean_no_sorry_no_import": lean_ok,
        "H8_decisions_tsv": not tsv_problems,
        "H9_report_open_limits": report_ok,
        "H10_mirror_identical": (not mirror_diff) if include_mirror else True,
    }
    return {"checks": checks, "figure_stems": stems, "fonts_seen": sorted(fonts_seen),
            "offenders": {"banned_files": banned_files, "banned_paths": banned_paths, "host_paths": host_hits,
                          "json": json_bad, "timing_keys": timing_keys, "figures": fig_problems,
                          "decisions_tsv": tsv_problems, "mirror": mirror_diff}}


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    out = check(include_mirror="--no-mirror" not in args)
    print(json.dumps(out["checks"], indent=2))
    bad = {k: v for k, v in out["offenders"].items() if v}
    if bad:
        print(json.dumps(bad, indent=2))
    return 0 if all(out["checks"].values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
