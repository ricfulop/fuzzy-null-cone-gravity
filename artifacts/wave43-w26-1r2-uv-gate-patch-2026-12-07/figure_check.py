"""Check the figures: Arial-only PDF fonts (pdffonts), 300 dpi PNG (pHYs chunk), visual inspection on record.

results/visual_inspection.json is written by hand after the PNG has been looked at; it names the
SHA-256 of the PNG that was inspected, so a re-rendered PNG needs a new inspection.

    python figure_check.py          write results/figures.json
    python figure_check.py --check  exit 1 if the record differs from the committed copy
"""
from __future__ import annotations

import shutil
import struct
import subprocess
import sys
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True
LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import w43_common as W  # noqa: E402

OUT = W.RESULTS / "figures.json"
FIG_DIR = LANE / "figures"
ARIAL = {"ArialMT", "Arial-BoldMT"}


def pdf_fonts(pdf: Path) -> list[dict[str, str]]:
    exe = shutil.which("pdffonts") or "/opt/homebrew/bin/pdffonts"
    text = subprocess.check_output([exe, str(pdf)], text=True)
    rows = []
    for line in text.splitlines()[2:]:
        parts = line.split()
        if len(parts) < 6:
            continue
        name = parts[0].split("+", 1)[-1]
        # columns: name type [encoding] emb sub uni object ID
        rows.append({"name": name, "type": " ".join(parts[1:-6]) if len(parts) > 7 else parts[1],
                     "emb": parts[-5], "sub": parts[-4]})
    return rows


def png_info(png: Path) -> dict[str, Any]:
    data = png.read_bytes()
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        raise ValueError("not a PNG")
    pos, info = 8, {}
    while pos < len(data):
        length = struct.unpack(">I", data[pos:pos + 4])[0]
        kind = data[pos + 4:pos + 8]
        body = data[pos + 8:pos + 8 + length]
        if kind == b"IHDR":
            info["width"], info["height"] = struct.unpack(">II", body[:8])
        elif kind == b"pHYs":
            ppx, ppy, unit = struct.unpack(">IIB", body)
            info["dpi_x"], info["dpi_y"] = (round(ppx * 0.0254), round(ppy * 0.0254)) if unit == 1 else (None, None)
        pos += 12 + length
    return info


def build() -> dict[str, Any]:
    pdf, png = FIG_DIR / "uv_gate_patch.pdf", FIG_DIR / "uv_gate_patch.png"
    fonts = pdf_fonts(pdf)
    info = png_info(png)
    vis_path = W.RESULTS / "visual_inspection.json"
    vis = W.load_strict_json(vis_path) if vis_path.exists() else {}
    png_sha = W.sha256_file(png)
    checks = {
        "pdf_fonts_arial_only": bool(fonts) and {f["name"] for f in fonts} <= ARIAL,
        "pdf_fonts_embedded": bool(fonts) and all(f["emb"] == "yes" for f in fonts),
        "png_300_dpi": info.get("dpi_x") == 300 and info.get("dpi_y") == 300,
        "png_visually_inspected": vis.get("png_sha256") == png_sha and vis.get("inspected") is True,
    }
    return {"pdf_file": f"figures/{pdf.name}", "pdf_sha256": W.sha256_file(pdf), "pdf_fonts": fonts,
            "png_file": f"figures/{png.name}", "png_sha256": png_sha, "png": info,
            "visual_inspection": vis, "checks": checks, "D.figures_ok": all(checks.values())}


def main(argv: list[str]) -> int:
    doc = build()
    if "--check" in argv:
        same = OUT.read_text(encoding="utf-8") == W.dump_strict_json(doc)
        print("figure_check --check:", "identical" if same else "DIFFERS")
        return 0 if same and doc["D.figures_ok"] else 1
    W.write_json(OUT, doc)
    print(f"fonts {[f['name'] for f in doc['pdf_fonts']]}; png {doc['png']}; checks {doc['checks']}")
    return 0 if doc["D.figures_ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
