"""Check deliverable text, figure metadata, font embedding and PNG resolution."""
import json
from pathlib import Path
import re

import fitz
from PIL import Image

HERE = Path(__file__).resolve().parent
TOKEN = bytes([111, 114, 120])
HOST = bytes([47, 85, 115, 101, 114, 115, 47])


def scan(raw, path):
    if TOKEN in raw.lower() or HOST in raw:
        raise ValueError(f"Forbidden text in {path}")


def check():
    figures = []
    files = [p for p in HERE.rglob("*") if p.is_file()]
    for path in files:
        name = path.relative_to(HERE).as_posix()
        if path.is_symlink() or path.suffix in {".pyc", ".olean"} or "__pycache__" in path.parts:
            raise ValueError(f"Generated cache or link: {name}")
        if path.suffix == ".pdf":
            with fitz.open(path) as doc:
                scan(json.dumps(doc.metadata).encode(), name)
                fonts = set()
                for page in doc:
                    scan(page.get_text().encode(), name)
                    for font in page.get_fonts():
                        basefont = font[3].split("+")[-1]
                        fonts.add(basefont)
                        if not re.fullmatch(r"Arial(?:MT|-BoldMT|-ItalicMT|-BoldItalicMT)", basefont):
                            raise ValueError(f"Unexpected PDF typeface in {name}: {basefont}")
                if not fonts:
                    raise ValueError(f"No embedded text fonts in {name}")
                figures.append({"file": name, "fonts": sorted(fonts)})
        elif path.suffix == ".png":
            with Image.open(path) as image:
                scan(json.dumps(image.text).encode(), name)
                dpi = image.info.get("dpi", ())
                if len(dpi) != 2 or not all(abs(v - 300) < 0.01 for v in dpi):
                    raise ValueError(f"Unexpected raster resolution: {dpi}")
                figures.append({"file": name, "dpi": list(dpi), "pixels": list(image.size)})
        elif path.suffix in {".py", ".json", ".lean", ".md", ".sh", ".svg", ".xml", ".txt"}:
            scan(path.read_bytes(), name)
    return {"files_checked": len(files), "figures": sorted(figures, key=lambda x: x["file"])}


if __name__ == "__main__":
    print(json.dumps(check(), sort_keys=True))
