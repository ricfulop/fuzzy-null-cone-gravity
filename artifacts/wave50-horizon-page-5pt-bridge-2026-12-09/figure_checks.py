"""Verify exported PDFs embed only Arial and PNGs are valid 300-dpi images."""
import json
from pathlib import Path
import re

from PIL import Image

HERE = Path(__file__).resolve().parent
FIGURES = HERE / "figures"
NAMES = ("fig1_horizon_page_h1", "fig2_5pt_cinf_factorization_h2", "fig3_unified_scale_ledger_h3")


def check():
    report = {}
    for name in NAMES:
        pdf_path = FIGURES / f"{name}.pdf"
        png_path = FIGURES / f"{name}.png"
        pdf_bytes = pdf_path.read_bytes()
        fonts = sorted(set(m.decode("latin1") for m in re.findall(rb"/BaseFont\s*/([^\s/<>\[\]()]+)", pdf_bytes)))
        non_arial = [f for f in fonts if "Arial" not in f]
        if not fonts or non_arial:
            raise ValueError(f"{pdf_path.name} has non-Arial or missing BaseFont entries: {fonts}")
        with Image.open(png_path) as im:
            w, h = im.size
            dpi = im.info.get("dpi", (0, 0))
            if w < 1500 or h < 500 or min(dpi) < 299:
                raise ValueError(f"{png_path.name} resolution/DPI below 300-dpi target: {w}x{h} @ {dpi}")
        report[name] = {"pdf_fonts": fonts, "png_size": [w, h], "png_dpi": [round(dpi[0]), round(dpi[1])]}
    return report


if __name__ == "__main__":
    print(json.dumps(check(), indent=2, sort_keys=True))
