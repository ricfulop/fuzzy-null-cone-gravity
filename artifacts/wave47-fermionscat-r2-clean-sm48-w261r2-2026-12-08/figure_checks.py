"""Read back the exported figure resolution and embedded font names."""
from pathlib import Path
import json
import subprocess

from PIL import Image

HERE = Path(__file__).resolve().parent
DPI = 300


def inspect():
    figures = {}
    for png in sorted((HERE/"figures").glob("*.png")):
        with Image.open(png) as im:
            im.load()
            dpi = im.info["dpi"]
            pixels = im.size
        assert all(round(component) == DPI for component in dpi)
        out = subprocess.check_output(["pdffonts",str(png.with_suffix(".pdf"))],text=True)
        names = sorted({line.split()[0].split("+")[-1] for line in out.splitlines()[2:]})
        assert names and all(name.startswith("Arial") for name in names)
        assert all("yes yes yes" in " ".join(line.split()) for line in out.splitlines()[2:])
        figures[png.stem] = {"pixel_dimensions":pixels,"dpi":[round(x) for x in dpi],"embedded_fonts":names}
    assert set(figures) == {"partial_wave_boundaries","species_horizon"}
    return figures


if __name__ == "__main__":
    print(json.dumps(inspect(),indent=2,sort_keys=True))
