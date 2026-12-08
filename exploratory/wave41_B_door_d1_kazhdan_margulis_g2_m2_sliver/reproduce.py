"""Build and check the Door D1 artifact bundle."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
import tempfile

import mpmath as mp
from PIL import Image

from calculations import evaluate
from crosscheck import replay
from figures import DPI, generate
from lean_audit import audit

TRACK = Path(__file__).resolve().parent
SLUG = "wave41-B-door-d1-kazhdan-margulis-g2-m2-sliver-2026-12-07"
ARTIFACT = TRACK.parents[1] / "artifacts" / SLUG
FIGURES = ("hyperbolic_bounds", "bbn_and_tolerances")
PRODUCTS = ("results.json", "crosscheck.json", "lean_audit.json",
            "figure_audit.json", "Certificate.lean") + tuple(
    f"{stem}.{extension}" for stem in FIGURES for extension in ("pdf", "png")
)


def encode(value):
    if isinstance(value, mp.mpf) and mp.isfinite(value):
        return mp.nstr(value, 54)
    raise TypeError(f"Unexpected JSON value of type {type(value).__name__}")


def strict_load(text):
    def reject(token):
        raise ValueError(f"Invalid JSON constant {token}")

    def unique(pairs):
        result = dict(pairs)
        if len(result) != len(pairs):
            raise ValueError("Duplicate keys")
        return result

    return json.loads(text, parse_constant=reject, object_pairs_hook=unique)


def dump(value, name, output):
    text = json.dumps(value, indent=2, sort_keys=True, default=encode, allow_nan=False) + "\n"
    strict_load(text)
    (output / name).write_text(text, encoding="utf-8")


def build(output):
    data = evaluate()
    dump(data, "results.json", output)
    dump(replay(), "crosscheck.json", output)
    dump(audit(), "lean_audit.json", output)
    shutil.copyfile(TRACK / "lean" / "DoorD1.lean", output / "Certificate.lean")
    generate(data, output)
    figure_audit = {}
    for stem in FIGURES:
        with Image.open(output / f"{stem}.png") as png:
            assert png.size[0] == round(7 * DPI)
            assert all(abs(dpi - DPI) < 0.02 for dpi in png.info["dpi"])
            figure_audit[stem] = {"png_pixels": list(png.size), "dpi": DPI}
        fonts = subprocess.run(["pdffonts", output / f"{stem}.pdf"], capture_output=True,
                               check=True, text=True).stdout.splitlines()[2:]
        assert fonts and all("Arial" in line and line.split()[-5] == "yes" for line in fonts), fonts
        figure_audit[stem]["pdf_embedded_fonts"] = [line.split()[0].split("+")[-1] for line in fonts]
    dump(figure_audit, "figure_audit.json", output)


def verify_manifest(output):
    manifest = output / "SHA256SUMS"
    records = dict(line.split("  ", 1)[::-1] for line in manifest.read_text().splitlines())
    expected = {path.name for path in output.iterdir() if path.is_file() and path != manifest}
    assert set(records) == expected
    for name in expected:
        assert sha256((output / name).read_bytes()).hexdigest() == records[name], name


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write", action="store_true")
    opts = cli.parse_args()
    if opts.write:
        ARTIFACT.mkdir(parents=True, exist_ok=True)
        build(ARTIFACT)
        return
    with tempfile.TemporaryDirectory(prefix="door-d1-replay-") as directory:
        replayed = Path(directory)
        build(replayed)
        for name in PRODUCTS:
            assert (replayed / name).read_bytes() == (ARTIFACT / name).read_bytes(), name
    verify_manifest(ARTIFACT)
    print("Reproduced 4 JSON files, the Lean certificate and 4 figure files byte for byte. Manifest verified.")


if __name__ == "__main__":
    main()
