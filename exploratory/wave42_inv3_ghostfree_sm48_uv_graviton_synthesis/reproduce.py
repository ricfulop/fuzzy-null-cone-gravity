"""Replay both inverse problems and compare committed outputs byte for byte."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
FREEZE = "63266a20040a78170c3b0b55fc0e58805ecde010"
THREAD_ENV = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
              "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS")
QUARANTINE = ("c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
              "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
              "417c8bef2b3726c30a28f50eb7ae417347029945")


def set_single_thread():
    for variable in THREAD_ENV:
        os.environ[variable] = "1"


def verify_freeze(repo, baseline):
    lane = "exploratory/wave42_inv3_ghostfree_sm48_uv_graviton_synthesis"
    parent = subprocess.check_output(["git", "rev-parse", f"{FREEZE}^"], cwd=repo, text=True)
    if parent.strip() != baseline:
        raise ValueError("The freeze did not branch directly from the pinned baseline.")
    for ref in QUARANTINE:
        code = subprocess.run(["git", "merge-base", "--is-ancestor", ref, "HEAD"],
                              cwd=repo).returncode
        if code != 1:
            raise ValueError(f"Unexpected ancestry status for {ref}: {code}")
    for name in ("design_gate.json", "verdict.py"):
        frozen = subprocess.check_output(["git", "show", f"{FREEZE}:{lane}/{name}"], cwd=repo)
        if frozen != (ROOT / name).read_bytes():
            raise ValueError(f"Frozen file {name} was modified.")


def verify_fonts(directory):
    from PIL import Image

    stem = directory / "figures/dispersion_and_continuum"
    table = subprocess.check_output(["pdffonts", str(stem.with_suffix(".pdf"))], text=True)
    rows = [row.split() for row in table.splitlines()[2:]]
    if not rows or any("Arial" not in row[0] or row[-5] != "yes" for row in rows):
        raise ValueError(table)
    with Image.open(stem.with_suffix(".png")) as png:
        if any(abs(dpi - 300) > 0.05 for dpi in png.info["dpi"]):
            raise ValueError("PNG resolution is not 300 dpi.")
        return {"pdf_fonts": sorted(row[0].split("+")[-1] for row in rows),
                "png_dpi": 300, "png_pixels": list(png.size)}


def generate(repo, temp):
    from continuum import continuum_results
    from dispersion import dispersion_results
    from figures.plot import make_figure
    from lean_verify import verify_lean
    from link1 import BASELINE, link1_results

    verify_freeze(repo, BASELINE)
    dispersion = dispersion_results()
    continuum = continuum_results()
    links = link1_results(repo)
    make_figure(temp / "figures", continuum)
    data = {
        "dispersion": dispersion, "continuum": continuum, "link1": links,
        "lean": verify_lean(ROOT / "Spectral.lean", temp),
        "figure": verify_fonts(temp), "remote_compute_usd": 0,
    }
    (temp / "results.json").write_text(json.dumps(data, allow_nan=False, indent=2) + "\n")
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = parser.parse_args()
    set_single_thread()
    repo = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=ROOT,
                                        text=True).strip())
    targets = ("results.json", "figures/dispersion_and_continuum.pdf",
               "figures/dispersion_and_continuum.png", "figures/dispersion_and_continuum.svg")
    with tempfile.TemporaryDirectory() as directory:
        temp = Path(directory)
        data = generate(repo, temp)
        for name in targets:
            source, target = temp / name, ROOT / name
            if args.write:
                shutil.copyfile(source, target)
            elif sha256(source.read_bytes()).digest() != sha256(target.read_bytes()).digest():
                raise ValueError(f"Replay byte mismatch: {name}")
        print(f"{len(targets)}/4 outputs {'verified' if args.check else 'written'}, "
              f"{len(data['dispersion'])} Arb contours, "
              f"{len(data['link1']['pinned_sha256'])} baseline pins, "
              f"{len(data['lean']['theorems'])} Lean theorems and "
              f"{len(data['lean']['mutations_killed'])} rejected mutations.")
        print(data["link1"]["classification"])


if __name__ == "__main__":
    main()
