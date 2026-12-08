"""Rebuild or compare audit results, Lean checks, and deterministic figures."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import os
import re
import shutil
import subprocess

from PIL import Image

from audit import ROOT, calculate
from figures import draw

FROZEN = {
    "design_gate.json": "4e709d0fe806df8eb48884b6201144c0424d76b38d2b6ad09d2dfe3bce43f359",
    "verdict.py": "3be77abb594bde35ecf90d3048768bf3a997f762d019aeb30ecc6e1855ee1cc6",
    "test_gate.py": "4588e7f3ea2f211715a4de5682d24c30bf55f0c8768ba6bb7b7d00bc81b127f9",
}
MUTATIONS = {
    "joyce_false_b3": ("1 + 3 = 4", "1 + 3 = 2"),
    "tcs_raised_floor": ("plus + minus + bulk ≥ 4", "plus + minus + bulk ≥ 5"),
    "etcs_raised_floor": ("matching + bulk ≥ 3", "matching + bulk ≥ 4"),
    "meson_missing_square": ("9 * 5", "30 * 5"),
    "hydra_wrong_offset": ("43 * (2 - 2)", "43 * (2 - 1)"),
    "hydra_bad_threshold": ("17 * 49 * 16", "90 * 49 * 16"),
    "wrong_bhsr_prior": ("169 * 30 * 30", "196 * 30 * 30"),
    "unstable_formal_fterm": ("4 * 13 < 2 * 7 * 4", "4 * 15 < 2 * 7 * 4"),
}


def reject_constant(value):
    raise ValueError(f"Non-JSON constant {value}")


def unique_object(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("Duplicate JSON key")
    return result


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique_object,
                      parse_constant=reject_constant)


def write_json(path, value):
    rendered = json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    path.write_text(rendered, encoding="utf-8")


def command(args, *, check=True):
    return subprocess.run(args, check=check, text=True, capture_output=True, timeout=30)


def verify_lean(temp):
    lean = os.environ.get("N3_LEAN") or shutil.which("lean") or str(Path.home()/".elan/bin/lean")
    version = command([lean, "--version"]).stdout
    if re.search(r"\bversion 4\.36\.0,", version) is None:
        raise RuntimeError("Lean 4.36.0 is required")
    source = ROOT / "lean/Audit.lean"
    original = source.read_text()
    if re.search(r"^\s*import\s|\bClassical\.choice\b|\bnative_decide\b|\bsorry\b", original, re.M):
        raise ValueError("Lean certificate violated the pure-Init constraints")
    run = [lean, "-j", "1"]
    axioms = command(run + [str(source)]).stdout.splitlines()
    if len(axioms) != 10 or any("choice" in line or "sorry" in line or "warning" in line for line in axioms):
        raise ValueError("Unexpected Lean axiom or theorem inventory")
    mutated = temp/"Mutated.lean"
    results = {}
    for name, (old, new) in MUTATIONS.items():
        if original.count(old) != 1:
            raise ValueError(f"Ambiguous mutation for {name}")
        mutated.write_text(original.replace(old, new, 1))
        verdict = command(run + [str(mutated)], check=False)
        # Demand a substantive proof failure in the edited file.
        report = verdict.stdout + verdict.stderr
        if verdict.returncode == 0 or not re.search(r"error:|error\(lean\.", report):
            raise AssertionError(f"Invalid or accepted mutation: {name}")
        results[name] = "rejected"
    return {"version": "4.36.0", "theorems": axioms, "mutations": results,
            "rejected": len(results)}


def verify_figures(directory):
    pdf = directory / "racetrack_sensitivity.pdf"
    rows = command(["pdffonts", str(pdf)]).stdout.splitlines()[2:]
    fonts = [row.split() for row in rows if row.strip()]
    if not fonts or any(re.fullmatch(r"(?:[A-Z]{6}\+)?ArialMT", row[0]) is None
                        or row[-5] != "yes" for row in fonts):
        raise ValueError(f"Unexpected or unembedded PDF font: {rows}")
    with Image.open(directory / "racetrack_sensitivity.png") as png:
        if any(abs(dpi-300) > 0.01 for dpi in png.info["dpi"]):
            raise ValueError("Incorrect PNG DPI")
        return {"pdf_fonts": ["ArialMT"], "embedded": True, "dpi": 300,
                "pixels": list(png.size)}


def reproduce(destination):
    for name, expected in FROZEN.items():
        if sha256((ROOT/name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Frozen gate drift: {name}")
    for path in sorted(ROOT.glob("inputs/*.json")):
        read_json(path)
    out_results, out_figures = destination/"results", destination/"figures"
    out_results.mkdir()
    out_figures.mkdir()
    result = calculate(read_json)
    draw(result, out_figures)
    write_json(out_results/"audit.json", result)
    write_json(out_results/"lean.json", verify_lean(destination))
    write_json(out_results/"figure_fonts.json", verify_figures(out_figures))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    options = parser.parse_args()
    with TemporaryDirectory(prefix="wave30-n3-") as tmp:
        temp = Path(tmp)
        reproduce(temp)
        files = sorted(path for d in ("results", "figures") for path in (temp/d).iterdir())
        for generated in files:
            relative = generated.relative_to(temp)
            target = ROOT/relative
            if options.check:
                if target.read_bytes() != generated.read_bytes():
                    raise AssertionError(f"Reproduction mismatch: {relative}")
            else:
                shutil.copyfile(generated, target)
        for folder in ("results", "figures"):
            expected = {path.name for path in files if path.parent.name == folder}
            if {path.name for path in (ROOT/folder).iterdir()} != expected:
                raise AssertionError(f"Unexpected files in {folder}")
    print(f"{len(files)} deterministic outputs verified" if options.check else f"{len(files)} outputs written")


if __name__ == "__main__":
    main()
