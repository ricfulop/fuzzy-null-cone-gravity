"""Read the pinned evidence and rebuild the standalone letter offline."""

import argparse
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction

ROOT = Path(__file__).resolve().parent
BASE = "555dc9ba6f3f0ca7b04ccd3ddd44d4a98d95397f"
GEOMETRY = "wave54_b2_sl2cq_decoupling_dynamical"
TRACE = "wave55_audit_x_b2_sl2cq_decoupling"
PRODUCT = "wave53_b5_regulator_dictionary"
PRODUCT_AUDIT = "wave53_audit_x_b5_regulator_dictionary"
PAPER = "paper6_ncqg"
STEMS = (
    "fig1_lorentz_shell_split_and_conditioning",
    "fig2_partial_trace_obstruction_and_regulators",
)


def run(*args, cwd=ROOT, env=None):
    result = subprocess.run(args, cwd=cwd, env=env, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f"{args[0]} failed:\n{result.stdout}")
    return result.stdout


def archive(directory, filename):
    """Read by Git object so edits or sibling sequences cannot substitute inputs."""
    path = f"exploratory/{directory}/results/{filename}.json"
    return json.loads(run("git", "show", f"{BASE}:{path}"))


def sharp_rows(data, depth):
    return sorted((row for row in data["rows"]
                   if row["profile"] == "sharp" and row["depth"] == depth),
                  key=lambda row: row["area"])


def scientific(value, places):
    mantissa, exponent = f"{value:.{places}e}".split("e")
    return rf"{mantissa}\times10^{{{int(exponent)}}}"


def rational(value):
    q = Fraction(value)
    return rf"\frac{{{q.numerator}}}{{{q.denominator}}}"


def numbers_tex():
    sweep = sharp_rows(archive(GEOMETRY, "sweep"), 24)
    band = sharp_rows(archive(GEOMETRY, "supplement"), 24)[-1]["spectral_bands"]["g"]
    fits = archive(GEOMETRY, "summary")["finite_window_fits"]
    boost_fit = fits["algebra"]["g/boost/interior_inputs"]["area_at_fixed_depth"]["sharp/24"]
    edge_fit = fits["exchange"]["gf/edge_block_lower_bound"]["area_at_fixed_depth"]["sharp/24"]
    audit = archive(TRACE, "probe2_analysis")["stress_test_n32"]
    deep = audit["profiles"]["sharp"]
    conditioning = audit["coarse_area_conditioning_diagnostic"]["N32_A1024_sharp_gf"]
    matter = archive(TRACE, "probe4_inv1_deformation")
    angular = archive(PRODUCT, "pillar_b5a")["counterexamples"]["L2_quartic_P2"]
    lean = archive(TRACE, "probe5_lean")
    product_lean = archive(PRODUCT, "lean_audit")
    product_audit = archive(PRODUCT_AUDIT, "lean")
    values = {
        "AreaPowers": ",".join(str(int(math.log2(row["area"]))) for row in sweep),
        "DepthBase": sweep[-1]["depth"],
        "DepthDeep": audit["depth_scaling_sharp"]["A_8388608"]["depths"][-1],
        "CrossInside": scientific(sweep[-1]["algebra"]["g"]["cross"]["interior_inputs"], 1),
        "CrossBand": f'{band["cross_spectral_band"]:.2f}',
        "EndAreaPower": int(math.log2(sweep[-1]["area"])),
        "CoarseAreaPower": int(math.log2(sweep[0]["area"])),
        "FineAreaPower": int(math.log2(deep["slopes"]["boost_interior_last4"]["points"][1])),
        "NoisePower": round(math.log10(conditioning["delta_gram_norm_from_1e15_noise"]
                                       / conditioning["noise_amplification_factor"])),
        "BandRank": band["spectral_rank"],
        "BandOverlap": f'{band["spectral_top_shell_overlap"]:.0f}',
        "BoostBase": f'{boost_fit["slope"]:.5f}',
        "EdgeBase": f'{edge_fit["slope"]:.5f}',
        "BoostDeep": f'{deep["slopes"]["boost_interior_last4"]["slope"]:.5f}',
        "PairDeep": f'{deep["slopes"]["gf_edge_secant_2p18_to_2p23"]:.5f}',
        "TripleDeep": f'{deep["slopes"]["ggf_edge_secant_2p18_to_2p23"]:.5f}',
        "FineParameter": f'{deep["A_2p18"]["h_J2"]:.4f}',
        "CoarseParameter": f'{deep["A_2p10"]["h_J2"]:.2f}',
        "NoiseAmplification": scientific(conditioning["noise_amplification_factor"], 2),
        "MatterDim": matter["inv1_slab"]["dimension"],
        "MatterNorm": f'{matter["inv1_slab"]["stress_norm"]:.12f}',
        "MatterSlope": f'{matter["fixed_site_matter_scaling"]["slopes"]["gf"]:.6f}',
        "MatterWordCount": len(matter["fixed_site_matter_scaling"]["slopes"]),
        "Associator": rational(
            archive(PRODUCT_AUDIT, "independent")["A"]["associator_L2_P2_P2_P1"].replace("*x", "")
        ),
        "QuarticLoss": rational(angular["relative_missing_sq"]),
        "LeanGeometry": archive(GEOMETRY, "lean")["axiom_free"],
        "LeanTrace": lean["audit_lean_certificate"]["axiom_free"],
        "LeanProduct": product_lean["theorems"],
        "LeanProductAudit": product_audit["audit"]["theorems"],
        "LeanVersion": product_lean["version"],
    }
    return "".join(rf"\newcommand{{\{name}}}{{{value}}}" + "\n"
                   for name, value in values.items())


def pdf_text(path):
    return run("pdftotext", "-layout", str(path), "-")


def page_count(path):
    return int(re.search(r"(?m)^Pages:\s+(\d+)$", run("pdfinfo", str(path)))[1])


def audit_figure(path):
    rows = [line.split() for line in run("pdffonts", str(path)).splitlines()[2:] if line]
    assert rows, path.name
    fonts = {row[0].split("+")[-1] for row in rows}
    assert fonts <= {"ArialMT", "Arial-BoldMT"}, fonts
    assert all(row[-5] == "yes" for row in rows), rows
    rasters = run("pdfimages", "-list", str(path)).splitlines()[2:]
    assert not rasters, rasters
    return fonts


def hygiene_counts():
    groups = {
        "workflow": re.compile(
            r"\b(?:wave\s*\d+|pr\s*#\s*\d+|track\s*\d+|tas[k]-0|c1[a]-n1|"
            r"finish\s+line|boundary\s+[1-5]|schema\s+v\d+|sp" r"ark)\b", re.I),
        "phrasing": re.compile(
            r"\b(?:delv[e]|tapestr[y]|landscap[e]|under" r"score|paradig[m]|synerg[y]|pivota[l]|real[m]|"
            r"testamen[t]|groundbreakin[g]|transformativ[e]|holisti[c]|unprecedente[d]|"
            r"multifacete[d]|intricat[e]|beaco[n]|myria[d]|nuance[d]|foste[r]|leverag[e])s?\b", re.I),
        "private": re.compile(r"/(?:Users|home)/|sp" r"ark-0808|100\.76\.107\.42|chat_[0-9a-f]{8}"),
        "reserved": re.compile("o" + "r" + "x", re.I),
        "dash": re.compile(r"[\u2013\u2014]"),
    }
    counts = dict.fromkeys(groups, 0)
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file():
            continue
        if path.suffix in {".pdf", ".png"}:
            counts["reserved"] += path.read_bytes().lower().count(b"o" + b"r" + b"x")
        if path.suffix in {".tex", ".bib", ".md", ".py"}:
            content = path.read_text()
        elif path.suffix == ".pdf":
            content = pdf_text(path)
        elif path.suffix == ".svg":
            content = path.read_text()
        else:
            continue
        for name, pattern in groups.items():
            matches = list(pattern.finditer(content))
            counts[name] += len(matches)
            for match in matches:
                line = content.count("\n", 0, match.start()) + 1
                print(f"{path.relative_to(ROOT)}:{line}: {name}: {match[0]}")
    return counts


def build(output):
    """Build in a temporary directory and return the path of its final PDF."""
    for name in (f"{PAPER}.tex", "references_ncqg.bib", "numbers_ncqg.tex"):
        shutil.copyfile(ROOT / name, output / name)
    (output / "figures").mkdir()
    for stem in STEMS:
        shutil.copyfile(ROOT / "figures" / f"{stem}.pdf", output / "figures" / f"{stem}.pdf")
    env = os.environ | {
        "SOURCE_DATE_EPOCH": run("git", "show", "-s", "--format=%ct", BASE).strip(),
        "TZ": "UTC",
        "LC_ALL": "C",
    }
    latex = ("pdflatex", "-halt-on-error", "-interaction=nonstopmode", f"{PAPER}.tex")
    run(*latex, cwd=output, env=env)
    bib = run("bibtex", PAPER, cwd=output, env=env)
    run(*latex, cwd=output, env=env)
    final = run(*latex, cwd=output, env=env)
    issues = re.findall(r"(?im)^.*(?:warning|undefined|overfull|underfull|^!).*$", final + bib)
    assert not issues, issues
    return output / f"{PAPER}.pdf"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="run the offline verification suite")
    parser.add_argument("--build", action="store_true", help="regenerate figures, numbers, and PDF")
    args = parser.parse_args()
    if args.check == args.build:
        parser.error("choose exactly one of --check or --build")
    if args.check:
        print(run(sys.executable, "-B", "-m", "pytest", "-q", "-p", "no:cacheprovider",
                  env=os.environ | {"PYTHONDONTWRITEBYTECODE": "1"}), end="")
    else:
        (ROOT / "numbers_ncqg.tex").write_text(numbers_tex())
        run(sys.executable, "-B", "figures/make_paper6_figures.py")
        with tempfile.TemporaryDirectory() as temp:
            pdf = build(Path(temp))
            shutil.copyfile(pdf, ROOT / pdf.name)


if __name__ == "__main__":
    main()
