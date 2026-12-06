"""Regenerate evidence, or compare bytes and rebuild the arithmetic certificate."""
import argparse
import io
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

import matplotlib as mpl
mpl.use("Agg")
from matplotlib import font_manager, pyplot as plt

from audit import results

ROOT = Path(__file__).resolve().parent
MUTATIONS = (
    ("onePointCube : Int := 56", "onePointCube : Int := 30", "f11OnePoint"),
    ("twoPointCube : Int := 48", "twoPointCube : Int := 18", "f11TwoPoints"),
    ("threePointCube : Int := 40", "threePointCube : Int := 10", "f11ThreePoints"),
    ("lineBlowupCube : Int := 46", "lineBlowupCube : Int := 6", "f11LineBlowup"),
    ("[(-2,0),", "[(-2,2),", "exceptionalIndexAndDisjointness"),
    ("[((2,1,5,2),2,1)]", "[((2,1,5,2),2,2)]", "uniqueLift31"),
    ("[((2,1,5,4),2,3)]", "[((2,1,5,4),2,1)]", "uniqueLift32"),
    ("tadpoleNumerator : Int := 13429", "tadpoleNumerator : Int := 13430", "nonintegralTadpole"),
    ("fluxNormNumerator : Int := 1979", "fluxNormNumerator : Int := 395", "wuFailure"),
    ("shiftOrder : Int := 9480", "shiftOrder : Int := 12", "saturationVeto"),
)


def lean_binary():
    binary = os.environ.get("LEAN_BIN") or shutil.which("lean")
    if binary is not None:
        return binary
    fallback = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
    if fallback.is_file():
        return str(fallback)
    raise RuntimeError("Lean 4.36.0 required; set LEAN_BIN")


def certify():
    lean = lean_binary()
    version = subprocess.check_output([lean, "--version"], text=True)
    assert "version 4.36.0," in version, version
    certificate = ROOT/"Certificate.lean"
    source = certificate.read_text()
    assert re.findall(r"^import .+$", source, re.M) == ["import Init"]
    assert not any(word in source for word in ("sorry", "Classical.choice", "native_decide"))
    checked = subprocess.run(["nice", "-n", "19", lean, str(certificate)],
                             capture_output=True, text=True, check=True)
    assert not checked.stdout and not checked.stderr, checked
    with TemporaryDirectory(dir=ROOT) as directory:
        for index, (original, replacement, theorem) in enumerate(MUTATIONS):
            assert source.count(original) == 1
            mutated = source.replace(original, replacement)
            start = next(i for i, line in enumerate(mutated.splitlines(), 1)
                         if line.startswith(f"theorem {theorem} "))
            path = Path(directory)/f"Mutation{index}.lean"
            path.write_text(mutated)
            checked = subprocess.run(["nice", "-n", "19", lean, str(path)],
                                     capture_output=True, text=True)
            output = checked.stdout+checked.stderr
            assert checked.returncode == 1, output
            assert re.search(rf":(?:{start}|{start+1}|{start+2}):\d+: error", output), output
            assert "Tactic `decide`" in output, output
    return len(re.findall(r"^theorem ", source, re.M)), len(MUTATIONS)


def figures(data):
    font_manager.findfont("Arial", fallback_to_default=False)
    with mpl.rc_context({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": 0.7, "figure.dpi": 300}):
        fig, (a,b) = plt.subplots(1, 2, figsize=(6.95,2.85), layout="constrained",
                                 gridspec_kw={"width_ratios": [1.13,1]})
        names = ["One point", "Two points", "Three points", "Two points + line"]
        records = data["bases"][1:]
        values = [entry["c1_cubed"] for entry in records]
        bars = a.barh(names, values, color="#276889", height=0.56)
        a.bar_label(bars, padding=4, size=8)
        a.axvline(30, color="#A35226", linewidth=1.0, linestyle="--")
        a.set_xlim(0,64)
        a.invert_yaxis()
        a.set_xlabel("Anticanonical cube")
        a.text(0.01,1.04,"(a) F11 tadpole test",transform=a.transAxes,weight="bold")
        lifts = [sum(len(row["lifts"]) for row in entry["paired_tops"]) for entry in records]
        b.barh(names, lifts, height=0.56, color="#276889", label="Nef lifts")
        for i, value in enumerate(lifts):
            b.text(value+0.1,i,str(value),va="center")
        b.scatter([0]*len(names),range(len(names)),s=25,facecolor="white",
                  edgecolor="#A35226",zorder=3,clip_on=False,label="Quantized lifts")
        b.set_xlim(0,2.6)
        b.set_xticks([0,1,2])
        b.set_yticklabels([])
        b.invert_yaxis()
        b.set_xlabel("Matter-parity presentations")
        b.text(0.01,1.04,"(b) Coefficient and flux tests",transform=b.transAxes,weight="bold")
        b.legend(loc="lower right", frameon=False, fontsize=7)
        pdf, png = io.BytesIO(), io.BytesIO()
        fig.savefig(pdf, format="pdf", dpi=300, metadata={"CreationDate": None, "ModDate": None})
        fig.savefig(png, format="png", dpi=300, metadata={"Software": "Matplotlib"})
        plt.close(fig)
    return {"summary.pdf": pdf.getvalue(), "summary.png": png.getvalue()}


def hygiene():
    banned = bytes((111, 114, 120))
    personal_path = b"/" + b"Users/"
    for path in ROOT.iterdir():
        if path.is_file():
            content = path.read_bytes()
            assert banned not in content, path.name
            assert personal_path not in content, path.name


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    data = results()
    outputs = {
        "results.json": (json.dumps(data, indent=2, sort_keys=True, allow_nan=False)+"\n").encode(),
        **figures(data),
    }
    for name, content in outputs.items():
        target = ROOT/name
        if args.check:
            assert target.read_bytes() == content, name
        else:
            target.write_bytes(content)
    theorems, mutations = certify()
    hygiene()
    print(f"{len(outputs)} {'byte-identical' if args.check else 'regenerated'} outputs")
    print(f"Lean 4.36.0: {theorems} theorems, 0 warnings, {mutations} live failing mutations")


if __name__ == "__main__":
    main()
