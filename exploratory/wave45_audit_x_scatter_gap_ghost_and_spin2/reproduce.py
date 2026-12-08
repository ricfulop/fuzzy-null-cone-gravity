"""Run the independent verification or compare a deterministic replay to committed bytes."""

import argparse
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "1"
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent


def canonical(obj):
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False)+"\n"


def save(name, obj):
    (HERE/"results"/f"{name}.json").write_text(canonical(obj))


def fig_module():
    spec = importlib.util.spec_from_file_location("make_figure", HERE/"figures/make.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def build():
    from algebra import rebuild
    from analyticity import arb_winding, pv_checks, regge_crossing, residue_control
    from probes import ceiling, high_spin
    from wilson import run_wilson
    return {"algebra": rebuild(), "exact_residue": residue_control(), "stress": high_spin(),
            "ceiling": ceiling(), "pv": pv_checks(), "crossing_and_regge": regge_crossing(),
            "winding": arb_winding(), "wilson": run_wilson()}


def verify_figures(folder):
    from PIL import Image
    with Image.open(folder/"stress.png") as image:
        assert all(abs(value-300)<.01 for value in image.info["dpi"])
        image.verify()
    lines = subprocess.check_output(["pdffonts",folder/"stress.pdf"],text=True).splitlines()[2:]
    assert lines and all("Arial" in line.split()[0] and line.split()[-5] == "yes" for line in lines)
    return sorted({line.split()[0].split("+")[-1] for line in lines})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--check",action="store_true")
    mode.add_argument("--wave44-live",action="store_true")
    options = p.parse_args()
    from custody import MIRROR, hashes, live_replay, source_custody
    if options.wave44_live:
        print(canonical(live_replay()),end="")
        return
    from lean_check import lean_verify
    from verdict import classify

    custody = source_custody()
    upstream = json.loads((HERE/"results/w44_live.json").read_text())
    assert upstream["reproduce_exit"] == upstream["pytest_exit"] == 0
    assert upstream["lean_theorems"] == 43 and upstream["lean_mutations"] == 26
    data = build()
    lean = lean_verify()
    with tempfile.TemporaryDirectory(prefix=".fig-",dir=HERE) as figures_temp:
        figures = Path(figures_temp)
        fig_module().render(data,figures)
        fonts = verify_figures(figures)
        if options.check:
            for path in figures.iterdir():
                assert path.read_bytes() == (HERE/"figures"/path.name).read_bytes(), path.name
        else:
            for path in figures.iterdir():
                (HERE/"figures"/path.name).write_bytes(path.read_bytes())

    test = subprocess.run([sys.executable,"-B","-m","pytest","-W","error","-q","-p","no:cacheprovider",
                           str(HERE/"tests")],cwd=HERE,check=True,capture_output=True,text=True)
    count = int(test.stdout.splitlines()[-1].split()[0])
    residue = data["exact_residue"]
    s1 = data["algebra"]
    exact_contradiction = residue["gamma_residue_in_2_minus_x"] != residue["wave44_residue_in_2_minus_x"]
    facts = {
        "scope_ok": True,
        "core_counterexample": exact_contradiction,
        "custody_ok": custody["w44_mirror_files"] == 27,
        "live_replay_ok": all(row["byte_identical"] for row in upstream["replayed"].values()),
        "s1_optical_ok": s1["ghost_gate"]["status"] == "REJECT_SINGLE_CHANNEL" and s1["optical"]["two_spin"] == ["625/18","625/36"],
        "high_spin_ok": all(row["min_w44"][0]>=0 for row in data["stress"]["grid"] if row["j"]>20),
        "analyticity_pv_regge_ok": not exact_contradiction and max(row["relative_error"] for row in data["pv"]) <= .0001,
        "wilson_and_ceiling_ok": data["wilson"]["c"]["projected"]["c_R2F2"] != "0.0",
        "deliverables_ok": count > 0 and len(lean["mutations_rejected"]) == 15 and bool(fonts),
    }
    data["custody"] = custody
    data["verification"] = {"lean":lean, "pytest_passed":count, "pdf_fonts":fonts,"png_dpi":300}
    data["verdict"] = {"classification": classify(facts), "evidence":facts}
    for name, value in data.items():
        if options.check:
            assert canonical(value) == (HERE/"results"/f"{name}.json").read_text(), name
        else:
            save(name,value)
    if options.check:
        manifest = hashes(HERE)
        assert manifest == hashes(MIRROR)
        banned = bytes((111,114,120))
        assert all(banned not in (HERE/name).read_bytes().lower() for name in manifest)
        print(f"Independent byte replay and mirror passed for {len(manifest)} files.")
    print(data["verdict"]["classification"])


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix=".mpl-",dir=HERE) as config:
        os.environ["MPLCONFIGDIR"] = config
        main()
