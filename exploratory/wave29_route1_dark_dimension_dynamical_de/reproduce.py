"""Regenerate and verify the Wave 29 Route I evidence, with no upstream writes."""

import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

THREAD_VARIABLES = (
    "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS",
)
for variable in THREAD_VARIABLES:
    os.environ[variable] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

from fractions import Fraction as Q
from threadpoolctl import threadpool_limits

import cosmology
import physics

HERE = Path(__file__).resolve().parent
BASELINE = "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
FREEZE = "20f8ce4347c6f0ebbe73b37c7ee714975b727690"
LANE = "exploratory/wave29_route1_dark_dimension_dynamical_de"
QUARANTINED = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
)
UPSTREAM = {
    "A5": ("A5_common_cross_channel_cert", "wave25_handoff.json", "a5_verdict"),
    "A1c": ("A1c_wgc_matrix_cert", "wave25_handoff.json", "track_verdict"),
    "A2d": ("A2d_hh_flatspace_b4_corridor", "wave25_handoff.json", "overall_verdict"),
    "A3g": ("A3g_hpsi_allspin_bmax_corridor", "a3g_handoff.json", "overall_verdict"),
}


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def read(path):
    return json.loads(path.read_text())


def git(repo, *args, check=True):
    return subprocess.run(["git", "-C", str(repo), *args], capture_output=True, check=check)


def pinned(repo, ref, relative, actual=None):
    raw = git(repo, "show", f"{ref}:{relative}").stdout
    if raw != (actual or repo / relative).read_bytes():
        raise ValueError(f"Pinned source changed: {relative}")
    return hashlib.sha256(raw).hexdigest()


def confirm_provenance(repo):
    if git(repo, "rev-parse", f"{FREEZE}^").stdout.decode().strip() != BASELINE:
        raise ValueError("The freeze parent differs from the declared baseline")
    for quarantined in QUARANTINED:
        if git(repo, "merge-base", "--is-ancestor", quarantined, FREEZE,
               check=False).returncode != 1:
            raise ValueError(f"Failed quarantined-ancestor check for {quarantined}")
    return {name: pinned(repo, FREEZE, f"{LANE}/{name}", HERE/name)
            for name in ("design_gate.json", "verdict.py")}


def lean_verify(lean):
    version = subprocess.check_output([lean, "--version"], text=True)
    if "version 4.36.0," not in version:
        raise ValueError(version)
    path = HERE/"RouteI.lean"
    code = path.read_text()
    text = subprocess.check_output([lean, "-DwarningAsError=true", str(path)], text=True)
    names = re.findall(r"^theorem (\w+)", code, re.M)
    declared = re.findall(r"^import (\S+)", code, re.M)
    if declared != ["Init"] or re.search(r"\b(sorry|admit|axiom)\b", code):
        raise ValueError("Unexpected proof trust boundary")
    lines = text.splitlines()
    if len(lines) != len(names):
        raise ValueError(text)
    axioms = set()
    for name, line in zip(names, lines, strict=True):
        match = re.fullmatch(rf"'{name}' (?:depends on axioms: \[(.+)\]|does not depend on any axioms)", line)
        if match is None:
            raise ValueError(line)
        if match[1]:
            axioms.update(match[1].split(", "))
    if not axioms <= {"propext", "Quot.sound"}:
        raise ValueError(axioms)
    replacements = (
        ("20000 * n ≤ n + 1", "1 * n ≤ n + 1"),
        ("massNum < 3000 * massDen", "massNum < 2300 * massDen"),
        ("(3000000000 : Nat)^3", "(1000000000 : Nat)^3"),
        ("(3000000000 : Nat)^4 * 1000000000^2", "(100 : Nat)^4 * 1000000000^2"),
        ("24000000000000000000000000000000000 * 10^27", "1"),
        ("a + 36 * c ≥ 0", "a + 36 * c ≤ 0"),
        ("heat : radiusNum ≤ 59 * radiusDen", "heat : radiusNum ≤ 90 * radiusDen"),
    )
    with TemporaryDirectory(dir=HERE) as scratch:
        mutant = Path(scratch)/"Mutation.lean"
        for original, damaged in replacements:
            if code.count(original) != 1:
                raise ValueError(original)
            mutant.write_text(code.replace(original, damaged, 1))
            outcome = subprocess.run([lean, "-DwarningAsError=true", str(mutant)],
                                     capture_output=True, text=True)
            if outcome.returncode != 1 or "error:" not in outcome.stdout:
                raise ValueError(f"Invalid mutation result for {damaged}")
    return {"theorems": len(names), "axioms": sorted(axioms),
            "warnings": 0, "sorry": 0, "mutation_kills": len(replacements)}


def pinned_modules(repo):
    base = repo / "exploratory"
    bao = base / "wave25_E_bao_cpl"
    gravity = base / "wave25_E_short_range_gravity"
    matrix = base / "wave25_E_link4_inverse_filter_matrix"
    paths = [
        *(bao/name for name in ("bao_model.py", "verdict.py", "region_grid.py",
                               "design_gate.json", "calibration_g2b_status.json",
                               "region_grid_status.json")),
        *sorted((bao/"data").glob("*.txt")),
        gravity/"reproduce.py", gravity/"design_gate.json",
        matrix/"classifier.py", matrix/"matrix_handoff.json",
        *(base/("wave25_"+lane)/handoff for lane, handoff, _ in UPSTREAM.values()),
    ]
    pins = {str(path.relative_to(repo)): pinned(repo, BASELINE, str(path.relative_to(repo)))
            for path in paths}
    # region_grid uses flat sibling imports. Restore interpreter state after
    # loading so the two projects' verdict modules cannot shadow one another.
    aliases = {"bao_model": load("w25_bao_model", bao/"bao_model.py"),
               "verdict": load("w25_bao_verdict", bao/"verdict.py")}
    prior = {key: sys.modules.get(key) for key in aliases}
    old_path = list(sys.path)
    sys.modules.update(aliases)
    try:
        region = load("w25_region", bao/"region_grid.py")
    finally:
        sys.path[:] = old_path
        for key, module in prior.items():
            if module is None:
                del sys.modules[key]
            else:
                sys.modules[key] = module
    return (pins, region, load("w25_gravity", gravity/"reproduce.py"),
            load("w25_matrix", matrix/"classifier.py"), read(bao/"region_grid_status.json"))


def link1(repo, dd):
    result = {}
    for key, (lane, handoff, field) in UPSTREAM.items():
        record = read(repo/"exploratory"/("wave25_"+lane)/handoff)
        result[key] = {"verdict": record[field],
                       "link1_full_pass_granted": record["link1_full_pass_granted"]}
        if key == "A5":
            result[key]["common_M_GeV"] = record["c3_common_corridor_summary"]["common_M_primary_GeV"]
            result[key]["global_verdict"] = record["link1_global_verdict"]
    m_kk_max = max(Q(row["mKK_eV_5pct"][1]) for row in dd)/10**9
    result["minimum_A5_M_over_scanned_mKK"] = float(Q(result["A5"]["common_M_GeV"])/m_kk_max)
    result["matching_amplitude"] = None
    return result


def compute(repo):
    freeze_pins = confirm_provenance(repo)
    design = read(HERE/"design_gate.json")
    pins, region, gravity, matrix, reference = pinned_modules(repo)
    rows = physics.dd_boxes(design, gravity, matrix)
    cpl = cosmology.evaluate(design, region, reference)
    other = physics.radiation_and_proton(design, matrix)
    link = link1(repo, rows)
    exclusions = {
        "universal_massless_radion": all(Q(r["massless_radion_abs_gamma_minus_1"]) >
            Q(design["constants"]["cassini_abs_gamma_minus_one"]) for r in rows),
        "n2_long_lived_heat_HR": all(Q(r["astro_signal_to_published_limit_5pct"]["NS_heat_HR"][0])
                                     > 1 for r in rows if r["n"] == 2),
        "unit_overlap_dim6_at_species": all(r["dim6_matched_filter_at_species"] == "EXCLUDED"
                                            for r in rows),
    }
    # No candidate supplies the model-matched force, deposition, amplitudes or
    # stabilized spectrum needed to mark any full gate verified.
    gates = dict.fromkeys(("I1", "I2", "I3", "I4"), False)
    reducer = load("route_verdict", HERE/"verdict.py")
    verdict = reducer.decide(gates, verified_shared_box=False, matching_uv=False,
                             named_uv_gaps=False, interval_empty=False, lean_empty=False)
    return {"baseline_pins": pins, "freeze_pins": freeze_pins, "verdict": verdict,
            "gate_clearance": gates, "subclass_exclusions": exclusions, "dd_boxes": rows,
            "cosmology": cpl, "radiation_proton": other, "Link1": link,
            "localized_SM": physics.localized_sm_checks()}


def pdf_and_png_check():
    from PIL import Image

    pdf = HERE/"gate_screens.pdf"
    fonts = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
    if (not fonts or any("Arial" not in row.split()[0] or row.split()[-5] != "yes"
                         for row in fonts)):
        raise ValueError(fonts)
    with Image.open(HERE/"gate_screens.png") as image:
        if any(abs(x-300) >= 0.1 for x in image.info["dpi"]):
            raise ValueError(image.info)
    return len(fonts)


def main():
    args = argparse.ArgumentParser(description=__doc__)
    mode = args.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write", action="store_true")
    args.add_argument("--repo", type=Path, default=HERE.parents[1])
    args.add_argument("--lean", default=os.environ.get("ROUTE_LEAN") or str(
        Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"))
    opts = args.parse_args()
    with threadpool_limits(limits=1):
        payload = compute(opts.repo.resolve())
    payload["lean"] = lean_verify(opts.lean)
    encoded = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"
    result = HERE/"results.json"
    if opts.write:
        result.write_text(encoded)
    else:
        if result.read_text() != encoded:
            raise ValueError("Recomputed evidence does not match results.json")
        font_count = pdf_and_png_check()
        print(f"Reproduce PASS | {payload['verdict']} | {len(payload['baseline_pins'])} frozen input pins"
              f" | {len(payload['dd_boxes'])} dark-dimension boxes"
              f" | {len(payload['cosmology']['rows'])} ODE cases"
              f" | {payload['lean']['theorems']} Lean theorems"
              f" | {payload['lean']['mutation_kills']} mutations"
              f" | {font_count} embedded Arial font entries")


if __name__ == "__main__":
    main()
