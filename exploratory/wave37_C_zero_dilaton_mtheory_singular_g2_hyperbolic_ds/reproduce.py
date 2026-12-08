"""Rebuild and check the deterministic Wave 37 C artifact bundle."""
import argparse
import ast
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import crosscheck_independent
import figures
import floor
import g2
import hyperbolic
from lean_audit import verify as verify_lean
from verdict import DESIGN, FIELDS, with_guardrails

TRACK = Path(__file__).resolve().parent
ROOT = TRACK.parents[1]
SLUG = "wave37-C-zero-dilaton-mtheory-singular-g2-hyperbolic-ds-2026-12-07"
ART = ROOT / "artifacts" / SLUG
TASK0 = "7a67abc15d743bc00e7d6ebebe3422e31de40e11"
GATE_FILES = ("design_gate.json", "verdict.py", "test_gate.py", "conftest.py")
NUMERIC_LIBRARIES = {"numpy", "mpmath", "scipy"}
BANNED = bytes((111, 114, 120))


def strict_load(text):
    def reject(value):
        raise ValueError(f"Invalid JSON number {value}")
    return json.loads(text, parse_constant=reject)


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT)


def file_hash(contents):
    return hashlib.sha256(contents).hexdigest()


def frozen():
    paths = [(TRACK / f).relative_to(ROOT).as_posix() for f in GATE_FILES]
    original = {name: file_hash(git("show", f"{TASK0}:{path}"))
                for name, path in zip(GATE_FILES, paths)}
    changes = git("diff", TASK0, "--", *paths)
    if changes or any(original[n] != file_hash((TRACK/n).read_bytes()) for n in GATE_FILES):
        raise RuntimeError("The frozen inputs changed.")
    if git("rev-parse", TASK0+"^").decode().strip() != DESIGN["baseline"]:
        raise RuntimeError("Task-0 baseline mismatch.")
    task0_paths = git("diff-tree", "--no-commit-id", "--name-only", "-r", TASK0).decode().splitlines()
    if sorted(task0_paths) != sorted(paths):
        raise RuntimeError("Unexpected Task-0 paths.")
    quarantine = {}
    for ref in (TASK0, "HEAD"):
        exits = {
            commit: subprocess.run(["git", "merge-base", "--is-ancestor", commit, ref],
                                   cwd=ROOT, check=False).returncode
            for commit in DESIGN["quarantine"]
        }
        if set(exits.values()) != {1}:
            raise RuntimeError(f"Unexpected quarantine status at {ref}.")
        quarantine[ref] = exits
    return {"task0": TASK0, "sha256": original, "frozen_diff_bytes": len(changes),
            "quarantine_exit_codes": quarantine}


def independent_imports():
    tree = ast.parse((TRACK / "crosscheck_independent.py").read_text())
    imports = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            imports.update(alias.name.split(".")[0] for alias in node.names)
        if isinstance(node, ast.ImportFrom):
            if node.level:
                raise RuntimeError("Independent checker has a local import.")
            imports.add(node.module.split(".")[0])
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            if node.func.id in {"eval", "exec", "__import__"}:
                raise RuntimeError("Dynamic loading in the independent checker.")
    allowed = {"argparse", "json", "fractions", "pathlib"} | NUMERIC_LIBRARIES
    if not imports <= allowed:
        raise RuntimeError(f"Unexpected independent-checker imports {imports - allowed}.")
    return sorted(imports)


def phenomenology(g2_data, hyper_data):
    planck = float(g2.PLANCK)
    rho = (hyper_data["control_and_scales"]["rho_Lambda_to_one_fourth_eV"]*1e-9)**4
    row = g2_data["two_opposite_phase_positive_tilt"]
    masses = [row["scalar_masses_TeV"][0], row["scalar_masses_TeV"][1], row["m32_TeV"]]
    # Example only: all partial widths and initial populations are compactification data.
    decay = []
    for mass in masses:
        gamma = (1000*mass)**3 / (8 * math.pi * planck**2)
        decay.append((90/(10.75*math.pi**2))**0.25*math.sqrt(gamma*planck)*1e3)
    benchmark_gut = 2e16
    return {
        "benchmark_GUT_GeV": benchmark_gut,
        "species_limit_at_benchmark_GUT": (planck/benchmark_gut)**2,
        "masses_axion_saxion_gravitino_TeV": masses,
        "illustrative_reheat_axion_saxion_gravitino_MeV": decay,
        "rho_Lambda_GeV4": rho,
        "observed_V_over_m32_squared_M4_squared": rho / ((row["m32_TeV"]*1000)**2*planck**2),
        "weak_threshold_100_GeV_fourth_over_16pi_squared_rho_Lambda": 100**4/(16*math.pi**2*rho),
        "G2_proton_lifetime_UV_data_available": False,
        "hyperbolic_physical_KK_spectrum_computed": False,
    }


def measurements():
    g2_data, hyper_data = g2.replay(), hyperbolic.replay()
    g2_row = g2_data["two_opposite_phase_positive_tilt"]
    route = dict.fromkeys(FIELDS, False)
    evidence = {
        "g2": {**route,
               "positive_stationary_vacuum": g2_row["V_over_M4_to_fourth"] > 0
               and min(g2_row["mass_squared_over_m32_squared"]) > 0},
        "hyperbolic": route.copy(),
    }
    return {
        "baseline": DESIGN["baseline"], **with_guardrails(evidence),
        "evidence": evidence, "compute": DESIGN["compute"],
        "g2": g2_data, "hyperbolic": hyper_data,
        "conditional_physical_scales": phenomenology(g2_data, hyper_data),
        "link1_floor": floor.replay(), "frozen_gate": frozen(),
        "independent": {
            "ast_imports": independent_imports(),
            **crosscheck_independent.check(g2_data, hyper_data),
        },
        "lean": verify_lean(TRACK / "Certificate.lean"),
    }


def manifest(directory):
    files = sorted(p for p in directory.iterdir() if p.is_file() and p.name != "SHA256SUMS")
    return "".join(f"{file_hash(p.read_bytes())}  {p.name}\n" for p in files)


def hygiene(directory):
    delta = git("diff", "--name-only", "-z", DESIGN["baseline"], "HEAD").decode().split("\0")
    prefixes = tuple(p.relative_to(ROOT).as_posix()+"/" for p in (ART, TRACK))
    if any(path and not path.startswith(prefixes) for path in delta):
        raise RuntimeError("Change outside the two approved repository paths.")
    if BANNED in git("log", "--format=%B", DESIGN["baseline"]+"..HEAD").lower():
        raise RuntimeError("Banned text in a commit message.")
    for p in [*TRACK.iterdir(), *directory.iterdir()]:
        if p.is_file():
            data = p.read_bytes()
            if b"/" + b"Users/" in data or BANNED in data.lower():
                raise RuntimeError(f"Prohibited text in {p.name}.")
            if p.suffix == ".json":
                strict_load(data.decode())


def fonts(directory):
    for pdf in directory.glob("*.pdf"):
        output = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
        if not output or any(
            not re.match(r"^[A-Z]{6}\+Arial(?:MT)?\s+.*\s+yes\s+yes\s+yes\s+\d+\s+\d+$", row)
            for row in output
        ):
            raise RuntimeError(f"Unexpected PDF font metadata in {pdf.name}: {output}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if Path.cwd() != ROOT:
        os.chdir(ROOT)
    with TemporaryDirectory(prefix="rebuild-", dir=TRACK) as temp:
        dest = Path(temp)
        for name in ("report.md", "literature.json"):
            shutil.copyfile(ART / name, dest / name)
        data = measurements()
        (dest / "results.json").write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False)+"\n")
        (dest / "crosscheck.json").write_text(
            json.dumps(data["independent"], indent=2, sort_keys=True, allow_nan=False)+"\n")
        shutil.copyfile(TRACK / "Certificate.lean", dest / "Certificate.lean")
        figures.generate(dest, data)
        fonts(dest)
        (dest / "SHA256SUMS").write_text(manifest(dest))
        hygiene(dest)
        if args.check:
            originals = {p.name: file_hash(p.read_bytes()) for p in ART.iterdir() if p.is_file()}
            built = {p.name: file_hash(p.read_bytes()) for p in dest.iterdir() if p.is_file()}
            if originals != built:
                raise RuntimeError(f"Files differing: {sorted(k for k in originals.keys() | built.keys() if originals.get(k) != built.get(k))}")
            print(f"{len(built)} files reproduced byte-for-byte.")
        else:
            for path in dest.iterdir():
                shutil.copyfile(path, ART / path.name)


if __name__ == "__main__":
    main()
