"""Reproduce the numerical audit, pinned evaluation, certificate and figure."""
import argparse
import hashlib
import json
import os
import subprocess
import tempfile
from pathlib import Path

from figures import render
from physics import run
from pinned import build_packets, exact_witness_offsets, replay
from verdict import grade, load_json
from verify_lean import check

HERE = Path(__file__).resolve().parent
ARTIFACTS = HERE.parents[1] / "artifacts" / "wave28-C-asymptotic-safety-nonlocal-smatrix-positivity-2026-12-06"
REQUIRED = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "PYTHONDONTWRITEBYTECODE", "PYTEST_DISABLE_PLUGIN_AUTOLOAD")
FROZEN = "a86e2ebb4fb2d9f6be0e0a214d4cc43dc3b4e596"


def git(*args):
    return subprocess.check_output(["git", "-C", str(HERE), *args])


def frozen_hashes():
    hashes = {}
    prefix = git("rev-parse", "--show-prefix").decode().rstrip()
    for name in ("design_gate.json", "verdict.py", "test_gate.py"):
        on_disk = (HERE / name).read_bytes()
        frozen = git("show", f"{FROZEN}:{prefix}{name}")
        if frozen != on_disk:
            raise ValueError(f"frozen file changed: {name}")
        hashes[name] = hashlib.sha256(frozen).hexdigest()
    return hashes


def run_all(pinned, out):
    data = run()
    design = load_json(HERE / "design_gate.json")
    evidence = load_json(HERE / "evidence.json")
    data["decision"] = grade(evidence, design)
    data["frozen_sha256"] = frozen_hashes()
    data["fabricated_proxy_spectrum_used"] = evidence["fabricated_proxy_spectrum_used"]
    evaluation = replay(pinned, design)
    data["pinned_replay"] = {"sha256": design["w26_1_sha256"],
                             "inputs": build_packets(),
                             "assessments": evaluation["model_results"]}
    offsets = exact_witness_offsets(evaluation["bounds"])
    data["witness_offset_lower_bounds"] = offsets
    data["unit_g3_w2_penalties"] = {
        name: evaluation["bounds"]["coupled_multichannel"][name]["g3h_pm"]
        for name in ("w2", "w3")
    }
    if set(data["unit_g3_w2_penalties"].values()) != {"3/26000"}:
        raise ValueError("unexpected cubic penalty")
    data["lean"] = check(offsets, out / "Certificate.lean")
    render(data, out)
    fonts = subprocess.check_output(["pdffonts", str(out / "analytic_checks.pdf")], text=True)
    rows = [line.split() for line in fonts.splitlines()[2:] if line.strip()]
    if not rows or any("Arial" not in row[0] or row[-5] != "yes" for row in rows):
        raise ValueError(f"figure font check failed:\n{fonts}")
    data["pdf_fonts"] = [row[0].split("+")[-1] for row in rows]
    results = out / "results.json"
    results.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n",
                       encoding="utf-8")
    load_json(results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pinned", type=Path, default=os.environ.get("W26_PIN"), required=False)
    parser.add_argument("--output", type=Path, default=ARTIFACTS)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.pinned is None:
        parser.error("provide the read-only bundle with --pinned or W26_PIN")
    if any(os.environ.get(var) != "1" for var in REQUIRED):
        parser.error("set the documented single-threaded environment")
    if args.check:
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp)
            run_all(args.pinned, out)
            for artifact in sorted(out.iterdir()):
                if artifact.read_bytes() != (args.output / artifact.name).read_bytes():
                    raise SystemExit(f"artifact mismatch: {artifact.name}")
    else:
        args.output.mkdir(parents=True, exist_ok=True)
        run_all(args.pinned, args.output)
    print("Verified deterministic audit outputs" if args.check else "Wrote audit outputs")


if __name__ == "__main__":
    main()
