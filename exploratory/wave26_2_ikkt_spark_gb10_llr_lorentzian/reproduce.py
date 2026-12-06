"""Replay the committed result reducer, evidence checks and fixed-config parity."""
import argparse
import hashlib
import json
import math
from pathlib import Path

from verdict import evaluate

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"


def unique(pairs):
    table = {}
    for key, value in pairs:
        if key in table:
            raise ValueError(f"duplicate JSON key: {key}")
        table[key] = value
    return table


def invalid(value):
    raise ValueError(f"invalid JSON constant: {value}")


def load(path):
    return json.loads(path.read_text(), object_pairs_hook=unique, parse_constant=invalid)


def encode(value):
    return json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n"


def check_checkpoints():
    directory = ROOT / "p12_checkpoints"
    for name, entry in load(directory / "sources.json").items():
        digest = hashlib.sha256((directory / name).read_bytes()).hexdigest()
        assert digest == entry["export_sha256"], name


def phase_projection(kernel):
    """A direct-reweighting cost scenario with a two-point phase fit."""
    m4, m5 = 0.5239, 0.2137
    rate = math.log(m4 / m5) / (24 - 15)
    cpu = {r["N"]: r["median_s"] for r in kernel["rows"]
           if r["backend"] == "numpy" and r["bits"] == 64}
    rows = []
    for n in (6, 8):
        phase = m5 * math.exp(-rate * (n*n - 1 - 24))
        sweeps = 25 * (1 - phase**2) / phase**2
        spark_sweep = 0.5966 * cpu[n] / cpu[5]
        rows.append({
            "N": n, "phase_modulus": phase, "independent_sweeps_snr5": sweeps,
            "spark_cpu_sweep_proxy_s": spark_sweep,
            "core_h_independent": sweeps * spark_sweep / 3600,
            "core_h_variance_inflation_18": 18 * sweeps * spark_sweep / 3600,
        })
    return rows


def build():
    measured = {}
    for label in ("gpu", "refinement", "density", "lorentzian"):
        path = RESULTS / f"{label}.json"
        if path.is_file():
            measured[label] = load(path)
    out = {"verdict": evaluate(measured), "evidence_sha256": {}}
    for label in measured:
        name = f"{label}.json"
        out["evidence_sha256"][name] = hashlib.sha256((RESULTS / name).read_bytes()).hexdigest()
    if "gpu" in measured:
        out["su6_su8_direct_reweighting_scenarios"] = phase_projection(measured["gpu"])
        rows = measured["gpu"]["rows"]
        cpu = {r["N"]: r["median_s"] for r in rows if r["backend"] == "numpy" and r["bits"] == 64}
        out["fp64_same_host_speedups"] = {
            str(row["N"]): cpu[row["N"]] / row["median_s"] for row in rows
            if row["backend"] != "numpy" and row["bits"] == 64
        }
    return encode(out)


def check_parity():
    from kernel_vector import Backend, VectorModel, fixed_cases
    from reference_model import Model

    fixtures = load(ROOT / "kernel_fixtures.json")
    count = 0
    for n, cases in fixtures.items():
        base = Model(int(n))
        result = fixed_cases(VectorModel(base, Backend("numpy", 64)), base, cases)
        assert all(row["max_scaled_residual"] <= 1e-12 for row in result)
        count += len(result)
    return count


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    check_checkpoints()
    rendered = build()
    path = RESULTS / "summary.json"
    if args.check:
        assert path.read_text() == rendered, "Archived result summary differs"
        count = check_parity()
        for item in ROOT.rglob("*.json"):
            load(item)
        print(f"Verified 1 deterministic summary, 4 checkpoint hashes and {count} FP64 parity cases")
    else:
        RESULTS.mkdir(exist_ok=True)
        path.write_text(rendered)


if __name__ == "__main__":
    main()
