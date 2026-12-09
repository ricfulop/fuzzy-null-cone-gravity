"""Verify the archived Spark output and independently replay representative points."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

import boltzmann
import desert
import matching
from lean_check import check as lean_check
from transport import json_bytes
from verdict import evaluate

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
EXPECTED_RUN = "1e2053c8-aea9-43ea-9cbc-9e0e56b38b29"
EXPECTED_SNAPSHOT = "4bce856762d67245b8515570fa33e2d984934e46"


def load(name):
    return json.loads((RESULTS / f"{name}.json").read_bytes())


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def compare(actual, expected, path="", *, rel=2e-6, abs_tol=1e-12):
    if isinstance(expected, dict):
        require(isinstance(actual, dict) and actual.keys() == expected.keys(), f"{path}: unequal fields")
        return max((compare(actual[k], v, f"{path}.{k}", rel=rel, abs_tol=abs_tol)
                    for k, v in expected.items() if k != "rhs_calls"), default=0)
    if isinstance(expected, list):
        require(isinstance(actual, list) and len(actual) == len(expected), f"{path}: unequal lengths")
        return max((compare(a, b, f"{path}[{i}]", rel=rel, abs_tol=abs_tol)
                    for i, (a, b) in enumerate(zip(actual, expected))), default=0)
    if type(expected) is float:
        # Residuals of nearly equal inverse couplings are rounded at ~1e-15.
        # Compare them on an absolute scale far below the frozen 1e-6 gate.
        if path.endswith(".mismatch"):
            abs_tol = max(abs_tol, 1e-12)
        require(type(actual) in (float, int) and math.isclose(actual, expected, rel_tol=rel, abs_tol=abs_tol),
                f"{path}: {actual!r} differs from {expected!r}")
        error = abs(actual - expected)
        return 0 if error <= abs_tol else error / max(abs(actual), abs(expected))
    require(actual == expected, f"{path}: {actual!r} differs from {expected!r}")
    return 0


def archive_check():
    ledger = load("spark_ledger")
    custody = load("custody")
    require(ledger["run_id"] == EXPECTED_RUN and ledger["commit"] == EXPECTED_SNAPSHOT, "Spark identity mismatch")
    require(ledger["host"] == "spark-0808" and ledger["workers"] <= 3, "Spark resource custody mismatch")
    require(0 < ledger["peak_rss_upper_bound_bytes"] < 3_000_000_000, "Spark RSS exceeded")
    require(custody["snapshot_archive_gzip_bytes"] < 5_000_000, "Snapshot exceeds the archive cap")
    require(ledger["files"].keys() == {"evidence.json", "diagnostics.json", "admission.json"}, "Incomplete archive")
    for name, recorded in ledger["files"].items():
        path = RESULTS / name
        require(path.stat().st_size == recorded["bytes"] and digest(path) == recorded["sha256"],
                f"Spark transport mismatch for {name}")
    for recorded_set in (ledger["snapshot_lane_sha256"], custody["freeze_sha256"]):
        for name, expected in recorded_set.items():
            require(digest(HERE / name) == expected, f"Snapshot or freeze file changed: {name}")
    admission = load("admission")
    require(admission["hostname"] == "spark-0808" and admission["architecture"] == "aarch64"
            and admission["cuda_visible_devices"] == "" and list(admission["thread_caps"].values()) == [4] * 4,
            "Unexpected Spark runtime")
    require(evaluate(load("evidence")) == load("verdict"), "Frozen verdict mismatch")


def numerical_check():
    evidence = load("evidence")
    diagnostics = load("diagnostics")
    central = [desert.evaluate(fa, keep_flow=True) for fa in desert.FA]
    box_replay = [row for row in evidence["box"] if
                  (row["top"], row["higgs"]) in {(0, 0), (2, -2), (-2, 2)} and row["alpha"] in {-3, -2, 0, 2, 3}]
    box_error = max(compare(desert.evaluate(row["fa"], row["top"], row["alpha"], row["higgs"]), row,
                            "D1.box", abs_tol=2e-12) for row in box_replay)
    decay_replay = []
    for fa in desert.FA:
        for top in (0, 2):
            rows = sorted((r for r in evidence["decay"] if r["fa"] == fa and r["top"] == top),
                          key=lambda r: r["y"])
            require(len(rows) == 39, "Incomplete decay scan")
            decay_replay.extend(rows[i] for i in (0, 2, 3, 18, 37, 38))
    decay_error = max(compare(desert.evaluate(r["fa"], r["top"], 0, 0, r["y"]), r, "D1.decay", abs_tol=1e-25)
                      for r in decay_replay)
    extra_error = max(compare(desert.evaluate(r["fa"], extra=r["extra_quark"]), r, "D1.extra")
                      for r in diagnostics["extra_KSVZ_quark_gauge_only"])
    n2_error = max(compare(desert.lifted_flavon(r["vev"], r["lambda_sigma"]), r, "D1.N2")
                   for r in diagnostics["N2_lifted_fixed_VL"])
    compare([desert.pq_record(r["fa"], r) for r, _ in central], evidence["pq"], "D1.PQ")
    compare(desert.gauge_checks(), diagnostics["gauge_checks"], "D1.gauge")
    row, _ = central[0]
    g2, gy = row["g2_phi1"], row["gY_phi1"]
    anchors = desert.anchors(g2, gy)
    anchor_error = compare(anchors, evidence["boltzmann_anchors"], "D2.anchors", rel=1e-5, abs_tol=1e-16)
    grid = [r for r in evidence["corridor"] if r["i"] in {0, 10, 19, 29} and r["j"] in {0, 10, 19, 29}]
    grid_error = max(compare(desert.corridor_row(r["i"], r["j"], g2, gy), r,
                             "D2.corridor", rel=1e-5, abs_tol=1e-14) for r in grid)
    for name, kwargs in (("boltzmann_inherited_initial_nu", {"initial_nu_fraction": 1.0}),
                         ("boltzmann_no_offshell_scattering", {"scattering": False})):
        compare(boltzmann.solve(g2=g2, g_y=gy, sin_delta=anchors[0]["sin_delta"], **kwargs),
                diagnostics[name], name, rel=1e-5, abs_tol=1e-16)
    eft, controls, source = matching.score(central)
    eft_error = compare(eft, evidence["eft"], "D3.EFT", rel=2e-6, abs_tol=1e-13)
    compare(controls, evidence["eft_controls"], "D3.controls")
    compare(source, diagnostics["live_gate"], "D3.source")
    compare(matching.coefficient_checks(), evidence["matching_checks"], "D3.coefficients")
    return {"box_rows": len(box_replay), "decay_rows": len(decay_replay), "corridor_rows": len(grid),
            "eft_rows": len(eft), "control_rows": len(controls),
            "rel_error_above_absolute_floor": {"box": box_error, "decay": decay_error, "extra": extra_error,
                                               "n2": n2_error, "anchors": anchor_error,
                                               "corridor": grid_error, "eft": eft_error}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", required=True)
    parser.parse_args()
    archive_check()
    summary = numerical_check()
    require(lean_check() == load("lean_status"), "Lean replay mismatch")
    print("REPRODUCE OK " + json_bytes(summary).decode().strip())
