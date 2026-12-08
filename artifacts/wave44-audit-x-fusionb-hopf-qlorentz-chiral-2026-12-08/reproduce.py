"""Rebuild independent outputs and compare them byte for byte."""
import argparse
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

from custody import GATE, HERE, LANE, MIRROR, ROOT, custody, files
from hopf import hopf_audit
from lean_verify import certificate
from make_figures import make
from sewing import area_audit, sewn_grams
from spectral import spectral_audit
from thermal import thermal_audit
from verdict import reduce


def evaluate(data):
    c, h, s, a, t, b, l, w = (data[name] for name in
                               ("custody", "hopf", "sewing", "area", "thermal",
                                "spectral", "lean", "target_replay"))
    limits = GATE["thresholds"]
    tol = limits["operator_abs"]
    h_checks = (
        all(max(row["closure"], row["intertwining"]) <= tol for row in h["r_checks"]),
        all(max(row["closure"], row["associator"], row.get("yang_baxter", 0)) <= tol
            for row in h["tensor_stress"]),
        all(abs(h["scales"][-1]["hopf"][k] / v - 1) <= limits["benchmark_rel"]
            for k, v in GATE["top_pair_defects"].items()),
        all(abs(v + 2) <= limits["slope_error"] for v in h["slopes"].values()),
        all(row["q_2m"] < 0 and row["dim"] > row["lower_dim"] for row in h["obstruction"]),
        all(row["distance_to_fermi_sign"] > 1.9 for row in h["braiding"]),
        min(r["primitive_nonclosure"] for r in h["primitive_controls"]) > 0.1,
        min(h["qgn_control_nonclosure"]) > 0.1,
    )
    check_sewing = all(row["naive"] == 625 and row["mixed_naive"] == 101 and row["graded"] == 0
                       and row["mixed_graded"] == 0 and row["parity_error"] == 0
                       and row["chain_min"] >= limits["sewing_relative_eigenvalue"] for row in s["rows"])
    check_area = (abs(a["alpha"] - limits["alpha"]) <= limits["alpha_abs"] and
                  all(row["exact_gluing"] is True for row in a["rows"] if row["area"] <= 4096))
    check_thermal = len(t) == 43 and all(
        row["identity"] <= limits["kms_identity_rel"] and row["kms"] <= tol
        and row["stationarity"] <= limits["kms_stationarity_abs"]
        and row["D_rms"] >= row["L_rms"] >= row["floor"] for row in t)
    check_stress = (
        all(row["graded"] == 0 and row["parenthesis_agree"] and row["permutation_agrees"] for row in s["stress"])
        and h["genuine_endpoint_closure"] <= tol and h["compressed_interior_closure"] > .1
        and h["scales"][-1]["weight_tracking_defect"] > 1
        and all(row["rank"] == row["inherited_ghosts"] == 1
                and row["outgoing_sign_ghosts"] == row["positive_loop_ghosts"] == 0
                for row in s["charged_through_line_stress"]))
    checks = {
        "custody": c["pass"],
        "upstream_replay": (w["reproduce_exit"] == 0 and w["merged_pytest"]["failed"] == 0
                            and w["authored_pytest"] == {"failed": 0, "passed": 51}
                            and w["lean"]["certificate_byte_equal"]),
        "b1_hopf": all(h_checks),
        "b1_sewing": check_sewing and check_area and check_thermal,
        "b2_spectral": all(
            row["ghosts"] == row["levels"] == (row["area"] // 4 + 1) // 2
            and row["largest_residue"] < 0 and row["residue_abs_error"] <= limits["residue_sum_abs"]
            and all(box["winding"] == 0 and box["minimum_halfplane_margin"] > 0
                    for box in row["arb_contours"].values())
            and row["horizon_above_one"] == (row["area"] >= 256)
            and row["horizon_below_one"] == (row["area"] == 128)
            for row in b),
        "stress_scope": check_stress,
        "audit_verification": (len(l["theorems"]) > 0 and len(l["mutations_rejected"]) == 10
                               and l["warnings"] == l["sorry"] == l["imports"] == 0),
    }
    flags = {"central_counterexample": False, "integrity_failure": not c["pass"],
             "material_amendment": check_stress}
    return {"checks": checks, **flags, "label": reduce(checks, **flags)}


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n")


def build(dest):
    results = dest / "evidence"
    results.mkdir(parents=True, exist_ok=True)
    areas = GATE["areas"]
    calculators = (
        ("custody", custody), ("hopf", lambda: hopf_audit(areas)), ("sewing", lambda: sewn_grams(areas)),
        ("area", lambda: area_audit(areas)), ("thermal", thermal_audit),
        ("spectral", lambda: spectral_audit(areas)), ("lean", certificate),
    )
    data = {}
    for name, calculation in calculators:
        data[name] = calculation()
        write_json(results / f"{name}.json", data[name])
        print(f"rebuilt {name}", flush=True)
    data["target_replay"] = json.loads((HERE / "evidence" / "target_replay.json").read_bytes())
    write_json(results / "verdict.json", evaluate(data))
    make(dest / "figures", data["hopf"], data["spectral"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not args.check:
        build(HERE)
        return
    with TemporaryDirectory(prefix="wave44-") as work:
        fresh = Path(work)
        build(fresh)
        for name in files(fresh):
            if (fresh / name).read_bytes() != (HERE / name).read_bytes():
                raise SystemExit(f"byte mismatch: {name}")
    if files(ROOT / LANE) != files(ROOT / MIRROR):
        raise SystemExit("artifact mirror differs")
    print("CHECK PASSED: independent evidence and figures byte-identical; repository mirror intact")


if __name__ == "__main__":
    main()
