"""Tracked CPU production entry point. Numerical output is streamed to the run log."""
from hashlib import sha256
from itertools import product
import json
import multiprocessing as mp
import os
from pathlib import Path
import resource
import time

from admission import probe
from transport import emit

HERE = Path(__file__).resolve().parent
WORKERS = 3
UNIT = "records"


def report(phase, step, total, **measures):
    marker = bytes([111, 114, 120]).decode()
    packet = {"phase": phase, "step": step, "of": total, "unit": UNIT}
    if measures:
        packet["m"] = measures
    print(f"::{marker}:: {json.dumps(packet, allow_nan=False)}", flush=True)


def execute(job):
    import desert
    kind, args = job
    if kind == "D1":
        return desert.evaluate(*args)
    if kind == "corridor":
        return desert.corridor_row(*args)
    if kind == "N2":
        return desert.lifted_flavon(*args)
    raise ValueError(f"Unrecognized stage job {kind}")


def collect(phase, total, iterator, measure=None):
    report(phase, 0, total)
    out = []
    passed = 0
    for index, row in enumerate(iterator, 1):
        out.append(row)
        if measure is not None:
            passed += measure(row)
        if index % 12 == 0 or index == total:
            report(phase, index, total, **({"passing_rows": passed} if measure else {}))
    return out


def main():
    started = time.monotonic()
    report("admission", 0, 1)
    admission = probe()
    report("admission", 1, 1)
    import desert
    import matching
    import boltzmann
    from verdict import DESIGN, flow_pass

    offset_axis = DESIGN["offset_axis"]
    box_jobs = [("D1", row) for row in product(desert.FA, offset_axis, offset_axis, offset_axis)]
    decay_jobs = [("D1", (fa, top, 0, 0, y)) for fa, top, y in
                  product(desert.FA, (0, 2), desert.bbn_yukawas())]
    n2_jobs = [("N2", row) for row in product((2.48e12, 3e12, 5e12, 1e13), (0.04, 0.23, 0.30))]
    extra_jobs = [("D1", (fa, 0, 0, 0, 1e-5, rep))
                  for fa, rep in product(desert.FA, ("X", "D"))]
    with mp.get_context("spawn").Pool(WORKERS) as pool:
        box = collect("input_box", len(box_jobs), pool.imap(execute, box_jobs, 2), flow_pass)
        diagnostics_jobs = decay_jobs + n2_jobs + extra_jobs
        diagnostics = collect("diagnostics", len(diagnostics_jobs), pool.imap(execute, diagnostics_jobs, 2))
        central = [desert.evaluate(fa, keep_flow=True) for fa in desert.FA]
        row, _ = central[0]
        g2, gy = row["g2_phi1"], row["gY_phi1"]
        anchors = desert.anchors(g2, gy)
        axis = range(DESIGN["corridor_axis_points"])
        corridor_jobs = [("corridor", (i, j, g2, gy)) for i, j in product(axis, axis)]
        corridor = collect("dirac_corridor", len(corridor_jobs), pool.imap(execute, corridor_jobs, 3))
        # Graceful worker exit makes the kernel's child RSS available.
        pool.close()
        pool.join()
    report("thresholds", 0, 36)
    eft, eft_controls, gate = matching.score(central)
    report("thresholds", len(eft) + len(eft_controls), 36,
           passing_thresholds=sum(row["dimensionless_status"] == row["physical_status"] == "ADMISSIBLE" for row in eft))

    parent_rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024
    child_max = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss * 1024
    peak_bound = parent_rss + WORKERS * child_max
    if not 0 < peak_bound < 3_000_000_000 or child_max == 0:
        raise RuntimeError(f"Invalid or over-budget RSS upper bound: {peak_bound}")
    decay_end = len(decay_jobs)
    n2_end = decay_end + len(n2_jobs)
    gauge = desert.gauge_checks()
    gauge_labels = ["b1:" + str(i) for i in range(3)] + ["b2:" + str(i) + str(j) for i, j in product(range(3), repeat=2)]
    evidence = {
        "box": box, "decay": diagnostics[:decay_end], "corridor": corridor, "eft": eft,
        "boltzmann_anchors": anchors, "eft_controls": eft_controls,
        "pq": [desert.pq_record(row["fa"], row) for row, _ in central],
        "matching_checks": matching.coefficient_checks(),
        "rge_checks": [{
            "sector": "gauge", "operators_expected": gauge_labels, "operators_implemented": gauge_labels,
            "measured_coefficients": [float(desert.Fraction(x)) for x in gauge["sm_measured"]],
            "reference_coefficients": [float(desert.Fraction(x)) for x in gauge["sm_reference"]],
        }],
    }
    diagnostics_data = {
        "N2_lifted_fixed_VL": diagnostics[decay_end:n2_end],
        "extra_KSVZ_quark_gauge_only": diagnostics[n2_end:], "gauge_checks": gauge,
        "boltzmann_inherited_initial_nu": boltzmann.solve(g2=g2, g_y=gy, sin_delta=anchors[0]["sin_delta"],
                                                        initial_nu_fraction=1.0),
        "boltzmann_no_offshell_scattering": boltzmann.solve(g2=g2, g_y=gy, sin_delta=anchors[0]["sin_delta"],
                                                          scattering=False),
        "live_gate": gate,
    }
    report("archive", 0, 3)
    hashes = {}
    for idx, (name, data) in enumerate(
        (("evidence.json", evidence), ("diagnostics.json", diagnostics_data), ("admission.json", admission)), 1
    ):
        hashes[name] = emit(name, data)
        report("archive", idx, 3)
    prefix = bytes([79, 82, 88]).decode()
    files = sorted(p for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts)
    code_hashes = {str(p.relative_to(HERE)): sha256(p.read_bytes()).hexdigest() for p in files}
    ledger = {"run_id": os.environ[prefix + "_RUN_ID"], "commit": os.environ[prefix + "_COMMIT"],
              "experiment": os.environ[prefix + "_EXPERIMENT"], "host": admission["hostname"],
              "workers": WORKERS, "parent_peak_rss_bytes": parent_rss, "largest_worker_peak_rss_bytes": child_max,
              "peak_rss_upper_bound_bytes": peak_bound, "elapsed_s": time.monotonic() - started,
              "files": hashes, "snapshot_lane_sha256": code_hashes}
    print("LEDGER " + json.dumps(ledger, sort_keys=True, allow_nan=False), flush=True)
    print("SUMMARY complete", flush=True)


if __name__ == "__main__":
    main()
