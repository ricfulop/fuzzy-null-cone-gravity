"""Check eight phase gauge beta vectors and archived angular envelopes."""
import argparse
from base64 import b64decode
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from zlib import decompress

import numpy as np

from gauge_sweep import PHASES, coefficients
from probe_a import RESULTS, TARGET, read, write

PAIRS = ((0, 1, "H_S"), (0, 2, "H_PQ"), (1, 2, "S_PQ"), (0, 3, "H_Phi1"),
         (1, 3, "S_Phi1"), (2, 3, "PQ_Phi1"), (0, 4, "H_Phi2"),
         (1, 4, "S_Phi2"), (2, 4, "PQ_Phi2"), (3, 4, "Phi1_Phi2"))

# Weyl pair representations. Casimir insertions are weighted by the number
# of distinct contraction components coupled to each end of the Yukawa.
Q, U, D, L, E, N = (3, 2, F(1, 6)), (3, 1, F(2, 3)), (3, 1, F(1, 3)), (1, 2, F(1, 2)), (1, 1, F(1)), (1, 1, F(0))
YUKAWA = {
    ("yt", "yQ1", "yQ2", "yu1_r", "yu1_i", "yu2_r", "yu2_i"): (Q, U, 6),
    ("d11", "d12", "d21", "d22", "yD2"): (Q, D, 6), ("ytau",): (L, E, 2),
    ("yn1_r", "yn1_i", "yn2_r", "yn2_i"): (L, N, 2), ("yPQ", "yPQd"): (D, D, 3),
}


def casimir(field):
    nc, nw, y = field
    return (F(3, 5)*y*y, F(3, 4) if nw == 2 else F(0), F(4, 3) if nc == 3 else F(0))


def phase_beta(phase, record):
    b, arr = coefficients(*PHASES[phase])
    g = np.array([record["test_state"][f"g{i}"] for i in (1, 2, 3)])
    term = np.zeros(3)
    for names, (left, right, dim) in YUKAWA.items():
        y2 = sum(record["test_state"].get(name, 0)**2 for name in names)
        term += [y2*float(dim*(a+b)/d) for a, b, d in zip(casimir(left), casimir(right), (1, 3, 8), strict=True)]
    b1 = g**3*np.asarray(b, float)
    b2 = g**3*(np.asarray(arr, float) @ (g*g)-term)
    return {f"{kind}_{loop}_max_abs": float(np.max(abs(beta-np.asarray(record[f"{kind}_beta_{loop}loop"][:3]))))
            for kind in ("engine", "oracle") for loop, beta in ((1, b1), (2, b2))}


def envelope(diagonal, portals):
    diag = np.asarray(diagonal)
    neg = np.zeros((5, 5))
    for i, j, channel in PAIRS:
        neg[i, j] = neg[j, i] = 0.5*min(0, portals[channel])
    # x_i = r_i^2, sum_i x_i = 1. For A positive definite, apply
    # Cauchy-Schwarz in its own metric without restricting the minimizing face.
    matrix = np.diag(diag)+neg
    mineig = np.linalg.eigvalsh(matrix)[0]
    if mineig <= 0:
        return {"positive": False, "minimum_eigenvalue": float(mineig)}
    lower = 1/(4*np.linalg.solve(matrix, np.ones(5)).sum())
    return {"positive": True, "minimum_eigenvalue": float(mineig),
            "unit_quartic_lower_bound": float(lower)}


def compare(ev):
    rge = ev["rge"]
    states = rge["two_loop_coverage_manifest"]["oracle_phase_vectors"]
    archive = {}
    for extent, rows in rge["grids"].items():
        en = [envelope(row["worst_knot_diagonal_5"], row["worst_knot_portals_10"]) for row in rows]
        archive[extent] = {"rows": len(rows), "positive_worst_envelopes": sum(row["positive"] for row in en),
                           "minimum_lower_bound": min(row.get("unit_quartic_lower_bound", 0) for row in en),
                           "min_archived_lambda_H": min(row["min_lambda_H"] for row in rows),
                           "max_archived_y_squared": max(row["max_yukawa_squared"] for row in rows)}
    return {"phase_beta": {n: phase_beta(n, row) for n, row in states.items()},
            "archived_worst_knot_envelopes": archive}


def harvest(log, snapshot, size, run_id, experiment):
    lines = log.read_text().splitlines()
    host = next(line.split()[1] for line in lines if line.startswith("HOST "))
    _, checksum, payload = next(line for line in lines if line.startswith("SCREENING_PAYLOAD ")).split()
    raw = decompress(b64decode(payload, validate=True))
    if host != "spark-0808" or sha256(raw).hexdigest() != checksum or "SCREENING_DONE 495" not in lines:
        raise ValueError("Spark payload failed host, digest, or completion check")
    data = json.loads(raw)
    return {"data": data, "payload_sha256": checksum, "host": host, "run_id": run_id,
            "experiment_id": experiment, "snapshot": snapshot, "snapshot_gzip_bytes": size, "paid_usd": 0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--harvest-log", type=Path)
    parser.add_argument("--snapshot")
    parser.add_argument("--gzip-bytes", type=int)
    parser.add_argument("--run-id")
    parser.add_argument("--experiment")
    args = parser.parse_args()
    if args.harvest_log:
        write(RESULTS/"spark_gauge_screening.json", harvest(
            args.harvest_log, args.snapshot, args.gzip_bytes, args.run_id, args.experiment,
        ))
    write(RESULTS/"probe_b.json", compare(read(TARGET/"results/evidence.json")))
