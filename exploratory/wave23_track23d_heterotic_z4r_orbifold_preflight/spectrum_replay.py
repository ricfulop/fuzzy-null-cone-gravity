"""Identify independently projected weights and compute anomaly traces."""
import csv
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import prod
from pathlib import Path

from marked_model import embedding, raw_matter
from mass_shell import add, components, dot, gauge_lattice, root_system, scale, zero

ROOT = Path(__file__).resolve().parent
Y = (0, 0, 0, F(-1, 2), F(-1, 2), F(1, 3), F(1, 3), F(1, 3), *zero(8))
HIDDEN_LIFT = (*zero(8), 2, 0, 1, -1, 0, 0, -2, 0)
FACTORS = ("SU(3)_C", "SU(2)_L", "SU(3)_hidden", "SU(2)_z", "SU(2)_y")
COLOR_AXIS = (0, 0, 0, 0, 0, -2, 1, 1, *zero(8))
HIDDEN_AXIS = (*zero(10), -2, 1, -1, 0, 0, 0)


def chirality(weights, axis, reference_sign):
    cubic = sum(dot(w, axis)**3 for w in weights)
    return "3" if cubic * reference_sign > 0 else "3bar"


def ordered_weights(label, weights):
    if label.startswith("x"):
        anti = label.startswith("xb")
        # x1 labels the low weights in coordinates (11,12,-13) as (3,2,1).
        return tuple(sorted(weights, key=lambda p: (p[10], p[11], -p[12]), reverse=not anti))
    if label.startswith("y"):
        return tuple(sorted(weights, key=lambda p: p[8] - p[14]))
    return weights


def signature(sector, n, dims, x, anom):
    return sector, "".join(map(str, n)), "".join(map(str, dims)), x, anom


def reference_labels():
    labels = {}
    with (ROOT / "table_e2_identifiers.tsv").open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            for i, label in enumerate(row["label"].split(",")):
                fixed = row["fixed"].replace("*", str(i))
                key = row["sector"], fixed, row["group_dimensions"], int(row["qx"]), int(row["q_anom"])
                if key in labels:
                    raise ValueError(f"Duplicate key for {label}")
                labels[key] = label
    return labels


def spectrum(spec):
    data = embedding(spec)
    raw = list(raw_matter(data))
    tr = tuple(map(sum, zip(*(w for *_, ws in raw for w in ws))))
    tanom = scale(F(1, 12), tr)
    if not gauge_lattice(add(tanom, scale(-1, data[2][2]))):
        raise ValueError("Computed trace direction does not match the anomalous space-group class")
    qa_generator = scale(2, tanom)
    labels = reference_labels()
    fields = []
    for sector, n, osc, qsh, dims, weights in raw:
        p = weights[0]
        x, anom, y = (dot(p, v) for v in (spec["qx"], qa_generator, Y))
        label = labels.pop(signature(sector, n, dims, x, anom))
        weights = ordered_weights(label, weights)
        r2 = int(-2 * qsh[1]) + (2 * osc[1] if osc[0] == 1 else 0)
        raw_r = int(x) + r2 + 2 * n[2]
        reps = [str(d) for d in dims]
        if dims[0] == 3:
            reps[0] = chirality(weights, COLOR_AXIS, 1)
        if dims[2] == 3:
            reps[2] = chirality(weights, HIDDEN_AXIS, 1)
        fields.append({
            "label": label, "sector": sector, "localization": n,
            "dimensions": dims, "representations": reps, "ground_h_momentum": qsh,
            "oscillator": osc, "weights": weights, "Y": y, "X": x, "Q_anom_printed_units": anom,
            "R2": r2 % 4, "R_unlifted": raw_r % 4,
            "R_components": [(raw_r + int(dot(p, HIDDEN_LIFT))) % 4 for p in weights],
        })
    if labels:
        raise ValueError(f"{len(labels)} unmatched comparison labels")
    fields.sort(key=lambda r: (r["sector"], r["localization"], r["label"]))
    roots = sorted(root_system((*data[1], *data[2], data[3])))
    values = [field["Y"] for field in fields]
    anomaly = {
        "Tr_Y": sum(y * prod(f["dimensions"]) for y, f in zip(values, fields)),
        "Tr_Y_cubed": sum(y**3 * prod(f["dimensions"]) for y, f in zip(values, fields)),
        "mixed_Y_nonabelian": mixed_continuous(fields, "Y"),
        "Tr_Qanom_printed_units": sum(f["Q_anom_printed_units"] * prod(f["dimensions"]) for f in fields),
        "mixed_Qanom_printed_units_nonabelian": mixed_continuous(fields, "Q_anom_printed_units"),
        "Tr_Y_sq_Qanom_printed_units": sum(f["Y"]**2 * f["Q_anom_printed_units"] * prod(f["dimensions"]) for f in fields),
        "GS_axion": "Im S, universal four-dimensional dilaton axion",
        "trace_vector": tr,
        "tanom_printed_charge_generator": qa_generator,
        "tanom_W3_coset_representative": tanom,
    }
    # In this basis Tr(p_i p_j p_k) is the symmetrized trace–metric product /12.
    # Compare using 4p (integral for every computed matter weight).
    scaled = [tuple(int(4 * p) for p in w) for f in fields for w in f["weights"]]
    cubic_errors = []
    for i, j, k in combinations_with_replacement(range(16), 3):
        lhs = 3 * sum(w[i] * w[j] * w[k] for w in scaled)
        rhs = 16 * (tr[i] * (j == k) + tr[j] * (i == k) + tr[k] * (i == j))
        if lhs != rhs:
            cubic_errors.append([i, j, k, lhs, rhs])
    anomaly["Cartan_cubic_components_checked"] = 816
    anomaly["Cartan_cubic_factorization_mismatches"] = cubic_errors
    fractional = [
        f["label"] for f in fields if
        (f["Y"] + (F(1, 2) if f["dimensions"][1] == 2 else 0)
         + {"3": F(1, 3), "3bar": F(-1, 3), "1": 0}[f["representations"][0]]) % 1
    ]
    signatures = Counter((tuple(f["representations"][:2]), f["Y"]) for f in fields)
    geometry_count = sum(
        all((t[i] - t[j]) % 1 == 0 for t in data[0])
        for i in range(3) for j in range(3)
    )
    return {
        "nonabelian_factors": FACTORS, "rank_one_cartans": 16 - sum(2 if len(g) == 6 else 1 for g in components(roots)),
        "retained_roots": roots, "sectors": dict(Counter(f["sector"] for f in fields)),
        "representation_count": len(fields), "weight_count": sum(len(f["weights"]) for f in fields),
        "visible_signatures": [[*r, y, count] for (r, y), count in sorted(signatures.items())],
        "fractional_charge_exotics": fractional, "Y_generator": Y, "k_Y": 2 * dot(Y, Y),
        "anomalies": anomaly, "matter": fields,
        "neutral_multiplets": [*(f"T{i}" for i in range(1, 4)), *(f"U{i}" for i in range(1, 4)), "S"],
        "geometric_class_count": geometry_count,
        "massless_gravity_multiplets": 1,
    }


def mixed_continuous(fields, charge):
    result = dict.fromkeys(FACTORS, F(0))
    for f in fields:
        for factor, d in zip(FACTORS, f["dimensions"]):
            if d > 1:
                result[factor] += f[charge] * F(prod(f["dimensions"]), 2 * d)
    return result
