#!/usr/bin/env python3
"""Exact N=3 odd-axisymmetric lapse sign on the fixed oblate shell."""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import sys
import time
import types
from pathlib import Path

import sympy as s
from sympy.matrices.matrixbase import MatrixBase


METHOD = "n3_odd_lapse_gram_inertia_v1"
SOURCE = "73b3f744fffb5d978cee5b641dac3388a73705e0"
PINS = {
    "shift_helper": (
        "verification/oblate_shift_complement_20261128/check_shift_complement.py",
        "a4fc1ecaf90ad73a1d93ed052c9f935c41c473ff",
        "d81ad66f224bec9d2301c749c9c2041f72664c159a89e4fb663b87e06caba4c3",
    ),
    "spatial_gram_W": (
        "reports/oblate-spatial-gram-regularity-2026-11-28/README.md", SOURCE,
        "3a8a6750d998f08727c77d85cc21345c8df6be86369299b158311b35f29f9450",
    ),
    "shift_complement_A_R": (
        "reports/oblate-shift-complement-pass-2026-11-28/README.md", SOURCE,
        "870463e76de3fff5b9833582d73cad1d17b51c2bad716028484df1494d366d44",
    ),
    "lapse_leading": (
        "reports/oblate-lapse-consistency-2026-11-27/lapse-leading.json", SOURCE,
        "cfe77bfe504506c8198ff977689cb7c253de644a9fd58e5408a1f4a61e86359e",
    ),
}
LIMITS = {"max_cells": 256, "max_depth": 16, "moment_terms": 24}
BITS = 80
LABELS = ["lambda1", "X1", "V_polar1", "scaled_b1", "scaled_W_polar1", "C"]
CONTROL_NAMES = (
    "hessian_cartesian_affine_zero", "hessian_profile_factor_and_radial_scaling",
    "five_column_reference_and_scaled_extra", "mixed_gram_anchors",
    "leading_schur_minus_64_over_525", "rational_inertia_congruence",
    "neumann_negative_controls", "moment_and_large_rational_controls",
)


class InvalidEvidence(ValueError):
    pass


def require(test, detail):
    if not test:
        raise InvalidEvidence(detail)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def authenticate(config_path):
    config_bytes = config_path.read_bytes()
    config = json.loads(config_bytes)
    require(config["method_id"] == METHOD, "wrong method")
    for key, value in LIMITS.items():
        require(type(config[key]) is int and config[key] == value, key)
    require(sys.version_info[:2] == (3, 12) and s.__version__ == "1.14.0", "child runtime")
    pins = {key: dict(zip(("path", "commit", "sha256"), pin)) for key, pin in PINS.items()}
    require(config["dependencies"] == pins, "dependency identity")
    here = Path(__file__).resolve()
    hashes = {"config": digest(config_bytes), "checker": digest(here.read_bytes())}
    payloads = {}
    for key, (path, _, expected) in PINS.items():
        data = (here.parents[2] / path).read_bytes()
        hashes[key] = digest(data)
        require(hashes[key] == expected, f"digest mismatch for {key}")
        if key in ("shift_helper", "lapse_leading"):
            payloads[key] = data
    # Execute the authenticated bytes once. No second file read or bytecode-cache lookup.
    helper = types.ModuleType("_odd_lapse_frozen_shift_helper")
    helper.__file__ = str(here.parents[2] / PINS["shift_helper"][0])
    sys.modules[helper.__name__] = helper  # dataclass resolves annotations by module name
    exec(compile(payloads["shift_helper"], helper.__file__, "exec", dont_inherit=True), helper.__dict__)
    blocks = [b for b in json.loads(payloads["lapse_leading"]) if b["L"] == 2 and b["m"] == 0]
    require(len(blocks) == 1, "leading magnetic block")
    rows = [v for v in blocks[0]["nondegenerate_radial_forms"] if v["ell"] == 1 and v["m"] == 0]
    require(len(rows) == 1, "leading dipole reference")
    row = rows[0]
    require(row["DeWitt_coefficient"] == "-16/525" and row["profile_operator"] == [1, -1]
            and row["constraint_bracket_factor"] == "-1/2 times DeWitt form", "leading regression data")
    return helper, pins, hashes, 4 * helper.parse_rational_text(row["DeWitt_coefficient"])


def same(left, right, detail):
    diff = left - right
    if isinstance(diff, MatrixBase):
        require(diff.applyfunc(s.cancel) == s.zeros(*diff.shape), detail)
    else:
        require(s.cancel(diff) == 0, detail)


def reject(error_type, operation, detail):
    try:
        operation()
    except error_type:
        return
    raise InvalidEvidence(f"undetected control defect: {detail}")


def odd_columns(h):
    tangent, tlabels, shifts, slabels = h.fields_for_m(0)
    t = dict(zip(tlabels, tangent))
    raw = dict(zip(slabels, shifts))
    scaled = []
    for name in ("b", "W_polar"):
        label = (name, 1)
        difference = raw[label].copy()
        for key, coeff in h.c0_subtraction(label).items():
            difference -= coeff * t[key]
        scaled.append(difference.applyfunc(lambda v: s.cancel(v / h.delta)))
    mixed = s.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]])
    return [t["lambda", 1], t["X", 1], t["V_polar", 1], *scaled, -h.x**2 * mixed], mixed, raw


def normalized_specs(h, cols):
    records = []
    for i, left in enumerate(cols):
        for j in range(i, len(cols)):
            expr = h.gram_integrand(left, cols[j])
            entry = h.normalize_entry(expr, i, j)
            terms = []
            reconstructed = s.S.Zero
            for term in entry["terms"]:
                c = term["coefficient"]
                if c == 0:
                    continue
                p, q = s.fraction(c)
                numerator = s.Poly(p, h.delta, domain=s.QQ).all_coeffs()
                denominator = s.Poly(q, h.delta, domain=s.QQ).all_coeffs()
                terms.append((term["n"], term["k"], tuple(numerator), tuple(denominator)))
                reconstructed += c * h.x**(2 * term["n"]) / h.Sigma**term["k"]
            # In this parity block the complete integrand, including any putative odd
            # remainder, must agree with the serialized even-moment representation.
            same(expr, reconstructed, f"integrand at {i},{j}")
            records.append((i, j, terms))
    return records


def export_specs(h, specs):
    return [
        {"row": i, "column": j, "terms": [
            {"n": n, "k": k, "numerator": list(map(h.rational_text, p)),
             "denominator": list(map(h.rational_text, q))} for n, k, p, q in terms
        ]} for i, j, terms in specs
    ]


def matrix_at_round(specs):
    mat = s.zeros(6)
    for i, j, terms in specs:
        require(all(q[-1] != 0 for _, _, _, q in terms), "pole in scaled round basis")
        mat[i, j] = mat[j, i] = sum(p[-1] / (q[-1] * (2*n + 1)) for n, _, p, q in terms)
    return mat


def round_outward(h, enclosure):
    grid = 1 << BITS
    return h.Interval(s.floor(enclosure.lo * grid) / grid, s.ceiling(enclosure.hi * grid) / grid)


def enclosed_entries(h, specs, interval):
    z = h.Interval(interval.lo**2, interval.hi**2)
    matrix = [[None] * 6 for _ in range(6)]
    moments = {}
    polynomials = {}

    def horner(poly):
        if poly not in polynomials:
            total = h.point_interval(0)
            for c in poly:
                total = total * z + h.point_interval(c)
            polynomials[poly] = total
        return polynomials[poly]

    for i, j, terms in specs:
        total = h.point_interval(0)
        for n, k, p, q in terms:
            if (n, k) not in moments:
                moments[n, k] = h.moment_cell(n, k, interval, LIMITS["moment_terms"])
            total = total + (horner(p) / horner(q)) * moments[n, k]
        matrix[i][j] = matrix[j][i] = round_outward(h, total)
    return matrix


def certify_enclosure(h, entries):
    size = len(entries)
    midpoint = s.Matrix([[v.midpoint() for v in row] for row in entries])
    require(midpoint == midpoint.T, "asymmetric midpoint")
    if midpoint.det() == 0:
        raise h.EnclosureUndecided("singular_midpoint")
    inverse = midpoint.inv()
    require(midpoint * inverse == s.eye(size), "midpoint inverse")
    bounds = []
    for i in range(size):
        bound = s.S.Zero
        for j in range(size):
            residual = h.point_interval(int(i == j))
            for k in range(size):
                residual = residual - h.point_interval(inverse[i, k]) * entries[k][j]
            bound += residual.abs_upper()
        bounds.append(bound)
    if max(bounds) >= 1:
        raise h.EnclosureUndecided("neumann_bound_not_strict")
    return {
        "entry_intervals": [[v.text() for v in row] for row in entries],
        "Q": h.matrix_text(midpoint), "Q_inverse": h.matrix_text(inverse),
        "q_inverse_reconstruction_zero": True, "row_sum_bounds": list(map(h.rational_text, bounds)),
        "strict_infinity_bound": h.rational_text(max(bounds)),
    }


def shared_cover(h, specs, progress):
    pending = [(*h.A_DOMAIN, 0)]
    cells = []
    while pending:
        lo, hi, depth = pending.pop()
        try:
            entries = enclosed_entries(h, specs, h.Interval(lo, hi))
            five = certify_enclosure(h, [row[:5] for row in entries[:5]])
            six = certify_enclosure(h, entries)
        except h.EnclosureUndecided as error:
            if depth == LIMITS["max_depth"]:
                return cells, error.reason
            if len(cells) + len(pending) + 2 > LIMITS["max_cells"]:
                return cells, "cell_budget_exhausted"
            mid = (lo + hi) / 2
            pending.extend([(mid, hi, depth + 1), (lo, mid, depth + 1)])
            continue
        cells.append({
            "cell_index": len(cells), "depth": depth, "a_interval": h.Interval(lo, hi).text(),
            "delta_interval": h.Interval(lo**2, hi**2).text(), "gram5": five, "gram6": six,
        })
        if len(cells) % 16 == 0:
            progress.event("interval_cover", "progress", "cell", covered_cell_count=len(cells))
    h.check_gap_free(cells, *h.A_DOMAIN)
    return cells, None


def block_inertia(matrix, sizes):
    """Validate a rational symmetric block diagonal and count its inertia."""
    require(matrix == matrix.T and sum(sizes) == matrix.rows, "bad inertia dimensions")
    positive = negative = start = 0
    for size in sizes:
        require(size in (1, 2), "bad pivot size")
        end = start + size
        require(matrix[start:end, end:] == s.zeros(size, matrix.rows - end), "off-block entries")
        pivot = matrix[start:end, start:end]
        if size == 1:
            value = pivot[0, 0]
            require(value != 0, "zero scalar pivot")
            positive += int(bool(value > 0))
            negative += int(bool(value < 0))
        else:
            require(pivot[0, 0] == pivot[1, 1] == 0 and pivot[0, 1] != 0, "invalid exchange pivot")
            positive += 1
            negative += 1
        start = end
    return positive, negative


def verify_signature(matrix, transform, diagonal, sizes, positive, negative):
    require(transform.det() != 0 and transform.T * matrix * transform == diagonal, "anchor congruence")
    require((positive, negative) == block_inertia(diagonal, sizes), "claimed pivot signs")


def inertia(h, matrix):
    require(matrix == matrix.T and all(x.is_Rational for x in matrix), "nonrational symmetric anchor")
    size = matrix.rows
    transform = s.eye(size)
    diagonal = matrix.copy()
    sizes = []
    start = 0
    while start < size:
        indices = list(range(start, size))
        scalar = next((i for i in indices if diagonal[i, i] != 0), None)
        if scalar is None:
            pair = next(((i, j) for i in indices for j in indices if j > i and diagonal[i, j] != 0), None)
            require(pair is not None, "singular inertia anchor")
            chosen = list(pair)
        else:
            chosen = [scalar]
        order = list(range(start)) + chosen + [i for i in indices if i not in chosen]
        transform = transform[:, order]
        diagonal = diagonal.extract(order, order)
        end = start + len(chosen)
        if end < size:
            shear = s.eye(size)
            shear[start:end, end:] = -diagonal[start:end, start:end].inv() * diagonal[start:end, end:]
            transform = transform * shear
            diagonal = shear.T * diagonal * shear
        sizes.append(len(chosen))
        start = end
    pos, neg = block_inertia(diagonal, sizes)
    verify_signature(matrix, transform, diagonal, sizes, pos, neg)
    return {"positive": pos, "negative": neg, "zero": 0, "pivot_sizes": sizes,
            "transform": h.matrix_text(transform), "block_diagonal": h.matrix_text(diagonal),
            "congruence_verified": True}


def schur_sign(five, six):
    change = (six["positive"] - five["positive"], six["negative"] - five["negative"])
    require(five["zero"] == six["zero"] == 0 and change in ((0, 1), (1, 0)), "Schur inertia difference")
    return 1 if change == (1, 0) else -1


def hessian_controls(h, mixed, raw_b):
    r, eps, phi = s.symbols("r epsilon phi", positive=True)
    x = h.x
    coords = (r, x, phi)
    sigma = r**2 + eps * x**2
    rho = r**2 + eps
    metric = s.diag(sigma/rho, sigma/h.d, rho*h.d)
    f = s.Function("F")(r)

    def hessian(profile):
        entries = s.zeros(3)
        for i in range(3):
            for j in range(i, 3):
                value = s.diff(profile, coords[i], coords[j])
                for k in range(3):
                    connection = (s.diff(metric[k, j], coords[i]) + s.diff(metric[k, i], coords[j])
                                  - s.diff(metric[i, j], coords[k])) / (2 * metric[k, k])
                    value -= connection * s.diff(profile, coords[k])
                entries[i, j] = entries[j, i] = s.cancel(value)
        return entries

    same(hessian(r*x), s.zeros(3), "Cartesian z Hessian")
    # Differentiate in the physical coordinate frame at fixed epsilon first.
    # Coframe transformation is applied to both indices before epsilon=delta*r^2.
    coframe = s.diag(1, 1/r, 1/r)
    normalized = (coframe * hessian(f*x) * coframe).subs(eps, h.delta*r**2)
    tangent = s.diag(x * s.diff(f, r, 2), 0, 0)
    factor = (r*s.diff(f, r) - f) / (2*r**2)
    same(normalized - tangent, factor * (raw_b + mixed), "complete fixed-epsilon profile Hessian")
    reject(InvalidEvidence, lambda: same(normalized - tangent, factor * (raw_b + 2*mixed),
                                         "incorrect mixed factor"), "Hessian factor of two")


def check_columns(h, cols, mixed, raw):
    lam, trace, vector, radial, angular, extra = cols
    x, d, sigma, rho, delta = h.x, h.d, h.Sigma, h.rho, h.delta
    same(lam, s.diag(x, 0, 0), "lambda tangent")
    same(trace, s.diag(0, x/d, x*d), "trace tangent")
    same(vector, sigma * mixed, "finite vector lowering")
    same(delta * radial, raw["b", 1] - 2*trace - vector, "b subtraction")
    same(delta * angular, raw["W_polar", 1] + 2*trace, "angular subtraction")
    # Cross-check the angular Lie derivative from the finite metric and W^x=d.
    gamma_x, gamma_phi = sigma/d, rho*d
    expected = s.diag(d*s.diff(sigma/rho, x), d*s.diff(gamma_x, x) + 2*gamma_x*s.diff(d, x),
                      d*s.diff(gamma_phi, x))
    same(raw["W_polar", 1], expected, "finite angular Lie column")
    same(extra * delta, mixed - vector, "scaled sixth column")


def check_mixed(h, cols):
    x, d, R, S, z = h.x, h.d, h.rho, h.Sigma, h.delta
    anchors = [0, 0, -2*R*d*x**2, 2*R*d*x**4*(3+z*x**2)/S**2, 0, 2*R*d*x**4/S]
    actual = [h.gram_integrand(col, cols[-1]) for col in cols]
    for i, expected in enumerate(anchors):
        same(actual[i], expected, f"mixed pairing {i}")
    reject(InvalidEvidence, lambda: same(-actual[2], anchors[2], "reversed V coupling"), "mixed sign")
    reject(InvalidEvidence, lambda: same(actual[-1]/S, anchors[-1], "missing volume density"), "density")


def inertia_controls(h):
    # An initial non-leading scalar pivot, a nonzero shear, then an exchange pivot.
    diagonal = s.Matrix([[2, 0, 0], [0, 0, 3], [0, 3, 0]])
    shear = s.Matrix([[1, 1, 0], [0, 1, 0], [0, 0, 1]])
    columns = [2, 0, 1]
    sample = (shear.T * diagonal * shear).extract(columns, columns)
    anchor = inertia(h, sample)
    require(anchor["pivot_sizes"] == [1, 2] and (anchor["positive"], anchor["negative"]) == (2, 1),
            "scalar/exchange pivot fixture")
    reject(InvalidEvidence, lambda: verify_signature(diagonal, s.eye(3), diagonal, [1, 2], 1, 2),
           "swapped inertia counts")
    singular = s.Matrix([[0, 2, 0], [2, 1, 1], [0, 1, 0]])
    reject(InvalidEvidence, lambda: inertia(h, singular), "singular inertia")
    for direction in (1, -1):
        border = inertia(h, s.diag(sample, direction))
        require(schur_sign(anchor, border) == direction, "wrong Schur sign in manufactured border")
    invalid = dict(anchor, positive=anchor["positive"] + 2)
    reject(InvalidEvidence, lambda: schur_sign(anchor, invalid), "inconsistent inertia jump")


def neumann_controls(h):
    def reject_local(ball, reason):
        try:
            certify_enclosure(h, [[ball]])
        except h.EnclosureUndecided as exc:
            require(exc.reason == reason, "unexpected manufactured enclosure reason")
        else:
            raise InvalidEvidence("invalid Neumann cell accepted")

    reject_local(h.Interval(s.S.Zero, s.Integer(2)), "neumann_bound_not_strict")
    reject_local(h.Interval(-s.S.One, s.S.One), "singular_midpoint")
    # delta=1/144 lies strictly inside this physical shell. Both endpoints and
    # the parameter midpoint are nonsingular. Bound (delta-1/144)^2 by Horner.
    lo, hi = h.A_DOMAIN
    root = s.Rational(1, 144)
    require(lo**2 < root < hi**2 and ((lo+hi)/2)**2 != root, "interior root fixture")
    z = h.Interval(lo**2, hi**2)
    ball = (z - h.point_interval(2*root)) * z + h.point_interval(root**2)
    require(ball.lo <= 0 <= ball.hi, "missed known interior singularity")
    reject_local(ball, "neumann_bound_not_strict")
    gap = [{"a_interval": [h.rational_text(lo), "1/16"]},
           {"a_interval": ["1/12", h.rational_text(hi)]}]
    reject(h.StructuralFailure, lambda: h.check_gap_free(gap, lo, hi), "gapped cover")


def moment_controls(h):
    lo, hi = h.A_DOMAIN
    interval = h.Interval(lo, hi)
    require(h.moment_cell(2, 0, interval, 1) == h.point_interval(s.Rational(1, 5)), "k=0 moment")
    trial = h.moment_cell(1, 2, interval, 2)
    require(trial == h.Interval(s.Rational(1, 3)-2*hi**2/5, s.Rational(1, 3)-2*lo**2/5+3*lo**4/7),
            "alternating moment bounds")
    try:
        h.moment_cell(1, 100, interval, 2)
    except h.EnclosureUndecided as error:
        require(error.reason == "moment_tail_inconclusive", "unexpected moment rejection")
    else:
        raise InvalidEvidence("failed to reject noncontracting moment ratio")
    grid = 1 << BITS
    for point in (s.Rational(1, 3), s.Rational(-2, 3), s.Rational(-3, 8), s.S.Zero):
        rounded = round_outward(h, h.point_interval(point))
        require(rounded.lo <= point <= rounded.hi and (rounded.lo*grid).is_Integer
                and (rounded.hi*grid).is_Integer, "rounding excluded endpoint or missed grid")
        require(rounded.hi-rounded.lo <= 1/s.Integer(grid), "excess dyadic widening")
        if (point*grid).is_Integer:
            require(rounded.lo == rounded.hi == point, "already dyadic endpoint widened")
    huge = s.Rational(-(10**4400 + 1), 10**4400 + 3)
    require(h.parse_rational_text(json.loads(json.dumps(h.rational_text(huge)))) == huge,
            "large rational JSON writer/reader")


def controls(h, cols, mixed, raw, specs, expected_leading):
    hessian_controls(h, mixed, raw["b", 1])
    check_columns(h, cols, mixed, raw)
    check_mixed(h, cols)
    mat = matrix_at_round(specs)
    five = mat[:5, :5]
    coupling = mat[:5, 5]
    require(five.det() != 0, "singular round scaled five-column Gram")
    g0 = mat[5, 5] - (coupling.T * five.inv() * coupling)[0, 0]
    same(g0, expected_leading, "archived round Schur normalization")
    inertia_controls(h)
    neumann_controls(h)
    moment_controls(h)
    return {"cases": [{"name": name, "passed": True} for name in CONTROL_NAMES],
            "case_count": len(CONTROL_NAMES)}, h.rational_text(g0)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    started = time.monotonic()
    print('::orx:: {"phase":"input_verification","state":"begin","step":0,"of":1,'
          '"unit":"input","m":{},"elapsed_seconds":0}', flush=True)
    h, pins, hashes, expected_leading = authenticate(args.config)
    progress = h.Progress()
    progress.started = started
    progress.event("input_verification", "end", "input", dependency_count=len(PINS))
    progress.event("odd_columns", "begin", "block")
    cols, mixed, raw = odd_columns(h)
    progress.event("odd_columns", "end", "block", augmented_dimension=len(cols))
    progress.event("integrand_normalization", "begin", "entry")
    specs = normalized_specs(h, cols)
    require(len(specs) == 21, "upper triangle")
    exported_specs = export_specs(h, specs)
    progress.event("integrand_normalization", "end", "entry", normalized_entry_count=len(specs))
    progress.event("manufactured_controls", "begin", "control")
    cases, leading = controls(h, cols, mixed, raw, specs, expected_leading)
    progress.event("manufactured_controls", "end", "control", manufactured_case_count=cases["case_count"])
    progress.event("interval_cover", "begin", "cell")
    cells, reason = shared_cover(h, specs, progress)
    passed = reason is None
    progress.event("interval_cover", "end", "cell", covered_cell_count=len(cells))
    anchor = sign = None
    if passed:
        progress.event("inertia_anchor", "begin", "block")
        anchor = {"cell_index": 0}
        for name in ("gram5", "gram6"):
            q = s.Matrix([[h.parse_rational_text(v) for v in row] for row in cells[0][name]["Q"]])
            anchor[name] = inertia(h, q)
        sign = schur_sign(anchor["gram5"], anchor["gram6"])
        progress.event("inertia_anchor", "end", "block", anchor_count=2)
    progress.event("result_assembly", "begin", "check")
    result = {
        "method_id": METHOD, "N": 3, "m": 0, "ell": 1, "epsilon": "1/100",
        "r_shell": ["1", "2"], "a_range": ["1/20", "1/10"], "delta_range": ["1/400", "1/100"],
        "status": "passed" if passed else "unresolved", "failure_mode": reason,
        "odd_lapse_certificate_passed": passed, "signed_dirichlet_inverse_certified": passed,
        "positive_bracket_certified": sign == -1, "schur_sign": sign,
        "input_sha256": hashes, "dependencies": pins, "limits": LIMITS, "entry_rounding_bits": BITS,
        "labels": LABELS, "entry_specs": exported_specs, "inertia_anchor": anchor,
        "cover": {"complete": passed, "cell_count": len(cells), "cells": cells},
        "manufactured_controls": cases, "leading_schur_at_zero": leading,
        "runtime": {"python_version": platform.python_version(), "sys_version": sys.version,
                    "python_version_info": dict(zip(("major", "minor", "micro"), sys.version_info[:3])),
                    "python_executable": sys.executable, "sympy_version": s.__version__},
        "scope": {"odd_sector_only": True, "original_endpoint_traces_established": False,
                  "common_invariant_domain_established": False, "final_Dirac_classification_established": False,
                  "physical_DOF_count_established": False, "physical_inverse_norm_bound_established": False},
    }
    progress.event("result_assembly", "end", "check")
    progress.event("final_export", "begin", "file")
    output_hash = h.atomic_write_json(args.output, result)
    progress.event("final_export", "end", "file", output_sha256=output_hash)


if __name__ == "__main__":
    main()
