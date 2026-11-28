#!/usr/bin/env python3
"""Fixed-shell N=3 shift-complement certificate.

This checker reconstructs the finite-epsilon oblate shift complement from the
coefficient formulas rather than importing the historical all-mode scripts.  It
uses the old exact-leading and exact-kernel JSON files only as authenticated
regression references for the L=2 labels, selected columns, and kernel counts.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import sys
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path

import sympy as s


METHOD_ID = "n3_shift_augmented_gram_moment_neumann_v1"
L = 2
N = 3
EPSILON = s.Rational(1, 100)
R_SHELL = (s.Rational(1), s.Rational(2))
A_DOMAIN = (s.Rational(1, 20), s.Rational(1, 10))
DELTA_DOMAIN = (s.Rational(1, 400), s.Rational(1, 100))
EXPECTED_DIMS = {
    0: {"tangent_dim": 12, "selected_rank": 4, "augmented_dim": 16},
    1: {"tangent_dim": 10, "selected_rank": 4, "augmented_dim": 14},
    2: {"tangent_dim": 6, "selected_rank": 3, "augmented_dim": 9},
}
EXPECTED_KERNEL = {
    0: {"total": 3, "angular": 2, "radial": 1},
    1: {"total": 2, "angular": 2, "radial": 0},
    2: {"total": 0, "angular": 0, "radial": 0},
}
CONTROL_NAMES = (
    "indefinite_rational_block_passes",
    "norm_one_is_unresolved",
    "singular_midpoint_is_unresolved",
    "gap_in_cover_fails",
    "interior_scalar_pole_rejected",
    "interior_matrix_singularity_rejected",
    "wrong_dewitt_trace_sign_rejected",
    "wrong_xy_phase_rejected",
    "missing_sigma_density_rejected",
    "missing_radial_tangent_subtraction_rejected",
    "wrong_gamma_lowering_rejected",
    "kernel_column_replacement_rejected",
    "k0_moment_exact",
    "nontrivial_moment_tail",
    "tail_ratio_guard_rejected",
    "large_rational_writer_reader_roundtrip",
)
UNRESOLVED_REASONS = {
    "singular_midpoint",
    "neumann_bound_not_strict",
    "cell_budget_exhausted",
    "moment_tail_inconclusive",
    "scalar_denominator_cell_inconclusive",
}


x, delta = s.symbols("x delta", real=True)
d = 1 - x * x
rho = 1 + delta
Sigma = 1 + delta * x * x
one = s.Integer(1)
zero = s.Integer(0)


class StructuralFailure(RuntimeError):
    """The checker or a claimed certificate violated a hard invariant."""


class EnclosureUndecided(RuntimeError):
    """One interval cell was too wide for the local proof."""

    def __init__(self, reason: str):
        require(reason in UNRESOLVED_REASONS, f"unknown unresolved reason {reason}")
        super().__init__(reason)
        self.reason = reason


class SearchUnresolved(RuntimeError):
    """The bounded interval search did not prove the requested certificate."""

    def __init__(self, reason: str):
        require(reason in UNRESOLVED_REASONS, f"unknown search reason {reason}")
        super().__init__(reason)
        self.reason = reason


def require(condition: bool, message: str) -> None:
    if not condition:
        raise StructuralFailure(message)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def read_pinned_json(path: Path) -> tuple[object, str]:
    data = path.read_bytes()
    return json.loads(data), sha256_bytes(data)


def int_decimal(value: int) -> str:
    """Convert an integer without using Python's guarded bigint -> str path."""
    if type(value) is bool:
        raise TypeError("bool is not an integer")
    value = int(value)
    if value == 0:
        return "0"
    sign = "-" if value < 0 else ""
    value = abs(value)
    base = 10**9
    chunks = []
    while value:
        value, part = divmod(value, base)
        chunks.append(part)
    head = str(chunks[-1])
    tail = "".join(f"{part:09d}" for part in reversed(chunks[:-1]))
    return sign + head + tail


def parse_int_decimal(text: str) -> int:
    require(isinstance(text, str) and text, "integer text must be nonempty")
    sign = -1 if text.startswith("-") else 1
    digits = text[1:] if sign < 0 else text
    require(digits.isdecimal(), "integer text must contain only decimal digits")
    value = 0
    for offset in range(0, len(digits), 9):
        value = value * 10 ** len(digits[offset:offset + 9]) + int(digits[offset:offset + 9])
    return sign * value


def rational_text(value: object) -> str:
    value = s.Rational(value)
    numerator = int_decimal(int(value.p))
    denominator = int(value.q)
    if denominator == 1:
        return numerator
    return f"{numerator}/{int_decimal(denominator)}"


def parse_rational_text(text: str) -> s.Rational:
    require(isinstance(text, str) and text, "rational text must be nonempty")
    if "/" not in text:
        return s.Rational(parse_int_decimal(text))
    numerator, denominator = text.split("/", 1)
    return s.Rational(parse_int_decimal(numerator), parse_int_decimal(denominator))


def expr_text(value: object) -> str:
    return str(s.factor(s.cancel(value)))


def matrix_text(matrix: s.Matrix) -> list[list[str]]:
    return [[rational_text(entry) for entry in row] for row in matrix.tolist()]


def atomic_write_json(path: Path, payload: object) -> str:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    data = (json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")
    temporary = None
    with tempfile.NamedTemporaryFile("wb", delete=False, dir=path.parent, prefix=f".{path.name}.") as handle:
        handle.write(data)
        temporary = Path(handle.name)
    try:
        os.link(temporary, path)
    except Exception:
        temporary.unlink(missing_ok=True)
        raise
    temporary.unlink()
    return sha256_bytes(data)


class Progress:
    def __init__(self) -> None:
        self.started = time.monotonic()

    def event(self, phase: str, state: str, unit: str, **metrics: int | str) -> None:
        numeric = {
            key: value
            for key, value in metrics.items()
            if type(value) in (int, float)
        }
        raw = {
            key: value
            for key, value in metrics.items()
            if key not in numeric
        }
        payload = {
            "phase": phase,
            "state": state,
            "step": 1 if state == "end" else 0,
            "of": 1,
            "unit": unit,
            "m": numeric,
            "elapsed_seconds": round(time.monotonic() - self.started, 6),
        }
        payload.update(raw)
        print("::orx:: " + json.dumps(payload, sort_keys=True, allow_nan=False), flush=True)


@dataclass(frozen=True)
class Interval:
    lo: s.Rational
    hi: s.Rational

    def __post_init__(self) -> None:
        require(self.lo <= self.hi, "invalid interval ordering")

    def __add__(self, other: "Interval") -> "Interval":
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other: "Interval") -> "Interval":
        return Interval(self.lo - other.hi, self.hi - other.lo)

    def __neg__(self) -> "Interval":
        return Interval(-self.hi, -self.lo)

    def __mul__(self, other: "Interval") -> "Interval":
        values = [
            self.lo * other.lo,
            self.lo * other.hi,
            self.hi * other.lo,
            self.hi * other.hi,
        ]
        return Interval(min(values), max(values))

    def reciprocal(self) -> "Interval":
        if self.lo <= 0 <= self.hi:
            raise EnclosureUndecided("scalar_denominator_cell_inconclusive")
        return Interval(one / self.hi, one / self.lo) if self.lo > 0 else Interval(one / self.hi, one / self.lo)

    def __truediv__(self, other: "Interval") -> "Interval":
        return self * other.reciprocal()

    def abs_upper(self) -> s.Rational:
        return max(abs(self.lo), abs(self.hi))

    def midpoint(self) -> s.Rational:
        return (self.lo + self.hi) / 2

    def text(self) -> list[str]:
        return [rational_text(self.lo), rational_text(self.hi)]


def point_interval(value: object) -> Interval:
    value = s.Rational(value)
    return Interval(value, value)


def interval_pow(value: Interval, power: int) -> Interval:
    require(power >= 0, "negative interval powers are not supported")
    result = point_interval(1)
    for _ in range(power):
        result = result * value
    return result


def poly_interval(poly: s.Poly, value: Interval) -> Interval:
    result = point_interval(0)
    for coefficient in poly.all_coeffs():
        result = result * value + point_interval(coefficient)
    return result


def rational_function_interval(expr: s.Expr, z_interval: Interval) -> Interval:
    numerator, denominator = s.fraction(s.cancel(expr))
    num_poly = s.Poly(numerator, delta, domain=s.QQ)
    den_poly = s.Poly(denominator, delta, domain=s.QQ)
    return poly_interval(num_poly, z_interval) / poly_interval(den_poly, z_interval)


def conj_expr(expr: s.Expr) -> s.Expr:
    # On the angular chart -1 < x < 1, all amplitudes are real functions of
    # x except explicit Fourier powers of I; sqrt(1 - x**2) is the positive
    # real branch.
    return s.sympify(expr).xreplace({s.I: -s.I})


def harmonic(ell: int, m: int) -> tuple[s.Expr, s.Matrix, s.Matrix, s.Matrix, s.Matrix]:
    y = s.assoc_legendre(ell, m, x)
    polar = s.Matrix([d * s.diff(y, x), s.I * m * y / d])
    axial = s.Matrix([s.I * m * y, -s.diff(y, x)])
    even = s.zeros(2)
    even[0, 0] = s.diff(y, x, 2) - x * s.diff(y, x) / d + ell * (ell + 1) * y / (2 * d)
    even[0, 1] = even[1, 0] = s.I * m * (s.diff(y, x) + x * y / d)
    even[1, 1] = -d * d * even[0, 0]
    odd = s.Matrix([[even[0, 1] / d, -d * even[0, 0]], [-d * even[0, 0], -d * even[0, 1]]])
    return y, polar, axial, even.applyfunc(s.factor), odd.applyfunc(s.factor)


def zero3() -> s.Matrix:
    return s.zeros(3)


def fields_for_m(m: int) -> tuple[list[s.Matrix], list[tuple[str, int]], list[s.Matrix], list[tuple[str, int]]]:
    tangent: list[s.Matrix] = []
    tangent_labels: list[tuple[str, int]] = []
    shifts: list[s.Matrix] = []
    shift_labels: list[tuple[str, int]] = []
    lam = Sigma / rho
    gx = Sigma / d
    gp = rho * d
    for ell in range(m, L + 1):
        y, polar, axial, even, odd = harmonic(ell, m)
        tangent.extend([s.diag(y, 0, 0), s.diag(0, y / d, d * y)])
        tangent_labels.extend([("lambda", ell), ("X", ell)])

        radial = zero3()
        radial[0, 0] = -2 * delta * d * y / (rho * Sigma)
        radial[0, 1] = radial[1, 0] = s.diff(y, x) - 2 * delta * x * y / Sigma
        radial[0, 2] = radial[2, 0] = s.I * m * y
        radial[1, 1] = 2 * rho * y / (Sigma * d)
        radial[2, 2] = 2 * rho * d * y / Sigma
        shifts.append(radial)
        shift_labels.append(("b", ell))

        if ell >= 1:
            for name, vector in (("polar", polar), ("axial", axial)):
                vector_tangent = zero3()
                vector_tangent[0, 1] = vector_tangent[1, 0] = gx * vector[0]
                vector_tangent[0, 2] = vector_tangent[2, 0] = gp * vector[1]
                tangent.append(vector_tangent)
                tangent_labels.append((f"V_{name}", ell))

                angular = zero3()
                angular[0, 0] = vector[0] * s.diff(lam, x)
                angular[1, 1] = vector[0] * s.diff(gx, x) + 2 * gx * s.diff(vector[0], x)
                angular[2, 2] = vector[0] * s.diff(gp, x) + 2 * gp * s.I * m * vector[1]
                angular[1, 2] = angular[2, 1] = gx * s.I * m * vector[0] + gp * s.diff(vector[1], x)
                shifts.append(angular)
                shift_labels.append((f"W_{name}", ell))

        if ell >= 2:
            for name, tensor in (("polar", even), ("axial", odd)):
                tensor_tangent = zero3()
                tensor_tangent[1:, 1:] = tensor
                tangent.append(tensor_tangent)
                tangent_labels.append((f"C_{name}", ell))

    return tangent, tangent_labels, shifts, shift_labels


def c0_subtraction(label: tuple[str, int]) -> dict[tuple[str, int], s.Expr]:
    name, ell = label
    if name == "b":
        return {("X", ell): s.Integer(2), ("V_polar", ell): s.Integer(1)}
    if name == "W_polar":
        result: dict[tuple[str, int], s.Expr] = {("X", ell): -s.Integer(ell * (ell + 1))}
        if ell >= 2:
            result[("C_polar", ell)] = s.Integer(2)
        return result
    if name == "W_axial" and ell >= 2:
        return {("C_axial", ell): s.Integer(2)}
    raise StructuralFailure(f"no C0 subtraction available for {label}")


def label_json(label: tuple[str, int]) -> list[object]:
    return [label[0], label[1]]


def axial_label(label: tuple[str, int]) -> bool:
    return "axial" in label[0]


def gram_integrand(left: s.Matrix, right: s.Matrix) -> s.Expr:
    inverse = [rho / Sigma, d / Sigma, one / (rho * d)]
    point = zero
    for i in range(3):
        for j in range(3):
            point += conj_expr(left[i, j]) * right[i, j] * inverse[i] * inverse[j]
    trace_left = sum(conj_expr(left[i, i]) * inverse[i] for i in range(3))
    trace_right = sum(right[i, i] * inverse[i] for i in range(3))
    point -= trace_left * trace_right
    return s.cancel(Sigma * point)


def phased_gram_integrand(columns: list[s.Matrix], i: int, j: int, phases: list[s.Expr]) -> s.Expr:
    value = gram_integrand(columns[i], columns[j])
    return s.cancel(conj_expr(phases[i]) * phases[j] * value)


def split_real(expr: s.Expr) -> tuple[s.Expr, s.Expr]:
    real, imag = s.expand(expr).as_real_imag()
    return s.cancel(real), s.cancel(imag)


def normalize_entry(expr: s.Expr, row: int, column: int) -> dict[str, object]:
    real, imag = split_real(s.cancel(s.together(expr)))
    require(s.cancel(imag) == 0, f"entry ({row},{column}) has nonzero imaginary part")
    numerator, denominator = s.fraction(s.cancel(real))
    denominator = s.factor(denominator)
    kernel = 1 + delta * x * x
    selected_power = None
    scalar = None
    for power in range(0, 20):
        candidate = s.cancel(denominator / kernel**power)
        if not candidate.has(x):
            selected_power = power
            scalar = candidate
    require(selected_power is not None and scalar is not None, "unsupported x-dependent denominator")
    poly = s.Poly(s.expand(numerator), x)
    terms: list[dict[str, object]] = []
    for (power,), coefficient in poly.terms():
        if power % 2:
            continue
        terms.append(
            {
                "n": power // 2,
                "k": int(selected_power),
                "coefficient": s.cancel(coefficient / scalar),
            }
        )
    return {"row": row, "column": column, "terms": terms}


def moment_bracket_at(n: int, k: int, a_value: s.Rational, term_count: int) -> Interval:
    require(term_count >= 1, "moment term count must be positive")
    if k == 0:
        exact = one / (2 * n + 1)
        return Interval(exact, exact)
    if k * a_value * a_value >= 1:
        raise EnclosureUndecided("moment_tail_inconclusive")
    partial = zero
    for j in range(term_count):
        partial += (-1) ** j * s.binomial(k + j - 1, j) * a_value ** (2 * j) / (2 * n + 2 * j + 1)
    next_term = s.binomial(k + term_count - 1, term_count) * a_value ** (2 * term_count) / (
        2 * n + 2 * term_count + 1
    )
    if term_count % 2 == 0:
        return Interval(partial, partial + next_term)
    return Interval(partial - next_term, partial)


def moment_cell(n: int, k: int, a_interval: Interval, term_count: int) -> Interval:
    if k == 0:
        return moment_bracket_at(n, k, a_interval.lo, term_count)
    lower = moment_bracket_at(n, k, a_interval.hi, term_count).lo
    upper = moment_bracket_at(n, k, a_interval.lo, term_count).hi
    return Interval(lower, upper)


def exact_moment_at_zero(n: int, _k: int) -> s.Rational:
    return s.Rational(1, 2 * n + 1)


def entry_at_zero(spec: dict[str, object]) -> s.Expr:
    total = zero
    for term in spec["terms"]:
        total += s.cancel(term["coefficient"]).subs(delta, 0) * exact_moment_at_zero(term["n"], term["k"])
    return s.cancel(total)


def matrix_at_zero(specs: list[list[dict[str, object]]]) -> s.Matrix:
    return s.Matrix([[entry_at_zero(entry) for entry in row] for row in specs])


def entry_interval(spec: dict[str, object], a_interval: Interval, term_count: int) -> Interval:
    z_interval = Interval(a_interval.lo**2, a_interval.hi**2)
    result = point_interval(0)
    for term in spec["terms"]:
        coefficient = rational_function_interval(term["coefficient"], z_interval)
        moment = moment_cell(term["n"], term["k"], a_interval, term_count)
        result = result + coefficient * moment
    return result


def certify_matrix_cell(
    entry_specs: list[list[dict[str, object]]],
    a_interval: Interval,
    term_count: int,
) -> tuple[dict[str, object], s.Rational]:
    size = len(entry_specs)
    entries = [
        [entry_interval(entry_specs[i][j], a_interval, term_count) for j in range(size)]
        for i in range(size)
    ]
    midpoint = s.Matrix([[entries[i][j].midpoint() for j in range(size)] for i in range(size)])
    determinant = s.factor(midpoint.det())
    if determinant == 0:
        raise EnclosureUndecided("singular_midpoint")
    inverse = midpoint.inv()
    row_bounds: list[s.Rational] = []
    for i in range(size):
        row_bound = zero
        for j in range(size):
            total = point_interval(1 if i == j else 0)
            for k in range(size):
                total = total - point_interval(inverse[i, k]) * entries[k][j]
            row_bound += total.abs_upper()
        row_bounds.append(s.cancel(row_bound))
    strict_bound = max(row_bounds)
    if strict_bound >= 1:
        raise EnclosureUndecided("neumann_bound_not_strict")
    record = {
        "a_interval": a_interval.text(),
        "delta_interval": [rational_text(a_interval.lo**2), rational_text(a_interval.hi**2)],
        "midpoint_rule": "entrywise_rational_interval_midpoint",
        "moment_term_count": term_count,
        "Q": matrix_text(midpoint),
        "Q_inverse": matrix_text(inverse),
        "q_inverse_reconstruction_zero": bool((midpoint * inverse - s.eye(size)) == s.zeros(size)),
        "row_sum_bounds": [rational_text(value) for value in row_bounds],
        "strict_infinity_bound": rational_text(strict_bound),
    }
    return record, strict_bound


def cover_interval(
    entry_specs: list[list[dict[str, object]]],
    start: s.Rational,
    stop: s.Rational,
    max_depth: int,
    max_cells: int,
    term_count: int,
) -> list[dict[str, object]]:
    cells: list[dict[str, object]] = []

    def visit(lo: s.Rational, hi: s.Rational, depth: int) -> None:
        if len(cells) >= max_cells:
            raise SearchUnresolved("cell_budget_exhausted")
        try:
            record, _ = certify_matrix_cell(entry_specs, Interval(lo, hi), term_count)
            record["depth"] = depth
            record["cell_index"] = len(cells)
            cells.append(record)
        except EnclosureUndecided as error:
            if depth >= max_depth:
                raise SearchUnresolved(error.reason) from error
            midpoint = (lo + hi) / 2
            visit(lo, midpoint, depth + 1)
            visit(midpoint, hi, depth + 1)

    visit(start, stop, 0)
    check_gap_free(cells, start, stop)
    return cells


def check_gap_free(cells: list[dict[str, object]], start: s.Rational, stop: s.Rational) -> None:
    require(cells, "empty interval cover")
    require(cells[0]["a_interval"][0] == rational_text(start), "cover does not start at domain left")
    require(cells[-1]["a_interval"][1] == rational_text(stop), "cover does not end at domain right")
    for left, right in zip(cells, cells[1:]):
        require(left["a_interval"][1] == right["a_interval"][0], "interval cover has a gap")


def parse_exact_leading(rows: object, shift_labels_by_m: dict[int, list[tuple[str, int]]]) -> dict[int, dict[str, object]]:
    require(isinstance(rows, list), "exact-leading payload must be a list")
    selected: dict[int, dict[str, object]] = {}
    for row in rows:
        if isinstance(row, dict) and row.get("L") == L and row.get("N") == N:
            m = row.get("m")
            require(type(m) is int and m in EXPECTED_DIMS, "unexpected exact-leading magnetic block")
            labels = [tuple(label) for label in row.get("labels", [])]
            require(labels == shift_labels_by_m[m], "exact-leading shift labels changed")
            indices = row.get("nonzero_principal_minor_indices")
            require(isinstance(indices, list), "missing exact-leading selected indices")
            require(indices == expected_selected_indices(m), "unexpected exact-leading selected columns")
            selected[m] = {"indices": indices, "row": row}
    require(set(selected) == set(EXPECTED_DIMS), "missing L=2 exact-leading rows")
    return selected


def expected_selected_indices(m: int) -> list[int]:
    return {0: [1, 2, 4, 5], 1: [0, 1, 3, 4], 2: [0, 1, 2]}[m]


def parse_exact_kernel(rows: object) -> dict[int, dict[str, int]]:
    require(isinstance(rows, list), "exact-kernel payload must be a list")
    seen: dict[int, dict[str, int]] = {}
    for row in rows:
        if isinstance(row, dict) and row.get("L") == L:
            m = row.get("m")
            require(type(m) is int and m in EXPECTED_KERNEL, "unexpected exact-kernel magnetic block")
            actual = {
                "angular": row.get("angular_kernel_dimension_complex"),
                "radial": row.get("radial_kernel_dimension_complex"),
            }
            actual["total"] = actual["angular"] + actual["radial"]
            require(actual == EXPECTED_KERNEL[m], f"unexpected exact-kernel dimensions for m={m}")
            seen[m] = actual
    require(set(seen) == set(EXPECTED_KERNEL), "missing L=2 exact-kernel rows")
    return seen


def leading_matrix_from_reference(row: dict[str, object], selected_indices: list[int]) -> s.Matrix:
    matrix = s.Matrix([[s.sympify(entry) for entry in line] for line in row["leading_DeWitt_Gram"]])
    selected = matrix.extract(selected_indices, selected_indices)
    labels = [tuple(row["labels"][index]) for index in selected_indices]
    phases = [s.I if axial_label(label) else one for label in labels]
    return s.Matrix(
        [
            [
                s.cancel(conj_expr(phases[i]) * phases[j] * selected[i, j])
                for j in range(len(selected_indices))
            ]
            for i in range(len(selected_indices))
        ]
    )


def schur_complement_at_zero(
    specs: list[list[dict[str, object]]],
    tangent_dim: int,
) -> s.Matrix:
    gram = matrix_at_zero(specs)
    upper = gram[:tangent_dim, :tangent_dim]
    mixed = gram[:tangent_dim, tangent_dim:]
    lower = gram[tangent_dim:, tangent_dim:]
    return (lower - mixed.conjugate().T * upper.inv() * mixed).applyfunc(s.cancel)


def construct_block_columns(m: int, selected_indices: list[int]) -> dict[str, object]:
    tangent, tangent_labels, shifts, shift_labels = fields_for_m(m)
    require(len(tangent) == EXPECTED_DIMS[m]["tangent_dim"], "unexpected tangent dimension")
    selected_shifts = [shift_labels[index] for index in selected_indices]
    require(len(selected_shifts) == EXPECTED_DIMS[m]["selected_rank"], "unexpected complement dimension")
    tangent_index = {label: index for index, label in enumerate(tangent_labels)}
    scaled: list[s.Matrix] = []
    column_records: list[dict[str, object]] = []
    for index in selected_indices:
        label = shift_labels[index]
        raw = shifts[index]
        subtraction = zero3()
        terms = []
        for tangent_label, coefficient in c0_subtraction(label).items():
            require(tangent_label in tangent_index, f"missing tangent {tangent_label} for {label}")
            subtraction += coefficient * tangent[tangent_index[tangent_label]]
            terms.append({"label": label_json(tangent_label), "coefficient": expr_text(coefficient)})
        difference = (raw - subtraction).applyfunc(s.cancel)
        divided = difference.applyfunc(lambda value: s.cancel(value / delta))
        for value in divided:
            denominator_at_zero = s.fraction(s.cancel(value))[1].subs(delta, 0)
            require(denominator_at_zero != 0, f"scaled column for {label} has a pole at delta=0")
        scaled.append(divided)
        column_records.append(
            {
                "raw_label": label_json(label),
                "retained_subtraction_terms": terms,
                "scaled_column_sha256": sha256_bytes(
                    json.dumps([[expr_text(v) for v in row] for row in divided.tolist()], sort_keys=True).encode()
                ),
            }
        )

    labels = tangent_labels + selected_shifts
    columns = tangent + scaled
    phases = [s.I if axial_label(label) else one for label in labels]
    size = len(columns)
    require(size == EXPECTED_DIMS[m]["augmented_dim"], "unexpected augmented dimension")
    return {
        "m": m,
        "columns": columns,
        "phases": phases,
        "tangent_dim": len(tangent),
        "tangent_labels": tangent_labels,
        "selected_shift_labels": selected_shifts,
        "column_records": column_records,
    }


def normalize_block_entries(columns: list[s.Matrix], phases: list[s.Expr]) -> tuple[list[list[dict[str, object]]], int]:
    size = len(columns)
    specs: list[list[dict[str, object]]] = []
    max_power = 0
    for i in range(size):
        row = []
        for j in range(size):
            spec = normalize_entry(phased_gram_integrand(columns, i, j, phases), i, j)
            max_power = max(max_power, max((term["k"] for term in spec["terms"]), default=0))
            row.append(spec)
        specs.append(row)
    return specs, max_power


def check_leading_regression(
    specs: list[list[dict[str, object]]],
    tangent_dim: int,
    selected_record: dict[str, object],
) -> str:
    selected_indices = selected_record["indices"]
    schur_zero = schur_complement_at_zero(specs, tangent_dim)
    leading_reference = leading_matrix_from_reference(selected_record["row"], selected_indices)
    difference = (schur_zero - leading_reference).applyfunc(s.cancel)
    require(difference == s.zeros(len(selected_indices)), "scaled leading Schur complement changed")
    return sha256_bytes(json.dumps(matrix_text(leading_reference), sort_keys=True).encode())


def run_manufactured_controls(progress: Progress) -> list[dict[str, object]]:
    cases = []

    def passed(name: str) -> None:
        cases.append({"name": name, "passed": True})

    def spec_expr(spec: dict[str, object]) -> s.Expr:
        total = zero
        for term in spec["terms"]:
            total += s.cancel(term["coefficient"]) * x ** (2 * term["n"]) / (1 + delta * x * x) ** term["k"]
        return s.cancel(total)

    indefinite = [
        [
            {"terms": [{"n": 0, "k": 0, "coefficient": s.Rational(1)}]},
            {"terms": []},
        ],
        [
            {"terms": []},
            {"terms": [{"n": 0, "k": 0, "coefficient": -s.Rational(1)}]},
        ],
    ]
    records, bound = certify_matrix_cell(indefinite, Interval(0, 0), 1)
    require(bound == 0 and records["strict_infinity_bound"] == "0", "indefinite rational fixture failed")
    passed("indefinite_rational_block_passes")

    norm_one = [[{"terms": [{"n": 0, "k": 0, "coefficient": 2 * delta}]}]]
    try:
        certify_matrix_cell(norm_one, Interval(0, 1), 1)
    except EnclosureUndecided:
        passed("norm_one_is_unresolved")
    else:
        raise StructuralFailure("norm-one fixture passed")

    try:
        certify_matrix_cell(
            [[{"terms": [{"n": 0, "k": 0, "coefficient": 2 * delta - 1}]}]],
            Interval(0, 1),
            1,
        )
    except EnclosureUndecided:
        passed("singular_midpoint_is_unresolved")
    else:
        raise StructuralFailure("singular midpoint fixture passed")

    try:
        bad_cells = [{"a_interval": ["0", "1/3"]}, {"a_interval": ["2/3", "1"]}]
        check_gap_free(bad_cells, s.Rational(0), s.Rational(1))
    except StructuralFailure:
        passed("gap_in_cover_fails")
    else:
        raise StructuralFailure("gap fixture did not fail")

    try:
        rational_function_interval(one / (delta - s.Rational(1, 200)), Interval(s.Rational(1, 400), s.Rational(1, 100)))
    except EnclosureUndecided:
        pass
    else:
        raise StructuralFailure("interior scalar pole fixture passed")
    try:
        normalize_entry(one / (1 + delta * x), 0, 0)
    except StructuralFailure:
        pass
    else:
        raise StructuralFailure("unsupported x-denominator fixture passed")
    try:
        normalize_entry(s.I * delta / Sigma, 0, 0)
    except StructuralFailure:
        passed("interior_scalar_pole_rejected")
    else:
        raise StructuralFailure("false rational zero fixture passed")

    interior_singular = [
        [
            {"terms": [{"n": 0, "k": 0, "coefficient": (delta - s.Rational(1, 9)) ** 2}]},
            {"terms": []},
        ],
        [
            {"terms": []},
            {"terms": [{"n": 0, "k": 0, "coefficient": -one}]},
        ],
    ]
    try:
        cover_interval(interior_singular, s.Rational(0), s.Rational(1), max_depth=3, max_cells=16, term_count=1)
    except SearchUnresolved:
        passed("interior_matrix_singularity_rejected")
    else:
        raise StructuralFailure("interior matrix singularity fixture passed")

    lambda0 = s.diag(1, 0, 0)
    x0 = s.diag(0, 1 / d, d)
    lambda_x_spec = normalize_entry(gram_integrand(lambda0, x0), 0, 0)
    require(s.cancel(spec_expr(lambda_x_spec) + one + rho / Sigma) == 0, "finite lambda-X trace-sign anchor changed")
    passed("wrong_dewitt_trace_sign_rejected")

    tangent0, labels0, shifts0, shift_labels0 = fields_for_m(0)
    label_to_tangent = {label: index for index, label in enumerate(labels0)}
    v_axial = tangent0[label_to_tangent[("V_axial", 1)]]
    good_phase = normalize_entry(phased_gram_integrand([lambda0, s.I * x0], 0, 1, [one, s.I]), 0, 1)
    bad_phase = normalize_entry(phased_gram_integrand([lambda0, s.I * x0], 0, 1, [one, -s.I]), 0, 1)
    require(s.cancel(spec_expr(good_phase) - one - rho / Sigma) == 0, "axial phase fixture changed")
    require(s.cancel(spec_expr(bad_phase) + one + rho / Sigma) == 0, "opposite axial phase fixture changed")
    tangent1, labels1, _, _ = fields_for_m(1)
    label_to_tangent1 = {label: index for index, label in enumerate(labels1)}
    v_polar_m1 = tangent1[label_to_tangent1[("V_polar", 1)]]
    v_axial_m1 = tangent1[label_to_tangent1[("V_axial", 1)]]
    vp_va = gram_integrand(v_polar_m1, v_axial_m1)
    va_vp = gram_integrand(v_axial_m1, v_polar_m1)
    require(s.cancel(vp_va + 2 * s.I * rho * x * (Sigma + rho)) == 0, "m=1 polar-axial sign changed")
    require(s.cancel(va_vp - 2 * s.I * rho * x * (Sigma + rho)) == 0, "m=1 axial-polar sign changed")
    m1_lr = normalize_entry(phased_gram_integrand([v_polar_m1, s.I * v_polar_m1], 0, 1, [one, s.I]), 0, 1)
    m1_rl = normalize_entry(phased_gram_integrand([v_polar_m1, s.I * v_polar_m1], 1, 0, [one, s.I]), 1, 0)
    m1_expected = -2 * rho * (Sigma * x * x + rho)
    require(s.cancel(spec_expr(m1_lr) - m1_expected) == 0, "m=1 Hermitian phase anchor changed")
    require(s.cancel(spec_expr(m1_rl) - m1_expected) == 0, "m=1 reverse Hermitian phase anchor changed")
    passed("wrong_xy_phase_rejected")

    v_norm = normalize_entry(gram_integrand(v_axial, v_axial), 0, 0)
    finite_v_norm = sum(
        term["coefficient"] * exact_moment_at_zero(term["n"], term["k"]) for term in v_norm["terms"]
    )
    require(s.cancel(finite_v_norm - 4 * rho**2 / 3) == 0, "finite density anchor changed")
    passed("missing_sigma_density_rejected")

    b1 = shifts0[shift_labels0.index(("b", 1))]
    radial_r, radial_eps = s.symbols("radial_r radial_eps", positive=True)
    radial_rho = radial_r**2 + radial_eps
    radial_sigma = radial_r**2 + radial_eps * x * x
    radial_lambda = radial_sigma / radial_rho
    radial_sub = {radial_eps: delta * radial_r**2}
    radial_vector = x / radial_lambda
    b1_rr = radial_vector * s.diff(radial_lambda, radial_r) + 2 * radial_lambda * s.diff(radial_vector, radial_r)
    b1_rx = radial_lambda * s.diff(radial_vector, x)
    b1_xx = radial_vector * s.diff(radial_sigma / d, radial_r)
    b1_pp = radial_vector * s.diff(radial_rho * d, radial_r)
    require(s.cancel((radial_r * b1_rr).subs(radial_sub) - b1[0, 0]) == 0, "radial rr scaling changed")
    require(s.cancel(b1_rx.subs(radial_sub) - b1[0, 1]) == 0, "radial rA scaling changed")
    require(s.cancel((b1_xx / radial_r).subs(radial_sub) - b1[1, 1]) == 0, "radial xx scaling changed")
    require(s.cancel((b1_pp / radial_r).subs(radial_sub) - b1[2, 2]) == 0, "radial phiphi scaling changed")
    missing_v = (b1 - 2 * tangent0[label_to_tangent[("X", 1)]]).subs(delta, 0)
    require(missing_v != zero3(), "radial tangent-subtraction fixture did not detect V_polar")
    passed("missing_radial_tangent_subtraction_rejected")

    angular = shifts0[shift_labels0.index(("W_polar", 1))]
    angular_actual = zero3()
    angular_actual[0, 0] = d * s.diff(radial_lambda, x)
    angular_actual[1, 1] = (d * s.diff(radial_sigma / d, x) + 2 * radial_sigma * s.diff(d, x) / d) / radial_r**2
    angular_actual[2, 2] = d * s.diff(radial_rho * d, x) / radial_r**2
    angular_delta = angular_actual.applyfunc(lambda value: s.cancel(value.subs(radial_sub)))
    require((angular_delta - angular).applyfunc(s.cancel) == zero3(), "angular W radial scaling changed")
    v_polar = tangent0[label_to_tangent[("V_polar", 1)]]
    require(s.cancel(v_polar[0, 1] - 1 - delta * x * x) == 0, "finite polar V lowering changed")
    require(s.cancel(v_axial[0, 2] + d + delta * d) == 0, "finite axial V lowering changed")
    require(s.cancel(angular[0, 0] - 2 * delta * x * d / rho) == 0, "finite angular gamma derivative changed")
    passed("wrong_gamma_lowering_rejected")

    shift_labels_by_m = {block_m: fields_for_m(block_m)[3] for block_m in EXPECTED_DIMS}
    reference_rows = [
        {
            "L": L,
            "N": N,
            "m": block_m,
            "labels": [label_json(label) for label in shift_labels_by_m[block_m]],
            "nonzero_principal_minor_indices": expected_selected_indices(block_m),
        }
        for block_m in sorted(EXPECTED_DIMS)
    ]
    mutated_rows = [dict(row) for row in reference_rows]
    mutated_rows[0]["nonzero_principal_minor_indices"] = [0, 2, 4, 5]
    try:
        parse_exact_leading(mutated_rows, shift_labels_by_m)
    except StructuralFailure:
        pass
    else:
        raise StructuralFailure("mutated leading-reference column set passed")
    x0 = tangent0[label_to_tangent[("X", 0)]]
    lambda2 = tangent0[label_to_tangent[("lambda", 2)]]
    full_b_lambda = zero3()
    full_b_lambda[0, 0] = s.diff(radial_lambda, radial_r).subs({radial_r: 1, radial_eps: delta})
    full_b_lambda[1, 1] = s.diff(radial_sigma / d, radial_r).subs({radial_r: 1, radial_eps: delta})
    full_b_lambda[2, 2] = s.diff(radial_rho * d, radial_r).subs({radial_r: 1, radial_eps: delta})
    retained_b_lambda = 2 * x0 + 4 * delta * lambda0 / (3 * rho**2) - 4 * delta * lambda2 / (3 * rho**2)
    require(
        (full_b_lambda - retained_b_lambda).applyfunc(s.cancel) == zero3(),
        "finite radial b=lambda kernel direction changed",
    )
    rotation = shifts0[shift_labels0.index(("W_axial", 1))]
    accidental = shifts0[shift_labels0.index(("W_axial", 2))]
    c_axial2 = tangent0[label_to_tangent[("C_axial", 2)]]
    require(rotation.applyfunc(s.cancel) == zero3(), "finite rotation kernel direction changed")
    require((accidental - 2 * rho * c_axial2).applyfunc(s.cancel) == zero3(), "finite accidental kernel direction changed")
    tangent1, labels1, shifts1, shift_labels1 = fields_for_m(1)
    label_to_tangent1 = {label: index for index, label in enumerate(labels1)}
    rotation_m1 = shifts1[shift_labels1.index(("W_axial", 1))]
    wp1_wa2 = 3 * s.I * shifts1[shift_labels1.index(("W_polar", 1))] + shifts1[
        shift_labels1.index(("W_axial", 2))
    ]
    retained_rotation_m1 = (
        2 * s.I * delta * tangent1[label_to_tangent1[("lambda", 2)]] / (3 * rho)
        + s.I * delta * tangent1[label_to_tangent1[("X", 2)]] / 3
        - s.I * delta * tangent1[label_to_tangent1[("C_polar", 2)]] / 3
    )
    retained_wp1_wa2 = rho * (
        -6 * s.I * tangent1[label_to_tangent1[("X", 1)]]
        + 2 * tangent1[label_to_tangent1[("C_axial", 2)]]
    )
    require(
        (rotation_m1 - retained_rotation_m1).applyfunc(s.cancel) == zero3(),
        "finite m=1 rotation kernel direction changed",
    )
    require(
        (wp1_wa2 - retained_wp1_wa2).applyfunc(s.cancel) == zero3(),
        "finite m=1 accidental kernel direction changed",
    )
    passed("kernel_column_replacement_rejected")

    progress.event("moment_controls", "begin", "control")
    moment = moment_cell(0, 0, Interval(s.Rational(1, 20), s.Rational(1, 10)), 1)
    require(moment.lo == 1 and moment.hi == 1, "k=0 moment changed")
    passed("k0_moment_exact")

    nontrivial = moment_cell(1, 2, Interval(s.Rational(1, 20), s.Rational(1, 10)), 4)
    lower_a = s.Rational(1, 10)
    upper_a = s.Rational(1, 20)
    expected_lower = s.Rational(1, 3) - 2 * lower_a**2 / 5 + 3 * lower_a**4 / 7 - 4 * lower_a**6 / 9
    expected_upper = (
        s.Rational(1, 3)
        - 2 * upper_a**2 / 5
        + 3 * upper_a**4 / 7
        - 4 * upper_a**6 / 9
        + 5 * upper_a**8 / 11
    )
    require(nontrivial == Interval(expected_lower, expected_upper), "nontrivial tail fixture did not enclose")
    passed("nontrivial_moment_tail")

    try:
        moment_cell(0, 200, Interval(s.Rational(1, 10), s.Rational(1, 10)), 2)
    except EnclosureUndecided:
        passed("tail_ratio_guard_rejected")
    else:
        raise StructuralFailure("tail ratio fixture passed")
    progress.event("moment_controls", "end", "control", moment_control_count=3)

    huge = s.Rational(-(10**4301 + 123456789), 10**4301 + 987654321)
    encoded = rational_text(huge)
    decoded = parse_rational_text(json.loads(json.dumps({"value": encoded}))["value"])
    require(decoded == huge, "large rational writer/reader roundtrip failed")
    passed("large_rational_writer_reader_roundtrip")

    names = [case["name"] for case in cases]
    require(tuple(names) == CONTROL_NAMES, "manufactured control ordering changed")
    return cases


def runtime_metadata() -> dict[str, str]:
    return {
        "python_version": platform.python_version(),
        "sympy_version": s.__version__,
    }


def proof_flags(passed: bool) -> dict[str, bool]:
    return {
        "delta_divisibility": passed,
        "leading_regression": passed,
        "integrand_normalization": passed,
        "full_interval_cover": passed,
        "strict_neumann_bounds": passed,
        "manufactured_controls": passed,
    }


def scope_flags(passed: bool) -> dict[str, bool]:
    return {
        "fixed_static_oblate_background": True,
        "N3_only": True,
        "fixed_epsilon_shell_only": True,
        "spatial_gram_W_reproved_here": False,
        "depends_on_spatial_gram_regular": True,
        "A_R_regular_on_fixed_shell": passed,
        "common_boundary_domain_established": False,
        "nonlinear_neighborhood_IFT_established": False,
        "final_Dirac_classification_established": False,
        "degrees_of_freedom_count_established": False,
    }


def base_result(
    config: dict[str, object],
    config_digest: str,
    exact_leading_digest: str,
    exact_kernel_digest: str,
    *,
    passed: bool,
    status: str,
    failure_mode: str | None,
) -> dict[str, object]:
    return {
        "method_id": METHOD_ID,
        "status": status,
        "failure_mode": failure_mode,
        "shift_complement_certificate_passed": passed,
        "fixed_epsilon_shell_certificate_passed": passed,
        "N": N,
        "L": L,
        "epsilon": rational_text(EPSILON),
        "r_shell": [rational_text(value) for value in R_SHELL],
        "delta_range": [rational_text(value) for value in DELTA_DOMAIN],
        "a_range": [rational_text(value) for value in A_DOMAIN],
        "nonnegative_m_totals": {"tangent_dim": 28, "selected_rank": 11, "augmented_dim": 39},
        "real_multiplicity_totals": {"tangent_dim": 44, "selected_rank": 18, "augmented_dim": 62},
        "input_sha256": {
            "config": config_digest,
            "exact_leading": exact_leading_digest,
            "exact_kernel": exact_kernel_digest,
        },
        "dependency_sha256": {
            "spatial_gram_W_report": config.get("dependencies", {}).get("spatial_gram_W_report_sha256"),
        },
        "dependency_commits": {
            "spatial_gram_W": config.get("dependencies", {}).get("spatial_gram_W_commit"),
        },
        "physical_rescaling": {
            "delta": "epsilon/r**2",
            "a": "sqrt(delta)",
            "differentiate_at_fixed_epsilon_before_delta_reduction": True,
            "A_actual_relation": "A_actual = r**2 S_s^* A_delta S_s, S_s(b)=1/r, S_s(W)=1",
        },
        "runtime": runtime_metadata(),
        "proof_flags": proof_flags(passed),
        "scope": scope_flags(passed),
    }


def block_output(
    m: int,
    columns: dict[str, object],
    specs: list[list[dict[str, object]]],
    max_denominator_power: int,
    leading_reference_sha256: str,
    kernel: dict[str, int],
    cells: list[dict[str, object]],
) -> dict[str, object]:
    dims = EXPECTED_DIMS[m]
    return {
            "m": m,
            "tangent_dim": dims["tangent_dim"],
            "selected_rank": dims["selected_rank"],
            "augmented_dim": dims["augmented_dim"],
            "retained_labels": [label_json(label) for label in columns["tangent_labels"]],
            "selected_shift_labels": [label_json(label) for label in columns["selected_shift_labels"]],
            "kernel_nullity_from_exact_kernel": kernel,
            "delta_divisibility": {
                "subtract_retained_columns": True,
                "all_selected_columns_divisible_by_delta": True,
                "scale_power_per_column": 1,
                "column_records": columns["column_records"],
            },
            "gram_certificate": {
                "raw_augmented_determinant_relation": "det([[W,H],[H*,F]]) = det(W) det(-2 A_R)",
                "tested_basis_relation": "selected columns are (D_R - T C_R)/delta",
                "tested_to_raw_determinant_factor": f"delta^(-{2 * dims['selected_rank']})",
                "k_m": dims["selected_rank"],
                "explicit_W_inverse_used": False,
                "unit_radius_congruence_recorded": True,
                "axis_phase_congruence_recorded": True,
                "leading_control_compares": "projected Schur complement in the scaled tested basis",
                "leading_reference_sha256": leading_reference_sha256,
            },
            "complex_certification": {
                "complex_matrix_dimension": dims["augmented_dim"],
                "certification_matrix": "real_after_axial_phase",
                "realification_used": False,
                "certified_row_count": dims["augmented_dim"],
                "imaginary_parts_zero": True,
                "determinant_semantics": "unchanged by real phase congruence",
            },
            "entry_specs": {
                "entry_count": dims["augmented_dim"] ** 2,
                "max_denominator_power": max_denominator_power,
                "all_x_denominators_scalarized": True,
            },
            "cover": {
                "a_domain": [rational_text(A_DOMAIN[0]), rational_text(A_DOMAIN[1])],
                "covered": True,
                "gap_free": True,
                "cells": cells,
            },
        }


def certify(config: dict[str, object], config_digest: str, progress: Progress) -> dict[str, object]:
    max_depth = int(config.get("max_bisection_depth", 16))
    max_cells = int(config.get("max_cells_per_block", 256))
    term_count = int(config.get("max_moment_terms", 24))

    exact_leading_path = Path(config["inputs"]["exact_leading"]["path"])
    exact_kernel_path = Path(config["inputs"]["exact_kernel"]["path"])
    exact_leading, exact_leading_digest = read_pinned_json(exact_leading_path)
    exact_kernel, exact_kernel_digest = read_pinned_json(exact_kernel_path)
    require(exact_leading_digest == config["inputs"]["exact_leading"]["sha256"], "exact-leading digest mismatch")
    require(exact_kernel_digest == config["inputs"]["exact_kernel"]["sha256"], "exact-kernel digest mismatch")
    progress.event("input_verification", "end", "input", pinned_input_count=2, dependency_count=1)

    progress.event("block_catalog", "begin", "block")
    labels_by_m = {m: fields_for_m(m)[3] for m in EXPECTED_DIMS}
    selected = parse_exact_leading(exact_leading, labels_by_m)
    kernel = parse_exact_kernel(exact_kernel)
    progress.event(
        "block_catalog",
        "end",
        "block",
        block_count=3,
        total_nonnegative_m_tangent_dim=28,
        total_nonnegative_m_selected_rank=11,
        total_nonnegative_m_augmented_dim=39,
        total_real_multiplicity_tangent_dim=44,
        total_real_multiplicity_selected_rank=18,
        total_real_multiplicity_augmented_dim=62,
    )

    progress.event("radial_scaling_and_columns", "begin", "block")
    columns_by_m = {m: construct_block_columns(m, selected[m]["indices"]) for m in sorted(EXPECTED_DIMS)}
    progress.event("radial_scaling_and_columns", "end", "block", delta_scaled_column_count=11)

    progress.event("integrand_normalization", "begin", "entry")
    specs_by_m = {}
    max_power_by_m = {}
    for m, columns in columns_by_m.items():
        specs, max_power = normalize_block_entries(columns["columns"], columns["phases"])
        specs_by_m[m] = specs
        max_power_by_m[m] = max_power
    progress.event(
        "integrand_normalization",
        "end",
        "entry",
        normalized_entry_count=sum(EXPECTED_DIMS[m]["augmented_dim"] ** 2 for m in EXPECTED_DIMS),
        max_denominator_power=max(max_power_by_m.values()),
    )

    progress.event("congruence_and_leading_controls", "begin", "control")
    leading_sha_by_m = {}
    for m, columns in columns_by_m.items():
        leading_sha_by_m[m] = check_leading_regression(specs_by_m[m], columns["tangent_dim"], selected[m])
    progress.event(
        "congruence_and_leading_controls",
        "end",
        "control",
        leading_block_count=3,
        kernel_block_count=3,
    )

    blocks: dict[str, object] = {}
    total_cells = 0
    progress.event("interval_cover", "begin", "cell")
    try:
        for m in sorted(EXPECTED_DIMS):
            cells = cover_interval(
                specs_by_m[m],
                A_DOMAIN[0],
                A_DOMAIN[1],
                max_depth=max_depth,
                max_cells=max_cells,
                term_count=term_count,
            )
            total_cells += len(cells)
            blocks[f"m{m}"] = block_output(
                m,
                columns_by_m[m],
                specs_by_m[m],
                max_power_by_m[m],
                leading_sha_by_m[m],
                kernel[m],
                cells,
            )
    except SearchUnresolved as error:
        result = base_result(
            config,
            config_digest,
            exact_leading_digest,
            exact_kernel_digest,
            passed=False,
            status="unresolved",
            failure_mode=error.reason,
        )
        result["interval_summary"] = {
            "covered_cell_count": total_cells,
            "max_denominator_power": max(max_power_by_m.values()),
            "moment_term_count": term_count,
        }
        result["blocks"] = blocks
        result["manufactured_controls"] = {"case_count": 0, "cases": []}
        return result
    progress.event("interval_cover", "end", "cell", covered_cell_count=total_cells)

    progress.event("manufactured_controls", "begin", "control")
    controls = run_manufactured_controls(progress)
    progress.event("manufactured_controls", "end", "control", manufactured_case_count=len(controls))

    result = base_result(
        config,
        config_digest,
        exact_leading_digest,
        exact_kernel_digest,
        passed=True,
        status="passed",
        failure_mode=None,
    )
    result.update(
        {
            "interval_summary": {
                "covered_cell_count": total_cells,
                "max_denominator_power": max(max_power_by_m.values()),
                "moment_term_count": term_count,
            },
            "blocks": blocks,
            "manufactured_controls": {
                "case_count": len(controls),
                "cases": controls,
            },
        }
    )
    return result


def load_config(path: Path) -> tuple[dict[str, object], str]:
    data = path.read_bytes()
    config = json.loads(data)
    require(isinstance(config, dict), "config must be a JSON object")
    return config, sha256_bytes(data)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    progress = Progress()
    try:
        progress.event("input_verification", "begin", "input")
        config, config_digest = load_config(Path(args.config))
        result = certify(config, config_digest, progress)

        progress.event("final_export", "begin", "file")
        output_sha256 = atomic_write_json(Path(args.output), result)
        progress.event("final_export", "end", "file", output_sha256=output_sha256)
    except Exception as error:
        print(f"ERROR: {type(error).__name__}: {error}", file=sys.stderr, flush=True)
        raise


if __name__ == "__main__":
    main()
