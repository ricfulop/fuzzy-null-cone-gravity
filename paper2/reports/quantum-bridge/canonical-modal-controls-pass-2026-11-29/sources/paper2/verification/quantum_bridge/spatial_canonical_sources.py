"""Bounded exact preparation for independent spatial canonical pairings.

prepare_spatial_canonical(local, basis, *, budget, caps, progress=None)
returns a deeply immutable mapping; catalog_to_json supplies serialization.
No constructor, polynomial preparation, integral or field call runs at import.
Inputs are supplied oracle.local data and ten raw tensor polynomials ordered
E0..E4,B0..B4. Polynomial coefficients must be int/Fraction, never floats or
strings. Q, S and each basis tensor multiply exp(-r^2/2); S is already the
physical dual-Gram momentum field. Mixed parity Q/S is permitted. Basis
parity blocks and exact span are checked, without rebuilding the basis.

The catalog contains the full Gram Gbar=G/pi^(3/2), general exact LDL^T
factorization and inverse, ten b1(Q,e_alpha) vectors with beta=1, and ten
raw integrands -tr([Q,e_alpha][Q,S])/12 with beta=2. b1 uses the supplied
first metric/inverse/connection and is compared to a separate flat-TT
formula. The single supplied geometry is anchored through first order.

raw_integrals_beta2 multiplies (pi/2)^(3/2)=pi^(3/2)/(2 sqrt(2)).
raw_integrals_U4 multiplies U4=pi^(3/2)/sqrt(2), and is half that factor.
These are exact Gaussian polynomial integrals only. g_York, total g,
kappa=G^-1 g, E_c and the Gram-square energy remain unavailable, not zero.
No Green solver, HEAT field, Fourier compiler or production canonical target
is imported or used. The integration caller must supply the missing pairings.

caps must provide all five keys in HARD_LIMITS with positive integer values.
Exact-work units are reserved coefficient/scatter operations, not CPU FLOPs;
some reservations are conservative upper bounds and remain charged after a
failed operation. Storage counts cumulative polynomial slot insertions,
moment-cache entries and dense rational cells, not metadata bytes or RSS.
Shared WorkBudget exact_products/stored_values are charged before the work
or insertion. No claim of runtime, retained-byte or cap sufficiency is made.
"""

from collections.abc import Mapping
from fractions import Fraction as F
from types import MappingProxyType
import traceback


LABELS = tuple("E"+str(i) for i in range(5))+tuple("B"+str(i) for i in range(5))
HARD_LIMITS = MappingProxyType({
    "max_exact_operations": 500_000_000,
    "max_stored_terms": 10_000_000,
    "max_terms_per_poly": 100_000,
    "max_degree": 64,
    "max_coefficient_bits": 16384,
})


class SpatialCanonicalLimitError(RuntimeError):
    """A declared local/shared resource bound rejected further preparation."""
    bounded_resource_failure = True

    def __init__(self, resource, required, available):
        self.resource, self.required, self.available = resource, required, available
        super().__init__(f"Spatial canonical {resource}: requires {required}, available {available}")


def _immutable(value):
    # Every proxy produced here owns an exact polynomial of Fraction values.
    # Reuse already frozen dense/tensor tuples rather than allocating another
    # uncharged copy of their rational cells at the final catalog boundary.
    if value is None or type(value) in (str, bool, int) or isinstance(value, (F, MappingProxyType)):
        return True
    return isinstance(value, tuple) and all(_immutable(item) for item in value)


def _freeze(value):
    if _immutable(value):
        return value
    if isinstance(value, Mapping):
        return MappingProxyType({key: _freeze(item) for key, item in value.items()})
    if isinstance(value, (tuple, list)):
        return tuple(_freeze(item) for item in value)
    return value


def catalog_to_json(value):
    """Lossless exact-data serialization; no polynomial/integral evaluation."""
    if isinstance(value, F):
        try:
            return str(value)
        except ValueError:
            return {"fraction_hex": [hex(value.numerator), hex(value.denominator)]}
    if isinstance(value, Mapping):
        if all(isinstance(key, str) for key in value):
            return {key: catalog_to_json(item) for key, item in value.items()}
        return [{"key": catalog_to_json(key), "value": catalog_to_json(item)}
                for key, item in value.items()]
    if isinstance(value, (tuple, list)):
        return [catalog_to_json(item) for item in value]
    if value is None or type(value) in (str, bool, int):
        return value
    raise TypeError("Unsupported exact catalog metadata: "+type(value).__name__)


class _Work:
    def __init__(self, budget, caps):
        if not isinstance(caps, Mapping) or set(caps) != set(HARD_LIMITS):
            raise ValueError("caps must contain exactly the five declared resource keys")
        for key, maximum in HARD_LIMITS.items():
            if type(caps[key]) is not int or not 1 <= caps[key] <= maximum:
                raise ValueError(key+" must be a positive integer <= "+str(maximum))
        for method in ("remaining", "charge", "snapshot"):
            if not callable(getattr(budget, method, None)):
                raise TypeError("budget must expose the public WorkBudget contract")
        for name in ("exact_products", "stored_values"):
            remaining = budget.remaining(name)
            if type(remaining) is not int or remaining < 0:
                raise ValueError("invalid shared remaining budget for "+name)
        self.budget, self.caps = budget, dict(caps)
        self.operations = self.storage = self.peak_terms = self.maximum_degree = 0
        self.maximum_bits = self.pair_reservations = self.scatter_reservations = 0
        self.moments = {}

    def ops(self, count, *, pairs=0, scatters=0):
        available = min(self.caps["max_exact_operations"]-self.operations,
                        self.budget.remaining("exact_products"))
        if count > available:
            raise SpatialCanonicalLimitError("exact_operations", count, available)
        self.budget.charge("exact_products", count)
        self.operations += count
        self.pair_reservations += pairs
        self.scatter_reservations += scatters

    def store(self, count):
        available = min(self.caps["max_stored_terms"]-self.storage,
                        self.budget.remaining("stored_values"))
        if count > available:
            raise SpatialCanonicalLimitError("stored_terms", count, available)
        self.budget.charge("stored_values", count)
        self.storage += count

    def coefficient(self, value):
        if type(value) is not int and not isinstance(value, F):
            raise TypeError("polynomial and matrix coefficients must be int or Fraction")
        value = F(value)
        bits = max(abs(value.numerator).bit_length(), value.denominator.bit_length())
        if bits > self.caps["max_coefficient_bits"]:
            raise SpatialCanonicalLimitError("coefficient_bits", bits, self.caps["max_coefficient_bits"])
        self.maximum_bits = max(self.maximum_bits, bits)
        return value

    def degree(self, degree):
        if degree > self.caps["max_degree"]:
            raise SpatialCanonicalLimitError("degree", degree, self.caps["max_degree"])
        self.maximum_degree = max(self.maximum_degree, degree)

    def put(self, out, powers, value):
        self.degree(sum(powers))
        value = self.coefficient(out.get(powers, F(0))+value)
        if value:
            if powers not in out:
                if len(out) >= self.caps["max_terms_per_poly"]:
                    raise SpatialCanonicalLimitError("terms_per_poly", len(out)+1, self.caps["max_terms_per_poly"])
                self.store(1)
            out[powers] = value
            self.peak_terms = max(self.peak_terms, len(out))
        else:
            out.pop(powers, None)

    def poly(self, value, label):
        if not isinstance(value, Mapping):
            raise TypeError(label+" must be a sparse polynomial mapping")
        if len(value) > self.caps["max_terms_per_poly"]:
            raise SpatialCanonicalLimitError("input_terms_per_poly", len(value), self.caps["max_terms_per_poly"])
        self.ops(2*len(value), scatters=len(value))
        out = {}
        for powers, coefficient in value.items():
            if not isinstance(powers, tuple) or len(powers) != 3 or any(type(p) is not int or p < 0 for p in powers):
                raise ValueError(label+" powers must be triples of nonnegative integers")
            self.put(out, powers, self.coefficient(coefficient))
        return MappingProxyType(out)

    def add(self, left, right, factor=F(1)):
        factor = self.coefficient(factor)
        self.ops(len(left)+2*len(right), scatters=len(left)+len(right))
        out = {}
        for powers, value in left.items():
            self.put(out, powers, value)
        for powers, value in right.items():
            self.put(out, powers, self.coefficient(factor*value))
        return MappingProxyType(out)

    def scale(self, poly, factor):
        return self.add({}, poly, factor)

    def total(self, polynomials):
        out = MappingProxyType({})
        for poly in polynomials:
            out = self.add(out, poly)
        return out

    def multiply(self, left, right):
        if left and right:
            self.degree(max(map(sum, left))+max(map(sum, right)))
        pairs = len(left)*len(right)
        self.ops(2*pairs, pairs=pairs, scatters=pairs)
        out = {}
        for p, a in left.items():
            for q, b in right.items():
                powers = tuple(p[i]+q[i] for i in range(3))
                self.put(out, powers, self.coefficient(a*b))
        return MappingProxyType(out)

    def pg(self, poly, axis, rate):
        # rate=2*beta: derivative of P exp(-rate*r^2/2).
        if poly and rate:
            self.degree(max(map(sum, poly))+1)
        self.ops(4*len(poly), scatters=2*len(poly))
        out = {}
        for powers, value in poly.items():
            if powers[axis]:
                lowered = list(powers)
                lowered[axis] -= 1
                self.put(out, tuple(lowered), self.coefficient(powers[axis]*value))
            if rate:
                raised = list(powers)
                raised[axis] += 1
                self.put(out, tuple(raised), self.coefficient(-rate*value))
        return MappingProxyType(out)

    def moment(self, powers, beta):
        """Integral divided by (pi/beta)^(3/2), beta=1 or2."""
        self.degree(sum(powers))
        key = powers, beta
        if key not in self.moments:
            self.ops(2*(sum(powers)//2)+3)
            value = F(0) if any(p % 2 for p in powers) else F(1)
            if value:
                for p in powers:
                    for j in range(1, p//2+1):
                        value = self.coefficient(self.coefficient(value*(2*j-1))/(2*beta))
            self.store(1)
            self.moments[key] = value
        return self.moments[key]

    def integral(self, poly, beta):
        self.ops(2*len(poly))
        result = F(0)
        for powers, coefficient in poly.items():
            term = self.coefficient(coefficient*self.moment(powers, beta))
            result = self.coefficient(result+term)
        return result

    def pair_integral(self, left, right, beta):
        if left and right:
            self.degree(max(map(sum, left))+max(map(sum, right)))
        pairs = len(left)*len(right)
        self.ops(3*pairs, pairs=pairs)
        result = F(0)
        for p, a in left.items():
            for q, b in right.items():
                moment = self.moment(tuple(p[i]+q[i] for i in range(3)), beta)
                term = self.coefficient(self.coefficient(a*b)*moment)
                result = self.coefficient(result+term)
        return result

    def snapshot(self):
        return {"exact_operations_reserved": self.operations, "stored_terms_cumulative": self.storage,
            "polynomial_pair_reservations": self.pair_reservations,
            "polynomial_scatter_reservations": self.scatter_reservations,
            "maximum_terms_per_poly": self.peak_terms, "maximum_degree": self.maximum_degree,
            "maximum_coefficient_bits": self.maximum_bits, "moment_cache_entries": len(self.moments),
            "caps": dict(self.caps), "shared": self.budget.snapshot(),
            "counts_are_reserved_not_exact_completed_operations": True,
            "storage_excludes_metadata_containers_and_bytes": True,
            "green_solves": 0, "field_evaluations": 0, "numerical_quadratures": 0,
            "geometry_rebuilds": 0, "production_targets_used": False}


def _tensor(work, tensor, name):
    if not isinstance(tensor, (tuple, list)) or len(tensor) != 3 or any(
            not isinstance(row, (tuple, list)) or len(row) != 3 for row in tensor):
        raise ValueError(name+" must be a 3-by-3 polynomial tensor")
    return tuple(tuple(work.poly(poly, name) for poly in row) for row in tensor)


def _matrix_product(work, a, b):
    return tuple(tuple(work.total(work.multiply(a[i][k], b[k][j]) for k in range(3))
                       for j in range(3)) for i in range(3))


def _matrix_sum(work, a, b, factor=F(1)):
    return tuple(tuple(work.add(a[i][j], b[i][j], factor) for j in range(3)) for i in range(3))


def _matrix_scale(work, a, factor):
    return tuple(tuple(work.scale(poly, factor) for poly in row) for row in a)


def _commutator(work, a, b):
    return _matrix_sum(work, _matrix_product(work, a, b), _matrix_product(work, b, a), -1)


def _tensor_inner(work, a, b):
    work.ops(9)
    value = F(0)
    for i in range(3):
        for j in range(3):
            value = work.coefficient(value+work.pair_integral(a[i][j], b[i][j], 1))
    return value


def _tt(work, tensor, name, check):
    check(name+" symmetric", all(tensor[i][j] == tensor[j][i] for i in range(3) for j in range(3)))
    check(name+" traceless", not work.total(tensor[i][i] for i in range(3)))
    derivatives = tuple(tuple(tuple(work.pg(tensor[i][j], a, 1) for j in range(3))
                               for i in range(3)) for a in range(3))
    for i in range(3):
        check(name+" transverse "+str(i), not work.total(derivatives[j][i][j] for j in range(3)))
    return derivatives


def _direct_b1(work, q, e, de, inverse1, gamma1):
    e1 = _matrix_scale(work, _matrix_sum(work, _matrix_product(work, q, e),
                                       _matrix_product(work, e, q)), F(1, 2))
    values = []
    for i in range(3):
        divergence = work.total(work.pg(e1[i][j], j, 2) for j in range(3))
        inverse = work.total(work.multiply(inverse1[j][a], de[a][i][j])
                             for j in range(3) for a in range(3))
        connection1 = work.total(work.multiply(gamma1[k][j][i], e[k][j])
                                 for j in range(3) for k in range(3))
        connection2 = work.total(work.multiply(gamma1[k][j][j], e[i][k])
                                 for j in range(3) for k in range(3))
        values.append(work.add(work.add(work.add(divergence, inverse), connection1, -1), connection2, -1))
    return tuple(values), e1


def _compact_b1(work, q, e, dq, de):
    # Separate contraction of the flat-TT identity; no Gamma or E1 input.
    values = []
    for i in range(3):
        terms = []
        for l in range(3):
            for j in range(3):
                first = work.multiply(e[l][j], dq[l][j][i])
                second = work.multiply(e[j][l], dq[i][j][l])
                third = work.multiply(q[j][l], de[l][i][j])
                terms.append(work.add(work.add(first, second, -1), third, -1))
        values.append(work.scale(work.total(terms), F(1, 2)))
    return tuple(values)


def _ldl(work, gram):
    n = len(gram)
    work.store(n*n+n)
    lower = [[F(int(i == j)) for j in range(n)] for i in range(n)]
    diagonal = []
    for i in range(n):
        work.ops(3*i+1)
        total = F(0)
        for k in range(i):
            term = work.coefficient(work.coefficient(lower[i][k]*lower[i][k])*diagonal[k])
            total = work.coefficient(total+term)
        pivot = work.coefficient(gram[i][i]-total)
        if pivot <= 0:
            raise ValueError("The full supplied basis Gram matrix is not positive definite")
        diagonal.append(pivot)
        for j in range(i+1, n):
            work.ops(3*i+2)
            total = F(0)
            for k in range(i):
                term = work.coefficient(work.coefficient(lower[j][k]*lower[i][k])*diagonal[k])
                total = work.coefficient(total+term)
            lower[j][i] = work.coefficient(work.coefficient(gram[j][i]-total)/pivot)
    work.store(n*n+n)  # Immutable dense copies; polynomial proxies do not copy.
    return tuple(map(tuple, lower)), tuple(diagonal)


def _solve(work, lower, diagonal, rhs):
    n = len(diagonal)
    work.store(4*n)  # y,z,x and the immutable returned x copy.
    y, z, x = [], [], [F(0)]*n
    for i in range(n):
        work.ops(2*i+2)
        value = rhs[i]
        for j in range(i):
            value = work.coefficient(value-work.coefficient(lower[i][j]*y[j]))
        y.append(value)
        z.append(work.coefficient(value/diagonal[i]))
    for i in reversed(range(n)):
        work.ops(2*(n-i-1)+1)
        value = z[i]
        for j in range(i+1, n):
            value = work.coefficient(value-work.coefficient(lower[j][i]*x[j]))
        x[i] = value
    return tuple(x)


def _poly_stats(poly):
    return {"terms": len(poly), "cartesian_degree": max(map(sum, poly), default=0),
            "exact_zero": not poly,
            "orbital_ell_upper_from_degree": max(map(sum, poly), default=0),
            "actual_Fischer_support_not_computed": True}


def prepare_spatial_canonical(local, basis, *, budget, caps, progress=None):
    """Compile exact spatial inputs only; missing integrations stay unavailable.

    local must supply q,s and geometry metric/inverse/Gamma/E/b through one,
    with integer Gaussian rates n=2*beta. Inputs are copied and validated.
    Returned immutable keys include gram_bar, gram_bar_inverse, gram_ldl,
    coordinates, b1, b1_qs, raw_integrands, raw_integrals_beta2,
    raw_integrals_U4, normalization, records, work and unavailable.
    Labels identify supplied positions; no within-parity basis reordering,
    diagonalization or oscillator normalization is performed.
    """
    work, phase, checks, completed = None, "validation", [], []
    if progress is not None and not callable(progress):
        raise TypeError("progress must be callable")

    def emit(stage, **payload):
        if progress is not None:
            progress({"stage": stage, **catalog_to_json(payload)})

    def check(name, passed, **details):
        row = {"name": name, "passed": bool(passed), "acceptance_required": True, **details}
        checks.append(row)
        if not passed:
            try:
                emit("spatial_canonical_failed_check", row=row)
            except Exception:
                pass
            raise ValueError("Spatial canonical structural check failed: "+name)

    try:
        work = _Work(budget, caps)
        if not isinstance(local, Mapping) or not isinstance(local.get("geometry"), Mapping):
            raise TypeError("local must be the supplied q/s/geometry mapping")
        if not isinstance(basis, (tuple, list)) or len(basis) != 10:
            raise ValueError("basis must supply exactly ten ordered raw tensor polynomials")
        q, s = _tensor(work, local["q"], "Q"), _tensor(work, local["s"], "S")
        tensors = tuple(_tensor(work, value, LABELS[i]) for i, value in enumerate(basis))
        dq, ds = _tt(work, q, "Q", check), _tt(work, s, "S", check)
        derivatives = []
        for i, tensor in enumerate(tensors):
            derivatives.append(_tt(work, tensor, LABELS[i], check))
            check(LABELS[i]+" parity block", all(sum(p) % 2 == int(i >= 5)
                  for row in tensor for poly in row for p in poly))
        geometry = local["geometry"]
        g0 = _tensor(work, geometry["metric"][0], "metric0")
        g1 = _tensor(work, geometry["metric"][1], "metric1")
        inv0 = _tensor(work, geometry["inverse"][0], "inverse0")
        inv1 = _tensor(work, geometry["inverse"][1], "inverse1")
        gamma_data = geometry["gamma"][1]
        if not isinstance(gamma_data, (tuple, list)) or len(gamma_data) != 3:
            raise ValueError("Gamma1 must have upper/lower/lower polynomial indices")
        gamma = tuple(_tensor(work, row, "Gamma1") for row in gamma_data)
        check("geometry Q identity", _tensor(work, geometry["q"], "geometry.q") == q)
        check("geometry E0 identity", _tensor(work, geometry["E"][0], "E0") == s)
        check("metric1 equals Q", g1 == q)
        check("inverse1 equals minus Q", inv1 == _matrix_scale(work, q, -1))
        for i in range(3):
            for j in range(3):
                eye = {(0, 0, 0): F(1)} if i == j else {}
                check("zeroth metric/inverse "+str((i, j)), g0[i][j] == eye and inv0[i][j] == eye)
        rates = geometry["gaussian_rates"]
        for family, entries in (("metric", ((0, 0), (1, 1))), ("inverse", ((0, 0), (1, 1))),
                                ("gamma", ((1, 1),)), ("E", ((0, 1), (1, 2))), ("b", ((1, 2),))):
            for n, expected in entries:
                value = rates[family][n]
                check("Gaussian rate "+family+str(n), (type(value) is int or isinstance(value, F)) and value == expected)
        for k in range(3):
            for i in range(3):
                for j in range(3):
                    expected = work.scale(work.add(work.add(dq[i][j][k], dq[j][i][k]), dq[k][i][j], -1), F(1, 2))
                    check("Gamma1 metric anchor "+str((k, i, j)), gamma[k][i][j] == expected)
        for i in range(3):
            check("Gamma1 trace "+str(i), not work.total(gamma[k][i][k] for k in range(3)))
        b_qs, e1_qs = _direct_b1(work, g1, s, ds, inv1, gamma)
        compact_qs = _compact_b1(work, q, s, dq, ds)
        check("supplied E1 identity", _tensor(work, geometry["E"][1], "E1") == e1_qs)
        supplied_b = geometry["b"][1]
        if not isinstance(supplied_b, (tuple, list)) or len(supplied_b) != 3:
            raise ValueError("supplied b1(Q,S) must contain three polynomials")
        supplied_b = tuple(work.poly(poly, "supplied b1(Q,S)") for poly in supplied_b)
        check("supplied b1(Q,S) direct/compact identity", supplied_b == b_qs == compact_qs)
        emit("spatial_canonical_geometry_checked", checks=checks, work=work.snapshot())

        phase = "full_Gram_and_factorization"
        work.store(100)
        gram = [[F(0)]*10 for _ in range(10)]
        for i in range(10):
            for j in range(i+1):
                gram[i][j] = gram[j][i] = _tensor_inner(work, tensors[i], tensors[j])
        lower, diagonal = _ldl(work, gram)
        check("general Gram SPD", all(value > 0 for value in diagonal))
        for i in range(10):
            for j in range(10):
                work.ops(3*(min(i, j)+1))
                value = F(0)
                for k in range(min(i, j)+1):
                    term = work.coefficient(work.coefficient(lower[i][k]*diagonal[k])*lower[j][k])
                    value = work.coefficient(value+term)
                check("LDL reconstruction "+str((i, j)), value == gram[i][j])
        inverse_columns = []
        for j in range(10):
            work.store(10)
            inverse_columns.append(_solve(work, lower, diagonal, tuple(F(int(i == j)) for i in range(10))))
        work.store(100)
        gram_inverse = tuple(tuple(inverse_columns[j][i] for j in range(10)) for i in range(10))
        for i in range(10):
            for j in range(10):
                work.ops(20)
                value = F(0)
                for k in range(10):
                    value = work.coefficient(value+work.coefficient(gram[i][k]*gram_inverse[k][j]))
                check("general Gram inverse "+str((i, j)), value == int(i == j))
        coordinates = {}
        for name, target in (("q", q), ("s", s)):
            work.store(10)
            rhs = tuple(_tensor_inner(work, mode, target) for mode in tensors)
            coords = _solve(work, lower, diagonal, rhs)
            reconstruction = tuple(tuple(work.total(work.scale(tensors[a][i][j], coords[a])
                for a in range(10)) for j in range(3)) for i in range(3))
            check(name+" exact supplied-basis span", reconstruction == target)
            coordinates[name] = coords
        emit("spatial_canonical_Gram_prepared", gram_bar=gram, lower=lower, diagonal=diagonal,
             gram_bar_inverse=gram_inverse, coordinates=coordinates, work=work.snapshot())

        phase = "ten_exact_canonical_sources"
        comm_qs = _commutator(work, q, s)
        vectors, raws, integrals, integrals_U4 = [], [], [], []
        for a, e in enumerate(tensors):
            direct, _ = _direct_b1(work, g1, e, derivatives[a], inv1, gamma)
            compact = _compact_b1(work, q, e, dq, derivatives[a])
            for i in range(3):
                check(LABELS[a]+" direct/compact b1 component "+str(i), direct[i] == compact[i])
            comm_qe = _commutator(work, q, e)
            raw = work.scale(work.total(work.multiply(comm_qe[i][j], comm_qs[j][i])
                                       for i in range(3) for j in range(3)), F(-1, 12))
            factor = work.integral(raw, 2)
            work.ops(1)
            factor_U4 = work.coefficient(factor/2)
            work.store(2)
            vectors.append(direct)
            raws.append(raw)
            integrals.append(factor)
            integrals_U4.append(factor_U4)
            component = {"label": LABELS[a], "index": a,
                "b1": tuple(_poly_stats(poly) for poly in direct), "raw_integrand": _poly_stats(raw),
                "b1_preprojection_degree_bound": max((sum(p) for row in q for poly in row for p in poly), default=0)
                    +max((sum(p) for row in e for poly in row for p in poly), default=0)+1,
                "raw_integral_beta2": factor, "raw_integral_U4": factor_U4,
                "direct_compact_equal": True, "all_three_vector_components_retained": True}
            completed.append(component)
            emit("spatial_canonical_source_prepared", source=component, completed=a+1, total=10, work=work.snapshot())
        phase = "complete"
        unavailable = {name: {"available": False, "value": None,
            "reason": "requires independent spatial pairings with computed W1 and subsequent assembly"}
            for name in ("g_York", "g_total", "kappa", "Ec", "gram_square_energy")}
        records = {"passed": True, "checks": checks, "components": completed,
            "basis_order": LABELS, "basis_within_parity_order_is_supplied": True,
            "full_Gram_used": True, "diagonal_Gram_assumed": False,
            "geometry_source": "supplied oracle.local; first-order anchors only, no geometry rebuild",
            "angular_scope": "Cartesian polynomials retained completely; degree bounds are not measured Fischer support",
            "scope": "exact canonical source preparation only; no Green solve, g_York, Ec or H6 evaluation",
            "raw_integral_is_exact_Gaussian_polynomial_moment": True,
            "full_functional_validation": False, "physical_error_certified": False}
        work.store(100)  # Immutable full Gram copy.
        catalog = {"passed": True, "labels": LABELS, "basis": tensors, "q": q, "s": s,
            "gram_bar": tuple(map(tuple, gram)), "gram_bar_inverse": gram_inverse,
            "gram_ldl": {"lower": lower, "diagonal": diagonal,
                "equation": "Gbar=L diag(D) L^T; unit diagonal L; no pivoting needed for SPD",
                "solve_units": "physical kappa=Gbar_inverse*g_physical/pi^(3/2); no g supplied here"},
            "coordinates": coordinates, "b1": tuple(vectors), "b1_qs": b_qs,
            "raw_integrands": tuple(raws), "raw_integrals_beta2": tuple(integrals),
            "raw_integrals_U4": tuple(integrals_U4),
            "gaussian_betas": {"basis": F(1, 2), "q": F(1, 2), "s": F(1, 2),
                               "b1": F(1), "b1_qs": F(1), "raw_integrands": F(2)},
            "normalization": {"gram_bar": "G/pi^(3/2)",
                "raw_integrals_beta2": "multiply by pi^(3/2)/(2*sqrt(2))",
                "raw_integrals_U4": "multiply by U4=pi^(3/2)/sqrt(2); U4 names a unit, not scalar u4",
                "raw_integrands": "already include -1/12; trace is sum_ij comm_Qe[i,j]*comm_QS[j,i]",
                "g_York": "2*integral b1(Q,e_alpha) dot computed_W1 d^3x; unavailable",
                "Ec": "physical plus-sign tensor sum kappa_alpha*e_alpha; momentum correction subtracts Ec"},
            "provenance": {"input_kind": "supplied exact oracle.local and raw ordered basis",
                "exact_input_tensors_retained": True, "basis_reconstructed": False,
                "geometry_anchored_through_order": 1, "production_targets_used": False},
            "unavailable": unavailable, "records": records, "work": work.snapshot()}
        frozen = _freeze(catalog)
        emit("spatial_canonical_sources_completed", records=records, work=catalog["work"], unavailable=unavailable)
        return frozen
    except Exception as exc:
        failure = {"phase": phase, "exception": type(exc).__name__, "message": str(exc),
            "traceback": traceback.format_exc(), "checks": checks, "completed_sources": completed,
            "work": None if work is None else work.snapshot(),
            "bounded_resource_failure": bool(getattr(exc, "bounded_resource_failure", False)),
            "partial_catalog_returned": False}
        if isinstance(exc, SpatialCanonicalLimitError):
            failure["resource"] = {"name": exc.resource, "required": exc.required, "available": exc.available}
        try:
            emit("spatial_canonical_sources_failure", failure_result=failure)
        except Exception:
            pass  # Preserve the original rejection if a checkpoint also fails.
        raise
