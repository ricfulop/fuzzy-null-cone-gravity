"""Exact angular/radial source algebra and independent first-origin anchors.

All harmonics are the unnormalized real H_lm of solid_harmonic_reference.
LinearField terms are c H_lm(x) exp(-beta*s) s^k G_p^(j)(s), s=x.x.
p=None means the constant 1; other p=(name,l,m) labels a first-inverse
regular radial function. Products containing two nonconstant primitives
are rejected: this module is for F3/r, which are linear in first responses.

Radial arrays are never expanded into high-degree Cartesian polynomials.
Only finite angular H products/derivative channels use Fischer projection.
All coefficients remain Fraction until an explicit checked conversion.
Scientific work occurs only in requested constructors/functions, never import.
No production Green, Fourier, pairing, or reduced-source module is imported.
"""

from collections.abc import Mapping
from fractions import Fraction as F
from math import comb, factorial, isfinite, nextafter, inf
from types import MappingProxyType

from solid_harmonic_reference import fischer_project, solid_harmonic


def rational(value, name="coefficient"):
    if isinstance(value, bool) or not isinstance(value, (int, F)):
        raise TypeError(name+" must be an exact rational")
    return F(value)


def binary_rational(value):
    if isinstance(value, bool):
        raise TypeError("computed coefficient must be real")
    value = float(value)
    if not isfinite(value):
        raise ValueError("computed coefficient must be finite")
    return F.from_float(value)


def integer(value, name, minimum=0, maximum=None):
    if type(value) is not int or value < minimum or (maximum is not None and value > maximum):
        raise ValueError(name+" outside its integer range")
    return value


def upper_float(value):
    value = rational(value, "bound")
    if value < 0:
        raise ValueError("bound must be nonnegative")
    result = float(value)
    if not isfinite(result):
        raise ArithmeticError("bound exceeds binary64")
    if F.from_float(result) < value:
        result = nextafter(result, inf)
    if not isfinite(result):
        raise ArithmeticError("upward bound exceeds binary64")
    return result


def _put(result, key, value):
    value = result.get(key, F(0))+value
    if value:
        result[key] = value
    else:
        result.pop(key, None)


def falling(k, order):
    return 0 if k < order else factorial(k)//factorial(k-order)


def pg_derivative(poly, beta):
    result = {}
    for k, c in poly.items():
        if k:
            _put(result, k-1, k*c)
        if beta:
            _put(result, k, -beta*c)
    return result


def polynomial_sup(poly, s0, order=0):
    return sum((abs(c)*falling(k, order)*s0**(k-order)
                for k, c in poly.items() if k >= order), F(0))


def pg_sup(poly, beta, s0, order=0):
    for _ in range(order):
        poly = pg_derivative(poly, beta)
    # beta>=0, so exp(-beta*s)<=1 on the origin patch.
    return polynomial_sup(poly, s0)


class LinearField:
    """Immutable finite linear radial expression; created by SourceAlgebra."""
    __slots__ = ("algebra", "terms")

    def __init__(self, algebra, terms):
        cleaned = {}
        for key, coefficient in terms.items():
            ell, m, beta, k, primitive, derivative = key
            integer(ell, "ell", maximum=algebra.max_ell)
            if type(m) is not int or abs(m) > ell:
                raise ValueError("invalid magnetic index")
            beta = rational(beta, "Gaussian beta")
            if beta < 0:
                raise ValueError("origin/source Gaussian beta must be nonnegative")
            integer(k, "radial power")
            integer(derivative, "primitive derivative", maximum=8)
            if primitive is None and derivative:
                raise ValueError("constant primitive has no derivative label")
            if primitive is not None and (not isinstance(primitive, tuple) or len(primitive) != 3):
                raise ValueError("primitive must be (name,l,m)")
            if primitive is not None:
                name, pl, pm = primitive
                if not isinstance(name, str) or not name:
                    raise ValueError("primitive name must be nonempty text")
                integer(pl, "primitive ell", maximum=algebra.max_ell)
                if type(pm) is not int or abs(pm) > pl:
                    raise ValueError("invalid primitive magnetic index")
            coefficient = rational(coefficient)
            if coefficient:
                _put(cleaned, (ell, m, beta, k, primitive, derivative), coefficient)
        algebra.store(len(cleaned))
        self.algebra, self.terms = algebra, MappingProxyType(cleaned)

    @property
    def modes(self):
        return tuple(sorted({(key[0], key[1]) for key in self.terms}))

    def add(self, other, factor=1):
        self.algebra.same(self, other)
        factor = rational(factor)
        out = dict(self.terms)
        self.algebra.charge(len(out)+len(other.terms))
        for key, value in other.terms.items():
            _put(out, key, factor*value)
        return LinearField(self.algebra, out)

    def scale(self, factor):
        factor = rational(factor)
        self.algebra.charge(len(self.terms))
        return LinearField(self.algebra, {key: factor*c for key, c in self.terms.items()})

    def multiply(self, other):
        self.algebra.same(self, other)
        out = {}
        self.algebra.charge(len(self.terms)*len(other.terms))
        for (l, m, beta, k, primitive, j), c in self.terms.items():
            for (ll, mm, bb, kk, pp, jj), cc in other.terms.items():
                if primitive is not None and pp is not None:
                    raise ValueError("Green-times-Green product is outside the linear F3/r contract")
                selected, derivative = (primitive, j) if primitive is not None else (pp, jj)
                for (L, M, trace), angular in self.algebra.product_channels(l, m, ll, mm).items():
                    self.algebra.charge(1)
                    _put(out, (L, M, beta+bb, k+kk+trace, selected, derivative), c*cc*angular)
                    self.algebra.check_size(out)
        return LinearField(self.algebra, out)

    def derivative(self, axis):
        integer(axis, "axis", maximum=2)
        out = {}
        for (ell, m, beta, k, primitive, j), coefficient in self.terms.items():
            radial = []
            if k:
                radial.append((k-1, j, F(k)))
            if beta:
                radial.append((k, j, -beta))
            if primitive is not None:
                radial.append((k, j+1, F(1)))
            lower = [(k, j, F(1))]+[(power+1, derivative, 2*c/F(2*ell+1))
                                                  for power, derivative, c in radial]
            for branch, terms in (("lower", lower), ("upper", [(a, b, 2*c) for a, b, c in radial])):
                if not terms or (branch == "lower" and ell == 0):
                    continue
                for (L, M), angular in self.algebra.derivative_channels(ell, m, axis, branch).items():
                    for power, derivative, factor in terms:
                        self.algebra.charge(1)
                        _put(out, (L, M, beta, power, primitive, derivative), coefficient*angular*factor)
                        self.algebra.check_size(out)
        return LinearField(self.algebra, out)

    def origin_polynomials(self, primitives):
        """Exact same-computed-field PG source, without Taylor truncation."""
        result = {}
        for (ell, m, beta, k, primitive, j), coefficient in self.terms.items():
            series = (F(1),) if primitive is None else primitives[primitive]
            row = result.setdefault((ell, m, beta), {})
            for power in range(j, len(series)):
                self.algebra.charge(1)
                _put(row, power-j+k, coefficient*falling(power, j)*series[power])
            self.algebra.check_size(row)
        self.algebra.store(sum(len(row) for row in result.values()))
        return {key: MappingProxyType(row) for key, row in result.items() if row}

    def inherited_origin_bounds(self, primitive_errors, patch, order=2):
        s0, out = rational(patch)**2, {mode: [F(0)]*(order+1) for mode in self.modes}
        for (ell, m, beta, k, primitive, j), coefficient in self.terms.items():
            if primitive is None:
                continue
            errors = primitive_errors[primitive]
            if len(errors) <= j+order:
                raise ValueError("insufficient inherited regular derivative bounds")
            for n in range(order+1):
                self.algebra.charge(n+1)
                out[ell, m][n] += abs(coefficient)*sum((F(comb(n, a))*pg_sup({k: F(1)}, beta, s0, a)*errors[j+n-a]
                                                       for a in range(n+1)), F(0))
        return {mode: tuple(row) for mode, row in out.items()}


class SourceAlgebra:
    """Capped exact H-mode algebra; charges the caller's shared WorkBudget."""
    def __init__(self, budget, *, max_terms=100_000, max_products=10_000_000,
                 max_cached_couplings=4096, max_ell=16):
        self.budget = budget
        self.max_terms = integer(max_terms, "max_terms", 1)
        self.max_products = integer(max_products, "max_products", 1)
        self.max_cached_couplings = integer(max_cached_couplings, "max_cached_couplings", 1)
        self.max_ell = integer(max_ell, "max_ell", 0, 16)
        self.products, self.stored_terms, self.cache = 0, 0, {}

    def charge(self, count):
        integer(count, "work count")
        if self.products+count > self.max_products:
            raise RuntimeError("source-algebra product cap exceeded")
        self.budget.charge("exact_products", count)
        self.products += count

    def check_size(self, terms):
        if len(terms) > self.max_terms:
            raise RuntimeError("source-algebra term cap exceeded")

    def store(self, count):
        if count > self.max_terms:
            raise RuntimeError("source-algebra stored-term cap exceeded")
        self.budget.charge("stored_values", count)
        self.stored_terms += count

    def same(self, left, right):
        if not isinstance(right, LinearField) or left.algebra is not self or right.algebra is not self:
            raise TypeError("fields must share one SourceAlgebra")

    def field(self, terms=None):
        return LinearField(self, terms or {})

    def total(self, fields):
        out = {}
        for field in fields:
            if field.algebra is not self:
                raise TypeError("mixed source algebra")
            self.charge(len(field.terms))
            for key, c in field.terms.items():
                _put(out, key, c)
            self.check_size(out)
        return LinearField(self, out)

    def _project(self, poly):
        if not poly:
            return {}
        remaining = min(self.max_products-self.products, self.budget.remaining("exact_products"))
        if remaining < 1:
            raise RuntimeError("source angular projection exhausted product cap")
        try:
            values, stats = fischer_project(poly, self.max_ell, max_products=remaining, max_terms=self.max_terms)
        except Exception:
            self.charge(remaining)
            raise
        self.charge(stats["work"]["products_and_scatters"])
        return dict(values)

    def from_polynomial(self, poly, beta):
        return self.field({(l, m, rational(beta), k, None, 0): c for (l, m, k), c in self._project(poly).items()})

    def from_profile(self, source):
        return self.field({(l, m, rational(source.beta), k, None, 0): c
                           for (l, m, k), c in source.coefficients.items()})

    def primitive(self, name, modes):
        return self.field({(l, m, F(0), 0, (name, l, m), 0): F(1) for l, m in modes})

    def polynomial_modes(self, rows):
        return self.field({(l, m, F(0), k, None, 0): c
                           for (l, m), row in rows.items() for k, c in enumerate(row) if c})

    def _cache(self, key, value):
        if len(self.cache) >= self.max_cached_couplings:
            raise RuntimeError("source angular-coupling cache cap exceeded")
        self.store(len(value))
        self.cache[key] = MappingProxyType(dict(value))
        return self.cache[key]

    def product_channels(self, ell, m, other, magnetic):
        pair = tuple(sorted(((ell, m), (other, magnetic))))
        key = ("product", pair)
        if key not in self.cache:
            left, right = (solid_harmonic(*mode).polynomial for mode in pair)
            self.charge(len(left)*len(right))
            poly = {}
            for a, c in left.items():
                for b, d in right.items():
                    _put(poly, tuple(x+y for x, y in zip(a, b)), c*d)
            return self._cache(key, self._project(poly))
        return self.cache[key]

    def derivative_channels(self, ell, m, axis, branch):
        key = ("derivative", ell, m, axis, branch)
        if key in self.cache:
            return self.cache[key]
        harmonic = solid_harmonic(ell, m)
        lower = dict(harmonic.derivative(tuple(int(i == axis) for i in range(3))))
        self.charge(len(harmonic.polynomial)+3*len(lower))
        if branch == "lower":
            poly, expected = lower, ell-1
        elif branch == "upper":
            poly, expected = {}, ell+1
            for powers, c in harmonic.polynomial.items():
                shifted = list(powers)
                shifted[axis] += 1
                _put(poly, tuple(shifted), c)
            for powers, c in lower.items():
                for i in range(3):
                    shifted = list(powers)
                    shifted[i] += 2
                    _put(poly, tuple(shifted), -c/F(2*ell+1))
        else:
            raise ValueError("unknown harmonic derivative branch")
        projected = self._project(poly)
        if any(trace or l != expected for l, _, trace in projected):
            raise ArithmeticError("derivative channel is not a single harmonic degree")
        return self._cache(key, {(l, mm): c for (l, mm, _), c in projected.items()})

    def statistics(self):
        return {"products": self.products, "stored_term_allocations": self.stored_terms,
                "cached_couplings": len(self.cache), "max_products": self.max_products,
                "max_terms": self.max_terms, "max_cached_couplings": self.max_cached_couplings,
                "max_ell": self.max_ell, "radial_arrays_not_cartesian_reconstruction": True,
                "work_units": "exact coefficient operations, Fischer scatters, and charged Decimal expression operations"}


def origin_taylor(polynomials, degree, patch, *, order=2):
    """Nominal PG Taylor coefficients, exact remainder, and upward conversion."""
    integer(degree, "origin Taylor degree", order, 32)
    patch = rational(patch)
    if patch <= 0 or binary_rational(float(patch)) != patch:
        raise ValueError("origin patch must equal its exact binary64 attachment radius")
    s0 = patch**2
    coefficients, remainders = {}, {}
    for (ell, m, beta), poly in polynomials.items():
        row = coefficients.setdefault((ell, m), [F(0)]*(degree+1))
        for k, c in poly.items():
            for n in range(k, degree+1):
                row[n] += c*(-beta)**(n-k)/factorial(n-k)
        errors = remainders.setdefault((ell, m), [F(0)]*(order+1))
        derivative = dict(poly)
        for j in range(order+1):
            retained = degree-j
            for k, c in derivative.items():
                if k <= retained:
                    errors[j] += abs(c)*beta**(retained-k+1)*s0**(retained+1)/factorial(retained-k+1)
                else:
                    errors[j] += abs(c)*s0**k
            derivative = pg_derivative(derivative, beta)
    result = {}
    for mode, exact in coefficients.items():
        values = tuple(float(c) for c in exact)
        if any(not isfinite(c) for c in values):
            raise ArithmeticError("origin coefficient exceeds binary64")
        conversion = {k: abs(F.from_float(value)-exact[k]) for k, value in enumerate(values)}
        conversion_bounds = tuple(polynomial_sup(conversion, s0, j) for j in range(order+1))
        remainder = tuple(remainders[mode])
        result[mode] = {"coefficients": tuple(exact), "coefficients_float": values,
                       "surrogate_truncation_bounds": remainder,
                       "coefficient_conversion_bounds": conversion_bounds,
                       "error_bounds_float": tuple(upper_float(a+b) for a, b in zip(remainder, conversion_bounds)),
                       "patch_radius": rational(patch)}
    return result


def _computed(field, label):
    return {(label, l, m): tuple(binary_rational(c) for c in row)
            for (l, m), row in field.origin_coefficients.items()}


def _pg_moments(source, mode):
    poly, beta = source.profile.profiles.get(mode, {}), rational(source.beta)
    B = sum((c*F(factorial(k), 2)/beta**(k+1) for k, c in poly.items()), F(0))
    C = sum((c*F(factorial(k+1), 2)/beta**(k+2) for k, c in poly.items()), F(0))
    return B, C


def first_origin_contract(first_fields, first_pg_sources, algebra, degree, patch):
    """Compare complete computed u/V/chi series with independent exact PG anchors.

    Computed coefficients remain central. True chi is differentiated from
    the full biharmonic Taylor series, including source/particular terms;
    it is not bounded using only its homogeneous anchor. The returned
    primitive bounds cover regular derivatives through five uniformly on
    the patch, conditional only on the declared exact first PG sources.
    They do not bound interpolation/FD errors outside that patch.
    """
    patch, s0 = rational(patch), rational(patch)**2
    if patch <= 0 or binary_rational(float(patch)) != patch:
        raise ValueError("origin patch must equal its exact binary64 attachment radius")
    W = first_fields["W1"]
    computed = _computed(first_fields["u"], "u")
    for i, field in enumerate(W.V):
        computed.update(_computed(field, "V"+str(i)))
    computed.update(_computed(W.chi, "chi"))
    maximum = max((len(row)-1 for row in computed.values()), default=0)
    degree = max(integer(degree, "anchor source degree", 4, 32), maximum)
    if degree > 32:
        raise ValueError("exact PG origin anchor needs source degree above its declared cap32")
    exact, tails, source_records, phi = {}, {}, [], []
    sources = [("u", first_pg_sources["u"], F(1, 8))]
    sources += [("V"+str(i), source, F(1)) for i, source in enumerate(first_pg_sources["b1"])]
    v_errors = []
    for name, source, alpha in sources:
        phi_rows, component_errors = {}, {}
        for mode in source.mode_keys:
            ell, m = mode
            record = source.origin_data(ell, m, degree, patch, derivative_order=4)
            d = 2*ell+1
            B, C = _pg_moments(source, mode)
            dcoeff = record["coefficients"]
            coeff = (alpha*B/d,)+tuple(-alpha*c/F(2*(k+1)*(2*ell+2*k+3)) for k, c in enumerate(dcoeff))
            exact[name, ell, m] = coeff
            errors = [alpha*record["source_truncation_error_bounds_s"][j-1]/F(4*ell+4*j+2)
                      for j in range(1, 6)]
            tails[name, ell, m] = (s0*errors[0], *errors)
            component_errors[mode] = tails[name, ell, m]
            source_records.append({"primitive": (name, ell, m), "B0": B, "C0": C,
                                   "source_degree": degree, "source_Taylor_bounds": record["source_truncation_error_bounds_s"]})
            if name.startswith("V"):
                phi_rows[mode] = (C/F(2*d*(2*ell-1)), -B/F(2*d*(2*ell+3)))+tuple(
                    c/F(4*(k+1)*(k+2)*(2*ell+2*k+3)*(2*ell+2*k+5)) for k, c in enumerate(dcoeff))
        if name.startswith("V"):
            phi.append(algebra.polynomial_modes(phi_rows).derivative(int(name[1:])))
            v_errors.append(component_errors)
    chi = algebra.total(phi).origin_polynomials({})
    chi_rows = {}
    for (ell, m, beta), row in chi.items():
        if beta:
            raise ArithmeticError("biharmonic Taylor anchor is not polynomial")
        chi_rows[ell, m] = tuple(row.get(k, F(0)) for k in range(max(row, default=0)+1))
    # Propagate the true-PG truncation through h=div V before chi inversion.
    h_errors = {}
    for axis, component in enumerate(v_errors):
        for (ell, m), E in component.items():
            d = 2*ell+1
            for branch in ("lower", "upper"):
                if branch == "lower" and ell == 0:
                    continue
                base = tuple((1+F(2*j, d))*E[j]+F(2, d)*s0*E[j+1] if branch == "lower" else 2*E[j+1]
                             for j in range(5))
                for mode, c in algebra.derivative_channels(ell, m, axis, branch).items():
                    target = h_errors.setdefault(mode, [F(0)]*5)
                    for j in range(5):
                        target[j] += abs(c)*base[j]
    for mode in set(chi_rows)|set(h_errors):
        ell, m = mode
        exact["chi", ell, m] = chi_rows.get(mode, (F(0),))
        E = h_errors.get(mode, (F(0),)*5)
        derivatives = tuple(E[j-1]/F(4*ell+4*j+2) for j in range(1, 6))
        tails["chi", ell, m] = (s0*derivatives[0], *derivatives)
    errors, comparisons = {}, []
    for primitive in sorted(set(computed)|set(exact)):
        central, target = computed.get(primitive, (F(0),)), exact.get(primitive, (F(0),))
        difference = {k: (central[k] if k < len(central) else F(0))-(target[k] if k < len(target) else F(0))
                      for k in range(max(len(central), len(target)))}
        remainder = tails.get(primitive, (F(0),)*6)
        errors[primitive] = tuple(polynomial_sup(difference, s0, j)+remainder[j] for j in range(6))
        comparisons.append({"primitive": primitive, "computed_coefficients": central,
                            "independent_coefficients": target, "true_Taylor_remainder": remainder,
                            "regular_error_bounds": errors[primitive],
                            "computed_a0_kept": True, "full_particular_series_compared": True})
    return {"computed": MappingProxyType(computed), "exact": MappingProxyType(exact),
            "errors": MappingProxyType(errors), "comparisons": comparisons,
            "source_records": source_records, "patch_radius": patch,
            "source_anchor_degree": degree, "outside_patch_FD_error_certified": False,
            "computed_full_a0_includes_provider_shift": True}


def third_expressions(algebra, local, first_fields):
    """Raw E1/Z1/U1, full two-connection A1 and D1 source expressions."""
    geometry = local["geometry"]
    q = [[algebra.from_polynomial(local["q"][i][j], F(1, 2)) for j in range(3)] for i in range(3)]
    s = [[algebra.from_polynomial(local["s"][i][j], F(1, 2)) for j in range(3)] for i in range(3)]
    inv = [[algebra.from_polynomial(geometry["inverse"][1][i][j], F(1, 2)) for j in range(3)] for i in range(3)]
    gamma = [[[algebra.from_polynomial(geometry["gamma"][1][k][i][j], F(1, 2))
               for j in range(3)] for i in range(3)] for k in range(3)]
    if algebra.total(q[i][i] for i in range(3)).terms or any(
            algebra.total(gamma[k][k][a] for k in range(3)).terms for a in range(3)):
        raise ValueError("third-source L variation requires the declared unimodular first geometry")
    if any(q[i][j].terms != q[j][i].terms or s[i][j].terms != s[j][i].terms
           for i in range(3) for j in range(3)):
        raise ValueError("physical q/s matrices must be symmetric")
    u = algebra.primitive("u", first_fields["u"].mode_keys)
    V = tuple(algebra.primitive("V"+str(i), field.mode_keys) for i, field in enumerate(first_fields["W1"].V))
    chi = algebra.primitive("chi", first_fields["W1"].chi.mode_keys)
    W = tuple(V[i].scale(-1).add(chi.derivative(i), F(-1, 4)) for i in range(3))
    dW = tuple(tuple(W[i].derivative(a) for i in range(3)) for a in range(3))
    div = algebra.total(dW[i][i] for i in range(3))
    t0 = [[dW[j][i].add(dW[i][j]).add(div, F(-2, 3) if i == j else 0)
           for j in range(3)] for i in range(3)]
    dq = tuple(tuple(tuple(q[i][j].derivative(a) for j in range(3)) for i in range(3)) for a in range(3))
    t1 = [[algebra.total([W[k].multiply(dq[k][i][j]) for k in range(3)]
              +[q[i][k].multiply(dW[j][k]) for k in range(3)]
              +[q[j][k].multiply(dW[i][k]) for k in range(3)]
              +[q[i][j].multiply(div).scale(F(-2, 3))]) for j in range(3)] for i in range(3)]
    A1 = []
    for i in range(3):
        terms = [t1[i][j].derivative(j) for j in range(3)]
        terms += [inv[j][a].multiply(t0[i][j].derivative(a)) for j in range(3) for a in range(3)]
        terms += [gamma[k][j][i].multiply(t0[k][j]).scale(-1) for j in range(3) for k in range(3)]
        terms += [gamma[k][j][j].multiply(t0[i][k]).scale(-1) for j in range(3) for k in range(3)]
        A1.append(algebra.total(terms))
    # U1=(QS+SQ)/2-T0-QS. Keep raw products and let exact merging cancel them.
    U1 = [[algebra.total([q[i][k].multiply(s[k][j]).scale(F(-1, 2)) for k in range(3)]
                       +[s[i][k].multiply(q[k][j]).scale(F(1, 2)) for k in range(3)]
                       +[t0[i][j].scale(-1)]) for j in range(3)] for i in range(3)]
    s3 = algebra.total(s[i][j].multiply(U1[j][i]).scale(2) for i in range(3) for j in range(3))
    du = tuple(u.derivative(j) for j in range(3))
    D1u = algebra.total(inv[i][j].multiply(du[j].derivative(i)).add(inv[i][j].derivative(i).multiply(du[j]))
                       for i in range(3) for j in range(3))
    F3 = s3.add(algebra.from_polynomial(geometry["R"][3], F(3, 2)), -1).add(D1u, 8)
    r = tuple(algebra.from_polynomial(geometry["b"][2][i], F(3, 2)).add(A1[i], -1) for i in range(3))
    # This derivative expression also anchors the Gaussian h remainder outside.
    h = algebra.total(V[i].derivative(i) for i in range(3))
    return {"F3": F3, "r": r, "h_first": h, "u": u, "V": V, "chi": chi,
            "W1": W, "t0": t0, "t1": t1, "A1W1": tuple(A1), "s3": s3, "D1u": D1u}
