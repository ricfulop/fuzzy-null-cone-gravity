"""Single formal specialization of the compact odd graph defect (preparation)."""
import argparse
from fractions import Fraction as Q
from functools import cache
import hashlib
import json
from math import comb, factorial
import os
from pathlib import Path
import platform
import sys
import tempfile
import time
import types


METHOD = "n3_odd_compact_graph_offcurve_v1"
BASE = "fbd43c264d2c7dad7acd1b5335e7305c990ee0ea"
POINT = dict(N=3, m=0, ell=1, r_hat="3/2", tau_hat="1/2", epsilon="1/100",
             delta_hat="1/225", off_curve=True)
N = 16
ORDER = 11
EPS = Q(1, 100)
PINS = {
    "shift_helper": ("verification/oblate_shift_complement_20261128/check_shift_complement.py",
                     "d81ad66f224bec9d2301c749c9c2041f72664c159a89e4fb663b87e06caba4c3"),
    "odd_helper": ("verification/oblate_odd_lapse_sign_20261128/check_odd_lapse.py",
                   "ae6e806cfce2aaf0811b85b14929c3886f1cd74f752deface86c4fce0b9ed31f"),
    "second_helper": ("verification/oblate_compact_second_condition_20261128/check_second_condition.py",
                      "bd04c86ef5645a8d421506111a1511c110bb59b2834224a49bb6ca8b4f84a4d9"),
}
for key, stem, digest in (
    ("graph_method", "compact-graph-identity-preparation", "160e75c0db4bedd15d63507faed4022ecb7909afc29d7120d8b2a7cbf38c111b"),
    ("local_projection", "local-constraint-projection", "6625bda7f897730a1f7c39ca413105e460ba69a758d83acdcc99d7a563d2fd98"),
    ("compact_source", "compact-source-compatibility-preparation", "fe77943ac631124597fb53776e47f969d36a05f57d2f79c1255196e8c8d098e0"),
    ("second_method", "compact-second-condition-preparation", "f8ba2ea5b8b37d79b5fb04ce866cc852652cf9939ecc7adf5d05306e1b6bd2bf"),
    ("second_pass", "compact-second-condition-pass", "81cce6c95cb052b5ab5b40b6f32151c20ef8913f3ce9b2c3667b45c90fdd741c"),
    ("shift_method", "shift-complement-preparation", "82db1d4721dadfdffeea15ea8e0177d0a484963c23aa5ae685e734a09173f8b2"),
    ("shift_pass", "shift-complement-pass", "870463e76de3fff5b9833582d73cad1d17b51c2bad716028484df1494d366d44"),
    ("odd_pass", "odd-lapse-sign-pass", "a45ba434e17e275a0dfd97cc8cbefd5219b6665b7ccecf7d9a613a61333a4769"),
):
    PINS[key] = (f"reports/oblate-{stem}-2026-11-28/README.md", digest)

CONTROLS = ("variable_kernel_reconstruction", "fixed_epsilon_einstein_and_gram",
            "full_physical_shift_and_adjoint", "field_derivation_and_moments",
            "exact_matrix_jet_pivoting", "jet_depth_and_factorials",
            "graph_leibniz_and_gauge", "witness_and_outcome_semantics")
PHASES = dict(input_verification="input", manufactured_controls="control",
              primitive_kernels="entry", field_jets="jet", local_operators="operator",
              residual_witness="solve", graph_coefficients="graph", defect_probes="probe",
              final_export="file")
EVIDENCE = ("specs", "field_jets", "matrices", "witness", "graph", "probes", "defect")
SCOPE = dict(formal_pair_only=True, graph_identity_established=False,
             physical_point_value_established=False, nonzero_all_orders_data_established=False,
             E_infinity_trivial_established=False, finite_stabilization_established=False,
             invariant_domain_established=False, well_posed_evolution_established=False,
             final_Dirac_classification_established=False, physical_DOF_count_established=False)


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def authorization(config_path):
    # This revision has no trusted non-null authorization. In particular an
    # independently edited config or a command-line/environment flag cannot grant it.
    if config_path.resolve() != Path(__file__).with_name("run-config.json").resolve():
        raise PermissionError("untrusted config location")
    raise PermissionError("source preparation: no authorized launch revision")


def authenticate(config_path):
    here = Path(__file__).resolve()
    raw = config_path.read_bytes()
    config = json.loads(raw)
    pins = {k: dict(path=p, sha256=h, commit=BASE) for k, (p, h) in PINS.items()}
    settings = dict(method_id=METHOD, point=POINT, jet_grade=N, max_operator_order=ORDER,
                    dependencies=pins, python_version="3.12", sympy_version="1.14.0",
                    wall_seconds=300, child_deadline_seconds=165, replay_seconds=120,
                    replay_deadline_seconds=285, memory_bytes=2**31, threads=1)
    for k, v in settings.items():
        require(json.dumps(config[k], sort_keys=True) == json.dumps(v, sort_keys=True), k)
    hashes = dict(config=hashlib.sha256(raw).hexdigest(), checker=hashlib.sha256(here.read_bytes()).hexdigest())
    buffers = {}
    for key, (rel, digest) in PINS.items():
        path = here.parents[2] / rel
        data = path.read_bytes()
        hashes[key] = hashlib.sha256(data).hexdigest()
        require(hashes[key] == digest, key)
        if key.endswith("_helper"):
            buffers[key] = path, data
    require(sys.version_info[:2] == (3, 12), "scientific Python version")
    import sympy
    require(sympy.__version__ == "1.14.0", "scientific SymPy version")
    modules = {}
    for name, (path, data) in buffers.items():
        module = types.ModuleType("_graph_offcurve_" + name)
        module.__file__ = str(path)
        sys.modules[module.__name__] = module
        exec(compile(data, str(path), "exec", dont_inherit=True), module.__dict__)
        modules[name] = module
    return modules, hashes, dict(python_version=platform.python_version(), sympy_version=sympy.__version__)


class Singular(Exception):
    def __init__(self, stage, operand, index=(), pivot=None):
        self.record = dict(stage=stage, operand=operand, index=list(index),
                           failed_pivot_col=pivot, zero_value=Q(0) if pivot is None else None)
        super().__init__(stage, operand, index, pivot)


def bounded(q, bits=131072):
    require(max(q.numerator.bit_length(), q.denominator.bit_length()) <= bits, "rational bit limit")
    return q


def fraction_sum(values):
    total = Q(0)
    for v in values:
        total = bounded(total+bounded(v))
    return total


class Jet:
    """Inclusive available Taylor grades. Only literal scalars/polynomials have known zero tails."""
    __slots__ = ("c",)

    def __init__(self, coefficients):
        self.c = tuple(bounded(Q(v)) for v in coefficients)
        require(1 <= len(self.c) <= N+1, "Taylor precision")

    @classmethod
    def constant(cls, value, grade=N):
        return cls((Q(value),) + (Q(0),)*grade)

    def cut(self, grade):
        require(0 <= grade < len(self.c), "insufficient Taylor grades")
        return Jet(self.c[:grade+1])

    def deriv(self, order=1):
        require(0 <= order < len(self.c), "Taylor derivative underflow")
        return Jet(self.c[i]*(factorial(i)//factorial(i-order))
                   for i in range(order, len(self.c)))

    def __neg__(self):
        return Jet(-v for v in self.c)

    def __add__(self, rhs):
        if not isinstance(rhs, Jet):
            return Jet((self.c[0]+rhs, *self.c[1:]))
        return Jet(x+y for x, y in zip(self.c, rhs.c))

    __radd__ = __add__

    def __sub__(self, rhs):
        return self + (-rhs)

    def __rsub__(self, lhs):
        return -self + lhs

    def __mul__(self, rhs):
        if not isinstance(rhs, Jet):
            return Jet(v*rhs for v in self.c)
        size = min(len(self.c), len(rhs.c))
        return Jet(fraction_sum(self.c[i]*rhs.c[k-i] for i in range(k+1)) for k in range(size))

    __rmul__ = __mul__

    def reciprocal(self):
        require(self.c[0], "unguarded zero divisor")
        out = [1/self.c[0]]
        for j in range(1, len(self.c)):
            out.append(bounded(-fraction_sum(self.c[i]*out[j-i] for i in range(1, j+1))/self.c[0]))
        return Jet(out)

    def __truediv__(self, rhs):
        return self * (rhs.reciprocal() if isinstance(rhs, Jet) else Q(1)/rhs)

    def __rtruediv__(self, lhs):
        return self.reciprocal()*lhs


def polynomial_probe(j):
    require(0 <= j <= N, "probe grade")
    return Jet(Q(int(i == j), factorial(j)) for i in range(N+1))


def fixed_field():
    r = polynomial_probe(1) + Q(3, 2)
    delta = EPS/(r*r)
    inv_R = (1+delta).reciprocal()
    tau = [Q(1, 2)]
    for j in range(N):
        tau.append(((1-j)*tau[j]-inv_R.c[j])/(r.c[0]*(j+1)))
    return r, delta, inv_R, Jet(tau)


def moment_function(delta, inv_R, tau):
    @cache
    def moment(n, k):
        require(0 <= n <= 64 and 0 <= k <= 64, "moment indices")
        if k == 0:
            return Jet.constant(Q(1, 2*n+1))
        if n:
            return (moment(n-1, k-1)-moment(n-1, k))/delta
        if k == 1:
            return tau
        power = Jet.constant(1)
        for _ in range(k-1):
            power = power*inv_R
        return (power+(2*k-3)*moment(0, k-1))/(2*(k-1))
    return moment


def transpose(matrix):
    return list(map(list, zip(*matrix, strict=True)))


def mv(matrix, vector):
    return [sum(a*b for a, b in zip(row, vector, strict=True)) for row in matrix]


def rational_mm(left, right):
    columns = transpose(right)
    return [[fraction_sum(u*v for u, v in zip(row, col, strict=True)) for col in columns] for row in left]


def mm(left, right):
    return transpose([mv(left, col) for col in transpose(right)])


def matsub(left, right):
    return [[u-v for u, v in zip(a, b, strict=True)] for a, b in zip(left, right, strict=True)]


def inverse(matrix, name):
    """Pivot the constant matrix, then solve the normalized triangular Taylor recurrence."""
    n = len(matrix)
    grade = min(len(v.c)-1 for row in matrix for v in row)
    coefficients = [[[v.c[j] for v in row] for row in matrix] for j in range(grade+1)]
    rows = [row.copy() + [Q(i == j) for j in range(n)] for i, row in enumerate(coefficients[0])]
    for j in range(n):
        pivot = next((i for i in range(j, n) if rows[i][j]), None)
        if pivot is None:
            raise Singular("local_operators", name, pivot=j)
        rows[pivot], rows[j] = rows[j], rows[pivot]
        scale = rows[j][j]
        rows[j] = [bounded(v/scale) for v in rows[j]]
        for i in range(n):
            if i != j:
                factor = rows[i][j]
                rows[i] = [bounded(a-factor*b) for a, b in zip(rows[i], rows[j], strict=True)]
    series = [[row[n:] for row in rows]]
    for j in range(1, grade+1):
        products = [rational_mm(coefficients[i], series[j-i]) for i in range(1, j+1)]
        rhs = [[-fraction_sum(m[a][b] for m in products) for b in range(n)] for a in range(n)]
        series.append(rational_mm(series[0], rhs))
    result = [[Jet(m[a][b] for m in series) for b in range(n)] for a in range(n)]
    for product in (mm(result, matrix), mm(matrix, result)):
        for i, row in enumerate(product):
            for j, entry in enumerate(row):
                require(entry.c == Jet.constant(int(i == j), grade).c, "matrix inverse verification")
    return result


def exact_q(value):
    return bounded(Q(int(value.numerator), int(value.denominator)), 32768)


def sparse(poly, lead):
    require(len(poly) <= 4096, "raw polynomial size")
    result = []
    for (rpow, xpow), value in sorted(poly.items()):
        require(0 <= rpow <= 256 and 0 <= xpow <= 128 and value, "raw monomial")
        result.append([rpow, xpow, exact_q(value/lead)])
    return result


def dense(poly, lead):
    degree = max((i for i, _ in poly), default=-1)
    require(degree <= 256 and all(j == 0 for _, j in poly), "radial polynomial")
    result = [Q(0)]*(degree+1)
    for (i, _), value in poly.items():
        result[i] = exact_q(value/lead)
    return result


def kernel_spec(geom, weight):
    """Prove angle-denominator shape over QQ(r), before either specialization."""
    field, r, x = geom.field, geom.r, geom.x
    num, den = weight.numer, weight.denom
    lead = den[max(den)]
    spec = dict(num=sparse(num, lead), den=sparse(den, lead), terms=[])
    by_x = {}
    for (i, j), v in num.items():
        require(j % 2 == 0, "odd numerator")
        by_x.setdefault(j, {})[i, 0] = v
    power = max(j for _, j in den)
    require(power % 2 == 0 and power <= 128, "kernel exponent")
    k = power//2
    angle = 1 + x*x/(100*r*r)
    constant = field.new(field.ring.from_dict({(i, 0): v for (i, j), v in den.items() if j == 0}))
    require(constant and field.new(den) == constant*angle**k, "unsupported angular pole")
    reconstructed = field.zero
    for j, terms in sorted(by_x.items()):
        coeff = field.new(field.ring.from_dict(terms))/constant
        den_lead = coeff.denom[max(coeff.denom)]
        spec["terms"].append([j//2, k, dense(coeff.numer, den_lead), dense(coeff.denom, den_lead)])
        reconstructed += coeff*x**j
    require(len(spec["terms"]) <= 128 and reconstructed == weight*angle**k, "variable-r reconstruction")
    return spec


def embedding(r):
    return [[1, 0, 0], [0, 1/(r*r), 0], [0, 0, r], [0, 0, 0], [0, 0, 0], [0, 0, 0]]


def shifts(r, delta):
    return [[0, 0], [2/r, -2], [1/r, 0], [delta/r, 0], [0, delta], [0, 0]]


J1 = [[2, 0], [0, 0], [0, 1]]


def lie_columns(geom, columns):
    r, x = geom.r, geom.x
    lam, _, gx, gp = geom.metric
    zero = geom.field.zero
    restored = transpose(columns)
    d0 = mm(restored, shifts(r, 1/(100*r*r)))
    d1 = mm(restored, mm(embedding(r), J1))
    for j, (vr, vx) in enumerate(((x/lam, zero), (zero, geom.d))):
        def transport(g):
            return vr*g.diff(r) + vx*g.diff(x)
        direct = (transport(lam)+2*lam*vr.diff(r), gx*vx.diff(r)+lam*vr.diff(x),
                  transport(gx)+2*gx*vx.diff(x), transport(gp))
        derivative = (2*lam*vr, gx*vx, zero, zero)
        require(all(lhs == row[j] for lhs, row in zip(direct, d0, strict=True)), "Lie value column")
        require(all(lhs == row[j] for lhs, row in zip(derivative, d1, strict=True)), "Lie slope column")


def scalar_kernels(geom, physical):
    r, x, sigma, rho = geom.r, geom.x, geom.sigma, geom.rho
    eps = geom.field.one/100
    wanted = [-x*x*(1+rho/sigma), -r*rho*x*x*(eps*geom.d/sigma**2 + 2/sigma),
              r*x*x*(rho/sigma**2-2/sigma-1/rho), 2*r*r*rho*geom.d/sigma]
    # Pair Hess(Fx) against the physical retained variations. The normalized
    # density in geom.gram needs the single physical volume multiplier r^2.
    lam, _, _, gp = geom.metric
    second = (x, geom.field.zero, geom.field.zero, geom.field.zero)
    slope = (-x*geom.lower[0, 0, 0]/lam, 1-x*geom.lower[0, 0, 1]/lam,
             -x*geom.lower[0, 1, 1]/lam, x*gp.diff(r)/(2*lam))
    retained = transpose(mm(transpose(physical), embedding(r)))
    second_row = [r*r*geom.gram(t, second) for t in retained]
    slope_row = [r*r*geom.gram(t, slope) for t in retained]
    require(second_row == [0, wanted[0], 0] and slope_row == wanted[1:], "physical scalar kernels")
    return wanted


def primitive_specs(geom, physical):
    lie_columns(geom, physical)
    def spec(weight):
        return kernel_spec(geom, weight)

    gram = [spec(geom.gram(left, right)) for i, left in enumerate(physical) for right in physical[i:]]
    einstein = []
    for ell in range(3):
        images = [geom.einstein(column, ell) for column in physical]
        rows = []
        for i, left in enumerate(physical):
            weights = [geom.positive(left, image) for image in images]
            if ell == 2 and i in (0, 2):
                require(not any(weights), "radial principal rows")
            rows.append([spec(v) for v in weights])
        einstein.append(rows)
    result = dict(gram=gram, einstein=einstein, scalar=[spec(v) for v in scalar_kernels(geom, physical)])
    entries = list(primitive_entries(result))
    require(len(entries) == 133 and sum(len(e["terms"]) for e in entries) <= 8192, "term inventory")
    require(sum(len(e["num"])+len(e["den"]) for e in entries) <= 65536, "raw monomial inventory")
    return result


def primitive_entries(layout):
    yield from layout["gram"]
    for stencil in layout["einstein"]:
        for row in stencil:
            yield from row
    yield from layout["scalar"]


def polynomial_at(coefficients, r):
    value = Jet.constant(0)
    for coeff in reversed(coefficients):
        value = value*r + coeff
    return value


def specialize(specs):
    r, delta, inv_R, tau = fixed_field()
    moment = moment_function(delta, inv_R, tau)
    moments = {}
    index = 0

    def entry(spec):
        nonlocal index
        value = Jet.constant(0)
        for j, (n, k, num, den) in enumerate(spec["terms"]):
            denominator = polynomial_at(den, r)
            if not denominator.c[0]:
                raise Singular("field_jets", "term_den", (index, j))
            moments[n, k] = moment(n, k)
            value += polynomial_at(num, r)/denominator*moments[n, k]
        index += 1
        return value
    angular = dict(gram=[entry(s) for s in specs["gram"]],
                   einstein=[[[entry(s) for s in row] for row in m] for m in specs["einstein"]],
                   scalar=[entry(s) for s in specs["scalar"]])
    require(index == 133, "specialization inventory")
    return dict(r=r, tau=tau, moments=[dict(n=n, k=k, jet=moments[n, k]) for n, k in sorted(moments)],
                angular=angular)


def cut_vector(vector, grade):
    return [v.cut(grade) for v in vector]


def symmetric_gram(packed):
    require(len(packed) == 21, "Gram layout")
    result = [[None]*6 for _ in range(6)]
    entries = iter(packed)
    for i in range(6):
        for j in range(i, 6):
            result[i][j] = result[j][i] = next(entries)
    return result


def vector_diff(left, right):
    return [u-v for u, v in zip(left, right, strict=True)]


def guarded_scalar(value, name, stage="local_operators"):
    if not value.c[0]:
        raise Singular(stage, name)
    return value


class Operators:
    """Physical dr operators on vector-valued jets, applied in differential order."""

    def __init__(self, field):
        self.r = r = field["r"]
        angular = field["angular"]
        gram = symmetric_gram(angular["gram"])
        self.stencil = angular["einstein"]
        self.a, self.bl, self.bx, self.bv = angular["scalar"]
        self.B = embedding(r)
        delta = EPS/(r*r)
        metric = [[r*r*v for v in row] for row in gram]
        D0 = shifts(r, delta)
        self.Ginv = inverse(gram, "G6")
        self.Winv = inverse(mm(transpose(self.B), mm(metric, self.B)), "W")
        mixed = mm(transpose(self.B), mm(metric, D0))
        self.J0 = mm(self.Winv, mixed)
        normal = matsub(mm(transpose(D0), mm(metric, D0)), mm(transpose(mixed), self.J0))
        self.ARinv = inverse([[-v/2 for v in row] for row in normal], "AR")
        g = guarded_scalar(self.Ginv[5][5], "Ginv55").reciprocal()
        self.P = guarded_scalar(-r*r*delta*delta*g/8, "P")
        guarded_scalar(self.bv, "betaV")

    def curvature(self, vector):
        rows = [mv(matrix, [v.deriv(ell) for v in vector]) for ell, matrix in enumerate(self.stencil)]
        return [sum(terms) for terms in zip(*rows, strict=True)]

    def covector(self, six_rows):
        return [self.r*self.r*v for v in mv(transpose(self.B), six_rows)]

    def H(self, q):
        # The last three embedding rows vanish identically, but carry the input precision.
        embedded = mv(self.B, q)
        return self.covector(self.curvature(embedded))

    def J(self, s):
        values = mv(self.J0, s)
        slopes = mv(J1, [v.deriv() for v in s])
        return [u+v for u, v in zip(values, slopes, strict=True)]

    def Jstar(self, p):
        return vector_diff(mv(transpose(self.J0), p), [v.deriv() for v in mv(transpose(J1), p)])

    def K(self, p):
        return vector_diff([2*v for v in mv(self.Winv, p)], self.J(mv(self.ARinv, self.Jstar(p))))

    def C(self, q):
        u, X, V = q
        return (self.r*(self.a*X).deriv()-self.a*X-self.r*(self.bl*u+self.bx*X+self.bv*V))/2

    def Cstar(self, f):
        r = self.r
        return [-r*self.bl*f/2, -(self.a*(r*f.deriv()+2*f)+r*self.bx*f)/2, -r*self.bv*f/2]

    def param(self, pair):
        u, X = pair
        v = ((self.a*X).deriv()-self.a*X/self.r-self.bl*u-self.bx*X)/self.bv
        return [u, X, v]

    def Kc(self, p):
        kp = self.K(p)
        return vector_diff(kp, self.K(self.Cstar(self.C(kp)/self.P)))

    def residual(self, covector):
        u, X, V = covector
        h = V/self.bv
        return dict(f=(u-self.bl*h).cut(12),
                    h=(X-(self.a/self.r+self.bx)*h-self.a*h.deriv()).cut(11))

    def matrices(self):
        return dict(Ginv=self.Ginv, Winv=self.Winv, ARinv=self.ARinv, J0=self.J0,
                    P=self.P, betaV=self.bv, operator_checks=operator_checks(self))


def basis_input(size, column, j, grade):
    zero = Jet.constant(0, grade)
    return [polynomial_probe(j).cut(grade) if i == column else zero for i in range(size)]


def check_symmetric(operator):
    # Recover the variable coefficients (not just their values) through grade 2.
    # L(t^k/k!) = sum_i A_i(t) t^(k-i)/(k-i)!.
    coeff = []
    for k in range(3):
        cols = []
        for col in range(3):
            response = operator(basis_input(3, col, k, 4))
            cols.append([out - sum(coeff[i][row][col]*polynomial_probe(k-i) for i in range(k))
                         for row, out in enumerate(response)])
        coeff.append(transpose(cols))
    for j in range(3):
        for a in range(3):
            for b in range(3):
                adj = sum((-1)**k * comb(k, j) * coeff[k][b][a].deriv(k-j).c[0] for k in range(j, 3))
                require(coeff[j][a][b].c[0] == adj, "formal dr symmetry")


def check_zero(operator, inputs, order):
    for column in range(inputs):
        for j in range(order+1):
            out = operator(basis_input(inputs, column, j, order))
            require(all(v.c[0] == 0 for v in out), "operator composition defect")


def operator_checks(ops):
    check_symmetric(ops.H)
    check_symmetric(ops.K)
    check_zero(lambda pair: [ops.C(ops.param(pair))], 2, 2)
    check_zero(lambda f: [ops.C(ops.K(ops.Cstar(f[0])))-ops.P*f[0]], 1, 4)
    check_zero(lambda p: [ops.C(ops.Kc(p))], 3, 7)
    check_zero(lambda f: ops.Kc(ops.Cstar(f[0])), 1, 7)
    return dict(H_symmetric=True, K_symmetric=True, C_param_zero=True, CKCstar_P=True,
                CKc_zero=True, KcCstar_zero=True)


def witness(ops):
    a0 = [row[5]*(4/EPS) for row in ops.Ginv]
    F0 = cut_vector(ops.curvature(a0), 14)
    a1 = cut_vector(mv(ops.Ginv, [2*v for v in F0]), 14)
    F1 = cut_vector(ops.curvature(a1), 12)
    w0, w1 = (cut_vector(ops.covector(f), 12) for f in (F0, F1))
    return dict(a0=a0, F0=F0, a1=a1, F1=F1, w0=w0, w1=w1, rho0=ops.residual(w0), rho1=ops.residual(w1))


def graph_coefficients(first, second):
    f0, f1 = first["f"], second["f"]
    h0, h1 = first["h"], second["h"]
    wronskian = (f0*f1.deriv() - f0.deriv()*f1).cut(11)
    guarded_scalar(wronskian, "wronskian", "graph_coefficients")
    d = ((f0*h1-f1*h0)/wronskian).cut(11)
    e = ((h0*f1.deriv()-h1*f0.deriv())/wronskian).cut(11)
    for pair in (first, second):
        require((d*pair["f"].deriv()+e*pair["f"]-pair["h"]).cut(11).c == (0,)*12, "graph equations")
    return dict(wronskian=wronskian, d=d, e=e)


def graph_action(graph, X):
    return (graph["d"]*X).deriv() - graph["e"]*X


def probe(ops, graph, j):
    X = polynomial_probe(j)
    pair = cut_vector([graph_action(graph, X), X], 10)
    q = cut_vector(ops.param(pair), 9)
    Hq = cut_vector(ops.H(q), 7)
    KHq = cut_vector(ops.K(Hq), 5)
    CKHq = ops.C(KHq).cut(4)
    correction = cut_vector(ops.Cstar(CKHq/ops.P), 3)
    pair_out = cut_vector(vector_diff(KHq, ops.K(correction))[:2], 1)
    value = (pair_out[0]-graph_action(graph, pair_out[1])).c[0]
    return dict(j=j, graph_input=pair, q=q, Hq=Hq, KHq=KHq, CKHq=CKHq,
                correction_covector=correction, projected_pair=pair_out, value=value)


def classify(coefficients):
    require(len(coefficients) == ORDER+1, "incomplete dense normal coefficients")
    first = next((j for j, v in enumerate(coefficients) if v), None)
    return dict(coefficients=coefficients, first_nonzero_index=first,
                first_nonzero_value=None if first is None else coefficients[first])


def rejected(fn, exception=ValueError):
    try:
        fn()
    except exception:
        return
    raise ValueError("manufactured rejection did not occur")


def manufactured(geom, physical):
    """Small exact fixtures, independent of production specialization or its outcome."""
    r, x = geom.r, geom.x
    cases = []

    def run(name, fn):
        require(name == CONTROLS[len(cases)], "control order")
        fn()
        cases.append(dict(name=name, passed=True))

    def kernels():
        S = 1+x*x/(100*r*r)
        sample = kernel_spec(geom, (1+r*x**2)/((r+1)*S**2))
        require(sample["terms"] == [[0, 2, [Q(1)], [Q(1), Q(1)]],
                                    [1, 2, [Q(0), Q(1)], [Q(1), Q(1)]]], "variable kernel fixture")
        rejected(lambda: kernel_spec(geom, 1/(1-x*x)))
        rejected(lambda: kernel_spec(geom, x/S))
    run("variable_kernel_reconstruction", kernels)

    def geometry():
        require(physical[5][1].diff(r) == -x*x
                and physical[2][1].diff(r) == 1-x*x/(100*r*r), "physical coframe")
        # For phi = |Cartesian position|^2/2, Hess(phi)=sigma in flat space.
        # Its metric variation 2 phi sigma has Einstein variation 2 sigma.
        phi2 = r*r + geom.d/100
        conformal = tuple(phi2*g for g in geom.metric)
        require(geom.einstein(conformal) == tuple(2*g for g in geom.metric), "full conformal Einstein tensor")
        cross = physical[5]
        expected = 2*geom.density*cross[1]**2/(geom.metric[0]*geom.metric[2])
        require(expected and geom.gram(cross, cross) == expected, "mixed Gram normalization")
    run("fixed_epsilon_einstein_and_gram", geometry)

    def physical_shift():
        lie_columns(geom, physical)
        # Synthetic nonconstant derivative coefficient: the dr adjoint includes its derivative.
        t = polynomial_probe(1)
        p = 1+t
        multiplier = 2+3*t
        correct = -(multiplier*p).deriv()
        require(correct.c[0] == -5 and correct.c[0] != (-multiplier*p.deriv()).c[0], "adjoint product rule")
    run("full_physical_shift_and_adjoint", physical_shift)

    def field():
        rr, delta, inv_R, tau = fixed_field()
        require((rr*tau.deriv()-tau+inv_R).c == (0,)*N and tau.c[1] != 0, "formal field derivation")
        j = moment_function(delta, inv_R, tau)
        require((delta*j(1, 1)+tau-1).c == (0,)*(N+1), "polynomial moment reduction")
        require((2*j(0, 2)-tau-inv_R).c == (0,)*(N+1), "angular boundary term")
        require((j(0, 1).deriv() + j(1, 2)*delta.deriv()).c == (0,)*N, "moment derivative identity")
    run("field_derivation_and_moments", field)

    def pivot():
        t = polynomial_probe(1).cut(2)
        z = Jet.constant(0, 2)
        one = z+1
        inv = inverse([[t, one], [one, one]], "fixture")
        require(inv[0][0].c == (-1, -1, -1), "pivot and inverse grades")
        try:
            inverse([[z, one], [z, t]], "fixture")
        except Singular as exc:
            require(exc.record["failed_pivot_col"] == 0 and exc.record["zero_value"] is None, "pivot record")
        else:
            raise ValueError("singular matrix accepted")
    run("exact_matrix_jet_pivoting", pivot)

    def precision():
        for j in range(ORDER+1):
            polynomial = polynomial_probe(j)
            require(all(polynomial.deriv(k).c[0] == int(k == j) for k in range(ORDER+1)), "probe factorial")
        small = Jet([0, 0])
        rejected(lambda: small.deriv(2))
        rejected(lambda: (small*polynomial_probe(1)).cut(2))
    run("jet_depth_and_factorials", precision)

    def representative():
        t = polynomial_probe(1)
        first = dict(f=1+t, h=2+t)
        second = dict(f=t, h=3-t)
        g = graph_coefficients(first, second)
        shifted = {k: second[k]+5*first[k] for k in first}
        other = graph_coefficients(first, shifted)
        require(all(g[k].c == other[k].c for k in g), "constant representative invariance")
        varying = graph_coefficients(first, {k: second[k]+t*first[k] for k in first})
        require(varying["d"].c != g["d"].c, "nonconstant representative defect")
        require(graph_action(dict(d=2+t, e=1-t), 1+t).c[0] == 2, "graph Leibniz")
    run("graph_leibniz_and_gauge", representative)

    def outcomes():
        zeros = [Q(0)]*(ORDER+1)
        require(classify(zeros)["first_nonzero_value"] is None, "complete zero vector")
        rejected(lambda: classify(zeros[:-1]))
        for sign in (-1, 1):
            v = zeros.copy()
            v[-1] = Q(sign, 3)
            require(classify(v)["first_nonzero_index"] == ORDER, "either sign at highest order")
        rejected(lambda: graph_coefficients(dict(f=polynomial_probe(0), h=polynomial_probe(1)),
                                            dict(f=polynomial_probe(0), h=polynomial_probe(1))), Singular)
        # Factor 2 in the second projection survives a nontrivial covariance map.
        o = Jet.constant(1)
        z = Jet.constant(0)
        g = inverse([[2*o, o], [o, o]], "fixture")
        require([v.c[0] for v in mv(g, [2*o, 2*z])] == [2, -2], "second projection normalization")
    run("witness_and_outcome_semantics", outcomes)
    return dict(case_count=len(cases), cases=cases)


def encode_math(value):
    if isinstance(value, Q):
        bounded(value, 32768)
        return f"{value.numerator:x}/{value.denominator:x}"
    if isinstance(value, Jet):
        return value.c
    raise TypeError(f"unsupported evidence type: {type(value).__name__}")


def publish(output, certificate):
    output.mkdir(parents=True, exist_ok=True)
    path = output/"graph-offcurve-certificate.json"
    digest = hashlib.sha256()
    size = 0
    with tempfile.NamedTemporaryFile(dir=output, prefix=".graph-", delete=False) as tmp:
        temporary = Path(tmp.name)
        try:
            encoder = json.JSONEncoder(default=encode_math, separators=(",", ":"), allow_nan=False)
            for piece in encoder.iterencode(certificate):
                data = piece.encode("ascii")
                size += len(data)
                require(size < 32*1024**2, "certificate byte cap")
                tmp.write(data)
                digest.update(data)
            tmp.write(b"\n")
            digest.update(b"\n")
            tmp.flush()
            os.fsync(tmp.fileno())
            os.link(temporary, path)
        finally:
            temporary.unlink()
    return digest.hexdigest()


def science(config_path, output):
    authorization(config_path)
    start = time.monotonic()

    def event(phase, state, output_sha256=None):
        payload = dict(phase=phase, state=state, step=int(state == "end"), of=1, unit=PHASES[phase],
                       m={}, elapsed_seconds=round(time.monotonic()-start, 6))
        if output_sha256 is not None:
            payload["output_sha256"] = output_sha256
        print("::orx:: " + json.dumps(payload, allow_nan=False), flush=True)

    def stage(name, action):
        event(name, "begin")
        try:
            result = action()
        except Singular as exc:
            require(exc.record["stage"] == name, "singularity outside deciding phase")
            event(name, "end")
            raise
        event(name, "end")
        return result

    modules, hashes, runtime = stage("input_verification", lambda: authenticate(config_path))
    shift, odd, second = (modules[k] for k in ("shift_helper", "odd_helper", "second_helper"))

    def fixtures():
        geom = second.PolarGeometry(shift)
        columns, _, _ = odd.odd_columns(shift)
        require(len(columns) == 6, "six polar columns")
        physical = [geom.physical(shift, col) for col in columns]
        return geom, physical, manufactured(geom, physical)

    geom, physical, controls = stage("manufactured_controls", fixtures)
    evidence = dict.fromkeys(EVIDENCE)
    evidence["specs"] = stage("primitive_kernels", lambda: primitive_specs(geom, physical))
    decision = dict(stage="defect_probes", operand="dense_vector", index=[], zero_value=None, failed_pivot_col=None)
    failure = None

    def local():
        ops = Operators(evidence["field_jets"])
        return ops, ops.matrices()

    def probes():
        records = [probe(ops, evidence["graph"], j) for j in range(ORDER+1)]
        return records, classify([record["value"] for record in records])

    try:
        evidence["field_jets"] = stage("field_jets", lambda: specialize(evidence["specs"]))
        ops, evidence["matrices"] = stage("local_operators", local)
        w = evidence["witness"] = stage("residual_witness", lambda: witness(ops))
        evidence["graph"] = stage("graph_coefficients", lambda: graph_coefficients(w["rho0"], w["rho1"]))
        evidence["probes"], evidence["defect"] = stage("defect_probes", probes)
        if evidence["defect"]["first_nonzero_index"] is None:
            failure = "all_coefficients_zero_at_pair"
    except Singular as exc:
        failure = "singular_formal_specialization"
        decision = exc.record
    certificate = dict(method_id=METHOD, status="passed" if failure is None else "unresolved",
                       failure_mode=failure, graph_nonidentity_certified=failure is None, point=POINT,
                       jet_grade=N, max_operator_order=ORDER, input_sha256=hashes,
                       dependency_sha256={k: h for k, (_, h) in PINS.items()},
                       dependency_commits=dict.fromkeys(PINS, BASE), runtime=runtime, controls=controls,
                       evidence=evidence, decision=decision, scope=SCOPE)
    event("final_export", "begin")
    digest = publish(output, certificate)
    event("final_export", "end", output_sha256=digest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    science(args.config, args.output)
