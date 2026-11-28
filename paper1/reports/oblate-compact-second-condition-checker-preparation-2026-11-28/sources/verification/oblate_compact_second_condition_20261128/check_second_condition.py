"""One-point compact second-condition Wronskian. Run only in the frozen child."""
import argparse
from functools import cache
import hashlib
import json
from math import comb, factorial
from pathlib import Path
import platform
import sys
import time
import types

import sympy as s
from sympy.polys.fields import field


METHOD = "n3_odd_compact_second_condition_wronskian_v1"
COMMIT = "8d4b6f8d89f6b4a490697ce5266a9f44aeffb7a2"
PINS = {
    "shift_helper": ("verification/oblate_shift_complement_20261128/check_shift_complement.py",
                     "d81ad66f224bec9d2301c749c9c2041f72664c159a89e4fb663b87e06caba4c3"),
    "odd_helper": ("verification/oblate_odd_lapse_sign_20261128/check_odd_lapse.py",
                   "ae6e806cfce2aaf0811b85b14929c3886f1cd74f752deface86c4fce0b9ed31f"),
    "point_helper": ("verification/oblate_compact_residual_point_20261128/check_compact_residual.py",
                     "38e24371672aaa7ea79dd29967e06c761d12c3e80e880aec8e15b19fc17dc6b6"),
    "point_pass": ("reports/oblate-compact-residual-point-pass-2026-11-28/README.md",
                   "1220f66dfa2a7f85c7a620662e422a4f1a81732af60f0de1a49eb14ec200c888"),
    "time_jet": ("reports/oblate-compact-time-jet-preparation-2026-11-28/README.md",
                 "565f7a164e46d95187d3f85d4bcfef322d328a28984a182c1f976fe37a766f7d"),
    "compact_source": ("reports/oblate-compact-source-compatibility-preparation-2026-11-28/README.md",
                       "fe77943ac631124597fb53776e47f969d36a05f57d2f79c1255196e8c8d098e0"),
}
R0, EPS, DELTA = map(s.Rational, ("3/2", "1/100", "1/225"))
POINT = dict(N=3, m=0, ell=1, r="3/2", epsilon="1/100", delta="1/225", a="1/15")
TERMS, BITS = 24, 128
CONTROL_NAMES = (
    "fixed_epsilon_frame_taylor", "full_einstein_conformal_and_gauge",
    "radial_gauss_codazzi_and_principal_rows", "dewitt_dual_density_and_projection_factor",
    "gram_and_stencil_taylor_product", "validated_taylor_solves",
    "homogeneous_shift_and_wronskian_sign", "moment_grid_and_large_rational",
)
EVIDENCE = ("specs", "moments", "angular", "preconditioner", "solve_a0", "f0", "residual0",
            "solve_a1", "f1", "residual1", "omega")
SCOPE = dict(odd_sector_only=True, single_point_only=True, automatic_second_compatibility_established=False,
             nonzero_all_orders_data_established=False, invariant_domain_established=False,
             well_posed_evolution_established=False, final_Dirac_classification_established=False,
             physical_DOF_count_established=False)
POLAR = ((0, 0), (0, 1), (1, 1), (2, 2))


def require(check, detail):
    if not check:
        raise ValueError(detail)


def authenticate(config_path):
    raw = config_path.read_bytes()
    config = json.loads(raw)
    pins = {key: dict(path=path, commit=COMMIT, sha256=sha) for key, (path, sha) in PINS.items()}
    for key, wanted in dict(method_id=METHOD, point=POINT, moment_terms=TERMS, entry_rounding_bits=BITS,
                            dependencies=pins, python_version="3.12", sympy_version="1.14.0").items():
        require(json.dumps(config[key], sort_keys=True) == json.dumps(wanted, sort_keys=True), key)
    require(sys.version_info[:2] == (3, 12) and s.__version__ == "1.14.0", "child runtime")
    require(EPS/R0**2 == DELTA == s.Rational(1, 15)**2, "physical point")
    here = Path(__file__).resolve()
    hashes = {key: hashlib.sha256(data).hexdigest()
              for key, data in (("config", raw), ("checker", here.read_bytes()))}
    buffers = {}
    for key, (rel, sha) in PINS.items():
        path = here.parents[2] / rel
        data = path.read_bytes()
        hashes[key] = hashlib.sha256(data).hexdigest()
        require(hashes[key] == sha, key)
        if key.endswith("_helper"):
            buffers[key] = path, data
    modules = {}
    for key, (path, data) in buffers.items():
        mod = types.ModuleType("_second_condition_" + key)
        mod.__file__ = str(path)
        sys.modules[mod.__name__] = mod
        exec(compile(data, str(path), "exec", dont_inherit=True), mod.__dict__)
        modules[key] = mod
    return modules["shift_helper"], modules["odd_helper"], modules["point_helper"], pins, hashes


class PolarGeometry:
    """Physical coordinate components (rr,rx,xx,phiphi), in QQ(r,x) at fixed epsilon."""

    def __init__(self, h):
        self.rs = s.Symbol("r", positive=True)
        self.field, self.r, self.x = field((self.rs, h.x), s.QQ)
        r, x = self.r, self.x
        self.rho, self.sigma, self.d = r*r + self.field(EPS), r*r + x*x*self.field(EPS), 1-x*x
        self.density = self.sigma / r**2
        self.metric = (self.sigma/self.rho, self.field.zero, self.sigma/self.d, self.rho*self.d)
        A, _, E, G = self.metric
        self.inv = (1/A, 1/E)
        self.log_circle = (G.diff(r)/(2*G), G.diff(x)/(2*G))
        self.lower = self.connection_lower(self.metric, self.derivative(0))

    def derivative(self, ell):
        # Coefficient of u^(ell) in partial_r^nr partial_x^nx [u(r) b(r,x)].
        @cache
        def differentiate(b, nr, nx):
            if nr < ell:
                return self.field.zero
            out = b
            for _ in range(nr-ell):
                out = out.diff(self.r)
            for _ in range(nx):
                out = out.diff(self.x)
            return comb(nr, ell)*out
        return differentiate

    @staticmethod
    def connection_lower(tensor, diff):
        def partial(axis, i, j):
            return diff(tensor[i+j], int(axis == 0), int(axis == 1))
        return {(k, a, b): (partial(a, b, k)+partial(b, a, k)-partial(k, a, b))/2
                for k in range(2) for a in range(2) for b in range(2)}

    def physical(self, h, column):
        require(column == column.T and column[0, 2] == column[1, 2] == 0, "polar symmetry")
        # Restore S_r B(epsilon/r^2) S_r before taking *any* r derivative.
        return tuple(self.field.from_expr(column[i, j].subs(h.delta, EPS/self.rs**2))
                     * self.r**(int(i != 0)+int(j != 0)) for i, j in POLAR)

    def positive(self, t, u):
        A, _, E, G = self.metric
        return self.density*(t[0]*u[0]/A**2 + 2*t[1]*u[1]/(A*E)
                             + t[2]*u[2]/E**2 + t[3]*u[3]/G**2)

    def trace(self, u):
        return sum(u[i]/self.metric[i] for i in (0, 2, 3))

    def gram(self, u, v):
        return self.positive(u, v) - self.density*self.trace(u)*self.trace(v)

    def einstein(self, tensor, ell=0):
        """Coefficient of u^(ell) in the full covariant linearized Einstein tensor of u B."""
        diff = self.derivative(ell)
        A, _, E, G = self.metric
        l = tensor[3]/(2*G)  # variation of log(sqrt(g_phiphi))
        lower = self.lower
        dlower = self.connection_lower(tensor, diff)
        inv = self.inv
        dinv = [[-inv[i]*diff(tensor[i+j], 0, 0)*inv[j] for j in range(2)] for i in range(2)]
        dh = {}
        for a, b in ((0, 0), (0, 1), (1, 1)):
            nr = int(a == 0)+int(b == 0)
            value = diff(l, nr, 2-nr)
            for c in range(2):
                dc = inv[c]*dlower[c, a, b] + sum(dinv[c][m]*lower[m, a, b] for m in range(2))
                value -= inv[c]*lower[c, a, b]*diff(l, int(c == 0), int(c == 1))
                value -= dc*self.log_circle[c]
            value += (self.log_circle[a]*diff(l, int(b == 0), int(b == 1))
                      + self.log_circle[b]*diff(l, int(a == 0), int(a == 1)))
            dh[a, b] = value

        # Base sectional curvature: vary R_rxrx; the background base is flat.
        dR = diff(tensor[1], 1, 1) - (diff(tensor[0], 0, 2)+diff(tensor[2], 2, 0))/2
        for i in range(2):
            dR += inv[i]*(2*lower[i, 0, 1]*dlower[i, 0, 1]
                          - dlower[i, 0, 0]*lower[i, 1, 1] - lower[i, 0, 0]*dlower[i, 1, 1])
            for j in range(2):
                dR += dinv[i][j]*(lower[i, 0, 1]*lower[j, 0, 1] - lower[i, 0, 0]*lower[j, 1, 1])
        return A/E*dh[1, 1], -dh[0, 1], E/A*dh[0, 0], -G*dR/(A*E)


class TaylorWeights:
    """Ordinary power-series coefficients at r0 as exact univariate rational functions."""
    def __init__(self, x):
        self.field, self.x = field((x,), s.QQ)
        self.center = s.QQ.convert(R0)
        self.kernel = 1 + self.x**2 * self.field(DELTA)

    def polynomial(self, poly, order):
        coefficients = [{} for _ in range(order+1)]
        for (r_power, x_power), coeff in poly.items():
            for j in range(min(r_power, order)+1):
                dest = coefficients[j]
                key = (x_power,)
                dest[key] = dest.get(key, s.QQ.zero) + coeff*comb(r_power,j)*self.center**(r_power-j)
        return [self.field.new(self.field.ring.from_dict(dest)) for dest in coefficients]

    def jet(self, value, order):
        num = self.polynomial(value.numer, order)
        den = self.polynomial(value.denom, order)
        require(den[0] != 0, "radial specialization pole")
        out = []
        for j in range(order+1):
            out.append((num[j]-sum(den[i]*out[j-i] for i in range(1,j+1)))/den[0])
        return out

    @cache
    def moment_terms(self, value):
        if not value:
            return []
        den = value.denom
        k = den.degree()//2
        const = den.get((0,), s.QQ.zero)
        require(const and not (self.field.new(den)-self.field(const)*self.kernel**k), "angular denominator")
        terms = []
        polynomial = self.field.ring.zero
        for (power,), coeff in sorted(value.numer.items()):
            require(power % 2 == 0, "odd angular power")
            terms.append((power//2, k, s.QQ.to_sympy(coeff/const)))
            polynomial[(power,)] = coeff/const
        require(not (self.field.new(polynomial)/self.kernel**k-value), "fixed integrand reconstruction")
        return terms


def geometric_weights(h, odd, progress):
    progress.event("gram_jets", "begin", "entry")
    geom, conv = PolarGeometry(h), TaylorWeights(h.x)
    cols, _, _ = odd.odd_columns(h)
    require(len(cols) == len(odd.LABELS) == 6, "six columns")
    physical = [geom.physical(h, col) for col in cols]
    gram = [[] for _ in range(5)]
    for i, left in enumerate(physical):
        for right in physical[i:]:
            for j, value in enumerate(conv.jet(geom.gram(left, right), 4)):
                gram[j].append(conv.moment_terms(value))
    progress.event("gram_jets", "end", "entry", gram_jet_count=105)
    progress.event("einstein_stencils", "begin", "entry")
    raw, stencil = [], []
    for ell in range(3):
        images = [geom.einstein(tensor, ell) for tensor in physical]
        raw.append(images)
        grades = [[[] for _ in physical] for _ in range(3)]
        for i, left in enumerate(physical):
            for image in images:
                weight = geom.positive(left, image)
                if ell == 2 and i in (0, 2):
                    require(not weight, "second radial derivative in radial Einstein row")
                for j, value in enumerate(conv.jet(weight, 2)):
                    grades[j][i].append(conv.moment_terms(value))
        stencil.append(grades)
    r, x = geom.r, geom.x
    beta_functions = {"lambda": -r*geom.rho*x**2*(geom.field(EPS)*geom.d/geom.sigma**2 + 2/geom.sigma),
                      "V": 2*r*r*geom.rho*geom.d/geom.sigma}
    beta = {key: list(map(conv.moment_terms, conv.jet(value, 1))) for key, value in beta_functions.items()}
    progress.event("einstein_stencils", "end", "entry", stencil_jet_count=324)
    return dict(gram=gram, stencil=stencil, beta=beta), (geom, conv, cols, physical, raw)


def map_specs(specs, fn):
    return {
        "gram": [[fn(terms) for terms in grade] for grade in specs["gram"]],
        "stencil": [[[[fn(terms) for terms in row] for row in grade] for grade in coefficient]
                    for coefficient in specs["stencil"]],
        "beta": {key: [fn(terms) for terms in grades] for key, grades in specs["beta"].items()},
    }


def angular_moments(h, point, specs):
    needed = set()
    def collect(terms):
        needed.update((n, k) for n, k, _ in terms)
    map_specs(specs, collect)
    moments = {(n, k): h.moment_bracket_at(n, k, s.Rational(1, 15), TERMS) for n, k in sorted(needed)}

    def integrate(terms):
        total = h.point_interval(0)
        for n, k, coefficient in terms:
            total += h.point_interval(coefficient)*moments[n, k]
        return point.rounded(h, total)

    angular = map_specs(specs, integrate)
    matrices = []
    for upper in angular["gram"]:
        matrix = [[None]*6 for _ in range(6)]
        for (i, j), ball in zip(((i, j) for i in range(6) for j in range(i, 6)), upper, strict=True):
            matrix[i][j] = matrix[j][i] = ball
        matrices.append(matrix)
    angular["gram"] = matrices
    records = [dict(n=int(n), k=int(k), interval=ball) for (n, k), ball in moments.items()]
    return records, angular


def solve_series(h, point, gram, pre, forcing):
    records = []
    for j, source in enumerate(forcing):
        rhs = source.copy()
        for i in range(1, j+1):
            image = point.matvec(h, gram[i], records[j-i]["solution"])
            rhs = [v-y for v, y in zip(rhs, image, strict=True)]
        rhs = [point.rounded(h, v) for v in rhs]
        records.append(point.validated_solve(h, gram[0], pre, rhs))
    return records


def apply_stencil(h, point, stencil, solutions, grades, rows, derivative_orders):
    output = []
    for j in range(grades):
        grade = []
        for row in rows:
            value = h.point_interval(0)
            for ell in derivative_orders:
                for i in range(j+1):
                    order = j-i+ell
                    multiple = factorial(order)//factorial(j-i)
                    value += (h.point_interval(multiple)
                              * point.dot(h, stencil[ell][i][row], solutions[order]))
            grade.append(point.rounded(h, value))
        output.append(grade)
    return output


def product1(a, b):
    return [a[0]*b[0], a[0]*b[1]+a[1]*b[0]]


def residual(h, point, f, beta, vector_index):
    weights = {}
    for name, exponent, idx in (("w_lambda", 2, 0), ("w_V", 3, vector_index)):
        factor = list(map(h.point_interval, (R0**exponent, exponent*R0**(exponent-1))))
        weights[name] = [point.rounded(h, v) for v in product1(factor, [f[0][idx], f[1][idx]])]
    left = product1(beta["V"], weights["w_lambda"])
    right = product1(beta["lambda"], weights["w_V"])
    weights["delta_lambda"] = [point.rounded(h, x-y) for x, y in zip(left, right, strict=True)]
    return weights


def old_band(ball):
    lo, hi = s.Rational(-5292, 1000), s.Rational(-5291, 1000)
    require(ball.hi > lo and ball.lo < hi, "first residual contradicts the archived open band")
    if ball.lo <= lo or ball.hi >= hi:
        return "old_delta0_unseparated"
    return None


def projection_rhs(h, f):
    return [[h.point_interval(2)*v for v in grade] for grade in f]


def wronskian(h, point, first, second):
    return point.rounded(h, first[0]*second[1]-first[1]*second[0])


def make_controls(h, odd, point, geometry):
    geom, conv, cols, physical, images = geometry
    r, x = geom.r, geom.x
    center = s.QQ.convert(R0)
    def at(value):
        return value.evaluate(r, center).as_expr()
    def same(lhs, rhs, detail):
        require(s.cancel(lhs-rhs) == 0, detail)
    def case(name, test):
        require(name == CONTROL_NAMES[len(cases)], "control order")
        test()
        cases.append(dict(name=name, passed=True))
    cases = []

    def frame():
        for col, restored in zip(cols, physical, strict=True):
            value, radial = point.physical_jet(h, col)
            for k, ij in enumerate(POLAR):
                same(at(restored[k]), value[ij], "coframe value")
                same(at(restored[k].diff(r)), radial[ij], "fixed-epsilon coframe derivative")
        # C_rx = -r x^2 and V_rx = r(1+epsilon x^2/r^2);
        # freezing the frame or the deformation fails these exact identities.
        require(not (physical[5][1].diff(r)+x*x), "mixed frame derivative")
        require(not (physical[2][1].diff(r) - (1-geom.field(EPS)*x*x/r**2)),
                "fixed-epsilon derivative of V")
    case("fixed_epsilon_frame_taylor", frame)

    def covariant():
        rs, xs, phi = geom.rs, h.x, s.Symbol("phi", real=True)
        coords = rs, xs, phi
        metric = s.diag(*(geom.metric[i].as_expr() for i in (0, 2, 3)))
        v = rs*xs
        gauge = (metric.diff(rs)*v).as_mutable()
        for i, coord in enumerate(coords):
            gauge[0, i] += metric[0, 0]*v.diff(coord)
            gauge[i, 0] += metric[0, 0]*v.diff(coord)
        anisotropic = s.diag(0, (rs-R0)**2*xs/(1-xs**2), 0)
        for tensor in (2*rs**2*xs*metric, gauge, anisotropic):
            expected = point.direct_einstein(metric, tensor, coords)
            current = geom.einstein(tuple(geom.field.from_expr(tensor[ij]) for ij in POLAR))
            for component, ij in zip(current, POLAR, strict=True):
                same(at(component), expected[ij], "unreversed full Einstein component")
            if tensor is gauge:
                require(not any(current), "pure Lie variation has curvature")
            elif tensor is anisotropic:
                require(expected[2, 2] != 0, "pure second radial jet lost its angular curvature")
            else:
                require(all(current), "conformal fixture must exercise all four polar components")
    case("full_einstein_conformal_and_gauge", covariant)

    def radial():
        for j, col in enumerate(cols):
            value, radial = point.physical_jet(h, col)
            for ell, args in enumerate(((value, radial), (s.zeros(3), value))):
                for row, exponent, expected in zip((0, 2), (2, 3), point.row_weights(h.x, *args), strict=True):
                    same(R0**exponent*at(geom.positive(physical[row], images[ell][j])), expected,
                         "Gauss-Codazzi physical covector")
            require(not images[2][j][0] and not images[2][j][1], "radial principal component")
        # Vanishing metric value, U'_AB=x q_AB. The rx row is -1/(2 rho).
        anchored = geom.einstein((geom.field.zero, geom.field.zero, x/geom.d, x*geom.d), 1)
        require(not (anchored[1]+1/(2*geom.rho)), "mixed curvature sign and factor")
    case("radial_gauss_codazzi_and_principal_rows", radial)

    def dual():
        left = tuple(u+v for u,v in zip(physical[0], physical[2], strict=True))
        ein = geom.einstein(tuple(2*r*r*x*g for g in geom.metric))
        dual_tensor = tuple(e-g*geom.trace(ein)/2 for e,g in zip(ein, geom.metric, strict=True))
        weight = geom.positive(left, ein)
        require(not (weight-geom.gram(left, dual_tensor)), "DeWitt inverse trace coefficient")
        require(weight and weight*(1-geom.density) and geom.positive(physical[2], ein),
                "density or mixed-factor control degenerated")
        require(geom.gram(left, ein)-weight, "unreversed DeWitt contraction accepted")
        b = h.point_interval
        require(projection_rhs(h, [[b(-3), b(4)]]) == [[b(-6), b(8)]], "second projection scale")
    case("dewitt_dual_density_and_projection_factor", dual)

    def taylor():
        # Independent symbolic fixed-epsilon derivatives for one nonconstant Gram.
        original = h.gram_integrand(cols[2], cols[2]).subs(h.delta, EPS/geom.rs**2)
        for j, coeff in enumerate(conv.jet(geom.gram(physical[2], physical[2]), 4)):
            same(coeff.as_expr(), original.diff(geom.rs, j).subs(geom.rs, R0)/factorial(j),
                 "normalized radial Gram grade")
        # For a nonconstant amplitude compare full tensor response, before angular integration.
        amp = 1+r+r**3
        for j in (1, 3, 5):
            direct = geom.einstein(tuple(amp*v for v in physical[j]))
            for k in range(4):
                assembled = sum(a*images[ell][j][k] for ell, a in enumerate(
                    (amp, amp.diff(r), amp.diff(r).diff(r))))
                require(not (assembled-direct[k]), "Einstein product stencil")
        # Ordinary second derivatives acting on Taylor coefficients: (tu'')_2=6u_3.
        b = h.point_interval
        st = [[[[b(int(ell == 2 and j == 1))]] for j in range(3)] for ell in range(3)]
        out = apply_stencil(h, point, st, [[b(v)] for v in (1, 2, 3, 5, 7)],
                            3, (0,), range(3))
        require(out == [[b(0)], [b(6)], [b(30)]], "stencil derivative factorial")
    case("gram_and_stencil_taylor_product", taylor)

    def solves():
        point.solve_controls(h)
        b = h.point_interval
        gram = [[[b(v)]] for v in (1, 2, -3, 4, 5)]
        expected = (2, -3, 0, 1, 7)
        forcing = [[sum((gram[i][0][0]*b(expected[j-i]) for i in range(j+1)), b(0))]
                   for j in range(5)]
        pre, reason = point.precondition(h, gram[0])
        require(reason is None, "manufactured inverse")
        records = solve_series(h, point, gram, pre, forcing)
        require([rec["solution"] for rec in records] == [[b(v)] for v in expected], "lower-grade solves")
    case("validated_taylor_solves", solves)

    def homogeneous():
        b = h.point_interval
        first, second = [b(2), b(3)], [b(-1), b(5)]
        def omega(y):
            return wronskian(h, point, first, y)
        shifted = [v+b(7)*u for v,u in zip(second, first, strict=True)]
        require(omega(shifted) == omega(second) == b(13), "constant representative change")
        require(omega([shifted[0],shifted[1]+first[0]]) == b(17), "nonconstant shift defect")
        require(point.interval_sign(omega([-v for v in second])) == -1
                and point.interval_sign(omega(second)) == 1 and point.interval_sign(omega(first)) is None,
                "either strict sign or unresolved")
        require(old_band(b(s.Rational(-10583,2000))) is None and old_band(
            h.Interval(s.Rational(-5292,1000), s.Rational(-10583,2000))) == "old_delta0_unseparated",
            "old point band edges")
        try:
            old_band(b(s.Rational(-5291,1000)))
        except ValueError:
            pass
        else:
            raise ValueError("old point contradiction accepted")
    case("homogeneous_shift_and_wronskian_sign", homogeneous)

    def moments():
        odd.moment_controls(h)
        for v in map(s.Rational, ("-2/3", "1/3", "-1/8")):
            ball = point.rounded(h, h.point_interval(v))
            grid = 1 << BITS
            require(ball.lo == s.floor(v*grid)/grid and ball.hi == s.ceiling(v*grid)/grid, "128-bit endpoints")
    case("moment_grid_and_large_rational", moments)
    return {"case_count": len(cases), "cases": cases}


def run_point(h, point, specs, evidence, progress):
    progress.event("moment_enclosures", "begin", "moment")
    reason = None
    try:
        evidence["moments"], evidence["angular"] = angular_moments(h, point, specs)
    except h.EnclosureUndecided as exc:
        if exc.reason != "moment_tail_inconclusive":
            raise
        reason = exc.reason
    progress.event("moment_enclosures", "end", "moment", moment_count=len(evidence["moments"] or []))
    if reason:
        return reason, None
    angular = evidence["angular"]
    gram, stencil, beta = angular["gram"], angular["stencil"], angular["beta"]
    if beta["V"][0].lo <= 0:
        return "beta_V_unseparated", None

    progress.event("first_projection", "begin", "solve")
    pre, reason = point.precondition(h, gram[0])
    evidence["preconditioner"] = pre
    if reason:
        progress.event("first_projection", "end", "solve", solve_count=0)
        return reason, None
    forcing = [[h.point_interval(0) for _ in range(6)] for _ in range(5)]
    forcing[0][-1] = h.point_interval(4/EPS)
    records = solve_series(h, point, gram, pre, forcing)
    evidence["solve_a0"] = records
    progress.event("first_projection", "end", "solve", solve_count=len(records))

    progress.event("first_curvature", "begin", "point")
    f0 = apply_stencil(h, point, stencil, [rec["solution"] for rec in records], 3, range(6), range(3))
    evidence["f0"] = f0
    first = residual(h, point, f0, beta, 2)
    evidence["residual0"] = first
    reason = old_band(first["delta_lambda"][0])
    progress.event("first_curvature", "end", "point")
    if reason:
        return reason, None

    progress.event("second_projection", "begin", "solve")
    records = solve_series(h, point, gram, pre, projection_rhs(h, f0))
    evidence["solve_a1"] = records
    progress.event("second_projection", "end", "solve", solve_count=len(records))
    progress.event("wronskian", "begin", "point")
    f1 = apply_stencil(h, point, stencil, [rec["solution"] for rec in records], 2, (0, 2), range(2))
    evidence["f1"] = f1
    second = residual(h, point, f1, beta, 1)
    evidence["residual1"] = second
    omega = wronskian(h, point, first["delta_lambda"], second["delta_lambda"])
    evidence["omega"] = omega
    sign = point.interval_sign(omega)
    progress.event("wronskian", "end", "point")
    return ("omega_unseparated", None) if sign is None else (None, sign)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    started = time.monotonic()
    print('::orx:: {"phase":"input_verification","state":"begin","step":0,"of":1,'
          '"unit":"input","m":{},"elapsed_seconds":0}', flush=True)
    h, odd, point, pins, hashes = authenticate(args.config)
    progress = h.Progress()
    progress.started = started
    progress.event("input_verification", "end", "input", dependency_count=len(pins))
    specs, geometry = geometric_weights(h, odd, progress)
    progress.event("manufactured_controls", "begin", "control")
    cases = make_controls(h, odd, point, geometry)
    progress.event("manufactured_controls", "end", "control", manufactured_case_count=cases["case_count"])
    evidence = dict.fromkeys(EVIDENCE)
    def export(terms):
        return [dict(n=int(n), k=int(k), coefficient=h.rational_text(c)) for n, k, c in terms]
    evidence["specs"] = map_specs(specs, export)
    reason, sign = run_point(h, point, specs, evidence, progress)
    passed = reason is None
    result = {
        "method_id": METHOD, "point": POINT, "moment_terms": TERMS, "entry_rounding_bits": BITS,
        "dependencies": pins, "input_sha256": hashes, "labels": odd.LABELS,
        "runtime": {"python_version": platform.python_version(), "sys_version": sys.version,
                    "python_version_info": dict(zip(("major", "minor", "micro"), sys.version_info[:3])),
                    "python_executable": sys.executable, "sympy_version": s.__version__},
        "status": "passed" if passed else "unresolved", "failure_mode": reason,
        "second_condition_independence_certified": passed, "omega_sign": sign,
        "manufactured_controls": cases, "scope": SCOPE, "evidence": point.json_values(h, evidence),
    }
    progress.event("final_export", "begin", "file")
    output_hash = h.atomic_write_json(args.output, result)
    progress.event("final_export", "end", "file", output_sha256=output_hash)


if __name__ == "__main__":
    main()
