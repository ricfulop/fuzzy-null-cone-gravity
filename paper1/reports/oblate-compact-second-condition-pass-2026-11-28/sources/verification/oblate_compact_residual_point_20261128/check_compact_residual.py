#!/usr/bin/env python3
"""Single-radius interval certificate for the odd compact-source residual."""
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

METHOD = "n3_odd_compact_residual_point_v1"
COMMIT = "a15cfd87d6add0c71228e1d541e3b7a3a1ec7a79"
PINS = {
    "odd_helper": ("verification/oblate_odd_lapse_sign_20261128/check_odd_lapse.py",
                   "ae6e806cfce2aaf0811b85b14929c3886f1cd74f752deface86c4fce0b9ed31f"),
    "shift_helper": ("verification/oblate_shift_complement_20261128/check_shift_complement.py",
                     "d81ad66f224bec9d2301c749c9c2041f72664c159a89e4fb663b87e06caba4c3"),
    "odd_lapse_pass": ("reports/oblate-odd-lapse-sign-pass-2026-11-28/README.md",
                       "a45ba434e17e275a0dfd97cc8cbefd5219b6665b7ccecf7d9a613a61333a4769"),
    "compact_source": ("reports/oblate-compact-source-compatibility-preparation-2026-11-28/README.md",
                       "fe77943ac631124597fb53776e47f969d36a05f57d2f79c1255196e8c8d098e0"),
    "first_tangency": ("reports/oblate-odd-dirichlet-first-tangency-preparation-2026-11-28/README.md",
                       "74edde7f50a9f0c7b5d6d295ff3a07b9bd7af84e02e90208f52c09f8daf85732"),
}
POINT = dict(N=3, m=0, ell=1, r="3/2", epsilon="1/100", delta="1/225", a="1/15")
R0, EPS, DELTA, A0 = map(s.Rational, ("3/2", "1/100", "1/225", "1/15"))
TERMS, BITS = 24, 128
WEIGHTS = ("lambda_value", "lambda_slope", "V_value", "V_slope")
CONTROL_NAMES = (
    "covariant_conformal_curvature", "covariant_gauge_curvature", "density_and_mixed_factor",
    "coframe_and_fixed_epsilon_derivative", "gram_jet_and_leading_anchors",
    "validated_solve_defects", "residual_sign_and_straddle", "moment_grid_and_large_rational",
)
EVIDENCE = ("specs", "moments", "angular", "preconditioner", "solve_p", "solve_p_delta",
            "schur", "amplitudes", "result")


class InvalidEvidence(ValueError):
    pass


def require(condition, detail):
    if not condition:
        raise InvalidEvidence(detail)


def same(left, right, detail):
    require(s.cancel(left - right) == 0, detail)


def must_reject(call, detail):
    try:
        call()
    except InvalidEvidence:
        return
    raise InvalidEvidence(f"undetected control defect: {detail}")


def authenticate(config_path):
    raw = config_path.read_bytes()
    config = json.loads(raw)
    expected = {"method_id": METHOD, "point": POINT, "moment_terms": TERMS,
                "entry_rounding_bits": BITS, "python_version": "3.12", "sympy_version": "1.14.0"}
    for key, value in expected.items():
        require(json.dumps(config[key], sort_keys=True) == json.dumps(value, sort_keys=True), key)
    require(EPS/R0**2 == DELTA == A0**2, "fixed physical point")
    require(sys.version_info[:2] == (3, 12) and s.__version__ == "1.14.0", "runtime")
    pins = {key: dict(path=path, commit=COMMIT, sha256=sha) for key, (path, sha) in PINS.items()}
    require(config["dependencies"] == pins, "source bindings")
    here = Path(__file__).resolve()
    def digest(data):
        return hashlib.sha256(data).hexdigest()
    hashes = dict(config=digest(raw), checker=digest(here.read_bytes()))
    buffers = {}
    for key, (rel, expected_hash) in PINS.items():
        path = here.parents[2] / rel
        data = path.read_bytes()
        hashes[key] = digest(data)
        require(hashes[key] == expected_hash, key)
        if key in ("odd_helper", "shift_helper"):
            buffers[key] = path, data
    modules = {}
    for key, (path, data) in buffers.items():
        module = types.ModuleType("_compact_residual_" + key)
        module.__file__ = str(path)
        sys.modules[module.__name__] = module
        exec(compile(data, str(path), "exec", dont_inherit=True), module.__dict__)
        modules[key] = module
    return modules["shift_helper"], modules["odd_helper"], pins, hashes


def physical_jet(h, basis):
    """Value and fixed-epsilon radial derivative, in the coordinate coframe."""
    frame = s.diag(1, R0, R0)
    derivative = s.diag(0, 1, 1)
    value = basis.subs(h.delta, DELTA)
    radial = basis.diff(h.delta).subs(h.delta, DELTA) * (-2 * DELTA / R0)
    return (frame * value * frame,
            derivative * value * frame + frame * radial * frame + frame * value * derivative)


def curvature_rows(x, value, radial):
    """Linearized G_nn and G_rx, with increasing-r normal on the flat oblate metric."""
    d, rho, sigma = 1 - x*x, R0**2 + EPS, R0**2 + EPS*x*x
    lam, E, G = sigma/rho, sigma/d, rho*d
    A, B, P, Q = value[0, 0], value[0, 1], value[1, 1], value[2, 2]
    require(value == value.T and value[0, 2] == value[1, 2] == 0, "polar tensor block")
    v = s.cancel(B/E)
    half_trace = s.cancel((P/E + Q/G)/2)
    sx = s.cancel((radial[1, 1] - v*E.diff(x) - 2*E*v.diff(x))/(2*E)
                  - R0/sigma * (A/(2*lam) + P/E))
    sp = s.cancel((radial[2, 2] - v*G.diff(x))/(2*G) - R0/rho * (A/(2*lam) + Q/G))
    curvature = -half_trace*2*R0**2/sigma**2 - (
        Q.diff(x, 2) - G.diff(x, 2)*half_trace - G.diff(x)*half_trace.diff(x)
        - EPS*x/sigma*(Q.diff(x) - G.diff(x)*half_trace))/(rho*sigma)
    nn = R0/lam*(sx/rho + sp/sigma) - curvature/2
    rx = (-sp.diff(x) + EPS*x/sigma*sp + G.diff(x)/(2*G)*(sx-sp)
          + R0/2*(1/sigma-1/rho)*(Q/G).diff(x))
    return s.cancel(nn), s.cancel(rx)


def row_weights(x, value, radial):
    nn, rx = curvature_rows(x, value, radial)
    rho = R0**2 + EPS
    return rho*x*nn, 2*rho*(1-x*x)*rx


def fixed_terms(x, expr):
    """Only denominators proportional to (1+delta_0 x²)^k survive cancellation."""
    require(not expr.has(s.Float), "floating point integrand")
    reduced = s.cancel(expr)
    require(not reduced.has(s.I) and reduced.free_symbols <= {x}, "non-real or unbound weight")
    num, den = s.fraction(reduced)
    numerator, denominator = (s.Poly(v, x, domain=s.QQ) for v in (num, den))
    k = denominator.degree() // 2
    scale = denominator.nth(0)
    kernel = 1 + DELTA*x*x
    require(scale != 0 and denominator == s.Poly(scale*kernel**k, x, domain=s.QQ),
            "unsupported fixed-point angular denominator")
    terms = []
    for (power,), coefficient in numerator.terms():
        require(power % 2 == 0, "non-even angular integrand")
        if coefficient:
            terms.append((power//2, k, coefficient/scale))
    same(expr, sum(c*x**(2*n)/kernel**k for n, k, c in terms), "fixed integrand reconstruction")
    return terms


def curvature_specs(h, cols, labels):
    x = h.x
    curvature = []
    for label, basis in zip(labels, cols, strict=True):
        value, radial = physical_jet(h, basis)
        lv, vv = row_weights(x, value, radial)
        ls, vs = row_weights(x, s.zeros(3), value)
        curvature.append({"label": label, **{key: fixed_terms(x, expr)
                         for key, expr in zip(WEIGHTS, (lv, ls, vv, vs), strict=True)}})
    rho, sigma, d = R0**2+EPS, R0**2+EPS*x*x, 1-x*x
    beta = {"lambda": fixed_terms(x, -R0*rho*x*x*(EPS*d/sigma**2 + 2/sigma)),
            "V": fixed_terms(x, 2*R0**2*rho*d/sigma)}
    return curvature, beta


def map_weights(curvature, beta, operation):
    return ([{"label": row["label"], **{key: operation(row[key]) for key in WEIGHTS}}
             for row in curvature], {key: operation(terms) for key, terms in beta.items()})


def horner_jet(poly):
    value = derivative = s.S.Zero
    for coeff in poly:
        derivative = derivative*DELTA + value
        value = value*DELTA + coeff
    return value, derivative


def coefficient_jet(numerator, denominator):
    p, dp = horner_jet(numerator)
    q, dq = horner_jet(denominator)
    require(q != 0, "Gram coefficient pole at physical point")
    return p/q, (dp*q - p*dq)/q**2


def gram_terms(terms):
    values, jets = [], []
    for n, k, numerator, denominator in terms:
        c, dc = coefficient_jet(numerator, denominator)
        values.append((n, k, c))
        jets.append((n, k, dc))
        if k:
            jets.append((n+1, k+1, -k*c))
    return values, jets


def rounded(h, interval):
    grid = 1 << BITS
    return h.Interval(s.floor(interval.lo * grid)/grid, s.ceiling(interval.hi * grid)/grid)


def angular_evidence(h, gram, curvature, beta):
    entries = [(i, j, *gram_terms(terms)) for i, j, terms in gram]
    needed = {(n, k) for _, _, v, jet in entries for n, k, _ in v + jet}
    for terms in list(beta.values()) + [row[key] for row in curvature for key in WEIGHTS]:
        needed.update((n, k) for n, k, _ in terms)
    moments = {(n, k): h.moment_bracket_at(n, k, A0, TERMS) for n, k in sorted(needed)}

    def integral(terms):
        total = h.point_interval(0)
        for n, k, coefficient in terms:
            total = total + h.point_interval(coefficient)*moments[n, k]
        return rounded(h, total)

    value = [[None]*6 for _ in range(6)]
    jet = [[None]*6 for _ in range(6)]
    for i, j, v, dv in entries:
        value[i][j] = value[j][i] = integral(v)
        jet[i][j] = jet[j][i] = integral(dv)
    weights, betas = map_weights(curvature, beta, integral)
    return ([dict(n=int(n), k=int(k), interval=m) for (n, k), m in moments.items()],
            dict(gram=value, gram_delta=jet, curvature=weights, beta=betas))


def dot(h, a, b):
    return sum((v*w for v, w in zip(a, b, strict=True)), h.point_interval(0))


def matvec(h, matrix, vector):
    return [dot(h, row, vector) for row in matrix]


def verify_inverse(q, inv):
    require(inv*q == q*inv == s.eye(q.rows), "inverse products")


def precondition(h, matrix):
    q = s.Matrix([[v.midpoint() for v in row] for row in matrix])
    require(q == q.T, "asymmetric midpoint")
    result = dict(Q=q, Q_inverse=None, row_sum_bounds=None, eta=None)
    if q.det() == 0:
        return result, "singular_midpoint"
    inv = q.inv()
    verify_inverse(q, inv)
    bounds = []
    for i in range(q.rows):
        row = list(map(h.point_interval, inv.row(i)))
        errors = [h.point_interval(int(i == j)) - dot(h, row, col)
                  for j, col in enumerate(zip(*matrix, strict=True))]
        bounds.append(sum(v.abs_upper() for v in errors))
    eta = max(bounds)
    result.update(Q_inverse=inv, row_sum_bounds=bounds, eta=eta)
    return result, None if eta < 1 else "neumann_bound_not_strict"


def validated_solve(h, matrix, pre, rhs):
    eta = pre["eta"]
    require(eta is not None and 0 <= eta < 1, "uncertified preconditioner")
    inv = pre["Q_inverse"]
    center = list(inv*s.Matrix([v.midpoint() for v in rhs]))
    image = matvec(h, matrix, list(map(h.point_interval, center)))
    residual = [b-y for b, y in zip(rhs, image, strict=True)]
    imat = [list(map(h.point_interval, row)) for row in inv.tolist()]
    error = matvec(h, imat, residual)
    radius = max(v.abs_upper() for v in error)/(1-eta)
    solution = [rounded(h, h.Interval(y-radius, y+radius)) for y in center]
    return dict(rhs=rhs, center=center, residual=residual, preconditioned_residual=error,
                correction_radius=radius, solution=solution)


def schur_gate(g):
    require(g.lo <= g.hi, "reversed Schur interval")
    require(g.lo <= 0, "positive Schur interval contradicts certified negative sign")
    return None if g.hi < 0 else "schur_denominator_unseparated"


def solve_jet(h, angular, evidence):
    G, Gd = (angular[key] for key in ("gram", "gram_delta"))
    H, Hd = ([row[5] for row in g[:5]] for g in (G, Gd))
    block, derivative = ([row[:5] for row in g[:5]] for g in (G, Gd))
    pre, reason = precondition(h, block)
    evidence["preconditioner"] = pre
    if reason:
        return reason
    first = validated_solve(h, block, pre, H)
    p = first["solution"]
    gp = matvec(h, derivative, p)
    rhs = [rounded(h, hd - y) for hd, y in zip(Hd, gp, strict=True)]
    evidence.update(solve_p=first, solve_p_delta=validated_solve(h, block, pre, rhs))
    g = rounded(h, G[5][5] - dot(h, H, p))
    gd = rounded(h, Gd[5][5] - h.point_interval(2)*dot(h, Hd, p) + dot(h, p, gp))
    evidence["schur"] = dict(g=g, g_delta=gd)
    return schur_gate(g)


def interval_sign(ball):
    return 1 if ball.lo > 0 else -1 if ball.hi < 0 else None


def residual_evaluation(h, evidence):
    g = evidence["schur"]["g"]
    require(schur_gate(g) is None, "amplitudes require a separated negative Schur interval")
    gd = evidence["schur"]["g_delta"]
    factor = h.point_interval(4/EPS)/g
    dr_factor = h.point_interval(-2*DELTA/R0)*factor
    v = [-p for p in evidence["solve_p"]["solution"]] + [h.point_interval(1)]
    vd = [-p for p in evidence["solve_p_delta"]["solution"]] + [h.point_interval(0)]
    values = [rounded(h, factor*u) for u in v]
    slopes = [rounded(h, dr_factor*(du-u*gd/g)) for u, du in zip(v, vd, strict=True)]
    evidence["amplitudes"] = dict(value=values, radial_derivative=slopes)
    angular = evidence["angular"]
    rows = {}
    for key in ("lambda", "V"):
        total = h.point_interval(0)
        for record, u, du in zip(angular["curvature"], values, slopes, strict=True):
            total = total + record[key+"_value"]*u + record[key+"_slope"]*du
        rows[key] = rounded(h, total)
    bl, bv = angular["beta"]["lambda"], angular["beta"]["V"]
    delta_lambda = rounded(h, bv*rows["lambda"] - bl*rows["V"])
    evidence["result"] = dict(beta_lambda=bl, beta_V=bv, w_lambda=rows["lambda"], w_V=rows["V"],
                              delta_lambda=delta_lambda)
    return interval_sign(delta_lambda)


def direct_einstein(metric, variation, coords):
    """Independent linearization of the coordinate Christoffel and Ricci formulas.

    The background is flat. Specialize r only after the exterior derivatives
    of the varied connection, so these fixtures exercise the second jet.
    """
    axes = range(3)
    inverse = metric.inv()
    dinverse = -inverse*variation*inverse

    def lower(tensor, i, j, k):
        return (tensor[j, k].diff(coords[i]) + tensor[i, k].diff(coords[j])
                - tensor[i, j].diff(coords[k]))/2

    connection, change = {}, {}
    for i in axes:
        for j in axes:
            for k in axes:
                connection[k, i, j] = s.cancel(inverse[k, k]*lower(metric, i, j, k))
                change[k, i, j] = s.cancel(inverse[k, k]*lower(variation, i, j, k)
                                           + sum(dinverse[k, l]*lower(metric, i, j, l) for l in axes))

    def at_point(expr):
        return expr.subs(coords[0], R0)

    ricci = s.zeros(3)
    for i in axes:
        for j in range(i, 3):
            total = s.S.Zero
            for k in axes:
                total += at_point(change[k, i, j].diff(coords[k]) - change[k, i, k].diff(coords[j]))
                for l in axes:
                    total += (at_point(change[k, k, l])*at_point(connection[l, i, j])
                              + at_point(connection[k, k, l])*at_point(change[l, i, j])
                              - at_point(change[k, j, l])*at_point(connection[l, i, k])
                              - at_point(connection[k, j, l])*at_point(change[l, i, k]))
            ricci[i, j] = ricci[j, i] = s.cancel(total)
    trace = sum(at_point(inverse[i, i])*ricci[i, i] for i in axes)
    return (ricci - at_point(metric)*trace/2).applyfunc(s.cancel)


def covariant_controls(x):
    r, phi = s.symbols("r phi", real=True)
    coords = (r, x, phi)
    rho, sigma, d = r*r+EPS, r*r+EPS*x*x, 1-x*x
    metric = s.diag(sigma/rho, sigma/d, rho*d)
    # L_v sigma for v^r=r*x. Its mixed radial-angular entry is nonzero.
    v = r*x
    gauge = (metric.diff(r)*v).as_mutable()
    for i, coord in enumerate(coords):
        gauge[0, i] += metric[0, 0]*v.diff(coord)
        gauge[i, 0] += metric[0, 0]*v.diff(coord)
    conformal = 2*r*r*x*metric
    for tensor, pure_gauge in ((conformal, False), (gauge, True)):
        full = direct_einstein(metric, tensor, coords)
        nn, rx = curvature_rows(x, tensor.subs(r, R0), tensor.diff(r).subs(r, R0))
        same(full[0, 0], metric[0, 0].subs(r, R0)*nn, "covariant radial Einstein row")
        same(full[0, 1], rx, "covariant mixed Einstein row")
        if pure_gauge:
            require(full == s.zeros(3), "pure coordinate variation")
        else:
            require(nn != 0 and rx != 0, "conformal control lost a radial response")


def geometric_controls(h, cols):
    x, d = h.x, h.d
    rho, sigma = R0**2+EPS, R0**2+EPS*x*x
    trace_slope = s.diag(0, x/d, x*d)
    wl, wv = row_weights(x, s.zeros(3), trace_slope)
    same(wl, rho*R0*x*x/sigma**2, "radial density normalization")
    same(wv, -d, "angular slope row with integral -2/3")
    must_reject(lambda: same(wl/rho, rho*R0*x*x/sigma**2, "deleted density"), "density")
    must_reject(lambda: same(wv/2, -d, "missing mixed entry"), "symmetric contraction")
    must_reject(lambda: same(-wv, -d, "reversed mixed sign"), "mixed sign")
    # The physical V tangent has rx=r+epsilon*x²/r, while X has xx=r²*x/d.
    value, radial = physical_jet(h, cols[2])
    same(value[0, 1], R0+EPS*x*x/R0, "physical V lowering")
    correct = 1-EPS*x*x/R0**2
    same(radial[0, 1], correct, "physical V first jet")
    must_reject(lambda: same(value[0, 1]/R0, correct, "frozen-delta derivative"), "fixed epsilon")
    must_reject(lambda: same(radial[0, 1]-value[0, 1]/R0, correct, "lost coframe derivative"),
                "mixed coframe derivative")
    _, angular_jet = physical_jet(h, cols[1])
    same(angular_jet[1, 1], 2*R0*x/d, "two angular coframe factors")


def gram_controls(h, odd, gram, cols):
    x = h.x
    def recompose(terms):
        return sum(c*x**(2*n)/(1+DELTA*x*x)**k for n, k, c in terms)
    for i, j, terms in gram:
        _, jets = gram_terms(terms)
        direct = h.gram_integrand(cols[i], cols[j]).diff(h.delta).subs(h.delta, DELTA)
        same(direct, recompose(jets), f"Gram integrand derivative {i},{j}")
    round_matrix = odd.matrix_at_round(gram)
    block, cross = round_matrix[:5, :5], round_matrix[:5, 5]
    same(round_matrix[5, 5] - (cross.T*block.inv()*cross)[0], -s.Rational(64, 525),
         "accepted scaled leading Schur")
    one = (s.S.One,)
    for k in (0, 2):
        _, jets = gram_terms([(1, k, one, one)])
        same(recompose(jets), -k*x**4/(1+DELTA*x*x)**(k+1), "kernel derivative")
    must_reject(lambda: coefficient_jet(one, (s.S.One, -DELTA)), "scalar denominator pole")
    must_reject(lambda: fixed_terms(x, 1/(1+DELTA*x)), "unsupported angular denominator")
    must_reject(lambda: fixed_terms(x, s.I*DELTA/(1+DELTA*x*x)), "false rational zero")


def solve_controls(h):
    b = h.point_interval
    matrix = [[b(-2), b(1)], [b(1), b(3)]]
    pre, reason = precondition(h, matrix)
    require(reason is None, "indefinite solve")
    must_reject(lambda: verify_inverse(pre["Q"], -pre["Q_inverse"]), "wrong inverse")
    p = validated_solve(h, matrix, pre, [b(0), b(7)])["solution"]
    require(p == [b(1), b(2)], "known indefinite solution")
    # h'=(4,1), G'=diag(1,-1) gives right side (3,3).
    rhs = [b(4)-p[0], b(1)+p[1]]
    derivative = validated_solve(h, matrix, pre, rhs)["solution"]
    for exact, ball in zip(map(s.Rational, ("-6/7", "9/7")), derivative, strict=True):
        require(ball.lo <= exact <= ball.hi, "known first-jet solution")
    # Uncertain 1x1 matrix: both extremal true solutions must be enclosed.
    uncertain = [[h.Interval(s.Rational(3, 2), s.Rational(5, 2))]]
    pre, reason = precondition(h, uncertain)
    require(reason is None, "uncertain-system control")
    rec = validated_solve(h, uncertain, pre, [b(1)])
    require(rec["correction_radius"] == s.Rational(1, 6), "residual amplification")
    bound = rec["solution"][0]
    require(bound.lo <= s.Rational(2, 5) < s.Rational(2, 3) <= bound.hi, "correction enclosure")
    for lo, hi, wanted in ((-1, 1, "singular_midpoint"), (0, 2, "neumann_bound_not_strict")):
        invalid, reason = precondition(h, [[h.Interval(s.Integer(lo), s.Integer(hi))]])
        require(reason == wanted, wanted)
        must_reject(lambda: validated_solve(h, matrix, invalid, rhs), "solve without a strict inverse")
    must_reject(lambda: schur_gate(b(1)), "positive Schur contradicts pinned theorem")
    must_reject(lambda: schur_gate(types.SimpleNamespace(lo=-1, hi=-2)), "reversed Schur endpoints")
    require(schur_gate(b(-1)) is None and schur_gate(h.Interval(-s.S.One, s.S.Zero))
            == "schur_denominator_unseparated", "Schur separation")


def controls(h, odd, gram, cols):
    covariant_controls(h.x)
    geometric_controls(h, cols)
    gram_controls(h, odd, gram, cols)
    solve_controls(h)
    for lo, hi, wanted in ((-2, -1, -1), (1, 2, 1), (0, 0, None), (-1, 1, None), (0, 1, None)):
        require(interval_sign(h.Interval(s.Integer(lo), s.Integer(hi))) == wanted, "residual sign guard")
    odd.moment_controls(h)
    for q in map(s.Rational, ("1/3", "-2/3", "-3/8", "0")):
        ball = rounded(h, h.point_interval(q))
        grid = 1 << BITS
        require(ball.lo*grid == s.floor(q*grid) and ball.hi*grid == s.ceiling(q*grid),
                "128-bit outward rounding")
    return {"case_count": len(CONTROL_NAMES),
            "cases": [{"name": name, "passed": True} for name in CONTROL_NAMES]}


def json_values(h, obj):
    if isinstance(obj, h.Interval):
        return obj.text()
    if isinstance(obj, MatrixBase):
        return h.matrix_text(obj)
    if isinstance(obj, s.Rational):
        return h.rational_text(obj)
    if isinstance(obj, list):
        return [json_values(h, item) for item in obj]
    if isinstance(obj, dict):
        return {key: json_values(h, value) for key, value in obj.items()}
    return obj


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    started = time.monotonic()
    print('::orx:: {"phase":"input_verification","state":"begin","step":0,"of":1,'
          '"unit":"input","m":{},"elapsed_seconds":0}', flush=True)
    h, odd, pins, hashes = authenticate(args.config)
    progress = h.Progress()
    progress.started = started
    progress.event("input_verification", "end", "input", dependency_count=len(pins))

    progress.event("gram_specs", "begin", "entry")
    cols, _, _ = odd.odd_columns(h)
    gram = odd.normalized_specs(h, cols)
    require(len(gram) == 21 and len(cols) == len(odd.LABELS) == 6, "Gram dimensions")
    gram_export = odd.export_specs(h, gram)
    progress.event("gram_specs", "end", "entry", gram_entry_count=len(gram))
    progress.event("curvature_specs", "begin", "entry")
    curvature, beta = curvature_specs(h, cols, odd.LABELS)
    def export_terms(terms):
        return [dict(n=int(n), k=int(k), coefficient=h.rational_text(c)) for n, k, c in terms]
    weights_export, beta_export = map_weights(curvature, beta, export_terms)
    evidence = dict.fromkeys(EVIDENCE)
    evidence["specs"] = dict(gram=gram_export, curvature=weights_export, beta=beta_export)
    progress.event("curvature_specs", "end", "entry", curvature_weight_count=24)
    progress.event("manufactured_controls", "begin", "control")
    cases = controls(h, odd, gram, cols)
    progress.event("manufactured_controls", "end", "control", manufactured_case_count=cases["case_count"])
    progress.event("moment_enclosures", "begin", "moment")
    reason = sign = None
    try:
        evidence["moments"], evidence["angular"] = angular_evidence(h, gram, curvature, beta)
    except h.EnclosureUndecided as error:
        if error.reason != "moment_tail_inconclusive":
            raise
        reason = error.reason
    if reason is None and evidence["angular"]["beta"]["V"].lo <= 0:
        reason = "beta_V_unseparated"
    progress.event("moment_enclosures", "end", "moment", moment_count=len(evidence["moments"] or []))
    if reason is None:
        progress.event("validated_solves", "begin", "solve")
        reason = solve_jet(h, evidence["angular"], evidence)
        progress.event("validated_solves", "end", "solve", solve_count=2 if evidence["solve_p_delta"] else 0)
    if reason is None:
        progress.event("residual_evaluation", "begin", "point")
        sign = residual_evaluation(h, evidence)
        if sign is None:
            reason = "delta_lambda_unseparated"
        progress.event("residual_evaluation", "end", "point")
    passed = reason is None
    result = {
        "method_id": METHOD, "point": POINT, "moment_terms": TERMS, "entry_rounding_bits": BITS,
        "dependencies": pins, "input_sha256": hashes, "labels": odd.LABELS,
        "runtime": {"python_version": platform.python_version(), "sys_version": sys.version,
                    "python_version_info": dict(zip(("major", "minor", "micro"), sys.version_info[:3])),
                    "python_executable": sys.executable, "sympy_version": s.__version__},
        "status": "passed" if passed else "unresolved", "failure_mode": reason,
        "point_residual_nonzero_certified": passed, "delta_lambda_sign": sign,
        "manufactured_controls": cases, "evidence": json_values(h, evidence),
        "scope": {"odd_sector_only": True, "single_point_only": True,
                  "automatic_compatibility_established": False, "invariant_domain_established": False,
                  "physical_inverse_norm_bound_established": False, "final_Dirac_classification_established": False,
                  "physical_DOF_count_established": False},
    }
    progress.event("final_export", "begin", "file")
    output_hash = h.atomic_write_json(args.output, result)
    progress.event("final_export", "end", "file", output_sha256=output_hash)


if __name__ == "__main__":
    main()
