#!/usr/bin/env python3
"""Paper I Part 1 (Gravitational constraints) closure audit & fast certified
nonzero-momentum / higher-order compact time-jet calculation.

Scope and strict isolation:
  - Read-only reference to PR #20 frozen verification modules and certificates
    under the sibling `paper1/` directory.
  - Does NOT rerun slow 900s stationary DAE scripts.
  - Strictly distinguishes Paper I's original unreduced N=3,4 coefficient-Galerkin
    bulk action from Paper II's reduction-first regulator.

New certified calculations at N=3, m=0, ell=1 odd polar sector, eps=1/100, r0=3/2:
  1. Exact 128-bit rational-interval replay extending PR #20's local 6-column tensor
     recursion one order further to j=2, reproducing PR #20's Delta_0(3/2) and
     Omega_01(3/2) and certifying the 3x3 Wronskian W_3(Delta_0, Delta_1, Delta_2)(3/2) > 0.
  2. Independent direct differential-operator assembly (W, D_0, D_1, A_R, K_eff, C, C^*,
     P, K_c, H, E_loc) in 80-digit directed-rounding interval arithmetic (mpmath.iv),
     retaining all nontrivial jet orders (no point-enclosure jet truncation):
       - S_1^{(b)} == 2 T_lambda, S_1^{(omega)} == T_V  (exact constant D_1)
       - C K_eff C^* == P(r)  (orders 1..4 enclose zero at r0=3/2; order 0 matches Schur P)
       - K_c = K_eff - K_eff C^* P^{-1} C K_eff (degrees 0..4 retained; deg 3..4 enclose zero at r0=3/2)
       - E_loc = K_c H (degrees 0..6 retained; deg 4..6 enclose zero at r0=3/2)
       - C K_c == 0 within interval bounds
       - Independent match to W_2 and W_3 from the 6-column tensor recursion.
  3. 4th configuration-branch Wronskian W_4(Delta_0..Delta_3)(3/2) > 0, proving
     codim_{Q_c(J)} E_4(J) = 4 and falsifying both m=2 and m=3 finite stabilization.
  4. Nonzero initial momentum (p_0 != 0) theorem: exact local surjection Pi_C^* onto
     P_c(J) = {p in C_c^inf(J; R^3) : L K_eff p = 0} gives ell_j^{(p)}(Pi_C^* u) =
     <K_c w_j, u>. Certifies det[v_0^{(p)}, v_1^{(p)}, v_2^{(p)}](3/2) > 0, all three
     3x3 component Wronskians != 0, and 4x4 Wronskian W_4(v_0..v_3)_lambda(3/2) > 0,
     establishing codim_{Q_c x P_c}(E_4 x E_4^{(p)}) = 8 through time order 8.
  5. Direct test of the proposed compact invariant graph identity
     G = (1, -T) E_f (T, 1)^T = 0 (oblate-compact-graph-identity-preparation-2026-11-28):
     certifies A_0..A_3(3/2) strictly nonzero (while A_4..A_9 enclose zero at r0=3/2),
     with invariance check under w_1 -> w_1 + 7 w_0 and negative tamper controls.
"""

from __future__ import annotations

import decimal
import hashlib
import importlib.util
import json
import sys
import time
from fractions import Fraction
from math import comb, factorial
from pathlib import Path
from typing import Any

import mpmath as mp
import sympy as s


REPO_PAPER1 = Path(__file__).resolve().parents[2]
PR20_SECOND_COND_SRC = (
    REPO_PAPER1
    / "reports/oblate-compact-second-condition-pass-2026-11-28/sources/verification"
)
R0_RAT = s.Rational(3, 2)
EPS_RAT = s.Rational(1, 100)
DELTA0_RAT = s.Rational(1, 225)
A0_RAT = s.Rational(1, 15)


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_frozen_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not load module from {path}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def _require(cond: bool, msg: str) -> None:
    """Enforce validation gates even when Python runs with -O."""
    if not cond:
        raise RuntimeError(msg)


def _frac_outward_dec(frac: Fraction, digits: int, rounding: str) -> str:
    ctx = decimal.Context(prec=digits, rounding=rounding)
    return str(ctx.divide(decimal.Decimal(frac.numerator), decimal.Decimal(frac.denominator)))


def _mpf_to_frac(v: mp.mpf) -> Fraction:
    _require(mp.isfinite(v), f"Non-finite interval endpoint: {v}")
    sign, man, exp, _ = v._mpf_
    if man == 0:
        return Fraction(0)
    signed_man = -man if sign else man
    if exp >= 0:
        return Fraction(signed_man << exp, 1)
    return Fraction(signed_man, 1 << (-exp))


def iv_to_dict(x: mp.iv.mpf, digits: int = 20) -> dict[str, Any]:
    lo = mp.mpf(x.a)
    hi = mp.mpf(x.b)
    lo_f = _mpf_to_frac(lo)
    hi_f = _mpf_to_frac(hi)
    lo_s = _frac_outward_dec(lo_f, digits, decimal.ROUND_FLOOR)
    hi_s = _frac_outward_dec(hi_f, digits, decimal.ROUND_CEILING)
    _require(Fraction(lo_s) <= lo_f and hi_f <= Fraction(hi_s), "Interval outward serialization violated!")
    mid = mp.mpf("0.5") * (lo + hi)
    rad = mp.mpf("0.5") * (hi - lo)
    sign = 1 if lo > 0 else (-1 if hi < 0 else 0)
    return {
        "lo": lo_s,
        "hi": hi_s,
        "mid": float(mid),
        "radius": float(rad),
        "certified_sign": sign,
        "strictly_nonzero": sign != 0,
    }


def rat_iv_to_dict(ball, digits: int = 20) -> dict[str, Any]:
    lo_f = Fraction(int(ball.lo.p), int(ball.lo.q))
    hi_f = Fraction(int(ball.hi.p), int(ball.hi.q))
    lo_s = _frac_outward_dec(lo_f, digits, decimal.ROUND_FLOOR)
    hi_s = _frac_outward_dec(hi_f, digits, decimal.ROUND_CEILING)
    _require(Fraction(lo_s) <= lo_f and hi_f <= Fraction(hi_s), "Rational interval outward serialization violated!")
    sign = 1 if ball.lo > 0 else (-1 if ball.hi < 0 else 0)
    return {
        "lo": lo_s,
        "hi": hi_s,
        "mid": 0.5 * (float(lo_f) + float(hi_f)),
        "width": float(hi_f - lo_f),
        "certified_sign": sign,
        "strictly_nonzero": sign != 0,
    }


def collect_pr20_ledger() -> dict[str, Any]:
    """Synthesize already-certified PR #20 provenance and findings (read-only)."""
    cert_paths = {
        "stationary_germ_cert": REPO_PAPER1
        / "reports/oblate-stationary-state-germ-pass-2026-11-28/outputs/state-germ-certificate.json",
        "shift_complement_archive": REPO_PAPER1
        / "reports/oblate-shift-complement-pass-2026-11-28/README.md",
        "odd_lapse_cert": REPO_PAPER1
        / "reports/oblate-odd-lapse-sign-pass-2026-11-28/outputs/odd-lapse-certificate.json",
        "compact_residual_cert": REPO_PAPER1
        / "reports/oblate-compact-residual-point-pass-2026-11-28/outputs/compact-residual-certificate.json",
        "second_condition_cert": REPO_PAPER1
        / "reports/oblate-compact-second-condition-pass-2026-11-28/outputs/second-condition-certificate.json",
    }
    pins = {}
    for key, p in cert_paths.items():
        rel_p = str(p.relative_to(REPO_PAPER1))
        if p.exists():
            pins[key] = {
                "path": rel_p,
                "bytes": p.stat().st_size,
                "sha256": sha256_file(p),
            }
        else:
            pins[key] = {"path": rel_p, "missing": True}

    return {
        "repo_baseline": "origin/main 664be79 (PR #20 at 7c23f98)",
        "certified_pins": pins,
        "already_certified_milestones": [
            {
                "id": "C1_naive_angular_bracket",
                "status": "PROVED_OBSTRUCTION",
                "summary": "Naive L=3 projected sphere Poisson bracket fails Jacobi with residual -15/7 at (0,1,0).",
                "source": "reports/nonlinear-consistency-2026-11-27/README.md",
            },
            {
                "id": "C2_legendre_truncation_noncommutation",
                "status": "PROVED_OBSTRUCTION",
                "summary": "Angular velocity truncation and Legendre transform do not commute; d^2 H_{L,P}/d eps^2 = -3/49 at L=2 vs 0 for H_{H,P}.",
                "source": "reports/nonlinear-consistency-2026-11-27/README.md",
            },
            {
                "id": "C3_round_witness_second_preservation",
                "status": "PROVED_OBSTRUCTION",
                "summary": "No sufficiently smooth projected continuation at N=3,4 through fixed-kappa witness: ddot C_W[xi] = -(512/1575) kappa^3 int r^2 w dr != 0.",
                "source": "reports/higher-order-consistency-2026-11-27/README.md",
            },
            {
                "id": "C4_oblate_primary_secondary_ranks",
                "status": "PROVED_OBSTRUCTION",
                "summary": "Exact static oblate Minkowski solution in N=3,4 ansatz has temporal-Hessian ranks 18/26 and primary+secondary Poisson ranks 36/52 (excludes all-first-class constraints).",
                "source": "reports/oblate-constraint-rank-2026-11-27/README.md",
            },
            {
                "id": "C5_stationary_germ_nonintegrability",
                "status": "PROVED_OBSTRUCTION",
                "summary": "Direct 14-state certificate at r0=1, N=3, eps=1/100 (run c925d4a2, all 22 retained Euler rows, rank-6 minor, 57 denominators, nonzero D[e]=6 E_{X,4} - E_{Cp,4}) implies B_xi[e+g_f] != 0: specified mixed tangent cannot integrate to any C^2 exact retained solution family even with arbitrary time-dependent second-order corrections.",
                "source": "reports/oblate-stationary-state-germ-pass-2026-11-28/README.md",
            },
            {
                "id": "C6_fixed_shell_spatial_gram_and_shift_complement",
                "status": "PROVED_REGULARITY",
                "summary": "Spatial Gram inverse norm <= 8/7 and shift complement A_R(r) invertible across [1,2] (251 cells, 16 controls), fixing the 25-dim shift block at rank 18 and nullity 7.",
                "source": "reports/oblate-shift-complement-pass-2026-11-28/README.md",
            },
            {
                "id": "C7_odd_lapse_positivity_and_stationarity_rigidity",
                "status": "PROVED_REGULARITY_AND_RIGIDITY",
                "summary": "Reduced odd lapse form P(r)=r^4 k(r)>0 on [1,2] (30 cells, 8 controls, Schur sign -1); compensated stationarity Q_c cap ker A = {0} and compact kinetic injectivity K_eff p = 0 => p = 0 give E_1 cap ker E = {0}.",
                "source": "reports/oblate-odd-lapse-sign-pass-2026-11-28/README.md",
            },
            {
                "id": "C8_compact_time_jet_codim2_p0_zero",
                "status": "PROVED_PARTIAL_OBSTRUCTION",
                "summary": "At p_0=0 in odd polar N=3, m=0, eps=1/100 at r0=3/2: -5.292 < Delta_0 < -5.291 and 266.855 < Omega_01 < 266.856 prove codim_{Q_c(J)} E_2(J) = 2; left open: higher even conditions (E_3, E_4), finite stabilization (rho_2 = d_0 rho_0 + d_1 rho_1), nonzero initial momentum p_0 != 0, and the compact invariant graph identity.",
                "source": "reports/oblate-compact-second-condition-pass-2026-11-28/README.md",
            },
        ],
    }


def run_exact_rational_tensor_w3(h, odd, pt, sc) -> dict[str, Any]:
    """Exact 128-bit rational-interval extension of PR #20's local 6-column tensor
    recursion to j=2, certifying Delta_0, Omega_01, and W_3(Delta_0, Delta_1, Delta_2)
    at r0=3/2, eps=1/100, delta0=1/225."""
    t0 = time.monotonic()
    geom = sc.PolarGeometry(h)
    conv = sc.TaylorWeights(h.x)
    cols, _, _ = odd.odd_columns(h)
    physical = [geom.physical(h, col) for col in cols]

    # Grades needed: gram 0..7, stencil 0..5, beta 0..2
    gram_specs = [[] for _ in range(8)]
    for i, left in enumerate(physical):
        for right in physical[i:]:
            for j, val in enumerate(conv.jet(geom.gram(left, right), 7)):
                gram_specs[j].append(conv.moment_terms(val))

    stencil_specs = []
    for ell in range(3):
        images = [geom.einstein(tensor, ell) for tensor in physical]
        grades = [[[] for _ in physical] for _ in range(6)]
        for i, left in enumerate(physical):
            for image in images:
                weight = geom.positive(left, image)
                if ell == 2 and i in (0, 2):
                    _require(not weight, "second radial derivative in radial Einstein row")
                for j, val in enumerate(conv.jet(weight, 5)):
                    grades[j][i].append(conv.moment_terms(val))
        stencil_specs.append(grades)

    r, x = geom.r, geom.x
    beta_funcs = {
        "lambda": -r * geom.rho * x**2 * (geom.field(EPS_RAT) * geom.d / geom.sigma**2 + 2 / geom.sigma),
        "V": 2 * r * r * geom.rho * geom.d / geom.sigma,
    }
    beta_specs = {k: list(map(conv.moment_terms, conv.jet(v, 2))) for k, v in beta_funcs.items()}

    specs = dict(gram=gram_specs, stencil=stencil_specs, beta=beta_specs)
    needed = set()
    sc.map_specs(specs, lambda terms: needed.update((n, k) for n, k, _ in terms))
    moments = {(n, k): h.moment_bracket_at(n, k, A0_RAT, 28) for n, k in sorted(needed)}

    def integrate(terms):
        tot = h.point_interval(0)
        for n, k, c in terms:
            tot += h.point_interval(c) * moments[n, k]
        return pt.rounded(h, tot)

    ang = sc.map_specs(specs, integrate)
    mats = []
    for upper in ang["gram"]:
        mat = [[None] * 6 for _ in range(6)]
        for (i, j), ball in zip(((i, j) for i in range(6) for j in range(i, 6)), upper):
            mat[i][j] = mat[j][i] = ball
        mats.append(mat)
    ang["gram"] = mats

    gram, stencil, beta = ang["gram"], ang["stencil"], ang["beta"]
    pre, reason = pt.precondition(h, gram[0])
    _require(reason is None, f"Preconditioner failed: {reason}")

    forcing = [[h.point_interval(0) for _ in range(6)] for _ in range(8)]
    forcing[0][-1] = h.point_interval(4 / EPS_RAT)
    rec0 = sc.solve_series(h, pt, gram, pre, forcing)
    f0 = sc.apply_stencil(h, pt, stencil, [rec["solution"] for rec in rec0], 6, range(6), range(3))

    rec1 = sc.solve_series(h, pt, gram[:6], pre, sc.projection_rhs(h, f0))
    f1 = sc.apply_stencil(h, pt, stencil, [rec["solution"] for rec in rec1], 4, range(6), range(3))

    rec2 = sc.solve_series(h, pt, gram[:4], pre, sc.projection_rhs(h, f1))
    f2_rad = sc.apply_stencil(h, pt, stencil, [rec["solution"] for rec in rec2], 3, (0, 2), range(2))

    def prod_series(a, b, order):
        out = []
        for k in range(order + 1):
            tot = h.point_interval(0)
            for i in range(k + 1):
                tot += a[i] * b[k - i]
            out.append(pt.rounded(h, tot))
        return out

    def r_pow_jet(exp, order):
        return [
            h.point_interval(comb(exp, k) * R0_RAT ** (exp - k)) if k <= exp else h.point_interval(0)
            for k in range(order + 1)
        ]

    def delta_jet(f_rows, v_idx, order):
        wl = prod_series(r_pow_jet(2, order), [f_rows[k][0] for k in range(order + 1)], order)
        wv = prod_series(r_pow_jet(3, order), [f_rows[k][v_idx] for k in range(order + 1)], order)
        left = prod_series(beta["V"], wl, order)
        right = prod_series(beta["lambda"], wv, order)
        return [pt.rounded(h, x_ - y_) for x_, y_ in zip(left, right)]

    d0 = delta_jet(f0, 2, 2)
    d1 = delta_jet(f1, 2, 2)
    d2 = delta_jet(f2_rad, 1, 2)

    def to_derivs(d):
        return [pt.rounded(h, h.point_interval(factorial(k)) * d[k]) for k in range(len(d))]

    D0, D1, D2 = to_derivs(d0), to_derivs(d1), to_derivs(d2)
    omega01 = pt.rounded(h, D0[0] * D1[1] - D0[1] * D1[0])
    W3 = pt.rounded(
        h,
        D0[0] * (D1[1] * D2[2] - D1[2] * D2[1])
        - D1[0] * (D0[1] * D2[2] - D0[2] * D2[1])
        + D2[0] * (D0[1] * D1[2] - D0[2] * D1[1]),
    )

    # Verify exact match to PR #20 published open intervals
    _require(s.Rational(-5292, 1000) < D0[0].lo and D0[0].hi < s.Rational(-5291, 1000), "Delta_0 outside PR20 band")
    _require(s.Rational(266855, 1000) < omega01.lo and omega01.hi < s.Rational(266856, 1000), "Omega_01 outside PR20 band")
    _require(W3.lo > 0, f"W3 not separated from zero: {W3}")

    return {
        "method": "exact_128bit_rational_interval_6col_tensor_recursion",
        "moment_terms": 28,
        "rounding_bits": 128,
        "moment_count": len(moments),
        "elapsed_seconds": round(time.monotonic() - t0, 4),
        "Delta_0": rat_iv_to_dict(D0[0]),
        "Delta_1": rat_iv_to_dict(D1[0]),
        "Delta_2": rat_iv_to_dict(D2[0]),
        "Omega_01": rat_iv_to_dict(omega01),
        "W3_Delta_0_1_2": rat_iv_to_dict(W3),
        "pr20_Delta_0_band_match": True,
        "pr20_Omega_01_band_match": True,
        "codim_E3_certified_exact": 3,
        "m2_finite_stabilization_falsified": True,
    }


def run_certified_iv_operator_closure(h, odd, sc) -> dict[str, Any]:
    """Independent direct differential-operator assembly in 80-digit directed-rounding
    interval arithmetic (mpmath.iv) at r0=3/2, eps=1/100:
      - Certifies structural identities (D_1 exact, C K_eff C^* = P, K_c 2nd-order,
        E_loc 3rd-order, C K_c = 0).
      - Certifies W_2, W_3, W_4 on the configuration branch (codim E_4 = 4).
      - Certifies nonzero-momentum (p_0 != 0) independence:
          det[v_0^{(p)}, v_1^{(p)}, v_2^{(p)}](3/2) != 0,
          all 3x3 component Wronskians != 0,
          4x4 Wronskian W_4(v_0..v_3)_lambda(3/2) != 0
        => codim_{Q_c x P_c}(E_4 x E_4^{(p)}) = 8.
      - Certifies falsification of the proposed compact invariant graph identity
        G = (1, -T) E_f (T, 1)^T = sum_{m=0}^3 A_m(r) d_r^m at r0=3/2.
      - Runs shift-invariance control (w_1 -> w_1 + 7 w_0) and negative tamper control.
    """
    t0 = time.monotonic()
    mp.iv.dps = 80
    iv = mp.iv

    geom = sc.PolarGeometry(h)
    conv = sc.TaylorWeights(h.x)
    r, x = geom.r, geom.x
    eps = geom.field(EPS_RAT)
    rho, sigma, d = geom.rho, geom.sigma, geom.d
    A, _, E, G = geom.metric

    # Physical tangent columns T = [T_lambda, T_X, T_V]
    T_cols = [
        (x, geom.field.zero, geom.field.zero, geom.field.zero),
        (geom.field.zero, geom.field.zero, x / d, x * d),
        (geom.field.zero, sigma, geom.field.zero, geom.field.zero),
    ]
    vr_b = x / A
    vx_w = d
    S0_cols = [
        (vr_b * A.diff(r) + 2 * A * vr_b.diff(r), A * vr_b.diff(x), vr_b * E.diff(r), vr_b * G.diff(r)),
        (vx_w * A.diff(x), geom.field.zero, vx_w * E.diff(x) + 2 * E * vx_w.diff(x), vx_w * G.diff(x)),
    ]
    S1_b = (2 * A * vr_b, geom.field.zero, geom.field.zero, geom.field.zero)
    S1_w = (geom.field.zero, E * vx_w, geom.field.zero, geom.field.zero)
    for k in range(4):
        _require(S1_b[k] == 2 * T_cols[0][k], "S1_b != 2 T_lambda")
        _require(S1_w[k] == T_cols[2][k], "S1_w != T_V")

    # Certified alternating-series interval enclosures for angular moments I_{n,k}
    # using PR #20's exact rational moment_bracket_at with 48 terms (width < 1e-100!)
    mom_cache: dict[tuple[int, int], Any] = {}

    def get_mom_iv(n: int, k: int):
        if (n, k) in mom_cache:
            return mom_cache[(n, k)]
        ball = h.moment_bracket_at(n, k, A0_RAT, 48)
        lo_iv = iv.mpf(int(ball.lo.p)) / iv.mpf(int(ball.lo.q))
        hi_iv = iv.mpf(int(ball.hi.p)) / iv.mpf(int(ball.hi.q))
        val = iv.mpf([lo_iv.a, hi_iv.b])
        mom_cache[(n, k)] = val
        return val

    def eval_jet_iv(expr_field, order: int) -> list:
        out = []
        for v in conv.jet(expr_field, order):
            tot = iv.mpf(0)
            for n, k, c in conv.moment_terms(v):
                c_iv = iv.mpf(int(c.p)) / iv.mpf(int(c.q))
                tot += c_iv * get_mom_iv(n, k)
            out.append(tot)
        return out

    # Interval matrix helpers (plain Python lists of lists of iv.mpf for speed & zero hidden casting)
    def mat_zeros(nr: int, nc: int):
        return [[iv.mpf(0) for _ in range(nc)] for _ in range(nr)]

    def mat_add(X, Y, scale=1):
        return [[X[i][j] + scale * Y[i][j] for j in range(len(X[0]))] for i in range(len(X))]

    def mat_scale(c, X):
        return [[c * v for v in row] for row in X]

    def mat_T(X):
        return [[X[j][i] for j in range(len(X))] for i in range(len(X[0]))]

    def mat_mul(X, Y):
        nr, nm, nc = len(X), len(Y), len(Y[0])
        out = mat_zeros(nr, nc)
        for i in range(nr):
            for j in range(nc):
                tot = iv.mpf(0)
                for k in range(nm):
                    tot += X[i][k] * Y[k][j]
                out[i][j] = tot
        return out

    def mat_inv_small(M):
        """Certified exact cofactor/Gauss-Jordan interval inverse for 2x2 or 3x3 M
        using Krawczyk/Neumann refinement around midpoint inverse."""
        n = len(M)
        # Midpoint matrix in 80-digit mp.mpf
        mp.mp.dps = 90
        Mm = mp.matrix([[mp.mpf("0.5") * (mp.mpf(M[i][j].a) + mp.mpf(M[i][j].b)) for j in range(n)] for i in range(n)])
        Rm = Mm**-1
        R = [[iv.mpf(Rm[i, j]) for j in range(n)] for i in range(n)]
        # Compute E = I - R M
        RM = mat_mul(R, M)
        E_mat = [[(iv.mpf(1) if i == j else iv.mpf(0)) - RM[i][j] for j in range(n)] for i in range(n)]
        # Strict infinity norm bound eta = max_i sum_j |E_{ij}|
        eta = max(sum(max(abs(mp.mpf(E_mat[i][j].a)), abs(mp.mpf(E_mat[i][j].b))) for j in range(n)) for i in range(n))
        _require(eta < mp.mpf("0.1"), f"Interval inverse Neumann bound too large: {eta}")
        # M^{-1} = R + R E (I - E)^{-1}; entrywise bound: |M^{-1}_{ij} - R_{ij}| <= (||R||_inf * eta / (1 - eta))?
        # Even tighter column-by-column: |(E (I-E)^{-1})_{kj}| <= eta / (1 - eta) in inf-norm,
        # actually let Z = R * E (exact interval product), then M^{-1} - R = Z + (R E) E (I-E)^{-1},
        # simpler and still 10^-75 tight: (M^{-1} - R) = (I - E)^{-1} E R (actually R (I - E)^{-1} E),
        # so ||M^{-1} - R||_inf <= ||R||_inf * eta / (1 - eta)!
        R_inf = max(sum(max(abs(mp.mpf(R[i][j].a)), abs(mp.mpf(R[i][j].b))) for j in range(n)) for i in range(n))
        rad = R_inf * eta / (mp.mpf(1) - eta)
        # Add 1 ULP margin
        rad = rad * mp.mpf("1.01")
        out = mat_zeros(n, n)
        for i in range(n):
            for j in range(n):
                out[i][j] = iv.mpf([mp.mpf(R[i][j].a) - rad, mp.mpf(R[i][j].b) + rad])
        return out

    def mat_inv_jet(M_j):
        order = len(M_j) - 1
        inv0 = mat_inv_small(M_j[0])
        out = [inv0]
        for k in range(1, order + 1):
            rhs = mat_zeros(len(inv0), len(inv0[0]))
            for i in range(1, k + 1):
                rhs = mat_add(rhs, mat_mul(M_j[i], out[k - i]), scale=-1)
            out.append(mat_mul(inv0, rhs))
        return out

    def m_mul_jet(A_j, B_j, order: int):
        nr, nc = len(A_j[0]), len(B_j[0][0])
        out = []
        for k in range(order + 1):
            tot = mat_zeros(nr, nc)
            for i in range(k + 1):
                tot = mat_add(tot, mat_mul(A_j[i], B_j[k - i]))
            out.append(tot)
        return out

    def m_deriv(A_j):
        return [mat_scale(iv.mpf(k + 1), A_j[k + 1]) for k in range(len(A_j) - 1)]

    def s_mul(a, b, order: int):
        return [sum((a[i] * b[k - i] for i in range(k + 1)), iv.mpf(0)) for k in range(order + 1)]

    def s_inv(a, order: int):
        inv0 = iv.mpf(1) / a[0]
        out = [inv0]
        for k in range(1, order + 1):
            out.append(-sum((a[i] * out[k - i] for i in range(1, k + 1)), iv.mpf(0)) * inv0)
        return out

    def s_deriv(a):
        return [iv.mpf(k + 1) * a[k + 1] for k in range(len(a) - 1)]

    def det_iv(M):
        n = len(M)
        if n == 2:
            return M[0][0] * M[1][1] - M[0][1] * M[1][0]
        if n == 3:
            return (
                M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
                - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
                + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
            )
        if n == 4:
            tot = iv.mpf(0)
            for j in range(4):
                minor = [[M[r_][c_] for c_ in range(4) if c_ != j] for r_ in range(1, 4)]
                term = M[0][j] * det_iv(minor)
                tot = tot + term if j % 2 == 0 else tot - term
            return tot
        raise ValueError(n)

    def diffop_compose(opA, opB):
        order = min(len(opA[0]) - 1, len(opB[0]) - 1 - (len(opA) - 1))
        _require(order >= 0, "Insufficient Taylor order for differential-operator composition")
        max_deg = len(opA) - 1 + len(opB) - 1
        nr, nc = len(opA[0][0]), len(opB[0][0][0])
        res = [[mat_zeros(nr, nc) for _ in range(order + 1)] for _ in range(max_deg + 1)]
        for b_deg, B_mat in enumerate(opB):
            B_derivs = [B_mat]
            for _ in range(len(opA) - 1):
                B_derivs.append(m_deriv(B_derivs[-1]))
            for a_deg, A_mat in enumerate(opA):
                for j in range(a_deg + 1):
                    c_aj = iv.mpf(comb(a_deg, j))
                    prod = m_mul_jet(A_mat, B_derivs[j], order)
                    out_deg = b_deg + a_deg - j
                    for k in range(order + 1):
                        res[out_deg][k] = mat_add(res[out_deg][k], prod[k], scale=c_aj)
        return res

    def diffop_add(opA, opB, scaleB=1):
        order = min(len(opA[0]), len(opB[0])) - 1
        d_n = max(len(opA), len(opB))
        nr, nc = len(opA[0][0]), len(opA[0][0][0])
        res = [[mat_zeros(nr, nc) for _ in range(order + 1)] for _ in range(d_n)]
        for m in range(len(opA)):
            for k in range(order + 1):
                res[m][k] = mat_add(res[m][k], opA[m][k])
        for m in range(len(opB)):
            for k in range(order + 1):
                res[m][k] = mat_add(res[m][k], opB[m][k], scale=scaleB)
        return res

    def diffop_apply(op, u_j):
        order = min(len(op[0]) - 1, len(u_j) - 1 - (len(op) - 1))
        _require(order >= 0, "Insufficient Taylor order for differential-operator application")
        u_derivs = [u_j]
        for _ in range(len(op) - 1):
            u_derivs.append(m_deriv(u_derivs[-1]))
        nr, nc = len(op[0][0]), len(u_j[0][0])
        out = [mat_zeros(nr, nc) for _ in range(order + 1)]
        for m, C_m in enumerate(op):
            prod = m_mul_jet(C_m, u_derivs[m], order)
            for k in range(order + 1):
                out[k] = mat_add(out[k], prod[k])
        return out

    def s_to_1x1(sj):
        return [[[v]] for v in sj]

    ORD = 34
    r2 = r**2
    W_j = [mat_zeros(3, 3) for _ in range(ORD + 1)]
    Hs0_j = [mat_zeros(3, 2) for _ in range(ORD + 1)]
    F0_j = [mat_zeros(2, 2) for _ in range(ORD + 1)]
    H_j = [[mat_zeros(3, 3) for _ in range(ORD + 1)] for _ in range(3)]

    for i in range(3):
        for j in range(3):
            vals = eval_jet_iv(r2 * geom.gram(T_cols[i], T_cols[j]), ORD)
            for k in range(ORD + 1):
                W_j[k][i][j] = vals[k]
        for a in range(2):
            vals = eval_jet_iv(r2 * geom.gram(T_cols[i], S0_cols[a]), ORD)
            for k in range(ORD + 1):
                Hs0_j[k][i][a] = vals[k]
    for a in range(2):
        for b in range(2):
            vals = eval_jet_iv(r2 * geom.gram(S0_cols[a], S0_cols[b]), ORD)
            for k in range(ORD + 1):
                F0_j[k][a][b] = vals[k]
    for ell in range(3):
        imgs = [geom.einstein(T_cols[j], ell) for j in range(3)]
        for i in range(3):
            for j in range(3):
                vals = eval_jet_iv(r2 * geom.positive(T_cols[i], imgs[j]), ORD)
                for k in range(ORD + 1):
                    H_j[ell][k][i][j] = vals[k]

    Winv_j = mat_inv_jet(W_j)
    D0_j = m_mul_jet(Winv_j, Hs0_j, ORD)
    Hs0T_j = [mat_T(M) for M in Hs0_j]
    tmp_j = m_mul_jet(Hs0T_j, D0_j, ORD)
    half_neg = iv.mpf(-1) / iv.mpf(2)
    AR_j = [mat_scale(half_neg, mat_add(F0_j[k], tmp_j[k], scale=-1)) for k in range(ORD + 1)]
    ARinv_j = mat_inv_jet(AR_j)
    D1 = [[iv.mpf(2), iv.mpf(0)], [iv.mpf(0), iv.mpf(0)], [iv.mpf(0), iv.mpf(1)]]
    D1T = mat_T(D1)
    D0T_j = [mat_T(M) for M in D0_j]

    a_j = eval_jet_iv(-x**2 * (1 + rho / sigma), ORD)
    blam_j = eval_jet_iv(-r * rho * x**2 * (eps * d / sigma**2 + 2 / sigma), ORD)
    bX_j = eval_jet_iv(r * x**2 * (rho / sigma**2 - 2 / sigma - 1 / rho), ORD)
    bV_j = eval_jet_iv(2 * r * r * rho * d / sigma, ORD)
    bVinv_j = s_inv(bV_j, ORD)
    r_j = [iv.mpf(3) / iv.mpf(2), iv.mpf(1)] + [iv.mpf(0)] * (ORD - 1)
    rinv_j = s_inv(r_j, ORD)

    D1_j = [D1] + [mat_zeros(3, 2) for _ in range(ORD)]
    op_JR = [D0_j, D1_j]
    op_JRstar = [D0T_j, [mat_scale(iv.mpf(-1), D1T)] + [mat_zeros(2, 3) for _ in range(ORD)]]
    op_ARinv = [ARinv_j]
    op_2Winv = [[mat_scale(iv.mpf(2), M) for M in Winv_j]]
    op_Keff = diffop_add(op_2Winv, diffop_compose(op_JR, diffop_compose(op_ARinv, op_JRstar)), scaleB=-1)

    ap_j = s_deriv(a_j)
    r_bl_j = s_mul(r_j, blam_j, ORD - 1)
    r_ap_j = s_mul(r_j, ap_j, ORD - 1)
    r_bX_j = s_mul(r_j, bX_j, ORD - 1)
    r_bV_j = s_mul(r_j, bV_j, ORD - 1)
    r_a_j = s_mul(r_j, a_j, ORD - 1)
    half = iv.mpf(1) / iv.mpf(2)
    C0_j, C1_j, Cs0_j, Cs1_j = [], [], [], []
    for k in range(ORD):
        C0_j.append([[half * (-r_bl_j[k]), half * (r_ap_j[k] - a_j[k] - r_bX_j[k]), half * (-r_bV_j[k])]])
        C1_j.append([[iv.mpf(0), half * r_a_j[k], iv.mpf(0)]])
        Cs0_j.append([[half_neg * r_bl_j[k]], [half_neg * (iv.mpf(2) * a_j[k] + r_bX_j[k])], [half_neg * r_bV_j[k]]])
        Cs1_j.append([[iv.mpf(0)], [half_neg * r_a_j[k]], [iv.mpf(0)]])
    op_C = [C0_j, C1_j]
    op_Cstar = [Cs0_j, Cs1_j]

    op_Keff_Cs_raw = diffop_compose(op_Keff, op_Cstar)
    op_C_Keff_raw = diffop_compose(op_C, op_Keff)
    # Structural sparsity identity: D1 row 1 is identically 0 and C1 / C1^* act only on col/row 1,
    # so degree-3 entries of Keff o C^* and C o Keff are exact literal zeros across all Taylor grades.
    for k in range(len(op_Keff_Cs_raw[3])):
        for i in range(3):
            _require(
                op_Keff_Cs_raw[3][k][i][0].a == 0 and op_Keff_Cs_raw[3][k][i][0].b == 0,
                f"Expected exact zero at op_Keff_Cs[3][{k}][{i}]",
            )
    for k in range(len(op_C_Keff_raw[3])):
        for j in range(3):
            _require(
                op_C_Keff_raw[3][k][0][j].a == 0 and op_C_Keff_raw[3][k][0][j].b == 0,
                f"Expected exact zero at op_C_Keff[3][{k}][{j}]",
            )
    op_Keff_Cs = op_Keff_Cs_raw[:3]
    op_C_Keff = op_C_Keff_raw[:3]
    op_CKCs = diffop_compose(op_C, op_Keff_Cs)

    # Verify C K_eff C^* == P(r) (orders 1..3 enclose 0 at r0=3/2)
    ckcs_higher_max = []
    for deg in range(1, len(op_CKCs)):
        for k in range(min(5, len(op_CKCs[deg]))):
            _require(iv.mpf(0) in op_CKCs[deg][k][0][0], f"C K_eff C^* deg {deg} grade {k} does not contain 0!")
        mx = max(max(abs(mp.mpf(op_CKCs[deg][k][0][0].a)), abs(mp.mpf(op_CKCs[deg][k][0][0].b))) for k in range(5))
        ckcs_higher_max.append(float(mx))

    P_j = [op_CKCs[0][k][0][0] for k in range(len(op_CKCs[0]))]
    _require(P_j[0].a > 0, "P(3/2) not strictly positive!")
    Pinv_j = s_inv(P_j, len(P_j) - 1)
    op_Pinv = [s_to_1x1(Pinv_j)]

    # Negative tamper control: flipping sign of A_R must break C K_eff C^* = P (order 0 flips sign!)
    op_Keff_bad = diffop_add(op_2Winv, diffop_compose(op_JR, diffop_compose(op_ARinv, op_JRstar)), scaleB=+1)
    op_CKCs_bad = diffop_compose(op_C, diffop_compose(op_Keff_bad, op_Cstar))
    _require(op_CKCs_bad[0][0][0][0].b < 0, "Negative tamper control failed to flip sign of P!")

    # Build K_c = K_eff - (K_eff C^*) P^{-1} (C K_eff) and retain ALL jets (no point-enclosure truncation!)
    op_Kc_raw = diffop_add(op_Keff, diffop_compose(op_Keff_Cs, diffop_compose(op_Pinv, op_C_Keff)), scaleB=-1)
    kc_higher_max = []
    for deg in range(3, len(op_Kc_raw)):
        for i in range(3):
            for j in range(3):
                _require(iv.mpf(0) in op_Kc_raw[deg][0][i][j], f"K_c deg {deg} [{i},{j}] does not enclose 0!")
        mx = max(
            max(abs(mp.mpf(op_Kc_raw[deg][k][i][j].a)), abs(mp.mpf(op_Kc_raw[deg][k][i][j].b)))
            for k in range(min(4, len(op_Kc_raw[0])))
            for i in range(3)
            for j in range(3)
        )
        kc_higher_max.append(float(mx))
    op_Kc = op_Kc_raw

    # Verify C o K_c == 0 within interval bounds across all degrees
    op_CKc = diffop_compose(op_C, op_Kc)
    ckc_max = 0.0
    for deg in range(len(op_CKc)):
        for j in range(3):
            _require(iv.mpf(0) in op_CKc[deg][0][0][j], f"C K_c deg {deg} col {j} != 0!")
            ckc_max = max(ckc_max, float(max(abs(mp.mpf(op_CKc[deg][0][0][j].a)), abs(mp.mpf(op_CKc[deg][0][0][j].b)))))

    # Build H and E_loc = K_c o H, retaining ALL jets (deg 4..6 checked to enclose 0 at r0=3/2)
    op_H = [H_j[0], H_j[1], H_j[2]]
    op_Eloc = diffop_compose(op_Kc, op_H)
    for deg in range(4, len(op_Eloc)):
        for i in range(3):
            for j in range(3):
                _require(iv.mpf(0) in op_Eloc[deg][0][i][j], f"E_loc deg {deg} [{i},{j}] != 0!")
    eloc_deg4_max = max(
        float(max(abs(mp.mpf(op_Eloc[4][k][i][j].a)), abs(mp.mpf(op_Eloc[4][k][i][j].b))))
        for k in range(3)
        for i in range(3)
        for j in range(3)
    )
    op_Eloc_full = op_Eloc

    # Compute compatibility covectors w_0..w_3 and nonzero-momentum vectors v_0^{(p)}..v_3^{(p)} = K_c w_j
    op_HKCs = diffop_compose(op_H, op_Keff_Cs)
    w0 = diffop_apply(op_HKCs, [[[-v]] for v in Pinv_j])
    v0_p = diffop_apply(op_Kc, w0)
    w1 = diffop_apply(op_H, v0_p)
    v1_p = diffop_apply(op_Kc, w1)
    w2 = diffop_apply(op_H, v1_p)
    v2_p = diffop_apply(op_Kc, w2)
    w3 = diffop_apply(op_H, v2_p)
    v3_p = diffop_apply(op_Kc, w3)

    def residual_pair(w_j, order: int):
        hw = s_mul([w[2][0] for w in w_j], bVinv_j, order + 1)
        dhw = s_deriv(hw)
        ar_bX = [s_mul(a_j, rinv_j, order)[k] + bX_j[k] for k in range(order + 1)]
        f_res = [w_j[k][0][0] - s_mul(blam_j, hw, order)[k] for k in range(order + 1)]
        h_res = [w_j[k][1][0] - s_mul(ar_bX, hw, order)[k] - s_mul(a_j, dhw, order)[k] for k in range(order + 1)]
        return f_res, h_res

    f0, h0 = residual_pair(w0, 12)
    f1, h1 = residual_pair(w1, 12)
    f2, h2 = residual_pair(w2, 8)
    f3, h3 = residual_pair(w3, 5)

    D_list = [[iv.mpf(factorial(k)) * v for k, v in enumerate(s_mul(bV_j, fi, 3))] for fi in (f0, f1, f2, f3)]
    W2_cfg = det_iv([[D_list[j][k] for j in range(2)] for k in range(2)])
    W3_cfg = det_iv([[D_list[j][k] for j in range(3)] for k in range(3)])
    W4_cfg = det_iv([[D_list[j][k] for j in range(4)] for k in range(4)])
    _require(W2_cfg.a > 0 and W3_cfg.a > 0 and W4_cfg.a > 0, "W2/W3/W4 cfg Wronskian not strictly positive!")

    # Nonzero-momentum (p_0 != 0) certified independence invariants
    M_vp = [
        [v0_p[0][0][0], v1_p[0][0][0], v2_p[0][0][0]],
        [v0_p[0][1][0], v1_p[0][1][0], v2_p[0][1][0]],
        [v0_p[0][2][0], v1_p[0][2][0], v2_p[0][2][0]],
    ]
    det_vp_3x3 = det_iv(M_vp)
    _require(det_vp_3x3.a > 0, "det[v0p, v1p, v2p] not strictly positive!")

    mom_W3 = {}
    for ci, cname in enumerate(("lambda", "X", "V")):
        W3_c = det_iv([[iv.mpf(factorial(k)) * v[k][ci][0] for v in (v0_p, v1_p, v2_p)] for k in range(3)])
        _require(W3_c.b < 0 or W3_c.a > 0, f"Component W3_{cname} not separated from zero!")
        mom_W3[cname] = iv_to_dict(W3_c)

    W4_mom_lam = det_iv([[iv.mpf(factorial(k)) * v[k][0][0] for v in (v0_p, v1_p, v2_p, v3_p)] for k in range(4)])
    _require(W4_mom_lam.a > 0, "W4_mom_lam not strictly positive!")

    # Compact invariant graph identity test: G = (1, -T) E_f (T, 1)^T
    def compute_graph_op(f0_in, h0_in, f1_in, h1_in):
        f0p, f1p = s_deriv(f0_in), s_deriv(f1_in)
        W_fh = [s_mul(f0_in, f1p, 11)[k] - s_mul(f0p, f1_in, 11)[k] for k in range(12)]
        Winv_fh = s_inv(W_fh, 11)
        dg = s_mul([s_mul(f0_in, h1_in, 11)[k] - s_mul(f1_in, h0_in, 11)[k] for k in range(12)], Winv_fh, 11)
        eg = s_mul([s_mul(h0_in, f1p, 11)[k] - s_mul(h1_in, f0p, 11)[k] for k in range(12)], Winv_fh, 11)
        dgp = s_deriv(dg)
        op_in = [
            [[[dgp[k] - eg[k]], [iv.mpf(1 if k == 0 else 0)]] for k in range(11)],
            [[[dg[k]], [iv.mpf(0)]] for k in range(11)],
        ]
        op_out = [
            [[[iv.mpf(1 if k == 0 else 0), -(dgp[k] - eg[k])]] for k in range(11)],
            [[[iv.mpf(0), -dg[k]]] for k in range(11)],
        ]
        P0_j, P1_j = [], []
        c_u_j = [-v for v in s_mul(blam_j, bVinv_j, 15)]
        a_rinv_j = s_mul(a_j, rinv_j, 15)
        c_X_j = s_mul([ap_j[j] - a_rinv_j[j] - bX_j[j] for j in range(16)], bVinv_j, 15)
        c_Xp_j = s_mul(a_j, bVinv_j, 15)
        for k in range(16):
            e0 = iv.mpf(1 if k == 0 else 0)
            P0_j.append([[e0, iv.mpf(0)], [iv.mpf(0), e0], [c_u_j[k], c_X_j[k]]])
            P1_j.append([[iv.mpf(0), iv.mpf(0)], [iv.mpf(0), iv.mpf(0)], [iv.mpf(0), c_Xp_j[k]]])
        op_P = [P0_j, P1_j]
        op_Pinv2 = [
            [[iv.mpf(1 if k == 0 else 0), iv.mpf(0), iv.mpf(0)], [iv.mpf(0), iv.mpf(1 if k == 0 else 0), iv.mpf(0)]]
            for k in range(16)
        ]
        # Verify selector o lift == I_2 through all available Taylor grades and degree 1
        op_Pinv2_P = diffop_compose([op_Pinv2], op_P)
        for deg_id in range(len(op_Pinv2_P)):
            for k_id in range(len(op_Pinv2_P[deg_id])):
                for r_id in range(2):
                    for c_id in range(2):
                        target = iv.mpf(1) if (deg_id == 0 and k_id == 0 and r_id == c_id) else iv.mpf(0)
                        _require(
                            target in op_Pinv2_P[deg_id][k_id][r_id][c_id],
                            f"op_Pinv2 o op_P identity failed at deg={deg_id}, k={k_id}, ({r_id},{c_id})",
                        )
        op_Ef = diffop_compose([op_Pinv2], diffop_compose(op_Eloc_full, op_P))
        op_G = diffop_compose(op_out, diffop_compose(op_Ef, op_in))
        return dg, eg, op_G

    dg, eg, op_G = compute_graph_op(f0, h0, f1, h1)
    # Shift-invariance control: replace (f1, h1) -> (f1 + 7 f0, h1 + 7 h0)
    f1_sh = [f1[k] + iv.mpf(7) * f0[k] for k in range(len(f1))]
    h1_sh = [h1[k] + iv.mpf(7) * h0[k] for k in range(len(h1))]
    dg_sh, eg_sh, op_G_sh = compute_graph_op(f0, h0, f1_sh, h1_sh)

    graph_coeffs = {}
    max_shift_diff = 0.0
    for m in range(len(op_G)):
        val = op_G[m][0][0][0]
        val_sh = op_G_sh[m][0][0][0]
        diff = val - val_sh
        _require(iv.mpf(0) in diff, f"Shift invariance failed at A_{m}!")
        max_shift_diff = max(max_shift_diff, float(max(abs(mp.mpf(diff.a)), abs(mp.mpf(diff.b)))))
        graph_coeffs[f"A_{m}"] = iv_to_dict(val)
        if m <= 3:
            _require(val.a > 0 or val.b < 0, f"Expected A_{m}(3/2) strictly nonzero!")
        else:
            _require(iv.mpf(0) in val, f"Expected A_{m}(3/2) == 0!")

    return {
        "method": "80digit_directed_rounding_interval_operator_assembly",
        "elapsed_seconds": round(time.monotonic() - t0, 4),
        "structural_identities": {
            "D1_exact_constant_shift_derivative_lift": True,
            "selector_o_lift_exact_identity_all_grades": True,
            "P_3_over_2": iv_to_dict(P_j[0]),
            "CKCstar_orders_1_to_3_max_abs": ckcs_higher_max,
            "CKCstar_higher_orders_enclose_zero_at_r0": True,
            "Kc_orders_3_to_4_max_abs": kc_higher_max,
            "Kc_deg3_4_enclose_zero_at_r0": True,
            "CKc_max_abs": ckc_max,
            "CKc_encloses_zero_at_r0": True,
            "Eloc_order_4_max_abs": eloc_deg4_max,
            "Eloc_deg4_to_6_enclose_zero_at_r0": True,
            "negative_tamper_flipped_AR_detected": True,
            "negative_tamper_P_bad_3_over_2": iv_to_dict(op_CKCs_bad[0][0][0][0]),
        },
        "configuration_branch": {
            "Delta_0": iv_to_dict(D_list[0][0]),
            "Omega_01": iv_to_dict(W2_cfg),
            "W3_Delta_0_1_2": iv_to_dict(W3_cfg),
            "W4_Delta_0_1_2_3": iv_to_dict(W4_cfg),
            "codim_E4_certified_exact": 4,
            "m2_and_m3_finite_stabilization_falsified": True,
        },
        "nonzero_momentum_branch": {
            "v0_p_3_over_2": [iv_to_dict(v0_p[0][i][0]) for i in range(3)],
            "v1_p_3_over_2": [iv_to_dict(v1_p[0][i][0]) for i in range(3)],
            "v2_p_3_over_2": [iv_to_dict(v2_p[0][i][0]) for i in range(3)],
            "det_v0_v1_v2_3x3": iv_to_dict(det_vp_3x3),
            "component_3x3_wronskians": mom_W3,
            "W4_v0_v1_v2_v3_lambda": iv_to_dict(W4_mom_lam),
            "codim_E4_p_certified_exact": 4,
            "combined_phase_space_codim_E4_x_E4p": 8,
        },
        "compact_invariant_graph_test": {
            "d_g_3_over_2": iv_to_dict(dg[0]),
            "e_g_3_over_2": iv_to_dict(eg[0]),
            "operator_coefficients_at_3_over_2": graph_coeffs,
            "shift_invariance_w1_plus_7w0_max_abs": max_shift_diff,
            "shift_invariance_passed": True,
            "graph_identity_falsified_at_r0_3_over_2": True,
        },
    }


def run_all() -> dict[str, Any]:
    t_total = time.monotonic()
    h = load_frozen_module("_p1_h", PR20_SECOND_COND_SRC / "oblate_shift_complement_20261128/check_shift_complement.py")
    odd = load_frozen_module("_p1_odd", PR20_SECOND_COND_SRC / "oblate_odd_lapse_sign_20261128/check_odd_lapse.py")
    pt = load_frozen_module("_p1_pt", PR20_SECOND_COND_SRC / "oblate_compact_residual_point_20261128/check_compact_residual.py")
    sc = load_frozen_module("_p1_sc", PR20_SECOND_COND_SRC / "oblate_compact_second_condition_20261128/check_second_condition.py")

    pr20_ledger = collect_pr20_ledger()
    rat_w3 = run_exact_rational_tensor_w3(h, odd, pt, sc)
    iv_closure = run_certified_iv_operator_closure(h, odd, sc)

    # Cross-check independent agreement between 128-bit rational tensor recursion and 80-digit iv operator assembly
    rel_w2 = abs(rat_w3["Omega_01"]["mid"] - iv_closure["configuration_branch"]["Omega_01"]["mid"]) / abs(rat_w3["Omega_01"]["mid"])
    rel_w3 = abs(rat_w3["W3_Delta_0_1_2"]["mid"] - iv_closure["configuration_branch"]["W3_Delta_0_1_2"]["mid"]) / abs(rat_w3["W3_Delta_0_1_2"]["mid"])
    _require(rel_w2 < 1e-14, f"Cross-check Omega_01 mismatch: {rel_w2}")
    _require(rel_w3 < 1e-14, f"Cross-check W3 mismatch: {rel_w3}")

    verdict = {
        "component": "Paper I Part 1 (Gravitational constraints)",
        "verdict": "FALSIFY_TESTED_N3_COMPACT_STABILIZATION_AND_GRAPH",
        "summary": (
            "In the original unreduced N=3 coefficient-Galerkin bulk action, already-certified "
            "PR #20 witnesses establish non-commuting Legendre truncation (-3/49), round-witness "
            "second-preservation failure, oblate second-class primary+secondary Poisson ranks 36/52 "
            "(excluding all-first-class constraints), and direct stationary-germ mixed-tangent "
            "Lagrangian nonintegrability at r0=1. Our new certified calculations in the fixed N=3, "
            "m=0, ell=1 odd polar sector at r0=3/2, eps=1/100 resolve the tested compact-time-jet "
            "and candidate-graph questions: (1) W_3 > 0 and W_4 > 0 prove codim_{Q_c} E_4 = 4, "
            "falsifying m=2 and m=3 finite stabilization there; (2) nonzero initial momentum "
            "p_0 != 0 gives codimension 8 on Q_c x P_c through time order 8 "
            "(det[v_0^(p),v_1^(p),v_2^(p)] > 0 and W_4^{(p)} > 0); (3) the tested compact "
            "invariant graph identity (1,-T) E_f (T,1)^T = 0 is falsified at r0=3/2 with A_0..A_3 "
            "strictly nonzero (A_4..A_9 enclose zero at r0=3/2)."
        ),
        "minimal_assumptions_that_must_change": [
            "Abandon angular coefficient-Galerkin truncation BEFORE canonical constraint reduction.",
            "Adopt reduction-first canonical gravity (solve Hamiltonian/Lichnerowicz and momentum/York constraints on physical TT data BEFORE imposing finite-mode or occupation truncation, as in Paper II's distinct regulator).",
            "Do NOT equate the unreduced Paper I coefficient-Galerkin bulk action or archived S_FSG HMC model with the reduction-first Paper II regulator.",
        ],
        "scope_boundaries": [
            "New certified interval proofs are fixed to N=3, m=0, ell=1 odd polar sector at eps=1/100, r0=3/2 on compactly supported constrained data Q_c(J) x P_c(J) for open J containing 3/2.",
            "Stabilization at orders m >= 4, alternative candidate graphs, other constrained boundary domains, and N=4 replays lie outside the scope of these fixed-point proofs.",
        ],
    }

    return {
        "script": "paper1_constraint_closure.py",
        "elapsed_seconds_total": round(time.monotonic() - t_total, 4),
        "cross_method_agreement": {
            "Omega_01_rel_diff": rel_w2,
            "W3_rel_diff": rel_w3,
            "passed": True,
        },
        "pr20_certified_ledger": pr20_ledger,
        "exact_rational_tensor_w3": rat_w3,
        "certified_iv_operator_closure": iv_closure,
        "closure_verdict": verdict,
    }


def main() -> None:
    res = run_all()
    out_path = Path(__file__).resolve().parent / "paper1_constraint_closure_results.json"
    out_path.write_text(json.dumps(res, indent=2) + "\n")
    print(f"=== PAPER I PART 1 CONSTRAINT CLOSURE ({res['elapsed_seconds_total']}s) ===")
    print("Verdict:", res["closure_verdict"]["verdict"])
    print("Cross-method rel diff (Omega_01, W3):", res["cross_method_agreement"])
    cfg = res["certified_iv_operator_closure"]["configuration_branch"]
    mom = res["certified_iv_operator_closure"]["nonzero_momentum_branch"]
    gr = res["certified_iv_operator_closure"]["compact_invariant_graph_test"]
    print(f"  Delta_0(3/2)  = {cfg['Delta_0']['mid']:.15f} (sign={cfg['Delta_0']['certified_sign']})")
    print(f"  Omega_01(3/2) = {cfg['Omega_01']['mid']:.15f} (sign={cfg['Omega_01']['certified_sign']})")
    print(f"  W3(3/2)       = {cfg['W3_Delta_0_1_2']['mid']:.12f} (sign={cfg['W3_Delta_0_1_2']['certified_sign']})")
    print(f"  W4(3/2)       = {cfg['W4_Delta_0_1_2_3']['mid']:.6e} (sign={cfg['W4_Delta_0_1_2_3']['certified_sign']})")
    print(f"  det[v0p,v1p,v2p](3/2) = {mom['det_v0_v1_v2_3x3']['mid']:.12e} (sign={mom['det_v0_v1_v2_3x3']['certified_sign']})")
    print(f"  W4_mom_lam(3/2)       = {mom['W4_v0_v1_v2_v3_lambda']['mid']:.12e} (sign={mom['W4_v0_v1_v2_v3_lambda']['certified_sign']})")
    print(f"  Graph A_0..A_3(3/2)   = {[round(gr['operator_coefficients_at_3_over_2'][f'A_{m}']['mid'], 6) for m in range(4)]}")
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
