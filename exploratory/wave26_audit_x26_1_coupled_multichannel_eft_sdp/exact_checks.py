"""Independent exact provenance, moment, and bounded-spin checks."""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import comb, factorial
from pathlib import Path
import subprocess

from flint import arb, arb_poly, ctx, fmpq

TARGET = "ab0ae252909ea3676fcc61daf1d6cb4ac542625e"
FREEZE = "0ca79154fda28b8706021c386b576ce8e82e6bbc"
LANE = "exploratory/wave26_1_coupled_multichannel_eft_sdp"
PHI_U = {1: 23, 2: 30, 3: 395}
JACOBI_CHANNELS = [(6, 3, False), (6, 3, True), (2, 1, False), (2, 1, True)]


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args])


def provenance(repo, mirror, lane):
    assert git(repo, "rev-parse", "HEAD").decode().strip() == TARGET
    ancestors = {}
    for ref, expected in [("37e2de51", 0), (FREEZE, 0), ("c3c4dca", 1), ("a0a5f68", 1), ("417c8be", 1)]:
        rc = subprocess.run(["git", "-C", str(repo), "merge-base", "--is-ancestor", ref, TARGET]).returncode
        ancestors[git(repo, "rev-parse", ref).decode().strip()] = rc
        assert rc == expected
    frozen = {}
    for name in ("design_gate.json", "verdict.py"):
        content = git(repo, "show", f"{FREEZE}:{LANE}/{name}")
        assert content == git(repo, "show", f"{TARGET}:{LANE}/{name}")
        frozen[name] = sha256(content).hexdigest()
    files = git(repo, "ls-tree", "-rz", "--name-only", TARGET, "--", LANE).decode().split("\0")[:-1]
    paths = {Path(f).relative_to(LANE).as_posix() for f in files}
    mirrors = {f.relative_to(mirror).as_posix() for f in mirror.rglob("*") if f.is_file()}
    assert paths == mirrors, (paths - mirrors, mirrors - paths)
    digests = {}
    for f in sorted(paths):
        content = git(repo, "show", f"{TARGET}:{LANE}/{f}")
        assert content == (mirror / f).read_bytes() == (lane / f).read_bytes()
        digests[f] = sha256(content).hexdigest()
    refs = {
        "a1c": ("research/wave25-A1c-wgc-matrix-cert-2026-12-05", "exploratory/wave25_A1c_wgc_matrix_cert"),
        "a5": ("research/wave25-A5-common-cross-channel-cert-2026-12-04", "exploratory/wave25_A5_common_cross_channel_cert"),
    }
    upstream = {}
    for key, (ref, path) in refs.items():
        blob = (lane / "inputs" / f"{key}_handoff.json").read_bytes()
        history = git(repo, "log", ref, "--format=%H", "--", f"{path}/wave25_handoff.json").decode().split()
        matches = [commit for commit in history if git(repo, "show", f"{commit}:{path}/wave25_handoff.json") == blob]
        upstream[key] = {"matching_source_commits": matches, "path": f"{path}/wave25_handoff.json"}
    return {"ancestry_exit_codes": ancestors, "frozen_sha256": frozen, "mirror_sha256": digests, "upstream": upstream}


def moment(coeffs, order, envelope=6):
    return sum(c * Q(factorial(k + order) * factorial(envelope), factorial(k + order + envelope + 1))
               for k, c in coeffs.items())


def expanded(coeffs, envelope):
    terms = [Q(0)] * (max(coeffs) + envelope + 1)
    for k, c in coeffs.items():
        for j in range(envelope + 1):
            terms[k + j] += c * (-1)**j * comb(envelope, j)
    return terms


def read_json(path):
    return json.loads(path.read_text())


def bounds(lane):
    result = read_json(lane / "results/w2_coupled_multichannel_sdp.json")
    a1c = read_json(lane / "inputs/a1c_handoff.json")["e2_summary"]["benchmarks"]
    a5 = Q(read_json(lane / "inputs/a5_handoff.json")["c3_common_corridor_summary"]["common_c1"])
    a1c_pure = Q(a1c["pure_g2_sharp"]["c1_eff_exact_rational"])
    a1c_rn = Q(a1c["full_rn_wgc_matrix"]["c1_eff_exact_rational"])
    a5_rn = a5 + 4 * Q(a1c["lin_beta_matrix"]["c1_eff_exact_rational"])
    ub = Q("24.2571")
    mu0 = moment(PHI_U, 0)
    mu2 = moment(PHI_U, 2)
    alpha = Q(3, 4)
    from_strip = 4 * alpha * (mu0 - mu2)
    assert mu0 == 1 and expanded(PHI_U, 6)[1:3] == [23, -108]
    # At threshold J=3 the Jacobi polynomial is exactly one.
    constant_at_threshold = (1-alpha)*mu0-mu2
    envelope_at_threshold = (1-alpha)*(mu0-mu2)
    assert constant_at_threshold-envelope_at_threshold == -alpha*mu2 < 0
    rows = {}
    for name, row in {**result["dual_matrix_psd_witnesses"],
                      "pure_g2": result["companion_coupled_witnesses"]["coupled_gg_hgamma_pure_g2"]}.items():
        pure = name == "pure_g2"
        spec = result["gg_coupled_functional_coefficients_exact"]["coupled_pure_g2" if pure else "coupled_rn_wgc"]
        g, f, h, null, b = [dict(enumerate(map(Q, spec[k]), start))
                            for k, start in [("cg", 1), ("cf", 1), ("ch", 2), ("c0", 1), ("cb", 3)]]
        m = lambda co, order: moment(co, order, 3)
        assert Q(spec["alpha3_q"]) == alpha
        assert m(g, 0) == 1 and m(f, 2) == m(h, 2) == m(g, 2) + m(null, 2) == 0
        assert m(null, 4) + m(b, 4) / 4 == 0
        gamma = 4 * m(g, 2) + 5 * m(f, 2) - m(b, 2)
        weights = {"w_hg": Q(row["w_hg_exact_rational"])} if pure else {
            k: Q(v) for k, v in row["weights_exact_rational"].items() if k.startswith("w_")
        }
        c1 = g[1] + 23 * sum(weights.values())
        c0 = sum(c / (k - 1) for k, c in enumerate(expanded(g, 3)) if k >= 2)
        c0 += sum(c / (k - 1) for k, c in enumerate(expanded(PHI_U, 6)) if k >= 2) * sum(weights.values())
        assert c1 == Q(row["c1_tot_exact_rational"]) and c0 == Q(row["c0_tot_exact_rational"])
        stated_net = gamma - 3 * weights["w_hg"]
        signed_net = gamma - from_strip * weights["w_hg"]
        assert stated_net == Q(row["net_beta2_coeff_exact_rational"]) <= 0
        refs = {"A5": a5, "A1c": a1c_pure, "HMRV": ub} if pure else {"A5": a5_rn, "A1c": a1c_rn}
        rows[name] = {"c1": str(c1), "c0": str(c0), "gamma_beta_squared": str(gamma),
                      "net_stated": str(stated_net), "net_a3b_kernel": str(signed_net),
                      "delta_percent": {k: float(100 * (c1 / v - 1)) for k, v in refs.items()}}
    return {"mu0": str(mu0), "mu2": str(mu2), "c1": 23, "A0": 108, "alpha3": str(alpha),
            "positive_a3b_low_side_beta2_coefficient": str(from_strip),
            "hgamma_log_coefficient_a3b_kernel": str(23 / from_strip),
            "threshold_J3_constant_kernel": str(constant_at_threshold),
            "threshold_J3_target_envelope_kernel": str(envelope_at_threshold), "bounds": rows}


def jacobi_coeffs(n, a, b):
    # P_n^(a,b)(1-2y) = binom(n+a,n) * terminating 2F1(-n,n+a+b+1;a+1;y).
    coefficient = Q(comb(n + a, n))
    yield coefficient
    for k in range(n):
        coefficient *= Q((k - n) * (n + a + b + 1 + k), (k + 1) * (a + 1 + k))
        yield coefficient


def ball(x):
    return arb(fmpq(x.numerator, x.denominator))


def cutoff_moments(eps, weighted):
    poly = expanded({1: 84, 2: -189}, 4)
    if weighted:
        poly += [Q(0), Q(0)]
        for k in range(len(poly) - 1, 1, -1):
            poly[k] -= poly[k - 2]
    powers = [arb(1)]
    eps_ball = ball(eps)
    for _ in range(405 + len(poly)):
        powers.append(powers[-1] * eps_ball)
    return [sum(ball(c) * (1 - powers[2*k + j + 1]) / (2*k + j + 1)
                for j, c in enumerate(poly) if c) for k in range(200)]


def certify_unit(poly):
    # Evaluate a centered Taylor polynomial with monotonicity at boxes whose
    # derivative has a sign. Use even/odd splitting otherwise.
    stack = [(Q(0), Q(1), 0)]
    accepted = visits = depth = 0
    minimum = arb(1)
    while stack:
        lo, hi, level = stack.pop()
        visits += 1
        h = ball((hi-lo)/2)
        shifted = poly(arb_poly([ball((hi+lo)/2), arb(1)]))
        t = arb(0, h.upper())
        t2 = arb((h*h/2).mid(), (h*h/2).upper())
        derivative = shifted.derivative()(t)
        if derivative > 0:
            bound = shifted(-h).lower()
        elif derivative < 0:
            bound = shifted(h).lower()
        else:
            co = shifted.coeffs()
            bound = (arb_poly(co[::2])(t2) + t*arb_poly(co[1::2])(t2)).lower()
        if bound > 0:
            accepted += 1
            depth = max(depth, level)
            minimum = min(minimum, bound)
        else:
            assert level < 45, (str(lo), str(hi), str(bound))
            mid = (lo+hi)/2
            stack.extend([(lo, mid, level+1), (mid, hi, level+1)])
    return accepted, visits, depth, minimum


def sharp_ir_counterexample():
    # J=201, lambda=3, x=M^2/m^2=1/2. Strip the positive m^-6.
    # Test the constant-a and p-dependent-a residues in independent expansions.
    x, eps, a = Q(1, 2), Q(1, 1000), Q(3, 4)
    phi = expanded(PHI_U, 6)
    result = {"J": 201, "x": str(x), "epsilon": str(eps)}
    for key, a_p2 in (("constant_a", Q(0)), ("a3b_kernel", a)):
        weight0, weight2 = 1-a*x, x*(a_p2-1)
        values = []
        for lower in (Q(0), eps):
            p_lower = ball(lower)
            powers = [p_lower**i for i in range(410)]
            terms = []
            for k, c in enumerate(jacobi_coeffs(198, 0, 6)):
                m = arb(0)
                for j, v in enumerate(phi):
                    r = 2*k+j+1
                    m += ball(v*weight0)*(1-powers[r])/r
                    m += ball(v*weight2)*(1-powers[r+2])/(r+2)
                terms.append(ball(c*x**k)*m)
            values.append(sum(terms))
        assert values[0] > 0 and values[1] < 0
        result[key] = {"epsilon_0": values[0].str(31), "finite_cutoff": values[1].str(31)}
    return result


def cutoff(lane, full):
    d = read_json(lane / "results/w1_hgamma_g2_g3_sm.json")["part1_a3b_cutoff_resolution"]
    lb, ub = [Q(d[k]) for k in ("eps_cert_lb_rational", "eps_refute_ub_rational")]
    z = Q(d["refutation_witness"]["z_rational"])
    assert ub - lb == Q(1, 10**19)
    assert max(199 * 202, 197 * 204) * lb**2 < Q(1, 100)
    ctx.dps = 210
    ctx.threads = 1
    moments = {w: cutoff_moments(lb, w) for w in (False, True)}
    witness = []
    for ms in (moments[False], cutoff_moments(ub, False)):
        witness.append(arb_poly([ball(c)*m for c, m in zip(jacobi_coeffs(197, 0, 6), ms)])(ball(z)))
    assert witness[0] > 0 and witness[1] < 0, witness
    results = {"lower": str(lb), "upper": str(ub), "gap": str(ub - lb), "z": str(z),
               "I3_at_lower": str(witness[0].str(32)), "I3_at_upper": str(witness[1].str(32)),
               "I3_reported_decimal_is_strict_upper_bound": bool(witness[1] <= ball(Q("-2.7013e-21"))),
               "universal_sharp_cutoff_counterexample": sharp_ir_counterexample()}
    if full:
        for b, first_j, weighted in JACOBI_CHANNELS:
            cells = tested = depth = 0
            min_bound = arb(1)
            for j in range(first_j, 201):
                n = j - first_j
                poly = arb_poly([ball(c)*m for c, m in zip(jacobi_coeffs(n, 0, b), moments[weighted])])
                good, visits, level, lower = certify_unit(poly)
                cells += good
                tested += visits
                depth = max(depth, level)
                min_bound = min(min_bound, lower)
            results[f"b{b}_{'K' if weighted else 'I'}"] = {
                "spins": 201-first_j, "terminal_cells": cells, "intervals_evaluated": tested,
                "max_depth": depth, "minimum_certified_positive": min_bound.str(15),
            }
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    parser.add_argument("mirror", type=Path)
    parser.add_argument("--full-cutoff", action="store_true")
    args = parser.parse_args()
    lane = args.repo / LANE
    print(json.dumps({"provenance": provenance(args.repo, args.mirror, lane),
                      "bounds": bounds(lane), "cutoff": cutoff(lane, args.full_cutoff)}, indent=2))
