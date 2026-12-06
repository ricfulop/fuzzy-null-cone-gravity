"""Independent exact provenance, bound, outward-decimal and cutoff checks (adapted from the X26-1 audit).

Adapted from exploratory/wave26_audit_x26_1_coupled_multichannel_eft_sdp/exact_checks.py, which is
SHA-256 pinned in design_gate.json.  What changed and why:

  provenance   The audit pinned the refuted head.  Here: the baseline and this lane's freeze commit are
               ancestors of HEAD, the three quarantined commits are not, design_gate.json and verdict.py
               equal their freeze-commit bytes, and every pinned input matches its SHA-256.
  bounds       The audit recomputed the refuted lane's stated net beta^2 with the constant weight 3.  Here
               every witness is recomputed from its functional coefficients with the a(p) weight
               4 alpha (mu0 - mu2) = 1759/660 and the resolved w_hg, and compared with this lane's engine.
  m1           The refuted lane's J = 200 witness is re-evaluated at its pinned eps_refute_ub.  The value
               is negative; -2.70129e-21 is an outward (valid) upper bound and -2.7013e-21 is not.  The
               negative-control labels are recomputed: I3 = -43/77 and K3 = -61/572.
  sharp cut    The J = 201, x = 1/2, eps = 1/1000 counterexample is recomputed for both residue forms
               and compared with the MPS(3, 2) prescription of this lane.

    python exact_checks.py        write results/exact_checks.json
"""
from __future__ import annotations

import hashlib
import os
import subprocess
import sys
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path
from typing import Any

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

LANE = Path(__file__).resolve().parent
REPO = LANE.parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

from flint import arb, arb_poly, ctx, fmpq, fmpq_poly  # noqa: E402

import mps as MP  # noqa: E402
import verdict as V  # noqa: E402
import w2r_core as C  # noqa: E402  (functional coefficients only)

FREEZE = "3807f3d8c7ffe8664ef6215c6ecb236c96a4a6e3"
LANE_REL = "exploratory/wave29_w26_1r_coupled_eft_sdp_repair"
W26 = REPO / "exploratory" / "wave26_1_coupled_multichannel_eft_sdp"
RESULTS = LANE / "results"
PHI_U = {1: 23, 2: 30, 3: 395}
HMRV_C1_UPPER = Q("24.2571")       # Henriksson, McPeak, Russo and Vichi, arXiv:2203.08164v2, Eq. (1.12)


def git(*args: str) -> str:
    return subprocess.check_output(["git", "-C", str(REPO), *args]).decode()


def is_ancestor(ref: str) -> int:
    return subprocess.run(["git", "-C", str(REPO), "merge-base", "--is-ancestor", ref, "HEAD"],
                          stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def provenance() -> dict[str, Any]:
    gate = V.load_strict_json(LANE / "design_gate.json")
    base = gate["git_baseline"]["base_commit"]
    quarantine = gate["git_baseline"]["quarantined_non_ancestors"]
    ancestry = {base: is_ancestor(base), FREEZE: is_ancestor(FREEZE)}
    ancestry.update({q: is_ancestor(q) for q in quarantine})
    frozen = {}
    for name in ("design_gate.json", "verdict.py"):
        blob = subprocess.check_output(["git", "-C", str(REPO), "show", f"{FREEZE}:{LANE_REL}/{name}"])
        frozen[name] = blob == (LANE / name).read_bytes()
    pins = {rel: sha256(REPO / rel) == digest for rel, digest in gate["pinned_inputs_sha256"].items()}
    checks = {
        "baseline_is_ancestor": ancestry[base] == 0,
        "freeze_is_ancestor": ancestry[FREEZE] == 0,
        "quarantine_absent": all(ancestry[q] == 1 for q in quarantine),
        "frozen_files_equal_freeze_commit": all(frozen.values()),
        "pinned_inputs_match": all(pins.values()),
    }
    return {"ancestry_exit_codes": ancestry, "frozen_equal": frozen, "pinned_inputs_checked": len(pins),
            "pinned_mismatches": sorted(k for k, ok in pins.items() if not ok), "checks": checks, "ok": all(checks.values())}


# ---------------------------------------------------------------------------
# Bounds of the resolved witnesses
# ---------------------------------------------------------------------------
def moment(coeffs: dict[int, Q], order: int, envelope: int) -> Q:
    """int_0^1 (1-p)^envelope sum_k c_k p^k p^order dp."""
    return sum((c * Q(factorial(k + order) * factorial(envelope), factorial(k + order + envelope + 1))
                for k, c in coeffs.items()), Q(0))


def expanded(coeffs: dict[int, Q], envelope: int) -> list[Q]:
    terms = [Q(0)] * (max(coeffs) + envelope + 1)
    for k, c in coeffs.items():
        for j in range(envelope + 1):
            terms[k + j] += c * (-1) ** j * comb(envelope, j)
    return terms


def c0_raw(terms: list[Q]) -> Q:
    return sum((c / (k - 1) for k, c in enumerate(terms) if k >= 2), Q(0))


def bounds() -> dict[str, Any]:
    gate = V.load_strict_json(LANE / "design_gate.json")
    engine = V.load_strict_json(RESULTS / "w2r_engine.json")
    w26 = V.load_strict_json(W26 / "results" / "w2_coupled_multichannel_sdp.json")["gg_coupled_functional_coefficients_exact"]
    a1c = V.load_strict_json(W26 / "inputs" / "a1c_handoff.json")["e2_summary"]["benchmarks"]
    a5 = Q(V.load_strict_json(W26 / "inputs" / "a5_handoff.json")["c3_common_corridor_summary"]["common_c1"])
    alpha = Q(3, 4)
    mu0, mu2 = moment({k: Q(v) for k, v in PHI_U.items()}, 0, 6), moment({k: Q(v) for k, v in PHI_U.items()}, 2, 6)
    beta2_per_w = 4 * alpha * (mu0 - mu2)
    univ_c0 = c0_raw(expanded({k: Q(v) for k, v in PHI_U.items()}, 6))
    checks: dict[str, bool] = {
        "phi_univ_normalised": mu0 == 1 and expanded({k: Q(v) for k, v in PHI_U.items()}, 6)[1:3] == [23, -108],
        "beta2_per_unit_weight_1759_over_660": beta2_per_w == Q(1759, 660),
        "beta2_constant_a_would_be_3": 4 * alpha * mu0 == 3,
        "hgamma_log_coefficient_15180_over_1759": 23 / beta2_per_w == Q(15180, 1759),
    }
    rows: dict[str, Any] = {}
    for wid, ws in gate["witnesses"].items():
        spec_name = ws["gg_spec"]
        spec = C.GG_COUPLED_SPECS[spec_name]
        same_as_w26 = all([str(Q(a)) for a in spec[k]] == [str(Q(b)) for b in w26[spec_name][k]]
                          for k in ("cg", "cf", "ch", "c0", "cb"))
        g, f, h, null, b = [dict(enumerate(map(Q, spec[k]), start))
                            for k, start in (("cg", 1), ("cf", 1), ("ch", 2), ("c0", 1), ("cb", 3))]
        m = lambda co, order: moment(co, order, 3)  # noqa: E731
        normalised = (m(g, 0) == 1 and m(f, 2) == 0 and m(h, 2) == 0 and m(g, 2) + m(null, 2) == 0
                      and m(null, 4) + m(b, 4) / 4 == 0)
        gamma = 4 * m(g, 2) + 5 * m(f, 2) - m(b, 2)
        ew = engine["witnesses"][wid]
        pinned = {k: Q(v) for k, v in ws["w26_1_weights"].items()}
        resolved = {k: Q(v) for k, v in ew["weights_resolved"].items()}
        wsum = sum((resolved.get(k, Q(0)) for k in ("w_hg", "w_hh", "w_psipsi", "w_hpsi")), Q(0))
        c1 = g[1] + 23 * wsum
        c0 = c0_raw(expanded(g, 3)) + univ_c0 * wsum
        net = gamma - beta2_per_w * resolved["w_hg"]
        rule = V.resolve_w_hg(gamma, pinned["w_hg"]) == resolved["w_hg"]
        only_w_hg_changed = all(resolved[k] == pinned[k] for k in pinned if k != "w_hg")
        if spec_name == "coupled_pure_g2":
            refs = {"A5": a5, "A1c": Q(a1c["pure_g2_sharp"]["c1_eff_exact_rational"]), "HMRV_2203.08164v2": HMRV_C1_UPPER}
        else:
            refs = {"A5": a5 + 4 * Q(a1c["lin_beta_matrix"]["c1_eff_exact_rational"]),
                    "A1c": Q(a1c["full_rn_wgc_matrix"]["c1_eff_exact_rational"])}
        wchecks = {
            "functional_equals_pinned_w26_coefficients": same_as_w26,
            "functional_normalisations": normalised,
            "gamma_equals_frozen_gate": gamma == Q(ws["gamma_gg"]),
            "c1_gg_equals_frozen_gate": g[1] == Q(ws["c1_gg"]),
            "weight_rule_followed": rule and only_w_hg_changed,
            "c1_equals_engine": c1 == Q(ew["c1_tot"]),
            "c0_raw_equals_engine": c0 == Q(ew["c0_tot_eps0_raw"]),
            "net_beta2_equals_engine": net == Q(ew["net_beta2"]),
            "net_beta2_nonpositive": net <= 0,
        }
        rows[wid] = {"gamma_beta2": str(gamma), "w_hg_pinned": str(pinned["w_hg"]), "w_hg_resolved": str(resolved["w_hg"]),
                     "net_beta2": str(net), "c1": str(c1), "c0_raw": str(c0),
                     "c1_relative_to_comparators_percent": {k: float(100 * (c1 / v - 1)) for k, v in refs.items()},
                     "checks": wchecks}
        checks[f"{wid}.all"] = all(wchecks.values())
    return {"mu0": str(mu0), "mu2": str(mu2), "alpha3": str(alpha), "beta2_per_unit_w_hg": str(beta2_per_w),
            "c0_raw_phi_univ": str(univ_c0), "witnesses": rows, "checks": checks, "ok": all(checks.values()),
            "comparator_note": "HMRV 24.2571 is the c1 upper bound of Henriksson, McPeak, Russo and Vichi "
                               "(arXiv:2203.08164v2, Eq. (1.12)); comparators are for reporting only."}


# ---------------------------------------------------------------------------
# m1: outward decimal and labels
# ---------------------------------------------------------------------------
def jacobi_coeffs(n: int, a: int, b: int) -> list[Q]:
    """P_n^(a,b)(1-2y) = binom(n+a, n) 2F1(-n, n+a+b+1; a+1; y), coefficients of y^k."""
    out = [Q(comb(n + a, n))]
    for k in range(n):
        out.append(out[-1] * Q((k - n) * (n + a + b + 1 + k), (k + 1) * (a + 1 + k)))
    return out


def _dyadic(x: arb) -> str:
    """Exact value of an exact arb (an endpoint) as 'p/q'."""
    man, exp = x.mid().man_exp()
    man, exp = int(man), int(exp)
    v = Q(man << exp) if exp >= 0 else Q(man, 1 << (-exp))
    assert arb(fmpq(v.numerator, v.denominator)) == x
    return f"{v.numerator}/{v.denominator}"


def ball(x: Q) -> arb:
    return arb(fmpq(x.numerator, x.denominator))


def cutoff_moments(eps: Q, n_moments: int) -> list[arb]:
    """int_eps^1 phi84(p) p^(2k) dp for the refuted lane's phi84 = (1-p)^4 (84 p - 189 p^2)."""
    poly = expanded({1: Q(84), 2: Q(-189)}, 4)
    e = ball(eps)
    return [sum((ball(c) * (1 - e ** (2 * k + j + 1)) / (2 * k + j + 1) for j, c in enumerate(poly) if c), arb(0))
            for k in range(n_moments)]


def m1_checks() -> dict[str, Any]:
    d = V.load_strict_json(W26 / "results" / "w1_hgamma_g2_g3_sm.json")["part1_a3b_cutoff_resolution"]
    lb, ub = Q(d["eps_cert_lb_rational"]), Q(d["eps_refute_ub_rational"])
    wit = d["refutation_witness"]
    z = Q(wit["z_rational"])
    ctx.dps = 210
    vals = []
    for eps in (lb, ub):
        ms = cutoff_moments(eps, 198)
        vals.append(arb_poly([ball(c) * mm for c, mm in zip(jacobi_coeffs(197, 0, 6), ms)])(ball(z)))
    at_lb, at_ub = vals
    corrected, reported = Q("-2.70129e-21"), Q("-2.7013e-21")
    # labels: HMRV Example-1 smearing at c1 = 30 (refuted lane's negative control), J = 5, z = 1
    p30 = {1: Q(30), 2: Q(2100 - 51 * 30, 8), 3: Q(63 * (30 - 60), 8)}
    phi30 = expanded(p30, 3)
    jc = jacobi_coeffs(2, 0, 6)
    I3 = sum((c * phi_j / (2 * k + j + 1) for k, c in enumerate(jc) for j, phi_j in enumerate(phi30) if phi_j), Q(0))
    K3 = I3 - sum((c * phi_j / (2 * k + 2 + j + 1) for k, c in enumerate(jc) for j, phi_j in enumerate(phi30) if phi_j), Q(0))
    c1x = V.load_strict_json(RESULTS / "c1_exact.json")["w1_negative_control"]
    checks = {
        "witness_J_is_200_channel_lambda3_I": wit["J"] == 200 and wit["channel"] == "lambda_3_I",
        "witness_positive_at_eps_cert_lb": bool(at_lb > 0),
        "witness_negative_at_eps_refute_ub": bool(at_ub < 0),
        "m1.outward_decimal_valid": bool(at_ub <= ball(corrected)) and not bool(at_ub <= ball(reported)),
        "reported_decimal_not_an_upper_bound": bool(at_ub > ball(reported)),
        "m1.labels_exact": I3 == Q(-43, 77) and K3 == Q(-61, 572) and Q(c1x["I3"]) == I3 and Q(c1x["K3"]) == K3,
    }
    return {"eps_cert_lb": str(lb), "eps_refute_ub": str(ub), "z": str(z),
            "I3_at_eps_cert_lb": at_lb.str(20), "I3_at_eps_refute_ub": at_ub.str(20),
            "I3_at_eps_refute_ub_interval_exact": [_dyadic(at_ub.lower()), _dyadic(at_ub.upper())],
            "outward_upper_bound_decimal": "-2.70129e-21", "reported_decimal_rejected": "-2.7013e-21",
            "labels": {"I3": str(I3), "K3": str(K3)}, "checks": checks, "ok": all(checks.values())}


# ---------------------------------------------------------------------------
# Sharp-cutoff counterexample and the MPS(3, 2) prescription
# ---------------------------------------------------------------------------
def sharp_ir_counterexample() -> dict[str, Any]:
    """J = 201, lambda = +3, x = 1/2, eps = 1/1000 (m^-6 stripped): constant a and a(p) residues."""
    x, eps, a = Q(1, 2), Q(1, 1000), Q(3, 4)
    phi = expanded({k: Q(v) for k, v in PHI_U.items()}, 6)
    ctx.dps = 120
    out: dict[str, Any] = {"J": 201, "x": str(x), "epsilon": str(eps)}
    ok = True
    phi_poly = MP.phi_poly(phi)
    et = MP.eta(phi, eps)
    for key, a_p2, mode in (("constant_a", Q(0), "constant"), ("a_of_p", a, "a_of_p")):
        w0, w2 = 1 - a * x, x * (a_p2 - 1)
        vals = []
        for lower in (Q(0), eps):
            tot = Q(0)
            for k, c in enumerate(jacobi_coeffs(198, 0, 6)):
                mom = Q(0)
                for j, v in enumerate(phi):
                    if not v:
                        continue
                    r = 2 * k + j + 1
                    mom += v * w0 * (1 - lower ** r) / r + v * w2 * (1 - lower ** (r + 2)) / (r + 2)
                tot += c * x ** k * mom
            vals.append(tot)
        kern = MP.kernel_poly("d3", 201, x, a_mode=mode)
        mps_val = MP.qf(MP.smeared_value(phi_poly, kern, eps, et))
        zero_val = MP.qf(MP.zero_cut_value(phi_poly, kern))
        row = {"zero_cut": float(vals[0]), "sharp_cut": float(vals[1]), "mps_3_2": float(mps_val),
               "zero_cut_matches_mps_module": zero_val == vals[0],
               "zero_positive": vals[0] > 0, "sharp_negative": vals[1] < 0, "mps_positive": mps_val > 0}
        ok &= row["zero_positive"] and row["sharp_negative"] and row["mps_positive"] and row["zero_cut_matches_mps_module"]
        out[key] = row
    out["ok"] = bool(ok)
    return out


def main() -> int:
    prov = provenance()
    bnd = bounds()
    m1 = m1_checks()
    sharp = sharp_ir_counterexample()
    checks = {
        "provenance_ok": prov["ok"],
        "bounds_recomputed_ok": bnd["ok"],
        "m1.outward_decimal_valid": m1["checks"]["m1.outward_decimal_valid"],
        "m1.labels_exact": m1["checks"]["m1.labels_exact"],
        "m1_witness_ok": m1["ok"],
        "sharp_cutoff_counterexample_and_mps_ok": sharp["ok"],
    }
    checks["REG.exact_checks_adapted"] = all(checks.values())
    doc = {"adapted_from": "exploratory/wave26_audit_x26_1_coupled_multichannel_eft_sdp/exact_checks.py",
           "checks": checks, "provenance": prov, "bounds": bnd, "m1": m1, "sharp_cutoff": sharp}
    (RESULTS / "exact_checks.json").write_text(V.dump_strict_json(doc), encoding="utf-8")
    for k, v in checks.items():
        print(f"{k}: {v}")
    return 0 if all(checks.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
