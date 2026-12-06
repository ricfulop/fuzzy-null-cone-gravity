"""Build results/gate_bounds.json: every constant the repaired UV gate reads, as exact rationals.

The gate (uv_eft_gate.py) is stdlib-only and reads nothing else.  This builder
collects its inputs from three places and checks each one:

  * this lane's certificates: resolved weights, c1 totals and net beta^2
    coefficients (results/w2r_engine.json), the finite-IR corridor table
    (results/c2_corridor_table.json) and the C1 exact layer (results/c1_exact.json);
  * the MPS(3, 2) graviton-pole constants c0(eps) = A(eps) + Bq(eps) log 2 of
    phi_univ and of each gamma-gamma pole function phi_g, written as exact
    polynomials in eps and checked against mps.gravity_constant;
  * the single-channel Wave 25 A5 and A1c handoffs, read from the pinned inputs
    (SHA-256 verified against design_gate.json) and inherited unchanged.

Nothing is read from the results of the refuted Wave 26 lane.

    python gate_bounds.py            write results/gate_bounds.json
    python gate_bounds.py --check    rebuild and compare with the file on disk
"""
from __future__ import annotations

import hashlib
import os
import sys
from decimal import ROUND_FLOOR, Decimal, localcontext
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

LANE = Path(__file__).resolve().parent
REPO = LANE.parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

from flint import arb, ctx  # noqa: E402

import c2_finite_ir as C2  # noqa: E402
import compose as CM  # noqa: E402
import mps as MP  # noqa: E402
import verdict as V  # noqa: E402
import w2r_core as C  # noqa: E402

RESULTS = LANE / "results"
OUT = RESULTS / "gate_bounds.json"
W26 = "exploratory/wave26_1_coupled_multichannel_eft_sdp"
A5_INPUT = f"{W26}/inputs/a5_handoff.json"
A1C_INPUT = f"{W26}/inputs/a1c_handoff.json"
W26_DESIGN = f"{W26}/design_gate.json"
CHECK_EPS = [Q(1, 100), Q(1, 128), Q(1, 1000), Q(3, 4096), Q(1, 10 ** 6), Q(1, 10 ** 10), Q(1, 2 ** 1074),
             Q(2245193, 798435859375000000000000000000000000000000000)]


def qs(q: Q) -> str:
    return f"{q.numerator}/{q.denominator}"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def c0_polynomials(phi: list[Q]) -> tuple[list[Q], list[Q]]:
    """Coefficients (A_n), (B_n) with int_0^1 phi_eps / p^2 dp = a_1 log(1/eps) + sum A_n eps^n + log 2 sum B_n eps^n.

    With eta_k(eps) = sum_j c_kj eps^j (mps.eta_poly, c_k0 = 0 since a_0 = 0):
      A(eps) = sum_{j>=2} a_j (1 - eps^(j-1)) / (j-1) + (kappa-1) sum_k r_k eta_k(eps) / eps,
      B(eps) = (kappa-1) sum_k q_k eta_k(eps) / eps,
    where int_0^1 s^k (1-s)^2 / (1 + (kappa-1) s)^2 ds = r_k + q_k log kappa.
    """
    assert phi[0] == 0 and MP.KAPPA == 2
    cmat = MP.eta_poly(phi)
    deg = len(phi)
    A = [Q(0)] * deg
    B = [Q(0)] * deg
    A[0] = sum((a / (j - 1) for j, a in enumerate(phi) if j >= 2 and a), Q(0))
    for j, a in enumerate(phi):
        if j >= 2 and a:
            A[j - 1] -= a / (j - 1)
    for k in range(MP.K_PRIMARY):
        assert cmat[k][0] == 0
        r, q = MP.g_inv_p2(k)
        for j in range(1, deg):
            A[j - 1] += (MP.KAPPA - 1) * r * cmat[k][j]
            B[j - 1] += (MP.KAPPA - 1) * q * cmat[k][j]
    while len(A) > 1 and A[-1] == 0:
        A.pop()
    while len(B) > 1 and B[-1] == 0:
        B.pop()
    return A, B


def decimal_floor(q: Q, digits: int = 8) -> str:
    """q rounded down to `digits` significant digits, in scientific notation (a valid lower bound)."""
    with localcontext() as dctx:
        dctx.prec = digits
        dctx.rounding = ROUND_FLOOR
        return f"{Decimal(q.numerator) / Decimal(q.denominator):.{digits - 1}E}"


def peval(coeffs: list[Q], x: Q) -> Q:
    acc = Q(0)
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc


def build() -> dict[str, Any]:
    gate = V.load_strict_json(LANE / "design_gate.json")
    pins = gate["pinned_inputs_sha256"]
    for rel in (A5_INPUT, A1C_INPUT, W26_DESIGN):
        got = sha256(REPO / rel)
        if got != pins[rel]:
            raise SystemExit(f"pinned input SHA-256 mismatch for {rel}: {got}")
    engine = V.load_strict_json(RESULTS / "w2r_engine.json")
    c1x = V.load_strict_json(RESULTS / "c1_exact.json")
    c2 = V.load_strict_json(RESULTS / "c2_finite_ir.json")
    table_doc = V.load_strict_json(RESULTS / "c2_corridor_table.json")
    a5 = V.load_strict_json(REPO / A5_INPUT)
    a1c = V.load_strict_json(REPO / A1C_INPUT)
    w26_design = V.load_strict_json(REPO / W26_DESIGN)
    checks: dict[str, bool] = {}

    # ---- graviton-pole constants under MPS(3, 2) ----
    phi_u = C2.phi_univ()
    gg = {spec: C2.gg_phis(C.GG_COUPLED_SPECS[spec]) for spec in ("coupled_pure_g2", "coupled_rn_wgc")}
    pole_fns = {"phi_univ": phi_u, **{f"phi_g_{spec}": gg[spec]["g"] for spec in gg}}
    polys: dict[str, Any] = {}
    ok_poly = True
    for name, phi in pole_fns.items():
        A, B = c0_polynomials(phi)
        for eps in CHECK_EPS:
            a_ref, b_ref = MP.gravity_constant(phi, eps)
            ok_poly &= peval(A, eps) == a_ref and peval(B, eps) == b_ref
        lim = MP.gravity_constant_limit(phi)
        ok_poly &= (A[0], B[0]) == lim
        polys[name] = {"c1": qs(phi[1]), "A": [qs(c) for c in A], "B_log2": [qs(c) for c in B],
                       "c0_eps_to_0": {"A": qs(A[0]), "B_log2": qs(B[0])}}
    checks["c0_polynomials_match_exact_gravity_constant"] = ok_poly
    checks["phi_univ_pole_coefficient_23"] = phi_u[1] == 23

    # ---- coupled witnesses (this lane) ----
    psi5 = C.expand_om_poly_q([C.PSI5_SCALE], (5,), 6)
    psi4 = C.expand_om_poly_q([C.PSI4_SCALE], (4,), 6)
    mom = C2.moment
    m2_psi5, m4_psi5, m4_psi4 = mom(psi5, 2), mom(psi5, 4), mom(psi4, 4)
    checks["offdiag_moments_recomputed"] = (mom(psi5, 0), m2_psi5, m4_psi5, mom(psi4, 0), m4_psi4) == (
        Q(1), Q(3, 13), Q(9, 130), Q(1), Q(2, 39))
    witnesses: dict[str, Any] = {}
    ok_w = True
    for wid, wspec in sorted(gate["witnesses"].items()):
        rec = engine["witnesses"][wid]
        w = {k: Q(v) for k, v in rec["weights_resolved"].items()}
        g = lambda k: w.get(k, Q(0))  # noqa: E731
        spec = wspec["gg_spec"]
        wsum = g("w_hg") + g("w_hh") + g("w_psipsi") + g("w_hpsi")
        c1_gg = Q(wspec["c1_gg"])
        c1_tot = c1_gg + 23 * wsum
        net = Q(wspec["gamma_gg"]) - V.BETA2_PER_W * g("w_hg")
        ok_w &= rec["all_spin_blocks_certified"] is True and rec["n_failed_cells"] == 0
        ok_w &= Q(rec["c1_tot"]) == c1_tot and Q(rec["net_beta2"]) == net and net <= 0
        ok_w &= rec["weight_rule_followed"] is True and gg[spec]["g"][1] == c1_gg
        ok_w &= g("w_hg") == V.resolve_w_hg(Q(wspec["gamma_gg"]), Q(wspec["w26_1_weights"]["w_hg"]))
        terms: dict[str, Q] = {"g2": Q(1), "beta2": net}
        if spec == "coupled_rn_wgc":
            terms.update(abs_f2=Q(-1), abs_beta=-(4 + 2 * g("d_flip")))
        if wspec["block_dim"] >= 4:
            terms.update(c_hh=g("w_hh"), abs_beta_g3=-g("d_13") * m4_psi5, abs_c_R2F2=-g("d_24") * m2_psi5,
                         abs_g3=-g("d_34") * m2_psi5 / 2)
        if wspec["block_dim"] == 5:
            terms.update(c_4psi=g("w_psipsi"), abs_c_hpsi=-g("d_45") * m4_psi4)
        witnesses[wid] = {
            "block_dim": wspec["block_dim"], "gg_spec": spec,
            "weights_resolved": {k: qs(v) for k, v in sorted(w.items())},
            "margin": {"terms": {k: qs(v) for k, v in terms.items()}, "c1": qs(c1_tot), "c0_const": "0/1",
                       "c0_polys": {f"phi_g_{spec}": "1/1", "phi_univ": qs(wsum)}},
        }
    checks["coupled_witnesses_certified_and_consistent"] = ok_w

    # ---- single-channel layer ----
    a1c_b = a1c["e2_summary"]["benchmarks"]
    a5_c1 = Q(a5["c3_common_corridor_summary"]["common_c1"])
    lin_c1 = Q(a1c_b["lin_beta_matrix"]["c1_eff_exact_rational"])
    comp = gate["comparators_for_reporting_only"]
    checks["inherited_single_channel_values_match_frozen_comparators"] = (
        a5_c1 == Q(comp["A5_pure_c1"]) and Q(a1c_b["pure_g2_sharp"]["c1_eff_exact_rational"]) == Q(comp["A1c_pure_c1"])
        and Q(a1c_b["full_rn_wgc_matrix"]["c1_eff_exact_rational"]) == Q(comp["A1c_rn_wgc_c1"])
        and a5_c1 + 4 * lin_c1 == Q(comp["A5_cartesian_rn_wgc_c1"]))
    rn_terms = {"g2": "1/1", "abs_f2": "-1/1", "abs_beta": "-4/1"}

    def inherited(terms: dict[str, str], c1: Q, c0: Q | None, src: str) -> dict[str, Any]:
        return {"terms": terms, "c1": qs(c1), "c0_const": qs(c0 if c0 is not None else Q(0)), "c0_polys": {},
                "source": src, "c0_included": c0 is not None}

    beta2_per_w = V.exact_constants()["beta2_a_of_p"]
    checks["hgamma_beta2_coefficient_a_of_p"] = beta2_per_w == Q(1759, 660) == Q(gate["exact_constants"]["beta2_coeff_per_unit_w_hg_a_of_p"])
    hg_scale = 1 / beta2_per_w
    checks["hgamma_single_channel_log_coefficient"] = 23 * hg_scale == Q(gate["exact_constants"]["single_channel_hgamma_univ_log_coeff"])
    pure = gate["witnesses"]["pure_g2"]["w26_1_weights"]
    checks["hgamma_single_channel_certified_by_pure_witness"] = (
        engine["witnesses"]["pure_g2"]["all_spin_blocks_certified"] is True
        and set(engine["witnesses"]["pure_g2"]["weights_resolved"]) == {"w_hg"} and set(pure) == {"w_hg"})
    single = {
        "A5_single_g2": inherited({"g2": "1/1"}, a5_c1, None, "Wave 25 A5 common c1 (pinned handoff)"),
        "A1c_pure_g2": inherited({"g2": "1/1"}, Q(a1c_b["pure_g2_sharp"]["c1_eff_exact_rational"]),
                                 Q(a1c_b["pure_g2_sharp"]["c0_raw_exact_rational"]), "Wave 25 A1c pure_g2_sharp (pinned handoff)"),
        "A1c_lin_beta": inherited({"abs_beta": "-1/1"}, lin_c1, Q(a1c_b["lin_beta_matrix"]["c0_raw_exact_rational"]),
                                  "Wave 25 A1c lin_beta_matrix (pinned handoff)"),
        "A5_cartesian_rn_wgc": inherited(rn_terms, a5_c1 + 4 * lin_c1, None, "Wave 25 A5 c1 + 4 x A1c lin_beta c1 (pinned handoffs)"),
        "A1c_gg_2x2_rn_wgc": inherited(rn_terms, Q(a1c_b["full_rn_wgc_matrix"]["c1_eff_exact_rational"]),
                                       Q(a1c_b["full_rn_wgc_matrix"]["c0_raw_exact_rational"]),
                                       "Wave 25 A1c full_rn_wgc_matrix (pinned handoff)"),
        "W26_1R_hgamma_beta2_univ": {
            "terms": {"beta2": "-1/1"}, "c1": qs(23 * hg_scale), "c0_const": "0/1", "c0_polys": {"phi_univ": qs(hg_scale)},
            "source": "this lane: phi_univ on the lambda = -1 and +3 h-gamma diagonals with a(p) = (3/4)(1 - p^2), "
                      "beta^2 coefficient 1759/660 per unit weight, MPS(3, 2) c0(eps)", "c0_included": True},
    }

    # ---- corridor table: grid entries plus the named IR scales, as a running-maximum envelope ----
    # Each row certifies B* >= B for every eps <= eps_max (the perturbation bound is monotone in eps),
    # so the best certified value at eps_max is the maximum over all rows with eps_max' >= eps_max.
    entries = table_doc["entries"]
    rows = [(Q(e["eps_max"]), Q(e["B_star_min_lb"]), "grid") for e in entries]
    ctx.dps = 40
    ok_named = True
    for sname, eps in sorted(gate["ir_scales"]["named"].items()):
        recs = [c2["corridor"][wid][sname] for wid in sorted(c2["corridor"])]
        ok_named &= len(recs) == len(gate["witnesses"]) and all(r["certified"] is True for r in recs)
        e_min = min(Q(r["B_star_dyadic_exponent"]) for r in recs)
        b_lo = (arb(2) ** (arb(e_min.numerator) / e_min.denominator)).lower()
        rows.append((Q(eps), Q(CM.qlo(b_lo)), f"named:{sname}"))
    rows.sort(key=lambda r: (-r[0], -r[1]))
    merged: list[list[Any]] = []
    for eps, b, src in rows:
        if merged and merged[-1][0] == eps:
            continue                                    # equal eps: the larger B came first
        best = max(b, merged[-1][1]) if merged else b
        merged.append([eps, best, src])
    eps_list = [r[0] for r in merged]
    checks["corridor_table_descending_eps_and_monotone_B"] = (
        all(eps_list[i] > eps_list[i + 1] for i in range(len(eps_list) - 1))
        and all(merged[i][1] <= merged[i + 1][1] for i in range(len(merged) - 1))
        and eps_list[0] == Q(1, 100) and c2["corridor_table_monotone"] is True)
    checks["corridor_certified"] = (c2["checks"]["C2.corridor_certified_all_gate_witnesses"] is True and ok_named
                                    and all(r[1] > 0 for r in merged))
    corridor = [{"eps_max": qs(eps), "B_star_min_lb": qs(b), "B_star_min_decimal": decimal_floor(b),
                 "J_full_max": str((b - 1) // 2 if b >= 1 else -1), "row_source": src} for eps, b, src in merged]
    checks["c1_exact_layer_true"] = all(c1x[k] is True for k in gate["findings"]["C1"]["exact_checks"])

    sources = {
        "design_gate.json": sha256(LANE / "design_gate.json"),
        "results/w2r_engine.json": sha256(RESULTS / "w2r_engine.json"),
        "results/c1_exact.json": sha256(RESULTS / "c1_exact.json"),
        "results/c2_finite_ir.json": sha256(RESULTS / "c2_finite_ir.json"),
        "results/c2_corridor_table.json": sha256(RESULTS / "c2_corridor_table.json"),
        A5_INPUT: pins[A5_INPUT], A1C_INPUT: pins[A1C_INPUT], W26_DESIGN: pins[W26_DESIGN],
    }
    checks["no_refuted_results_read"] = not any("/results/" in k and k.startswith(W26) for k in sources)
    return {
        "schema": "w26_1r_gate_bounds_v1",
        "description": "Exact constants of the repaired Link-3 UV gate. Margin = sum(terms) + c1 log(1/eps) "
                       "+ [include_ir_const_c0] (c0_const + sum scale * (A(eps) + B_log2(eps) log 2)).",
        "M_P_GeV_default": qs(Q(w26_design["conventions_and_constants"]["M_P_GeV_exact"])),
        "m_IR_over_M_range": gate["ir_scales"]["gate_input_range"],
        "ir_prescription": "MPS(3, 2): moment-preserving smearing of phi_univ and of each gamma-gamma pole function "
                           "phi_g on [eps, 2 eps]; all Wilson-coefficient normalisations and zero conditions exact at finite eps",
        "pole_constants": polys,
        "single_channel": single,
        "coupled_multichannel": witnesses,
        "corridor_table": corridor,
        "checks": checks,
        "sources_sha256": sources,
    }


def main(argv: list[str]) -> int:
    doc = build()
    text = V.dump_strict_json(doc)
    bad = [k for k, v in doc["checks"].items() if v is not True]
    if len(argv) > 1 and argv[1] == "--check":
        same = OUT.exists() and OUT.read_text(encoding="utf-8") == text
        print(f"gate_bounds.json {'matches' if same else 'DIFFERS'}; failing checks: {bad}")
        return 0 if same and not bad else 1
    OUT.write_text(text, encoding="utf-8")
    print(f"wrote {OUT.name} sha256={hashlib.sha256(text.encode()).hexdigest()} failing checks: {bad}")
    return 0 if not bad else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
