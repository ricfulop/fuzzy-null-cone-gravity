"""Tasks P3 and P4 (bracket side): certified loop-equation brackets.

P3 (SU(2)): SU2Bootstrap at L = 8 with the fermion-insertion (Pfaffian-cofactor) hierarchy.  Both
endpoints are turned into exact rational bounds by certify.certify_bound (rounded interior dual,
exact projection onto the dual equalities, exact positive-definiteness by Bareiss leading minors).
Level conventions (decisions.tsv): bosonic moments <g^a> have x-degree <= L; insertion moments
<g^a / Pf> have numerator g-degree <= L/2 + n_extra.  n_extra = 0 is the strict reading of
"L_max <= 8" (every polynomial that appears has x-degree <= 8); n_extra = 1 is the headline convention
(numerator x-degree <= 10, net scaling dimension <= 4 because Pf has x-degree 6).

P4 (SU(3)): the general-N invariant relaxation (sun_invariant_bootstrap.py).  Only certified rows count.

CPU time is process time with the thread caps in force (OMP/OPENBLAS/MKL = 2).
"""
from __future__ import annotations

import json
import sys
import time
from fractions import Fraction

from certify import certify_bound
from su2_bootstrap import SU2Bootstrap
from sun_invariant_bootstrap import InvariantBootstrap

EXACT_SU2 = 0.43699099497108457       # P2 anchor (su2_reduction.anchor, 128 x 128 nested rule)


def fstr(q: Fraction) -> str:
    return f"{q.numerator}/{q.denominator}"


EPS_LADDER = (1e-9, 1e-8, 1e-7, 1e-6)


def cert_row(lp, target, eps_ladder=EPS_LADDER):
    """Certify both endpoints.  The interior margin eps is tried along a fixed ladder; the first
    certificate that passes the exact checks is kept (any passing certificate is a rigorous bound,
    a larger eps only loosens it).  All attempts are recorded."""
    out = {}
    for sense in ("min", "max"):
        attempts = []
        keep = None
        for eps in eps_ladder:
            r = certify_bound(lp, target, sense, eps=eps)
            ok = bool(r["equalities_exact"] and r["all_blocks_pd"])
            attempts.append({"eps": eps, "valid": ok, "bound_float": r["bound_float"],
                             "failed_blocks": [b[0] for b, p in zip(r["blocks"], r["block_pd"]) if not p],
                             "cpu_seconds": r["cpu_seconds"]})
            keep = r
            if ok:
                break
        r = keep
        out[sense] = {"bound_exact": fstr(r["bound"]), "bound_float": r["bound_float"],
                      "equalities_exact": r["equalities_exact"], "all_blocks_pd": r["all_blocks_pd"],
                      "valid": bool(r["equalities_exact"] and r["all_blocks_pd"]),
                      "solver_status": str(r["solver_status"]), "nullspace_dim": r["nullspace_dim"],
                      "rank_E": r["rank_E"], "correction_max": r["correction_max"], "eps": r["eps"],
                      "min_eig_after_projection": min(r["min_eig_after_projection"]),
                      "cpu_seconds": sum(a["cpu_seconds"] for a in attempts), "attempts": attempts}
    return out


def su2_row(L, n_extra, omega2=Fraction(1), exact=EXACT_SU2, certify=True, **kw):
    t0 = time.process_time()
    tw = time.time()
    bs = SU2Bootstrap(Fraction(omega2), L=L, n_extra=n_extra, **kw)
    t_build = time.process_time() - t0
    num = bs.bracket()
    row = {"L": L, "n_extra": n_extra, "omega2": fstr(Fraction(omega2)), "flags": {k: bool(v) for k, v in kw.items()},
           "counts": bs.counts, "numerical": {"lower": num["lower"], "upper": num["upper"],
                                              "status": [str(num["status_lower"]), str(num["status_upper"])]},
           "build_cpu_seconds": t_build}
    if certify:
        c = cert_row(bs.lp, bs.target())
        lo, hi = c["min"], c["max"]
        row["certified"] = c
        row["certified_valid"] = bool(lo["valid"] and hi["valid"])
        L_, U_ = Fraction(lo["bound_exact"].split("/")[0]) / int(lo["bound_exact"].split("/")[1]), \
            Fraction(hi["bound_exact"].split("/")[0]) / int(hi["bound_exact"].split("/")[1])
        row["cert_lower"] = float(L_)
        row["cert_upper"] = float(U_)
        row["cert_width_rel_to_exact"] = float(U_ - L_) / exact
        row["cert_contains_exact"] = bool(float(L_) <= exact <= float(U_))
    row["exact_reference"] = exact
    row["total_cpu_seconds"] = time.process_time() - t0
    row["wall_seconds"] = time.time() - tw
    return row


def p3(full=True):
    out = {"headline": None, "levels": [], "omega_sensitivity": [], "ablations": []}
    for L in (4, 6, 8):
        for nx in ((0, 1, 2) if L == 8 else (0, 1)):
            row = su2_row(L, nx)
            out["levels"].append(row)
            if L == 8 and nx == 1:
                out["headline"] = row
            print(f"[p3] L={L} n_extra={nx} cert=[{row.get('cert_lower')}, {row.get('cert_upper')}] "
                  f"valid={row.get('certified_valid')} cpu={row['total_cpu_seconds']:.1f}s", file=sys.stderr, flush=True)
    # ablation: drop the loop equations of the insertion functional (numerical only)
    row = su2_row(8, 1, certify=False, insertion_sd=False)
    out["ablations"].append({"what": "no insertion-functional loop equations", **row})
    row = su2_row(8, 1, certify=False, loc_products=False)
    out["ablations"].append({"what": "no product localizers (g1 g2, g1 g2 g3)", **row})
    if full:
        from su2_reduction import nested_quadrature
        for om2 in (Fraction(1, 4), Fraction(1, 2), Fraction(2), Fraction(4)):
            om = float(om2) ** 0.5
            ex = nested_quadrature(om, 128, 128)["e1"] / 8.0
            ex_lo = nested_quadrature(om, 64, 64)["e1"] / 8.0
            row = su2_row(8, 1, omega2=om2, exact=ex)
            row["exact_two_resolution_abs_diff"] = abs(ex - ex_lo)
            out["omega_sensitivity"].append(row)
            print(f"[p3] Omega^2={om2} exact={ex:.10f} cert=[{row.get('cert_lower')}, {row.get('cert_upper')}] "
                  f"valid={row.get('certified_valid')}", file=sys.stderr, flush=True)
    h = out["headline"]
    out["criterion"] = {"L_max": 8, "rel_width_target": 0.01, "cpu_budget_seconds": 3600.0,
                        "headline_rel_width": h["cert_width_rel_to_exact"],
                        "headline_contains": h["cert_contains_exact"],
                        "headline_cpu_seconds": h["total_cpu_seconds"],
                        "pass_declared_convention": bool(h["certified_valid"] and h["cert_contains_exact"]
                                                         and h["cert_width_rel_to_exact"] <= 0.01
                                                         and h["total_cpu_seconds"] <= 3600.0)}
    strict = [r for r in out["levels"] if r["L"] == 8 and r["n_extra"] == 0][0]
    out["criterion"]["strict_rel_width"] = strict["cert_width_rel_to_exact"]
    out["criterion"]["pass_strict_reading"] = bool(strict["certified_valid"] and strict["cert_contains_exact"]
                                                   and strict["cert_width_rel_to_exact"] <= 0.01)
    return out


def p4_bracket(mc_mean=None):
    """SU(3) (and SU(2) comparison) invariant relaxation; certified rows only count."""
    rows = []
    for N, D, scales, grad, use_u in ((3, 12, (8, 4, 1), False, False), (3, 16, (8, 4, 1), False, False),
                                      (2, 12, (4, 1, 1), False, False), (3, 16, (8, 4, 32), True, True)):
        t0 = time.process_time()
        bs = InvariantBootstrap(N, Fraction(1), D=D, use_gradient=grad, use_u=use_u, scales=scales)
        num = bs.bracket()
        row = {"N": N, "D": D, "scales": list(scales), "use_gradient": grad, "use_u": use_u, "counts": bs.counts,
               "numerical": {"lower": num["lower"], "upper": num["upper"], "status": [str(s) for s in num["status"]]}}
        try:
            c = cert_row(bs.lp, bs.target())
            row["certified"] = c
            row["certified_valid"] = bool(c["min"]["valid"] and c["max"]["valid"])
            if row["certified_valid"]:
                lo = Fraction(c["min"]["bound_exact"].split("/")[0]) / int(c["min"]["bound_exact"].split("/")[1])
                hi = Fraction(c["max"]["bound_exact"].split("/")[0]) / int(c["max"]["bound_exact"].split("/")[1])
                row["cert_lower"], row["cert_upper"] = float(lo), float(hi)
        except Exception as exc:          # numerical failure of the dual solve: record, never count
            row["certified_valid"] = False
            row["certification_error"] = type(exc).__name__
        row["cpu_seconds"] = time.process_time() - t0
        rows.append(row)
        print(f"[p4] N={N} D={D} grad={grad} num=[{num['lower']:.5f},{num['upper']:.5f}] "
              f"cert_valid={row['certified_valid']} {row.get('cert_lower')} {row.get('cert_upper')}",
              file=sys.stderr, flush=True)
    best = [r for r in rows if r["N"] == 3 and r["certified_valid"]]
    best = min(best, key=lambda r: r["cert_upper"] - r["cert_lower"]) if best else None
    out = {"rows": rows, "best_certified_su3": None}
    if best is not None:
        out["best_certified_su3"] = {"D": best["D"], "lower": best["cert_lower"], "upper": best["cert_upper"],
                                     "width": best["cert_upper"] - best["cert_lower"]}
        if mc_mean is not None:
            out["best_certified_su3"]["mc_mean"] = mc_mean
            out["best_certified_su3"]["rel_width_vs_mc"] = (best["cert_upper"] - best["cert_lower"]) / mc_mean
            out["best_certified_su3"]["contains_mc"] = bool(best["cert_lower"] <= mc_mean <= best["cert_upper"])
    return out


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "p3"
    if what == "p3":
        print(json.dumps(p3(), indent=1, allow_nan=False))
    else:
        import os
        mc_file = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "mc_su3.json")
        with open(mc_file) as fh:
            mc_mean = json.load(fh)["observables"]["TrX1sq_over_N"]["mean"]
        print(json.dumps(p4_bracket(mc_mean), indent=1, allow_nan=False))
