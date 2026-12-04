"""Probe 4: replay of the last flux row of Table 2 of arXiv:1312.0014 (Example 1, dP6 model).

NUMERICAL module (floating point). Independent of 23C's solver_calc.py. The GV invariants are
read, as inert text, from the arXiv ancillary file fetched by fetch_sources.py; they are not
committed (see report, finding M3 on redistribution).

Conventions tested (all reported):
  kij_mode  'grad': K_ij symmetrized (F_i = dF/du^i, a genuine prepotential gradient)
            'app' : the appendix's nonsymmetric K_ij as printed in eq. periodVectorCY3LV
            'appT': its transpose
  wsign     W = (N - tau Nt).X + wsign (M - tau Mt).F   (eq. 2.9 has wsign = -1, eq. flux_ori +1)
  order     placement of the printed 8-tuple entries on the symplectic indices (0,1,4)
  sign      flux ansatz (Mt, Nt) = (-N, M) up to an overall sign
"""

import argparse
import itertools
import json
import os
from pathlib import Path
import re

import numpy as np
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
ZETA3 = 1.2020569031595942854
CHI = -132
# Triple intersections from C_0 of Example 1 (indices 0..3 = u1..u4); the (u1)(u4)^2 term is -9/2.
KT = np.zeros((4, 4, 4))
for idx, val in [((0, 0, 3), 3), ((0, 1, 3), 3), ((0, 2, 3), 3), ((1, 2, 3), 3),
                 ((0, 3, 3), 9), ((1, 3, 3), 6), ((2, 3, 3), 6), ((3, 3, 3), 15)]:
    for p in set(itertools.permutations(idx)):
        KT[p] = val
KIJ = np.zeros((4, 4))  # as printed (nonsymmetric)
KIJ[0, 3], KIJ[1, 3], KIJ[2, 3], KIJ[3, 3], KIJ[3, 0] = -4.5, -3, -3, -7.5, -1.5
KI = np.array([1.5, 1.0, 1.0, 33 / 12])
# F contains the constant c = -i zeta(3) 33/(4 pi^3) = -zeta(3) chi/2 /(2 pi i)^3 ... ; F_0 = 2F - u.dF
# therefore carries K0 = 2c = -zeta(3) * 132 / (2 pi i)^3.
K0 = -ZETA3 * (-CHI) / (2j * np.pi) ** 3
PUBLISHED = {"Q": 18, "tuple": (1, 2, 0, 2, 2, 2, 0, -1),
             "u": [1.13 + 0.473j, -0.327 + 2.02j, -0.327 + 2.02j, -0.583 + 0.103j],
             "tau": -1.5 + 3.44j, "g_s": 0.29, "W0": -120.3 - 38.86j, "abs_W0": 126.5,
             "ratio_inst_total": 0.014, "ratio_inst_leading_max": 0.0257}
SOURCE_ISSUES = [
    {"where": "modstab37.tex l.2052 (eq. periodVectorCY3LV)",
     "issue": "F_i uses -K_ij u^j with the nonsymmetric K_ij of the example; this is not dF/du^i"},
    {"where": "modstab37.tex l.2055 (eq. flux_ori)",
     "issue": "W = N.X + M.F, opposite relative sign to eq. (2.9) W = (f - tau h).Pi = N.X - M.F"},
    {"where": "modstab37.tex l.2064",
     "issue": "commented author note: 'Check! ... I think it should be +M^i K_i and there might be "
              "an opposite sign with respect to the N_K contributions'"},
    {"where": "eq. (2.25) vs K_0", "issue": "GV sum written n_beta Li3 without (2 pi i)^-3"},
    {"where": "modstab37.tex l.736", "issue": "C_0 printed with 1/6! instead of 1/3!"},
    {"where": "footnote to the example", "issue": "K_ij shifted by 8 for the conifold period"},
]


def periods(u, kij_mode):
    ku = np.einsum("ijk,k->ij", KT, u)
    k2 = ku @ u
    k3 = u @ k2
    S = {"grad": (KIJ + KIJ.T) / 2, "app": KIJ, "appT": KIJ.T}[kij_mode]
    Fi = -0.5 * k2 - S @ u + KI
    F0 = k3 / 6 + KI @ u + K0
    dFi = -ku - S
    dF0 = 0.5 * k2 + KI
    X = np.r_[1, u]
    Fv = np.r_[F0, Fi]
    J = np.vstack([np.zeros(4), np.eye(4), dF0, dFi])
    return X, Fv, J


def fluxes(t, order=(0, 1, 4), sign=1):
    Nt, Mt = np.zeros(5), np.zeros(5)
    Nt[order[0]], Nt[order[1]], Nt[order[2]] = t[0], t[1], t[3]
    Nt[2] = Nt[3] = t[2]
    Mt[order[0]], Mt[order[1]], Mt[order[2]] = t[4], t[5], t[7]
    Mt[2] = Mt[3] = t[6]
    return sign * Nt, -sign * Mt, Mt, Nt  # M, N, Mt, Nt


def flux_charge(t):
    _, _, Mt, Nt = fluxes(t)
    return int(round(Nt @ Nt + Mt @ Mt))  # Q = M.Nt - Mt.N with M = Nt, N = -Mt


def superpotential(u, tau, flux, kij_mode, wsign):
    M, N, Mt, Nt = flux
    X, Fv, J = periods(np.asarray(u, dtype=complex), kij_mode)
    a, b = N - tau * Nt, M - tau * Mt
    W = a @ X + wsign * (b @ Fv)
    dW = a @ J[:5] + wsign * (b @ J[5:])
    norm = 1j * (np.conj(X) @ Fv - np.conj(Fv) @ X)
    dnorm = 1j * (np.conj(X) @ J[5:] - np.conj(Fv) @ J[:5])
    DW = dW - dnorm / norm * W
    DWt = -(Nt @ X + wsign * (Mt @ Fv)) - W / (tau - np.conj(tau))
    return W, DW, DWt, float(norm.real)


def variants(include_orders=True):
    orders = list(itertools.permutations((0, 1, 4))) if include_orders else [(0, 1, 4)]
    for kij_mode in ("grad", "app", "appT"):
        for wsign in (-1, 1):
            for order in orders:
                for sign in (1, -1):
                    yield kij_mode, wsign, order, sign


def published_point_scan():
    u, tau = np.array(PUBLISHED["u"]), PUBLISHED["tau"]
    rows = []
    for kij_mode, wsign, order, sign in variants():
        W, DW, DWt, nrm = superpotential(u, tau, fluxes(PUBLISHED["tuple"], order, sign), kij_mode, wsign)
        rows.append({"kij": kij_mode, "wsign": wsign, "order": list(order), "sign": sign,
                     "W": [W.real, W.imag], "max_abs_F": float(max(np.max(np.abs(DW)), abs(DWt))),
                     "dist_W0": float(min(abs(w - PUBLISHED["W0"]) for w in (W, -W, np.conj(W), -np.conj(W)))),
                     "norm": nrm})
    base = next(r for r in rows if r["kij"] == "grad" and r["wsign"] == -1 and r["order"] == [0, 1, 4]
                and r["sign"] == 1)
    return {"n_variants": len(rows), "baseline_23C_frame": base,
            "min_max_abs_F": min(r["max_abs_F"] for r in rows),
            "min_dist_W0": min(r["dist_W0"] for r in rows)}


def solve_tau(u, flux, kij_mode, wsign):
    M, N, Mt, Nt = flux
    X, Fv, _ = periods(np.asarray(u, dtype=complex), kij_mode)
    f = N @ np.conj(X) + wsign * (M @ np.conj(Fv))
    h = Nt @ np.conj(X) + wsign * (Mt @ np.conj(Fv))
    return f / h


def multistart(n_starts, seed=11, include_orders=False):
    rng = np.random.default_rng(seed)
    target_gs, target_W = PUBLISHED["g_s"], PUBLISHED["abs_W0"]
    roots, best = [], None
    for kij_mode, wsign, order, sign in variants(include_orders):
        flux = fluxes(PUBLISHED["tuple"], order, sign)
        def resid(x):
            u = x[0:4] + 1j * x[4:8]
            tau = x[8] + 1j * x[9]
            _, DW, DWt, _ = superpotential(u, tau, flux, kij_mode, wsign)
            r = np.r_[DW, DWt]
            return np.r_[r.real, r.imag]
        for _ in range(n_starts):
            x0 = np.r_[rng.uniform(-2, 2, 4), rng.uniform(0.05, 3, 4), rng.uniform(-2, 2), rng.uniform(0.5, 6)]
            sol = least_squares(resid, x0, xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=400)
            if sol.cost > 1e-16 or sol.x[9] <= 0:
                continue
            u = sol.x[0:4] + 1j * sol.x[4:8]
            tau = sol.x[8] + 1j * sol.x[9]
            W, _, _, nrm = superpotential(u, tau, flux, kij_mode, wsign)
            in_cone = bool(np.all(u.imag > 0))
            rec = {"kij": kij_mode, "wsign": wsign, "sign": sign, "g_s": float(1 / tau.imag),
                   "abs_W": float(abs(W)), "norm": nrm, "positive_cone": in_cone,
                   "u": [[z.real, z.imag] for z in u], "tau": [tau.real, tau.imag]}
            roots.append(rec)
            score = abs(rec["g_s"] - target_gs) / target_gs + abs(rec["abs_W"] - target_W) / target_W
            if in_cone and nrm > 0 and (best is None or score < best[0]):
                best = (score, rec)
    distinct = {(r["kij"], r["wsign"], r["sign"], round(r["g_s"], 6), round(r["abs_W"], 4)) for r in roots}
    return {"n_starts_per_variant": n_starts, "n_variants": 2 * 3 * 2 if not include_orders else 72,
            "n_converged": len(roots), "n_distinct": len(distinct),
            "n_physical_positive_cone": sum(1 for r in roots if r["positive_cone"] and r["norm"] > 0),
            "closest_physical_root": best[1] if best else None,
            "closest_score": best[0] if best else None,
            "matches_published_within_5pct": bool(best and best[0] < 0.05)}


def read_gv(path):
    gv = {}
    pattern = re.compile(r"nrc\[(\d+), (\d+), (\d+), (\d+)\] = (-?\d+)")
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        m = pattern.fullmatch(line)
        if not m:
            raise ValueError("unexpected line in GV data")
        gv[tuple(int(m.group(i)) for i in range(1, 5))] = int(m.group(5))
    return gv


def gv_diagnostic(gv):
    import mpmath as mp
    u = np.array(PUBLISHED["u"])
    S = (KIJ + KIJ.T) / 2
    ku = np.einsum("ijk,k->ij", KT, u)
    F_class = -(u @ ku @ u) / 6 - 0.5 * u @ S @ u + KI @ u + 0.5 * K0
    out = {"n_entries": len(gv), "n_nonzero": sum(1 for v in gv.values() if v)}
    for name, norm in (("literal", 1.0), ("(2 pi i)^-3", 1 / (2j * np.pi) ** 3)):
        inst = sum(n * complex(mp.polylog(3, complex(np.exp(2j * np.pi * np.dot(d, u)))))
                   for d, n in gv.items() if n) * norm
        total = F_class + inst
        leading = []
        for k in range(4):
            d = tuple(int(i == k) for i in range(4))
            q = complex(np.exp(2j * np.pi * np.dot(d, u)))
            leading.append(abs(gv.get(d, 0) * complex(mp.polylog(3, q)) * norm) / abs(total))
        out[name] = {"ratio_inst_total": abs(inst) / abs(total), "leading_ratio_max": max(leading)}
    printed = (PUBLISHED["ratio_inst_total"], PUBLISHED["ratio_inst_leading_max"])
    def dist(name):
        return abs(np.log(out[name]["ratio_inst_total"] / printed[0])) + \
               abs(np.log(out[name]["leading_ratio_max"] / printed[1]))
    out["table_ratios_favour"] = min(("literal", "(2 pi i)^-3"), key=dist)
    return out


def compute(gv_path=None, n_starts=40, include_orders=False):
    out = {"flux_charge_Q": flux_charge(PUBLISHED["tuple"]), "published": {
        k: ([v.real, v.imag] if isinstance(v, complex) else
            [[z.real, z.imag] for z in v] if k == "u" else list(v) if isinstance(v, tuple) else v)
        for k, v in PUBLISHED.items()}}
    out["published_point"] = published_point_scan()
    M = fluxes(PUBLISHED["tuple"])
    tau = solve_tau(np.array(PUBLISHED["u"]), M, "grad", -1)
    W, DW, DWt, _ = superpotential(np.array(PUBLISHED["u"]), tau, M, "grad", -1)
    out["tau_from_eq_4_3_baseline"] = {"tau": [tau.real, tau.imag], "max_abs_F": float(np.max(np.abs(DW)))}
    out["classical_multistart"] = multistart(n_starts, include_orders=include_orders)
    out["gv"] = gv_diagnostic(read_gv(gv_path)) if gv_path else None
    out["source_issues"] = SOURCE_ISSUES
    reproduced = out["classical_multistart"]["matches_published_within_5pct"] or \
        out["published_point"]["min_max_abs_F"] < 1.0
    out["verdict"] = "REPRODUCED" if reproduced else "NOT_REPRODUCED"
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--gv", default=os.environ.get("X23C_AUDIT_GV"))
    ap.add_argument("--starts", type=int, default=40)
    ap.add_argument("--orders", action="store_true")
    args = ap.parse_args(argv)
    out = compute(args.gv, args.starts, args.orders)
    (HERE / "outputs" / "solver_control.json").write_text(
        json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    return out


if __name__ == "__main__":
    res = main()
    print(json.dumps({k: res[k] for k in ("flux_charge_Q", "published_point", "tau_from_eq_4_3_baseline",
                                          "gv", "verdict")}, indent=1)[:3000])
    print(json.dumps({k: v for k, v in res["classical_multistart"].items()}, indent=1)[:1500])
