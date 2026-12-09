"""Probe 1 of W47-XEIKONAL: the W45 definitions that W46 inherits (five Weyl prefactors, the gamma-gamma ->
psi-psibar off-diagonal sign, the float64 1 - v threshold kernel, the d^2_{0,-1} sign).

1. Static evidence: every W46 line that consumes one of the defective W45 definitions, located by pattern in the
   f84ba1e7 blobs (file:line), plus the W45 source lines.
2. F3 (repair_rule: all five prefactors, sign -1, exact kernel) and the F3a diagnostic (three repairs only) on the
   W46 primary and cross-rung grids with node-doubling errors; headline changes against F1.
3. The float64 kernel: the W46 contact pair S_UV(s) + S_UV(-s), as W46 forms it (child replay), against a 50-digit
   evaluation at every W46 contact point of the primary and cross-rung sweeps.
4. The d^2_{0,-1} sign: whether any W46 file calls the W45 function or reads the W45 P2 J = 2 matrix.
Writes results/p1_inherited.json.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path
from typing import Any

import mpmath as mp

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import audit_common as AC  # noqa: E402
import e1_rebuild as E1R  # noqa: E402
import e_model as M  # noqa: E402

W46_E1 = f"{AC.W46_LANE_REL}/e1_acv_eikonal_resummation.py"
W46_COMMON = f"{AC.W46_LANE_REL}/common.py"
W45_P1 = f"{AC.FS_REL}/p1_chiral_5channel_smatrix.py"
W45_SM = f"{AC.FS_REL}/sm48_chiral_content.py"

STATIC = [
    (W46_E1, r'"gpsi_12": \(s \*\* 1\.5\) \* \(abs_u \*\* 2\.5\) \* f_uv', "prefactor.gpsi_12",
     "spherical UV amplitude uses the W45 prefactor s^(3/2) |u|^(5/2) (repair: s^(5/2) |u|^(3/2))"),
    (W46_E1, r'"gpsi_32": \(s \*\* 0\.5\) \* \(abs_u \*\* 3\.5\) \* f_uv', "prefactor.gpsi_32",
     "spherical UV amplitude uses the W45 prefactor s^(1/2) |u|^(7/2) (repair: s^(3/2) |u|^(5/2))"),
    (W46_E1, r'"psipsi_pp": \(s \*\* 4\) \* f_uv', "prefactor.psipsi_pp",
     "spherical UV amplitude uses the W45 single monomial s^4 (repair: s^2 |s^2 - (3/2) t u|)"),
    (W46_E1, r'"psipsi_pm": \(u \*\* 4\) \* f_uv', "prefactor.psipsi_pm",
     "spherical UV amplitude uses the W45 single monomial u^4 (repair: u^2 |u^2 - (3/2) s t|)"),
    (W46_E1, r'"gg_to_psi_pm": \(abs_u \*\* 3\.5\) \* \(abs_t \*\* 0\.5\) \* f_uv', "prefactor_sign.gg_to_psi_pm",
     "spherical off-diagonal uses the W45 prefactor |u|^(7/2) |t|^(1/2) with sign +1 (repair: -|t|^(3/2) |u|^(5/2))"),
    (W46_E1, r'"gpsi_12": \(1\.5, False\)', "kernel.gpsi_12",
     "eikonal kernel exponent (1 - xi)^(3/2) follows the W45 prefactor (repair: (1 - xi)^(1/2))"),
    (W46_E1, r'"gpsi_32": \(2\.5, False\)', "kernel.gpsi_32",
     "eikonal kernel exponent (1 - xi)^(5/2) follows the W45 prefactor (repair: (1 - xi)^(3/2))"),
    (W46_E1, r'"psipsi_pp": \(-1\.0, True\)', "kernel.psipsi_pp",
     "eikonal kernel 1/(1 - xi) follows the W45 monomial (repair: (1 - (3/2) xi (1 - xi))/(1 - xi))"),
    (W46_E1, r'"psipsi_pm": \(3\.0, False\)', "kernel.psipsi_pm",
     "eikonal kernel (1 - xi)^3 follows the W45 monomial (repair: (1 - xi)((1 - xi)^2 + (3/2) xi))"),
    (W46_E1, r'd_21 = C\.G_N_IN_MP \* math\.sqrt\(s\) \* float\(np\.dot\(w_arr, j1 \* \(\(1\.0 - xi\) \*\* 2\.5\)',
     "offdiag.d21_subthreshold", "gamma-gamma -> psi-psibar eikonal entry from the W45 prefactor, sign +1"),
    (W46_E1, r'd_21_tr = \(C\.G_N_IN_MP \* math\.sqrt\(s\)\) / max\(b, 1\.0 / m_uv\)', "offdiag.d21_spherical_tail",
     "Born tail G sqrt(s)/b of the W45 prefactor (the repaired prefactor has a vanishing tail), sign +1"),
    (W46_E1, r'd_21_r = \(C\.G_N_IN_MP \* math\.sqrt\(s\)\) / b', "offdiag.d21_large_b_tail",
     "large-b tail G sqrt(s)/b of the W45 prefactor, sign +1"),
    (W46_E1, r'd_21 = C\.G_N_IN_MP \* math\.sqrt\(s\) \* complex\(np\.dot\(w_arr, j1 \* \(\(1\.0 - xi\) \*\* 2\.5\)',
     "offdiag.d21_regge", "Regge-continuum entry from the W45 prefactor, sign +1"),
    (W46_E1, r'su_s = complex\(W45_P1\.s_uv_ds_kernel', "kernel.float64_contact",
     "contact pair S_UV(s) + S_UV(-s) from the W45 kernel (float64 1 - v)"),
    (W46_E1, r'ds_uv = W45_P1\.ds_uv_pair_sum\(s, t, u, m2\)', "kernel.float64_spherical",
     "spherical contact amplitude from the W45 kernel (float64 1 - v)"),
    (W46_E1, r'ds_sub = W45_P1\.ds_uv_pair_sum', "kernel.float64_subthreshold",
     "subthreshold contact amplitude from the W45 kernel (float64 1 - v)"),
    (W45_P1, r're_part = \(1\.0 / ws\) \* \(2\.0 - v \* np\.log\(\(1\.0 \+ v\) / np\.maximum\(1\.0 - v, 1e-300\)\)\)',
     "w45_source.float64_1_minus_v", "W45 threshold kernel forms 1 - v in float64"),
    (W45_SM, r'd2_0m1 = sp\.sqrt\(6\) \* zv \* sp\.sqrt\(1 - zv \*\* 2\) / 2', "w45_source.d2_0m1_sign",
     "W45 d^2_{0,-1} = +sqrt(6)/2 z sqrt(1 - z^2) (standard: -sqrt(3/2) sin cos)"),
    (W46_COMMON, r'for mod_name in \("common", "sm48_chiral_content"\):', "loader.sm48_module",
     "W46 loads the W45 sm48_chiral_content module only as a transitive import of the W45 P1 module"),
]


def static_evidence() -> dict[str, Any]:
    rows = []
    texts: dict[str, list[str]] = {}
    for rel, pat, key, why in STATIC:
        if rel not in texts:
            texts[rel] = AC.git_text(AC.W46_FINAL, rel).splitlines()
        hits = [i + 1 for i, line in enumerate(texts[rel]) if re.search(pat, line)]
        rows.append({"file": rel, "lines": hits, "id": key, "finding": why, "found": bool(hits)})
    # d^2_{0,-1} / P2 J = 2 consumption: any W46 Python file referring to the sm48 module's functions or P2 matrices
    d2_refs = []
    for sub in sorted(AC.tree_blobs(AC.W46_FINAL, AC.W46_LANE_REL)):
        if not sub.endswith(".py"):
            continue
        rel = f"{AC.W46_LANE_REL}/{sub}"
        for i, line in enumerate(AC.git_text(AC.W46_FINAL, rel).splitlines(), start=1):
            if re.search(r"SM48\.|sm48_chiral_content\.|d2_0m1|d2_02|d2_2m1|p2_j2|J2_matrix|t_sf_gn|t_vf_gn", line):
                d2_refs.append({"file": rel, "line": i, "text": line.strip()})
    w46_gate_feeding = [r for r in rows if r["file"] == W46_E1 and r["found"]]
    return {"rows": rows, "all_patterns_found": all(r["found"] for r in rows),
            "w46_gate_feeding_consumers": len(w46_gate_feeding),
            "d2_or_p2_j2_references_in_w46": d2_refs, "d2_sign_consumed_by_w46": bool(d2_refs)}


# ------------------------------------------------------------------------------------------------ 50-digit pair
def pair_50(s: float, m2: float) -> mp.mpc:
    """S_UV(s + i0) + S_UV(-s) at 50 digits from the closed form (cancellation-free; s > m2 > 0)."""
    with mp.workdps(50):
        s_, m2_ = mp.mpf(repr(s)), mp.mpf(repr(m2))

        def p(w: mp.mpf) -> mp.mpc:
            rho = w / m2_
            beta = (1 - rho) / rho
            if rho > 1:
                x0 = mp.sqrt(-beta)
                f = mp.log(((1 / rho) / (1 + x0)) / (1 + x0)) / (2 * x0)
                val = (2 / (m2_ * rho)) * (1 / rho - beta * (1 + beta) * f)
                return mp.mpc(val, mp.pi * m2_ * x0 / w ** 2)
            c = mp.sqrt(-beta)
            f = -(mp.log1p(c) + mp.log(-rho) / 2) / c
            return mp.mpc((2 / (m2_ * rho)) * (1 / rho - beta * (1 + beta) * f), 0)

        return p(s_) + p(-s_)


def kernel_check(points: list[dict[str, Any]]) -> dict[str, Any]:
    sel = [p for p in points if p["mode"] in ("regge", "tail")]
    resp = AC.run_child([{"op": "contact", "rows": [{"b": p["b"], "s": p["sqrt_s"] ** 2,
                                                     "m_uv": p["M_UV_GeV"] / M.M_P_GEV, "c": M.C_EH} for p in sel]}])[0]["values"]
    rows = []
    for p, w in zip(sel, resp):
        m_p = p["M_UV_GeV"] / M.M_P_GEV
        ref = pair_50(p["sqrt_s"] ** 2, m_p * m_p)
        got = mp.mpc(*w["pair"])
        audit = complex(M.s_uv_plus_2_over_3w([p["sqrt_s"] ** 2], m_p * m_p)[0]
                        + M.s_uv_plus_2_over_3w([-p["sqrt_s"] ** 2], m_p * m_p)[0])
        rows.append({"sweep": p["sweep"], "M_UV_GeV": p["M_UV_GeV"], "sqrt_s": p["sqrt_s"], "b_over_Rs": p["b_over_Rs"],
                     "alpha": (p["sqrt_s"] / m_p) ** 2,
                     "w46_pair_rel_change_vs_50digit": float(abs(got - ref) / abs(ref)),
                     "audit_float_pair_rel_err": float(abs(mp.mpc(audit.real, audit.imag) - ref) / abs(ref))})
    worst = max(rows, key=lambda r: r["w46_pair_rel_change_vs_50digit"])
    return {"n_points": len(rows), "max_rel_change_of_w46_contact_phase": worst["w46_pair_rel_change_vs_50digit"],
            "worst_point": worst, "max_audit_float_rel_err": max(r["audit_float_pair_rel_err"] for r in rows),
            "rows": rows}


# ------------------------------------------------------------------------------------------------ F3 / F3a
def headline(sw: dict[str, Any]) -> dict[str, Any]:
    ex = E1R.extrema(sw["points"])
    return {"extrema": ex, "threshold_flags": E1R.outcome_flags(sw["points"]),
            "resolved_violations": [dict(point_key=list(E1R.point_key(p)), **E1R.resolved_violation(p))
                                    for p in sw["points"] if any(E1R.resolved_violation(p).values())],
            "threshold_violations": [dict(point_key=list(E1R.point_key(p)), **E1R.w46_threshold_violation(p),
                                          min_im=p["min_im"], max_sds=p["max_sds"], min_delay=p["min_delay"])
                                     for p in sw["points"] if any(E1R.w46_threshold_violation(p).values())]}


def run() -> dict[str, Any]:
    static = static_evidence()
    f1 = E1R.sweep(M.Variant("w46"))
    f3 = E1R.sweep(M.Variant("repaired"))
    f3a = E1R.sweep(M.Variant("repaired_a"))
    h1, h3, h3a = headline(f1), headline(f3), headline(f3a)
    deltas = {k: {"F1": h1["extrema"][k], "F3": h3["extrema"][k], "F3a": h3a["extrema"][k]} for k in h1["extrema"]}
    # largest change of any channel phase at the W46 grid points between F1 and F3
    ch_change = []
    for p1, p3 in zip(f1["points"], f3["points"]):
        for ch in M.CHANNELS:
            a = complex(p1["channels"][ch]["re"], p1["channels"][ch]["im"])
            b = complex(p3["channels"][ch]["re"], p3["channels"][ch]["im"])
            if a != b:
                ch_change.append({"channel": ch, "rel_change": abs(b - a) / max(abs(a), 1e-300),
                                  "sweep": p1["sweep"], "M_UV_GeV": p1["M_UV_GeV"], "sqrt_s": p1["sqrt_s"],
                                  "b_over_Rs": p1["b_over_Rs"], "mode": p1["mode"]})
    by_ch: dict[str, float] = {}
    for r in ch_change:
        by_ch[r["channel"]] = max(by_ch.get(r["channel"], 0.0), r["rel_change"])
    kern = kernel_check(f1["points"])
    return {
        "schema_version": "w47_xeikonal_p1_inherited_v1",
        "static": static,
        "A_inherited_w45_defects_static": bool(static["w46_gate_feeding_consumers"] > 0),
        "F3_grid": {"threshold_flags": h3["threshold_flags"], "resolved_violations": h3["resolved_violations"],
                    "threshold_violations": h3["threshold_violations"]},
        "F3a_grid": {"threshold_flags": h3a["threshold_flags"], "resolved_violations": h3a["resolved_violations"],
                     "threshold_violations": h3a["threshold_violations"]},
        "F1_grid_threshold_flags": h1["threshold_flags"],
        "headline_extrema_F1_F3_F3a": deltas,
        "max_channel_rel_change_F1_to_F3": by_ch,
        "float64_kernel": {k: v for k, v in kern.items() if k != "rows"},
        "float64_kernel_rows": kern["rows"],
        "points_F3": E1R.strip_points(f3),
        "points_F3a": E1R.strip_points(f3a),
    }


def main() -> int:
    doc = run()
    AC.write_json(AC.RESULTS / "p1_inherited.json", doc)
    print(AC.dumps_strict({"static_ok": doc["static"]["all_patterns_found"], "d2": doc["static"]["d2_sign_consumed_by_w46"],
                           "F3": doc["F3_grid"]["threshold_flags"], "F3a": doc["F3a_grid"]["threshold_flags"],
                           "F3_resolved": len(doc["F3_grid"]["resolved_violations"]),
                           "F3_thr": len(doc["F3_grid"]["threshold_violations"]),
                           "F3a_resolved": len(doc["F3a_grid"]["resolved_violations"]),
                           "headline": doc["headline_extrema_F1_F3_F3a"],
                           "ch_change": doc["max_channel_rel_change_F1_to_F3"], "kernel": doc["float64_kernel"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
