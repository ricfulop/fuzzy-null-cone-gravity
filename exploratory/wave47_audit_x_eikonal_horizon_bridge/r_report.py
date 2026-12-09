"""A.report_number_mismatch of W47-XEIKONAL: the W46 report.md against the W46 JSON, source and the audit's numbers.

Every headline number is located by a unique anchor in its report line and compared, at its printed precision
(half a unit in the last printed digit, or relative 1e-3 if larger, design_gate.json triggers.amend), with the
committed W46 JSON value of the same quantity and with the audit's recomputation (results/e1_rebuild.json,
e2_rebuild.json, e3_rebuild.json). Numbers marked approximate in the report (a leading approx sign) are recorded
but not counted. Qualitative statements are checked against the W46 source, the W46 JSON, the W45 lane they describe
and the Probe 2 dense grid. Writes results/r_report.json.
"""
from __future__ import annotations

import math
import re
import sys
from pathlib import Path
from typing import Any, Callable

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import mpmath as mp  # noqa: E402

import audit_common as AC  # noqa: E402
import e3_rebuild as E3R  # noqa: E402

REPORT_REL = f"{AC.W46_LANE_REL}/report.md"
REL_FLOOR = 1e-3


def w46_json(name: str) -> dict[str, Any]:
    return AC.load_strict_json_text(AC.git_text(AC.W46_FINAL, f"{AC.W46_LANE_REL}/results/{name}.json"))


def audit_json(name: str) -> dict[str, Any]:
    path = AC.RESULTS / f"{name}.json"
    if not path.exists():
        raise AC.IncompleteAuditError(f"missing audit result {path.name}")
    return AC.load_strict_json(path)


_NUM = re.compile(r"^([+-]?\d+(?:\.(\d+))?)(?:\s*\\times\s*10\^\{?([+-]?\d+)\}?|e([+-]?\d+))?$")


def parse_printed(token: str) -> tuple[float, float]:
    """Printed value and half a unit in its last printed digit (thousands separators, x 10^n, e-n, %, trailing x)."""
    t = token.replace("{,}", "").replace(",", "").replace("`", "").strip()
    pct = t.endswith("\\%") or t.endswith("%")
    if pct:
        t = t[:-2] if t.endswith("\\%") else t[:-1]
    t = t.rstrip("x").rstrip("\\times").strip()
    for suffix in (" M_P", "M_P"):
        if t.endswith(suffix):
            t = t[: -len(suffix)].strip()
    m = _NUM.match(t)
    if m is None:
        raise ValueError(f"cannot parse printed number {token!r}")
    mant, dec, e1, e2 = m.groups()
    exp = int(e1 or e2 or 0)
    ndec = len(dec) if dec else 0
    val = float(mant) * 10.0 ** exp
    half = 0.5 * 10.0 ** (exp - ndec)
    if pct:
        val, half = val / 100.0, half / 100.0
    return val, half


def tolerance(half: float, ref: float) -> float:
    return max(half, REL_FLOOR * abs(ref))


def compare(printed: float, half: float, ref: float, kind: str) -> tuple[bool, float]:
    tol = tolerance(half, ref)
    if kind == "eq":
        return abs(printed - ref) > tol, tol
    if kind == "le":  # the report states quantity <= printed
        return ref > printed + tol, tol
    if kind == "ge":  # the report states quantity >= printed
        return ref < printed - tol, tol
    raise ValueError(kind)


class Report:
    def __init__(self) -> None:
        self.text = AC.git_text(AC.W46_FINAL, REPORT_REL)
        self.lines = self.text.splitlines()

    def line_of(self, anchor: str) -> int:
        hits = [i + 1 for i, ln in enumerate(self.lines) if anchor in ln]
        if len(hits) != 1:
            raise AC.IncompleteAuditError(f"report anchor {anchor!r} matched {len(hits)} lines")
        return hits[0]

    def has(self, line: int, token: str) -> bool:
        return token in self.lines[line - 1]


def claim_rows(rep: Report, specs: list[dict[str, Any]]) -> list[dict[str, Any]]:
    rows = []
    for s in specs:
        line = rep.line_of(s["anchor"])
        if not rep.has(line, s["token"]):
            raise AC.IncompleteAuditError(f"token {s['token']!r} not on report line {line}")
        p, half = parse_printed(s.get("value_text", s["token"]))
        row = {"id": s["id"], "line": line, "printed": s["token"], "printed_value": p, "kind": s.get("kind", "eq"),
               "approximate": bool(s.get("approximate", False)), "checks": []}
        for label, ref in s["refs"]:
            if ref is None:
                continue
            bad, tol = compare(p, half, float(ref), row["kind"])
            row["checks"].append({"reference": label, "value": float(ref), "tolerance": tol, "mismatch": bad})
        row["mismatch"] = bool(any(c["mismatch"] for c in row["checks"]) and not row["approximate"])
        if "note" in s:
            row["note"] = s["note"]
        rows.append(row)
    return rows


# ------------------------------------------------------------------------------------------------ tables
def table_rows(rep: Report, header_anchor: str, ncols: int) -> list[tuple[int, list[str]]]:
    start = rep.line_of(header_anchor)
    out = []
    for i in range(start, len(rep.lines)):
        ln = rep.lines[i]
        if not ln.startswith("|"):
            if out:
                break
            continue
        cells = [c.strip() for c in ln.strip().strip("|").split("|")]
        if len(cells) != ncols or cells[0].startswith(":") or "$" in cells[0] and "`" not in cells[0]:
            continue
        toks = [re.findall(r"`([^`]*)`", c) for c in cells]
        if not all(toks):
            continue
        out.append((i + 1, [t[0] for t in toks]))
    return out


def e1_table(rep: Report, w46_e1: dict[str, Any], a_e1: dict[str, Any]) -> list[dict[str, Any]]:
    m = 4.01e17 / 2.43536e18
    cols = ("sqrt_s", "alpha", "R_s", "re_hh_Rs", "im_hh_Rs", "max_born", "max_seik", "min_delay")
    rows = []
    for line, cells in table_rows(rep, "Trans-Planckian Unitarity and Causality Sweep", 8):
        sqs = parse_printed(cells[0])[0]
        jr = [r for r in w46_e1["primary_energy_sweep"] if abs(r["sqrt_s_M_P"] - sqs) <= 1e-3 * sqs]
        ar = [r for r in a_e1["primary_energy_sweep"] if abs(r["sqrt_s_M_P"] - sqs) <= 1e-3 * sqs]
        if len(jr) != 1 or len(ar) != 1:
            raise AC.IncompleteAuditError(f"E1 table row sqrt(s) = {sqs} not matched")
        j, a = jr[0], ar[0]
        x = a["sqrt_s_M_P"]
        refs = {
            "alpha": (j["alpha"], x * x / (m * m)), "R_s": (j["R_s_M_P_inv"], x / (4.0 * math.pi)),
            "re_hh_Rs": (j["at_b_eq_Rs"]["hh_pm_re"], a["at_b_eq_Rs"]["hh_pm_re"]),
            "im_hh_Rs": (j["at_b_eq_Rs"]["hh_pm_im"], a["at_b_eq_Rs"]["hh_pm_im"]),
            "max_born": (j["max_born_dag_s_ge_Rs"], a["max_born_dag_s_ge_Rs"]),
            "max_seik": (j["max_s_eik_dag_s_ge_Rs"], a["max_s_eik_dag_s_ge_Rs"]),
            "min_delay": (j["min_dReDelta_dE_ge_Rs"], a["min_dReDelta_dE_ge_Rs"]),
        }
        for k, col in enumerate(cols[1:], start=1):
            p, half = parse_printed(cells[k])
            checks = []
            for label, ref in (("w46_json", refs[col][0]), ("audit", refs[col][1])):
                bad, tol = compare(p, half, float(ref), "eq")
                checks.append({"reference": label, "value": float(ref), "tolerance": tol, "mismatch": bad})
            rows.append({"id": f"E1table.{cells[0]}.{col}", "line": line, "printed": cells[k], "printed_value": p,
                         "kind": "eq", "approximate": False, "checks": checks,
                         "mismatch": any(c["mismatch"] for c in checks)})
    return rows


def e2_table(rep: Report, w46_e2: dict[str, Any], a_e2: dict[str, Any]) -> list[dict[str, Any]]:
    cols = ("M_UV", "ell_UV_M_P_inv", "sqrt_s_onset_Im1_M_P", "sqrt_s_Rs_eq_ell_UV_M_P", "A_Pl_at_Rs_eq_ell_UV",
            "sqrt_s_Rs_eq_bI_M_P", "sqrt_s_BH_Im1_M_P", "sqrt_s_BH_full_gamma_Im1_M_P", "arb_rel_err_Im1")
    rows = []
    for line, cells in table_rows(rep, "Central Onset", 9):
        mg = parse_printed(cells[0])[0]
        jr = [r for r in w46_e2["muv_rungs"] if abs(r["M_UV_GeV"] - mg) <= 1e-3 * mg]
        ar = [r for r in a_e2["rungs"] if abs(r["M_UV_GeV"] - mg) <= 1e-3 * mg]
        if len(jr) != 1 or len(ar) != 1:
            raise AC.IncompleteAuditError(f"E2 table row M_UV = {mg} not matched")
        for k, col in enumerate(cols[1:], start=1):
            p, half = parse_printed(cells[k])
            checks = []
            refs = [("w46_json", jr[0][col])]
            if col in ar[0]:
                refs.append(("audit", ar[0][col]))
            for label, ref in refs:
                bad, tol = compare(p, half, float(ref), "eq")
                checks.append({"reference": label, "value": float(ref), "tolerance": tol, "mismatch": bad})
            rows.append({"id": f"E2table.{cells[0]}.{col}", "line": line, "printed": cells[k], "printed_value": p,
                         "kind": "eq", "approximate": False, "checks": checks,
                         "mismatch": any(c["mismatch"] for c in checks)})
    return rows


def e3_table(rep: Report, w46_e3: dict[str, Any], a_e3: dict[str, Any]) -> list[dict[str, Any]]:
    cols = ("A_Pl", "sqrt_s_M_P", "k", "P3D_comm_single_OA2", "P3D_comm_two_OA2", "P3D_hopf_noncocomm_OA1",
            "quantum_1loop_rel_ellP2_over_Rs2_OA1", "uv_tidal_SM48_ellUV2_over_Rs2_OA1",
            "quantum_2loop_ellP4_over_Rs4_OA2", "ratio_P3D_comm2_over_quantum_1loop_rel")
    audit_map = {"P3D_comm_single_OA2": "comm_single", "P3D_comm_two_OA2": "comm_two",
                 "quantum_1loop_rel_ellP2_over_Rs2_OA1": "q1_rel", "uv_tidal_SM48_ellUV2_over_Rs2_OA1": "uv_tidal",
                 "quantum_2loop_ellP4_over_Rs4_OA2": "q2_rel"}
    rows = []
    for line, cells in table_rows(rep, "Ratio `P3D_2p / q1`", 10):
        area = parse_printed(cells[0])[0]
        jr = [r for r in w46_e3["principal3d_ladder_comparison"]["rungs"] if r["A_Pl"] == area]
        ar = [r for r in a_e3["F1"]["ladder"]["rows"] if r["A_Pl"] == area]
        if len(jr) != 1 or len(ar) != 1:
            raise AC.IncompleteAuditError(f"E3 table row A = {area} not matched")
        a = dict(ar[0])
        a["sqrt_s_M_P"] = math.sqrt(area / 2.0)
        a["k"] = math.floor(area / 4.0)
        a["ratio_P3D_comm2_over_quantum_1loop_rel"] = a["comm_two"] / a["q1_rel"]
        for k, col in enumerate(cols[1:], start=1):
            p, half = parse_printed(cells[k])
            refs = [("w46_json", jr[0][col])]
            akey = audit_map.get(col, col)
            if akey in a:
                refs.append(("audit", a[akey]))
            checks = []
            for label, ref in refs:
                bad, tol = compare(p, half, float(ref), "eq")
                checks.append({"reference": label, "value": float(ref), "tolerance": tol, "mismatch": bad})
            rows.append({"id": f"E3table.{cells[0]}.{col}", "line": line, "printed": cells[k], "printed_value": p,
                         "kind": "eq", "approximate": False, "checks": checks,
                         "mismatch": any(c["mismatch"] for c in checks)})
    return rows


# ------------------------------------------------------------------------------------------------ narrative claims
def narrative_specs(j1: dict[str, Any], j2: dict[str, Any], j3: dict[str, Any], a1: dict[str, Any],
                    a2: dict[str, Any], a3: dict[str, Any], lean: dict[str, Any], test_counts: dict[str, int],
                    mp50: dict[str, Any]) -> list[dict[str, Any]]:
    ge = j1["global_extrema"]
    ag = a1["global_extrema"]
    rung = {r["M_UV_GeV"]: r for r in j2["muv_rungs"]}
    arung = {r["M_UV_GeV"]: r for r in a2["rungs"]}
    snap = [s for s in rung[4.01e17]["snapshots_in_0p35_to_10_M_P"] if s["sqrt_s_M_P"] == 10.0][0]
    asnap = [s for s in arung[4.01e17]["snapshots_in_0p35_to_10_M_P"] if s["sqrt_s_M_P"] == 10.0][0]
    lad = j3["principal3d_ladder_comparison"]
    lrows = {r["A_Pl"]: r for r in lad["rungs"]}
    alad = a3["F1"]["ladder"]
    sp = j3["species_bound_vs_area_exponent"]
    asp = a3["F1"]["species"]
    cr = j1["cross_rung_verification"]
    acr = a1["cross_rung_verification"]
    fg = [r["full_gamma_vs_gauss_BH_rel_diff"] for r in j2["muv_rungs"]]
    afg = [r["full_gamma_vs_gauss_BH_rel_diff"] for r in a2["rungs"]]
    bd = {r["b_over_Rs"]: r for r in j2["classical_breakdown_boundary"]["rows"]}
    pmj = j1["pm_expansion_and_elastic_cut"]
    pma = a1["pm"]
    s_tot_top = E3R.s_tot_mp(65536.0)
    alpha_nf48 = E3R.alpha_cg(8.0 * math.pi / sp["W45_FERMIONSCAT_Nf48_lambda_sp_M_P"] ** 2)
    max_alpha = max(e["alpha"] for r in cr for e in r["energies"])
    pr = j1["primary_energy_sweep"]
    max_alpha = max(max_alpha, max(r["alpha"] for r in pr))
    L1 = "Pillar E1 (ACV Eikonal Unitarity and CEMZ Causality)"
    L2 = "Pillar E2 (Tidal Absorption vs Horizon Crossover)"
    L3 = "Pillar E3 (Quantitative Bridge to `W45-PRINCIPAL3D`)"
    L104 = "Subdominance of `PRINCIPAL3D` commutator deformation"
    L108 = "Reproducing `W45-PRINCIPAL3D`'s area counting model"
    return [
        {"id": "E1.max_born", "anchor": L1, "token": "10{,}385.84",
         "refs": [("w46_json", ge["max_born_dag_s_sqrt_s_ge_035"]), ("audit", ag["max_born_dag_s_sqrt_s_ge_035"])]},
        {"id": "E1.max_seik", "anchor": L1, "token": "1.00000000000008",
         "refs": [("w46_json", ge["max_s_eik_dag_s_ge_Rs"]), ("audit", ag["max_s_eik_dag_s_ge_Rs"])]},
        {"id": "E1.min_im", "anchor": L1, "token": "-2.07 \\times 10^{-14}",
         "refs": [("w46_json", ge["min_im_delta_ge_Rs"]), ("audit", ag["min_im_delta_ge_Rs"])]},
        {"id": "E1.min_delay", "anchor": L1, "token": "+8.224 \\times 10^{-3}",
         "refs": [("w46_json", ge["min_dReDelta_dE_ge_Rs"]), ("audit", ag["min_dReDelta_dE_ge_Rs"])]},
        {"id": "E1.cemz_control", "anchor": L1, "token": "-1.328",
         "refs": [("w46_json", j1["cemz_negative_control"]["min_dReDelta_dE_eigenvalue"]),
                  ("audit", a1["elastic_and_controls"]["cemz_neg_control_min_eig"])]},
        {"id": "E2.Rs_at_10", "anchor": L2, "token": "0.796", "refs": [("formula", 10.0 / (4.0 * math.pi))]},
        {"id": "E2.ell_UV_min", "anchor": L2, "token": "6.07", "refs": [("w46_json", rung[4.01e17]["ell_UV_M_P_inv"]),
                                                                       ("audit", arung[4.01e17]["ell_UV_M_P_inv"])]},
        {"id": "E2.ell_UV_max", "anchor": L2, "token": "740.2", "refs": [("w46_json", rung[3.29e15]["ell_UV_M_P_inv"]),
                                                                        ("audit", arung[3.29e15]["ell_UV_M_P_inv"])]},
        {"id": "E2.arb_max", "anchor": L2, "token": "1.05 \\times 10^{-12}", "refs": [("w46_json", j2["max_arb_crosscheck_rel"])]},
        {"id": "E2.sqs_luv_top", "anchor": L2, "token": "76.32 M_P", "refs": [
            ("w46_json", rung[4.01e17]["sqrt_s_Rs_eq_ell_UV_M_P"]), ("audit", arung[4.01e17]["sqrt_s_Rs_eq_ell_UV_M_P"])]},
        {"id": "E2.sqs_luv_smg", "anchor": L2, "token": "9,302.0 M_P", "refs": [
            ("w46_json", rung[3.29e15]["sqrt_s_Rs_eq_ell_UV_M_P"]), ("audit", arung[3.29e15]["sqrt_s_Rs_eq_ell_UV_M_P"])]},
        {"id": "E2.sqs_bh_top", "anchor": L2, "token": "2,449.1 M_P", "refs": [
            ("w46_json", rung[4.01e17]["sqrt_s_BH_Im1_M_P"]), ("audit", arung[4.01e17]["sqrt_s_BH_Im1_M_P"])]},
        {"id": "E2.sqs_bh_smg", "anchor": L2, "token": "650,485 M_P", "refs": [
            ("w46_json", rung[3.29e15]["sqrt_s_BH_Im1_M_P"]), ("audit", arung[3.29e15]["sqrt_s_BH_Im1_M_P"])]},
        {"id": "E3.slope", "anchor": L3, "token": "-1.9992",
         "refs": [("w46_json", lad["slope_P3D_comm_two_top4"]), ("audit", alad["slope_comm_two"])]},
        {"id": "E3.A_cross_two", "anchor": L3, "token": "395.5",
         "refs": [("w46_json", lad["A_cross_P3D_two_lt_quantum_1loop"]), ("audit", alad["A_cross_two_lt_q1"])]},
        {"id": "E3.A_min", "anchor": L3, "token": "11{,}649.7",
         "refs": [("w46_json", lad["A_Pl_min_SM48_BH_Rs_ge_ell_UV"]), ("audit", alad["A_min_SM48_BH"])]},
        {"id": "E3.k_min", "anchor": L3, "token": "2{,}912",
         "refs": [("w46_json", lad["k_min_SM48_BH"]), ("audit", alad["k_min_SM48_BH"])]},
        {"id": "E3.200ln2", "anchor": L3, "token": "138.63", "refs": [("formula", 200.0 * math.log(2.0))]},
        {"id": "E3.M_cell", "anchor": L3, "token": "0.4258",
         "refs": [("w46_json", sp["BH_species_cell_max_mass_M_P"]), ("audit", asp["M_cell_max_M_P"])]},
        {"id": "E3.lambda_SM48", "anchor": L3, "token": "0.1647", "refs": [
            ("w46_json", sp["W45_FERMIONSCAT_SM48_lambda_sp_M_P"]), ("audit", a3["F1"]["lambda_SM48_over_M_P"])]},
        {"id": "E3.SM48_headroom", "anchor": L3, "token": "6.69x", "refs": [
            ("w46_json", sp["SM48_area_headroom_over_BH_min"]), ("audit", asp["SM48_area_headroom"])]},
        {"id": "E3.Nf48_headroom", "anchor": L3, "token": "4.65x", "refs": [
            ("w46_json", sp["Nf48_area_headroom_over_BH_min"]), ("audit", asp["Nf48_area_headroom"])]},
        {"id": "E1.alpha_max", "anchor": "High-energy ACV Regge continuum", "token": "5.48 \\times 10^7",
         "refs": [("w46_json", max_alpha)]},
        {"id": "E1.overlap_re", "anchor": "W45 pole-sum vs ACV Regge", "token": "2.77e-5", "refs": [
            ("w46_json", j1["overlap_and_50digit_certification"]["max_overlap_re_rel"]), ("audit", a1["overlap"]["max_re_rel"])]},
        {"id": "E1.overlap_im", "anchor": "W45 pole-sum vs ACV Regge", "token": "5.84e-4", "refs": [
            ("w46_json", j1["overlap_and_50digit_certification"]["max_overlap_im_rel"]), ("audit", a1["overlap"]["max_im_rel"])]},
        {"id": "E1.mp50", "anchor": "Arb max rel err on $V_{\\rm Regge}$", "token": "3.95e-14", "refs": [
            ("w46_json", j1["overlap_and_50digit_certification"]["max_mp50_arb_rel"]),
            ("audit_full_precision_replay", mp50["max_metric"])],
         "note": "the audit's e1_rebuild value 3.89e-14 uses the 15-digit stored kernel values; the full-precision "
                 "replay of the W46 kernel is the same quantity at the same point"},
        {"id": "E1.shapiro", "anchor": "1PM GR Shapiro match", "token": "2.44e-10", "refs": [
            ("w46_json", pmj["max_shapiro_gr_rel_err"]), ("audit", pma["shapiro_max_rel_err"])],
         "note": "the committed W46 value of max_shapiro_gr_rel_err is exactly 0.0 (the check compares the evaluator's "
                 "1PM K_0 phase with the same formula), and no W46 file records 2.44e-10"},
        {"id": "E1.theta3", "anchor": "3PM ACV/DHRV deflection coeff", "token": "2.70e-16", "refs": [
            ("w46_json", pmj["theta_3pm_rel_err"]), ("audit", pma["theta3_bJ_60digit_rel_err_at_1e-8"])]},
        {"id": "E1.elastic", "anchor": "Sub-threshold elastic optical saturation", "token": "0.0", "refs": [
            ("w46_json", pmj["subthreshold_elastic_optical_err"]), ("audit", a1["elastic_and_controls"]["elastic_optical_err"])]},
        {"id": "E1.cemz_table", "anchor": "CEMZ negative control (bare GB", "token": "-1.3275", "refs": [
            ("w46_json", j1["cemz_negative_control"]["min_dReDelta_dE_eigenvalue"]),
            ("audit", a1["elastic_and_controls"]["cemz_neg_control_min_eig"])]},
        {"id": "E1.cross_max_seik", "anchor": "Cross-rung verification across all four", "token": "1.00000000000008",
         "kind": "le", "refs": [("w46_json", max(r["max_s_eik_dag_s"] for r in cr)),
                                ("audit", max(r["max_s_eik_dag_s"] for r in acr))]},
        {"id": "E1.cross_min_delay", "anchor": "Cross-rung verification across all four", "token": "+8.76 \\times 10^{-3}",
         "kind": "ge", "refs": [("w46_json", min(r["min_dReDelta_dE"] for r in cr)),
                                ("audit", min(r["min_dReDelta_dE"] for r in acr))]},
        {"id": "E2.shield_Rs", "anchor": "**Regge shielding across", "token": "0.796",
         "refs": [("w46_json", snap["R_s_M_P_inv"]), ("audit", asnap["R_s_M_P_inv"])]},
        {"id": "E2.shield_Rs_over_luv", "anchor": "**Regge shielding across", "token": "0.131",
         "refs": [("w46_json", snap["R_s_over_ell_UV"]), ("audit", asnap["R_s_over_ell_UV"])]},
        {"id": "E2.shield_bI", "anchor": "**Regge shielding across", "token": "41.01",
         "refs": [("w46_json", snap["b_I_M_P_inv"]), ("audit", asnap["b_I_M_P_inv"])]},
        {"id": "E2.shield_im", "anchor": "**Regge shielding across", "token": "0.3723",
         "refs": [("w46_json", snap["Im_delta_at_Rs"]), ("audit", asnap["Im_delta_at_Rs"])]},
        {"id": "E2.shield_pinel", "anchor": "**Regge shielding across", "token": "77.4\\%",
         "refs": [("w46_json", snap["P_inel_at_Rs"]), ("audit", asnap["P_inel_at_Rs"])]},
        {"id": "E2.shield_b_half", "anchor": "**Regge shielding across", "token": "35.60",
         "refs": [("w46_json", snap["b_abs_P50_M_P_inv"]), ("audit", asnap["b_abs_P50_M_P_inv"])]},
        {"id": "E2.shield_b_half_over_Rs", "anchor": "**Regge shielding across", "token": "44.7",
         "refs": [("w46_json", snap["b_abs_P50_M_P_inv"] / snap["R_s_M_P_inv"]),
                  ("audit", asnap["b_abs_P50_M_P_inv"] / asnap["R_s_M_P_inv"])]},
        {"id": "E2.fullgamma_min", "anchor": "Full-Gamma vs Gaussian agreement", "token": "0.18%", "value_text": "0.18%",
         "refs": [("w46_json", min(fg)), ("audit", min(afg))]},
        {"id": "E2.fullgamma_max", "anchor": "Full-Gamma vs Gaussian agreement", "token": "0.30%", "value_text": "0.30%",
         "refs": [("w46_json", max(fg)), ("audit", max(afg))]},
        {"id": "E2.fullgamma_top", "anchor": "Full-Gamma vs Gaussian agreement", "token": "2,441.65",
         "refs": [("w46_json", rung[4.01e17]["sqrt_s_BH_full_gamma_Im1_M_P"]),
                  ("audit", arung[4.01e17]["sqrt_s_BH_full_gamma_Im1_M_P"])]},
        {"id": "E2.gauss_top", "anchor": "Full-Gamma vs Gaussian agreement", "token": "2,449.11",
         "refs": [("w46_json", rung[4.01e17]["sqrt_s_BH_Im1_M_P"]), ("audit", arung[4.01e17]["sqrt_s_BH_Im1_M_P"])]},
        {"id": "E2.breakdown_param", "anchor": "Explicit classical eikonal breakdown", "token": "= 1.0",
         "value_text": "1.0", "refs": [("w46_json", bd[1.0]["pm_expansion_param_Rs_over_b_sq"])]},
        {"id": "E2.breakdown_theta1", "anchor": "Explicit classical eikonal breakdown", "token": "2.0\\text{ rad}",
         "value_text": "2.0", "refs": [("w46_json", bd[1.0]["Theta_1PM_rad"])]},
        {"id": "E2.breakdown_inner_param", "anchor": "Explicit classical eikonal breakdown", "token": "= 4.0",
         "value_text": "4.0", "refs": [("w46_json", bd[0.5]["pm_expansion_param_Rs_over_b_sq"])]},
        {"id": "E3.quantum_phase", "anchor": L104, "token": "1/4\\text{ rad}", "value_text": "0.25",
         "refs": [("w46_json", lrows[128]["quantum_1loop_phase_GN2s_over_Rs2_OA0"])]},
        {"id": "E3.hopf_coeff", "anchor": L104, "token": "109.6/A", "value_text": "109.6", "approximate": True,
         "refs": [("w46_json_top_rung_A_times_hopf", lrows[65536]["P3D_hopf_noncocomm_OA1"] * 65536.0)],
         "note": "stated as approximate; A times the Hopf defect rises from 103.0 at A = 128 to 109.42 at A = 65536"},
        {"id": "E3.slope_104", "anchor": L104, "token": "-1.9992",
         "refs": [("w46_json", lad["slope_P3D_comm_two_top4"]), ("audit", alad["slope_comm_two"])]},
        {"id": "E3.A_cross_two_104", "anchor": L104, "token": "A > 395.5", "value_text": "395.5",
         "refs": [("w46_json", lad["A_cross_P3D_two_lt_quantum_1loop"]), ("audit", alad["A_cross_two_lt_q1"])]},
        {"id": "E3.A_cross_single", "anchor": L104, "token": "A > 124.6", "value_text": "124.6",
         "refs": [("w46_json", lad["A_cross_P3D_single_lt_quantum_1loop"]), ("audit", alad["A_cross_single_lt_q1"])]},
        {"id": "E3.q1_over_comm2_lo", "anchor": L104, "token": "41\\times", "value_text": "41",
         "refs": [("w46_json", 1.0 / lrows[16384]["ratio_P3D_comm2_over_quantum_1loop_rel"])]},
        {"id": "E3.q1_over_comm2_hi", "anchor": L104, "token": "166\\times", "value_text": "166",
         "refs": [("w46_json", 1.0 / lrows[65536]["ratio_P3D_comm2_over_quantum_1loop_rel"])]},
        {"id": "E3.tidal_over_comm2_lo", "anchor": L104, "token": "3.8 \\times 10^4",
         "refs": [("w46_json", 1.0 / lrows[16384]["ratio_P3D_comm2_over_uv_tidal_SM48"])]},
        {"id": "E3.tidal_over_comm2_hi", "anchor": L104, "token": "1.5 \\times 10^5",
         "refs": [("w46_json", 1.0 / lrows[65536]["ratio_P3D_comm2_over_uv_tidal_SM48"])]},
        {"id": "E3.alpha_top", "anchor": L108, "token": "0.995649306785",
         "refs": [("w46_json", sp["W45_PRINCIPAL3D_alpha_local_top"]), ("audit", asp["alpha_P3D_top"])]},
        {"id": "E3.alpha_boundary", "anchor": L108, "token": "0.995397",
         "refs": [("w46_json", sp["analytic_boundary_alpha_estimate"]),
                  ("formula_at_A_2_15p5", 1.0 - 1.0 / (2.0 ** 7.75 + 2.0))]},
        {"id": "E3.ratio_top", "anchor": L108, "token": "139.71",
         "refs": [("w46_json", sp["raw_planck_cell_S_over_SBH_at_65536"]), ("audit", float(s_tot_top) / 16384.0)]},
        {"id": "E3.M_cell_GeV", "anchor": L108, "token": "1.037 \\times 10^{18}",
         "refs": [("w46_json", sp["BH_species_cell_max_mass_GeV"]), ("audit", asp["M_cell_max_M_P"] * 2.43536e18)]},
        {"id": "E3.lambda_Nf48_GeV", "anchor": L108, "token": "4.810e17",
         "refs": [("w46_json", sp["W45_FERMIONSCAT_Nf48_lambda_sp_GeV"])]},
        {"id": "E3.lambda_Nf48_MP", "anchor": L108, "token": "0.1975",
         "refs": [("w46_json", sp["W45_FERMIONSCAT_Nf48_lambda_sp_M_P"]), ("audit", a3["F1"]["lambda_Nf48_over_M_P"])]},
        {"id": "E3.lambda_SM48_GeV", "anchor": L108, "token": "4.010e17",
         "refs": [("w46_json", sp["W45_FERMIONSCAT_SM48_lambda_sp_GeV"])]},
        {"id": "E3.cell_Nf48", "anchor": L108, "token": "644.2",
         "refs": [("w46_json", sp["Nf48_species_cell_area_Pl"]), ("audit", asp["a_cell_Nf48"])]},
        {"id": "E3.cell_SM48", "anchor": L108, "token": "927.1",
         "refs": [("w46_json", sp["SM48_species_cell_area_Pl"]), ("audit", asp["a_cell_SM48"])]},
        {"id": "E3.alpha_cg_first", "anchor": L108, "token": "`1.0009`", "value_text": "1.0009",
         "refs": [("audit_Nf48_cell_alpha_cg_2_24", alpha_nf48)],
         "note": "the sentence pairs (1.0009, 0.9837) with the (N_f = 48, SM48) cells; 1.0009 is the committed "
                 "coarse_grained_BH_alpha_at_16M of the 200 ln 2 minimum cell, while the W46 coarse-grained formula "
                 "gives 0.98885 for the N_f = 48 cell (644.24 ell_P^2)"},
        {"id": "E3.alpha_cg_second", "anchor": L108, "token": "`0.9837`", "value_text": "0.9837",
         "refs": [("w46_json", sp["coarse_grained_SM48_alpha_at_16M"]), ("audit", asp["alpha_cg_SM48_at_2_24"])]},
        {"id": "Lean.theorems", "anchor": "Lean certificate (`lean/W46EikonalBridge.lean`", "token": "`38` theorems",
         "value_text": "38", "refs": [("audit_lean_replay", lean["theorem_count"])]},
        {"id": "Lean.zero_axiom", "anchor": "Lean certificate (`lean/W46EikonalBridge.lean`", "token": "`2` zero-axiom",
         "value_text": "2", "refs": [("audit_lean_replay", lean["theorems_without_axioms"])]},
        {"id": "Lean.mutations", "anchor": "Lean certificate (`lean/W46EikonalBridge.lean`", "token": "`20/20`",
         "value_text": "20", "refs": [("audit_lean_replay", lean["mutations_rejected"])]},
        {"id": "Tests.total", "anchor": "Tests, hygiene, and deterministic replay", "token": "`34` tests",
         "value_text": "34", "refs": [("w46_source", sum(test_counts.values()))]},
        {"id": "Tests.gate", "anchor": "Tests, hygiene, and deterministic replay", "token": "`18` Task-0",
         "value_text": "18", "refs": [("w46_source", test_counts["tests/test_gate.py"])]},
        {"id": "Tests.physics", "anchor": "Tests, hygiene, and deterministic replay", "token": "`10` physics",
         "value_text": "10", "refs": [("w46_source", test_counts["tests/test_physics.py"])]},
        {"id": "Tests.lean", "anchor": "Tests, hygiene, and deterministic replay", "token": "`2` Lean",
         "value_text": "2", "refs": [("w46_source", test_counts["tests/test_lean.py"])]},
        {"id": "Tests.hygiene", "anchor": "Tests, hygiene, and deterministic replay", "token": "`4` hygiene",
         "value_text": "4", "refs": [("w46_source", test_counts["tests/test_hygiene.py"])]},
    ]


def mp50_exact(j1: dict[str, Any]) -> dict[str, Any]:
    """The W46 50-digit certification metric recomputed at full precision: the W46 float kernel replayed through the
    child harness (the committed JSON stores it to 15 significant digits) against a 60-digit Gamma-ratio reference."""
    rows_in = j1["overlap_and_50digit_certification"]["mp50_arb_rows"]
    vals = AC.run_child([{"op": "v_regge", "rows": [{"x": r["x"], "tau": r["tau"]} for r in rows_in]}])[0]["values"]
    out = []
    with mp.workdps(60):
        for r, (vr, vi) in zip(rows_in, vals):
            x, t = mp.mpf(r["x"]), mp.mpf(r["tau"])
            ref = (mp.exp(1j * mp.pi * t) * mp.gamma(1 + t) / mp.gamma(1 - t)
                   * mp.gamma(x - t) * mp.gamma(x + 1 - t) / (mp.gamma(x) * mp.gamma(x + 1)))
            code = mp.mpc(vr, vi)
            out.append({"x": r["x"], "tau": r["tau"], "v_code_re": vr, "v_code_im": vi,
                        "stored_matches_replay_to_15_digits": AC.rel_close(vr, r["v_code_re"], 1e-14)
                        and AC.rel_close(vi, r["v_code_im"], 1e-14),
                        "mp50_rel_err": float(abs(code - ref) / abs(ref)),
                        "arb50_im_rel_err": float(abs(code.imag - ref.imag) / abs(ref.imag)),
                        "committed_mp50_rel_err": r["mp50_rel_err"], "committed_arb50_im_rel_err": r["arb50_im_rel_err"]})
    return {"rows": out, "max_metric": max(max(r["mp50_rel_err"], r["arb50_im_rel_err"]) for r in out)}


def w46_test_counts() -> dict[str, int]:
    out = {}
    for name in ("tests/test_gate.py", "tests/test_physics.py", "tests/test_lean.py", "tests/test_hygiene.py"):
        src = AC.git_text(AC.W46_FINAL, f"{AC.W46_LANE_REL}/{name}")
        out[name] = sum(1 for ln in src.splitlines() if re.match(r"^\s*def test_", ln))
    return out


# ------------------------------------------------------------------------------------------------ qualitative
def qualitative(rep: Report, p2: dict[str, Any] | None) -> list[dict[str, Any]]:
    out = []
    repro = AC.git_text(AC.W46_FINAL, f"{AC.W46_LANE_REL}/reproduce.py").splitlines()
    tmp_lines = [i + 1 for i, ln in enumerate(repro) if "TemporaryDirectory" in ln]
    cmp_lines = [i + 1 for i, ln in enumerate(repro) if "committed == replayed" in ln]
    out.append({"id": "Q.reproduce_temp_replay", "line": rep.line_of("Tests, hygiene, and deterministic replay"),
                "statement": "reproduce.py --check confirms byte-identical JSON replay in an isolated temp directory",
                "evidence": {"reproduce.py:TemporaryDirectory": tmp_lines, "reproduce.py:byte_compare": cmp_lines},
                "contradicted": not (tmp_lines and cmp_lines)})
    lean_src = AC.git_text(AC.W46_FINAL, f"{AC.W46_LANE_REL}/lean/W46EikonalBridge.lean").splitlines()
    named = [i + 1 for i, ln in enumerate(lean_src) if "eikonal_contraction_nonneg" in ln and ln.lstrip().startswith("theorem")]
    out.append({"id": "Q.lean_named_theorem_lines", "line": rep.line_of("Lean certificate (`lean/W46EikonalBridge.lean`"),
                "statement": "eikonal_contraction_nonneg at lean/W46EikonalBridge.lean:188-207",
                "evidence": {"theorem_lines": named}, "contradicted": not any(188 <= n <= 207 for n in named)})
    ver = AC.git_text(AC.W46_FINAL, f"{AC.W46_LANE_REL}/verdict.py").splitlines()
    out.append({"id": "Q.verdict_line_range", "line": rep.line_of("Every pre-registered binary criterion"),
                "statement": "verdict.py:41-193", "evidence": {"verdict_py_lines": len(ver)},
                "contradicted": len(ver) < 193})
    w45c = "6578ac8c"
    rc = AC.git("cat-file", "-e", f"{w45c}^{{commit}}").returncode
    anc = AC.is_ancestor(w45c, AC.W46_FINAL) if rc == 0 else False
    out.append({"id": "Q.w45_fermionscat_commit", "line": rep.line_of("Read-Only Pinned Upstream Lanes"),
                "statement": "W45-FERMIONSCAT lane pinned at 6578ac8c", "evidence": {"commit_exists": rc == 0,
                                                                                    "ancestor_of_w46_final": anc},
                "contradicted": not (rc == 0 and anc)})
    # continuity over all b >= R_s: the W46 evaluator itself on the Probe 2 dense grid
    if p2 is not None:
        recs = p2["records"]
        w46_bad = [{"M_UV_GeV": r["M_UV_GeV"], "sqrt_s": r["sqrt_s"], "b_over_Rs": r["b_over_Rs"], "sweep": r["sweep"],
                    "kind": k, "w46_eval": r["w46_eval"]}
                   for r in recs for k in ("unitarity", "causality") if r["w46_violation"][k]]
        conf = p2["summary"]["confirmed"]
        out.append({"id": "Q.continuous_unitarity_causality_all_b_ge_Rs", "line": rep.line_of(
            "Pillar E1 (ACV Eikonal Unitarity and CEMZ Causality)"),
            "statement": "strict contraction and strict CEMZ causality continuously across all channels, the 3x3 block, "
                         "sqrt(s) in [0.01, 10] M_P, the four rungs and all b >= R_s",
            "evidence": {"n_points_probe2": len(recs), "w46_evaluator_threshold_failures": len(w46_bad),
                         "confirmed_violations": len(conf), "examples": w46_bad[:8]},
            "contradicted": bool(conf)})
    return out


def run() -> dict[str, Any]:
    rep = Report()
    j1, j2, j3 = (w46_json(n) for n in ("e1_acv_eikonal_resummation", "e2_tidal_horizon_crossover",
                                        "e3_principal3d_horizon_bridge"))
    a1, a2, a3 = (audit_json(n) for n in ("e1_rebuild", "e2_rebuild", "e3_rebuild"))
    lean = audit_json("c_lean")
    p2_path = AC.RESULTS / "p2_dense.json"
    p2 = AC.load_strict_json(p2_path) if p2_path.exists() else None
    tc = w46_test_counts()
    mp50 = mp50_exact(j1)
    rows = claim_rows(rep, narrative_specs(j1, j2, j3, a1, a2, a3, lean, tc, mp50))
    rows += e1_table(rep, j1, a1) + e2_table(rep, j2, a2) + e3_table(rep, j3, a3)
    qual = qualitative(rep, p2)
    mism = [r["id"] for r in rows if r["mismatch"]]
    approx = [r for r in rows if r["approximate"] and any(c["mismatch"] for c in r["checks"])]
    qbad = [q["id"] for q in qual if q["contradicted"]]
    return {
        "schema_version": "w47_xeikonal_report_audit_v1",
        "report": REPORT_REL, "report_sha256": AC.sha256_bytes(rep.text.encode("utf-8")),
        "tolerance_rule": "max(half a unit in the last printed digit, 1e-3 relative to the reference)",
        "n_numbers_checked": len(rows), "n_qualitative_checked": len(qual),
        "numeric_mismatches": mism,
        "approximate_outside_tolerance": [{"id": r["id"], "line": r["line"], "printed": r["printed"],
                                           "checks": r["checks"], "note": r.get("note")} for r in approx],
        "qualitative_contradicted": qbad,
        "mismatch_details": [r for r in rows if r["mismatch"]],
        "mp50_full_precision_replay": mp50,
        "claims": rows, "qualitative": qual,
        "probe2_available": p2 is not None,
        "A_report_number_mismatch": bool(mism or qbad),
    }


def main() -> int:
    doc = run()
    AC.write_json(AC.RESULTS / "r_report.json", doc)
    print(AC.dumps_strict({k: doc[k] for k in ("n_numbers_checked", "n_qualitative_checked", "numeric_mismatches",
                                                 "qualitative_contradicted", "A_report_number_mismatch",
                                                 "probe2_available")}
                          | {"details": [{"id": r["id"], "line": r["line"], "printed": r["printed"],
                                          "checks": r["checks"]} for r in doc["mismatch_details"]],
                             "approx": doc["approximate_outside_tolerance"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
