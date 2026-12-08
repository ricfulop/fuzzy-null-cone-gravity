"""Task V1A: Zero-Local-Import Independent SymPy + 120-Digit mpmath Cross-Check for Wave 28 Track W28-B2.

AST-verified to import ONLY Python standard library + sympy + mpmath (ZERO local track modules!).
Independently recomputes 16 flagship invariants across Pillars 1-4 from raw primary-source numbers
and asserts max_rel_err <= 1e-9 against results/p1..p4.json.
"""

from __future__ import annotations

import ast
import json
import math
from pathlib import Path
from typing import Any

import mpmath as mp
import sympy as sp

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
OUT_PATH = RESULTS_DIR / "v1a_independent_crosscheck.json"

ALLOWED_TOPLEVEL_IMPORTS = {"__future__", "ast", "json", "math", "pathlib", "typing", "mpmath", "sympy"}
MAX_ALLOWED_REL_ERR = 1e-9


def _verify_zero_local_imports() -> list[str]:
    tree = ast.parse(Path(__file__).read_text(encoding="utf-8"))
    found: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                found.add(alias.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom):
            if node.level > 0:
                raise RuntimeError("Relative local imports forbidden in crosscheck_independent.py")
            if node.module:
                found.add(node.module.split(".")[0])
    illegal = sorted(found - ALLOWED_TOPLEVEL_IMPORTS)
    if illegal:
        raise RuntimeError(f"Illegal non-stdlib/sympy/mpmath imports detected: {illegal}")
    return sorted(found)


def _strict_load(path: Path) -> dict[str, Any]:
    def _no_dups(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate key {k!r} in {path.name}")
            out[k] = v
        return out

    def _no_const(tok: str) -> Any:
        raise ValueError(f"Non-RFC-8259 constant {tok!r} in {path.name}")

    return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=_no_dups, parse_constant=_no_const)


def _rel_err(ref: float, got: float) -> float:
    if ref == 0.0:
        return abs(got)
    return abs(got - ref) / abs(ref)


def run_crosscheck() -> dict[str, Any]:
    imports_verified = _verify_zero_local_imports()

    mp.mp.dps = 120
    MP_GeV = mp.mpf("2435360000000000000")
    hbar_c = mp.mpf("1.973269804e-10")

    p1 = _strict_load(RESULTS_DIR / "p1_vacuum_reaudit.json")
    p2 = _strict_load(RESULTS_DIR / "p2_axiverse_cosmology.json")
    p3 = _strict_load(RESULTS_DIR / "p3_chiral_sm_audit.json")
    p4 = _strict_load(RESULTS_DIR / "p4_link1_eft_gate.json")

    p1_mmns = {x["vacuum_id"]: x for x in p1["mmns24_ds_vacua"]}
    p1_cmmns = {x["vacuum_id"]: x for x in p1["cmmns26_ds_vacua"]}
    p2_mmns = {x["vacuum_id"]: x for x in p2["mmns24_ds_cosmology"]}
    p2_cmmns = {x["vacuum_id"]: x for x in p2["cmmns26_ds_cosmology"]}
    p2_dkmmr = {x["vacuum_id"]: x for x in p2["dkmmr21_ads_cosmology"]}
    p2_appc = {x["vacuum_id"]: x for x in p2["mmns24_appendix_c_cosmology"]}
    p4_ds = {x["vacuum_id"]: x for x in p4["flagship_ds_eft_benchmarks"]}

    checks: list[dict[str, Any]] = []

    def _add(name: str, expected: float, recomputed: float, note: str) -> None:
        re_val = _rel_err(expected, recomputed)
        checks.append({
            "check_id": name,
            "pipeline_value": expected,
            "independent_value": recomputed,
            "rel_err": re_val,
            "passed": bool(re_val <= MAX_ALLOWED_REL_ERR),
            "note": note,
        })

    # 1. SymPy exact rational verification of MMNS24 Ex. 1 & CMMNS26 Ex. 1 flux charges and BDGL
    M1_vec = [sp.Integer(x) for x in [16, 10, -26, 8, 32, 30, 18, 28]]
    K1_vec = [sp.Integer(x) for x in [-6, -1, 0, 1, -3, 2, 0, -1]]
    q_flux_ex1 = int(-sum(a * b for a, b in zip(M1_vec, K1_vec)))
    assert q_flux_ex1 == 162 and q_flux_ex1 == p1_mmns["MMNS24_Ex1"]["Q_flux_cov"]
    cmmns_fB = [sp.Integer(x) for x in [0, 13, 21, -3, 16, 7, 8, 4, -1, 15, 6, 8]]
    cmmns_hA = [sp.Integer(x) for x in [0, -20, 1, -3, -1, 2, -3, -3, 7, -3, 3, -4]]
    q_flux_cmmns1 = int(-sum(a * b for a, b in zip(cmmns_fB, cmmns_hA)))
    assert q_flux_cmmns1 == 334 and q_flux_cmmns1 == p1_cmmns["CMMNS26_Ex1"]["Q_flux_cov"]
    gsM2_ex1 = float(sp.Rational("0.0657") * 16 * 16)
    _add("C01_MMNS24_Ex1_gsM2", p1_mmns["MMNS24_Ex1"]["gsM2_dS"], gsM2_ex1, "Exact SymPy rational g_s M^2")

    # 2. MMNS24 Ex. 1 Singular-Bulk V_E^(2/3) / Q_O
    ve23_qo_ex1 = round(float(mp.power(mp.mpf("36460"), mp.mpf(2) / 3) / 160), 6)
    _add("C02_MMNS24_Ex1_V23_over_QO", p1_mmns["MMNS24_Ex1"]["V23_over_QO"], ve23_qo_ex1, "120-dps V_E^(2/3)/Q_O")

    # 3. MMNS24 Ex. 1 conifold prediction Eq. (3.11) at dS point: (1/(2*pi)) * exp(-2*pi*K'/(g_s*M*n_cf))
    zcf_ex1_pred = float((1 / (2 * mp.pi)) * mp.exp(-2 * mp.pi * (mp.mpf(26) / 5) / (mp.mpf("0.0657") * 16 * 2)))
    _add("C03_MMNS24_Ex1_zcf_pred", p1_mmns["MMNS24_Ex1"]["z_cf_dS_pred_eq311"], zcf_ex1_pred, "Eq. (3.11) z_cf prediction")

    # 4. CMMNS26 Ex. 1 global max g_s M^2 = 0.26533806 * 13^2
    gsM2_c1 = round(float(mp.mpf("0.26533806") * 169), 6)
    _add("C04_CMMNS26_Ex1_gsM2", p1_cmmns["CMMNS26_Ex1"]["gsM2_dS"], gsM2_c1, "CMMNS26 global max g_s M^2")

    # 5. CMMNS26 Ex. 1 Singular-Bulk V_E^(2/3) / Q_throat_cov (Q_throat = 13*13 = 169)
    ve23_qth_c1 = round(float(mp.power(mp.mpf("205000"), mp.mpf(2) / 3) / 169), 6)
    _add("C05_CMMNS26_Ex1_V23_over_Qthroat", p1_cmmns["CMMNS26_Ex1"]["V23_over_Qthroat_cov"], ve23_qth_c1, "Singular-Bulk throat ratio")

    # 6. CMMNS26 Ex. 3 Singular-Bulk V_E^(2/3) / Q_O = (7.57e5)^(2/3)/360
    ve23_qo_c3 = round(float(mp.power(mp.mpf("757000"), mp.mpf(2) / 3) / 360), 6)
    _add("C06_CMMNS26_Ex3_V23_over_QO", p1_cmmns["CMMNS26_Ex3"]["V23_over_QO"], ve23_qo_c3, "Max Singular-Bulk ratio in flagships")

    # 7. CMMNS26 Ex. 3 GHJ20 Eq. (4.2) c=1 ratio: g_s M^2 * (S_retain/(2*pi)) / V_E^(2/3)
    tau_ret_c3 = mp.mpf("18.309") / (2 * mp.pi)
    ghj_c3 = round(float((mp.mpf("0.0671") * 256) * tau_ret_c3 / mp.power(mp.mpf("757000"), mp.mpf(2) / 3)), 6)
    _add("C07_CMMNS26_Ex3_ghj20_c1", p1_cmmns["CMMNS26_Ex3"]["ghj20_ratio_c1"], ghj_c3, "GHJ20 Eq. (4.2) c=1 check")

    # 8. CMMNS26 Ex. 2 exact gravitino mass from V_up / |V_F| = 1.027 -> |V_F| = V0 / 0.027
    vf_c2 = mp.mpf("8.18e-21") / (mp.mpf("1.027") - 1)
    m32_c2 = float(mp.sqrt(vf_c2 / 3) * MP_GeV)
    _add("C08_CMMNS26_Ex2_m32_GeV", p2_cmmns["CMMNS26_Ex2"]["m32_GeV_exact"], m32_c2, "Exact m_3/2 from V_up/|V_F|")

    # 9. CMMNS26 Ex. 3 lightest modulus mass m_min = 30.81 * sqrt(V_0/3) * M_P
    m_min_c3 = float(mp.mpf("30.81") * mp.sqrt(mp.mpf("6.78e-26") / 3) * MP_GeV)
    _add("C09_CMMNS26_Ex3_m_min_GeV", p2_cmmns["CMMNS26_Ex3"]["m_min_GeV"], m_min_c3, "Lightest flagship dS modulus")

    # 10. CMMNS26 1.16M landscape exact Hubble floor H_dS_min = sqrt(10^(-26.58)/3) * M_P
    h_ens_min = round(float(mp.sqrt(mp.power(10, mp.mpf("-26.58")) / 3) * MP_GeV), 2)
    _add(
        "C10_CMMNS26_1p16M_H_dS_min_GeV",
        p2["headline_summary"]["cmmns26_1p16M_H_dS_min_GeV"],
        h_ens_min,
        "Global Hubble floor across 1.16M vacua",
    )

    # 11. CMMNS26 1.16M uncorrelated box m_min floor: H_dS_min * 10^(-0.42)
    m_box_min = round(float(mp.sqrt(mp.power(10, mp.mpf("-26.58")) / 3) * MP_GeV * mp.power(10, mp.mpf("-0.42"))), 2)
    _add(
        "C11_CMMNS26_1p16M_box_m_min_GeV",
        p2["headline_summary"]["cmmns26_1p16M_uncorrelated_box_m_min_floor_GeV"],
        m_box_min,
        "Uncorrelated box bound for 14 m_min <= H_dS outliers",
    )

    # 12. DKMMR21 h11=113 second vacuum (|W0|=1.13e-95, |V0|=3.31e-214) m_mod in log10(GeV)
    m32_113b = mp.sqrt(mp.mpf("3.31e-214") / 3) * MP_GeV
    mmod_113b = 2 * abs(mp.log(mp.mpf("1.13e-95"))) * m32_113b
    log10_mmod_113b = round(float(mp.log10(mmod_113b)), 4)
    _add("C12_DKMMR21_113b_log10_mmod_GeV", p2_dkmmr["DKMMR21_h11_113_b"]["log10_m_mod_GeV"], log10_mmod_113b, "Extreme small-W0 CMP failure")

    # 13. MMNS24 Table 8(a) SMBH BHSR check: log10(m_3/2 in eV) from |V_F| = 2.5e-90
    log10_m32_tab8a_ev = round(float(mp.log10(mp.sqrt(mp.mpf("2.5e-90") / 3) * MP_GeV) + 9), 4)
    _add("C13_MMNS24_Tab8a_log10_m32_eV", p2_appc["MMNS24_Tab8_a"]["log10_m32_eV"], log10_m32_tab8a_ev, "SMBH BHSR hit verification")

    # 14. MMNS24 Ex. 1 fifth-force Compton wavelength log10(lambda_um) = log10(hbar*c / m_min)
    m_min_ex1 = mp.mpf("8.616") * mp.sqrt(mp.mpf("1.937e-19") / 3) * MP_GeV
    log10_lam_ex1 = round(float(mp.log10(hbar_c / m_min_ex1)), 4)
    _add("C14_MMNS24_Ex1_log10_lambda_um", p2_mmns["MMNS24_Ex1"]["log10_lambda_Phi_um"], log10_lam_ex1, "Compton range check")

    # 15. Pillar 4 Type IIB string scale M_s and bulk KK scale M_KK for CMMNS26 Ex. 1
    M_s_c1 = float(mp.power(mp.mpf("0.26533806"), mp.mpf("0.25")) * MP_GeV / mp.sqrt(4 * mp.pi * mp.mpf("205000")))
    M_KK_c1 = float(MP_GeV / (mp.sqrt(4 * mp.pi) * mp.power(mp.mpf("205000"), mp.mpf(2) / 3)))
    _add("C15_CMMNS26_Ex1_M_s_GeV", p4_ds["CMMNS26_Ex1"]["M_s_GeV"], M_s_c1, "Einstein-frame Type IIB string scale")
    _add("C16_CMMNS26_Ex1_M_KK_bulk_GeV", p4_ds["CMMNS26_Ex1"]["M_KK_bulk_GeV"], M_KK_c1, "Bulk KK scale")

    # Independent combinatorial check of Jain 2610.28730 partitions of 4 pairs
    # SymPy integer partitions of 4: count must equal 5, and 0 have two parts >= 3 and >= 2
    parts_of_4 = list(sp.utilities.iterables.partitions(4))
    assert len(parts_of_4) == 5 and len(parts_of_4) == p3["jain_2610_28730_chan_paton_audit"]["total_pair_partitions_checked"]
    so_u_su3_su2 = sum(
        1
        for p in parts_of_4
        if sum(mult for part, mult in p.items() if part >= 3) >= 1
        and (
            sum(mult for part, mult in p.items() if part >= 2) >= 2
            or any(part >= 5 for part in p)
        )
    )
    assert so_u_su3_su2 == 0

    max_rel_err = max(c["rel_err"] for c in checks)
    all_passed = all(c["passed"] for c in checks) and (max_rel_err <= MAX_ALLOWED_REL_ERR)
    assert all_passed, f"Independent cross-check failed: max_rel_err={max_rel_err}"

    payload = {
        "task_id": "V1A_independent_zero_import_crosscheck",
        "grade": "PASS" if all_passed else "FAIL",
        "imports_ast_verified": imports_verified,
        "local_imports_count": 0,
        "mpmath_dps": 120,
        "sympy_version": sp.__version__,
        "checks_count": len(checks),
        "checks_passed": sum(1 for c in checks if c["passed"]),
        "max_rel_err": max_rel_err,
        "max_allowed_rel_err": MAX_ALLOWED_REL_ERR,
        "jain_partitions_of_4_verified": len(parts_of_4),
        "jain_so_u_su3_su2_partitions": so_u_su3_su2,
        "checks": checks,
    }
    for c in checks:
        assert math.isfinite(c["rel_err"]) and math.isfinite(c["independent_value"])
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return payload


if __name__ == "__main__":
    res = run_crosscheck()
    print(
        f"Task V1A complete: grade={res['grade']}, "
        f"checks={res['checks_passed']}/{res['checks_count']}, "
        f"max_rel_err={res['max_rel_err']:.3e}, local_imports={res['local_imports_count']}"
    )
