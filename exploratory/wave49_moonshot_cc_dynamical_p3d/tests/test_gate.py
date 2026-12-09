"""Task-0 tests for the frozen W49 gate and reducer.

Synthetic fixtures are built from the pinned W48 inputs so that every integrity cross-check runs; the decision
branches are then exercised on the metric dictionaries.  No production result is read here.
"""
from __future__ import annotations

import copy
import hashlib
import importlib.util
import json
import math
from pathlib import Path

import pytest

LANE = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("w49_verdict_under_test", LANE / "verdict.py")
V = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(V)
GATE = V.load_gate()
COS = V.cosmology(GATE)
W48_EXCHANGE = GATE["w3"]["controls_integrity"]["w48_exchange_gf_hard_4shell_2p21"]["value"]
INVALID = GATE["verdict_labels"]["invalid"]


def sha(key: str) -> str:
    return GATE["pinned_inputs"][key]["sha256"]


def pinned(key: str):
    return V.load_pinned(GATE, key)


# ------------------------------------------------------------------------------------------------------------
# fixtures
# ------------------------------------------------------------------------------------------------------------
def make_w1() -> dict:
    g = GATE["w1"]
    m3 = pinned("w48_m3")[g["architecture_key"]]
    bench = V.benchmark(pinned("w48_m2"))
    sr = bench["observables_by_Nstar"]["55"]["slow_roll"]
    rungs = []
    for r in m3["rungs"]:
        spec = g["ssb_table"][r["name"]]
        rungs.append({"name": r["name"], "scale_GeV": r["scale_GeV"], "ssb": spec["ssb"],
                      "vev_GeV": V.w1_vev(spec, r["scale_GeV"], g),
                      **{k: r[k] for k in g["leak_components"] + g["decoupled_components"]}})
    n, lo, hi = g["T_rh_grid"]["n"], g["T_rh_grid"]["min_GeV"], 2.0e15
    grid = [lo * (hi / lo) ** (i / (n - 1)) for i in range(n)]

    def pair(key, kind):
        f = V.anomaly_fraction(g["anomaly"][key], kind)
        return [f.numerator, f.denominator]

    points = []
    for key in ("w261r2_live_at_min_Luni_MU", "w261r2_live_at_min_Luni_SMG"):
        rec = bench[key]
        points.append({"M_eff_GeV": rec["M_eff_GeV"], "baselines": {
            name: {k: b[k] for k in ("status_dimless", "status_phys", "min_single_margin", "min_coupled_margin")}
            for name, b in rec["by_uv_baseline"].items()}})
    controls = {k: v[0] for k, v in g["w26_live"]["negative_controls_expected"].items()}
    return {"mechanism": "w1", "schema_version": 1, "inputs": {"w48_m3": sha("w48_m3"), "w48_m2": sha("w48_m2")},
            "rho_Lambda_obs_GeV4": COS["rhoL"], "gr_overshoot_MP_log10": m3["totals"]["uv_MP_tuning_digits"],
            "H_inf_GeV": sr["H_inf_GeV"], "eps_H": sr["eps_H"], "T_rh_grid_GeV": grid, "rungs": rungs,
            "anomaly": {"c_SM48": pair("SM48", "c"), "a_SM48": pair("SM48", "a"), "c_UV": pair("C1a_N1_UV", "c"),
                        "a_UV": pair("C1a_N1_UV", "a"), "T_anom_today_GeV4": -1.0e-168,
                        "T_anom_end_inflation_GeV4": -2.6e52, "rho_crit_end_inflation_GeV4": 4.0e63,
                        "flrw_conservation_rel_residual": 1e-14, "qcd_vacuum_energy_GeV4": -3.375e-3},
            "wtdiff": {"n_samples": 2000, "max_rel_dev_wtdiff_vs_gr": 1e-14, "gr_control_max_rel_dev": 1e-14,
                       "wrong_coefficient_min_rel_dev": 0.2},
            "w26": {"points": points, "negative_controls": controls}}


def p_h() -> float:
    return 8.0 * math.pi ** 2 * COS["MP"] ** 2 / COS["H0"] ** 2


def w2_row(kappa, gamma, rho, root=False, t1=-1.0e-3, t2=0.5, t3=6.8e-6, t5=None) -> dict:
    return {"kappa": kappa, "root": root, "k_c_GeV": kappa * p_h() ** gamma * COS["H0"], "rho_GeV4": rho,
            "T1_delta_a_e": t1, "T2_casimir_ratio": t2, "T3_eta": t3, "T5": t5}


def make_w2(rho: float = 1.0e-30) -> dict:
    g = GATE["w2"]
    xs = V.kappa_log_grid(g)
    nat = sorted(V.natural_indices(g))
    t4 = {}
    for cls in g["classes"]:
        for shape in g["shapes"]:
            cont = shape != "HARD"
            t4[f"{cls}|{shape}"] = {"continuable": cont, "n_neg_weight_poles": 2 if shape == "Q" else 0,
                                    "min_cut_spectral_weight": (-0.1 if shape.startswith("GAMMA") else 0.0) if cont else None,
                                    "growth_excess": (90.0 if shape == "GAUSS" else 0.5) if cont else None,
                                    "gate_status": "ADMISSIBLE"}

    def prof(cls, shape, arg, gam, dof):
        return {"class": cls, "shape": shape, "argument": arg, "gamma": gam, "dof": dof, "n_grid_matched": 0,
                "min_abs_log10_rho_ratio": abs(math.log10(rho / COS["rhoL"])),
                "rows": [w2_row(10 ** xs[i], gam, rho) for i in nat]}

    profiles = [prof(c, s, a, gm, d) for c in ("UNIV", "GRAV") for s in g["shapes"] for a in g["arguments"]
                for gm in g["gamma_grid"] for d in g["dof_variants"]]
    profiles.append(prof("TRACE_NORM", "Q", "k", 0.25, "free"))
    return {"mechanism": "w2", "schema_version": 1, "inputs": {"desi_dr2_mean": sha("desi_dr2_mean"),
                                                                "desi_dr2_cov": sha("desi_dr2_cov")},
            "t4": t4, "profiles": profiles,
            "controls": {"g2_massive_photon_rel_err": 1e-12, "casimir_w1_rel_err": 1e-10, "chi2_cpl_ref": 10.0,
                         "chi2_lcdm": 14.0},
            "obstruction_bounds": {}}


def eps_hard(area: int, n: int, prod: str) -> float:
    if (area, n, prod) == (2 ** 21, 4, "gf"):
        return W48_EXCHANGE
    p21, p = 2 ** 21 // 4 + 2, area // 4 + 2
    return W48_EXCHANGE * (p21 / p) ** 2 * (n / 4.0) ** 4 * (1.5 if prod == "gg" else 1.0)


def make_w3(ramp_factor: float = 0.8) -> dict:
    g = GATE["w3"]
    areas = [2 ** k for k in g["areas_log2"]]
    ex = []
    for a in areas:
        for prod in ("gf", "gg"):
            for n in g["ramp"]["hard_shells"]:
                ex.append({"area": a, "p": a // 4 + 2, "shells": n, "delta": 0, "product": prod,
                           "eps_full": eps_hard(a, n, prod), "eps_ir": 1e-15, "n_eff": V.n_eff(n, 0), "dim": 1350})
            for n in g["ramp"]["ramp_shells"]:
                for d in g["ramp"]["deltas"]:
                    ex.append({"area": a, "p": a // 4 + 2, "shells": n, "delta": d, "product": prod,
                               "eps_full": eps_hard(a, n, prod) * ramp_factor, "eps_ir": 1e-15, "n_eff": V.n_eff(n, d),
                               "dim": 1350})
    single = [{"area": a, "shells": a.bit_length() - 3, "delta": d, "ir_hermiticity": 8e-16}
              for a in areas for d in [0] + list(g["ramp"]["deltas"])]
    cells = V.cell_areas(GATE)
    alpha = [{"cell": c, "cell_area": cells[c], "delta_cell": d, "area": 2 ** k, "alpha": V.alpha_cg(2 ** k, cells[c], d),
              "n_cont": V.entropy_cg(2 ** k, cells[c], d)[0], "S": V.entropy_cg(2 ** k, cells[c], d)[1]}
             for c in g["alpha_cg"]["cells"] for d in g["alpha_cg"]["delta_cells"] for k in g["alpha_cg"]["areas_log2"]]
    dyn = []
    for model in g["dynamical"]["models"]:
        for k in g["dynamical"]["areas_log2"]:
            a = 2 ** k
            lam, p = 4.0 * math.pi / a, a // 4 + 2
            defect = 1e3 * (math.pi / p) ** 2 if model == "BR_DRESS" else 2.0 * lam
            cocycle = {"BR_MIN": 0.5, "BR_STRESS": 1.0, "BR_DRESS": 1e-15}[model]
            dyn.append({"model": model, "area": a, "lambda": lam, "n_shells": min(a.bit_length() - 3, 6),
                        "ir_defect": defect, "ir_hermiticity": 1e-16, "ghosts": 0, "cocycle_rel_residual": cocycle})
    return {"mechanism": "w3", "schema_version": 1,
            "inputs": {"w45_common_py": sha("w45_common_py"), "w48_horizon": sha("w48_horizon")},
            "exchange": ex, "single": single, "alpha": alpha, "dynamical": dyn}


def make_w4() -> dict:
    g = GATE["w4"]
    m1 = V.w1_metrics(make_w1(), GATE)
    m3 = pinned("w48_m3")[GATE["w1"]["architecture_key"]]
    rungs = {r["name"]: r for r in m3["rungs"]}
    bench = V.benchmark(pinned("w48_m2"))
    lam_sp = bench["species_ceiling_100p5_GeV"]
    jumps = [{"name": n, "delta_V_GeV4": sum(rungs[n][k] for k in GATE["w1"]["leak_components"]),
              "T_c_GeV": rungs[n]["scale_GeV"], "f_by_Nturn": {str(float(x)): 1e-100 for x in g["N_turn_grid"]}}
             for n in m1["per_T"][-1]["post"]]
    k_ds = GATE["constants"]["k_dS_bridgeA"]
    return {"mechanism": "w4", "schema_version": 1, "inputs": {"w48_m3": sha("w48_m3"), "w48_m2": sha("w48_m2")},
            "jumps": jumps,
            "traps": {"graviton_loop_rho_GeV4": 2.0 * lam_sp ** 4 / (64.0 * math.pi ** 2), "Lambda_sp_GeV": lam_sp,
                      "eternal_inflation_P_zeta_max": 10 ** V.eternal_inflation_log10_pmax(bench["lambda_S_init"],
                                                                                           bench["xi_S"], 100.0),
                      "eternal_inflation_chi_at_P1_over_MP": 9.0, "lH_min": bench["lH_min_top_p2sigma"],
                      "n_fitted_params_for_rho_Lambda": 1},
            "matter_trace_residual_by_Nturn": {"0.5": 1e-40, "1.0": 2e-47, "2.0": 1e-50, "5.0": 1e-60},
            "kds": {"k_dS": k_ds, "fractional_spacing": 1.0 / k_ds, "max_abs_1_plus_w": 1e-123},
            "desi": {"variants": {"kdS_lattice_LCDM": {"delta_chi2": 4.67, "q0": -0.55},
                                  "linear_crunch_field": {"delta_chi2": 3.9, "q0": -0.5}}, "chi2_cpl_ref": 5.6}}


def write_bundle(tmp: Path, res: dict, ledger_edit=None) -> Path:
    names = {k: Path(GATE["results_files"][k]).name for k in V.MECHS}
    for k, obj in res.items():
        (tmp / names[k]).write_text(json.dumps(obj, allow_nan=False), encoding="utf-8")
    ledger = {"host": "spark-0808", "arch": "aarch64", "paid_usd": 0.0, "peak_rss_mb": 900.0, "threads": 4,
              "max_workers": 3, "summary_complete": True,
              "file_sha256": {names[k]: hashlib.sha256((tmp / names[k]).read_bytes()).hexdigest() for k in V.MECHS}}
    if ledger_edit:
        ledger_edit(ledger)
    (tmp / "spark_ledger.json").write_text(json.dumps(ledger), encoding="utf-8")
    return tmp


@pytest.fixture(scope="module")
def base() -> dict:
    return {"w1": make_w1(), "w2": make_w2(), "w3": make_w3(), "w4": make_w4()}


def run(tmp_path, res, ledger_edit=None) -> dict:
    return V.evaluate(write_bundle(tmp_path, res, ledger_edit))


# ------------------------------------------------------------------------------------------------------------
# frozen contract
# ------------------------------------------------------------------------------------------------------------
def test_gate_thresholds_frozen():
    t = GATE["w2"]["tests"]
    assert t["T1_g2"]["abs_max"] == 1e-13 and t["T2_casimir"]["rel_dev_max"] == 0.01
    assert t["T3_microscope"]["eta_max"] == 1e-15 and GATE["desi_planck_likelihood"]["delta_chi2_pass_max"] == 5.991
    assert t["T2_casimir"]["separation_nm"] == 100.0
    assert GATE["w3"]["exchange"]["pass_max"] == 1e-8 and GATE["w3"]["exchange"]["ir_max"] == 1e-13
    assert GATE["w3"]["alpha_cg"]["band_max_gap"] == 0.02 and GATE["w3"]["dynamical"]["slope_window"] == [-2.3, -1.7]
    assert GATE["w1"]["thresholds"]["partial_decades_decoupled_min"] == 10.0
    assert GATE["w2"]["naturalness_kappa_range"] == [0.1, 10.0] and GATE["w2"]["rho_match_max_dex"] == 1.0
    assert GATE["integrity"]["required_ledger"]["host"] == "spark-0808"
    assert set(GATE["verdict_labels"].values()) == {"GENUINE_BREAKTHROUGH_FOUND", "PARTIAL_PROGRESS_WITH_NOGOS",
                                                    "ALL_FOUR_OBSTRUCTED_NOGO", "INVALID_RESULTS_FAIL_CLOSED"}


def test_pinned_inputs_match_repository():
    for key, spec in GATE["pinned_inputs"].items():
        path = V.REPO / spec["path"]
        assert path.is_file(), key
        assert V.sha256_file(path) == spec["sha256"], key


def test_anomaly_and_control_formulas():
    g = GATE["w1"]["anomaly"]
    from fractions import Fraction
    assert V.anomaly_fraction(g["SM48"], "c") == Fraction(73, 30)
    assert V.anomaly_fraction(g["SM48"], "a") == Fraction(253, 90)
    assert V.anomaly_fraction(g["C1a_N1_UV"], "c") == Fraction(137, 40)
    assert V.anomaly_fraction(g["C1a_N1_UV"], "a") == Fraction(407, 120)
    cells = V.cell_areas(GATE)
    assert abs(V.alpha_cg(2 ** 21, cells["species"], 0) - 1.162012151207426) <= 1e-12
    assert abs(V.alpha_cg(2 ** 20, cells["species"], 0) - 0.9817748654951632) <= 1e-12


def test_ramp_functions():
    assert V.psi(0.0) == 0.0 and V.psi(1.0) == 1.0 and abs(V.psi(0.5) - 0.5) < 1e-15
    for t in (0.1, 0.3, 0.45):
        assert abs(V.psi(t) + V.psi(1.0 - t) - 1.0) < 1e-15
    assert [V.n_eff(4, d) for d in (0, 1, 2, 3)] == pytest.approx([4.0, 3.5, 3.0, 2.5], abs=1e-12)
    assert [V.n_eff(5, d) for d in (1, 2, 3)] == pytest.approx([4.5, 4.0, 3.5], abs=1e-12)
    for y in (0.0, 0.3, 2.0, 7.9, 31.5):
        assert V.ramp_count(y, 0) == math.floor(y)
        assert V.ramp_count(y, 1) >= math.floor(y)
    assert abs(V.ramp_count(3.0, 2) - 3.5) < 1e-12
    xs = [0.01 * i for i in range(1, 2000)]
    for d in (1, 2, 4):
        vals = [V.ramp_count(x, d) for x in xs]
        assert all(b >= a - 1e-15 for a, b in zip(vals, vals[1:]))


def test_eternal_inflation_closed_form():
    lp = V.eternal_inflation_log10_pmax(5e-7, 33.812109985, 100.0)
    assert lp > 50.0
    assert V.eternal_inflation_log10_pmax(5e-7, 33.812109985, 1.0) < 0.0


# ------------------------------------------------------------------------------------------------------------
# full pipeline on synthetic fixtures
# ------------------------------------------------------------------------------------------------------------
def test_full_pipeline_partial(tmp_path, base):
    v = run(tmp_path, base)
    assert v["integrity"]["ok"], v["integrity"]
    assert v["labels"] == {"w1": "PARTIAL", "w2": "OBSTRUCTED", "w3": "OBSTRUCTED", "w4": "PARTIAL"}
    assert v["overall"] == GATE["verdict_labels"]["partial"]
    w1 = v["mechanisms"]["w1"]
    assert 26.0 < w1["decades_decoupled"] < 27.0
    assert w1["post_inflation_rungs_at_T_rh_max"] == ["QCD_chiral_transition", "EW_breaking_SM", "Singlet_portal_S",
                                                      "Axion_PQ_and_Phi1"]
    assert w1["anomaly_today_log10"] < -100.0
    assert v["mechanisms"]["w4"]["traps_fired"] == {"graviton_loop": True, "eternal_inflation": True,
                                                    "retrocausal": False, "non_circularity": True}
    json.dumps(v, allow_nan=False)


def test_verdict_cli_check_roundtrip(tmp_path, base):
    d = write_bundle(tmp_path, base)
    out = tmp_path / "verdict.json"
    assert V.main(["--results-dir", str(d), "--out", str(out)]) == 0
    assert V.main(["--results-dir", str(d), "--out", str(out), "--check"]) == 0
    out.write_text(out.read_text() + " ", encoding="utf-8")
    assert V.main(["--results-dir", str(d), "--out", str(out), "--check"]) == 1


# ------------------------------------------------------------------------------------------------------------
# integrity failures fail closed
# ------------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("edit", [
    lambda L: L.update(host="ricfulopdgx"), lambda L: L.update(host="spark-5da5.local"), lambda L: L.update(host="other"),
    lambda L: L.update(arch="x86_64"), lambda L: L.update(paid_usd=0.01), lambda L: L.update(peak_rss_mb=3000.0),
    lambda L: L.update(threads=8), lambda L: L.update(max_workers=4), lambda L: L.update(max_workers=0),
    lambda L: L.update(summary_complete=False), lambda L: L["file_sha256"].update({"w1_unimodular.json": "0" * 64}),
    lambda L: L.pop("file_sha256"),
])
def test_ledger_violations(tmp_path, base, edit):
    assert run(tmp_path, base, edit)["overall"] == INVALID


def mutate(base, mech, fn):
    res = copy.deepcopy(base)
    fn(res[mech])
    return res


@pytest.mark.parametrize("mech,fn", [
    ("w1", lambda r: r["rungs"][4].update(delta_rho_tree_GeV4=-1e40)),
    ("w1", lambda r: r["rungs"][3].update(ssb=True)),
    ("w1", lambda r: r["rungs"].pop()),
    ("w1", lambda r: r["anomaly"].update(c_SM48=[73, 31])),
    ("w1", lambda r: r["anomaly"].update(flrw_conservation_rel_residual=1e-6)),
    ("w1", lambda r: r["inputs"].update(w48_m3="0" * 64)),
    ("w1", lambda r: r.update(H_inf_GeV=1e13)),
    ("w1", lambda r: r.update(gr_overshoot_MP_log10=100.0)),
    ("w1", lambda r: r["T_rh_grid_GeV"].reverse()),
    ("w1", lambda r: r["wtdiff"].update(n_samples=10)),
    ("w1", lambda r: r["w26"]["points"].pop()),
    ("w1", lambda r: r["w26"]["negative_controls"].pop("negative_chh_wall")),
    ("w1", lambda r: r.update(mechanism="w2")),
    ("w2", lambda r: r["profiles"].pop()),
    ("w2", lambda r: r["profiles"][0].update(n_grid_matched=1)),
    ("w2", lambda r: r["profiles"][0]["rows"].pop()),
    ("w2", lambda r: r["profiles"][0]["rows"][0].update(k_c_GeV=1.0)),
    ("w2", lambda r: r["profiles"][0]["rows"][0].update(T5={"delta_chi2": 1.0, "q0": -1.0})),
    ("w2", lambda r: r["profiles"][0]["rows"].append(w2_row(1e-30, 0.25, 1e-30))),
    ("w2", lambda r: r["profiles"][5]["rows"].append(w2_row(2.0, r["profiles"][5]["gamma"], 1e-46, root=True))),
    ("w2", lambda r: r["controls"].update(g2_massive_photon_rel_err=1e-5)),
    ("w2", lambda r: r["controls"].update(chi2_cpl_ref=20.0)),
    ("w2", lambda r: r["t4"]["UNIV|Q"].update(min_cut_spectral_weight=None)),
    ("w2", lambda r: r["profiles"][0]["rows"][0].update(T3_eta=-1.0)),
    ("w3", lambda r: [x.update(eps_full=3e-8) for x in r["exchange"]
                      if (x["area"], x["shells"], x["delta"], x["product"]) == (2 ** 21, 4, 0, "gf")]),
    ("w3", lambda r: r["exchange"].pop()),
    ("w3", lambda r: r["exchange"][0].update(n_eff=9.0)),
    ("w3", lambda r: r["alpha"][0].update(alpha=r["alpha"][0]["alpha"] + 1e-6)),
    ("w3", lambda r: [x.update(cocycle_rel_residual=1e-3) for x in r["dynamical"] if x["model"] == "BR_DRESS"]),
    ("w3", lambda r: r["dynamical"][0].update(**{"lambda": 1.0})),
    ("w3", lambda r: r["single"][0].update(shells=99)),
    ("w4", lambda r: r["jumps"].pop()),
    ("w4", lambda r: r["jumps"][0].update(delta_V_GeV4=1.0)),
    ("w4", lambda r: r["jumps"][0]["f_by_Nturn"].update({"1.0": 1.5})),
    ("w4", lambda r: r["traps"].update(n_fitted_params_for_rho_Lambda=0)),
    ("w4", lambda r: r["traps"].update(lH_min=-0.01)),
    ("w4", lambda r: r["traps"].update(eternal_inflation_P_zeta_max=0.5)),
    ("w4", lambda r: r["kds"].update(fractional_spacing=1e-3)),
    ("w4", lambda r: r["desi"]["variants"].pop("linear_crunch_field")),
])
def test_results_violations(tmp_path, base, mech, fn):
    v = run(tmp_path, mutate(base, mech, fn))
    assert v["overall"] == INVALID, v.get("labels")


def test_nan_and_missing_files(tmp_path, base):
    d = write_bundle(tmp_path, base)
    path = d / "w2_ckn_regulator.json"
    path.write_text(path.read_text().replace("1e-12", "NaN", 1), encoding="utf-8")
    assert V.evaluate(d)["overall"] == INVALID
    d2 = tmp_path / "sub"
    d2.mkdir()
    write_bundle(d2, base)
    (d2 / "w3_p3d_ramp_dynamical.json").unlink()
    assert V.evaluate(d2)["overall"] == INVALID


# ------------------------------------------------------------------------------------------------------------
# decision branches
# ------------------------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def m1(base):
    return V.w1_metrics(base["w1"], GATE)


def test_w1_branches(m1):
    assert V.w1_label(m1, GATE)["label"] == "PARTIAL"
    good = copy.deepcopy(m1)
    for t in good["per_T"]:
        t["leak_log10"], t["radiative_log10"] = -0.5, -0.5
    assert V.w1_label(good, GATE)["label"] == "BREAKTHROUGH"
    edge = copy.deepcopy(good)
    for t in edge["per_T"]:
        t["leak_log10"] = 0.0
    assert V.w1_label(edge, GATE)["label"] == "BREAKTHROUGH"
    bad_an = copy.deepcopy(good)
    bad_an["anomaly_today_log10"] = 0.1
    assert V.w1_label(bad_an, GATE)["label"] == "PARTIAL"
    low = copy.deepcopy(m1)
    low["per_T"][-1]["leak_log10"] = m1["overshoot"] - 9.999
    assert V.w1_label(low, GATE)["label"] == "OBSTRUCTED"
    ten = copy.deepcopy(m1)
    ten["per_T"][-1]["leak_log10"] = m1["overshoot"] - 10.0
    assert V.w1_label(ten, GATE)["label"] == "PARTIAL"
    for edit in (lambda m: m["wtdiff"].update(max_rel_dev=2e-10), lambda m: m["wtdiff"].update(gr_control=2e-10),
                 lambda m: m["wtdiff"].update(wrong_coefficient=1e-4),
                 lambda m: m["live"][0].update(status_phys="REJECT_COUPLED_SDP"),
                 lambda m: m["live"][1].update(min_single_margin=-1.0),
                 lambda m: m["negative_controls"].update(wrong_sign_g2_minus500="ADMISSIBLE")):
        x = copy.deepcopy(m1)
        edit(x)
        assert V.w1_label(x, GATE)["label"] == "OBSTRUCTED"


@pytest.fixture(scope="module")
def w2_root_case(base):
    def build(t1=0.0, t2=1.0, t3=0.0, t5=None, rho=None, cls="GRAV", kappa=1.0):
        res = copy.deepcopy(base["w2"])
        t5 = {"delta_chi2": 2.0, "q0": -0.5} if t5 is None else t5
        rho = COS["rhoL"] if rho is None else rho
        prof = next(p for p in res["profiles"] if p["class"] == cls and p["shape"] == "Q" and p["argument"] == "omega"
                    and p["gamma"] == 0.25 and p["dof"] == "confined")
        prof["rows"].append(w2_row(kappa, 0.25, rho, root=True, t1=t1, t2=t2, t3=t3, t5=t5))
        return V.w2_label(V.w2_metrics(res, GATE))["label"]
    return build


def test_w2_branches(base, w2_root_case):
    assert V.w2_label(V.w2_metrics(base["w2"], GATE))["label"] == "OBSTRUCTED"
    assert w2_root_case() == "BREAKTHROUGH"
    assert w2_root_case(t5={"delta_chi2": 5.991, "q0": -1e-9}) == "BREAKTHROUGH"
    assert w2_root_case(t5={"delta_chi2": 5.9911, "q0": -0.5}) == "PARTIAL"
    assert w2_root_case(t5={"delta_chi2": 1.0, "q0": 0.0}) == "PARTIAL"
    assert w2_root_case(t3=1e-15) == "BREAKTHROUGH"
    assert w2_root_case(t3=1.0001e-15) == "PARTIAL"
    assert w2_root_case(t1=1e-13) == "BREAKTHROUGH"
    assert w2_root_case(t1=-1.0001e-13) == "PARTIAL"
    assert w2_root_case(t2=1.0099) == "BREAKTHROUGH"
    assert w2_root_case(t2=0.9899) == "PARTIAL"
    assert w2_root_case(rho=-COS["rhoL"]) == "PARTIAL"
    assert w2_root_case(t3=1e-5, t1=1.0) == "OBSTRUCTED"
    assert w2_root_case(kappa=10.0) == "BREAKTHROUGH"
    assert w2_root_case(kappa=10.01) == "OBSTRUCTED"
    assert w2_root_case(kappa=0.0999) == "OBSTRUCTED"
    assert w2_root_case(cls="UNIV") == "PARTIAL"
    assert w2_root_case(cls="UNIV", t3=1.0) == "OBSTRUCTED"


def test_w2_trace_norm_never_counts(base):
    res = copy.deepcopy(base["w2"])
    prof = next(p for p in res["profiles"] if p["class"] == "TRACE_NORM")
    prof["rows"].append(w2_row(0.8, 0.25, COS["rhoL"], root=True, t1=0.0, t2=1.0, t3=0.0,
                               t5={"delta_chi2": 0.0, "q0": -1.0}))
    out = V.w2_label(V.w2_metrics(res, GATE))
    assert out["label"] == "OBSTRUCTED" and out["trace_norm_control_max_pass"] == 5


def test_w2_t4_univ_rules():
    t4 = {"UNIV|GAMMA1": {"continuable": True, "n_neg_weight_poles": 0, "min_cut_spectral_weight": -1e-12,
                          "growth_excess": math.log(10.0), "gate_status": "ADMISSIBLE"}}
    assert V.w2_t4_pass(t4, "UNIV", "GAMMA1", GATE)
    for k, v in (("min_cut_spectral_weight", -1.1e-12), ("growth_excess", 2.31), ("n_neg_weight_poles", 1),
                 ("continuable", False), ("gate_status", "REJECT_SINGLE_CHANNEL")):
        x = copy.deepcopy(t4)
        x["UNIV|GAMMA1"][k] = v
        assert not V.w2_t4_pass(x, "UNIV", "GAMMA1", GATE)
    grav = {"GRAV|HARD": {"continuable": False, "n_neg_weight_poles": 0, "min_cut_spectral_weight": None,
                          "growth_excess": None, "gate_status": "ADMISSIBLE"}}
    assert V.w2_t4_pass(grav, "GRAV", "HARD", GATE)


@pytest.fixture(scope="module")
def m3m(base):
    return V.w3_metrics(base["w3"], GATE)


def set_ramp(m, d, factor_of_ctl, shells=(4, 5), areas=None):
    xr = m["exchange"]
    for (a, n, dd, p) in list(xr):
        if dd == d and n in shells and (areas is None or a in areas):
            nc = math.floor(V.n_eff(n, d) + 1e-9)
            xr[(a, n, dd, p)] = (xr[(a, nc, 0, p)][0] * factor_of_ctl, 1e-15)


def test_w3_branches(m3m):
    out = V.w3_label(m3m, GATE)
    assert out["label"] == "OBSTRUCTED" and not out["exchange_partial"] and not out["alpha_pass"]
    assert out["dynamical"]["BR_MIN"]["slope"] == pytest.approx(-1.0, abs=1e-9)
    assert out["dynamical"]["BR_DRESS"]["slope"] == pytest.approx(-2.0, abs=1e-3)
    ok = copy.deepcopy(m3m)
    set_ramp(ok, 1, 0.05)
    o = V.w3_label(ok, GATE)
    assert o["exchange_pass"] and o["label"] == "PARTIAL"
    guard = copy.deepcopy(m3m)
    set_ramp(guard, 1, 1.0)
    for (a, n, d, p), (e, i) in list(guard["exchange"].items()):
        if d == 1:
            guard["exchange"][(a, n, d, p)] = (min(e, 0.4 * guard["exchange"][(a, n, 0, p)][0], 0.99e-8), i)
    assert V.w3_label(guard, GATE)["label"] == "OBSTRUCTED"
    ir = copy.deepcopy(ok)
    for (a, n, d, p) in list(ir["exchange"]):
        if d == 1:
            ir["exchange"][(a, n, d, p)] = (ir["exchange"][(a, n, d, p)][0], 2e-13)
    assert V.w3_label(ir, GATE)["label"] == "OBSTRUCTED"
    sh = copy.deepcopy(ok)
    sh["single"][(2 ** 10, 2)] = 2e-13
    assert V.w3_label(sh, GATE)["label"] == "OBSTRUCTED"
    part = copy.deepcopy(m3m)
    set_ramp(part, 2, 0.9, shells=(4,), areas=(2 ** 21,))
    assert V.w3_label(part, GATE)["exchange_partial"] and V.w3_label(part, GATE)["label"] == "PARTIAL"
    dyn = copy.deepcopy(m3m)
    for k in GATE["w3"]["dynamical"]["areas_log2"]:
        dyn["dynamical"][("BR_MIN", 2 ** k)]["ir_defect"] = 1e3 * (4 * math.pi / 2 ** k) ** 2
    assert V.w3_label(dyn, GATE)["dyn_pass"] and V.w3_label(dyn, GATE)["label"] == "PARTIAL"
    ghost = copy.deepcopy(dyn)
    ghost["dynamical"][("BR_MIN", 2 ** 9)]["ghosts"] = 1
    assert V.w3_label(ghost, GATE)["label"] == "OBSTRUCTED"
    cob = copy.deepcopy(dyn)
    cob["dynamical"][("BR_MIN", 2 ** 18)]["cocycle"] = 9e-4
    assert V.w3_label(cob, GATE)["label"] == "OBSTRUCTED"
    bt = copy.deepcopy(dyn)
    set_ramp(bt, 1, 0.05)
    for k in GATE["w3"]["alpha_cg"]["areas_log2"]:
        bt["alpha"][("species", 1, 2 ** k)] = 1.01
        bt["alpha"][("bh_min", 1, 2 ** k)] = 1.0 - 0.5 / k
    assert V.w3_label(bt, GATE)["label"] == "BREAKTHROUGH"
    nm = copy.deepcopy(bt)
    nm["alpha"][("bh_min", 1, 2 ** 15)] = 0.5
    assert V.w3_label(nm, GATE)["label"] == "PARTIAL"


@pytest.mark.parametrize("slope,ok", [(-2.2999999, True), (-1.7000001, True), (-2.0, True), (-2.31, False),
                                      (-1.69, False), (-1.0, False)])
def test_w3_slope_window(m3m, slope, ok):
    m = copy.deepcopy(m3m)
    for k in GATE["w3"]["dynamical"]["areas_log2"]:
        m["dynamical"][("BR_STRESS", 2 ** k)]["ir_defect"] = 3.0 * (2.0 ** k) ** slope
    assert V.w3_label(m, GATE)["dynamical"]["BR_STRESS"]["dyn_pass"] is ok


@pytest.fixture(scope="module")
def m4m(base, m1):
    return V.w4_metrics(base["w4"], GATE, m1)


def test_w4_branches(m4m):
    assert V.w4_label(m4m, GATE)["label"] == "PARTIAL"
    clean = copy.deepcopy(m4m)
    clean.update(graviton_loop_log10=-1.0, log10_P_zeta_max=-0.1, n_fitted=0)
    assert V.w4_label(clean, GATE)["label"] == "BREAKTHROUGH"
    for edit in (lambda m: m.update(graviton_loop_log10=0.01), lambda m: m.update(log10_P_zeta_max=0.0),
                 lambda m: m.update(lH_min=0.0), lambda m: m.update(n_fitted=1),
                 lambda m: m["desi"].update(kdS_lattice_LCDM={"delta_chi2": 6.0, "q0": -0.5},
                                            linear_crunch_field={"delta_chi2": 1.0, "q0": 0.0})):
        x = copy.deepcopy(clean)
        edit(x)
        assert V.w4_label(x, GATE)["label"] == "PARTIAL"
    unseq = copy.deepcopy(m4m)
    unseq["seq_log10"][2.0] = 0.001
    assert V.w4_label(unseq, GATE)["label"] == "OBSTRUCTED"


def test_overall_labels():
    vl = GATE["verdict_labels"]
    assert V.overall_label({"w1": "OBSTRUCTED", "w2": "BREAKTHROUGH", "w3": "PARTIAL", "w4": "OBSTRUCTED"}, GATE) == vl["breakthrough"]
    assert V.overall_label({"w1": "OBSTRUCTED", "w2": "OBSTRUCTED", "w3": "PARTIAL", "w4": "OBSTRUCTED"}, GATE) == vl["partial"]
    assert V.overall_label({k: "OBSTRUCTED" for k in V.MECHS}, GATE) == vl["obstructed"]


# ------------------------------------------------------------------------------------------------------------
# hygiene of the lane's committed text
# ------------------------------------------------------------------------------------------------------------
def test_lane_hygiene():
    banned = "".join(chr(c) for c in (111, 114, 120))
    hosts = ["/" + s + "/" for s in ("Users", "home", "private", "tmp")] + ["/var/" + "folders/"]
    suffixes = {".py", ".md", ".json", ".lean", ".tsv", ".txt", ".sh", ".csv", ".svg"}
    for path in LANE.rglob("*"):
        if path.is_file() and path.suffix in suffixes and "__pycache__" not in path.parts:
            text = path.read_text(encoding="utf-8", errors="replace")
            assert banned not in text.lower(), path.name
            for h in hosts:
                assert h not in text, (path.name, h)
