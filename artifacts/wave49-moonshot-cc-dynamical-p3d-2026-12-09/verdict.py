#!/usr/bin/env python3
"""W49-MOONSHOT-CC-DYNAMICAL-P3D frozen reducer (Task-0).

Every mechanism label is recomputed here from raw numbers in the four results files and the frozen
design_gate.json.  The results files carry no pass/fail flags.  Pinned W48 inputs are re-read and their
SHA-256 checked; the Spark ledger is checked for host, architecture, cost, memory, threads, workers,
completion and the SHA-256 of every results file.  Any contract violation fails closed.

Usage:
    python3 verdict.py                 # writes results/verdict.json
    python3 verdict.py --check         # recomputes and compares with the committed results/verdict.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
GATE_PATH = HERE / "design_gate.json"
MECHS = ("w1", "w2", "w3", "w4")


class IntegrityError(Exception):
    """A results file, ledger or pinned input violates the frozen contract."""


FAIL_CLOSED = (IntegrityError, KeyError, TypeError, ValueError, ZeroDivisionError, OverflowError, IndexError,
               AttributeError)


# ---------------------------------------------------------------------------------------------------------
# strict JSON and number helpers
# ---------------------------------------------------------------------------------------------------------
def _no_constant(name):
    raise IntegrityError(f"non-finite JSON constant {name}")


def strict_loads(text: str):
    return json.loads(text, parse_constant=_no_constant)


def strict_load(path) -> object:
    path = Path(path)
    try:
        text = path.read_text(encoding="utf-8")
    except FileNotFoundError as exc:
        raise IntegrityError(f"missing file {path.name}") from exc
    try:
        return strict_loads(text)
    except json.JSONDecodeError as exc:
        raise IntegrityError(f"malformed JSON in {path.name}") from exc


def sha256_file(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def num(x, what: str) -> float:
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        raise IntegrityError(f"{what} is not a number")
    v = float(x)
    if not math.isfinite(v):
        raise IntegrityError(f"{what} is not finite")
    return v


def integer(x, what: str) -> int:
    if isinstance(x, bool) or not isinstance(x, int):
        raise IntegrityError(f"{what} is not an integer")
    return x


def boolean(x, what: str) -> bool:
    if not isinstance(x, bool):
        raise IntegrityError(f"{what} is not a boolean")
    return x


def get(d, key: str, what: str):
    if not isinstance(d, dict) or key not in d:
        raise IntegrityError(f"missing {what}.{key}")
    return d[key]


def as_list(x, what: str) -> list:
    if not isinstance(x, list):
        raise IntegrityError(f"{what} is not a list")
    return x


def rel_close(a: float, b: float, tol: float) -> bool:
    return abs(a - b) <= tol * max(abs(a), abs(b), 1e-300)


def log10_ratio(x: float, ref: float) -> float:
    x = abs(x)
    return -math.inf if x == 0.0 else math.log10(x / ref)


def clean(obj):
    """Map non-finite floats to None so the verdict itself is strict JSON."""
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, dict):
        return {k: clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean(v) for v in obj]
    return obj


def load_gate(path=GATE_PATH) -> dict:
    gate = strict_load(path)
    if not isinstance(gate, dict) or gate.get("schema_version") != 1:
        raise IntegrityError("design gate schema")
    return gate


def load_pinned(gate: dict, key: str, root=REPO):
    spec = gate["pinned_inputs"][key]
    path = Path(root) / spec["path"]
    if not path.is_file():
        raise IntegrityError(f"pinned input {key} missing")
    if sha256_file(path) != spec["sha256"]:
        raise IntegrityError(f"pinned input {key} sha256 mismatch")
    return strict_load(path)


def check_common(res, mech: str, gate: dict) -> None:
    if not isinstance(res, dict):
        raise IntegrityError(f"{mech} results are not an object")
    if get(res, "mechanism", mech) != mech:
        raise IntegrityError(f"{mech} mechanism tag")
    if get(res, "schema_version", mech) != 1:
        raise IntegrityError(f"{mech} schema_version")
    inputs = get(res, "inputs", mech)
    if not isinstance(inputs, dict):
        raise IntegrityError(f"{mech} inputs")
    for key, sha in inputs.items():
        if key in gate["pinned_inputs"] and sha != gate["pinned_inputs"][key]["sha256"]:
            raise IntegrityError(f"{mech} read {key} with a different sha256")


def benchmark(m2: dict) -> dict:
    return m2["architectures"]["C1a_N1_unbroken_Z3lep"]["benchmarks"]["singlet_valley_unitarity_safe"]


def cosmology(gate: dict) -> dict:
    c = gate["constants"]
    h = c["planck2018_h"]
    return {"H0": c["H0_km_s_Mpc"] * c["GeV_per_km_s_Mpc"], "Om": c["planck2018_omega_m"],
            "Or": c["omega_gamma_h2"] * (1.0 + c["neutrino_energy_factor"] * c["N_eff"]) / h ** 2,
            "MP": c["M_P_GeV"], "rhoL": c["rho_Lambda_obs_GeV4"]}


# ---------------------------------------------------------------------------------------------------------
# W1 unimodular / WTDiff
# ---------------------------------------------------------------------------------------------------------
def anomaly_fraction(counts: dict, kind: str) -> Fraction:
    ns, nd, nv = counts["N_s"], counts["N_D"], counts["N_v"]
    if kind == "c":
        return Fraction(ns + 6 * nd + 12 * nv, 120)
    return Fraction(ns + 11 * nd + 62 * nv, 360)


def w1_vev(spec: dict, scale: float, g: dict):
    rule = spec["vev_rule"]
    if rule == "fixed":
        return float(spec["vev_GeV"])
    if rule == "M_S/sqrt(2 lambda_S)":
        return g["M_S_GeV"] / math.sqrt(2.0 * g["lambda_S"])
    if rule == "rung_scale":
        return scale
    if rule == "none":
        return None
    raise IntegrityError(f"unknown vev rule {rule}")


def w1_metrics(res, gate: dict, root=REPO) -> dict:
    check_common(res, "w1", gate)
    g, cos = gate["w1"], cosmology(gate)
    rho_l = cos["rhoL"]
    m3 = load_pinned(gate, "w48_m3", root)[g["architecture_key"]]
    bench = benchmark(load_pinned(gate, "w48_m2", root))
    sr = bench["observables_by_Nstar"]["55"]["slow_roll"]
    h_inf = num(sr["H_inf_GeV"], "pinned H_inf")
    if not rel_close(num(get(res, "H_inf_GeV", "w1"), "w1.H_inf_GeV"), h_inf, 1e-12):
        raise IntegrityError("w1 H_inf differs from the pinned benchmark")
    if not rel_close(num(get(res, "rho_Lambda_obs_GeV4", "w1"), "w1.rho"), rho_l, 1e-12):
        raise IntegrityError("w1 rho_Lambda differs from the gate")
    overshoot = num(m3["totals"]["uv_MP_tuning_digits"], "pinned overshoot")
    if not rel_close(num(get(res, "gr_overshoot_MP_log10", "w1"), "w1.overshoot"), overshoot, 1e-12):
        raise IntegrityError("w1 overshoot differs from the pinned W48 total")
    comps = list(g["leak_components"]) + list(g["decoupled_components"])
    pinned = {r["name"]: r for r in m3["rungs"]}
    rungs, seen = [], set()
    for r in as_list(get(res, "rungs", "w1"), "w1.rungs"):
        name = get(r, "name", "w1.rungs")
        if name in seen or name not in g["ssb_table"] or name not in pinned:
            raise IntegrityError(f"w1 rung {name}")
        seen.add(name)
        spec, pr = g["ssb_table"][name], pinned[name]
        if boolean(get(r, "ssb", name), f"{name}.ssb") != spec["ssb"]:
            raise IntegrityError(f"w1 rung {name} ssb flag differs from the frozen table")
        for comp in comps:
            if not rel_close(num(get(r, comp, name), f"{name}.{comp}"), num(pr[comp], comp), 1e-12):
                raise IntegrityError(f"w1 rung {name} {comp} differs from pinned W48")
        vev = w1_vev(spec, num(pr["scale_GeV"], "scale"), g)
        rv = get(r, "vev_GeV", name)
        if (vev is None) != (rv is None) or (vev is not None and not rel_close(num(rv, "vev"), vev, 1e-12)):
            raise IntegrityError(f"w1 rung {name} vev")
        rungs.append({"name": name, "ssb": spec["ssb"], "vev": vev,
                      "leak": sum(float(pr[k]) for k in g["leak_components"]),
                      "two": float(pr["delta_rho_2loop_GeV4"])})
    if seen != set(g["ssb_table"]):
        raise IntegrityError("w1 rung set incomplete")
    grid = [num(t, "T_rh") for t in as_list(get(res, "T_rh_grid_GeV", "w1"), "w1.T_rh")]
    tg = g["T_rh_grid"]
    if len(grid) != tg["n"] or not rel_close(grid[0], tg["min_GeV"], 1e-9) or any(b <= a for a, b in zip(grid, grid[1:])):
        raise IntegrityError("w1 T_rh grid")
    ratios = [b / a for a, b in zip(grid, grid[1:])]
    if max(ratios) / min(ratios) - 1.0 > 1e-6:
        raise IntegrityError("w1 T_rh grid is not log-spaced")
    hds = h_inf / (2.0 * math.pi)
    per_t = []
    for t in grid:
        post = [r for r in rungs if r["ssb"] and (r["vev"] < hds or r["vev"] < t)]
        per_t.append({"T_rh_GeV": t, "post": [r["name"] for r in post],
                      "leak_log10": log10_ratio(sum(r["leak"] for r in post), rho_l),
                      "radiative_log10": log10_ratio(sum(r["two"] for r in post), rho_l)})
    an = get(res, "anomaly", "w1")
    fr = {}
    for label, key, kind in (("c_SM48", "SM48", "c"), ("a_SM48", "SM48", "a"), ("c_UV", "C1a_N1_UV", "c"),
                             ("a_UV", "C1a_N1_UV", "a")):
        pair = as_list(get(an, label, "w1.anomaly"), label)
        if len(pair) != 2:
            raise IntegrityError(f"w1 {label}")
        val = Fraction(integer(pair[0], label), integer(pair[1], label))
        fr[label] = anomaly_fraction(g["anomaly"][key], kind)
        if val != fr[label]:
            raise IntegrityError(f"w1 {label} differs from the frozen field counts")
    if fr["c_SM48"] != Fraction(*g["anomaly"]["SM48"]["c_expected"]):
        raise IntegrityError("w1 c_W control (73/30) failed")
    if num(get(an, "flrw_conservation_rel_residual", "w1.anomaly"), "flrw") > 1e-8:
        raise IntegrityError("w1 FLRW anomaly conservation control failed")
    a_max = float(max(fr["a_SM48"], fr["a_UV"]))
    e4 = 24.0 * cos["H0"] ** 4 * (1.0 - 1.5 * cos["Om"] - 2.0 * cos["Or"])
    t_today = a_max / (16.0 * math.pi ** 2) * e4
    t_mod = num(get(an, "T_anom_today_GeV4", "w1.anomaly"), "T_today")
    wt = get(res, "wtdiff", "w1")
    if integer(get(wt, "n_samples", "w1.wtdiff"), "n_samples") != g["wtdiff"]["n_samples"]:
        raise IntegrityError("w1 WTDiff sample count")
    w26 = get(res, "w26", "w1")
    pts = as_list(get(w26, "points", "w1.w26"), "points")
    want = sorted(num(bench[k]["M_eff_GeV"], k) for k in ("w261r2_live_at_min_Luni_MU", "w261r2_live_at_min_Luni_SMG"))
    have = sorted(num(get(p, "M_eff_GeV", "point"), "M_eff") for p in pts)
    if len(have) != 2 or not all(rel_close(a, b, 1e-12) for a, b in zip(have, want)):
        raise IntegrityError("w1 live W26-1R2 points differ from the W48 benchmark points")
    live = []
    for p in pts:
        bl = get(p, "baselines", "point")
        if not isinstance(bl, dict) or not bl:
            raise IntegrityError("w1 live baselines")
        for name, rec in bl.items():
            live.append({"M_eff_GeV": p["M_eff_GeV"], "baseline": name,
                         "status_dimless": get(rec, "status_dimless", name), "status_phys": get(rec, "status_phys", name),
                         "min_single_margin": num(get(rec, "min_single_margin", name), "margin"),
                         "min_coupled_margin": num(get(rec, "min_coupled_margin", name), "margin")})
    nc = get(w26, "negative_controls", "w1.w26")
    expected = g["w26_live"]["negative_controls_expected"]
    if not isinstance(nc, dict) or set(nc) != set(expected):
        raise IntegrityError("w1 negative-control set")
    return {"overshoot": overshoot, "H_inf_GeV": h_inf, "per_T": per_t,
            "anomaly_today_log10": log10_ratio(t_today, 4.0 * rho_l), "anomaly_today_module_GeV4": t_mod,
            "anomaly_today_reducer_GeV4": -t_today, "a_max": a_max,
            "wtdiff": {"max_rel_dev": num(get(wt, "max_rel_dev_wtdiff_vs_gr", "w1.wtdiff"), "dev"),
                       "gr_control": num(get(wt, "gr_control_max_rel_dev", "w1.wtdiff"), "gr"),
                       "wrong_coefficient": num(get(wt, "wrong_coefficient_min_rel_dev", "w1.wtdiff"), "wrong")},
            "live": live, "negative_controls": dict(nc)}


def w1_label(m: dict, gate: dict) -> dict:
    g, th = gate["w1"], gate["w1"]["thresholds"]
    wt = m["wtdiff"]
    wtdiff_ok = (wt["max_rel_dev"] <= g["wtdiff"]["max_rel_dev_pass"] and wt["gr_control"] <= g["wtdiff"]["max_rel_dev_pass"]
                 and wt["wrong_coefficient"] >= g["wtdiff"]["wrong_coefficient_min_rel_dev"])
    live_ok = bool(m["live"]) and all(r["status_dimless"] == "ADMISSIBLE" and r["status_phys"] == "ADMISSIBLE"
                                      and r["min_single_margin"] > 0 and r["min_coupled_margin"] > 0 for r in m["live"])
    exp = g["w26_live"]["negative_controls_expected"]
    nc_ok = all(m["negative_controls"].get(k) in v for k, v in exp.items())
    w26_ok = live_ok and nc_ok
    bt_t = [t for t in m["per_T"] if t["leak_log10"] <= th["breakthrough_leak_log10_max"]
            and t["radiative_log10"] <= th["breakthrough_radiative_log10_max"]]
    breakthrough = (bool(bt_t) and m["anomaly_today_log10"] <= th["breakthrough_anomaly_today_log10_max"]
                    and wtdiff_ok and w26_ok)
    last = m["per_T"][-1]
    decades = m["overshoot"] - last["leak_log10"]
    partial = (not breakthrough) and decades >= th["partial_decades_decoupled_min"] and wtdiff_ok and w26_ok
    label = "BREAKTHROUGH" if breakthrough else ("PARTIAL" if partial else "OBSTRUCTED")
    return {"label": label, "wtdiff_ok": wtdiff_ok, "w26_live_ok": live_ok, "w26_controls_ok": nc_ok,
            "min_leak_log10": min(t["leak_log10"] for t in m["per_T"]), "leak_log10_at_T_rh_max": last["leak_log10"],
            "radiative_log10_at_T_rh_max": last["radiative_log10"], "decades_decoupled": decades,
            "anomaly_today_log10": m["anomaly_today_log10"], "post_inflation_rungs_at_T_rh_max": last["post"],
            "gr_overshoot_MP_log10": m["overshoot"]}


# ---------------------------------------------------------------------------------------------------------
# W2 CKN / Type II_1 regulator
# ---------------------------------------------------------------------------------------------------------
def kappa_log_grid(g: dict) -> list:
    kg = g["kappa_grid"]
    step = (kg["log10_max"] - kg["log10_min"]) / (kg["n"] - 1)
    return [kg["log10_min"] + i * step for i in range(kg["n"])]


def grid_index(x: float, g: dict):
    kg = g["kappa_grid"]
    step = (kg["log10_max"] - kg["log10_min"]) / (kg["n"] - 1)
    idx = round((x - kg["log10_min"]) / step)
    if 0 <= idx < kg["n"] and abs(x - (kg["log10_min"] + idx * step)) <= 1e-9:
        return idx
    return None


def natural_indices(g: dict) -> set:
    lo, hi = g["naturalness_kappa_range"]
    return {i for i, x in enumerate(kappa_log_grid(g)) if math.log10(lo) - 1e-12 <= x <= math.log10(hi) + 1e-12}


def w2_t4_pass(t4: dict, cls: str, shape: str, gate: dict) -> bool:
    spec = gate["w2"]["tests"]["T4_w26"]
    rec = get(t4, f"{cls}|{shape}", "w2.t4")
    gate_ok = get(rec, "gate_status", f"t4 {cls}|{shape}") == "ADMISSIBLE"
    if cls != "UNIV":
        return gate_ok
    if not boolean(get(rec, "continuable", "t4"), "continuable"):
        return False
    poles = integer(get(rec, "n_neg_weight_poles", "t4"), "poles")
    msw, gex = get(rec, "min_cut_spectral_weight", "t4"), get(rec, "growth_excess", "t4")
    if msw is None or gex is None:
        raise IntegrityError(f"w2 t4 {shape}: continuable shape without spectral numbers")
    return (gate_ok and poles == 0 and num(msw, "msw") >= spec["spectral_weight_min"]
            and num(gex, "growth") <= spec["growth_excess_max"])


def w2_metrics(res, gate: dict) -> dict:
    check_common(res, "w2", gate)
    g, cos = gate["w2"], cosmology(gate)
    rho_l, tests = cos["rhoL"], gate["w2"]["tests"]
    p_h = 8.0 * math.pi ** 2 * cos["MP"] ** 2 / cos["H0"] ** 2
    t4 = get(res, "t4", "w2")
    gammas = list(g["gamma_grid"])
    required = {(c, s, a, i, d) for c in ("UNIV", "GRAV") for s in g["shapes"] for a in g["arguments"]
                for i in range(len(gammas)) for d in g["dof_variants"]}
    required.add(("TRACE_NORM", "Q", "k", 0, "free"))
    nat = natural_indices(g)
    seen, rows_out = set(), []
    for prof in as_list(get(res, "profiles", "w2"), "w2.profiles"):
        cls, shape, arg, dof = (get(prof, k, "profile") for k in ("class", "shape", "argument", "dof"))
        gam = num(get(prof, "gamma", "profile"), "gamma")
        gi = next((i for i, x in enumerate(gammas) if rel_close(gam, x, 1e-12)), None)
        key = (cls, shape, arg, gi, dof)
        if key not in required or key in seen:
            raise IntegrityError(f"w2 profile {key}")
        seen.add(key)
        n_match = integer(get(prof, "n_grid_matched", "profile"), "n_grid_matched")
        if num(get(prof, "min_abs_log10_rho_ratio", "profile"), "min_abs") < 0:
            raise IntegrityError("w2 min_abs_log10_rho_ratio")
        t4_ok = w2_t4_pass(t4, cls, shape, gate)
        nat_seen, matched_count = set(), 0
        for row in as_list(get(prof, "rows", "profile"), "rows"):
            kappa = num(get(row, "kappa", "row"), "kappa")
            if kappa <= 0:
                raise IntegrityError("w2 kappa")
            root = boolean(get(row, "root", "row"), "root")
            kc = num(get(row, "k_c_GeV", "row"), "k_c")
            if not rel_close(kc, kappa * p_h ** gam * cos["H0"], 1e-9):
                raise IntegrityError("w2 k_c differs from the frozen scale rule")
            rho = num(get(row, "rho_GeV4", "row"), "rho")
            lr = log10_ratio(rho, rho_l)
            lo, hi = g["naturalness_kappa_range"]
            natural = lo * (1 - 1e-12) <= kappa <= hi * (1 + 1e-12)
            matched = abs(lr) <= g["rho_match_max_dex"]
            t5 = get(row, "T5", "row")
            if root:
                if not abs(lr) <= 1e-6:
                    raise IntegrityError("w2 root row is not a root of |rho| = rho_L")
            else:
                idx = grid_index(math.log10(kappa), g)
                if idx is None or not (natural or matched) or t5 is not None:
                    raise IntegrityError("w2 grid row outside the rows rule")
                if natural:
                    nat_seen.add(idx)
                if matched:
                    matched_count += 1
            t1 = num(get(row, "T1_delta_a_e", "row"), "T1")
            t2 = num(get(row, "T2_casimir_ratio", "row"), "T2")
            t3 = num(get(row, "T3_eta", "row"), "T3")
            if t3 < 0:
                raise IntegrityError("w2 negative eta")
            p5 = False
            if t5 is not None:
                p5 = (num(get(t5, "delta_chi2", "T5"), "dchi2") <= gate["desi_planck_likelihood"]["delta_chi2_pass_max"]
                      and num(get(t5, "q0", "T5"), "q0") < 0)
            passes = {"T1": abs(t1) <= tests["T1_g2"]["abs_max"], "T2": abs(t2 - 1.0) <= tests["T2_casimir"]["rel_dev_max"],
                      "T3": t3 <= tests["T3_microscope"]["eta_max"], "T4": t4_ok, "T5": p5}
            rows_out.append({"class": cls, "shape": shape, "argument": arg, "gamma": gam, "dof": dof, "kappa": kappa,
                             "root": root, "natural": natural, "matched": matched, "rho_positive": rho > 0,
                             "log10_rho_ratio": lr, "passes": passes, "n_pass": sum(passes.values())})
        if matched_count != n_match:
            raise IntegrityError(f"w2 profile {key}: matched grid rows {matched_count} != n_grid_matched {n_match}")
        if nat_seen != nat:
            raise IntegrityError(f"w2 profile {key}: natural grid rows incomplete")
    if seen != required:
        raise IntegrityError("w2 profile set incomplete")
    ctl = get(res, "controls", "w2")
    if num(get(ctl, "g2_massive_photon_rel_err", "w2.controls"), "g2 ctl") > 1e-8:
        raise IntegrityError("w2 g-2 kernel control failed")
    if num(get(ctl, "casimir_w1_rel_err", "w2.controls"), "casimir ctl") > 1e-6:
        raise IntegrityError("w2 Casimir control failed")
    if num(get(ctl, "chi2_cpl_ref", "w2.controls"), "cpl") > num(get(ctl, "chi2_lcdm", "w2.controls"), "lcdm") + 1e-9:
        raise IntegrityError("w2 CPL reference worse than LCDM")
    return {"rows": rows_out, "n_profiles": len(seen)}


def w2_label(m: dict) -> dict:
    dyn = [r for r in m["rows"] if r["class"] in ("UNIV", "GRAV")]
    good = [r for r in dyn if r["natural"] and r["matched"]]
    bt = [r for r in good if r["rho_positive"] and r["n_pass"] == 5]
    part = [r for r in good if r["n_pass"] >= 4]
    label = "BREAKTHROUGH" if bt else ("PARTIAL" if part else "OBSTRUCTED")
    best = sorted(good, key=lambda r: (-r["n_pass"], abs(r["log10_rho_ratio"])))[:12]
    tn = [r for r in m["rows"] if r["class"] == "TRACE_NORM" and r["natural"] and r["matched"]]
    return {"label": label, "n_profiles": m["n_profiles"], "n_rows": len(m["rows"]),
            "n_dynamical_natural_matched_rows": len(good), "n_breakthrough_rows": len(bt), "n_partial_rows": len(part),
            "max_pass_natural_matched": max((r["n_pass"] for r in good), default=0),
            "best_natural_matched_rows": best,
            "trace_norm_control_max_pass": max((r["n_pass"] for r in tn), default=0)}


# ---------------------------------------------------------------------------------------------------------
# W3 ramped Principal3D and dynamical back-reaction
# ---------------------------------------------------------------------------------------------------------
def psi(t: float) -> float:
    if t <= 0.0:
        return 0.0
    if t >= 1.0:
        return 1.0
    a, b = math.exp(-1.0 / t), math.exp(-1.0 / (1.0 - t))
    return a / (a + b)


def chi(x: float, n: int, delta: int) -> float:
    if delta == 0:
        return 1.0 if x <= n else 0.0
    if x <= n - delta:
        return 1.0
    if x >= n:
        return 0.0
    return psi((n - x) / delta)


def n_eff(n: int, delta: int) -> float:
    return sum(chi(s - 0.5, n, delta) for s in range(1, n + 1))


def ramp_count(y: float, d: int) -> float:
    """R_D(y) = sum_{i>=1} psi((y - i)/D + 1); R_0 = floor."""
    if d == 0:
        return float(math.floor(y))
    base = math.floor(y)
    total = float(max(base, 0))
    i = max(base + 1, 1)
    while i < y + d:
        total += psi((y - i) / d + 1.0)
        i += 1
    return total


def entropy_cg(area: int, cell: float, d: int) -> tuple:
    y = math.sqrt(area / cell)
    n = 2.0 * ramp_count((ramp_count(y, d) + 1.0) ** 2 / 2.0, d)
    k = n / 2.0
    ln_cat = math.lgamma(2.0 * k + 1.0) - 2.0 * math.lgamma(k + 1.0) - math.log(k + 1.0)
    dim = (int(area).bit_length() - 1 + 1) ** 2 - 4
    return n, 2.0 * ln_cat + (48.0 * n - 1.0) * math.log(2.0) + 2.0 * math.log(dim)


def alpha_cg(area: int, cell: float, d: int) -> float:
    return math.log2(entropy_cg(area, cell, d)[1] / entropy_cg(area // 2, cell, d)[1])


def cell_areas(gate: dict, root=REPO) -> dict:
    horizon = load_pinned(gate, "w48_horizon", root)
    return {"species": num(horizon["cell_area"], "cell_area"), "bh_min": 4.0 * (48 + 2) * math.log(2.0), "planck": 1.0}


def ols_slope(xs: list, ys: list) -> float:
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    sxx = sum((x - mx) ** 2 for x in xs)
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx


def w3_metrics(res, gate: dict, root=REPO) -> dict:
    check_common(res, "w3", gate)
    g = gate["w3"]
    ramp, ex = g["ramp"], g["exchange"]
    areas = [2 ** k for k in g["areas_log2"]]
    configs = [(n, 0) for n in ramp["hard_shells"]] + [(n, d) for n in ramp["ramp_shells"] for d in ramp["deltas"]]
    xrows = {}
    for r in as_list(get(res, "exchange", "w3"), "w3.exchange"):
        key = (integer(get(r, "area", "x"), "area"), integer(get(r, "shells", "x"), "shells"),
               integer(get(r, "delta", "x"), "delta"), get(r, "product", "x"))
        if key in xrows:
            raise IntegrityError(f"w3 duplicate exchange row {key}")
        if integer(get(r, "p", "x"), "p") != key[0] // 4 + 2:
            raise IntegrityError("w3 exchange p")
        if abs(num(get(r, "n_eff", "x"), "n_eff") - n_eff(key[1], key[2])) > 1e-9:
            raise IntegrityError("w3 exchange n_eff differs from the frozen ramp")
        eps, eir = num(get(r, "eps_full", "x"), "eps"), num(get(r, "eps_ir", "x"), "eps_ir")
        if eps < 0 or eir < 0:
            raise IntegrityError("w3 negative defect")
        xrows[key] = (eps, eir)
    want = {(a, n, d, p) for a in areas for n, d in configs for p in ("gf", "gg")}
    if set(xrows) != want:
        raise IntegrityError("w3 exchange row set incomplete")
    ctl = g["controls_integrity"]
    c48 = xrows[(2 ** 21, 4, 0, "gf")][0]
    if not rel_close(c48, ctl["w48_exchange_gf_hard_4shell_2p21"]["value"], ctl["w48_exchange_gf_hard_4shell_2p21"]["rel_tol"]):
        raise IntegrityError("w3 hard-edge exchange control does not reproduce W48")
    srows = {}
    for r in as_list(get(res, "single", "w3"), "w3.single"):
        key = (integer(get(r, "area", "s"), "area"), integer(get(r, "delta", "s"), "delta"))
        if integer(get(r, "shells", "s"), "shells") != key[0].bit_length() - 1 - 2 or key in srows:
            raise IntegrityError("w3 single row shells")
        srows[key] = num(get(r, "ir_hermiticity", "s"), "herm")
    if set(srows) != {(a, d) for a in areas for d in [0] + list(ramp["deltas"])}:
        raise IntegrityError("w3 single row set incomplete")
    ac = g["alpha_cg"]
    cells = cell_areas(gate, root)
    arows = {}
    for r in as_list(get(res, "alpha", "w3"), "w3.alpha"):
        cell = get(r, "cell", "a")
        key = (cell, integer(get(r, "delta_cell", "a"), "dc"), integer(get(r, "area", "a"), "area"))
        if cell not in cells or key in arows or not rel_close(num(get(r, "cell_area", "a"), "cell_area"), cells[cell], 1e-12):
            raise IntegrityError(f"w3 alpha row {key}")
        mine = alpha_cg(key[2], cells[cell], key[1])
        if abs(num(get(r, "alpha", "a"), "alpha") - mine) > 1e-9:
            raise IntegrityError(f"w3 alpha {key} differs from the frozen formula")
        arows[key] = mine
    if set(arows) != {(c, d, 2 ** k) for c in ac["cells"] for d in ac["delta_cells"] for k in ac["areas_log2"]}:
        raise IntegrityError("w3 alpha row set incomplete")
    a48 = arows[("species", 0, 2 ** 21)]
    if abs(a48 - ctl["w48_alpha_species_hard_2p21"]["value"]) > ctl["w48_alpha_species_hard_2p21"]["abs_tol"]:
        raise IntegrityError("w3 alpha control does not reproduce W48")
    dy = g["dynamical"]
    drows = {}
    for r in as_list(get(res, "dynamical", "w3"), "w3.dynamical"):
        key = (get(r, "model", "d"), integer(get(r, "area", "d"), "area"))
        if key[0] not in dy["models"] or key in drows:
            raise IntegrityError(f"w3 dynamical row {key}")
        if not rel_close(num(get(r, "lambda", "d"), "lambda"), 4.0 * math.pi / key[1], 1e-12):
            raise IntegrityError("w3 lambda differs from the frozen strength")
        if integer(get(r, "n_shells", "d"), "n_shells") != min(key[1].bit_length() - 1 - 2, 6):
            raise IntegrityError("w3 dynamical shells")
        ghosts = integer(get(r, "ghosts", "d"), "ghosts")
        if ghosts < 0:
            raise IntegrityError("w3 ghost count")
        drows[key] = {"ir_defect": num(get(r, "ir_defect", "d"), "ir"), "herm": num(get(r, "ir_hermiticity", "d"), "herm"),
                      "ghosts": ghosts, "cocycle": num(get(r, "cocycle_rel_residual", "d"), "cocycle")}
    if set(drows) != {(m, 2 ** k) for m in dy["models"] for k in dy["areas_log2"]}:
        raise IntegrityError("w3 dynamical row set incomplete")
    if max(drows[("BR_DRESS", 2 ** k)]["cocycle"] for k in dy["areas_log2"]) > ctl["dress_control_max_cocycle_rel_residual"]:
        raise IntegrityError("w3 coboundary control (BR_DRESS) failed")
    return {"exchange": xrows, "single": srows, "alpha": arows, "dynamical": drows}


def w3_label(m: dict, gate: dict) -> dict:
    g = gate["w3"]
    ramp, ex, ac, dy = g["ramp"], g["exchange"], g["alpha_cg"], g["dynamical"]
    xr = m["exchange"]

    def guard(area, n, d, prod):
        nc = math.floor(n_eff(n, d) + 1e-9)
        hard = xr.get((area, nc, 0, prod))
        return hard is not None and xr[(area, n, d, prod)][0] < hard[0]

    pass_by_delta, partial_by_delta = {}, {}
    for d in ramp["deltas"]:
        pass_by_delta[d] = all(xr[(2 ** a, n, d, p)][0] < ex["pass_max"] and xr[(2 ** a, n, d, p)][1] <= ex["ir_max"]
                               and guard(2 ** a, n, d, p)
                               for n in ex["pass_shells"] for a in ex["pass_areas_log2"] for p in ("gf", "gg"))
        a, n = 2 ** ex["partial_area_log2"], ex["partial_shells"]
        ramp_max = max(xr[(a, n, d, p)][0] for p in ("gf", "gg"))
        hard_max = max(xr[(a, n, 0, p)][0] for p in ("gf", "gg"))
        partial_by_delta[d] = (ramp_max <= hard_max / ex["partial_improvement_factor_min"]
                               and all(xr[(a, n, d, p)][1] <= ex["ir_max"] and guard(a, n, d, p) for p in ("gf", "gg")))
    exchange_pass = any(pass_by_delta.values())
    exchange_partial = any(partial_by_delta.values())
    single_max = max(v for (a, d), v in m["single"].items() if d >= 1)
    single_ok = single_max <= g["single_particle"]["ir_hermiticity_max"]
    alpha_by_delta = {}
    for d in [x for x in ac["delta_cells"] if x >= 1]:
        band = all(abs(m["alpha"][("species", d, 2 ** k)] - 1.0) <= ac["band_max_gap"] for k in ac["band_areas_log2"])
        gaps = [abs(m["alpha"][(ac["monotone_cell"], d, 2 ** k)] - 1.0) for k in ac["monotone_areas_log2"]]
        mono = all(b <= a + 1e-12 for a, b in zip(gaps, gaps[1:]))
        alpha_by_delta[d] = {"band": band, "monotone": mono,
                             "species_gap_2p20": abs(m["alpha"][("species", d, 2 ** 20)] - 1.0),
                             "species_gap_2p21": abs(m["alpha"][("species", d, 2 ** 21)] - 1.0)}
    alpha_pass = any(v["band"] and v["monotone"] for v in alpha_by_delta.values())
    dyn = {}
    for model in dy["models"]:
        rows = [m["dynamical"][(model, 2 ** k)] for k in dy["areas_log2"]]
        fit = [m["dynamical"][(model, 2 ** k)] for k in dy["slope_fit_areas_log2"]]
        slope = None
        if all(r["ir_defect"] > 0 for r in fit):
            slope = ols_slope([math.log(2 ** k) for k in dy["slope_fit_areas_log2"]], [math.log(r["ir_defect"]) for r in fit])
        noncob = all(r["cocycle"] >= dy["noncoboundary_min_rel_residual"] for r in rows)
        herm = max(r["herm"] for r in rows)
        ghosts = sum(r["ghosts"] for r in rows)
        lo, hi = dy["slope_window"]
        ok = (model != "BR_DRESS" and noncob and slope is not None and lo <= slope <= hi
              and herm <= dy["ir_hermiticity_max"] and ghosts <= dy["ghost_max"])
        dyn[model] = {"slope": slope, "noncoboundary": noncob, "max_ir_hermiticity": herm, "ghosts": ghosts,
                      "min_cocycle_rel_residual": min(r["cocycle"] for r in rows), "dyn_pass": ok}
    dyn_pass = any(v["dyn_pass"] for v in dyn.values())
    breakthrough = exchange_pass and single_ok and alpha_pass and dyn_pass
    partial = (not breakthrough) and (((exchange_pass or exchange_partial) and single_ok) or dyn_pass)
    label = "BREAKTHROUGH" if breakthrough else ("PARTIAL" if partial else "OBSTRUCTED")
    a21 = 2 ** 21
    return {"label": label, "exchange_pass": exchange_pass, "exchange_partial": exchange_partial,
            "exchange_pass_by_delta": {str(k): v for k, v in pass_by_delta.items()},
            "exchange_partial_by_delta": {str(k): v for k, v in partial_by_delta.items()},
            "eps_2p21_4shell": {f"{d}|{p}": xr[(a21, 4, d, p)][0] for d in [0] + list(ramp["deltas"]) for p in ("gf", "gg")},
            "single_ok": single_ok, "single_max_ir_hermiticity": single_max,
            "alpha_pass": alpha_pass, "alpha_by_delta": {str(k): v for k, v in alpha_by_delta.items()},
            "dyn_pass": dyn_pass, "dynamical": dyn}


# ---------------------------------------------------------------------------------------------------------
# W4 sequestering + k_dS
# ---------------------------------------------------------------------------------------------------------
def eternal_inflation_log10_pmax(lam: float, xi: float, chi_max_over_mp: float) -> float:
    ln_u = -2.0 * chi_max_over_mp / math.sqrt(6.0)
    u = math.exp(ln_u)
    ln_p = math.log(lam) + 4.0 * math.log1p(-u) - math.log(128.0 * math.pi ** 2 * xi ** 2) - 2.0 * ln_u
    return ln_p / math.log(10.0)


def w4_metrics(res, gate: dict, w1m: dict, root=REPO) -> dict:
    check_common(res, "w4", gate)
    g, cos = gate["w4"], cosmology(gate)
    rho_l = cos["rhoL"]
    m3 = load_pinned(gate, "w48_m3", root)[gate["w1"]["architecture_key"]]
    pinned = {r["name"]: r for r in m3["rungs"]}
    post = set(w1m["per_T"][-1]["post"])
    grid = [float(x) for x in g["N_turn_grid"]]
    jumps, names = [], set()
    for j in as_list(get(res, "jumps", "w4"), "w4.jumps"):
        name = get(j, "name", "jump")
        if name not in post or name in names:
            raise IntegrityError(f"w4 jump {name} is not a W1 post-inflation rung")
        names.add(name)
        dv = sum(float(pinned[name][k]) for k in gate["w1"]["leak_components"])
        if not rel_close(num(get(j, "delta_V_GeV4", name), "dV"), dv, 1e-12):
            raise IntegrityError(f"w4 jump {name} Delta V differs from pinned W48")
        fmap = get(j, "f_by_Nturn", name)
        if not isinstance(fmap, dict):
            raise IntegrityError("w4 f map")
        fv = {float(k): num(v, "f") for k, v in fmap.items()}
        if sorted(fv) != sorted(grid) or any(not 0.0 <= v <= 1.0 for v in fv.values()):
            raise IntegrityError(f"w4 jump {name} 4-volume fractions")
        jumps.append({"name": name, "dV": dv, "f": fv})
    if names != post:
        raise IntegrityError("w4 jump set differs from the W1 post-inflation set")
    seq = {n: log10_ratio(sum(abs(j["dV"]) * j["f"][n] for j in jumps), rho_l) for n in grid}
    bench = benchmark(load_pinned(gate, "w48_m2", root))
    lam_sp = num(bench["species_ceiling_100p5_GeV"], "Lambda_sp")
    rho_grav = 2.0 * lam_sp ** 4 / (64.0 * math.pi ** 2)
    tr = get(res, "traps", "w4")
    if not rel_close(num(get(tr, "Lambda_sp_GeV", "w4.traps"), "Lsp"), lam_sp, 1e-12):
        raise IntegrityError("w4 species ceiling differs from pinned W48")
    if not rel_close(num(get(tr, "graviton_loop_rho_GeV4", "w4.traps"), "rho_grav"), rho_grav, 1e-9):
        raise IntegrityError("w4 graviton-loop rho differs from the frozen rule")
    lp = eternal_inflation_log10_pmax(num(bench["lambda_S_init"], "lS"), num(bench["xi_S"], "xi"), 100.0)
    if abs(math.log10(num(get(tr, "eternal_inflation_P_zeta_max", "w4.traps"), "Pz")) - lp) > 1e-6:
        raise IntegrityError("w4 P_zeta max differs from the frozen plateau")
    lh = num(bench["lH_min_top_p2sigma"], "lH")
    if not rel_close(num(get(tr, "lH_min", "w4.traps"), "lH"), lh, 1e-12):
        raise IntegrityError("w4 lH_min differs from pinned W48")
    mt = get(res, "matter_trace_residual_by_Nturn", "w4")
    if not isinstance(mt, dict) or sorted(float(k) for k in mt) != sorted(grid):
        raise IntegrityError("w4 matter-trace residual grid")
    mtl = {float(k): log10_ratio(num(v, "mt"), rho_l) for k, v in mt.items()}
    n_fit = 0 if all(abs(v) <= 1.0 for v in mtl.values()) else 1
    if integer(get(tr, "n_fitted_params_for_rho_Lambda", "w4.traps"), "n_fit") != n_fit:
        raise IntegrityError("w4 fitted-parameter count differs from the recomputation")
    kd = get(res, "kds", "w4")
    k_ds = gate["constants"]["k_dS_bridgeA"]
    if not rel_close(num(get(kd, "k_dS", "w4.kds"), "kds"), k_ds, 1e-12):
        raise IntegrityError("w4 k_dS differs from Bridge A")
    if not rel_close(num(get(kd, "fractional_spacing", "w4.kds"), "sp"), 1.0 / k_ds, 1e-9):
        raise IntegrityError("w4 k_dS spacing")
    desi = get(res, "desi", "w4")
    var = get(desi, "variants", "w4.desi")
    if not isinstance(var, dict) or set(var) != set(g["desi_variants"]):
        raise IntegrityError("w4 DESI variant set")
    dv = {k: {"delta_chi2": num(get(v, "delta_chi2", k), "dchi"), "q0": num(get(v, "q0", k), "q0")} for k, v in var.items()}
    num(get(desi, "chi2_cpl_ref", "w4.desi"), "cpl")
    return {"seq_log10": seq, "graviton_loop_log10": log10_ratio(rho_grav, rho_l), "log10_P_zeta_max": lp, "lH_min": lh,
            "matter_trace_log10": mtl, "n_fitted": n_fit,
            "kds_max_abs_1_plus_w": num(get(kd, "max_abs_1_plus_w", "w4.kds"), "w"), "desi": dv}


def w4_label(m: dict, gate: dict) -> dict:
    g = gate["w4"]
    sequestered = all(v <= 0.0 for v in m["seq_log10"].values())
    traps = {"graviton_loop": m["graviton_loop_log10"] > 0.0, "eternal_inflation": m["log10_P_zeta_max"] >= 0.0,
             "retrocausal": m["lH_min"] <= 0.0, "non_circularity": m["n_fitted"] >= 1}
    ok = [v for v in m["desi"].values() if v["q0"] < 0]
    best = min((v["delta_chi2"] for v in ok), default=None)
    desi_pass = best is not None and best <= gate["desi_planck_likelihood"]["delta_chi2_pass_max"]
    breakthrough = sequestered and not any(traps.values()) and desi_pass
    label = "BREAKTHROUGH" if breakthrough else ("PARTIAL" if sequestered else "OBSTRUCTED")
    return {"label": label, "sequestered": sequestered, "max_seq_log10": max(m["seq_log10"].values()),
            "seq_log10_by_Nturn": {str(k): v for k, v in m["seq_log10"].items()}, "traps_fired": traps,
            "graviton_loop_log10": m["graviton_loop_log10"], "log10_P_zeta_max": m["log10_P_zeta_max"],
            "desi_pass": desi_pass, "best_desi_delta_chi2_accelerating": best,
            "kds_observable": m["kds_max_abs_1_plus_w"] >= g["kds"]["observable_min_abs_1_plus_w"],
            "kds_max_abs_1_plus_w": m["kds_max_abs_1_plus_w"],
            "matter_trace_log10_by_Nturn": {str(k): v for k, v in m["matter_trace_log10"].items()}}


# ---------------------------------------------------------------------------------------------------------
# ledger, overall label, driver
# ---------------------------------------------------------------------------------------------------------
def check_ledger(ledger, paths: dict, gate: dict) -> dict:
    req = gate["integrity"]["required_ledger"]
    host = get(ledger, "host", "ledger")
    if host in gate["integrity"]["forbidden_hosts"] or host != req["host"]:
        raise IntegrityError("ledger host")
    if get(ledger, "arch", "ledger") != req["arch"]:
        raise IntegrityError("ledger arch")
    if num(get(ledger, "paid_usd", "ledger"), "paid") != req["paid_usd"]:
        raise IntegrityError("ledger paid")
    if not num(get(ledger, "peak_rss_mb", "ledger"), "rss") < req["peak_rss_mb_max"]:
        raise IntegrityError("ledger peak RSS")
    if integer(get(ledger, "threads", "ledger"), "threads") != req["threads"]:
        raise IntegrityError("ledger threads")
    workers = integer(get(ledger, "max_workers", "ledger"), "workers")
    if not 1 <= workers <= req["max_workers"]:
        raise IntegrityError("ledger workers")
    if boolean(get(ledger, "summary_complete", "ledger"), "summary") is not True:
        raise IntegrityError("ledger summary incomplete")
    hashes = get(ledger, "file_sha256", "ledger")
    for mech, path in paths.items():
        if get(hashes, Path(path).name, "ledger.file_sha256") != sha256_file(path):
            raise IntegrityError(f"ledger sha256 mismatch for {mech}")
    return {"host": host, "arch": ledger["arch"], "peak_rss_mb": ledger["peak_rss_mb"], "max_workers": workers}


def overall_label(labels: dict, gate: dict) -> str:
    vl = gate["verdict_labels"]
    if any(v == "BREAKTHROUGH" for v in labels.values()):
        return vl["breakthrough"]
    if any(v == "PARTIAL" for v in labels.values()):
        return vl["partial"]
    return vl["obstructed"]


def evaluate(results_dir=HERE / "results", ledger_path=None, root=REPO, gate_path=GATE_PATH) -> dict:
    results_dir = Path(results_dir)
    out = {"track": "W49-MOONSHOT-CC-DYNAMICAL-P3D", "gate_sha256": sha256_file(gate_path)}
    try:
        gate = load_gate(gate_path)
        paths = {k: results_dir / Path(gate["results_files"][k]).name for k in MECHS}
        ledger_path = Path(ledger_path) if ledger_path else results_dir / Path(gate["results_files"]["ledger"]).name
        res = {k: strict_load(p) for k, p in paths.items()}
        out["ledger"] = check_ledger(strict_load(ledger_path), paths, gate)
        out["results_sha256"] = {Path(p).name: sha256_file(p) for p in paths.values()}
        m1 = w1_metrics(res["w1"], gate, root)
        mech = {"w1": w1_label(m1, gate), "w2": w2_label(w2_metrics(res["w2"], gate)),
                "w3": w3_label(w3_metrics(res["w3"], gate, root), gate),
                "w4": w4_label(w4_metrics(res["w4"], gate, m1, root), gate)}
    except FAIL_CLOSED as exc:
        out["integrity"] = {"ok": False, "error": f"{type(exc).__name__}: {exc}"}
        out["overall"] = "INVALID_RESULTS_FAIL_CLOSED"
        return clean(out)
    out["integrity"] = {"ok": True, "error": None}
    out["mechanisms"] = mech
    out["labels"] = {k: v["label"] for k, v in mech.items()}
    out["overall"] = overall_label(out["labels"], gate)
    return clean(out)


def dumps(obj) -> str:
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--results-dir", default=str(HERE / "results"))
    ap.add_argument("--ledger", default=None)
    ap.add_argument("--out", default=str(HERE / "results" / "verdict.json"))
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args(argv)
    verdict = evaluate(args.results_dir, args.ledger)
    text = dumps(verdict)
    if args.check:
        same = Path(args.out).is_file() and Path(args.out).read_text(encoding="utf-8") == text
        print(f"verdict {verdict['overall']} check {'PASS' if same else 'FAIL'}")
        return 0 if same else 1
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(text, encoding="utf-8")
    print(f"verdict {verdict['overall']} labels {verdict.get('labels')}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
