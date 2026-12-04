"""Track 21E power analysis of the frozen CONDITIONAL falsifier (prereg_21e.json, commit 366e2db).

Stages (python power21e.py <stage>):
  dr2      DR2 emulator check against 17F (f = 1, observed data; context only, not a test)
  cells    per decision cell at the central DR3 volume (V3/V2 = 5/3): Lambda-corner calibration (critical values),
           independent size stream, the 8 other tested nulls, and mode-U power/size at every truth
  joint    modes C (DR2-conditioned) and F (fresh BAO) at every truth, one shared BAO draw for all cells
  sens     V3/V2 = 1.4 and 2.0: modes U and C at the CPL truths and the Lambda null (chi-bar^2 critical values)
Every stage appends its CPU seconds to budget_ledger.json; large arrays go to the scratch cache.
"""
import resource
import sys
import time

import emu21e as E  # sets the thread caps before numpy loads

import numpy as np
from scipy.stats import beta as beta_dist, binom

CENTRAL_F = 0.6
LEVELS = {"K8": 0.0027 / 120, "K4": 0.0027 / 60, "K1": 0.0027 / 15}
N_CAL, N_SIZE, N_OTHER, N_U, N_C, N_F = 1_000_000, 1_000_000, 100_000, 50_000, 100_000, 50_000
SEEDS = {"cal": 2026120421, "size": 2026120422, "other": 2026120423, "U": 2026120431, "C": 2026120441,
         "F": 2026120451, "sens": 2026120461}
CELLS = [(c, s) for c in ("C1", "C2", "C3", "C4", "C5", "C6") for s in E.SN_SAMPLES]
TOP = 20_000
BUDGET_CPU_S = 8 * 3600


def wait_load(limit=24.0):
    """Back off while the 1-minute load average is above the brief's limit."""
    import os
    waited = 0
    while os.getloadavg()[0] > limit:
        time.sleep(30)
        waited += 30
    if waited:
        print("load back-off", waited, "s", flush=True)


def cpu_now():
    a = resource.getrusage(resource.RUSAGE_SELF)
    b = resource.getrusage(resource.RUSAGE_CHILDREN)
    return a.ru_utime + a.ru_stime + b.ru_utime + b.ru_stime


def ledger(stage, cpu, wall, note=""):
    path = E.HERE / "budget_ledger.json"
    rec = E.load("budget_ledger.json") if path.exists() else {"cap_cpu_core_hours": 8.0, "entries": []}
    rec["entries"].append({"stage": stage, "cpu_s": round(cpu, 1), "wall_s": round(wall, 1),
                           "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "note": note})
    rec["total_cpu_core_hours"] = round(sum(e["cpu_s"] for e in rec["entries"]) / 3600, 4)
    E.save("budget_ledger.json", rec)
    return rec["total_cpu_core_hours"]


def spent_cpu_s():
    path = E.HERE / "budget_ledger.json"
    return sum(e["cpu_s"] for e in E.load("budget_ledger.json")["entries"]) if path.exists() else 0.0


def cp(k, n):
    lo = float(beta_dist.ppf(0.025, k, n - k + 1)) if k > 0 else 0.0
    hi = float(beta_dist.ppf(0.975, k + 1, n - k)) if k < n else 1.0
    return [lo, hi]


def rate(k, n):
    return {"k": int(k), "n": int(n), "rate": k / n, "cp95": cp(int(k), int(n))}


def truths():
    f = E.fits17f()
    t = {}
    for sn, key in (("Union3", "T_Union3"), ("DES-SN5YR", "T_DES"), ("Pantheon+", "T_PantheonPlus")):
        t[key] = tuple(f[f"C4|{sn}|AL_free=True"]["CPL"]["w0_wa"])
    t["N_Lambda"] = (-1.0, 0.0)
    t["N_face_sum"] = (-0.85, -0.15)
    t["N_face_w0"] = (-1.0, 0.30)
    for sn, key in (("Union3", "N_constrained_Union3"), ("DES-SN5YR", "N_constrained_DES"),
                    ("Pantheon+", "N_constrained_PantheonPlus")):
        t[key] = tuple(f[f"C4|{sn}|AL_free=True"]["nonphantom"]["w0_wa"])
    return t


def own_constrained(combo, sn):
    return tuple(E.fits17f()[f"{combo}|{sn}|AL_free=True"]["nonphantom"]["w0_wa"])


def seq(name, *key):
    return np.random.default_rng(np.random.SeedSequence(SEEDS[name], spawn_key=tuple(key)))


def run_u(cell, ker, n, rng, keep=False):
    q, ql, edge = np.empty(n), np.empty(n), 0
    for s0 in range(0, n, E.CHUNK):
        m = min(E.CHUNK, n - s0)
        nodes = E.sim_u(cell, ker, rng.standard_normal((cell.m, m)))
        a, b, e = E.minima(nodes)
        q[s0:s0 + m], ql[s0:s0 + m] = a, b
        edge += int(e.sum())
    return q, ql, edge


def crit_from_top(top_desc, n, alpha):
    kmax = int(np.floor(alpha * (n + 1) - 1))
    lo, hi = (int(x) for x in binom.ppf([0.025, 0.975], n, alpha))
    return {"kmax": kmax, "q_crit": float(top_desc[kmax]),
            "q_crit_95": [float(top_desc[min(hi, len(top_desc) - 1)]), float(top_desc[max(lo - 1, 0)])]}


# ------------------------------------------------------------------------------------------------------
def stage_dr2():
    t0, c0 = time.time(), cpu_now()
    calib = E.T17F / "cosmo_calibration_results.json"
    c17 = __import__("json").loads(calib.read_text())
    fits = E.fits17f()
    out = {"calibration_17f_sha256": E.sha256(calib), "cells": {}}
    for combo, sn in CELLS:
        cell = E.Cell(combo, sn, f=1.0)
        nodes = cell.nodes_dr2()
        q, ql, _ = E.minima(nodes[:, None])
        r17 = c17[f"{combo}|{sn}"]
        out["cells"][f"{combo}|{sn}"] = {
            "Q_emulator_21e": float(q[0]), "Q_emulator_17f": r17["Q_emulator"], "Q_exact_17f": r17["Q_exact_fit"],
            "Q_Lambda_emulator_21e": float(ql[0]),
            "LCDM_minus_CPL_exact_17f": fits[f"{combo}|{sn}|AL_free=True"]["summary"]["dchi2_vs_CPL"]["LCDM"],
            "sup_p_20000_17f": r17["sup_p"]["p"], "sup_p_null_17f": r17["sup_p_null"],
            "cone_angle_dr2_17f": r17["chibar2_corner_approximate"]["cone_angle_rad"],
            "cone_angle_dr2_21e": cell.cone()[0]}
        print(combo, sn, round(float(q[0]), 4), r17["Q_emulator"], flush=True)
    E.save("dr2_check.json", out)
    ledger("dr2", cpu_now() - c0, time.time() - t0)


def stage_cells(only=None):
    tr = truths()
    path = E.HERE / "cells_results.json"
    out = E.load("cells_results.json") if path.exists() else {"settings": {
        "f": CENTRAL_F, "V3_over_V2": 1 / CENTRAL_F, "levels": LEVELS, "N_cal": N_CAL,
        "N_size": N_SIZE, "N_other": N_OTHER, "N_U": N_U, "seeds": SEEDS, "truths": tr}, "cells": {}}
    cache = E.CACHE / "cells"
    cache.mkdir(parents=True, exist_ok=True)
    for idx, (combo, sn) in enumerate(CELLS):
        key = f"{combo}|{sn}"
        if key in out["cells"] or (only and key not in only):
            continue
        if spent_cpu_s() > 0.9 * BUDGET_CPU_S:
            print("budget guard: stop before", key, flush=True)
            break
        wait_load()
        t0, c0 = time.time(), cpu_now()
        cell = E.Cell(combo, sn, f=CENTRAL_F)
        pts = dict(E.NULLS)
        pts["constrained_own"] = own_constrained(combo, sn)
        pts.update({k: v for k, v in tr.items()})
        rts = {name: cell.truth(w) for name, w in pts.items()}
        cell.reduced(list(rts.values()))
        angle, fisher = cell.cone()
        rec = {"reduced_dimension": cell.m, "p_nuisance": cell.p, "cone_angle_dr3": angle,
               "fisher_dr3": fisher.tolist(), "chibar_crit": {}, "chi2_2_crit": {}}
        for lv, a in LEVELS.items():
            rec["chibar_crit"][lv] = E.chibar_crit(a, angle)
            rec["chi2_2_crit"][lv] = E.chi2_2_crit(a)
        n_cal = N_CAL
        # 1. calibration at the Lambda corner
        ker = cell.u_kernel(rts["Lambda_corner"])
        q, ql, edge = run_u(cell, ker, n_cal, seq("cal", idx))
        topq, topl = np.sort(q)[::-1][:TOP], np.sort(ql)[::-1][:TOP]
        np.savez(cache / f"cal_{combo}_{sn}.npz", top_q=topq, top_ql=topl, n=n_cal)
        rec["calibration"] = {"n": n_cal, "edge_fraction": edge / n_cal,
                              "Q": {lv: crit_from_top(topq, n_cal, a) for lv, a in LEVELS.items()},
                              "Q_Lambda": {lv: crit_from_top(topl, n_cal, a) for lv, a in LEVELS.items()},
                              "Q_quantiles_0.999_0.9999": [float(np.quantile(q, 0.999)), float(np.quantile(q, 0.9999))],
                              "chibar_p_at_mc_crit": {lv: float(E.chibar_p(crit_from_top(topq, n_cal, a)["q_crit"], angle))
                                                      for lv, a in LEVELS.items()}}
        crit = {lv: rec["calibration"]["Q"][lv]["q_crit"] for lv in LEVELS}
        critl = {lv: rec["calibration"]["Q_Lambda"][lv]["q_crit"] for lv in LEVELS}
        q999 = rec["calibration"]["Q_quantiles_0.999_0.9999"][0]
        del q, ql
        # 2. independent size stream at the corner
        n_size = N_SIZE
        q, ql, edge = run_u(cell, ker, n_size, seq("size", idx))
        rec["size_corner"] = {"n": n_size, "Q": {lv: rate(np.sum(q > crit[lv]), n_size) for lv in LEVELS},
                              "Q_Lambda": {lv: rate(np.sum(ql > critl[lv]), n_size) for lv in LEVELS},
                              "both": {lv: rate(np.sum((q > crit[lv]) & (ql > critl[lv])), n_size) for lv in LEVELS},
                              "Q_above_corner_0.999_quantile": rate(np.sum(q > q999), n_size)}
        del q, ql
        # 3. the other tested nulls (supremum check)
        rec["other_nulls"] = {}
        for j, name in enumerate(list(E.NULLS)[1:] + ["constrained_own"]):
            kn = cell.u_kernel(rts[name])
            q, _, edge = run_u(cell, kn, N_OTHER, seq("other", idx, j))
            rec["other_nulls"][name] = {"w0_wa": list(pts[name]), "edge_fraction": edge / N_OTHER,
                                        "Q": {lv: rate(np.sum(q > crit[lv]), N_OTHER) for lv in LEVELS},
                                        "Q_above_corner_0.999_quantile": rate(np.sum(q > q999), N_OTHER)}
        # 4. mode U at every truth (design power and size)
        rec["U"] = {}
        for j, name in enumerate(tr):
            kn = cell.u_kernel(rts[name])
            q, ql, edge = run_u(cell, kn, N_U, seq("U", idx, j))
            np.savez(cache / f"U_{combo}_{sn}_{name}.npz", q=q.astype(np.float32), ql=ql.astype(np.float32))
            rec["U"][name] = {"w0_wa": list(tr[name]), "edge_fraction": edge / N_U,
                              "Q": {lv: rate(np.sum(q > crit[lv]), N_U) for lv in LEVELS},
                              "Q_Lambda": {lv: rate(np.sum(ql > critl[lv]), N_U) for lv in LEVELS},
                              "both": {lv: rate(np.sum((q > crit[lv]) & (ql > critl[lv])), N_U) for lv in LEVELS},
                              "Q_at_crit_interval_K8": [rate(np.sum(q > c), N_U)["rate"]
                                                        for c in rec["calibration"]["Q"]["K8"]["q_crit_95"]],
                              "Q_median": float(np.median(q)), "Q_Lambda_median": float(np.median(ql))}
        out["cells"][key] = rec
        E.save("cells_results.json", out)
        tot = ledger(f"cells {key}", cpu_now() - c0, time.time() - t0)
        print(key, "m", cell.m, "crit K8", round(crit["K8"], 3), "chibar", round(rec["chibar_crit"]["K8"], 3),
              "size", rec["size_corner"]["Q"]["K8"]["k"], "U T_Union3", rec["U"]["T_Union3"]["Q"]["K8"]["rate"],
              "cpu_h", tot, flush=True)
        del cell


def joint_kernels(f, names, tr):
    """Kernels for modes C and F for every cell and truth at DR3 ratio 1/f."""
    kers = {}
    for combo, sn in CELLS:
        cell = E.Cell(combo, sn, f=f)
        for name in names:
            rT = cell.truth(tr[name])
            kers[(combo, sn, name, "C")] = cell.bao_kernel(rT, 1.0 - f, np.sqrt(1.0 - f))
            kers[(combo, sn, name, "F")] = cell.bao_kernel(rT, 1.0, 1.0)
        del cell
    return kers


def run_joint(kers, name, mode, n, rng):
    qs = {c: np.empty(n) for c in CELLS}
    qls = {c: np.empty(n) for c in CELLS}
    for s0 in range(0, n, E.CHUNK):
        m = min(E.CHUNK, n - s0)
        eps = rng.standard_normal((13, m))
        for c in CELLS:
            nodes = E.sim_bao(kers[(c[0], c[1], name, mode)], eps)
            a, b, _ = E.minima(nodes)
            qs[c][s0:s0 + m], qls[c][s0:s0 + m] = a, b
    return qs, qls


def familywise(qs, qls, crit, critl, lv):
    """Joint rejection frequencies over the decision family from per-draw cell statistics."""
    dec = [c for c in CELLS if c[0] in E.DECISION]
    n = len(next(iter(qs.values())))
    rn = {c: qs[c] > crit[c][lv] for c in CELLS}
    rl = {c: qls[c] > critl[c][lv] for c in CELLS}
    out = {"cells": {f"{c[0]}|{c[1]}": {"Q": rate(rn[c].sum(), n), "Q_Lambda": rate(rl[c].sum(), n)} for c in CELLS}}
    for sn in E.SN_SAMPLES:
        anyn = np.any([rn[c] for c in dec if c[1] == sn], axis=0)
        anyl = np.any([rl[c] for c in dec if c[1] == sn], axis=0)
        out[f"family|{sn}"] = {"Q": rate(anyn.sum(), n), "Q_Lambda": rate(anyl.sum(), n)}
    anyn = np.any([rn[c] for c in dec], axis=0)
    anyl = np.any([rl[c] for c in dec], axis=0)
    out["program"] = {"Q": rate(anyn.sum(), n), "Q_Lambda": rate(anyl.sum(), n),
                      "KILL_BRIDGE": rate((anyn & anyl).sum(), n),
                      "KILL_LAMBDA_ONLY": rate((anyl & ~anyn).sum(), n)}
    return out


def crit_tables(source="mc", f=CENTRAL_F, angles=None):
    cr = E.load("cells_results.json")["cells"]
    crit, critl = {}, {}
    for c in CELLS:
        rec = cr[f"{c[0]}|{c[1]}"]
        if source == "mc":
            crit[c] = {lv: rec["calibration"]["Q"][lv]["q_crit"] for lv in LEVELS}
            critl[c] = {lv: rec["calibration"]["Q_Lambda"][lv]["q_crit"] for lv in LEVELS}
        else:
            crit[c] = {lv: E.chibar_crit(a, angles[c]) for lv, a in LEVELS.items()}
            critl[c] = {lv: E.chi2_2_crit(a) for lv, a in LEVELS.items()}
    return crit, critl


def stage_joint():
    t0, c0 = time.time(), cpu_now()
    tr = truths()
    crit, critl = crit_tables("mc")
    kers = joint_kernels(CENTRAL_F, list(tr), tr)
    path = E.HERE / "joint_results.json"
    out = E.load("joint_results.json") if path.exists() else {
        "settings": {"f": CENTRAL_F, "N_C": N_C, "N_F": N_F, "seeds": SEEDS, "truths": tr,
                     "critical_values": "Monte Carlo Lambda-corner quantiles from cells_results.json"}, "C": {}, "F": {}}
    cache = E.CACHE / "joint"
    cache.mkdir(parents=True, exist_ok=True)
    for j, name in enumerate(tr):
        for mode, n in (("C", N_C), ("F", N_F)):
            if name in out[mode]:
                continue
            if spent_cpu_s() + cpu_now() - c0 > 0.95 * BUDGET_CPU_S:
                print("budget guard: stop before", mode, name, flush=True)
                ledger("joint (partial)", cpu_now() - c0, time.time() - t0)
                return
            wait_load()
            qs, qls = run_joint(kers, name, mode, n, seq(mode, j))
            np.savez(cache / f"{mode}_{name}.npz", **{f"q_{c[0]}_{c[1]}": qs[c].astype(np.float32) for c in CELLS},
                     **{f"ql_{c[0]}_{c[1]}": qls[c].astype(np.float32) for c in CELLS})
            out[mode][name] = {lv: familywise(qs, qls, crit, critl, lv) for lv in LEVELS}
            out[mode][name]["median_Q"] = {f"{c[0]}|{c[1]}": float(np.median(qs[c])) for c in CELLS}
            out[mode][name]["median_Q_Lambda"] = {f"{c[0]}|{c[1]}": float(np.median(qls[c])) for c in CELLS}
            print(mode, name, "program K8", out[mode][name]["K8"]["program"]["Q"]["rate"],
                  "Lambda", out[mode][name]["K8"]["program"]["Q_Lambda"]["rate"],
                  "KILL", out[mode][name]["K8"]["program"]["KILL_BRIDGE"]["rate"], flush=True)
            E.save("joint_results.json", out)
            ledger(f"joint {mode} {name}", cpu_now() - c0, time.time() - t0)
            t0, c0 = time.time(), cpu_now()
    ledger("joint (kernels and tail)", cpu_now() - c0, time.time() - t0)


def stage_sens():
    t0, c0 = time.time(), cpu_now()
    tr = truths()
    names = ["T_Union3", "T_DES", "T_PantheonPlus", "N_Lambda"]
    path = E.HERE / "sens_results.json"
    out = E.load("sens_results.json") if path.exists() else {
        "settings": {"V3_over_V2": [1.4, 2.0], "truths": names, "N_U": N_U, "N_C": N_C,
                     "critical_values": "chi-bar^2 (N) and chi^2_2 (Lambda) at each scenario's DR3 cone angle; "
                                        "validated against Monte Carlo at V3/V2 = 5/3 in cells_results.json"}}
    for si, ratio in enumerate((1.4, 2.0, 5.0 / 3.0)):
        f = 1.0 / ratio
        if f"V3_over_V2={ratio:.4f}" in out:
            continue
        if spent_cpu_s() + cpu_now() - c0 > 0.95 * BUDGET_CPU_S:
            print("budget guard: stop before sensitivity", ratio, flush=True)
            break
        wait_load()
        rec = {"U": {}, "C": {}}
        angles, cells = {}, {}
        for idx, (combo, sn) in enumerate(CELLS):
            cell = E.Cell(combo, sn, f=f)
            angles[(combo, sn)] = cell.cone()[0]
            if ratio == 5.0 / 3.0:          # chi-bar critical values at the central scenario: mode C only (cheap)
                continue
            rts = {name: cell.truth(tr[name]) for name in names}
            cell.reduced(list(rts.values()))
            for j, name in enumerate(names):
                q, ql, _ = run_u(cell, cell.u_kernel(rts[name]), N_U, seq("sens", si, idx, j))
                ccrit = {lv: E.chibar_crit(a, angles[(combo, sn)]) for lv, a in LEVELS.items()}
                lcrit = {lv: E.chi2_2_crit(a) for lv, a in LEVELS.items()}
                rec["U"].setdefault(name, {})[f"{combo}|{sn}"] = {
                    "Q": {lv: rate(np.sum(q > ccrit[lv]), N_U) for lv in LEVELS},
                    "Q_Lambda": {lv: rate(np.sum(ql > lcrit[lv]), N_U) for lv in LEVELS}}
            del cell
        crit, critl = crit_tables("chibar", f, angles)
        kers = joint_kernels(f, names, tr)
        for j, name in enumerate(names):
            qs, qls = run_joint(kers, name, "C", N_C, seq("sens", si, 99, j))
            rec["C"][name] = {lv: familywise(qs, qls, crit, critl, lv) for lv in LEVELS}
            print("sens", ratio, name, rec["C"][name]["K8"]["program"]["Q"]["rate"], flush=True)
        rec["cone_angles"] = {f"{c[0]}|{c[1]}": a for c, a in angles.items()}
        out[f"V3_over_V2={ratio:.4f}"] = rec
        E.save("sens_results.json", out)
        ledger(f"sens {ratio:.4f}", cpu_now() - c0, time.time() - t0)
        t0, c0 = time.time(), cpu_now()


if __name__ == "__main__":
    st = sys.argv[1]
    if st == "dr2":
        stage_dr2()
    elif st == "cells":
        stage_cells(set(sys.argv[2].split(",")) if len(sys.argv) > 2 else None)
    elif st == "joint":
        stage_joint()
    elif st == "sens":
        stage_sens()
    else:
        raise SystemExit(__doc__)
