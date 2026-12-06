"""X24P offline analysis: grades every frozen audit item and reduces them with verdict.py.

    python3 analysis.py            # writes results/analysis.json

Inputs (all inside this folder):
  archive24p/                 byte copies of 24P's archived chains, ledger and records (99925516)
  results/spark_s12/          Stage 1-2 Spark outputs recovered from tracked run 142b2184
  results/spark_s3/           Stage 3 Spark outputs recovered from the tracked Probe D run
  results/procedural.json     Probe E git evidence (procedural.py)
Every grade is computed here from measured numbers against the frozen rules in
audit_design.json; verdict.py turns the grades into labels.  No 24P code is imported.
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import estimators as E  # noqa: E402
import verdict as V  # noqa: E402

DESIGN = json.loads((HERE / "audit_design.json").read_text())
ARCH = HERE / "archive24p"
RES = HERE / "results"
STARTS = ("spread", "near-commuting")
RADIUS = E.OBS.index("radius")
WARD_TARGET = 432.0          # 4 <S_B> = 18 d with d = 24 (radial-sector check only)
Z_MAX = 3.5
SNR_PASS, SNR_NOGO = 5.0, 2.0
CUT_QUANTILES, CUT_MIN_REMOVED = (0.95, 0.99), (10, 5)
HALF_PI = math.pi / 2
# 24P diagnostics columns (24P analysis.py, read-only): L, step, accepted, numerical failure,
# max node increment, winding, dH, refresh, CPU s per sweep
D_ACC, D_FAIL, D_NODE = 2, 3, 4


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return float(o) if math.isfinite(o) else None
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, complex):
        return [o.real, o.imag]
    return o


# ---------------------------------------------------------------------------
# 24P archives and the D11 continuity audit
# ---------------------------------------------------------------------------
def load_24p():
    ledger = [json.loads(line) for line in (ARCH / "cpu_ledger.jsonl").read_text().splitlines()]
    chains, d11 = {}, []
    for start in STARTS:
        chunks = []
        for c in range(3):
            path = ARCH / f"{start}_{c}.npz"
            z = np.load(path, allow_pickle=False)
            data = {k: z[k] for k in z.files}
            meta = json.loads(str(data["metadata"]))
            digest = sha(path)
            rows = [r for r in ledger if r.get("sha256") == digest]
            item = {"archive": path.name, "sha256": digest, "ledger_rows": len(rows),
                    "admitted": bool(rows and rows[0].get("admitted")),
                    "sweeps": int(meta["sweep_count"]), "cumulative": int(meta["cumulative_sweeps"])}
            if chunks:
                prev = chunks[-1]
                item.update(
                    positions_continuous=bool(np.array_equal(prev["data"]["final_position"],
                                                             data["initial_position"])),
                    rng_continuous=prev["meta"]["rng"] == meta["initial_rng"],
                    step_continuous=prev["meta"]["h"] == meta["h"],
                    sweeps_continuous=prev["meta"]["cumulative_sweeps"] + meta["sweep_count"]
                    == meta["cumulative_sweeps"])
            d11.append({"start": start, "chunk": c, **item})
            chunks.append({"data": data, "meta": meta, "sha256": digest})
        prod = [np.concatenate([ch["data"][k] for ch in chunks[1:]]) for k in
                ("phase", "observables", "diagnostics")]
        chains[start] = {"chunks": chunks, "phase": prod[0], "obs": prod[1], "diag": prod[2],
                         "chunk_sizes": [ch["meta"]["sweep_count"] for ch in chunks[1:]]}
    ok = all(r["ledger_rows"] == 1 and r["admitted"] for r in d11) and all(
        r.get(k, True) for r in d11 for k in ("positions_continuous", "rng_continuous",
                                             "step_continuous", "sweeps_continuous"))
    return chains, ledger, {"rows": d11, "grade": "CLEAN" if ok else "GRADE-CHANGING"}


# ---------------------------------------------------------------------------
# Probe C: independent recomputation of 24P's statistics block
# ---------------------------------------------------------------------------
def start_stats(ch, cuts):
    phase, obs, diag = ch["phase"], ch["obs"], ch["diag"]
    taus, tmax, B = E.block_rule(phase, obs)
    tphase = max(taus["phase_real"], taus["phase_imag"])
    nom_est, dbl_est = E.blocked(phase, obs, B), E.blocked(phase, obs, 2 * B)
    nom, dbl = E.summarize(nom_est, tphase), E.summarize(dbl_est, tphase)
    ward = {}
    for p in ("pq", "rw"):
        v = dbl["observables"][p + "_S_B"]
        ward[p] = {"mean_4SB": 4 * v[0], "SE": 4 * v[1], "z": (4 * v[0] - WARD_TARGET) / (4 * v[1])}
    matched = E.summarize(E.blocked(phase[:dbl["n"]], obs[:dbl["n"]], B), tphase)
    base = {"phase_complex": matched["SE_meas"], "phase_real": matched["SE_real"],
            "phase_imag": matched["SE_imag"]}
    comp = {"phase_complex": dbl["SE_meas"], "phase_real": dbl["SE_real"], "phase_imag": dbl["SE_imag"]}
    for k, v in matched["observables"].items():
        if v is not None and dbl["observables"][k] is not None:
            base[k], comp[k] = v[1], dbl["observables"][k][1]
    ratios = {k: comp[k] / base[k] for k in base}
    shifts = {k: E.zdiff(matched["observables"][k], dbl["observables"][k])
              for k in matched["observables"] if matched["observables"][k] and dbl["observables"][k]}
    dbl_grade = "PASS" if all(0.5 <= r <= 2 for r in ratios.values()) and all(
        abs(z) <= Z_MAX for z in shifts.values()) else "FAIL"
    cut_rows = []
    for q, cut, need in zip(CUT_QUANTILES, cuts, CUT_MIN_REMOVED):
        keep = obs[:, RADIUS] <= cut
        est = E.blocked(phase, obs, 2 * B, keep)
        res = E.paired_shift(dbl_est, est) if est and est["removed"] >= need else {"grade": "OPEN", "rows": {}}
        cut_rows.append({"quantile": q, "radius_limit": float(cut),
                         "removed": est["removed"] if est else 0, **res})
    acc = diag[:, D_ACC] == 1
    nodes = float(np.mean(diag[acc, D_NODE] > HALF_PI))
    snr = min(nom["SNR_meas"], dbl["SNR_meas"])
    return {"n_post": len(phase), "tau_int": taus, "tau_max": tmax, "tau_phase": tphase, "B": B,
            "K": len(phase) // B, "K2": len(phase) // (2 * B), "nominal": nom, "doubled": dbl,
            "ward": ward, "doubled_block": {"grade": dbl_grade, "ratios": ratios, "shifts_z": shifts},
            "radial_cutoffs": cut_rows,
            "sample_phase": [float(phase.real.mean()), float(phase.imag.mean())],
            "acceptance": float(diag[:, D_ACC].mean()), "numeric_failure": float(diag[:, D_FAIL].mean()),
            "node_flag_rate": nodes, "max_node_increment": float(diag[:, D_NODE].max()),
            "windings": int(np.count_nonzero(diag[:, 5])), "snr_min": snr,
            "c5": sum(c["meta"]["elapsed_before_archive_cpu_s"] for c in ch["chunks"][1:]) / len(phase)}


def identity_check(stats, cross):
    """Compare with 24P's archived analysis.json (c_identity rule)."""
    A = json.loads((ARCH / "analysis.json").read_text())
    num, zs = [], []

    def add(kind, label, mine, theirs):
        (num if kind == "num" else zs).append((label, float(mine), float(theirs)))
    for s in STARTS:
        a, m = A["starts"][s], stats[s]
        for key, mk in (("n_post", "n_post"), ("tau_max", "tau_max"), ("B", "B"),
                        ("K_blocks", "K"), ("K_doubled_blocks", "K2")):
            add("num", f"{s}.{key}", m[mk], a[key])
        for blk in ("nominal", "doubled"):
            for i in (0, 1):
                add("num", f"{s}.{blk}.phase{i}", m[blk]["phase"][i], a[blk]["phase"][i])
            add("num", f"{s}.{blk}.SE", m[blk]["SE_meas"], a[blk]["SE_meas"])
            add("num", f"{s}.{blk}.SNR", m[blk]["SNR_meas"], a[blk]["SNR_meas"])
        for p in ("pq", "rw"):
            add("z", f"{s}.ward.{p}", m["ward"][p]["z"], a["ward"][p]["z"])
        for mine, theirs in zip(m["radial_cutoffs"], a["radial_cutoffs"], strict=True):
            add("num", f"{s}.cut{mine['quantile']}.limit", mine["radius_limit"], theirs["radius_limit"])
            add("num", f"{s}.cut{mine['quantile']}.removed", mine["removed"], theirs["removed"])
            for name, row in theirs["rows"].items():
                r = mine["rows"][name]
                add("num", f"{s}.cut{mine['quantile']}.{name}.shift", r["shift"], row["shift"])
                add("num", f"{s}.cut{mine['quantile']}.{name}.SE", r["SE_paired"], row["SE_paired"])
    for name, z in A["cross_start"].items():
        add("z", f"cross.{name}", cross[name], z)
    worst_num = max(abs(a - b) for _, a, b in num)
    worst_z = max(abs(a - b) for _, a, b in zs)
    grade = "PASS" if worst_num <= 1e-9 and worst_z <= 0.01 else "FAIL"
    worst = max(num, key=lambda t: abs(t[1] - t[2]))
    return {"grade": grade, "compared_numbers": len(num), "compared_z": len(zs),
            "max_abs_number_diff": worst_num, "max_abs_z_diff": worst_z, "worst_number": worst[0]}


def bootstrap_z(phase, obs, keep, size, draws, seed):
    K = len(phase) // size
    n = K * size
    w, k = phase[:n], keep[:n]
    per = np.column_stack((np.ones(n), w, k.astype(float), w * k)).reshape(K, size, 4).sum(axis=1)
    full = abs(per[:, 1].sum() / per[:, 0].sum())
    cut = abs(per[:, 3].sum() / per[:, 2].real.sum())
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, K, (draws, K))
    s = per[idx].sum(axis=1)
    diff = np.abs(s[:, 3] / s[:, 2].real) - np.abs(s[:, 1] / s[:, 0].real)
    se = float(np.std(diff, ddof=1))
    return {"shift": cut - full, "SE": se, "z": (cut - full) / se, "blocks": K}


def c_robust(chains, stats, cuts):
    out = {}
    for s in STARTS:
        row95 = stats[s]["radial_cutoffs"][0]
        if row95["grade"] != "FAIL":
            continue
        ch, B = chains[s], stats[s]["B"]
        keep = ch["obs"][:, RADIUS] <= cuts[0]
        alts = {}
        for label, size in (("B", B), ("4B", 4 * B)):
            full = E.blocked(ch["phase"], ch["obs"], size)
            cut = E.blocked(ch["phase"], ch["obs"], size, keep)
            if full is None or full["K"] < (5 if label == "4B" else 2):
                alts[label] = None
                continue
            r = E.paired_shift(full, cut)["rows"]["phase_modulus"]
            alts[label] = {"shift": r["shift"], "SE": r["SE_paired"], "z": r["z"], "blocks": full["K"]}
        alts["bootstrap_2B"] = bootstrap_z(ch["phase"], ch["obs"], keep, 2 * B, 2000, 2405242)
        zs = [abs(v["z"]) for v in alts.values() if v is not None]
        out[s] = {"alternatives": alts, "median_abs_z": float(np.median(zs)),
                  "nominal_2B_z": row95["rows"]["phase_modulus"]["z"]}
    grade = "ROBUST" if out and all(v["median_abs_z"] >= 3.0 for v in out.values()) else "FRAGILE"
    return {"grade": grade, "starts": out}


def block_ratio_diff(series, sizes):
    """Delete-one-block jackknife of mean(Re w | tail) - mean(Re w | bulk) over blocks from
    several chains (series: list of (re_w, tail_mask, block_size))."""
    blocks = []
    for re, tail, size in series:
        K = len(re) // size
        n = K * size
        t = tail[:n].astype(float)
        blocks.append(np.column_stack((re[:n] * t, t, re[:n] * (1 - t), 1 - t)).reshape(K, size, 4).sum(axis=1))
    per = np.concatenate(blocks)
    full = per.sum(axis=0)
    est = full[0] / full[1] - full[2] / full[3]
    dele = full[None, :] - per
    loo = dele[:, 0] / dele[:, 1] - dele[:, 2] / dele[:, 3]
    return float(est), float(E.jack(loo)), int(len(per))


def tail_mean(re, tail, size):
    r = E.ratio_jack(re * tail, tail.astype(float), size)
    return r


def c_assoc_equil(chains, stats, cuts, probe_d=None):
    cut = cuts[0]
    series, per_start = [], {}
    for s in STARTS:
        ch, B = chains[s], stats[s]["B"]
        re, rad = ch["phase"].real, ch["obs"][:, RADIUS]
        tail = rad > cut
        series.append((re, tail, 2 * B))
        d, se, K = block_ratio_diff([(re, tail, 2 * B)], None)
        per_start[s] = {"tail_minus_bulk": d, "SE": se, "blocks": K,
                        "tail_mean_re_w": tail_mean(re, tail, 2 * B),
                        "bulk_mean_re_w": tail_mean(re, ~tail, 2 * B), "tail_fraction": float(tail.mean())}
    d, se, K = block_ratio_diff(series, None)
    z = d / se
    signs = {s: math.copysign(1, v["tail_minus_bulk"]) for s, v in per_start.items()}
    indep_ok = None
    if probe_d is not None and probe_d.get("qualified"):
        indep_ok = probe_d["tail_vs_bulk_at_24p_cut"]["tail_minus_bulk"] > 0
    if z >= 3 and all(v > 0 for v in signs.values()) and indep_ok in (None, True):
        assoc = "PASS"
    elif z < 2 or len(set(signs.values())) > 1:
        assoc = "FAIL"
    else:
        assoc = "OPEN"
    # equilibration
    eq = {}
    for s in STARTS:
        ch, B, tmax = chains[s], stats[s]["B"], stats[s]["tau_max"]
        rad = ch["obs"][:, RADIUS]
        tail = rad > cut
        n1 = ch["chunk_sizes"][0]
        f1 = E.ratio_jack(tail[:n1].astype(float), np.ones(n1), B)
        f2 = E.ratio_jack(tail[n1:].astype(float), np.ones(len(tail) - n1), B)
        z_tail = E.zdiff(f1, f2)
        h = len(rad) // 2
        r1 = E.ratio_jack(rad[:h], np.ones(h), B)
        r2 = E.ratio_jack(rad[h:], np.ones(len(rad) - h), B)
        z_half = E.zdiff(r1, r2)
        idx = np.flatnonzero(tail)
        excursions = int(1 + np.count_nonzero(np.diff(idx) > tmax)) if len(idx) else 0
        eq[s] = {"tail_fraction_chunk1": f1, "tail_fraction_chunk2": f2, "z_tail_fraction": z_tail,
                 "radius_half1": r1, "radius_half2": r2, "z_radius_halves": z_half,
                 "tail_excursions": excursions, "tau_max": tmax}
    t_a = per_start["spread"]["tail_mean_re_w"]
    t_b = per_start["near-commuting"]["tail_mean_re_w"]
    z_tails = E.zdiff(t_a[:2], t_b[:2])
    equil_ok = all(abs(v["z_tail_fraction"]) <= 3 and abs(v["z_radius_halves"]) <= 3
                   and v["tail_excursions"] >= 10 for v in eq.values()) and abs(z_tails) <= 3
    return ({"grade": assoc, "pooled_tail_minus_bulk": d, "SE": se, "z": z, "blocks": K,
             "per_start": per_start, "independent_chain_tail_gt_bulk": indep_ok, "radius_cut": cut},
            {"grade": "PASS" if equil_ok else "FAIL", "per_start": eq, "z_start_tail_means": z_tails})


def pq_lambda2(chains, stats):
    j = E.OBS.index("lambda2")
    out = {}
    for s in STARTS:
        ch, B = chains[s], stats[s]["B"]
        v = ch["obs"][:, j]
        h = len(v) // 2
        z = E.zdiff(E.ratio_jack(v[:h], np.ones(h), B), E.ratio_jack(v[h:], np.ones(len(v) - h), B))
        out[s] = {"half_drift_z": z, "doubled_se_ratio": stats[s]["doubled_block"]["ratios"]["pq_lambda2"]}
    fs = all(abs(v["half_drift_z"]) <= 3 and 0.5 <= v["doubled_se_ratio"] <= 2 for v in out.values())
    return {"class": "FINITE-SAMPLE" if fs else "SLOW-DRIFT", "starts": out}


def radial_bins(chains, stage1):
    pooled = np.concatenate([chains[s]["obs"][:, RADIUS] for s in STARTS])
    qs = [b[0] for b in DESIGN["probe_c"]["radius_quantile_bins"]] + [1.0]
    edges = np.quantile(pooled, qs)
    edges[0], edges[-1] = -np.inf, np.inf
    # angular log|Pf| from exact-match replayed sweeps (archived observables are pre-refresh)
    rep_r, rep_lp, rep_ang = [], [], []
    for rows in (r["rows"] for r in stage1["replays"].values()):
        for row in rows:
            if row.get("match", {}).get("ok") and not row["refresh"]:
                r2 = row["obs"][2]
                rep_r.append(row["obs"][1])
                rep_lp.append(row["logpf"])
                rep_ang.append(row["logpf"] - 4 * 24 * math.log(r2))
    rep_r, rep_lp, rep_ang = map(np.array, (rep_r, rep_lp, rep_ang))
    jc = E.OBS.index("commutator_ratio")
    out = []
    for i, (lo, hi) in enumerate(DESIGN["probe_c"]["radius_quantile_bins"]):
        row = {"quantiles": [lo, hi], "radius_range": [float(np.quantile(pooled, lo)), float(np.quantile(pooled, hi))]}
        for s in (*STARTS, "pooled"):
            if s == "pooled":
                ph = np.concatenate([chains[t]["phase"] for t in STARTS])
                ob = np.concatenate([chains[t]["obs"] for t in STARTS])
            else:
                ph, ob = chains[s]["phase"], chains[s]["obs"]
            m = (ob[:, RADIUS] > edges[i]) & (ob[:, RADIUS] <= edges[i + 1])
            w = ph[m]
            row[s] = {"n": int(m.sum()), "phase_re": float(w.real.mean()), "phase_im": float(w.imag.mean()),
                      "phase_modulus": float(abs(w.mean())), "S_B": float(ob[m, 0].mean()),
                      "commutator_ratio": float(ob[m, jc].mean())}
        mr = (rep_r > edges[i]) & (rep_r <= edges[i + 1])
        row["replayed_logpf"] = {"n": int(mr.sum()),
                                 "mean_logpf": float(rep_lp[mr].mean()) if mr.any() else None,
                                 "mean_angular_logpf": float(rep_ang[mr].mean()) if mr.any() else None}
        out.append(row)
    return out


# ---------------------------------------------------------------------------
# Regrade of 24P's ten frozen gates and 24P's reducer (restated from its verdict.py text)
# ---------------------------------------------------------------------------
def reducer_24p(g):
    hard = ("admission", "kernel", "warmup", "blocks")
    if any(g[k] != "PASS" for k in hard):
        return "INCOMPLETE"
    if g["phase"] == "SEVERE" and g["dynamics"] == "PASS":
        return "SU5-NO-GO"
    if "OPEN" in g.values():
        return "INCOMPLETE"
    if all(v == "PASS" for v in g.values()):
        return "SU5-READY"
    return "SU5-MARGINAL"


def combine(vals):
    if "FAIL" in vals:
        return "FAIL"
    return "PASS" if vals and all(v == "PASS" for v in vals) else "OPEN"


def regrade(chains, ledger, stats, cross, a_fixed):
    checked = [r for r in ledger if r.get("exp_run_id") and r.get("stage") in ("task0", "chain")]
    latest = {(r["stage"], r.get("start"), r.get("chunk")): r for r in checked}
    stalled = any(r["status"] == "submitting-stall" for r in checked)
    adm = "FAIL" if stalled or any(r["status"] == "resource-blocked" for r in latest.values()) else (
        "PASS" if latest and all(r.get("admitted") for r in latest.values()) else "OPEN")
    g = {"admission": adm, "kernel": a_fixed}
    g["warmup"] = combine(["PASS" if chains[s]["chunks"][0]["meta"]["status"] == "complete" else "FAIL"
                           for s in STARTS])
    g["blocks"] = combine(["PASS" if stats[s]["K"] >= 10 and stats[s]["K2"] >= 5 else "FAIL" for s in STARTS])
    g["dynamics"] = combine(["PASS" if stats[s]["acceptance"] >= 0.5 and stats[s]["numeric_failure"] <= 0.01
                             and stats[s]["node_flag_rate"] <= 0.01 else "FAIL" for s in STARTS])
    ph = ["PASS" if stats[s]["snr_min"] >= SNR_PASS else "SEVERE" if stats[s]["snr_min"] < SNR_NOGO else "FAIL"
          for s in STARTS]
    g["phase"] = "SEVERE" if "SEVERE" in ph else combine(ph)
    g["ward"] = combine(["PASS" if all(abs(stats[s]["ward"][p]["z"]) <= Z_MAX for p in ("pq", "rw")) else "FAIL"
                         for s in STARTS])
    g["cross_start"] = "PASS" if all(abs(z) <= Z_MAX for z in cross.values()) else "FAIL"
    g["doubled_block"] = combine([stats[s]["doubled_block"]["grade"] for s in STARTS])
    g["radial_cutoff"] = combine([combine([r["grade"] for r in stats[s]["radial_cutoffs"]]) for s in STARTS])
    claimed = DESIGN["target"]["claimed_grades"]
    v = reducer_24p(g)
    label = "SAME" if g == claimed else ("DIFFERENT-GRADES" if v == "SU5-MARGINAL" else "DIFFERENT-VERDICT")
    return {"grades": g, "reducer_24p": v, "grade": label,
            "differences": {k: [claimed[k], g[k]] for k in g if g[k] != claimed[k]}}


# ---------------------------------------------------------------------------
# Probe A and Probe B (Spark Stage 1-2 outputs)
# ---------------------------------------------------------------------------
INTERNAL = (("phase_hh_minus_pr", "internal_phase"), ("phase_b_minus_pr", "internal_phase"),
            ("logpf_lu_minus_pr", "internal_logpf"), ("logpf_hh_minus_pr", "internal_logpf"),
            ("logpf_b_minus_pr", "internal_logpf"), ("pf2_det_phase", "pf2_det"),
            ("reflection", "reflection"), ("fd_force_rel_max", "fd_force_rel"), ("sb_b_rel", "sb_b_rel"))


def internal_ok(rec, tol):
    return all(rec[k] is not None and math.isfinite(rec[k]) and rec[k] <= tol[t] for k, t in INTERNAL)


def probe_a(stage1):
    tol = DESIGN["probe_a"]["tolerances"]
    fixed_rows, ok_fixed = [], True
    for rec in stage1["kernel"]["fixed"]:
        ext = {f"{src}_{k}": rec[f"{src}_{k}"] for src in ("mac", "spark")
               for k in ("action_rel", "phase_abs", "force_rel", "det_phase_abs")}
        ok = internal_ok(rec, tol) and all(
            ext[f"{src}_action_rel"] <= tol["action_rel"] and ext[f"{src}_phase_abs"] <= tol["phase_abs"]
            and ext[f"{src}_force_rel"] <= tol["force_rel"] and ext[f"{src}_det_phase_abs"] <= tol["det_phase_abs"]
            for src in ("mac", "spark"))
        ok_fixed &= ok
        fixed_rows.append({"index": rec["index"], "pass": ok, "max_external": max(ext.values()),
                           "max_internal": max(rec[k] for k, _ in INTERNAL)})
    configs = []
    for rec in stage1["kernel"]["archived_endpoints"]:
        has = rec["which"] == "final"
        configs.append({"source": f"{rec['start']}_{rec['chunk']}_{rec['which']}", "kind": "chunk endpoint",
                        "internal_ok": internal_ok(rec, tol), "archived_record": has,
                        "archived_phase_abs": rec["archived_phase_abs"], "archived_obs_rel": rec["archived_obs_rel"],
                        "archived_ok": (rec["archived_phase_abs"] <= tol["archived_phase_abs"] and
                                        rec["archived_obs_rel"] <= tol["archived_obs_rel"]) if has else None})
    for rec in stage1["chain_configs"]:
        configs.append({"source": f"{rec['chunk']}_s{rec['sweep']}", "kind": rec["why"],
                        "internal_ok": internal_ok(rec, tol), "archived_record": False,
                        "archived_phase_abs": rec["archived_phase_abs"], "archived_obs_rel": rec["archived_obs_rel"],
                        "archived_ok": None,
                        "strict_reading_ok": (rec["archived_phase_abs"] <= tol["archived_phase_abs"] and
                                              rec["archived_obs_rel"] <= tol["archived_obs_rel"])})
    n = len(configs)
    bad = [c for c in configs if not c["internal_ok"] or c["archived_ok"] is False]
    a_chain = "OPEN" if n < DESIGN["probe_a"]["min_chain_configs"] else ("FAIL" if bad else "PASS")
    strict_bad = [c["source"] for c in configs if c.get("strict_reading_ok") is False]
    phases = [complex(*r["phase"]) for r in stage1["kernel"]["fixed"]]
    return {"a_fixed": "PASS" if ok_fixed else "FAIL", "a_chain": a_chain, "fixed": fixed_rows,
            "chain_configs": configs, "n_chain_configs": n,
            "strict_reading_violations": strict_bad,
            "strict_reading_note": "if the archived_* tolerance (1e-10) were also applied to replayed "
                                   "per-sweep configurations, these would exceed it; their deviation equals "
                                   "the replay's own sweep-by-sweep drift (replay tolerance 1e-8)",
            "max_fixed_external": max(r["max_external"] for r in fixed_rows),
            "max_internal_all": max(max(r["max_internal"] for r in fixed_rows),
                                    max(max(rec[k] for k, _ in INTERNAL) for rec in stage1["chain_configs"])),
            "fixed_phases": phases, "timing": stage1["timing"]}


def probe_b(stage1, stage2):
    cfg = DESIGN["probe_b"]
    reps = stage1["replays"]
    replay = {k: {"requested": v["requested"], "completed": v["completed"], "lost_at": v["lost_at"],
                  "start_regenerated": v["start_regenerated"],
                  "first_discrete_mismatch": next((r["sweep"] for r in v["rows"]
                                                   if "match" in r and not r["match"]["discrete"]), None)}
              for k, v in reps.items()}
    w = DESIGN["probe_a"]["window_sweeps"]
    tracked = all((v["lost_at"] is None or v["lost_at"] >= w) and v["completed"] >= w for v in replay.values())
    early = any(v["first_discrete_mismatch"] is not None and v["first_discrete_mismatch"] < 10 for v in replay.values())
    b_replay = "PASS" if tracked else ("FAIL" if early else "OPEN")
    refined = [r for r in stage2["refined"] if "skipped" not in r]
    if not refined:
        return {"b_reversibility": "OPEN", "b_scaling": "OPEN", "b_singular": "FAIL", "b_replay": b_replay}
    rev = all(lv["rev_dx"] <= 1e-8 and lv["rev_dp"] <= 1e-8 and lv["rev_dH"] <= 1e-7
              for r in refined for lv in r["levels"])
    high = [r for r in refined if r["kind"] == "high"]
    rs = [abs(r["levels"][0]["dH"]) / abs(r["levels"][1]["dH"]) for r in high if abs(r["levels"][0]["dH"]) >= 1e-3]
    qs = [r["end_dx"][0] / r["end_dx"][1] for r in high]
    if len(rs) < 4 or len(qs) < 4:
        scaling = "OPEN"
    else:
        frac = float(np.mean([(1.5 <= x <= 10) for x in rs]))
        scaling = "PASS" if (2.5 <= np.median(rs) <= 6.5 and frac >= 0.75 and 2.5 <= np.median(qs) <= 6.5) else "FAIL"
    singular = all(math.isfinite(r["sigma_ratio_at_dip"]) and math.isfinite(r["sigma_ratio_at_jump"])
                   and r["sigma_ratio_at_dip"] >= 1e-12 and r["sigma_ratio_at_jump"] >= 1e-12
                   and all(math.isfinite(lv["dH"]) for lv in r["levels"]) for r in refined)
    shrink = [r["levels"][2]["max_inc"] < r["levels"][0]["max_inc"] for r in high]
    agree = [abs(np.angle(complex(*r["levels"][0]["end_phase"]) / complex(*r["levels"][2]["end_phase"]))) <= 0.1
             for r in high]
    ctrl = [r for r in refined if r["kind"] == "control"]
    rc = [abs(r["levels"][0]["dH"]) / abs(r["levels"][1]["dH"]) for r in ctrl if abs(r["levels"][0]["dH"]) >= 1e-3]
    qc = [r["end_dx"][0] / r["end_dx"][1] for r in ctrl]
    return {
        "b_reversibility": "PASS" if rev else "FAIL", "b_scaling": scaling,
        "b_singular": "PASS" if singular else "FAIL", "b_replay": b_replay,
        "replay": replay, "n_high": len(high), "n_control": len(ctrl),
        "high_exact_match": int(sum(r["exact_match"] for r in high)),
        "high_accepted": int(sum(r["replay_accepted"] for r in high)),
        "forced_targets_replayed": [f for f in cfg["forced"]
                                    if any(r["chunk"] == f["chunk"] and r["sweep"] == f["sweep"] for r in high)],
        "max_rev": {k: max(lv[k] for r in refined for lv in r["levels"]) for k in ("rev_dx", "rev_dp", "rev_dH")},
        "dH_ratio_high": {"values": rs, "median": float(np.median(rs)) if rs else None,
                          "fraction_in_1.5_10": float(np.mean([(1.5 <= x <= 10) for x in rs])) if rs else None},
        "endpoint_ratio_high": {"values": qs, "median": float(np.median(qs)) if qs else None},
        "dH_ratio_control": {"values": rc, "median": float(np.median(rc)) if rc else None},
        "endpoint_ratio_control": {"values": qc, "median": float(np.median(qc)) if qc else None},
        "median_abs_dH_high": [float(np.median([abs(r["levels"][i]["dH"]) for r in high])) for i in range(3)],
        "median_abs_dH_control": [float(np.median([abs(r["levels"][i]["dH"]) for r in ctrl])) for i in range(3)],
        "median_max_inc_high": [float(np.median([r["levels"][i]["max_inc"] for r in high])) for i in range(3)],
        "refinement_informational": {"max_inc_shrinks_eps_to_eps4": float(np.mean(shrink)),
                                     "endpoint_phase_agrees_eps_eps4_0.1rad": float(np.mean(agree))},
        "min_sigma_ratio": float(min(min(r["sigma_ratio_at_dip"], r["sigma_ratio_at_jump"]) for r in refined)),
        "trajectories": [{"chunk": r["chunk"], "sweep": r["sweep"], "kind": r["kind"],
                          "accepted": r["replay_accepted"], "replay_max_inc": r["replay_max_inc"],
                          "dH": [lv["dH"] for lv in r["levels"]], "max_inc": [lv["max_inc"] for lv in r["levels"]],
                          "end_dx": r["end_dx"], "sigma_ratio_dip": r["sigma_ratio_at_dip"],
                          "dip_angular": r["levels"][0]["dip_angular"]} for r in refined]}


# ---------------------------------------------------------------------------
# Probe D (independent chain on Spark)
# ---------------------------------------------------------------------------
def probe_d(cuts):
    cfg = DESIGN["probe_d"]
    folder = RES / "spark_s3"
    files = sorted(folder.glob("chain_c*.npz"), key=lambda p: int(p.stem[7:])) if folder.exists() else []
    if not files:
        rows = [json.loads(line) for line in (RES / "cpu_ledger.jsonl").read_text().splitlines()]
        stalls = [r for r in rows if r.get("stage") == "s3" and r.get("status") == "submitting-stall"]
        reason = ("BLOCKED: tracked Stage 3 run " + stalls[-1]["exp_run_id"] + " stayed in submitting for "
                  f"{stalls[-1]['submitting_s_at_cancel']} s (> {stalls[-1]['breaker_limit_s']} s) and was cancelled "
                  "by the Erratum 68 circuit breaker before executing") if stalls else "no Stage 3 archives recovered"
        return {"d_phase": "OPEN", "qualified": False, "blocked": bool(stalls), "reason": reason,
                "stage3_core_s": 0.0}
    chunks = []
    for p in files:
        z = np.load(p, allow_pickle=False)
        chunks.append({"name": p.name, "sha256": sha(p), **{k: z[k] for k in z.files},
                       "meta": json.loads(str(z["metadata"]))})
    cont = all(np.array_equal(a["final_position"], b["initial_position"]) and a["meta"]["rng"] == b["meta"]["initial_rng"]
               for a, b in zip(chunks, chunks[1:]))
    meas = [c for c in chunks if not c["meta"]["warmup"]]
    out = {"chunks": [{"name": c["name"], "sha256": c["sha256"], **{k: c["meta"][k] for k in
                       ("chunk", "warmup", "sweeps", "cumulative_sweeps", "eps", "chunk_cpu_s", "c_sweep",
                        "load1", "acceptance")}} for c in chunks], "continuous": cont}
    if not meas:
        out.update(d_phase="OPEN", qualified=False, reason="warm-up only")
        return out
    phase = np.concatenate([c["phase"] for c in meas])
    obs = np.concatenate([c["observables"] for c in meas])
    diag = np.concatenate([c["diagnostics"] for c in meas])
    n = len(phase)
    taus, tmax, B = E.block_rule(phase, obs)
    tphase = max(taus["phase_real"], taus["phase_imag"])
    nom = E.summarize(E.blocked(phase, obs, B), tphase)
    dbl_est = E.blocked(phase, obs, 2 * B)
    dbl = E.summarize(dbl_est, tphase)
    K = n // B
    qualified = n >= cfg["min_post_warmup_sweeps"] and K >= 10 and dbl is not None
    out.update(n_post=n, tau_max=tmax, tau_phase=tphase, B=B, K=K, K2=n // (2 * B), qualified=qualified,
               sample_phase=[float(phase.real.mean()), float(phase.imag.mean())])
    if dbl is None:
        out["d_phase"] = "OPEN"
        return out
    m, s = dbl["observables"]["phase_modulus"]
    z = (m - 0.2137) / math.hypot(s, 0.0275)
    d_phase = "OPEN" if not qualified else ("PASS" if abs(z) <= 2.5 else "TENSION" if abs(z) <= 3.5 else "FAIL")
    ward = dbl["observables"]["pq_S_B"]
    wz = (4 * ward[0] - WARD_TARGET) / (4 * ward[1])
    cut_rows = {}
    own95 = float(np.quantile(obs[:, RADIUS], 0.95))
    for label, cut in (("own_95", own95), ("24p_pooled_95", float(cuts[0]))):
        keep = obs[:, RADIUS] <= cut
        r = E.paired_shift(dbl_est, E.blocked(phase, obs, 2 * B, keep))["rows"]["phase_modulus"]
        cut_rows[label] = {"radius_limit": cut, **r}
    tail = obs[:, RADIUS] > cuts[0]
    d_tb, se_tb, _ = block_ratio_diff([(phase.real, tail, 2 * B)], None)
    mon = (diag[:, 4] == 1) & (diag[:, 0] == 1)
    nodes = float(np.mean(diag[mon, 5] > HALF_PI)) if mon.any() else None
    cpu = sum(c["meta"]["chunk_cpu_s"] for c in meas)
    out.update(
        d_phase=d_phase, phase_modulus=[m, s], z_vs_24p=z, nominal=nom, doubled=dbl,
        snr_nominal=nom["SNR_meas"], snr_doubled=dbl["SNR_meas"],
        ward={"mean_4SB": 4 * ward[0], "SE": 4 * ward[1], "z": wz,
              "grade": "PASS" if abs(wz) <= Z_MAX else "FAIL", "scope": "radial-sector check only"},
        cut=cut_rows, tail_vs_bulk_at_24p_cut={"tail_minus_bulk": d_tb, "SE": se_tb, "tail_fraction": float(tail.mean())},
        node_flag_rate=nodes, monitored_accepted=int(mon.sum()),
        max_node_increment=float(diag[mon, 5].max()) if mon.any() else None,
        windings=int(np.count_nonzero(diag[mon, 6])), acceptance=float(diag[:, 0].mean()),
        dilatation_acceptance=float(diag[:, 7].mean()), mean_nsteps=float(diag[:, 2].mean()),
        eps=float(diag[-1, 3]), c5=cpu / n, cpu_measurement_s=cpu,
        cpu_total_s=sum(c["meta"]["chunk_cpu_s"] for c in chunks),
        observables={k: dbl["observables"][k] for k in ("pq_S_B", "pq_radius", "pq_commutator_ratio",
                                                       "pq_lambda1", "pq_lambda2", "pq_lambda10")})
    return out


# ---------------------------------------------------------------------------
# Probe E: ledger arithmetic, procedural grades, multi-N refits and cost projection
# ---------------------------------------------------------------------------
def probe_e(ledger, d11, stats, pd):
    proc = json.loads((RES / "procedural.json").read_text())
    total = sum(r["core_s"] for r in ledger)
    e_ledger = "PASS" if abs(total - 5625.930) <= 0.001 and abs(total / 3600 - 1.5628) <= 1e-4 and total < 7200 else "FAIL"
    e_freeze = "PASS" if proc["freeze"]["identical"] else "FAIL"
    pin_classes = set(proc["d10"]["classes"].values())
    span = proc["d10"]["span"]
    kernel_json = json.loads((ARCH / "kernel.json").read_text())
    full_retry = len(kernel_json["cases"]) == 5 and kernel_json["comparison"]["passed"] is True
    pin_clean = not ({"frozen", "numerics"} & pin_classes) and not proc["d10"]["runner_lines_touch_tolerance"]
    if span["frozen_changed"] or proc["d10"]["runner_lines_touch_tolerance"]:
        d10 = "GRADE-CHANGING"
    elif pin_clean and not span["numerics_changed"] and full_retry:
        d10 = "CLEAN"
    else:
        d10 = "GRADE-NEUTRAL"
    # multi-N
    m3 = E.pooled([(0.6994252873563218, 0.03997163049625777), (0.7056401268566772, 0.016726415750650852)])
    m4 = E.pooled([(0.5389882330941057, 0.011910642808504575), (0.5238663827151971, 0.01034463272826373)])
    m5_24p = E.pooled([stats[s]["doubled"]["observables"]["phase_modulus"] for s in STARTS])
    pts5 = [m5_24p] + ([pd["phase_modulus"]] if pd.get("qualified") else [])
    m5 = E.pooled(pts5)
    rate = {"N3": -math.log(m3[0]) / 8, "N4": -math.log(m4[0]) / 15, "N5_24p": -math.log(m5_24p[0]) / 24,
            "N5_pooled": -math.log(m5[0]) / 24}
    fits = {}
    for tag, five in (("24p_only", m5_24p), ("pooled", m5)):
        n = np.array([3, 4, 5])
        m, se = np.array([m3, m4, five]).T
        wt = (m / se) ** 2
        y, x = np.log(m), n * n - 4
        f1 = float(x @ y / (x @ x))
        f2 = float(x @ (wt * y) / (x @ (wt * x)))
        sl, ic = np.linalg.lstsq(np.column_stack((x, np.ones(3))) * np.sqrt(wt)[:, None], y * np.sqrt(wt), rcond=None)[0]
        fits[tag] = {"F1": {"intercept": 0.0, "slope": f1}, "F2": {"intercept": 0.0, "slope": f2},
                     "F3": {"intercept": float(ic), "slope": float(sl)}}
        for k, v in fits[tag].items():
            v["pred"] = {str(N): math.exp(v["intercept"] + v["slope"] * (N * N - 4)) for N in (5, 6, 8)}
            v["residual_z"] = {str(N): (pt[0] - math.exp(v["intercept"] + v["slope"] * (N * N - 4))) / pt[1]
                               for N, pt in zip((3, 4, 5), (m3, m4, five))}
    # pre-registered N <= 4 F2 prediction for N = 5 (no SU(5) data): reproduces 24P's 0.3165
    n2 = np.array([3, 4])
    mm, ss = np.array([m3, m4]).T
    wt2 = (mm / ss) ** 2
    f2_pre = float((n2 * n2 - 4) @ (wt2 * np.log(mm)) / ((n2 * n2 - 4) @ (wt2 * (n2 * n2 - 4))))
    m6 = m5[0] * (m5[0] / m4[0]) ** (11 / 9)
    m8 = m5[0] * (m5[0] / m4[0]) ** (39 / 9)
    taus_ph = [stats[s]["tau_phase"] for s in STARTS] + ([pd["tau_phase"]] if pd.get("qualified") else [])
    taus_mx = [stats[s]["tau_max"] for s in STARTS] + ([pd["tau_max"]] if pd.get("qualified") else [])
    sweeps5 = [(stats[s]["n_post"], stats[s]["c5"]) for s in STARTS] + (
        [(pd["n_post"], pd["c5"])] if pd.get("qualified") else [])
    c5 = sum(a * b for a, b in sweeps5) / sum(a for a, _ in sweeps5)
    c5_24p = sum(stats[s]["n_post"] * stats[s]["c5"] for s in STARTS) / sum(stats[s]["n_post"] for s in STARTS)
    tphase, tmax = max(taus_ph), max(taus_mx)
    B = max(50, math.ceil(20 * tmax))

    def cost(N, m):
        cN = c5 * ((N * N - 1) / 24) ** 3
        sweeps = max(math.ceil(2 * tphase * (1 - m * m) * 25 / (m * m)), 10 * B)
        return {"phase": m, "c_N_s": cN, "sweeps": sweeps, "core_h": (sweeps + 600) * cN / 3600}
    costs = {"5": cost(5, m5[0]), "6": cost(6, m6), "8": cost(8, m8)}
    llr_sweeps = 16 * 2 * 20 * 50
    llr6 = (llr_sweeps + 2 * 600) * c5 * (35 / 24) ** 3 / 3600
    proj = DESIGN["probe_e"]["projection"]
    return {
        "e_ledger": e_ledger, "ledger_core_s": total, "ledger_core_h": total / 3600, "ledger_rows": len(ledger),
        "e_freeze": e_freeze, "d10": d10, "d11": d11["grade"], "d11_rows": d11["rows"],
        "d10_detail": {"pin_commit_only": "CLEAN" if pin_clean and full_retry else "GRADE-NEUTRAL",
                       "span": span, "retry_full_fixed_comparison": full_retry,
                       "retry_versions": kernel_json["versions"]},
        "freeze_files": proc["freeze"]["files"], "post_freeze_commits": len(proc["post_freeze_commits"]),
        "anchors": {"N3_real_sign": m3, "N4": m4, "N5_24p_doubled_pool": m5_24p, "N5_pooled": m5},
        "decay_rate_per_N2m1": rate, "F2_pre_registered_N5": math.exp(f2_pre * 21),
        "F3_like_N5_from_N3_N4": None, "fits": fits,
        "projection": {"m6": m6, "m8": m8, "tau_phase": tphase, "tau_max": tmax, "B": B, "c5": c5,
                       "c5_24p": c5_24p, "costs": costs, "llr_su6_core_h": llr6, "llr_sweeps": llr_sweeps},
        "su6_cost": "LOW" if costs["6"]["core_h"] <= proj["su6_low_core_h"] else "HIGH",
        "llr_pilot": "CPU-FEASIBLE" if llr6 <= proj["llr_cpu_feasible_core_h"] else "CPU-INFEASIBLE"}


# ---------------------------------------------------------------------------
def build_text():
    chains, ledger, d11 = load_24p()
    pooled_r = np.concatenate([chains[s]["obs"][:, RADIUS] for s in STARTS])
    cuts = np.quantile(pooled_r, CUT_QUANTILES)
    stats = {s: start_stats(chains[s], cuts) for s in STARTS}
    cross = {k: E.zdiff(stats["spread"]["doubled"]["observables"][k], stats["near-commuting"]["doubled"]["observables"][k])
             for k in E.NAMES}
    s12 = RES / "spark_s12"
    stage1 = json.loads((s12 / "stage1.json").read_text())
    stage2 = json.loads((s12 / "stage2.json").read_text())
    pa, pb = probe_a(stage1), probe_b(stage1, stage2)
    pd = probe_d(cuts)
    ident = identity_check(stats, cross)
    robust = c_robust(chains, stats, cuts)
    assoc, equil = c_assoc_equil(chains, stats, cuts, pd)
    pe = probe_e(ledger, d11, stats, pd)
    rg = regrade(chains, ledger, stats, cross, pa["a_fixed"])
    grades = {
        "dynamics": {k: pb[k] for k in V.DYNAMICS_ITEMS},
        "radial": {"c_identity": ident["grade"], "c_robust": robust["grade"], "c_assoc": assoc["grade"],
                   "c_equil": equil["grade"]},
        "procedural": {"e_freeze": pe["e_freeze"], "d10": pe["d10"], "d11": pe["d11"]},
        "overall": {"a_fixed": pa["a_fixed"], "a_chain": pa["a_chain"], "d_phase": pd["d_phase"],
                    "e_ledger": pe["e_ledger"], "regrade": rg["grade"]},
        "strategy": {"su6_cost": pe["su6_cost"], "llr_pilot": pe["llr_pilot"]},
    }
    labels = V.reduce_all(grades)
    pooled_phase = E.pooled([stats[s]["doubled"]["observables"]["phase_modulus"] for s in STARTS])
    out = {
        "audit": "X24P", "target_commit": DESIGN["target"]["commit"], "grades": grades, "verdict": labels,
        "probe_a": pa, "probe_b": pb,
        "probe_c": {"identity": ident, "starts": stats, "cross_start_z": cross, "cuts": cuts.tolist(),
                    "pooled_phase_modulus_doubled": pooled_phase, "c_robust": robust, "c_assoc": assoc,
                    "c_equil": equil, "pq_lambda2": pq_lambda2(chains, stats), "radial_bins": radial_bins(chains, stage1)},
        "probe_d": pd, "probe_e": pe, "regrade": rg,
        "inputs_sha256": {p.name: sha(p) for p in sorted(ARCH.iterdir())},
        "spark_sha256": {f"{d.name}/{p.name}": sha(p) for d in sorted(RES.glob("spark_s*")) for p in sorted(d.iterdir())},
    }
    text = json.dumps(jsonable(out), indent=1, sort_keys=True, allow_nan=False) + "\n"
    return text, labels, grades


def main():
    text, labels, grades = build_text()
    (RES / "analysis.json").write_text(text)
    print(json.dumps({"verdict": labels, "grades": grades}, indent=1))


if __name__ == "__main__":
    main()
