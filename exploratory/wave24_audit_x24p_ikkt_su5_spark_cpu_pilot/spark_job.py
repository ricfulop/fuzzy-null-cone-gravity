"""Single tracked entry point for X24P CPU work on the DGX Spark (run through run.sh).

job.json (committed with each launch) selects the stage:
  "s12": Stage 1 (kernel checks on 24P fixed and archived configurations, 40-sweep replay
         windows of all six 24P chunks) then Stage 2 (extended replays to the frozen
         high-jump targets and forward/backward step refinement of the selected trajectories);
  "s3":  Stage 3 (independent Probe D chain: warm-up chunk then measurement chunks).
Every chunk checks admission inside this process first: Linux aarch64 host, 1-minute load
<= 16, MemAvailable >= max(1.0 GB, 2 x peak estimate).  Results leave through the tracked
log as numbered base64 records with SHA-256 (recover.py rebuilds them locally).
"""
from __future__ import annotations

import base64
import hashlib
import io
import json
import math
import os
import platform
import resource
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import scipy  # noqa: E402

import chain  # noqa: E402
import kernel  # noqa: E402
import protocol  # noqa: E402

DESIGN = json.loads((HERE / "audit_design.json").read_text())
JOB = json.loads((HERE / "job.json").read_text())
TAG = bytes([111, 114, 120]).decode()
RUN_ENV = bytes([79, 82, 88]).decode() + "_RUN_ID"
THREAD_VARS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
               "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")


def strict(obj):
    return json.dumps(obj, allow_nan=False, sort_keys=True)


def marker(phase, step=None, total=None, unit=None, **m):
    event = {"phase": phase}
    if step is not None:
        event["step"] = step
    if total is not None:
        event["of"] = total
    if unit is not None:
        event["unit"] = unit
    if m:
        event["m"] = m
    print(f"::{TAG}:: " + strict(event), flush=True)


def emit(name, raw: bytes):
    enc = base64.b64encode(raw).decode()
    parts = max(1, math.ceil(len(enc) / 3000))
    for i in range(parts):
        print(f"X24PREC {name} {i + 1} {parts} {enc[3000 * i:3000 * (i + 1)]}", flush=True)
    digest = hashlib.sha256(raw).hexdigest()
    print(f"X24PSHA {name} {digest} {len(raw)}", flush=True)
    return digest


def emit_json(name, obj):
    return emit(name, (strict(obj) + "\n").encode())


def emit_npz(name, **arrays):
    buf = io.BytesIO()
    np.savez_compressed(buf, **arrays)
    return emit(name, buf.getvalue())


def mem_available_gb():
    try:
        with open("/proc/meminfo") as fh:
            for line in fh:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) / 1024 / 1024
    except OSError:
        return None
    return None


def peak_rss_mb():
    raw = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    factor = 1024 if sys.platform.startswith("linux") else 1
    return raw * factor / 1024 / 1024


def identity():
    return {"host": platform.node(), "arch": platform.machine(), "os": sys.platform,
            "exp_run_id": os.getenv(RUN_ENV), "python": platform.python_version(),
            "numpy": np.__version__, "scipy": scipy.__version__,
            "threads": {v: os.getenv(v) for v in THREAD_VARS}}


def admission(label):
    """In-process load and memory guard; returns the admission record."""
    guard = DESIGN["compute"]["guard"]
    began = time.time()
    load = os.getloadavg()[0]
    mem = mem_available_gb()
    floor = max(guard["min_mem_gb"], guard["mem_peak_factor"] * guard["peak_est_GB"])
    ident = identity()
    host_ok = (ident["os"].startswith("linux") and ident["arch"] == "aarch64") or JOB.get("local_test")
    threads_ok = all(ident["threads"][v] is not None and int(ident["threads"][v]) <= guard["threads_max"]
                     for v in THREAD_VARS)
    while (load > guard["max_load1"] or (mem is not None and mem < floor)) and \
            time.time() - began < guard["admission_wait_wall_s"]:
        print(f"ADMISSION wait load1={load:.2f} mem={mem}", flush=True)
        time.sleep(guard["backoff_wall_s"])
        load, mem = os.getloadavg()[0], mem_available_gb()
    mem_ok = mem is not None and mem >= floor if not JOB.get("local_test") else True
    admitted = bool(host_ok and threads_ok and load <= guard["max_load1"] and mem_ok)
    rec = {"label": label, "load1": load, "mem_avail_gb": mem, "mem_floor_gb": floor,
           "admitted": admitted, "host_ok": bool(host_ok), "threads_ok": bool(threads_ok),
           "wait_wall_s": time.time() - began, **ident}
    print("ADMISSION " + strict(rec), flush=True)
    return rec


def ledger(stage, label, adm, core_s, wall_s, extra=None):
    row = {"stage": stage, "label": label, "exp_run_id": adm["exp_run_id"], "host": adm["host"],
           "arch": adm["arch"], "load1": adm["load1"], "mem_avail_gb": adm["mem_avail_gb"],
           "peak_rss_mb": peak_rss_mb(), "threads": 1, "wall_s": wall_s,
           "core_s": core_s, "process_cpu_s": time.process_time(), "paid_usd": 0, "gpu": False}
    if extra:
        row.update(extra)
    print("X24PLEDGER " + strict(row), flush=True)
    return row


# ---------------------------------------------------------------------------
# Stage 1: kernel checks
# ---------------------------------------------------------------------------
def check_config(k, x, ref=None, fd_dirs=0, rng=None):
    ev = k.evaluate(x)
    ph_pr, lg_pr = k.phase_pr(ev["M"])
    ph_hh, lg_hh = k.phase_hh(ev["M"])
    ph_b, lg_b, _ = k.phase_b(x)
    anchor_det = k.anchor_pr[0] ** 2
    pf2_det = abs(ph_pr ** 2 * anchor_det - ev["det_phase"])
    xr = kernel.reflect(x)
    evr = k.evaluate(xr)
    ph_r, _ = k.phase_pr(evr["M"])
    out = {"sb": ev["sb"], "sb_b_rel": abs(k.sb_b(x) - ev["sb"]) / max(1.0, abs(ev["sb"])),
           "logpf": ev["logpf"], "S_eff": ev["S"], "phase": [ph_pr.real, ph_pr.imag],
           "phase_hh_minus_pr": abs(ph_hh - ph_pr), "phase_b_minus_pr": abs(ph_b - ph_pr),
           "logpf_lu_minus_pr": abs(lg_pr - ev["logpf"]), "logpf_hh_minus_pr": abs(lg_hh - lg_pr),
           "logpf_b_minus_pr": abs(lg_b - lg_pr), "pf2_det_phase": pf2_det,
           "reflection": abs(ph_r - ph_pr.conjugate()),
           "reflection_logpf": abs(evr["logpf"] - ev["logpf"]),
           "min_pivot": ev["min_pivot"]}
    if fd_dirs:
        errs = []
        for _ in range(fd_dirs):
            v = rng.standard_normal(x.shape)
            v /= np.linalg.norm(v)
            fd = kernel.directional_fd(k, x, v)
            an = float(np.sum(ev["g"] * v))
            errs.append(abs(fd - an) / max(1.0, np.linalg.norm(ev["g"])))
        out["fd_force_rel_max"] = float(max(errs))
    if ref is not None:
        out.update(ref(ev, ph_pr, x))
    return out


def stage1_kernel(k):
    rng = np.random.default_rng(DESIGN["probe_a"]["fd_seed"])
    mac = json.loads((HERE / "archive24p" / "mac_replay.json").read_text())
    spark = json.loads((HERE / "archive24p" / "kernel.json").read_text())
    fixed = []
    for cm, cs in zip(mac["cases"], spark["cases"], strict=True):
        x = np.array(cm["config"], float)
        assert np.array_equal(x, np.array(cs["config"], float))

        def ref(ev, ph, x, cm=cm, cs=cs):
            out = {}
            for tag, c in (("mac", cm), ("spark", cs)):
                g = np.array(c["gradient"], float)
                out[f"{tag}_action_rel"] = abs(ev["sb"] - c["action"]) / max(1.0, abs(c["action"]))
                out[f"{tag}_phase_abs"] = abs(ph - complex(*c["phase"]))
                out[f"{tag}_force_rel"] = float(np.linalg.norm(ev["g"] - g) / max(1.0, np.linalg.norm(g)))
                out[f"{tag}_det_phase_abs"] = abs(ev["det_phase"] - complex(*c["determinant_unit_phase"]))
            return out
        fixed.append({"index": cm["index"], **check_config(k, x, ref, DESIGN["probe_a"]["fd_dirs"], rng)})
    archived = []
    for start in ("spread", "near-commuting"):
        for c in range(3):
            z = np.load(HERE / "archive24p" / f"{start}_{c}.npz", allow_pickle=False)
            for which in (("initial", "final") if c == 0 else ("final",)):
                x = z[f"{which}_position"]

                def ref(ev, ph, x, z=z, which=which):
                    if which != "final":
                        return {"archived_phase_abs": None, "archived_obs_rel": None}
                    obs = k.observables(x, ev["sb"])
                    refreshed = bool(z["diagnostics"][-1][7])
                    a = z["observables"][-1]
                    cols = [3, 4, 5, 6] if refreshed else list(range(17))
                    rel = float(np.max(np.abs(obs[cols] - a[cols]) / np.maximum(1.0, np.abs(a[cols]))))
                    return {"archived_phase_abs": abs(ph - z["phase"][-1]), "archived_obs_rel": rel,
                            "last_sweep_refreshed": refreshed}
                archived.append({"start": start, "chunk": c, "which": which,
                                 **check_config(k, x, ref, DESIGN["probe_a"]["fd_dirs"], rng)})
    return {"fixed": fixed, "archived_endpoints": archived}


def chunk_archive(start, c):
    z = np.load(HERE / "archive24p" / f"{start}_{c}.npz", allow_pickle=False)
    meta = json.loads(str(z["metadata"]))
    return z, meta


def run_replays(k, adm, cpu_stage1_start):
    cfgA = DESIGN["probe_a"]
    tol = cfgA["replay_tolerance"]
    out, states, cpu_split = {}, {}, {"stage1": 0.0, "stage2": 0.0}
    for item in cfgA["replay_windows"]:
        start, c, n = item["start"], item["chunk"], item["sweeps"]
        z, meta = chunk_archive(start, c)
        first = meta["cumulative_sweeps"] - meta["sweep_count"]
        warm = c == 0
        h0 = protocol.ADAPT["h0"] if warm else meta["h"]
        cpu_marks = []
        t0 = time.process_time()

        def clock(t0=t0, cpu_marks=cpu_marks):
            cpu_marks.append(time.process_time() - t0)
            spent = cpu_split["stage1"] + cpu_split["stage2"] + cpu_marks[-1]
            return spent < cfgA["replay_cpu_cap_s"]
        rep = protocol.replay_chunk(k, z["initial_position"], meta["initial_rng"], h0, first, n, warm,
                                    archive=z, tol=tol, keep_states=True, clock=clock)
        w = cfgA["window_sweeps"]
        s1 = cpu_marks[min(w, len(cpu_marks)) - 1] if cpu_marks else 0.0
        cpu_split["stage1"] += s1
        cpu_split["stage2"] += (cpu_marks[-1] if cpu_marks else 0.0) - s1
        key = f"{start}_{c}"
        out[key] = {"rows": rep["rows"], "lost_at": rep["lost_at"], "requested": n,
                    "completed": len(rep["rows"]), "h_end": rep["h"], "first_index": first,
                    "start_regenerated": None}
        if warm:
            seed_cfg = cfgA["starts_24p"][start]
            rng = np.random.default_rng(seed_cfg["seed"])
            x = rng.normal(0, seed_cfg["isotropic_sigma"], (10, k.d))
            if seed_cfg["cartan_sigma"]:
                x[:, -4:] += rng.normal(0, seed_cfg["cartan_sigma"], (10, 4))
            out[key]["start_regenerated"] = bool(np.array_equal(x, z["initial_position"]) and
                                                 rng.bit_generator.state == meta["initial_rng"])
        states[key] = rep["states"]
        marker("replay", len(out), len(cfgA["replay_windows"]), "chunks",
               sweeps=len(rep["rows"]), lost_at=-1 if rep["lost_at"] is None else rep["lost_at"])
    return out, states, cpu_split


def chain_config_checks(k, replays, states, rng):
    """Probe A.2: recompute on configurations the replays reproduce exactly."""
    picks = []
    for key, rep in replays.items():
        good = [r for r in rep["rows"] if r.get("match", {}).get("ok")]
        if not good:
            continue
        radius = [r["obs"][1] for r in good]
        chosen = {good[int(np.argmax(radius))]["sweep"]: "max_radius",
                  good[int(np.argmin(radius))]["sweep"]: "min_radius"}
        jumps = [r for r in good if r["accepted"] and r["max_inc"] > math.pi / 2]
        if jumps:
            chosen.setdefault(max(jumps, key=lambda r: r["max_inc"])["sweep"], "large_jump_endpoint")
        for sweep, why in chosen.items():
            picks.append((key, sweep, why))
    results = []
    for key, sweep, why in picks:
        st = states[key]
        # configuration after sweep `sweep` = start configuration of sweep + 1 (pre-refresh if
        # that sweep refreshed); use the next trajectory's x0 when the sweep did not refresh.
        row = replays[key]["rows"][sweep]
        if sweep + 1 >= len(st) or row["refresh"]:
            continue
        x = st[sweep + 1]["x0"]
        rec = check_config(k, x, None, DESIGN["probe_a"]["fd_dirs"], rng)
        a, meta = chunk_archive(*key.rsplit("_", 1))
        rec.update({"chunk": key, "sweep": sweep, "why": why,
                    "archived_phase_abs": abs(complex(*rec["phase"]) - a["phase"][sweep]),
                    "archived_obs_rel": float(np.max(np.abs(k.observables(x) - a["observables"][sweep]) /
                                                     np.maximum(1.0, np.abs(a["observables"][sweep]))))})
        results.append(rec)
    return results


def select_trajectories(replays, states):
    """Frozen rule (audit_design probe_b.selection): forced targets, then exact-match
    high-jump trajectories by decreasing increment, then protocol-equivalent ones recorded
    after a window left tolerance; controls evenly spaced, exact-match first."""
    cfg = DESIGN["probe_b"]
    high, ctrl = [], []
    for key, rep in replays.items():
        for r in rep["rows"]:
            matched = bool(r.get("match", {}).get("ok"))
            item = (key, r["sweep"], r["max_inc"], r["accepted"], matched)
            if r["max_inc"] > cfg["high_jump_rad"]:
                high.append(item)
            elif r["accepted"] and r["max_inc"] < cfg["control_max_rad"]:
                ctrl.append(item)
    forced_keys = {(f["chunk"], f["sweep"]) for f in cfg["forced"]}
    forced = [h for h in high if (h[0], h[1]) in forced_keys]
    rest = sorted((h for h in high if h not in forced), key=lambda t: (not t[4], -t[2]))
    high_sel = (forced + rest)[:cfg["max_high"]]
    picked = []
    for pool in ([c for c in ctrl if c[4]], [c for c in ctrl if not c[4]]):
        need = cfg["controls"] - len(picked)
        if need <= 0 or not pool:
            continue
        step = max(1, len(pool) // need)
        picked += pool[::step][:need]
    return high_sel, picked


def stage2_refine(k, states, high, ctrl, budget_s):
    t0 = time.process_time()
    out = []
    arrays = {}
    for kind, items in (("high", high), ("control", ctrl)):
        for key, sweep, max_inc, accepted, matched in items:
            if time.process_time() - t0 > budget_s:
                out.append({"chunk": key, "sweep": sweep, "kind": kind, "skipped": "cpu cap"})
                continue
            st = states[key][sweep]
            res = protocol.refine(k, st["x0"], st["p0"], st["step"], st["L"],
                                  tuple(DESIGN["probe_b"]["levels"]))
            lv1 = res["levels"][0]
            sv_dip = protocol.smallest_singular(k, lv1["x_dip"])
            sv_jump = protocol.smallest_singular(k, lv1["x_jump"])
            for lv in res["levels"]:
                lv.pop("x_dip")
                lv.pop("x_jump")
            ends = [lv.pop("x_end") for lv in res["levels"]]
            name = f"{key}_s{sweep:04d}"
            arrays[name + "_x0"] = st["x0"]
            arrays[name + "_p0"] = st["p0"]
            out.append({"chunk": key, "sweep": sweep, "kind": kind, "replay_max_inc": max_inc,
                        "replay_accepted": accepted, "exact_match": matched,
                        "step": st["step"], "L": st["L"],
                        "sigma_ratio_at_dip": sv_dip[0] / sv_dip[1], "sigma_min_at_dip": sv_dip[0],
                        "sigma_ratio_at_jump": sv_jump[0] / sv_jump[1], "sigma_min_at_jump": sv_jump[0],
                        "end_dx": [float(np.linalg.norm(ends[i] - ends[i + 1]))
                                   for i in range(len(ends) - 1)], **res})
            marker("refine", len(out), len(high) + len(ctrl), "trajectories")
    return out, arrays, time.process_time() - t0


def run_s12():
    cpu0, wall0 = time.process_time(), time.time()
    adm = admission("s12")
    if not adm["admitted"]:
        ledger("stage1", "s12-blocked", adm, time.process_time() - cpu0, time.time() - wall0, {"status": "resource-blocked"})
        print("SUMMARY resource-blocked", flush=True)
        return 0
    marker("admission", 1, 1, "check")
    k = kernel.Kernel(5)
    t = time.process_time()
    timing = {}
    xr = np.random.default_rng(1).normal(0, 0.45, (10, k.d))
    tt = time.process_time()
    for _ in range(5):
        ev = k.evaluate(xr)
    timing["evaluate_s"] = (time.process_time() - tt) / 5
    tt = time.process_time()
    for _ in range(3):
        k.phase_pr(ev["M"])
    timing["pfaffian_pr_s"] = (time.process_time() - tt) / 3
    kc = stage1_kernel(k)
    marker("kernel", 1, 1, "check")
    kernel_cpu = time.process_time() - t
    replays, states, split = run_replays(k, adm, kernel_cpu)
    rng = np.random.default_rng(DESIGN["probe_a"]["fd_seed"] + 1)
    t = time.process_time()
    chain_checks = chain_config_checks(k, replays, states, rng)
    chain_cpu = time.process_time() - t
    stage1_cpu = kernel_cpu + split["stage1"] + chain_cpu
    s1 = {"timing": timing, "kernel": kc, "chain_configs": chain_checks,
          "replays": {key: {kk: vv for kk, vv in v.items()} for key, v in replays.items()},
          "cpu": {"kernel": kernel_cpu, "replay_stage1": split["stage1"], "chain_checks": chain_cpu,
                  "replay_stage2": split["stage2"]}}
    emit_json("stage1.json", s1)
    ledger("stage1", "s12-stage1", adm, stage1_cpu, time.time() - wall0, {"status": "complete"})
    wall1 = time.time()
    adm2 = admission("s12-stage2")
    high, ctrl = select_trajectories(replays, states)
    budget = DESIGN["probe_b"]["refine_cpu_cap_s"] - split["stage2"]
    refined, arrays, rcpu = stage2_refine(k, states, high, ctrl, budget)
    emit_json("stage2.json", {"selected_high": high, "selected_control": ctrl, "refined": refined,
                              "cpu": {"replay_stage2": split["stage2"], "refine": rcpu}})
    emit_npz("stage2_states.npz", **arrays)
    ledger("stage2", "s12-stage2", adm2, split["stage2"] + rcpu, time.time() - wall1,
           {"status": "complete", "core_s_unattributed": time.process_time() - cpu0 - stage1_cpu
            - split["stage2"] - rcpu})
    print("SUMMARY complete", flush=True)
    return 0


# ---------------------------------------------------------------------------
# Stage 3: independent chain
# ---------------------------------------------------------------------------
def run_s3():
    cfg = DESIGN["probe_d"]
    wall0 = time.time()
    k = kernel.Kernel(5)
    resume = JOB.get("resume_from")
    if resume:
        z = np.load(HERE / resume, allow_pickle=False)
        meta = json.loads(str(z["metadata"]))
        x0 = z["final_position"]
        rng = np.random.default_rng()
        rng.bit_generator.state = meta["rng"]
        index, eps, next_chunk = meta["cumulative_sweeps"], meta["eps"], meta["chunk"] + 1
        stage_cpu = meta["stage3_cpu_s"]
    else:
        rng = np.random.default_rng(cfg["seed"])
        x0 = rng.normal(0, cfg["start"]["isotropic_sigma"], (10, k.d))
        index, eps, next_chunk, stage_cpu = 0, cfg["eps0"], 0, 0.0
    ch = chain.Chain(k, x0, cfg, rng)
    ch.eps = eps
    for c in range(next_chunk, cfg["max_chunks"]):
        cpu0, wall_c = time.process_time(), time.time()
        adm = admission(f"s3-c{c}")
        if not adm["admitted"]:
            ledger("stage3", f"s3-c{c}-blocked", adm, time.process_time() - cpu0, time.time() - wall0, {"status": "resource-blocked"})
            print("SUMMARY resource-blocked", flush=True)
            return 0
        warm = c == 0
        cap = cfg["warmup_cpu_cap_s"] if warm else cfg["chunk_cpu_cap_s"]
        cap = min(cap, cfg["stage_cpu_cap_s"] - stage_cpu)
        if cap < cfg["min_chunk_cpu_s"]:
            break
        x_start, rng_start = ch.x.copy(), json.loads(json.dumps(rng.bit_generator.state, default=int))
        phases, obs, diags = [], [], []
        acc_window = 0
        n0 = index
        while time.process_time() - cpu0 < cap - cfg["sweep_margin_s"]:
            index += 1
            ph, o, dg = ch.sweep(index)
            phases.append(ph)
            obs.append(o)
            diags.append(dg)
            if warm:
                acc_window += int(dg[0])
                if index <= cfg["adapt_until"] and index % cfg["adapt_batch"] == 0:
                    ch.eps = float(np.clip(ch.eps * math.exp(0.5 * (acc_window / cfg["adapt_batch"]
                                                                    - cfg["target_accept"])),
                                           *cfg["eps_clip"]))
                    acc_window = 0
                if index - n0 >= cfg["warmup_sweeps"]:
                    break
            if len(phases) % 50 == 0:
                marker(f"c{c}_sampling", len(phases), None, "sweeps",
                       acceptance=float(np.mean([d[0] for d in diags])))
        cpu = time.process_time() - cpu0
        stage_cpu += cpu
        meta = {"chunk": c, "warmup": warm, "sweeps": len(phases), "cumulative_sweeps": index,
                "eps": ch.eps, "rng": json.loads(json.dumps(rng.bit_generator.state, default=int)),
                "initial_rng": rng_start, "stage3_cpu_s": stage_cpu, "chunk_cpu_s": cpu,
                "c_sweep": cpu / max(1, len(phases)), "load1": adm["load1"],
                "acceptance": float(np.mean([d[0] for d in diags])), "config": cfg}
        digest = emit_npz(f"chain_c{c}.npz", initial_position=x_start, final_position=ch.x,
                          phase=np.array(phases), observables=np.array(obs), diagnostics=np.array(diags),
                          metadata=np.array(strict(meta)))
        ledger("stage3", f"s3-c{c}", adm, time.process_time() - cpu0, time.time() - wall_c,
               {"status": "complete", "sha256": digest, "sweeps": len(phases)})
        marker(f"c{c}_checkpoint", 1, 1, "archive")
    print("SUMMARY complete", flush=True)
    return 0


def main():
    print("VERSIONS " + strict(identity()), flush=True)
    stage = JOB["stage"]
    if stage == "s12":
        return run_s12()
    if stage == "s3":
        return run_s3()
    raise ValueError(stage)


if __name__ == "__main__":
    sys.exit(main())
