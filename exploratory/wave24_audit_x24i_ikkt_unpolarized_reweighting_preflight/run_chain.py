"""Run ONE resumable chunk (<= chunk_cpu_s CPU seconds) of a frozen audit chain, then exit.

usage: python3 -B run_chain.py <chain-name>
Chain settings come only from audit_design.json["chains"]. State (coordinates, RNG,
adapted step, counters) is checkpointed at the end of every chunk; a rerun resumes.
The 1-minute load is checked inside this process before the chunk starts.
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import x24i  # noqa: E402

DESIGN = json.loads((HERE / "audit_design.json").read_text())
AMEND = json.loads((HERE / "amendments.json").read_text())
CHAINS = HERE / "chains"
LEDGER = HERE / "results" / "cpu_ledger.jsonl"
STALL_WINDOW, STALL_ACC = 300, 0.05


def target_cpu(name, cfg):
    """Frozen target unless amendment A2 sets a smaller SU(3) target."""
    return AMEND["A2_su3_targets"]["cpu_target_s"].get(name, cfg["cpu_target_s"])


def chunk_limit(cfg):
    if cfg["stage"] == "su3":
        return AMEND["A2_su3_targets"]["chunk_cpu_s"]
    return DESIGN["budget"]["chunk_cpu_s"]


def qualified_start(k, cfg):
    """Amendment A1: frozen draw order, rejecting draws with |grad S_eff| > 10 x reference median."""
    kind = "spread" if cfg["start"] in ("plus", "minus") else cfg["start"]
    ref_rng = np.random.default_rng(cfg["seed"] + 11)
    ref = float(np.median([np.linalg.norm(k.seff_grad(x24i.random_start(k, ref_rng, kind))[1])
                           for _ in range(20)]))
    rng0 = np.random.default_rng(cfg["seed"] + 7)
    rejected = []
    for _ in range(200):
        if cfg["start"] in ("plus", "minus"):
            X0 = x24i.signed_start(k, rng0, 1 if cfg["start"] == "plus" else -1)
        else:
            X0 = x24i.random_start(k, rng0, cfg["start"])
        gnorm = float(np.linalg.norm(k.seff_grad(X0)[1]))
        if gnorm <= 10.0 * ref:
            return X0, {"reference_median_grad": ref, "start_grad": gnorm, "rejected_grads": rejected}
        rejected.append(gnorm)
    raise RuntimeError("no qualified start")


def chunk_files(name):
    return sorted(CHAINS.glob(f"{name}_c[0-9][0-9][0-9].npz"))


def ledger(entry):
    LEDGER.parent.mkdir(exist_ok=True)
    with LEDGER.open("a") as fh:
        fh.write(json.dumps(entry, allow_nan=False, sort_keys=True) + "\n")


def save(name, index, rows, state, meta):
    path = CHAINS / f"{name}_c{index:03d}.npz"
    tmp = CHAINS / f"{name}_c{index:03d}.tmp.npz"
    np.savez_compressed(tmp, rows=np.asarray(rows, float), state=np.asarray(state, float),
                        metadata=np.array(json.dumps(meta, allow_nan=False, sort_keys=True)))
    tmp.replace(path)
    return path


def main(name):
    cfg = DESIGN["chains"][name]
    limit = chunk_limit(cfg)
    target = target_cpu(name, cfg)
    start_info, stalled = None, False
    files = chunk_files(name)
    load, waited = x24i.wait_for_load()
    N = cfg["N"]
    if files:
        with np.load(files[-1], allow_pickle=False) as z:
            meta = json.loads(str(z["metadata"]))
            state = z["state"]
        assert meta["config"] == cfg, "frozen chain settings changed"
        if meta["total_cpu"] >= target or meta.get("stalled"):
            print(f"{name}: complete ({meta['total_cpu']:.1f} CPU s)")
            return 0
        sweeps, total_cpu = meta["end"], meta["total_cpu"]
        eps, acc_window = meta["eps"], meta["acc_window"]
    else:
        meta, state, sweeps, total_cpu = None, None, 0, 0.0
        eps, acc_window = cfg.get("eps0", 0.0), 0
    budget = min(limit, target - total_cpu)
    t0, w0 = time.process_time(), time.time()
    rows = []
    if cfg["sampler"] == "hmc":
        k = x24i.KernelA(N)
        if state is None:
            X0, start_info = qualified_start(k, cfg)
        else:
            X0 = state.reshape(10, k.d)
        h = x24i.HMC0(k, X0, eps, cfg["traj_len"], cfg["seed"], cfg["delta"])
        if meta is not None:
            h.rng.bit_generator.state = meta["rng"]
        recent = []
        while time.process_time() - t0 < budget:
            ok = h.trajectory()
            dH = h.last_dH
            dil = h.dilatation()
            sweeps += 1
            if sweeps <= cfg["adapt_sweeps"]:
                acc_window += int(ok)
                if sweeps % 50 == 0:
                    h.eps = float(np.clip(h.eps * math.exp(0.5 * (acc_window / 50 - cfg["target_accept"])),
                                          cfg["eps_clip"][0], cfg["eps_clip"][1]))
                    acc_window = 0
            recent.append(int(ok))
            if len(recent) >= STALL_WINDOW and sum(recent[-STALL_WINDOW:]) < STALL_ACC * STALL_WINDOW:
                stalled = True
            ph, _ = k.phase(h.X)
            sb = k.SB(h.X)
            nsteps = max(1, int(round(h.tl * 1.0 / h.eps)))
            rows.append(np.r_[ph.real, ph.imag, float(ok), dH if math.isfinite(dH) else 1e300,
                              float(dil), nsteps, 0.0, x24i.observables(h.X, N, sb)])
            if stalled:
                break
        X_end, rng_state, eps = h.X, x24i.rng_state_json(h.rng), h.eps
        extra = {"hmc_acc": h.n_acc, "hmc_traj": h.n_traj, "dil_acc": h.n_dil_acc, "dil": h.n_dil}
    elif cfg["sampler"] == "gibbs":
        mb_tmp = x24i.ikkt_b.ModelB(N, 0.0)
        if state is None:
            rng0 = np.random.default_rng(cfg["seed"] + 7)
            c0 = rng0.normal(0, 0.5, (10, mb_tmp.D))
        else:
            c0 = state.reshape(10, mb_tmp.D)
        g = x24i.GibbsB(N, c0, cfg["delta"], cfg["seed"])
        if meta is not None:
            g.rng.bit_generator.state = meta["rng"]
        ka = x24i.KernelA(N)
        while time.process_time() - t0 < budget:
            acc0, dil0 = g.acc.sum(), g.dil_acc
            g.sweep()
            sweeps += 1
            if sweeps % 25 == 0:
                g.refresh(pf=False)
                g.pf_log = x24i._logabs_lu(g.M)
            ph, _ = g.phase()
            # observables in kernel A's basis (shape numbers are basis independent)
            XA = ka.m.from_mats(g.Xm)
            sb = ka.SB(XA)
            rows.append(np.r_[ph.real, ph.imag, (g.acc.sum() - acc0) / 10.0, 0.0,
                              float(g.dil_acc - dil0), 10, 0.0, x24i.observables(XA, N, sb)])
        X_end, rng_state = g.c, x24i.rng_state_json(g.rng)
        extra = {"upd_acc": float(g.acc.sum()), "upd_tries": float(g.tries.sum()),
                 "dil_acc": g.dil_acc, "dil": g.dil_tries}
    else:
        raise ValueError(cfg["sampler"])
    cpu = time.process_time() - t0
    total_cpu += cpu
    index = len(files)
    start = 0 if meta is None else meta["end"]
    new_meta = {"config": cfg, "start": start, "end": sweeps, "cpu": cpu, "total_cpu": total_cpu,
                "wall": time.time() - w0, "load1": load, "load_wait_s": waited, "rng": rng_state,
                "eps": eps, "acc_window": acc_window, "extra": extra, "row_names": x24i.ROW_NAMES,
                "amendments": ["A1", "A2", "A3"], "target_cpu_s": target, "stalled": stalled,
                "start_info": start_info if start_info is not None else (meta or {}).get("start_info")}
    path = save(name, index, rows, np.ravel(X_end), new_meta)
    ledger({"stage": cfg["stage"], "job": f"{name}_c{index:03d}", "cpu_s": cpu, "wall_s": new_meta["wall"],
            "load1": load, "unix_time": time.time()})
    arr = np.asarray(rows)
    print(f"{name} chunk {index}: sweeps {start}->{sweeps}, cpu {cpu:.1f}s (total {total_cpu:.1f}), "
          f"acc {arr[:, 2].mean():.3f}, eps {eps:.4f}, file {path.name}"
          + (" STALLED" if stalled else ""), flush=True)
    return 3 if stalled else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
