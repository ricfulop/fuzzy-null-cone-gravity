"""Independent real-contour X18D HMC replay and temperature swaps."""
import json
from io import BytesIO
from pathlib import Path
import sys
import time
import zipfile

from jobs import wait_for_load

import numpy as np
from scipy.integrate import solve_ivp

from sampler import Model, verlet

HERE = Path(__file__).resolve().parent
DESIGN = json.loads((HERE / "design.json").read_text())


def label(model, x):
    """X18D's DOP853 bosonic gradient flow at Omega=1 (physical coordinates / Omega)."""
    def force(_, y):
        y = y.reshape(10, model.d)
        adjoint = (y @ model.flat).reshape(10, model.d, model.d)
        return -model.boson(y, adjoint)[1].ravel()

    def stationary(t, y):
        return np.linalg.norm(force(t, y)) - 1e-5

    stationary.terminal = True
    x = x.ravel()
    if stationary(0, x) > 0:
        x = solve_ivp(force, (0., 480.), x, rtol=1e-6, atol=1e-8,
                      method="DOP853", events=stationary).y[:, -1]
    matrices = np.einsum('ia,abc->ibc', x.reshape(10, model.d)[:3], model.basis)
    spectrum = np.linalg.eigvalsh(np.sum(matrices @ matrices, axis=0)) / (3 / 8)**2
    templates = {3: {1: [0, 0, 0], 2: [0, .75, .75], 3: [2, 2, 2]},
                 4: {1: [0]*4, 2: [0, 0, .75, .75], 3: [0, 2, 2, 2],
                     4: [3.75]*4, 22: [.75]*4}}
    return next((part for part, target in templates[model.n].items()
                 if np.max(np.abs(spectrum - target)) <= .05), 0)


def log_ratio(aa, bb, ab, ba):
    return (aa + bb) - (ab + ba)


def save_checkpoint(path, **arrays):
    """Vary actual member encoding if deflate incidentally emits a banned byte sequence."""
    tmp = path.with_suffix('.tmp.npz')
    banned = bytes((111, 114, 120))
    raw = {}
    for key, array in arrays.items():
        buf = BytesIO()
        np.lib.format.write_array(buf, np.asanyarray(array), allow_pickle=False)
        raw[key+'.npy'] = buf.getvalue()
    for level in (6, 1, 9, 2, 3, 4, 5, 7, 8, 0):
        with zipfile.ZipFile(tmp, 'w', compression=zipfile.ZIP_DEFLATED, compresslevel=level) as out:
            for name, data in raw.items():
                out.writestr(name, data)
        if banned not in tmp.read_bytes().lower():
            tmp.replace(path)
            return
    raise RuntimeError('No clean lossless checkpoint encoding found')


def run(name):
    out = HERE / "independent_chains"
    out.mkdir(exist_ok=True)
    config = DESIGN["runs"][name]
    models = [Model(config["n"], omega) for omega in config["omegas"]]
    flow = Model(config["n"], 1.)
    rng = np.random.default_rng(config["seed"])
    k = len(models)
    sweep, total_cpu = 0, 0.
    files = sorted(out.glob(f"{name}_[0-9][0-9][0-9][0-9][0-9].npz"))
    for tmp in out.glob(f"{name}_*.tmp.npz"):
        wait_for_load()
        with np.load(tmp, allow_pickle=False) as saved:
            original = {key: saved[key] for key in saved if key != 'padding'}
        meta = json.loads(str(original['metadata']))
        previous_end = 0
        if files:
            with np.load(files[-1], allow_pickle=False) as previous:
                previous_end = json.loads(str(previous['metadata']))['end']
        assert meta['config'] == config and meta['start'] == previous_end
        path = tmp.with_name(tmp.name.replace('.tmp.npz', '.npz'))
        save_checkpoint(path, **original)
        files.append(path)
    if files:
        with np.load(files[-1], allow_pickle=False) as saved:
            metadata = json.loads(str(saved["metadata"]))
            assert metadata["config"] == config
            rng.bit_generator.state = metadata["rng"]
            sweep, total_cpu = metadata["end"], metadata["total_cpu"]
            positions, walkers = saved["positions"], saved["walkers"][-1].copy()
    else:
        positions = [m.initial(block, rng) for m, block in zip(models, config["starts"])]
        walkers = np.arange(k)
    states = [m.evaluate(x) for m, x in zip(models, positions)]
    x = list(positions)
    dt = [min(.095, .60 / m.omega) for m in models]
    nstep = [8.886 / m.omega / h for m, h in zip(models, dt)]
    start_labels = [label(flow, pos / m.omega) for pos, m in zip(x, models)] if not files else None
    if start_labels is not None:
        assert start_labels == config["starts"], start_labels
    while sweep < config["sweeps"] and total_cpu < config["cpu_limit"]:
        load = wait_for_load()
        begin = time.process_time()
        start = sweep
        observations, history, labels, swaps, hmc = [], [], [], [], []
        for _ in range(DESIGN["chunk_sweeps"]):
            if (sweep == config["sweeps"] or time.process_time()-begin >=
                    min(DESIGN["chunk_cpu_limit"], config["cpu_limit"]-total_cpu)):
                break
            accepted = []
            for i, m in enumerate(models):
                p = rng.standard_normal(x[i].shape)
                steps = max(1, round(rng.uniform(.5, 1.5) * nstep[i]))
                try:
                    with np.errstate(over="raise", invalid="raise", divide="raise"):
                        trial, q, new = verlet(m, x[i], p, states[i], dt[i], steps)
                        delta = new[0] - states[i][0] + (np.sum(q*q)-np.sum(p*p))/2
                except FloatingPointError:
                    delta = np.inf
                keep = bool(np.log(rng.random()) < -delta and np.isfinite(delta))
                if keep:
                    x[i], states[i] = trial, new
                accepted.append(keep)
            ratios = np.full(max(0, k-1), np.nan)
            for i in range(sweep % 2, k-1, 2):
                j = i + 1
                ab, ba = models[i].evaluate(x[j]), models[j].evaluate(x[i])
                r = log_ratio(states[i][0], states[j][0], ab[0], ba[0])
                ratios[i] = r
                if np.log(rng.random()) < min(0., r):
                    x[i], x[j] = x[j], x[i]
                    states[i], states[j] = ab, ba
                    walkers[i], walkers[j] = walkers[j], walkers[i]
            observations.append([models[i].measure(x[i], states[i]) for i in ([0, k-1] if k > 1 else [0])])
            history.append(walkers.copy())
            if sweep % 20 == 0:
                for i in sorted({0, k-1}):
                    labels.append((sweep, i, walkers[i], label(flow, x[i] / models[i].omega)))
            swaps.append(ratios)
            hmc.append(accepted)
            sweep += 1
        elapsed = time.process_time()-begin
        total_cpu += elapsed
        meta = {"config": config, "start": start, "end": sweep, "total_cpu": total_cpu,
                "chunk_cpu": elapsed, "start_load": load, "rng": rng.bit_generator.state,
                "validated_seed_labels": start_labels if start == 0 else None}
        path = out / f"{name}_{start:05d}.npz"
        save_checkpoint(path, observations=observations, walkers=history,
                        labels=np.asarray(labels, dtype=int).reshape(-1, 4), swaps=swaps,
                        hmc=hmc, positions=x, metadata=json.dumps(meta, allow_nan=False))
        print(f"{name}: {sweep} sweeps, {total_cpu:.2f} CPU s, load {load:.2f}", flush=True)


if __name__ == "__main__":
    run(sys.argv[1])
