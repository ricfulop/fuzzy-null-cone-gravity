"""Two independent RNG continuations of the pinned phase-quenched starts."""
import argparse
import json
from pathlib import Path

import numpy as np

from sample_io import save
from reference_model import Model, verlet


def draw(n, start, x):
    model = Model(n)
    rng = np.random.default_rng(np.random.SeedSequence([2602, n, start]))
    state = model.evaluate(x)
    rows = []
    statistics = [0, 0, 0]
    for sweep in range(1152):
        p = rng.standard_normal(x.shape)
        step = .012 * rng.uniform(.8, 1.2) * (4 / n) ** .25
        h0 = state[0] + np.sum(p*p)/2
        try:
            y, q, final = verlet(model, x, p, state, step, int(rng.integers(6, 14)))
        except FloatingPointError:
            statistics[1] += 1
        else:
            if np.log(rng.random()) < h0 - final[0] - np.sum(q*q)/2:
                x, state = y, final
                statistics[0] += 1
        # Gibbs refresh of r on each fixed angular ray, using homogeneity.
        if state[3] > 0:
            scale = (rng.gamma(18 * (n*n-1) / 4) / state[3]) ** .25
            candidate = x * scale
            try:
                refreshed = model.evaluate(candidate)
            except FloatingPointError:
                statistics[2] += 1
            else:
                x, state = candidate, refreshed
        if sweep >= 128 and sweep % 2 == 0:
            rows.append(x.copy())
    return np.asarray(rows), statistics


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("sizes", type=int, nargs="+")
    args = parser.parse_args()
    starts = json.loads(Path("starts.json").read_text())
    for n in args.sizes:
        samples, counts = zip(*(draw(n, k, np.array(row["coords"]))
                                for k, row in enumerate(starts[str(n)])))
        save(f"su{n}_samples.npz", np.stack(samples), counts)
        print(n, counts, flush=True)


if __name__ == "__main__":
    main()
