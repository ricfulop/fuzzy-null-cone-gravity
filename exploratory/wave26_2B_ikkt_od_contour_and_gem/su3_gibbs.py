"""Phase-quenched SU(3) Metropolized conditional Gaussian, to cross sign nodes."""
import json
from pathlib import Path

import numpy as np
from scipy.linalg.lapack import zgetrf

from sample_io import save
from reference_model import Model


def chain(x, start):
    model = Model(3)
    rng = np.random.default_rng(np.random.SeedSequence([260209, 3, start]))

    def log_pf(adj):
        lu, _, info = zgetrf(model.matrix(adj))
        if info:
            return -np.inf
        return .5*np.log(abs(lu.diagonal())).sum()

    x = x.copy()
    adj = model.adjoint(x)
    logabs = log_pf(adj)
    rows, accepted = [], 0
    for sweep in range(1152):
        for axis in rng.permutation(10):
            keep = np.arange(10) != axis
            operators = adj[keep]
            precision = np.einsum("dki,dkj->ij", operators, operators)
            chol = np.linalg.cholesky(precision)
            coefficient = rng.choice([0., .7, .93], p=[.1, .55, .35])
            proposal = coefficient*x[axis] + np.sqrt(1-coefficient**2)*np.linalg.solve(
                chol.T, rng.standard_normal(model.d))
            y = adj.copy()
            y[axis] = (proposal @ model.flat).reshape(model.d, model.d)
            trial = log_pf(y)
            if np.log(rng.random()) < trial-logabs:
                x[axis] = proposal
                adj, logabs = y, trial
                accepted += 1
        bracket = np.einsum("iab,jb->ija", adj, x)
        action = np.sum(bracket**2)/4
        scale = (rng.gamma(36.)/action)**.25
        x *= scale
        adj *= scale
        logabs += 64 * np.log(scale)
        if sweep >= 128 and sweep % 2 == 0:
            rows.append(x.copy())
    return np.asarray(rows), [accepted, 11520]


def main():
    configs = json.loads(Path("starts.json").read_text())["3"]
    samples, counts = zip(*(chain(np.array(row["coords"]), k) for k, row in enumerate(configs)))
    save("su3_samples.npz", np.stack(samples), counts)


if __name__ == "__main__":
    main()
