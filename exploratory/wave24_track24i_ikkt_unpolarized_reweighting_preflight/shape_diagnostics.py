"""SO(10)-invariant statistics in the basis Tr(Ta Tb)=delta_ab."""
import hashlib
from io import BytesIO
from pathlib import Path
import subprocess
import time

import numpy as np

from kernel.model import Model
from storage import DESIGN, ROOT, checkpoint, dump, wait_for_load


PRODUCER = "eaab11948e7e03d846b5ee33844f7fa5599fabf9"
GIT_SOURCE = Path("/Users/ricfulop/OpenResearch/fuzzy-null-cone-gravity")
NAMES = DESIGN["observables"]["names"]


def rows(model, coords, action=None):
    n = model.n
    gram = coords @ coords.T / n
    spectrum = np.maximum(np.linalg.eigvalsh(gram)[::-1], 0)
    r2 = np.trace(gram)
    if action is None:
        action = model.boson(coords, model.adjoint(coords))[0]
    return np.r_[4 * action, np.sqrt(r2), r2, action / (n * r2)**2,
                 (spectrum[2] - spectrum[3]) / r2, (spectrum[3] - spectrum[4]) / r2,
                 spectrum]


def iso_rows(model, radius, seed):
    rng = np.random.default_rng(seed)
    result = []
    for r in radius:
        x = rng.standard_normal((10, model.d))
        x *= r * np.sqrt(model.n) / np.linalg.norm(x)
        result.append(rows(model, x))
    return np.array(result)


def archive():
    begin = time.process_time()
    load = wait_for_load()
    result = {}
    for n, run in ((3, "S1a_A"), (4, "P_A")):
        model = Model(n)
        values, weights, inputs = [], [], []
        for chunk in range(3):
            source = ("exploratory/wave23_track23h_ikkt_su4_replica_exchange/"
                      f"runs/{run}/measure_c{chunk:03d}.npz")
            data = subprocess.check_output(["git", "-C", str(GIT_SOURCE), "show",
                                            f"{PRODUCER}:{source}"])
            inputs.append({"path": source, "sha256": hashlib.sha256(data).hexdigest()})
            with np.load(BytesIO(data), allow_pickle=False) as saved:
                sweeps, i, j = np.intersect1d(saved["c_sweep"], saved["m_sweep"],
                                              return_indices=True)
                assert len(sweeps) == len(saved["c_sweep"])
                assert np.array_equal(saved["c_walker"][i, -1], saved["m_walker"][j, -1])
                values.extend(rows(model, x.astype(float)) for x in saved["c_X"][i, -1])
                weights.extend(saved["m_phase_re"][j, -1] + 1j * saved["m_phase_im"][j, -1])
        values = np.array(values)
        control = iso_rows(model, values[:, 1], 24010)
        path = ROOT / "chains" / f"polarized_su{n}.npz"
        checkpoint(path, values=values, phase=weights, control=control)
        result[str(n)] = {"count": len(values), "inputs": inputs}
    result["commit"] = PRODUCER
    result["load1"] = load
    result["cpu_seconds"] = time.process_time() - begin
    dump(ROOT / "archive_log.json", result)
    print("archive", result["3"]["count"], result["4"]["count"], flush=True)
