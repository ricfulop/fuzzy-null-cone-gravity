"""Export lean parity fixtures from the pinned baseline objects."""
import io
import json
import subprocess
from pathlib import Path

import numpy as np

from reference_model import Model
from reference_dense import DenseReference

I_DIR = "eefeaf0b054e809864cac72757271c0107540127:exploratory/wave24_track24i_ikkt_unpolarized_reweighting_preflight"
P_DIR = "99925516696aa2730ba11846063545de13d03381:exploratory/wave24_track24p_ikkt_su5_spark_cpu_pilot"


def read(ref):
    return subprocess.check_output(["git", "show", ref])


def fixed_i():
    rng = np.random.default_rng(24000)
    for n in (2, 3, 4):
        model = Model(n)
        for index in range(3):
            x = rng.normal(0, .45, (10, model.d))
            if index == 1:
                x *= .35
                x[:, -(n-1):] += rng.normal(0, .8, (10, n-1))
            if index == 2:
                x = model.reference + x * .23
            rng.standard_normal(x.shape)
            if n == 4:
                yield f"24I-fixed-{index}", x
    for start in ("spread", "commuting"):
        for chunk in (0, 4, 8):
            name = f"chains/su4_{start}_{chunk:04}.npz"
            with np.load(io.BytesIO(read(f"{I_DIR}/{name}")), allow_pickle=False) as f:
                yield f"24I-{start}-endpoint-{chunk}", f["final_position"]


def frame(source, model, dense, x, archived=None):
    adj = model.adjoint(x)
    sb, grad_sb = model.boson(x, adj)
    independent_matrix = dense.matrix(dense.to_matrices(x))
    action, logpf, phase, grad = dense.evaluate(x)
    if archived is not None:
        assert abs(phase - complex(*archived["phase"])) < 1e-12
        assert abs(action - archived["action"]) < 1e-12
        assert np.linalg.norm(grad - archived["gradient"]) / np.linalg.norm(grad) < 1e-12
    return {
        "source": source, "coords": np.asarray(x).tolist(),
        "matrix_residual_cpu": float(np.max(np.abs(model.matrix(adj) - independent_matrix))),
        "action": action, "logpf": logpf, "phase": [phase.real, phase.imag],
        "force": grad.tolist(), "boson_force": grad_sb.tolist(),
    }


def main():
    four, five = Model(4), Model(5)
    dense4, dense5 = (DenseReference(m.basis, m.reference) for m in (four, five))
    p = json.loads(read(f"{P_DIR}/results/kernel.json"))["cases"]
    fixtures = {
        "4": [frame(name, four, dense4, x) for name, x in fixed_i()],
        "5": [frame(f"24P-fixed-{c['index']}", five, dense5,
                    np.array(c["config"]), c) for c in p],
    }
    Path(__file__).with_name("kernel_fixtures.json").write_text(
        json.dumps(fixtures, allow_nan=False, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
