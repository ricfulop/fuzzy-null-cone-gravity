"""Isolated entry point for calls to immutable reference code."""
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
import sys

action, directory = sys.argv[1:]
root = Path(directory)
sys.path[:0] = [str(root), str(root/"reference")]
data = json.load(sys.stdin)
if action == "reduce":
    import verdict
    result = verdict.reduce(data)
elif action == "gate":
    spec = spec_from_file_location("pinned_gate", root/"uv_eft_gate.py")
    gate = module_from_spec(spec)
    sys.modules[spec.name] = gate
    spec.loader.exec_module(gate)
    bounds = gate.load_certified_bounds(root)
    result = []
    for payload in data:
        res = gate.evaluate_uv_vacuum(payload, bounds=bounds)
        result.append({key: res.get(key) for key in ("status", "min_coupled_margin",
                                                     "min_single_channel_margin", "validation_errors")})
elif action == "oracle":
    import tensor_rge as tr
    phases = [[False, 0, 0, False, False, False], [True, 0, 0, False, False, False],
              [True, 2, 0, False, False, False], [True, 2, 2, False, False, False],
              [True, 2, 2, False, True, False], [True, 2, 2, True, False, False],
              [True, 2, 2, True, True, False], [True, 2, 2, True, True, True]]
    dense = [tr.verify_engine_against_mv_oracle(tuple(phase), seed=seed, include_relevant=True)
              for seed in (701, 1703) for phase in phases]

    import numpy as np

    gauge = []
    for phase in phases:
        _, nd, nq, _, phi1, phi2 = phase
        one = np.array([41/10, -19/6, -7.])
        two = np.array([[199/50, 27/10, 44/5], [9/10, 35/6, 12.], [11/10, 9/2, -26.]])
        cg = np.array([0., 2., 3.])
        for count, dim, casimirs, scalar in (
                (nd, 3, [1/15, 0., 4/3], False),
                (nq, 6, [1/60, 3/4, 4/3], False),
                (int(phi1)+int(phi2), 2, [3/20, 3/4, 0.], True)):
            c = np.array(casimirs)
            index = count * dim*c / np.array([1., 3., 8.])
            one += (1/3 if scalar else 4/3)*index
            two += 4*np.outer(index,c)+np.diag((2/3 if scalar else 20/3)*index*cg)
        engine = tr.get_engine(tuple(phase), include_relevant=True)
        for couplings in ([.46,.63,1.13],[.56,.52,.57]):
            state = np.zeros(tr.NSTATE)
            state[:3] = g = np.array(couplings)
            first, second = engine.eval_betas(state)
            gauge.append({"phase":phase,"gauge":couplings,
                          "one_loop_max_err":float(np.max(np.abs(first[:3]/g**3-one))),
                          "two_loop_max_err":float(np.max(np.abs(second[:3]/g**3-two@(g*g))))})
    result = {"dense":dense, "gauge":gauge}
else:
    raise ValueError(action)
print(json.dumps(result, sort_keys=True, allow_nan=False))
