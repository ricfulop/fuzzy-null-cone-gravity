"""Dense colour-explicit validation of every active beta coordinate."""
import numpy as np

from mv_betas import both, raw_betas
from mv_state import PHASES, phase


def evaluate(reference):
    comparison = {}
    for name in PHASES:
        target = reference[name]
        model = phase(name)
        state = np.array([target["test_state"][key] for key in model.names])
        dense = raw_betas(model,state[:3],*model.embed(state),dense=True)
        fast = both(model,state)
        result = {}
        for loop, (data, compact) in enumerate(zip(dense,fast,strict=True),1):
            vector = model.project(*data)
            reference_orders = {}
            for target_branch in ("engine","oracle"):
                named = dict(zip(target["active_coupling_names"],target[f"{target_branch}_beta_{loop}loop"],strict=True))
                reference_orders[target_branch] = max(abs(v-named[k]) for k,v in zip(model.names,vector,strict=True))
            yhat, lhat = model.embed(vector)
            scalar = (data[2]-lhat).copy()
            scalar[(-1,)*4] = 0
            result[str(loop)] = {
                "vector": dict(zip(model.names,map(float,vector),strict=True)),
                "reference_residual": reference_orders,
                "compressed_residual": float(np.max(abs(vector-compact))),
                "out_of_basis_yukawa": float(np.max(abs(data[1]-yhat))),
                "out_of_basis_scalar": float(np.max(abs(scalar))),
            }
        comparison[name] = result
    return comparison
