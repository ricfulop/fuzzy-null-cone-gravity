"""Classical basin check using the independent bosonic force.

Archived coefficient arrays are decoded using their declared basis orders.
Flow is run at omega=1 after rescaling, with a stationary-force event.
"""
import json
import math
import os
import resource

import numpy as np
from scipy.integrate import solve_ivp

from reanalysis import HERE, archived, write_json
from sampler import Model
from io import BytesIO

SPECTRA = {"(1,1,1)": [0,0,0], "(1,2)":[0,.75,.75], "(3)":[2,2,2]}


def label(m, coefficients):
    def force(time, y):
        x = y.reshape(10,m.d)
        adjoint = (x @ m.flat).reshape(10,m.d,m.d)
        return -m.boson(x,adjoint)[1].ravel()

    def stationary(t, y):
        return np.linalg.norm(force(t,y)) - 1e-5
    stationary.terminal = True
    sol = solve_ivp(force, (0.,480.), coefficients.ravel(), rtol=1e-6, atol=1e-8,
                    method="DOP853", events=stationary)
    x = np.einsum('ia,abc->ibc', sol.y[:,-1].reshape(10,m.d)[:3], m.basis)
    spectrum = np.linalg.eigvalsh(np.sum(x@x,axis=0))/(3/8)**2
    for name, target in SPECTRA.items():
        if np.max(np.abs(spectrum-target)) <= .05:
            return name
    return "other"


def occupancy(max_per_chain=64):
    model = Model(3,1)
    reverse = model.basis[[6,7,0,1,2,3,4,5],::-1,::-1]
    rotation = np.einsum("aij,bji->ab", reverse,model.basis).real
    assert np.allclose(rotation @ rotation.T,np.eye(8))
    result = {}
    manifest = json.loads(archived("runs/manifest.json"))
    for run in manifest["runs"]:
        if os.getloadavg()[0] > 16:
            raise SystemExit("load above 16")
        if run["role"] != "production" or run["Omega"] == 8:
            continue
        with np.load(BytesIO(archived(run["file"])),allow_pickle=False) as z:
            configs = z["confs"]
            take = np.linspace(0,len(configs)-1,min(len(configs),max_per_chain)).round().astype(int)
            phase = z["phase"].real[take*run["save_every"]]
            selected = configs[take]
            if run["sampler"]=="B":
                selected = selected @ rotation
            # Verify basis decoding using each archived initial Casimir spectrum.
            x = np.einsum('mia,abc->mibc', selected[:,:3],model.basis)
            assert np.max(np.abs(np.linalg.eigvalsh(np.sum(x@x,axis=1))
                                 - z["cas"][take*run["save_every"]])) < 1e-8
            labels = np.array([label(model, v/run["Omega"]) for v in selected])
            key = f'{run["sampler"]}:{run["Omega"]:g}'
            entry = result.setdefault(key, {"chains":[], "weighted":{}})
            numerator = {k:float(phase[labels==k].sum()) for k in (*SPECTRA,"other")}
            entry["chains"].append({"samples":len(take), "chain":run["id"],
                                   "phase":float(phase.sum()), "numerator":numerator})
    for entry in result.values():
        w = np.array([x["phase"] for x in entry["chains"]])
        for key in (*SPECTRA,"other"):
            a = np.array([x["numerator"][key] for x in entry["chains"]])
            jk = (a.sum()-a)/(w.sum()-w)
            entry["weighted"][key] = {"mean":float(a.sum()/w.sum()),
                                      "chain_se":float(math.sqrt((len(jk)-1)*np.var(jk)))}
    return result


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (1200, 1300))
    write_json(HERE/"basin_results.json", occupancy())
