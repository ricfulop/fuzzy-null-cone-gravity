"""Local cost comparison for X18D's own exact determinant dynamics."""
import os
import resource
import time

import numpy as np

from reanalysis import HERE, write_json
from sampler import Model, phase_skew, verlet


def benchmark():
    if os.getloadavg()[0] > 16:
        raise SystemExit("load above 16")
    resource.setrlimit(resource.RLIMIT_CPU, (120, 150))
    results = {}
    for n in (3,4):
        model = Model(n,4.2)
        rng = np.random.default_rng(918+n)
        x = model.initial(n,rng)
        cache = model.evaluate(x)
        times = []
        pf_times = []
        accepted = []
        for j in range(45):
            if os.getloadavg()[0] > 16:
                raise SystemExit("load above 16")
            p = rng.normal(size=x.shape)
            start = time.process_time()
            y, q, trial = verlet(model,x,p,cache,.085,18)
            delta = trial[0]-cache[0] + (np.sum(q*q)-np.sum(p*p))/2
            accept = np.log(rng.random()) < -delta
            if accept:
                x, cache = y, trial
            if j >= 5:
                times.append(time.process_time()-start)
                accepted.append(bool(accept))
            start = time.process_time()
            phase_skew(cache[2])
            if j >= 5:
                pf_times.append(time.process_time()-start)
        results[str(n)] = {"verlets":40, "steps":18, "step_size":.085,
                           "median_hmc_cpu_sec":float(np.median(times)),
                           "median_skew_elimination_cpu_sec":float(np.median(pf_times)),
                           "accept":float(np.mean(accepted)),
                           "hmc_cpu_secs":times,"skew_cpu_secs":pf_times}
    return {"load_at_end":os.getloadavg()[0], "raw":results,
            "hmc_ratio_4_to_3":results["4"]["median_hmc_cpu_sec"]/results["3"]["median_hmc_cpu_sec"],
            "skew_ratio_4_to_3":results["4"]["median_skew_elimination_cpu_sec"]/
                               results["3"]["median_skew_elimination_cpu_sec"]}


if __name__ == "__main__":
    write_json(HERE/"timing.json", benchmark())
