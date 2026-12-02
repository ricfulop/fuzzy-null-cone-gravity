"""Check N=3 signed-sector mixing and refine the N=2 Lorentzian comparison."""

from concurrent.futures import ProcessPoolExecutor, as_completed
from time import perf_counter

import numpy as np

from ensemble import history, summarize, tilt_to_positive_quartic
from exact_su2 import refined_lorentzian_reference
from ikkt import Model
from preflight import combine_chains, compare_observables, langevin
from run_preflight import event, export


def softened_chain(signature, rho, seed):
    model = Model(3, signature=signature)
    return history(model, seed, 220, 1200, 7, tilt_to_positive_quartic(model),
                   Model.observables, floor=rho)


def refined_chain(step, seed):
    model = Model(2, signature="L")
    return langevin(model, seed, step, warm=8, block_time=4, cap=3.0)


def main():
    event(step=1, of=1, unit="environment")
    start = perf_counter()
    event(phase="quadrature", step=0, of=1, unit="reference")
    exact_l2 = refined_lorentzian_reference()
    print(f"SU2 Lorentzian spectral integral {exact_l2}", flush=True)
    event(step=1)
    event(phase="mixing_check", step=0, of=18, unit="chains")
    seeds = (1260, 5231, 4492)
    reference_arms = [(sig, floor) for sig in ("E", "L") for floor in (0.16, 0.30)]
    cl_steps = (0.003, 0.0015)
    summaries = {k: [] for k in (*reference_arms, *cl_steps)}
    with ProcessPoolExecutor(max_workers=4) as pool:
        futures = {
            pool.submit(softened_chain, *arm, seed): arm
            for arm in reference_arms for seed in seeds
        }
        futures.update({pool.submit(refined_chain, step, seed): step for step in cl_steps for seed in seeds})
        for idx, future in enumerate(as_completed(futures), 1):
            key = futures[future]
            row = future.result()
            summaries[key].append(row)
            print(f"CHAIN {key} seed={row['seed']} complete", flush=True)
            event(step=idx, t=perf_counter()-start)
    arms = []
    for sig, floor in reference_arms:
        model = Model(3, signature=sig)
        chains = sorted(summaries[sig, floor], key=lambda r: r["seed"])
        row, _, _ = summarize(model, chains, projected=sig == "E")
        row.update(signature=sig, rho=floor, contour=tilt_to_positive_quartic(model).astype(complex).tolist())
        row["contour"] = [{"re": value.real, "im": value.imag} for value in row["contour"]]
        arms.append(row)
        print(
            f"REFINED N=3 {sig} rho={floor} phase={row['overlap']['abs_mean']:.6f} "
            f"denominator_z={row['overlap']['denominator_z']:.4f} "
            f"resolved={row['phase_full_denominator_resolved']}", flush=True,
        )
    refined = []
    for step in cl_steps:
        chain = combine_chains(sorted(summaries[step], key=lambda r: r["seed"]))
        comparison = compare_observables(chain["moments"], exact_l2)
        refined.append({"step": step, "comparison": comparison, **chain})
        print(
            f"REFINED N=2 L dt={step}: Re(x0sq)={chain['moments']['x0sq']['re']:.6f} "
            f"matched={all(row['pass'] for row in comparison.values())}", flush=True,
        )
    export("small_n_checks.json", {
        "elapsed_cpu_wall_s": perf_counter()-start,
        "lorentzian_su2_quadrature": exact_l2,
        "reweighted_su3": arms,
        "refined_lorentzian_langevin": refined,
    })
    print("FINAL independent small-N checks complete", flush=True)
    event(m={"complete": 1})


if __name__ == "__main__":
    main()
