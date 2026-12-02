"""Run independent CPU references, finite-N Hessian signs and phase-lifted SDPs."""

from concurrent.futures import ProcessPoolExecutor, as_completed
from time import perf_counter

from ensemble import ensemble_point
from run_preflight import event, export
from saddles import run_saddles


def configurations():
    return [
        {"n": n, "dimension": d, "split": {4: 2, 6: 3, 10: 4}[d], "contrast": 0.15, "mode": "hessian"}
        for n in (8, 6, 4) for d in (10, 6, 4)
    ] + [
        {"n": n, "signature": sig, "mode": "reference"}
        for n in (4, 3, 2) for sig in ("L", "E")
    ] + [
        {"n": 4, "signature": sig, "contrast": 0.15, "mode": "sdp"}
        for sig in ("E", "L")
    ] + [
        {"n": 4, "mass2": 0.0, "omega": 0.35, "flux_axes": axes, "mode": "polarised"}
        for axes in ((1, 2, 3), (0, 4, 5))
    ] + [
        {"n": 4, "signature": "L", "omega": 0.35, "mode": "polarised"},
    ]


def main():
    event(step=1, of=1, unit="environment")
    start = perf_counter()
    event(phase="saddles", step=0, of=1, unit="audit")
    saddle_data = run_saddles()
    export("saddle_results.json", saddle_data)
    print("PARITY maximum score relative error =", max(
        row["holomorphic_score_relative_error"] for row in saddle_data["algebra"]["points"]
    ), flush=True)
    for name, data in saddle_data["wave11_replay"].items():
        e_log, l_log = data["E"]["log_coefficients"], data["L"]["log_coefficients"]
        print(f"PF {name} E cubic={e_log and e_log['cubic']} L cubic={l_log and l_log['cubic']}",
              flush=True)
    event(step=1)
    config = configurations()
    event(phase="ensembles", step=0, of=len(config), unit="points")
    rows = []
    with ProcessPoolExecutor(max_workers=4) as pool:
        futures = [pool.submit(ensemble_point, point) for point in config]
        for future in as_completed(futures):
            row = future.result()
            rows.append(row)
            c = row["config"]
            d, n, sig = c.get("dimension", 10), c["n"], c.get("signature", "E")
            phase = row["overlap"]["abs_mean"]
            sign = row.get("trace_sign", {})
            print(
                f"ENSEMBLE {c['mode']} {sig} D={d} N={n} "
                f"phase={phase:.6f} resolved={row['phase_full_denominator_resolved']} "
                f"step_accept={[round(x['acceptance'], 3) for x in row['chains']]} "
                f"signs={sign} wall={row['elapsed_s']:.2f}s", flush=True,
            )
            point = f"{c['mode']} {sig} D={d} N={n}"
            if c["mode"] == "polarised":
                point += f" flux={c.get('flux_axes', (1, 2, 3))}"
            event(row="survey", m={"point": point, "overlap": phase})
            event(step=len(rows), t=perf_counter()-start)
    export("ensemble_results.json", {
        "elapsed_cpu_wall_s": perf_counter()-start,
        "points": sorted(rows, key=lambda r: config.index(r["config"])),
    })
    print(f"FINAL finite ensembles={len(rows)} local dollar cost=0", flush=True)
    event(m={"points_complete": len(rows)})


if __name__ == "__main__":
    main()
