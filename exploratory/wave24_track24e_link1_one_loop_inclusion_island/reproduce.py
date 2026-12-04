"""Rebuild Track 24E from its frozen gate.

  ./py.sh reproduce.py          quick: exact replays and every downstream result (about 1 CPU-minute)
  ./py.sh reproduce.py --full   also recomputes the Arb one-loop enclosures, the support bounds
                                and the window bounding boxes (about 15 CPU-minutes)

Every stage checks the 1-minute load average (light-load rule) before it starts and runs in
this single process (flint is single-threaded; BLAS capped at 2 threads by config.sh).
"""
import argparse
import sys
import time

import common24e as c


def stage(name, fn, log):
    c.wait_for_load(log=log)
    t0 = time.process_time()
    out = fn()
    print(f"[{name}] done in {time.process_time() - t0:.1f} CPU-s", file=log, flush=True)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", action="store_true")
    args = ap.parse_args(argv)
    log = sys.stderr
    import figures24e
    import island24e
    import lean_check24e
    import lean_gen24e
    import matching24e
    import observable24e
    import one_loop_ab
    import results24e
    import run_c5
    import support24e
    import witness24e

    if args.full:
        res = stage("one_loop_ab", one_loop_ab.run, log)
        c.write_json("certificates/one_loop_ab.json", res)

        def sup():
            r = support24e.run()
            ref = support24e.crosscheck_21g()
            r["crosscheck_21g_R1"] = {"vendored_raw_upper": c.fstr(ref), "ours": r["rows"]["R1"]["N_upper"],
                                      "equal": c.Q(r["rows"]["R1"]["N_upper"]) == ref}
            return r
        c.write_json("certificates/support.json", stage("support", sup, log))
        c.write_json("certificates/inner_box.json", stage("inner_box", witness24e.run, log))
        c.write_json("certificates/bounding_boxes.json", stage("bounding_boxes", island24e.run, log))
    else:
        def replay():
            cl, V = witness24e.matrix()
            data = c.read_json("certificates/inner_box.json")
            r = [c.Q(x) for x in data["r"]]
            assert witness24e.verify_box(V, data["vertex_certificates"], r), "inner box replay failed"
            return True
        stage("inner_box_replay", replay, log)
    c.write_json("results/c5_runs.json", stage("c5", run_c5.run, log))
    c.write_json("results/matching.json", stage("matching", matching24e.run, log))
    c.write_json("observable_map.json", stage("observable", observable24e.run, log))
    res = stage("results", results24e.run, log)
    c.write_json("results.json", res)
    c.write_json("wave24_handoff.json", results24e.handoff(res))
    stage("figures", lambda: [f() for f in (figures24e.fig_one_loop, figures24e.fig_inclusion,
                                            figures24e.fig_boxes)], log)
    (c.ROOT / "lean").mkdir(exist_ok=True)
    (c.ROOT / "lean" / "Link1.lean").write_text(lean_gen24e.build())
    c.write_json("lean/status.json", stage("lean", lean_check24e.run, log))
    print(res["verdict"]["verdict"], res["verdict"]["grades"])


if __name__ == "__main__":
    main()
