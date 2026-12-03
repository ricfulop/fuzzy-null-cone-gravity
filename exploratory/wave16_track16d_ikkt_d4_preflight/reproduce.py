"""Regenerate every result of Wave 16 Track 16D (CPU only, local, no network).

Usage (from this folder, thread caps exported as in decisions.tsv):
    python3 reproduce.py                 # p1 p2 p3 p4 pikkt scaling figures  (~2 CPU-minutes)
    python3 reproduce.py mc              # also the HMC runs SU(2), SU(3), SU(4)  (~6 CPU-minutes, one at a time)
    python3 reproduce.py p3 figures      # any subset of stages
Outputs go to results/*.json (allow_nan=False) and figures/*.png|pdf.  The Lean file is checked by
test_wave16_track16d.py (lean/D4Preflight.lean).
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")


def dump(name, obj):
    os.makedirs(RES, exist_ok=True)
    with open(os.path.join(RES, name), "w") as fh:
        json.dump(obj, fh, indent=1, allow_nan=False)
        fh.write("\n")


def stage_p1():
    import p1_sign
    dump("p1_sign.json", p1_sign.main(1200))


def stage_p2():
    import su2_reduction as s
    out = s.anchor(1.0)
    lim = []
    for om in (0.02, 0.05, 0.1, 0.2, 0.5, 5.0, 20.0):
        a = s.nested_quadrature(om, 128, 96)["e1"]
        b = s.nested_quadrature(om, 160, 128)["e1"]
        # 2 Omega^2 <Tr X_1^2> with <Tr X_1^2> = <e1>/4; limits N - 1 = 1 (Omega -> 0) and F = 3 (Omega -> inf)
        lim.append({"omega": om, "two_omega2_TrX1sq_res1": 2 * om ** 2 * a / 4.0,
                    "two_omega2_TrX1sq_res2": 2 * om ** 2 * b / 4.0})
    out["limit_checks"] = {"rows": lim, "expected_small_omega": 1.0, "expected_large_omega": 3.0}
    out["criterion"] = {"tolerance": 1e-8, "pass": bool(out["abs_diff"] <= 1e-8)}
    dump("p2_anchor.json", out)


def run_json(script, args, outname, logname):
    with open(os.path.join(RES, outname), "w") as fo, open(os.path.join(HERE, "logs", logname), "w") as fe:
        subprocess.run([sys.executable, os.path.join(HERE, script), *args], stdout=fo, stderr=fe, check=True, cwd=HERE)


def stage_p3():
    run_json("p3_certified.py", ["p3"], "p3_bootstrap.json", "p3.log")


def stage_p4():
    run_json("p3_certified.py", ["p4"], "p4_bracket.json", "p4.log")


def stage_mc():
    for N, chains, traj, eps, nlf, seed in ((2, 256, 2000, 0.2, 8, 16002), (3, 256, 2000, 0.15, 10, 16003),
                                            (4, 128, 600, 0.12, 12, 16004)):
        run_json("mc_hmc.py", [str(N), str(chains), str(traj), str(eps), str(nlf), str(seed)],
                 f"mc_su{N}.json", f"mc_su{N}.log")


def stage_pikkt():
    import pikkt_n2_localization
    dump("pikkt_n2.json", pikkt_n2_localization.main())


def stage_scaling():
    import scaling_forecast
    dump("scaling_forecast.json", scaling_forecast.forecast())


def stage_figures():
    import make_figures
    make_figures.main()


STAGES = {"p1": stage_p1, "p2": stage_p2, "mc": stage_mc, "p3": stage_p3, "p4": stage_p4,
          "pikkt": stage_pikkt, "scaling": stage_scaling, "figures": stage_figures}
DEFAULT = ["p1", "p2", "p3", "p4", "pikkt", "scaling", "figures"]

if __name__ == "__main__":
    os.makedirs(os.path.join(HERE, "logs"), exist_ok=True)
    want = sys.argv[1:] or DEFAULT
    if want == ["mc"]:
        want = ["mc"] + DEFAULT
    for st in want:
        print(f"[reproduce] {st}", file=sys.stderr, flush=True)
        STAGES[st]()
