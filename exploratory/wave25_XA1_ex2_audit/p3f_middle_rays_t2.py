"""X-A1-Ex2 audit P3f: the P3c (K1, even l >= 202) and P3d (K2, all l >= 201) T2 certificates on the middle rays.

Zero target imports. Same code paths as p3c_t2_k1_margin.run_ray and p3d_t2_k2_margin.run_ray (identical grids,
lemmas and exact Fraction enclosures), applied to 5pi/8, 3pi/4 and 7pi/8 so the T2 tier is replayed on all five rays.
E2's printed T2 margins are read from the gate-checked results JSON for comparison only.
Run: PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project --with python-flint==0.9.0 \
       --with mpmath --with sympy --with numpy python p3f_middle_rays_t2.py
"""
import json
import time
from pathlib import Path

import p2b_e1_exact_layer as P2B
import p3c_t2_k1_margin as P3C
import p3d_t2_k2_margin as P3D

HERE = Path(__file__).resolve().parent
RAYS = ("5pi/8", "3pi/4", "7pi/8")


def main():
    t0 = time.time()
    tgt = json.loads(P2B.git_show("results/e2_allspin_certification.json"))["rays"]
    lemma = P3C.monotone_lemma()
    out_rays = {}
    for name in RAYS:
        tr = time.time()
        k1 = P3C.run_ray(name)
        k1["E2_ig1_min_margin"] = tgt[name]["T2"]["ig1_min_margin_on_x0_to_1"]
        k2 = P3D.run_ray(name)
        k2 = {k: v for k, v in k2.items() if k not in ("bdy_terms", "ibp_numeric")}
        k2["E2_ig2_min_margin"] = tgt[name]["T2"]["ig2_min_margin_on_x0_to_1"]
        out_rays[name] = {"K1": k1, "K2": k2, "sec": round(time.time() - tr, 1)}
        print(name, json.dumps(out_rays[name])[:1200], flush=True)
    ok = lemma and all(v["K1"]["certified"] and v["K2"]["certified"] for v in out_rays.values())
    res = {"schema": "wave25_XA1_ex2_audit_p3f_v1", "target_commit": P2B.TCOMMIT,
           "k1": {"l_min": P3C.L_MIN, "grid": [P3C.NP, P3C.NX]}, "k2": {"l_min": P3D.L_MIN, "grid": [P3D.NP, P3D.NX]},
           "x0": str(P3C.X0), "monotone_r_lemma": lemma, "rays": out_rays,
           "elapsed_sec": round(time.time() - t0, 1), "P3f_pass": bool(ok)}
    (HERE / "p3f_results.json").write_text(json.dumps(res, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print("P3f_pass", res["P3f_pass"], res["elapsed_sec"])


if __name__ == "__main__":
    main()
