"""Stage 1 of the probe-2 audit: build and cache main's Attack 1 systems.

Imports only main's reference builder (exact_sum_rules_4d.py at the base commit);
nothing from the audited Gate 4 folder.  Each cached system is the full
equilibrated R-truncated coupled 3-helicity system, plus main's own heterotic
vectors from build_heterotic_uv_mp (massless-dilaton vector V_dil and the
heavy-state sum V_sum), mapped to the same equilibrated coordinates.

Usage: python3 sdp_build_cache.py --cache DIR [--only TAG]
"""
import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
ATTACK = REPO / "exploratory" / "nonstring_4d_graviton" / "attack1_extremal_spectrum"
EXPECTED_SHA = "71261fffbd47876a2efdb9fdcae86e8085dae8f308e56b276eda8ba96131bc44"

# (tag, R, n_m2, n_b, j_max): Gate 4's two grids at R=6 and R=8 (fine), plus main's default grid.
CONFIGS = [
    ("R6_gate4grid", 6, 6, 8, 8),
    ("R8_gate4fine", 8, 48, 72, 40),
    ("R8_default", 8, 100, 160, 40),
]


def build(tag, R, n_m2, n_b, j_max, cache):
    sys.path.insert(0, str(ATTACK))
    import exact_sum_rules_4d as esr

    t0 = time.time()
    ctx = esr.build_context(mode=esr.MODE_COUPLED, R=R, p_max_f=0.995, p_ir_f=0.01,
                            n_m2=n_m2, n_b=n_b, j_max_discrete=j_max)
    t_ctx = time.time() - t0
    eq = esr.equilibrate_system(ctx)
    het = esr.build_heterotic_uv_mp(ctx, n_terms=300)
    inv_c = eq["inv_c"]
    v_dil_f = np.array([float(x) for x in het["V_dil_mp"]])
    v_sum_f = np.array([float(x) for x in het["V_sum_mp"]])
    out = cache / f"{tag}.npz"
    np.savez_compressed(
        out,
        M_sc_s=eq["M_sc_s"], M_0p_s=eq["M_0p_s"], M_4p_s=eq["M_4p_s"], M_04_s=eq["M_04_s"],
        v_pole_s=eq["v_pole_s"], v_g0_s=eq["v_g0_s"], v_a3_s=eq["v_a3_s"], v_a3sq_s=eq["v_a3sq_s"],
        v_f0_s=eq["v_f0_s"], v_dil_s=v_dil_f * inv_c, v_sum_s=v_sum_f * inv_c, inv_c=inv_c,
        sc_metas=np.array([repr(tuple(m)) for m in ctx["sc_metas"]]),
        psd_metas=np.array([repr(tuple(m)) for m in ctx["psd_metas"]]),
    )
    info = {"tag": tag, "R": R, "n_m2": n_m2, "n_b": n_b, "j_max": j_max,
            "scalar_rows": int(eq["M_sc_s"].shape[0]), "psd_blocks": int(eq["M_0p_s"].shape[0]),
            "equations": int(eq["M_sc_s"].shape[1]), "build_seconds": round(time.time() - t0, 1),
            "context_seconds": round(t_ctx, 1)}
    (cache / f"{tag}.json").write_text(json.dumps(info, indent=2) + "\n")
    print(json.dumps(info), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--only", default=None)
    args = parser.parse_args()
    sha = hashlib.sha256((ATTACK / "exact_sum_rules_4d.py").read_bytes()).hexdigest()
    if sha != EXPECTED_SHA:
        raise SystemExit(f"builder hash mismatch: {sha}")
    args.cache.mkdir(parents=True, exist_ok=True)
    for cfg in CONFIGS:
        if args.only and cfg[0] != args.only:
            continue
        build(*cfg, cache=args.cache)


if __name__ == "__main__":
    main()
