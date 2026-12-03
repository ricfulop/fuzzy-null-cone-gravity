"""Build (once) and cache main's Attack 1 R=8 coupled cone.

The cone is rebuilt from main's exact_sum_rules_4d.py at the branch base
(35f67a9). Nothing from Gate 3 or Track 15E is used. The cache stores the
raw binary64 rows, the equilibrated rows of one full-system equilibration and
the state labels, so the audit can be replayed without the slow mpmath build.
"""

from __future__ import annotations

import json
import time

import numpy as np

from audit_common import ATTACK1_BUILDER, CACHE, load_module, sha256

CACHE_NPZ = CACHE / "r8_cone.npz"
CACHE_META = CACHE / "r8_metas.json"
VEC_KEYS = ("v_pole_f", "v_g0_f", "v_a3_f", "v_a3sq_f", "v_f0_f")
RAW_KEYS = ("M_sc_raw", "M_0p_raw", "M_4p_raw", "M_04_raw")
EQ_KEYS = ("M_sc_s", "M_0p_s", "M_4p_s", "M_04_s", "v_pole_s", "v_g0_s", "v_a3_s",
           "v_a3sq_s", "v_f0_s", "inv_c")


def _meta(m):
    return [m[0]] + [float(v) if not isinstance(v, str) else v for v in m[1:]]


def build():
    esr = load_module(ATTACK1_BUILDER, "attack1_exact_sum_rules_4d_main")
    t0 = time.time()
    ctx = esr.build_context(mode=esr.MODE_COUPLED, R=8, p_max_f=0.995, p_ir_f=0.01)
    eqs = esr.equilibrate_system(ctx)
    arrays = {k: np.asarray(ctx[k], dtype=np.float64) for k in VEC_KEYS + RAW_KEYS}
    arrays.update({"eq_" + k: np.asarray(eqs[k], dtype=np.float64) for k in EQ_KEYS})
    CACHE.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(CACHE_NPZ, **arrays)
    meta = {"sc_metas": [_meta(m) for m in ctx["sc_metas"]],
            "psd_metas": [_meta(m) for m in ctx["psd_metas"]],
            "nvar": int(ctx["nvar"]),
            "builder_sha256": sha256(ATTACK1_BUILDER),
            "build_seconds": time.time() - t0}
    CACHE_META.write_text(json.dumps(meta), encoding="utf-8")
    return meta


def load():
    if not (CACHE_NPZ.exists() and CACHE_META.exists()):
        build()
    meta = json.loads(CACHE_META.read_text(encoding="utf-8"))
    if meta["builder_sha256"] != sha256(ATTACK1_BUILDER):
        meta = build()
    with np.load(CACHE_NPZ) as z:
        arrays = {k: z[k] for k in z.files}
    return arrays, meta


if __name__ == "__main__":
    info = build()
    print("built", len(info["sc_metas"]), len(info["psd_metas"]), info["nvar"],
          round(info["build_seconds"], 1), "s")
