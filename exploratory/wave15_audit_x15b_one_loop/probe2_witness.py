"""Probe 2: exact witnesses at q0 = 4e-4 (Track 15B's and the audit's own).

Usage: python3 probe2_witness.py [--dump DIR]
  --dump DIR  folder with Track 15B's assembled systems exported as .npz data
              (generated outside this folder by running 15B's own builder; read here as data).
Outputs results/probe2.json and witnesses/own_R{8,10}_x8_q4.json.
"""

from __future__ import annotations

import argparse
import json
import time
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

import numpy as np

import exact as ex
import ircore as ic
import solver as so

HERE = Path(__file__).resolve().parent
MIRROR_15B = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
                  "wave15-track15b-ir-matched-1loop-graviton-2026-12-02")
WAVE_EQ = ic.wave_rows(channels=("equal",))[0]
WAVE_OP = ic.wave_rows(channels=("opposite",))[0]


def load_15b_witness(r):
    data = json.loads((MIRROR_15B / f"primal_R{r}_cut_matched.json").read_text())
    w = [F(float.fromhex(h)) for h in data["dyadic_weights"]]
    for k, v in data["rational_corrections"].items():
        w[int(k)] += F(v)
    return w, data


def wave_norms(g):
    g = np.asarray(g, dtype=float)
    a, b = WAVE_EQ @ g, WAVE_OP @ g
    return dict(equal=float(np.linalg.norm(a)), opposite=float(np.linalg.norm(b)),
                combined=float(np.linalg.norm(np.r_[a, b])))


def family_diff(a, b, r):
    w = r + 1
    fam = dict(b2=slice(0, w), f2=slice(w, 2 * w), b3=slice(2 * w, 3 * w), mixed=slice(3 * w, 4 * w),
               cf3=slice(4 * w, 4 * w + 1), cf5=slice(4 * w + 1, 4 * w + 2))
    out = {}
    for k, sl in fam.items():
        aa, bb = a[..., sl], b[..., sl]
        scale = np.max(np.abs(bb))
        out[k] = float(np.max(np.abs(aa - bb)) / scale) if scale > 0 else float(np.max(np.abs(aa)))
    return out


def own_witness(r, factor, q0=4e-4, E=0.01, save=False):
    t0 = time.time()
    B = ic.build(r=r, q0=q0, E=E, factor=factor)
    R, C = B["rays"], B["cols"]["cut_matched"]
    info, x = so.joint(R.nn, R.psd, R.cn, R.cp, B["source"], C, wave=WAVE_EQ, wave_limit=0.25, phase=False)
    rec = dict(R=r, refinement=factor, q0=q0, E=E, solve=info)
    if info["status"] in ("Solved", "AlmostSolved"):
        w, rinfo = ex.repair(R.nn, R.psd, R.cn, R.cp, B["source"], C, x)
        chk = ex.check_witness(R.nn, R.psd, R.cn, R.cp, B["source"], C, w, wave=WAVE_EQ, wave_limit=0.25)
        rec.update(repair=rinfo, check=chk, wave=wave_norms(chk["wilson"]))
        # also check against caps larger by the factor x (audit cap derivation): implied by tighter caps
        if save:
            corr = {str(j): str(w[j] - ex.to_frac(x[j])) for j in rinfo["pivots"] if w[j] != ex.to_frac(x[j])}
            digest = sha256(json.dumps([B["source"].tolist(), C.tolist()]).encode()).hexdigest()
            path = HERE / "witnesses" / f"own_R{r}_x{factor}_q4.json"
            path.parent.mkdir(exist_ok=True)
            path.write_text(json.dumps(dict(R=r, refinement=factor, q0=q0, E=E, layout="scalars,a,b,w,g",
                                            scalars=len(R.nn), blocks=len(R.psd),
                                            weights_hex=[float(v).hex() for v in x],
                                            rational_corrections=corr, source_cols_sha256=digest),
                                       separators=(",", ":"), allow_nan=False) + "\n")
            rec["witness_file"] = str(path.relative_to(HERE))
    rec["seconds"] = round(time.time() - t0, 1)
    return rec


def seeded_15b_on_rebuild(r):
    """15B's exact weights applied to the audit's independently rebuilt 8x system."""
    w15, _ = load_15b_witness(r)
    B = ic.build(r=r, q0=4e-4, E=0.01, factor=8)
    R, C = B["rays"], B["cols"]["cut_matched"]
    x = np.array([float(v) for v in w15])
    mat = ex.physical_matrix(R.nn, R.psd, C)
    resid = mat @ x - B["source"]
    w, rinfo = ex.repair(R.nn, R.psd, R.cn, R.cp, B["source"], C, x)
    chk = ex.check_witness(R.nn, R.psd, R.cn, R.cp, B["source"], C, w, wave=WAVE_EQ, wave_limit=0.25)
    return dict(R=r, float_residual_on_rebuild=float(np.max(np.abs(resid))),
                relative_residual=float(np.max(np.abs(resid) / np.maximum(np.abs(B["source"]), 1e-300))),
                repair=rinfo, check=chk)


def on_assembled(dump, r):
    w, data = load_15b_witness(r)
    D = np.load(Path(dump) / f"sys15b_R{r}_x8_q4.npz")
    digest = sha256(json.dumps([D["source"].tolist(), [[*map(float, row)] for row in D["cut"]]],
                               allow_nan=False).encode()).hexdigest()
    chk = ex.check_witness(D["nn"], D["psd"], D["cn"], D["cp"], D["source"], D["cut"], w,
                           wave=WAVE_EQ, wave_limit=0.25)
    return dict(R=r, sha256_matches_witness=digest == data["source_and_columns_sha256"], check=chk,
                wave=wave_norms(chk["wilson"]))


def rebuild_vs_assembled(dump, r, factor):
    D = np.load(Path(dump) / f"sys15b_R{r}_x{factor}_q4.npz")
    B = ic.build(r=r, q0=4e-4, E=0.01, factor=factor, modes=("none", "cut_matched", "soft"))
    R = B["rays"]
    out = dict(R=r, refinement=factor, shapes_match=bool(R.nn.shape == D["nn"].shape and R.psd.shape == D["psd"].shape),
               scalar_rays=family_diff(R.nn, D["nn"], r),
               block_equal=family_diff(R.psd[:, 0], D["psd"][:, 0], r),
               block_opposite=family_diff(R.psd[:, 1], D["psd"][:, 1], r),
               block_offdiag=family_diff(R.psd[:, 2], D["psd"][:, 2], r),
               scalar_caps=float(np.max(np.abs(R.cn - D["cn"]) / D["cn"])),
               block_caps=float(np.max(np.abs(R.cp[np.isfinite(R.cp)] - D["cp"][np.isfinite(D["cp"])]) / D["cp"][np.isfinite(D["cp"])])),
               source=family_diff(B["source"], D["source"], r),
               contacts_bare=family_diff(B["cols"]["none"].T, D["none"].T, r),
               contacts_cut_matched=family_diff(B["cols"]["cut_matched"].T, D["cut"].T, r),
               contacts_soft=family_diff(B["cols"]["soft"].T, D["soft"].T, r))
    soft_abs = float(np.max(np.abs(B["cols"]["soft"] - D["soft"])))
    out["contacts_soft_max_abs"] = soft_abs
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dump", type=str, default=None)
    args = ap.parse_args()
    res = {}
    if args.dump:
        res["15b_on_15b_assembled"] = [on_assembled(args.dump, r) for r in (8, 10)]
        res["rebuild_vs_15b_assembled"] = [rebuild_vs_assembled(args.dump, r, f) for r in (8, 10) for f in (8, 16)]
    res["15b_weights_on_audit_rebuild"] = [seeded_15b_on_rebuild(r) for r in (8, 10)]
    res["own_witnesses"] = [own_witness(r, f, save=(f == 8)) for r in (8, 10) for f in (8, 16)]
    out = HERE / "results" / "probe2.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(res, indent=1, allow_nan=False) + "\n")
    print(json.dumps(res, indent=1)[:6000])


if __name__ == "__main__":
    main()
