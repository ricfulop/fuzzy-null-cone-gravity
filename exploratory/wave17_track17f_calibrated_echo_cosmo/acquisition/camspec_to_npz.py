"""Cut and factor the CamSpec PR4 (NPIPE 12.6cl) TTTEEE likelihood data for the Track 17F fits.

usage: python3 -I acquisition/camspec_to_npz.py <CamSpec_NPIPE.zip> <out_dir> <log.json>

Self-contained (numpy only), run in isolated mode on the untrusted archive. It follows Cobaya's native
reader (planck_2018_CamSpec_python.init_params, Cobaya commit b76b6fe) with the TTTEEE selection
use_cl = 143x143 217x217 143x217 TE EE and no use_range: the covariance is float32 (file name without
'64.bin'), the data vector concatenates every spectrum's full range, and the used indices are cut from
both. Outputs: <out_dir>/camspec_npipe_data.npz (data vector, multipole ranges) and
<out_dir>/camspec_npipe_chol.npy (lower Cholesky factor of the cut covariance, float64), so that
chi^2 = |L^-1 (data - model)|^2 equals Cobaya's delta^T C^-1 delta.
"""
import hashlib
import io
import json
import sys
import zipfile

import numpy as np

USE_CL = ("143x143", "217x217", "143x217", "TE", "EE")
ROOT = "CamSpec_NPIPE/"


def sha256(path):
    with open(path, "rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def main(zpath, out_dir, log_path):
    z = zipfile.ZipFile(zpath)
    ranges = [ln.split() for ln in z.read(ROOT + "like_NPIPE_12.6_unified_data_ranges.txt").decode("utf-8-sig")
              .splitlines() if ln.strip()]
    spectra = np.loadtxt(io.BytesIO(z.read(ROOT + "like_NPIPE_12.6_unified_spectra.txt")))
    data, used, names, lmin, lmax = [], [], [], [], []
    nx = 0
    for i, (tp, lo, hi) in enumerate(ranges):
        lo, hi = int(lo), int(hi)
        n = hi - lo + 1
        data.append(spectra[lo:hi + 1, i])
        if tp in USE_CL:
            used.append(np.arange(nx, nx + n))
            names.append(tp)
            lmin.append(lo)
            lmax.append(hi)
        nx += n
    raw = np.frombuffer(z.read(ROOT + "like_NPIPE_12.6_unified_cov.bin"), dtype=np.float32)
    if raw.size != nx * nx:
        raise ValueError("covariance size does not match the data ranges")
    idx = np.concatenate(used)
    cov = raw.reshape(nx, nx)[np.ix_(idx, idx)].astype(np.float64)
    del raw
    vec = np.concatenate(data)[idx]
    chol = np.linalg.cholesky(cov)
    # check the factor against a direct solve on a random vector (Cobaya uses inv(cov))
    rng = np.random.default_rng(1)
    v = rng.standard_normal(vec.size)
    direct = float(v @ np.linalg.solve(cov, v))
    w = np.linalg.solve(chol, v)
    via_chol = float(w @ w)
    np.savez(f"{out_dir}/camspec_npipe_data.npz", data=vec, names=np.array(names), lmin=np.array(lmin),
             lmax=np.array(lmax), ranges_all=np.array([[r[0], r[1], r[2]] for r in ranges]))
    np.save(f"{out_dir}/camspec_npipe_chol.npy", chol)
    log = {"input": zpath, "input_sha256": sha256(zpath), "use_cl": list(USE_CL),
           "data_ranges_all": ranges, "n_total": nx, "n_used": int(vec.size),
           "used_ranges": [[n, a, b] for n, a, b in zip(names, lmin, lmax)],
           "chol_check": {"direct_quadratic_form": direct, "cholesky_quadratic_form": via_chol,
                          "relative_difference": abs(direct - via_chol) / direct},
           "outputs": {"camspec_npipe_data.npz": sha256(f"{out_dir}/camspec_npipe_data.npz"),
                       "camspec_npipe_chol.npy": sha256(f"{out_dir}/camspec_npipe_chol.npy")}}
    with open(log_path, "w") as fh:
        fh.write(json.dumps(log, indent=1, allow_nan=False) + "\n")
    print(json.dumps(log, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:4])
