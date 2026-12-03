"""Compact the ACT DR6 lensing likelihood (v1.2 data release) into pre-multiplied matrices.

usage: python3 -I acquisition/act_lens_to_npz.py <ACT_dr6_likelihood_v1.2.tgz> <out.npz> <log.json>

Self-contained (numpy only), run in isolated mode on the untrusted archive: members are read into memory,
never extracted or executed; .npy members are loaded with allow_pickle=False.

The likelihood corrections of act_dr6_lenslike (commit 5d54308, function get_corrected_clkk) are linear
in the input spectra, so for each data block X (ACT, Planck) the corrected binned model is
    B_X [ (1 + dN1_kk) C_kk + sum_s (dN1_s - 2 diag(g_X) dAL_s) C_s ] + const_X,
with g_X = C_kk^fid / fAL_X for L >= 2. This script stores those matrices, the bandpowers and the
covariances (without the Hartlap factor, which the likelihood applies), and checks the compact form
against a direct transcription of get_corrected_clkk on perturbed spectra, and the package's own
fiducial-spectrum test values (act_dr6_lenslike/tests/test_act.py, places=1).
"""
import hashlib
import io
import json
import sys
import tarfile

import numpy as np

TRIM = 2998
NLEN = TRIM + 2
SPECS = ("tt", "ee", "bb", "te")       # order of the first axis of the norm-correction matrices
REFERENCE = {("act_baseline", True): 14.06, ("act_baseline", False): 14.13,
             ("actplanck_baseline", True): 21.07, ("actplanck_baseline", False): 21.46}


def sha256(path):
    with open(path, "rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


class Archive:
    def __init__(self, path):
        self.tar = tarfile.open(path, "r:gz")
        self.names = {m.name: m for m in self.tar.getmembers() if m.isfile()}

    def raw(self, name):
        return self.tar.extractfile(self.names["v1.2/" + name]).read()

    def txt(self, name, **kw):
        return np.loadtxt(io.BytesIO(self.raw(name)), **kw)

    def npy(self, name):
        return np.load(io.BytesIO(self.raw(name)), allow_pickle=False)


def standardize(ls, cls, dims):
    """Transcription of act_dr6_lenslike.standardize with trim_lmax = 2998, lbuffer = 2."""
    cstart = int(ls[0])
    if not np.all(np.isclose(np.diff(ls), 1.0)) or cstart > 2:
        raise ValueError("unexpected multipole layout")
    cend = NLEN - cstart
    if dims == "y":
        out = np.zeros(NLEN)
        out[cstart:] = cls[:cend]
    elif dims == "xy":
        out = np.zeros((cls.shape[0], NLEN))
        out[:, cstart:] = cls[:, :cend]
    elif dims == "yy":
        out = np.zeros((NLEN, NLEN))
        out[cstart:, cstart:] = cls[:cend, :cend]
    elif dims == "xyy":
        out = np.zeros((cls.shape[0], NLEN, NLEN))
        out[:, cstart:, cstart:] = cls[:, :cend, :cend]
    else:
        raise ValueError(dims)
    return out


def main(tgz, out_path, log_path):
    a = Archive(tgz)
    # fiducial spectra (C_l, no ell factors; kk = pp * 2 pi / 4 from the [L(L+1)]^2 C^pp / 2 pi column)
    f = a.txt("like_corrs/cosmo2017_10K_acc3_lensedCls.dat")
    fls = f[:, 0]
    pref = 2.0 * np.pi / (fls * (fls + 1.0))
    fid = {s: standardize(fls, f[:, 1 + i] * pref, "y") for i, s in enumerate(("tt", "ee", "bb", "te"))}
    p = a.txt("like_corrs/cosmo2017_10K_acc3_lenspotentialCls.dat", usecols=[0, 5])
    fid["kk"] = standardize(p[:, 0], p[:, 1] * 2.0 * np.pi / 4.0, "y")

    y_act = a.txt("clkk_bandpowers_act.txt")
    bm_act = a.txt("binning_matrix_act.txt")
    y_pl = a.txt("clkk_bandpowers_planck.txt")
    bm_pl = a.txt("binning_matrix_planck.txt")
    B = {"act": standardize(np.arange(bm_act.shape[1]), bm_act[2:-6], "xy"),
         "planck": standardize(np.arange(bm_pl.shape[1]), bm_pl, "xy")}

    corr = {}
    for blk, normf, falf, n1f in (
            ("act", "norm_correction_matrix_Lmin0_Lmax4000.npy", "n0mv_fiducial_lmin600_lmax3000_Lmin0_Lmax4000.txt",
             "N1der_{}_lmin600_lmax3000_full.txt"),
            ("planck", "P18_norm_correction_matrix_Lmin0_Lmax3000.npy",
             "PLANCK_n0mv_fiducial_lmin600_lmax3000_Lmin0_Lmax3000.txt", "N1_planck_der_{}_lmin100_lmax2048.txt")):
        cm = a.npy("like_corrs/" + normf)
        dal = standardize(np.arange(cm.shape[1]), cm, "xyy")
        del cm
        fal_ls, fal = a.txt("like_corrs/" + falf)
        fal = standardize(fal_ls, fal, "y")
        # the package standardizes every N1 matrix with the multipoles of the last fAL file it read;
        # both fAL files start at L = 0 (recorded in the log), so either choice gives the same matrices
        n1 = {s: standardize(fal_ls, a.txt("like_corrs/" + n1f.format(s.upper())), "yy") for s in ("kk",) + SPECS}
        corr[blk] = {"dal": dal, "fal": fal, "n1": n1, "fal_ls0": float(fal_ls[0])}
        print("loaded corrections", blk, flush=True)

    ell = np.arange(NLEN)
    out = {"ell": ell}
    for name, val in fid.items():
        out["fid_" + name] = val
    for blk in ("act", "planck"):
        c = corr[blk]
        g = np.zeros(NLEN)
        sel = ell >= 2
        g[sel] = fid["kk"][sel] / c["fal"][sel]
        kmat = B[blk] @ (np.eye(NLEN) + c["n1"]["kk"])
        const = -B[blk] @ (c["n1"]["kk"] @ fid["kk"])
        out[f"{blk}_K"] = kmat
        out[f"{blk}_B"] = B[blk]
        for i, s in enumerate(SPECS):
            t = B[blk] @ (c["n1"][s] - 2.0 * g[:, None] * c["dal"][i])
            out[f"{blk}_T_{s}"] = t
            const = const - t @ fid[s]
        out[f"{blk}_const"] = const
    out["data_act"] = y_act[2:-6]
    out["data_planck"] = y_pl
    full = {k: a.txt(f"covmat_{k}.txt") for k in ("act", "actplanck", "act_cmbmarg", "actplanck_cmbmarg")}
    nact = y_act.size

    def trim(fcov):
        keep = np.r_[2:nact - 6, nact:fcov.shape[0]]
        return fcov[np.ix_(keep, keep)]

    for k, v in full.items():
        out["cov_" + k] = trim(v)
    if not np.allclose(out["cov_act"], full["act"][2:-6, 2:-6]):
        raise ValueError("ACT covariance block mismatch")

    # ---- self-check 1: compact form vs a transcription of get_corrected_clkk on perturbed spectra ----
    rng_l = ell / 150.0
    test = {s: fid[s] * (1.0 + 0.03 * np.cos(rng_l)) for s in SPECS}
    test["kk"] = fid["kk"] * (1.0 + 0.05 * np.sin(ell / 90.0))

    def direct(blk, cl):
        c = corr[blk]
        n1kk = c["n1"]["kk"] @ (cl["kk"] - fid["kk"])
        n1cmb = 0.0
        norm = 0.0
        for i, s in enumerate(SPECS):
            d = cl[s] - fid[s]
            n1cmb = n1cmb + c["n1"][s] @ d
            cc = -2.0 * (c["dal"][i] @ d)
            cc[ell >= 2] = cc[ell >= 2] / c["fal"][ell >= 2]
            norm = norm + cc
        return B[blk] @ (cl["kk"] + norm * fid["kk"] + n1kk + n1cmb)

    def compact(blk, cl):
        v = out[f"{blk}_K"] @ cl["kk"] + out[f"{blk}_const"]
        for s in SPECS:
            v = v + out[f"{blk}_T_{s}"] @ cl[s]
        return v

    check = {}
    for blk in ("act", "planck"):
        d1, d2 = direct(blk, test), compact(blk, test)
        check[blk] = {"max_abs_diff": float(np.max(np.abs(d1 - d2))), "max_abs_model": float(np.max(np.abs(d1))),
                      "max_abs_correction": float(np.max(np.abs(d1 - B[blk] @ test["kk"])))}

    # ---- self-check 2: the package's fiducial-spectrum test values (load_data default nsims_act = 796) ----
    refs = []
    for (variant, lens_only), ref in REFERENCE.items():
        planck = variant.startswith("actplanck")
        model = (B["act"] @ fid["kk"]) if lens_only else compact("act", fid)
        data = out["data_act"]
        if planck:
            model = np.append(model, (B["planck"] @ fid["kk"]) if lens_only else compact("planck", fid))
            data = np.append(data, out["data_planck"])
        key = ("actplanck" if planck else "act") + ("_cmbmarg" if lens_only else "")
        cov = out["cov_" + key]
        nsims = min(796, 400) if planck else 796
        hart = (nsims - data.size - 2.0) / (nsims - 1.0)
        dlt = data - model
        chi2 = float(dlt @ np.linalg.solve(cov, dlt) * hart)
        refs.append({"variant": variant, "lens_only": lens_only, "chi2": chi2, "package_test_value": ref,
                     "abs_diff": abs(chi2 - ref), "pass_places_1": round(chi2 - ref, 1) == 0})
    np.savez(out_path, **out)
    log = {"input": tgz, "input_sha256": sha256(tgz), "output": out_path, "output_sha256": sha256(out_path),
           "trim_lmax": TRIM, "fAL_first_multipole": {k: corr[k]["fal_ls0"] for k in corr},
           "compact_vs_direct": check, "package_fiducial_tests": refs,
           "n_bins": {"act": int(out["data_act"].size), "planck": int(out["data_planck"].size)}}
    with open(log_path, "w") as fh:
        fh.write(json.dumps(log, indent=1, allow_nan=False) + "\n")
    print(json.dumps(log, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:4])
