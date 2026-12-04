"""Wave 15 Track 15A: independent probes of Wave 14 Gate 0 (commit 2e64ac6).

1. Farkas certificates: parse y, b and the integer matrix literals from the
   audited Lean file (data only), rebuild main's Attack 1 R = 6 system with
   main's own builder (the reference, not audited code), and verify each dual
   certificate in exact rational arithmetic on the RAW, un-equilibrated float64
   system (y_raw = inv_c * y), plus a literal-by-literal check that the Lean
   integers are the S_A-quantised equilibrated matrices within the stated ball.
2. Dataset hub: recompute SHA-256 and byte size of all 27 cached files against
   the Gate 0 manifest, and recompute the covariance eigenvalue claims with an
   independent parser.
3. Dispatch text: locate every statement that photon (GRB 221009A / IXPE)
   bounds force a3 = 0.

Writes gate0_probe_results.json next to this file.
"""

import hashlib
import json
import os
import re
import sys
import time
from fractions import Fraction as F
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
SRC = Path(sys.argv[1] if len(sys.argv) > 1 else os.environ["G0_SRC"])
sys.path.insert(0, str(REPO / "exploratory" / "nonstring_4d_graviton" / "attack1_extremal_spectrum"))
import exact_sum_rules_4d as esr  # noqa: E402  (main's reference builder)

out = {"audited_commit": "2e64ac64e1ea8be85bcbd61117dd4b0f1fe780dd", "timings_sec": {}}
lean = (SRC / "wave14_farkas_certified_4d_graviton.lean").read_text()


def vec45(name):
    m = re.search(r"def %s : Vec45 := \{ (.*?) \}" % re.escape(name), lean)
    return [int(v) for v in re.findall(r"x\d+ := (-?\d+)", m.group(1))]


def int_def(name):
    return int(re.search(r"def %s : Int := (-?\d+)" % re.escape(name), lean).group(1))


# ------------------------------------------------------------------ Farkas certificates
T = time.time()
ctx = esr.build_context(R=6, p_max_f=0.995, mode=esr.MODE_COUPLED, n_m2=6, n_b=8, j_max_discrete=8)
eq = esr.equilibrate_system(ctx)
inv_c = eq["inv_c"]
Msc, M0, M4, M04 = (ctx[k] for k in ("M_sc_raw", "M_0p_raw", "M_4p_raw", "M_04_raw"))
S_A = 10 ** 15
lit_sc = [vec45(f"sc_{i}") for i in range(len(eq["M_sc_s"]))]
lit_psd = []
for j in range(len(eq["M_0p_s"])):
    m = re.search(r"def psd_%d : PsdCols := \{ colP := \{ (.*?) \}, colQ := \{ (.*?) \}, colR := \{ (.*?) \} \}" % j, lean)
    lit_psd.append([[int(v) for v in re.findall(r"x\d+ := (-?\d+)", g)] for g in m.groups()])
quant_err = 0.0
for i, row in enumerate(eq["M_sc_s"]):
    quant_err = max(quant_err, float(np.max(np.abs(np.array(lit_sc[i], float) - row * S_A))))
for j in range(len(eq["M_0p_s"])):
    for k, mat in enumerate((eq["M_0p_s"], eq["M_4p_s"], eq["M_04_s"])):
        quant_err = max(quant_err, float(np.max(np.abs(np.array(lit_psd[j][k], float) - mat[j] * S_A))))


def exact_dot(row, yq):
    return sum((F.from_float(float(a)) * b for a, b in zip(row, yq) if a != 0), F(0))


certs = {}
for tag, name, rhs_raw, extra_raw in (
        ("neg1", "neg_wrong_sign_pole", -ctx["v_pole_f"], np.vstack([-ctx["v_g0_f"], -ctx["v_a3sq_f"]])),
        ("neg2", "neg_outside_g0_50", ctx["v_pole_f"] + 50.0 * ctx["v_g0_f"], None)):
    yZ = vec45(f"y_{tag}")
    yraw = [F.from_float(float(c)) * v for c, v in zip(inv_c, yZ)]          # exact positive rescaling
    rows = Msc if extra_raw is None else np.vstack([Msc, extra_raw])
    sc_vals = [exact_dot(r, yraw) for r in rows]
    psd_ok, psd_min_rel = True, None
    for j in range(len(M0)):
        gp, gq, gr = exact_dot(M0[j], yraw), exact_dot(M4[j], yraw), exact_dot(M04[j], yraw)
        u, v = gp + gq, gp - gq
        slack = u * u - v * v - gr * gr
        if not (u > 0 and slack > 0):
            psd_ok = False
        rel = float(slack / (u * u)) if u != 0 else float("-inf")
        psd_min_rel = rel if psd_min_rel is None else min(psd_min_rel, rel)
    b_dot = exact_dot(rhs_raw, yraw)
    certs[name] = {
        "raw_unequilibrated_b_dot_y_negative": bool(b_dot < 0),
        "raw_b_dot_y": float(b_dot),
        "raw_min_scalar_pairing_positive": bool(min(sc_vals) > 0),
        "raw_min_scalar_pairing": float(min(sc_vals)),
        "raw_psd_soc_all_strict": psd_ok, "raw_psd_min_relative_slack": psd_min_rel,
        "n_scalar_rows": int(len(rows)), "n_psd": int(len(M0)),
        "eA_literal": int_def(f"eA_{tag}"), "eB_literal": int_def(f"eB_{tag}"),
        "b_literal_matches_quantised_normalised_rhs": bool(np.max(np.abs(
            np.array(vec45(f"b_{tag}"), float) - (eq["inv_c"] * rhs_raw) / np.linalg.norm(eq["inv_c"] * rhs_raw) * S_A)) <= 1.0),
    }
out["farkas"] = {"system": {"R": 6, "n_m2": 6, "n_b": 8, "j_max_discrete": 8, "nvar": int(ctx["nvar"]),
                            "n_scalar": int(len(Msc)), "n_psd": int(len(M0))},
                 "max_abs_literal_minus_SA_times_equilibrated_float": quant_err,
                 "certificates": certs,
                 "scope_note": "both certificates are negative controls (wrong-sign pole; g0 = 50 outside); "
                               "neither certifies a physical exclusion"}
out["timings_sec"]["farkas"] = time.time() - T

# ------------------------------------------------------------------ dataset hub
T = time.time()
man = json.loads((SRC / "datasets_manifest.json").read_text())
root = Path(os.environ.get("QG_DATA_CACHE", man["cache_root"]))
hub = {"cache_root_exists": root.exists(), "files": {}}
ok_all = True
for key, ent in man["files"].items():
    p = root / ent["rel_path"]
    if not p.exists():
        hub["files"][key] = {"present": False}
        ok_all = False
        continue
    data = p.read_bytes()
    good = hashlib.sha256(data).hexdigest() == ent["sha256"] and len(data) == ent["bytes"]
    ok_all &= good
    hub["files"][key] = {"present": True, "sha256_and_size_match": good}
hub["all_27_match"] = bool(ok_all and len(man["files"]) == 27)


def read_square(path, header=True):
    vals = path.read_text().split()
    if header:
        n = int(vals[0]); arr = np.array(vals[1:], float)
    else:
        arr = np.array(vals, float); n = int(round(len(arr) ** 0.5))
    return arr.reshape(n, n)


eig = {}
for key, lab in (("desi_dr2_cov", "desi_dr2"), ("desi_dr1_cov", "desi_dr1"), ("sdss_dr12_fs_cov", "sdss_dr12_fs")):
    c = np.loadtxt(root / man["files"][key]["rel_path"])
    eig[lab] = {"n": int(c.shape[0]), "max_asym": float(np.max(np.abs(c - c.T))), "min_eig": float(np.linalg.eigvalsh((c + c.T) / 2).min())}
covsys = read_square(root / man["files"]["desy5_cov"]["rel_path"])
import csv  # noqa: E402
with open(root / man["files"]["desy5_hd"]["rel_path"], newline="") as fh:
    rows = list(csv.DictReader(fh))
muerr = np.array([float(r["MUERR_FINAL"]) for r in rows])
ev_sys = np.linalg.eigvalsh((covsys + covsys.T) / 2)
ev_tot = np.linalg.eigvalsh((covsys + covsys.T) / 2 + np.diag(muerr ** 2))
eig["des_sn5yr"] = {"n": int(covsys.shape[0]), "cov_sys_min_eig": float(ev_sys.min()),
                    "cov_sys_negative_eigs": int(np.sum(ev_sys < 0)), "cov_tot_min_eig": float(ev_tot.min()),
                    "cov_sys_max_asym": float(np.max(np.abs(covsys - covsys.T)))}
pan = read_square(root / man["files"]["pantheon_cov"]["rel_path"])
eig["pantheon_plus"] = {"n": int(pan.shape[0]), "max_asym": float(np.max(np.abs(pan - pan.T))),
                        "sym_min_eig": float(np.linalg.eigvalsh((pan + pan.T) / 2).min())}
claimed = man["validation_checks"]
eig["claims_reproduced"] = {
    "desi_dr2": abs(eig["desi_dr2"]["min_eig"] - claimed["bao_and_rsd"]["desi_dr2_cov_min_eig"]) < 1e-9,
    "desi_dr1": abs(eig["desi_dr1"]["min_eig"] - claimed["bao_and_rsd"]["desi_dr1_cov_min_eig"]) < 1e-9,
    "sdss": abs(eig["sdss_dr12_fs"]["min_eig"] - claimed["bao_and_rsd"]["sdss_dr12_fs_cov_min_eig"]) < 1e-9,
    "des_negative_count": eig["des_sn5yr"]["cov_sys_negative_eigs"] == claimed["supernovae_ia"]["des_cov_sys_neg_eig_count"],
    "des_cov_tot": abs(eig["des_sn5yr"]["cov_tot_min_eig"] - claimed["supernovae_ia"]["des_cov_tot_min_eig"]) < 1e-9,
    "pantheon": abs(eig["pantheon_plus"]["sym_min_eig"] - claimed["supernovae_ia"]["pantheon_cov_sym_min_eig"]) < 1e-9,
}
hub["covariances"] = eig
out["dataset_hub"] = hub
out["timings_sec"]["datasets"] = time.time() - T

# ------------------------------------------------------------------ photon-bound / a3 statements
hits = []
for path in sorted(SRC.rglob("*.md")):
    for n, line in enumerate(path.read_text().splitlines(), 1):
        low = line.lower()
        if "a_3 = 0" in line or "a_3 = 0" in line.replace("`", ""):
            if any(k in low for k in ("grb", "ixpe", "birefring", "liv")):
                hits.append({"file": str(path.relative_to(SRC)), "line": n, "text": line.strip()[:240]})
out["photon_bound_a3_statements"] = hits
(HERE / "gate0_probe_results.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
print(json.dumps({k: v for k, v in out.items() if k != "dataset_hub"}, indent=1)[:4000])
print("hub all match:", hub["all_27_match"], json.dumps(eig, indent=1))
