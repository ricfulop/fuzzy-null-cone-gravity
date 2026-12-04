"""Every computational stage of Track 17F, in order, with the exact command that produced each output.

usage: python3 -s reproduce.py                 list the stages
       python3 -s reproduce.py --run NAME[,NAME] run named stages (one heavy process at a time; check uptime first)

Downloads (stage group 'acquire') write to the scratch download directories named in data_manifest.json and are
not rerun by default; every later stage reads them through sha256-pinned paths (common.pinned).
Environment: OMP/OPENBLAS/MKL threads 2, TORCH 4, ELAN_OFFLINE=1, PYTHONDONTWRITEBYTECODE=1 (set below).
"""
import os
import subprocess
import sys

from common import CACHE, HERE, SCRATCH

CAMB = ["uv", "run", "--isolated", "--no-project", "--python", "3.12", "--with", "numpy==2.5.5", "--with",
        "scipy==1.18.1", "--with", "camb==2.0.5", "python", "-s"]
CAMB_PERIOD = ["uv", "run", "--isolated", "--no-project", "--python", "3.12", "--with", "numpy==2.5.5", "--with",
               "scipy==1.18.1", "--with", "camb==1.5.9", "python", "-s"]
PY = [sys.executable, "-s"]
DL17 = SCRATCH / "wave17-track17f-downloads"

STAGES = [
    # ---- acquisition (network; recorded, not rerun by default)
    ("acquire_strain_routes", ["bash", "-c", "see acquisition/*.sh and acquisition/summarize_routes.py"],
     "strain routes (gwosc client, gwpy, direct, Wayback, OSDF, HF cross-check) -> strain_acquisition.json"),
    ("validate_strain", PY + ["acquisition/validate_long_strain.py"], "strain_validation.json"),
    ("acquire_cosmo", ["bash", "acquisition/dl_cosmo.sh", str(DL17), str(DL17 / "download_log.txt")],
     "public likelihood data, each in its own directory, URL + sha256 logged"),
    ("act_lens_compact", ["python3", "-I", "acquisition/act_lens_to_npz.py",
                          str(DL17 / "act_dr6_lensing_data" / "ACT_dr6_likelihood_v1.2.tgz"),
                          str(CACHE / "cosmo" / "act_dr6_lens_compact.npz"), "acquisition/logs/act_lens_compact.json"],
     "ACT DR6 lensing compact linear model; reproduces the package fiducial chi2 values"),
    ("camspec_cut", ["python3", "-I", "acquisition/camspec_to_npz.py", str(DL17 / "camspec_npipe" / "CamSpec_NPIPE.zip"),
                     str(CACHE / "cosmo"), "acquisition/logs/camspec_npipe_cut.json"],
     "CamSpec PR4 data vector and Cholesky factor of the cut covariance"),
    ("manifest", PY + ["manifest_build.py"], "data_manifest.json (sha256 of every input)"),
    # ---- bank, posterior, dossier (pre-registration)
    ("bank", PY + ["bank.py"], "bank_summary.json (64 conditional, 16 thermal, 8 Ohmic gamma=1 null, 24 excluded)"),
    ("posterior", PY + ["posterior.py"], "remnant_posterior.json (joint Mf, af draws)"),
    ("bao_frozen", PY + ["bao_frozen.py"], "bao_frozen_prediction.json"),
    ("dossier_v2", PY + ["make_dossier.py"], "falsifier_dossier_v2.json (pre-registered; never regenerate after the look)"),
    ("addendum_v2_1", PY + ["make_addendum.py"], "falsifier_dossier_v2_1_addendum.json"),
    ("addendum_v2_2", PY + ["make_addendum_v2_2.py"], "falsifier_dossier_v2_2_addendum.json"),
    # ---- echo search
    ("echo_prep", PY + ["echo_search.py", "prep", "all"], "echo_preprocess.json"),
    ("echo_imr", PY + ["echo_search.py", "imr", "all"], "echo_imr_fit.json"),
    ("echo_background", PY + ["echo_search.py", "background", "all"], "echo_background.json"),
    ("echo_exchange", PY + ["echo_search.py", "exchange", "all"], "echo_exchangeability.json"),
    ("echo_literal", PY + ["echo_search.py", "literal", "all"], "echo_literal_gate.json"),
    ("echo_inject_primary", PY + ["echo_search.py", "inject", "all", "primary"], "echo_injections.json"),
    ("echo_inject_secondary", PY + ["echo_search.py", "inject", "all", "secondary_transient_vetoed"],
     "echo_injections.json"),
    ("echo_null_primary", PY + ["echo_search.py", "null", "all", "primary"], "echo_null_controls.json"),
    ("echo_null_secondary", PY + ["echo_search.py", "null", "all", "secondary_transient_vetoed"],
     "echo_null_controls.json"),
    ("echo_onsource", PY + ["echo_search.py", "onsource", "all"], "echo_onsource.json"),
    ("echo_combine", PY + ["echo_search.py", "combine"], "echo_results.json"),
    # ---- cosmology
    ("cosmo_reference", CAMB + ["cosmo_reference.py"], "cosmo_reference.json (runnability tests)"),
    ("cosmo_reference_period", CAMB_PERIOD + ["cosmo_reference.py"], "cosmo_reference_period_camb.json"),
    ("cosmo_lcdm_c1c5", CAMB + ["cosmo_fit.py", "lcdm", "C1,C2,C3,C4,C5"], "cosmo_fit_results.json"),
    ("cosmo_grid_g3000", CAMB + ["cosmo_grid.py", "build", "g3000"], "cache grid_g3000.npz, cosmo_grid_meta.json"),
    ("cosmo_seeds_c1c5", CAMB + ["cosmo_grid.py", "seeds", "C1,C2,C3,C4,C5"], "cosmo_seeds.json"),
    ("cosmo_de_c1c5", CAMB + ["cosmo_fit.py", "de", "C1,C2,C3,C4,C5"], "cosmo_fit_results.json"),
    ("cosmo_calibrate_c1c5", CAMB + ["cosmo_grid.py", "calibrate", "C1,C2,C3,C4,C5"], "cosmo_calibration_results.json"),
    ("cosmo_validate_c1c5", CAMB + ["cosmo_grid.py", "validate", "C1,C2,C3,C4,C5"], "cosmo_validation_results.json"),
    ("cosmo_supplement_c1c5", CAMB + ["cosmo_grid.py", "supplement", "C1,C2,C3,C4,C5"],
     "cosmo_calibration_supplement.json (200,000 simulations at the Lambda corner; grid-box sensitivity)"),
    ("cosmo_robustness_c1c5", CAMB + ["cosmo_robustness.py", "C1,C2,C3,C4,C5"],
     "cosmo_robustness_results.json (AccuracyBoost 2 and recfast_planck, every SN sample)"),
    ("cosmo_lcdm_c6", CAMB + ["cosmo_fit.py", "lcdm", "C6"], "cosmo_fit_results.json"),
    ("cosmo_grid_g6400", CAMB + ["cosmo_grid.py", "build", "g6400"], "cache grid_g6400.npz"),
    ("cosmo_seeds_c6", CAMB + ["cosmo_grid.py", "seeds", "C6"], "cosmo_seeds.json"),
    ("cosmo_de_c6", CAMB + ["cosmo_fit.py", "de", "C6"], "cosmo_fit_results.json"),
    ("cosmo_calibrate_c6", CAMB + ["cosmo_grid.py", "calibrate", "C6"], "cosmo_calibration_results.json"),
    ("cosmo_validate_c6", CAMB + ["cosmo_grid.py", "validate", "C6"], "cosmo_validation_results.json"),
    ("cosmo_robustness_c6", CAMB + ["cosmo_robustness.py", "C6"], "cosmo_robustness_results.json"),
    ("cosmo_supplement_c6", CAMB + ["cosmo_grid.py", "supplement", "C6"], "cosmo_calibration_supplement.json"),
    # ---- Lean, figures, handoff, tests
    ("lean", PY + ["verify_lean.py"], "lean_verification.json"),
    ("figures", PY + ["make_figures.py"], "figures/*.png, figures/*.pdf"),
    ("handoff", PY + ["make_handoff.py"], "track17f_handoff.json"),
    ("tests", PY + ["-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v", "test_track17f.py"], "pytest"),
]


def main():
    for k, v in (("OMP_NUM_THREADS", "2"), ("OPENBLAS_NUM_THREADS", "2"), ("MKL_NUM_THREADS", "2"),
                 ("VECLIB_MAXIMUM_THREADS", "2"), ("TORCH_NUM_THREADS", "4"), ("ELAN_OFFLINE", "1"),
                 ("PYTHONDONTWRITEBYTECODE", "1")):
        os.environ[k] = v
    if len(sys.argv) < 3 or sys.argv[1] != "--run":
        for name, cmd, out in STAGES:
            print(f"{name:26s} {' '.join(cmd)}\n{'':26s} -> {out}")
        return 0
    names = sys.argv[2].split(",")
    table = {n: c for n, c, _ in STAGES}
    for n in names:
        print("==", n, flush=True)
        rc = subprocess.run(table[n], cwd=HERE).returncode
        if rc:
            return rc
    return 0


if __name__ == "__main__":
    sys.exit(main())
