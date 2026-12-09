"""Standalone audit and replay verifier for Wave 49 Track 3 (W49-CINF-EIKONAL-3PM)."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from figure_checks import check as check_figures  # noqa: E402
from harvest import EXPERIMENT, FILES, RUN, SNAPSHOT, decode_transport  # noqa: E402
from hygiene import scan as scan_hygiene  # noqa: E402
from lean_check import check as check_lean  # noqa: E402
from verdict import DESIGN, evaluate  # noqa: E402

LANE = "exploratory/wave49_cinf_eikonal_3pm_bridge"
MIRROR = "artifacts/wave49-cinf-eikonal-3pm-bridge-2026-12-09"
FREEZE = "8e8ddab69724386b5d88b5dae851f116958b535f"
TASK0 = ("design_gate.json", "verdict.py", "tests/test_gate.py")


def digest(data):
    return sha256(data).hexdigest()


def _invalid_json(tok):
    raise ValueError(f"Non-finite JSON constant: {tok}")


def read(rel):
    return json.loads((HERE / rel).read_bytes(), parse_constant=_invalid_json)


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def local_anchor_replay(e2_archive, eft_archive):
    """Independently recompute key E2 boundary/PM/diagnostic anchors and live AMD-01 gate locally."""
    import numpy as np
    import e2_eikonal_3pm as E2
    import eft_live

    pm_live = E2.pm_check()
    np.testing.assert_allclose(pm_live["fitted"], e2_archive["pm"]["fitted"], rtol=1e-6, atol=1e-14)
    np.testing.assert_allclose(pm_live["reference"], e2_archive["pm"]["reference"], rtol=1e-12, atol=1e-15)
    require(max(pm_live["scaled_errors"]) <= 1e-5, f"Live PM scaled error too large: {pm_live['scaled_errors']}")
    np.testing.assert_allclose(pm_live["theta_3pm_coeff"], e2_archive["pm"]["theta_3pm_coeff"], rtol=2e-5, atol=1e-9)
    require(pm_live["theta_3pm_rel_err"] <= DESIGN["e2"]["pm_scaled_tol"], "Live 3PM deflection error exceeds gate")
    require(pm_live["hankel_3pm_identity_rel_err"] <= 1e-12, "Live Hankel 3PM identity error too large")

    diag_live = E2.w48_diagnostic_comparison()
    for a, b in zip(diag_live, e2_archive["w48_diagnostic"]):
        np.testing.assert_allclose(a["w49_min_delay_128"], b["w49_min_delay_128"], rtol=1e-7, atol=1e-9)
        np.testing.assert_allclose(a["w49_min_delay_256"], b["w49_min_delay_256"], rtol=1e-7, atol=1e-9)

    ctrl_live = E2.negative_control()
    np.testing.assert_allclose(ctrl_live["original_delay"], e2_archive["control"]["original_delay"], rtol=1e-7, atol=1e-9)
    np.testing.assert_allclose(ctrl_live["injected_delay"], e2_archive["control"]["injected_delay"], rtol=1e-7, atol=1e-9)

    sp_root = read("results/e1.json")["species"]["horizons"]["100.5"]["root_gev_250"]
    eft_live_res = eft_live.run(species_ceiling_gev=sp_root)
    require(eft_live_res["sha256"] == eft_archive["sha256"], "Live EFT bounds hash mismatch")
    for lr, ar in zip(eft_live_res["admissible_rungs"], eft_archive["admissible_rungs"]):
        for unit in DESIGN["e1"]["eft_units"]:
            require(lr["units"][unit]["status"] == ar["units"][unit]["status"] == "ADMISSIBLE", "EFT status mismatch")
            require(lr["units"][unit]["c_hh"] == 0 and lr["units"][unit]["c_R2"] == 0, "EFT strict zero mismatch")
            np.testing.assert_allclose(
                lr["units"][unit]["min_margin"], ar["units"][unit]["min_margin"], rtol=1e-10, atol=1e-10
            )


def verify(repo, log=None):
    manifest = read("integrity.json")
    for rel, want in manifest["files"].items():
        got = digest((HERE / rel).read_bytes())
        require(got == want, f"File hash mismatch: {rel}")
    for rel, want in manifest["pinned_inputs"].items():
        require(digest((repo / rel).read_bytes()) == want, f"Pinned input hash mismatch: {rel}")
    for fn, want in manifest["task0_blobs"].items():
        require(digest((HERE / fn).read_bytes()) == want, f"Task-0 bytes differ: {fn}")

    hygiene_issues = scan_hygiene(HERE)
    require(not hygiene_issues, f"Hygiene violations: {hygiene_issues}")

    if HERE == repo / LANE and (repo / MIRROR).is_dir():
        subprocess.run(["diff", "-rq", str(HERE), str(repo / MIRROR)], check=True)

    git = ["git", "-C", str(repo)]
    if subprocess.run([*git, "cat-file", "-e", f"{FREEZE}^{{commit}}"], capture_output=True).returncode == 0:
        parent = subprocess.check_output([*git, "rev-parse", f"{FREEZE}^"], text=True).strip()
        require(parent == DESIGN["baseline"], "Task-0 freeze parent differs from baseline")
        for fn in TASK0:
            frozen = subprocess.check_output([*git, "show", f"{FREEZE}:{LANE}/{fn}"])
            require(frozen == (HERE / fn).read_bytes(), f"Task-0 git bytes differ: {fn}")
        for bad in list(DESIGN["quarantined"]) + [DESIGN["slim_base_forbidden_ancestor"]]:
            known = subprocess.run([*git, "cat-file", "-e", f"{bad}^{{commit}}"], capture_output=True).returncode == 0
            if known:
                anc = subprocess.run([*git, "merge-base", "--is-ancestor", bad, "HEAD"], capture_output=True).returncode
                require(anc == 1, f"Forbidden ancestor detected on HEAD: {bad}")

    ledger = read("results/spark_ledger.json")
    require(
        (ledger["runId"], ledger["expId"], ledger["commit"]) == (RUN, EXPERIMENT, SNAPSHOT)
        and ledger["arch"] == "aarch64"
        and ledger["host"].split(".")[0] == "spark-0808"
        and 0 < ledger["peak_rss_mb"] < 3000
        and ledger["wall_s"] > 0
        and ledger["paid_usd"] == 0
        and set(ledger["sha256"]) == FILES
        and set(ledger["chunk_counts"]) == FILES
        and re.fullmatch(r"[0-9a-f]{64}", ledger["raw_log_sha256"]),
        "Spark ledger contract violation",
    )
    payloads = {name: (HERE / "results" / name).read_bytes() for name in FILES}
    require({name: digest(raw) for name, raw in payloads.items()} == ledger["sha256"], "Spark SHA-256 mismatch")
    if log:
        recovered, metadata = decode_transport(log.read_bytes())
        require(recovered == payloads and metadata == ledger, "Raw Spark log disagrees with archived payloads")

    e1, e2, eft = read("results/e1.json"), read("results/e2.json"), read("results/eft.json")
    verdict = evaluate(e1, e2, eft)
    require(read("results/verdict.json") == verdict, "Frozen verdict disagrees with archived verdict.json")
    require(check_lean() == read("results/lean.json"), "Lean 4.36.0 certificate disagrees with archived lean.json")
    require(check_figures() == read("results/figure_checks.json"), "Figure font/DPI check disagrees with archive")
    local_anchor_replay(e2, eft)
    return verdict


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", required=True)
    parser.add_argument("--log", type=Path)
    parser.add_argument("--repo", type=Path, default=Path(os.environ.get("W49_REPOSITORY_ROOT", str(HERE.parents[1]))))
    args = parser.parse_args()
    verdict = verify(args.repo.resolve(), args.log)
    print(verdict["verdict"], "| Spark custody, frozen verdict, Lean 4.36.0, Arial figures, hygiene, and anchors verified")


if __name__ == "__main__":
    main()
