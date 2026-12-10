"""Standalone audit and replay verifier for Wave 50 Track 3A (W50-HORIZON-PAGE-5PT)."""
import argparse
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from figure_checks import check as check_figures  # noqa: E402
from harvest import EXPERIMENT, FILES, RSS_LIMIT_MB, RUN, SNAPSHOT, decode_transport  # noqa: E402
from hygiene import scan as scan_hygiene  # noqa: E402
from lean_check import check as check_lean  # noqa: E402
from verdict import DESIGN, evaluate  # noqa: E402

LANE = "exploratory/wave50_horizon_page_5pt_bridge"
MIRROR = "artifacts/wave50-horizon-page-5pt-bridge-2026-12-09"
FREEZE = "57e4a6669d2df2b1ef025c0172f210ad09999857"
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


def local_anchor_replay(h1_archive, h2_archive, h3_archive):
    """Independently recompute live H1, H2, and H3 anchors locally and check against Spark archives."""
    import h1_horizon_page as h1_mod
    import h2_5pt_cinf as h2_mod
    import h3_scale_ledger as h3_mod

    # H3 full replay (exact deterministic algebraic scale ledger)
    h3_live = h3_mod.run()
    for w_key in ("W_292", "W_411"):
        for field in (
            "lambda_sp_GeV",
            "a_cell_planck",
            "A_min_planck",
            "S_BH_at_A_min",
            "sqrt_s_BH_onset_M_P",
            "page_half_entropy_fraction",
            "headroom_vs_200ln2",
        ):
            require(
                math.isclose(
                    h3_live["ledgers"][w_key][field],
                    h3_archive["ledgers"][w_key][field],
                    rel_tol=1e-12,
                    abs_tol=1e-12,
                ),
                f"Live H3 replay mismatch on {w_key}.{field}",
            )

    # H1 live Theorem A, Continuous Type II_1 GSL, and Tripartite Gluing SSA anchors
    thm_live = h1_mod._compute_theorem_a_boundary()
    require(
        math.isclose(
            thm_live["min_d_over_l"],
            h1_archive["theorem_a_boundary"]["min_d_over_l"],
            rel_tol=1e-11,
            abs_tol=1e-12,
        ),
        "Live H1 Theorem A min_d_over_l mismatch",
    )
    require(thm_live["identity_residual_max"] <= DESIGN["h1"]["theorem_a_identity_tol"], "Live Theorem A err")

    cont_live = h1_mod._run_continuous_ii1_gsl()
    require(
        math.isclose(
            cont_live["cooled_Delta_S_gen"],
            h1_archive["continuous_ii1_gsl"]["cooled_Delta_S_gen"],
            rel_tol=1e-11,
            abs_tol=1e-12,
        ),
        "Live H1 cooled Delta S_gen mismatch",
    )
    require(
        cont_live["abs_err_GSL_vs_continuous_II1"] <= DESIGN["h1"]["continuous_ii1_gsl_tol"],
        "Live H1 continuous II_1 GSL error exceeds gate",
    )

    glu_live = h1_mod._run_tripartite_gluing_ssa()
    require(
        math.isclose(
            glu_live["strong_subadditivity_margin"],
            h1_archive["tripartite_gluing_ssa"]["strong_subadditivity_margin"],
            rel_tol=1e-9,
            abs_tol=1e-11,
        ),
        "Live H1 tripartite SSA margin mismatch",
    )
    require(
        glu_live["naive_metric_re_p0_min_eig"] <= DESIGN["h1"]["naive_metric_tamper_max_eig"],
        "Live H1 naive-metric negative control failed",
    )

    # H2 live multi-Regge & massive Regge level-1 positive-norm anchor replay
    mr_live = h2_mod._run_multiregge()
    for sec in DESIGN["h2"]["sectors"]:
        for hel in DESIGN["h2"]["helicity_configs"]:
            require(
                math.isclose(
                    mr_live[sec][hel]["cinf_regge_exponent"],
                    h2_archive["multiregge"][sec][hel]["cinf_regge_exponent"],
                    rel_tol=1e-11,
                    abs_tol=1e-12,
                ),
                f"Live H2 multi-Regge exponent mismatch on {sec}/{hel}",
            )


def verify(repo, log=None):
    manifest = read("integrity.json")
    for rel, want in manifest["files"].items():
        got = digest((HERE / rel).read_bytes())
        require(got == want, f"File hash mismatch: {rel}")
    for rel, want in manifest["pinned_inputs"].items():
        p_in = repo / rel
        if p_in.is_file():
            require(digest(p_in.read_bytes()) == want, f"Pinned input hash mismatch: {rel}")
    for fn, want in manifest["task0_blobs"].items():
        require(digest((HERE / fn).read_bytes()) == want, f"Task-0 bytes differ: {fn}")

    hygiene_issues = scan_hygiene(HERE)
    require(not hygiene_issues, f"Hygiene violations: {hygiene_issues}")

    if HERE == repo / LANE and (repo / MIRROR).is_dir():
        subprocess.run(["diff", "-rq", str(HERE), str(repo / MIRROR)], check=True)
    elif HERE == repo / MIRROR and (repo / LANE).is_dir():
        subprocess.run(["diff", "-rq", str(HERE), str(repo / LANE)], check=True)

    git = ["git", "-C", str(repo)]
    if subprocess.run([*git, "cat-file", "-e", f"{FREEZE}^{{commit}}"], capture_output=True).returncode == 0:
        parent = subprocess.check_output([*git, "rev-parse", f"{FREEZE}^"], text=True).strip()
        require(parent == DESIGN["baseline"], "Task-0 freeze parent differs from baseline")
        for fn in TASK0:
            frozen = subprocess.check_output([*git, "show", f"{FREEZE}:{LANE}/{fn}"])
            require(frozen == (HERE / fn).read_bytes(), f"Task-0 git bytes differ: {fn}")
    for bad in DESIGN["forbidden_ancestors"]:
        known = subprocess.run([*git, "cat-file", "-e", f"{bad}^{{commit}}"], capture_output=True).returncode == 0
        if known:
            anc = subprocess.run([*git, "merge-base", "--is-ancestor", bad, "HEAD"], capture_output=True).returncode
            require(anc == 1, f"Forbidden ancestor detected on HEAD: {bad}")

    ledger = read("results/spark_ledger.json")
    require(
        (ledger["runId"], ledger["expId"], ledger["commit"]) == (RUN, EXPERIMENT, SNAPSHOT)
        and ledger["arch"] == "aarch64"
        and ledger["host"].split(".")[0] == "spark-0808"
        and 0 < ledger["summed_rss_mb"] <= RSS_LIMIT_MB
        and ledger["max_workers"] <= 3
        and ledger["omp_num_threads"] == 2
        and ledger["openblas_num_threads"] == 2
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

    h1, h2, h3 = read("results/h1.json"), read("results/h2.json"), read("results/h3.json")
    verdict = evaluate(h1, h2, h3)
    require(read("results/verdict.json") == verdict, "Frozen verdict disagrees with archived verdict.json")
    require(check_lean() == read("results/lean.json"), "Lean 4.36.0 certificate disagrees with archived lean.json")
    require(check_figures() == read("results/figure_checks.json"), "Figure font/DPI check disagrees with archive")
    local_anchor_replay(h1, h2, h3)
    return verdict


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", required=True)
    parser.add_argument("--log", type=Path)
    parser.add_argument("--repo", type=Path, default=Path(os.environ.get("W50_REPOSITORY_ROOT", str(HERE.parents[1]))))
    args = parser.parse_args()
    verdict = verify(args.repo.resolve(), args.log)
    print(verdict["verdict"], "| Spark custody, frozen verdict, Lean 4.36.0, Arial figures, hygiene, and anchors verified")


if __name__ == "__main__":
    main()
