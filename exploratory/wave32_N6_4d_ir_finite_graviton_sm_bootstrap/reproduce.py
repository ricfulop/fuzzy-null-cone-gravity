"""Rebuild or check the numerical and custody scorecard."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import subprocess

from flint import arb, ctx

from certificates import BITS, ROUNDED_DIGITS, angular_rows, coupled_controls, rational_ball_endpoints, soft_controls
from verdict import DESIGN, KEYS, classify

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SLUG = "wave32-N6-4d-ir-finite-graviton-sm-bootstrap-2026-12-06"
ARTIFACTS = ROOT / "artifacts" / SLUG
BASELINE = DESIGN["baseline"]
FREEZE = "029890ff5477b2e625b1610af6aa5ffcbd58e0ca"
FROZEN = {
    "design_gate.json": "b0f2a338557a5b66f5764c2c02147e08db56db83887388caa003265b1f616c8e",
    "verdict.py": "e52ebd73d06e63afe6254f812aee1357c8e9db148a016456fee316035b1976a2",
    "test_gate.py": "389f50c0839367471013822a75f80b7b93216289b49fa758f5c7ff38baed27aa",
}
QUARANTINE = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
)
FLOOR = (
    "exploratory/wave25_A5_common_cross_channel_cert/results/c3_results.json",
    "exploratory/wave25_A1c_wgc_matrix_cert/results/e2_wgc_matrix_allspin.json",
    "exploratory/wave25_A2d_hh_flatspace_b4_corridor/wave25_handoff.json",
    "exploratory/wave25_A3g_hpsi_allspin_bmax_corridor/results/g2_bmax_corridor.json",
)
PREDECESSOR = {
    "report.md": "1d2189afd96d32df3c46a00eaa06c354484ee86a541b3da5980a28ca4b030183",
    "scorecard.json": "35622e818a93665e079242b0ea75f73fe0aaccc0f0c5312cddd4b9314f41fee3",
}


def git(*args):
    return subprocess.check_output(("git", *args), cwd=ROOT)


def strict_json(value):
    return (json.dumps(value, sort_keys=True, indent=2, allow_nan=False) + "\n").encode()


def check(condition, description):
    if not condition:
        raise ValueError(description)


def custody():
    check(git("rev-parse", f"{FREEZE}^").decode().strip() == BASELINE, "Freeze baseline differs")
    codes = {sha: subprocess.run(("git", "merge-base", "--is-ancestor", sha, "HEAD"),
                                 cwd=ROOT, check=False).returncode for sha in QUARANTINE}
    check(all(code == 1 for code in codes.values()), "Quarantine ancestry probe differs")
    paths = [str((HERE / name).relative_to(ROOT)) for name in FROZEN]
    diff_size = len(git("diff", FREEZE, "--", *paths))
    check(diff_size == 0, "Frozen files differ from freeze")
    for name, relpath in zip(FROZEN, paths, strict=True):
        data = (HERE / name).read_bytes()
        check(data == git("show", f"{FREEZE}:{relpath}"), f"Commit byte mismatch for {name}")
        check(sha256(data).hexdigest() == FROZEN[name], f"Digest mismatch for {name}")
    return {"baseline": BASELINE, "freeze_commit": FREEZE, "frozen_diff_bytes": diff_size,
            "quarantine_exit_codes": codes, "frozen_sha256": FROZEN,
            "w31_b1_sha256_at_intake": PREDECESSOR}


def floor():
    blobs = {path: git("show", f"{BASELINE}:{path}") for path in FLOOR}
    a5, a1c, a2d, a3g = (json.loads(data) for data in blobs.values())
    corridor = {}
    hh = a2d["a5_c3_pending_channel_certificate"]["per_mir_scheme"]
    for ir, row in a5["per_mir_scheme"].items():
        check(row["common_bmax_certified"] is True, "Uncertified A5 cap")
        corridor[ir] = {
            "A5_shifted": row["common_bmax_tilde_dimless"],
            "A5_raw_Mb": row["common_bmax_Mb_linear_dimless"],
            "A2d_hh_raw_Mb": hh[ir]["hh_joint_b_raw_Mb_max_int"],
            "A3g_hpsi_raw_Mb": a3g["schemes"][ir]["b_raw_Mb_max_binding"],
        }
    benchmarks = a1c["benchmarks"]
    return {"source_sha256": {path: sha256(data).hexdigest() for path, data in blobs.items()},
            "A5_c1": a5["common_c1"], "A5_M_GeV": a5["common_M_primary_GeV"],
            "A1c_pure_g2_c1": benchmarks["pure_g2_sharp"]["c1_eff_exact_rational"],
            "A1c_RN_WGC_c1": benchmarks["full_rn_wgc_matrix"]["c1_eff_exact_rational"],
            "corridors": corridor, "nonlinear_B4_imported": False,
            "calibration_scope": "EFT and regulator convention check at the source scales; no Planck matching."}


def scorecard():
    custody_record = custody()
    calibration = floor()
    ctx.prec = BITS
    planck = tuple(map(str, rational_ball_endpoints(1/(8*arb.pi()))))
    controls = coupled_controls(DESIGN["controls"]["orbital_spin_caps"],
                                DESIGN["controls"]["dyadic_energy_grids_in_tan_half_angle"])
    evidence = dict.fromkeys(sorted(KEYS), False)
    evidence.update(audited_linearized_floor=True, no_proxy_spectrum=True)
    return {
        "verdict": classify(evidence).value,
        "evidence": evidence,
        "L1_OPEN_03": "OPEN",
        "N6": "UNRESOLVED",
        "provenance": custody_record,
        "link1_floor": calibration,
        "link3_full_pass_claimed": False,
        "link4_day0_pass_claimed": False,
        "gate5_credit": "OPEN",
        "remote_cloud_spend_usd": 0,
        "tracked_cloud_runs": 0,
        "fabricated_proxy_spectrum_used": False,
        "planck_GM_squared_interval": planck,
        "uniform_physical_planck_ir_map_error": None,
        "physical_coupled_sdps_solved": 0,
        "control_scope": "Exact operator-cone support with analytic angular test vectors; independent blocks, no spectral fit.",
        "arb_precision_bits": BITS,
        "arb_rounded_endpoint_digits": ROUNDED_DIGITS,
        "angular_rows": angular_rows(),
        "coupled_cone_controls": controls,
        "primal_dual_midpoints_checked": sum(len(row["cells"]) for row in controls),
        "operator_error_controls": soft_controls(),
        "unavailable_physical_bounds": dict.fromkeys(("c_R3", "g_2", "g_4", "c_Weyl2", "M_s_over_M_P")),
    }


def main():
    parser = argparse.ArgumentParser()
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--check", action="store_true")
    modes.add_argument("--write", action="store_true")
    args = parser.parse_args()
    output = strict_json(scorecard())
    path = ARTIFACTS / "scorecard.json"
    if args.check:
        check(path.read_bytes() == output, "Scorecard byte mismatch")
    else:
        ARTIFACTS.mkdir(parents=True, exist_ok=True)
        path.write_bytes(output)
    fine = [row for row in json.loads(output)["coupled_cone_controls"]
            if row["energy_cells"] == max(DESIGN["controls"]["dyadic_energy_grids_in_tan_half_angle"])
            and row["orbital_J"] in DESIGN["controls"]["orbital_spin_caps"]]
    for row in fine:
        print(row["orbital_J"], *(f"{float(Fraction(row[key])):.8f}" for key in ("lower", "upper")))
    print("Numerical and custody checks complete")


if __name__ == "__main__":
    main()
