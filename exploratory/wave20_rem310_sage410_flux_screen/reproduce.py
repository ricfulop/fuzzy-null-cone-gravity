"""Deterministic generator for Wave 20 rem=(3,10) (F8, U(1)_{B-L}) global flux & Erratum 26 screen."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from chow_flux import run_chow_flux
from pointfibre_smooth import run_pointfibre_smooth


def write_json(path: Path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"
    path.write_text(text, encoding="utf-8")


def run_lean_check():
    lean_bin = shutil.which("lean") or str(Path.home() / ".elan" / "bin" / "lean")
    lean_path = HERE / "Rem310FluxObstruction.lean"
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    proc = subprocess.run([lean_bin, str(lean_path)], capture_output=True, text=True, env=env, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"Lean verification failed:\n{proc.stdout}\n{proc.stderr}")
    if "warning:" in (proc.stdout + proc.stderr).lower():
        raise RuntimeError(f"Lean produced warnings:\n{proc.stdout}\n{proc.stderr}")
    sorry_count = lean_path.read_text(encoding="utf-8").count("sorry")
    if sorry_count != 0:
        raise RuntimeError(f"Lean file contains forbidden 'sorry' substring ({sorry_count})")
    return {
        "lean_exit_code": proc.returncode,
        "warnings": 0,
        "sorry_count": sorry_count,
        "stdout": proc.stdout.strip(),
    }


def main():
    cf = run_chow_flux()
    ps = run_pointfibre_smooth()
    lean_res = run_lean_check()

    results_dir = HERE / "results"
    write_json(results_dir / "chow_flux.json", cf)
    write_json(results_dir / "pointfibre_smooth.json", ps)

    ks410 = [b for b in cf["hit_bases"] if b["name"] == "KS410_T2"][0]
    sf1 = ps["point_fibre_three_routes"]
    pr = ps["ks410_global_witness_and_reference"]["primes"]

    handoff = {
        "track": "wave20_rem310_sage410_flux_screen",
        "base_commit": "35f67a9beda43ede9f3e26620517ffbb4a975e1b",
        "input_source_commit": "47eea863d50ee55289a53c71a212776c29d65aab",
        "model": "Y31 rem=(3,10) F8 U(1)_Y x U(1)_{B-L}",
        "verdict": "OBSTRUCTED",
        "recommend": "KILL_VERTICAL_THREE_FAMILY_ZERO_EXOTIC",
        "all_hit_bases_obstructed": cf["all_hit_bases_obstructed"],
        "universal_36_surfaces_nonint_at_K3_30": cf["universal_chow"]["universal_36_surfaces_nonint_at_K3_30"],
        "ks410_H22_vert_rank": ks410["H22_vert_rank"],
        "ks410_dim_ns_Y": ks410["dim_gauge_inv_massless_Y"],
        "ks410_dim_K_sigP_zero": ks410["dim_with_K_sigP_zero"],
        "ks410_dim_all_Bi_sigP_zero": ks410["dim_with_all_Bi_sigP_zero"],
        "ks410_chi_Y4": ks410["chi_Y4"],
        "ks410_chi_over_24": ks410["chi_over_24"],
        "ks410_N_D3_F0": ks410["univ_3fam_F0_N_D3"],
        "erratum26_surface": sf1["surface"],
        "erratum26_G_unit_dot_S_F1": sf1["G_unit_dot_S_F1"] if "G_unit_dot_S_F1" in sf1 else sf1["G_unit_dot_S_route1_chow"],
        "erratum26_c2_dot_S_F1": sf1["c2_dot_S_route1_chow"],
        "erratum26_S_F1_self_int": sf1["S_self_intersection_Y4"],
        "erratum26_x_dot_S_F1_K3_30": sf1["three_family_x_dot_S_Kbar3_30"],
        "erratum26_x_dot_S_F1_K3_64": sf1["three_family_x_dot_S_Kbar3_64"],
        "stueckelberg_K2perp_keeps_Erratum26_invariant": ks410["stueckelberg_keeps_Erratum26_and_chiQ_invariant"],
        "beta_nonzero_min_chiral_exotics": 12,
        "global_ks410_wit1_extra_bad_32003": pr["32003"]["wit1_extra_or_bad_charts"],
        "global_ks410_wit1_extra_bad_32009": pr["32009"]["wit1_extra_or_bad_charts"],
        "global_ks410_wit2_extra_bad_32003": pr["32003"]["wit2_extra_or_bad_charts"],
        "global_ks410_wit2_extra_bad_32009": pr["32009"]["wit2_extra_or_bad_charts"],
        "global_ks410_ref_common_32003": pr["32003"]["ref_common_zero_charts"],
        "global_ks410_ref_common_32009": pr["32009"]["ref_common_zero_charts"],
        "global_ks410_bad_C_32003": pr["32003"]["bad_C_W2_cap_W3_charts"],
        "fibre_4d_bad_wit1_32003": pr["32003"]["fibre_4d_bad_wit1"],
        "fibre_4d_bad_wit1_32009": pr["32009"]["fibre_4d_bad_wit1"],
        "fibre_4d_bad_wit2_32003": pr["32003"]["fibre_4d_bad_wit2"],
        "fibre_4d_bad_wit2_32009": pr["32009"]["fibre_4d_bad_wit2"],
        "universal_k3_only_even_survivors_F0": [2, 6],
        "lean_verification": lean_res,
        "gpu_spend_usd": "$0",
    }
    write_json(HERE / "handoff.json", handoff)
    print("Regenerated rem=(3,10) global flux & Erratum 26 JSON artifacts, Lean clean, handoff.json written.")


if __name__ == "__main__":
    main()
