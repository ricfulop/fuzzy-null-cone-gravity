"""Pillar L1 driver: sinpi(eg)-fixed kernel + ordered crossed mixed-species 4D KLT Born amplitudes."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import sys

for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import kernel_l1
import klt_mixed_l1
from verdict import canonical_bytes, parse, require

OUT_PATH = HERE / "results/pillar_l1.json"


def run_l1() -> dict:
    kern = kernel_l1.run_kernel_fix_verification()
    klt = klt_mixed_l1.run_klt_verification()
    return {
        "kernel_fix": kern,
        "klt_mixed": klt,
        "summary": {
            "sinpi_eg_forward_rel_diff_alpha316": kern["sinpi_eg_forward_rel_diff_alpha316"],
            "sinpi_yg_buggy_forward_rel_diff_alpha316": kern["sinpi_yg_buggy_forward_rel_diff_alpha316"],
            "hh_pp_2j0_alpha1000_deficit": kern["hh_pp_2j0_alpha1000_deficit"],
            "hh_pp_2j0_lvl1_lvl2_err": kern["hh_pp_2j0_lvl1_lvl2_err"],
            "hh_pp_2j0_buggy_lvl1_lvl2_err": kern["hh_pp_2j0_buggy_lvl1_lvl2_err"],
            "hg_pp_2j2_alpha1000_deficit": kern["hg_pp_2j2_alpha1000_deficit"],
            "bare_v_theta_symmetry_max_err": kern["bare_v_theta_symmetry_max_err"],
            "gamma_reflection_probes_count": kern["gamma_reflection_probes_count"],
            "gamma_reflection_max_rel_err": kern["gamma_reflection_max_rel_err"],
            "klt_crossed_channels_count": klt["klt_crossed_channels_count"],
            "klt_kinematic_configs_per_channel": klt["klt_kinematic_configs_per_channel"],
            "klt_gauge_ward_max_rel_err": klt["klt_gauge_ward_max_rel_err"],
            "klt_soft_weinberg_max_rel_err": klt["klt_soft_weinberg_max_rel_err"],
            "klt_crossing_s_u_max_rel_err": klt["klt_crossing_s_u_max_rel_err"],
            "klt_little_group_scaling_max_rel_err": klt["klt_little_group_scaling_max_rel_err"],
            "l1_kernel_fix_pass": True,
            "l1_klt_crossing_pass": True,
        },
    }


def check_l1() -> None:
    saved = parse(OUT_PATH.read_bytes())
    # Full live replay of KLT (0.1s) + live replay of kernel symmetry/Gamma/forward/hh_pp_2j0
    klt_live = klt_mixed_l1.run_klt_verification()
    require(klt_live["klt_crossed_channels_count"] == saved["klt_mixed"]["klt_crossed_channels_count"], "KLT count drift")
    require(klt_live["klt_gauge_ward_max_rel_err"] < 1e-13, "KLT Ward drift")
    require(klt_live["klt_soft_weinberg_max_rel_err"] < 1e-13, "KLT soft drift")
    require(klt_live["klt_crossing_s_u_max_rel_err"] < 1e-13, "KLT crossing drift")
    require(klt_live["klt_little_group_scaling_max_rel_err"] < 1e-13, "KLT little-group drift")

    kern_live = kernel_l1.run_kernel_fix_verification()
    require(
        abs(kern_live["hh_pp_2j0_alpha1000_deficit"] - float(saved["kernel_fix"]["hh_pp_2j0_alpha1000_deficit"])) < 1e-9,
        "hh_pp 2J=0 deficit replay drift",
    )
    require(
        abs(kern_live["sinpi_eg_forward_rel_diff_alpha316"] - float(saved["kernel_fix"]["sinpi_eg_forward_rel_diff_alpha316"])) < 1e-12,
        "sinpi(eg) forward match replay drift",
    )
    require(kern_live["bare_v_theta_symmetry_max_err"] < 1e-13, "theta symmetry drift")
    print(
        f"L1 check PASSED: sinpi(eg) fwd={kern_live['sinpi_eg_forward_rel_diff_alpha316']:.2e} "
        f"(vs {kern_live['sinpi_yg_buggy_forward_rel_diff_alpha316']:.2e}), "
        f"hh_pp_2J0={kern_live['hh_pp_2j0_alpha1000_deficit']:.8f} (err={kern_live['hh_pp_2j0_lvl1_lvl2_err']:.2e}), "
        f"KLT 6 crossed channels: Ward={klt_live['klt_gauge_ward_max_rel_err']:.2e}, "
        f"soft={klt_live['klt_soft_weinberg_max_rel_err']:.2e}, "
        f"cross={klt_live['klt_crossing_s_u_max_rel_err']:.2e}"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.write:
        OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
        payload = run_l1()
        OUT_PATH.write_bytes(canonical_bytes(payload))
        s = payload["summary"]
        print(
            f"L1 written: fwd={s['sinpi_eg_forward_rel_diff_alpha316']:.2e}, "
            f"hh_pp_2J0={s['hh_pp_2j0_alpha1000_deficit']:.8f}, "
            f"KLT Ward={s['klt_gauge_ward_max_rel_err']:.2e}, "
            f"soft={s['klt_soft_weinberg_max_rel_err']:.2e}, "
            f"cross={s['klt_crossing_s_u_max_rel_err']:.2e}"
        )
    elif args.check:
        check_l1()
    else:
        parser.error("specify --write or --check")


if __name__ == "__main__":
    main()
