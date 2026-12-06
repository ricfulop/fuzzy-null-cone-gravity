"""Wave 25 lane A entry point: regenerate every serialized result of this folder."""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "src"))
import strict_json  # noqa: E402

import beta_amplitude_map  # noqa: E402
import checks  # noqa: E402
import dh_crosscheck  # noqa: E402
import eh_map  # noqa: E402
import handoff  # noqa: E402
import heat_kernel_dh  # noqa: E402
import stress_check  # noqa: E402


def build():
    return {
        "unit": "A1 tree kit (minimal Einstein-Maxwell, kappa/2 = 1)",
        "factorization": checks.factorization_sweep(),
        "forward_limit_ratio": checks.forward_sweep(),
        "a3a_fermion": {
            "unit": "A3a helicity-1/2 extension (graviton-fermion Compton, f g -> f g via graviton)",
            "factorization": checks.factorization_sweep(alphabet="hgf", fermion_only=True),
            "forward_limit_ratio_phased": checks.fermion_forward_sweep(),
        },
        "a1b_eh_control": eh_map.build(),
        "a1b2_dh_crosscheck": dh_crosscheck.build(),
        "a1b3_heat_kernel_dh": heat_kernel_dh.build(),
        "a1b4_beta_amplitude_map": beta_amplitude_map.build(),
        "a3a2_stress_tensor_check": {
            "summary": stress_check.sweep()[0],
            "forward_energy_densities_Tf00_Tg00": stress_check.forward_energy_densities(),
        },
    }


def _write(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        strict_json.dump(data, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")


def main(out=os.path.join(HERE, "results", "a1_treekit_checks.json")):
    data = build()
    _write(out, data)
    _write(os.path.join(os.path.dirname(out), "beta_g2_handoff.json"),
           handoff.build(data["a1b_eh_control"], data["a1b3_heat_kernel_dh"]))
    _write(os.path.join(os.path.dirname(out), "beta_g2_handoff_v2.json"),
           handoff.build_v2(data["a1b_eh_control"], data["a1b3_heat_kernel_dh"]))
    return data


if __name__ == "__main__":
    print(strict_json.dumps(main(), indent=2, sort_keys=True))
