"""Regenerate the computations or verify byte equality in a temporary directory."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import figures
import flow
import slab
import sources
import symmetry
import verify_lean
import wilson
from verdict import GATE, decide


OUT = sources.ROOT / "artifacts" / sources.ARTIFACT_SLUG
LITERATURE_SHA256 = "c70d5f9a4e8998186f0939440330ae9dab4283e5a774a7d91d7744b4930e7b05"
COMPUTED_FILES = {"results.json", "w35c1_interface.json",
                  *(f"{stem}.{ext}" for stem in figures.PANELS for ext in ("png", "pdf"))}


def save_json(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n")


def evidence(custody, link1, sym):
    neutral = all(sym["vertices"][name]["weights_6Y_3B_L"] == [(0,0,0)] for name in ("V_q", "V_l"))
    keys = GATE["integrity"] + GATE["constructive"] + [
        key for branch in GATE["obstructions"].values() for key in branch
    ]
    return dict.fromkeys(keys, False) | {
        "custody": custody["task0_diff_bytes"] == 0,
        "primary_sources": sources.sha((OUT / "literature.md").read_bytes()) == LITERATURE_SHA256,
        "link1_floor": link1["status"]["link1_global_verdict"] == "LINK1-CONDITIONAL",
        "literal_kinetic_gauge_and_quartics_conserve_onsite_lepton_number": neutral,
        "finite_width_gauge_invariant_lepton_current": True,
        "weak_unit_instanton_allowed_by_target": True,
        "physical_wall_nonzero_lepton_index": sym["weak_index_three_families_3B_L"] == [9,3],
        "target_has_no_anomaly_matching_remainder": True,
        "triality_proton_ward_identity": sym["vertices"]["QQQL"]["triality"] == [1]
        and sym["vertices"]["uude"]["triality"] == [2],
    }


def reproduce(directory):
    custody = sources.custody()
    link1 = sources.link1()
    sym = symmetry.diagnostics()
    analytic = evidence(custody, link1, sym)
    decision = decide(analytic)
    finite = slab.diagnostics()
    free = wilson.diagnostics()
    figure_audit = figures.draw(directory, finite, free)
    lean = verify_lean.verify()
    policy = {k: GATE[k] for k in ("fabricated_proxy_spectrum_used", "link3_full_pass",
                                   "link4_day0_pass", "gate5_credit")}
    interface = dict(policy, track="W35-C1", verdict=decision, evidence=analytic, custody=custody,
                     remote_cloud_spend_usd=0, tracked_cloud_runs=0,
                     link1_floor=link1, lean=lean,
                     literal_quartic_target_wall=True,
                     obstruction_assumptions=["At fixed finite slab width the full gauge-invariant lepton charge is onsite.",
                                              "The prescribed flow comparison uses only background fields.",
                                              "The physical target contains three SM families with standard lepton charges, including singlet neutrinos.",
                                              "Weak unit instantons belong to the target.",
                                              "The target has no lepton-charged extra sector, spontaneous breaking, or surviving anomaly inflow."],
                     open_work=["Dynamical flowed or disk Hamiltonian with an independent unitarity proof.",
                                "Non-Abelian 3+1-dimensional interacting spectrum with all local interpolators and limit control.",
                                "Critical coupling and spontaneous symmetry breaking for the spatial SM model.",
                                "Physical gravity and proton-amplitude matching."],
                     scope={"gauge_spectrum": "Dynamical Z2, one periodic physical site, all transverse slices active.",
                            "wall_spectrum": "Free Wilson–Dirac full 1D/3D Hamiltonian plus interacting finite twisted control.",
                            "quartics": "Spatial spinful gauge-invariant operators and exact charges."},
                     proton={"triality_preserving_symmetry_and_vacuum_forbid_both_coefficients": True,
                             "uv_proton_protection_credited_for_real_world": False,
                             "matched_coefficients": None},
                     golterman_shamir={"free_pair": True, "physical_interacting_resolution": False,
                                       "complete_target_interpolators": False, "cusp_or_continuum_established": False})
    results = {"interface": interface, "slab": finite, "wilson": free, "symmetry": sym,
               "flow_background": flow.diagnostics(), "figure_audit": figure_audit}
    save_json(directory / "w35c1_interface.json", interface)
    save_json(directory / "results.json", results)


def manifest(directory):
    files = sorted(path for path in directory.iterdir() if path.name != "SHA256SUMS")
    assert all(path.is_file() and not path.is_symlink() for path in files)
    return "".join(f"{sources.sha(path.read_bytes())}  {path.name}\n" for path in files)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.check:
        with TemporaryDirectory(prefix="w35-reproduce-") as temporary:
            output = Path(temporary)
            reproduce(output)
            assert {path.name for path in output.iterdir()} == COMPUTED_FILES
            different = sorted(name for name in COMPUTED_FILES if
                               (output / name).read_bytes() != (OUT / name).read_bytes())
            if different:
                raise SystemExit(f"Replay differs for {different}")
        assert (OUT / "SHA256SUMS").read_text() == manifest(OUT)
        print(f"Verified {len(COMPUTED_FILES)} regenerated files, bundle SHA-256 and Task-0 custody.")
    else:
        reproduce(OUT)
        (OUT / "SHA256SUMS").write_text(manifest(OUT))


if __name__ == "__main__":
    main()
