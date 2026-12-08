"""Read audited handoffs from the pinned Git object and compare exact bounds."""

from fractions import Fraction
import hashlib
import json
import subprocess

from verdict import DESIGN

PINNED = {
    "A1c": ("exploratory/wave25_A1c_wgc_matrix_cert/wave25_handoff.json",
            "1dbeaafe758468649cf0e6e56ede25d84ed719f48401b9708faa235bc2898fe0"),
    "A2d": ("exploratory/wave25_A2d_hh_flatspace_b4_corridor/wave25_handoff.json",
            "dcc37b5b4dedc537646a62c2f1b878b6b08362d8c3df74d77749525856dff2e8"),
    "A3g": ("exploratory/wave25_A3g_hpsi_allspin_bmax_corridor/a3g_handoff.json",
            "eeb8c9ba8d9a85f1f2a26f9d511159064b34d0b546a5537c8a731c74f6789088"),
    "A5": ("exploratory/wave25_A5_common_cross_channel_cert/wave25_handoff.json",
           "d81a35c921b66aaace82743821dec9759cd60ca1b36a63db781f6b2184848623"),
}


def pinned_source(root, path, digest):
    raw = subprocess.check_output(["git", "show", f"{DESIGN['baseline']}:{path}"], cwd=root)
    if hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError(f"Unexpected hash for {path}")
    return raw


def run_corridor(root):
    files = {k: json.loads(pinned_source(root, *pin)) for k, pin in PINNED.items()}
    assert all(f["link1_full_pass_granted"] is False for f in files.values())
    a5 = files["A5"]["c3_common_corridor_summary"]
    a1c = files["A1c"]["e3_summary"]["ir_impact_parameter_ceilings"]
    a2d, a3g = (files[k]["a5_c3_pending_channel_certificate"]["per_mir_scheme"]
                for k in ("A2d", "A3g"))
    m = Fraction(a5["common_M_primary_GeV"])
    rows = {}
    for scheme, data in a5["per_scheme_physical_GeV_inv"].items():
        common = Fraction(data["certified_5ch_min_phys_exact"])
        dyadic = a1c[scheme]["b_phys_max_GeV_inv_lb"]
        wgc = Fraction(int(dyadic["man"])) * Fraction(2)**int(dyadic["exp"])
        hh = a2d[scheme]["hh_joint_b_raw_Mb_max_int"]
        hpsi = a3g[scheme]["b_raw_Mb_max_binding"]
        assert hpsi == a3g[scheme]["b_tilde_max_binding"] - 1
        assert hh == a2d[scheme]["hh_joint_b_tilde_max_int"]
        assert Fraction(hh, m) == Fraction(data["audited_a2d_hh_phys_exact"])
        assert Fraction(hpsi, m) == Fraction(data["audited_a3g_hpsi_phys_exact"])
        assert common < min(wgc, Fraction(hh, m), Fraction(hpsi, m))
        assert data["binding_channel"] == "gg_g1c_lumen_route"
        assert data["certified_5ch_common_corridor_valid"] is True
        rows[scheme] = {"A5_physical_b_exact_GeV_inverse": str(common),
                        "A5_physical_b_display_floor_GeV_inverse": data["certified_5ch_min_phys_floor"],
                        "A1c_physical_b_exact_GeV_inverse": str(wgc),
                        "A2d_raw_Mb": hh, "A3g_raw_Mb": hpsi}
    # Exact free on-shell restricted model: momentum and energy are both
    # diagonal, so every retained pole is still at E=p. Weights affect residues.
    p = [Fraction(1, 8)*k for k in (1, 2, 4, 7, 9, 13)]
    retained = p[:4]
    secants = [(e2-e1)/(q2-q1) for e1, e2, q1, q2 in zip(
        retained[:-1], retained[1:], retained[:-1], retained[1:], strict=True)]
    assert all(c == 1 for c in secants)
    # Another compatible diagonal Hamiltonian has different pole positions
    # but the identical abstract boost, taper and cost operators.
    shifted = [k + k*k/Fraction(100) for k in retained]
    shifted_secants = [(e2-e1)/(q2-q1) for e1, e2, q1, q2 in zip(
        shifted[:-1], shifted[1:], retained[:-1], retained[1:], strict=True)]
    assert min(shifted_secants) > 1
    benchmarks = {}
    for name, energy, linear, quadratic in (
        ("Fermi_LAT", 30, 7.6*1.22e19, 1.3e11),
        ("LHAASO", 7000, 1.1e20, 7.2e11),
    ):
        benchmarks[name] = {"energy_GeV": energy, "linear_EQG_GeV": linear, "quadratic_EQG_GeV": quadratic,
                            "linear_abs_dc_over_c": energy/linear,
                            "quadratic_abs_dc_over_c": 1.5*(energy/quadratic)**2}
    return {"pins": {k: dict(path=f, sha256=h) for k, (f, h) in PINNED.items()},
            "rows": rows, "global_status": files["A5"]["link1_global_verdict"],
            "pins_verified": files["A5"]["link1_global_verdict"] == "LINK1-CONDITIONAL",
            "free_retained_model_dc_over_c": 0, "observational_benchmarks": benchmarks,
            "stipulated_diagonal_counterexample_secant_shifts": [str(s-1) for s in shifted_secants],
            "soft_boost_physical_dispersion_map_available": False,
            "matched_dispersive_functionals_available": False}
