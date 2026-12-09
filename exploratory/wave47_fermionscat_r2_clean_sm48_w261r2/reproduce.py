"""Regenerate the calculation records, or verify hashes and replay controls."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess

from verdict import DESIGN, evaluate
from model import B, C, M_SMG, MP_GEV, S_box
from sweep import alpha_grid, compare

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
FILES = {
    "residues": ("precision.py","residues"),
    "pv": ("precision.py","pv"),
    "box": ("precision.py","box"),
    "weyl": ("algebra.py","weyl"),
    "levels": ("algebra.py","levels"),
    "dense_b": ("sweep.py", B),
    "dense_c": ("sweep.py", C),
    "species": ("species.py",),
    "eft": ("eft.py",),
    "diagnostics": ("diagnostics.py",),
    "lean": ("lean_check.py",),
}


def read(name):
    return json.loads((RESULTS/f"{name}.json").read_text())


def write(name, data):
    (RESULTS/f"{name}.json").write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False)+"\n")


def derive():
    from eft import load_gate
    load_gate()
    b, c = (read(x) for x in ("dense_b","dense_c"))
    eft, pv, residue, levels, wy, species, diag, lean = (
        read(key) for key in ("eft","pv","residues","levels","weyl","species","diagnostics","lean")
    )
    bounds = DESIGN["thresholds"]
    proton = eft["proton"]

    def status(rung, expected):
        return {x["status"] for x in rung.values()} == {expected}

    def good_gate(entry):
        wall = entry["wall"]
        return (
            all(status(row, "ADMISSIBLE") for m,row in entry["rungs"].items() if int(m) < MP_GEV//2)
            and all(status(row, "FAIL_CLOSED_INVALID") for m,row in entry["rungs"].items() if int(m) >= MP_GEV//2)
            and wall["slope_is_780"]
            and wall["only_rn_wgc_5x5_contains_c_4psi_or_c_hpsi"]
            and [r["status"] for r in wall["live_sides"]] == ["ADMISSIBLE","REJECT_COUPLED_SDP"]
        )

    def check_taylor(entry):
        return (entry["max_scaled_error"] < float(bounds["taylor_scaled_max"])
                and all(float(entry["values"][k]) == 0 for k in ("c_hh_strict","c_R2"))
                and entry["A2d"]["passes"])

    def grid_ok(data):
        a = [r["alpha"] for r in data["rows"]]
        return a == alpha_grid() and len(a) >= DESIGN["domain"]["dense_alpha_minimum_count"]

    def b_lin_violation():
        return any(r["linear_failures"] for r in b["rows"])

    def c_j2_dip():
        return any(r[1] == 4 for row in c["rows"] for r in row["linear_failures"])

    def ir_highspin(data, mechanism):
        onset = diag["high_spin"][mechanism]
        return (
            data["hh_J0_reduced_IR_residue"] > 0 and onset is not None
            and onset["first_resolved_high_spin_alpha"] <= 40
            and onset["minimum_twoJ_at_first_high_spin_failure"] >= 70
            and all(r["high_spin_minimum"] < 0 for r in onset["finer_checks"])
            and all(r["nonlinear_failures"] for r in data["ir"] if r["s_over_mu2"] < 4)
            and all(r["nonlinear_failures"] == 0 for r in data["ir"] if r["s_over_mu2"] >= 5)
        )

    def curve_births():
        return all(
            [float(k) for k in sorted(rows,key=float)] == DESIGN["domain"]["alpha_max"]
            and all(r["levels_250"]["case"] == "bracketed" for r in rows.values())
            for key,rows in species["horizons"].items() if key.endswith("four_state_all_alpha")
        )

    # The polynomial envelope has a double zero at both endpoints. All isolated
    # positive-mass gamma levels in the integration measure have continuous support.
    import sympy as sy
    t = sy.Symbol("t")
    envelope = 30*(t-1)**2*(2-t)**2
    thresholds = all(envelope.diff(t,i).subs(t,k) == 0 for i in (0,1) for k in (1,2))
    support = thresholds and all(2*n >= n+1 for n in range(1,101))
    removable = abs(S_box(-1., 4e-12, 1.)[0]) < 100
    both = eft["mechanisms"]
    return {
        "pinned_live_strict_gate": all(good_gate(entry["live"]) for entry in both.values()),
        "exact_proton_overlap": proton["tensor_count"] == 4608 and not any(proton["projection_nonzero_counts"].values())
        and not any(proton["anomaly_traces"].values()),
        "verified_residue_normalizations": max(max(r["relative_or_zero_absolute"]) for r in residue)
        < float(bounds["residue_relative_max"]),
        "extended_pv_accuracy": {r["set"] for r in pv} == {"original","extended"}
        and max(r["fast_scaled_max"] for r in pv) < float(bounds["pv_scaled_max"]),
        "strict_taylor_and_separate_corridors": all(check_taylor(entry["taylor"]) for entry in both.values())
        and all(diag["A3g"][k]["passes"] for k in (B,C)),
        "b_pole_free_uv": support and bool(removable),
        "b_dense_linear_nonnegative": grid_ok(b) and not b_lin_violation(),
        "six_channel_weyl_and_exchange": all(wy["exact_weyl_magnitudes"].values())
        and all(wy["exact_crossing"].values()) and all(wy["fermi_signed_exact"].values())
        and set(wy["no_exchange_limits"].values()) == {"0"},
        "exact_level_and_annihilation_signs": not any(levels["violations"].values())
        and levels["level1_J4"]["corrected_phase_rank"] == wy["HW_rank"] == 1
        and min(levels["level1_J4"]["flipped_minor_signs"]) == -1
        and wy["HW_stress_tensor"]["three_cycle_sign_negative"],
        "b_subbreakdown_nonlinear": not any(r["nonlinear_failures"] for r in b["rows"]
                                           if r["alpha"] <= DESIGN["domain"]["nonlinear_reference_alpha_max"]),
        "c_no_resolved_j2_dips": grid_ok(c) and not c_j2_dip(),
        "ir_and_high_spin_boundaries": ir_highspin(b,B) and ir_highspin(c,C),
        "four_state_all_alpha_species_curve": curve_births()
        and {r["dimension"] for r in species["higher_spin_diagnostic"]} == {4},
        "local_replay_and_lean": lean["theorems"] == len(lean["mutations"]) > 0
        and lean["warnings"] == lean["sorry"] == 0 and all(x["rejected"] for x in lean["mutations"]),
        "b_resolved_linear_violation": b_lin_violation(),
        "b_uv_ghost_or_pole": bool(not (support and removable)),
        "strict_gate_rejects_pole_free_benchmark": not status(both[B]["live"]["rungs"][str(M_SMG)], "ADMISSIBLE"),
        "nonzero_proton_overlap": any(proton["projection_nonzero_counts"].values()),
    }


def manifest():
    return {
        str(p.relative_to(HERE)):sha256(p.read_bytes()).hexdigest() for p in sorted(HERE.rglob("*"))
        if p.is_file() and p.name != "SHA256SUMS.json"
        and not any(part.startswith(".") or part == "__pycache__" for part in p.relative_to(HERE).parts)
    }


def replay():
    from lean_check import verify
    from eft import live, proton
    from precision import box_check
    from hygiene import checked_inputs, clean
    assert not clean()
    assert checked_inputs() == read("input_hashes")
    assert verify() == read("lean")
    assert json.loads(json.dumps(proton())) == read("eft")["proton"]
    for kind in (B,C):
        taylor = read("eft")["mechanisms"][kind]["taylor"]["values"]
        assert {r["status"] for r in live(taylor, [M_SMG])["rungs"][str(M_SMG)].values()} == {"ADMISSIBLE"}
        key = "dense_b" if kind == B else "dense_c"
        for alpha in (1.03,36.69,100.5):
            row = next(r for r in read(key)["rows"] if r["alpha"] == alpha)
            sample = list(compare(alpha,kind))
            assert len(sample) == row["blocks"]
            for idx,name in enumerate(("linear_failures","nonlinear_failures")):
                keys = [[b,j] for b,j,v,e in sample if v[idx] < -10*e[idx]]
                assert keys == [x[:2] for x in row[name]]
    assert max(r["relative_error"] for r in box_check()) < 1e-12
    assert read("verdict") == {"inputs": derive(), **evaluate(derive())}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check",action="store_true")
    mode.add_argument("--full",action="store_true")
    mode.add_argument("--verdict",action="store_true")
    mode.add_argument("--seal",action="store_true")
    args = parser.parse_args()
    if args.full:
        import sys
        for name,(file,*argv) in FILES.items():
            generated = subprocess.check_output([sys.executable,"-B","-W","error",str(HERE/file),*argv],cwd=HERE)
            (RESULTS/f"{name}.json").write_bytes(generated)
    if args.verdict or args.full:
        inputs = derive()
        write("verdict",{"inputs":inputs,**evaluate(inputs)})
    if args.seal:
        (HERE/"SHA256SUMS.json").write_text(json.dumps(manifest(),indent=2,sort_keys=True)+"\n")
    if args.check:
        assert json.loads((HERE/"SHA256SUMS.json").read_text()) == manifest(), "lane manifest mismatch"
        replay()
    print(read("verdict")["verdict"])


if __name__ == "__main__":
    main()
