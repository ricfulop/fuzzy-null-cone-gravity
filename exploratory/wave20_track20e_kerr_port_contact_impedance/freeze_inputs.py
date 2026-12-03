"""Build the frozen arithmetic from pin-identified gain and injection ledgers."""

import csv
import gzip
import io
import json
import subprocess
from decimal import Decimal, localcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
AUDIT = "427b03c"
TRACK = "84b24ac"
OLD = "wave19_track19e_kerr_port_lehmann_response"
AUD = "wave19_audit_x19e_kerr_port_lehmann_response"
F17 = "wave17_track17f_calibrated_echo_cosmo"


def blob(commit, folder, file):
    return subprocess.check_output(
        ["git", "show", f"{commit}:exploratory/{folder}/{file}"], cwd=HERE
    )


def read(commit, folder, file):
    return json.loads(blob(commit, folder, file))


def json_text(value):
    return json.dumps(value, indent=2, allow_nan=False) + "\n"


def damping(gain):
    """Solve G*(1-D)/(1+D)=1, using 40-digit decimal input arithmetic."""
    with localcontext() as ctx:
        ctx.prec = 40
        gain = Decimal(str(gain))
        return float(1 - 2 / (1 + gain))


def build():
    inherited = read("2baf373", OLD, "prereg_19e.json")
    x19 = read(AUDIT, AUD, "audit_results.json")
    refs = x19["kerr"]["witnesses"]
    hand = read(AUDIT, AUD, "wave20_audit_handoff.json")
    ode = read(TRACK, OLD, "kerr_and_gain.json")
    tol = 1e-14
    cross_tol = 2e-10
    rows = []
    for key, ref in refs.items():
        event, draw, channel = key.split("/")
        ell, m = map(int, channel.split(","))
        witness = damping(ref["own_best_gain"])
        band = damping(ref["own_band_peak_gain"])
        assert abs(witness - ref["D_need_witness"]) < tol
        assert abs(band - ref["D_need_band"]) < tol
        assert abs(damping(ode["witnesses"][key]["best_gain_refined"]) - witness) < cross_tol
        for slot in inherited["rotating_time"]["maps_in_M_units"]:
            rows.append(dict(event=event, draw=draw, ell=ell, m=m, map_slot=slot,
                             D_need_witness=witness, D_need_band_estimate=band,
                             D_need_guarded_fail=damping(ref["own_best_gain"] - 5e-10),
                             gain_witness=ref["own_best_gain"],
                             gain_band_estimate=ref["own_band_peak_gain"],
                             fraction_witness=ref["own_best_fraction"],
                             fraction_band_estimate=ref["own_band_peak_fraction"]))
    by_key = {(r["event"], r["draw"], r["ell"], r["m"], r["map_slot"]): r for r in rows}
    counts = {}
    archive = gzip.decompress(blob(AUDIT, AUD, "response_rows_own.csv.gz")).decode()
    for row in csv.DictReader(io.StringIO(archive)):
        key = (row["event"], row["draw"], int(row["ell"]), int(row["m"]), row["map_slot"])
        counts[key] = counts.get(key, 0) + 1
        rec = by_key[key]
        assert abs(rec["D_need_witness"] - float(row["D_need_witness"])) < tol
        assert abs(rec["D_need_band_estimate"] - float(row["D_need_band"])) < tol
    assert len(counts) == 84 and set(counts.values()) == {96}
    minimum = min(r["D_need_witness"] for r in rows)
    largest = max(r["D_need_band_estimate"] for r in rows)
    assert abs(minimum - hand["damping_needed"]["weakest_witness"]) < tol
    assert abs(largest - hand["damping_needed"]["largest_band"]) < tol
    ledger = read("7623682", F17, "echo_injections.json")
    analyses = ledger["GW150914"]["primary"]
    # Locate the records by their frozen row ID, independent of ledger nesting.
    def find(value, query):
        if isinstance(value, dict):
            if value.get("id") == query:
                yield value
            for child in value.values():
                yield from find(child, query)
        if isinstance(value, list):
            for child in value:
                yield from find(child, query)

    alpha50 = [next(find(analyses, f"GW150914|A_ohmic(gamma={g})|eps=1e-40"))["alpha_50"]
               for g in ("0.1", "10")]
    assert alpha50 == inherited["kill_criterion_if_reopen"]["historical_alpha50_reference_only"]
    return {
        "schema": "wave20.track20e.preregistration.1",
        "dispatch_sha256": "1fc735276b67e0594d63a1f16c97a2554f4d320f6fe5a06d540a90b465037751",
        "base": BASE,
        "inherited_verbatim_2baf373": inherited,
        "D_need": {
            "method": "Zero-reactance necessary threshold for the low-D branch; (G-1)/(G+1). Depends on spin/mode, not mass or clock. A witness can fail; an empirical peak can only screen.",
            "sources": "427b03c audit_results.json kerr.witnesses and per_slot; all 8064 response_rows_own.csv.gz rows; wave20_audit_handoff.json. Independent check against 84b24ac ODE witness gains.",
            "audit_abs_tolerance": tol, "ode_witness_abs_tolerance": cross_tol,
            "weakest_witness": minimum, "largest_band_estimate": largest,
            "per_slot_response_context": x19["per_slot"], "rows": rows,
        },
        "selection": {
            "principle": "Keep the affine bulk divergence and finite-surface variational data explicit. Derive only the terms required once the ensemble is specified. Paper II selects a wall only if the action/constraints uniquely fix its data, canonical source, and retarded prescription before comparison to gain.",
            "natural": "Dirichlet EH+GHY+compatible joints is the reference completion for fixed induced metric; round null cut boundary conditions do not fix the timelike ensemble. Trace Legendre transform only for prescribed conformal metric and mean curvature. Finite intrinsic and dissipative functionals need separate data.",
            "Dirichlet": "POSTULATED ensemble; conditional GHY variation DERIVED. Test fixed-offset timelike cylinder, unreferenced Brown-York signature and shared spacelike cut, vacuum constraints, exterior localization and compatible corners per An–Anderson. Track degeneracy at fixed offset and limit separately.",
            "conformal": "POSTULATED [h], mean curvature and corner angle. Check precise existence, uniqueness, continuous dependence and background conditions of cited results. Do not infer Kerr data from a flat computation.",
            "mixed": "POSTULATED real finite boundary functional. Test incoming characteristic count, complementary boundary symbol/energy estimate and constraint preservation. A radiative real Robin model has a separate lower-order energy test.",
            "dissipative": "POSTULATED characteristic law. Test nonnegative corotating boundary power and maximal dissipativity at the radiative principal level. For Einstein IBVP require gauge/constraint completion, admissible data and local estimates; test true ingoing continuation separately.",
        },
        "floor": {
            "sources": "7623682 echo_injections.json GW150914 primary, and ef74368 report.md V6/m2. The 16E reference |R|=9/11 for both rows. 17F scales complete detector templates with alpha.",
            "alpha50_GW150914_refs": alpha50,
            "alpha50_GW190519_primary_censored_above": 10.0,
            "alpha50_GW250114": None,
            "reflectivity_proxy_GW150914_refs": [a * 9 / 11 for a in alpha50],
            "reflectivity_proxy_screen": max(alpha50) * 9 / 11,
            "scope": "Use larger replayed reference as a numerical comparison only, under linear first-echo amplitude scaling with identical source and transfer. Full multi-echo waveforms do not scale with wall modulus. Physical floor requires a matched event/mode/source/phase calibration and remains null. Never infer detectability for GW250114 from historical alpha50.",
        },
        "scan": {
            "contact": "constant real Ohmic, corotating, independent of k; no phase or calibration fit",
            "ReZ0": [0, 1e-6, 1e-5, 1e-4, 1e-3, 0.003, 0.01, 0.1, 1.0],
            "Lambda": [0, 1, 1e60, 1e66],
            "c_g": inherited["g"]["c_g_slots"],
            "scope": "All geometric-coupling finite rows (6048); stress rows checked separately as inherited benchmark diagnostics. Bath is the inherited positive paired compact-window response. Preserve all regulator and window rows.",
        },
        "decision": {
            "mirror_abs_ReZ0_tolerance": 1e-10,
            "mirror_Lambda_strict_upper": 1e60,
            "mirror_guarded_gain_margin": 1e-8,
            "weak": "Derived ReZ0 at least D_need over the band in at least one event/mode/slot, certified loop gain <=1 (inherited -1e-8 margin where resolvable) and derived |R| above a matched 50% detectability floor. Historical proxy alone cannot pass.",
            "total": "Derived |R| below a matched floor over the band; exact R=0 certifies no reflected echo in that channel independent of observability. Record numerical matched-port diagnostic |R| <= 1e-10 separately.",
            "total_numeric_diagnostic_R_upper": 1e-10,
            "underdetermined": "No unique contact or source normalization follows. Positive-energy well-posed reduced radiative laws crossing at least one guarded D_need witness establish nonselection at that level. Record separately whether their nonlinear constraint-preserving Kerr completions are established.",
            "derived": "Implied by Paper II action and constraints plus declared boundary data, no fit or post-look choice. A condition that encodes chosen absorption is POSTULATED even if its response is then uniquely solved.",
        },
    }


def lean_text(freeze):
    scale = 10**15
    lines = ["import Init", "", "def scale : Nat := 1000000000000000",
             "-- Columns: nearest 1e-15 gain, nearest 1e-15 Re Z threshold.", "def gainRows : List (Nat × Nat) := ["]
    ranks = freeze["D_need"]["rows"]
    unique = list(dict.fromkeys((round(row[g] * scale), round(row[d] * scale))
                  for row in ranks for g, d in (("gain_witness", "D_need_witness"),
                                                ("gain_band_estimate", "D_need_band_estimate"))))
    lines.append(",\n".join(f"  ({gain}, {damping})" for gain, damping in unique) + "]")
    lines += [
        "def encloses (x : Nat × Nat) : Bool :=",
        "  let (g, d) := x",
        "  let target := (g - scale) * scale",
        "  decide ((d - 1) * (g + scale) ≤ target ∧ target ≤ (d + 1) * (g + scale))",
        "theorem every_damping_inversion : gainRows.all encloses = true := by decide",
        "",
        "def mirrorTol : Nat := 100000",
        "def minWitness : Nat := " + str(round(freeze["D_need"]["weakest_witness"] * scale)),
        "def maxBand : Nat := " + str(round(freeze["D_need"]["largest_band_estimate"] * scale)),
        "def weakScan : Nat := 3000000000000",
        "theorem mirror_separated : mirrorTol + 1 < minWitness := by decide",
        "theorem weak_above_peak : maxBand + 1 < weakScan := by decide",
        "",
        "-- Conservative ceiling for the larger first-echo reference proxy in millionths.",
        "def proxyCeiling : Nat := 970496",
        "theorem weak_above_proxy : proxyCeiling * 1003 < 997 * 1000000 := by decide",
        "",
        "#print axioms every_damping_inversion",
        "#print axioms mirror_separated",
        "#print axioms weak_above_peak",
        "#print axioms weak_above_proxy",
    ]
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    # This generator reproduces the freeze. The results suite compares in memory.
    freeze = build()
    (HERE / "prereg_20e.json").write_text(json_text(freeze))
    (HERE / "Freeze20E.lean").write_text(lean_text(freeze))
