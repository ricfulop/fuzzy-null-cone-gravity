"""Regenerate every W42-INV1 record, figure and checksum, or replay and byte-compare with --check.

Single-threaded and deterministic: thread caps are set before numpy loads.
    python -B reproduce.py            # write results/, figures/, interface and SHA256SUMS
    python -B reproduce.py --check    # replay into a temporary directory and compare bytes
    python -B reproduce.py --manifest # rewrite SHA256SUMS only (after editing report.md)
"""

import os

for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_name] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
os.environ["ELAN_OFFLINE"] = "1"

import argparse  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402
from pathlib import Path  # noqa: E402
from tempfile import TemporaryDirectory  # noqa: E402

sys.dont_write_bytecode = True
sys.set_int_max_str_digits(0)

import custody  # noqa: E402
import evidence  # noqa: E402
import figures  # noqa: E402
import mirror1a  # noqa: E402
import slab1b  # noqa: E402
import verify_lean  # noqa: E402
from verdict import GATE  # noqa: E402

HERE = Path(__file__).resolve().parent
RECORDS = ("results/custody.json", "results/lean.json", "results/mechanism_1a.json",
           "results/mechanism_1b.json", "results/verdict.json", "w42inv1_interface.json")
FIGURES = tuple(f"figures/{stem}.{ext}" for stem in figures.STEMS for ext in ("pdf", "png"))
COMPUTED = RECORDS + FIGURES
OPEN_LIMITS = [
    "1A is a zero-dimensional on-site mirror: 48 complex fermion modes without spatial hopping, spin or a "
    "continuum limit. It is not a lattice chiral gauge theory.",
    "1A certifies the gap only for kappa <= 3/4, i.e. lambda = kappa/3300 <= 2.3e-4 in units of the quartic "
    "coupling. kappa = 4, 16, 64 are ground-sector Lanczos data only.",
    "U(1)_{B-L} is exact by construction. Proton stability rests on lepton triality together with B-L. "
    "Triality alone admits the sextic u u d e nu nu with dB = 1 and dL = 3.",
    "1B is a finite Z2 Gauss-law slab with w <= 5 and one periodic physical site. The stabilized neutral gap "
    "still decreases slowly (1.166 to 1.083), and the charged threshold decreases from 1.62 to 1.02. "
    "Nothing is proven beyond w = 5.",
    "The stabilized couplings depend on position along the extra dimension: transverse electric 0.35 * 0.4^s. "
    "The bulk therefore has no translation-invariant infinite-width limit.",
    "The analytic floor 26/25 bounds the pure-gauge loop chain only. The neutral gap with matter is measured, "
    "not bounded.",
    "No claim of full 4D quantum-gravitational consistency is made. The Paper I and Paper II regulators are "
    "not equated.",
]


def dumps(value):
    return json.dumps(value, indent=1, sort_keys=True, allow_nan=False) + "\n"


def roundtrip(value):
    return json.loads(dumps(value))


def sha256_file(path):
    with path.open("rb") as handle:
        return hashlib.sha256(handle.read()).hexdigest()


def headline_1a(a):
    keys = ("kappa", "lambda", "ground_energy", "sector_gap", "certified_gap_lower_bound",
            "rigorous_gap_lower_bound", "instanton_vertex_expectation", "commutator_H_L_on_ground_norm",
            "commutator_H_B_on_ground_norm", "max_abs_centered_density", "ground_residual")
    return {"sector_dimension": a["sector_dimension"], "block_dimensions": a["block_dimensions"],
            "dodecic_monomials": a["dodecic_invariance"]["monomials"],
            "dodecic_charges": a["dodecic_invariance"]["charges"],
            "selection_rules": a["selection_rules"],
            "spectra": [{k: r[k] for k in keys} for r in a["spectra"]],
            "minimal_order": a["minimal_order_enumeration"],
            "N_T_inequality": a["norm_certificate"]["N_T_inequality"],
            "bilinear_label_shifts": a["bilinear_label_shifts"],
            "proton_operator_sector_test": a["proton_operator_sector_test"]}


def headline_1b(b):
    table = {}
    for profile, rows in b["designs"].items():
        table[profile] = [{"width": r["width"], "dimension": r["dimension"], "neutral_gap": r["neutral_gap"],
                           "charged_threshold": r["charged"]["threshold"],
                           "left_chiral_occupation": r["left_chiral_occupation"],
                           "unitarity_entry_max": r["unitarity_entry_max"],
                           "min_transfer_eigenvalue": r["min_transfer_eigenvalue"],
                           "pure_gauge_gap": r["pure_gauge"]["pure_gauge_gap"]} for r in rows]
    stab = {r["width"]: r for r in b["designs"]["stabilized"]}
    return {"profiles": table, "stabilized_gap_ratio_w5_over_w4": stab[5]["neutral_gap"] / stab[4]["neutral_gap"],
            "mrrr_solver_diagnostic": b["mrrr_solver_diagnostic"],
            "dense_check_replay": b["dense_check_replay"]}


def interface(record, a, b, lean, decision, audit):
    return {
        "track": GATE["track"], "verdict": decision["verdict"], "evidence": decision["evidence"],
        "custody": record, "policy": GATE["policy"], "remote_cloud_spend_usd": 0, "tracked_cloud_runs": 0,
        "mechanism_1A": headline_1a(a), "mechanism_1B": headline_1b(b),
        "lean": {"version": lean["version"], "theorems": len(lean["theorems"]),
                 "axiom_free": len(lean["axiom_free"]), "standard_axioms_only": lean["standard_axioms_only"],
                 "rejected_live_mutations": len(lean["rejected_live_mutations"]),
                 "warnings": lean["warnings"], "sorry": lean["sorry"]},
        "figure_audit": audit,
        "measurement_disclosure": (
            "Gate unitarity uses numpy.linalg.eigh (LAPACK divide and conquer). This is the routine of the "
            "W35-C1 dense check, and it reproduces the archived W35-C1 width-2 residual. A first full sweep "
            "used scipy.linalg.eigh with its default MRRR driver. Those residuals are pinned under "
            "mrrr_solver_diagnostic and exceed 1e-13 at w = 4 and 5. The switch was made after that sweep."),
        "open_limits": OPEN_LIMITS,
    }


def reproduce(directory):
    record = custody.custody()
    a = roundtrip(mirror1a.run())
    b = roundtrip(slab1b.run())
    lean = roundtrip(verify_lean.verify())
    archived_35, flags_35 = custody.archived_w35c1()
    decision = roundtrip(evidence.assemble(record, a, b, lean, custody.archived_w34c(), archived_35, flags_35))
    audit = figures.draw(directory / "figures", a, b)
    values = {"results/custody.json": record, "results/lean.json": lean, "results/mechanism_1a.json": a,
              "results/mechanism_1b.json": b, "results/verdict.json": decision,
              "w42inv1_interface.json": interface(record, a, b, lean, decision, audit)}
    for name, value in values.items():
        path = directory / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(dumps(value))
    return decision["verdict"]


def manifest(root):
    lines = []
    for path in sorted(p for p in root.rglob("*") if p.is_file()):
        relative = path.relative_to(root).as_posix()
        if relative != "SHA256SUMS":
            assert not path.is_symlink(), relative
            lines.append(f"{sha256_file(path)}  {relative}\n")
    return "".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--manifest", action="store_true")
    args = parser.parse_args()
    if args.check:
        with TemporaryDirectory(prefix="w42-inv1-") as temporary:
            output = Path(temporary)
            verdict = reproduce(output)
            produced = sorted(p.relative_to(output).as_posix() for p in output.rglob("*") if p.is_file())
            assert produced == sorted(COMPUTED), produced
            different = [name for name in COMPUTED if sha256_file(output / name) != sha256_file(HERE / name)]
            if different:
                raise SystemExit(f"Replay differs for {different}")
        with (HERE / "SHA256SUMS").open() as handle:
            assert handle.read() == manifest(HERE), "SHA256SUMS does not match the folder"
        print(f"Verified {len(COMPUTED)} regenerated files byte for byte, SHA256SUMS and Task-0 custody. "
              f"Verdict: {verdict}")
    elif args.manifest:
        (HERE / "SHA256SUMS").write_text(manifest(HERE))
    else:
        print(reproduce(HERE))
        (HERE / "SHA256SUMS").write_text(manifest(HERE))


if __name__ == "__main__":
    main()
