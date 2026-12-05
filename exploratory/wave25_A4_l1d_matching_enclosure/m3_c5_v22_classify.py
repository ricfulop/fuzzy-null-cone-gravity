"""Task M3: Read-only replay of Track 24M C5 v2.2 classifier on certified Wave 25 A4a T6 boxes.

Consumes Track 24M's hardened c5_interface_v22.py strictly read-only (pinning its SHA-256)
to classify:
  G3a: Provenance-pinned certified Type II T6 conversion boxes across the full closed
       24E window ln E in [-10, -4.2587] at lambda = 1/800 with ZERO synthetic tolerance
       padding:
         (1) Exact N=8 conversion box (keyhole + exact M1 Delta_g^{N=8}),
         (2) Sensitivity box also enclosing the M1 24E pure-GR dressing + omitted g0^2
             discrepancy (demonstrating whether the dressing mismatch moves T6 out of
             24E's certified inner island),
       plus exact per-row corner margin diagnostics against 24E's inner radii r_i/lambda
       and outer supports N_i/lambda.
  G3b: Four adversarial negative controls:
         - NC1: bare unconverted keyhole_genus_one record -> UNDECIDED[UNVERIFIED]
         - NC2: reversed coefficient interval (lo > hi)   -> INVALID[PARSE]
         - NC3: shifted box outside certified outer wall  -> REJECT[REVIEWED-CONVERSION]
         - NC4: tampered conversion box missing image     -> UNDECIDED[UNVERIFIED]
"""
from __future__ import annotations

from fractions import Fraction as Q
import hashlib
import importlib.util
from itertools import product
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parent
TRACK24M_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
    "wave24-track24m-link1-nonmaximal-a3-born-dressing-pilot-2026-12-04"
)
M2_COMMIT_PIN = "454b93335c0bb9b30dfab549d7421c902e7af0e3"
CONTACTS = ("g0", "g2", "g3", "g4")


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _load_track24m_c5():
    """Load Track 24M's c5_interface_v22.py and row_model.py read-only."""
    c5_path = TRACK24M_DIR / "c5_interface_v22.py"
    rm_path = TRACK24M_DIR / "row_model.py"
    assert c5_path.is_file() and rm_path.is_file(), f"Track 24M files missing under {TRACK24M_DIR}"
    sys_added = False
    if str(TRACK24M_DIR) not in sys.path:
        sys.path.insert(0, str(TRACK24M_DIR))
        sys_added = True
    try:
        spec = importlib.util.spec_from_file_location("track24m_c5_v22", c5_path)
        assert spec is not None and spec.loader is not None
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod, sha256_file(c5_path), sha256_file(rm_path)
    finally:
        if sys_added and str(TRACK24M_DIR) in sys.path:
            sys.path.remove(str(TRACK24M_DIR))


def _make_base_record(c5_mod, coeffs: list[list[str]], scheme_name: str, prov: dict | None) -> dict:
    rec = {
        "lambda": ["1/800", "1/800"],
        "lnE": ["-10", "-42587/10000"],
        "light_content": dict(c5_mod.LIGHT),
        "normalization": dict(c5_mod.NORM),
        "cap_normalization": "x^-3",
        "slice": {"susy_slice": "maximal", "a3": "0", "f0": "0"},
        "scheme": {"name": scheme_name, "tolerance": ["0", "0", "0", "0"]},
        "coefficients": coeffs,
    }
    if prov is not None:
        rec["matching_provenance"] = prov
    return rec


def _corner_slack_diagnostics(clf, c5_mod, box_pairs: list[list[str]]) -> dict:
    """Compute exact per-row target intervals and inner/outer slack ratios across window corners."""
    rm = c5_mod.c
    lam = Q(1, 800)
    cut_lo, cut_hi = Q(-10), Q(-42587, 10000)
    boxes = [c5_mod.Box.of(p) for p in box_pairs]
    inner = [rr / lam for rr in clf.r]
    outer = [nn / lam for nn in clf.N]
    corners = {}
    max_inner_ratio = 0.0
    for L in (cut_lo, cut_hi):
        label = "lnE_minus10" if L == cut_lo else "lnE_minus4p2587"
        rows_out = {}
        for i, r in enumerate(rm.ROW_IDS):
            tot = rm.source(clf.model, r, rm.I(lam), rm.I(2 * L))
            for k, g in enumerate(boxes):
                tot = tot + rm.column(clf.model, r, k, rm.I(lam), rm.I(2 * L)) * rm.I(g.lo, g.hi)
            mag = tot.mag()
            ratio_in = float(mag / inner[i])
            ratio_out = float(mag / outer[i])
            max_inner_ratio = max(max_inner_ratio, ratio_in)
            rows_out[r] = {
                "target_lo": float(tot.lo),
                "target_hi": float(tot.hi),
                "target_mag": float(mag),
                "inner_radius_at_lam": float(inner[i]),
                "outer_support_at_lam": float(outer[i]),
                "mag_over_inner_radius": ratio_in,
                "mag_over_outer_support": ratio_out,
                "inside_inner": bool(mag <= inner[i]),
            }
        corners[label] = rows_out
    return {
        "lambda": "1/800",
        "max_mag_over_inner_radius": max_inner_ratio,
        "min_inner_headroom_factor": (1.0 / max_inner_ratio) if max_inner_ratio > 0 else None,
        "corners": corners,
    }


def run() -> dict:
    t0 = time.monotonic()
    c5_mod, c5_sha, rm_sha = _load_track24m_c5()

    m2_path = ROOT / "results" / "m2_modular_enclosure.json"
    m2_sha = sha256_file(m2_path)
    m2 = json.loads(m2_path.read_text(encoding="utf-8"))
    t6 = m2["t6_gap_coefficients"]

    kh_coeffs = [t6["keyhole_total_at_gap"][k] for k in CONTACTS]
    n8_shift = [t6["m1_n8_conversion_shift_window"][k] for k in CONTACTS]
    ft_n8 = [t6["finite_transfer_n8_box"][k] for k in CONTACTS]
    ft_sens = [t6["finite_transfer_n8_plus_24e_disc_sensitivity_box"][k] for k in CONTACTS]
    # Total shift for sensitivity box = ft_sens - kh_coeffs outward
    sens_shift = [
        [
            str(Q(ft_sens[i][0]) - Q(kh_coeffs[i][0])),
            str(Q(ft_sens[i][1]) - Q(kh_coeffs[i][1])),
        ]
        for i in range(4)
    ]

    prov_n8 = {
        "source": "wave25_A4a:t6_n8_exact_conversion",
        "local_path": "results/m2_modular_enclosure.json",
        "sha256": m2_sha,
        "binding": "sha256-only",
    }
    prov_sens = {
        "source": "wave25_A4a:t6_n8_plus_24e_disc_sensitivity",
        "local_path": "results/m2_modular_enclosure.json",
        "sha256": m2_sha,
        "binding": "sha256-only",
    }
    prov_shifted = {
        "source": "wave25_A4a:nc3_shifted_outside",
        "local_path": "results/m2_modular_enclosure.json",
        "sha256": m2_sha,
        "binding": "sha256-only",
    }
    prov_tampered = {
        "source": "wave25_A4a:nc4_tampered_conversion",
        "local_path": "results/m2_modular_enclosure.json",
        "sha256": m2_sha,
        "binding": "sha256-only",
    }

    # Build records
    rec_n8 = _make_base_record(c5_mod, kh_coeffs, "keyhole_genus_one", prov_n8)
    # Give sensitivity record a distinct scheme label so its payload_digest is distinct
    rec_sens = _make_base_record(c5_mod, kh_coeffs, "keyhole_genus_one_24e_disc_sensitivity", prov_sens)

    # Negative controls (G3b)
    # NC1: bare unconverted keyhole_genus_one with no reviewed admission
    rec_nc1_bare = _make_base_record(c5_mod, kh_coeffs, "keyhole_genus_one", None)
    # NC2: reversed interval (lo > hi)
    rev_coeffs = [[kh_coeffs[0][1], kh_coeffs[0][0]]] + kh_coeffs[1:]
    rec_nc2_rev = _make_base_record(c5_mod, rev_coeffs, "keyhole_genus_one", prov_n8)
    # NC3: shifted box far outside certified outer support (g0 shifted by +50000)
    shift_out_box = [["50000", "50001"], ["0", "0"], ["0", "0"], ["0", "0"]]
    rec_nc3_out = _make_base_record(c5_mod, shift_out_box, "keyhole_genus_one_shifted_outside", prov_shifted)
    # NC4: tampered conversion box that drops the M1 g3 shift (violates containment check!)
    rec_nc4_tamp = _make_base_record(c5_mod, kh_coeffs, "keyhole_genus_one_tampered_conv", prov_tampered)

    # Reviewed admissions map (pinned to M2 SHA-256 and exact outward-rounded M1/M2 boxes)
    admissions = {
        c5_mod.payload_digest(rec_n8): {
            "kind": "conversion",
            "target_scheme": c5_mod.NATIVE,
            "provenance": prov_n8,
            "conversion_shift": n8_shift,
            "finite_transfer_coefficients": ft_n8,
        },
        c5_mod.payload_digest(rec_sens): {
            "kind": "conversion",
            "target_scheme": c5_mod.NATIVE,
            "provenance": prov_sens,
            "conversion_shift": sens_shift,
            "finite_transfer_coefficients": ft_sens,
        },
        c5_mod.payload_digest(rec_nc3_out): {
            "kind": "conversion",
            "target_scheme": c5_mod.NATIVE,
            "provenance": prov_shifted,
            "conversion_shift": [["0", "0"], ["0", "0"], ["0", "0"], ["0", "0"]],
            "finite_transfer_coefficients": shift_out_box,
        },
        c5_mod.payload_digest(rec_nc4_tamp): {
            "kind": "conversion",
            "target_scheme": c5_mod.NATIVE,
            "provenance": prov_tampered,
            "conversion_shift": n8_shift,
            "finite_transfer_coefficients": kh_coeffs,  # intentionally omits n8_shift -> must fail containment!
        },
    }

    clf = c5_mod.Classifier(root=ROOT, admissions=admissions)

    res_n8 = clf.classify(rec_n8)
    res_sens = clf.classify(rec_sens)
    res_nc1 = clf.classify(rec_nc1_bare)
    res_nc2 = clf.classify(rec_nc2_rev)
    res_nc3 = clf.classify(rec_nc3_out)
    res_nc4 = clf.classify(rec_nc4_tamp)

    # Also test production empty-registry behavior (admissions={}): bare keyhole MUST return UNDECIDED
    clf_prod = c5_mod.Classifier(root=ROOT)
    res_n8_prod_empty = clf_prod.classify(rec_n8)

    slack_n8 = _corner_slack_diagnostics(clf, c5_mod, ft_n8)
    slack_sens = _corner_slack_diagnostics(clf, c5_mod, ft_sens)

    t6_classified_valid = (
        res_n8["class"] in ("PASS", "UNDECIDED", "REJECT")
        and res_n8["scope"] == "REVIEWED-CONVERSION"
        and res_n8["dependencies"]["artifact_bytes"]["verified"] is True
        and res_n8["dependencies"]["payload_authorization"]["verified"] is True
    )
    bare_keyhole_undecided = (
        res_nc1["class"] == "UNDECIDED"
        and res_nc1["scope"] == "UNVERIFIED"
        and res_n8_prod_empty["class"] == "UNDECIDED"
    )
    reversed_invalid = res_nc2["class"] == "INVALID"
    shifted_outside_nonpass = res_nc3["class"] in ("REJECT", "UNDECIDED")
    tampered_conv_rejected = (
        res_nc4["class"] == "UNDECIDED"
        and "does not contain" in res_nc4.get("reason", "")
    )

    elapsed = round(time.monotonic() - t0, 3)

    out = {
        "task": "M3_c5_v22_classification",
        "wall_seconds": elapsed,
        "provenance": {
            "track24m_c5_v22_sha256": c5_sha,
            "track24m_row_model_sha256": rm_sha,
            "m2_modular_enclosure_sha256": m2_sha,
            "m2_git_commit_pin": M2_COMMIT_PIN,
            "synthetic_tolerance_padding": ["0", "0", "0", "0"],
        },
        "classifications": {
            "t6_n8_exact_conversion": res_n8,
            "t6_n8_plus_24e_disc_sensitivity": res_sens,
            "t6_n8_against_empty_production_registry": res_n8_prod_empty,
        },
        "corner_slack_diagnostics": {
            "t6_n8_exact": slack_n8,
            "t6_n8_plus_24e_disc_sensitivity": slack_sens,
        },
        "negative_controls": {
            "NC1_bare_keyhole_unconverted": res_nc1,
            "NC2_reversed_interval": res_nc2,
            "NC3_shifted_outside_outer_support": res_nc3,
            "NC4_tampered_conversion_missing_shift": res_nc4,
        },
        "extra_checks": {
            "sensitivity_box_class": res_sens["qualified_class"],
            "tampered_conversion_blocked": tampered_conv_rejected,
        },
        "gate_booleans": {
            "t6_classified_valid": t6_classified_valid,
            "t6_class": res_n8["class"],
            "bare_keyhole_undecided": bare_keyhole_undecided,
            "reversed_invalid": reversed_invalid,
            "shifted_outside_nonpass": shifted_outside_nonpass,
        },
    }
    res_dir = ROOT / "results"
    res_dir.mkdir(parents=True, exist_ok=True)
    (res_dir / "m3_c5_v22_classify.json").write_text(
        json.dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
    )
    return out


if __name__ == "__main__":
    r = run()
    print("M3 gate booleans:", r["gate_booleans"])
    print("T6 exact N=8:", r["classifications"]["t6_n8_exact_conversion"]["qualified_class"])
    print("T6 + 24E disc sensitivity:", r["classifications"]["t6_n8_plus_24e_disc_sensitivity"]["qualified_class"])
    print("Max |target|/r_inner (N=8 exact):", f"{r['corner_slack_diagnostics']['t6_n8_exact']['max_mag_over_inner_radius']:.6e}")
    print("Max |target|/r_inner (+24E disc):", f"{r['corner_slack_diagnostics']['t6_n8_plus_24e_disc_sensitivity']['max_mag_over_inner_radius']:.6e}")
    for k, v in r["negative_controls"].items():
        print(f"  {k}: {v['qualified_class']} ({v.get('reason')})")
    print("Wall seconds:", r["wall_seconds"])
