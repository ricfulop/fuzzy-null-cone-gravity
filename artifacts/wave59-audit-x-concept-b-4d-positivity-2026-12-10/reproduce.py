"""Offline replay, squash-safe custody, hygiene, and verdict verification for Wave 59 Track 3A."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys

for _var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
             "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_var] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import probe_formal
import probe_loop
import probe_positivity
import verdict

REPO = ROOT.parents[1]
RESULTS = ROOT / "results"
LANE = "exploratory/wave59_audit_x_concept_b_4d_positivity"
MIRROR = "artifacts/wave59-audit-x-concept-b-4d-positivity-2026-12-10"
BASELINE = "d0d3c7865657a8f517787b8b214d5a475ef354f7"
FREEZE = "c14560a20534fe4af76ee8ffd7798a07bf403a9f"
FROZEN_SHA256 = {
    "design_gate.json": "66b06dedf02bbc2a2b2d68287bbd6fb2a5bc7a20da352e48f7b679a264a8063d",
    "verdict.py": "ddc476731843d0afdf5da84fdcf08706f2115b176f57cd26c4881257313bb51c",
    "tests/test_gate.py": "969b1c2622f23da0ac1b5f42303824c2f3f4708cfdb3f2092ac7c67fb1b8774c",
}
FIGURES = (
    "01_all_b_tail_and_eikonal_pole",
    "02_c2_arc_bounds_and_tamper_audit",
)


def _need(cond, msg):
    if not cond:
        raise ValueError(msg)


def _git(*args):
    return subprocess.check_output(["git", *args], cwd=REPO)


def _canonical(obj):
    return (json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()


def _sha256(raw):
    return hashlib.sha256(raw).hexdigest()


def _no_dup_pairs(pairs):
    out = {}
    for k, v in pairs:
        if k in out:
            raise ValueError("duplicate JSON key: " + k)
        out[k] = v
    return out


def _no_nonfinite(tok):
    raise ValueError("nonfinite JSON constant: " + tok)


def _strict_read(path):
    return json.loads(
        Path(path).read_bytes(),
        object_pairs_hook=_no_dup_pairs,
        parse_constant=_no_nonfinite,
    )


def _equal(a, b):
    if type(a) is dict and type(b) is dict:
        return a.keys() == b.keys() and all(_equal(a[k], b[k]) for k in a)
    if type(a) is list and type(b) is list:
        return len(a) == len(b) and all(_equal(x, y) for x, y in zip(a, b))
    if type(a) is float and type(b) is float:
        return math.isclose(a, b, rel_tol=2e-8, abs_tol=1e-12)
    return type(a) is type(b) and a == b


def check_hygiene(folder):
    """Enforce zero pycache, symlinks, private paths, IPs, em/en dashes, or reserved token."""
    banned = [
        bytes(seq)
        for seq in (
            (111, 114, 120),
            (47, 85, 115, 101, 114, 115, 47),
            (47, 104, 111, 109, 101, 47),
            (47, 116, 109, 112, 47),
            (47, 112, 114, 105, 118, 97, 116, 101, 47),
            (47, 86, 111, 108, 117, 109, 101, 115, 47),
        )
    ]
    dashes = [chr(cp).encode() for cp in (8211, 8212)]
    ipv4 = re.compile(rb"(?<![.\d])(?:\d{1,3}\.){3}\d{1,3}(?![.\d])")
    ipv6 = re.compile(
        rb"(?<![A-Za-z0-9:])(?:[A-Fa-f0-9]{1,4}:){2,7}[A-Fa-f0-9]{1,4}(?![A-Za-z0-9:])|"
        rb"(?<![A-Za-z0-9:])(?:[A-Fa-f0-9]{1,4}:)*\x3a\x3a(?:[A-Fa-f0-9]{1,4}:)*"
        rb"(?:[A-Fa-f0-9]{1,4})(?![A-Za-z0-9:])"
    )
    for path in sorted(Path(folder).rglob("*")):
        _need(not path.is_symlink(), "symlink found: " + str(path.name))
        _need(path.name != "__pycache__" and path.suffix != ".pyc", "bytecode found: " + str(path.name))
        if path.is_dir():
            continue
        raw = path.read_bytes()
        if path.suffix == ".png":
            continue
        if path.suffix == ".pdf":
            raw = subprocess.check_output(["pdftotext", str(path), "-"])
        low = raw.lower()
        for tok in banned + dashes:
            _need(tok.lower() not in low, f"hygiene violation in {path.name}")
        for hit in ipv4.findall(raw):
            _need(any(int(oct_) > 255 for oct_ in hit.split(b".")), f"IPv4 in {path.name}")
        _need(ipv6.search(raw) is None, f"IPv6 in {path.name}")


def figure_checks(folder=None):
    fig_dir = Path(folder) if folder else (ROOT / "figures")
    for stem in FIGURES:
        pdf = fig_dir / f"{stem}.pdf"
        svg = fig_dir / f"{stem}.svg"
        png = fig_dir / f"{stem}.png"
        _need(pdf.is_file() and svg.is_file() and png.is_file(), f"missing figure triplet: {stem}")
        fonts = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
        _need(bool(fonts) and all("Arial" in row and " yes " in row for row in fonts), f"non-Arial PDF: {stem}")
        imgs = subprocess.check_output(["pdfimages", "-list", str(pdf)], text=True).splitlines()[2:]
        _need(not imgs, f"raster image in PDF: {stem}")
        svg_txt = svg.read_text()
        _need("<image" not in svg_txt and "Arial" in svg_txt, f"SVG vector/font failure: {stem}")
        raw_png = png.read_bytes()
        pos = raw_png.index(b"pHYs") + 4
        px_per_m = int.from_bytes(raw_png[pos:pos + 4], "big")
        _need(round(px_per_m * 0.0254) == 300, f"PNG not 300 dpi: {stem}")


def custody():
    """Squash-merge-safe custody checker working both pre-squash and post-squash."""
    gate = _strict_read(ROOT / "design_gate.json")
    _need(_git("rev-parse", "--is-shallow-repository").strip() == b"false", "shallow git repository")

    def obj_exists(sha):
        return subprocess.run(
            ["git", "cat-file", "-e", sha + "^{commit}"],
            cwd=REPO,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        ).returncode == 0

    reachable = set(_git("rev-list", "HEAD").decode().splitlines())
    _need(obj_exists(BASELINE) and BASELINE in reachable, "pinned baseline not reachable")
    for forb in gate["forbidden_ancestors"]:
        if obj_exists(forb):
            _need(forb not in reachable, "forbidden ancestor reachable: " + forb)

    def touched_paths(rev):
        raw = _git("diff-tree", "--root", "-r", "-m", "--no-commit-id",
                   "--name-only", "--no-renames", "-z", rev).decode()
        return set(filter(None, raw.split("\x00")))

    commits = _git("rev-list", "--full-history", f"{BASELINE}..HEAD", "--", LANE, MIRROR).decode().splitlines()
    task0_reachable = FREEZE in reachable
    expected_frozen = {f"{root}/{rel}" for root in (LANE, MIRROR) for rel in FROZEN_SHA256}

    if task0_reachable:
        _need(_git("rev-parse", f"{FREEZE}^").decode().strip() == BASELINE, "wrong Task-0 freeze parent")
        _need(touched_paths(FREEZE) == expected_frozen, "Task-0 freeze touched unexpected paths")
        _need(len(commits) == 2 and commits[1] == FREEZE, "expected exact 2-commit sequence atop baseline")
        _need(all(p.startswith((LANE + "/", MIRROR + "/")) for p in touched_paths(commits[0])),
              "Commit 2 touched out-of-scope path")
    else:
        _need(len(commits) >= 1, "missing audit commit after baseline")
        for rev in commits:
            _need(all(p.startswith((LANE + "/", MIRROR + "/")) for p in touched_paths(rev)),
                  f"scoped commit touched out-of-scope path: {rev}")

    for folder in (LANE, MIRROR):
        for rel, expected_digest in FROZEN_SHA256.items():
            owned = f"{folder}/{rel}"
            head_bytes = _git("show", f"HEAD:{owned}")
            disk_bytes = (REPO / owned).read_bytes()
            _need(head_bytes == disk_bytes, "frozen file drifted from HEAD: " + owned)
            _need(_sha256(head_bytes) == expected_digest, "frozen SHA-256 mismatch: " + owned)
            if task0_reachable:
                _need(_git("show", f"{FREEZE}:{owned}") == head_bytes, "frozen file drifted from Task-0: " + owned)
        check_hygiene(REPO / folder)

    subprocess.run(["diff", "-rq", str(REPO / LANE), str(REPO / MIRROR)], check=True)
    _need(not _git("status", "--porcelain", "--untracked-files=all", "--", LANE, MIRROR),
          "dirty or untracked files in owned paths")
    file_count = len([p for p in (REPO / LANE).rglob("*") if p.is_file()])
    print(
        f"Custody pass: {file_count}+{file_count} files "
        f"(task0_reachable={task0_reachable}, scoped_commits={len(commits)}).",
        flush=True,
    )
    return task0_reachable, len(commits)


def assemble_evidence(probe1, probe2, probe3, formal_doc, pins_doc):
    """Build canonical results/evidence.json payload strictly from verified probe receipts."""
    probe_formal.validate_saved_pins(pins_doc)
    p2_vs = probe2["virasoro_shapiro"]
    p2_j2 = probe2["j_le_2_ceiling"]
    p2_tail = probe2["positivity_and_tail"]
    p2_eik = probe2["black_disc_and_eikonal"]
    p3_cut = probe3["massless_1loop_cut"]
    p3_fr = probe3["friedrichs_continuation"]
    p3_c2 = probe3["c2_higher_moment_and_arc_bounds"]

    fr_cont = {str(r["s"]): r["continued_im"] for r in p3_fr["continuation"]}
    fr_arc = {r["cutoff_S"]: r["smeared_arc"] for r in p3_fr["heavy_arc_rows"]}

    receipt_hashes = {
        "probe1_target.json": _sha256(_canonical(probe1)),
        "probe2_positivity.json": _sha256(_canonical(probe2)),
        "probe3_loop.json": _sha256(_canonical(probe3)),
        "probe4_formal.json": _sha256(_canonical(formal_doc)),
        "probe4_pins.json": _sha256(_canonical(pins_doc)),
    }

    tamper_list = [
        {"case": row["case"], "stage": row["stage"], "accepted": bool(row["accepted"])}
        for row in probe1["tamper"]["cases"]
    ]

    return {
        "schema_version": 1,
        "track": "W59-XCONCEPT-B-4D-POSITIVITY",
        "baseline": BASELINE,
        "target_verdict": "CONCEPT_B_PARTIALLY_CONSTRAINED",
        "regulators": ["R1", "R2", "R3", "R4"],
        "budget": {
            "paid_usd": 0,
            "spark": 0,
            "cloud_gpu": 0,
            "paid_api": 0,
            "vbm_writes": pins_doc["vbm_writes"],
        },
        "counts": {
            "target_pytest_passed": probe1["replay"]["pytest_passed"],
            "target_files_per_copy": probe1["scope"]["target_files_per_copy"],
            "target_lean_theorems": formal_doc["target_lean"]["theorems"],
            "target_lean_mutations_killed": formal_doc["target_lean"]["mutations_killed"],
            "target_pins_verified": pins_doc["verified"],
            "target_pin_declarations": pins_doc["total_declarations"],
            "black_disc_controls": p2_eik["black_disc_controls"],
            "tamper_cases": probe1["tamper"]["total"],
            "tamper_rejected": probe1["tamper"]["rejected"],
            "tamper_accepted": probe1["tamper"]["accepted"],
            "audit_lean_theorems": formal_doc["audit_lean"]["theorems"],
            "audit_lean_mutations_killed": formal_doc["audit_lean"]["mutations_killed"],
            "audit_lean_axioms": formal_doc["audit_lean"]["axioms"],
            "audit_lean_warnings": formal_doc["audit_lean"]["warnings"],
            "figures_rendered": len(FIGURES),
        },
        "metrics": {
            "vs_g4": p2_vs["vs_g4"],
            "vs_g5_over_g4": p2_vs["vs_g5_over_g4"],
            "negative_r4_slack": p2_vs["negative_r4_slack"],
            "j_le_2_ratio_upper": p2_j2["j_le_2_ratio_upper"],
            "required_pole_ratio": p2_j2["required_pole_ratio"],
            "black_disc_pole_min_pct": p2_eik["black_disc_pole_min_pct"],
            "black_disc_pole_max_pct": p2_eik["black_disc_pole_max_pct"],
            "finite_grid_g4_lower": p2_tail["finite_lp"]["lower"]["g4"],
            "finite_grid_g4_upper": p2_tail["finite_lp"]["upper"]["g4"],
            "mp_kernel_max_error": p2_tail["mp_kernel_max_error"],
            "cut_log_coeff": p3_cut["log_coefficient"],
            "cut_nonuniversal_u": p3_cut["u_nonuniversal_cut"],
            "cut_max_rel_error": p3_cut["cut_max_rel_error"],
            "cut_j0_optical_rel_error": p3_cut["cut_j0_optical_rel_error"],
            "friedrichs_w1": fr_cont["1.1"],
            "friedrichs_w2": fr_cont["1.25"],
            "friedrichs_w3": fr_cont["1.4"],
            "heavy_arc_2500": fr_arc[2500],
            "heavy_arc_6000": fr_arc[6000],
        },
        "flags": {
            "target_replay_pass": bool(probe1["replay"]["pass"]),
            "target_mirror_parity": bool(probe1["scope"]["target_mirror_parity"]),
            "target_scope_flags_accurate": bool(probe1["scope"]["target_scope_flags_accurate"]),
            "regulators_distinct": bool(probe1["scope"]["regulators_distinct"]),
            "all_b_f0_obstruction_holds": bool(p2_tail["all_b_f0_obstruction_holds"]),
            "disc_alone_fails_pole": bool(p2_eik["disc_alone_fails_pole"]),
            "cut_shift_invariance_holds": bool(p3_c2["cut_shift_invariance_holds"]),
            "target_proof_semantic_gap": bool(probe1["tamper"]["target_proof_semantic_gap"]),
            "upper_dual_ir_basis_qualification": bool(
                p2_tail["ir_regulated_positive_hankel"]["all_feasible_and_positive_tail"]
            ),
            "eikonal_disc_crossing_qualification": bool(
                p2_eik["best_eikonal_plus_disc_I0_pct"] > 95.0
                and p2_eik["pure_h0_disc_eikonal_x4_positive"]
                and p2_eik["crossing_null_h4_broad_witness"]["strictly_unitary_broad_solution_exists"]
            ),
            "c2_dispersion_arc_qualification": bool(p3_c2["c2_dispersion_arc_qualification"]),
        },
        "adversarial": {
            "ir_regulated_upper_g4_ratio_max_min": p2_tail["ir_regulated_positive_hankel"]["g4_upper_ratio_max_min"],
            "eikonal_plus_disc_pole_recovery_pct": p2_eik["best_eikonal_plus_disc_I0_pct"],
            "pure_h0_disc_eikonal_x4_positive": bool(p2_eik["pure_h0_disc_eikonal_x4_positive"]),
            "higher_moment_c2_sensitivity": p3_c2["higher_moment_c2_sensitivity"],
            "subquadratic_arc_c2_halfwidth": p3_c2["subquadratic_arc_c2_halfwidth"],
        },
        "tamper": tamper_list,
        "evidence_sha256": _sha256(_canonical(receipt_hashes)),
    }


def build_counterfactuals(ev_doc):
    """Run named counterfactuals F0..F6 exercising CONFIRMED, AMENDED, and REFUTED."""
    out = {}
    specs = (
        ("F0_measured_audit_baseline", "Measured audit evidence unchanged", "AMENDED"),
        ("F1_hardened_verifier_and_closed_scope", "Zero tamper bypasses and zero scope qualifications", "CONFIRMED"),
        ("F2_single_verifier_bypass_only", "Closed scope with one live verdict bypass", "AMENDED"),
        ("F3_physics_qualification_only", "Zero tamper bypasses with disc+eikonal qualification", "AMENDED"),
        ("F4_core_numerical_drift_vs_g4", "Virasoro-Shapiro g4 perturbed outside tolerance", "REFUTED"),
        ("F5_fresh_clone_replay_failure", "Target fresh-clone replay failed", "REFUTED"),
        ("F6_malformed_evidence_bool_count", "Boolean substituted for audit Lean theorem count", "REFUTED"),
    )
    for name, desc, expected in specs:
        doc = json.loads(_canonical(ev_doc))
        if name in ("F1_hardened_verifier_and_closed_scope", "F2_single_verifier_bypass_only",
                    "F3_physics_qualification_only"):
            for k in verdict.QUALIFICATION_FLAGS:
                doc["flags"][k] = False
            for row in doc["tamper"]:
                row["accepted"] = False
            doc["counts"]["tamper_accepted"] = 0
            doc["counts"]["tamper_rejected"] = doc["counts"]["tamper_cases"]
            if name == "F2_single_verifier_bypass_only":
                doc["tamper"][0]["accepted"] = True
                doc["counts"]["tamper_accepted"] = 1
                doc["counts"]["tamper_rejected"] = doc["counts"]["tamper_cases"] - 1
            elif name == "F3_physics_qualification_only":
                doc["flags"]["eikonal_disc_crossing_qualification"] = True
        elif name == "F4_core_numerical_drift_vs_g4":
            doc["metrics"]["vs_g4"] = 2.0
        elif name == "F5_fresh_clone_replay_failure":
            doc["flags"]["target_replay_pass"] = False
        elif name == "F6_malformed_evidence_bool_count":
            doc["counts"]["audit_lean_theorems"] = True

        res = verdict.classify(doc)
        _need(res["verdict"] == expected, f"Counterfactual {name} gave {res}, expected {expected}")
        out[name] = {
            "description": desc,
            "expected": expected,
            "verdict": res["verdict"],
            "reason": res["reason"],
            "details_count": len(res["details"]),
        }
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    args = parser.parse_args()

    RESULTS.mkdir(parents=True, exist_ok=True)
    if args.check:
        custody()

    probe1 = _strict_read(RESULTS / "probe1_target.json")
    pins_doc = _strict_read(RESULTS / "probe4_pins.json")
    probe_formal.validate_saved_pins(pins_doc)

    live_map = {
        "probe2_positivity.json": probe_positivity.run_probe2(),
        "probe3_loop.json": probe_loop.run_probe3(),
        "probe4_formal.json": probe_formal.run_formal_offline(),
    }
    saved_map = {}
    for fname, live_val in live_map.items():
        path = RESULTS / fname
        if args.write:
            path.write_bytes(_canonical(live_val))
        saved_val = _strict_read(path)
        _need(_equal(live_val, saved_val), f"Offline replay drift in {fname}")
        saved_map[fname] = saved_val

    ev_doc = assemble_evidence(
        probe1,
        saved_map["probe2_positivity.json"],
        saved_map["probe3_loop.json"],
        saved_map["probe4_formal.json"],
        pins_doc,
    )
    ev_path = RESULTS / "evidence.json"
    if args.write:
        ev_path.write_bytes(_canonical(ev_doc))
    _need(ev_path.read_bytes() == _canonical(ev_doc), "Disk evidence.json drift")

    decision = verdict.classify(_strict_read(ev_path))
    cf_doc = build_counterfactuals(ev_doc)
    for fname, payload in (("verdict.json", decision), ("counterfactuals.json", cf_doc)):
        path = RESULTS / fname
        if args.write:
            path.write_bytes(_canonical(payload))
        _need(path.read_bytes() == _canonical(payload), f"Disk {fname} drift")

    if args.check:
        figure_checks()

    print(
        json.dumps(
            {
                "verdict": decision["verdict"],
                "reason": decision["reason"],
                "qualifications": len(decision["details"]),
                "target_lean": f"{ev_doc['counts']['target_lean_theorems']}/{ev_doc['counts']['target_lean_mutations_killed']}",
                "audit_lean": f"{ev_doc['counts']['audit_lean_theorems']}/{ev_doc['counts']['audit_lean_mutations_killed']}",
                "pins": f"{ev_doc['counts']['target_pins_verified']}/5 ({ev_doc['counts']['target_pin_declarations']} decls)",
            },
            sort_keys=True,
        ),
        flush=True,
    )


if __name__ == "__main__":
    main()
