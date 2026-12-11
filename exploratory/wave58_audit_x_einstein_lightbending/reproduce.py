"""Build and verify the independent audit without network access."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

import born
import dispersion
import ews
import formal
import kernel
from verdict import DESIGN, check_imports, classify, need


ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
LANE = "exploratory/wave58_audit_x_einstein_lightbending"
MIRROR = "artifacts/wave58-audit-x-einstein-lightbending-2026-12-10"
TARGET = REPO / "exploratory/wave58_einstein_lightbending_1loop_dispersion"
RESULTS = ROOT / "results"
FROZEN = ("design_gate.json", "verdict.py", "tests/test_gate.py")
FREEZE = "3912df5822f5c91bd4fbf9b09987c7adcd9df1d7"
FROZEN_SHA256 = {
    "design_gate.json": "03d2d52c7d3139780383bac732665324eff5a1423e4dd2fd72173b0ae4914250",
    "verdict.py": "cc65acdf5089720d953e4d1b51d01d42158a43f2aa75439518fb0c5bcf34c616",
    "tests/test_gate.py": "0e5140af443fa1f1687e306820b92d975a4935ceb770248d3c13280f6afd4792",
}


def git(*args):
    return subprocess.check_output(["git", *args], cwd=REPO)


def canonical(x):
    return (json.dumps(x, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()


def read(path):
    return json.loads(path.read_bytes())


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def check_hygiene(folder):
    # Host path markers and reserved program token are stored as byte values.
    banned = [bytes(row) for row in ((111,114,120), (47,85,115,101,114,115,47),
                                     (47,104,111,109,101,47), (47,116,109,112,47),
                                     (47,112,114,105,118,97,116,101,47),
                                     (47,86,111,108,117,109,101,115,47))]
    ipv4 = re.compile(rb"(?<![.\d])(?:\d{1,3}\.){3}\d{1,3}(?![.\d])")
    ipv6 = re.compile(rb"(?<![A-Za-z0-9:])(?:[A-Fa-f0-9]{1,4}:){2,7}[A-Fa-f0-9]{1,4}(?![A-Za-z0-9:])|"
                      rb"(?<![A-Za-z0-9:])(?:[A-Fa-f0-9]{1,4}:)*\x3a\x3a(?:[A-Fa-f0-9]{1,4}:)*"
                      rb"(?:[A-Fa-f0-9]{1,4})(?![A-Za-z0-9:])")
    dash = [chr(i).encode() for i in (8211, 8212)]
    for path in folder.rglob("*"):
        need(not path.is_symlink() and path.name != "__pycache__" and path.suffix != ".pyc",
             "cache or symlink " + path.name)
        if path.is_dir():
            continue
        raw = path.read_bytes()
        # Check reserved token literally on disk, and other markers on textual material.
        need(banned[0] not in raw and banned[0].upper() not in raw, "reserved token " + path.name)
        if path.suffix == ".png":
            continue
        if path.suffix == ".pdf":
            raw = subprocess.check_output(["pdftotext", str(path), "-"])
        need(not any(s.lower() in raw.lower() for s in banned + dash), "forbidden text in " + path.name)
        for candidate in ipv4.findall(raw):
            need(any(int(octet) > 255 for octet in candidate.split(b".")), "IPv4 in " + path.name)
        need(ipv6.search(raw) is None, "IPv6 in " + path.name)


def custody():
    reachable = set(git("rev-list", "HEAD").decode().splitlines())
    baseline = DESIGN["baseline"]
    need(git("rev-parse", "--is-shallow-repository").strip() == b"false", "shallow Git")
    need(baseline in reachable, "baseline ancestry")
    for forbidden in DESIGN["forbidden"]:
        exists = subprocess.run(["git", "cat-file", "-e", forbidden + "^{commit}"], cwd=REPO,
                                capture_output=True).returncode == 0
        need(forbidden not in reachable, "forbidden ancestry")
        if exists:
            need(not subprocess.run(["git", "merge-base", "--is-ancestor", forbidden, "HEAD"],
                                    cwd=REPO).returncode == 0, "forbidden reachability")
    def changed(revision):
        return set(git("diff-tree", "--no-commit-id", "--name-only", "-r", revision).decode().splitlines())
    commits = git("rev-list", "--full-history", f"{baseline}..HEAD", "--", LANE, MIRROR).decode().splitlines()
    task0_reachable = FREEZE in reachable
    if task0_reachable:
        need(git("rev-parse", FREEZE + "^").decode().strip() == baseline, "wrong freeze parent")
        need(changed(FREEZE) == {f"{p}/{f}" for p in (LANE, MIRROR) for f in FROZEN}, "freeze paths")
        need(len(commits) == 2 and commits[1] == FREEZE, "audit commit sequence")
        need(all(p.startswith((LANE + "/", MIRROR + "/")) for p in changed(commits[0])), "commit scope")
    else:
        need(len(commits) >= 1, "missing audit commit")
        for rev in commits:
            need(all(p.startswith((LANE + "/", MIRROR + "/")) for p in changed(rev)), "commit scope")
    for folder in (LANE, MIRROR):
        for rel in FROZEN:
            owned = f"{folder}/{rel}"
            head_bytes = git("show", f"HEAD:{owned}")
            disk_bytes = (REPO / owned).read_bytes()
            need(head_bytes == disk_bytes, "frozen drift")
            need(digest(head_bytes) == FROZEN_SHA256[rel], "frozen digest mismatch")
            if task0_reachable:
                need(git("show", f"{FREEZE}:{owned}") == head_bytes, "freeze blob mismatch")
        check_hygiene(REPO / folder)
    subprocess.run(["diff", "-rq", str(REPO / LANE), str(REPO / MIRROR)], check=True)
    need(not git("status", "--porcelain", "--untracked-files=all", "--", LANE, MIRROR), "dirty owned paths")
    print(f"Custody pass. {len([p for p in ROOT.rglob('*') if p.is_file()])} files per copy "
          f"(task0_reachable={task0_reachable}, scoped_commits={len(commits)}).", flush=True)


def verification_artifacts():
    stamps = {"kernel": kernel.check(), "born": born.check(), "dispersion": dispersion.check(),
              "ews": ews.scan(), "formal": formal.verify()}
    return {f"{name}.json": value for name, value in stamps.items()}


def evidence(artifacts):
    target, pins = (read(RESULTS / f"{key}.json") for key in ("target", "pins"))
    summary = read(TARGET / "results/pillar_l2.json")["summary"]
    frozen_target = read(TARGET / "design_gate.json")
    target_ledger = read(TARGET / "results/evidence.json")["l3_boundary_ledger"]
    scope = read(RESULTS / "cut_scope.json")
    target_formal = read(RESULTS / "target_formal.json")
    need(all(target_formal[k] == v for k, v in target["target_lean"].items()) and
         target_formal["sha256"] == digest((TARGET / "lean/Wave58EinsteinLightBending.lean").read_bytes()),
         "target Lean receipts disagree")
    ds, sc, le = (artifacts[f"{key}.json"] for key in ("dispersion", "ews", "formal"))
    metrics = {}
    names = DESIGN["ranges"]
    for section in ("kernel.json", "born.json", "dispersion.json", "ews.json"):
        metrics.update({k:v for k,v in artifacts[section].items() if k in names})
    for local, source in (("ews_target_projected_min", "ews_projected_elastic_min_delay"),
                          ("ews_target_two_sided_min", "ews_two_sided_artifact_min_eig")):
        metrics[local] = summary[source]
    need(set(names) == metrics.keys(), "measurements missing")
    need(pins["method"] == "HTTPS GET" and pins["vbm_writes"] == 0, "pin custody")
    verified = [r for r in pins["records"] if r["verified"] and r["target"]]
    tamper = target["tamper"]
    regs = all(target_ledger[f"{key}_{r}"] == frozen_target[lookup][r]
               for key, lookup in (("mass_dim", "required_r_mass_dims"), ("slope", "required_r_slopes"))
               for r in ("R1", "R2", "R3", "R4"))
    payload_digest = {
        k: digest(canonical(v)) for k, v in artifacts.items()
    } | {f"{key}.json": digest((RESULTS / f"{key}.json").read_bytes()) for key in ("target", "pins", "cut_scope", "target_formal")}
    data = {
        "schema_version": 1, "baseline": DESIGN["baseline"], "metrics": metrics,
        "counts": {
            "tests": target["pytest"], "files": target["files_per_copy"],
            "lean": target["target_lean"]["theorems"], "target_mutations": target["target_lean"]["mutations"],
            "target_pins": len(verified), "target_declarations": sum(r["declaration_count"] for r in verified),
            "new_lean": le["theorems"], "new_mutations": le["mutations"],
            "ews_cases": len(sc["rows"]), "tamper_cases": len(tamper),
        },
        "flags": {
            "target_replay": target["clone_replays"] == 1 and target["cleaned"],
            "target_mirror": target["mirror"],
            "scope_flags_accurate": summary["c2_uniquely_fixed"] is False
                                    and summary["massless_2grav_nonfactorized_closed"] is False,
            "regulators_distinct": regs and target_ledger["r1_r4_non_conflation_preserved"],
            "massless_feeds_dispersion": scope["heavy_im_in_massless_cut_region"] != 0
                                         or not scope["heavy_evaluator_ran_with_factorized_box_disabled"],
            "target_proof_semantic_gap": any(r["case"] == "lean_conclusion_assumed" and r["accepted"]
                                             for r in tamper),
        },
        "stress": sc["stress"], "budget": DESIGN["budget"],
        "tamper": [{k: r[k] for k in ("case", "accepted")} for r in tamper],
        "evidence_sha256": digest(canonical(payload_digest)),
    }
    need(ds["wedge"]["continued_n1"] > ds["wedge"]["target"], "continuation control")
    return data


def counterfactuals(original):
    out = {}
    table = (
        ("F0", "Measured audit baseline", "AMENDED"),
        ("F1", "Full clean replay with complete spectral feeding and no bypasses", "CONFIRMED"),
        ("F2", "Fixed forward residue above tolerance", "REFUTED"),
        ("F3", "Boolean substitution for theorem count", "REFUTED"),
        ("F4", "Sign reversal of positive-generator shift", "REFUTED"),
        ("F5", "One-sided negative mode with otherwise clean evidence", "AMENDED"),
    )
    for case, label, expected in table:
        doc = json.loads(canonical(original))
        if case in ("F1", "F5"):
            doc["flags"]["massless_feeds_dispersion"] = True
            doc["flags"]["target_proof_semantic_gap"] = False
            doc["stress"]["bare_projected"] = 0
            doc["stress"]["one_sided"] = 0 if case == "F1" else -.01
            for row in doc["tamper"]:
                row["accepted"] = False
        elif case == "F2":
            doc["metrics"]["forward_error"] = 1e-3
        elif case == "F3":
            doc["counts"]["new_lean"] = True
        elif case == "F4":
            doc["stress"]["positive_generator_shift"] = -1
        result = classify(canonical(doc))
        need(result["verdict"] == expected, f"unexpected {case}: {result}")
        out[case] = {"description": label, "expected": expected, **result}
    return out


def figure_checks():
    for stem in ("heavy_dispersion", "ews_multichannel"):
        folder = ROOT / "figures"
        pdf, svg, png = (folder / f"{stem}.{ext}" for ext in ("pdf", "svg", "png"))
        rows = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
        need(bool(rows) and all("Arial" in r and " yes " in r for r in rows), "non-Arial PDF")
        img_rows = subprocess.check_output(["pdfimages", "-list", str(pdf)], text=True).splitlines()[2:]
        need(not img_rows, "PDF raster")
        svg_source = svg.read_text()
        need("<image" not in svg_source and "Arial" in svg_source, "SVG vector text")
        raw = png.read_bytes()
        pos = raw.index(b"pHYs") + 4
        need(round(int.from_bytes(raw[pos:pos+4], "big") * .0254) == 300, "PNG DPI")


def equal(a, b):
    if type(a) is dict and type(b) is dict:
        return a.keys() == b.keys() and all(equal(a[k], b[k]) for k in a)
    if type(a) is list and type(b) is list:
        return len(a) == len(b) and all(equal(x, y) for x, y in zip(a, b))
    if type(a) is float and type(b) is float:
        return math.isclose(a, b, rel_tol=2e-8, abs_tol=1e-14)
    return type(a) is type(b) and a == b


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    args = parser.parse_args()
    check_imports()
    if args.check:
        custody()
    live = verification_artifacts()
    saved = {}
    for name, payload in live.items():
        path = RESULTS / name
        if args.write:
            path.write_bytes(canonical(payload))
        saved[name] = read(path)
        need(equal(payload, saved[name]), name + " replay drift")
    derived = evidence(saved)
    path = RESULTS / "evidence.json"
    if args.write:
        path.write_bytes(canonical(derived))
    need(path.read_bytes() == canonical(derived), "disk evidence drift")
    outcome = classify(path.read_bytes())
    for name, payload in (("verdict.json", outcome), ("counterfactuals.json", counterfactuals(derived))):
        path = RESULTS / name
        if args.write:
            path.write_bytes(canonical(payload))
        need(path.read_bytes() == canonical(payload), name + " drift")
    if args.check:
        figure_checks()
    print(json.dumps(outcome, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
