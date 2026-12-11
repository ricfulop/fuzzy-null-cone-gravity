"""Path-scoped, sibling-merge-safe offline verifier for Wave 57 Track 1A independent audit."""

import argparse
import ast
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import re
import struct
import subprocess

for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"

from verdict import DESIGN, ROOT, classify, load_strict_json, read_verdict

REPO = ROOT.parents[1]
BASE = DESIGN["custody"]["base_commit"]
LANE = DESIGN["custody"]["lane"]
MIRROR = DESIGN["custody"]["mirror"]
TASK0 = "efb4bb9a86c4a43be69e724ca9d77d7d8e4b0878"
FROZEN = {
    "design_gate.json": "a3d11188f651538bae51605b66f1501dcd4039ca4ac32f36f12d067f6bc32a35",
    "verdict.py": "424941c898460d73ec3008adc18331ab1b39e70ab1b94d012843de0c8e5f0e50",
    "tests/test_gate.py": "b351226f9d044d3625e2f02b4c7c5bd39d45e9441254db9121f59dbad0e4b94d",
}
BANNED_LOWER = (
    bytes((111, 114, 120)),
    b"/" + b"users/",
    b"/" + b"home/",
    b"/" + b"private/var/",
    b"/" + b"private/tmp/",
)
INDEPENDENT_MODULES = (
    "probe1_tamper.py",
    "probe2_s1_s2.py",
    "probe3_s3_cosmology.py",
    "probe4_lean_pins.py",
    "probe5_counterfactuals.py",
    "make_figures.py",
)


def ensure(cond, msg):
    if not cond:
        raise AssertionError(msg)


def git(*args):
    return subprocess.check_output(["git", *args], cwd=REPO)


def commit_exists(sha):
    return (
        subprocess.run(
            ["git", "cat-file", "-e", sha + "^{commit}"],
            cwd=REPO,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        ).returncode
        == 0
    )


def digest(raw):
    return sha256(raw).hexdigest()


def tree_blobs(rev, folder):
    raw = git("ls-tree", "-rz", rev, "--", folder)
    out = {}
    for entry in filter(None, raw.split(b"\0")):
        meta, path = entry.split(b"\t", 1)
        mode, obj, oid = meta.split()
        ensure(mode == b"100644" and obj == b"blob", f"unexpected mode/type in {rev}: {meta}")
        out[path.decode().removeprefix(folder + "/")] = oid.decode()
    return out


def strict_equal(a, b, rel_tol=1e-6, abs_tol=1e-8):
    """Type-strict recursive comparator (never treats bool == int or bool == float)."""
    if type(a) is bool or type(b) is bool:
        return type(a) is type(b) and a == b
    if isinstance(a, dict):
        return isinstance(b, dict) and set(a) == set(b) and all(strict_equal(a[k], b[k], rel_tol, abs_tol) for k in a)
    if isinstance(a, (list, tuple)):
        return isinstance(b, (list, tuple)) and len(a) == len(b) and all(
            strict_equal(x, y, rel_tol, abs_tol) for x, y in zip(a, b)
        )
    if isinstance(a, float) or isinstance(b, float):
        if not (isinstance(a, (int, float)) and isinstance(b, (int, float))):
            return False
        if type(a) is bool or type(b) is bool:
            return False
        return math.isfinite(a) and math.isfinite(b) and math.isclose(a, b, rel_tol=rel_tol, abs_tol=abs_tol)
    return type(a) is type(b) and a == b


def check_custody():
    ensure(ROOT.relative_to(REPO).as_posix() in (LANE, MIRROR), "unexpected verifier root")
    ensure(git("rev-parse", "--is-shallow-repository").strip() == b"false", "full single-branch history required")
    head = git("rev-parse", "HEAD").decode().strip()
    ancestors = set(git("rev-list", head).decode().splitlines())
    ensure(BASE in ancestors, "target base commit missing from ancestry")

    for bad in DESIGN["custody"]["forbidden_ancestors"]:
        exists = commit_exists(bad)
        ensure(not (exists and bad in ancestors), f"forbidden ancestor reachable: {bad}")
        ensure(bad not in ancestors, f"forbidden ancestor in rev-list: {bad}")

    # Path-scoped and sibling-merge-safe commit inspection via BASE..HEAD -- LANE MIRROR
    scoped = git("rev-list", "--full-history", f"{BASE}..{head}", "--", LANE, MIRROR).decode().splitlines()
    ensure(bool(scoped), "no audit commits found between base and HEAD")

    has_task0 = commit_exists(TASK0) and (TASK0 in ancestors)
    if has_task0:
        parents = git("rev-list", "--parents", "-n", "1", TASK0).decode().split()
        ensure(parents == [TASK0, BASE], f"Task-0 freeze parent mismatch: {parents}")
        t0_files = set(git("diff-tree", "--no-commit-id", "--name-only", "-r", TASK0).decode().splitlines())
        expected_t0 = {f"{d}/{rel}" for d in (LANE, MIRROR) for rel in FROZEN}
        ensure(t0_files == expected_t0, f"Task-0 file set mismatch: {t0_files}")

    for rev in scoped:
        lane_blobs = tree_blobs(rev, LANE)
        mirror_blobs = tree_blobs(rev, MIRROR)
        ensure(lane_blobs and lane_blobs == mirror_blobs, f"lane/mirror mismatch at {rev}")
        for rel, expected_sha in FROZEN.items():
            ensure(rel in lane_blobs, f"frozen file {rel} missing at {rev}")
            blob_bytes = git("cat-file", "blob", lane_blobs[rel])
            ensure(digest(blob_bytes) == expected_sha, f"frozen file {rel} drifted at {rev}")

    # Working tree vs HEAD blobs, mirror byte-identity, and hygiene
    subprocess.run(["diff", "-rq", str(REPO / LANE), str(REPO / MIRROR)], check=True)
    text_exts = {".py", ".json", ".md", ".lean", ".svg", ".txt"}
    checked_counts = {}
    for folder in (LANE, MIRROR):
        base_dir = REPO / folder
        items = list(base_dir.rglob("*"))
        ensure(all(not p.is_symlink() for p in items), f"symlink found in {folder}")
        ensure(all(p.name != "__pycache__" and p.suffix != ".pyc" for p in items), f"bytecode cache in {folder}")
        files = {p.relative_to(base_dir).as_posix(): p for p in items if p.is_file()}
        head_blobs = tree_blobs(head, folder)
        ensure(set(files) == set(head_blobs), f"untracked/missing files in {folder}")
        for rel, path in files.items():
            raw = path.read_bytes()
            ensure(digest(raw) == digest(git("cat-file", "blob", head_blobs[rel])), f"uncommitted drift: {folder}/{rel}")
            low = raw.lower()
            ensure(not any(tok in low for tok in BANNED_LOWER), f"banned token in {folder}/{rel}")
            if path.suffix in text_exts:
                txt = raw.decode("utf-8")
                ensure("\u2013" not in txt and "\u2014" not in txt, f"en/em dash in {folder}/{rel}")
            if path.suffix == ".pdf":
                pdf_txt = subprocess.check_output(["pdftotext", str(path), "-"]).lower()
                ensure(not any(tok in pdf_txt for tok in BANNED_LOWER), f"banned token in PDF text: {folder}/{rel}")
        for rel, expected_sha in FROZEN.items():
            ensure(digest(files[rel].read_bytes()) == expected_sha, f"frozen digest drift: {folder}/{rel}")
        checked_counts[folder] = len(files)

    print(
        f"custody PASS: {checked_counts[LANE]} files each, 4 forbidden ancestors absent, "
        f"scoped_commits={len(scoped)}, task0_reachable={has_task0}",
        flush=True,
    )


def check_zero_imports():
    forbidden_mod = "wave57_b1_sequestered_diamond_cc"
    for name in INDEPENDENT_MODULES:
        tree = ast.parse((ROOT / name).read_text(encoding="utf-8"), filename=name)
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    ensure(forbidden_mod not in alias.name, f"forbidden import in {name}: {alias.name}")
            elif isinstance(node, ast.ImportFrom):
                mod = node.module or ""
                ensure(forbidden_mod not in mod, f"forbidden from-import in {name}: {mod}")
    print(f"zero-import AST PASS: {len(INDEPENDENT_MODULES)} independent modules checked", flush=True)


def check_figures():
    manifest = load_strict_json(ROOT / "results/figures.json")
    ensure(len(manifest) == 2, f"expected 2 figures, got {len(manifest)}")
    for stem, expected in manifest.items():
        pdf = ROOT / "figures" / f"{stem}.pdf"
        svg = ROOT / "figures" / f"{stem}.svg"
        png = ROOT / "figures" / f"{stem}.png"
        rows = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
        fonts = [r.split()[0].split("+")[-1] for r in rows if r.strip()]
        ensure(fonts and all("Arial" in r and "TrueType" in r for r in rows if r.strip()), f"non-Arial PDF font in {stem}")
        ensure(fonts == expected["fonts"], f"font list drift in {stem}")
        imgs = subprocess.check_output(["pdfimages", "-list", str(pdf)], text=True).splitlines()[2:]
        ensure(not any(r.strip() for r in imgs), f"PDF raster found in {stem}")
        svg_txt = svg.read_text(encoding="utf-8")
        ensure("Arial" in svg_txt and "<image" not in svg_txt, f"SVG check failed in {stem}")
        raw_png = png.read_bytes()
        ensure(raw_png.startswith(b"\x89PNG\r\n\x1a\n"), f"invalid PNG {stem}")
        idx = 8
        dpi_ok = False
        while idx < len(raw_png):
            length = struct.unpack_from(">I", raw_png, idx)[0]
            if raw_png[idx + 4 : idx + 8] == b"pHYs":
                x_ppm, y_ppm, unit = struct.unpack_from(">IIB", raw_png, idx + 8)
                ensure(unit == 1 and abs(x_ppm - 11811) <= 2 and abs(y_ppm - 11811) <= 2, f"PNG DPI drift in {stem}")
                dpi_ok = True
                break
            idx += 12 + length
        ensure(dpi_ok, f"PNG lacks pHYs DPI metadata in {stem}")
        for ext, fpath in (("pdf", pdf), ("svg", svg), ("png", png)):
            ensure(digest(fpath.read_bytes()) == expected["sha256"][ext], f"figure sha256 drift {stem}.{ext}")
    print("figures PASS: 2 Arial-only vector PDFs/SVGs, 0 PDF rasters, 300-dpi PNGs", flush=True)


def check_replay():
    import probe1_tamper
    import probe2_s1_s2
    import probe3_s3_cosmology
    import probe4_lean_pins
    import probe5_counterfactuals

    # Probe 1 tamper replay (all 29 fixtures live)
    p1_arch = load_strict_json(ROOT / "results/probe1_replay_tamper.json")
    t1_live = probe1_tamper.run_tamper_suite()
    ensure(strict_equal(t1_live, p1_arch["tamper"]), "Probe 1 tamper replay drift")
    print(
        f"probe1 tamper replay PASS: {t1_live['total_fixtures']} fixtures "
        f"(standalone rej={t1_live['standalone_verdict_rejected']}/acc={t1_live['standalone_verdict_accepted']}, "
        f"boundary rej={t1_live['boundary_rejected']}/acc={t1_live['boundary_accepted']})",
        flush=True,
    )

    # Probe 2 full independent S1 + S2 + chiral orbifold replay live
    p2_arch = load_strict_json(ROOT / "results/probe2_s1_s2.json")
    p2_live = probe2_s1_s2.run()
    ensure(strict_equal(p2_live, p2_arch, rel_tol=1e-6, abs_tol=1e-10), "Probe 2 replay drift")
    print("probe2 S1/S2/orbifold replay PASS", flush=True)

    # Probe 3 live spot-check replay against archived results/probe3_s3_cosmology.json
    p3_arch = load_strict_json(ROOT / "results/probe3_s3_cosmology.json")
    for model in ("lcdm", "thawing", "cpl"):
        row_live, _ = probe3_s3_cosmology.IndependentLikelihood(model, "DESY5", "rd_om").fit()
        row_ref = p3_arch["baseline_rebuild"]["fits"]["rd_om_DESY5"][model]
        ensure(math.isclose(row_live["chi2"], row_ref["chi2"], abs_tol=1e-5), f"DESY5 {model} chi2 drift")
    row_cpld, _ = probe3_s3_cosmology.IndependentLikelihood("thawing", "DESY5", "theta_coupled_rd").fit()
    ref_cpld = p3_arch["stress_3b_coupled_theta_rd"]["camb_calibrated_zdrag"]["DESY5"]["thawing"]
    ensure(math.isclose(row_cpld["chi2"], ref_cpld["chi2"], abs_tol=1e-5), "coupled theta*+r_d DESY5 drift")
    ensure(p3_arch["stress_3c_posterior_audit"]["sobol_draws"] >= 2048, "insufficient Sobol draws")
    print("probe3 S3 live spot-check + archive PASS", flush=True)

    # Probe 4 full Lean 4.36.0 replay (26 target + 24 audit theorems & mutations) + cached pins check
    p4_arch = load_strict_json(ROOT / "results/probe4_lean_pins.json")
    p4_live = probe4_lean_pins.run(offline=True)
    ensure(strict_equal(p4_live["target_lean_replay"], p4_arch["target_lean_replay"]), "target Lean drift")
    ensure(strict_equal(p4_live["audit_lean_module"], p4_arch["audit_lean_module"]), "audit Lean drift")
    pins = p4_arch["live_gigalean_pins"]
    ensure(pins["gets"] == pins["verified"] == 5 and pins["vbm_writes"] == 0, "GigaLean pins drift")
    for rec in pins["records"]:
        ensure(
            rec["http_status"] == 200
            and rec["verified"] is True
            and rec["sorries"] == 0
            and rec["axioms"] == 0
            and rec["signature_digest"] == rec["frozen_digest"]
            and bool(re.fullmatch(r"[0-9a-f]{40}", rec["live_head"])),
            f"bad pin record {rec}",
        )
    print("probe4 Lean 4.36.0 (26+24) & cached pins (5/5) replay PASS", flush=True)

    # Probe 5 counterfactuals + strict type-safe evidence & disk verdict check
    cf_arch = load_strict_json(ROOT / "results/counterfactuals.json")
    ev_disk = load_strict_json(ROOT / "results/evidence.json")
    p5_live = probe5_counterfactuals.run()
    ensure(strict_equal(p5_live["evidence"], ev_disk), "evidence.json type-strict drift")
    ensure(strict_equal(p5_live["counterfactuals"], cf_arch["counterfactuals"]), "counterfactuals drift")
    ensure(strict_equal(p5_live["audit_gate_scenarios"], cf_arch["audit_gate_scenarios"]), "scenarios drift")

    # Classify the DISK file directly (avoiding PR 141's classify(assemble()) bug!)
    disk_verdict = read_verdict(ROOT / "results/evidence.json")
    mem_verdict = classify(p5_live["evidence"])
    ensure(disk_verdict == mem_verdict == "AMENDED", f"unexpected verdict: disk={disk_verdict} mem={mem_verdict}")
    print(f"probe5 counterfactuals & frozen gate PASS: {disk_verdict}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", required=True)
    parser.parse_args()
    check_custody()
    check_zero_imports()
    check_figures()
    check_replay()


if __name__ == "__main__":
    main()
