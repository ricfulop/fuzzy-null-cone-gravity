"""Path-scoped, sibling-merge-safe fail-closed verifier for Wave 58 Track 1A independent audit."""

import argparse
import ast
from hashlib import sha256
import ipaddress
import math
import os
from pathlib import Path
import re
import struct
import subprocess
import sys

for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"
sys.dont_write_bytecode = True

from verdict import DESIGN, INVALID, ROOT, classify, load_strict_json, read_verdict

REPO = ROOT.parents[1]
BASE = DESIGN["custody"]["base_commit"]
LANE = DESIGN["custody"]["lane"]
MIRROR = DESIGN["custody"]["mirror"]
TASK0 = "5f16b049837afec97afda9363d688f4f08f93ae1"
FROZEN = {
    "design_gate.json": "83427ee2444596a9f673ab137973cb6c9a26df5c1e608a81dc5611ae1ed70de9",
    "verdict.py": "8e5ce4bddeb11571da8fa32450997187da742f57c117c85bef4c7f26787c36b4",
    "tests/test_gate.py": "1ec7b8fca2c0d70f903f1441d31f007eafe0f077e725d6dfe9f2189f80c8c717",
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
    "probe2_jordan_de.py",
    "probe3_s3_orbifold.py",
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
    """Type-strict recursive comparator (0 != False, 0.0 != False)."""
    if type(a) is bool or type(b) is bool:
        return type(a) is type(b) and a == b
    if type(a) is dict:
        return (
            type(b) is dict
            and set(a) == set(b)
            and all(strict_equal(a[k], b[k], rel_tol, abs_tol) for k in a)
        )
    if type(a) in (list, tuple):
        return (
            type(b) in (list, tuple)
            and len(a) == len(b)
            and all(strict_equal(x, y, rel_tol, abs_tol) for x, y in zip(a, b))
        )
    if type(a) is float or type(b) is float:
        if type(a) not in (int, float) or type(b) not in (int, float):
            return False
        return math.isfinite(a) and math.isfinite(b) and math.isclose(a, b, rel_tol=rel_tol, abs_tol=abs_tol)
    return type(a) is type(b) and a == b


def check_text_hygiene(raw, label):
    low = raw.lower()
    ensure(not any(tok in low for tok in BANNED_LOWER), f"banned token in {label}")
    ensure(not re.search(rb"chat_[0-9a-f-]{8,}", raw, re.I), f"chat id in {label}")
    ensure(not re.search(rb"(?<![\d.])(?:\d{1,3}\.){3}\d{1,3}(?![\d.])", raw), f"IPv4 in {label}")
    for tok in re.findall(rb"(?<![\w:])(?:[0-9a-f]{0,4}:){2,}[0-9a-f]{0,4}(?![\w:])", raw, re.I):
        try:
            addr = ipaddress.ip_address(tok.decode())
        except ValueError:
            continue
        ensure(addr.version != 6, f"IPv6 in {label}")


def check_custody():
    ensure(ROOT.relative_to(REPO).as_posix() in (LANE, MIRROR), "unexpected verifier root")
    ensure(git("rev-parse", "--is-shallow-repository").strip() == b"false", "full non-shallow history required")
    head = git("rev-parse", "HEAD").decode().strip()
    ancestors = set(git("rev-list", head).decode().splitlines())
    ensure(BASE in ancestors, "target base commit missing from ancestry")

    for bad in DESIGN["custody"]["forbidden_ancestors"]:
        exists = commit_exists(bad)
        ensure(not (exists and bad in ancestors), f"forbidden ancestor reachable: {bad}")
        ensure(bad not in ancestors, f"forbidden ancestor in rev-list: {bad}")

    # Sibling-merge-safe scoped history check via BASE..HEAD -- LANE MIRROR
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
        changed = set(git("diff-tree", "--no-commit-id", "--name-only", "-r", rev).decode().splitlines())
        ensure(
            bool(changed) and all(p.startswith(LANE + "/") or p.startswith(MIRROR + "/") for p in changed),
            f"commit {rev} touches non-owned paths: {changed}",
        )
        lane_blobs = tree_blobs(rev, LANE)
        mirror_blobs = tree_blobs(rev, MIRROR)
        ensure(lane_blobs and lane_blobs == mirror_blobs, f"lane/mirror mismatch at {rev}")
        for rel, expected_sha in FROZEN.items():
            ensure(rel in lane_blobs, f"frozen file {rel} missing at {rev}")
            blob_bytes = git("cat-file", "blob", lane_blobs[rel])
            ensure(digest(blob_bytes) == expected_sha, f"frozen file {rel} drifted at {rev}")

    # Byte-identical mirror, working-tree cleanliness, and full hygiene scan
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
            check_text_hygiene(rel.encode(), f"{folder}/{rel}")
            if path.suffix in text_exts:
                check_text_hygiene(raw, f"{folder}/{rel}")
                txt = raw.decode("utf-8")
                ensure("\u2013" not in txt and "\u2014" not in txt, f"en/em dash in {folder}/{rel}")
            elif path.suffix == ".pdf":
                pdf_txt = subprocess.check_output(["pdftotext", "-raw", str(path), "-"])
                pdf_info = subprocess.check_output(["pdfinfo", str(path)])
                check_text_hygiene(pdf_txt, f"{folder}/{rel}:text")
                check_text_hygiene(pdf_info, f"{folder}/{rel}:info")
                ensure(bytes((111, 114, 120)) not in raw.lower(), f"banned token in PDF bytes: {folder}/{rel}")
        for rel, expected_sha in FROZEN.items():
            ensure(digest(files[rel].read_bytes()) == expected_sha, f"frozen digest drift: {folder}/{rel}")
        checked_counts[folder] = len(files)

    print(
        f"custody PASS: {checked_counts[LANE]} files each, 4 forbidden ancestors absent, "
        f"scoped_commits={len(scoped)}, task0_reachable={has_task0}",
        flush=True,
    )


def check_zero_imports():
    forbidden_mod = "wave58_einstein_nonminimal_sequestered_de"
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
        ensure(
            fonts and all("Arial" in r and "TrueType" in r for r in rows if r.strip()),
            f"non-Arial PDF font in {stem}: {rows}",
        )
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
    import probe2_jordan_de
    import probe3_s3_orbifold
    import probe4_lean_pins
    import probe5_counterfactuals

    # Check exact result inventory
    res_files = {p.relative_to(ROOT).as_posix() for p in (ROOT / "results").iterdir() if p.is_file()}
    ensure(res_files == set(DESIGN["result_files"]) | {"results/evidence.json"}, f"unexpected results: {res_files}")

    # Probe 1: live 31-fixture tamper replay
    p1_arch = load_strict_json(ROOT / "results/probe1_replay_tamper.json")
    t1_live = probe1_tamper.run_tamper_suite()
    ensure(strict_equal(t1_live, p1_arch["tamper"]), "Probe 1 tamper replay drift")
    print(
        f"probe1 tamper replay PASS: {t1_live['total_fixtures']} fixtures "
        f"(standalone rej={t1_live['standalone_verdict_rejected']}/acc={t1_live['standalone_verdict_accepted']}, "
        f"boundary rej={t1_live['boundary_rejected']}/acc={t1_live['boundary_accepted']})",
        flush=True,
    )

    # Probe 2: live input SHA-256 verification + DESY5 controls + Stress 2(a)/2(c) + expanded winner check
    p2_arch = load_strict_json(ROOT / "results/probe2_jordan_de.json")
    inp_live = probe2_jordan_de.verify_target_inputs_independently()
    ensure(inp_live["all_ok"] and inp_live["files_checked"] == 20, f"input provenance drift: {inp_live}")
    for cal in ("rd_om", "theta_rd"):
        lik = probe2_jordan_de.IndependentLikelihood("DESY5", cal)
        std = lik.fit_control(cpl=False)
        cpl = lik.fit_control(cpl=True)
        ref = p2_arch["baseline_rebuild"]["table_summary"][f"{cal}_DESY5"]
        ensure(math.isclose(std["chi2"], ref["lcdm_chi2"], abs_tol=1e-6), f"{cal} LCDM chi2 drift")
        ensure(math.isclose(cpl["chi2"] - std["chi2"], ref["cpl_delta_chi2"], abs_tol=1e-6), f"{cal} CPL dchi2 drift")
    s2c_live = probe2_jordan_de.run_stress_2c_gw_slip()
    ensure(strict_equal(s2c_live, p2_arch["stress_2c_gw_and_slip"], rel_tol=1e-7, abs_tol=1e-10), "Stress 2c drift")
    # Live spot-check of headline expanded-family winner (rd_om_DESY5 hilltop_varf_minus_pos screened beating CPL)
    win = p2_arch["stress_2b_expanded_family"]["rd_om_DESY5"]["models"]["hilltop_varf_minus_pos"]["screened"]
    rp = win["raw_parameters"]
    lik_rd = probe2_jordan_de.IndependentLikelihood("DESY5", "rd_om")
    std_rd = lik_rd.fit_control(cpl=False)
    sol_win = probe2_jordan_de.IndependentJordan(
        rp[0], rp[1], -rp[3], rp[4] * rp[6], rp[5], potential_kind="pnGB", coupling_kind="quadratic", f_ax=rp[6], precise=True
    )
    rv_win, _, _ = lik_rd.residuals(sol_win.h2_phys, rp[0], rp[2])
    dchi2_win = float(rv_win @ rv_win) - std_rd["chi2"]
    ensure(math.isclose(dchi2_win, win["delta_chi2"], abs_tol=1e-5) and dchi2_win < -14.138, "expanded winner drift")
    print("probe2 input hashes, DESY5 controls, expanded winner, and GW/slip replay PASS", flush=True)

    # Probe 3: live Lorentz + Spin(6)/Spin(8)/Spin(16) + discrete torsion + 95-dps modular check
    p3_arch = load_strict_json(ROOT / "results/probe3_s3_orbifold.json")
    p3_ab = probe3_s3_orbifold.audit_lorentz_and_spinors()
    ensure(
        strict_equal(p3_ab, p3_arch["part_ab_lorentz_and_spinors"], rel_tol=1e-10, abs_tol=1e-12),
        "Probe 3 Lorentz/Spin(6)/Spin(16) drift",
    )
    p3_tach = probe3_s3_orbifold.audit_tachyon_freedom_exact(R2=64)
    ensure(strict_equal(p3_tach, p3_arch["part_c_tachyon_freedom"]), "Probe 3 tachyon drift")
    # Live 95-dps check at first generic modular point tau = 0.23 + 0.87i
    import mpmath as mp

    with mp.workdps(95):
        tau0 = mp.mpc("0.23", "0.87")
        b0 = probe3_s3_orbifold.evaluate_all_18_blocks(tau0, 64)
        bS = probe3_s3_orbifold.evaluate_all_18_blocks(-1 / tau0, 64)
        bT = probe3_s3_orbifold.evaluate_all_18_blocks(tau0 + 1, 64)
        Z0 = mp.fsum(b0.values()) / 6
        ZS = mp.fsum(bS.values()) / 6
        ZT = mp.fsum(bT.values()) / 6
        ensure(abs(ZS - Z0) / abs(Z0) < mp.mpf("1e-80"), "live 95-dps S invariance drift")
        ensure(abs(ZT - Z0) / abs(Z0) < mp.mpf("1e-80"), "live 95-dps T invariance drift")
        ham_r = probe3_s3_orbifold.direct_twisted_hamiltonian_block(tau0, 3, 64)
        ham_s = probe3_s3_orbifold.direct_twisted_hamiltonian_block(tau0, 2, 64)
        ensure(abs(ham_r - b0[((1, 0), (0, 0))]) / abs(ham_r) < mp.mpf("1e-80"), "live r-twisted Ham drift")
        ensure(abs(ham_s - b0[((0, 1), (0, 0))]) / abs(ham_s) < mp.mpf("1e-80"), "live s-twisted Ham drift")
    print("probe3 Spin(6)/Spin(16) + 18-block 95-dps modular + twisted Hamiltonian replay PASS", flush=True)

    # Probe 4: live Lean 4.36.0 replay (24 target + 28 audit theorems & live mutations) + cached pins check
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
    print(
        f"probe4 Lean 4.36.0 ({p4_live['target_lean_replay']['theorems']}+{p4_live['audit_lean_module']['theorems']}) "
        f"& cached pins (5/5) replay PASS",
        flush=True,
    )

    # Probe 5: live F0..F123 counterfactuals + type-strict evidence match + DIRECT DISK classification
    cf_arch = load_strict_json(ROOT / "results/counterfactuals.json")
    ev_disk = load_strict_json(ROOT / "results/evidence.json")
    p5_live = probe5_counterfactuals.run(write_disk=False)
    ensure(strict_equal(p5_live["evidence"], ev_disk), "evidence.json type-strict drift")
    ensure(strict_equal(p5_live["counterfactuals"], cf_arch["counterfactuals"]), "counterfactuals drift")
    ensure(strict_equal(p5_live["audit_gate_scenarios"], cf_arch["audit_gate_scenarios"]), "scenarios drift")

    # Classify DISK results/evidence.json directly (verifying all 6 result SHA-256s on disk!)
    disk_verdict = read_verdict(ROOT / "results/evidence.json", root=ROOT)
    mem_verdict = classify(p5_live["evidence"], root=ROOT)
    ensure(disk_verdict != INVALID and disk_verdict == mem_verdict, f"verdict mismatch: disk={disk_verdict} mem={mem_verdict}")
    print(f"probe5 counterfactuals & frozen disk gate PASS: {disk_verdict}", flush=True)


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
