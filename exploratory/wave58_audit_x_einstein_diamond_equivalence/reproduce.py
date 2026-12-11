"""Fail-closed, sibling-merge-safe offline verifier for Wave 58 Track 3A independent audit."""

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

from verdict import DESIGN, INVALID, ROOT, classify, load_strict_json, read_verdict

REPO = ROOT.parents[1]
BASE = DESIGN["custody"]["base_commit"]
LANE = DESIGN["custody"]["lane"]
MIRROR = DESIGN["custody"]["mirror"]
TASK0 = "b42678860a99725bc9cf490f952f5c6407844525"
FROZEN = {
    "design_gate.json": "6728d33355e15cde63530b01733650526f92d112ee3caf5713c7c0c4e6c36160",
    "verdict.py": "08e3386cfa8029c37f31db568b0c4b7238e1c8c8452c86c919a653f5da2d6e82",
    "tests/test_gate.py": "27fdd129043c85bdb56e5ad947d05658811891ad9e4fdcdb2f0335d86a595197",
}
INVENTORY_SHA = "f919128a6ddecd165bb142a29044262078eb08e54d0e031e322d606837b4da3f"

BANNED_LOWER = (
    bytes((111, 114, 120)),
    b"/" + b"users/",
    b"/" + b"home/",
    b"/" + b"private/var/",
    b"/" + b"private/tmp/",
    b"/" + b"volumes/",
    b":\\" + b"users\\",
)
FORBIDDEN_IMPORTS = (
    "wave58_einstein_diamond_equivalence_relational",
    "wave56_audit_x_b2_edge_mode_lorentz",
    "wave56_b2_edge_mode_lorentz",
)
INDEPENDENT_MODULES = (
    "probe1_tamper.py",
    "probe2_d1_diamond.py",
    "probe3_d2_boost.py",
    "probe4_lean_pins.py",
    "probe5_counterfactuals.py",
    "make_figures.py",
    "reproduce.py",
    "verdict.py",
    "tests/test_gate.py",
    "tests/test_audit_integrity.py",
)
EXPECTED_PROVENANCE_INPUTS = {
    "exploratory/wave58_einstein_diamond_equivalence_relational/design_gate.json",
    "exploratory/wave58_einstein_diamond_equivalence_relational/verdict.py",
    "exploratory/wave58_einstein_diamond_equivalence_relational/reproduce.py",
    "exploratory/wave58_einstein_diamond_equivalence_relational/lean/Wave58.lean",
    "exploratory/wave58_einstein_diamond_equivalence_relational/results/evidence.json",
    "exploratory/wave58_einstein_diamond_equivalence_relational/results/diamond.json",
    "exploratory/wave58_einstein_diamond_equivalence_relational/results/lorentz.json",
    "exploratory/wave58_einstein_diamond_equivalence_relational/results/pins.json",
    "paper5/paper5_ncqg.tex",
    "paper6_finite_lorentz_obstruction/paper6_ncqg.tex",
}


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
    """Type-strict recursive comparator (never equates bool with int/float)."""
    if type(a) is bool or type(b) is bool:
        return type(a) is type(b) and a == b
    if isinstance(a, dict):
        return (
            isinstance(b, dict)
            and set(a) == set(b)
            and all(strict_equal(a[k], b[k], rel_tol, abs_tol) for k in a)
        )
    if isinstance(a, (list, tuple)):
        return (
            isinstance(b, (list, tuple))
            and len(a) == len(b)
            and all(strict_equal(x, y, rel_tol, abs_tol) for x, y in zip(a, b))
        )
    if type(a) is float or type(b) is float:
        if type(a) is not float or type(b) is not float:
            return False
        return math.isfinite(a) and math.isfinite(b) and math.isclose(a, b, rel_tol=rel_tol, abs_tol=abs_tol)
    return type(a) is type(b) and a == b


def scan_clean_bytes(raw, label, check_ip=True):
    low = raw.lower()
    ensure(not any(tok in low for tok in BANNED_LOWER), f"banned token in {label}")
    ensure(not re.search(rb"chat_[a-z0-9-]{8,}", low), f"private chat id in {label}")
    ensure(b"\xe2\x80\x93" not in raw and b"\xe2\x80\x94" not in raw, f"en/em dash in {label}")
    if check_ip:
        for m in re.finditer(rb"(?<![\w.])(?:\d{1,3}\.){3}\d{1,3}(?![\w.])|(?<![\w:])[0-9a-f:]{3,}(?![\w:])", low):
            cand = m.group().decode("ascii", errors="ignore")
            if cand.count(":") < 2 and "." not in cand:
                continue
            try:
                ipaddress.ip_address(cand)
            except ValueError:
                continue
            raise AssertionError(f"IP address literal {cand} in {label}")


def check_custody():
    ensure(ROOT.relative_to(REPO).as_posix() in (LANE, MIRROR), "unexpected verifier root")
    ensure(git("rev-parse", "--is-shallow-repository").strip() == b"false", "non-shallow history required")
    head = git("rev-parse", "HEAD").decode().strip()
    ancestors = set(git("rev-list", head).decode().splitlines())
    ensure(commit_exists(BASE) and BASE in ancestors, "pinned base commit missing from ancestry")

    for bad in DESIGN["custody"]["forbidden_ancestors"]:
        exists = commit_exists(bad)
        ensure(not (exists and bad in ancestors), f"forbidden ancestor reachable: {bad}")
        ensure(bad not in ancestors, f"forbidden ancestor in rev-list: {bad}")

    scoped = git("rev-list", "--full-history", f"{BASE}..{head}", "--", LANE, MIRROR).decode().splitlines()
    ensure(bool(scoped), "no audit commits found between base and HEAD")

    has_task0 = commit_exists(TASK0) and (TASK0 in ancestors)
    if has_task0:
        parents = git("rev-list", "--parents", "-n", "1", TASK0).decode().split()
        ensure(parents == [TASK0, BASE], f"Task-0 freeze parent mismatch: {parents}")
        t0_files = set(git("diff-tree", "--no-commit-id", "--name-only", "-r", TASK0).decode().splitlines())
        expected_t0 = {f"{d}/{rel}" for d in (LANE, MIRROR) for rel in FROZEN}
        ensure(t0_files == expected_t0, f"Task-0 file set mismatch: {t0_files}")
        post_t0 = git("rev-list", "--full-history", f"{TASK0}..{head}", "--", *sorted(expected_t0)).decode().strip()
        ensure(not post_t0, f"Task-0 frozen files modified after freeze: {post_t0}")

    for rev in scoped:
        lane_blobs = tree_blobs(rev, LANE)
        mirror_blobs = tree_blobs(rev, MIRROR)
        ensure(lane_blobs and lane_blobs == mirror_blobs, f"lane/mirror mismatch at {rev}")
        parents = git("rev-list", "--parents", "-n", "1", rev).decode().split()[1:]
        if len(parents) == 1:
            touches = git("diff", "--no-renames", "--name-only", parents[0], rev).decode().splitlines()
            ensure(
                touches and all(p.startswith((LANE + "/", MIRROR + "/")) for p in touches),
                f"mixed-scope owned commit {rev}",
            )
        elif not any(lane_blobs == tree_blobs(p, LANE) and mirror_blobs == tree_blobs(p, MIRROR) for p in parents):
            raise AssertionError(f"merge commit rewrote owned paths: {rev}")
        for rel, expected_sha in FROZEN.items():
            ensure(rel in lane_blobs, f"frozen file {rel} missing at {rev}")
            ensure(digest(git("cat-file", "blob", lane_blobs[rel])) == expected_sha, f"frozen drift {rel} at {rev}")

    subprocess.run(["diff", "-rq", str(REPO / LANE), str(REPO / MIRROR)], check=True)
    ensure(not git("status", "--porcelain", "--", LANE, MIRROR).strip(), "owned working tree dirty")
    owned_files = None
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
            scan_clean_bytes(rel.encode("utf-8"), f"filename:{rel}", check_ip=True)
            if path.suffix not in (".png", ".pdf"):
                scan_clean_bytes(raw, f"{folder}/{rel}", check_ip=True)
            elif path.suffix == ".pdf":
                pdf_txt = subprocess.check_output(["pdftotext", str(path), "-"])
                scan_clean_bytes(pdf_txt, f"pdf_text:{folder}/{rel}", check_ip=True)
        for rel, expected_sha in FROZEN.items():
            ensure(digest(files[rel].read_bytes()) == expected_sha, f"frozen digest drift: {folder}/{rel}")
        owned_files = set(files)

    print(
        f"custody PASS: {len(owned_files)} files each, 4 forbidden ancestors absent, "
        f"scoped_commits={len(scoped)}, task0_reachable={has_task0}",
        flush=True,
    )
    return owned_files


def check_zero_imports():
    for name in INDEPENDENT_MODULES:
        src = (ROOT / name).read_text(encoding="utf-8")
        tree = ast.parse(src, filename=name)
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    ensure(all(bad not in alias.name for bad in FORBIDDEN_IMPORTS), f"forbidden import in {name}: {alias.name}")
            elif isinstance(node, ast.ImportFrom):
                mod = node.module or ""
                ensure(all(bad not in mod for bad in FORBIDDEN_IMPORTS), f"forbidden from-import in {name}: {mod}")
            elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                ensure(node.func.id not in ("exec", "eval", "__import__"), f"forbidden dynamic loader in {name}: {node.func.id}")
    print(f"zero-import AST PASS: {len(INDEPENDENT_MODULES)} modules checked", flush=True)


def check_inventory_and_provenance(owned_files):
    inv_path = ROOT / "results/inventory.json"
    inv_bytes = inv_path.read_bytes()
    ensure(digest(inv_bytes) == INVENTORY_SHA, "results/inventory.json SHA-256 mismatch")
    inv = load_strict_json(inv_path)
    expected_keys = owned_files - {"reproduce.py", "results/inventory.json"}
    ensure(type(inv) is dict and set(inv) == expected_keys, "archive inventory key coverage mismatch")
    for rel, expected_sha in inv.items():
        ensure(type(expected_sha) is str and digest((ROOT / rel).read_bytes()) == expected_sha, f"archive sha256 mismatch: {rel}")
        if rel.endswith(".json"):
            load_strict_json(ROOT / rel)

    prov = load_strict_json(ROOT / "inputs/provenance.json")
    ensure(type(prov) is dict and set(prov) == {"base", "sha256"} and prov["base"] == BASE, "provenance base/keys mismatch")
    ensure(type(prov["sha256"]) is dict and set(prov["sha256"]) == EXPECTED_PROVENANCE_INPUTS, "provenance input coverage mismatch")
    for rel, expected_sha in prov["sha256"].items():
        actual_sha = digest(git("show", f"{BASE}:{rel}"))
        ensure(actual_sha == expected_sha, f"base input SHA-256 drift: {rel}")

    print(
        f"inventory & provenance PASS: {len(inv)} archived files pinned, {len(EXPECTED_PROVENANCE_INPUTS)} base inputs verified",
        flush=True,
    )


def check_figures():
    manifest = load_strict_json(ROOT / "results/figures.json")
    ensure(len(manifest) == 2, f"expected 2 figures, got {len(manifest)}")
    for stem, expected in manifest.items():
        pdf = ROOT / "figures" / f"{stem}.pdf"
        svg = ROOT / "figures" / f"{stem}.svg"
        png = ROOT / "figures" / f"{stem}.png"
        rows = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
        fonts = [r.split()[0].split("+")[-1] for r in rows if r.strip()]
        ensure(fonts and all("Arial" in r and "TrueType" in r and r.split()[-5] == "yes" for r in rows if r.strip()), f"non-Arial/unembedded PDF font in {stem}")
        ensure(fonts == expected["fonts"], f"font list drift in {stem}")
        imgs = subprocess.check_output(["pdfimages", "-list", str(pdf)], text=True).splitlines()[2:]
        ensure(not any(r.strip() for r in imgs), f"PDF raster found in {stem}")
        svg_txt = svg.read_text(encoding="utf-8")
        ensure("Arial" in svg_txt and "<image" not in svg_txt and "<foreignObject" not in svg_txt, f"SVG check failed in {stem}")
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
        ensure(dpi_ok, f"PNG lacks pHYs 300-dpi metadata in {stem}")
        for ext, fpath in (("pdf", pdf), ("svg", svg), ("png", png)):
            ensure(digest(fpath.read_bytes()) == expected["sha256"][ext], f"figure sha256 drift {stem}.{ext}")
    print("figures PASS: 2 Arial-only zero-raster vector PDFs/SVGs, 300-dpi PNGs", flush=True)


def check_replay():
    import probe1_tamper
    import probe2_d1_diamond
    import probe3_d2_boost
    import probe4_lean_pins
    import probe5_counterfactuals

    # 1. Classify DISK results/evidence.json directly first (fail-closed)
    ev_path = ROOT / "results/evidence.json"
    disk_verdict = read_verdict(ev_path)
    ensure(disk_verdict != INVALID, "disk results/evidence.json rejected by frozen Task-0 gate")

    # 2. Probe 1: live 30-fixture tamper replay + archived fresh-clone verification
    p1_arch = load_strict_json(ROOT / "results/probe1_replay_tamper.json")
    t1_live = probe1_tamper.run_tamper_suite()
    ensure(strict_equal(t1_live, p1_arch["tamper"]), "Probe 1 tamper replay drift")
    fr = p1_arch["fresh_clone_replay"]
    ensure(
        fr["target_commit"] == BASE
        and fr["is_shallow"] is False
        and fr["pytest_returncode"] == 0
        and fr["pytest_passed"] == 35
        and fr["reproduce_returncode"] == 0,
        "Probe 1 fresh-clone replay record invalid",
    )
    print(
        f"probe1 PASS: fresh_clone=35/35 | tamper={t1_live['total_fixtures']} fixtures "
        f"(standalone rej={t1_live['standalone_verdict_rejected']}/acc={t1_live['standalone_verdict_accepted']}, "
        f"strict rej={t1_live['boundary_strict_rejected']}/acc={t1_live['boundary_strict_accepted']})",
        flush=True,
    )

    # 3. Probe 2: full live independent D1 causal-diamond, Weyl, discrete SU(2)_k, and regulator rebuild
    p2_arch = load_strict_json(ROOT / "results/probe2_d1_diamond.json")
    p2_live = probe2_d1_diamond.run()
    ensure(strict_equal(p2_live, p2_arch, rel_tol=1e-6, abs_tol=1e-10), "Probe 2 D1 replay drift")
    print("probe2 PASS: RNC, homogeneous, anisotropic Bianchi I, pure-Weyl Kasner, SU(2)_k, regulators", flush=True)

    # 4. Probe 3: live independent spot-check of slab, Page-Wootters fiber, scalar floor, and K=128 benchmark + opnorm
    p3_arch = load_strict_json(ROOT / "results/probe3_d2_boost.json")
    slab_live = probe3_d2_boost.build_inv1_slab()
    ensure(strict_equal(slab_live, p3_arch["slab"], rel_tol=1e-10, abs_tol=1e-12), "Probe 3 slab drift")
    fiber_live = probe3_d2_boost.audit_page_wootters_fiber()
    ensure(strict_equal(fiber_live, p3_arch["page_wootters_fiber"], rel_tol=1e-10, abs_tol=1e-12), "Probe 3 fiber drift")
    sf_live = probe3_d2_boost.fixed_axis_scalar_floor_check()
    ensure(strict_equal(sf_live, p3_arch["scalar_floor_control"], rel_tol=1e-10, abs_tol=1e-12), "Probe 3 scalar floor drift")
    area = 2**23
    lam = 4.0 * math.pi * slab_live["stress_max"] / area
    jf, mf, Lf, Kf = probe3_d2_boost.build_principal_series_shell(2, 16, area)
    kp = jf <= 6
    sys128 = probe3_d2_boost.IndependentRelationalSystem(
        jf[kp], [a[probe3_d2_boost.np.ix_(kp, kp)] for a in Lf], [a[probe3_d2_boost.np.ix_(kp, kp)] for a in Kf], 128, 3, lam
    )
    rad28 = probe3_d2_boost.radial_gamma_packet(128, 28)
    phi2 = probe3_d2_boost.np.asarray((jf[kp] == 2) & (mf[kp] == 2), dtype=float)
    phi4 = probe3_d2_boost.np.asarray((jf[kp] == 4) & (mf[kp] == 2), dtype=float)
    f_low = sys128.evaluate("faithful", sys128.make_state(1, 1, phi2, rad28), lam)["max_relation"]
    f_exc = sys128.evaluate("faithful", sys128.make_state(1, 1, phi4, rad28), lam)["max_relation"]
    c_exc = sys128.evaluate("codressed", sys128.make_state(1, 1, phi4, rad28), lam)["max_relation"]
    b128_ref = p3_arch["benchmark_128_summary"]
    ensure(math.isclose(f_low, b128_ref["faithful"]["low_spin"]["max_relation"], rel_tol=1e-10), "K=128 faithful low drift")
    ensure(math.isclose(f_exc, b128_ref["faithful"]["excited"]["max_relation"], rel_tol=1e-10), "K=128 faithful exc drift")
    ensure(math.isclose(c_exc, b128_ref["codressed"]["excited"]["max_relation"], rel_tol=1e-10), "K=128 codressed exc drift")
    op128_live = probe3_d2_boost.full_operator_norm_codressed(sys128.obs, Kf, Lf, lam)
    op128_ref = next(r for r in p3_arch["stress_b_cutoffs_and_opnorm"]["k_sweep"] if r["K"] == 128)["full_operator_norm"]
    ensure(math.isclose(op128_live["codressed_full_opnorm_norm"], op128_ref["codressed_full_opnorm_norm"], rel_tol=1e-8), "K=128 opnorm drift")
    print("probe3 PASS: INV-1 480-dim, fiber, scalar floor 1.000000, K=128 benchmark & exact op-norm live", flush=True)

    # 5. Probe 4: full live Lean 4.36.0 replay (30/30 target + 26/26 audit) + cached 4/4 GigaLean pins check
    p4_arch = load_strict_json(ROOT / "results/probe4_lean_pins.json")
    p4_live = probe4_lean_pins.run(offline=True)
    ensure(strict_equal(p4_live["target_lean_30_of_30"], p4_arch["target_lean_30_of_30"]), "target Lean 30/30 drift")
    ensure(strict_equal(p4_live["audit_lean_module"], p4_arch["audit_lean_module"]), "audit Lean 26/26 drift")
    pins = p4_arch["live_gigalean_pins"]
    ensure(pins["gets"] == pins["verified"] == 4 and pins["total_declarations"] == 111 and pins["vbm_writes"] == 0, "GigaLean pins drift")
    for rec in pins["records"]:
        ensure(
            rec["http_status"] == 200
            and rec["method"] == "HTTPS GET"
            and rec["verified"] is True
            and rec["axioms"] == 0
            and rec["sorries"] == 0
            and rec["declarations_sha256"] == rec["archived_sha256"]
            and rec["live_head"] == rec["archived_head"]
            and bool(re.fullmatch(r"[0-9a-f]{40}", rec["live_head"])),
            f"invalid pin record: {rec}",
        )
    print("probe4 PASS: Lean 4.36.0 (30/30 target + 26/26 audit, 0 ax/imp/sorry/warn/decide) & 4/4 pins (111 decls, 0 writes)", flush=True)

    # 6. Probe 5: live counterfactuals & type-strict evidence + disk verdict verification
    cf_arch = load_strict_json(ROOT / "results/counterfactuals.json")
    ev_disk = load_strict_json(ev_path)
    p5_live = probe5_counterfactuals.run()
    ensure(strict_equal(p5_live["evidence"], ev_disk), "results/evidence.json type-strict drift")
    ensure(strict_equal(p5_live["counterfactuals"], cf_arch["counterfactuals"]), "counterfactuals drift")
    ensure(strict_equal(p5_live["audit_gate_scenarios"], cf_arch["audit_gate_scenarios"]), "audit scenarios drift")
    mem_verdict = classify(p5_live["evidence"])
    ensure(disk_verdict == mem_verdict == "AMENDED", f"unexpected verdict: disk={disk_verdict}, mem={mem_verdict}")
    print(f"probe5 PASS: F0..F123 stable | disk verdict == memory verdict == {disk_verdict}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", required=True)
    parser.parse_args()
    try:
        owned = check_custody()
        check_zero_imports()
        check_inventory_and_provenance(owned)
        check_figures()
        check_replay()
    except (AssertionError, ValueError, OSError, KeyError, TypeError, subprocess.SubprocessError) as exc:
        print(f"{INVALID}: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
