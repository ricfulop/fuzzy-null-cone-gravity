"""Verify immutable Task-0 custody and replay the archived Track 3 checks."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import ipaddress
import math
import re
import subprocess
import sys
import xml.etree.ElementTree as ET

from common import HERE, REPO, digest, encode, git
from verdict import DESIGN, INVALID, classify, parse, require

LANE = "exploratory/wave58_einstein_diamond_equivalence_relational"
MIRROR = "artifacts/wave58-einstein-diamond-equivalence-relational-2026-12-10"
BASE = DESIGN["baseline"]
FREEZE = "47216998afad89b08fc7fc7911b34d6ad4b74aba"
FORBIDDEN = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a2850eb7ae417347029945",
    "1f63a926e7cb3d70c21635b74ee96f8847aefbf9",
)
FROZEN = {
    "design_gate.json": "f75956081c7ec4afa453bf65203c3c753e938b17895fa9f49940978105f7919d",
    "verdict.py": "d24290344efebbb535aa690106347fabbbf4e3c88f0986eff3827536ef1c23ad",
    "tests/test_gate.py": "ce61ed87dd04b8fef222b88b6f637109cb6ebea72c36928e7f13393a0e9587a6",
}
INVENTORY_SHA = "daae09ebe76822341301f8a128417578518c514fdb96e01f9101f508ca660c59"
STATES = ("low_spin", "excited", "entangled")
FIGURES = ("diamond_log_response", "lorentz_scaling")
PHYSICS = "exploratory/wave56_audit_x_b2_edge_mode_lorentz/physics.py"


def read(name):
    return parse((HERE / name).read_bytes())


def ancestor(oid, ancestors):
    available = subprocess.run(["git", "cat-file", "-e", oid+"^{commit}"], cwd=REPO,
                               capture_output=True).returncode == 0
    require(available or git("rev-parse", "--is-shallow-repository").strip() == b"false",
            "ancestry indeterminate in shallow repository")
    return oid in ancestors


def tree(commit, folder):
    entries = {}
    for row in git("ls-tree", "-rz", commit, "--", folder).decode().split("\0"):
        if row:
            meta, name = row.split("\t", 1)
            mode, kind, oid = meta.split()
            require((mode, kind) == ("100644", "blob"), f"nonregular git path {name}")
            entries[name.removeprefix(folder+"/")] = oid
    return entries


def clean_text(raw, name):
    forbidden = (bytes((111, 114, 120)), b"/"+b"users/", b"/"+b"home/", b"/"+b"private/var/",
                 b"/"+b"volumes/", b":\\"+b"users\\", chr(0x2013).encode(), chr(0x2014).encode())
    low = raw.lower()
    require(not any(x in low for x in forbidden), f"forbidden text in {name}")
    require(not re.search(rb"chat_[a-z0-9-]{8,}", low), f"private chat identifier in {name}")
    for m in re.finditer(rb"(?<![\w.])(?:\d{1,3}\.){3}\d{1,3}(?![\w.])|(?<![\w:])[0-9a-f:]{3,}(?![\w:])", low):
        candidate = m.group().decode()
        if candidate.count(":") < 2 and "." not in candidate:
            continue
        try:
            ipaddress.ip_address(candidate)
        except ValueError:
            continue
        raise ValueError(f"network address in {name}")


def custody():
    head = git("rev-parse", "HEAD").decode().strip()
    ancestors = set(git("rev-list", head).decode().splitlines())
    require(ancestor(BASE, ancestors), "pinned base missing")
    require(not any(ancestor(oid, ancestors) for oid in FORBIDDEN), "forbidden ancestry")
    expected_freeze = {f"{folder}/{rel}" for folder in (LANE, MIRROR) for rel in FROZEN}
    if ancestor(FREEZE, ancestors):
        require(git("rev-list", "--parents", "-n1", FREEZE).decode().split() == [FREEZE, BASE],
                "Task-0 must descend directly from the base")
        require(set(git("diff", "--no-renames", "--name-only", BASE, FREEZE).decode().splitlines())
                == expected_freeze, "Task-0 path list")
        require(not git("rev-list", "--full-history", f"{FREEZE}..{head}", "--", *sorted(expected_freeze)).strip(),
                "Task-0 paths touched after freeze")
    commits = git("rev-list", "--full-history", f"{BASE}..{head}", "--", LANE, MIRROR).decode().splitlines()
    require(commits, "missing owned changes")
    for commit in commits:
        entries = tree(commit, LANE)
        require(entries == tree(commit, MIRROR), "historical mirror mismatch")
        parents = git("rev-list", "--parents", "-n1", commit).decode().split()[1:]
        if len(parents) == 1:
            touches = git("diff", "--no-renames", "--name-only", parents[0], commit).decode().splitlines()
            require(touches and all(p.startswith((LANE+"/", MIRROR+"/")) for p in touches),
                    f"mixed-scope owned commit {commit}")
        elif not any(entries == tree(parent, LANE) and entries == tree(parent, MIRROR) for parent in parents):
            raise ValueError("merge resolution rewrote owned paths")
        for rel, sha in FROZEN.items():
            if entries:
                require(rel in entries and digest(git("cat-file", "blob", entries[rel])) == sha,
                        f"frozen drift {rel}")
    owned = tree(head, LANE)
    require(bool(owned) and owned == tree(head, MIRROR), "HEAD pair mismatch")
    require(not git("status", "--porcelain", "--", LANE, MIRROR).strip(), "owned working tree dirty")
    for folder in (LANE, MIRROR):
        root = REPO / folder
        actual = set()
        for path in root.rglob("*"):
            rel = path.relative_to(root).as_posix()
            require(not path.is_symlink() and "__pycache__" not in path.parts and path.suffix != ".pyc",
                    f"cache or symlink {rel}")
            if path.is_file():
                actual.add(rel)
                require(rel in owned and path.read_bytes() == git("cat-file", "blob", owned[rel]),
                        f"disk and HEAD differ for {rel}")
                clean_text(rel.encode(), "filename")
                if path.suffix != ".png":
                    clean_text(path.read_bytes(), rel)
        require(actual == set(owned), "untracked, ignored, or missing owned path")
    return set(owned)


def verify_inventory(files):
    path = HERE / "results/inventory.json"
    require(digest(path.read_bytes()) == INVENTORY_SHA, "archive inventory digest")
    digests = parse(path.read_bytes())
    require(type(digests) is dict and digests.keys() == files - {"reproduce.py", "results/inventory.json"},
            "archive inventory coverage")
    for name, expected in digests.items():
        require(type(expected) is str and digest((HERE / name).read_bytes()) == expected,
                f"archive digest {name}")
        if name.endswith(".json"):
            read(name)
    origin = read("inputs/provenance.json")
    require(origin.keys() == {"base", "sha256"} and origin["base"] == BASE, "provenance identity")
    from certify import PIN_PATH
    expected = {PHYSICS, PHYSICS.replace("physics.py", "results/physics.json"), PIN_PATH,
                "paper5/paper5_ncqg.tex", "paper6_finite_lorentz_obstruction/paper6_ncqg.tex"}
    require(origin["sha256"].keys() == expected, "input provenance coverage")
    for name, sha in origin["sha256"].items():
        require(digest(git("show", f"{BASE}:{name}")) == sha, f"git input digest {name}")
    literature = read("inputs/literature.json")
    require(type(literature) is list and len(literature) == 7, "literature inventory")
    require(all(type(x) is dict and x.keys() == {"id", "role"} and
                all(type(v) is str and v for v in x.values()) for x in literature), "literature schema")
    return len(expected)


def compare(actual, archived, path="replay"):
    require(type(actual) is type(archived), f"strict replay type {path}")
    if type(actual) is dict:
        require(actual.keys() == archived.keys(), f"strict replay keys {path}")
        for key in actual:
            compare(actual[key], archived[key], path+"."+key)
    elif type(actual) is list:
        require(len(actual) == len(archived), f"replay length {path}")
        for i, (a, b) in enumerate(zip(actual, archived)):
            compare(a, b, f"{path}[{i}]")
    elif type(actual) is float:
        require(math.isclose(actual, archived, rel_tol=1e-5, abs_tol=2e-8), f"numeric replay {path}")
    else:
        require(actual == archived, f"replay value {path}")


def build_evidence(diamond, lorentz):
    b = next(r for r in lorentz["grid"] if (r["K"], r["A"]) == (128, 2**23))["modes"]
    paper = git("show", f"{BASE}:paper5/paper5_ncqg.tex").decode()
    regulators = all(label in paper for label in (
        "R1 & Paper I coefficient Galerkin", "R2 & Paper II binary Gaunt",
        "R3 & Renormalization scale", "R4 & Cavity representation level",
    ))
    require(lorentz["reference_error"] < 1e-7 and lorentz["fiber"]["intertwiner"] == 0.0
            and lorentz["scalar_witness"]["adjoint_residual"] < 1e-12
            and lorentz["scalar_witness"]["operator"] == 1.0, "calibration or lift failed")
    require(all(len(x["relations"]) == 15 and len(x["mixed"]) == 3 for row in lorentz["grid"]
                for modes in row["modes"].values() for x in modes.values()), "relation census")
    return dict(schema=DESIGN["schema"], revision=DESIGN["revision"], track=DESIGN["track"],
                diamond=dict(local_derivation=diamond["leading_verified"] and diamond["bianchi_coefficient"] == "1/4",
                             exact_finite_variation=diamond["exact_microscopic_variation_available"],
                             microscopic_tidal_correction=diamond["tidal_tensor_determined"],
                             independent_regulators=regulators),
                boost=dict(slab_dimension=lorentz["slab"]["dimension"],
                           hard_baseline=max(b["hard"]["low_spin"]["relations"]),
                           scalar_floor=lorentz["scalar_floor"],
                           constraint_defect=lorentz["fiber"]["constraint"],
                           adjoint_defect=max(b[k][s]["adjoint"] for k in b for s in STATES),
                           nontrivial=all(b[k][s]["boost_action"] > 1.0 for k in b for s in STATES),
                           **{k: {s: max(b[k][s]["relations"]) for s in STATES}
                              for k in ("faithful", "tapered", "factorized")}))


def figure_audit():
    from PIL import Image
    root = HERE / "figures"
    rows = {}
    for name in FIGURES:
        pdf, svg, png = (root / (name+"."+ext) for ext in ("pdf", "svg", "png"))
        fonts = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
        require(fonts and all(re.fullmatch(r"(?:[A-Z]{6}\+)?Arial(?:MT)?", f.split()[0])
                              and f.split()[-5] == "yes" for f in fonts), f"Arial embedding {name}")
        images = subprocess.check_output(["pdfimages", "-list", str(pdf)], text=True).splitlines()
        require(len(images) == 2, f"PDF raster {name}")
        clean_text(subprocess.check_output(["pdftotext", str(pdf), "-"]), name+" PDF extraction")
        tree_root = ET.parse(svg).getroot()
        elements = list(tree_root.iter())
        require(not any(e.tag.rsplit("}", 1)[-1] in ("image", "foreignObject") for e in elements),
                f"SVG raster {name}")
        text = [e for e in elements if e.tag.endswith(("}text", "}tspan")) and (e.text or "").strip()]
        require(text and all(re.findall(r"font-family:\s*([^;]+)", e.attrib.get("style", ""))
                             == ["'Arial'"] for e in text), f"SVG fonts {name}")
        with Image.open(png) as im:
            require(im.format == "PNG" and all(abs(d-300) < .05 for d in im.info["dpi"])
                    and len(im.info["dpi"]) == 2, f"PNG preview {name}")
            rows[name] = dict(pdf_fonts=["Arial"], pdf_rasters=0, svg_rasters=0, dpi=300,
                              pixels=list(im.size), svg_text_count=len(text))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", required=True, action="store_true", help="read-only revalidation")
    parser.parse_args()
    try:
        raw = (HERE / "results/evidence.json").read_bytes()
        label = classify(raw)
        require(label != INVALID, "archived evidence rejected by frozen gate")
        owned = custody()
        input_count = verify_inventory(owned)
        archived = read("results/verdict.json")
        require(archived == {"evidence_sha256": digest(raw), "verdict": label}, "verdict archive")
        from certify import checked_pins, lean_audit
        import diamond
        import lorentz
        with ThreadPoolExecutor(max_workers=2) as pool:
            lean_future = pool.submit(lean_audit)
            pin_future = pool.submit(checked_pins)
            d = diamond.compute()
            b = lorentz.compute(lorentz.reference(BASE, PHYSICS))
            compare(d, read("results/diamond.json"), "diamond")
            compare(b, read("results/lorentz.json"), "lorentz")
            diagnostics = lorentz.diagnostics(lorentz.reference(BASE, PHYSICS), b)
            compare(diagnostics, read("results/diagnostics.json"), "diagnostics")
            require(diagnostics["signed_chart"]["roundtrip_error"] == 0.0
                    and diagnostics["signed_chart"]["xy_pullback_error"] == 0.0
                    and diagnostics["taper_on_edge"]["rotation_commutator"] < 1e-12
                    and diagnostics["taper_on_edge"]["boost_commutator"] > 1.0,
                    "coordinate or taper witness")
            compare(build_evidence(d, b), parse(raw), "evidence")
            lean = lean_future.result()
            pins = pin_future.result()
        require(encode(lean) == encode(read("results/lean.json")), "Lean archive drift")
        require(encode(pins) == encode(read("results/pins.json")), "pin archive drift")
        require(encode(figure_audit()) == encode(read("results/figures.json")), "figure archive drift")
        print(f"{label} | {len(owned)} owned files | {input_count} base inputs | "
              f"{len(lean['universal_theorems'])} Lean theorems, {len(lean['mutations_killed'])} mutations killed | "
              f"{len(pins['records'])} live pins, {pins['declaration_count']} declarations, 0 writes | 2 figures")
    except (ValueError, OSError, KeyError, TypeError, subprocess.SubprocessError) as exc:
        print(f"{INVALID}: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
