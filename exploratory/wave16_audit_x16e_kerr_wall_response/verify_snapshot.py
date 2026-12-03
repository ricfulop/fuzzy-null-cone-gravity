"""Run Track 16E's own test suite against a pinned, disposable Git archive."""
import argparse
import ast
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

COMMIT = "7ae8031a5e100f925038c4944a8cf8ba3e92a8ed"
INTERMEDIATE = "6cc111e3f38354f4145a24c69f1e7b0ac3544b08"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
TRACK = "exploratory/wave16_track16e_kerr_wall_response"
LEAN = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
ENV = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
           TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")
DATA_MUTATIONS = [
    ("data/qnm_validation.json", ("rows", 0, "rel_err"), .01, "reject a false reported residual"),
    ("data/bh_grid_a0p79.json", ("rows", 20, "greybody"), 0.5, "test a corrupt underlying scattering row"),
    ("data/wall_checks.json", ("paley_wiener", "max_abs_modulus_diff_C_vs_boltzmann_on_pm3p4"),
     .25, "reject an incorrect reported thermal mismatch"),
    ("echo_template.json", ("remnants", "GW190519_153544", "M_detector_Msun"), 210.0,
     "test a corrupt underlying remnant mass"),
    ("data/eps_scan.json", ("GW150914", "rows", 0, "phase_rad"), 0.0, "test a corrupt underlying phase"),
]


def run(command, cwd):
    return subprocess.run(command, cwd=cwd, env=ENV, text=True, capture_output=True)


def pytest(track):
    import sys

    outcome = run([sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v",
                   "test_wave16_track16e.py"], track)
    aggregate = {}
    for state in ("passed", "failed", "skipped", "warning", "error"):
        matched = re.search(rf"\b(\d+) {state}s?\b", outcome.stdout.splitlines()[-1])
        aggregate[state] = int(matched[1]) if matched else 0
    return {"returncode": outcome.returncode, **aggregate,
            "failures": re.findall(r"^FAILED (.*)$", outcome.stdout, flags=re.M)}


def audit(repo, mirror):
    with tempfile.TemporaryDirectory(prefix="audit-16e-archive-") as directory:
        scratch = Path(directory)
        tarball = subprocess.check_output(["git", "archive", COMMIT, "--", TRACK], cwd=repo)
        subprocess.run(["tar", "-xf", "-", "-C", directory], input=tarball, check=True)
        track = scratch/TRACK
        archive_paths = sorted(p.relative_to(track) for p in track.rglob("*") if p.is_file())
        mirror_mismatches = [str(p) for p in archive_paths
                             if not (mirror/p).is_file() or (track/p).read_bytes() != (mirror/p).read_bytes()]
        logs = {str(p.relative_to(mirror)): hashlib.sha256(p.read_bytes()).hexdigest()
                for p in sorted(mirror.rglob("*.log"))}
        pytest_baseline = pytest(track)
        if pytest_baseline["returncode"] != 0:
            raise RuntimeError(pytest_baseline)
        flux_script = """
import json
import exterior_grid
points = [(a, w) for a in (.69, .79) for w in (.12, .44, .60)]
print(json.dumps([{
    "a": a, "Momega": w, **{k: row[k] for k in ("greybody", "cons_bh", "cons_inf", "wronskian_mismatch")}
} for a, w in points for row in (exterior_grid.teukolsky_row(a, w),)], allow_nan=False))
"""
        flux_replay = run([os.sys.executable, "-c", flux_script], track)
        flux_replay.check_returncode()
        source = track/"lean/Track16E.lean"
        lean_output = run([str(LEAN), "-DwarningAsError=true", str(source)], track)
        axioms = sorted({name for row in lean_output.stdout.splitlines()
                         for name in re.findall(r"\[([^\]]*)\]", row)
                         for name in name.split(", ")})
        mutation_driver = run([os.sys.executable, "lean_mutations.py"], track)
        mutation_driver.check_returncode()
        lean = json.loads(mutation_driver.stdout)
        lean.update({"compiler": run([str(LEAN), "--version"], track).stdout.strip(),
                     "returncode": lean_output.returncode, "axioms_observed": axioms,
                     "explicit_imports": re.findall(r"^import (.*)$", source.read_text(), re.M)})
        mutations = []
        for relative, keys, bad_value, purpose in DATA_MUTATIONS:
            file = track/relative
            original = file.read_bytes()
            doc = json.loads(original)
            leaf = doc
            for key in keys[:-1]:
                leaf = leaf[key]
            old_value = leaf[keys[-1]]
            leaf[keys[-1]] = bad_value
            try:
                file.write_text(json.dumps(doc, allow_nan=False))
                observed = pytest(track)
            finally:
                file.write_bytes(original)
            mutations.append({"file": relative, "keys": keys, "before": old_value, "after": bad_value,
                              "purpose": purpose, "caught": bool(observed["failed"]), **observed})
            print(relative, "caught" if observed["failed"] else "missed", flush=True)
        modules = set()
        for path in track.glob("*.py"):
            for node in ast.walk(ast.parse(path.read_text())):
                if isinstance(node, ast.Import):
                    modules.update(alias.name for alias in node.names)
                if isinstance(node, ast.ImportFrom):
                    modules.add(node.module)

    def git(*args):
        return run(["git", *args], repo)

    def numeric_payload(value):
        if isinstance(value, dict):
            return {key: numeric_payload(item) for key, item in value.items()}
        if isinstance(value, list):
            return [numeric_payload(item) for item in value]
        return value if isinstance(value, (int, float)) else None

    templates = [json.loads(git("show", f"{ref}:{TRACK}/echo_template.json").stdout)
                 for ref in (INTERMEDIATE, COMMIT)]
    same_template_numbers = numeric_payload(templates[0]) == numeric_payload(templates[1])

    hashes = {}
    for ref in (BASE, INTERMEDIATE, COMMIT, "HEAD"):
        hashes[ref] = git("merge-base", "--is-ancestor", "c3c4dca", ref).returncode
    track_commits = [COMMIT, INTERMEDIATE]
    parent_chain = {version: git("show", "-s", "--format=%P", version).stdout.strip()
                    for version in track_commits}
    forbidden_blobs = set()
    for rev in ("a0a5f68", "research/wave14-gate5-6-ikkt-cosmology-2026-12-02"):
        catalog = git("ls-tree", "-r", rev)
        catalog.check_returncode()
        for line in catalog.stdout.splitlines():
            metadata, _, path = line.partition("\t")
            if Path(path).suffix == ".py" and re.search(r"kerr|teukolsky|echo", Path(path).name):
                forbidden_blobs.add(metadata.split()[2])
    catalog = git("ls-tree", "-r", COMMIT, "--", TRACK).stdout
    overlaps = [line.split("\t")[1] for line in catalog.splitlines()
                if line.split()[2] in forbidden_blobs]
    return {"track_commit": COMMIT, "archive_files": len(archive_paths),
            "track_mirror_mismatches_excluding_untracked": mirror_mismatches, "untracked_log_sha256": logs,
            "parent_chain": parent_chain, "quarantine_ancestor_exit_codes": hashes,
            "imports": sorted(modules), "tracked_kerr_blob_overlap": overlaps,
            "same_template_numeric_payload": same_template_numbers,
            "track_pytest": pytest_baseline, "track_lean": lean,
            "track_flux_replay": json.loads(flux_replay.stdout), "data_mutations": mutations}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirror", type=Path)
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    output = audit(here.parent.parent, args.mirror)
    (here/"verification.json").write_text(json.dumps(output, indent=2, allow_nan=False)+"\n")
