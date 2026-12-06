"""X-A3f-U2 Q5: hygiene of quasar c47d25b6 (U2 scope plus the folder-wide checks the gate lists).

  * lineage: required ancestor 70cee3ff, quarantined commits are not ancestors;
  * 9/9 gate pins; strict RFC-8259 JSON (no NaN/Infinity, no duplicate keys, no raw control bytes) for every JSON;
  * banned-token and Director #1238 scans (no environment maps or launch metadata) over every text file;
  * the durable mirror equals the committed tree byte for byte (no extra or missing files);
  * the target's own test_u2_dispersive_bounds.py passes in an isolated `git archive` with -W error;
  * the live U2 test covers the identities, ONE k = 55 polynomial and the mutation (pumice #2936), not all 224.
Run: uv run --isolated --no-project --with mpmath --with sympy --with pytest python q5_hygiene.py
"""
import hashlib
import json
import os
import re
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
GATE = json.loads((HERE / "design_gate.json").read_text())
TGT = GATE["target"]
MIRROR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave25-A3f-graviton-fermion-dispersive-2026-12-04")
BANNED = chr(111) + chr(114) + chr(120)
# a key VALUE, an environment dump, or stored launch metadata (Director #1238); bare deny-list needles are reported apart
SECRET_PAT = re.compile(r"((API_KEY|SECRET|TOKEN)[\"']?\s*[=:]\s*[\"']?[A-Za-z0-9_\-]{16,}"
                        r"|json\.dumps?\(\s*(dict\()?os\.environ|\"env\"\s*:\s*\{|launch_metadata)")
NEEDLE_PAT = re.compile(r"API_KEY")


TOP = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True, text=True).stdout.strip()


def git(*a):
    return subprocess.run(["git", *a], cwd=TOP, capture_output=True)


def strict(raw, name):
    assert not any(b < 0x20 and b not in (9, 10, 13) for b in raw), f"control byte in {name}"

    def bad(c):
        raise ValueError(f"{c} in {name}")

    def nodup(pairs):
        assert len({k for k, _ in pairs}) == len(pairs), f"duplicate key in {name}"
        return dict(pairs)
    json.loads(raw, parse_constant=bad, object_pairs_hook=nodup)
    return True


def main():
    out = {"target_commit": TGT["commit"], "probe": "Q5"}
    out["ancestor_70cee3ff"] = git("merge-base", "--is-ancestor", GATE["lineage"]["required_ancestor"], TGT["commit"]).returncode == 0
    out["quarantine_not_ancestors"] = {q: git("merge-base", "--is-ancestor", q, TGT["commit"]).returncode == 1
                                       for q in GATE["lineage"]["quarantined_non_ancestors"]}
    files = git("ls-tree", "-r", "--name-only", TGT["commit"], TGT["path"]).stdout.decode().split()
    blobs = {f[len(TGT["path"]) + 1:]: git("show", f"{TGT['commit']}:{f}").stdout for f in files}
    out["files_in_tree"] = len(blobs)
    out["pins_9_of_9"] = all(hashlib.sha256(blobs[r]).hexdigest() == h for r, h in TGT["files_sha256"].items())
    js = sorted(r for r in blobs if r.endswith(".json"))
    out["strict_json"] = {r: strict(blobs[r], r) for r in js}
    text = {r: b for r, b in blobs.items() if not r.endswith((".pdf", ".png"))}
    out["banned_token_hits"] = sorted(r for r, b in text.items() if BANNED in b.decode("utf-8", "replace").lower()
                                      or BANNED in r.lower())
    out["director_1238_hits"] = sorted(r for r, b in text.items() if SECRET_PAT.search(b.decode("utf-8", "replace")))
    out["deny_list_needle_files"] = sorted(r for r, b in text.items() if NEEDLE_PAT.search(b.decode("utf-8", "replace")))

    # mirror
    mfiles = {str(p.relative_to(MIRROR)) for p in MIRROR.rglob("*")
              if p.is_file() and "__pycache__" not in p.parts and ".pytest_cache" not in p.parts}
    out["mirror_missing"] = sorted(set(blobs) - mfiles)
    out["mirror_extra"] = sorted(mfiles - set(blobs))
    out["mirror_byte_mismatch"] = sorted(r for r in set(blobs) & mfiles if (MIRROR / r).read_bytes() != blobs[r])
    out["mirror_identical"] = not (out["mirror_missing"] or out["mirror_extra"] or out["mirror_byte_mismatch"])

    # isolated target pytest
    with tempfile.TemporaryDirectory() as td:
        arch = git("archive", "--format=tar", TGT["commit"], TGT["path"]).stdout
        tp = Path(td) / "a.tar"
        tp.write_bytes(arch)
        with tarfile.open(tp) as tf:
            tf.extractall(td, filter="data")
        wd = Path(td) / TGT["path"]
        env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1")
        r = subprocess.run([sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q",
                            "test_u2_dispersive_bounds.py"], cwd=wd, env=env, capture_output=True, text=True)
        tail = r.stdout.strip().splitlines()[-1] if r.stdout.strip() else ""
        out["target_u2_pytest_rc"] = r.returncode
        out["target_u2_pytest_passed"] = int(m.group(1)) if (m := re.search(r"(\d+) passed", tail)) else 0
        out["target_u2_pytest_failed_or_skipped"] = bool(re.search(r"failed|skipped|error", tail))
    src = blobs["test_u2_dispersive_bounds.py"].decode()
    out["target_u2_live_test_scope"] = {
        "build_exact_kernel_poly_calls": src.count("build_exact_kernel_poly("),
        "covers_all_224_live": "range(" in src and "k_max" in src}
    out["Q5_pass"] = bool(out["ancestor_70cee3ff"] and all(out["quarantine_not_ancestors"].values())
                          and out["pins_9_of_9"] and all(out["strict_json"].values())
                          and not out["banned_token_hits"] and not out["director_1238_hits"]
                          and out["mirror_identical"] and out["target_u2_pytest_rc"] == 0
                          and out["target_u2_pytest_passed"] == 1 and not out["target_u2_pytest_failed_or_skipped"])
    (HERE / "q5_results.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(json.dumps(out, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
