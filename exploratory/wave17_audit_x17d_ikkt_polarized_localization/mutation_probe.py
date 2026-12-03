"""X17D Probe 2: common-mode mutation injection into a COPY of Track 17D's code.

For each mutation, extract 17D's folder from commit 7b7c4ac (git archive, read-only),
apply one exact textual edit to the copy's localization.py, rerun 17D's own real
quadratures (both rules), N = 2 anchors and exact residues in a child process, and
record which detectors fire:
  D1  17D's own two-rule agreement (PASS threshold 1%, and a tight 1e-6 view),
  D2  17D's N = 2 anchors (T1-T5 plus the irreducible-coefficient rows),
  D3  17D's exact residue totals (10/9, 21/16) and published N = 3 sectors,
  D4  this audit's independent trapezoid table (results/trapezoid.json), 1e-6.
Writes results/mutations.json.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tarfile
import io
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))

def load_json(path):
    with open(path) as fh:
        return json.load(fh)

COMMIT = "7b7c4ac1a5a345471edb6777768ae80fc818e019"
FOLDER = "exploratory/wave17_track17d_ikkt_polarized_localization"

MUTATIONS = {
    "M0_baseline": [],
    "M1_J_range_upper_plus1_shared": [
        ("return range(abs(a - b), a + b - 1, 2)", "return range(abs(a - b), a + b + 1, 2)")],
    "M2_exponent_swap_3_1": [
        ("        value *= ((x2 + (j3 + 2)**2) / (x2 + (j3 + 1)**2))**3\n"
         "        value *= (x2 + j3**2) / (x2 + (j3 + 3)**2)",
         "        value *= ((x2 + (j3 + 2)**2) / (x2 + (j3 + 1)**2))\n"
         "        value *= ((x2 + j3**2) / (x2 + (j3 + 3)**2))**3")],
    "M3_h_without_1_over_a": [
        ("prod(((3 * j + 2) / (3 * j + 1)) ** 3 for j in range(1, a)) / a",
         "prod(((3 * j + 2) / (3 * j + 1)) ** 3 for j in range(1, a))")],
    "M4_kfactorial_for_prod_n_factorial_in_coefficient": [
        ("return classical * self_factors / symmetry(sizes) * (4 / (3 * pi)) ** (len(sizes) - 1)",
         "return classical * self_factors / factorial(len(sizes)) * (4 / (3 * pi)) ** (len(sizes) - 1)")],
    "M5_jacobian_8_once_not_per_modulus": [
        ("return classical * self_factors / symmetry(sizes) * (4 / (3 * pi)) ** (len(sizes) - 1)",
         "return classical * self_factors / symmetry(sizes) * (4 / (3 * pi)) ** (len(sizes) - 1)"
         " * 8 ** max(len(sizes) - 2, 0)")],
    "M6_chamber_reflection_factor_dropped": [
        ("reflection = 1 if ordering == ordering[::-1] else 2", "reflection = 1")],
    "M7_pair_uses_2J_for_J": [
        ("j3 = 1.5 * twice_j", "j3 = 3 * twice_j")],
    "M8_Q_weight_mean_not_product": [
        ("sizes[i]*sizes[j]/n)", "(sizes[i]+sizes[j])/2/n)")],
}


def extract(dst):
    top = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True, text=True,
                         check=True).stdout.strip()
    blob = subprocess.run(["git", "archive", COMMIT, FOLDER], cwd=top, capture_output=True, check=True).stdout
    with tarfile.open(fileobj=io.BytesIO(blob)) as tar:
        tar.extractall(dst, filter="data")
    return os.path.join(dst, FOLDER)


CHILD_TIMEOUT_S = 300  # wall-clock limit per mutated copy; completed stages are still read


def detectors(r, my_tot, my_sec):
    """Detector table from a (possibly partial) child JSON."""
    out = {"stages_done": r.get("stages_done", [])}
    caught = []
    if "anchors" in r:
        out["D2_anchor_passed"] = r["anchors"]["passed"]
        out["D2_anchor_max_rel_err"] = r["anchors"]["max_relative_error"]
        caught.append(not r["anchors"]["passed"])
    if "real" in r["stages_done"]:
        d1_gap = max(max(x["Z_gap"], x["trphi2_gap"]) for x in r["real"])
        d4 = 0.0
        for x in r["real"]:
            t = my_tot[(x["N"], x["omega"])]
            d4 = max(d4, abs(x["Z_gauss_over_base"] / t["Z_SU_over_PN"] - 1),
                     abs(x["trphi2_gauss"] / t["trphi2_SU"] - 1))
        d4_sector = max(abs(s["z_gauss"] / my_sec[(s["N"], s["omega"], s["sector"])]["z"] - 1)
                        for s in r["sectors"])
        out.update({"D1_two_rule_max_gap": d1_gap, "D1_flags_at_1pct": d1_gap > 0.01,
                    "D1_flags_at_1e-6": d1_gap > 1e-6, "D4_max_rel_dev_totals_vs_audit": d4,
                    "D4_max_rel_dev_sectors_vs_audit": d4_sector, "D4_flags_at_1e-6": d4_sector > 1e-6})
        caught.append(d1_gap > 0.01)
    res = r.get("residues", {})
    if "residues_N3" in r["stages_done"]:
        out["D3_N3_pass"] = res["3"]["signed_gap"] == "0" and res["published_N3_equal"]
        out["D3_N3_total"] = res["3"]["total"]
        caught.append(not out["D3_N3_pass"])
    if "residues_N4" in r["stages_done"]:
        out["D3_N4_pass"] = res["4"]["signed_gap"] == "0"
        out["D3_N4_total"] = res["4"]["total"]
        caught.append(not out["D3_N4_pass"])
    out["caught_by_17D_independent_checks"] = any(caught)
    return out


def main(only=None):
    mine = load_json(os.path.join(HERE, "results", "trapezoid.json"))
    my_tot = {(t["N"], t["omega"]): t for t in mine["totals"]}
    my_sec = {(s["N"], s["omega"], s["sector"]): s for s in mine["sectors"]}
    base_dir = os.environ.get("X17D_TMP") or tempfile.mkdtemp(prefix="x17d_mut_")
    out_path = os.path.join(HERE, "results", "mutations.json")
    previous = load_json(out_path)["results"] if (only and os.path.exists(out_path)) else {}
    results = dict(previous)
    for name, edits in MUTATIONS.items():
        if only and name not in only:
            continue
        work = os.path.join(base_dir, name + "_v2")
        os.makedirs(work, exist_ok=True)
        copy = extract(work)
        path = os.path.join(copy, "localization.py")
        src = open(path).read()
        for old, new in edits:
            assert src.count(old) == 1, (name, old)
            src = src.replace(old, new)
        open(path, "w").write(src)
        out_json = os.path.join(work, "child.json")
        env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
        timed_out = False
        try:
            proc = subprocess.run([sys.executable, "-I", os.path.join(HERE, "mutation_child.py"), copy, out_json],
                                  capture_output=True, text=True, env=env, timeout=CHILD_TIMEOUT_S)
            err = proc.stderr[-2000:] if proc.returncode else ""
        except subprocess.TimeoutExpired:
            timed_out, err = True, ""
        if not os.path.exists(out_json):
            results[name] = {"error": err, "timed_out": timed_out, "stages_done": []}
            continue
        results[name] = detectors(load_json(out_json), my_tot, my_sec)
        results[name]["timed_out_after_s"] = CHILD_TIMEOUT_S if timed_out else None
        if err:
            results[name]["error"] = err
        print(name, json.dumps(results[name]), flush=True)
    with open(out_path, "w") as fh:
        json.dump({"commit": COMMIT, "child_timeout_s": CHILD_TIMEOUT_S,
                   "mutations": {k: [list(e) for e in v] for k, v in MUTATIONS.items()},
                   "results": results}, fh, indent=1, allow_nan=False)


if __name__ == "__main__":
    main(only=set(sys.argv[1:]) or None)
