"""Portable local replay of the W49 lane: Spark custody, spot replays, the frozen verdict, Lean source and figures.

    python3 -B reproduce.py            write results/verdict.json, results/replay.json and the figures
    python3 -B reproduce.py --check    re-verify custody, re-run the spot replays, byte-check verdict, Lean source, figures

It never launches remote compute.  Custody: the Spark ledger must pass the frozen reducer's check_ledger and the harvest
record.  Spot replays: W1 and W4 are recomputed in full; W3 recomputes its single, alpha and dynamical parts and the
exchange rows at areas 2^7..2^9; W2 recomputes its common part and the gamma = 1/4, omega-argument profiles (the only
ones with natural rho-matched roots).  Each replay is compared leaf by leaf with the Spark JSON under the tolerance
policy in TOLERANCES; any structural difference or out-of-tolerance leaf fails.  The verdict is produced by the
unchanged verdict.py.  --skip-figures skips the figure step; --skip-replay skips the spot replays.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import os
import re
import sys
from pathlib import Path

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
             "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_var] = "4"

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
RESULTS = HERE / "results"

# Tolerance policy (absolute tolerance on roundoff-level residuals, relative tolerance on physical numbers, a looser
# relative-or-absolute tolerance on Nelder-Mead outputs whose path can move with last-bit differences between BLAS
# builds).  A key is classified by the last path component.  The W4 z_init sensitivity (max_rel_E_diff_z_init_1e5,
# about 1e-13) and the W1 margin differences against the pinned W48 values are themselves differences of two computed
# numbers, so they take the absolute roundoff tolerance; a relative test on a 1e-13 number would compare noise with noise.
ROUNDOFF_KEY = re.compile(r"(residual|defect|eps_ir|unitar|rel_diff|rel_dev|rel_err|rel_E_diff|margin_diff|imag|herm|asym)",
                          re.I)
OPTIMIZER_KEY = re.compile(r"^(delta_chi2|chi2|chi2_min|q0|Om|om|h|theta|w0|wa|best_.*|t_turn_minus_t0_H0|phi_turn_over_MP)$")
TOLERANCES = {"roundoff_abs": 1e-8, "physical_rel": 1e-6, "optimizer_rel_or_abs": 1e-4}
W3_REPLAY_AREAS = (2 ** 7, 2 ** 8, 2 ** 9)
# Added after the first replay against the Spark results flagged three leaves (decision D15).  The Weyl zero-mode
# residuals are normalised by ||K||_2 (bounded by 1 and analytically zero for WTDiff), so their min/max summaries,
# whose own key is only 'min' or 'max', take the absolute roundoff tolerance by path.  The crunch-field turnaround
# time and field value (in OPTIMIZER_KEY) are functions of the fitted slope and are event-located at H = 0, where
# E = sqrt(E^2) leaves the step control a noise floor of a few 1e-6 relative.
ROUNDOFF_PATH = re.compile(r"\.weyl_zero_mode_residual\.")


def load_module(name: str):
    spec = importlib.util.spec_from_file_location(f"w49_{name}", HERE / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def strict_json(path: Path):
    def reject(token):
        raise ValueError(f"non-finite constant {token} in {path.name}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=reject)


class Comparison:
    """Leaf-by-leaf comparison of a local replay with the Spark JSON."""

    def __init__(self):
        self.leaves = 0
        self.max_rel = 0.0
        self.max_roundoff_abs = 0.0
        self.max_optimizer = 0.0
        self.failures: list = []

    def walk(self, a, b, path: str):
        key = path.rsplit(".", 1)[-1].split("[", 1)[0]
        if isinstance(a, dict) and isinstance(b, dict):
            if sorted(a) != sorted(b):
                self.failures.append(f"{path}: keys {sorted(set(a) ^ set(b))}")
                return
            for k in a:
                self.walk(a[k], b[k], f"{path}.{k}")
        elif isinstance(a, list) and isinstance(b, list):
            if len(a) != len(b):
                self.failures.append(f"{path}: length {len(a)} vs {len(b)}")
                return
            for i, (x, y) in enumerate(zip(a, b)):
                self.walk(x, y, f"{path}[{i}]")
        elif isinstance(a, bool) or isinstance(b, bool) or a is None or b is None or isinstance(a, str):
            if a != b:
                self.failures.append(f"{path}: {a!r} vs {b!r}")
        elif isinstance(a, (int, float)) and isinstance(b, (int, float)):
            self.leaves += 1
            if not (math.isfinite(a) and math.isfinite(b)):
                self.failures.append(f"{path}: non-finite {a} {b}")
                return
            diff = abs(a - b)
            scale = max(abs(a), abs(b))
            if ROUNDOFF_KEY.search(key) or ROUNDOFF_PATH.search(path):
                self.max_roundoff_abs = max(self.max_roundoff_abs, diff)
                ok = diff <= TOLERANCES["roundoff_abs"]
            elif OPTIMIZER_KEY.match(key):
                rel = diff / scale if scale > 0 else 0.0
                self.max_optimizer = max(self.max_optimizer, min(rel, diff))
                ok = min(rel, diff) <= TOLERANCES["optimizer_rel_or_abs"]
            else:
                rel = diff / scale if scale > 0 else 0.0
                self.max_rel = max(self.max_rel, rel)
                ok = rel <= TOLERANCES["physical_rel"]
            if not ok:
                self.failures.append(f"{path}: {a!r} vs {b!r}")
        else:
            self.failures.append(f"{path}: type {type(a).__name__} vs {type(b).__name__}")

    def summary(self, what: list) -> dict:
        return {"replayed": what, "numeric_leaves": self.leaves, "max_rel_diff_physical": self.max_rel,
                "max_abs_diff_roundoff": self.max_roundoff_abs, "max_diff_optimizer": self.max_optimizer,
                "failures": self.failures[:20], "n_failures": len(self.failures)}


def quiet(*_args, **_kwargs):
    return None


def replay_w1(spark: dict) -> dict:
    mod = load_module("w1_unimodular")
    cmp = Comparison()
    cmp.walk(json.loads(json.dumps(mod.run("full", progress=quiet))), spark, "w1")
    return cmp.summary(mod.parts("full"))


def replay_w4(spark: dict) -> dict:
    mod = load_module("w4_sequester")
    cmp = Comparison()
    cmp.walk(json.loads(json.dumps(mod.run("full", progress=quiet))), spark, "w4")
    return cmp.summary(mod.parts("full"))


def replay_w3(spark: dict) -> dict:
    mod = load_module("w3_p3d_ramp")
    cmp = Comparison()
    sorters = {"single": mod._sort_single, "alpha": mod._sort_alpha, "dynamical": mod._sort_dynamical}
    for part, sort in sorters.items():
        local = json.loads(json.dumps(sort(mod.run_part(part, "full", progress=quiet)[part])))
        cmp.walk(local, spark[part], f"w3.{part}")
    rows = {(r["area"], r["shells"], r["delta"], r["product"]): r for r in spark["exchange"]}
    n_rows = 0
    for area in W3_REPLAY_AREAS:
        for product in ("gf", "gg"):
            for shells, delta in mod.exchange_configs():
                key = (area, shells, delta, product)
                if key not in rows:
                    cmp.failures.append(f"w3.exchange: Spark row {key} missing")
                    continue
                local = json.loads(json.dumps(mod.exchange_row(area, shells, delta, product)))
                cmp.walk(local, rows[key], f"w3.exchange{list(key)}")
                n_rows += 1
    return cmp.summary(list(sorters) + [f"exchange rows at areas {list(W3_REPLAY_AREAS)} ({n_rows} rows)"])


def replay_w2(spark: dict) -> dict:
    mod = load_module("w2_ckn_regulator")
    cmp = Comparison()
    common = mod.run_part("common", "full", progress=quiet)
    chi2_cpl = common["controls"]["chi2_cpl_ref"]
    local = json.loads(json.dumps({"t4": common["t4"], "controls": dict(common["controls"]),
                                   "obstruction_bounds": common["obstruction_bounds"]}))
    cmp.walk(local, {k: spark[k] for k in ("t4", "controls", "obstruction_bounds")}, "w2.common")
    by_key = {(p["class"], p["shape"], p["argument"], p["gamma"], p["dof"]): p for p in spark["profiles"]}
    tn = json.loads(json.dumps(mod._finalize_profile(common["trace_norm_profile"], chi2_cpl)))
    tkey = (tn["class"], tn["shape"], tn["argument"], tn["gamma"], tn["dof"])
    cmp.walk(tn, by_key.get(tkey), f"w2.profile{list(tkey)}")
    replayed = ["common"]
    for part in mod.parts("full")[1:]:
        if "-omega-g0-" not in part:
            continue
        res = mod.run_part(part, "full", progress=quiet)
        for prof in res["profiles"]:
            fin = json.loads(json.dumps(mod._finalize_profile(prof, chi2_cpl)))
            key = (fin["class"], fin["shape"], fin["argument"], fin["gamma"], fin["dof"])
            cmp.walk(fin, by_key.get(key), f"w2.profile{list(key)}")
        replayed.append(part)
    return cmp.summary(replayed)


def custody(gate: dict, verdict_mod) -> dict:
    ledger = strict_json(RESULTS / "spark_ledger.json")
    paths = {k: RESULTS / Path(gate["results_files"][k]).name for k in ("w1", "w2", "w3", "w4")}
    checked = verdict_mod.check_ledger(ledger, paths, gate)
    harvest = ledger.get("harvest") or {}
    need = ("raw_log_sha256", "raw_log_bytes", "chunk_counts")
    if ledger.get("mode") != "full" or ledger.get("errors") or any(k not in harvest for k in need):
        raise RuntimeError("Spark ledger lacks the full-mode harvest record")
    return {**checked, "mode": ledger["mode"], "raw_log_sha256": harvest["raw_log_sha256"],
            "results_sha256": dict(sorted(ledger["file_sha256"].items()))}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--skip-replay", action="store_true")
    ap.add_argument("--skip-figures", action="store_true")
    args = ap.parse_args(argv)
    verdict_mod = load_module("verdict")
    gate = verdict_mod.load_gate()
    record = {"custody": custody(gate, verdict_mod)}
    print("custody ok:", record["custody"]["host"], record["custody"]["arch"])

    failures = []
    if not args.skip_replay:
        spark = {k: strict_json(RESULTS / Path(gate["results_files"][k]).name) for k in ("w1", "w2", "w3", "w4")}
        replays = {}
        for mech, fn in (("w1", replay_w1), ("w4", replay_w4), ("w3", replay_w3), ("w2", replay_w2)):
            replays[mech] = fn(spark[mech])
            r = replays[mech]
            print(f"replay {mech}: {r['numeric_leaves']} leaves, max rel {r['max_rel_diff_physical']:.2e}, "
                  f"roundoff {r['max_abs_diff_roundoff']:.2e}, optimizer {r['max_diff_optimizer']:.2e}, "
                  f"{r['n_failures']} failures")
            failures += [f"{mech}: {f}" for f in r["failures"]]
        record["replays"] = replays
        record["tolerances"] = TOLERANCES
        record["replay_ok"] = not failures

    verdict_text = verdict_mod.dumps(verdict_mod.evaluate(RESULTS))
    outputs = {RESULTS / "verdict.json": verdict_text.encode("utf-8")}
    make_lean = load_module("make_lean")
    outputs[make_lean.OUT] = make_lean.generate().encode("utf-8")
    if not args.skip_figures:
        figures = load_module("make_figures")
        for rel, data in figures.render_all(RESULTS).items():
            outputs[HERE / rel] = data

    mismatched = []
    for path, data in outputs.items():
        if args.check:
            if not path.is_file() or path.read_bytes() != data:
                mismatched.append(str(path.relative_to(HERE)))
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
    if not args.check and not args.skip_replay:
        # The replay record is rewritten on every full write; --check re-runs the replays instead of byte-comparing it,
        # because BLAS builds differ in the last bits.
        (RESULTS / "replay.json").write_text(json.dumps(record, indent=2, sort_keys=True, allow_nan=False) + "\n",
                                             encoding="utf-8")
    verdict = json.loads(verdict_text)
    print(f"verdict {verdict['overall']} labels {verdict.get('labels')}")
    if mismatched or failures:
        for m in mismatched:
            print("byte mismatch:", m)
        for f in failures[:40]:
            print("replay failure:", f)
        return 1
    print("reproduce", "check PASS" if args.check else "written")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
