"""Static checks of the patched gate against the pinned W26-1R gate (2d7ad976).

  * P.math_path_ast_identical: every name the design gate lists in must_be_ast_identical_to_pinned
    has the same AST in both gates, and the evaluator's statements from the M_eff assignment to the
    final return match the pinned evaluator after exactly two Gt -> GtE replacements in the two
    product-term guards;
  * P.bounds_pinned_eef277c3: the BOUNDS_SHA256 constant, the lane copy of gate_bounds.json, the
    target blob and the loaded bounds all carry eef277c3..., and a changed byte or a missing file
    gives a structured rejection;
  * P.float_conversions_bounded: for every margin, sum |c_t| * 10^300 plus a bound on its constant
    and logarithmic part stays below the largest finite double;
  * results/gate_patch.diff: the unified diff from the pinned gate to the patched gate.

    python static_checks.py          write results/static_checks.json and results/gate_patch.diff
    python static_checks.py --check  exit 1 if either output differs from the committed copy
"""
from __future__ import annotations

import ast
import difflib
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True
LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import w43_common as W  # noqa: E402

OUT = W.RESULTS / "static_checks.json"
DIFF = W.RESULTS / "gate_patch.diff"
FLOAT_MAX = Q((2 ** 53 - 1) * 2 ** 971)          # the largest finite IEEE-754 double, exactly
LOG_INV_EPS_BOUND = 2500                           # log(1/eps) for any admissible eps >= 1e-1064
BASE = {"M_s": 10 ** 4, "M_KK": 10 ** 5, "g_2": 0, "f_2": 0, "g_3": 0, "beta": 0, "c_R2": 0, "c_hpsi": 0,
        "units": "dimensionless_M"}


def top_level(tree: ast.Module) -> dict[str, ast.AST]:
    out: dict[str, ast.AST] = {}
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            out[node.name] = node
        elif isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            out[node.targets[0].id] = node
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            out[node.target.id] = node
    return out


def _tail(fn: ast.FunctionDef) -> list[ast.stmt]:
    for i, stmt in enumerate(fn.body):
        if isinstance(stmt, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "M_eff" for t in stmt.targets):
            return fn.body[i:]
    raise ValueError("no M_eff assignment")


class _GuardFlip(ast.NodeTransformer):
    """Replace Gt by GtE in comparisons `abs(v) > TERM_MAGNITUDE_MAX`."""

    def __init__(self) -> None:
        self.count = 0

    def visit_Compare(self, node: ast.Compare) -> ast.AST:
        self.generic_visit(node)
        if (len(node.ops) == 1 and isinstance(node.ops[0], ast.Gt) and isinstance(node.comparators[0], ast.Name)
                and node.comparators[0].id == "TERM_MAGNITUDE_MAX" and isinstance(node.left, ast.Call)
                and isinstance(node.left.func, ast.Name) and node.left.func.id == "abs"):
            node.ops = [ast.GtE()]
            self.count += 1
        return node


def ast_checks(orig_src: str, patched_src: str, names: list[str]) -> dict[str, Any]:
    t_orig, t_new = ast.parse(orig_src), ast.parse(patched_src)
    d_orig, d_new = top_level(t_orig), top_level(t_new)
    per_name = {n: (n in d_orig and n in d_new and ast.dump(d_orig[n]) == ast.dump(d_new[n])) for n in names}
    flip = _GuardFlip()
    orig_tail = [flip.visit(s) for s in _tail(d_orig["evaluate_uv_vacuum"])]
    new_tail = _tail(d_new["_evaluate"])
    tail_ok = flip.count == 2 and [ast.dump(s) for s in orig_tail] == [ast.dump(s) for s in new_tail]
    changed = sorted(n for n in set(d_orig) & set(d_new) if ast.dump(d_orig[n]) != ast.dump(d_new[n]))
    return {
        "names_checked": len(names),
        "names_identical": sum(per_name.values()),
        "names_not_identical": sorted(n for n, ok in per_name.items() if not ok),
        "evaluator_tail_statements": len(new_tail),
        "evaluator_tail_gt_to_gte_replacements": flip.count,
        "evaluator_tail_identical_after_two_flips": tail_ok,
        "top_level_names_changed": changed,
        "top_level_names_added": sorted(set(d_new) - set(d_orig)),
        "top_level_names_removed": sorted(set(d_orig) - set(d_new)),
        "ok": all(per_name.values()) and tail_ok,
    }


def bounds_checks(patched_src: str) -> dict[str, Any]:
    tree = ast.parse(patched_src)
    const = next(n.value.value for n in tree.body if isinstance(n, ast.Assign)
                 and isinstance(n.targets[0], ast.Name) and n.targets[0].id == "BOUNDS_SHA256")
    lane_copy = (W.LANE / "results" / "gate_bounds.json").read_bytes()
    target_blob = W.blob(W.TARGET_COMMIT, f"{W.W29_REL}/results/gate_bounds.json")
    G = W.load_patched_gate()
    loaded = G.load_certified_bounds()
    with tempfile.TemporaryDirectory() as tmp:
        lane = Path(tmp)
        (lane / "results").mkdir()
        (lane / "results" / "gate_bounds.json").write_bytes(lane_copy[:-2] + bytes([lane_copy[-2] ^ 1]) + lane_copy[-1:])
        tampered = G.evaluate_uv_vacuum(dict(BASE), lane_dir=lane)
        (lane / "results" / "gate_bounds.json").unlink()
        missing = G.evaluate_uv_vacuum(dict(BASE), lane_dir=lane)
    rows = {
        "constant_is_eef277c3": const == W.BOUNDS_SHA256,
        "lane_copy_sha256_is_eef277c3": W.sha256_bytes(lane_copy) == W.BOUNDS_SHA256,
        "lane_copy_equals_target_blob": lane_copy == target_blob,
        "loaded_bounds_sha256_is_eef277c3": loaded["sha256"] == W.BOUNDS_SHA256,
        "changed_byte_rejected": (tampered["status"] == "FAIL_CLOSED_INVALID"
                                  and tampered["validation_errors"] == ["certified_bounds_unavailable:RuntimeError"]),
        "missing_file_rejected": (missing["status"] == "FAIL_CLOSED_INVALID"
                                  and missing["validation_errors"] == ["certified_bounds_unavailable:FileNotFoundError"]),
    }
    return {"checks": rows, "single_channel_margins": len(loaded["single_channel"]),
            "coupled_margins": len(loaded["coupled_multichannel"]), "corridor_rows": len(loaded["corridor_eps_asc"]),
            "ok": all(rows.values())}


def float_bound_checks() -> dict[str, Any]:
    """Exact bound on |margin| for every admitted input (all |terms| < 10^300, eps in (1e-1064, 1/100])."""
    gb = W.load_strict_json(W.LANE / "results" / "gate_bounds.json")
    polys = {k: ([Q(c) for c in v["A"]], [Q(c) for c in v["B_log2"]]) for k, v in gb["pole_constants"].items()}

    def poly_abs_bound(coeffs: list[Q]) -> Q:          # max over 0 < eps <= 1/100 of |p(eps)|
        return sum((abs(c) * Q(1, 100) ** k for k, c in enumerate(coeffs)), Q(0))

    ln2_hi = Q(6932, 10000)
    specs = {f"single:{k}": v for k, v in gb["single_channel"].items()}
    specs.update({f"coupled:{k}": v["margin"] for k, v in gb["coupled_multichannel"].items()})
    rows = {}
    for name, spec in specs.items():
        s = sum((abs(Q(c)) for c in spec["terms"].values()), Q(0))
        const = abs(Q(spec["c0_const"])) + abs(Q(spec["c1"])) * LOG_INV_EPS_BOUND
        for pname, scale in spec["c0_polys"].items():
            A, B = polys[pname]
            const += abs(Q(scale)) * (poly_abs_bound(A) + poly_abs_bound(B) * ln2_hi)
        bound = s * Q(10) ** 300 + const
        rows[name] = {"sum_abs_term_coefficients": str(s), "constant_part_bound_decimal": f"{float(const):.6e}",
                      "margin_bound_over_float_max": f"{float(bound / FLOAT_MAX):.6e}", "below_float_max": bound < FLOAT_MAX}
    worst = max(Q(r["sum_abs_term_coefficients"]) for r in rows.values())
    return {"margins": rows, "largest_sum_abs_term_coefficients": str(worst),
            "log_inverse_eps_bound": LOG_INV_EPS_BOUND,
            "note": ("normalised couplings and terms are below 1e300, M_eff and c_R2 at most 1e150 and log(M/m_IR) "
                     "below 2500, so every float in an admitted response is finite"),
            "ok": all(r["below_float_max"] for r in rows.values())}


def build() -> tuple[dict[str, Any], str]:
    gate = W.load_strict_json(W.LANE / "design_gate.json")
    names = gate["patch_change_set"]["must_be_ast_identical_to_pinned"]
    orig_src = W.blob(W.TARGET_COMMIT, f"{W.W29_REL}/uv_eft_gate.py").decode("utf-8")
    patched_src = W.PATCHED_GATE.read_text(encoding="utf-8")
    diff = "".join(difflib.unified_diff(orig_src.splitlines(keepends=True), patched_src.splitlines(keepends=True),
                                        fromfile=f"a/{W.W29_REL}/uv_eft_gate.py", tofile=f"b/{W.LANE_REL}/uv_eft_gate.py"))
    plus = sum(1 for line in diff.splitlines() if line.startswith("+") and not line.startswith("+++"))
    minus = sum(1 for line in diff.splitlines() if line.startswith("-") and not line.startswith("---"))
    a = ast_checks(orig_src, patched_src, names)
    b = bounds_checks(patched_src)
    f = float_bound_checks()
    doc = {
        "pinned_gate_sha256": W.sha256_bytes(orig_src.encode("utf-8")),
        "patched_gate_sha256": W.sha256_file(W.PATCHED_GATE),
        "diff": {"file": "results/gate_patch.diff", "lines_added": plus, "lines_removed": minus},
        "ast": a,
        "bounds_pin": b,
        "float_bound": f,
        "checks": {
            "P.math_path_ast_identical": a["ok"],
            "P.bounds_pinned_eef277c3": b["ok"],
            "P.float_conversions_bounded": f["ok"],
        },
    }
    return doc, diff


def main(argv: list[str]) -> int:
    doc, diff = build()
    if "--check" in argv:
        same = OUT.read_text(encoding="utf-8") == W.dump_strict_json(doc) and DIFF.read_text(encoding="utf-8") == diff
        print("static_checks --check:", "identical" if same else "DIFFERS")
        return 0 if same and all(doc["checks"].values()) else 1
    W.write_json(OUT, doc)
    DIFF.write_text(diff, encoding="utf-8")
    for k, v in doc["checks"].items():
        print(f"{k}: {v}")
    print(f"diff +{doc['diff']['lines_added']} -{doc['diff']['lines_removed']}; names identical "
          f"{doc['ast']['names_identical']}/{doc['ast']['names_checked']}; changed {doc['ast']['top_level_names_changed']}")
    return 0 if all(doc["checks"].values()) else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
