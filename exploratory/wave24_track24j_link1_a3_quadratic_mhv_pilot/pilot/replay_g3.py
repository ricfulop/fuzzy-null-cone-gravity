"""Part B, gate G3 (a3 = 0): verbatim replay of 24E's Krawczyk boxes and 24H's Wilson widths.

The archived algorithm files are loaded as modules from the git-show copies:
  inputs/24e/common24e.py.txt + inputs/24e/island24e.py.txt  (commit 1c9930b) -> piece_box per piece;
  inputs/24h/exact.py.txt + inputs/24h/wilson.py.txt          (commit 76e0353) -> widths().
Only their pinned certificates are fed in (this track's loader reads the same rational strings that
24E's one_loop_ab.load() and support24e.load() return). Each piece is its own guarded job.
N=8 recovery control (separate from the G3 grade): with a3 = 0 and the hard remainder cancelled
by N=8 matter (archived symbolic identity), the pilot row model equals 24H's verbatim exact.Model
at every corner of every archived 24E C5 record.
"""
import importlib.machinery
import importlib.util
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import common24j as c  # noqa: E402


def load_module(name, rel):
    path = str(c.ROOT / rel)
    loader = importlib.machinery.SourceFileLoader(name, path)
    spec = importlib.util.spec_from_loader(name, loader)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    loader.exec_module(mod)
    return mod


def archived_24e():
    common24e = load_module("common24e", "inputs/24e/common24e.py.txt")
    island = load_module("island24e", "inputs/24e/island24e.py.txt")
    c.verified_inputs()
    enc = c.read_json("inputs/24e/one_loop_ab.json")["rows"]
    model = {}
    for r in common24e.ROW_IDS:
        e = enc[r]

        def pair(name, part):
            return island.I(Q(e[name][part]["lo"]), Q(e[name][part]["hi"]))
        model[r] = {"SA": pair("source", "A"), "SB": pair("source", "B"),
                    "C0": [island.I(v) for v in common24e.bare_columns(r)],
                    "DA": [pair(g, "A") for g in common24e.CONTACTS],
                    "DB": [pair(g, "B") for g in common24e.CONTACTS]}
    support = {r: Q(v["N_upper"]) for r, v in c.read_json("inputs/24e/support.json")["rows"].items()}
    return common24e, island, model, support


def replay_piece(index):
    common24e, island, model, support = archived_24e()
    lo, hi = common24e.LAMBDA_PIECES[index]
    rec = island.piece_box(model, support, (lo, hi), common24e.ELL_WINDOW)
    archived = c.read_json("inputs/24e/bounding_boxes.json")["boxes"][f"P{index + 1}"]
    return {"half_widths_replayed": rec["half_widths"], "half_widths_archived": archived["half_widths"],
            "sub_boxes_replayed": rec["sub_boxes"], "sub_boxes_archived": archived["sub_boxes"],
            "worst_rho_bound": rec["worst_rho_bound"], "tiled": rec["tiled"],
            "equal": rec["half_widths"] == archived["half_widths"] and rec["sub_boxes"] == archived["sub_boxes"],
            "regular_C_certified": bool(rec["tiled"] and rec["worst_rho_bound"] <= 0.25)}


def replay_widths():
    exact = load_module("exact", "inputs/24h/exact.py.txt")
    exact.ROOT = c.ROOT                       # the archived module resolves inputs/24e/* from its root
    wilson = load_module("wilson", "inputs/24h/wilson.py.txt")
    got = wilson.widths()
    archived = c.read_json("inputs/24h/wilson_box_widths.json")
    keys = ("pieces", "row_target_radii_numerator", "coordinate_order", "lnE", "audit_g2_check")
    return {"equal": all(got[k] == archived[k] for k in keys), "compared_keys": list(keys),
            "half_width_P1_g0": got["pieces"]["P1"]["half_width"]["g0"]}


def n8_control():
    """Pilot model (a3 = 0, H = 0) versus 24H's verbatim exact.Model on archived 24E C5 corners."""
    exact = sys.modules.get("exact") or load_module("exact", "inputs/24h/exact.py.txt")
    exact.ROOT = c.ROOT
    ref = exact.Model()
    model = c.load_model()
    runs = c.read_json("inputs/24e/c5_runs.json")["runs"]
    checked, mismatches = 0, []
    for name, d in runs.items():
        rec = d["record"]
        try:
            lam = [Q(x) for x in rec["lambda"]]
            L = [Q(x) for x in rec["lnE"]]
            box = [exact.Interval.pair(v) for v in rec["coefficients"]]
        except (KeyError, TypeError, ValueError, ZeroDivisionError):
            continue
        if not (exact.LAM[0] <= lam[0] <= lam[1] <= exact.LAM[1]):
            continue
        for a, b in product(lam, L):
            theirs = ref.targets(a, b, box)
            for i, r in enumerate(c.ROW_IDS):
                ours = c.source(model, r, c.I(a), c.I(2 * b))
                for k in range(4):
                    ours = ours + c.column(model, r, k, c.I(a), c.I(2 * b)) * c.I(box[k].lo, box[k].hi)
                ours = ours + c.I(0)   # a3^2 column times A = 0; hard remainder cancelled on the N=8 slice
                if (ours.lo, ours.hi) != (theirs[i].lo, theirs[i].hi):
                    mismatches.append([name, str(a), str(b), r])
                checked += 1
    one_loop = c.read_json("inputs/24e/one_loop_ab.json")
    return {"corner_targets_checked": checked, "mismatches": mismatches,
            "n8_identity_archived": one_loop["n8_identity"],
            "hard_plus_N8_matter_float_archived": one_loop["hard_plus_N8_matter_float"],
            "observed": "RECOVERED" if checked > 0 and not mismatches and all(v == "0" for v in one_loop["n8_identity"])
            else "NOT-RECOVERED", "expected": "RECOVERED"}


def main(which):
    out_path = "pilot/g3_replay.json"
    data = c.read_json(out_path) if (c.ROOT / out_path).exists() else {"boxes": {}}
    if which.startswith("P"):
        idx = int(which[1:]) - 1
        data["boxes"][which] = c.guarded("B", f"g3_replay_{which}", replay_piece, idx)
    elif which == "widths":
        data["widths_24h"] = c.guarded("B", "g3_replay_24h_widths", replay_widths)
    elif which == "n8":
        data["n8_control"] = c.guarded("B", "g3_n8_control", n8_control)
    data["method"] = ("verbatim archived algorithms (island24e.piece_box, wilson.widths) on pinned certificates; "
                      "exact string comparison")
    c.write_json(out_path, data)


if __name__ == "__main__":
    for job in sys.argv[1:]:
        main(job)
        print("done", job, file=sys.stderr, flush=True)
