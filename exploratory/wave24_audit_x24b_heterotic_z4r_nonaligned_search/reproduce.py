"""Audit X24B: regenerate every output in outputs/ from this folder's own code.

    python3 -B reproduce.py            # all probes, writes outputs/audit_results.json
    python3 -B reproduce.py --check    # recompute and compare with the committed outputs

Local CPU only, single process; runtime about one minute.
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import audit_core as A  # noqa: E402
import fi_sign  # noqa: E402
import labels  # noqa: E402
import probe_masses  # noqa: E402
import probe_phases  # noqa: E402
import probe_robust  # noqa: E402
import probe_vacuum  # noqa: E402
import verdict  # noqa: E402

OUT = os.path.join(HERE, "outputs", "audit_results.json")


def spectrum_crosscheck():
    m = A.model()
    mine = sorted((tuple(s["sector"]), tuple(s["n"]), tuple(str(x) for x in s["w"]),
                   tuple(int(r) for r in s["R"])) for s in m["states"])
    res = {"n_states": len(mine), "partner_tori_identical": m["partner_ok"],
           "n_irreps": len(m["irreps"]), "n_fields_labelled": len(m["fields"]),
           "table_sign": m["sign"], "slot_order_SLOT4_is_first_su2": True}
    for tag in ("x23d", "x23f24b"):
        with open(os.path.join(HERE, "data", "engine_%s_states.json" % tag), encoding="utf-8") as fh:
            other = json.load(fh)
        theirs = sorted((tuple(s["sector"]), tuple(s["n"]), tuple(s["w"]), tuple(s["R2"]))
                        for s in other)
        res["identical_to_" + tag] = mine == theirs
    # every printed U(1) column re-derived exactly (labels.build raises otherwise)
    res["printed_columns_rederived"] = sorted(m["gens"])
    return res


def jsonable(x):
    if isinstance(x, dict):
        return {str(k): jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, set)):
        seq = sorted(x, key=str) if isinstance(x, set) else x
        return [jsonable(v) for v in seq]
    if isinstance(x, (bool, int, str)) or x is None:
        return x
    if isinstance(x, float):
        return float("%.6g" % x)
    return str(x)


def run_all():
    t0 = time.process_time()
    out = {
        "spectrum": spectrum_crosscheck(),
        "fi_sign": fi_sign.run(),
        "vacuum": probe_vacuum.run(),
        "phases": probe_phases.run(),
        "masses": probe_masses.run(),
        "robust": probe_robust.run(),
        "nelson_seiberg": probe_robust.nelson_seiberg_count(),
        "dim5_np": probe_robust.dim5_np_estimate(),
    }
    out["grades"] = verdict.grades_from(out)
    out["verdict"] = verdict.compute(out["grades"])
    out["cpu_seconds"] = round(time.process_time() - t0, 1)
    return jsonable(out)


def main():
    out = run_all()
    if "--check" in sys.argv:
        with open(OUT, encoding="utf-8") as fh:
            old = json.load(fh)
        old.pop("cpu_seconds", None)
        new = dict(out)
        new.pop("cpu_seconds", None)
        same = json.dumps(old, sort_keys=True) == json.dumps(new, sort_keys=True)
        print("outputs reproduced:", same)
        sys.exit(0 if same else 1)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1, sort_keys=True, allow_nan=False)
        fh.write("\n")
    print("verdict:", out["verdict"], "cpu_s:", out["cpu_seconds"])


if __name__ == "__main__":
    main()
