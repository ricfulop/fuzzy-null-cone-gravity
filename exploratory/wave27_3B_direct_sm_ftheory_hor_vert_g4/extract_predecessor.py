"""Refresh the reduced integral input from the pinned W26-3C3 Git objects."""
import json
import subprocess
import sys
from contextlib import contextmanager
from pathlib import Path
from types import ModuleType

PIN = "81127f7c"
SOURCE = "exploratory/wave26_3C3_direct_sm_ftheory_rigid_swisscheese"
FILES = ("geometry", "intersection", "matter_parity")


@contextmanager
def pinned_modules():
    prior = {name: sys.modules.get(name) for name in FILES}
    modules = {}
    try:
        for name in FILES:
            path = f"{PIN}:{SOURCE}/{name}.py"
            content = subprocess.check_output(["git", "show", path])
            module = ModuleType(name)
            modules[name] = sys.modules[name] = module
            exec(compile(content, path, "exec"), module.__dict__)
        yield modules
    finally:
        for name, module in prior.items():
            if module is None:
                sys.modules.pop(name, None)
            else:
                sys.modules[name] = module


def extract_row(engine, base, top, classes):
    from sympy import Matrix

    captured = {}

    def record(frame, event, value):
        if frame.f_code is engine.parity_row.__code__ and event == "return" and value:
            captured.update(frame.f_locals)

    prior = sys.getprofile()
    try:
        sys.setprofile(record)
        answer = engine.parity_row(base, top, classes)
    finally:
        sys.setprofile(prior)

    m = captured
    # Keep a basis of the image of the full integral product lattice.
    gram = m["image_change"].T * m["image"]
    compress = m["image"].inv() * m["gram"][m["pivots"], :]
    c2, flux = (compress * m[name] for name in ("c2", "flux"))
    surfaces = [compress * m["column"](surface) for surface in m["surfaces"]]
    assert all(value.q == 1 for value in (*gram, *c2))
    assert all(value.q == 1 for value in Matrix.hstack(*surfaces))
    return {
        "top": top,
        "gram": [[int(v) for v in row] for row in gram.tolist()],
        "c2": list(map(int, c2)),
        "g_vertical": list(map(str, flux)),
        "matter_probes": [list(map(int, surface)) for surface in surfaces],
        "indices": answer["indices"],
        "euler_fourfold": answer["euler_fourfold"],
        "classes": answer["classes"],
        "m5": answer["m5"],
    }


def extract():
    with pinned_modules() as modules:
        _, one, two, *_ = modules["geometry"].bases()
        parity = modules["matter_parity"]
        rows = []
        exclusions = []
        for top, degrees in parity.ROWS.items():
            for row in degrees:
                for *classes, _ in parity.coefficient_lifts(one, top, row)[0]:
                    rows.append(extract_row(modules["intersection"], one, top, classes))
                lifts, walls = parity.coefficient_lifts(two, top, row)
                assert not lifts
                exclusions.append({"top": top, "degrees": row, "walls": walls})
        bases = []
        for base in (one, two):
            b = base.describe()
            keys = ("picard", "c1_cubed", "c1_c2", "euler_base", "kahler_cone",
                    "exceptional")
            bases.append({key: b[key] for key in keys})
        return {"source_commit": PIN, "rows": rows, "two_point_exclusions": exclusions,
                "bases": bases}


if __name__ == "__main__":
    target = Path(__file__).with_name("predecessor_input.json")
    content = json.dumps(extract(), indent=2, sort_keys=True, allow_nan=False) + "\n"
    if sys.argv[1:] == ["--check"]:
        if target.read_text() != content:
            raise SystemExit("Predecessor fixture mismatch")
        print("Pinned predecessor fixture matches")
    elif not sys.argv[1:]:
        target.write_text(content)
    else:
        raise SystemExit("usage: extract_predecessor.py [--check]")
