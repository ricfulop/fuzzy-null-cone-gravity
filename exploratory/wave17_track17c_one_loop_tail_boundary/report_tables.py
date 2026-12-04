"""Print the markdown tables of report.md from the certificate and result files (no hand-copied numbers)."""
from __future__ import annotations

import json
import sys
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(p):
    return json.loads((HERE / p).read_text())


def task1():
    isl = load("island_v2.json")
    old = load("vendor16c/island_boundary.json")["rays"]
    p3 = {}
    for k in range(24):
        p = HERE / "certs" / f"outside_b300_j1000_p3_ray{k:02d}.json"
        if p.exists():
            p3[k] = json.loads(p.read_text())["t_out_certified_float"]
    out = ["| ray | d = (0, d2, d3, 0) | 16C outside, J <= 600 | 17C outside, all J (x^4 caps) | robust - certified | 17C inside (exact) | outside, x^3 caps |",
           "|---:|:---:|---:|---:|---:|---:|---:|"]
    for r, o in zip(isl["rays"], old):
        ins = f"{r['inside_certified_float']:.4f}" if r.get("inside_certified_float") is not None else "–"
        c = load(r["outside_file"])
        rob = c["t_out_robust_float"] - c["t_out_certified_float"]
        out.append(f"| {r['ray']} | ({r['direction'][1]}, {r['direction'][2]}) | {float(F(o['outside'])):.2f} | "
                   f"{r['outside_certified_float']:.3f} | {rob:.1e} | {ins} | {p3[r['ray']]:.2f} |" if r["ray"] in p3 else
                   f"| {r['ray']} | ({r['direction'][1]}, {r['direction'][2]}) | {float(F(o['outside'])):.2f} | "
                   f"{r['outside_certified_float']:.3f} | {rob:.1e} | {ins} | – |")
    return "\n".join(out)


def bracket3d():
    isl = load("island_v2.json")
    out = ["| direction (g0, g2, g3, g4) | outside (all J) | inside (exact, J <= 1000) | numerical max t (J <= 1000) |", "|:---:|---:|---:|---:|"]
    for r in isl["bracket3d"]["directions"]:
        o = f"{r['outside_certified_float']:.4f}" if r.get("outside_certified_float") is not None else r["outside_verdict"]
        i = f"{float(F(r['inside_certified'])):.4f}" if r.get("inside_certified") is not None else r.get("inside_verdict", "–")
        n = f"{r['inside_numerical_max']:.4f}" if r.get("inside_numerical_max") is not None else "–"
        out.append(f"| {tuple(r['direction'])} | {o} | {i} | {n} |")
    return "\n".join(out)


if __name__ == "__main__":
    print({"task1": task1, "bracket3d": bracket3d}[sys.argv[1]]())
