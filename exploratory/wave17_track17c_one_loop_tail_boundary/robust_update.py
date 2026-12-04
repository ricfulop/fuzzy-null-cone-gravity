"""Recompute the robust variant of existing outside certificates at outside.REL (y unchanged).

The robust support adds, per state, REL * (1 + 1e-6) * sum_i |y_i||row_i| before the positive part; the
quadrature test (results/quadconv.json) finds a float64 floor that grows with x, up to 1.12e-8 at x = 4000
(J_A = 18974) in that measure, so REL = 1e-7 covers every row set the three rules produce.

    python robust_update.py --cache DIR [files ...]
"""
from __future__ import annotations

import argparse
import json
from fractions import Fraction as F
from pathlib import Path

import certify as cf
import outside as od

HERE = Path(__file__).resolve().parent


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", required=True)
    ap.add_argument("files", nargs="*")
    a = ap.parse_args()
    S, tails = od.load(a.cache, 300.0, 1000)
    files = a.files or sorted(str(p) for p in (HERE / "certs").glob("outside_b300_j1000_ray*.json"))
    for f in files:
        c = json.loads(Path(f).read_text())
        if c.get("verdict") != "CERTIFIED_OUTSIDE" or c.get("robust_rel") == od.REL:
            continue
        power = c["model"].get("cap_power", 4)
        Sx, _ = od.recap(S, tails, power)
        y = [F(v) for v in c["y"]]
        Yint, D = cf.common_den(y)
        sig_rob = cf.support_upper(Yint, D, Sx["sc_rows"], Sx["sc_cap"], Sx["bl_rows"], Sx["bl_cap"], rel=od.REL)
        yb, yCd, tail = F(c["y_dot_b_center"]), F(c["y_dot_Cd"]), F(c["tail_upper"])
        t_rob = cf.ceil_dyadic((sig_rob + tail - yb) / yCd)
        assert yb + t_rob * yCd >= sig_rob + tail and sig_rob >= F(c["sigma_explicit_upper"])
        c.update(sigma_explicit_robust_upper=str(sig_rob), robust_rel=od.REL, t_out_robust=str(t_rob), t_out_robust_float=float(t_rob))
        Path(f).write_text(json.dumps(c, indent=1, allow_nan=False) + "\n")
        print(Path(f).name, c["t_out_certified_float"], float(t_rob), flush=True)


if __name__ == "__main__":
    main()
