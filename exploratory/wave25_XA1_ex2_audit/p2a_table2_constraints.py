"""X-A1-Ex2 P2a: printed HMRV 2203.08164v2 Table 2 rows against the paper's own Eq. (3.54) and (3.55).

Zero target imports and no target code read: the coefficients are transcribed from the paper text
(alphaXiv full-text extraction, sha256 bb580c6f..., p. 32-33, Table 2), as exact decimals.
  (3.54)  c3 = -3 (3 c1 (4 s + 7 c) + c2 (6 s + 7 c) + 420) / (10 s + 9 c)
  (3.55)  c0 = -(c1 (1179 c + 1208 s) - 24 c2 (3 c + 4 s) + 3780) / (60 (9 c + 10 s))
with s = sin(theta), c = cos(theta). Bound: alpha <= (M^2/M_P^2)(c1 log(M/m_IR) + c0).
Run: uv run --isolated --no-project --with mpmath python p2a_table2_constraints.py
"""
import json
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
EXTRACTION_SHA256 = "bb580c6fc9ace57bc0309433b2fd1786a9c58749e488ca4a4a288cc8767a99ee"
# theta: (c1, c2, c3, d1, d2, d3) exactly as printed
TABLE2 = {
    "pi/2": ("58.8508", "-95.2201", "-166.4664", "-855.8213", "3129.6066", "-2676.5321"),
    "5pi/8": ("59.5901", "-96.4164", "-168.5580", "-866.5732", "3168.9249", "-2710.1583"),
    "3pi/4": ("39.0239", "117.0110", "-377.2315", "-175.9453", "643.4036", "-550.2567"),
    "7pi/8": ("16.5636", "49.6517", "-21.65410", "300.0060", "-760.9365", "409.8483"),
    "pi": ("11.0348", "33.0782", "-14.4261", "199.92585", "-507.1523", "273.2191"),
}
ANG = {"pi/2": (1, 2), "5pi/8": (5, 8), "3pi/4": (3, 4), "7pi/8": (7, 8), "pi": (1, 1)}


def main():
    mp.mp.dps = 50
    out = {"extraction_sha256": EXTRACTION_SHA256, "rows": {}}
    worst = mp.mpf(0)
    for th, row in TABLE2.items():
        c1, c2, c3, d1, d2, d3 = (mp.mpf(v) for v in row)
        n, d = ANG[th]
        t = mp.pi * n / d
        s, c = mp.sin(t), mp.cos(t)
        c3p = -3 * (3 * c1 * (4 * s + 7 * c) + c2 * (6 * s + 7 * c) + 420) / (10 * s + 9 * c)
        c0 = -(c1 * (1179 * c + 1208 * s) - 24 * c2 * (3 * c + 4 * s) + 3780) / (60 * (9 * c + 10 * s))
        res = c3 - c3p
        worst = max(worst, abs(res))
        out["rows"][th] = {"c3_printed": row[2], "c3_from_3p54": mp.nstr(c3p, 10), "residual": mp.nstr(res, 6),
                           "c0_from_3p55": mp.nstr(c0, 10), "c1": row[0],
                           "bound_at_log_1e10": mp.nstr(c1 * mp.log(mp.mpf(10) ** 10) + c0, 8)}
    out["max_abs_residual_3p54"] = mp.nstr(worst, 6)
    out["all_rows_satisfy_3p54_to_print_precision"] = bool(worst < mp.mpf("1e-3"))
    (HERE / "p2a_results.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(json.dumps(out, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
